"""Uniform re-search of one PRIDE project's RAW spectra, keeping salmon-like outputs without the RAW.

Proteomics is the RNA pipeline's counterpart: every project is processed with the same tools, protein
database and FDR, and what is kept lets it be revisited without the instrument files (Einar 2026-11-03):
centroided MS1+MS2 spectra as gzipped indexed mzML, the full Sage PSM table (every peptide-spectrum
match with scores and q-values), the label-free peptide quantities, the search parameters, the
ThermoRawFileParser metadata and checksums. The RAW files are deleted only after all of that is written.

Fragment tolerance follows the MS2 analyser read from the converted spectra (Orbitrap 20 ppm, ion trap
0.5 Da); runs with different analysers are searched separately. Label-free quantification only: TMT
and DIA projects are refused here and left for their own settings.
"""
from __future__ import annotations

import argparse
import faulthandler
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import threading
import time
import urllib.parse
import urllib.request

import os

BIN = Path.home() / 'anaconda3/envs/parascape-ms/bin'
# Store root and scratch are parameters (instruction 109: the Plasmodium queue sets PARASCAPE_MS_ROOT and
# PARASCAPE_MS_SCRATCH and passes --fasta); the defaults are the Toxoplasma store, unchanged.
NAS = Path(os.environ.get('PARASCAPE_MS_ROOT', '/nas_mnt/carruthers/Einar/parascape_omics'))
PLAN = NAS / 'published_pride/acquisition_plan.json'
EXTRA = NAS / 'processing_audit/pride_ms_uniform_extra_files.json'
FASTA = Path('/nas_mnt/carruthers/Einar/parascape_omics/references/ms_fasta/parascape_ms_ME49_human_mouse_contaminants.fasta')
SCRATCH = Path(os.environ.get('PARASCAPE_MS_SCRATCH', str(NAS / 'ms_raw_scratch')))
OUT = NAS / 'prepared_ms_uniform'
#: The queue's state folder (status.json, failures.jsonl, held.json); the same variable as ms_uniform_queue.py.
STATE = Path(os.environ.get('PARASCAPE_MS_STATE', str(Path.home() / '.local/state/parascape-ms-uniform')))


# --- In-worker stall watchdog (2026-12-10, Einar approved) -------------------------------------------------------
# Seven projects were held as "hung": the worker sat in futex_wait with no child, no CPU and no I/O for hours.
# Root cause (journal 2026-12-09/10): nothing was deadlocked. The main thread waits on the download futures
# (futex) while the download threads sleep between retries; the retry waits grew to 600 s and 1200 s, so a
# file that can never be fetched cost 37 min of total silence, two files at a time, file after file
# (MSV000100157: all 290 URLs contain a space, curl exits 3 at once on every attempt; PXD050091 was killed at
# 16:14 inside the 1200 s wait it began at 15:57). status.json changes only between projects, so the autoheal
# rule (status > 90 min old, no I/O over a 15 min tick) could not tell a wait from a hang.
# Now: retry waits stay below the stall limit, URLs are percent-encoded, a malformed URL is not retried, and
# this heartbeat thread watches real work (main-thread CPU and disk I/O; CPU, rchar/wchar of every child, which
# includes socket reads) plus explicit progress events (each download attempt, conversion, search). Progress
# touches status.json so the autoheal backstop sees a live worker; no progress for STALL_LIMIT_S logs the
# stage, dumps every thread's stack, kills the children and exits STALL_EXIT, which the queue records as a
# failure and retries on a later pass. After STALL_CAP such exits the project holds itself in held.json.
STALL_LIMIT_S = int(os.environ.get('PARASCAPE_MS_STALL_S', '900'))
HEARTBEAT_S = int(os.environ.get('PARASCAPE_MS_HEARTBEAT_S', '60'))
STALL_EXIT = 75
STALL_CAP = 3
_PROGRESS = {'t': time.time(), 'stage': 'start'}
_PROGRESS_LOCK = threading.Lock()


def progress(stage: str | None = None) -> None:
    """Record that work moved on (and, optionally, the stage it is now in)."""
    with _PROGRESS_LOCK:
        _PROGRESS['t'] = time.time()
        if stage:
            _PROGRESS['stage'] = stage


def _descendants(root: int) -> list[int]:
    children: dict[int, list[int]] = {}
    for entry in os.scandir('/proc'):
        if not entry.name.isdigit():
            continue
        try:
            with open(f'/proc/{entry.name}/stat') as fh:
                ppid = int(fh.read().rsplit(')', 1)[1].split()[1])
        except (OSError, ValueError, IndexError):
            continue
        children.setdefault(ppid, []).append(int(entry.name))
    found, todo = [], [root]
    while todo:
        kids = children.get(todo.pop(), [])
        found += kids; todo += kids
    return found


def _cpu_ticks(stat_path: str) -> int:
    with open(stat_path) as fh:
        fields = fh.read().rsplit(')', 1)[1].split()
    return int(fields[11]) + int(fields[12])           # utime + stime


def _activity() -> tuple:
    """A fingerprint of real work. The heartbeat's own /proc reads are left out: for this process only the main
    thread's CPU and block I/O count; for children CPU plus rchar/wchar (socket and pipe traffic included)."""
    me = os.getpid()
    snap = []
    try:
        snap.append(_cpu_ticks(f'/proc/{me}/task/{me}/stat'))
        with open(f'/proc/{me}/io') as fh:
            snap.append(sum(int(l.split()[1]) for l in fh if l.startswith(('read_bytes', 'write_bytes'))))
    except (OSError, ValueError):
        pass
    for pid in sorted(_descendants(me)):
        try:
            cpu = _cpu_ticks(f'/proc/{pid}/stat')
            with open(f'/proc/{pid}/io') as fh:
                io = sum(int(l.split()[1]) for l in fh if l.startswith(('rchar', 'wchar')))
        except (OSError, ValueError, IndexError):
            continue
        snap.append((pid, cpu, io))
    return tuple(snap)


def _kill_children() -> None:
    pids = _descendants(os.getpid())
    for sig in (signal.SIGTERM, signal.SIGKILL):
        for pid in pids:
            try:
                os.kill(pid, sig)
            except ProcessLookupError:
                pass
        if sig == signal.SIGTERM:
            time.sleep(5)
            pids = _descendants(os.getpid())


def _heartbeat(project: str) -> None:
    last = _activity()
    while True:
        time.sleep(HEARTBEAT_S)
        now = _activity()
        if now != last:
            progress()
            last = now
        with _PROGRESS_LOCK:
            idle, stage = time.time() - _PROGRESS['t'], _PROGRESS['stage']
        if idle < HEARTBEAT_S + 1:
            try:                                       # let the autoheal backstop see a live worker
                os.utime(STATE / 'status.json')
            except OSError:
                pass
        if idle >= STALL_LIMIT_S:
            print(f'WATCHDOG: {project}: no progress for {int(idle)} s in stage "{stage}"; '
                  f'killing children and exiting {STALL_EXIT}. Thread stacks follow.', flush=True)
            faulthandler.dump_traceback(file=sys.stdout, all_threads=True)
            sys.stdout.flush()
            _kill_children()
            os._exit(STALL_EXIT)


def start_watchdog(project: str) -> threading.Thread:
    progress('start')
    thread = threading.Thread(target=_heartbeat, args=(project,), name='stall-watchdog', daemon=True)
    thread.start()
    return thread


def stall_exits(project: str) -> int:
    """Watchdog exits of this project recorded by the queue (failures.jsonl, code STALL_EXIT)."""
    log = STATE / 'failures.jsonl'
    if not log.exists():
        return 0
    count = 0
    for line in log.read_text().splitlines():
        try:
            row = json.loads(line)
        except ValueError:
            continue
        count += row.get('project') == project and row.get('code') == STALL_EXIT
    return count


def hold(project: str, reason: str) -> None:
    held_path = STATE / 'held.json'
    held = json.loads(held_path.read_text()) if held_path.exists() else {}
    held[project] = reason
    tmp = held_path.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(held, indent=1)); tmp.replace(held_path)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 22), b''):
            digest.update(block)
    return digest.hexdigest()


def raw_files(project: str) -> list[dict]:
    records = json.loads(PLAN.read_text())['all_source_files']
    if EXTRA.exists():                                  # projects found after the acquisition plan was built
        records = records + json.loads(EXTRA.read_text())['files']
    return [f for f in records
            if "RAW" in str(f['categories']) and str(f['studies']).strip() == project]


#: Waits before each retry of a download. PRIDE refuses a connection outright when it has had enough, and a
#: refusal that is retried in 30 s simply comes back; two projects were lost that way on 2026-11-04. The last
#: attempts use a single plain connection, which is slow but is what the server is most willing to serve.
#: 2026-12-10: capped at 600 s (was ... 600, 1200). A wait is silence, and a wait longer than the stall limit
#: looked exactly like a hang to the autoheal rule; every wait stays below STALL_LIMIT_S.
RETRY_WAITS = (30, 120, 300, 600, 600)


def safe_url(url: str) -> str:
    """Percent-encode characters a URL may not carry raw. All 290 MSV000100157 paths contain a space
    ('MMV dataset/'); curl refuses those at once (exit 3) and every file was retried for 37 min in vain."""
    return urllib.parse.quote(url, safe=":/?#[]@!$&'()*+,;=%~")


def ftp_form(url: str) -> str:
    """The same PRIDE file over FTP. Measured 2026-11-05: 9.2 MB/s against about 1 MB/s over HTTPS, and the
    HTTPS endpoint is the one that keeps refusing connections. PRIDE advertises both for every file."""
    for prefix in ('https://ftp.pride.ebi.ac.uk/', 'http://ftp.pride.ebi.ac.uk/'):
        if url.startswith(prefix):
            return 'ftp://ftp.pride.ebi.ac.uk/' + url[len(prefix):]
    return url


#: Files of one project fetched at once (instruction 88). Each aria2c opens six ranged connections, and PRIDE
#: refuses more than about a dozen at once, so two files is the most that stays welcome.
FILES_AT_ONCE = 2
#: Below this speed a transfer counts as stalled: aria2c gives up, the partial file is kept and the next attempt
#: resumes it. One PRIDE file sat at 0 KB/s for over 30 s with aria2c still waiting (2026-11-06).
STALL_SPEED = '30K'
#: Transport chosen per project by `fastest_transport`: 'ftp' or 'https'.
TRANSPORT = {'choice': 'ftp'}


def _probe(url: str, nbytes: int = 8 << 20, timeout: int = 40) -> float:
    """MB/s for the first `nbytes` of a file over one transport (0 when it fails)."""
    started = time.time()
    try:
        out = subprocess.run(['curl', '-s', '-o', '/dev/null', '-r', f'0-{nbytes - 1}', '-m', str(timeout),
                              '-w', '%{size_download}', url], capture_output=True, text=True, timeout=timeout + 5)
        got = float(out.stdout.strip() or 0)
    except (subprocess.SubprocessError, ValueError, OSError):
        return 0.0
    return got / 1e6 / max(time.time() - started, 1e-3)


def fastest_transport(url: str) -> str:
    """Measure FTP and HTTPS on one file and keep the faster for the project. PRIDE FTP gave 9.2 MB/s on
    2026-11-05 and 0.45 MB/s the next day; neither transport is reliably the better one."""
    url = safe_url(url)
    https = url if url.startswith('http') else url.replace('ftp://', 'https://', 1)
    speeds = {'ftp': _probe(ftp_form(url)), 'https': _probe(https)}
    TRANSPORT['choice'] = max(speeds, key=speeds.get) if any(speeds.values()) else 'ftp'
    print(f'transport: ftp {speeds["ftp"]:.2f} MB/s, https {speeds["https"]:.2f} MB/s -> {TRANSPORT["choice"]}',
          flush=True)
    return TRANSPORT['choice']


#: Overall deadline of ONE transfer attempt: a floor of 30 min plus the time the file would take at 0.2 MB/s.
#: A transfer that stalls on an open socket (no I/O, no child output) is killed at this deadline and retried
#: over the other transport; it never waits forever (instruction 104, 2026-12-07).
DOWNLOAD_FLOOR_S = 1800
DOWNLOAD_FLOOR_SPEED = 0.2e6
#: Attempts that may time out before the file is given up and recorded as failed.
MAX_FILE_ATTEMPTS = 6


class DownloadTimeout(Exception):
    """A file stayed unfinished past its deadline on every allowed attempt."""


def download_deadline(size: int) -> float:
    """Seconds one transfer attempt may take for a file of `size` bytes (unknown size counts as 0)."""
    return DOWNLOAD_FLOOR_S + max(int(size or 0), 0) / DOWNLOAD_FLOOR_SPEED


#: The urllib copy runs in a child interpreter so the deadline does not depend on the blocking read: subprocess.run
#: kills the child at the deadline even when it sits inside a socket read or a TLS/FTP handshake.
_URLLIB_CHILD = (
    "import sys, shutil, urllib.request\n"
    "with urllib.request.urlopen(sys.argv[1], timeout=60) as r, open(sys.argv[2], 'wb') as o:\n"
    "    shutil.copyfileobj(r, o, 1 << 22)\n")


def _urllib_copy(source: str, part: Path, deadline: float) -> None:
    subprocess.run([sys.executable, '-I', '-c', _URLLIB_CHILD, source, str(part)], check=True, timeout=deadline)


def fetch(url: str, dest: Path, size: int) -> None:
    part = dest.with_suffix(dest.suffix + '.part')
    url = safe_url(url)
    ftp = ftp_form(url) if TRANSPORT['choice'] == 'ftp' else url
    deadline = download_deadline(size)
    failures = 0
    began = time.time()
    budget = 3 * deadline + 3600       # total time allowed for one file, all attempts and waits
    flip = False                      # after a timeout, the next attempt uses the other transport
    for attempt in range(len(RETRY_WAITS) + 1):
        try:
            # FTP first: faster and far more reliable here. HTTPS stays as the fallback, and the last
            # attempts use a single plain connection, which is what the server is most willing to serve.
            source = ftp if attempt < 4 and ftp != url else url
            if flip and ftp != url:
                source = url if source == ftp else ftp
            started_at = time.time()
            progress(f'download {dest.name} attempt {failures + 1}')
            if source.startswith('ftp://massive-ftp.ucsd.edu/'):
                # MassIVE serves FTP only over TLS ("421 TLS is required") and aria2c has no FTPS. curl does, but
                # MassIVE's certificate chain does not verify here, so -k (Einar 2026-11-29: allow unverified TLS
                # for massive-ftp only); the declared size below still guards the bytes. -C - resumes.
                subprocess.run(['curl', '-sS', '--ssl-reqd', '-k', '-C', '-', '--speed-limit', '30720',
                                '--speed-time', '120', '--connect-timeout', '60', '-o', str(part), source],
                               check=True, timeout=deadline)
            elif (BIN / 'aria2c').exists() and attempt < 3:
                # One PRIDE connection gives ~1 MB/s; a few ranged connections give several times that. More
                # than about a dozen at once, counting every file in flight, earns a refusal.
                # --continue resumes the ranged parts already on disk. PRIDE's HTTP endpoint flaps on a
                # timescale of seconds (the same URL answered 206 then refused within a minute on 2026-11-05),
                # so a partial file is progress, not rubbish: each attempt and each later pass adds to it.
                subprocess.run([str(BIN / 'aria2c'), '-q', '-x6', '-s6', '-k8M', '--file-allocation=none',
                                '--continue=true', '--auto-file-renaming=false', '--connect-timeout=60',
                                '--timeout=60', f'--lowest-speed-limit={STALL_SPEED}',
                                '--max-tries=1', '-d', str(part.parent), '-o', part.name, source], check=True,
                               timeout=deadline)
            else:
                _urllib_copy(source, part, deadline)
            if size and part.stat().st_size != size:
                raise IOError(f'{dest.name}: {part.stat().st_size} bytes, declared {size}')
            part.replace(dest)
            return
        except Exception as error:
            # EVERY failed attempt counts (deadline, socket timeout, non-zero exit, wrong size, anything else)
            # toward one cap per file, with a bounded total time; then the file is given up (instruction 104).
            failures += 1
            progress(f'download {dest.name} failed attempt {failures}')
            reason = (f'deadline {int(deadline)} s' if isinstance(error, subprocess.TimeoutExpired)
                      else f'{type(error).__name__}: {error}')
            print(f'download attempt {failures}/{MAX_FILE_ATTEMPTS} failed: {dest.name} via {source[:40]}: {reason}',
                  flush=True)
            if isinstance(error, subprocess.TimeoutExpired):
                flip = not flip                 # stalled: try the other transport next
            if not isinstance(error, (subprocess.CalledProcessError, subprocess.TimeoutExpired)):
                part.unlink(missing_ok=True)    # a wrong size or truncated plain download cannot be trusted
            left = budget - (time.time() - began)
            # curl exit 3 is a malformed URL: the same command can never succeed, so it is not retried.
            hopeless = (isinstance(error, subprocess.CalledProcessError) and error.returncode == 3
                        and str(error.cmd[0]).endswith('curl'))
            if hopeless or failures >= MAX_FILE_ATTEMPTS or left <= 0 or attempt == len(RETRY_WAITS):
                raise DownloadTimeout(f'download failed after {failures} attempts ({reason})')
            time.sleep(min(RETRY_WAITS[attempt], max(left, 0)))


def acquisition(mzml: Path) -> dict:
    """Scan types seen in the filter strings: MS3 scans suggest TMT-SPS, MS2 without data-dependent markers DIA."""
    ms2 = ms3 = dependent = 0
    with gzip.open(mzml, 'rt', errors='replace') as stream:
        for line in stream:
            if 'filter string' not in line:
                continue
            if ' ms3 ' in line:
                ms3 += 1
            elif ' ms2 ' in line:
                ms2 += 1
                dependent += ' d ' in line
            if ms2 + ms3 >= 2000:
                break
    return dict(ms2_scans_checked=ms2, ms3_scans_checked=ms3, data_dependent_ms2=dependent,
                flag='possible TMT (MS3 scans)' if ms3 else 'possible DIA (no data-dependent MS2)' if ms2 and not dependent else 'DDA')


def ms2_analyser(mzml: Path) -> str:
    """'FTMS' or 'ITMS', from the filter strings of the first MS2 spectra."""
    seen, checked = set(), 0
    with gzip.open(mzml, 'rt', errors='replace') as stream:
        for line in stream:
            if 'filter string' in line and ' ms2 ' in line:
                seen.add('ITMS' if 'ITMS' in line else 'FTMS' if 'FTMS' in line else '?')
                checked += 1
                if checked >= 200:                     # enough scans to see a mixed acquisition
                    break
    if seen == {'FTMS'} or seen == {'ITMS'}:
        return seen.pop()
    raise ValueError(f'{mzml.name}: MS2 analyser not determined ({seen})')


def file_kind(name: str) -> str:
    """'raw' (Thermo), 'mzml', 'bruker' (zipped timsTOF .d), 'archive' (zip/tar/rar/7z) or 'unsupported' (SCIEX)."""
    n = name.lower()
    if n.endswith('.raw'):
        return 'raw'
    if n.endswith(('.mzml', '.mzml.gz')):
        return 'mzml'
    if n.endswith('.d.zip'):
        return 'bruker'
    if n.endswith(('.raw.zip', '.zip', '.tar.gz', '.tgz', '.tar', '.rar', '.7z')):
        return 'archive'
    return 'unsupported'


def unpack(archive: Path, target: Path) -> str:
    """Unpack into target; returns '' or a note when a deposited tar is truncated (complete members are kept)."""
    import tarfile
    import zipfile
    target.mkdir(parents=True, exist_ok=True)
    root = target.resolve()
    if archive.name.lower().endswith(('.rar', '.7z')):
        subprocess.run([str(BIN / '7zz'), 'x', '-y', f'-o{target}', str(archive)], check=True, stdout=subprocess.DEVNULL)
        for path in target.rglob('*'):                 # 7-Zip strips unsafe paths; confirm nothing landed outside
            if not path.resolve().is_relative_to(root):
                raise ValueError(f'{archive.name}: unsafe member {path}')
    elif archive.name.lower().endswith('.zip'):
        with zipfile.ZipFile(archive) as z:
            for member in z.namelist():                # refuse paths that would leave the folder
                if not (root / member).resolve().is_relative_to(root):
                    raise ValueError(f'{archive.name}: unsafe member {member}')
            z.extractall(target)
    else:
        member = None
        try:
            with tarfile.open(archive, 'r|*') as t:    # streaming: members before a truncation stay usable
                for member in t:
                    t.extract(member, target, filter='data')   # refuses links and paths outside
                    member = None
        except (EOFError, tarfile.ReadError, OSError) as error:
            if member is not None and member.isfile():
                (target / member.name).unlink(missing_ok=True)  # the member cut off mid-way
            return f'{archive.name} is truncated as deposited ({error}); members before the cut kept'
    return ''


def bruker(d_folder: Path, spectra: Path, record: dict, keep_zip: Path | None = None) -> dict:
    """A timsTOF .d folder: stored zipped as the run's spectra (4D data has no compact mzML form), searched as is."""
    if keep_zip is None:
        keep_zip = Path(shutil.make_archive(str(spectra / d_folder.name), 'zip', d_folder.parent, d_folder.name))
    return dict(record, conversion='Bruker timsTOF .d kept zipped as deposited; Sage reads it directly (MS2)',
                stored=keep_zip.name, stored_bytes=keep_zip.stat().st_size, stored_sha256=sha256(keep_zip),
                search_path=str(d_folder), ms2_analyser='TIMS', acquisition=dict(flag='timsTOF DDA-PASEF or DIA (not read here)'))


def convert(source: Path, spectra: Path, record: dict) -> dict:
    """Centroided mzML.gz for one Thermo RAW (deleted afterwards), or an author mzML kept as deposited."""
    progress(f'convert {source.name}')
    if file_kind(source.name) == 'raw':
        # Plain mzML + gzip (-f 1 -g): with an indexed mzML (-f 2) and -g, ThermoRawFileParser 2.0.0.dev reopens an
        # uncompressed file to write the index and fails; an index has no use inside a gzip stream anyway.
        subprocess.run([str(BIN / 'thermorawfileparser'), '-i', str(source), '-o', str(spectra), '-f', '1', '-g',
                        '-m', '0', '-l', '1'], check=True, stdout=subprocess.DEVNULL,
                       # 2026-12-05: a 0.8 GB RAW spun 7 h at 100 % CPU; cap one file at 2 h + 1 h per GB
                       timeout=7200 + 3600 * source.stat().st_size / 1e9)
        mzml = spectra / (source.stem + '.mzML.gz')
        if not mzml.exists():
            raise RuntimeError(f'{source.name}: no mzML written')
        meta = spectra / f'{source.stem}-metadata.json'
        record = dict(record, conversion='ThermoRawFileParser centroided MS1+MS2', metadata=meta.name,
                      metadata_sha256=sha256(meta) if meta.exists() else None)
    else:
        stem = source.name[:-len('.gz')] if source.name.lower().endswith('.gz') else source.name
        mzml = spectra / (stem[:-len('.mzml')] + '.mzML.gz')
        if source.name.lower().endswith('.gz'):
            shutil.copyfile(source, mzml)
        else:
            with source.open('rb') as src, gzip.open(mzml, 'wb') as dst:
                shutil.copyfileobj(src, dst, 1 << 22)
        record = dict(record, conversion='author-deposited mzML kept as deposited (peak picking as submitted)')
    try:
        analyser = ms2_analyser(mzml)
    except ValueError:
        analyser = None
    source.unlink()                                    # spectra and checksums kept; the instrument file is not
    return dict(record, mzml=mzml.name, mzml_bytes=mzml.stat().st_size, mzml_sha256=sha256(mzml),
                ms2_analyser=analyser, acquisition=acquisition(mzml))


def sage_config(mzmls: list[Path], analyser: str, out: Path) -> dict:
    fragment = {'da': [-0.5, 0.5]} if analyser == 'ITMS' else {'ppm': [-20.0, 20.0]}
    return {
        'database': {'fasta': str(FASTA), 'generate_decoys': True, 'decoy_tag': 'rev_',
                     'enzyme': {'missed_cleavages': 2, 'min_len': 7, 'max_len': 50, 'cleave_at': 'KR', 'restrict': 'P'},
                     'static_mods': {'C': 57.021464},
                     'variable_mods': {'M': [15.994915], '[': [42.010565]}, 'max_variable_mods': 2},
        'precursor_tol': {'ppm': [-15.0, 15.0]} if analyser == 'TIMS' else {'ppm': [-10.0, 10.0]},
        'fragment_tol': fragment, 'isotope_errors': [0, 2],
        'deisotope': analyser == 'FTMS', 'min_peaks': 15, 'max_peaks': 150,
        # timsrust in this Sage reads MS2 only, so timsTOF runs get identifications without MS1 label-free quantities.
        'quant': {'lfq': analyser != 'TIMS'}, 'predict_rt': True, 'wide_window': False,
        'output_directory': str(out), 'mzml_paths': [str(p) for p in mzmls],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('project')
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--fasta', type=Path, default=None, help='protein database (default: the Toxoplasma one)')
    args = parser.parse_args()
    global FASTA
    if args.fasta:
        if not args.fasta.exists():
            raise FileNotFoundError(args.fasta)
        FASTA = args.fasta
    project = args.project
    out = OUT / project
    if (out / 'done.json').exists() or (out / 'unsupported.json').exists():
        print(json.dumps(dict(project=project, status='already handled'))); return
    if stall_exits(project) >= STALL_CAP:
        hold(project, f'{time.strftime("%Y-%m-%d %H:%M")}: stopped by the stall watchdog {STALL_CAP} times '
                      f'(exit {STALL_EXIT}, no progress for {STALL_LIMIT_S} s); held, needs a look before a retry.')
        print(json.dumps(dict(project=project, status=f'held after {STALL_CAP} watchdog exits')), flush=True); return
    start_watchdog(project)
    files = raw_files(project)
    if not files:
        raise ValueError(f'{project}: no RAW files in the PRIDE plan')
    # Single files a reader cannot read, left out with their reason (processing_audit/ms_uniform_file_exclusions.json,
    # {project: {filename: reason}}). 2026-11-29: one PXD052656 TIMS run crashes Sage 0.14.6 and 0.15.0-beta.2
    # alike although its archive is intact, so the project runs on its other files instead of not at all.
    exclusions_path = NAS / 'processing_audit' / 'ms_uniform_file_exclusions.json'
    excluded = json.loads(exclusions_path.read_text()).get(project, {}) if exclusions_path.exists() else {}
    if excluded:
        files = [f for f in files if f['filename'] not in excluded]
        print(json.dumps(dict(project=project, excluded_files=excluded)), flush=True)
    scratch = SCRATCH / project
    shutil.rmtree(scratch, ignore_errors=True); scratch.mkdir(parents=True)
    spectra = out / 'spectra'; spectra.mkdir(parents=True, exist_ok=True)
    started = time.time(); receipts = []; unsupported = []; working = []
    usable = [f for f in files if file_kind(f['filename']) != 'unsupported']
    unsupported += [dict(file=f['filename'], bytes=int(f.get('declared_bytes') or 0),
                         reason='SCIEX wiff or other format without a Linux converter (ProteoWizard needs Windows, Wine or Docker)')
                    for f in files if file_kind(f['filename']) == 'unsupported']
    # One file at a time over six ranged connections: PRIDE refused two whole projects on 2026-11-04 when two
    # files were in flight at six connections each, and a single file at six measured as fast anyway.
    if usable:
        fastest_transport(usable[0]['url'])
    from concurrent.futures import ThreadPoolExecutor, TimeoutError as FutureTimeout
    progress('download')
    with ThreadPoolExecutor(max_workers=FILES_AT_ONCE) as pool:
        # .result() re-raises the first failure, exactly as the one-at-a-time loop did.
        jobs = [(f, pool.submit(fetch, f['url'], scratch / f['filename'], int(f.get('declared_bytes') or 0)))
                for f in usable]
        failed = []
        bound = (len(RETRY_WAITS) + 1) * download_deadline(max(int(f.get('declared_bytes') or 0) for f in usable)) + sum(RETRY_WAITS) + 600
        try:
            for f, job in jobs:
                try:
                    job.result(timeout=bound)
                except (DownloadTimeout, FutureTimeout) as error:    # one stalled file must not sink the project
                    unsupported.append(dict(file=f['filename'], bytes=int(f.get('declared_bytes') or 0),
                                            reason=f'download failed: {error}'))
                    (scratch / (f['filename'] + '.part')).unlink(missing_ok=True)
                    failed.append(f)
        except BaseException:
            # Leaving the with-block waits for every queued download; on an unexpected error drop the queued ones.
            pool.shutdown(wait=False, cancel_futures=True)
            raise
    usable = [f for f in usable if f not in failed]
    for f in usable:
        progress(f'process {f["filename"]}')
        source = scratch / f['filename']
        if not source.exists():
            # 2026-12-19: a file removed or never written between conversion and hashing used to kill the whole
            # project here (MSV000100157). Record it and carry on, so the rest of the project still lands.
            unsupported.append(dict(file=f['filename'], bytes=0,
                                    reason='the file was gone from the scratch folder before it was hashed'))
            continue
        base = dict(source=f['filename'], url=f['url'], source_bytes=source.stat().st_size, source_sha256=sha256(source))
        if file_kind(f['filename']) == 'bruker':
            kept = spectra / source.name
            shutil.move(str(source), kept)              # the zipped .d is the stored spectra
            unpacked = scratch / (source.name + '_unpacked'); unpack(kept, unpacked)
            folders = sorted(p for p in unpacked.rglob('*.d') if (p / 'analysis.tdf').exists())
            if not folders:                             # e.g. older Bruker .baf data: kept, not searched
                unsupported.append(dict(file=f['filename'], bytes=base['source_bytes'],
                                        reason='Bruker .d without analysis.tdf (not timsTOF); zip kept, not searched'))
            for d_folder in folders:
                receipts.append(bruker(d_folder, spectra, base, keep_zip=kept))
            working.append(unpacked)
        elif file_kind(f['filename']) == 'archive':
            unpacked = scratch / (source.name + '_unpacked')
            note = unpack(source, unpacked)
            if note:
                unsupported.append(dict(file=f['filename'], bytes=base['source_bytes'], reason=note))
            source.unlink()
            members = sorted(p for p in unpacked.rglob('*') if p.is_file() and file_kind(p.name) in ('raw', 'mzml'))
            folders = sorted(p for p in unpacked.rglob('*.d') if (p / 'analysis.tdf').exists())
            if not members and not folders:
                unsupported.append(dict(file=f['filename'], bytes=base['source_bytes'],
                                        reason='archive holds no Thermo RAW, mzML or Bruker .d'))
            for member in members:
                receipts.append(convert(member, spectra, dict(base, archive_member=str(member.relative_to(unpacked)))))
            for d_folder in folders:
                receipts.append(bruker(d_folder, spectra, dict(base, archive_member=str(d_folder.relative_to(unpacked)))))
            if folders:
                working.append(unpacked)                # searched in place, removed after the search
            else:
                shutil.rmtree(unpacked, ignore_errors=True)
        else:
            try:
                receipts.append(convert(source, spectra, base))
            except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:   # one unreadable deposit must not sink the project
                why = (f'conversion timed out after {int(error.timeout)} s' if isinstance(error, subprocess.TimeoutExpired)
                       else f'conversion failed (exit {error.returncode})')
                unsupported.append(dict(file=f['filename'], bytes=base['source_bytes'],
                                        reason=f'{why}; RAW as deposited not readable'))
                for partial in spectra.glob(source.stem + '*'):
                    partial.unlink()
                source.unlink(missing_ok=True)
    if not receipts:
        (out / 'unsupported.json').write_text(json.dumps(dict(project=project, unsupported=unsupported,
            note='No spectra this pipeline can convert; kept as a recorded gap.'), indent=2) + '\n')
        shutil.rmtree(scratch, ignore_errors=True)
        print(json.dumps(dict(project=project, status='unsupported formats only', files=len(unsupported)))); return
    groups = {}
    for r in receipts:
        if r['ms2_analyser'] is None:
            unsupported.append(dict(file=r['mzml'], reason='MS2 analyser not determined from filter strings; spectra kept, not searched'))
            continue
        groups.setdefault(r['ms2_analyser'], []).append(Path(r['search_path']) if 'search_path' in r else spectra / r['mzml'])
    searches = []
    for analyser, mzmls in sorted(groups.items()):
        target = out / f'sage_{analyser}'
        target.mkdir(exist_ok=True)
        config = sage_config(mzmls, analyser, target)
        (target / 'config.json').write_text(json.dumps(config, indent=2) + '\n')
        # Sage holds a whole batch of runs' spectra in memory; very large runs go one at a time.
        # A timsTOF run is a .d DIRECTORY, not a file, so `is_file()` reported 0 bytes for every run of
        # such a project: `largest` came out 0, the batch stayed 4, and Sage loaded four ~1.6 GB runs at
        # once and was OOM-killed. PXD045018 looped on that for 15 hours (restart counter 20) on
        # 2026-11-09, finishing nothing. Measure a directory by what it contains.
        def _run_bytes(path):
            if path.is_file():
                return path.stat().st_size
            return sum(f.stat().st_size for f in path.rglob('*') if f.is_file())
        largest = max((_run_bytes(p) for p in mzmls), default=0)
        batch = '1' if largest > 400e6 else '4'
        progress(f'search {analyser} ({len(mzmls)} runs)')
        subprocess.run([str(BIN / 'sage'), '--batch-size', batch, str(target / 'config.json')], check=True,
                       env={'RAYON_NUM_THREADS': str(args.threads), 'PATH': '/usr/bin:/bin'})
        outputs = {p.name: dict(bytes=p.stat().st_size, sha256=sha256(p)) for p in target.iterdir() if p.is_file()}
        searches.append(dict(analyser=analyser, runs=[p.name for p in mzmls], outputs=outputs))
    for folder in working:
        shutil.rmtree(folder, ignore_errors=True)
    shutil.rmtree(scratch, ignore_errors=True)
    record = dict(project=project, runs=receipts, searches=searches, unsupported=unsupported,
                  fasta=str(FASTA), fasta_sha256=sha256(FASTA),
                  tools=dict(thermorawfileparser=subprocess.run([str(BIN / 'thermorawfileparser'), '--version'],
                                                                capture_output=True, text=True).stdout.strip(),
                             sage=subprocess.run([str(BIN / 'sage'), '--version'], capture_output=True, text=True).stdout.strip()),
                  kept='centroided MS1+MS2 mzML.gz per run (all scans), or the zipped timsTOF .d; instrument metadata JSON; Sage PSM table, LFQ table, parameters; checksums',
                  raw_kept=False, seconds=round(time.time() - started),
                  source_sha256=sha256(Path(__file__)))
    (out / 'done.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(dict(project=project, runs=len(receipts), searches=[s['analyser'] for s in searches],
                          raw_gb=round(sum({r['source']: r['source_bytes'] for r in receipts}.values()) / 1e9, 2),
                          mzml_gb=round(sum(r.get('mzml_bytes', r.get('stored_bytes', 0)) for r in receipts) / 1e9, 2), seconds=record['seconds'])))


if __name__ == '__main__':
    main()
