#!/usr/bin/env python3
"""Quantify AB SOLiD colour-space RNA-seq runs, so they join the same gene x run matrices as the salmon runs.

Einar 2026-12-10: "Install the software for reading and analyzing the AB SOLiD colour space reads. We want to
include all datasets we can." k-mer quantifiers (salmon, kallisto) cannot read colour space ("T0123..."); a
colour-space aligner can. The route:

  * reads: the ENA FASTQ when it is colour space (SRA serves SOLiD runs as primer base + colours), or -- when
    ENA holds only a base-space conversion -- the colour reads kept in the CS:Z tags of the submitter's BAM
    (PRJEB7935: SHRiMP2 gmapper-cs alignments; the ENA FASTQ made from it has every quality at 0);
  * index: bowtie 1.1.2 (the last bowtie with colour-space `-C` support) built in colour space from EXACTLY the
    transcript set the salmon/kallisto index of the same reference holds (the cDNA, plus the host cDNA + ncRNA
    for a competitive build), so every transcript id maps through the same tx2gene.tsv;
  * alignment: `bowtie -C -k 1 --best` (one best alignment per read; ties broken at random, as salmon's EM would
    split them); the mates of a paired run are aligned as single reads and both counted;
  * counting: subread featureCounts with one SAF feature per transcript;
  * TPM: count / effective length, closed to 1e6 -- effective length as salmon computes it for single reads
    (transcript length minus the mean of the fragment-length distribution truncated at that length, + 1;
    salmon's default distribution, mean 250, sd 25).

Outputs per run and reference: rnaseq/<study>/<run>/colourspace_<ref>/quant.sf.gz with salmon's quant.sf columns
(Name, Length, EffectiveLength, TPM, NumReads) and featureCounts' summary beside it; the run's done.json says
`"quantifier": "colour-space"` and names the aligner. The snapshot builder and the queue supervisor read
these tables for such runs in place of salmon_<ref> / kallisto_<ref>.

Tools come from the separate `parascape-solid` environment (envs/parascape-solid.yml). Standard library only, so
the RNA worker (scripts/omics_quant.py) can import it under any Python.

    python colour_space_quant.py index ME49 ME49_host ...         # colour-space indexes into references/<ref>/bowtie1_cs
    python colour_space_quant.py run --plan PLAN SRR1542919 ...    # quantify planned runs (resumable: done.json)
"""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import urllib.request

NAS = os.environ.get("PARASCAPE_OMICS", "/nas_mnt/carruthers/Einar/parascape_omics")
SOLID_BIN = os.environ.get("PARASCAPE_SOLID_BIN", os.path.expanduser("~/anaconda3/envs/parascape-solid/bin"))
SCRATCH = os.environ.get("PARASCAPE_SOLID_SCRATCH", "/media/carruthers/mnt2/parascape/solid_scratch")
LOCKS = os.environ.get("PARASCAPE_SOLID_LOCKS", os.path.expanduser("~/.cache/parascape-colourspace/locks"))
THREADS = int(os.environ.get("PARASCAPE_THREADS", "8"))
RUNTIME_SOURCE_SHA256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

QUANTIFIER = "colour-space"
INDEX_DIR = "bowtie1_cs"
OUT_PREFIX = "colourspace_"
COLOUR_SPACE_FILE = "colour_space.json"
SALMON_HEADER = "Name\tLength\tEffectiveLength\tTPM\tNumReads"
#: salmon's default fragment-length distribution, used for single reads (salmon --fldMean / --fldSD defaults).
FLD_MEAN, FLD_SD, FLD_MAX = 250.0, 25.0, 1000
#: bowtie settings: colour space, one best alignment per read; a 22-colour seed with at most 2 mismatches and at
#: most 180 summed colour quality at mismatches over the whole read. Calibrated 2026-12-10 on 200,000 reads of
#: SRR1542919 against ME49 and against the same transcripts with their bases shuffled (a reference no real read
#: comes from): bowtie's defaults (-n 2 -l 28 -e 70) aligned 21.9 %, losing most reads to the error-prone 3' colours;
#: -n 2 -l 22 -e 180 aligned 40.8 % with 0.05 % to the shuffled reference (0.13 % of what it aligns); looser
#: settings aligned more but also more to the shuffled one (-n 3 -l 20 -e 200: 45.2 % / 0.66 %;
#: -e 1000: 56.1 % / 9.7 %).
BOWTIE_ARGS = ["-C", "-k", "1", "--best", "-n", "2", "-l", "22", "-e", "180"]
#: A colour-space read: primer base, then colours (0-3; '.' for a missing call).
_COLOUR = re.compile(r"^[ACGTN][0-3.]{10,}$")
#: Quality given to colours that come without one (the CS:Z tag of a submitted BAM has no CQ here): Q20.
DEFAULT_QUAL = "5"


def log(msg: str) -> None:
    print(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} colour-space: {msg}", flush=True)


def tool(name: str) -> str:
    return os.path.join(SOLID_BIN, name)


def available() -> bool:
    """Whether the colour-space tools are installed (the parascape-solid environment)."""
    return all(os.access(tool(t), os.X_OK) for t in ("bowtie", "bowtie-build", "samtools", "featureCounts"))


def versions() -> dict:
    def first(cmd):
        out = subprocess.run(cmd, capture_output=True, text=True)
        text = (out.stdout or out.stderr).strip().splitlines()
        return next((line.strip() for line in text if line.strip()), "")
    bowtie = first([tool("bowtie"), "--version"]).replace(tool("bowtie"), "bowtie").strip()
    return {"bowtie": re.sub(r"^.*?(bowtie)", r"\1", bowtie),
            "samtools": first([tool("samtools"), "--version"]),
            "featureCounts": first([tool("featureCounts"), "-v"])}


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def save(path, obj) -> None:
    """Write JSON atomically."""
    path = Path(path)
    tmp = path.with_name(path.name + f".tmp-{os.getpid()}")
    tmp.write_text(json.dumps(obj, indent=2) + "\n")
    os.replace(tmp, path)


# --------------------------------------------------------------------------- references
def target_fastas(ref: str, nas: str = NAS) -> list:
    """The transcript FASTA files of one reference, in the order its salmon/kallisto index was built from.

    Parasite-only (ME49, GT1, VEG, Pf3D7, ...): its cDNA. Competitive (ME49_host, GT1_host, Pf3D7_host, ...): the
    parasite's cDNA, then the host cDNA + ncRNA files, found in the reference's folder or in ME49_host/ (where
    the shared Ensembl host files were fetched once). The id set is checked against tx2gene.tsv by the caller.
    """
    root = Path(nas) / "references"
    d = root / ref
    meta = json.loads((d / "reference.json").read_text())
    if meta.get("cdna_url"):
        return [d / os.path.basename(meta["cdna_url"])]
    if meta.get("parasite"):
        head = ref.split("_", 1)[0]
        parasite_dir = root / head if (root / head).is_dir() else root / "ME49"
        files = [parasite_dir / os.path.basename(meta["parasite"])]
        for host in meta.get("host", []):
            name = os.path.basename(host)
            files.append(next((p for p in (d / name, root / "ME49_host" / name) if p.exists()), d / name))
        return files
    found = sorted(d.glob("*.cdna.all.fa.gz")) + sorted(d.glob("*.ncrna.fa.gz"))
    if not found:
        raise FileNotFoundError(f"{ref}: no transcript FASTA named in reference.json or found in {d}")
    return found


def index_prefix(ref: str, nas: str = NAS) -> Path:
    return Path(nas) / "references" / ref / INDEX_DIR / ref


def index_ready(ref: str, nas: str = NAS) -> bool:
    return (Path(nas) / "references" / ref / INDEX_DIR / "build.json").exists()


def build_index(ref: str, nas: str = NAS, scratch: str = SCRATCH, threads: int = THREADS) -> Path:
    """Build the colour-space bowtie index of one reference (resumable: build.json marks it complete)."""
    out = Path(nas) / "references" / ref / INDEX_DIR
    if index_ready(ref, nas):
        return out / ref
    work = Path(scratch) / "index" / ref
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    fasta = work / f"{ref}.targets.fa"
    lengths, sources = {}, {}
    with open(fasta, "w") as fa:
        for part in target_fastas(ref, nas):
            sources[part.name] = sha256(part)
            name, size = None, 0
            with gzip.open(part, "rt") as fh:
                for line in fh:
                    if line.startswith(">"):
                        if name is not None:
                            lengths[name] = size
                        name, size = line[1:].split()[0], 0
                        fa.write(f">{name}\n")
                    else:
                        size += len(line.strip())
                        fa.write(line)
            if name is not None:
                lengths[name] = size
    t2g = Path(nas) / "references" / ref / "tx2gene.tsv"
    if t2g.exists():
        known = {line.split("\t", 1)[0] for line in t2g.read_text().splitlines() if line}
        if known != set(lengths):
            raise ValueError(f"{ref}: transcript ids differ from tx2gene.tsv "
                             f"({len(set(lengths) - known)} extra, {len(known - set(lengths))} missing)")
    log(f"{ref}: building the colour-space index over {len(lengths):,} transcripts")
    started = time.time()
    # --packed (2-bit text) and --bmaxdivn 32 (suffix blocks of 1/32 of the text): slower than bowtie's defaults
    # but small enough to schedule. Unpacked, the 2.6 Gbp ME49_host text was OOM-killed under a 3 GB cap.
    BUILD_ARGS = ["-C", "-q", "--packed", "--bmaxdivn", "32"]
    cmd = [tool("bowtie-build"), *BUILD_ARGS, str(fasta), str(work / ref)]
    subprocess.run(cmd, check=True)
    with open(work / "lengths.tsv", "w") as fh:
        for name, size in lengths.items():
            fh.write(f"{name}\t{size}\n")
    with open(work / "targets.saf", "w") as fh:
        fh.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for name, size in lengths.items():
            fh.write(f"{name}\t{name}\t1\t{max(size, 1)}\t+\n")
    fasta.unlink()
    tmp = out.with_name(out.name + ".partial")
    shutil.rmtree(tmp, ignore_errors=True)
    shutil.copytree(work, tmp)
    shutil.rmtree(out, ignore_errors=True)
    os.replace(tmp, out)
    save(out / "build.json", {"reference": ref, "index": f"{INDEX_DIR}/{ref}", "colour_space": True,
                              "command": " ".join(["bowtie-build", *BUILD_ARGS, "<targets.fa>", ref]),
                              "transcripts": len(lengths), "sources_sha256": sources,
                              "tx2gene_sha256": sha256(t2g) if t2g.exists() else None,
                              "tools": versions(), "minutes": round((time.time() - started) / 60, 1),
                              "built": time.strftime("%Y-%m-%dT%H:%M:%S")})
    shutil.rmtree(work, ignore_errors=True)
    log(f"{ref}: colour-space index built")
    return out / ref


def read_lengths(ref: str, nas: str = NAS) -> dict:
    path = Path(nas) / "references" / ref / INDEX_DIR / "lengths.tsv"
    return {a: int(b) for a, b in (line.split("\t") for line in path.read_text().splitlines() if line)}


# --------------------------------------------------------------------------- TPM, as salmon writes it
def _fld_tables(mean: float = FLD_MEAN, sd: float = FLD_SD, top: int = FLD_MAX):
    """Cumulative weight and weighted length of the fragment-length distribution over 1..top."""
    w, fw = [0.0], [0.0]
    for f in range(1, top + 1):
        p = math.exp(-0.5 * ((f - mean) / sd) ** 2)
        w.append(w[-1] + p)
        fw.append(fw[-1] + p * f)
    return w, fw


_FLD = _fld_tables()


def effective_length(length: int) -> float:
    """salmon's effective length of a transcript for single reads: length - E[fragment | fragment <= length] + 1;
    the transcript length itself when that is below 1 (salmon does the same)."""
    w, fw = _FLD
    k = min(int(length), FLD_MAX)
    if k < 1 or w[k] <= 0:
        return float(max(length, 1))
    eff = length - fw[k] / w[k] + 1.0
    return eff if eff >= 1.0 else float(max(length, 1))


def quant_table(counts: dict, lengths: dict) -> list:
    """Rows (name, length, effective length, TPM, reads) for every transcript of the reference."""
    eff = {name: effective_length(size) for name, size in lengths.items()}
    rate = {name: counts.get(name, 0.0) / eff[name] for name in lengths}
    total = sum(rate.values())
    return [(name, lengths[name], eff[name], (rate[name] / total * 1e6) if total else 0.0, float(counts.get(name, 0)))
            for name in lengths]


def write_quant(rows: list, path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".partial")
    with gzip.open(tmp, "wt") as fh:
        fh.write(SALMON_HEADER + "\n")
        for name, length, eff, tpm, reads in rows:
            fh.write(f"{name}\t{length}\t{eff:.3f}\t{tpm:.6f}\t{reads:.3f}\n")
    os.replace(tmp, path)


# --------------------------------------------------------------------------- reads
def colour_record(seq: str) -> bool:
    return bool(_COLOUR.match(seq.strip()))


def _get(url: str, headers: dict | None = None, tries: int = 6) -> bytes:
    """GET with retries (ENA refuses connections now and then)."""
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers or {}), timeout=120) as resp:
                return resp.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(30 * (attempt + 1))


def sniff(url: str, records: int = 200) -> str:
    """'colour' or 'base' for the first reads of a (gzipped) FASTQ on ENA."""
    import zlib
    bare = re.sub(r"^[a-z]+://", "", url)
    text = ""
    for attempt in range(6):                          # first 2 MB; HTTPS and FTP alternately (see download)
        source = ("https://" if attempt % 2 == 0 else "ftp://") + bare
        got = subprocess.run(["curl", "-sS", "-L", "-r", "0-2000000", source], capture_output=True)
        raw = got.stdout if got.returncode == 0 else b""
        # curl can return 0 with a body that is not the file: an HTML or FTP error page, or a
        # truncated start. Decompressing that raised zlib "incorrect header check" and killed the
        # run (six SOLiD runs, 2026-12-28). The body is checked here instead, and a bad one is
        # another attempt rather than a crash. A few ENA submitted files are not compressed at
        # all, so plain text is accepted as it stands.
        if raw[:2] == b"\x1f\x8b":
            try:
                text = zlib.decompressobj(31).decompress(raw).decode("ascii", "replace")
            except zlib.error:
                text = ""
        elif raw[:1] == b"@":
            text = raw.decode("ascii", "replace")
        if text:
            break
        time.sleep(20 * (attempt + 1))
    if not text:
        raise RuntimeError(f"could not read the first reads of {bare}")
    seqs = text.split("\n")[1::4][:records]
    seqs = [s for s in seqs if s]
    if not seqs:
        raise ValueError(f"no reads read from {url}")
    return "colour" if sum(colour_record(s) for s in seqs) > 0.9 * len(seqs) else "base"


def ena_submitted(run: str) -> list:
    url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&fields=submitted_ftp,submitted_format"
           f"&accession={run}")
    lines = _get(url).decode().strip().splitlines()
    if len(lines) < 2:
        return []
    head = lines[0].split("\t")
    row = dict(zip(head, lines[1].split("\t")))
    return [f for f in row.get("submitted_ftp", "").split(";") if f]


def download(url: str, dest: Path, md5: str | None = None, tries: int = 8) -> Path:
    """curl with resume; the MD5 is checked when ENA gives one."""
    bare = re.sub(r"^[a-z]+://", "", url)
    if md5 and dest.exists() and _md5(dest) == md5:
        return dest                                   # complete from an earlier attempt
    # ENA closes a large transfer part way through ("transfer closed with N bytes remaining"),
    # over and over: three SOLiD runs used up a fixed eight attempts that way and were recorded as
    # failures although every attempt had brought the file closer (2026-12-28). An attempt that
    # made the file grow does not count against the limit, so a download gives up only when it
    # stops making progress; `attempts` caps the total so a truly dead URL still ends.
    # A file resumed on top of a part left by an earlier chain can end up with the wrong bytes:
    # two SOLiD runs downloaded for three hours each and then failed the MD5 (2026-12-29). The
    # mismatch deletes the file, so the second round starts from nothing and settles whether the
    # bytes or the resume were at fault.
    for rebuild in range(2):
        stalled, attempt, attempts = 0, 0, 200
        while stalled < tries and attempt < attempts:
            # ENA refuses HTTPS connections now and then while FTP still answers: alternate them.
            source = ("https://" if attempt % 2 == 0 else "ftp://") + bare
            before = dest.stat().st_size if dest.exists() else 0
            rc = subprocess.run(["curl", "-sS", "-L", "--fail", "-C", "-", "--retry", "5",
                                 "--retry-connrefused", "-o", str(dest), source]).returncode
            attempt += 1
            if rc == 0:
                break
            if rc == 33:                              # range not satisfiable: restart from scratch
                dest.unlink(missing_ok=True)
            after = dest.stat().st_size if dest.exists() else 0
            stalled = 0 if after > before else stalled + 1
            time.sleep(30 * (stalled + 1))
        else:
            raise RuntimeError(f"download failed: {bare}")
        if not md5 or _md5(dest) == md5:
            return dest
        print(f"MD5 mismatch on {bare}; downloading it again from nothing", flush=True)
        dest.unlink(missing_ok=True)
    raise RuntimeError(f"MD5 mismatch: {bare}")


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ready_as_is(path: Path, records: int = 20000) -> bool:
    """Whether a colour FASTQ can go to bowtie unchanged: its first reads are colour reads with one quality per
    character (as ENA serves SOLiD 4 runs). Then the slow per-read rewrite is skipped."""
    with gzip.open(path, "rt") as fh:
        for _ in range(records):
            head = fh.readline()
            if not head:
                break
            seq, _plus, qual = fh.readline().strip(), fh.readline(), fh.readline().strip()
            if not head.startswith("@") or not colour_record(seq) or len(qual) != len(seq):
                return False
    return True


def normalise_colour_fastq(src: Path, dest: Path) -> dict:
    """Copy a colour FASTQ, keeping colour reads only and giving every read a quality per colour + primer."""
    kept = dropped = 0
    with gzip.open(src, "rt") as fh, gzip.open(dest, "wt", compresslevel=1) as out:
        while True:
            head = fh.readline()
            if not head:
                break
            seq, _, qual = fh.readline().strip(), fh.readline(), fh.readline().strip()
            if not colour_record(seq):
                dropped += 1
                continue
            if len(qual) != len(seq):
                qual = ("!" + qual) if len(qual) == len(seq) - 1 else DEFAULT_QUAL * len(seq)
            out.write(f"@{head[1:].split()[0]}\n{seq}\n+\n{qual}\n")
            kept += 1
    return {"reads": kept, "dropped_not_colour": dropped}


def colour_reads_from_bam(bam: Path, work: Path, threads: int = THREADS) -> tuple:
    """The original colour reads of a submitted SOLiD BAM (CS:Z tags), one per read and mate, as FASTQ files.

    The BAM may hold several alignments of one read; `samtools collate` groups them by name with bounded memory
    and the first record of each (name, mate) is kept. Mate 1 and mate 2 go to separate files.
    """
    outs = [work / "mate1.cs.fq.gz", work / "mate2.cs.fq.gz"]
    stats = {"records": 0, "reads": [0, 0], "no_cs_tag": 0}
    collate = subprocess.Popen(
        f"{shlex_join([tool('samtools'), 'collate', '-O', '-u', '-@', str(max(1, threads // 2)), str(bam), str(work / 'collate')])}"
        f" | {shlex_join([tool('samtools'), 'view', '-@', '2', '-'])}",
        shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    handles = [gzip.open(p, "wt", compresslevel=1) for p in outs]
    seen_name, seen = None, set()
    try:
        for line in collate.stdout:
            stats["records"] += 1
            f = line.rstrip("\n").split("\t")
            name, flag = f[0], int(f[1])
            mate = 1 if flag & 0x80 else 0
            if name != seen_name:
                seen_name, seen = name, set()
            if mate in seen:
                continue
            cs = next((t[5:] for t in f[11:] if t.startswith("CS:Z:")), None)
            if not cs:
                stats["no_cs_tag"] += 1
                continue
            cq = next((t[5:] for t in f[11:] if t.startswith("CQ:Z:")), None)
            qual = ("!" + cq) if cq and len(cq) == len(cs) - 1 else DEFAULT_QUAL * len(cs)
            seen.add(mate)
            handles[mate].write(f"@{name}\n{cs}\n+\n{qual}\n")
            stats["reads"][mate] += 1
    finally:
        for h in handles:
            h.close()
    if collate.wait() != 0:
        raise RuntimeError(f"samtools collate/view failed on {bam}")
    files = [p for p, n in zip(outs, stats["reads"]) if n]
    return files, stats


def shlex_join(parts) -> str:
    import shlex
    return " ".join(shlex.quote(str(p)) for p in parts)


def fetch_colour_reads(r: dict, work: Path, threads: int = THREADS) -> tuple:
    """Local colour-space FASTQ files of one planned run, and where they came from."""
    urls = [u for u in str(r.get("fastq_ftp", "")).split(";") if u]
    md5s = [m for m in str(r.get("fastq_md5", "")).split(";")]
    if urls and sniff("https://" + urls[0]) == "colour":
        files, stats = [], []
        for i, url in enumerate(urls):
            raw = download(url, work / f"raw_{i}.fastq.gz", md5s[i] if i < len(md5s) and md5s[i] else None)
            if ready_as_is(raw):
                stats.append({"as_served": True})
                files.append(raw)
                continue
            dest = work / f"reads_{i}.cs.fq.gz"
            stats.append(normalise_colour_fastq(raw, dest))
            raw.unlink()
            files.append(dest)
        return files, {"source": "ENA FASTQ (colour space)", "urls": urls, "reads": stats}
    bams = [u for u in ena_submitted(r["run_accession"]) if u.endswith(".bam")]
    if not bams:
        raise RuntimeError(f"{r['run_accession']}: ENA FASTQ is base space and no submitted BAM holds the colour reads")
    bam = download(bams[0], work / "submitted.bam")
    files, stats = colour_reads_from_bam(bam, work, threads)
    bam.unlink()
    if not files:
        raise RuntimeError(f"{r['run_accession']}: the submitted BAM has no CS:Z colour reads")
    return files, {"source": "submitted BAM, CS:Z colour reads (ENA FASTQ is a base-space conversion without "
                             "qualities)", "urls": bams, "reads": stats,
                   "note": "reads as the submitter deposited them in the BAM (aligned and unaligned records; "
                           "ERR2194456 holds 97.3 M aligned and 69.6 M unaligned records)"}


# --------------------------------------------------------------------------- align + count
def align_count(ref: str, reads: list, work: Path, threads: int = THREADS, nas: str = NAS) -> tuple:
    """bowtie -C each read file against one reference, featureCounts per transcript; counts and mapping stats."""
    prefix = index_prefix(ref, nas)
    saf = prefix.parent / "targets.saf"
    counts, mapping = {}, []
    for i, fq in enumerate(reads):
        bam = work / f"{ref}_{i}.bam"
        cmd = (f"{shlex_join([tool('pigz'), '-dc', '-p', '2', fq])} | "
               f"{shlex_join([tool('bowtie'), *BOWTIE_ARGS, '-p', str(threads), '-S', '--sam-nohead', str(prefix), '-'])}"
               f" 2> {shlex_join([work / f'{ref}_{i}.bowtie.log'])} | "
               f"{shlex_join([tool('samtools'), 'view', '-b', '-1', '-F', '4', '-t', str(prefix.parent / 'lengths.tsv'), '-o', bam, '-'])}")
        subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)
        text = (work / f"{ref}_{i}.bowtie.log").read_text()
        processed = int(re.search(r"reads processed: (\d+)", text).group(1))
        aligned = int(re.search(r"at least one reported alignment: (\d+)", text).group(1))
        fc = work / f"{ref}_{i}.fc"
        subprocess.run([tool("featureCounts"), "-F", "SAF", "-a", str(saf), "-T", str(min(threads, 16)),
                        "-s", "0", "--read2pos", "5", "-o", str(fc), str(bam)],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        assigned = 0
        with open(fc) as fh:
            for line in fh:
                if line.startswith("#") or line.startswith("Geneid"):
                    continue
                f = line.rstrip("\n").split("\t")
                n = int(f[-1])
                if n:
                    counts[f[0]] = counts.get(f[0], 0) + n
                    assigned += n
        mapping.append({"file": i, "reads": processed, "aligned": aligned,
                        "rate": round(aligned / processed, 4) if processed else 0.0, "counted": assigned})
        shutil.copy(str(fc) + ".summary", work / f"{ref}_{i}.featureCounts.summary")
        bam.unlink()
    return counts, mapping


# --------------------------------------------------------------------------- one run
@contextlib.contextmanager
def run_lock(run: str):
    """Machine-local exclusive lock, so the RNA worker and a scheduled batch never quantify one run twice."""
    os.makedirs(LOCKS, exist_ok=True)
    with open(os.path.join(LOCKS, f"{run}.lock"), "w") as fh:
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RunBusy(run)
        fh.write(str(os.getpid()))
        fh.flush()
        yield


class RunBusy(RuntimeError):
    """Another process is quantifying this run."""


def mark_receipt(run_dir: Path, done: dict) -> None:
    """The worker's 'not quantified' colour_space.json becomes history: copied aside, then rewritten as quantified."""
    receipt = run_dir / COLOUR_SPACE_FILE
    if not receipt.exists():
        return
    old = json.loads(receipt.read_text())
    if old.get("status") == "quantified":
        return
    stamp = time.strftime("%Y%m%dT%H%M%S")
    shutil.copy2(receipt, run_dir / f"colour_space.not_quantified-{stamp}.json")
    save(receipt, {**{k: v for k, v in old.items() if k not in ("status", "reason", "recorded")},
                   "status": "quantified", "quantifier": QUANTIFIER, "aligner": done["colour_space_aligner"],
                   "receipt": "done.json", "quantified": done["finished"],
                   "history": [{"status": old.get("status"), "reason": old.get("reason"),
                                "recorded": old.get("recorded"),
                                "kept_as": f"colour_space.not_quantified-{stamp}.json"}]})


#: Downloads kept in a run's scratch folder when an attempt fails, so the next attempt resumes them.
KEEP_BETWEEN_ATTEMPTS = ("submitted.bam",)


def quantify_run(r: dict, run_dir, threads: int = THREADS, nas: str = NAS, scratch: str = SCRATCH,
                 build_missing: bool = True) -> dict:
    """Quantify one planned colour-space run against every reference it names; writes done.json last."""
    run_dir = Path(run_dir)
    if (run_dir / "done.json").exists():
        return json.loads((run_dir / "done.json").read_text())
    with run_lock(r["run_accession"]):
        if (run_dir / "done.json").exists():
            return json.loads((run_dir / "done.json").read_text())
        for ref in r["references"]:
            if not index_ready(ref, nas):
                if not build_missing:
                    raise RuntimeError(f"{ref}: no colour-space index")
                build_index(ref, nas, scratch, threads)
        work = Path(scratch) / "runs" / r["run_accession"]
        work.mkdir(parents=True, exist_ok=True)
        for leftover in work.iterdir():          # a failed attempt keeps its downloads (curl resumes them)
            if leftover.name not in KEEP_BETWEEN_ATTEMPTS and not leftover.name.startswith("raw_"):
                shutil.rmtree(leftover) if leftover.is_dir() else leftover.unlink()
        started = time.time()
        ok = False
        try:
            reads, source = fetch_colour_reads(r, work, threads)
            log(f"{r['run_accession']}: colour reads ready ({source['source']})")
            mapping = {}
            run_dir.mkdir(parents=True, exist_ok=True)
            for ref in r["references"]:
                counts, stats = align_count(ref, reads, work, threads, nas)
                total = sum(s["reads"] for s in stats)
                aligned = sum(s["aligned"] for s in stats)
                if not aligned:
                    raise RuntimeError(f"bowtie -C aligned 0 reads against {ref}")
                out = run_dir / f"{OUT_PREFIX}{ref}"
                out.mkdir(exist_ok=True)
                write_quant(quant_table(counts, read_lengths(ref, nas)), out / "quant.sf.gz")
                for i in range(len(stats)):
                    shutil.copy(work / f"{ref}_{i}.featureCounts.summary", out / f"featureCounts_{i}.summary")
                    shutil.copy(work / f"{ref}_{i}.bowtie.log", out / f"bowtie_{i}.log")
                mapping[ref] = {"reads": total, "aligned": aligned, "rate": round(aligned / total, 4),
                                "counted": sum(s["counted"] for s in stats), "per_file": stats}
                log(f"{r['run_accession']}: {ref} {aligned:,}/{total:,} aligned ({aligned / total:.1%})")
            tools = versions()
            now = time.strftime("%Y-%m-%dT%H:%M:%S")
            done = {**r, "quantifier": QUANTIFIER,
                    "colour_space_aligner": f"{tools['bowtie']} colour space ({' '.join(BOWTIE_ARGS)})",
                    "counter": f"{tools['featureCounts']} (SAF, one feature per transcript, -s 0)",
                    "samtools": tools["samtools"],
                    "tpm": (f"NumReads / effective length closed to 1e6; effective length as salmon computes it for "
                            f"single reads (fragment length mean {FLD_MEAN:g}, sd {FLD_SD:g})"),
                    "paired_mates": "aligned as single reads, both counted" if len(reads) == 2 else None,
                    "tables": {ref: f"{OUT_PREFIX}{ref}/quant.sf.gz" for ref in r["references"]},
                    "table_format": "salmon quant.sf columns (Name, Length, EffectiveLength, TPM, NumReads)",
                    "colour_space_source": source, "mapping": mapping,
                    "indexes": {ref: json.loads((index_prefix(ref, nas).parent / "build.json").read_text())["built"]
                                for ref in r["references"]},
                    "configured_threads": threads, "runtime_source_sha256": RUNTIME_SOURCE_SHA256,
                    "minutes": round((time.time() - started) / 60, 1),
                    "stages_done": [f"{OUT_PREFIX}{ref}" for ref in r["references"]], "stages_pending": [],
                    "finished": now}
            save(run_dir / "done.json", done)
            mark_receipt(run_dir, done)
            log(f"{r['run_accession']} ({r['study']}): quantified in colour space against {', '.join(r['references'])}")
            ok = True
            return done
        finally:
            if ok:
                shutil.rmtree(work, ignore_errors=True)


# --------------------------------------------------------------------------- CLI
def _plan_rows(plan: str) -> dict:
    with open(plan) as fh:
        return {row["run_accession"]: row for row in (json.loads(line) for line in fh if line.strip())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    ix = sub.add_parser("index", help="build colour-space indexes")
    ix.add_argument("refs", nargs="+")
    rn = sub.add_parser("run", help="quantify planned colour-space runs (skips runs with done.json)")
    rn.add_argument("--plan", required=True)
    rn.add_argument("runs", nargs="+")
    args = ap.parse_args(argv)
    if not available():
        raise SystemExit(f"colour-space tools missing in {SOLID_BIN} (build envs/parascape-solid.yml)")
    if args.cmd == "index":
        for ref in args.refs:
            build_index(ref)
        return 0
    rows = _plan_rows(args.plan)
    unknown = [r for r in args.runs if r not in rows]
    if unknown:
        raise SystemExit(f"not in the plan: {unknown}")
    for acc in args.runs:
        r = rows[acc]
        quantify_run(r, Path(NAS) / "rnaseq" / r["study"] / acc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
