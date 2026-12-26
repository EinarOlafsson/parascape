#!/usr/bin/env python3
"""Resolve the source files of a mass-spectrometry project hosted outside PRIDE.

ProteomeXchange gives every project a PXD accession, but the files themselves stay at the
repository that took the submission: iProX, jPOST or MassIVE. The uniform re-search reads its
file list from the PRIDE acquisition plan, so a project announced through ProteomeXchange and
held at a partner repository has no files to fetch and never enters the queue. Thirty-one
Toxoplasma projects sat in that state on 2026-12-26.

ProteomeXchange publishes the file list itself, in the dataset XML, so this script reads that
list rather than talking to each repository in its own dialect. For every accession it:

* reads ``GetDataset?ID=<accession>&outputMode=XML``;
* keeps the files whose name ends in an instrument format the search can read;
* asks the hosting server for the size of each one (a HEAD request, or the first byte when the
  server refuses HEAD);
* writes the records in the shape ``ms_uniform_search.raw_files`` expects.

The result is appended to the extra-files table the search already reads beside the acquisition
plan, and the projects are added to the selection the queue walks, with the total size the queue
uses to reserve space. Both files are rewritten in place, with the previous copy kept beside them.

One accession at a time is cached under ``--cache``, so a run that is interrupted resumes without
asking ProteomeXchange again.

Usage::

    python3 scripts/ms/resolve_partner_files.py --accessions PXD060237,PXD034041 --cache <dir>
    python3 scripts/ms/resolve_partner_files.py --waiting --cache <dir> --apply
"""

import argparse
import json
import pathlib
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

#: Where the uniform re-search reads its file lists and its project selection.
NAS = pathlib.Path('/nas_mnt/carruthers/Einar/parascape_omics')
EXTRA = NAS / 'processing_audit/pride_ms_uniform_extra_files.json'
SELECTION = NAS / 'processing_audit/pride_ms_uniform_selection.json'
#: The queue the dataset-discovery module writes.
QUEUE = pathlib.Path.home() / '.cache/parascape-downloads/automation/discovered.jsonl'

PX = 'https://proteomecentral.proteomexchange.org/cgi/GetDataset'
#: File names the Sage search can read, lower case. ``.d`` and ``.d.zip`` are Bruker folders,
#: ``.wiff`` Sciex, ``.raw`` Thermo; mzML is already converted.
RAW_SUFFIXES = ('.raw', '.d', '.d.zip', '.d.tar', '.wiff', '.wiff2', '.wiff.scan',
                '.mzml', '.mzml.gz', '.mzxml', '.mzxml.gz')
#: Repositories this script resolves. PRIDE files are already in the acquisition plan.
PARTNERS = ('iProX', 'jPOST', 'MassIVE', 'PeptideAtlas', 'Panorama')


def http(url: str, timeout: int = 120, retries: int = 4) -> bytes:
    """Fetch a URL, retrying a refusal the way the rest of the queue does.

    :param url: the address to read.
    :param timeout: seconds allowed for one attempt.
    :param retries: how many attempts to make.
    :returns: the body.
    :raises RuntimeError: when every attempt failed.
    """
    last = ''
    for attempt in range(retries):
        done = subprocess.run(['curl', '-sL', '--max-time', str(timeout), url],
                              capture_output=True)
        if done.returncode == 0 and done.stdout:
            return done.stdout
        last = f'curl exit {done.returncode}'
        time.sleep((30, 120, 300, 600)[min(attempt, 3)])
    raise RuntimeError(f'{url}: {last}')


def declared_bytes(url: str, timeout: int = 90) -> str:
    """Ask the hosting server how large a file is.

    A HEAD request is tried first; servers that refuse it are asked for the first byte instead,
    which returns the full length in the content range. An empty string means neither worked, and
    the caller records the file without a size.

    :param url: the file address.
    :param timeout: seconds allowed for one attempt.
    :returns: the size in bytes as a string, or an empty string.
    """
    head = subprocess.run(['curl', '-sIL', '--max-time', str(timeout), url], capture_output=True)
    for line in head.stdout.decode('utf-8', 'replace').splitlines():
        if line.lower().startswith('content-length:'):
            size = line.split(':', 1)[1].strip()
            if size.isdigit() and size != '0':
                return size
    ranged = subprocess.run(['curl', '-sIL', '--max-time', str(timeout), '-r', '0-0', url],
                            capture_output=True)
    for line in ranged.stdout.decode('utf-8', 'replace').splitlines():
        if line.lower().startswith('content-range:') and '/' in line:
            size = line.rsplit('/', 1)[1].strip()
            if size.isdigit():
                return size
    return ''


def is_raw(name: str) -> bool:
    """Whether a file name is an instrument format the search reads.

    :param name: the file name.
    :returns: True when the search can read it.
    """
    low = name.lower()
    return any(low.endswith(s) for s in RAW_SUFFIXES)


def dataset(accession: str) -> dict:
    """Read one ProteomeXchange dataset and list the files it announces.

    :param accession: the PXD accession.
    :returns: ``repository``, ``title`` and ``files`` (name to URL, instrument formats only).
    :raises RuntimeError: when ProteomeXchange does not answer with a dataset.
    """
    body = http(f'{PX}?ID={accession}&outputMode=XML')
    try:
        root = ET.fromstring(body)
    except ET.ParseError as e:
        raise RuntimeError(f'{accession}: ProteomeXchange did not answer with XML ({e})') from e
    summary = root.find('DatasetSummary')
    repository = (summary.get('hostingRepository') if summary is not None else '') or ''
    title = (summary.get('title') if summary is not None else '') or ''
    files, native = {}, ''
    for param in root.iter('cvParam'):
        value = param.get('value') or ''
        if not re.match(r'^(https?|ftp)://', value):
            continue
        found = re.search(r'(JPST\d+|MSV\d+)', value)
        if found and not native:
            native = found.group(1)
        name = value.rsplit('/', 1)[-1]
        if is_raw(name):
            files.setdefault(name, value)
    return dict(repository=repository, title=title, files=files, native=native)


def already_searched(native: str) -> bool:
    """Whether the search has already run on a project under its repository accession.

    jPOST and MassIVE announce a project twice: once under the PXD accession ProteomeXchange
    gives it, and once under their own. All eight such projects waiting on 2026-12-26 had already
    been searched under the second one, so the queue was holding a duplicate rather than a gap.

    :param native: the repository accession, for example ``JPST001600`` or ``MSV000092849``.
    :returns: True when that project has a finished search beside the others.
    """
    return bool(native) and (NAS / f'prepared_ms_uniform/{native}/done.json').exists()


def resolve(accession: str, cache: pathlib.Path, sizes: bool = True) -> dict:
    """Resolve one accession to file records, reusing a cached answer.

    :param accession: the PXD accession.
    :param cache: the folder the per-accession answers are kept in.
    :param sizes: ask the hosting server for each file size. False leaves the sizes empty, which
        is only useful for a quick look at what a project holds.
    :returns: ``accession``, ``repository``, ``title``, ``records`` and ``raw_bytes``.
    """
    cache.mkdir(parents=True, exist_ok=True)
    kept = cache / f'{accession}.json'
    if kept.exists():
        return json.loads(kept.read_text())
    found = dataset(accession)
    if already_searched(found['native']):
        out = dict(accession=accession, repository=found['repository'], title=found['title'],
                   records=[], raw_bytes=0, covered_as=found['native'])
        kept.write_text(json.dumps(out, indent=1) + '\n')
        return out
    records, total = [], 0
    for name, url in sorted(found['files'].items()):
        size = declared_bytes(url) if sizes else ''
        total += int(size) if size.isdigit() else 0
        records.append(dict(url=url, filename=name, studies=accession, declared_bytes=size,
                            categories="['RAW']", publisher_checksum=''))
    out = dict(accession=accession, repository=found['repository'], title=found['title'],
               records=records, raw_bytes=total, covered_as='')
    kept.write_text(json.dumps(out, indent=1) + '\n')
    return out


def waiting_accessions(queue: pathlib.Path = QUEUE) -> list:
    """The mass-spectrometry studies the discovery queue is holding.

    The queue file is appended to, so the last row for an accession is the one that counts.

    :param queue: the queue file.
    :returns: the accessions, oldest first.
    """
    last = {}
    for line in queue.read_text().splitlines():
        if line.strip():
            row = json.loads(line)
            last[row['accession']] = row
    return [a for a, r in last.items()
            if r.get('pipeline') == 'ms' and r.get('state') == 'waiting']


def write_extra(resolved: list, path: pathlib.Path = EXTRA) -> dict:
    """Add the resolved records to the extra-files table the search reads.

    A project already in the table is left exactly as it is, so a re-run never duplicates a file.

    :param resolved: the answers from :func:`resolve`.
    :param path: the extra-files table.
    :returns: ``added`` files, ``projects`` added and the ``backup`` path.
    """
    table = json.loads(path.read_text())
    have = {str(f['studies']).strip() for f in table['files']}
    new = [r for r in resolved if r['accession'] not in have and r['records']]
    backup = path.with_name(f'{path.stem}.bak-{time.strftime("%Y%m%d")}{path.suffix}')
    if not backup.exists():
        backup.write_text(json.dumps(table, indent=1) + '\n')
    for r in new:
        table['files'].extend(r['records'])
    note = table.get('note', '')
    table['note'] = (note + ' | ' if note else '') + (
        f'{time.strftime("%Y-%m-%d")}: {len(new)} projects hosted at '
        'iProX, jPOST or MassIVE, resolved from the ProteomeXchange dataset XML by '
        'scripts/ms/resolve_partner_files.py.')
    path.write_text(json.dumps(table, indent=1) + '\n')
    return dict(added=sum(len(r['records']) for r in new),
                projects=[r['accession'] for r in new], backup=str(backup))


def write_selection(resolved: list, path: pathlib.Path = SELECTION) -> dict:
    """Add the resolved projects to the selection the uniform queue walks.

    :param resolved: the answers from :func:`resolve`.
    :param path: the selection file.
    :returns: ``added`` projects and the ``backup`` path.
    """
    selection = json.loads(path.read_text())
    have = {p['project'] for p in selection['keep']}
    new = [r for r in resolved if r['accession'] not in have and r['records']]
    backup = path.with_name(f'{path.stem}.bak-{time.strftime("%Y%m%d")}{path.suffix}')
    if not backup.exists():
        backup.write_text(json.dumps(selection, indent=1) + '\n')
    for r in new:
        selection['keep'].append(dict(project=r['accession'], raw_bytes=r['raw_bytes'],
                                      taxa='Toxoplasma', title=r['title'],
                                      repository=r['repository']))
    selection[f'added_{time.strftime("%Y_%m_%d")}'] = (
        'Projects announced through ProteomeXchange but held at iProX, jPOST or MassIVE. Their '
        'files are in the extra-files table, resolved by scripts/ms/resolve_partner_files.py.')
    path.write_text(json.dumps(selection, indent=1) + '\n')
    return dict(added=[r['accession'] for r in new], backup=str(backup))


def main(argv=None) -> int:
    """Resolve the accessions asked for and, with ``--apply``, put them in front of the queue."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--accessions', default='',
                        help='comma separated PXD accessions to resolve')
    parser.add_argument('--waiting', action='store_true',
                        help='resolve every mass-spectrometry study the discovery queue is holding')
    parser.add_argument('--cache', required=True, help='folder for the per-accession answers')
    parser.add_argument('--apply', action='store_true',
                        help='write the records into the extra-files table and the selection')
    parser.add_argument('--no-sizes', action='store_true',
                        help='do not ask the hosting server for file sizes')
    args = parser.parse_args(argv)

    accessions = [a.strip() for a in args.accessions.split(',') if a.strip()]
    if args.waiting:
        accessions += [a for a in waiting_accessions() if a not in accessions]
    if not accessions:
        parser.error('give --accessions or --waiting')

    cache = pathlib.Path(args.cache)
    resolved, failed = [], {}
    for accession in accessions:
        try:
            out = resolve(accession, cache, sizes=not args.no_sizes)
        except Exception as e:                                               # noqa: BLE001
            failed[accession] = f'{e.__class__.__name__}: {e}'
            print(f'{accession}: {failed[accession]}', flush=True)
            continue
        resolved.append(out)
        print(f'{accession} {out["repository"]}: {len(out["records"])} files, '
              f'{out["raw_bytes"] / 1e9:.1f} GB', flush=True)

    usable = [r for r in resolved if r['records']]
    print(f'\nresolved {len(usable)} of {len(accessions)} projects, '
          f'{sum(len(r["records"]) for r in usable)} files, '
          f'{sum(r["raw_bytes"] for r in usable) / 1e9:.0f} GB', flush=True)
    for r in resolved:
        if r['records']:
            continue
        if r.get('covered_as'):
            print(f'  {r["accession"]} ({r["repository"]}): already searched as '
                  f'{r["covered_as"]}, so the queue was holding a duplicate')
        else:
            print(f'  {r["accession"]} ({r["repository"]}): no instrument files announced')
    if args.apply and usable:
        print('extra files:', json.dumps(write_extra(usable)))
        print('selection:', json.dumps(write_selection(usable)))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
