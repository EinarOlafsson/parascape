"""Build a deterministic data release archive and its small package descriptor.

The descriptor records where the archive is published: the Hugging Face dataset repository first,
then the GitHub release asset, which stays published and is the fallback. `parascape.data_manager`
tries them in that order and verifies the checksums here against whatever arrives.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from parascape import __version__, data_manager, store


def _refuse_an_empty_primary_address(info: dict) -> None:
    """A release may not ship a descriptor whose primary address is empty or not a host we publish to.

    Instruction 99 step 3. The descriptor is what `data_manager` reads to find the archive, and an
    empty or malformed primary address is not noticed until somebody installs the release and the
    download fails. It is cheap to refuse here and expensive to discover there.
    """
    from urllib.parse import urlparse
    for field, required in (('url', True), ('fallback_url', False)):
        value = str(info.get(field) or '').strip()
        if not value:
            if required:
                raise ValueError(f'the release descriptor has no {field}; it cannot be published')
            continue
        parsed = urlparse(value)
        if parsed.scheme != 'https' or not parsed.netloc:
            raise ValueError(f'the release descriptor {field} is not an https address: {value!r}')
        if not parsed.path.rstrip('/').endswith(info['asset']):
            raise ValueError(f'the release descriptor {field} does not end in the asset name '
                             f'{info["asset"]!r}: {value!r}')
        if (parsed.hostname or '') not in data_manager.HOSTS:
            raise ValueError(f'the release descriptor {field} is on {parsed.hostname!r}, which is '
                             f'not one of the hosts ParaScape downloads from: {data_manager.HOSTS}')


def build(source: Path, output: Path, descriptor: Path):
    """Archive only application data; retain icons in the application wheel."""
    files = []
    suffixes = ('.npz', '.parquet', '.tsv', '.tsv.gz', '.json')
    files.extend(p for p in source.iterdir() if p.is_file() and p.name.endswith(suffixes)
                 and p.name != 'data_release.json')
    files.extend(p for p in (source / 'hf_release').glob('*') if p.suffix in ('.parquet', '.md'))
    files.extend((source / 'icons').glob('*.svg'))
    # Folders shipped one pack per sub-folder (instruction 102), read through the store: the built RNA
    # matrices (`rnaseq/matrices/<study>.pack.parquet`, 1,544 files of 0.0.15.0 becoming about 180), the
    # submitted GEO matrices and their platform identifier links (741 and 228 files, one pack each), and the
    # metadata-only deposited tables (1,736 files, one pack per kind of table).
    shipped = ('.parquet', '.tsv', '.csv', '.json', '.jsonl', '.py', '.md')
    per_study = {}
    for parent in store.PACKED_PER_SUBFOLDER:
        if (source / parent).is_dir():
            for study in sorted(p for p in (source / parent).iterdir() if p.is_dir() and not p.name.startswith('.')):
                allowed = store.METADATA_ONLY.get(parent)
                if allowed is not None and any(p.is_file() and p.name not in allowed for p in study.rglob('*')):
                    continue                     # holds values, which their readers open from disk: ship loose
                per_study[study.resolve()] = (parent, study)
    # `rnaseq_pf/` is the P. falciparum RNA component, packed the same way beside the Toxoplasma `rnaseq/`.
    for rna in ('rnaseq', 'rnaseq_pf'):
        files.extend(p for p in (source / rna).rglob('*') if p.is_file() and p.suffix in ('.parquet', '.tsv', '.json')
                     and not any(parent.resolve() in per_study for parent in p.parents))
    # The information map release: the three aligned tables, their evidence and pairs, and the tier-2
    # measurement tables the panel reads beside them. Without these the map panel ships with nothing to show.
    # Audit folders that no module of the application reads ship as ONE packed Parquet each, with
    # every file's exact bytes and digest (instruction 102, Einar 2026-11-25: "Parquet first"). The
    # set is worked out here, from the code, so a folder that gains a reader ships loose again.
    audit = source / 'processing_audit'
    packed = {}
    if audit.is_dir():
        chosen = store.unread_folders(audit, Path(__file__).resolve().parents[1] / 'parascape')
        chosen += [audit / name for name in store.READ_THROUGH_STORE if (audit / name).is_dir()]
        packed = {f.resolve(): f for f in chosen}
    in_memory = {}
    for folder in packed.values():
        keep = lambda p, f=folder: (p.suffix in shipped
                                    and not any(part.startswith('.') for part in p.relative_to(f).parts))
        in_memory[f'processing_audit/{folder.name}{store.SUFFIX}'] = store.pack_bytes(folder, keep)
    for name in store.PACKED_WHOLE:
        folder = source / name
        if folder.is_dir():
            if any(p.is_symlink() for p in [folder, *folder.rglob('*')]):
                raise ValueError(f'Data release cannot contain symlinks: {folder}')
            packed[folder.resolve()] = folder
            keep = lambda p, f=folder: (p.suffix in shipped
                                        and not any(part.startswith('.') for part in p.relative_to(f).parts))
            in_memory[f'{name}{store.SUFFIX}'] = store.pack_bytes(folder, keep)
    for parent, study in per_study.values():
        inside = [study, *study.rglob('*'), *(p for p in study.parents if source in p.parents)]
        if any(p.is_symlink() for p in inside):
            raise ValueError(f'Data release cannot contain symlinks: {study}')
        kinds = ('.parquet', '.tsv', '.json') if parent.startswith(('rnaseq/', 'rnaseq_pf/')) else shipped
        keep = lambda p, s=kinds, f=study: (p.suffix in s
                                               and not any(part.startswith('.') for part in p.relative_to(f).parts))
        in_memory[f'{parent}/{study.name}{store.SUFFIX}'] = store.pack_bytes(study, keep)
    for folder in ('published_expression', 'processing_audit', 'source_matrices', 'platform_identifiers',
                   'deposited_values', 'sparse_datasets', 'information_map', 'host_edges'):
        files.extend(p for p in (source / folder).rglob('*') if p.is_file()
                     and not any(part.startswith('.') for part in p.relative_to(source / folder).parts)
                     and not any(parent.resolve() in packed or parent.resolve() in per_study for parent in p.parents)
                     and p.suffix in shipped)
    # Workbook payloads are independent optional components. Only their discovery
    # and verification metadata belongs in the core download.
    files.extend(p for p in (source / 'workbook_cells').rglob('*.json') if p.is_file()
                 and not any(part.startswith('.') for part in p.relative_to(source / 'workbook_cells').parts))
    # The app pages (instruction 130): the network page of each organism, the site files it reads and the
    # live-compute inputs, staged by `parascape.network_page.stage` (scripts/stage_network_page.py). Shipped loose:
    # the app serves them from disk as they are.
    if (source / 'network_page').is_dir():
        files.extend(p for p in (source / 'network_page').rglob('*') if p.is_file()
                     and not any(part.startswith('.') for part in p.relative_to(source / 'network_page').parts))
    if not files or not (source / 'nodes.parquet').is_file():
        raise ValueError('Cannot publish an empty data release')
    output.mkdir(parents=True, exist_ok=True)
    name = f'parascape-data-{__version__}.tar.gz'
    asset = output / name
    entries = {}
    with asset.open('wb') as raw, gzip.GzipFile(fileobj=raw, filename='', mode='wb', mtime=0) as compressed:
        with tarfile.open(fileobj=compressed, mode='w', format=tarfile.PAX_FORMAT) as archive:
            members = [(path.relative_to(source).as_posix(), path) for path in files]
            members += [(relative, None) for relative in in_memory]
            for relative, path in sorted(members):
                if path is None:
                    data = in_memory[relative]
                else:
                    if path.is_symlink() or any(parent.is_symlink() for parent in path.parents
                                                if parent == source or source in parent.parents):
                        raise ValueError(f'Data release cannot contain symlinks: {path}')
                    data = path.read_bytes()
                entries[relative] = {'size': len(data), 'sha256': hashlib.sha256(data).hexdigest()}
                info = tarfile.TarInfo(relative)
                info.size, info.mode, info.mtime = len(data), 0o644, 0
                archive.addfile(info, io.BytesIO(data))
    digest = hashlib.sha256(asset.read_bytes()).hexdigest()
    info = {'schema_version': 1, 'version': __version__, 'asset': name,
            'url': f'{data_manager.HOST}/{__version__}/{name}',
            'fallback_url': f'{data_manager.GITHUB_RELEASES}/v{__version__}/{name}',
            'size': asset.stat().st_size, 'sha256': digest, 'files': entries}
    _refuse_an_empty_primary_address(info)
    descriptor.write_text(json.dumps(info, indent=2, sort_keys=True) + '\n')
    print(f'{asset}: {asset.stat().st_size / 1e6:.1f} MB, {len(entries)} verified files')
    return info


def main():
    """Build the asset deterministically so CI can verify the checked-in descriptor."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=Path('parascape/data'))
    p.add_argument('--output', type=Path, default=Path('data-dist'))
    p.add_argument('--descriptor', type=Path, default=Path('parascape/data_manifest.json'))
    a = p.parse_args()
    build(a.source, a.output, a.descriptor)


if __name__ == '__main__':
    main()
