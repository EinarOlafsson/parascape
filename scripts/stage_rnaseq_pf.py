#!/usr/bin/env python3
"""Stage the P. falciparum RNA-seq snapshot as the `rnaseq_pf/` component of a data release.

`build_data_release.py` then packs `rnaseq_pf/matrices/<study>/` one pack per study, exactly like the
Toxoplasma `rnaseq/`. A study that review found unfit is left out here and recorded in the staged
`snapshot.json` (`excluded_studies`), the way the SOLiD and Nanopore runs are recorded as excluded rather
than silently missing. PRJNA1001644 maps 0.02 % of its reads to Pf3D7 (a small-RNA or host library under a
P. falciparum label; CURATION_NOTES.md 2026-12-01), so it is excluded by default.

    stage_rnaseq_pf.py SNAPSHOT_DIR RELEASE_STAGE_DIR [--exclude STUDY=REASON ...]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

DEFAULT_EXCLUSIONS = {
    'PRJNA1001644': 'plan review: 0.02-0.04 % of reads map to Pf3D7 and 7.7 % to the human host (top hits are '
                    '~100 nt small RNAs); a small-RNA or host library mislabelled as P. falciparum RNA-seq',
}


def stage(snapshot: Path, release: Path, exclusions: dict) -> dict:
    manifest = json.loads((snapshot / 'snapshot.json').read_text())
    if manifest.get('organism') != 'pf':
        raise ValueError(f'{snapshot} is not a P. falciparum snapshot (organism={manifest.get("organism")!r})')
    out = release / 'rnaseq_pf'
    if out.exists():
        raise ValueError(f'{out} exists; stage into an empty release folder')
    studies = {s['study'] for s in manifest['studies']}
    unknown = set(exclusions) - studies
    if unknown:
        raise ValueError(f'excluded studies not in the snapshot: {sorted(unknown)}')
    for sub in ('matrices', 'host_matrices'):
        if (snapshot / sub).is_dir():
            for study in sorted(p for p in (snapshot / sub).iterdir() if p.is_dir() and p.name not in exclusions):
                shutil.copytree(study, out / sub / study.name)
    design = None
    if (snapshot / 'sample_design.tsv').exists():
        design = pd.read_csv(snapshot / 'sample_design.tsv', sep='\t', dtype=str, keep_default_na=False)
        design = design[~design['study'].isin(exclusions)]
        design.to_csv(out / 'sample_design.tsv', sep='\t', index=False)
    if (snapshot / 'sample_metadata.json').exists():
        shutil.copy2(snapshot / 'sample_metadata.json', out / 'sample_metadata.json')   # keyed by sample, kept whole
    dropped_runs = sum(s['completed_runs'] for s in manifest['studies'] if s['study'] in exclusions)
    manifest['studies'] = [s for s in manifest['studies'] if s['study'] not in exclusions]
    manifest['verified_runs'] -= dropped_runs
    manifest['outputs'] = {k: v for k, v in manifest['outputs'].items()
                           if not k.startswith(('matrices/', 'host_matrices/')) or k.split('/')[1] not in exclusions}
    if design is not None:
        manifest['outputs']['sample_design.tsv'] = hashlib.sha256((out / 'sample_design.tsv').read_bytes()).hexdigest()
        manifest['sample_design']['rows'] = len(design)
    manifest['inputs'] = {k: v for k, v in manifest['inputs'].items() if k.split('/')[0] not in exclusions}
    manifest['study_host_reference'] = {k: v for k, v in manifest['study_host_reference'].items()
                                        if k not in exclusions}
    for ref in manifest.get('host_references', {}).values():
        ref['studies'] = [s for s in ref.get('studies', []) if s not in exclusions]
    manifest['excluded_studies'] = [{'study': s, 'reason': r} for s, r in sorted(exclusions.items())]
    (out / 'snapshot.json').write_text(json.dumps(manifest, indent=2))
    return {'studies': len(manifest['studies']), 'runs': manifest['verified_runs'],
            'excluded': sorted(exclusions)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('snapshot', type=Path)
    ap.add_argument('release', type=Path)
    ap.add_argument('--exclude', action='append', default=[], metavar='STUDY=REASON')
    ap.add_argument('--no-default-exclusions', action='store_true')
    args = ap.parse_args(argv)
    exclusions = {} if args.no_default_exclusions else dict(DEFAULT_EXCLUSIONS)
    for item in args.exclude:
        study, _, reason = item.partition('=')
        exclusions[study] = reason or 'excluded in review'
    print(json.dumps(stage(args.snapshot, args.release, exclusions)))


if __name__ == '__main__':
    sys.exit(main())
