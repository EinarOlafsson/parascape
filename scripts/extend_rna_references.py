"""Add all already-verified alternative reference matrices to a frozen RNA snapshot."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from parascape import expression_contrast as X
from parascape.rna_organisms import ORGANISMS
from scripts.build_rna_snapshot import sha256


def main():
    """Include alternative conventions without admitting newly completed or unverified runs."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--snapshot', type=Path, required=True)
    p.add_argument('--verified', type=Path, required=True)
    p.add_argument('--organism', choices=sorted(ORGANISMS), default='toxoplasma',
                   help='the parasite of the snapshot; its parasite-only builds are added')
    a = p.parse_args()
    o = ORGANISMS[a.organism]
    manifest_organism = json.loads((a.snapshot / 'snapshot.json').read_text()).get('organism', 'toxoplasma')
    if manifest_organism != o.name:
        raise ValueError(f'{a.snapshot} holds {manifest_organism}, not {o.name}')
    manifest = json.loads((a.snapshot / 'snapshot.json').read_text())
    evidence = json.loads(a.verified.read_text())
    identities = {tuple(key.split('/')[:2]) for key in manifest['inputs']}
    variants = {}
    for reference in o.alternatives:
        mapping = a.root / 'references' / reference
        variants[reference] = {'reference': json.loads((mapping / 'reference.json').read_text()),
                               'tx2gene_sha256': sha256(mapping / 'tx2gene.tsv')}
        for study in sorted({study for study, run in identities}):
            allowed = []
            for s, run in sorted(identities):
                if s != study:
                    continue
                receipt = a.root / 'rnaseq' / study / run / 'done.json'
                meta = json.loads(receipt.read_text())
                if reference in meta['references']:
                    allowed.append(run)
                    colour = meta.get('quantifier') == X.COLOUR_SPACE   # colour-space runs: one table, both slots
                    for q in X.QUANTIFIERS:
                        table = Path(X.table_file(*X.run_table(str(receipt.parent), q, reference, meta)))
                        expected = evidence[f'{study}/{run}']['sha256'][str(table)]
                        if sha256(table) != expected:
                            raise ValueError(f'Changed verified input: {table}')
                        manifest['inputs'][f'{study}/{run}/{reference}/{q}'] = {
                            'quantification_sha256': expected, 'receipt_sha256': sha256(receipt),
                            'tool_version': meta['colour_space_aligner'] if colour else meta[q],
                            **({'quantifier': X.COLOUR_SPACE} if colour else {})}
            if not allowed:
                continue
            for q in X.QUANTIFIERS:
                c, t, length, samples = X.matrices(study, q, reference, str(a.root))
                # A run with nothing mapped to this reference has no TPM: missing, as in
                # build_rna_snapshot.py, never a column of zeros that reads as "not expressed".
                t = t.astype('float64')
                t.loc[:, t.sum(axis=0) == 0] = float('nan')
                samples = samples[samples.run_accession.isin(allowed)]
                base = a.snapshot / 'matrices' / study / f'{q}_{reference}'
                values = pd.concat({'count': c[allowed], 'tpm': t[allowed], 'length': length[allowed]}, axis=1).astype('float32')
                values.to_parquet(str(base) + '.parquet', compression='zstd', compression_level=19)
                samples.to_csv(str(base) + '_samples.tsv', sep='\t', index=False)
            print(f'{reference} / {study}: {len(allowed)} verified runs', flush=True)
    # Conventions plus the own-species competitive builds (ME49_rat, ...) this snapshot holds.
    own = sorted(set(manifest.get('study_host_reference', {}).values()) - set(o.references))
    manifest['references'] = list(o.references) + own
    manifest['reference_variants'] = variants
    manifest['scope'] = f"Partial queue snapshot; all already-verified quantifier/reference conventions for its frozen {manifest['verified_runs']} study/run entries"
    manifest['limitations'] = 'Descriptive expression. Partial studies may lack controls. Cross-study TPM is not batch-corrected. Alternative strain references retain their own exact gene identifiers.'
    for path in (a.snapshot / 'matrices').rglob('*'):
        if path.is_file():
            manifest['outputs'][str(path.relative_to(a.snapshot))] = sha256(path)
    (a.snapshot / 'snapshot.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('All verified alternative references added', flush=True)


if __name__ == '__main__':
    main()
