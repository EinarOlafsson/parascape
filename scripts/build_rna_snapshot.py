"""Freeze verified competitive-reference gene matrices for an offline PyPI release.

The full quantifications and alternative reference builds stay on the NAS. Only
audited study/run entries are admitted. A manifest retains input and output hashes,
tool versions, reference lineage, partial-study coverage and numeric precision.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from parascape import expression_contrast as X
from parascape.rna_organisms import ORGANISMS, TOXOPLASMA, organism_of


def sha256(path):
    """Hash a file without loading it into memory."""
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


#: Runs of AB SOLiD colour-space reads (scripts/colour_space_quant.py, 2026-12-10) have ONE quantification per
#: reference -- bowtie 1.1.2 -C + featureCounts, TPM as salmon computes it -- in colourspace_<ref>/quant.sf.gz
#: (salmon's columns). It enters both the salmon and the kallisto matrix of its study, so the study is complete
#: in either; its samples rows name the tool (`quantified_by`) and its manifest inputs say `quantifier`.
COLOUR_SPACE = X.COLOUR_SPACE


def competitive_reference(row, organism=TOXOPLASMA):
    """The one competitive parasite + host build a planned run was quantified against, or None.

    Toxoplasma: human/mouse cells use ``ME49_host``; other species their own build (``ME49_rat``, ...).
    P. falciparum: ``Pf3D7_host`` (human). A run naming two competitive builds is ambiguous and refused
    rather than guessed.
    """
    refs = [r for r in row['references'] if organism.is_competitive(r)]
    if len(refs) > 1:
        raise ValueError(f"{row['study']}/{row['run_accession']} names more than one competitive host build: {refs}")
    return refs[0] if refs else None


def build(root: Path, verified: Path, plan: Path, out: Path, compact: bool = False, organism: str = 'toxoplasma'):
    """Publish a complete snapshot only after all selected input/output checks pass.

    One organism per snapshot: a plan row of another organism is refused, so P. falciparum genes can never
    enter a Toxoplasma matrix (or the reverse). The caller gives each organism its own plan and folder.
    """
    o = ORGANISMS[organism]
    evidence = json.loads(verified.read_text())
    planned = [json.loads(line) for line in plan.read_text().splitlines() if line.strip()]
    by_study = defaultdict(list)
    study_host = {}
    excluded = []
    for row in planned:
        key = row['study'] + '/' + row['run_accession']
        if organism_of(row['references']) is not o:
            raise ValueError(f"{key} is not a {o.label} run ({row['references']}); one organism per snapshot")
        if key not in evidence:
            continue
        ref = competitive_reference(row, o)
        if ref is None:
            # Only a run with no labelled competitive host build is held out: an ``ME49_<x>`` build whose host
            # species is not in expression_contrast.HOST_REFERENCES, or a parasite-only quantification.
            excluded.append(dict(key=key, references=row['references'],
                                 reason='no competitive ME49 + labelled host quantification'))
            continue
        if study_host.setdefault(row['study'], ref) != ref:
            raise ValueError(f"{row['study']} mixes competitive host builds: {study_host[row['study']]} and {ref}")
        by_study[row['study']].append(row)
    if not by_study or len(evidence) != sum(map(len, by_study.values())) + len(excluded):
        raise ValueError('Verified entries do not reconcile to the frozen plan')
    out.mkdir(parents=True, exist_ok=True)
    if (out / 'snapshot.json').exists():
        raise ValueError('Use an empty output directory; snapshots are immutable')
    mappings, host_references = {}, {}
    for ref in sorted(set(study_host.values())):
        ref_dir = root / 'references' / ref
        mappings[ref] = X.tx2gene(ref, str(root))
        host_references[ref] = {'host_species': list(o.competitive[ref]),
                                'reference': json.loads((ref_dir / 'reference.json').read_text()),
                                'tx2gene_sha256': sha256(ref_dir / 'tx2gene.tsv'),
                                'studies': sorted(s for s, r in study_host.items() if r == ref)}
    manifest = {'schema_version': 2, 'created_utc': datetime.now(timezone.utc).isoformat(),
                'scope': o.scope,
                'planned_runs': len(planned), 'verified_runs': len(evidence),
                'studies': [], 'quantifiers': list(X.QUANTIFIERS), 'references': [o.default_competitive],
                'excluded_verified_runs': excluded,
                'plan_sha256': sha256(plan), 'inputs': {}, 'outputs': {},
                'host_references': host_references,
                'study_host_reference': dict(sorted(study_host.items())),
                'host_matrices': (f'{X.HOST_MATRIX_DIR}/<study>/<quantifier>_<build>.parquet: host genes of studies whose '
                                  'cells are not human or mouse, exact HOST: Ensembl ids of that one species, TPM closed '
                                  'to 1e6 over host genes; never merged with the human/mouse host spaces'),
                'precision': 'Gene count, TPM and effective length stored as float32; full precision inputs retained externally',
                'normalization': 'Sum transcript counts and TPM by exact tx2gene mapping; drop HOST: genes; reclose parasite TPM to 1e6',
                'missingness': 'Missing genes remain NaN; measured zeros remain zero',
                'matrix_fields': ['count', 'tpm'] if compact else ['count', 'tpm', 'length'],
                'effective_lengths': 'Omitted from compact pack; load returns NaN lengths' if compact else 'Included',
                'limitations': 'Descriptive expression only. Partial studies may lack controls. Cross-study TPM is not a batch-corrected effect or differential expression. Alternative references remain external.'}
    if o is not TOXOPLASMA:                       # Toxoplasma manifests keep their exact earlier fields
        manifest['organism'] = o.name
        manifest['organism_label'] = o.label
    if o.default_competitive in host_references:  # schema 1 fields, kept for readers of the human/mouse build
        manifest['reference'] = host_references[o.default_competitive]['reference']
        manifest['tx2gene_sha256'] = host_references[o.default_competitive]['tx2gene_sha256']
    gene_ids, host_gene_ids = set(), set()
    for study, runs in sorted(by_study.items()):
        ref = study_host[study]
        mapping = mappings[ref]
        own_species = ref != o.default_competitive
        entry = {'study': study, 'completed_runs': len(runs),
                 'planned_runs': sum(r['study'] == study for r in planned),
                 'host_reference': ref, 'host_species': o.host_label(ref)}
        manifest['studies'].append(entry)
        destination = out / 'matrices' / study
        destination.mkdir(parents=True, exist_ok=True)
        for q in X.QUANTIFIERS:
            counts, tpms, lengths, samples = {}, {}, {}, []
            host_counts, host_tpms, host_lengths = {}, {}, {}
            for row in runs:
                run = row['run_accession']
                key = study + '/' + run
                folder = root / 'rnaseq' / study / run
                receipt = folder / 'done.json'
                before = receipt.read_bytes()
                meta = json.loads(before)
                if meta['study'] != study or meta['run_accession'] != run or ref not in meta['references']:
                    raise ValueError(f'Receipt mismatch: {key}')
                colour = meta.get('quantifier') == COLOUR_SPACE   # one table fills both slots (see COLOUR_SPACE)
                place, fmt = X.run_table(str(folder), q, ref, meta)
                table = Path(X.table_file(place, fmt))
                expected = evidence[key]['sha256'][str(table)]
                if sha256(table) != expected:
                    raise ValueError(f'Changed quantification: {table}')
                f = X.read_run(str(table.parent), fmt)
                f['gene'] = f.tx.map(mapping)
                if f.gene.isna().any():
                    raise ValueError(f'Unmapped transcripts: {table}')
                g = f.groupby('gene')
                c, t = g['count'].sum(), g['tpm'].sum()
                length = (f.assign(w=f.tpm * f.length).groupby('gene').w.sum()
                          / t.replace(0, np.nan)).fillna(g['length'].mean())
                host = c.index.str.startswith(X.HOST_PREFIX)
                share = float(c[host].sum() / c.sum()) if c.sum() else None
                if own_species:
                    hc, ht, hl = c[host], t[host], length[host]
                    strays = [gene for gene in hc.index if o.host_species(gene, ref) is None]
                    if strays:
                        raise ValueError(f'Host genes outside {o.host_label(ref)} in {table}: {strays[:3]}')
                    ht = ht / ht.sum() * 1e6 if ht.sum() > 0 else ht * np.nan
                    host_counts[run], host_tpms[run], host_lengths[run] = hc, ht, hl
                    host_gene_ids.update(hc.index)
                c, t, length = c[~host], t[~host], length[~host]
                foreign = [gene for gene in c.index if not re.match(o.gene_pattern, str(gene))]
                if foreign and o is not TOXOPLASMA:
                    raise ValueError(f'Genes outside {o.label} in {table}: {foreign[:3]}')
                if t.sum() > 0:
                    t = t / t.sum() * 1e6
                else:
                    t[:] = np.nan
                counts[run], tpms[run], lengths[run] = c, t, length
                samples.append({**meta, 'references': ','.join(meta['references']),
                                **({'quantified_by': meta['colour_space_aligner']} if colour else {}),
                                'condition': X._condition(meta), 'host_share': share,
                                'host_reference': ref, 'host_species': o.host_label(ref)})
                if receipt.read_bytes() != before:
                    raise ValueError(f'Receipt changed during build: {key}')
                manifest['inputs'][f'{key}/{q}'] = {
                    'quantification_sha256': expected,
                    'receipt_sha256': hashlib.sha256(before).hexdigest(),
                    'tool_version': meta['colour_space_aligner'] if colour else meta[q], 'reference': ref,
                    **({'quantifier': COLOUR_SPACE} if colour else {})}
                gene_ids.update(c.index)
            outputs = [(destination / f'{q}_{ref}', counts, tpms, lengths)]
            if own_species:
                host_destination = out / X.HOST_MATRIX_DIR / study
                host_destination.mkdir(parents=True, exist_ok=True)
                outputs.append((host_destination / f'{q}_{ref}', host_counts, host_tpms, host_lengths))
            for base, cs, ts, ls in outputs:
                fields = {'count': pd.DataFrame(cs), 'tpm': pd.DataFrame(ts)}
                if not compact:
                    fields['length'] = pd.DataFrame(ls)
                pd.concat(fields, axis=1).astype('float32').to_parquet(
                    str(base) + '.parquet', compression='zstd', compression_level=19,
                    use_dictionary=['gene'], use_byte_stream_split=True)
                pd.DataFrame(samples).to_csv(str(base) + '_samples.tsv', sep='\t', index=False)
        print(f'{study}: {len(runs)} runs built against {ref}', flush=True)
    manifest['genes'] = len(gene_ids)
    manifest['host_genes'] = len(host_gene_ids)
    for folder in ('matrices', X.HOST_MATRIX_DIR):
        for path in sorted((out / folder).rglob('*')):
            if path.is_file():
                manifest['outputs'][str(path.relative_to(out))] = sha256(path)
    (out / 'snapshot.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(f'Complete: {len(evidence)} runs, {len(by_study)} studies, {len(gene_ids)} genes, '
          f'{len(host_gene_ids)} own-species host genes', flush=True)


def main():
    """Build a release snapshot from explicit, immutable queue evidence."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--verified', type=Path, required=True)
    p.add_argument('--plan', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--compact', action='store_true', help='Omit effective length matrices from the compact PyPI pack')
    p.add_argument('--organism', choices=sorted(ORGANISMS), default='toxoplasma',
                   help='the one parasite this snapshot holds; every plan row must belong to it')
    a = p.parse_args()
    build(a.root, a.verified, a.plan, a.out, a.compact, a.organism)


if __name__ == '__main__':
    main()
