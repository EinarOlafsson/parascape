"""Own-strain RNA matrices on ME49 gene ids (instruction 123, Einar 2026-12-05).

"fix the samples that are incorrectly matched. dont delete anything, replace the studies as they come in!"

Every type I run (RH, GT1, ...) is re-quantified against GT1 and every type III run (VEG, CTG, CEP) against VEG,
with the same competitive host build as ME49_host (`omics_quant.py strainquant`, outputs in
rnaseq/<study>/<run>/own_strain/). This module turns those outputs into study matrices the app can read beside
-- never instead of -- the ME49 ones:

* ``map``      ME49 gene for every GT1 / VEG gene, from the ToxoDB ortholog table (syntenic orthologs first);
               genes without an ME49 ortholog keep their own id as a row of their own (strain-specific).
* ``ready``    the studies whose every own-strain run is verified (done.json + every table's gzip CRC).
* ``build``    writes matrices/<study>/<quantifier>_own_strain.parquet (+ _samples.tsv) into a snapshot for every
               ready study: type I / III runs from their own-strain build mapped to ME49 ids, every other run of
               the study copied from its ME49_host column unchanged. TPM is re-closed to 1e6 over the parasite
               rows of each run. A ME49 gene with no ortholog in the run's strain is missing (NaN) for that run,
               never zero. Each newly switched study is appended to catalogue/strain_switch_log.tsv.
* ``progress`` one line for the watchdog.

The ME49_host matrices are not touched; `parascape.expression_contrast.matrix_reference` reads the own-strain
matrix for the ME49_host convention where a study has one (PARASCAPE_OWN_STRAIN=0 reads ME49 everywhere).

Self-contained (numpy + pandas): the snapshot worker runs it from its deployed copy.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import time
import zlib

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get('PARASCAPE_OMICS', '/nas_mnt/carruthers/Einar/parascape_omics'))
ORTHOLOGS = Path('/media/carruthers/mnt2/parascape/site_labels/tg_strain_orthologs.tsv')
QUANTIFIERS = ('salmon', 'kallisto')
#: Strain reference -> (ToxoDB organism name, competitive build, parasite-only build).
STRAINS = {'GT1': ('Toxoplasma gondii GT1', 'GT1_host', 'GT1'), 'VEG': ('Toxoplasma gondii VEG', 'VEG_host', 'VEG')}
OWN_STRAIN_DIR = 'own_strain'
#: The matrix name the own-strain study matrices are written under (the convention it answers is ME49_host).
OWN = 'own_strain'
COMPETITIVE = 'ME49_host'
HOST_PREFIX = 'HOST:'
HEADERS = {'salmon': b'Name\tLength\tEffectiveLength\tTPM\tNumReads',
           'kallisto': b'target_id\tlength\teff_length\test_counts\ttpm'}
TABLES = {'salmon': 'quant.sf.gz', 'kallisto': 'abundance.tsv.gz'}
GENE_PATTERN = r'^(TGME49|TGGT1|TGVEG)_'


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------- orthologs
def _number(gene: str) -> str:
    m = re.search(r'_(\d+[A-Z]?)$', str(gene))
    return m.group(1) if m else ''


def ortholog_map(pairs: pd.DataFrame, strain_genes) -> pd.DataFrame:
    """ME49 gene for each strain gene: strain_gene, me49_gene ('' when strain-specific), rule.

    `pairs`: columns me49_gene, strain_gene, syntenic (bool) -- one row per ToxoDB ortholog pair of one strain.
    Rules, in order:
      1. syntenic ortholog(s): the one partner; with several, the partner of the same gene number, else the first
         by id ('syntenic' / 'syntenic_tiebreak');
      2. otherwise a non-syntenic ortholog, only when it is the strain gene's single ME49 partner AND that ME49
         gene has no syntenic partner of its own ('non_syntenic_unique') -- a family member never inflates a gene
         that is already measured through synteny;
      3. otherwise the strain gene keeps its own id as its own row ('strain_specific'; 'ambiguous_group' when it
         has several non-syntenic ME49 partners, a gene family with no one-to-one answer).
    Several strain genes may map to one ME49 gene (a gene split in one assembly); their reads are summed.
    """
    strain_genes = sorted(set(strain_genes))
    syn = pairs[pairs.syntenic]
    syn_by = syn.groupby('strain_gene').me49_gene.apply(lambda s: sorted(set(s))).to_dict()
    non_by = pairs[~pairs.syntenic].groupby('strain_gene').me49_gene.apply(lambda s: sorted(set(s))).to_dict()
    me49_with_syntenic = set(syn.me49_gene)
    rows = []
    for g in strain_genes:
        partners = syn_by.get(g, [])
        if partners:
            if len(partners) == 1:
                rows.append((g, partners[0], 'syntenic'))
            else:
                same = [p for p in partners if _number(p) == _number(g)]
                rows.append((g, (same or partners)[0], 'syntenic_tiebreak'))
            continue
        partners = [p for p in non_by.get(g, []) if p not in me49_with_syntenic]
        if len(partners) == 1 and len(non_by.get(g, [])) == 1:
            rows.append((g, partners[0], 'non_syntenic_unique'))
        elif non_by.get(g):
            rows.append((g, '', 'ambiguous_group'))
        else:
            rows.append((g, '', 'strain_specific'))
    return pd.DataFrame(rows, columns=['strain_gene', 'me49_gene', 'rule'])


def read_pairs(strain: str, orthologs: Path = ORTHOLOGS) -> pd.DataFrame:
    """The ToxoDB ortholog pairs of one strain (columns me49_gene, strain_gene, syntenic)."""
    organism = STRAINS[strain][0]
    t = pd.read_csv(orthologs, sep='\t', usecols=[0, 2, 5, 8], header=0, names=['me49_gene', 'strain_gene', 'organism', 'syntenic'],
                    dtype=str)
    t = t[t.organism == organism]
    return pd.DataFrame({'me49_gene': t.me49_gene, 'strain_gene': t.strain_gene, 'syntenic': t.syntenic.eq('yes')})


def tx2gene(build: str, root: Path = ROOT) -> pd.Series:
    t = pd.read_csv(root / 'references' / build / 'tx2gene.tsv', sep='\t', header=None, names=['tx', 'gene'], dtype=str)
    return t.set_index('tx')['gene']


def write_maps(root: Path = ROOT, orthologs: Path = ORTHOLOGS) -> dict:
    """catalogue/strain_ortholog_map_<strain>.tsv for GT1 and VEG; returns the rule counts."""
    out = {}
    for strain, (_org, _host, parasite) in STRAINS.items():
        genes = set(tx2gene(parasite, root))
        m = ortholog_map(read_pairs(strain, orthologs), genes)
        path = root / 'catalogue' / f'strain_ortholog_map_{strain}.tsv'
        m.to_csv(path, sep='\t', index=False)
        me49 = set(tx2gene('ME49', root))
        mapped = set(m.me49_gene[m.me49_gene != ''])
        out[strain] = dict(strain_genes=len(m), rules=m.rule.value_counts().to_dict(),
                           me49_genes_measured=len(mapped & me49), me49_genes_without_ortholog=len(me49 - mapped),
                           mapped_outside_me49_reference=len(mapped - me49), map=str(path), map_sha256=sha256(path),
                           orthologs=str(orthologs), orthologs_sha256=sha256(orthologs))
    (root / 'catalogue' / 'strain_ortholog_map.json').write_text(json.dumps(out, indent=1) + '\n')
    return out


def load_map(strain: str, root: Path = ROOT) -> pd.Series:
    m = pd.read_csv(root / 'catalogue' / f'strain_ortholog_map_{strain}.tsv', sep='\t', dtype=str, keep_default_na=False)
    return pd.Series(np.where(m.me49_gene != '', m.me49_gene, m.strain_gene), index=m.strain_gene)


# ----------------------------------------------------------------------------------------------- one run
def to_me49(count: pd.Series, tpm: pd.Series, length: pd.Series, mapping: pd.Series) -> tuple:
    """Strain-gene vectors -> ME49-gene vectors (strain-specific genes keep their ids). Counts and TPM are summed
    over the strain genes of one ME49 gene, length is their TPM-weighted mean. TPM is re-closed to 1e6."""
    target = mapping.reindex(count.index)
    target = target.where(target.notna(), pd.Series(count.index, index=count.index))
    c = count.groupby(target).sum()
    t = tpm.groupby(target).sum()
    w = (tpm * length).groupby(target).sum() / t.replace(0, np.nan)
    ln = w.fillna(length.groupby(target).mean())
    t = t / t.sum() * 1e6 if t.sum() > 0 else t * np.nan
    return c, t, ln


def read_table(path: Path, quantifier: str) -> pd.DataFrame:
    f = pd.read_csv(path, sep='\t')
    if quantifier == 'salmon':
        return pd.DataFrame({'tx': f['Name'], 'count': f['NumReads'], 'tpm': f['TPM'], 'length': f['EffectiveLength']})
    return pd.DataFrame({'tx': f['target_id'], 'count': f['est_counts'], 'tpm': f['tpm'], 'length': f['eff_length']})


def run_vectors(run_dir: Path, quantifier: str, build: str, t2g: pd.Series, mapping: pd.Series) -> tuple:
    """(count, tpm, length, host_share) of one own-strain run on ME49 ids."""
    f = read_table(run_dir / OWN_STRAIN_DIR / f'{quantifier}_{build}' / TABLES[quantifier], quantifier)
    f['gene'] = f.tx.map(t2g)
    if f.gene.isna().any():
        raise ValueError(f'Unmapped transcripts in {run_dir}/{OWN_STRAIN_DIR}/{quantifier}_{build}')
    g = f.groupby('gene')
    c, t = g['count'].sum(), g['tpm'].sum()
    length = (f.assign(w=f.tpm * f.length).groupby('gene').w.sum() / t.replace(0, np.nan)).fillna(g['length'].mean())
    host = c.index.str.startswith(HOST_PREFIX)
    share = float(c[host].sum() / c.sum()) if c.sum() else None
    c, t, length = to_me49(c[~host], t[~host], length[~host], mapping)
    return c, t, length, share


# ----------------------------------------------------------------------------------------------- readiness
def verify_table(path: Path, header: bytes) -> None:
    """The table's header and gzip CRC, as the RNA queue supervisor checks them."""
    with gzip.open(path, 'rb') as source:
        if source.readline(1024).rstrip(b'\r\n') != header:
            raise ValueError(f'wrong table header: {path}')
        row = source.readline(16384)
        if not row.strip() or len(row.rstrip(b'\r\n').split(b'\t')) != 5:
            raise ValueError(f'missing or malformed table rows: {path}')
        while source.read(1 << 20):
            pass


def verify_run(run_dir: Path, strain: str, cache: dict) -> bool:
    """Whether one run's own-strain quantification is complete and intact (cached by file signature)."""
    out = run_dir / OWN_STRAIN_DIR
    done = out / 'done.json'
    if not done.exists():
        return False
    builds = [STRAINS[strain][2], STRAINS[strain][1]]
    tables = [out / f'{q}_{b}' / TABLES[q] for b in builds for q in QUANTIFIERS]
    try:
        meta = json.loads(done.read_text())
        if meta.get('references') != builds or meta.get('kallisto_failed'):
            return False
        stamp = [[str(p), p.stat().st_size, p.stat().st_mtime_ns] for p in [done, *tables]]
    except (OSError, ValueError):
        return False
    key = str(run_dir)
    if cache.get(key) == stamp:
        return True
    try:
        for p in tables:
            verify_table(p, HEADERS['salmon' if p.name == TABLES['salmon'] else 'kallisto'])
    except (OSError, EOFError, ValueError, zlib.error):
        return False
    cache[key] = stamp
    return True


def strain_table(root: Path = ROOT) -> pd.DataFrame:
    return pd.read_csv(root / 'catalogue' / 'strain_reference.tsv', sep='\t', dtype=str, keep_default_na=False)


def ready(root: Path = ROOT, snapshot: Path | None = None, cache_path: Path | None = None) -> dict:
    """{study: {'runs': [...own-strain runs...], 'ready': bool, 'done': n, 'needed': n}} for every study with an
    own-strain run. With a snapshot, only the runs of its ME49_host matrix count (the matrix covers exactly them)."""
    table = strain_table(root)
    own = table[table.reference.isin(list(STRAINS)) & (table.decision == 'own_strain')]
    cache_path = cache_path or root / 'catalogue' / 'own_strain_verified.json'
    try:
        cache = json.loads(cache_path.read_text())
    except (OSError, ValueError):
        cache = {}
    out = {}
    for study, g in own.groupby('study'):
        runs = list(g.run_accession)
        if snapshot is not None:
            sheet = snapshot / 'matrices' / study / f'salmon_{COMPETITIVE}_samples.tsv'
            if not sheet.exists():
                continue
            present = set(pd.read_csv(sheet, sep='\t', usecols=['run_accession']).run_accession)
            runs = [r for r in runs if r in present]
            if not runs:
                continue
        strains = dict(zip(g.run_accession, g.reference))
        done = [r for r in runs if verify_run(root / 'rnaseq' / study / r, strains[r], cache)]
        out[study] = {'runs': runs, 'done': len(done), 'needed': len(runs), 'ready': len(done) == len(runs)}
    try:
        tmp = cache_path.with_suffix('.tmp')
        tmp.write_text(json.dumps(cache) + '\n')
        tmp.replace(cache_path)
    except OSError:
        pass
    return out


# ----------------------------------------------------------------------------------------------- build
def build_study(root: Path, snapshot: Path, study: str, table: pd.DataFrame, maps: dict, t2g: dict) -> dict:
    """Write <q>_own_strain.parquet + _samples.tsv for one study into a snapshot; returns its gene counts."""
    rows = table[table.study == study].set_index('run_accession')
    folder = snapshot / 'matrices' / study
    report = {'study': study}
    for q in QUANTIFIERS:
        base = pd.read_parquet(folder / f'{q}_{COMPETITIVE}.parquet')
        sheet = pd.read_csv(folder / f'{q}_{COMPETITIVE}_samples.tsv', sep='\t')
        counts, tpms, lengths, shares, used = {}, {}, {}, {}, {}
        for run in sheet.run_accession:
            ref = rows.reference.get(run, 'ME49') if run in rows.index else 'ME49'
            decision = rows.decision.get(run, 'stay_ME49') if run in rows.index else 'stay_ME49'
            if decision == 'own_strain' and ref in STRAINS:
                build = STRAINS[ref][1]
                c, t, ln, share = run_vectors(root / 'rnaseq' / study / run, q, build, t2g[build], maps[ref])
                counts[run], tpms[run], lengths[run], shares[run], used[run] = c, t, ln, share, build
            else:
                counts[run] = base['count'][run]
                tpms[run] = base['tpm'][run]
                lengths[run] = base['length'][run] if 'length' in base.columns.get_level_values(0) else base['tpm'][run] * np.nan
                used[run] = COMPETITIVE
        fields = {'count': pd.DataFrame(counts), 'tpm': pd.DataFrame(tpms), 'length': pd.DataFrame(lengths)}
        frame = pd.concat(fields, axis=1).astype('float32').sort_index()
        frame.index.name = base.index.name
        bad = ~frame.index.astype(str).str.match(GENE_PATTERN)
        if bad.any():
            raise ValueError(f'{study}: genes outside Toxoplasma in the own-strain matrix: {list(frame.index[bad][:3])}')
        frame.to_parquet(folder / f'{q}_{OWN}.parquet', compression='zstd', compression_level=19)
        s = sheet.copy()
        s['quantified_against'] = s.run_accession.map(used)
        s['strain'] = s.run_accession.map(rows.strain) if len(rows) else ''
        s['strain_type'] = s.run_accession.map(rows.strain_type) if len(rows) else ''
        own_runs = [r for r, b in used.items() if b != COMPETITIVE]
        if 'host_share' in s:
            s.loc[s.run_accession.isin(own_runs), 'host_share'] = s.run_accession.map(shares)
        s.to_csv(folder / f'{q}_{OWN}_samples.tsv', sep='\t', index=False)
        if q == 'salmon':
            own_cols = frame['tpm'][own_runs]
            me49_rows = frame.index.astype(str).str.startswith('TGME49_')
            report.update(runs=len(sheet), own_strain_runs=len(own_runs),
                          references=sorted({b for b in used.values()}),
                          genes_me49_host=int(base['tpm'].shape[0]),
                          rows_own_strain=int(frame.shape[0]),
                          me49_rows=int(me49_rows.sum()),
                          strain_specific_rows=int((~me49_rows).sum()),
                          me49_rows_missing_in_own_strain_runs=int(own_cols[me49_rows].isna().all(axis=1).sum()) if own_runs else 0)
    return report


def build(snapshot: Path, root: Path = ROOT, log_path: Path | None = None) -> dict:
    """Own-strain matrices for every ready study of a snapshot; manifest + switch log updated."""
    status = ready(root, snapshot)
    table = strain_table(root)
    maps = {s: load_map(s, root) for s in STRAINS}
    t2g = {STRAINS[s][1]: tx2gene(STRAINS[s][1], root) for s in STRAINS}
    manifest_path = snapshot / 'snapshot.json'
    manifest = json.loads(manifest_path.read_text())
    reports = []
    for study, st in sorted(status.items()):
        if not st['ready']:
            continue
        reports.append(build_study(root, snapshot, study, table, maps, t2g))
        print(f"{study}: own-strain matrices, {reports[-1]['own_strain_runs']} of {reports[-1]['runs']} runs on "
              f"{', '.join(reports[-1]['references'])}", flush=True)
    switched = [r['study'] for r in reports]
    manifest['own_strain'] = {
        'instruction': '123 (Einar 2026-12-05): own-strain references, studies replaced as they land',
        'matrix': f'matrices/<study>/<quantifier>_{OWN}.parquet answers the {COMPETITIVE} convention for these studies',
        'rule': ('type I runs on GT1 + human/mouse, type III on VEG + human/mouse (same build as ME49_host), mapped to '
                 'ME49 ids by ToxoDB syntenic orthologs (catalogue/strain_ortholog_map_<strain>.tsv); strain-specific '
                 'genes keep their own ids; other runs copied from their ME49_host column; ME49 genes with no ortholog '
                 'in a run strain are NaN there'),
        'strain_table_sha256': sha256(root / 'catalogue' / 'strain_reference.tsv'),
        'ortholog_maps_sha256': {s: sha256(root / 'catalogue' / f'strain_ortholog_map_{s}.tsv') for s in STRAINS},
        'studies': reports,
        'pending': {s: {k: v for k, v in st.items() if k != 'runs'} for s, st in sorted(status.items()) if not st['ready']}}
    for path in sorted((snapshot / 'matrices').glob(f'*/*_{OWN}*')):
        manifest['outputs'][str(path.relative_to(snapshot))] = sha256(path)
    manifest_path.write_text(json.dumps(manifest, indent=2) + '\n')
    log_switches(reports, snapshot, log_path or root / 'catalogue' / 'strain_switch_log.tsv')
    return {'switched': switched, 'pending': len(manifest['own_strain']['pending'])}


def log_switches(reports: list, snapshot: Path, log_path: Path) -> None:
    """Append each study switched for the first time (or with a changed run count) to the switch log."""
    cols = ['switched_at', 'study', 'runs', 'own_strain_runs', 'references', 'genes_me49_host', 'rows_own_strain',
            'me49_rows', 'strain_specific_rows', 'me49_rows_missing_in_own_strain_runs', 'snapshot']
    old = pd.read_csv(log_path, sep='\t', dtype=str) if log_path.exists() else pd.DataFrame(columns=cols)
    seen = {(r.study, str(r.own_strain_runs)) for r in old.itertuples()}
    new = [dict(switched_at=time.strftime('%Y-%m-%dT%H:%M:%S'), snapshot=str(snapshot),
                **{k: (','.join(v) if isinstance(v, list) else v) for k, v in r.items() if k in cols})
           for r in reports if (r['study'], str(r['own_strain_runs'])) not in seen]
    if new:
        pd.concat([old, pd.DataFrame(new)], ignore_index=True)[cols].to_csv(log_path, sep='\t', index=False)


def validate(snapshot: Path) -> dict:
    """Checks the snapshot worker runs on the own-strain matrices: run coverage equals the study ME49_host matrix,
    no host rows, Toxoplasma ids only, finite non-negative values, TPM closed where measured."""
    n = 0
    for table in sorted((snapshot / 'matrices').glob(f'*/*_{OWN}.parquet')):
        q = table.stem.split('_', 1)[0]
        frame = pd.read_parquet(table)
        sheet = pd.read_csv(table.with_name(table.stem + '_samples.tsv'), sep='\t')
        base = pd.read_csv(table.with_name(f'{q}_{COMPETITIVE}_samples.tsv'), sep='\t')
        if set(sheet.run_accession) != set(base.run_accession) or sheet.run_accession.duplicated().any():
            raise ValueError(f'Own-strain sample coverage differs from {COMPETITIVE}: {table}')
        if frame.index.has_duplicates or not frame.index.astype(str).str.match(GENE_PATTERN).all():
            raise ValueError(f'Own-strain matrix rows are not unique Toxoplasma genes: {table}')
        for field in ('count', 'tpm', 'length'):
            if set(frame[field].columns) != set(sheet.run_accession):
                raise ValueError(f'Own-strain matrix coverage mismatch: {table}/{field}')
        values = frame[['count', 'tpm']].to_numpy()
        if np.isinf(values).any() or (values < 0).any():
            raise ValueError(f'Invalid numeric value: {table}')
        totals = frame['tpm'].sum(axis=0, min_count=1).dropna()
        if len(totals) and not np.allclose(totals, 1e6, rtol=1e-3, atol=1):
            raise ValueError(f'TPM closure mismatch: {table}')
        n += 1
    return {'own_strain_matrices': n}


def progress(root: Path = ROOT) -> str:
    """Strain ref: runs done / runs planned, studies switched / studies to switch."""
    table = strain_table(root)
    own = table[table.decision == 'own_strain']
    status = ready(root)
    done = sum(s['done'] for s in status.values())
    log_path = root / 'catalogue' / 'strain_switch_log.tsv'
    switched = set(pd.read_csv(log_path, sep='\t', dtype=str).study) if log_path.exists() else set()
    return (f"Strain ref: {done}/{len(own)} runs, {len(switched)}/{own.study.nunique()} studies switched"
            f" ({sum(s['ready'] for s in status.values())} ready)")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--root', type=Path, default=ROOT)
    sub = p.add_subparsers(dest='cmd', required=True)
    sub.add_parser('map')
    sub.add_parser('ready')
    b = sub.add_parser('build')
    b.add_argument('--snapshot', type=Path, required=True)
    v = sub.add_parser('validate')
    v.add_argument('--snapshot', type=Path, required=True)
    sub.add_parser('progress')
    a = p.parse_args(argv)
    if a.cmd == 'map':
        print(json.dumps(write_maps(a.root), indent=1))
    elif a.cmd == 'ready':
        print(json.dumps({s: {k: v for k, v in st.items() if k != 'runs'} for s, st in ready(a.root).items()}, indent=1))
    elif a.cmd == 'build':
        print(json.dumps(build(a.snapshot, a.root)))
    elif a.cmd == 'validate':
        print(json.dumps(validate(a.snapshot)))
    else:
        print(progress(a.root))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
