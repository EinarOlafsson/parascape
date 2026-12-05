"""Instruction 123: own-strain references -- ortholog mapping to ME49 ids, the per-study reference choice, and the
curated strain decision per run."""
import gzip
import json

import numpy as np
import pandas as pd
import pytest

from scripts import own_strain_matrices as O
from scripts import strain_reference as S
from parascape import expression_contrast as X


# ------------------------------------------------------------------------------------------- ortholog map
def test_ortholog_map_prefers_synteny_and_never_inflates_a_syntenic_gene():
    pairs = pd.DataFrame([
        ('TGME49_100', 'TGGT1_100', True),                       # 1:1 syntenic
        ('TGME49_200', 'TGGT1_200A', True), ('TGME49_200', 'TGGT1_200B', True),   # gene split in GT1: both -> 200
        ('TGME49_300', 'TGGT1_300', True), ('TGME49_301', 'TGGT1_300', True),     # two partners: same number wins
        ('TGME49_400', 'TGGT1_999', False),                      # unique non-syntenic, 400 has no syntenic partner
        ('TGME49_100', 'TGGT1_555', False),                      # non-syntenic onto a syntenic gene: kept apart
        ('TGME49_500', 'TGGT1_777', False), ('TGME49_501', 'TGGT1_777', False),   # family: ambiguous, kept apart
    ], columns=['me49_gene', 'strain_gene', 'syntenic'])
    genes = ['TGGT1_100', 'TGGT1_200A', 'TGGT1_200B', 'TGGT1_300', 'TGGT1_999', 'TGGT1_555', 'TGGT1_777', 'TGGT1_888']
    m = O.ortholog_map(pairs, genes).set_index('strain_gene')
    assert m.loc['TGGT1_100'].tolist() == ['TGME49_100', 'syntenic']
    assert m.loc[['TGGT1_200A', 'TGGT1_200B'], 'me49_gene'].tolist() == ['TGME49_200', 'TGME49_200']
    assert m.loc['TGGT1_300'].tolist() == ['TGME49_300', 'syntenic_tiebreak']
    assert m.loc['TGGT1_999'].tolist() == ['TGME49_400', 'non_syntenic_unique']
    assert m.loc['TGGT1_555'].tolist() == ['', 'ambiguous_group']
    assert m.loc['TGGT1_777'].tolist() == ['', 'ambiguous_group']
    assert m.loc['TGGT1_888'].tolist() == ['', 'strain_specific']


def test_to_me49_sums_split_genes_keeps_strain_specific_rows_and_recloses_tpm():
    mapping = pd.Series({'TGGT1_200A': 'TGME49_200', 'TGGT1_200B': 'TGME49_200', 'TGGT1_888': 'TGGT1_888'})
    count = pd.Series({'TGGT1_200A': 10.0, 'TGGT1_200B': 30.0, 'TGGT1_888': 5.0})
    tpm = pd.Series({'TGGT1_200A': 100.0, 'TGGT1_200B': 300.0, 'TGGT1_888': 100.0})
    length = pd.Series({'TGGT1_200A': 1000.0, 'TGGT1_200B': 2000.0, 'TGGT1_888': 500.0})
    c, t, ln = O.to_me49(count, tpm, length, mapping)
    assert c['TGME49_200'] == 40 and c['TGGT1_888'] == 5
    assert t.sum() == pytest.approx(1e6) and t['TGME49_200'] == pytest.approx(8e5)
    assert ln['TGME49_200'] == pytest.approx((100 * 1000 + 300 * 2000) / 400)


# ------------------------------------------------------------------------------------------- study build
def _table(path, q, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    head = ('Name\tLength\tEffectiveLength\tTPM\tNumReads\n' if q == 'salmon'
            else 'target_id\tlength\teff_length\test_counts\ttpm\n')
    body = ''.join((f'{tx}\t{ln}\t{ln}\t{t}\t{c}\n' if q == 'salmon' else f'{tx}\t{ln}\t{ln}\t{c}\t{t}\n')
                   for tx, ln, t, c in rows)
    with gzip.open(path, 'wt') as fh:
        fh.write(head + body)


@pytest.fixture
def store(tmp_path):
    root, snap = tmp_path / 'store', tmp_path / 'snap'
    (root / 'catalogue').mkdir(parents=True)
    for b in ('GT1_host', 'VEG_host'):
        d = root / 'references' / b
        d.mkdir(parents=True)
        (d / 'tx2gene.tsv').write_text('g1\tTGGT1_100\ng2\tTGGT1_888\nh1\tHOST:ENSG1\n')
    for s in ('GT1', 'VEG'):
        pd.DataFrame({'strain_gene': ['TGGT1_100', 'TGGT1_888'], 'me49_gene': ['TGME49_100', ''],
                      'rule': ['syntenic', 'strain_specific']}).to_csv(
            root / 'catalogue' / f'strain_ortholog_map_{s}.tsv', sep='\t', index=False)
    pd.DataFrame([
        dict(study='S', run_accession='R1', strain='RH', strain_type='I', reference='GT1', decision='own_strain'),
        dict(study='S', run_accession='R2', strain='ME49', strain_type='II', reference='ME49', decision='stay_ME49'),
    ]).to_csv(root / 'catalogue' / 'strain_reference.tsv', sep='\t', index=False)
    # R1's own-strain outputs
    own = root / 'rnaseq' / 'S' / 'R1' / 'own_strain'
    for q in O.QUANTIFIERS:
        for b in ('GT1', 'GT1_host'):
            _table(own / f'{q}_{b}' / O.TABLES[q], q, [('g1', 1000, 600000, 60), ('g2', 500, 200000, 10),
                                                      ('h1', 800, 200000, 30)])
    (own / 'done.json').write_text(json.dumps({'references': ['GT1', 'GT1_host'], 'kallisto_failed': {}}))
    # the snapshot's ME49_host matrices: TGME49_100 and TGME49_200 for both runs
    folder = snap / 'matrices' / 'S'
    folder.mkdir(parents=True)
    genes = ['TGME49_100', 'TGME49_200']
    for q in O.QUANTIFIERS:
        frame = pd.concat({'count': pd.DataFrame({'R1': [5.0, 5.0], 'R2': [7.0, 3.0]}, index=genes),
                           'tpm': pd.DataFrame({'R1': [5e5, 5e5], 'R2': [7e5, 3e5]}, index=genes),
                           'length': pd.DataFrame({'R1': [1000.0, 900.0], 'R2': [1000.0, 900.0]}, index=genes)},
                          axis=1).astype('float32')
        frame.to_parquet(folder / f'{q}_ME49_host.parquet')
        pd.DataFrame({'run_accession': ['R1', 'R2'], 'host_share': [0.5, 0.5]}).to_csv(
            folder / f'{q}_ME49_host_samples.tsv', sep='\t', index=False)
    (snap / 'snapshot.json').write_text(json.dumps({'outputs': {}}))
    return root, snap


def test_a_ready_study_gets_own_strain_matrices_beside_the_me49_ones(store):
    root, snap = store
    assert O.ready(root, snap)['S']['ready']
    result = O.build(snap, root)
    assert result['switched'] == ['S']
    m = pd.read_parquet(snap / 'matrices' / 'S' / 'salmon_own_strain.parquet')
    me49 = pd.read_parquet(snap / 'matrices' / 'S' / 'salmon_ME49_host.parquet')
    # the type II run is the ME49_host column, unchanged
    assert m['tpm']['R2'].dropna().to_dict() == me49['tpm']['R2'].to_dict()
    # the type I run: GT1 genes on ME49 ids, the strain-specific gene as its own row, host dropped, TPM re-closed
    assert m['count'].loc['TGME49_100', 'R1'] == 60 and m['count'].loc['TGGT1_888', 'R1'] == 10
    assert np.isnan(m['tpm'].loc['TGME49_200', 'R1'])        # no GT1 ortholog: missing, never zero
    assert np.isnan(m['tpm'].loc['TGGT1_888', 'R2'])
    assert m['tpm']['R1'].sum() == pytest.approx(1e6, rel=1e-5)
    sheet = pd.read_csv(snap / 'matrices' / 'S' / 'salmon_own_strain_samples.tsv', sep='\t').set_index('run_accession')
    assert sheet.loc['R1', 'quantified_against'] == 'GT1_host' and sheet.loc['R2', 'quantified_against'] == 'ME49_host'
    assert sheet.loc['R1', 'host_share'] == pytest.approx(30 / 100)
    assert O.validate(snap) == {'own_strain_matrices': 2}
    manifest = json.loads((snap / 'snapshot.json').read_text())
    assert 'matrices/S/salmon_own_strain.parquet' in manifest['outputs']
    log = pd.read_csv(root / 'catalogue' / 'strain_switch_log.tsv', sep='\t')
    assert log.study.tolist() == ['S'] and int(log.strain_specific_rows[0]) == 1
    O.build(snap, root)                                         # a rebuild logs nothing new
    assert len(pd.read_csv(root / 'catalogue' / 'strain_switch_log.tsv', sep='\t')) == 1


def test_a_study_with_an_unfinished_own_strain_run_is_not_switched(store):
    root, snap = store
    (root / 'rnaseq' / 'S' / 'R1' / 'own_strain' / 'done.json').unlink()
    assert not O.ready(root, snap)['S']['ready']
    assert O.build(snap, root)['switched'] == []
    assert not (snap / 'matrices' / 'S' / 'salmon_own_strain.parquet').exists()


def test_the_me49_host_convention_reads_the_own_strain_matrix_and_can_be_turned_off(store, tmp_path):
    root, snap = store
    O.build(snap, root)
    assert X.matrix_reference('S', 'salmon', 'ME49_host', str(snap)) == 'own_strain'
    assert X.matrix_reference('S', 'salmon', 'ME49_host', str(snap), own_strain=False) == 'ME49_host'
    counts, tpm, _len, samples = X.load('S', 'salmon', 'ME49_host', str(snap))
    assert 'TGGT1_888' in counts.index and set(samples.run_accession) == {'R1', 'R2'}
    counts, *_ = X.load('S', 'salmon', 'ME49_host', str(snap), own_strain=False)
    assert 'TGGT1_888' not in counts.index


# ------------------------------------------------------------------------------------------- strain decisions
def _row(**kw):
    base = dict(study='STUDYX', run_accession='R', scientific_name='Toxoplasma gondii', sample_title='',
                sample_alias='', references=['ME49', 'ME49_host'], instrument_model='Illumina')
    return {**base, **kw}


def test_a_strain_named_in_the_run_decides_its_reference():
    d = S.decide(_row(), {'strain': 'RHdeltaku80'}, '')
    assert (d['strain_type'], d['reference'], d['decision']) == ('I', 'GT1', 'own_strain')
    d = S.decide(_row(), {'strain': 'VEG'}, '')
    assert (d['reference'], d['decision']) == ('VEG', 'own_strain')
    d = S.decide(_row(), {'parasite strain': 'Prugniaud'}, '')
    assert (d['strain_type'], d['reference'], d['decision']) == ('II', 'ME49', 'stay_ME49')


def test_host_fields_gene_ids_and_atypical_strains_never_switch_a_run():
    d = S.decide(_row(), {'mouse strain': 'RH-like', 'genotype': 'TGME49_279420 knockout'}, '')
    assert d['strain_type'] == 'unstated' and d['decision'] == 'stay_ME49'
    d = S.decide(_row(), {'strain': 'TgCATBr9'}, '')
    assert d['strain_type'] == 'atypical' and d['decision'] == 'stay_ME49'


def test_uninfected_samples_and_hosts_without_an_own_strain_build_stay_on_me49():
    d = S.decide(_row(sample_alias='Neutrophil Mock 1'), {}, '')
    assert d['reason'] == 'uninfected host sample'
    d = S.decide(_row(references=['ME49', 'ME49_pig']), {'strain': 'RH'}, '')
    assert d['decision'] == 'stay_ME49' and 'ME49_pig' in d['reason']


def test_a_curated_study_strain_applies_only_where_the_run_names_none():
    d = S.decide(_row(study='GSE99395'), {}, '')
    assert (d['strain_type'], d['reference'], d['citation']) == ('I', 'GT1', 'PMID 29228904')
    d = S.decide(_row(study='PRJNA642650', sample_alias='12_type III_TINs'), {}, '')
    assert (d['strain'], d['reference']) == ('CEP', 'VEG')
