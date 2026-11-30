"""P. falciparum RNA-seq gets its own snapshot; it never shares a matrix with Toxoplasma.

A P. falciparum study is quantified against Pf3D7 (parasite only) and Pf3D7_host (parasite + human, the
competitive build). Its snapshot has the same layout as the Toxoplasma one, so the same readers load it,
but it is built from its own plan, in its own folder, and every row of another organism is refused.
"""
import json
import sys

import pandas as pd
import pytest

from scripts.build_rna_snapshot import build, sha256
from parascape import expression_contrast as X
from parascape import rna_organisms as O
from tests.test_rna_host_builds import _write_table

TABLES = {  # tx, length, effective length, TPM, count
    'Pf3D7_host': [('pf1', 100, 100, 100, 2), ('pf2', 300, 300, 300, 3), ('pf3', 200, 200, 0, 0),
                   ('hs', 500, 500, 600, 5)],
    'Pf3D7': [('pf1', 100, 100, 250000, 4), ('pf2', 300, 300, 750000, 6), ('pf3', 200, 200, 0, 0)],
}
PARASITE = 'pf1\tPF3D7_0100100\npf2\tPF3D7_0100100\npf3\tPF3D7_0100200\n'
MAPS = {'Pf3D7_host': PARASITE + 'hs\tHOST:ENSG00000000001.1\n', 'Pf3D7': PARASITE}


@pytest.fixture
def pf_inputs(tmp_path):
    """One P. falciparum study, two runs, both quantified against Pf3D7 and Pf3D7_host and verified."""
    root = tmp_path / 'source'
    for ref, mapping in MAPS.items():
        d = root / 'references' / ref
        d.mkdir(parents=True)
        (d / 'tx2gene.tsv').write_text(mapping)
        (d / 'reference.json').write_text(json.dumps({'name': ref}))
    evidence, plan = {}, []
    for run in ('SRR1', 'SRR2'):
        folder = root / 'rnaseq' / 'pf_study' / run
        folder.mkdir(parents=True)
        row = {'study': 'pf_study', 'run_accession': run, 'references': ['Pf3D7', 'Pf3D7_host'],
               'salmon': 'test-salmon', 'kallisto': 'test-kallisto', 'sample_title': f'ring stage {run}',
               'scientific_name': 'Plasmodium falciparum 3D7'}
        (folder / 'done.json').write_text(json.dumps(row))
        hashes = {}
        for ref in MAPS:
            for q in X.QUANTIFIERS:
                d = folder / f'{q}_{ref}'
                d.mkdir()
                p = d / ('quant.sf.gz' if q == 'salmon' else 'abundance.tsv.gz')
                _write_table(p, q, TABLES[ref])
                hashes[str(p)] = sha256(p)
        evidence[f'pf_study/{run}'] = {'sha256': hashes}
        plan.append(row)
    verified = tmp_path / 'verified.json'
    verified.write_text(json.dumps(evidence))
    plan_path = tmp_path / 'plan.jsonl'
    plan_path.write_text(''.join(json.dumps(r) + '\n' for r in plan))
    return root, verified, plan_path, tmp_path / 'snapshot'


def test_toxoplasma_profile_is_the_existing_constants():
    o = O.TOXOPLASMA
    assert o.competitive is X.HOST_REFERENCES and o.default_competitive == X.COMPETITIVE
    assert o.references == X.REFERENCES
    for ref in X.HOST_REFERENCES:
        assert o.is_competitive(ref) and o.host_label(ref) == X.host_label(ref)
    for gene in ('HOST:ENSG00000000001.1', 'HOST:ENSMUSG00000000001.1', 'HOST:ENSRNOG00000000001.1', 'TGME49_1'):
        for ref in X.HOST_REFERENCES:
            assert o.host_species(gene, ref) == X.host_species(gene, ref)
    assert not o.is_competitive('Pf3D7_host') and not O.PLASMODIUM.is_competitive('ME49_host')


def test_rows_belong_to_exactly_one_organism():
    assert O.organism_of(['ME49', 'ME49_host']) is O.TOXOPLASMA
    assert O.organism_of(['ME49', 'ME49_goat']) is O.TOXOPLASMA       # unlabelled host: still Toxoplasma
    assert O.organism_of(['Pf3D7', 'Pf3D7_host']) is O.PLASMODIUM
    with pytest.raises(ValueError, match='more than one organism'):
        O.organism_of(['ME49', 'Pf3D7_host'])


def test_pf_study_builds_its_own_snapshot(pf_inputs):
    root, verified, plan, out = pf_inputs
    build(root, verified, plan, out, organism='pf')
    manifest = json.loads((out / 'snapshot.json').read_text())
    assert manifest['organism'] == 'pf' and manifest['references'] == ['Pf3D7_host']
    assert manifest['study_host_reference'] == {'pf_study': 'Pf3D7_host'}
    assert manifest['host_references']['Pf3D7_host']['host_species'] == ['human']
    assert not (out / X.HOST_MATRIX_DIR).exists()           # human rows dropped, as for ME49_host
    for q in X.QUANTIFIERS:
        counts, tpm, _length, samples = X.load('pf_study', q, 'Pf3D7_host', str(out))
        assert list(counts.index) == ['PF3D7_0100100', 'PF3D7_0100200']
        assert counts.loc['PF3D7_0100100', 'SRR1'] == 5
        assert tpm['SRR1'].sum() == pytest.approx(1e6)
        assert samples.host_share.iloc[0] == pytest.approx(.5)
        assert set(samples.host_species) == {'human'}
    for relative, digest in manifest['outputs'].items():
        assert sha256(out / relative) == digest


def test_pf_alternative_build_is_added(pf_inputs, monkeypatch):
    from scripts import extend_rna_references as E
    root, verified, plan, out = pf_inputs
    build(root, verified, plan, out, organism='pf')
    monkeypatch.setattr(sys, 'argv', ['extend', '--root', str(root), '--snapshot', str(out),
                                      '--verified', str(verified), '--organism', 'pf'])
    E.main()
    manifest = json.loads((out / 'snapshot.json').read_text())
    assert manifest['references'] == ['Pf3D7', 'Pf3D7_host'] and list(manifest['reference_variants']) == ['Pf3D7']
    assert sorted(p.name for p in (out / 'matrices/pf_study').glob('*.parquet')) == [
        'kallisto_Pf3D7.parquet', 'kallisto_Pf3D7_host.parquet', 'salmon_Pf3D7.parquet', 'salmon_Pf3D7_host.parquet']
    counts, tpm, _length, _samples = X.load('pf_study', 'salmon', 'Pf3D7', str(out))
    assert counts.loc['PF3D7_0100100', 'SRR2'] == 10 and tpm['SRR2'].sum() == pytest.approx(1e6)
    # A Toxoplasma extension of a P. falciparum snapshot is refused.
    monkeypatch.setattr(sys, 'argv', ['extend', '--root', str(root), '--snapshot', str(out), '--verified', str(verified)])
    with pytest.raises(ValueError, match='holds pf, not toxoplasma'):
        E.main()


def test_pf_rows_never_enter_a_toxoplasma_snapshot(pf_inputs):
    root, verified, plan, out = pf_inputs
    with pytest.raises(ValueError, match='not a Toxoplasma gondii run'):
        build(root, verified, plan, out)
    assert not (out / 'snapshot.json').exists()


def test_toxoplasma_rows_never_enter_a_pf_snapshot(pf_inputs):
    root, verified, plan, out = pf_inputs
    rows = [json.loads(line) for line in plan.read_text().splitlines()]
    rows.append({**rows[0], 'study': 'toxo_study', 'references': ['ME49', 'ME49_host']})
    plan.write_text(''.join(json.dumps(r) + '\n' for r in rows))
    with pytest.raises(ValueError, match='not a Plasmodium falciparum 3D7 run'):
        build(root, verified, plan, out, organism='pf')


def test_toxoplasma_genes_in_a_pf_build_are_refused(pf_inputs):
    root, verified, plan, out = pf_inputs
    mapping = root / 'references/Pf3D7_host/tx2gene.tsv'
    mapping.write_text(mapping.read_text().replace('PF3D7_0100200', 'TGME49_200'))
    with pytest.raises(ValueError, match='Genes outside Plasmodium falciparum 3D7'):
        build(root, verified, plan, out, organism='pf')
