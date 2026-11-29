"""Studies of non-human/mouse host cells enter the snapshot through their own competitive build.

Parasite rows of a rat study read exactly like those of a human study under the ME49_host convention;
its host rows are kept apart, labelled rat, and never reach the parasite matrices or the human/mouse axis.
"""
import gzip
import json

import pandas as pd
import pytest

from scripts.build_rna_snapshot import build, sha256
from parascape import expression_contrast as X
from parascape import rna_profiles as R

TABLES = {  # tx, length, effective length, TPM, count
    'ME49_host': [('tx1', 100, 100, 100, 2), ('tx2', 300, 300, 300, 3), ('tx3', 200, 200, 0, 0),
                  ('hs', 500, 500, 600, 5)],
    'ME49_rat': [('tx1', 100, 100, 100, 2), ('tx2', 300, 300, 300, 3), ('tx3', 200, 200, 0, 0),
                 ('rn1', 500, 500, 450, 4), ('rn2', 500, 500, 150, 1)],
}
MAPS = {'ME49_host': 'hs\tHOST:ENSG00000000001.1\n',
        'ME49_rat': 'rn1\tHOST:ENSRNOG00000000001.1\nrn2\tHOST:ENSRNOG00000000002.1\n'}


def _write_table(path, q, rows):
    headers = ('Name\tLength\tEffectiveLength\tTPM\tNumReads\n' if q == 'salmon'
               else 'target_id\tlength\teff_length\test_counts\ttpm\n')
    with gzip.open(path, 'wt') as f:
        f.write(headers)
        for tx, length, effective, tpm, count in rows:
            values = (tx, length, effective, tpm, count) if q == 'salmon' else (tx, length, effective, count, tpm)
            f.write('\t'.join(map(str, values)) + '\n')


@pytest.fixture
def inputs(tmp_path):
    """A human study (ME49_host) and a rat study (ME49 + ME49_rat), both fully verified."""
    root = tmp_path / 'source'
    for ref, extra in MAPS.items():
        d = root / 'references' / ref
        d.mkdir(parents=True)
        (d / 'tx2gene.tsv').write_text('tx1\tTGME49_1\ntx2\tTGME49_1\ntx3\tTGME49_2\n' + extra)
        (d / 'reference.json').write_text(json.dumps({'name': ref, 'sha256': {}}))
    evidence, plan = {}, []
    for study, ref in (('human_study', 'ME49_host'), ('rat_study', 'ME49_rat')):
        for run in ('SRR1', 'SRR2'):
            folder = root / 'rnaseq' / study / run
            folder.mkdir(parents=True)
            refs = ['ME49', ref]
            row = {'study': study, 'run_accession': run, 'references': refs,
                   'salmon': 'test-salmon', 'kallisto': 'test-kallisto', 'sample_title': f'infected {run}'}
            (folder / 'done.json').write_text(json.dumps(row))
            hashes = {}
            for q in X.QUANTIFIERS:
                d = folder / f'{q}_{ref}'
                d.mkdir()
                p = d / ('quant.sf.gz' if q == 'salmon' else 'abundance.tsv.gz')
                _write_table(p, q, TABLES[ref])
                hashes[str(p)] = sha256(p)
            evidence[f'{study}/{run}'] = {'sha256': hashes}
            plan.append(row)
    verified = tmp_path / 'verified.json'
    verified.write_text(json.dumps(evidence))
    plan_path = tmp_path / 'plan.jsonl'
    plan_path.write_text(''.join(json.dumps(r) + '\n' for r in plan))
    return root, verified, plan_path, tmp_path / 'snapshot'


def test_rat_study_is_built_against_its_own_host_and_reads_like_a_human_one(inputs):
    root, verified, plan, out = inputs
    build(root, verified, plan, out)
    manifest = json.loads((out / 'snapshot.json').read_text())
    assert manifest['excluded_verified_runs'] == []
    assert manifest['study_host_reference'] == {'human_study': 'ME49_host', 'rat_study': 'ME49_rat'}
    assert manifest['host_references']['ME49_rat']['host_species'] == ['rat']
    assert {e['study']: e['host_species'] for e in manifest['studies']} == {
        'human_study': 'human + mouse', 'rat_study': 'rat'}
    assert (out / 'matrices/rat_study/salmon_ME49_rat.parquet').exists()
    assert not (out / 'matrices/rat_study/salmon_ME49_host.parquet').exists()
    for q in X.QUANTIFIERS:
        human = X.load('human_study', q, 'ME49_host', str(out))
        rat = X.load('rat_study', q, 'ME49_host', str(out))      # the convention resolves to ME49_rat
        for a, b in zip(human[:3], rat[:3]):
            pd.testing.assert_frame_equal(a, b)                  # identical parasite rows and values
        assert not rat[0].index.str.startswith('HOST:').any()
        assert set(rat[3].host_reference) == {'ME49_rat'} and set(rat[3].host_species) == {'rat'}
        assert rat[3].host_share.iloc[0] == pytest.approx(.5)
        # Host rows: kept, exact rat ids, closed to 1e6 over host genes, never in a parasite matrix.
        hc, ht, _hl, hs = X.load_host('rat_study', q, str(out))
        assert list(hc.index) == ['HOST:ENSRNOG00000000001.1', 'HOST:ENSRNOG00000000002.1']
        assert hc.loc['HOST:ENSRNOG00000000001.1', 'SRR1'] == 4
        assert ht['SRR1'].sum() == pytest.approx(1e6) and ht.loc['HOST:ENSRNOG00000000001.1', 'SRR1'] == pytest.approx(75e4)
        assert set(hs.host_species) == {'rat'}
        with pytest.raises(FileNotFoundError):
            X.load_host('human_study', q, str(out))            # human/mouse host rows stay outside the snapshot
    hosts = X.host_available(str(out))
    assert set(zip(hosts.study, hosts.host_species)) == {('rat_study', 'rat')}
    for relative, digest in manifest['outputs'].items():
        assert sha256(out / relative) == digest
    assert any(k.startswith('host_matrices/rat_study/') for k in manifest['outputs'])


def test_convention_selection_includes_own_species_builds(inputs):
    root, verified, plan, out = inputs
    build(root, verified, plan, out)
    available = X.available(str(out))
    rat = available[available.study == 'rat_study']
    assert set(rat.reference) == {'ME49_rat'} and set(rat.convention) == {'ME49_host'}
    d = R.profiles('TGME49_1', root=str(out))
    assert set(d.study) == {'human_study', 'rat_study'}
    assert set(d[d.study == 'rat_study'].reference) == {'ME49_rat'}
    assert set(d.convention) == {'ME49_host'}
    assert set(d[d.study == 'rat_study'].host_species) == {'rat'}
    assert set(R.profiles('TGME49_1', reference='ME49_rat', root=str(out)).study) == {'rat_study'}
    # QC is per built file: ME49_host QC holds the human study only, ME49_rat QC the rat study.
    assert set(R.technical_qc('salmon', 'ME49_host', str(out)).study) == {'human_study'}
    assert set(R.technical_qc('salmon', 'ME49_rat', str(out)).study) == {'rat_study'}


def test_host_genes_from_another_species_are_refused(inputs):
    root, verified, plan, out = inputs
    mapping = root / 'references/ME49_rat/tx2gene.tsv'
    mapping.write_text(mapping.read_text().replace('HOST:ENSRNOG00000000002.1', 'HOST:ENSG00000000002.1'))
    with pytest.raises(ValueError, match='outside rat'):
        build(root, verified, plan, out)


def test_two_competitive_builds_for_one_run_are_refused(inputs):
    root, verified, plan, out = inputs
    rows = [json.loads(line) for line in plan.read_text().splitlines()]
    rows[-1]['references'] = ['ME49', 'ME49_rat', 'ME49_host']
    plan.write_text(''.join(json.dumps(r) + '\n' for r in rows))
    with pytest.raises(ValueError, match='more than one competitive'):
        build(root, verified, plan, out)


def test_unlabelled_host_build_is_listed_not_mixed(inputs):
    root, verified, plan, out = inputs
    rows = [json.loads(line) for line in plan.read_text().splitlines()]
    for r in rows:
        if r['study'] == 'rat_study':
            r['references'] = ['ME49', 'ME49_goat']
    plan.write_text(''.join(json.dumps(r) + '\n' for r in rows))
    build(root, verified, plan, out)
    manifest = json.loads((out / 'snapshot.json').read_text())
    assert {e['key'] for e in manifest['excluded_verified_runs']} == {'rat_study/SRR1', 'rat_study/SRR2'}
    assert not (out / 'matrices/rat_study').exists()


def test_ambiguous_convention_on_disk_is_refused(inputs):
    root, verified, plan, out = inputs
    build(root, verified, plan, out)
    d = out / 'matrices/rat_study'
    (d / 'salmon_ME49_pig.parquet').write_bytes((d / 'salmon_ME49_rat.parquet').read_bytes())
    with pytest.raises(ValueError, match='more than one competitive'):
        X.load('rat_study', 'salmon', 'ME49_host', str(out))
    assert X.host_species('HOST:ENSSSCG00000010044.5', 'ME49_pig') == 'pig'
    assert X.host_species('HOST:ENSGALG00000000001.1', 'ME49_host') is None   # chicken is not human
