"""The P. falciparum RNA-seq snapshot ships as its own release component, `rnaseq_pf/`, packed per study like
the Toxoplasma `rnaseq/`, and the Pf gene space reads it while Toxoplasma reads exactly what it did."""
import json
import shutil
import tarfile

import numpy as np
import pandas as pd
import pytest

from parascape import expression_contrast as X
from parascape import rna_organisms as O
from parascape import rna_profiles as R
from parascape import store
from scripts.build_data_release import build as build_release
from scripts.build_rna_snapshot import build, sha256
from scripts.stage_rnaseq_pf import DEFAULT_EXCLUSIONS, stage
from tests.test_rna_organisms import pf_inputs  # noqa: F401  (fixture)


@pytest.fixture
def pf_snapshot(pf_inputs):  # noqa: F811
    root, verified, plan, out = pf_inputs
    build(root, verified, plan, out, organism='pf')
    pd.DataFrame({'run_accession': ['SRR1', 'SRR2'], 'study': 'pf_study'}).to_csv(
        out / 'sample_design.tsv', sep='\t', index=False)
    m = json.loads((out / 'snapshot.json').read_text())
    m['outputs']['sample_design.tsv'] = sha256(out / 'sample_design.tsv')
    m['sample_design'] = {'rows': 2}
    (out / 'snapshot.json').write_text(json.dumps(m))
    return out


def _with_bad_study(snap, name='PRJNA1001644'):
    """A second study that review rejects: a copy of the first, listed in the manifest like any other."""
    for sub in ('matrices',):
        shutil.copytree(snap / sub / 'pf_study', snap / sub / name)
    m = json.loads((snap / 'snapshot.json').read_text())
    m['studies'].append(dict(m['studies'][0], study=name))
    m['verified_runs'] += m['studies'][0]['completed_runs']
    m['study_host_reference'][name] = 'Pf3D7_host'
    m['host_references']['Pf3D7_host']['studies'].append(name)
    for k in [k for k in m['outputs'] if k.startswith('matrices/pf_study/')]:
        m['outputs'][k.replace('pf_study', name)] = m['outputs'][k]
    m['inputs'].update({k.replace('pf_study', name): v for k, v in list(m['inputs'].items())})
    (snap / 'snapshot.json').write_text(json.dumps(m))
    d = pd.read_csv(snap / 'sample_design.tsv', sep='\t', dtype=str, keep_default_na=False)
    bad = d.assign(study=name)
    pd.concat([d, bad]).to_csv(snap / 'sample_design.tsv', sep='\t', index=False)


def test_staging_excludes_the_rejected_study_and_says_so(pf_snapshot, tmp_path):
    _with_bad_study(pf_snapshot)
    info = stage(pf_snapshot, tmp_path / 'release', DEFAULT_EXCLUSIONS)
    out = tmp_path / 'release' / 'rnaseq_pf'
    assert info == {'studies': 1, 'runs': 2, 'excluded': ['PRJNA1001644']}
    assert not (out / 'matrices' / 'PRJNA1001644').exists() and (out / 'matrices' / 'pf_study').is_dir()
    m = json.loads((out / 'snapshot.json').read_text())
    assert [s['study'] for s in m['studies']] == ['pf_study']
    assert m['excluded_studies'][0]['study'] == 'PRJNA1001644' and '0.02' in m['excluded_studies'][0]['reason']
    assert not any('PRJNA1001644' in k for k in [*m['outputs'], *m['inputs'], *m['study_host_reference']])
    assert set(pd.read_csv(out / 'sample_design.tsv', sep='\t').study) == {'pf_study'}
    for relative, digest in m['outputs'].items():
        assert sha256(out / relative) == digest


def test_staging_refuses_an_unknown_study_and_a_toxoplasma_snapshot(pf_snapshot, tmp_path):
    with pytest.raises(ValueError, match='not in the snapshot'):
        stage(pf_snapshot, tmp_path / 'r1', DEFAULT_EXCLUSIONS)
    m = json.loads((pf_snapshot / 'snapshot.json').read_text())
    m.pop('organism')
    (pf_snapshot / 'snapshot.json').write_text(json.dumps(m))
    with pytest.raises(ValueError, match='not a P. falciparum snapshot'):
        stage(pf_snapshot, tmp_path / 'r2', {})


def test_release_ships_rnaseq_pf_packed_per_study_and_reads_back(pf_snapshot, tmp_path, monkeypatch):
    stage(pf_snapshot, tmp_path / 'rel_src', {})
    (tmp_path / 'rel_src' / 'nodes.parquet').write_bytes(b'core nodes')
    loose = X.load('pf_study', 'salmon', 'Pf3D7_host', str(tmp_path / 'rel_src' / 'rnaseq_pf'))
    info = build_release(tmp_path / 'rel_src', tmp_path / 'out', tmp_path / 'descriptor.json')
    names = set(info['files'])
    assert {'rnaseq_pf/matrices/pf_study.pack.parquet', 'rnaseq_pf/snapshot.json',
            'rnaseq_pf/sample_design.tsv'} <= names
    assert not any(n.startswith('rnaseq_pf/matrices/pf_study/') for n in names)
    assert not [n for n in names if n.startswith('rnaseq/')], sorted(names)          # Toxoplasma component untouched
    out = tmp_path / 'installed'
    with tarfile.open(tmp_path / 'out' / info['asset']) as archive:
        archive.extractall(out, filter='data')
    store.clear_cache()
    root = str(out / 'rnaseq_pf')
    packed = X.load('pf_study', 'salmon', 'Pf3D7_host', root)
    for a, b in zip(loose[:3], packed[:3]):
        pd.testing.assert_frame_equal(a, b)
    assert set(X.available(root).reference) == {'Pf3D7_host'}
    # The readers find it by the Pf gene alone, with the Toxoplasma root left at its default.
    monkeypatch.setattr(X, 'NAS_PF', root)
    monkeypatch.setattr(X, 'NAS', str(out / 'rnaseq'))
    got = R.profiles(['PF3D7_0100100'], 'salmon', 'ME49_host', X.NAS)
    assert set(got.study) == {'pf_study'} and set(got.reference) == {'Pf3D7_host'} and len(got) == 2
    assert R.profiles(['PF3D7_0100100'], 'salmon', 'Pf3D7', X.NAS).empty    # the alternative build is not in this fixture


def test_pf_contrast_runs_on_pf_gene_counts():
    rng = np.random.default_rng(3)
    genes = [f'PF3D7_{i:07d}' for i in range(1000100, 1000160)]
    counts = pd.DataFrame(rng.poisson(200, (60, 6)), index=genes, columns=list('abcdef'))
    counts.iloc[0, 3:] *= 8                                   # one gene up in group B
    result = X.contrast(counts, list('abc'), list('def'), 'tmm', reference='Pf3D7_host')
    assert result.reference == 'Pf3D7_host'
    top = result.table.sort_values('p')['gene'].iloc[0]
    assert top == genes[0]


def test_routing_leaves_toxoplasma_alone_and_never_mixes_organisms():
    assert O.route(['TGME49_200010'], X.NAS, 'ME49_host') == (X.NAS, 'ME49_host')
    assert O.route(['tgme49_200010', 'TGGT1_200010'], None, 'ME49') == (X.NAS, 'ME49')
    assert O.route(['PF3D7_0100100'], X.NAS, 'ME49_host') == (X.NAS_PF, 'Pf3D7_host')
    assert O.route(['PF3D7_0100100'], X.NAS, 'Pf3D7') == (X.NAS_PF, 'Pf3D7')
    with pytest.raises(ValueError, match='two organisms'):
        O.route(['PF3D7_0100100', 'TGME49_200010'])
    assert O.TOXOPLASMA.root == X.NAS and O.PLASMODIUM.root == X.NAS_PF
    assert 'rnaseq_pf/matrices' in store.PACKED_PER_SUBFOLDER and O.PLASMODIUM.folder == 'rnaseq_pf'
