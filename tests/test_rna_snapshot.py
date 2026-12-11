"""Release snapshots reproduce gene aggregation and reject altered provenance."""
import gzip
import json

import pandas as pd
import pytest

from scripts.build_rna_snapshot import build, sha256
from parascape import expression_contrast as X


@pytest.fixture
def inputs(tmp_path):
    root = tmp_path / 'source'
    ref = root / 'references' / 'ME49_host'
    ref.mkdir(parents=True)
    (ref / 'tx2gene.tsv').write_text('tx1\tTGME49_1\ntx2\tTGME49_1\ntx3\tTGME49_2\nhost\tHOST:1\n')
    (ref / 'reference.json').write_text(json.dumps({'name': 'ME49_host', 'sha256': {}}))
    folder = root / 'rnaseq' / 'study' / 'SRR1'
    folder.mkdir(parents=True)
    row = {'study': 'study', 'run_accession': 'SRR1', 'references': ['ME49_host'],
           'salmon': 'test-salmon', 'kallisto': 'test-kallisto', 'sample_title': 'control rep1'}
    (folder / 'done.json').write_text(json.dumps(row))
    hashes = {}
    for q in X.QUANTIFIERS:
        d = folder / f'{q}_ME49_host'
        d.mkdir()
        p = d / ('quant.sf.gz' if q == 'salmon' else 'abundance.tsv.gz')
        headers = ('Name\tLength\tEffectiveLength\tTPM\tNumReads\n' if q == 'salmon'
                   else 'target_id\tlength\teff_length\test_counts\ttpm\n')
        rows = [('tx1', 100, 100, 100, 2), ('tx2', 300, 300, 300, 3),
                ('tx3', 200, 200, 0, 0), ('host', 500, 500, 600, 5)]
        with gzip.open(p, 'wt') as f:
            f.write(headers)
            for tx, length, effective, tpm, count in rows:
                values = (tx, length, effective, tpm, count) if q == 'salmon' else (tx, length, effective, count, tpm)
                f.write('\t'.join(map(str, values)) + '\n')
        hashes[str(p)] = sha256(p)
    verified = tmp_path / 'verified.json'
    verified.write_text(json.dumps({'study/SRR1': {'sha256': hashes}}))
    plan = tmp_path / 'plan.jsonl'
    plan.write_text(json.dumps(row) + '\n' + json.dumps({**row, 'run_accession': 'SRR2'}) + '\n')
    return root, verified, plan, tmp_path / 'snapshot'


def test_snapshot_aggregates_transcripts_excludes_host_and_keeps_zero(inputs):
    root, verified, plan, out = inputs
    build(root, verified, plan, out)
    manifest = json.loads((out / 'snapshot.json').read_text())
    assert manifest['planned_runs'] == 2 and manifest['verified_runs'] == 1
    assert manifest['studies'][0]['completed_runs'] == 1
    for q in X.QUANTIFIERS:
        c, t, lengths, samples = X.load('study', q, 'ME49_host', str(out))
        assert list(c.index) == ['TGME49_1', 'TGME49_2']
        assert c.loc['TGME49_1', 'SRR1'] == 5
        assert t.loc['TGME49_1', 'SRR1'] == 1e6
        assert t.loc['TGME49_2', 'SRR1'] == 0
        assert lengths.loc['TGME49_1', 'SRR1'] == 250
        assert samples.host_share.iloc[0] == .5
    for relative, digest in manifest['outputs'].items():
        assert sha256(out / relative) == digest
    with pytest.raises(ValueError, match='immutable'):
        build(root, verified, plan, out)


def test_snapshot_rejects_changed_compressed_source(inputs):
    root, verified, plan, out = inputs
    p = root / 'rnaseq/study/SRR1/salmon_ME49_host/quant.sf.gz'
    p.write_bytes(p.read_bytes() + b'changed')
    with pytest.raises(ValueError, match='Changed quantification'):
        build(root, verified, plan, out)
    assert not (out / 'snapshot.json').exists()


def test_a_colour_space_run_fills_both_quantifier_matrices_from_its_one_table(inputs):
    """AB SOLiD runs (scripts/colour_space_quant.py): colourspace_<ref>/quant.sf.gz, read for salmon and kallisto."""
    root, verified, plan, out = inputs
    folder = root / 'rnaseq' / 'study' / 'SRR2'
    (folder / 'colourspace_ME49_host').mkdir(parents=True)
    row = {'study': 'study', 'run_accession': 'SRR2', 'references': ['ME49_host'], 'sample_title': 'control rep1'}
    (folder / 'done.json').write_text(json.dumps({**row, 'quantifier': 'colour-space', 'finished': 'x',
                                                  'colour_space_aligner': 'bowtie 1.1.2 colour space',
                                                  'counter': 'featureCounts'}))
    table = folder / 'colourspace_ME49_host' / 'quant.sf.gz'
    with gzip.open(table, 'wt') as f:
        f.write('Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
                'tx1\t100\t100\t200\t4\ntx2\t300\t300\t200\t4\ntx3\t200\t200\t200\t4\nhost\t500\t500\t400\t8\n')
    evidence = json.loads(verified.read_text())
    evidence['study/SRR2'] = {'sha256': {str(table): sha256(table)}}
    verified.write_text(json.dumps(evidence))
    build(root, verified, plan, out)
    manifest = json.loads((out / 'snapshot.json').read_text())
    for q in X.QUANTIFIERS:
        c, t, _lengths, samples = X.load('study', q, 'ME49_host', str(out))
        assert c.loc['TGME49_1', 'SRR2'] == 8 and t.loc['TGME49_2', 'SRR2'] == pytest.approx(1e6 / 3)
        assert manifest['inputs'][f'study/SRR2/{q}']['quantifier'] == 'colour-space'
        assert samples.set_index('run_accession').loc['SRR2', 'quantified_by'].startswith('bowtie')
    # the matrices of the gene x run expression module read the same table
    counts, *_ = X.matrices('study', 'kallisto', 'ME49_host', str(root))
    assert counts.loc['TGME49_1', 'SRR2'] == 8
