"""Instruction 126: the read checks on synthetic genomes and reads, where the answer is known by construction."""
import gzip
import json

import numpy as np
import pytest

from parascape import strain_check as sc

RNG = np.random.default_rng(126)


def _seq(n):
    return RNG.choice(np.frombuffer(b'ACGT', np.uint8), n).tobytes()


def _mutate(seq, every):
    s = bytearray(seq)
    for i in range(50, len(s) - 50, every):
        s[i] = {65: 67, 67: 71, 71: 84, 84: 65}[s[i]]
    return bytes(s)


def _fasta(path, recs):
    with gzip.open(path, 'wt') as fh:
        for name, seq in recs:
            fh.write(f'>{name}\n{seq.decode()}\n')
    return path


def _fastq(path, seqs):
    with gzip.open(path, 'wt') as fh:
        for i, s in enumerate(seqs):
            fh.write(f'@r{i}\n{s.decode()}\n+\n{"I" * len(s)}\n')
    return path


def _reads(genome, n, length=100):
    starts = RNG.integers(0, len(genome) - length, n)
    out = []
    for st in starts:
        r = genome[st:st + length]
        if RNG.random() < 0.5:
            r = r[::-1].translate(bytes.maketrans(b'ACGT', b'TGCA'))
        out.append(r)
    return out


def test_kmer_codes_are_canonical_and_the_middle_base_is_where_the_key_masks():
    s = _seq(200)
    rc = s[::-1].translate(bytes.maketrans(b'ACGT', b'TGCA'))
    a, va, fa, _ = sc.kmers(sc.encode(s))
    b, vb, fb, _ = sc.kmers(sc.encode(rc))
    assert set(a[va].tolist()) == set(b[vb].tolist())
    # changing only the middle base of a window changes only the masked bits of a flank-stable k-mer
    w = bytearray(s[:31])
    w2 = bytearray(w)
    w2[15] = {65: 67, 67: 71, 71: 84, 84: 65}[w[15]]
    c1, _v, f1, _ = sc.kmers(sc.encode(bytes(w)))
    c2, _v, f2, _ = sc.kmers(sc.encode(bytes(w2)))
    if f1[0] and f2[0]:
        assert (c1[0] & sc.KEY_MASK) == (c2[0] & sc.KEY_MASK) and c1[0] != c2[0]


def test_n_and_read_boundaries_are_never_inside_a_kmer():
    codes = sc.encode(b'A' * 40 + b'N' + b'C' * 40)
    _c, valid, _f, _x = sc.kmers(codes)
    assert valid.sum() == 2 * (40 - 31 + 1)


@pytest.fixture
def toy_panel(tmp_path, monkeypatch):
    """Three 'strains' of one 60 kb genome: B differs from A every 97 bases, C every 89 bases."""
    monkeypatch.setattr(sc, 'PANEL_DIR', tmp_path)
    monkeypatch.setattr(sc, 'HOST_FASTA', [])
    monkeypatch.setattr(sc, '_PANELS', {})
    a = _seq(60_000)
    genomes = {'A': a, 'B': _mutate(a, 97), 'C': _mutate(a, 89)}
    paths = [(n, _fasta(tmp_path / f'{n}.fa.gz', [(n, g)])) for n, g in genomes.items()]
    cdna = {'g1': a[:30_000], 'g2': a[30_000:]}
    meta = sc.build_snp_panel('toy', paths, cdna, {'organism': 'toy'})
    return genomes, sc.Panel(tmp_path / 'toy.npz'), meta


def test_snp_panel_finds_the_planted_sites(toy_panel):
    _g, pnl, meta = toy_panel
    # B and C each differ at ~600 positions; sites with another SNP within 15 bases drop out
    assert 700 < meta['n_sites'] < 1300
    assert pnl.data['site_alleles'].shape[1] == 3


@pytest.mark.parametrize('truth', ['A', 'B', 'C'])
def test_reads_of_a_strain_call_that_strain(toy_panel, tmp_path, truth):
    genomes, pnl, _m = toy_panel
    fq = _fastq(tmp_path / 'r.fq.gz', _reads(genomes[truth], 6000))
    scan = sc.scan_reads([str(fq)], {'toy': pnl})
    call = sc.call_snp(pnl, *scan['hits']['toy'])
    assert call['call'] == 'strain' and call['closest'] == truth
    assert call['informative_sites'] >= sc.MIN_SITES


def test_a_mixture_is_not_forced_into_one_strain(toy_panel, tmp_path):
    genomes, pnl, _m = toy_panel
    fq = _fastq(tmp_path / 'r.fq.gz', _reads(genomes['B'], 6000) + _reads(genomes['C'], 6000))
    scan = sc.scan_reads([str(fq)], {'toy': pnl})
    call = sc.call_snp(pnl, *scan['hits']['toy'])
    assert call['call'] == 'mixed'


def test_a_recombinant_is_mixed_and_its_parents_explain_it(toy_panel, tmp_path):
    genomes, pnl, _m = toy_panel
    rec = genomes['B'][:30_000] + genomes['C'][30_000:]
    fq = _fastq(tmp_path / 'r.fq.gz', _reads(rec, 8000))
    call = sc.call_snp(pnl, *sc.scan_reads([str(fq)], {'toy': pnl})['hits']['toy'])
    assert call['call'] == 'mixed'
    assert set(call['best_pair']) == {'B', 'C'} and call['best_pair_explains'] > 0.97


def test_unrelated_reads_are_undetermined(toy_panel, tmp_path):
    _g, pnl, _m = toy_panel
    fq = _fastq(tmp_path / 'r.fq.gz', _reads(_seq(50_000), 6000))
    call = sc.call_snp(pnl, *sc.scan_reads([str(fq)], {'toy': pnl})['hits']['toy'])
    assert call['call'] == 'undetermined'


def test_containment_counts_reads_per_group_and_excludes_shared_kmers(tmp_path, monkeypatch):
    monkeypatch.setattr(sc, 'PANEL_DIR', tmp_path)
    shared = _seq(5_000)
    g1, g2, host = _seq(20_000) + shared, _seq(20_000) + shared, _seq(10_000)
    myco = _seq(5_000) + host[:3000]
    p = {n: _fasta(tmp_path / f'{n}.fa.gz', [(n, s)]) for n, s in
         (('g1', g1), ('g2', g2), ('host', host), ('myco', myco))}
    meta = sc.build_containment_panel('cp', [('one', [p['g1']]), ('two', [p['g2']]), ('my', [p['myco']])],
                                      [p['host']], 0, {})
    pnl = sc.Panel(tmp_path / 'cp.npz')
    assert meta['kmers_per_group']['my'] <= 5000              # of 7,970: the host part of the mycoplasma genome removed
    fq = _fastq(tmp_path / 'r.fq.gz', _reads(g1[:20_000], 900) + _reads(g2[:20_000], 100) + _reads(host, 500))
    scan = sc.scan_reads([str(fq)], {'cp': pnl})
    res = sc.call_containment(pnl, *scan['hits']['cp'], scan['fragments'])
    assert res['reads']['one'] == 900 and res['reads']['two'] == 100 and 'my' not in res['reads']


def test_labels_read_the_background_strain():
    assert sc.label_of({'sample_title': 'RHdeltaku80 TATi'}, 'toxoplasma')['type'] == 'I'
    assert sc.label_of({'sample_title': 'Pru MORC KD'}, 'toxoplasma')['type'] == 'II'
    assert sc.label_of({'sample_title': 'ME49_Tir1 strain'}, 'toxoplasma')['type'] == 'II'
    assert sc.label_of({'sample_title': 'T. gondii VEG ROCY1 KO'}, 'toxoplasma')['type'] == 'III'
    assert sc.label_of({'sample_title': 'CEP250 knockdown'}, 'toxoplasma')['type'] is None
    assert sc.label_of({'sample_title': 'RHO kinase'}, 'toxoplasma')['type'] is None
    assert sc.label_of({'sample_title': 'Dd2 suspended rep4'}, 'pf')['strain'] == 'DD2'


def test_status_compares_type_not_lab_strain():
    call = {'call': 'strain', 'closest': 'RH-88', 'within': ['RH-88', 'GT1']}
    assert sc.strain_status(call, {'type': 'I'}, 'toxoplasma')[0] == 'match'
    assert sc.strain_status(call, {'type': 'II'}, 'toxoplasma')[0] == 'mismatch'
    assert sc.strain_status(call, {'type': None}, 'toxoplasma')[0] == 'unlabelled'
    assert sc.strain_status({'call': 'mixed', 'within': []}, {'type': 'atypical'}, 'toxoplasma')[0] == 'match'
    assert sc.strain_status({'call': 'undetermined'}, {'type': 'I'}, 'toxoplasma')[0] == 'undetermined'
    pf = {'call': 'strain', 'closest': '3D7', 'within': ['3D7', 'NF54']}
    assert sc.strain_status(pf, {'strain': 'NF54'}, 'pf')[0] == 'match'
    assert sc.strain_status(pf, {'strain': 'DD2'}, 'pf')[0] == 'mismatch'


def test_mycoplasma_thresholds():
    assert sc.myco_status({'reads': {'M. hyorhinis': 300}}, 1_000_000)[0] == 'contaminated'
    assert sc.myco_status({'reads': {'M. hyorhinis': 20}}, 1_000_000)[0] == 'trace'
    assert sc.myco_status({'reads': {}}, 1_000_000)[0] == 'clean'
    assert sc.myco_status({'reads': {}}, 5_000)[0] == 'undetermined'


def test_check_reads_writes_the_fingerprint_and_never_raises_on_missing_panels(tmp_path, monkeypatch):
    monkeypatch.setattr(sc, 'PANEL_DIR', tmp_path / 'none')
    monkeypatch.setattr(sc, '_PANELS', {})
    fq = _fastq(tmp_path / 'r.fq.gz', _reads(_seq(5000), 100))
    run = tmp_path / 'SRR1'
    run.mkdir()
    res = sc.check_reads([str(fq)], 'toxoplasma', run_dir=str(run), row={'run_accession': 'SRR1', 'study': 'S'})
    saved = json.loads((run / 'strain_check.json').read_text())
    assert saved['run'] == 'SRR1' and res['status'] == 'undetermined'
    assert saved['strain']['status'] == 'not applicable' or saved['strain']['status'] == 'undetermined'
    assert sc.summary(saved)['run'] == 'SRR1'


def test_a_failing_check_is_recorded_not_raised(tmp_path):
    run = tmp_path / 'SRR2'
    run.mkdir()
    res = sc.check_reads([str(tmp_path / 'missing.fq.gz')], 'toxoplasma', run_dir=str(run),
                         row={'run_accession': 'SRR2'})
    assert res['status'] == 'error'
    assert json.loads((run / 'strain_check.json').read_text())['status'] == 'error'


def test_the_read_subsample_is_kept_paired_and_checked(tmp_path, monkeypatch):
    monkeypatch.setattr(sc, 'SUBSAMPLE_MIN_FREE_TB', 0.0)
    monkeypatch.setattr(sc, 'PANEL_DIR', tmp_path / 'none')
    monkeypatch.setattr(sc, '_PANELS', {})
    g = _seq(5000)
    r1 = _fastq(tmp_path / 'a_1.fq.gz', _reads(g, 300))
    r2 = _fastq(tmp_path / 'a_2.fq.gz', _reads(g, 300))
    run = tmp_path / 'SRR3'
    run.mkdir()
    res = sc.check_reads([str(r1), str(r2)], 'toxoplasma', run_dir=str(run), row={'run_accession': 'SRR3'},
                         max_reads=200)
    meta = json.loads((run / 'reads_subsample_2M.json').read_text())
    assert meta['saved'] and meta['reads_per_file'] == [100, 100]
    assert (run / 'reads_subsample_2M_1.fastq.gz').exists() and (run / 'reads_subsample_2M_2.fastq.gz').exists()
    assert res['read_subsample']['saved'] and res['reads_sampled'] == 200


def test_no_subsample_when_the_store_is_full(tmp_path, monkeypatch):
    monkeypatch.setattr(sc, 'SUBSAMPLE_MIN_FREE_TB', 1e9)
    fq = _fastq(tmp_path / 'r.fq.gz', _reads(_seq(5000), 50))
    rec = sc.save_subsample([str(fq)], tmp_path)
    assert rec['saved'] is False and 'free' in rec['reason']


def test_drug_allele_probes_read_the_codon_not_the_gene(tmp_path, monkeypatch):
    """A synthetic variant panel: reads carrying the mutant codon are called mutant, a 50/50 mixture mixed."""
    monkeypatch.setattr(sc, 'PANEL_DIR', tmp_path)
    gene = _seq(900)
    c = 450
    ref = bytearray(gene)
    ref[c:c + 3] = b'AAA'                                   # wild-type codon (K)
    alt = bytearray(ref)
    alt[c:c + 3] = b'ACA'                                   # mutant codon (T)
    km, var, al = [], [], []
    for allele, seq in ((0, bytes(ref)), (1, bytes(alt))):
        canon, valid, _f, _x = sc.kmers(sc.encode(seq[c + 3 - sc.K:c + sc.K]))
        km.append(canon[valid]); var.append(np.zeros(int(valid.sum()), np.int32))
        al.append(np.full(int(valid.sum()), allele, np.uint8))
    km, var, al = np.concatenate(km), np.concatenate(var), np.concatenate(al)
    u, cnt = np.unique(km, return_counts=True)
    keep = ~np.isin(km, u[cnt > 1])                         # a k-mer in both alleles says nothing
    km, var, al = km[keep], var[keep], al[keep]
    o = np.argsort(km)
    meta = {'variants': [{'gene': 'x', 'codon': 1, 'wild_type': 'K', 'mutant': 'T', 'ref_3d7': 'K', 'label': 'x K1T'}]}
    np.savez_compressed(tmp_path / 'v.npz', kmer=km[o], variant=var[o], allele=al[o], meta=json.dumps(meta))
    pnl = sc.Panel(tmp_path / 'v.npz')
    for truth, reads in (('mutant', _reads(bytes(alt), 400)), ('wild type', _reads(bytes(ref), 400)),
                         ('mixed', _reads(bytes(alt), 200) + _reads(bytes(ref), 200))):
        fq = _fastq(tmp_path / 'r.fq.gz', reads)
        scan = sc.scan_reads([str(fq)], {'v': pnl})
        assert sc.call_variants(pnl, *scan['hits']['v'])['x K1T']['call'] == truth


def test_library_facts_catch_a_wrong_layout_and_read_strandedness(tmp_path):
    run = tmp_path / 'SRR9'
    (run / 'salmon_ME49' / 'aux_info').mkdir(parents=True)
    (run / 'salmon_ME49' / 'lib_format_counts.json').write_text(json.dumps({
        'expected_format': 'ISR', 'compatible_fragment_ratio': 1.0, 'num_assigned_fragments': 500000,
        'strand_mapping_bias': 0.02, 'ISF': 5000, 'ISR': 495000, 'IU': 0, 'MSF': 0, 'OSR': 0}))
    (run / 'fastp.json').write_text(json.dumps({
        'summary': {'before_filtering': {'total_reads': 1000, 'q30_rate': 0.95, 'read1_mean_length': 100},
                    'after_filtering': {'total_reads': 900}}, 'duplication': {'rate': 0.85}}))
    facts = sc.library_facts(run, {'library_layout': 'PAIRED', 'library_strategy': 'RNA-Seq'},
                             {'reads': 100, 'fragments': 100, 'read_length': 100.0})
    assert facts['layout_from_data'] == 'SINGLE' and facts['status'] == 'mismatch'
    assert 'submitted as PAIRED' in facts['evidence'] and 'single-end' in facts['evidence']
    assert facts['strandedness']['call'] == 'stranded (reverse)'
    assert any('duplication' in f for f in facts['flags'])


def test_mixed_infection_separates_one_parasite_from_two(toy_panel, tmp_path):
    """Reads of one strain -> single; an even mixture of two -> mixed, with the pair named and the minority share
    near one half."""
    genomes, pnl, _m = toy_panel
    single = sc.call_snp(pnl, *sc.scan_reads([str(_fastq(tmp_path / 'a.fq.gz', _reads(genomes['B'], 8000)))],
                                             {'toy': pnl})['hits']['toy'])
    assert sc.mixed_infection(single)['call'] == 'single'
    mix = sc.call_snp(pnl, *sc.scan_reads([str(_fastq(tmp_path / 'b.fq.gz', _reads(genomes['B'], 6000) +
                                                      _reads(genomes['C'], 6000)))], {'toy': pnl})['hits']['toy'])
    got = sc.mixed_infection(mix)
    assert got['call'] == 'mixed' and got['n_parasites'] == '2 or more'
    assert set(got['best_pair']) == {'B', 'C'} and 0.25 <= got['minor_allele_share_median'] <= 0.6


def test_mixed_infection_is_undetermined_without_enough_covered_sites(toy_panel, tmp_path):
    _genomes, pnl, _m = toy_panel
    thin = sc.call_snp(pnl, *sc.scan_reads([str(_fastq(tmp_path / 'c.fq.gz', _reads(_genomes['B'], 60)))],
                                           {'toy': pnl})['hits']['toy'])
    assert sc.mixed_infection(thin)['call'] == 'undetermined'


def test_mouse_strain_call_names_a_family_and_spots_an_outbred_mouse():
    """The call is a strain family, and many two-allele sites mean an outbred stock, not a strain."""
    inbred = {'informative_sites': 800, 'two_allele_fraction': 0.03, 'deep_sites': 500, 'closest': 'C57BL_6J',
              'within': ['C57BL_6J', 'C57BL_6NJ'],
              'distance': {'C57BL_6J': {'differs': 0.09}, 'C57BL_6NJ': {'differs': 0.095},
                           'BALB_cJ': {'differs': 0.15}, 'A_J': {'differs': 0.2}, 'CAST_EiJ': {'differs': 0.45}}}
    got = sc.mouse_strain_call(inbred)
    assert got['call'] == 'strain family' and got['family'] == ['C57BL_6J', 'C57BL_6NJ']
    outbred = {**inbred, 'two_allele_fraction': 0.4}
    assert sc.mouse_strain_call(outbred)['call'] == 'outbred or mixed'
    flat = {**inbred, 'distance': {k: {'differs': 0.1} for k in inbred['distance']}}
    assert sc.mouse_strain_call(flat)['call'] == 'undetermined'
    thin = {**inbred, 'informative_sites': 5}
    assert sc.mouse_strain_call(thin)['call'] == 'undetermined'
