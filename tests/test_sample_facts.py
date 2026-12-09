"""Instruction 126: the checks that need no reads, on constructed values where the answer is known."""
import json

import numpy as np
import pytest

from parascape import sample_facts as sf

MARKERS = {'g_b1': ('BAG1', ('bradyzoite',), 'x'), 'g_b2': ('LDH2', ('bradyzoite',), 'x'),
           'g_b3': ('CST1', ('bradyzoite',), 'x'), 'g_b4': ('MAG1', ('bradyzoite',), 'x'),
           'g_t1': ('SAG1', ('tachyzoite',), 'x'), 'g_t2': ('ENO2', ('tachyzoite',), 'x'),
           'g_t3': ('LDH1', ('tachyzoite',), 'x')}


def test_stage_reads_the_marker_balance():
    tachy = {'g_b1': 1.0, 'g_b2': 2.0, 'g_b3': 0.5, 'g_b4': 3.0, 'g_t1': 9000.0, 'g_t2': 800.0, 'g_t3': 1000.0}
    brady = {'g_b1': 900.0, 'g_b2': 1200.0, 'g_b3': 1500.0, 'g_b4': 800.0, 'g_t1': 50.0, 'g_t2': 60.0, 'g_t3': 80.0}
    convert = {'g_b1': 40.0, 'g_b2': 60.0, 'g_b3': 90.0, 'g_b4': 1300.0, 'g_t1': 10000.0, 'g_t2': 700.0,
               'g_t3': 1000.0}
    assert sf.stage_call(tachy, MARKERS)['call'] == 'tachyzoite'
    assert sf.stage_call(brady, MARKERS)['call'] == 'bradyzoite'
    assert sf.stage_call(convert, MARKERS)['call'] == 'converting'
    assert sf.stage_call({'g_b1': 1.0}, MARKERS)['call'] == 'undetermined'


def test_stage_against_its_own_study_separates_an_induced_arm():
    assert sf.stage_vs_study(60.0, [12.0, 13.0, 14.0, 60.0])['call'] == 'induced'
    assert sf.stage_vs_study(13.0, [12.0, 13.0, 14.0, 60.0])['call'] == 'at its study baseline'
    assert sf.stage_vs_study(2.0, [12.0, 13.0, 14.0])['call'] == 'below its study'
    assert sf.stage_vs_study(2.0, [12.0])['call'] == 'not applicable'


def test_host_sex_from_xist_and_the_y_genes():
    g = sf.SEX_GENES['human']
    male = {g['RPS4Y1']: 20.0, g['DDX3Y']: 15.0, g['XIST']: 0.0}
    female = {g['XIST']: 40.0}
    assert sf.sex_call(male)['call'] == 'male'
    assert sf.sex_call(female)['call'] == 'female'
    assert sf.sex_call({g['XIST']: 0.0})['call'] == 'undetermined'
    assert sf.sex_call({})['call'] == 'not applicable'


def test_knockout_is_checked_against_the_study(tmp_path):
    names = {'AP2XII-1': 'TGME49_315760'}
    mine = {'TGME49_315760': 0.2, 'TGME49_111111': 100.0}
    others = {'r2': {'TGME49_315760': 80.0}, 'r3': {'TGME49_315760': 95.0}}
    got = sf.ko_call('r1', 'AP2XII-1 knockout', mine, others, names)
    assert got['call'] == 'absent as claimed' and got['claimed'] == ['TGME49_315760']
    still = sf.ko_call('r1', 'AP2XII-1 knockout', {'TGME49_315760': 70.0}, others, names)
    assert still['call'] == 'still expressed'
    assert sf.ko_call('r1', 'wild type', mine, others, names)['call'] == 'not applicable'
    quiet = sf.ko_call('r1', 'AP2XII-1 knockout', mine, {'r2': {'TGME49_315760': 0.5}}, names)
    assert quiet['call'] == 'undetermined'


def test_knockout_reads_a_gene_id_in_the_title():
    assert sf.ko_candidates('TGGT1_245740 knockout tachyzoite', {}) == ['TGGT1_245740']
    assert sf.ko_candidates('wild-type tachyzoite', {}) == []


def test_identity_finds_a_duplicate_and_a_swap():
    rng = np.random.default_rng(126)
    base = {f'TG{i:06d}': float(v) for i, v in enumerate(rng.lognormal(2, 2, 2000))}
    other = {g: v * float(rng.lognormal(0, 1.5)) for g, v in base.items()}
    profiles = {'a1': base, 'a2': {g: v * 1.0000001 for g, v in base.items()}, 'b1': other,
                'b2': {g: v * float(rng.lognormal(0, 0.4)) for g, v in other.items()}}
    titles = {'a1': 'control rep1', 'a2': 'control rep2', 'b1': 'treated rep1', 'b2': 'treated rep2'}
    got = sf.identity_calls(profiles, titles)
    assert got['a1']['call'] == 'duplicate' and got['a1']['duplicate_of'] == 'a2'
    swapped = dict(titles, b2='control rep3')
    got2 = sf.identity_calls(profiles, swapped)
    assert got2['b2']['call'] == 'possible label swap'


def test_one_run_studies_and_thin_profiles_are_not_forced():
    assert sf.identity_calls({'a': {'TG1': 1.0}}, {'a': 'x'})['a']['call'] == 'not applicable'
    thin = {'a': {'TG1': 1.0, 'TG2': 2.0}, 'b': {'TG1': 2.0, 'TG2': 1.0}}
    assert sf.identity_calls(thin, {'a': 'x', 'b': 'y'})['a']['call'] == 'undetermined'


def test_host_cell_type_names_the_dominant_lineage(monkeypatch):
    """A fibroblast profile is called fibroblast; several brain lineages at once are called brain tissue; too few
    host genes is 'not applicable'."""
    monkeypatch.setattr(sf, '_SYMBOLS', {'human': {s: f'G_{s}' for t in sf.CELL_TYPE_MARKERS.values() for s in t}})
    filler = {f'F{i}': 1.0 for i in range(sf.CELL_TYPE_MIN_HOST_GENES)}

    def profile(types, level=500.0):
        h = dict(filler)
        for t in types:
            for s in sf.CELL_TYPE_MARKERS[t]:
                h[f'G_{s}'] = level
        return h

    assert sf.cell_type_call(profile(['fibroblast']), 'human')['call'] == 'fibroblast'
    assert sf.cell_type_call(profile(['erythrocyte']), 'human')['call'] == 'erythrocyte'
    brain = sf.cell_type_call(profile(['neuron', 'astrocyte', 'microglia']), 'human')
    assert brain['call'] == 'brain tissue' and brain['tissue'] == 'brain'
    two = sf.cell_type_call(profile(['fibroblast', 'hepatocyte']), 'human')
    assert ' or ' in two['call']
    assert sf.cell_type_call({'G_COL1A1': 900.0}, 'human')['call'] == 'not applicable'


def test_a_degron_line_is_not_expected_to_lose_its_transcript():
    """An auxin or Shield line removes the protein; an untreated control is not switched on; a deletion must show
    the transcript gone."""
    assert sf.ko_kind('iKD AP2XII-1 +IAA 24h')[0] == 'protein-level knockdown'
    assert sf.ko_kind('iKD AP2XII-1 +IAA 24h')[2] is False
    assert sf.ko_kind('Pru MORC KD_UT-REP1')[1] == 'not induced'
    assert sf.ko_kind('Pru MORC KD_UT-REP1')[2] is False
    assert sf.ko_kind('MORC KD_ATc_24h')[2] is True
    assert sf.ko_kind('TGGT1_245740 knockout')[0] == 'deletion' and sf.ko_kind('dbfd2 KO')[2] is True
    names = {'MORC': 'TGME49_305340'}
    others = {'r2': {'TGME49_305340': 24.0}, 'r3': {'TGME49_305340': 25.0}}
    degron = sf.ko_call('r1', 'MORC mAID +IAA 24h', {'TGME49_305340': 30.0}, others, names)
    assert degron['call'] == 'not applicable' and 'protein' in degron['evidence']
    untreated = sf.ko_call('r1', 'MORC KD_UT', {'TGME49_305340': 30.0}, others, names)
    assert untreated['call'] == 'not applicable'
    real = sf.ko_call('r1', 'MORC KO', {'TGME49_305340': 0.5}, others, names)
    assert real['call'] == 'absent as claimed'


def test_a_degron_line_is_not_expected_to_lose_its_transcript():
    """An auxin or Shield line removes the protein; an untreated control was never switched on; a deletion must
    show the transcript gone."""
    assert sf.ko_kind('iKD AP2XII-1 +IAA 24h')[0] == 'protein-level knockdown'
    assert sf.ko_kind('iKD AP2XII-1 +IAA 24h')[2] is False
    assert sf.ko_kind('Pru MORC KD_UT-REP1')[1] == 'not induced'
    assert sf.ko_kind('Pru MORC KD_UT-REP1')[2] is False
    assert sf.ko_kind('MORC KD_ATc_24h')[2] is True
    assert sf.ko_kind('TGGT1_245740 knockout')[0] == 'deletion'
    assert sf.ko_kind('dbfd2 KO')[2] is True
    names = {'MORC': 'TGME49_305340'}
    others = {'r2': {'TGME49_305340': 24.0}, 'r3': {'TGME49_305340': 25.0}}
    degron = sf.ko_call('r1', 'MORC mAID +IAA 24h', {'TGME49_305340': 30.0}, others, names)
    assert degron['call'] == 'not applicable' and 'protein' in degron['evidence']
    untreated = sf.ko_call('r1', 'MORC KD_UT', {'TGME49_305340': 30.0}, others, names)
    assert untreated['call'] == 'not applicable'
    real = sf.ko_call('r1', 'MORC KO', {'TGME49_305340': 0.5}, others, names)
    assert real['call'] == 'absent as claimed'
    missed = sf.ko_call('r1', 'MORC KO', {'TGME49_305340': 30.0}, others, names)
    assert missed['call'] == 'still expressed'
