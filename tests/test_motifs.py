import re

from parascape import motifs

TSV = '''#ELM_Classes_Download_Version: 1.4
#Num_Classes: 2
"Accession"\t"ELMIdentifier"\t"FunctionalSiteName"\t"Description"\t"Regex"\t"Probability"\t"#Instances"\t"#Instances_in_PDB"
"ELME1"\t"LIG_PTAP_UEV_1"\t"TSG101"\t"PTAP ligand"\t".P[TS]AP."\t"0.01"\t"10"\t"0"
"ELME2"\t"TRG_ER_FFAT_1"\t"FFAT motif"\t"FFAT"\t"[EDS].{0,4}[ED][FY][FYKREM][DE][AC].{1,2}[EDST]"\t"0.001"\t"20"\t"1"
'''


def _elm(seq):
    classes = motifs.parse_elm_table(TSV)
    compiled, bad = motifs.compile_elm(classes)
    assert not bad
    return motifs.scan_elm(seq, compiled)


def test_parse_table():
    c = motifs.parse_elm_table(TSV)
    assert [x["id"] for x in c] == ["LIG_PTAP_UEV_1", "TRG_ER_FFAT_1"]
    assert c[0]["regex"] == ".P[TS]AP." and c[0]["url"].endswith("LIG_PTAP_UEV_1")


def test_ptap_psap_found():
    hits = _elm("AAAPTAPAAAPSAPGGG")
    assert [h[3] for h in hits if h[0] == "LIG_PTAP_UEV_1"] == ["APTAPA", "APSAPG"]


def test_overlapping_matches():
    hits = [h for h in _elm("APTAPTAPA") if h[0] == "LIG_PTAP_UEV_1"]
    assert len(hits) == 2 and hits[0][1] == 1 and hits[1][1] == 4


def test_ffat():
    hits = _elm("GGGEEFFDAEGEGG")
    assert any(h[0] == "TRG_ER_FFAT_1" for h in hits)


def test_escrt_custom_classes():
    seq = "M" + "A" * 20 + "PTAP" + "G" * 5 + "PSAP" + "G" * 5 + "LYPKL" + "G" * 5 + "PPQY" + "A" * 10
    ids = [h[0] for h in motifs.scan_custom(seq, False)]
    assert ids.count("ESCRT_LATE_PTAP_PSAP") == 2
    assert "ESCRT_LATE_YPxL" in ids and "ESCRT_LATE_PPxY" in ids
    assert motifs.is_escrt("LIG_LYPXL_S_1") and motifs.is_escrt("ESCRT_LATE_PPxY")
    assert not motifs.is_escrt("TRG_ER_FFAT_1")


def test_kdel_c_terminal_only():
    assert [h[0] for h in motifs.scan_custom("M" + "A" * 30 + "KDEL", False)] == ["APICO_ER_RETENTION_KHDEL"]
    assert motifs.scan_custom("M" + "A" * 30 + "KDELA", False) == []


def test_pexel_needs_signal_peptide():
    seq = "M" + "L" * 20 + "AAAAAAAA" + "RRLAE" + "G" * 20
    assert not any(h[0].startswith("APICO_P") for h in motifs.scan_custom(seq, False))
    ids = [h[0] for h in motifs.scan_custom(seq, True)]
    assert "APICO_TEXEL_RRLxx" in ids and "APICO_PEXEL_RxLxEQD" in ids


def test_gpi_heuristic():
    seq = "M" + "A" * 60 + "G" * 3 + "LLIVAFLLIVAAGVLLIVA"
    assert motifs.scan_custom(seq, True, 0)
    assert not motifs.scan_custom(seq, False, 0)


def test_shuffle_preserves_composition():
    import numpy as np
    s = "ACDEFGHIKLMNPQRSTVWY" * 3
    sh = motifs.shuffled(s, np.random.default_rng(0))
    assert sorted(sh) == sorted(s) and sh != s
