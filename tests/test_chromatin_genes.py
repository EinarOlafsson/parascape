"""Per-gene chromatin columns (instruction 104): design rules, positive control, shipped tables."""
import numpy as np
import pandas as pd

from parascape import chromatin_genes as C


def _runs(rows):
    return pd.DataFrame(rows, columns=["sample", "label", "sample_title", "assay", "role", "control"])


def test_only_unperturbed_arms_and_histone_marks_become_columns():
    d = C.classify(_runs([
        ("S1", "a", "iSNF2L -IAA ATAC-seq 1", "atac", "signal", ""),
        ("S2", "a", "iSNF2L +IAA ATAC-seq 1", "atac", "signal", ""),
        ("S3", "b", "Sample 1: H4K31me1_UT", "chip", "signal", ""),
        ("S4", "b", "Sample 2: H4K31me1_IAA", "chip", "signal", ""),
        ("S5", "c", "MORC_HA_UT", "chip", "signal", ""),
        ("S6", "d", "missing", "chip", "signal", ""),
        ("S7", "e", "input", "chip", "control", "")])).set_index("sample")
    assert list(d.index[d.include]) == ["S1", "S3"]
    assert d.loc["S3", "mark"] == "h4k31me1" and d.loc["S1", "mark"] == "atac"
    assert "perturbed" in d.loc["S2", "why"] and "factor" in d.loc["S5", "why"]


def test_status_follows_the_sign_fixed_beforehand():
    rng = np.random.default_rng(0)
    e = pd.Series(rng.normal(size=2000), index=[f"g{i}" for i in range(2000)])
    noise = pd.Series(rng.normal(size=2000), index=e.index)
    assert C.column_control(e + noise, e, "h3k4me3")["status"] == "pass"
    assert C.column_control(-(e + noise), e, "h3k4me3")["status"] == "fail"
    assert C.column_control(-(e + noise), e, "h3k9me3")["status"] == "pass"
    assert C.column_control(e + noise, e, "h3k9me3")["status"] == "fail"
    assert C.column_control(e + noise, e, "h4k31me1")["status"] == "unsigned"


def test_shipped_columns_match_the_table_and_carry_their_flags():
    ctl = C.control_table()
    kept = C.labels(log=lambda *a: None)
    assert set(kept.columns) == set(ctl.loc[ctl.status.isin(C.KEPT), "column"]) == set(C.columns())
    assert not (set(ctl.loc[ctl.status == "fail", "column"]) & set(kept.columns))
    assert ctl.loc[ctl["mark"] != "atac", "no_input"].dtype == bool
    assert (ctl.loc[ctl["mark"] == "atac", "status"] == "pass").all()      # the positive control
    assert (ctl["shuffled_window_rho"].abs() < 0.1).all()                    # null stays null
    assert kept.shape[0] > 7000 and kept.index.str.startswith("TGME49_").all()


def test_shipped_correlation_is_what_the_package_function_computes():
    import parascape.paths as P
    import os
    ctl = C.control_table().set_index("column")
    kept = C.labels(log=lambda *a: None)
    nodes = pd.read_parquet(os.path.join(P.data_dir(), "nodes.parquet"), columns=["gene_id", "expr_tachy"])
    expr = nodes.set_index("gene_id")["expr_tachy"].dropna()
    for c in list(kept.columns)[:3]:
        r = C.column_control(kept[c].astype(float), expr, ctl.loc[c, "mark"])
        assert abs(r["spearman_rho"] - ctl.loc[c, "spearman_rho"]) < 0.002   # float32 rounding only
        assert r["status"] == ctl.loc[c, "status"]


def test_registry_columns_are_the_shipped_ones():
    from parascape import datasets
    reg = {d.key: d for d in datasets.REGISTRY}
    got = set(reg["chromatin_atac_promoter"].columns) | set(reg["chromatin_histone_promoter"].columns)
    assert got == set(C.columns())
    assert {"chromatin_atac_promoter", "chromatin_histone_promoter"} <= set(datasets.JOINED_AT_NEXT_RELEASE)


# ---------------------------------------------------------------- item 125: every column and sample kept
def test_full_table_keeps_failed_columns_and_default_labels_are_unchanged():
    import os
    full = os.path.join(C.HERE, C.TABLE_ALL)
    if not os.path.exists(full):
        import pytest
        pytest.skip("no full chromatin table shipped")
    ctl = C.control_table()
    A = pd.read_parquet(full)
    assert set(ctl["column"]) <= set(A.columns)                       # fail columns kept too
    quiet = dict(log=lambda *a: None)
    d = C.labels(**quiet)
    assert set(d.columns) == set(C.columns())                          # default = statuses KEPT
    x = C.labels(statuses=tuple(C.KEPT) + ("not a status",), **quiet)   # same choice through the full table
    pd.testing.assert_frame_equal(d, x[d.columns], check_dtype=False)
    every = C.labels(statuses=("pass", "weak", "unsigned", "fail"), **quiet)
    assert set(every.columns) == set(ctl["column"])


def test_every_non_input_sample_keeps_its_values():
    s = C.sample_table()
    P = C.sample_values()
    if s.empty or P.empty:
        import pytest
        pytest.skip("no sample tables shipped")
    want = {f"{r.study}|{r.sample}" for r in s[s["role"] != "control"].itertuples()}
    assert want == set(P.columns)                                      # perturbed, factor, variants included


def test_a_hyphenated_iaa_arm_is_perturbed_but_a_minus_iaa_arm_is_not():
    """PRJNA1133890 writes its depleted arms "KD-IAA" and its controls "KD-UT"; PRJNA1119404 writes its
    control "-IAA" (minus auxin). The hyphen after a word is a separator, after a space or underscore a minus."""
    assert C.PERTURBED_RE.search("ATACseq-MORC-KD-IAA_replicate-1")
    assert not C.PERTURBED_RE.search("ATACseq-MORC-KD-UT_replicate-1")
    assert not C.PERTURBED_RE.search("iSNF2L -IAA ATAC-seq 1")
    assert not C.PERTURBED_RE.search("AP2X-1-mAID-HA_-IAA_MORC-2Ty-Rep1")
