"""Genes that distinguish two conditions across studies (parascape.distinguishing) on synthetic data."""
import numpy as np
import pandas as pd
import pytest

from parascape import distinguishing as DG


def _data(rng, genes=200, na=8, nb=6, paired=4, shift=3.0):
    """Studies of condition A and B (and `paired` studies with both); genes 0-9 higher in B by `shift`."""
    C, rows = {}, []

    # every study shares the same gene baseline profile so that the effect is visible across studies
    base_all = rng.normal(5, 1, size=genes)
    rng_state = base_all

    def study2(name, groups):
        for g in groups:
            for j in range(3):
                x = rng_state + rng.normal(0, 0.3, size=genes)
                if g == "B":
                    x[:10] += shift
                c = f"{name}|{g}{j}"
                C[c] = x
                rows.append({"column": c, "study": name, "grp": g})
    for i in range(na):
        study2(f"a{i}", ["A"])
    for i in range(nb):
        study2(f"b{i}", ["B"])
    for i in range(paired):
        study2(f"p{i}", ["A", "B"])
    return pd.DataFrame(C, index=[f"g{i}" for i in range(genes)]), pd.DataFrame(rows).set_index("column")


def test_units_one_per_study_and_condition():
    rng = np.random.default_rng(0)
    C, cond = _data(rng)
    M, U = DG.units(C, cond, cond["grp"] == "A", cond["grp"] == "B", C.index)
    assert (U["group"] == "A").sum() == 12 and (U["group"] == "B").sum() == 10
    assert U.loc["A:p0", "columns"] == 3
    # columns median-centred before averaging
    assert abs(np.median(M["A:a0"])) < 0.2


def test_planted_genes_called_and_others_not():
    rng = np.random.default_rng(1)
    C, cond = _data(rng)
    T, U = DG.compare(C, cond, cond["grp"] == "A", cond["grp"] == "B", C.index, permutations=200)
    called = set(T.index[T["call"] == "B higher"])
    assert called == {f"g{i}" for i in range(10)}
    assert (T["call"] == "A higher").sum() == 0
    assert T.loc["g0", "consistency"] == 1.0
    assert T.loc["g0", "paired_studies"] == 4 and T.loc["g0", "paired_effect"] > 2
    assert T.loc["g50", "q"] > 0.05


def test_no_paired_studies_gives_between_only():
    rng = np.random.default_rng(2)
    C, cond = _data(rng, paired=0)
    T, _U = DG.compare(C, cond, cond["grp"] == "A", cond["grp"] == "B", C.index, permutations=100)
    assert "paired_effect" not in T
    assert (T["call"] == "B higher").sum() >= 8


def test_too_few_studies_raises():
    rng = np.random.default_rng(3)
    C, cond = _data(rng, na=1, nb=1, paired=0)
    with pytest.raises(ValueError):
        DG.compare(C, cond, cond["grp"] == "A", cond["grp"] == "B", C.index)


def test_shuffled_labels_call_nothing():
    rng = np.random.default_rng(4)
    C, cond = _data(rng, shift=0.0)
    T, _U = DG.compare(C, cond, cond["grp"] == "A", cond["grp"] == "B", C.index, permutations=200)
    assert (T["call"] != "").sum() == 0


def test_set_summary_and_controls():
    T = pd.DataFrame({"effect": [2.0, 0.1, -0.2, 0.0], "call": ["B higher", "", "", ""]},
                     index=["TGME49_259020", "x", "y", "z"])
    S = DG.set_summary(T, {"house": ["x", "y", "z"]})
    assert S.loc[0, "called_share"] == 0 and S.loc[0, "called_share_all_genes"] == 0.25
    R = DG.control_rows(T, DG.BRADYZOITE_CONTROLS)
    assert list(R["name"]) == ["BAG1"]


def test_network_edges():
    rng = np.random.default_rng(5)
    E = rng.normal(size=(50, 5))
    E[1] = E[0] + 0.01
    ids = [f"g{i}" for i in range(50)]
    graph = {"gene_ids": np.array(ids), "xlms__a": np.array([2]), "xlms__b": np.array([3])}
    N = DG.network(["g0", "g1", "g2", "g3"], E, ids, graph, k=3)
    assert ((N["kind"] == "similar") & (N["a"] == "g0") & (N["b"] == "g1")).any()
    assert ((N["kind"] == "interaction") & (N["layer"] == "xlms")).sum() == 1


def test_bh():
    q = DG.bh([0.01, 0.02, np.nan, 0.5])
    assert np.isnan(q[2]) and q[0] <= q[1] <= q[3]


def test_read_table_restores_empty_calls(tmp_path):
    rng = np.random.default_rng(6)
    C, cond = _data(rng)
    T, _U = DG.compare(C, cond, cond["grp"] == "A", cond["grp"] == "B", C.index, permutations=50)
    T.to_csv(tmp_path / "t.csv")
    R = DG.read_table(str(tmp_path / "t.csv"))
    assert (R["call"] != "").sum() == (T["call"] != "").sum()


# ---------------------------------------------------------------- three questions (Einar, 2026-12-03)
def test_equivalence_separates_same_from_undetermined():
    """A gene measured precisely at zero is "same"; the same zero measured badly is "undetermined"."""
    T = pd.DataFrame({"effect": [0.0, 0.0, 3.0], "se": [0.05, 2.0, 0.1], "call": ["", "", "B higher"]},
                     index=["tight", "loose", "big"])
    E = DG.equivalence(T, delta=1.0)
    assert E.loc["tight", "verdict"] == "same"
    assert E.loc["loose", "verdict"] == "undetermined"
    assert E.loc["big", "verdict"] == "different"


def test_equivalence_needs_the_standard_error():
    with pytest.raises(KeyError):
        DG.equivalence(pd.DataFrame({"effect": [0.0], "call": [""]}))


def test_between_studies_reports_the_standard_error():
    rng = np.random.default_rng(10)
    C, cond = _data(rng)
    M, U = DG.units(C, cond, cond["grp"] == "A", cond["grp"] == "B", C.index)
    B = DG.between_studies(M, U, permutations=20)
    assert (B["se"] > 0).all()
    # t is the effect over that standard error
    assert np.allclose(B["t"], B["effect"] / B["se"])


def test_rank_profile_is_scale_free():
    """Multiplying one organism's levels by anything leaves its percentile ranks untouched."""
    C = pd.DataFrame({"a": [1.0, 2.0, 3.0, 4.0], "b": [2.0, 4.0, 6.0, 8.0]}, index=list("wxyz"))
    R = DG.rank_profile(C, C.index)
    assert np.allclose(R["a"].to_numpy(), R["b"].to_numpy())


def test_literature_check_reads_both_directions_and_allele_only_claims():
    T = pd.DataFrame({"effect": [3.0, -3.0, 0.0], "q": [0.001, 0.001, 0.9],
                      "call": ["B higher", "A higher", ""]},
                     index=["TGME49_259020", "TGME49_233460", "TGME49_291040"])
    L = DG.literature_check(T, DG.STAGE_LITERATURE, "bradyzoite", "tachyzoite").set_index("name")
    assert L.loc["BAG1", "agreement"] == "agrees"
    assert L.loc["SAG1", "agreement"] == "agrees"
    assert L.loc["LDH2", "agreement"] == "not called"
    assert L.loc["ENO1", "agreement"] == "not measured"
    S = DG.literature_check(T.rename(index={"TGME49_259020": "TGME49_308090"}), DG.STRAIN_LITERATURE,
                            "type II", "type I").set_index("name")
    assert S.loc["ROP5", "agreement"] == "no published level difference"


def test_novelty_calls_a_gene_never_studied_only_when_nothing_is_known():
    T = pd.DataFrame({"call": ["B higher", "B higher", ""]}, index=["a", "b", "c"])
    idt = pd.DataFrame({"gene_name": [np.nan, "SUB3", np.nan],
                        "product": ["hypothetical protein", "subtilisin SUB3", "x"]}, index=["a", "b", "c"])
    N = DG.novelty(T, idt, {}, unstudied={"a"})
    assert list(N["status"]) == ["never studied", "annotated"]
    assert "c" not in N.index


def test_uncharacterised_needs_both_no_product_and_no_paper():
    nodes = pd.DataFrame({"gene_id": ["a", "b", "c"],
                          "product": ["hypothetical protein", "hypothetical protein", "kinase"],
                          "lit_n_papers": [0, 4, 0]})
    assert DG.uncharacterised(nodes) == {"a"}


def test_stratum_agreement_separates_every_stratum_from_some():
    mk = lambda calls: pd.DataFrame({"call": calls, "effect": [1.0] * len(calls)}, index=list("xyz"))
    A = DG.stratum_agreement({"one": mk(["B higher", "B higher", ""]),
                              "two": mk(["B higher", "", ""])})
    assert A.loc["x", "support"] == "every stratum"
    assert A.loc["y", "support"] == "some strata"
    assert A.loc["z", "support"] == "none"


def test_pairing_null_destroys_the_correspondence():
    rng = np.random.default_rng(11)
    g = rng.normal(0, 3, size=400)
    M = pd.DataFrame({"A:1": g, "A:2": g + 0.1, "B:1": g + 0.1, "B:2": g},
                     index=[f"g{i}" for i in range(400)])
    U = pd.DataFrame({"group": ["A", "A", "B", "B"]}, index=M.columns)
    obs, null = DG.pairing_null(M, U, delta=1.0, repeats=20)
    assert obs["share_within_delta"].iloc[0] > null["share_within_delta"].max()
    assert len(null) == 20


def test_label_null_refuses_a_pool_that_is_too_small():
    rng = np.random.default_rng(12)
    C, cond = _data(rng, na=4, nb=2, paired=0)
    with pytest.raises(ValueError):
        DG.label_null(C, cond, cond["grp"] == "A", 3, C.index, repeats=1, permutations=10)


def test_label_null_finds_nothing_when_there_is_nothing():
    rng = np.random.default_rng(13)
    C, cond = _data(rng, na=10, nb=2, paired=0)
    N = DG.label_null(C, cond, (cond["grp"] == "A").to_numpy(), 3, C.index, repeats=2, permutations=50)
    assert len(N) == 2 and N["called"].max() == 0


# ------------------------------- correction across families and the organism null (Einar, 2026-12-03)
def test_corrected_drops_only_the_calls_above_the_selective_level():
    T = pd.DataFrame({"q": [0.001, 0.04, 0.2], "call": ["B higher", "A higher", ""]}, index=list("abc"))
    C = DG.corrected(T, alpha=0.0385)
    assert list(C["call"]) == ["B higher", "", ""]
    assert list(T["call"]) == ["B higher", "A higher", ""]          # the input is not touched


def test_the_selective_level_is_the_two_stage_one():
    """Derived from the committed audit, NOT from a typed-in pair of counts.

    This test used to read `0.05 * 40 / 52`. Those literals went stale the moment the audit grew to
    62 families and 42 selected, and because the test restated the stale numbers rather than the
    rule, it passed throughout and made the drift invisible. A test that hard-codes the value it is
    checking only checks that nobody edited one line. `tests/test_selective_correction.py` holds the
    full guard.
    """
    assert DG.SELECTIVE_ALPHA == pytest.approx(
        DG.SELECTIVE_LEVEL * DG.SELECTIVE_SELECTED / DG.SELECTIVE_FAMILIES)
    assert DG.SELECTIVE_ALPHA < 0.05 * 40 / 52, "the corrected level must be stricter than the stale one"


def _two_sided(rng, studies=24, cols=4, genes=120):
    """Studies that differ in nothing: the pool a label null is drawn from."""
    base = rng.normal(5, 1, size=genes)
    C, rows = {}, []
    for i in range(studies):
        for j in range(cols):
            c = f"s{i}|{j}"
            C[c] = base + rng.normal(0, 0.3, size=genes)
            rows.append({"column": c, "study": f"s{i}", "stratum": ["x", "y", "z"][j % 3]})
    return pd.DataFrame(C, index=[f"g{i}" for i in range(genes)]), pd.DataFrame(rows).set_index("column")


def test_mapped_label_null_keeps_the_study_counts_and_the_strata_of_the_real_comparison():
    rng = np.random.default_rng(20)
    C, cond = _two_sided(rng)
    template = cond.loc[[c for c in cond.index if cond.loc[c, "study"] in ("s0", "s1", "s2", "s3")]]
    N = DG.mapped_label_null(C, cond, np.ones(len(cond), bool), template, stratum_col="stratum",
                             strata=("x", "y", "z"), genes=C.index, repeats=2, permutations=30)
    assert len(N) == 2
    # four studies on side B, every stratum carrying the same four, and the rest on side A
    assert (N["studies_b"] == 4).all() and (N["studies_a"] == 20).all()
    for k in ("x", "y", "z"):
        assert (N[f"studies_{k}"] == 4).all()


def test_mapped_label_null_finds_nothing_when_the_two_sides_are_the_same_data():
    rng = np.random.default_rng(21)
    C, cond = _two_sided(rng)
    template = cond.loc[[c for c in cond.index if cond.loc[c, "study"] in ("s0", "s1", "s2")]]
    N = DG.mapped_label_null(C, cond, np.ones(len(cond), bool), template, stratum_col="stratum",
                             strata=("x", "y", "z"), genes=C.index, repeats=3, permutations=50)
    assert N["called"].sum() == 0 and N["every_stratum"].sum() == 0


def test_mapped_label_null_refuses_a_pool_that_cannot_hold_both_sides():
    rng = np.random.default_rng(22)
    C, cond = _two_sided(rng, studies=4)
    template = cond.loc[[c for c in cond.index if cond.loc[c, "study"] in ("s0", "s1", "s2")]]
    with pytest.raises(ValueError):
        DG.mapped_label_null(C, cond, np.ones(len(cond), bool), template, stratum_col="stratum",
                             strata=("x",), genes=C.index, repeats=1, permutations=10)


def test_a_stratum_never_takes_a_column_twice_in_the_null():
    """Two strata sharing a column would make "called in every stratum" easier than it really is."""
    rng = np.random.default_rng(23)
    C, cond = _two_sided(rng)
    template = cond.loc[[c for c in cond.index if cond.loc[c, "study"] in ("s0", "s1", "s2")]]
    N = DG.mapped_label_null(C, cond, np.ones(len(cond), bool), template, stratum_col="stratum",
                             strata=("x", "y", "z"), genes=C.index, repeats=1, permutations=20)
    # three studies of four columns each, split between three strata: every stratum keeps three studies
    assert int(N.loc[0, "studies_x"]) == int(N.loc[0, "studies_y"]) == int(N.loc[0, "studies_z"]) == 3
