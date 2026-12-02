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
