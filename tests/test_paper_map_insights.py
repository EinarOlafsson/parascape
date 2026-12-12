import numpy as np
import pandas as pd
import pytest

from parascape import paper_map_insights as pm


def test_neighbour_same_share_separated_groups():
    rng = np.random.default_rng(1)
    a = rng.normal(0, 0.1, (30, 2))
    b = rng.normal(5, 0.1, (30, 2))
    xy = np.vstack([a, b])
    g = ["a"] * 30 + ["b"] * 30
    t = pm.neighbour_same_share(xy, g, k=5, n_shuffle=50, seed=0).set_index("group")
    assert t.loc["a", "observed"] == pytest.approx(1.0)
    assert t.loc["a", "shuffled"] < 0.7
    assert t.loc["a", "fold"] > 1.4
    assert t.loc["a", "p"] == pytest.approx(1 / 51)
    assert t.loc["a", "members"] == 30


def test_neighbour_same_share_needs_enough_genes():
    with pytest.raises(ValueError):
        pm.neighbour_same_share(np.zeros((3, 2)), ["a", "b", "a"], k=5)


def test_share_by_bins():
    t = pm.share_by_bins([True, True, False, False, True], [0, 0, 3, 30, 30], [-1, 0, 5, 1000],
                         labels=["0", "1-5", ">5"])
    assert list(t["genes"]) == [2, 1, 2]
    assert list(t["share"]) == [1.0, 0.0, 0.5]


def test_cluster_of_group():
    cl = pd.Series([1, 1, 2, 2, 2], index=list("abcde"))
    gr = pd.Series(["x", "x", "x", "y", None], index=list("abcde"))
    t = pm.cluster_of_group(cl, gr).set_index("group")
    assert t.loc["x", "cluster"] == 1 and t.loc["x", "members_in_cluster"] == 2
    assert t.loc["x", "share"] == pytest.approx(2 / 3)
    assert t.loc["y", "cluster"] == 2


def test_driver_matrix_takes_max_per_kind():
    d = pd.DataFrame({"cluster": [0, 0, 0, 1], "view": ["sequence", "esm", "translation", "sequence"],
                      "separation": [0.2, 0.9, 0.5, 0.1]})
    m = pm.driver_matrix(d, {"A": 0, "B": 1})
    assert m.loc["A", "sequence"] == 0.9
    assert m.loc["A", "ribosome profiling"] == 0.5
    assert np.isnan(m.loc["B", "ribosome profiling"])
    assert list(m.columns) == ["ribosome profiling", "sequence"]


def test_most_cited_examples_sums_fine_classes_and_keeps_misses():
    P = pd.DataFrame({"rhoptries 1": [0.6, 0.1, 0.2], "rhoptries 2": [0.2, 0.1, 0.1],
                      "micronemes": [0.2, 0.8, 0.7]}, index=["g1", "g2", "g3"])
    f2g = {"rhoptries 1": "rhoptries", "rhoptries 2": "rhoptries", "micronemes": "micronemes"}
    names = pd.Series({"g1": "ROP1", "g2": "MIC2", "g3": "N/A"})
    cites = pd.Series({"g1": 10, "g2": 50, "g3": 99})
    known = pd.Series({"g1": "rhoptries", "g2": "rhoptries", "g3": "micronemes"})
    t = pm.most_cited_examples(P, f2g, names, cites, known, per_group=1, order=["rhoptries", "micronemes"])
    assert list(t["name"]) == ["MIC2"]            # most cited named rhoptry protein; g3 has no name
    assert t.loc[0, "predicted"] == "micronemes"   # a miss is kept
    assert t.loc[0, "p_known"] == pytest.approx(0.2)
    assert t.loc[0, "rhoptries"] == pytest.approx(0.2)


def test_integration_only_counts():
    c = pd.DataFrame({"label": ["L"] * 4, "known": ["a", "a", "b", None], "predicted": ["a", "a", "a", "a"],
                      "conf_all": [0.9, 0.95, 0.9, 0.99], "conf x": [0.1, 0.85, 0.9, 0.1],
                      "conf y": [np.nan, 0.2, 0.1, 0.1]})
    t = pm.integration_only_counts(c, ["conf x", "conf y"]).set_index("label")
    assert t.loc["L", "known"] == 3
    assert t.loc["L", "confident_right"] == 2
    assert t.loc["L", "integration_only"] == 1
    assert t.loc["L", "single_confident"] == 1
    assert t.loc["L", "between"] == 0


def test_benchmark_summary_and_reliability():
    s = pd.DataFrame({"split": ["held-out"] * 3, "label": ["L"] * 3, "method": ["m"] * 3, "seed": [1, 0, 2],
                      "auprc": [0.5, 0.4, 0.6], "chance": [0.1] * 3, "n_test": [10] * 3})
    t = pm.benchmark_summary(s, "held-out", ["L"], ["m"]).iloc[0]
    assert t["mean"] == pytest.approx(0.5) and t["worst"] == pytest.approx(0.4) and t["seeds"] == 3
    assert t["values"] == "0.4000;0.5000;0.6000"
    r = pd.DataFrame({"score": ["p_correct"] * 2, "control": ["real"] * 2, "bin": ["0-0.2"] * 2,
                      "genes": [1, 3], "predicted": [0.1, 0.2], "observed": [0.0, 0.4]})
    p = pm.pooled_reliability(r).iloc[0]
    assert p["genes"] == 4 and p["predicted"] == pytest.approx(0.175) and p["observed"] == pytest.approx(0.3)


def test_neighbourhood_composition():
    cl = pd.Series([1, 1, 1, 2], index=list("abcd"))
    un = pd.Series([True, False, True, False], index=list("abcd"))
    st = pd.Series([True, np.nan, False, True], index=list("abcd"))
    t = pm.neighbourhood_composition(cl, {"x": 1, "y": 2}, un, st).set_index("row")
    assert t.loc["x", "genes"] == 3 and t.loc["x", "uncharacterised"] == 2 and t.loc["x", "characterised"] == 1
    assert t.loc["x", "stage_measured"] == 2 and t.loc["x", "stage_up_share"] == pytest.approx(0.5)
    assert t.loc["y", "stage_up"] == 1
