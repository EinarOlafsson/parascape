import pickle

import numpy as np
import pandas as pd
import pytest

from parascape import paper_catalogue_insights as pc
from parascape.gene_graph_dataset import Label


def _labels():
    y_loc = np.array(["a", "b", None, "a", None], object)
    y_pu = np.array(["host-facing", "other", "other", "other", "host-facing"], object)
    y_go = np.array(["member", "other", "member", "other", "other"], object)
    return {"hyperLOPIT niche": Label(y_loc, "categorical", "observed", "location"),
            "effect on host": Label(y_pu, "binary", "observed", "host-facing", True, "host-facing"),
            "GO: translation (copied by orthology)": Label(y_go, "binary", "copied by orthology", "function", True,
                                                           "member")}


def test_known_values_pu_counts_positives_only():
    L = _labels()
    assert list(pc.known_values(L["effect on host"])) == [True, False, False, False, True]
    assert list(pc.known_values(L["hyperLOPIT niche"])) == [True, True, False, True, False]


def test_catalogue_table_and_matrix():
    L = _labels()
    t = pc.catalogue_table(L, extra={"fitness score": ("fitness", "direct", [1, 1, 1, 0, 1])}).set_index("label")
    assert t.loc["hyperLOPIT niche", "genes"] == 3
    assert t.loc["effect on host", "genes"] == 2
    assert t.loc["GO: translation (copied by orthology)", "type"] == "GO process"
    assert t.loc["GO: translation (copied by orthology)", "group"] == "orthology"
    assert t.loc["fitness score", "genes"] == 4
    K = pc.known_matrix(list("vwxyz"), L)
    assert list(K.columns) == ["GO process", "host-facing", "location"]
    assert K.loc["v"].all() and not K.loc["y", "host-facing"]
    G = pc.known_by_group(list("vwxyz"), L)
    assert list(G["orthology"]) == [True, False, True, False, False]


def test_type_overlap():
    K = pd.DataFrame({"a": [1, 1, 0, 0], "b": [1, 0, 1, 0]}, dtype=bool)
    O = pc.type_overlap(K)
    assert O.loc["a", "a"] == 1
    assert O.loc["a", "b"] == pytest.approx(0.5)
    assert O.loc["b", "a"] == pytest.approx(0.5)


def test_share_ci_brackets_the_share():
    flag = np.r_[np.ones(30), np.zeros(70)]
    t = pc.share_ci(flag, n_boot=500, seed=1)
    r = t.iloc[0]
    assert r["share"] == pytest.approx(0.3)
    assert r["lo"] < 0.3 < r["hi"]
    assert r["genes"] == 100 and r["hits"] == 30


def test_mean_ci_groups_in_order():
    t = pc.mean_ci([1, 2, 3, 10, 10, np.nan], ["x", "x", "x", "y", "y", "y"], order=["y", "x", "z"])
    assert list(t["group"]) == ["y", "x", "z"]
    assert t.iloc[0]["mean"] == 10 and t.iloc[0]["genes"] == 2
    assert t.iloc[1]["mean"] == 2
    assert t.iloc[2]["genes"] == 0


def test_wilson():
    lo, hi = pc.wilson(8, 10)
    assert 0.44 < lo < 0.5 and 0.94 < hi < 0.98
    lo, hi = pc.wilson(np.array([0, 5]), np.array([10, 10]))
    assert lo[0] == pytest.approx(0, abs=1e-12) and hi[1] > 0.5


def test_bootstrap_auprc_perfect_and_interval():
    y = np.array(["a"] * 20 + ["b"] * 20, object)
    P = np.c_[np.r_[np.ones(20), np.zeros(20)], np.r_[np.zeros(20), np.ones(20)]]
    r = pc.bootstrap_auprc(P, y, ["a", "b"], "categorical", n_boot=50)
    assert r["auprc"] == pytest.approx(1.0) and r["lo"] == pytest.approx(1.0)
    rng = np.random.default_rng(0)
    yb = np.array(["no"] * 80 + ["yes"] * 20, object)
    Pb = rng.uniform(size=(100, 2))
    rb = pc.bootstrap_auprc(Pb, yb, ["no", "yes"], "binary", n_boot=100)
    assert rb["lo"] <= rb["auprc"] <= rb["hi"]


def test_stacked_predictions_and_true_class_probability(tmp_path):
    paths = []
    for s in range(2):
        r = {"classes": ["a", "b"], "kind": "categorical", "seed": s, "test_idx": np.array([0, 2]),
             "P": np.array([[0.8, 0.2], [0.3, 0.7 + 0.1 * s]])}
        p = tmp_path / f"p{s}.pkl"
        pickle.dump(r, open(p, "wb"))
        paths.append(str(p))
    genes, P, classes, kind = pc.stacked_predictions(paths)
    assert list(genes) == [0, 2] and classes == ["a", "b"] and kind == "categorical"
    assert P[0, 0] == pytest.approx(0.8)
    y = np.array(["a", None, "b"], object)
    t = pc.true_class_probability(paths, y, [0, 2])
    assert len(t) == 4
    assert t[t.gene == 0]["p_true"].tolist() == pytest.approx([0.8, 0.8])
    assert set(t[t.gene == 2]["predicted"]) == {"b"}


def test_band_table():
    c = pd.DataFrame({"label": ["x", "x", "y", "y"], "certainty": [0.85, 0.95, 0.5, 1.0]})
    t = pc.band_table(c)
    assert list(t.columns) == ["0.4-0.6", "0.6-0.8", "0.8-0.9", "0.9-1"]
    assert t.loc["x", "0.8-0.9"] == 1 and t.loc["y", "0.9-1"] == 1 and t.loc["y", "0.4-0.6"] == 1


def test_bootstrap_auprc_interval_contains_estimate_for_rare_classes():
    rng = np.random.default_rng(3)
    y = np.array(list("aaaaaaaaaabbbbbbbbbbccd") * 6, object)
    cls = ["a", "b", "c", "d"]
    P = rng.dirichlet(np.ones(4), len(y))
    r = pc.bootstrap_auprc(P, y, cls, "categorical", n_boot=100)
    assert r["lo"] <= r["auprc"] <= r["hi"]


def test_examples_by_class():
    y = np.array(["x", "x", "x", "y", "y", None, "z"], object)
    names = ["A", None, "C", "D", "E", "F", "G"]
    w = [1, 9, 5, 2, 3, 99, 1]
    assert pc.examples_by_class(y, names, w, 2) == [2, 4]


def test_kegg_is_host_map():
    from parascape import label_catalogue as LC
    assert LC.kegg_is_host_map("Toxoplasmosis (tgo05145)")
    assert LC.kegg_is_host_map("Th17 cell differentiation (tgo04659)")
    assert not LC.kegg_is_host_map("Ribosome (tgo03010)")
    assert not LC.kegg_is_host_map("IgSF CAM signaling (tgo04517)")
    assert not LC.kegg_is_host_map("Phagosome (tgo04145)")
    assert not LC.kegg_is_host_map("module 01")


def test_kegg_label_table_has_no_host_maps():
    import os
    from parascape import label_catalogue as LC
    p = os.path.join(os.path.dirname(LC.__file__), "data", "interaction_labels", "kegg_pathway_label.tsv")
    k = pd.read_csv(p, sep="\t", dtype=str)
    assert not k["label"].map(LC.kegg_is_host_map).any()
