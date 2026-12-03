"""parascape.cluster_validation: data types left out, and known pairs kept in one cluster (synthetic data)."""
from types import SimpleNamespace

import numpy as np
import pandas as pd

from parascape import cluster_validation as CV


def test_class_f1_means_per_class_and_overall():
    vals = {k: float(i) for i, k in enumerate(CV.LABEL_CLASS)}
    out = CV.class_f1(vals.get)
    assert set(out) == set(CV.CLASSES)
    loc = [vals[k] for k, c in CV.LABEL_CLASS.items() if c == "location"]
    assert np.isclose(out["location"], np.mean(loc))
    assert np.isclose(out["all"], np.mean(list(vals.values())))


def test_pair_index_dedupes_sorts_and_drops_self_and_unknown():
    ids = np.array(["a", "b", "c", "d"])
    f = pd.DataFrame({"gene_a": ["b", "a", "a", "c", "x"], "gene_b": ["a", "b", "a", "d", "a"]})
    P = CV.pair_index(ids, f)
    assert P.tolist() == [[0, 1], [2, 3]]
    assert CV.pair_index(ids, f.iloc[[2]]).shape == (0, 2)


def test_pair_recall_and_permutation_null():
    part = np.array([0, 0, 1, 1, -1, 2])
    P = np.array([[0, 1], [2, 3], [0, 2], [0, 4]])
    r, n = CV.pair_recall(part, P)
    assert n == 3 and np.isclose(r, 2 / 3)
    rng = np.random.default_rng(0)
    q = CV.permute(part, rng)
    assert (q == -1).sum() == 1 and q[4] == -1
    assert sorted(q[q >= 0]) == sorted(part[part >= 0])
    s = CV.pair_recall_vs_null(part, P, np.random.default_rng(1), shuffles=20)
    assert s["n"] == 3 and np.isclose(s["kept_pct"], 200 / 3)
    assert s["null_lo_pct"] <= s["null_pct"] <= s["null_hi_pct"]


def test_ipms_strata_by_prey_rank():
    ids = [f"g{i}" for i in range(8)]
    pairs = pd.DataFrame({"bait": ["g0"] * 7 + ["g1", "g1"], "prey": [f"g{i}" for i in range(1, 8)] + ["g0", "g0"],
                          "z": [9, 8, 7, 6, 5, 4, 3, 2.0, 5.0]})
    sets, P = CV.ipms_strata_pairs(ids, pairs)
    assert len(P) == 8                                   # g1-g0 seen twice keeps its highest z
    assert len(sets["top 5"]) == 5 and len(sets["all"]) == 7     # g0-g1 and g1-g0 are one unordered pair
    T = pd.DataFrame({"pairs": ["x", "x"], "n": [10, 10], "kept_pct": [20.0, 30.0], "null_pct": [5.0, 5.0]})
    g = CV.strata_trend(T)
    assert np.isclose(g.loc["x", "kept_pct"], 25) and np.isclose(g.loc["x", "ratio"], 5)


class _FakeCA:
    @staticmethod
    def feature_views(nodes, drop, min_cover=None):
        return {"transcript": ["t1", "t2"], "conservation": ["c1"]}

    @staticmethod
    def default_weights(views):
        return {v: 1.0 for v in views}

    @staticmethod
    def _unpack(X):
        return X, None, False


def _fake_ctx(n=300, seed=0):
    rng = np.random.default_rng(seed)
    y = np.array(rng.choice(["A", "B", "C"], n), object)
    fin = np.zeros(n, bool)
    fin[::4] = True
    truth = {"A": 0, "B": 1, "C": 2}

    def run(seed, drop_cols=(), extra_keep=None):
        # the 'transcript' columns carry the signal: without them the clusters are random
        if {"t1", "t2"} <= set(drop_cols):
            part = np.random.default_rng(seed + 50).integers(0, 3, n)
        else:
            part = np.array([truth[v] for v in y])
        return SimpleNamespace(partition=part)
    ctx = SimpleNamespace(CA=_FakeCA, nodes=None, drop=set(), cfg={"min_cover": 0.2},
                          weights=lambda: {"transcript": 1.0, "conservation": 1.0},
                          used_columns=lambda: [("transcript", "t1"), ("transcript", "t2"), ("conservation", "c1"),
                                                ("esm", 0), ("esm", 1)],
                          extra={"esm": np.zeros((n, 2))}, ev={}, labels={"hyperLOPIT niche": (y, "categorical")},
                          dev=~fin, fin=fin, run=run)
    return ctx


def test_leave_one_data_type_out_finds_the_informative_type():
    ctx = _fake_ctx()
    types = {"RNA-seq": (("transcript",), (), ()), "conservation": (("conservation",), (), ()),
             "sequence / structure": ((), (), ("esm",))}
    saved = []
    L = CV.leave_one_data_type_out(ctx, data_types=types, save=saved.append, draws=2)
    assert set(L["arm"]) == {"full", "RNA-seq", "conservation", "sequence / structure", "null:RNA-seq",
                             "null:conservation", "null:sequence / structure"}
    assert saved and len(saved[-1]) == len(L)
    full = L.loc[L["arm"] == "full", "f1:hyperLOPIT niche"]
    assert np.allclose(full, 1.0)
    assert L.loc[L["arm"] == "RNA-seq", "f1:hyperLOPIT niche"].max() < 0.6
    # resume: nothing is rerun
    again = CV.leave_one_data_type_out(ctx, rows=L.to_dict("records"), data_types=types, draws=2)
    assert len(again) == len(L)
    # the label-class matrix: every other label column filled with the same F1 so every class is defined
    for k in CV.LABEL_CLASS:
        L[f"f1:{k}"] = L["f1:hyperLOPIT niche"]
    cols = pd.DataFrame({"data type": list(types), "columns": [2, 1, 2], "weighted": [1, 1, 1]})
    kept, dropped, _c, loss, beyond, within, nulls, lab = CV.leaveout_matrix(L, cols)
    assert dropped == [] and set(kept) == set(types)
    assert loss.loc["RNA-seq", "all"] > 40
    assert beyond.loc["RNA-seq", "all"] > beyond.loc["conservation", "all"]
    assert set(nulls["RNA-seq"]) == set(CV.CLASSES)


# --------------------------- a partition against a reference labelling (Einar, 2026-12-03)
def test_a_perfect_partition_scores_one_everywhere_and_the_shuffle_does_not():
    y = np.array(["A"] * 50 + ["B"] * 50 + ["C"] * 50, dtype=object)
    part = np.repeat([0, 1, 2], 50)
    out = CV.partition_label_agreement(part, y, shuffles=8)
    for key in ("pair_precision", "pair_recall", "pair_f1", "class_precision", "class_recall",
                "class_f1"):
        assert np.isclose(out[key], 1.0)
        assert out[key + "_shuffled"] < 0.6
    assert out["clusters"] == 3 and out["tiny_clusters"] == 0
    assert np.isclose(out["largest_share"], 1 / 3)


def test_one_giant_cluster_wins_recall_and_loses_precision():
    """The whole reason precision is reported beside recall: everything in one cluster recalls
    every same-label pair and gets the precision of the class mixture."""
    y = np.array(["A"] * 60 + ["B"] * 40, dtype=object)
    out = CV.partition_label_agreement(np.zeros(100, dtype=int), y, shuffles=4)
    assert np.isclose(out["pair_recall"], 1.0)
    assert out["pair_precision"] < 0.55
    assert np.isclose(out["largest_share"], 1.0)


def test_tiny_clusters_and_unassigned_items_are_counted():
    y = np.array(["A"] * 60 + ["B"] * 40, dtype=object)
    part = np.concatenate([np.zeros(59, int), [1], np.full(39, 2), [-1]])
    out = CV.partition_label_agreement(part, y, shuffles=2)
    assert out["clusters"] == 3 and out["tiny_clusters"] == 1 and out["smallest_cluster"] == 1
    assert out["n_items"] == 100 and out["n_labelled"] == 99


def test_unknown_labels_are_left_out_rather_than_scored():
    y = np.array(["A"] * 40 + [None] * 20 + ["B"] * 40, dtype=object)
    out = CV.partition_label_agreement(np.repeat([0, 1], 50), y, shuffles=2)
    assert out["n_labelled"] == 80 and out["n_classes"] == 2
    assert out["pair_recall"] > 0.9


def test_mismatched_lengths_are_refused():
    import pytest
    with pytest.raises(ValueError, match="cluster labels for"):
        CV.partition_label_agreement(np.zeros(5, int), np.array(["A"] * 6, dtype=object))


def test_adjusted_rand_is_one_for_a_relabelling_and_zero_at_chance():
    a = np.repeat(["x", "y", "z"], 40)
    assert np.isclose(CV.adjusted_rand(a, np.repeat([2, 0, 1], 40)), 1.0)
    rng = np.random.default_rng(0)
    draws = [CV.adjusted_rand(a, rng.permutation(a)) for _ in range(20)]
    assert abs(float(np.mean(draws))) < 0.05


def test_adjusted_rand_leaves_out_items_either_side_does_not_place():
    a = np.array(["x"] * 20 + ["y"] * 20, dtype=object)
    b = np.array(["x"] * 20 + ["y"] * 19 + [None], dtype=object)
    assert np.isclose(CV.adjusted_rand(a, b), 1.0)
    import pytest
    with pytest.raises(ValueError, match="cluster labels against"):
        CV.adjusted_rand(np.zeros(5, int), np.zeros(6, int))
