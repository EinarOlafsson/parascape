"""parascape.infer_benchmark and parascape.label_benchmark: the held-out label benchmark behind paper figure 1."""
import numpy as np
import pandas as pd

from parascape import infer_benchmark as IB
from parascape import label_benchmark as LB
from parascape import methods as M


def _toy(n=240, seed=0):
    rng = np.random.default_rng(seed)
    y = np.array(["a", "b", "c"], object)[rng.integers(0, 3, n)]
    centres = {"a": [3, 0, 0, 0], "b": [0, 3, 0, 0], "c": [0, 0, 3, 0]}
    X = np.array([centres[v] for v in y], float) + rng.normal(0, 1, (n, 4))
    fam = np.array([f"f{i // 2}" for i in range(n)], object)
    return X, y, fam


def test_families_folds_and_split_keep_families_whole():
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(50)],
                          "orthogroup": [f"OG{i // 3}" if i < 45 else "" for i in range(50)]})
    fam = IB.families(nodes)
    assert fam[46] == "self:g46"
    folds = IB.family_folds(fam, 5, 0)
    for f in pd.unique(fam):
        assert len(set(folds[fam == f])) == 1
    fin = IB.final_split(fam)
    assert 0 < fin.sum() < len(fin)
    for f in pd.unique(fam):
        assert len(set(fin[fam == f])) == 1


def test_recovery_f1_perfect_and_bh():
    y = np.array(["a"] * 30 + ["b"] * 30, object)
    part = np.array([0] * 30 + [1] * 30)
    train = np.arange(60) % 2 == 0
    f1, per = IB.recovery_f1(part, y, "categorical", train, ~train)
    assert f1 == 1.0 and set(per) == {"a", "b"}
    q = IB.bh([0.01, 0.04, 0.03, np.nan])
    assert np.isnan(q[3]) and np.all(q[:3] <= 1) and q[0] <= q[1]
    m, per2, largest = IB.score_partition(part, {"x": (y, "categorical")}, train, ~train)
    assert m == 1.0 and largest == 0.5


def test_knn_votes_ignores_unlabelled_training_genes():
    X, y, _ = _toy()
    y = y.copy()
    y[:40] = None                                     # unlabelled genes inside the training mask
    train = np.arange(len(y)) < 180
    test = ~train
    classes = LB.classes_of(y, train)
    P = M.knn_votes(X, y, train, test, classes)
    assert P.shape == (test.sum(), 3) and np.allclose(P.sum(axis=1), 1)
    acc = (np.array(classes, object)[P.argmax(axis=1)] == y[test]).mean()
    assert acc > 0.8
    P1 = M.knn_votes(X, y, train, test, classes, k=1)
    assert np.all(P1.sum(axis=1) <= 1 + 1e-9)          # the prior counts unlabelled training genes, as E18 did


def test_run_split_and_score_split_beat_shuffled():
    X, y, fam = _toy()
    blocks = {"v1": X[:, :2].astype(np.float32), "v2": X[:, 2:].astype(np.float32)}
    D = {"ids": np.array([f"g{i}" for i in range(len(y))]), "blocks": blocks, "curated_weights": {}}
    F = LB.make_features(D, ["v1", "v2"])
    fin = IB.final_split(fam)
    train, test = ~fin, fin
    folds = IB.family_folds(fam, 5, 0)
    res, classes = LB.run_split(F, "toy", y, train, test, folds, per_view_gbm=False)
    assert {"knn_int", "lp_int", "gbm", "knn:v1", "stack_views", "stack_all"} <= set(res)
    d = {"classes": classes, "kind": "categorical", "res": {"stack_all": res["stack_all"]},
         "train_idx": np.flatnonzero(train), "test_idx": np.flatnonzero(test)}
    s = LB.score_split(d, y)["stack_all"]
    assert s["f1"] > 0.7 and len(s["cal"]) == test.sum()
    ys = y.copy()
    ys[train] = np.random.default_rng(1).permutation(ys[train])
    res_s, cl_s = LB.run_split(F, "toy", ys, train, test, folds, per_view_gbm=False)
    d_s = {**d, "classes": cl_s, "res": {"stack_all": res_s["stack_all"]}}
    assert LB.score_split(d_s, y)["stack_all"]["f1"] < s["f1"] - 0.3


def test_decide_prf_threshold():
    classes = ["neg", "pos"]
    P = np.array([[0.9, 0.1], [0.2, 0.8], [0.4, 0.6]])
    pred, conf = LB.decide(P, classes, "binary", None, thr=0.7)
    assert list(pred) == [-1, 1, -1]
    y = np.array(["neg", "pos", "pos"], object)
    p, r, f = LB.prf(pred, y, classes, "binary")
    assert p == 1.0 and r == 0.5
    t = LB.best_threshold(np.array([0.1, 0.2, 0.8, 0.9]), np.array([False, False, True, True]))
    assert 0.2 < t <= 0.8


def test_interpolated_pr_and_confusion():
    s = np.array([0.9, 0.8, 0.3, 0.1])
    t = np.array([True, False, True, False])
    pi, grid, ap = LB.interpolated_pr(s, t)
    assert len(pi) == len(grid) == 201 and 0 < ap <= 1 and pi[0] == 1.0
    conf = pd.DataFrame({"known": ["nucleus", "nucleus", "ER"], "predicted": ["nucleus", "ER", "ER"]})
    R = LB.confusion_matrix(conf, ["nucleus", "ER"])
    assert R.loc["nucleus", "nucleus"] == 0.5 and R.loc["ER", "ER"] == 1.0
    assert LB.coarse_compartment("rhoptries 1") == "apical secretory"


def test_label_transfer_still_uses_the_shared_learners():
    X, y, fam = _toy(120)
    yk = y.copy()
    yk[:20] = None
    r = M.label_transfer({"v": X}, yk, fam)
    assert r["proba"].shape == (120, 3) and r["oof_mask"].sum() == 100
