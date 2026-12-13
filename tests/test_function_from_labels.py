"""Functional tests of parascape.function_from_labels: a combination of two labels is learnt where neither label
alone predicts the statement, a feature whose views produced the target is never offered, two labels from the same
views are never paired, the calibration cannot flatter itself, and a shuffled target is not significant."""
import numpy as np
import pandas as pd
import pytest

pytest.importorskip("sklearn")

from parascape import function_from_labels as FL  # noqa: E402


def _xor_setup(n=300, seed=0):
    """Target = genes that carry BOTH label a and label b; neither alone is informative."""
    rng = np.random.default_rng(seed)
    a = rng.random(n) < 0.5
    b = rng.random(n) < 0.5
    noise = np.array([rng.random(n) < 0.3 for _ in range(4)])
    X = np.vstack([a, b, *noise]).T
    cols = ["loc=x", "fam=y", "n1=1", "n2=2", "n3=3", "n4=4"]
    types = [c.split("=")[0] for c in cols]
    y = a & b
    return X, cols, types, y


def test_a_combination_is_learnt_where_neither_label_alone_predicts():
    X, cols, types, y = _xor_setup()
    fold = np.arange(len(y)) % 5
    single = FL.learn(X.astype(float), cols, y, fold, n_shuffle=5)
    use = np.ones(len(cols), bool)
    P, pn = FL.pair_features(X, cols, types, use, removal={})
    both = FL.learn(np.hstack([X, P]).astype(float), cols + pn, y, fold, n_shuffle=5)
    pair = "loc=x + fam=y" if "loc=x + fam=y" in pn else "fam=y + loc=x"
    assert pair in pn
    assert both["separation"] > single["separation"] + 0.1
    assert both["top"][0] == pair, "the pair, not either label, is what the model leans on"


def test_a_label_whose_views_produced_the_target_is_never_a_feature():
    cols = ["pathway=glycolysis", "compartment=Golgi", "fold class=f1"]
    types = [c.split("=")[0] for c in cols]
    removal = {"pathway": {"sequence", "esm"}, "compartment": {"place"}, "fold class": {"sequence", "3di"}}
    ok = FL.allowed_features(cols, types, "pathway", removal)
    assert list(ok) == [False, True, False], "the target's own type and anything sharing its views are dropped"


def test_two_labels_from_the_same_views_are_never_paired():
    X = np.ones((20, 2), bool)
    cols, types = ["fold class=f1", "InterPro domain family=PF1"], ["fold class", "InterPro domain family"]
    removal = {"fold class": {"sequence", "3di"}, "InterPro domain family": {"sequence"}}
    _P, names = FL.pair_features(X, cols, types, np.ones(2, bool), removal)
    assert names == [], "one piece of evidence must not become a combination with itself"


def test_the_calibration_cannot_flatter_itself():
    score = np.linspace(1, 0, 100)
    y = np.zeros(100, bool); y[:40] = True             # the 40 best are right, then nothing is
    thr = FL.calibrate(score, y)
    assert thr[0.9] >= thr[0.8] >= thr[0.7], "a stricter level never sits below a looser one"
    assert (score >= thr[0.8]).sum() <= 50 and y[score >= thr[0.8]].mean() >= 0.8


def test_a_shuffled_target_is_not_significant():
    X, cols, _types, y = _xor_setup()
    rng = np.random.default_rng(1)
    r = FL.learn(X.astype(float), cols, rng.permutation(y), np.arange(len(y)) % 5, n_shuffle=30)
    assert r["p"] > 0.05


def test_new_calls_below_the_floor_are_not_labels():
    calls = pd.DataFrame([dict(gene_id="g1", label_type="compartment", label_class="Golgi", score=0.9,
                               estimated_precision=0.9, min_precision_passed=0.8),
                          dict(gene_id="g2", label_type="compartment", label_class="Golgi", score=0.9,
                               estimated_precision=0.7, min_precision_passed=0.7)])
    n = FL.new_labels(calls)
    assert list(n.gene_id) == ["g1"]


def test_an_indicator_too_rare_to_learn_is_left_out():
    labels = pd.DataFrame([dict(gene_id=f"g{i}", type="loc", value="Golgi") for i in range(FL.MIN_FEATURE)]
                          + [dict(gene_id="g0", type="loc", value="rare")])
    X, cols, _t = FL.indicator_matrix(labels, [f"g{i}" for i in range(FL.MIN_FEATURE)])
    assert cols == ["loc=Golgi"] and X[:, 0].all()
