"""The paper predictor: it reads real structure, it keeps families inside one fold, and it is
honest when the measurements carry nothing."""
from __future__ import annotations

import numpy as np

from parascape import paper_inference as PI


def toy(n_per=40, seed=1):
    """Three well separated clouds, each with its own label, and a family per gene."""
    rng = np.random.default_rng(seed)
    centres = np.array([[0.0, 0.0], [8.0, 0.0], [0.0, 8.0]])
    X = np.vstack([c + rng.normal(0, 0.4, (n_per, 2)) for c in centres])
    values = np.array(sum([[name] * n_per for name in ("a", "b", "c")], []), object)
    families = np.array(["fam%d" % (i // 4) for i in range(len(values))], object)
    return X, values, families


def test_family_folds_keep_a_family_together():
    _X, _v, fam = toy()
    folds = PI.family_folds(fam)
    for name in set(fam):
        assert len(set(folds[fam == name])) == 1


def test_folds_are_all_used_and_balanced():
    _X, _v, fam = toy()
    folds = PI.family_folds(fam)
    counts = np.bincount(folds, minlength=PI.FOLDS)
    assert (counts > 0).all()
    assert counts.max() - counts.min() <= 4 * 2      # one family is four genes


def test_separated_clouds_are_recovered():
    X, values, fam = toy()
    rows, per = PI.fold_scores(X, values, PI.family_folds(fam))
    assert rows
    assert np.mean([r["accuracy"] for r in rows]) > 0.95
    assert set(per) == {"a", "b", "c"}
    assert np.mean([r["chance"] for r in rows]) < 0.5


def test_noise_scores_near_chance():
    rng = np.random.default_rng(0)
    X = rng.normal(0, 1, (120, 2))
    values = np.array(["a", "b", "c"] * 40, object)
    fam = np.array(["fam%d" % i for i in range(120)], object)
    rows, _per = PI.fold_scores(X, values, PI.family_folds(fam))
    assert np.mean([r["accuracy"] for r in rows]) < 0.55


def test_held_out_calls_cover_every_labelled_gene_once():
    X, values, fam = toy()
    pos, truth, call, conf = PI.held_out_calls(X, values, PI.family_folds(fam))
    assert len(set(pos.tolist())) == len(pos) == len(values)
    assert (truth == values[pos]).all()
    assert ((conf >= 0) & (conf <= 1 + 1e-9)).all()
    assert (call == truth).mean() > 0.95


def test_unknown_values_are_not_scored():
    X, values, fam = toy()
    values = values.copy()
    values[:10] = ""
    values[10:15] = "nan"
    pos, _truth, _call, _conf = PI.held_out_calls(X, values, PI.family_folds(fam))
    assert not set(range(15)) & set(pos.tolist())


def test_propose_calls_the_unlabelled_from_the_labelled():
    X, values, _fam = toy()
    values = values.copy()
    want = [0, 45, 95]
    values[want] = ""
    call, conf = PI.propose(X, values, want)
    assert list(call) == ["a", "b", "c"]
    assert (conf > 0.8).all()


def test_dense_block_fills_gaps_and_reduces():
    rng = np.random.default_rng(3)
    A = rng.normal(0, 1, (200, 80))
    A[::7, :5] = np.nan
    sparse = np.full((200, 3), np.nan)
    sparse[:10] = 1.0                       # fewer than MIN_COLUMN genes: dropped
    X, measured = PI.dense_block({"a": A, "b": sparse}, ["a", "b", "missing"])
    assert X.shape == (200, PI.DIMS)
    assert np.isfinite(X).all()
    assert measured.all()


def test_dense_block_reports_nothing_when_there_is_nothing():
    X, measured = PI.dense_block({}, ["a"])
    assert X is None and measured is None
