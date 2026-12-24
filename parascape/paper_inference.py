"""The predictor the ParaScape paper measures itself with, as ParaScape functions.

Einar 2026-12-24: every figure of the paper, and the data under it, must be reproducible from
notebooks that call ParaScape, not from scripts that live beside the figures. The figure scripts
each carried their own copy of the same held-out predictor; it lives here now, so the paper, the
notebooks and the program all run the one implementation.

What the predictor is, in plain words: a gene takes the label that most of its nearest labelled
neighbours carry, where "nearest" is measured in whatever block of measurements is being tested
and a closer neighbour counts for more. Nothing is fitted, so a result is a property of the
measurements rather than of a model.

How it is scored: five folds, with whole gene families inside one fold, so a gene is never scored
by its own relatives; chance is the commonest label of the training part.

    from parascape import paper_inference as PI

    folds = PI.family_folds(families)
    out = PI.score_blocks(X, labels, folds)        # accuracy, macro F1 and chance per fold
    call, conf = PI.neighbour_call(X, labels, train, test)
"""
from __future__ import annotations

from collections import Counter

import numpy as np

#: the settings the paper used throughout; a notebook may pass others, but these are the defaults
FOLDS = 5
SEED = 0
NEIGHBOURS = 25
DIMS = 50
MIN_COLUMN = 50          # a column is kept when at least this many genes carry it
MIN_TEST, MIN_TRAIN = 5, 20


def is_known(values) -> np.ndarray:
    """Which entries carry a label: a non-empty string, with "nan" and "None" counted as empty."""
    return np.array([isinstance(x, str) and x.strip() not in ("", "nan", "None")
                     for x in values])


def family_folds(families, folds: int = FOLDS, seed: int = SEED) -> np.ndarray:
    """Fold number per gene, whole gene families kept inside one fold.

    A gene family split across folds would let a gene be scored by its own relatives, which reads
    as accuracy that the measurements did not earn.
    """
    rng = np.random.default_rng(seed)
    names = sorted(set(map(str, families)))
    pick = {n: i for n, i in zip(rng.permutation(names), np.arange(len(names)) % folds)}
    return np.array([pick[str(f)] for f in families])


def dense_block(blocks, names, seed: int = SEED, dims: int = DIMS,
                min_column: int = MIN_COLUMN):
    """One group of measurement blocks as a dense, comparable matrix.

    Columns too sparse to mean anything are dropped, each column is z-scored, a gap is filled by
    drawing from the column itself (a gene with no measurement sits in the middle of the column
    rather than at an invented zero), and the result is reduced to `dims` components when it is
    wider than that. Returns (matrix, measured), where `measured` says which genes carried any
    value at all before the gaps were filled, or (None, None) when the group holds nothing.
    """
    rng = np.random.default_rng(seed)
    cols = [np.asarray(blocks[n], float) for n in names if blocks.get(n) is not None]
    if not cols:
        return None, None
    X = np.hstack(cols)
    measured = np.isfinite(X).any(axis=1)
    X = X[:, np.isfinite(X).sum(axis=0) >= min_column]
    if not X.shape[1]:
        return None, None
    for j in range(X.shape[1]):
        col = X[:, j]
        good = np.isfinite(col)
        if good.sum() < 2:
            col[:] = 0.0
            continue
        pool = col[good]
        mu, sd = pool.mean(), pool.std() or 1.0
        col[~good] = rng.choice(pool, size=int((~good).sum()), replace=True)
        X[:, j] = (col - mu) / sd
    if X.shape[1] > dims:
        Xc = X - X.mean(axis=0)
        _u, _s, vt = np.linalg.svd(Xc, full_matrices=False)
        X = Xc @ vt[:dims].T
    return X, measured


def neighbour_call(X, values, train, test, k: int = NEIGHBOURS):
    """The label the nearest labelled neighbours carry, and how much of their weight agreed.

    `train` and `test` are positions into X. A neighbour counts as one over its distance, so a
    close gene carries more than a distant one. The confidence is the share of the neighbour
    weight that went to the winning label, which is what the paper reports as confidence.
    """
    from scipy.spatial import cKDTree

    train = np.asarray(train)
    test = np.asarray(test)
    tree = cKDTree(X[train])
    d, nb = tree.query(X[test], k=min(k, len(train)))
    d, nb = np.atleast_2d(d), np.atleast_2d(nb)
    w = 1.0 / (d + 1e-9)
    call, conf = [], []
    for i in range(len(test)):
        tally: dict = {}
        for j, weight in zip(nb[i], w[i]):
            lab = values[train[j]]
            tally[lab] = tally.get(lab, 0.0) + float(weight)
        best = max(tally, key=tally.get)
        call.append(best)
        conf.append(tally[best] / max(1e-12, sum(tally.values())))
    return np.array(call, object), np.array(conf, float)


def fold_scores(X, values, folds, k: int = NEIGHBOURS):
    """Held-out accuracy, macro F1 and chance for one block of measurements and one label axis.

    Returns (rows, per_label): one row per fold that had enough genes to score, and the F1 of
    every label in every fold it appeared in.
    """
    values = np.asarray(values, object)
    folds = np.asarray(folds)
    idx = np.flatnonzero(is_known(values))
    rows, per = [], {}
    for f in sorted(set(folds[idx].tolist())):
        test, train = idx[folds[idx] == f], idx[folds[idx] != f]
        if len(test) < MIN_TEST or len(train) < MIN_TRAIN:
            continue
        pred, _conf = neighbour_call(X, values, train, test, k=k)
        truth = values[test]
        base = Counter(values[train]).most_common(1)[0][0]
        f1s = []
        for lab in sorted(set(truth)):
            tp = int(((pred == lab) & (truth == lab)).sum())
            prec = tp / max(1, int((pred == lab).sum()))
            rec = tp / max(1, int((truth == lab).sum()))
            val = 0.0 if not (prec and rec) else 2 * prec * rec / (prec + rec)
            f1s.append(val)
            per.setdefault(lab, []).append(val)
        rows.append(dict(fold=int(f), n=int(len(test)), labels=len(set(truth) | set(pred)),
                         accuracy=float((pred == truth).mean()),
                         macro_f1=float(np.mean(f1s)),
                         chance=float((truth == base).mean())))
    return rows, per


def held_out_calls(X, values, folds, k: int = NEIGHBOURS):
    """A prediction for every labelled gene, made by the folds it was held out of.

    Returns (position, truth, call, confidence) as four arrays of the same length, so a caller
    can score them any way it likes without the predictor deciding the measure for it.
    """
    values = np.asarray(values, object)
    folds = np.asarray(folds)
    idx = np.flatnonzero(is_known(values))
    pos, truth, call, conf = [], [], [], []
    for f in sorted(set(folds[idx].tolist())):
        test, train = idx[folds[idx] == f], idx[folds[idx] != f]
        if len(test) < MIN_TEST or len(train) < MIN_TRAIN:
            continue
        c, w = neighbour_call(X, values, train, test, k=k)
        pos.append(test)
        truth.append(values[test])
        call.append(c)
        conf.append(w)
    if not pos:
        return (np.array([], int), np.array([], object), np.array([], object),
                np.array([], float))
    return (np.concatenate(pos), np.concatenate(truth), np.concatenate(call),
            np.concatenate(conf))


def propose(X, values, want, k: int = NEIGHBOURS):
    """What label the measurements propose for genes that carry none.

    There is no fold here, because there is nothing to hold out: every labelled gene trains, and
    `want` is the positions of the genes to call. Returns (call, confidence).
    """
    values = np.asarray(values, object)
    train = np.flatnonzero(is_known(values))
    return neighbour_call(X, values, train, np.asarray(want), k=k)
