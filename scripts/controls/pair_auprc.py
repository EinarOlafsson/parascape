"""The readout Figure 2 panels C to I are scored by: AUPRC over the two defined control sets.

Every earlier readout cut the embedding into clusters and asked how often a pair landed in one of
them. That answer is a single point, so it cannot be compared between settings without also fixing
how fine the cut is, and a finer cut flatters the score. This readout ranks pairs instead:

    positives   pairs MEASURED to be related in Toxoplasma (crosslinks, STRING measured,
                same hyperLOPIT niche) -- the positive control
    negatives   pairs that DISAGREE on at least three of the four label axes (stage enrichment,
                cell-cycle phase, fitness, compartment) -- the negative control

A fixed number of negatives per positive is drawn, so the no-information level of the metric is the
same number in every panel and the panels can be read against each other. Each pair is given a
score, the scores are ranked, and the area under the precision-recall curve is the panel value.
Five folds grouped by gene family, both genes of a pair in the same fold.

Two scoring functions, because the panels ask two different questions:

    cosine      closeness in the representation; this is what the representation panels compare
    co-cluster  how often the two genes land in the same community over the consensus seeds,
                ties broken by cosine; this is what the clustering panels compare
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

CONTROLS = "/media/carruthers/mnt2/parascape/controls"
#: negatives drawn per positive, so the no-information level is 1/(1+RATIO) everywhere
RATIO = 10
NEG_LEVEL = 3           # disagreement on at least this many of the four axes
FOLDS = 5
MIN_POS = 50            # a fold with fewer positives than this is not scored
SEED = 0


def packed(a, b):
    """Two gene indices as one integer, smaller first, so a pair has one name."""
    lo = np.minimum(a, b).astype(np.int64)
    hi = np.maximum(a, b).astype(np.int64)
    return (lo << 20) | hi


def unpack(p):
    """The two gene indices of a packed pair."""
    p = np.asarray(p, np.int64)
    return (p >> 20).astype(np.int64), (p & ((1 << 20) - 1)).astype(np.int64)


def negative_pairs(ids, level=NEG_LEVEL):
    """Packed negative-control pairs: disagreeing on at least `level` of the four axes."""
    neg = pd.read_parquet(os.path.join(CONTROLS, "negative_pairs.parquet"))
    pos = {g: i for i, g in enumerate(np.asarray(ids, str))}
    a = neg["gene_a"].map(pos)
    b = neg["gene_b"].map(pos)
    ok = a.notna() & b.notna() & (neg["axes_disagreeing"] >= level).to_numpy()
    return np.unique(packed(a[ok].to_numpy(int), b[ok].to_numpy(int)))


def labelled_set(pos_packed, neg_packed, gfold, ratio=RATIO, seed=SEED):
    """The scored pair set: both genes in one fold, `ratio` negatives drawn per positive.

    Drawing the negatives down to a fixed ratio is what fixes the no-information level of the
    metric. Without it a panel that happens to cover more of the negative set would score lower for
    that reason alone."""
    rng = np.random.default_rng(seed)
    out = []
    for k in range(FOLDS):
        keep = np.where(gfold == k)[0]
        inside = np.zeros(gfold.shape, bool)
        inside[keep] = True

        def within(p):
            a, b = unpack(p)
            return p[inside[a] & inside[b]]

        P, N = within(pos_packed), within(neg_packed)
        if len(P) < MIN_POS or len(N) == 0:
            continue
        want = min(len(N), ratio * len(P))
        N = rng.choice(N, want, replace=False) if want < len(N) else N
        p = np.concatenate([P, N])
        y = np.concatenate([np.ones(len(P), bool), np.zeros(len(N), bool)])
        out.append((k, p, y))
    return out


def cosine_scores(E, p):
    """Cosine closeness of each packed pair, after centring the embedding."""
    X = np.asarray(E, np.float64)
    X = X - np.nanmean(X, 0)
    X = np.nan_to_num(X)
    nrm = np.linalg.norm(X, axis=1, keepdims=True)
    X = X / np.where(nrm > 0, nrm, 1.0)
    a, b = unpack(p)
    return np.einsum("ij,ij->i", X[a], X[b])


def cocluster_scores(parts, p, tie=None):
    """How often the two genes of each pair share a community, over the given partitions.

    `tie` is an optional continuous score (the cosine) added at a thousandth of a step, so that the
    many pairs sharing a co-clustering count are still ranked and the curve is not a staircase."""
    a, b = unpack(p)
    s = np.zeros(len(p))
    for part in parts:
        part = np.asarray(part)
        s += (part[a] == part[b]).astype(float)
    s /= max(1, len(parts))
    if tie is not None:
        s = s + 0.001 * np.asarray(tie)
    return s


def auprc(y, s):
    """Area under the precision-recall curve, and the same on a zero-to-one scale.

    The no-information level is the share of positives, so an arm that knows nothing scores it and
    the normalised value is zero. Reporting both means the raw number stays readable while the
    arms are compared on the scale that starts where knowing nothing lands."""
    from sklearn.metrics import average_precision_score, roc_auc_score
    y = np.asarray(y, bool)
    s = np.asarray(s, float)
    ok = np.isfinite(s)
    y, s = y[ok], s[ok]
    if y.sum() < 2 or (~y).sum() < 2:
        return None
    base = float(y.mean())
    ap = float(average_precision_score(y, s))
    k = int(y.sum())
    top = np.argsort(-s)[:k]
    return dict(auprc=ap, no_information=base,
                normalised_auprc=100.0 * (ap - base) / (1.0 - base),
                auroc=float(roc_auc_score(y, s)),
                precision_at_k=float(y[top].mean()),
                positives=k, negatives=int((~y).sum()))


def score_arm(scored, scorer):
    """One row per fold: `scorer(packed_pairs) -> score` applied to the labelled set."""
    rows = []
    for k, p, y in scored:
        got = auprc(y, scorer(p))
        if got is not None:
            rows.append(dict(fold=k, **got))
    return rows


def pr_curve(y, s, grid=np.linspace(0.0, 1.0, 101)):
    """Precision on a fixed recall grid, so curves from different folds can be averaged."""
    from sklearn.metrics import precision_recall_curve
    pr, rc, _ = precision_recall_curve(np.asarray(y, bool), np.asarray(s, float))
    order = np.argsort(rc)
    return np.interp(grid, rc[order], pr[order])


def load_corpus(battery, inputs="baseline"):
    """The battery inputs, the fold of every gene, and the two control sets."""
    import pickle
    import sys
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(os.path.dirname(here), "infer_bench"))
    import f2_pairs as P
    import f2_pairs_readout as PR
    P.BATTERY_DIR = battery
    D = pickle.load(open(os.path.join(battery, "settings", inputs, "inputs.pkl"), "rb"))
    gfold = PR.gene_folds(np.asarray(D["fam"]))
    pos = np.array(sorted(P.known_pairs_packed(D, np.ones(len(D["ids"]), bool))), np.int64)
    neg = negative_pairs(D["ids"])
    return D, gfold, pos, neg, P


def spike_axes(pos_packed, n, frac, k=50, seed=SEED):
    """The measured relation itself as extra embedding axes, scaled by `frac` and nothing else.

    `f2_pairs_readout.spiked_pairs` keeps the variance of the block constant by mixing the relation
    with noise, so a weak spike is fifty axes of almost pure noise appended to the embedding. That
    DILUTES the cosine, and the titration dips below the unspiked corpus before it rises (seen
    2026-12-21). Here the block is the relation multiplied by the dose, so a dose of zero is a block
    of zeros, which changes no cosine at all, and the dose is the only thing that varies."""
    import scipy.sparse as sp
    from sklearn.utils.extmath import randomized_svd
    a, b = unpack(np.asarray(pos_packed))
    A = sp.coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    A = (A + A.T).tocsr().asfptype()
    U, S, _ = randomized_svd(A, n_components=k, random_state=seed)
    Z = U * S
    sd = np.where(Z.std(0) > 0, Z.std(0), 1.0)
    return float(frac) * (Z - Z.mean(0)) / sd
