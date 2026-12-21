"""Figure 2 panel B, third readout: do genes that are known to be related sit close together?

The label readout asks about one gene at a time, and the held-out readout asks about one
measurement at a time. Neither can see a fact that is a RELATION, which is most of what the
experimental literature on this parasite actually reports: complexes, crosslinks, proximity
labelling. This readout scores the embedding by whether a measured pair of genes is closer than an
unmeasured one, on the same five gene-family folds as the other two readouts, and with the same
two anchors: a shuffled arm that marks the bottom and a spiked arm that marks the top.

    python scripts/infer_bench/f2_pairs_readout.py --out DIR [--settings ...] [--spike 1.0]

Writes <tag>.csv: one row per setting and fold, with every candidate metric on the same scores.
"""
import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

FOLDS = 5
MIN_PAIRS = 50          # a fold needs this many known pairs to be scored


def gene_folds(fam, folds=FOLDS):
    """Fold index per gene, whole gene families kept together."""
    from sklearn.model_selection import GroupKFold
    f = np.empty(len(fam), int)
    for k, (_t, v) in enumerate(GroupKFold(n_splits=folds).split(np.zeros(len(fam)), groups=fam)):
        f[v] = k
    return f


def adjacency(packed, n):
    """The known pairs as a sparse symmetric matrix over all genes."""
    import scipy.sparse as sp
    if not packed:
        return sp.csr_matrix((n, n))
    a = np.array([p >> 20 for p in packed])
    b = np.array([p & ((1 << 20) - 1) for p in packed])
    v = np.ones(len(a))
    A = sp.coo_matrix((v, (a, b)), shape=(n, n))
    return (A + A.T).tocsr()


def spiked_pairs(A, frac, k=50, seed=0):
    """The relation itself as extra embedding axes: the ceiling arm of this readout.

    The leading singular vectors of the known-pair matrix place two genes that are related near
    each other by construction, so the score this produces is what the metric can reach when the
    answer is handed over rather than inferred."""
    from sklearn.utils.extmath import randomized_svd
    rng = np.random.default_rng(seed)
    U, S, _ = randomized_svd(A.asfptype(), n_components=k, random_state=seed)
    Z = U * S
    sd = np.where(Z.std(0) > 0, Z.std(0), 1.0)
    Z = (Z - Z.mean(0)) / sd
    f = float(np.clip(frac, 0.0, 1.0))
    return np.sqrt(f) * Z + np.sqrt(1.0 - f) * rng.standard_normal(Z.shape)


def score_fold(E, idx, known):
    """Every within-fold pair scored by cosine closeness, and the metrics that rank them.

    `known` is the set of packed pairs that were measured; every other within-fold pair is taken
    as unmeasured. Incompleteness makes the absolute numbers pessimistic in the same way for every
    arm, so the comparison between arms stays fair."""
    from sklearn.metrics import average_precision_score, roc_auc_score
    X = np.asarray(E, np.float64)[idx]
    X = X - X.mean(0)
    nrm = np.linalg.norm(X, axis=1, keepdims=True)
    X = X / np.where(nrm > 0, nrm, 1.0)
    C = X @ X.T
    iu = np.triu_indices(len(idx), 1)
    s = C[iu]
    a, b = idx[iu[0]], idx[iu[1]]
    lo = np.minimum(a, b).astype(np.int64)
    hi = np.maximum(a, b).astype(np.int64)
    y = np.fromiter(((int(x) << 20 | int(z)) in known for x, z in zip(lo, hi)), bool, len(lo))
    if y.sum() < MIN_PAIRS:
        return None
    chance = float(y.mean())
    ap = average_precision_score(y, s)
    k = int(y.sum())
    top = np.argsort(-s)[:k]
    return dict(auprc=ap, chance=chance,
                normalised_auprc=100.0 * (ap - chance) / (1.0 - chance),
                auroc=float(roc_auc_score(y, s)),
                precision_at_k=float(y[top].mean()),
                lift_at_k=float(y[top].mean() / chance),
                pairs=len(y), known=k)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", default="baseline")
    ap.add_argument("--settings", nargs="*", default=[""])
    ap.add_argument("--tag", default="pairs")
    ap.add_argument("--spike", type=float, default=None,
                    help="POSITIVE CONTROL: put the known-pair structure back into the embedding.")
    a = ap.parse_args()

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import f2_pairs as P
    from parascape import label_benchmark as LB
    P.BATTERY_DIR = a.out

    D = pickle.load(open(os.path.join(a.out, "settings", a.inputs, "inputs.pkl"), "rb"))
    gfold = gene_folds(np.asarray(D["fam"]))
    rows = []
    for cfg in a.settings:
        name = cfg or LB.CURRENT
        E, _n = P.embedding(D, cfg or LB.CURRENT)
        E = np.nan_to_num(np.asarray(E, np.float64))
        covered = np.ones(len(E), bool)
        known = P.known_pairs_packed(D, covered)
        if a.spike is not None:
            E = np.hstack([E, spiked_pairs(adjacency(known, len(E)), a.spike)])
        print("%d known pairs, %d genes" % (len(known), len(E)), flush=True)
        for k in range(FOLDS):
            idx = np.where(gfold == k)[0]
            got = score_fold(E, idx, known)
            if got is None:
                print("fold %d: too few known pairs" % k, flush=True)
                continue
            rows.append(dict(setting=name, fold=k, **got))
            print("fold %d  normalised AUPRC %.2f  AUROC %.3f  precision@k %.3f"
                  % (k, got["normalised_auprc"], got["auroc"], got["precision_at_k"]), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(a.out, "%s.csv" % a.tag), index=False)
    print(df.groupby("setting")[["normalised_auprc", "auroc", "precision_at_k"]].mean().round(3))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
