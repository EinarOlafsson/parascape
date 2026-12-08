"""How reproducible a clustering is: the same data clustered several times with disjoint random seeds.

Three readings of a set of partitions of the same genes (cluster ids >= 0; -1 = unclustered, ignored):

* `pairwise_ari` - adjusted Rand index between every pair of runs;
* `partner_jaccard` - per gene, the Jaccard overlap of its cluster partners (the other genes in its cluster)
  in run a and run b; a gene is *stable* when that overlap is at least 0.8;
* `best_match_jaccard` - per cluster of run a, the Jaccard overlap with its best-matching cluster of run b;
  a cluster is *reproducible* when it is matched at >= 0.75 in every other run (`reproducible_clusters`).

All three are computed from the contingency table of two partitions, so no gene x gene matrix is built.
Used for the stability supplement of item 101 (2026-12-08): stability of the paper clustering against the
number of seeds in the consensus.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
from sklearn.metrics import adjusted_rand_score

STABLE_PARTNERS = 0.8
REPRODUCIBLE = 0.75


def _both(a, b):
    a, b = np.asarray(a), np.asarray(b)
    m = (a >= 0) & (b >= 0)
    return a[m], b[m]


def _table(a, b):
    _, ia = np.unique(a, return_inverse=True)
    _, ib = np.unique(b, return_inverse=True)
    T = np.zeros((ia.max() + 1, ib.max() + 1), dtype=np.int64)
    np.add.at(T, (ia, ib), 1)
    return T, ia, ib


def pairwise_ari(partitions) -> list[float]:
    """ARI for every pair of partitions, in `itertools.combinations` order."""
    return [float(adjusted_rand_score(*_both(p, q))) for p, q in combinations(partitions, 2)]


def partner_jaccard(a, b) -> np.ndarray:
    """Per gene clustered in both: Jaccard of its cluster partners in a and in b (1.0 for two singletons)."""
    a, b = _both(a, b)
    T, ia, ib = _table(a, b)
    n_ab = T[ia, ib] - 1
    n_a = T.sum(axis=1)[ia] - 1
    n_b = T.sum(axis=0)[ib] - 1
    union = n_a + n_b - n_ab
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(union > 0, n_ab / np.where(union > 0, union, 1), 1.0)


def best_match_jaccard(a, b) -> np.ndarray:
    """Per cluster of a (sorted ids): the largest Jaccard overlap with any cluster of b."""
    a, b = _both(a, b)
    T, _, _ = _table(a, b)
    sa, sb = T.sum(axis=1)[:, None], T.sum(axis=0)[None, :]
    return (T / (sa + sb - T)).max(axis=1)


def reproducible_clusters(partitions, threshold: float = REPRODUCIBLE) -> list[int]:
    """Per run: how many of its clusters are matched at >= threshold in every other run."""
    out = []
    for i, p in enumerate(partitions):
        ok = None
        for j, q in enumerate(partitions):
            if i == j:
                continue
            m = best_match_jaccard(p, q) >= threshold
            ok = m if ok is None else ok & m
        out.append(int(ok.sum()) if ok is not None else 0)
    return out


def summary(partitions, stable: float = STABLE_PARTNERS, threshold: float = REPRODUCIBLE) -> dict:
    """The three readings for a set of partitions of the same genes."""
    ari = pairwise_ari(partitions)
    share = [float((partner_jaccard(p, q) >= stable).mean()) for p, q in combinations(partitions, 2)]
    rep = reproducible_clusters(partitions, threshold)
    n_clusters = [int(len(np.unique(np.asarray(p)[np.asarray(p) >= 0]))) for p in partitions]
    return {"runs": len(partitions), "ari": ari, "ari_mean": float(np.mean(ari)), "ari_min": float(np.min(ari)),
            "ari_max": float(np.max(ari)), "stable_share": share, "stable_share_mean": float(np.mean(share)),
            "reproducible": rep, "clusters": n_clusters}
