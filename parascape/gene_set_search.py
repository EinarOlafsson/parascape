"""Find the map and the clustering in which a set of genes sits most tightly together.

Einar, 2026-12-04: "the user ... should be able to put in a set of genes and hit search and find the map
where these genes were most tightly clustered together. This should work in the app and on the web page."
The browser form is `parascape/web/gene_set_search.js`; tests/test_gene_set_search.py holds them equal.

**Maps.** Spread = median distance between the set's genes, divided by the median distance between
5,000 reference gene pairs on the same map (`reference_pairs`, the same pairs on every map and in both
implementations). 1 means no closer than random genes; 0.2 means five times closer. Genes a map does not
place are left out; a map placing fewer than 3 of the set is not scored.

**Clusterings.** Together = share of the set's gene pairs that fall in one cluster; chance = the same
share expected from the cluster sizes alone (sum of n_k (n_k - 1) over N (N - 1), clustered genes only).
Fold = together / chance. Ranked by fold, ties by together. Unclustered genes (-1) count as apart, so a
clustering cannot win by leaving most of the set out; `placed` reports how many were clustered.
"""
from __future__ import annotations

import numpy as np

N_REF = 5000


def reference_pairs(n: int, k: int = N_REF) -> np.ndarray:
    """Fixed, implementation-independent gene pairs (index a, index b), a != b."""
    a = (np.arange(k, dtype=np.int64) * 104729) % n
    b = (np.arange(k, dtype=np.int64) * 1299709 + 7) % n
    keep = a != b
    return np.stack([a[keep], b[keep]], axis=1)


def _median(v: np.ndarray) -> float:
    return float(np.median(v)) if v.size else float("nan")


def map_spread(x: np.ndarray, y: np.ndarray, idx) -> dict:
    """x, y: coordinates per gene (NaN = not placed); idx: gene indices of the set."""
    idx = np.asarray([i for i in idx if np.isfinite(x[i]) and np.isfinite(y[i])], int)
    if idx.size < 3:
        return {"placed": int(idx.size), "spread": None}
    P = np.stack([x[idx], y[idx]], 1)
    iu = np.triu_indices(len(idx), 1)
    d = np.sqrt(((P[iu[0]] - P[iu[1]]) ** 2).sum(1))
    R = reference_pairs(len(x))
    ok = np.isfinite(x[R[:, 0]]) & np.isfinite(x[R[:, 1]])
    R = R[ok]
    dr = np.sqrt((x[R[:, 0]] - x[R[:, 1]]) ** 2 + (y[R[:, 0]] - y[R[:, 1]]) ** 2)
    return {"placed": int(idx.size), "spread": _median(d) / _median(dr)}


def clustering_together(cl: np.ndarray, idx) -> dict:
    """cl: cluster per gene (-1 = unclustered); idx: gene indices of the set -> placed, together, chance, fold."""
    cl = np.asarray(cl)
    idx = np.asarray(list(idx), int)
    n = idx.size
    if n < 2:
        return {"placed": int((cl[idx] >= 0).sum()) if n else 0, "together": None, "chance": None, "fold": None}
    c = cl[idx]
    pairs = n * (n - 1) / 2
    same = 0
    for v, k in zip(*np.unique(c[c >= 0], return_counts=True)):
        same += k * (k - 1) / 2
    sizes = np.unique(cl[cl >= 0], return_counts=True)[1].astype(float)
    N = sizes.sum()
    chance = float((sizes * (sizes - 1)).sum() / (N * (N - 1))) if N > 1 else float("nan")
    together = same / pairs
    return {"placed": int((c >= 0).sum()), "together": float(together), "chance": chance,
            "fold": float(together / chance) if chance > 0 else None}


def rank_maps(maps: dict, idx) -> list:
    """maps: {id: (x, y)} -> [(id, result)] tightest first."""
    out = [(k, map_spread(x, y, idx)) for k, (x, y) in maps.items()]
    out = [o for o in out if o[1]["spread"] is not None]
    return sorted(out, key=lambda o: (o[1]["spread"], o[0]))


def rank_clusterings(parts: dict, idx) -> list:
    """parts: {id: cluster per gene} -> [(id, result)] highest fold first."""
    out = [(k, clustering_together(cl, idx)) for k, cl in parts.items()]
    out = [o for o in out if o[1]["fold"] is not None]
    return sorted(out, key=lambda o: (-o[1]["fold"], -o[1]["together"], o[0]))
