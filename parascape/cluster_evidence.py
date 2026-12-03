"""How well a gene clustering recovers known biology, and where it adds to it (paper figures 2 and 3).

Every function takes plain arrays (a partition, an embedding, index pairs, per-gene labels), so the same
numbers can be computed for any clustering the package makes (`cluster_all.cluster_all`) and for any labels
(`cluster_all.known_labels`, `methods.label_transfer`).

  pair_ranks            rank of each known partner among a gene's nearest neighbours in the profile
  rank_curve            cumulative share of pairs found within each rank (known pairs vs random pairs)
  pair_enrichment       known pairs inside each cluster over the number expected for random genes
  set_best_share        per known set, the share of its members in its best cluster, vs shuffled clusters
  heldout_partner_recall  share of held-out genes in the same cluster as a known partner, vs shuffled
  cluster_majority      each cluster's most enriched value of a label (among its labelled members)
  agreeing_calls        genes whose label-transfer call equals their cluster's value, above a confidence
  partner_support       known partners (crosslinks, IP-MS) of each gene among a set of genes
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def _unit(E: np.ndarray) -> np.ndarray:
    E = np.asarray(E, float)
    n = np.linalg.norm(E, axis=1, keepdims=True)
    return E / np.where(n > 0, n, 1)


def pair_ranks(E: np.ndarray, pairs: np.ndarray, chunk: int = 512) -> np.ndarray:
    """For each pair (a, b) of row indices into E, the rank of b among a's neighbours by cosine similarity
    (1 = nearest), and the same from b's side; the smaller of the two is returned (the pair is found from
    either gene)."""
    U = _unit(E)
    pairs = np.asarray(pairs, int)
    out = np.full(len(pairs), np.inf)
    for side in (0, 1):
        src, dst = pairs[:, side], pairs[:, 1 - side]
        order = np.argsort(src, kind="stable")
        for s in range(0, len(order), chunk):
            idx = order[s:s + chunk]
            S = U[src[idx]] @ U.T
            S[np.arange(len(idx)), src[idx]] = -np.inf              # a gene is not its own neighbour
            target = S[np.arange(len(idx)), dst[idx]][:, None]
            r = (S > target).sum(axis=1) + 1
            out[idx] = np.minimum(out[idx], r)
    return out


def random_pairs(n: int, size: int, seed: int = 0) -> np.ndarray:
    """`size` random distinct gene pairs among n genes."""
    rng = np.random.default_rng(seed)
    a = rng.integers(0, n, size)
    b = rng.integers(0, n - 1, size)
    b = b + (b >= a)
    return np.c_[a, b]


def rank_curve(ranks: np.ndarray, grid) -> np.ndarray:
    """Cumulative share of pairs whose rank is at most each value of `grid`."""
    r = np.sort(np.asarray(ranks, float))
    return np.searchsorted(r, np.asarray(grid, float), side="right") / max(len(r), 1)


def rank_curve_auc(grid, share) -> float:
    """Area under a cumulative rank curve, as a FRACTION OF THE MAXIMUM (Einar, 2026-12-03).

    `rank_curve` gives the share of pairs found within each neighbour rank, and the rank axis is
    read on a log scale, so the area is taken over log10(rank) and divided by the width of that
    axis. The result is what a perfect profile would score: 1.0 means every pair is already the
    first neighbour, and a curve that only reaches 1.0 at the last rank scores near 0. It is the
    same comparison the curve makes, as one number per evidence type.
    """
    g = np.asarray(grid, float)
    y = np.asarray(share, float)
    ok = np.isfinite(g) & np.isfinite(y) & (g > 0)
    g, y = np.log10(g[ok]), y[ok]
    if len(g) < 2 or g[-1] <= g[0]:
        return float("nan")
    return float(np.trapezoid(y, g) / (g[-1] - g[0]))


def pair_enrichment(partition: np.ndarray, pairs: np.ndarray) -> pd.DataFrame:
    """Per cluster: genes, known pairs with both genes inside, the number expected for random genes of the
    same cluster size, and their ratio. Genes with partition < 0 are not clustered."""
    part = np.asarray(partition)
    on = part >= 0
    N = int(on.sum())
    P = np.asarray(pairs, int)
    P = P[on[P[:, 0]] & on[P[:, 1]]]
    same = part[P[:, 0]] == part[P[:, 1]]
    rows = []
    for k, n in pd.Series(part[on]).value_counts().sort_index().items():
        obs = int((same & (part[P[:, 0]] == k)).sum())
        exp = len(P) * n * (n - 1) / (N * (N - 1)) if N > 1 else np.nan
        rows.append({"cluster": int(k), "genes": int(n), "pairs_inside": obs, "pairs_expected": float(exp),
                     "enrichment": obs / exp if exp else np.nan})
    return pd.DataFrame(rows).set_index("cluster")


def _shuffle(part, rng):
    out = part.copy()
    on = part >= 0
    out[on] = rng.permutation(part[on])
    return out


def set_best_share(partition: np.ndarray, sets: dict, shuffles: int = 50, seed: int = 0,
                   min_size: int = 5) -> pd.DataFrame:
    """Per known set {name: gene indices}: its clustered members, the share in the cluster holding most of
    them (observed), and the same share after shuffling cluster assignments (mean and 95 % range)."""
    part = np.asarray(partition)
    rng = np.random.default_rng(seed)
    nulls = [_shuffle(part, rng) for _ in range(shuffles)]

    def best(p, idx):
        c = p[idx]
        c = c[c >= 0]
        return np.bincount(c).max() / len(c) if len(c) else np.nan
    rows = []
    for name, idx in sets.items():
        idx = np.asarray(idx, int)
        m = idx[part[idx] >= 0]
        if len(m) < min_size:
            continue
        nv = np.array([best(p, m) for p in nulls])
        rows.append({"set": name, "members": int(len(m)), "observed": float(best(part, m)),
                     "random_mean": float(np.nanmean(nv)), "random_lo": float(np.nanpercentile(nv, 2.5)),
                     "random_hi": float(np.nanpercentile(nv, 97.5))})
    return pd.DataFrame(rows)


def heldout_partner_recall(partition: np.ndarray, pairs: np.ndarray, heldout: np.ndarray, shuffles: int = 50,
                           seed: int = 0) -> dict:
    """Share of held-out genes with at least one known partner that share a cluster with one of them;
    against shuffled cluster assignments. Returns observed, random mean / 2.5 / 97.5 % and the gene count."""
    part = np.asarray(partition)
    held = np.asarray(heldout, bool)
    P = np.asarray(pairs, int)
    P = np.vstack([P, P[:, ::-1]])
    P = P[held[P[:, 0]] & (part[P[:, 0]] >= 0) & (part[P[:, 1]] >= 0)]
    genes = np.unique(P[:, 0])

    def rec(p):
        hit = p[P[:, 0]] == p[P[:, 1]]
        return float(pd.Series(hit).groupby(P[:, 0]).any().mean()) if len(P) else np.nan
    rng = np.random.default_rng(seed)
    nv = np.array([rec(_shuffle(part, rng)) for _ in range(shuffles)])
    return {"genes": int(len(genes)), "observed": rec(part), "random_mean": float(nv.mean()),
            "random_lo": float(np.percentile(nv, 2.5)), "random_hi": float(np.percentile(nv, 97.5))}


def cluster_majority(partition: np.ndarray, labels, min_labelled: int = 3) -> pd.DataFrame:
    """Per cluster, the label value most enriched among its labelled members (fold over the value's share
    among all labelled genes; ties by count) with the counts behind it."""
    part = np.asarray(partition)
    y = np.asarray(pd.Series(labels, dtype=object).where(pd.notna(pd.Series(labels, dtype=object)), None), object)
    ok = np.array([v is not None for v in y]) & (part >= 0)
    share = pd.Series(y[ok]).value_counts(normalize=True)
    rows = []
    for k in np.unique(part[part >= 0]):
        m = ok & (part == k)
        if m.sum() < min_labelled:
            continue
        vc = pd.Series(y[m]).value_counts()
        fold = (vc / m.sum()) / share.reindex(vc.index)
        best = sorted(vc.index, key=lambda v: (-fold[v] * (vc[v] >= 2), -vc[v]))[0]
        rows.append({"cluster": int(k), "value": best, "carriers": int(vc[best]), "labelled": int(m.sum()),
                     "fold": float(fold[best])})
    return pd.DataFrame(rows).set_index("cluster") if rows else pd.DataFrame(
        columns=["value", "carriers", "labelled", "fold"])


def agreeing_calls(partition: np.ndarray, predicted, confidence, known, cluster_value: dict,
                   min_confidence: float = 0.5, same=None) -> np.ndarray:
    """Genes without a known label whose label-transfer call agrees with their cluster's value
    (`cluster_value` {cluster: value}; `same(a, b)` decides agreement, default equality) and whose calibrated
    confidence is at least `min_confidence`. Returns a boolean mask."""
    part = np.asarray(partition)
    pred = np.asarray(predicted, object)
    conf = np.asarray(confidence, float)
    unknown = ~np.array([pd.notna(v) for v in np.asarray(known, object)])
    same = same or (lambda a, b: a == b)
    agree = np.array([p >= 0 and p in cluster_value and same(pr, cluster_value[p]) for p, pr in zip(part, pred)])
    return unknown & agree & (conf >= min_confidence)


def partner_support(genes, members: dict, pair_sets: dict) -> pd.DataFrame:
    """For each gene index in `genes` with a predicted set (`members` {gene: indices of the set's known
    members}), the known partners it has among those members in each pair set {name: index pairs}."""
    lookup = {}
    for name, P in pair_sets.items():
        d: dict = {}
        for a, b in np.asarray(P, int):
            d.setdefault(int(a), set()).add(int(b))
            d.setdefault(int(b), set()).add(int(a))
        lookup[name] = d
    rows = []
    for g in genes:
        mem = set(int(i) for i in members.get(int(g), ()))
        row = {"gene": int(g)}
        for name, d in lookup.items():
            row[name] = len(d.get(int(g), set()) & mem)
        rows.append(row)
    return pd.DataFrame(rows)


#: words that say nothing about what a protein is
_PRODUCT_STOP = {"protein", "proteins", "domain", "domains", "containing", "family", "superfamily", "type", "motif",
                 "putative", "conserved", "and", "of", "the", "with", "like", "subunit", "repeat", "a", "b", "c",
                 "hypothetical", "uncharacterized", "uncharacterised", "unspecified", "product", "fold"}


def cluster_theme_name(products, uncharacterised, drivers=(), min_share: float = 0.15, min_genes: int = 5,
                       unchar_share: float = 0.5, min_member_share: float = 0.05) -> str:
    """A name for a cluster with no enriched known label, from its members only.

    1. The product word shared by the most annotated members (counted once per gene, generic words ignored),
       when it covers at least `min_share` of the annotated members and `min_genes` genes: "<word> proteins",
       or the plural for an enzyme ("hydrolases"); the word must also cover `min_member_share` of all members,
       so that a few annotated genes in a mostly uncharacterised cluster do not name it.
    2. Otherwise, when at least `unchar_share` of the members are uncharacterised: "uncharacterised
       (<first two drivers>)".
    3. Otherwise "<first driver> group". `drivers` are the data types that separate the cluster, best first."""
    import re
    prods = [str(p) for p, u in zip(products, uncharacterised) if not u and isinstance(p, str) and p.strip()]
    counts: dict = {}
    form: dict = {}
    for p in prods:
        words = {w for w in re.split(r"[^A-Za-z0-9]+", p) if len(w) > 2 and w.lower() not in _PRODUCT_STOP}
        for w in words:
            counts[w.lower()] = counts.get(w.lower(), 0) + 1
            form.setdefault(w.lower(), w)
    if counts:
        w, n = max(counts.items(), key=lambda kv: (kv[1], kv[0]))
        if n >= min_genes and n >= min_share * len(prods) and n >= min_member_share * len(np.asarray(uncharacterised)):
            word = form[w]
            return f"{word}s" if word.lower().endswith("ase") else f"{word} proteins"
    drivers = [str(d) for d in drivers]
    if np.mean(np.asarray(uncharacterised, bool)) >= unchar_share:
        return f"uncharacterised ({', '.join(drivers[:2])})" if drivers else "uncharacterised"
    return f"{drivers[0]} group" if drivers else "unnamed group"
