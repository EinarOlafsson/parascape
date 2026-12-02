"""Genes that distinguish two conditions consistently across studies (paper figure 5; Einar, 2026-12-02).

Which genes and modules are consistently higher or lower in one strain type, life stage or organism than in
another, across the RNA-seq studies of the snapshot?

Units
    Each study contributes one unit per condition it has: the mean of its condition columns (log2 TPM + 1),
    each column first centred on its median over the gene universe (so library composition and the organism's
    overall level do not count). A study with both conditions (a within-study contrast) contributes a unit to
    each side.

Two lines of evidence, both reported per gene
    * between studies: difference of the unit means (condition B - A, log2), Welch t, and a permutation of the
      condition labels between units (counts kept; null t pooled over genes, so p can go below 1/permutations),
      Benjamini-Hochberg q; plus the share of B units on the side of the A median that the effect says
      (cross-study consistency);
    * within studies, where at least `MIN_PAIRED` studies hold both conditions: per-study log2 difference with
      its sampling variance, DerSimonian-Laird random-effects pooled effect, z, p, q and the share of studies
      with the pooled sign.

A gene distinguishes the conditions when the between-study q < `Q` and |effect| >= `MIN_LFC`, and the
within-study effect (when measured) does not point the other way at q < `Q`. Confidence of a call: the
between-study -log10 q and the cross-study consistency.

Controls: bradyzoite markers must come out higher in bradyzoites; housekeeping complexes (ribosome,
proteasome, CCT) must not differ. Enrichment of the called sets uses the known labels of the package
(`cluster_all.known_labels`, hypergeometric, `cluster_search.cluster_enrichment`). The gene network joins
called genes by ParaScape's integrated similarity (mutual neighbours in the whitened all-data profile of the
clustering) and by measured interactions (crosslinks, IP-MS, pull-downs; graph.npz layers).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

Q = 0.05
MIN_LFC = 1.0
MIN_PAIRED = 3
MIN_STUDIES = 3
PERMUTATIONS = 1000
#: requested bradyzoite markers first (BAG1, LDH2, ENO1, SRS44 = CST1, MAG1), then further literature markers
BRADYZOITE_CONTROLS = {
    "TGME49_259020": "BAG1", "TGME49_291040": "LDH2", "TGME49_268860": "ENO1", "TGME49_264660": "SRS44",
    "TGME49_270240": "MAG1", "TGME49_320190": "SRS9", "TGME49_320180": "BSR4", "TGME49_207160": "SAG2C",
    "TGME49_207150": "SAG2D", "TGME49_208730": "MCP4", "TGME49_253330": "BPK1", "TGME49_312330": "CST10",
}
#: tachyzoite counterparts (expected higher in tachyzoites)
TACHYZOITE_CONTROLS = {"TGME49_232350": "LDH1", "TGME49_268850": "ENO2", "TGME49_233460": "SAG1"}
INTERACTION_LAYERS = ("xlms", "ip_ms", "pulldown_reprocessed")


# ============================================================================================ units
def units(C: pd.DataFrame, cond: pd.DataFrame, mask_a, mask_b, genes) -> tuple:
    """(genes x units matrix, unit table with study / group / columns). Columns are median-centred over `genes`
    before averaging."""
    genes = pd.Index(genes).astype(str)
    X = C.reindex(genes)
    X = X - X.median(axis=0)
    cols, rows = [], []
    for grp, mask in (("A", np.asarray(mask_a, bool)), ("B", np.asarray(mask_b, bool))):
        sub = cond[mask]
        for s, g in sub.groupby("study"):
            c = [x for x in g.index if x in X.columns]
            if not c:
                continue
            cols.append(X[c].mean(axis=1).rename(f"{grp}:{s}"))
            rows.append({"unit": f"{grp}:{s}", "study": str(s), "group": grp, "columns": len(c)})
    return pd.concat(cols, axis=1), pd.DataFrame(rows).set_index("unit")


def welch_t(M: np.ndarray, is_b: np.ndarray) -> tuple:
    """Per row: (B mean - A mean, Welch t) over the columns flagged by `is_b`."""
    A, B = M[:, ~is_b], M[:, is_b]
    ma, mb = np.nanmean(A, axis=1), np.nanmean(B, axis=1)
    va = np.nanvar(A, axis=1, ddof=1) if A.shape[1] > 1 else np.zeros(len(M))
    vb = np.nanvar(B, axis=1, ddof=1) if B.shape[1] > 1 else np.zeros(len(M))
    se = np.sqrt(va / A.shape[1] + vb / B.shape[1])
    # a small floor so that genes flat in every study do not produce huge t from tiny variances
    floor = np.nanpercentile(se[se > 0], 10) if np.any(se > 0) else 1.0
    return mb - ma, (mb - ma) / np.maximum(se, floor)


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg q values (NaN kept)."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        v = p[ok]
        o = np.argsort(v)
        r = v[o] * len(v) / np.arange(1, len(v) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty_like(v)
        out[o] = np.minimum(r, 1.0)
        q[ok] = out
    return q


def between_studies(M: pd.DataFrame, U: pd.DataFrame, permutations: int = PERMUTATIONS, seed: int = 0) -> pd.DataFrame:
    """Per gene: effect, Welch t, permutation p (condition labels permuted between units; |t| null pooled over
    genes), q, and the share of B units beyond the A median in the direction of the effect."""
    X = M.to_numpy(float)
    is_b = (U.loc[M.columns, "group"] == "B").to_numpy()
    eff, t = welch_t(X, is_b)
    rng = np.random.default_rng(seed)
    null = np.empty((permutations, len(X)), np.float32)
    for i in range(permutations):
        null[i] = welch_t(X, rng.permutation(is_b))[1]
    pooled = np.sort(np.abs(null[np.isfinite(null)]).ravel())
    at = np.abs(t)
    ge = len(pooled) - np.searchsorted(pooled, at, side="left")
    p = (ge + 1) / (len(pooled) + 1)
    p[~np.isfinite(t)] = np.nan
    med_a = np.nanmedian(X[:, ~is_b], axis=1)
    side = np.sign(eff)[:, None] * (X[:, is_b] - med_a[:, None])
    consistency = np.nanmean(side > 0, axis=1)
    return pd.DataFrame({"effect": eff, "t": t, "p": p, "q": bh(p), "consistency": consistency,
                         "units_a": int((~is_b).sum()), "units_b": int(is_b.sum())}, index=M.index)


def within_studies(C: pd.DataFrame, cond: pd.DataFrame, mask_a, mask_b, genes) -> pd.DataFrame:
    """Per gene: DerSimonian-Laird random-effects meta-analysis of the per-study B - A differences over the
    studies holding both conditions (columns median-centred as in `units`). Empty when < MIN_PAIRED studies."""
    from scipy.stats import norm
    genes = pd.Index(genes).astype(str)
    X = C.reindex(genes)
    X = X - X.median(axis=0)
    ma, mb = np.asarray(mask_a, bool), np.asarray(mask_b, bool)
    both = sorted(set(cond[ma]["study"]) & set(cond[mb]["study"]))
    eff, var = [], []
    for s in both:
        a = [c for c in cond.index[ma & (cond["study"] == s).to_numpy()] if c in X.columns]
        b = [c for c in cond.index[mb & (cond["study"] == s).to_numpy()] if c in X.columns]
        if not a or not b:
            continue
        A, B = X[a].to_numpy(float), X[b].to_numpy(float)
        d = B.mean(axis=1) - A.mean(axis=1)
        pooled = []
        for Y in (A, B):
            if Y.shape[1] > 1:
                pooled.append(np.var(Y, axis=1, ddof=1))
        v = np.mean(pooled, axis=0) if pooled else np.full(len(d), np.nan)
        v = np.where(np.isfinite(v), v, np.nanmedian(v) if np.isfinite(v).any() else 0.25)
        v = np.maximum(v, np.nanpercentile(v, 10))
        eff.append(d)
        var.append(v * (1 / len(a) + 1 / len(b)))
    if len(eff) < MIN_PAIRED:
        return pd.DataFrame(index=genes)
    D, V = np.stack(eff, axis=1), np.stack(var, axis=1)
    w = 1 / V
    fixed = (w * D).sum(axis=1) / w.sum(axis=1)
    Qh = (w * (D - fixed[:, None]) ** 2).sum(axis=1)
    k = D.shape[1]
    c = w.sum(axis=1) - (w ** 2).sum(axis=1) / w.sum(axis=1)
    tau2 = np.maximum(0, (Qh - (k - 1)) / np.where(c > 0, c, np.nan))
    ws = 1 / (V + tau2[:, None])
    pooled = (ws * D).sum(axis=1) / ws.sum(axis=1)
    se = np.sqrt(1 / ws.sum(axis=1))
    z = pooled / se
    p = 2 * norm.sf(np.abs(z))
    agree = np.mean(np.sign(D) == np.sign(pooled)[:, None], axis=1)
    return pd.DataFrame({"paired_effect": pooled, "paired_se": se, "paired_z": z, "paired_p": p,
                         "paired_q": bh(p), "paired_tau2": tau2, "paired_studies": k, "paired_agree": agree},
                        index=genes)


def call(between: pd.DataFrame, within: pd.DataFrame | None = None, q: float = Q, min_lfc: float = MIN_LFC) -> pd.DataFrame:
    """The gene table with `call` ("B higher", "A higher" or "") and `confidence` (-log10 q x consistency)."""
    T = between.join(within) if within is not None and len(within.columns) else between.copy()
    ok = (T["q"] < q) & (T["effect"].abs() >= min_lfc)
    if "paired_effect" in T:
        against = (T["paired_q"] < q) & (np.sign(T["paired_effect"]) != np.sign(T["effect"]))
        ok &= ~against
    T["call"] = np.where(ok, np.where(T["effect"] > 0, "B higher", "A higher"), "")
    T["confidence"] = -np.log10(T["q"].clip(lower=1e-300)) * T["consistency"]
    return T


def compare(C, cond, mask_a, mask_b, genes, permutations: int = PERMUTATIONS, seed: int = 0) -> tuple:
    """Units, between-study and within-study tests and the calls for one comparison: (table, unit table)."""
    M, U = units(C, cond, mask_a, mask_b, genes)
    na, nb = U["group"].value_counts().reindex(["A", "B"]).fillna(0).astype(int)
    if min(na, nb) < 2:
        raise ValueError(f"too few studies: {na} vs {nb}")
    B = between_studies(M, U, permutations, seed)
    W = within_studies(C, cond, mask_a, mask_b, genes)
    return call(B, W), U


# ============================================================================================ reading
def read_table(path: str) -> pd.DataFrame:
    """A comparison table written by `compare` (CSV), with empty calls restored ("" not NaN)."""
    T = pd.read_csv(path, index_col=0)
    T["call"] = T["call"].fillna("").astype(str)
    return T


def control_rows(T: pd.DataFrame, named: dict) -> pd.DataFrame:
    """The rows of `named` {gene_id: name} genes present in the table, with their names."""
    ids = [g for g in named if g in T.index]
    return T.loc[ids].assign(name=[named[g] for g in ids])


def set_summary(T: pd.DataFrame, sets: dict) -> pd.DataFrame:
    """Per gene set: genes, median effect, share called (and the share called among all genes)."""
    base = float((T["call"] != "").mean())
    rows = []
    for name, ids in sets.items():
        s = T.reindex([g for g in ids if g in T.index])
        rows.append({"set": name, "genes": len(s), "median_effect": float(s["effect"].median()),
                     "called_share": float((s["call"] != "").mean()), "called_share_all_genes": base})
    return pd.DataFrame(rows)


def enrichment(T: pd.DataFrame, labels: dict, gene_ids, top: int = 6) -> pd.DataFrame:
    """Known labels enriched among the genes higher in A and higher in B (hypergeometric, BH; the package's
    `cluster_search.cluster_enrichment` on a three-way split: A higher / B higher / neither)."""
    from . import cluster_search as CS
    ids = pd.Index(gene_ids).astype(str)
    rows = ids.get_indexer(T.index)
    keep = rows >= 0
    part = np.zeros(int(keep.sum()), int)
    calls = T["call"].to_numpy()[keep]
    part[calls == "A higher"] = 1
    part[calls == "B higher"] = 2
    enr = CS.cluster_enrichment(part, labels, rows=rows[keep])
    enr = enr[enr["cluster"].isin([1, 2])].copy()
    enr["direction"] = enr["cluster"].map({1: "A higher", 2: "B higher"})
    return enr.sort_values("log10_p").groupby("direction", group_keys=False).head(top)


def network(called_ids, embedding: np.ndarray, rows_ids, graph: dict | None = None, k: int = 30,
            layers=INTERACTION_LAYERS) -> pd.DataFrame:
    """Edges among `called_ids`: "similar" when one is among the other's k nearest neighbours (cosine) of all
    genes in ParaScape's integrated profile, "interaction" when a measured interaction layer of graph.npz
    (crosslinks, IP-MS, pull-downs) joins them."""
    from sklearn.neighbors import NearestNeighbors
    rid = pd.Index(np.asarray(rows_ids).astype(str))
    sel = [g for g in called_ids if g in rid]
    out = []
    if len(sel) >= 2:
        idx = rid.get_indexer(sel)
        nn = NearestNeighbors(n_neighbors=k + 1, metric="cosine").fit(embedding)
        _, ind = nn.kneighbors(embedding[idx])
        sset = set(map(int, idx))
        pairs = set()
        for i, r in zip(idx, ind):
            for j in set(map(int, r[1:])) & sset:
                pairs.add((min(int(i), j), max(int(i), j)))
        out = [{"a": rid[a], "b": rid[b], "kind": "similar"} for a, b in sorted(pairs)]
    if graph is not None:
        gids = np.asarray(graph["gene_ids"]).astype(str)
        want = set(map(str, called_ids))
        for L in layers:
            if f"{L}__a" not in graph:
                continue
            a, b = gids[graph[f"{L}__a"]], gids[graph[f"{L}__b"]]
            m = np.array([x in want and y in want for x, y in zip(a, b)])
            for x, y in zip(a[m], b[m]):
                out.append({"a": x, "b": y, "kind": "interaction", "layer": L})
    E = pd.DataFrame(out, columns=["a", "b", "kind", "layer"])
    return E.drop_duplicates(["a", "b", "kind"])
