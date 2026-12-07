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
#: per-gene permutations; the P floor 1/(n + 1) must sit below the threshold of a call (test_null_resolution)
PERMUTATIONS = 10_000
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
    return pd.DataFrame({"effect": eff, "se": standard_error(X, is_b), "t": t, "p": p, "q": bh(p),
                         "consistency": consistency,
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


def compare(C, cond, mask_a, mask_b, genes, permutations: int = PERMUTATIONS, seed: int = 0,
            min_lfc: float = MIN_LFC) -> tuple:
    """Units, between-study and within-study tests and the calls for one comparison: (table, unit table).

    `min_lfc` is in the units of `C`: log2 for levels, percentile points for a `rank_profile`."""
    M, U = units(C, cond, mask_a, mask_b, genes)
    na, nb = U["group"].value_counts().reindex(["A", "B"]).fillna(0).astype(int)
    if min(na, nb) < 2:
        raise ValueError(f"too few studies: {na} vs {nb}")
    B = between_studies(M, U, permutations, seed)
    W = within_studies(C, cond, mask_a, mask_b, genes)
    return call(B, W, min_lfc=min_lfc), U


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


# =========================================================== three questions (Einar, 2026-12-03)
"""Life-cycle stage, strain type and organism are three separate questions. Each is answered on its own, and
each answer is read against the published literature: what is already known, what agrees, and what is new."""

#: Published tachyzoite / bradyzoite direction per gene. value = (name, conditions it is higher in, source).
#: Gene ids resolved from `parascape/data/toxodb_identity.tsv` (ToxoDB ME49 release of the snapshot).
STAGE_LITERATURE = {
    "TGME49_259020": ("BAG1", ("bradyzoite",), "Bohne 1995; Waldman 2020 Cell (BFD1 target)"),
    "TGME49_291040": ("LDH2", ("bradyzoite",), "Yang & Parmley 1997; Waldman 2020 (BFD1 target); Licon 2023 (BFD2 eCLIP)"),
    "TGME49_268860": ("ENO1", ("bradyzoite",), "Dzierszinski 2004; Waldman 2020 (BFD1 target)"),
    "TGME49_264660": ("SRS44 (CST1)", ("bradyzoite",), "Tomita 2013 PLoS Pathog; Licon 2023 Nat Microbiol"),
    "TGME49_312330": ("CST10", ("bradyzoite",), "Tomita 2017; Waldman 2020"),
    "TGME49_270240": ("MAG1", ("bradyzoite",), "Parmley 1994 (also secreted by tachyzoites)"),
    "TGME49_208730": ("MCP4", ("bradyzoite",), "Tomita 2013 cyst-wall proteome"),
    "TGME49_320190": ("SRS9", ("bradyzoite",), "Kim & Boothroyd 2005"),
    "TGME49_320180": ("BSR4", ("bradyzoite",), "Kim & Boothroyd 2005"),
    "TGME49_207160": ("SAG2C", ("bradyzoite",), "Lekutis 2001; Licon 2023"),
    "TGME49_207150": ("SAG2D", ("bradyzoite",), "Lekutis 2001"),
    "TGME49_207130": ("SAG2Y", ("bradyzoite",), "Lekutis 2001; Waldman 2020"),
    "TGME49_253330": ("BPK1", ("bradyzoite",), "Buchholz 2011; Pittman 2014"),
    "TGME49_314250": ("BRP1", ("bradyzoite",), "Waldman 2020; Licon 2023"),
    "TGME49_280580": ("SRS35B", ("bradyzoite",), "Licon 2023"),
    "TGME49_200385": ("BFD1", ("bradyzoite",), "Waldman 2020 Cell (master regulator)"),
    "TGME49_311100": ("BFD2", ("bradyzoite",), "Licon 2023 Nat Microbiol; Srivastava 2023 Nat Commun"),
    "TGME49_306620": ("AP2IX-9", ("bradyzoite",), "Radke 2013; Waldman 2020 (BFD1 target)"),
    "TGME49_233460": ("SAG1", ("tachyzoite",), "Burg 1988; down in bradyzoites, Waldman 2020"),
    "TGME49_271050": ("SAG2A", ("tachyzoite",), "Lekutis 2001"),
    "TGME49_308020": ("SAG3", ("tachyzoite",), "Lekutis 2001"),
    "TGME49_268850": ("ENO2", ("tachyzoite",), "Dzierszinski 2004"),
    "TGME49_232350": ("LDH1", ("tachyzoite",), "Yang & Parmley 1997; BFD1/BFD2-independent, Licon 2023"),
    "TGME49_291890": ("MIC1", ("tachyzoite",), "Licon 2023 (BFD1/BFD2-independent)"),
    "TGME49_233450": ("SRS1", ("tachyzoite",), "Licon 2023 (BFD1/BFD2-independent)"),
}
#: Published counts of bradyzoite-induced / -repressed genes, for scale (not a per-gene claim).
STAGE_LITERATURE_SCALE = {"Waldman 2020 Cell, bradyzoite vs tachyzoite (ME49)": (1311, 933),
                          "Waldman 2020 Cell, BFD1 induction, >= 2-fold": (585, 655),
                          "Licon 2023 Nat Microbiol, in vitro BFD2 programme": (348, None)}

#: Published lineage-dependent loci. value = (name, lineages the gene is HIGHER in, what differs, source).
#: An empty tuple means the literature reports a sequence difference, not an expression difference.
STRAIN_LITERATURE = {
    "TGME49_205250": ("ROP18", ("type I", "type II"), "expression; a 2.1 kb promoter insertion silences it in type III",
                      "Saeij 2006 Science; Taylor 2006 Science"),
    "TGME49_242110": ("ROP38", ("type III",), "expression; near-absent in type I (RH), abundant in type III (VEG)",
                      "Peixoto 2010 Cell Host Microbe"),
    "TGME49_308090": ("ROP5", (), "copy number and pseudokinase-domain alleles; largest single acute-virulence determinant",
                      "Reese 2011 PNAS; Behnke 2011 PNAS"),
    "TGME49_262730": ("ROP16", (), "type I/III allele activates host STAT3/6; type II allele does not",
                      "Saeij 2006 Science; Jensen 2011 Cell Host Microbe"),
    "TGME49_275470": ("GRA15", (), "type II allele activates host NF-kB; type I/III alleles do not",
                      "Rosowski 2011 J Exp Med"),
    "TGME49_275440": ("GRA6", (), "C-terminal polymorphism; type I allele activates host NFAT4 more",
                      "Ma 2014 J Exp Med"),
    "TGME49_258580": ("ROP17", (), "acts with ROP18/ROP5 on host IRGs", "Behnke 2012 J Biol Chem"),
}
STRAIN_LITERATURE_SCALE = {"Croken 2014 PLoS ONE, RH vs PLK vs CTG, strain effect": 1526,
                           "Croken 2014 PLoS ONE, CTG tachyzoite vs bradyzoite, stage effect": 241}

#: Processes the literature calls CONSERVED between Toxoplasma and Plasmodium, as label substrings to look for.
CONSERVED_PROCESSES = {
    "glideosome / motility": ("myosin", "glideosome", "actin", "GAP45", "GAP50"),
    "moving junction / invasion": ("AMA1", "rhoptry neck", "RON"),
    "apicoplast": ("apicoplast", "plastid"),
    "inner membrane complex": ("IMC", "inner membrane", "alveolin", "pellicle"),
    "cytoplasmic ribosome": ("ribosom",),
    "proteasome": ("proteasome",),
    "mitochondrion": ("mitochond",),
}
#: Processes the literature calls DIVERGED (lineage-specific effectors, surface families, metabolism).
DIVERGED_PROCESSES = {
    "dense granule / PV": ("dense granule", "GRA", "PV", "parasitophorous"),
    "rhoptry effectors": ("rhoptry", "ROP"),
    "surface antigens": ("SRS", "SAG"),
    "micronemes": ("microneme", "MIC"),
}
ORGANISM_LITERATURE_SOURCES = (
    "Sidik 2016 Cell / Zhang 2018 Science (essentiality, conserved core)",
    "Balaji 2005 NAR; Campbell 2010 Science (ApiAP2 domain conserved, targets diverged)",
    "Frenal 2017 Nat Rev Microbiol (glideosome conserved)",
    "Ralph 2004 Nat Rev Microbiol (apicoplast conserved)",
    "Marti 2004 / Hiller 2004 Science (PEXEL exportome, Plasmodium-specific)",
    "Ke 2015 / MacRae 2013 (TCA dispensable in P. falciparum blood stages)",
    "Bozdech 2003 PLoS Biol (the IDC cascade: stage composition dominates)",
    "Gilad & Mizrahi-Man 2015 F1000Res; Breschi 2017 Nat Rev Genet (cross-species levels are relative only)",
)


def standard_error(M: np.ndarray, is_b: np.ndarray) -> np.ndarray:
    """The Welch standard error of the B - A difference per row, with the same small floor `welch_t` applies."""
    A, B = M[:, ~is_b], M[:, is_b]
    va = np.nanvar(A, axis=1, ddof=1) if A.shape[1] > 1 else np.zeros(len(M))
    vb = np.nanvar(B, axis=1, ddof=1) if B.shape[1] > 1 else np.zeros(len(M))
    se = np.sqrt(va / A.shape[1] + vb / B.shape[1])
    floor = np.nanpercentile(se[se > 0], 10) if np.any(se > 0) else 1.0
    return np.maximum(se, floor)


def equivalence(T: pd.DataFrame, delta: float = MIN_LFC, alpha: float = Q) -> pd.DataFrame:
    """Two one-sided tests (Schuirmann 1987): is the difference small enough to call the gene the same?

    `verdict` is "different" when the gene was called, "same" when both one-sided tests reject at `alpha` (the
    whole 1 - 2*alpha interval lies inside +/- `delta`), and "undetermined" otherwise. The third state is the
    point: a gene that is not significant is not thereby conserved."""
    from scipy.stats import norm
    if "se" not in T:
        raise KeyError("the comparison table needs an `se` column (between_studies)")
    e, se = T["effect"].to_numpy(float), T["se"].to_numpy(float)
    p_lo = norm.sf((e + delta) / se)          # H0: effect <= -delta
    p_hi = norm.cdf((e - delta) / se)         # H0: effect >= +delta
    tost = np.maximum(p_lo, p_hi)
    out = T.copy()
    out["tost_p"] = tost
    out["tost_q"] = bh(tost)
    v = np.where(T["call"].to_numpy() != "", "different",
                 np.where(out["tost_q"].to_numpy() < alpha, "same", "undetermined"))
    out["verdict"] = v
    return out


def rank_profile(C: pd.DataFrame, genes) -> pd.DataFrame:
    """Each column replaced by the percentile rank of every gene within that column, over `genes` (0-100).

    Ranks cannot be moved by an organism-wide scale difference, so an organism comparison built on them is not
    the relative-level statement a difference of medians would be (Gilad & Mizrahi-Man 2015)."""
    genes = pd.Index(genes).astype(str)
    X = C.reindex(genes)
    return X.rank(axis=0, pct=True) * 100.0


def literature_check(T: pd.DataFrame, literature: dict, label_b: str, label_a: str) -> pd.DataFrame:
    """Every literature gene against the comparison: what was expected, what came out, and whether they agree.

    `label_b` / `label_a` name the two conditions of the comparison (effects are B - A). A literature entry whose
    expected side is neither label (an allele-only claim) is kept with `expected` "not an expression claim"."""
    rows = []
    for gid, rec in literature.items():
        name, sides = rec[0], tuple(rec[1])
        source = rec[-1]
        expected = " and ".join(sides) if sides else "allele only"
        side = "B higher" if label_b in sides else ("A higher" if label_a in sides else None)
        if gid not in T.index:
            rows.append({"gene_id": gid, "name": name, "expected": expected, "source": source,
                         "effect": np.nan, "q": np.nan, "call": "not measured", "agreement": "not measured"})
            continue
        r = T.loc[gid]
        call = str(r["call"]) or "not called"
        if side is None:
            agree = "no published level difference" if not sides else "not asked here"
        elif call == "not called":
            agree = "not called"
        else:
            agree = "agrees" if call == side else "disagrees"
        rows.append({"gene_id": gid, "name": name, "expected": expected, "source": source,
                     "effect": float(r["effect"]), "q": float(r["q"]), "call": call, "agreement": agree})
    return pd.DataFrame(rows)


#: products that mean "nobody has said what this gene does"
UNANNOTATED = ("hypothetical", "uncharacteri", "unknown function")


def uncharacterised(nodes: pd.DataFrame) -> set:
    """Gene ids with no functional product AND no paper naming them: the package definition of "never studied"."""
    prod = nodes["product"].astype(str).str.lower()
    hit = np.zeros(len(nodes), bool)
    for u in UNANNOTATED:
        hit |= prod.str.contains(u, regex=False).to_numpy()
    papers = pd.to_numeric(nodes.get("lit_n_papers", 0), errors="coerce").fillna(0).to_numpy()
    return set(nodes.loc[hit & (papers == 0), "gene_id"].astype(str))


def novelty(T: pd.DataFrame, identity: pd.DataFrame, literature: dict, unstudied: set | None = None) -> pd.DataFrame:
    """Each called gene as "in the literature" / "annotated" / "never studied" (memory: novelty-check-against-toxodb).

    "in the literature" means the gene carries a published claim about THIS comparison, so the call repeats
    something already known. "annotated" means ToxoDB names the gene or its product, so the call is new for this
    comparison but the gene is not new. "never studied" is `uncharacterised`: no product, no paper."""
    called = T[T["call"] != ""].copy()
    prod = identity["product"].reindex(called.index).astype(str)
    name = identity["gene_name"].reindex(called.index).astype(str).replace({"nan": "", "N/A": ""})
    unstudied = set(unstudied or ())
    status = ["in the literature" if g in literature else ("never studied" if g in unstudied else "annotated")
              for g in called.index]
    called["gene_name"] = name
    called["product"] = prod
    called["status"] = status
    return called


def stratified(C: pd.DataFrame, cond: pd.DataFrame, mask_a, strata: dict, genes,
               permutations: int = PERMUTATIONS, seed: int = 0, min_studies: int = MIN_STUDIES) -> tuple:
    """The same A against each stratum of B in turn: {stratum: table}, and a table of what each stratum could do.

    This is the composition control. When B pools several states (P. falciparum rings, trophozoites, schizonts,
    gametocytes), a difference found against the pool may be a difference against one of them."""
    out, rows = {}, []
    for name, mb in strata.items():
        mb = np.asarray(mb, bool)
        sa = cond[np.asarray(mask_a, bool)]["study"].nunique()
        sb = cond[mb]["study"].nunique()
        rec = {"stratum": name, "studies_a": int(sa), "studies_b": int(sb),
               "columns_b": int(mb.sum()), "tested": bool(min(sa, sb) >= min_studies)}
        if rec["tested"]:
            T, _U = compare(C, cond, mask_a, mb, genes, permutations=permutations, seed=seed)
            out[name] = T
            rec["called"] = int((T["call"] != "").sum())
        rows.append(rec)
    return out, pd.DataFrame(rows)


def stratum_agreement(tables: dict, pooled: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per gene over the strata of `stratified`: how many called it, in how many directions, and the verdict.

    "every stratum" = called the same way in all of them, so the pooled result is not a composition artefact;
    "some strata" = called in at least one but not all; "none" = called in none. When `pooled` is given its own
    call is carried alongside, so a pooled call with "some strata" support can be seen for what it is."""
    if not tables:
        return pd.DataFrame(columns=["n_strata", "n_called", "n_up", "n_down", "support"])
    idx = sorted(set.intersection(*[set(T.index) for T in tables.values()]))
    calls = pd.DataFrame({k: T["call"].reindex(idx) for k, T in tables.items()}, index=idx)
    n = calls.shape[1]
    up = (calls == "B higher").sum(axis=1)
    dn = (calls == "A higher").sum(axis=1)
    called = up + dn
    support = np.where(called == 0, "none", np.where((up == n) | (dn == n), "every stratum", "some strata"))
    out = pd.DataFrame({"n_strata": n, "n_called": called, "n_up": up, "n_down": dn, "support": support},
                       index=idx)
    for k, T in tables.items():
        out[f"effect_{k}"] = T["effect"].reindex(idx)
        out[f"call_{k}"] = T["call"].reindex(idx)
    if pooled is not None:
        out["pooled_call"] = pooled["call"].reindex(idx)
        out["pooled_effect"] = pooled["effect"].reindex(idx)
    return out


def label_null(C: pd.DataFrame, cond: pd.DataFrame, pool_mask, n_b: int, genes, repeats: int = 20,
               permutations: int = 200, seed: int = 0) -> pd.DataFrame:
    """How many genes this pipeline calls when there is nothing to find, at this number of studies.

    `pool_mask` picks one real condition (so the biology, the host cells and the batch structure are real);
    `n_b` of its studies are relabelled "B" at random and the whole comparison is run again. The counts are the
    chance level a real comparison of the same size has to beat. Returns one row per repeat."""
    rng = np.random.default_rng(seed)
    pool = np.asarray(pool_mask, bool)
    studies = np.array(sorted(cond[pool]["study"].astype(str).unique()))
    if len(studies) < n_b + MIN_STUDIES:
        raise ValueError(f"pool holds {len(studies)} studies; need at least {n_b + MIN_STUDIES}")
    rows = []
    for i in range(repeats):
        b = set(rng.choice(studies, size=n_b, replace=False))
        in_b = cond["study"].astype(str).isin(b).to_numpy() & pool
        T, _U = compare(C, cond, pool & ~in_b, in_b, genes, permutations=permutations, seed=int(rng.integers(1 << 30)))
        rows.append({"repeat": i, "called": int((T["call"] != "").sum()),
                     "called_b": int((T["call"] == "B higher").sum()),
                     "called_a": int((T["call"] == "A higher").sum())})
    return pd.DataFrame(rows)


def pairing_null(M: pd.DataFrame, U: pd.DataFrame, delta: float, repeats: int = 100, seed: int = 0) -> tuple:
    """What this comparison looks like when the two sides are paired at random instead of by orthology.

    The B units keep their own values but are re-indexed to a random permutation of the genes, so every real
    correspondence is destroyed while both organisms keep their own distributions. Returns (observed row, null
    rows): the median |difference| and the share of genes within `delta`. A conserved share only means
    something against this: with no correspondence at all, some genes still land close by chance."""
    X = M.to_numpy(float)
    is_b = (U.loc[M.columns, "group"] == "B").to_numpy()
    a = np.nanmean(X[:, ~is_b], axis=1)
    b = np.nanmean(X[:, is_b], axis=1)
    obs = {"repeat": -1, "kind": "orthologues", "median_abs_effect": float(np.nanmedian(np.abs(b - a))),
           "share_within_delta": float(np.nanmean(np.abs(b - a) < delta))}
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(repeats):
        d = b[rng.permutation(len(b))] - a
        rows.append({"repeat": i, "kind": "random pairing", "median_abs_effect": float(np.nanmedian(np.abs(d))),
                     "share_within_delta": float(np.nanmean(np.abs(d) < delta))})
    return pd.DataFrame([obs]), pd.DataFrame(rows)


# ============================================== cross-family correction and the organism null (2026-12-03)
#: Selective level of the two-stage Benjamini-Bogomolov correction (`fdr_audit.two_stage_bh`, alpha x R / m).
#: A call must hold at this q inside its own comparison to survive correction across every family of tests in
#: the paper, and every figure applies the same level.
#:
#: READ FROM THE AUDIT, never typed in. The literals below were 52 and 40 while the audit had already grown to
#: 62 families and 42 selected -- a stale constant that silently made every corrected count in the paper too
#: generous by 12 % (alpha 0.038462 against the true 0.033871), for as long as nobody re-derived it. The values
#: now come from `parascape/data/selective_correction.json`, which is written by the audit itself, and
#: `tests/test_selective_correction.py` fails if the two disagree.
def _selective_level() -> tuple:
    """(families, selected, level) from the committed audit; the literals are a last resort, not a default."""
    import json as _json
    import os as _os
    path = _os.path.join(_os.path.dirname(__file__), "data", "selective_correction.json")
    try:
        rec = _json.load(open(path))
        return int(rec["families"]), int(rec["selected"]), float(rec["level"])
    except (OSError, ValueError, KeyError):   # pragma: no cover - only if the data file is missing
        return 62, 42, 0.05


SELECTIVE_FAMILIES, SELECTIVE_SELECTED, SELECTIVE_LEVEL = _selective_level()
SELECTIVE_ALPHA = SELECTIVE_LEVEL * SELECTIVE_SELECTED / SELECTIVE_FAMILIES


def corrected(T: pd.DataFrame, alpha: float = SELECTIVE_ALPHA) -> pd.DataFrame:
    """The comparison table with the calls that do not survive the correction across families removed.

    Benjamini-Bogomolov two-stage BH selects families first and then corrects inside the selected ones, so
    a call made at q < 0.05 within its own comparison must hold at the stricter selective level to be
    reported. The tables keep every gene; only `call` is blanked, so nothing is lost."""
    out = T.copy()
    out["call"] = np.where(out["q"].to_numpy(float) < float(alpha), out["call"].to_numpy(), "")
    return out


def mapped_label_null(C: pd.DataFrame, cond: pd.DataFrame, pool_mask, template: pd.DataFrame,
                      stratum_col: str | None = None, strata=(), genes=None, repeats: int = 20,
                      permutations: int = 200, seed: int = 0, min_lfc: float = MIN_LFC,
                      alpha: float = SELECTIVE_ALPHA) -> pd.DataFrame:
    """The shuffled-label control for a comparison whose two sides cannot be pooled (two organisms).

    `label_null` splits one real condition in two. That cannot be done across organisms, so here the SECOND
    side is rebuilt out of the first: the real side-B studies are mapped one to one onto a random sample of
    the pool's studies, and the stratum each real study belongs to is carried across with it. What is
    randomised is only which studies wear the "B" label; what is held fixed is the representation, the gene
    universe, the thresholds, the number of studies on each side, the number of strata, the number of
    studies in each stratum and the overlap between strata. A mapped study's columns are split between the
    strata it inherits, so two strata never share a column, as in the real comparison.

    Returns one row per repeat: the calls of the pooled comparison, of each stratum, and the number of
    genes called the same way in EVERY stratum -- the quantity the organism figure reports."""
    rng = np.random.default_rng(seed)
    pool = np.asarray(pool_mask, bool)
    study = cond["study"].astype(str)
    pool_studies = np.array(sorted(study[pool].unique()))
    real = sorted(template["study"].astype(str).unique())
    if len(pool_studies) < len(real) + MIN_STUDIES:
        raise ValueError(f"pool holds {len(pool_studies)} studies; need at least {len(real) + MIN_STUDIES}")
    memb = {}
    for s in real:
        sub = template[template["study"].astype(str) == s]
        memb[s] = [k for k in strata if stratum_col and (sub[stratum_col].astype(str) == k).any()]
    cols_of = {str(s): list(cond.index[pool & (study == s).to_numpy()]) for s in pool_studies}
    rows = []
    # a study that spans k strata must map onto one with at least k columns, or the round-robin split
    # below would leave a stratum short and the control would be easier there than the real comparison
    need = {s: max(len(memb[s]), 1) for s in real}
    order = sorted(real, key=lambda s: -need[s])
    for i in range(repeats):
        avail, mapping = set(map(str, pool_studies)), {}
        for s in order:
            fits = sorted(x for x in avail if len(cols_of[x]) >= need[s])
            if not fits:
                fits = sorted(avail, key=lambda x: -len(cols_of[x]))[:1]
            pick = str(rng.choice(fits))
            mapping[s], _ = pick, avail.discard(pick)
        in_b = study.isin(set(mapping.values())).to_numpy() & pool
        ma, mb = pool & ~in_b, in_b
        T, _ = compare(C, cond, ma, mb, genes, permutations=permutations,
                       seed=int(rng.integers(1 << 30)), min_lfc=min_lfc)
        T = corrected(T, alpha)
        rec = {"repeat": i, "studies_a": int(study[ma].nunique()), "studies_b": int(study[mb].nunique()),
               "called": int((T["call"] != "").sum()),
               "called_a": int((T["call"] == "A higher").sum()),
               "called_b": int((T["call"] == "B higher").sum())}
        parts = {k: [] for k in strata}
        for s in real:
            ks = memb.get(s) or []
            if not ks:
                continue
            cl = list(cols_of[mapping[s]])
            rng.shuffle(cl)
            for j, c in enumerate(cl):
                parts[ks[j % len(ks)]].append(c)
        tabs = {}
        for k in strata:
            m = cond.index.isin(parts[k])
            if study[m].nunique() < MIN_STUDIES:
                continue
            Ts, _ = compare(C, cond, ma, m, genes, permutations=permutations,
                            seed=int(rng.integers(1 << 30)), min_lfc=min_lfc)
            tabs[k] = corrected(Ts, alpha)
            rec[f"called_{k}"] = int((tabs[k]["call"] != "").sum())
            rec[f"studies_{k}"] = int(study[m].nunique())
        if len(tabs) == len(strata) and strata:
            rec["every_stratum"] = int((stratum_agreement(tabs)["support"] == "every stratum").sum())
        rows.append(rec)
    return pd.DataFrame(rows)
