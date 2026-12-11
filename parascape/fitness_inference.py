"""Gene function from the fitness screens: co-fitness and fitness-profile classifiers (item 135).

Einar, 2026-12-11: "I want to do functional inference based on the fitness screens." Before this,
co-fitness was one edge layer built from seven screens (`build_graph.FIT`, r >= 0.90, top 25), and
its measured worth for recovering a compartment was zero (`edge_layers.WEIGHT`). This module holds
every step of the re-examination, so the numbers of the paper figure and of the app come from the
same code:

1. **The fitness matrix** (`tg_matrix`, `pf_matrix`): every registered screen and condition as gene
   x condition, with each condition's provenance -- organism, dataset, evidence type, the strain or
   species it was measured in, and the item-134 distance class and weight. *P. berghei* barcode
   screens reach *P. falciparum* through 1:1 OrthoMCL orthologues and are marked as orthology
   evidence (rodent Plasmodium, weight 0.4); the weight is recorded, never applied.
2. **Per-screen scaling** (`robust_scale`): median / MAD per condition, so a phenotype score and a
   log2 fold change sit on one scale; the two macrophage columns are flipped to the common sign
   (loss costs growth = negative). Missing values stay missing in the matrix; a gene's number of
   measured conditions is kept.
3. **The shared essentiality axis** (`normalise`): most genome-wide screens are the same "is this
   gene needed to grow" measurement, so raw profiles correlate because two genes are both
   essential. Three treatments are compared: raw profiles, residuals after removing the first k
   principal components, and whitening by the condition covariance as in DepMap co-essentiality
   (Wainberg et al. 2021, Nat Genet 53:638: generalised least squares with the Cholesky factor of
   the inverse covariance). The choice is made by `pair_benchmark` on known pairs, not by eye.
4. **Co-fitness scored on known pairs** (`pair_benchmark`): AUROC, AUPRC and the enrichment of known
   pairs among the top-scoring pairs, each divided by the same quantity with gene identities
   shuffled (the null is measured, not assumed).
5. **Fitness profiles as classifiers** (`classify`, `evaluate`): kNN over co-fitness, regularised
   logistic regression and gradient-boosted trees, scored with AUPRC, calibration error and the
   error rate at each certainty level, against a shuffled-label floor.
6. **Attribution** (`permutation_importance`): which conditions carry which label.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

#: Columns of a registered screen that are statistics or flags about a score, not a condition's score.
STAT_SUFFIXES = ("_fdr", "_padj", "_log10padj", "_candidate", "_dim", "_ci_low", "_ci_high", "_sd",
                 "_confidence", "_call")
STAT_COLUMNS = ("screen_any_phenotype", "screen_scorers_agree", "hosttx_padj", "hosttx_signature_norm",
                "hosttx_signature_n_de")
#: Wang et al. 2020 (macrophage screens) report the opposite sign to the other screens: positive = loss
#: costs growth. Flipped so every condition reads negative = loss costs growth. The naive-macrophage
#: column correlates -0.44 with the fibroblast screen before the flip (Spearman), IFN-gamma -0.28.
SIGN = {"fit_naive_bmdm": -1.0, "fit_ifng": -1.0}
#: The seven screens of the co-fitness layer before item 135 (`build_graph.FIT`).
V1_COLUMNS = ("fit_invitro_hff", "fit_invivo_PE", "fit_invivo_lung", "fit_invivo_liver",
              "fit_invivo_spleen", "fit_naive_bmdm", "fit_ifng")
#: A condition enters the profile used for correlation when it measures this share of genes; the
#: targeted screens (100-300 genes) stay in the matrix and in the tree models, which take missing values.
CORE_COVER = 0.5
#: A gene has a profile when it is measured in this share of the profile's conditions.
MIN_GENE_SHARE = 0.5
#: A condition with fewer measured genes than this is recorded in the matrix but used by no model.
MIN_CONDITION_GENES = 20

#: Item 134 distance classes and weights (ordered, not calibrated; the literature arm's table is
#: `scripts/literature_affinage/stage3_tables.ORTHOLOGY_WEIGHT`). Recorded here, applied nowhere.
DISTANCE_WEIGHT = {"same species": 1.0, "same subgenus (Laverania)": 0.8,
                   "other primate-infecting Plasmodium": 0.6, "rodent-infecting Plasmodium": 0.4,
                   "outside Plasmodium": 0.2, "unknown": 0.2,
                   "same strain (ME49 reference)": 1.0, "same lineage (type II)": 0.95,
                   "other T. gondii lineage (type I, III or atypical)": 0.9,
                   "T. gondii, strain not stated": 0.9,
                   "P. falciparum, another line (NF54)": 0.95}

#: The PlasmoGEM conditions of the berghei deposit (`pb_plasmogem_*` datasets), value columns only.
PB_CONDITIONS = ("pgem_blood_value", "pgem_male_gametocyte_value", "pgem_female_gametocyte_value",
                 "pgem_male_fertility_value", "pgem_female_fertility_value", "pgem_oocyst_value",
                 "pgem_sporozoite_value", "pgem_liver_value")
#: The P. falciparum piggyBac saturation-mutagenesis screen (Zhang et al. 2018, Science 360:eaap7847;
#: done in NF54): mutagenesis index score and mutant fitness score.
PF_PIGGYBAC = ("piggybac_mis", "piggybac_mfs")


# ============================================================================================ matrix
def _is_condition(col: str) -> bool:
    """A score of one condition, not a statistic, flag or interval about it."""
    return col not in STAT_COLUMNS and not col.endswith(STAT_SUFFIXES) and "signature_pc" not in col


def screen_registry(organism: str) -> list:
    """The registered screen datasets of one organism (CRISPR, barcode, imaging, insertion)."""
    from . import datasets as DS
    out = []
    for d in DS.REGISTRY:
        org = getattr(d.organism, "key", d.organism)
        kind = str(d.kind).lower()
        if org == organism and ("screen" in kind or "insertion" in kind):
            out.append(d)
    return out


def tg_matrix(nodes: pd.DataFrame) -> tuple:
    """(gene x condition frame indexed by gene_id, provenance table) of every registered T. gondii screen.

    Every gene of the node table is kept; a condition the node table lacks is recorded as absent.
    Categorical imaging phenotypes are coded 1 (defect) / 0 (screened, no defect)."""
    cols, rows = {}, []
    for d in screen_registry("Tg"):
        for c in d.columns:
            row = {"condition": c, "dataset": d.key, "organism": "Tg", "kind": d.kind, "pmid": d.pmid,
                   "evidence": "direct", "measured_in": "T. gondii",
                   "distance_class": "T. gondii, strain not stated",
                   "weight": DISTANCE_WEIGHT["T. gondii, strain not stated"], "sign": SIGN.get(c, 1.0)}
            if not _is_condition(c):
                rows.append({**row, "role": "statistic (not a condition)", "n_genes": 0})
                continue
            if c not in nodes.columns:
                rows.append({**row, "role": "absent from the node table", "n_genes": 0})
                continue
            v = nodes[c]
            if v.dtype == object or str(v.dtype).startswith(("str", "string")):
                s = v.astype("string").str.strip().str.lower()
                num = pd.to_numeric(s, errors="coerce")
                if num.notna().sum() == 0:
                    num = pd.Series(np.where(s.isna(), np.nan,
                                             np.where(s.isin(["true", "yes", "defect", "1"]), 1.0, 0.0)),
                                    index=v.index)
                v = num
            v = pd.to_numeric(v, errors="coerce").astype(float) * SIGN.get(c, 1.0)
            cols[c] = v.to_numpy()
            rows.append({**row, "role": "condition", "n_genes": int(np.isfinite(v).sum())})
    X = pd.DataFrame(cols, index=nodes["gene_id"].astype(str).to_numpy())
    return X, pd.DataFrame(rows)


def berghei_to_falciparum(orthomcl_groups: str) -> dict:
    """{PBANKA id: PF3D7 id} for OrthoMCL groups holding exactly one gene of each species.

    One-to-one only: a group with paralogues on either side names no single orthologue, and taking
    the first would be a guess dressed as a mapping."""
    import gzip
    out = {}
    opener = gzip.open if orthomcl_groups.endswith(".gz") else open
    with opener(orthomcl_groups, "rt") as fh:
        for line in fh:
            if "pber|" not in line or "pfal|" not in line:
                continue
            members = line.split(":", 1)[1].split()
            pb = [m[5:] for m in members if m.startswith("pber|")]
            pf = [m[5:] for m in members if m.startswith("pfal|")]
            if len(pb) == 1 and len(pf) == 1:
                out[pb[0]] = pf[0]
    return out


def pf_matrix(pf_nodes: pd.DataFrame, plasmogem: pd.DataFrame, mapping: dict) -> tuple:
    """(gene x condition frame for P. falciparum, provenance) -- the piggyBac screen measured in
    P. falciparum, and the PlasmoGEM berghei screens carried over 1:1 orthologues.

    A berghei condition on a falciparum gene is a claim about its orthologue, so it is evidence of
    type `orthology`, class "rodent-infecting Plasmodium", weight 0.4 (item 134)."""
    ids = pf_nodes["gene_id"].astype(str).to_numpy()
    cols, rows = {}, []
    for c in PF_PIGGYBAC:
        if c in pf_nodes:
            cols[c] = pd.to_numeric(pf_nodes[c], errors="coerce").to_numpy(float)
            rows.append({"condition": c, "dataset": "plasmodb_pf3d7_piggybac", "organism": "Pf",
                         "kind": "insertion screen", "pmid": "29724925", "evidence": "direct",
                         "measured_in": "P. falciparum NF54",
                         "distance_class": "P. falciparum, another line (NF54)",
                         "weight": DISTANCE_WEIGHT["P. falciparum, another line (NF54)"], "sign": 1.0,
                         "role": "condition", "n_genes": int(np.isfinite(cols[c]).sum())})
    pg = plasmogem.copy()
    pg["pf"] = pg["gene_id"].astype(str).map(mapping)
    pg = pg[pg["pf"].notna()]
    dup = pg["pf"].duplicated(keep=False)
    pg = pg[~dup].set_index("pf")
    dataset = {"blood": "pb_plasmogem_blood", "gametocyte": "pb_plasmogem_gametocyte",
               "fertility": "pb_plasmogem_fertility"}
    for c in PB_CONDITIONS:
        if c not in pg:
            continue
        key = next((v for k, v in dataset.items() if k in c), "pb_plasmogem_transmission")
        v = pd.to_numeric(pg[c], errors="coerce").reindex(ids).to_numpy(float)
        cols[c] = v
        rows.append({"condition": c, "dataset": key, "organism": "Pf", "kind": "barcode_screen",
                     "pmid": None, "evidence": "orthology", "measured_in": "P. berghei ANKA",
                     "distance_class": "rodent-infecting Plasmodium",
                     "weight": DISTANCE_WEIGHT["rodent-infecting Plasmodium"], "sign": 1.0,
                     "role": "condition", "n_genes": int(np.isfinite(v).sum())})
    return pd.DataFrame(cols, index=ids), pd.DataFrame(rows)


def robust_scale(X: pd.DataFrame) -> pd.DataFrame:
    """Each condition centred on its median and divided by 1.4826 x its MAD (its SD when the MAD is 0,
    as for a 0/1 column); missing stays missing."""
    out = {}
    for c in X.columns:
        v = X[c].to_numpy(float)
        med = np.nanmedian(v)
        mad = 1.4826 * np.nanmedian(np.abs(v - med))
        if not np.isfinite(mad) or mad <= 0:
            mad = np.nanstd(v)
        out[c] = (v - med) / (mad if mad and np.isfinite(mad) else 1.0)
    return pd.DataFrame(out, index=X.index)


def coverage(X: pd.DataFrame, meta: pd.DataFrame) -> dict:
    """Per-organism counts: conditions, conditions used by models, genes measured in any / in the core."""
    usable = [c for c in X.columns if np.isfinite(X[c]).sum() >= MIN_CONDITION_GENES]
    core = core_columns(X)
    n_meas = np.isfinite(X[usable].to_numpy(float)).sum(axis=1) if usable else np.zeros(len(X))
    prof = profile_genes(X, core)
    return {"conditions": int(len(X.columns)), "conditions_used": len(usable), "core_conditions": len(core),
            "datasets": int(meta.loc[meta["role"] == "condition", "dataset"].nunique()),
            "genes": int(len(X)), "genes_any": int((n_meas > 0).sum()), "genes_with_profile": int(prof.sum()),
            "median_conditions_per_gene": float(np.median(n_meas[n_meas > 0])) if (n_meas > 0).any() else 0.0,
            "missing_share_core": float(1 - np.isfinite(X[core].to_numpy(float)).mean()) if core else 1.0}


def core_columns(X: pd.DataFrame, cover: float = CORE_COVER) -> list:
    """The conditions measured in at least `cover` of the genes (the genome-wide ones)."""
    share = np.isfinite(X.to_numpy(float)).mean(axis=0)
    return [c for c, s in zip(X.columns, share) if s >= cover and X[c].nunique() > 2]


def profile_genes(X: pd.DataFrame, cols, share: float = MIN_GENE_SHARE) -> np.ndarray:
    """True for genes measured in at least `share` of `cols`."""
    if not len(cols):
        return np.zeros(len(X), bool)
    return np.isfinite(X[list(cols)].to_numpy(float)).mean(axis=1) >= share


def impute(Z: np.ndarray) -> np.ndarray:
    """Missing values set to the condition's median (0 after `robust_scale`)."""
    Z = np.array(Z, float)
    med = np.nanmedian(Z, axis=0)
    i, j = np.where(~np.isfinite(Z))
    Z[i, j] = np.where(np.isfinite(med[j]), med[j], 0.0)
    return Z


# ============================================================================================ essentiality axis
def normalise(Z: np.ndarray, method: str) -> np.ndarray:
    """Remove the shared essentiality axis from gene x condition profiles `Z` (complete, scaled).

    `raw`: unchanged. `pcK`: residual after the first K principal components of the conditions
    (computed over genes). `whiten`: generalised least squares as in Wainberg et al. 2021 -- the
    profiles multiplied by the Cholesky factor of the inverse condition covariance (Ledoit-Wolf
    shrinkage, since replicate conditions make the plain covariance near-singular)."""
    Z = np.asarray(Z, float)
    Zc = Z - Z.mean(axis=0)
    if method == "raw":
        return Zc
    if method.startswith("pc"):
        k = int(method[2:])
        U, S, Vt = np.linalg.svd(Zc, full_matrices=False)
        k = min(k, len(S) - 1)
        return Zc - (U[:, :k] * S[:k]) @ Vt[:k]
    if method == "whiten":
        from sklearn.covariance import LedoitWolf
        cov = LedoitWolf().fit(Zc).covariance_
        L = np.linalg.cholesky(np.linalg.inv(cov))
        return Zc @ L
    raise ValueError(f"unknown normalisation {method!r}")


def methods_for(n_conditions: int) -> list:
    """The normalisations worth comparing for a profile of `n_conditions` (at least two left over)."""
    k_max = max(0, min(5, n_conditions - 3))
    return ["raw"] + [f"pc{k}" for k in range(1, k_max + 1)] + ["whiten"]


def correlation(P: np.ndarray) -> np.ndarray:
    """Pearson correlation between genes (rows) over conditions, float32, diagonal 0."""
    X = np.asarray(P, float)
    X = X - X.mean(axis=1, keepdims=True)
    nrm = np.linalg.norm(X, axis=1, keepdims=True)
    X = X / np.where(nrm > 0, nrm, 1.0)
    C = (X @ X.T).astype(np.float32)
    np.fill_diagonal(C, 0.0)
    return C


# ============================================================================================ known pairs
def pairs_from_labels(labels: np.ndarray, max_group: int = 400) -> np.ndarray:
    """(i, j) rows of every pair of genes sharing a label value (groups larger than `max_group` skipped)."""
    s = pd.Series(labels)
    s = s[s.notna() & s.astype(str).ne("") & s.astype(str).ne("nan")]
    out = []
    for _v, idx in s.groupby(s.astype(str)).groups.items():
        ii = np.sort(np.asarray(list(idx), int))
        if 2 <= len(ii) <= max_group:
            a, b = np.triu_indices(len(ii), 1)
            out.append(np.c_[ii[a], ii[b]])
    return np.vstack(out) if out else np.zeros((0, 2), int)


def pairs_across_labels(labels: np.ndarray, n: int, seed: int = 0) -> np.ndarray:
    """`n` random pairs of labelled genes with DIFFERENT labels (a negative control)."""
    s = pd.Series(labels)
    lab = np.flatnonzero(s.notna().to_numpy() & s.astype(str).ne("nan").to_numpy())
    rng = np.random.default_rng(seed)
    a, b = rng.choice(lab, 3 * n), rng.choice(lab, 3 * n)
    keep = (a != b) & (s.to_numpy()[a] != s.to_numpy()[b])
    P = np.sort(np.c_[a[keep], b[keep]], axis=1)
    return np.unique(P, axis=0)[:n]


def restrict(P: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """Pairs (node-table rows) re-indexed into the profile rows `rows`; pairs off the profile dropped."""
    pos = -np.ones(int(max(rows.max(initial=0), P.max(initial=0))) + 1, int)
    pos[rows] = np.arange(len(rows))
    if not len(P):
        return np.zeros((0, 2), int)
    a = pos[np.clip(P[:, 0], 0, len(pos) - 1)]
    b = pos[np.clip(P[:, 1], 0, len(pos) - 1)]
    ok = (a >= 0) & (b >= 0) & (a != b)
    return np.unique(np.sort(np.c_[a[ok], b[ok]], axis=1), axis=0)


def strata_of(Z: np.ndarray, n: int = 10) -> np.ndarray:
    """Each gene's decile of mean scaled fitness (how essential it is), for a matched shuffle."""
    m = np.asarray(Z, float).mean(axis=1)
    return np.searchsorted(np.quantile(m, np.linspace(0, 1, n + 1)[1:-1]), m)


def matched_permutation(strata: np.ndarray, rng) -> np.ndarray:
    """A permutation of the genes that only swaps genes within the same stratum."""
    perm = np.arange(len(strata))
    for s in np.unique(strata):
        idx = np.flatnonzero(strata == s)
        perm[idx] = rng.permutation(idx)
    return perm


def pair_benchmark(C: np.ndarray, pairs: dict, quantiles=(0.001, 0.01, 0.05), n_shuffle: int = 20,
                   n_background: int = 2_000_000, neg_ratio: int = 100, seed: int = 0,
                   strata: np.ndarray | None = None) -> pd.DataFrame:
    """Score every known-pair set on the gene x gene co-fitness matrix `C` (profile rows).

    For each set: AUROC of the pairs against random gene pairs; AUPRC with `neg_ratio` random pairs per
    known pair; and, at each fixed threshold (the score of the top `q` of all gene pairs), the share of
    known pairs at or above it. Every one is also computed with the gene identities shuffled
    (`n_shuffle` permutations of the rows), and `fold_*` is real / shuffled -- the null is measured.

    THE NULL SHUFFLES THE SET'S OWN GENES. Each gene of the set keeps its number of pairs and only its
    partners change, so the question is whether THESE pairings beat other pairings of the same genes. A free
    shuffle over the genome was too lenient: curated genes are disproportionately essential and well
    measured, and in the 2026-12-11 pilot even pairs of hyperLOPIT markers in DIFFERENT compartments came out
    two-fold "enriched" over it (1.6-fold still with a shuffle matched on essentiality deciles, `strata`).
    `strata` (optional) restricts the shuffle further to genes of one stratum."""
    from sklearn.metrics import average_precision_score, roc_auc_score
    n = C.shape[0]
    rng = np.random.default_rng(seed)
    a, b = rng.integers(0, n, n_background), rng.integers(0, n, n_background)
    ok = a != b
    bg = C[a[ok], b[ok]]
    thr = {q: float(np.quantile(bg, 1 - q)) for q in quantiles}
    rows = []
    for name, P in pairs.items():
        if len(P) < 10:
            rows.append({"pair_set": name, "pairs": int(len(P))})
            continue

        def stats(sc, negs):
            y = np.r_[np.ones(len(sc)), np.zeros(len(negs))]
            s = np.r_[sc, negs]
            out = {"auroc": float(roc_auc_score(y, s)), "auprc": float(average_precision_score(y, s))}
            for q, t in thr.items():
                out[f"above_{q:g}"] = float((sc >= t).mean())
            return out
        negs = rng.choice(bg, min(len(bg), neg_ratio * len(P)), replace=False)
        real = stats(C[P[:, 0], P[:, 1]], negs)
        shuf = []
        for s in range(n_shuffle):
            r = np.random.default_rng(seed + 1 + s)
            perm = np.arange(n)
            members = np.unique(P)
            if strata is not None:
                sub = matched_permutation(strata[members], r)
                perm[members] = members[sub]
            else:
                perm[members] = r.permutation(members)
            shuf.append(stats(C[perm[P[:, 0]], perm[P[:, 1]]], negs))
        null = {k: float(np.mean([d[k] for d in shuf])) for k in real}
        row = {"pair_set": name, "pairs": int(len(P))}
        for k, v in real.items():
            row[k] = v
            row[f"null_{k}"] = null[k]
            row[f"fold_{k}"] = v / null[k] if null[k] > 0 else np.nan
        rows.append(row)
    out = pd.DataFrame(rows)
    for q, t in thr.items():
        out[f"threshold_{q:g}"] = t
    return out


def choose_normalisation(table: pd.DataFrame, sets, q: float = 0.01) -> str:
    """The normalisation with the highest mean log2 fold over shuffled genes at the top `q` of pairs,
    over the positive-control pair `sets`. `table` has one row per (normalisation, pair_set)."""
    col = f"fold_above_{q:g}"
    t = table[table["pair_set"].isin(sets) & np.isfinite(table[col]) & (table[col] > 0)]
    score = t.groupby("normalisation")[col].apply(lambda v: float(np.mean(np.log2(v))))
    return str(score.idxmax())


def cofitness_edges(C: np.ndarray, rows: np.ndarray, thr: float, kmax: int = 25) -> tuple:
    """Edges (a, b, r) in node-table rows: each gene's top-`kmax` co-fitness partners with r >= `thr`,
    the same construction as `build_graph`'s correlation layers (a < b, each pair once)."""
    a, b, w = [], [], []
    for i in range(C.shape[0]):
        order = np.argpartition(-C[i], kmax)[:kmax]
        for j in order:
            if C[i, j] < thr or rows[i] >= rows[j]:
                continue
            a.append(rows[i]); b.append(rows[j]); w.append(float(C[i, j]))
    return np.array(a, int), np.array(b, int), np.array(w, float)


#: The shipped co-fitness layer (Einar chose v2, 2026-12-11): the genome-wide conditions, raw scaled profiles,
#: each gene's top `kmax` partners above the correlation at the top `quantile` of all gene pairs. Measured in
#: fitness_inference_2026_12_11: 25 conditions, 7,395 genes, r >= 0.959, 15,779 edges.
COFITNESS_V2 = {"normalisation": "raw", "quantile": 0.001, "kmax": 25}


def cofitness_layer(nodes: pd.DataFrame, quantile: float = COFITNESS_V2["quantile"],
                    kmax: int = COFITNESS_V2["kmax"], normalisation: str = COFITNESS_V2["normalisation"]) -> tuple:
    """(a, b, r, threshold, conditions) of the v2 co-fitness layer over the node table's rows."""
    X, _meta = tg_matrix(nodes)
    core = core_columns(X)
    rows = np.flatnonzero(profile_genes(X, core))
    if len(core) < 3 or len(rows) < 50:
        return np.zeros(0, int), np.zeros(0, int), np.zeros(0), np.nan, core
    Z = impute(robust_scale(X[core]).to_numpy(float)[rows])
    C = correlation(normalise(Z, normalisation))
    thr = float(np.quantile(C[np.triu_indices(len(C), 1)], 1 - quantile))
    a, b, w = cofitness_edges(C, rows, thr, kmax=kmax)
    return a, b, w, thr, core


# ============================================================================================ classifiers
def logreg_proba(X, y, train, test, classes, C: float = 0.1):
    """L2 logistic regression (balanced classes) on imputed, scaled profiles."""
    from sklearn.linear_model import LogisticRegression
    from . import methods as M
    return M._fit_proba(LogisticRegression(C=C, class_weight="balanced", max_iter=3000), X, y, train, test,
                        classes, 3)


def classify(method: str, F: dict, y, train, test, classes, C: float = 0.1, seed: int = 0):
    """Class probabilities for the `test` genes from one learner trained on `train`.

    `F`: {"corrected": row-wise co-fitness profiles (kNN), "scaled": imputed scaled profiles (logistic),
    "all": the genome-wide conditions with missing values left missing (trees), "targeted": every usable
    condition including the targeted screens (`trees_targeted`, a leak check only).

    WHY THE TARGETED SCREENS ARE NOT FEATURES. A targeted library is chosen by its authors -- secreted
    proteins, dense-granule candidates, hyperLOPIT-unassigned genes -- so whether a gene was MEASURED in it
    says what the authors already believed about the gene. A tree reads that from the missingness alone: in
    the 2026-12-11 pilot "effect on host" reached AUPRC 0.57 with them against 0.30 for Infer, which is the
    library design, not fitness. They stay in the matrix and in `trees_targeted`, reported as that check."""
    from . import methods as M
    if method == "knn":
        return M.knn_votes(F["corrected"], y, train, test, classes, k=M.TRANSFER_K, metric="correlation")
    if method == "logistic":
        return logreg_proba(F["scaled"], y, train, test, classes, C=C)
    if method in ("trees", "trees_targeted"):
        X = F["all" if method == "trees" else "targeted"]
        # a column with (almost) nothing measured among the training genes cannot be binned
        X = X[:, np.isfinite(X[train]).sum(axis=0) >= 2]
        return M.boost_proba(X, y, train, test, classes, seed=seed)
    raise ValueError(method)


def oof_and_test(method, F, y, train, test, folds, classes, **kw):
    """(out-of-fold P over the training genes, P over the test genes); folds keep each family whole."""
    tri = np.flatnonzero(train)
    oof = np.full((len(tri), len(classes)), np.nan)
    for f in np.unique(folds[tri]):
        te = np.zeros(len(y), bool)
        te[tri[folds[tri] == f]] = True
        oof[folds[tri] == f] = classify(method, F, y, train & ~te, te, classes, **kw)
    return oof, classify(method, F, y, train, test, classes, **kw)


def macro_auprc(P, y, classes, kind, min_pos: int = 3) -> tuple:
    """(macro AUPRC, macro prevalence, {class: (AUPRC, prevalence, positives)}) over the labelled genes
    in `y`; binary labels score the positive (last) class only."""
    from sklearn.metrics import average_precision_score
    y = np.asarray(y, object)
    cl = [classes[-1]] if kind == "binary" else classes
    per = {}
    for c in cl:
        t = y == c
        if t.sum() < min_pos or t.all():
            continue
        per[c] = (float(average_precision_score(t, P[:, classes.index(c)])), float(t.mean()), int(t.sum()))
    if not per:
        return np.nan, np.nan, per
    return (float(np.mean([v[0] for v in per.values()])), float(np.mean([v[1] for v in per.values()])), per)


def confidence(P, classes, kind):
    """(called class index, confidence): binary -> P(positive) and the positive class; else argmax."""
    if kind == "binary":
        return np.full(len(P), len(classes) - 1), P[:, -1]
    return P.argmax(axis=1), P.max(axis=1)


BINS = (0.0, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0001)


def calibration(oof, y_train, P, y_test, classes, kind) -> dict:
    """Isotonic map from development out-of-fold confidence to the chance of being right, applied to the
    test genes: expected calibration error and the error rate in each certainty bin."""
    from sklearn.isotonic import IsotonicRegression
    cl = np.array(classes, object)
    ok = ~np.isnan(oof).any(axis=1)
    p_tr, c_tr = confidence(oof[ok], classes, kind)
    p_te, c_te = confidence(P, classes, kind)
    r_tr = (cl[p_tr] == np.asarray(y_train, object)[ok]).astype(float)
    r_te = (cl[p_te] == np.asarray(y_test, object)).astype(float)
    iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(c_tr, r_tr)
    cal = iso.predict(c_te)
    ece, rows = 0.0, []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        m = (cal >= lo) & (cal < hi)
        if m.any():
            ece += m.mean() * abs(cal[m].mean() - r_te[m].mean())
        rows.append({"certainty": f"{lo:.1f}-{min(hi, 1):.1f}", "calls": int(m.sum()),
                     "error_rate": float(1 - r_te[m].mean()) if m.any() else np.nan})
    return {"ece": float(ece), "bins": rows, "calibrated": cal, "right": r_te}


def evaluate(P, oof, y, train_idx, test_idx, classes, kind) -> dict:
    """AUPRC (macro over classes), its prevalence baseline, calibration error and certainty-bin errors."""
    y = np.asarray(y, object)
    au, prev, per = macro_auprc(P, y[test_idx], classes, kind)
    cal = calibration(oof, y[train_idx], P, y[test_idx], classes, kind)
    return {"auprc": au, "prevalence": prev, "per_class": per, "ece": cal["ece"], "bins": cal["bins"],
            "calibrated": cal["calibrated"], "right": cal["right"]}


def permutation_importance(method, F, y, train, test, classes, kind, columns, n_repeats: int = 5,
                           seed: int = 0, **kw) -> pd.DataFrame:
    """Drop in test macro AUPRC when one condition is permuted across the test genes (fit once)."""
    from . import methods as M
    y = np.asarray(y, object)
    key = {"logistic": "scaled", "trees": "all"}[method]
    tr = train & np.isin(y, [c for c in classes if (y[train] == c).sum() >= 3])
    if method == "logistic":
        from sklearn.linear_model import LogisticRegression
        model = LogisticRegression(C=kw.get("C", 0.1), class_weight="balanced", max_iter=3000)
    else:
        from sklearn.ensemble import HistGradientBoostingClassifier
        model = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.08, max_leaf_nodes=15,
                                               min_samples_leaf=15, l2_regularization=1.0,
                                               class_weight="balanced", early_stopping=False, random_state=seed)
    X = F[key]
    model.fit(X[tr], y[tr].astype(str))

    def score(Xt):
        pr = model.predict_proba(Xt)
        P = np.zeros((len(Xt), len(classes)))
        for j, c in enumerate(model.classes_):
            P[:, classes.index(c)] = pr[:, j]
        return macro_auprc(P, y[test], classes, kind)[0]
    Xt = X[test].copy()
    base = score(Xt)
    rng = np.random.default_rng(seed)
    rows = []
    for j, c in enumerate(columns):
        drops = []
        for _ in range(n_repeats):
            Xp = Xt.copy()
            Xp[:, j] = rng.permutation(Xp[:, j])
            drops.append(base - score(Xp))
        rows.append({"condition": c, "importance": float(np.mean(drops)), "sd": float(np.std(drops)),
                     "base_auprc": base})
    _ = M  # one implementation: the learners' settings mirror methods.boost_proba
    return pd.DataFrame(rows)


def above_floor(real: float, floor: list, ci_low: float | None = None) -> bool:
    """A score beats the shuffled-label floor when it exceeds every shuffled seed and, given a bootstrap
    lower bound, that bound exceeds the mean floor."""
    floor = [f for f in floor if np.isfinite(f)]
    if not np.isfinite(real) or not floor:
        return False
    ok = real > max(floor)
    if ci_low is not None and np.isfinite(ci_low):
        ok = ok and ci_low > float(np.mean(floor))
    return bool(ok)


def bootstrap_auprc(P, y, classes, kind, families, n_boot: int = 200, seed: int = 0) -> tuple:
    """95 % interval of macro AUPRC, resampling test genes by family (cluster bootstrap)."""
    y = np.asarray(y, object)
    fam = np.asarray(families)
    uniq = pd.unique(fam)
    members = {f: np.flatnonzero(fam == f) for f in uniq}
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        idx = np.concatenate([members[f] for f in rng.choice(uniq, len(uniq))])
        v = macro_auprc(P[idx], y[idx], classes, kind)[0]
        if np.isfinite(v):
            vals.append(v)
    if not vals:
        return np.nan, np.nan
    return float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))


def label_sources(label: str) -> tuple:
    """The datasets a label is built from (`label_catalogue.ENTRIES`), whose columns it must not see."""
    from . import label_catalogue as LC
    return tuple(LC.ENTRIES.get(label, {}).get("sources", ()))


def label_evidence(label: str) -> str:
    """The label's evidence group (observed / copied by orthology / read from papers / ...)."""
    from . import label_catalogue as LC
    return LC.ENTRIES.get(label, {}).get("evidence", "")
