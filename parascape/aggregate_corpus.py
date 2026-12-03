#!/usr/bin/env python3
"""Questions the aggregated corpus answers that no single study can.

Every other part of ParaScape asks "what can we say about this gene". This module asks what the
POOLED corpus reveals about the organism and about the state of the field -- questions that need
many studies, many data types and many conditions at once:

* :func:`coverage` / :func:`dark_genes` -- how much of the genome has ever been measured, by kind of
  knowledge, and which genes have no experimental measurement of any kind.
* :func:`agreement` -- how well one study predicts another of the SAME quantity. This is the
  reproducibility ceiling, and it bounds every correlation anyone computes from these data. A
  transcript-protein correlation read without it is uninterpretable.
* :func:`variance_shares` -- what fraction of each data type's variance is study, strain, life stage,
  host cell and cell cycle.
* :func:`effective_dimensionality` -- how many independent axes of variation the expression
  programme actually has across all conditions, against a gene-shuffled null.
* :func:`cascade` -- how much of protein abundance is explained by transcript level, by ribosome
  occupancy, and by ribosome occupancy beyond transcript level; each step reported against its own
  ceiling from :func:`agreement`.
* :func:`darkness_by_class` -- whether the genes nothing is known about are the lineage-restricted
  ones, and whether that is separable from their having been studied less.

## Two rules this module exists to enforce

**A gene is not "measured" because a column has a value for it.** A genome-wide flag is non-null for
all 8,140 genes; `n_bioid_studies == 0` means a bait-specific experiment never saw the gene, not that
the gene was assayed and found absent; a compartment string of "unassigned" is the absence of a
measurement written down. Counting any of those as coverage turns the dark genome into zero, which is
the error this module refuses to make. :func:`is_measured` applies the exclusions explicitly and
:func:`coverage` reports how many columns each category contributed after them.

**A correlation between two data types is meaningless without the correlation between two studies of
one data type.** Different laboratories, strains, stages, normalisations and dynamic ranges put a
hard cap on any cross-type correlation. Every number :func:`cascade` returns carries the
disattenuation ceiling sqrt(rho_AA * rho_BB) computed from :func:`agreement` on the same genes, and
the share of the EXPLAINABLE variance, which is the only version of the number that can be compared
between data types.

Nothing here is batch-corrected on the way in: the study effect is one of the quantities being
measured, so removing it first would be circular. Where a decomposition cannot be estimated at all
(one level, or fewer than two samples per level) the result is NaN with a reason, because "these data
cannot answer that" is a result and is reported as one.
"""
from __future__ import annotations

import itertools
import re

import numpy as np
import pandas as pd
from scipy import stats

from . import information_categories as ic

#: Categories that are a MEASUREMENT of the organism. `sequence`, `domain`, `structure_computed` and
#: `conservation` are computable from the genome alone, so they are available for every gene by
#: construction and cannot distinguish a studied gene from an unstudied one. `function` is annotation
#: (GO, EC), most of it transferred by orthology. `attention` is bookkeeping and `identity` is names.
EXPERIMENTAL = ("transcript", "translation", "protein_abundance", "place", "fitness",
                "modification", "interaction", "structure_measured", "chromatin",
                "phenotype", "host_response")

#: The categories that single a gene OUT. Transcript, chromatin and pooled fitness screens are
#: genome-wide by construction: they measure every gene whether or not anyone was looking at it, so
#: they cannot tell a studied gene from an unstudied one and the "no data of any kind" count over all
#: of :data:`EXPERIMENTAL` is zero. These are the categories where a gene appears only because an
#: experiment resolved it individually, and the dark genome is defined on them.
GENE_SPECIFIC = ("place", "protein_abundance", "modification", "interaction",
                 "structure_measured", "phenotype", "host_response")

#: Computable for every gene without an experiment, so they are reported apart from the rest.
GENOME_DERIVED = ("sequence", "domain", "structure_computed", "conservation")

#: Values that record the ABSENCE of a measurement rather than a measurement. Matched case-insensitively
#: against the whole cell after stripping.
NOT_A_VALUE = {"", "na", "nan", "none", "no", "unknown", "unassigned", "not assigned",
               "unassigned/unknown", "not measured", "not applicable", "-"}

#: Indicator columns: a flag or an accepted/positive call derived from other columns. Non-null for the
#: whole genome whatever was measured, so never evidence that a gene was assayed.
_FLAG = re.compile(r"^(?:has_|is_)|(?:_positive|_hit|_stringent|_member|_confident|_agree"
                   r"|_accepted|_dependent|_newly_made|_candidate)$|^lineage_specific$")


# --------------------------------------------------------------------------- coverage and the dark genome
def countable(nodes: pd.DataFrame, organism: str | None = None) -> pd.DataFrame:
    """One row per node column: its information category, and whether it can evidence a measurement.

    A column is dropped when it is an identity column, a boolean, or an indicator matching
    :data:`_FLAG`. The reason is kept so the exclusions are reviewable rather than buried.
    """
    rows = []
    for c in nodes.columns:
        cats = ic.categories_of(c) if organism is None else ic.categories_of(c, organism)
        cat = cats[0] if cats else ""
        reason = ""
        if cat in ("identity", "attention"):
            reason = "bookkeeping" if cat == "attention" else "identity"
        elif nodes[c].dtype == bool:
            reason = "boolean flag"
        elif _FLAG.search(c):
            reason = "derived indicator"
        rows.append({"column": c, "category": cat, "counted": not reason, "excluded_because": reason})
    return pd.DataFrame(rows)


def _column_measured(s: pd.Series) -> np.ndarray:
    """Which genes this one column actually measures."""
    ok = np.array(s.notna().to_numpy(), dtype=bool, copy=True)
    if not pd.api.types.is_numeric_dtype(s):
        text = s.astype("string").str.strip().str.lower()
        ok &= ~text.isin(NOT_A_VALUE).fillna(True).to_numpy()
    elif s.name.startswith("n_") and pd.api.types.is_numeric_dtype(s):
        # A count of studies, partners or sites: zero is "never seen", not "assayed and absent".
        ok &= (s.fillna(0).to_numpy() > 0)
    return ok


def is_measured(nodes: pd.DataFrame, organism: str | None = None) -> pd.DataFrame:
    """Gene x information category: True when some column of that category measures the gene."""
    cols = countable(nodes, organism)
    cols = cols[cols.counted & (cols.category != "")]
    out = {}
    for cat, part in cols.groupby("category"):
        m = np.zeros(len(nodes), dtype=bool)
        for c in part.column:
            m |= _column_measured(nodes[c])
        out[cat] = m
    return pd.DataFrame(out, index=nodes["gene_id"] if "gene_id" in nodes else nodes.index)


def coverage(nodes: pd.DataFrame, organism: str | None = None) -> pd.DataFrame:
    """Per information category: genes measured, share of the genome, and columns behind it."""
    M = is_measured(nodes, organism)
    cols = countable(nodes, organism)
    kept = cols[cols.counted & (cols.category != "")].groupby("category").size()
    all_cols = cols[cols.category != ""].groupby("category").size()
    rows = []
    for cat in M.columns:
        rows.append({"category": cat,
                     "kind": "experiment" if cat in EXPERIMENTAL
                             else ("genome-derived" if cat in GENOME_DERIVED else "annotation"),
                     "genes": int(M[cat].sum()), "genome": len(M),
                     "share_pct": 100.0 * M[cat].sum() / len(M),
                     "columns_counted": int(kept.get(cat, 0)),
                     "columns_total": int(all_cols.get(cat, 0))})
    return pd.DataFrame(rows).sort_values("share_pct", ascending=False).reset_index(drop=True)


def dark_genes(nodes: pd.DataFrame, categories=EXPERIMENTAL, organism: str | None = None) -> pd.Index:
    """Genes with no measurement in any of ``categories`` -- by default no experiment of any kind."""
    M = is_measured(nodes, organism)
    have = [c for c in categories if c in M.columns]
    return M.index[~M[have].any(axis=1)]


def measurements_per_gene(nodes: pd.DataFrame, categories=EXPERIMENTAL,
                          organism: str | None = None) -> pd.Series:
    """How many of the experimental categories each gene has at least one measurement in."""
    M = is_measured(nodes, organism)
    have = [c for c in categories if c in M.columns]
    return M[have].sum(axis=1)


# --------------------------------------------------------------------------- the reproducibility ceiling
def _spearman(a: np.ndarray, b: np.ndarray, min_genes: int = 200):
    """Spearman rho on the genes both measure, or NaN when too few share."""
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < min_genes:
        return np.nan, int(ok.sum())
    r = stats.spearmanr(a[ok], b[ok]).statistic
    return float(r), int(ok.sum())


def agreement(M: pd.DataFrame, study: pd.Series, within: bool = False,
              min_genes: int = 200, max_pairs_per_study: int = 40) -> pd.DataFrame:
    """Gene-level Spearman between pairs of samples of the SAME quantity.

    ``M`` is genes x samples, ``study`` the study each sample belongs to. ``within=False`` pairs samples
    from DIFFERENT studies (the reproducibility ceiling of the data type); ``within=True`` pairs samples
    from the same study (the replicate agreement, the reference the ceiling is read against). Study pairs
    are subsampled to ``max_pairs_per_study`` sample pairs so one large study cannot dominate.
    """
    study = pd.Series(study).reindex(M.columns)
    rng = np.random.default_rng(0)
    rows = []
    studies = sorted(study.dropna().unique())
    groups = [(s, t) for s, t in itertools.combinations(studies, 2)] if not within \
        else [(s, s) for s in studies]
    for s, t in groups:
        a_cols = list(study.index[study == s])
        b_cols = list(study.index[study == t])
        pairs = [(x, y) for x in a_cols for y in b_cols if x != y] if s != t \
            else list(itertools.combinations(a_cols, 2))
        if len(pairs) > max_pairs_per_study:
            pairs = [pairs[i] for i in rng.choice(len(pairs), max_pairs_per_study, replace=False)]
        for x, y in pairs:
            r, n = _spearman(M[x].to_numpy(float), M[y].to_numpy(float), min_genes)
            if np.isfinite(r):
                rows.append({"study_a": s, "study_b": t, "sample_a": x, "sample_b": y,
                             "spearman": r, "genes": n})
    return pd.DataFrame(rows, columns=["study_a", "study_b", "sample_a", "sample_b",
                                       "spearman", "genes"])


def reliability(M: pd.DataFrame, study: pd.Series, **kw) -> dict:
    """The between-study reliability of a data type: the median of :func:`agreement`, with a 95 %
    bootstrap interval over study PAIRS (not over sample pairs, which are not independent)."""
    a = agreement(M, study, within=False, **kw)
    if not len(a):
        return {"rho": np.nan, "lo": np.nan, "hi": np.nan, "pairs": 0, "study_pairs": 0,
                "reason": "no two studies share enough genes"}
    per_pair = a.groupby(["study_a", "study_b"]).spearman.median()
    rng = np.random.default_rng(1)
    v = per_pair.to_numpy(float)
    boot = [np.median(rng.choice(v, len(v), replace=True)) for _ in range(2000)]
    return {"rho": float(np.median(v)), "lo": float(np.percentile(boot, 2.5)),
            "hi": float(np.percentile(boot, 97.5)), "pairs": int(len(a)),
            "study_pairs": int(len(per_pair)), "reason": ""}


# --------------------------------------------------------------------------- variance decomposition
def adj_r2(A: np.ndarray, x, kind: str) -> np.ndarray:
    """Per row of ``A`` (genes x samples), adjusted R^2 of the samples on ``x``.

    ``kind`` is ``"cat"`` (a one-way layout over the levels that occur at least twice) or ``"num"``
    (a linear fit). Scored over the samples where ``x`` is known; missing values of ``A`` are filled
    with the row mean so a gene missing from one sample does not change its own total variance.
    Adjusted, because a categorical variable with many levels fits noise: ``study`` over 782
    conditions has 137 degrees of freedom and would read 100 % unadjusted.
    """
    x = pd.Series(x)
    known = x.notna().to_numpy().copy()
    if kind == "cat":
        counts = x[known].value_counts()
        known &= x.isin(counts[counts >= 2].index).to_numpy()
    if known.sum() < 4:
        return np.full(A.shape[0], np.nan)
    X = A[:, known].astype(float)
    mu = np.nanmean(X, axis=1, keepdims=True)
    X = np.where(np.isnan(X), mu, X)
    n = X.shape[1]
    tot = ((X - mu) ** 2).sum(axis=1)
    if kind == "cat":
        codes, levels = pd.factorize(x[known])
        k = len(levels) - 1
        if k < 1:
            return np.full(A.shape[0], np.nan)
        between = np.zeros(len(X))
        for j in range(len(levels)):
            m = codes == j
            between += m.sum() * (X[:, m].mean(axis=1) - mu[:, 0]) ** 2
        r2 = between / np.where(tot > 0, tot, np.nan)
    else:
        v = x[known].to_numpy(float)
        if np.nanstd(v) == 0:
            return np.full(A.shape[0], np.nan)
        v = (v - v.mean()) / v.std()
        k = 1
        r = ((X - mu) @ v) / np.sqrt(np.where(tot > 0, tot, np.nan) * n)
        r2 = r ** 2
    if n - k - 1 <= 0:
        return np.full(A.shape[0], np.nan)
    return np.clip(1 - (1 - r2) * (n - 1) / (n - k - 1), 0, 1)


def variance_shares(M: pd.DataFrame, ann: pd.DataFrame, variables, label: str = "",
                    min_complete: int = 100) -> pd.DataFrame:
    """Median per-gene variance explained (adjusted R^2, %) by each variable, with its reason when none.

    ``variables`` is a sequence of ``(column, display name, kind)``. A variable with one usable level,
    or fewer than two samples in every level, returns NaN and the reason, because that is the honest
    answer and not a zero.

    Scored on the genes measured in EVERY sample. Filling a gene's missing samples with its own mean
    (which :func:`adj_r2` does, so that a gene missing from one run keeps its variance) drives the
    apportioned share towards zero when most samples are missing: a gene seen in 2 of 10 proteomes
    would be reported as having no study effect when in truth it has almost no data. Fewer than
    ``min_complete`` complete genes therefore returns NaN with that reason, which for the Toxoplasma
    proteomes is the true answer: the decomposition cannot be made from these data.
    """
    complete = M.dropna()
    rows = []
    if len(complete) < min_complete:
        return pd.DataFrame([{"data": label, "variable": name, "median_pct": np.nan,
                              "levels": 0, "samples": M.shape[1], "genes": int(len(complete)),
                              "reason": f"only {len(complete)} genes are measured in every sample"}
                             for _key, name, _kind in variables])
    M = complete
    A = M.to_numpy(float)
    for key, name, kind in variables:
        if key not in ann.columns:
            rows.append({"data": label, "variable": name, "median_pct": np.nan, "levels": 0,
                         "samples": 0, "genes": int(len(M)),
                         "reason": "not recorded for this data type"})
            continue
        x = ann[key].reindex(M.columns)
        if kind == "cat":
            counts = x.dropna().value_counts()
            usable = counts[counts >= 2]
            if len(usable) < 2:
                rows.append({"data": label, "variable": name, "median_pct": np.nan,
                             "levels": int(len(counts)), "samples": int(x.notna().sum()),
                             "genes": int(len(M)),
                             "reason": "fewer than two levels with two samples"})
                continue
            levels, samples = len(usable), int(x.isin(usable.index).sum())
        else:
            levels, samples = 1, int(x.notna().sum())
            if samples < 4:
                rows.append({"data": label, "variable": name, "median_pct": np.nan,
                             "levels": levels, "samples": samples, "genes": int(len(M)),
                             "reason": "fewer than four samples"})
                continue
        r2 = adj_r2(A, x, kind)
        rows.append({"data": label, "variable": name, "median_pct": 100.0 * np.nanmedian(r2),
                     "levels": levels, "samples": samples, "genes": int(len(M)), "reason": ""})
    return pd.DataFrame(rows)


def permuted_variance(M: pd.DataFrame, ann: pd.DataFrame, key: str, kind: str = "cat",
                      draws: int = 20, seed: int = 0) -> float:
    """Median variance explained by ``key`` with its labels permuted over the samples: the reference
    every value in :func:`variance_shares` must be read against."""
    rng = np.random.default_rng(seed)
    M = M.dropna()
    if not len(M):
        return float("nan")
    A = M.to_numpy(float)
    x = ann[key].reindex(M.columns).to_numpy()
    out = []
    for _ in range(draws):
        out.append(np.nanmedian(adj_r2(A, pd.Series(rng.permutation(x)), kind)))
    return float(100.0 * np.nanmedian(out))


# --------------------------------------------------------------------------- effective dimensionality
def effective_dimensionality(M: pd.DataFrame, n_shuffle: int = 10, seed: int = 0,
                             max_components: int = 200) -> dict:
    """How many independent axes of variation a gene x sample matrix has.

    Genes are centred and scaled to unit variance, so the answer is about co-regulation and not about
    which genes are abundant. Returns the explained-variance ratio, the components needed for 50 % and
    90 % of the variance, the participation ratio (``(sum l)^2 / sum l^2``, the number of eigenvalues
    that would give the same spread if they were equal), and the same statistics for a null in which
    each gene's values are permuted independently across samples -- which destroys co-regulation while
    keeping every gene's own distribution and the matrix shape.
    """
    X = M.to_numpy(float)
    X = np.where(np.isfinite(X), X, np.nan)
    mu = np.nanmean(X, axis=1, keepdims=True)
    X = np.where(np.isfinite(X), X, mu)
    sd = X.std(axis=1, keepdims=True)
    keep = (sd[:, 0] > 0) & np.isfinite(sd[:, 0])
    Z = (X[keep] - mu[keep]) / sd[keep]

    def stats_of(Z):
        s = np.linalg.svd(Z, compute_uv=False)
        lam = s ** 2
        ratio = lam / lam.sum()
        cum = np.cumsum(ratio)
        return {"ratio": ratio, "cum": cum,
                "pc50": int(np.searchsorted(cum, 0.50) + 1),
                "pc90": int(np.searchsorted(cum, 0.90) + 1),
                "participation": float(lam.sum() ** 2 / (lam ** 2).sum())}

    obs = stats_of(Z)
    rng = np.random.default_rng(seed)
    nulls = []
    for _ in range(n_shuffle):
        S = np.array([rng.permutation(row) for row in Z])
        nulls.append(stats_of(S))
    k = min(len(obs["cum"]), max_components)
    return {"genes": int(keep.sum()), "samples": Z.shape[1],
            "cum": obs["cum"][:k], "ratio": obs["ratio"][:k],
            "pc50": obs["pc50"], "pc90": obs["pc90"], "participation": obs["participation"],
            "null_cum": np.mean([n["cum"][:k] for n in nulls], axis=0),
            "null_pc50": float(np.mean([n["pc50"] for n in nulls])),
            "null_pc90": float(np.mean([n["pc90"] for n in nulls])),
            "null_participation": float(np.mean([n["participation"] for n in nulls])),
            "draws": n_shuffle}


# --------------------------------------------------------------------------- transcript -> ribosome -> protein
def _rank(v: np.ndarray) -> np.ndarray:
    out = np.full(len(v), np.nan)
    ok = np.isfinite(v)
    out[ok] = stats.rankdata(v[ok]) / ok.sum()
    return out


def step(a: pd.Series, b: pd.Series, boot: int = 2000, seed: int = 0) -> dict:
    """Spearman rho^2 between two quantities on the genes both measure, with a bootstrap interval."""
    j = pd.concat([a.rename("a"), b.rename("b")], axis=1).dropna()
    if len(j) < 100:
        return {"n": len(j), "r2": np.nan, "lo": np.nan, "hi": np.nan, "rho": np.nan,
                "reason": "fewer than 100 genes measured by both"}
    rho = stats.spearmanr(j.a, j.b).statistic
    rng = np.random.default_rng(seed)
    idx = np.arange(len(j))
    boots = [stats.spearmanr(j.a.to_numpy()[i], j.b.to_numpy()[i]).statistic ** 2
             for i in (rng.choice(idx, len(idx), replace=True) for _ in range(boot))]
    return {"n": int(len(j)), "rho": float(rho), "r2": float(rho ** 2),
            "lo": float(np.percentile(boots, 2.5)), "hi": float(np.percentile(boots, 97.5)),
            "reason": ""}


def partial_step(a: pd.Series, b: pd.Series, given: pd.Series, boot: int = 2000, seed: int = 0) -> dict:
    """Spearman rho^2 between ``a`` and ``b`` after removing what ``given`` explains of each: how much
    one layer adds BEYOND the layer before it. Residuals are taken on the ranks, so this is the
    partial Spearman correlation."""
    j = pd.concat([a.rename("a"), b.rename("b"), given.rename("g")], axis=1).dropna()
    if len(j) < 100:
        return {"n": len(j), "r2": np.nan, "lo": np.nan, "hi": np.nan, "rho": np.nan,
                "reason": "fewer than 100 genes measured by all three"}

    def pcor(d):
        ra, rb, rg = (_rank(d[c].to_numpy(float)) for c in ("a", "b", "g"))
        ea = ra - np.polyval(np.polyfit(rg, ra, 1), rg)
        eb = rb - np.polyval(np.polyfit(rg, rb, 1), rg)
        return float(np.corrcoef(ea, eb)[0, 1])

    rho = pcor(j)
    rng = np.random.default_rng(seed)
    boots = [pcor(j.iloc[rng.choice(len(j), len(j), replace=True)]) ** 2 for _ in range(boot)]
    return {"n": int(len(j)), "rho": rho, "r2": rho ** 2,
            "lo": float(np.percentile(boots, 2.5)), "hi": float(np.percentile(boots, 97.5)),
            "reason": ""}


def spearman_brown(rho: float, k: int) -> float:
    """The reliability of a mean of ``k`` equally reliable measurements (Spearman 1910, Brown 1910).

    A consensus level averaged over k studies is more reliable than any one of them, so the ceiling for
    a quantity built that way must use this, not the single-study reliability -- otherwise the ceiling is
    set too low and the cascade looks better than it is.
    """
    if not np.isfinite(rho) or k < 1:
        return np.nan
    rho = max(float(rho), 0.0)
    return float(k * rho / (1 + (k - 1) * rho)) if rho > 0 else 0.0


def ceiling(rho_aa: float, rho_bb: float) -> float:
    """The largest rho^2 two quantities of this reliability could show: the disattenuation bound
    ``rho_AA * rho_BB`` (Spearman 1904). A measured rho^2 above it is noise in the reliabilities, not
    a real excess, and is reported as such rather than clipped silently."""
    if not (np.isfinite(rho_aa) and np.isfinite(rho_bb)):
        return np.nan
    return float(max(rho_aa, 0.0) * max(rho_bb, 0.0))


def cascade(transcript: pd.Series, ribosome: pd.Series, protein: pd.Series,
            reliabilities: dict, boot: int = 2000) -> pd.DataFrame:
    """The transcript -> ribosome -> protein decomposition, every step against its own ceiling.

    ``reliabilities`` maps ``"transcript"``, ``"translation"`` and ``"protein_abundance"`` to the
    between-study rho from :func:`reliability`. Each row carries the measured rho^2, its bootstrap
    interval, the ceiling, and the share of the EXPLAINABLE variance -- rho^2 divided by the ceiling,
    which is the only form of the number that can be compared between steps, because the three
    quantities are not measured equally well.
    """
    rt, rr, rp = (reliabilities.get(k, np.nan)
                  for k in ("transcript", "translation", "protein_abundance"))
    rows = [("Transcript to ribosome", step(transcript, ribosome, boot), ceiling(rt, rr)),
            ("Ribosome to protein", step(ribosome, protein, boot), ceiling(rr, rp)),
            ("Transcript to protein", step(transcript, protein, boot), ceiling(rt, rp)),
            ("Ribosome to protein, beyond transcript",
             partial_step(ribosome, protein, transcript, boot), ceiling(rr, rp))]
    out = []
    for name, s, c in rows:
        out.append({"step": name, **s, "ceiling_r2": c,
                    "explainable_pct": 100.0 * s["r2"] / c if (np.isfinite(c) and c > 0) else np.nan})
    return pd.DataFrame(out)


def residual_extremes(transcript: pd.Series, protein: pd.Series, names: pd.Series,
                      n: int = 8) -> pd.DataFrame:
    """The genes furthest from the transcript-protein trend, both ways.

    The residual is taken on RANKS (a monotone regression of protein rank on transcript rank), so it
    does not depend on either quantity's units or dynamic range -- the comparison that makes a raw
    transcript-protein scatter unreadable across studies. A positive residual is more protein than its
    transcript rank predicts (long-lived, or translationally favoured); a negative one is less
    (a candidate for regulated degradation).
    """
    j = pd.concat([transcript.rename("transcript"), protein.rename("protein")], axis=1).dropna()
    rt, rp = _rank(j.transcript.to_numpy(float)), _rank(j.protein.to_numpy(float))
    j["residual"] = rp - np.polyval(np.polyfit(rt, rp, 1), rt)
    j["transcript_rank"], j["protein_rank"] = rt, rp
    j["gene_name"] = names.reindex(j.index)
    j = j.sort_values("residual")
    return pd.concat([j.head(n).assign(side="less protein than transcript"),
                      j.tail(n).iloc[::-1].assign(side="more protein than transcript")])


# --------------------------------------------------------------------------- the blind spot
def bh(p) -> np.ndarray:
    """Benjamini-Hochberg q values."""
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    q = np.full(len(p), np.nan)
    v = p[ok]
    order = np.argsort(v)
    m = len(v)
    adj = np.minimum.accumulate((v[order] * m / np.arange(m, 0, -1))[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.clip(adj, 0, 1)
    q[ok] = out
    return q


def darkness_by_class(dark: pd.Index, classes: pd.Series, reference: str,
                      strata: pd.Series | None = None) -> pd.DataFrame:
    """Share of genes with no experimental measurement, per conservation class, against ``reference``.

    Each class is tested against the reference class with a two-sided Fisher exact test. ``strata``,
    when given, restricts the comparison to one stratum at a time -- used to ask whether a class is
    dark because of what it is, or only because it has been studied less.
    """
    rows = []
    for stratum in ([None] if strata is None else list(pd.unique(strata.dropna()))):
        sel = classes.index if stratum is None else classes.index[strata == stratum]
        cls = classes.reindex(sel).dropna()
        isdark = pd.Series(cls.index.isin(dark), index=cls.index)
        ref = cls == reference
        a_dark, a_lit = int(isdark[ref].sum()), int((~isdark[ref]).sum())
        for name in sorted(cls.unique()):
            m = cls == name
            d, l = int(isdark[m].sum()), int((~isdark[m]).sum())
            if name == reference:
                p = np.nan
            else:
                p = stats.fisher_exact([[d, l], [a_dark, a_lit]]).pvalue
            lo, hi = (stats.beta.ppf([0.025, 0.975], d + 0.5, l + 0.5) if d + l else (np.nan, np.nan))
            rows.append({"stratum": "all genes" if stratum is None else str(stratum),
                         "class": name, "genes": d + l, "dark": d,
                         "dark_pct": 100.0 * d / (d + l) if d + l else np.nan,
                         "dark_pct_lo": 100.0 * lo, "dark_pct_hi": 100.0 * hi, "p": p})
    out = pd.DataFrame(rows)
    out["q"] = bh(out.p)
    return out
