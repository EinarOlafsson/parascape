"""Study-identity normalisations that are NOT already absorbed by the clustering's own scaling.

Einar asked (2026-12-03) whether the 64.5 % of bulk RNA-seq variance carried by study identity can be
reduced by testing an array of normalisations and keeping whichever lowers it most. Two things have to
be said before any method is run, because they decide which methods are worth running at all.

**1. Per-sample scaling cannot do anything here.** `cluster_all.block` z-scores EVERY COLUMN ACROSS
GENES before the views are concatenated. A normalisation that multiplies or shifts a whole column --
housekeeping-gene scaling, upper quartile, DESeq median-of-ratios, edgeR TMM -- is therefore absorbed
exactly: for a column `x`, `block((x - a) / b) == block(x)` to the last bit (`test_batch_methods`).
Those methods are ruled out by construction, not by a benchmark. Quantile normalisation is NOT affine
and survives, so it is included.

**2. Lowest study variance is the wrong thing to optimise.** Study identity is confounded with the
biology: only 31 of 133 passing studies carry a matched internal control, so for the rest the stage,
strain or treatment contrast IS a between-study difference. Removing study identity completely removes
that biology with it. This is already measured -- `expression_views` representation b (z-score within
study) drives study variance to 3.6e-12 and scores WORST of four on held-out labels (F1 0.4388 against
0.4752 for the matched-control representation, Infer benchmark E22). So every method here reports study
variance AND held-out label recovery, and is chosen on the latter.

The methods:

  q     quantile normalisation across all condition columns (one shared distribution).
  qs    quantile normalisation within each study.
  cb0   ComBat, no covariates. The configuration that has to lose if (2) is right: with no design to
        protect, a study contributing one condition has its whole deviation from the grand mean called
        a batch effect.
  cbL   ComBat protecting parasite LINEAGE (type I / II / III, collapsed from 182 free-text strain
        strings; `lineage`). The fair test of a design-aware corrector on this corpus. Stage cannot be
        protected: it is recorded for 16.3 % of runs in 36 inconsistent strings, several of them
        host-side ("fetus", "trophozoite").
  rbe   limma removeBatchEffect: least squares, study coefficients dropped, the lineage design kept.

ComBat is the parametric empirical-Bayes form of Johnson, Li and Rabinovic (2007): per gene and study a
location `gamma` shrunk towards the study's mean effect and a scale `delta` shrunk towards an inverse-
gamma prior, so studies with few columns borrow strength instead of being over-fitted.
"""
from __future__ import annotations

import json
import re

import numpy as np
import pandas as pd

#: Free-text strain / genotype strings collapse to the three canonical lineages. Matched in order,
#: longest-standing lab lines first: an RH-derived conditional line (RH dKu80, AtTIR1) is type I, a
#: Prugniaud-derived one type II. A string matching nothing stays unknown and joins no design column.
LINEAGE_PATTERNS = (
    ("I", r"\brh\b|\bgt1\b|\bbk\b|dku80|d?ku80|rh-?dku80|\btir1\b|\bttir1\b"),
    ("II", r"\bme49\b|\bpru\b|prugniaud|\bpls\b|\bdeg\b|\bbeverley\b|\bptg\b"),
    ("III", r"\bveg\b|\bctg\b|\bm7741\b"),
)

#: An attribute key counts as naming the strain or the stage if it contains one of these.
STRAIN_KEYS = ("strain", "genotype")
STAGE_KEYS = ("stage", "life cycle", "lifecycle")


def lineage(strain: str | None) -> str | None:
    """"I", "II", "III" or None for a free-text strain or genotype string.

    None means "not named", which is NOT a fourth lineage: a design column must not be built for it,
    or every unannotated study is grouped together and the design protects a batch, not a biology.
    """
    if strain is None or not str(strain).strip():
        return None
    s = str(strain).lower()
    for name, pat in LINEAGE_PATTERNS:
        if re.search(pat, s):
            return name
    return None


def attribute(attributes_json, keys) -> str | None:
    """The first value in a sample's attribute JSON whose key names one of `keys`."""
    try:
        a = json.loads(attributes_json)
    except (TypeError, ValueError):
        return None
    if not isinstance(a, dict):
        return None
    for k, v in a.items():
        if any(t in str(k).lower() for t in keys):
            v = str(v).strip()
            if v and v.lower() not in ("na", "n/a", "none", "not applicable", "unknown", "not specified"):
                return v
    return None


def design_from_samples(design: pd.DataFrame, cond: pd.DataFrame,
                        runs: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per-condition lineage indicator columns, to be PROTECTED by a corrector.

    `design` is `sample_design.tsv` (one row per run), `cond` the condition table indexed as the
    expression columns are, and `runs` the QC'd run table whose index matches those columns'
    construction (`study|condition`) and whose `run` column holds the run accession.

    The join MUST go through the run accession. `runs["condition"]` is the submitted sample TITLE
    ("Pru_LPS"), not `sample_design`'s `condition_group`, so rebuilding the key from the design table
    matches almost nothing -- it placed 2.8 % of conditions where strain is named for 59.7 % of runs.

    A condition takes the lineage its runs agree on; runs that disagree or are unnamed leave it out.
    A missing lineage is NOT a fourth level: no column is built for it, because that would group every
    unannotated study together and the design would protect a batch rather than a biology.
    """
    if design is None or not len(design):
        return pd.DataFrame(index=cond.index)
    d = design.copy()
    acc = "run_accession" if "run_accession" in d else d.columns[0]
    d["_lineage"] = d.get("attributes_json", pd.Series(index=d.index, dtype=object)).map(
        lambda j: lineage(attribute(j, STRAIN_KEYS)))
    # A run accession can appear more than once: `sample_design` carries runs shared across studies
    # (`shared_across_studies`). Collapse per accession, and drop any accession whose rows disagree
    # rather than taking whichever sorted first.
    def _one(g):
        vals = set(g.dropna())
        return vals.pop() if len(vals) == 1 else None

    by_run = d.assign(_acc=d[acc].astype(str)).groupby("_acc")["_lineage"].apply(_one)

    if runs is not None and "run" in runs:
        # The key must REBUILD the expression column name, `study|condition` (see
        # `expression_views.condition_means`). The run table's own index is `study|run_accession`, so
        # grouping by it yields keys that match no column and an empty design.
        key = runs["study"].astype(str) + "|" + runs["condition"].astype(str)
        lin_run = pd.Series(by_run.reindex(runs["run"].astype(str)).to_numpy(), index=runs.index)
    else:                                          # fall back to the column key, kept for callers
        key = pd.Series(cond.index.astype(str), index=cond.index)
        lin_run = pd.Series(index=cond.index, dtype=object)
    per = {}
    for k, g in pd.DataFrame({"key": key, "lin": lin_run}).groupby("key"):
        vals = set(g["lin"].dropna())
        per[k] = vals.pop() if len(vals) == 1 else None
    lin = pd.Series([per.get(str(k)) for k in cond.index], index=cond.index, dtype=object)
    out = pd.DataFrame(index=cond.index)
    for name in ("I", "II", "III"):
        if (lin == name).sum() >= 2:
            out[f"lineage_{name}"] = (lin == name).astype(float)
    return out


# ------------------------------------------------------------------------------------------- quantile
def quantile_normalise(X: pd.DataFrame) -> pd.DataFrame:
    """Every column forced to the same distribution: the mean of the sorted columns, by rank.

    NaNs are ranked within the column's observed values and put back, so a column measuring fewer
    genes is not silently given the full distribution. Ties take the mean of their target values.
    """
    A = X.to_numpy(float)
    n, m = A.shape
    sorted_cols = np.full((n, m), np.nan)
    for j in range(m):
        col = A[:, j]
        ok = np.flatnonzero(~np.isnan(col))
        if len(ok) == 0:
            continue
        # interpolate each column's sorted values onto a common 0..1 grid so columns with different
        # numbers of measured genes contribute comparable quantiles to the reference.
        q = np.linspace(0.0, 1.0, n)
        src = np.linspace(0.0, 1.0, len(ok))
        sorted_cols[:, j] = np.interp(q, src, np.sort(col[ok]))
    ref = np.nanmean(sorted_cols, axis=1)
    out = np.full((n, m), np.nan)
    for j in range(m):
        col = A[:, j]
        ok = np.flatnonzero(~np.isnan(col))
        if len(ok) == 0:
            continue
        r = np.argsort(np.argsort(col[ok]))
        target = np.interp(np.linspace(0.0, 1.0, len(ok)), np.linspace(0.0, 1.0, n), ref)
        out[ok, j] = target[r]
    return pd.DataFrame(out, index=X.index, columns=X.columns)


def quantile_within_study(X: pd.DataFrame, cond: pd.DataFrame) -> pd.DataFrame:
    """`quantile_normalise` applied inside each study, the studies then left as they are."""
    st = cond.loc[X.columns, "study"].astype(str)
    parts = [quantile_normalise(X[list(g.index)]) for _s, g in st.to_frame("study").groupby("study")]
    return pd.concat(parts, axis=1).reindex(columns=X.columns)


# ------------------------------------------------------------------------------------------- ComBat
def _eb_priors(gamma_hat: np.ndarray, delta_hat: np.ndarray):
    """Hyperparameters of the ComBat priors: gamma ~ N(gamma_bar, tau2), delta2 ~ InvGamma(a, b)."""
    gamma_bar = np.nanmean(gamma_hat, axis=1)
    tau2 = np.nanvar(gamma_hat, axis=1, ddof=1)
    d = delta_hat[np.isfinite(delta_hat)]
    m = float(np.mean(d)) if len(d) else 1.0
    s2 = float(np.var(d, ddof=1)) if len(d) > 1 else 1.0
    s2 = s2 if s2 > 0 else 1.0
    a_prior = (2.0 * s2 + m ** 2) / s2
    b_prior = (m * s2 + m ** 3) / s2
    return gamma_bar, np.where(np.isfinite(tau2) & (tau2 > 0), tau2, 1.0), a_prior, b_prior


def _postmean(g_hat, g_bar, n, d_star, t2):
    return (t2 * n * g_hat + d_star * g_bar) / (t2 * n + d_star)


def _postvar(sum2, n, a, b):
    return (0.5 * sum2 + b) / (n / 2.0 + a - 1.0)


def combat(X: pd.DataFrame, batch: pd.Series, design: pd.DataFrame | None = None,
           iterations: int = 30, tol: float = 1e-4) -> pd.DataFrame:
    """Parametric ComBat (Johnson, Li and Rabinovic 2007), genes x columns.

    `batch` gives each column its study. `design` holds covariate columns to PRESERVE -- their effects
    are fitted alongside the batch effects and added back, so they are not removed as batch. A batch
    with one column gets a location adjustment only (its scale is not identifiable); that is the
    configuration that removes a single-condition study's whole biology, and it is why `cb0` is run as
    the control arm rather than as a candidate.
    """
    A = X.to_numpy(float)
    b = batch.loc[X.columns].astype(str).to_numpy()
    studies, code = np.unique(b, return_inverse=True)
    n_batch = len(studies)
    B = np.zeros((len(b), n_batch))
    B[np.arange(len(b)), code] = 1.0
    cov = None
    if design is not None and design.shape[1]:
        cov = design.reindex(X.columns).to_numpy(float)
        cov = np.nan_to_num(cov)
        keep = cov.std(axis=0) > 0
        cov = cov[:, keep] if keep.any() else None
    M = B if cov is None else np.hstack([B, cov])
    n_i = B.sum(axis=0)

    # grand mean and covariate effects, fitted with the batch means constrained to the sample mean
    coef, *_ = np.linalg.lstsq(M, np.nan_to_num(A, nan=0.0).T, rcond=None)
    coef = coef.T                                        # genes x (batches + covariates)
    grand = coef[:, :n_batch] @ (n_i / n_i.sum())
    stand = A - grand[:, None]
    if cov is not None:
        stand = stand - coef[:, n_batch:] @ cov.T
    var_pooled = np.nanvar(stand, axis=1, ddof=1)
    sd = np.sqrt(np.where(var_pooled > 0, var_pooled, np.nan))
    Z = stand / sd[:, None]

    gamma_hat = np.full((len(A), n_batch), np.nan)
    delta_hat = np.full((len(A), n_batch), np.nan)
    for i in range(n_batch):
        sub = Z[:, code == i]
        gamma_hat[:, i] = np.nanmean(sub, axis=1)
        if sub.shape[1] > 1:
            delta_hat[:, i] = np.nanvar(sub, axis=1, ddof=1)
    gamma_bar, tau2, a_prior, b_prior = _eb_priors(gamma_hat, delta_hat)

    gamma_star = np.full_like(gamma_hat, np.nan)
    delta_star = np.full_like(delta_hat, np.nan)
    for i in range(n_batch):
        sub = Z[:, code == i]
        n = np.isfinite(sub).sum(axis=1).astype(float)
        if sub.shape[1] <= 1:
            # location only: no scale is identifiable from a single column
            gamma_star[:, i] = _postmean(np.nan_to_num(gamma_hat[:, i]), gamma_bar, n,
                                         np.ones(len(A)), tau2)
            delta_star[:, i] = 1.0
            continue
        g_old = np.nan_to_num(gamma_hat[:, i])
        d_old = np.nan_to_num(delta_hat[:, i], nan=1.0)
        d_old = np.where(d_old > 0, d_old, 1.0)
        for _ in range(iterations):
            g_new = _postmean(np.nan_to_num(gamma_hat[:, i]), gamma_bar, n, d_old, tau2)
            sum2 = np.nansum((sub - g_new[:, None]) ** 2, axis=1)
            d_new = _postvar(sum2, n, a_prior, b_prior)
            d_new = np.where(d_new > 0, d_new, 1.0)
            if (np.nanmax(np.abs(g_new - g_old)) < tol
                    and np.nanmax(np.abs(d_new - d_old)) < tol):
                g_old, d_old = g_new, d_new
                break
            g_old, d_old = g_new, d_new
        gamma_star[:, i] = g_old
        delta_star[:, i] = d_old

    out = Z.copy()
    for i in range(n_batch):
        m = code == i
        out[:, m] = (Z[:, m] - gamma_star[:, i][:, None]) / np.sqrt(delta_star[:, i])[:, None]
    out = out * sd[:, None] + grand[:, None]
    if cov is not None:
        out = out + coef[:, n_batch:] @ cov.T
    return pd.DataFrame(out, index=X.index, columns=X.columns)


# ------------------------------------------------------------------- limma removeBatchEffect
def remove_batch_effect(X: pd.DataFrame, batch: pd.Series,
                        design: pd.DataFrame | None = None) -> pd.DataFrame:
    """limma's removeBatchEffect: least squares over [design, batch], the batch part subtracted.

    Unlike ComBat this touches the location only, shrinks nothing, and leaves the covariate effects in
    place by never subtracting their columns. With no design it is the plain per-study mean removal,
    i.e. a one-shot version of representation b.
    """
    A = X.to_numpy(float)
    b = batch.loc[X.columns].astype(str).to_numpy()
    studies, code = np.unique(b, return_inverse=True)
    B = np.zeros((len(b), len(studies)))
    B[np.arange(len(b)), code] = 1.0
    B = B[:, 1:]                                          # one study absorbed into the intercept
    cols = [np.ones((len(b), 1))]
    if design is not None and design.shape[1]:
        cov = np.nan_to_num(design.reindex(X.columns).to_numpy(float))
        keep = cov.std(axis=0) > 0
        if keep.any():
            cols.append(cov[:, keep])
    D = np.hstack(cols)
    M = np.hstack([D, B])
    Y = np.nan_to_num(A, nan=0.0)
    coef, *_ = np.linalg.lstsq(M, Y.T, rcond=None)
    beta_batch = coef[D.shape[1]:, :].T                   # genes x (batches - 1)
    out = A - beta_batch @ B.T
    return pd.DataFrame(out, index=X.index, columns=X.columns)


# ------------------------------------------------------------------------------- PCA study components
def study_component_r2(E: np.ndarray, batch: np.ndarray) -> np.ndarray:
    """Share of each embedding component's variance explained by study (one-way R^2).

    `E` is genes x components -- so this asks, for a GENE embedding, nothing about studies. It is used
    on the COLUMN side: pass the component loadings, not the scores. Kept separate so the caller must
    say which side it means.
    """
    out = np.zeros(E.shape[1])
    studies = np.unique(batch)
    for j in range(E.shape[1]):
        x = E[:, j]
        tot = np.nansum((x - np.nanmean(x)) ** 2)
        if tot <= 0:
            continue
        between = 0.0
        for s in studies:
            m = batch == s
            if not m.any():
                continue
            between += m.sum() * (np.nanmean(x[m]) - np.nanmean(x)) ** 2
        out[j] = between / tot
    return out


#: The arms this module adds to `expression_views.representations`, as
#: {key: (view name, description)}. Kept here so the benchmark, the views and the summary table all
#: read one list (`cb0` is a control arm, not a candidate: see the module docstring).
ARMS = {
    #: The arm that does nothing: the condition means as they come, with no study correction of any
    #: kind, so every other arm can be read as what its correction is worth (Einar 2026-12-19).
    "raw": ("rna_raw", "no correction"),
    "q": ("rna_quantile", "quantile normalised across all conditions"),
    "qs": ("rna_quantile_study", "quantile normalised within each study"),
    "cb0": ("rna_combat_nodesign", "ComBat, no covariates (control arm)"),
    "cbL": ("rna_combat_lineage", "ComBat protecting parasite lineage"),
    "rbeL": ("rna_rbe_lineage", "removeBatchEffect, lineage design kept"),
}


def extra_representations(base: pd.DataFrame, cond: pd.DataFrame, design: pd.DataFrame,
                          scale=None, log=None) -> dict:
    """{key: (frame, per-column scale)} for every arm in `ARMS`, built on the condition-mean geometry.

    `base` is genes x conditions condition means, `cond` their table, `design` the covariate columns to
    protect (`design_from_samples`). One implementation: the benchmark, the app views and the summary
    table all come through here.
    """
    log = log or (lambda *_a: None)
    out = {}
    log("no correction")
    out["raw"] = (base.copy(), scale)
    log("quantile across all conditions")
    out["q"] = (quantile_normalise(base), scale)
    log("quantile within study")
    out["qs"] = (quantile_within_study(base, cond), scale)
    log("ComBat, no design")
    out["cb0"] = (combat(base, cond["study"], None), scale)
    log("ComBat, lineage design")
    out["cbL"] = (combat(base, cond["study"], design), scale)
    log("removeBatchEffect, lineage design")
    out["rbeL"] = (remove_batch_effect(base, cond["study"], design), scale)
    return out


# ------------------------------------------------------------------- typical variation normalisation
#: Infer benchmark E24 (Einar 2026-12-14: "why not use the method used in Brieflow"). {key: ([views], text)};
#: an arm of two views is the TVN or median form of the current default (centred + vs control).
TVN_ARMS = {
    "tb": (["rna_tvn_centred"], "TVN, centred"),
    "tc": (["rna_tvn_contrasts"], "TVN, vs control"),
    "td": (["rna_tvn_centred", "rna_tvn_contrasts"], "TVN, centred + vs control"),
    "xd": (["rna_medrep_centred", "rna_medrep_contrasts"], "median of replicates, centred + vs control"),
}


def control_residuals(M: pd.DataFrame, R: pd.DataFrame, controls: dict, genes) -> pd.DataFrame:
    """Genes x control runs: each passing control run minus the mean of its own condition.

    The stand-in for the non-targeting cells of a pooled screen: what moves between runs that should be equal.
    Conditions with fewer than two passing runs say nothing about it and are left out; residuals are multiplied
    by sqrt(n / (n - 1)) so that small conditions do not look quieter than they are."""
    R = R[R["pass"]]
    key = R["study"].astype(str) + "|" + R["condition"].astype(str)
    out = []
    for c in sorted({c for cols in controls.values() for c in cols}):
        runs = list(R.index[key == c])
        if len(runs) < 2:
            continue
        X = M.loc[genes, runs]
        out.append(X.sub(X.mean(axis=1), axis=0) * np.sqrt(len(runs) / (len(runs) - 1)))
    return pd.concat(out, axis=1) if out else pd.DataFrame(index=genes)


def tvn(X: pd.DataFrame, resid: pd.DataFrame) -> pd.DataFrame:
    """Typical variation normalisation: shrink the gene axes along which control replicates vary.

    The covariance of `resid` (genes x control runs) is eigen-decomposed; an axis of variance v is multiplied by
    sqrt(m / (v + m)), m being the mean variance per gene. An axis no control moves along is unchanged, so the
    transform needs no choice of the number of axes although there are far fewer control runs than genes."""
    E = resid.reindex(X.index).fillna(0.0).to_numpy(float)
    if E.shape[1] == 0:
        return X.copy()
    U, s, _ = np.linalg.svd(E / np.sqrt(E.shape[1]), full_matrices=False)
    var = s ** 2
    m = var.sum() / len(X)
    if m <= 0:
        return X.copy()
    A = X.to_numpy(float)
    miss = ~np.isfinite(A)
    A = np.where(miss, 0.0, A)
    A = A - U @ ((1.0 - np.sqrt(m / (var + m)))[:, None] * (U.T @ A))
    A[miss] = np.nan
    return pd.DataFrame(A, index=X.index, columns=X.columns)


def tvn_representations(M, R, cond_mat, cond, keep_genes, controls, log=None) -> dict:
    """{view key: (frame, scale)} for the views of `TVN_ARMS`: centred and contrasts after TVN, and both built on
    the median instead of the mean of the replicate runs. Same genes, conditions and controls as the default."""
    from . import expression_views as EV
    log = log or (lambda *_a: None)
    resid = control_residuals(M, R, controls, keep_genes)
    log(f"TVN: {resid.shape[1]} control runs with a replicate, {len({c.split('|')[0] for c in resid})} studies")
    C = cond_mat.loc[keep_genes]
    centre = C.T.groupby(cond.loc[C.columns, "study"]).transform("mean").T
    T = tvn(C - centre, resid)
    P = R[R["pass"]]
    key = P["study"].astype(str) + "|" + P["condition"].astype(str)
    Cm = pd.DataFrame({c: M.loc[keep_genes, list(P.index[key == c])].median(axis=1) for c in C.columns})
    out = {}
    for name, mat in (("tvn", T), ("medrep", Cm)):
        reps = EV.representations(M, R, mat, cond, keep_genes, controls)
        out[f"rna_{name}_centred"], out[f"rna_{name}_contrasts"] = reps["b"], reps["c"]
    return out
