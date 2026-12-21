"""Expression data as clustering views: QC, filters and four representations (Einar, 2026-11-30).

"Normalise to control or use samples as is?" The verified RNA-seq runs of the snapshot (salmon, the
competitive ME49 + host build, parasite genes only) are turned into gene x column views in four ways,
benchmarked in `scripts/infer_bench/cluster_all_normalisation.py`:

  (a) samples      log2(TPM + 1) of every run that passes QC, as is (no collapsing, no study weight);
  (a2) conditions  replicate runs collapsed to condition means, every study weighted equally;
  (b) centred      condition means with each gene z-scored within its study (study identity removed);
  (c) contrasts    log2 fold change of each condition against its study control (curated in
                   contrast_reference_decisions.tsv, else the runs sample_design.tsv labels control);
  (d) b + c        as two separate views.
  (m) median/MAD   Brieflow-style robust z-scores within each study: against the median and MAD of the
                   control runs, else of all the study's runs (`median_mad`; Infer benchmark E22).

QC, every threshold shown by a panel of the normalisation figure:
  * run: parasite-assigned reads >= MIN_PARASITE_READS; correlation with the other replicates of its
    condition (Spearman over expressed genes) >= MIN_REPLICATE_R where the condition has replicates;
  * study: >= MIN_STUDY_RUNS passing runs (and >= 2 conditions for centring or contrasts);
  * gene (item 124: every gene is kept and carries its n, `gene_stats`; these thresholds only decide the
    clustering INPUT, are parameters of `gene_filter` / `build` / `cluster_all`, and `filter_report` counts
    what each keeps): expressed (TPM >= 1) in >= MIN_GENE_STUDIES studies (and >= MIN_GENE_RUNS runs, off by
    default), measured in most columns, and not
    flat (standard deviation across columns above the 5th percentile of genes). Optionally (item 122,
    `specific_tau`) a gene either rule drops is kept when it is expressed somewhere and strongly
    condition-specific (tau specificity index over the condition means >= the threshold). With 133 studies
    the study rule drops almost nothing; the flatness rule is what drops a gene switched on in a handful
    of the ~750 conditions (its spread over all conditions is small).

On / off (item 122): `presence` turns the condition means into a presence / absence view: detected
(condition mean TPM >= 1) yes / no, centred within each study, so a gene on in every condition of a study
(or off in all) carries nothing there and a gene switched on in some conditions only stands out. Every gene
of the runs, not only the filtered ones; the view never decides which genes are clustered
(`cluster_all.ADDON_VIEWS`).

Equal study weight: within one view, the columns of a study are scaled by 1/sqrt(columns of the study)
after z-scoring, so a study of 40 conditions counts as much as one of 2.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

MIN_PARASITE_READS = 1_000_000
MIN_REPLICATE_R = 0.8
MIN_STUDY_RUNS = 3
MIN_GENE_STUDIES = 3
#: Item 124: a gene must be expressed (TPM >= 1) in at least this many passing runs; 0 = no runs rule (the
#: default: the study rule already implies >= MIN_GENE_STUDIES runs).
MIN_GENE_RUNS = 0
#: Item 122: keep a gene the study or flatness rule drops when it is expressed in at least one study and its
#: tau over the condition means is at least this (None: off, the filter as before; chosen on development genes by
#: scripts/infer_bench/on_off_genes.py).
SPECIFIC_TAU = None
EXPRESSED_TPM = 1.0
FLAT_QUANTILE = 0.05
QUANTIFIER, REFERENCE = "salmon", "ME49_host"
CONTROL_WORDS = ("control", "wt", "wild type", "wildtype", "parental", "untreated", "mock", "dmso", "vehicle",
                 "uninfected", "non treated", "untreat", "unstress", "-aux", "0h", "etoh", "bystander")


def default_root() -> str:
    """The rnaseq folder of the installed data release."""
    from . import expression_contrast as X
    return X.NAS


# ------------------------------------------------------------------------------------------- loading
def condition_key(label: str) -> str:
    """A condition label with its replicate number removed ("KO_stress_24h_array2" -> "KO_stress_24h"),
    so replicate runs are collapsed together."""
    import re
    x = str(label).strip()
    x = re.sub(r"(?i)[\s_\-.,]*(bio(logical)?[\s_\-]*)?(rep(licate)?|array|br|tr|run|#)[\s_\-]*\d+$", "", x)
    return x.strip() or str(label)


def load_runs(root: str | None = None, genes=None, log=None, reference: str = REFERENCE):
    """All runs of the snapshot: (log2 TPM + 1 genes x runs, run table with QC numbers).

    `reference`: the quantification build (the Toxoplasma competitive build by default; "Pf3D7_host" for the
    Plasmodium snapshot). The run table: run, study, condition, read_count, parasite_reads, parasite_rate, host_share."""
    from . import expression_contrast as X
    root = root or default_root()
    log = log or (lambda *_a: None)
    have = X.available(root)
    have = have[(have.quantifier == QUANTIFIER) & ((have.reference == reference) | (have.convention == reference))]
    mats, runs = [], []
    for study, built in zip(have.study, have.reference):
        try:
            counts, tpm, _len, samples = X.load(study, QUANTIFIER, built, root)
        except Exception as error:                      # a study that does not load is reported, not fatal
            log(f"{study}: not loaded ({error})")
            continue
        tpm = tpm.groupby(level=0).sum()
        counts = counts.groupby(level=0).sum()
        if genes is not None:
            tpm = tpm.reindex(genes)
            counts = counts.reindex(genes)
        lt = np.log2(tpm.astype(float) + 1.0)
        lt.columns = [f"{study}|{c}" for c in lt.columns]
        mats.append(lt.astype(np.float32))
        s = samples.set_index("run_accession").reindex([c.split("|", 1)[1] for c in lt.columns])
        reads = pd.to_numeric(s.get("read_count"), errors="coerce").to_numpy(float)
        par = counts.sum(axis=0).reindex(s.index).to_numpy(float)
        runs.append(pd.DataFrame({"column": lt.columns, "run": s.index, "study": study,
                                  "condition": s.get("condition", pd.Series(index=s.index, dtype=object)).astype(str)
                                  .map(condition_key).to_numpy(),
                                  "read_count": reads, "parasite_reads": par,
                                  "parasite_rate": par / np.where(reads > 0, reads, np.nan),
                                  "host_share": pd.to_numeric(s.get("host_share"), errors="coerce").to_numpy(float)}))
    M = pd.concat(mats, axis=1)
    R = pd.concat(runs, ignore_index=True).set_index("column")
    return M, R


# ------------------------------------------------------------------------------------------- QC
def replicate_r(M: pd.DataFrame, R: pd.DataFrame) -> pd.Series:
    """Spearman correlation of each run with the mean of the other runs of its condition (NaN alone)."""
    out = pd.Series(np.nan, index=R.index)
    for (_s, _c), g in R.groupby(["study", "condition"]):
        cols = list(g.index)
        if len(cols) < 2:
            continue
        X = M[cols]
        expressed = (X > 1).any(axis=1)
        X = X[expressed].rank()
        for c in cols:
            others = X[[o for o in cols if o != c]].mean(axis=1)
            out[c] = float(np.corrcoef(X[c], others)[0, 1])
    return out


def qc(M: pd.DataFrame, R: pd.DataFrame, min_parasite_reads: float | None = None,
       min_replicate_r: float | None = None, min_study_runs: int | None = None) -> pd.DataFrame:
    """The run table with replicate correlation and pass / fail per rule; studies under `min_study_runs`
    passing runs fail. Nothing is dropped (item 125): every run keeps its numbers and flags, and the
    thresholds are parameters (None = MIN_PARASITE_READS, MIN_REPLICATE_R, MIN_STUDY_RUNS)."""
    min_parasite_reads = MIN_PARASITE_READS if min_parasite_reads is None else min_parasite_reads
    min_replicate_r = MIN_REPLICATE_R if min_replicate_r is None else min_replicate_r
    min_study_runs = MIN_STUDY_RUNS if min_study_runs is None else min_study_runs
    R = R.copy()
    R["replicate_r"] = replicate_r(M, R)
    R["pass_depth"] = R["parasite_reads"] >= min_parasite_reads
    R["pass_replicate"] = R["replicate_r"].isna() | (R["replicate_r"] >= min_replicate_r)
    ok = R["pass_depth"] & R["pass_replicate"]
    n = ok.groupby(R["study"]).transform("sum")
    R["pass_study"] = n >= min_study_runs
    R["pass"] = ok & R["pass_study"]
    return R


def condition_means(M: pd.DataFrame, R: pd.DataFrame) -> tuple:
    """Replicate runs collapsed to condition means: (genes x conditions, condition table)."""
    R = R[R["pass"]]
    cols, rows = [], []
    for (s, c), g in R.groupby(["study", "condition"], sort=False):
        cols.append(M[list(g.index)].mean(axis=1).rename(f"{s}|{c}"))
        # the RUNS, not only how many: without them nothing downstream can say which samples a
        # column is made of, so no per-run check (strain, species, mycoplasma, stage, duplicates)
        # can ever be carried to the column it belongs to (Einar 2026-12-21)
        rows.append({"column": f"{s}|{c}", "study": s, "condition": c, "runs": len(g),
                     "run_accessions": ";".join(str(x) for x in g["run"])})
    return pd.concat(cols, axis=1), pd.DataFrame(rows).set_index("column")


def tau(C: pd.DataFrame) -> pd.Series:
    """Tau specificity index per gene over the columns of C (log2 TPM + 1 condition means; Yanai et al. 2005):
    sum(1 - x / max) / (columns - 1), 0 = the same everywhere, 1 = in one condition only. NaN columns are
    left out; a gene never expressed (max 0) gets 0."""
    X = C.to_numpy(float)
    n = np.isfinite(X).sum(axis=1)
    mx = np.nanmax(np.where(np.isfinite(X), X, -np.inf), axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        t = np.nansum(1.0 - X / mx[:, None], axis=1) / (n - 1)
    t = np.where((mx > 0) & (n > 1), t, 0.0)
    return pd.Series(np.clip(t, 0.0, 1.0), index=C.index)


def gene_stats(C: pd.DataFrame, cond: pd.DataFrame, M: pd.DataFrame | None = None,
               R: pd.DataFrame | None = None) -> pd.DataFrame:
    """The n of every gene (item 124, Einar 2026-12-05: keep every gene and record its n).

    Per gene of the condition means `C` (log2 TPM + 1, `condition_means`): n_studies_expressed (studies with
    a condition mean TPM >= EXPRESSED_TPM), n_conditions_expressed, n_runs_expressed (passing runs of `M` / `R`
    with TPM >= EXPRESSED_TPM; NaN without the runs), n_conditions / n_studies (columns and studies measuring
    the gene), measured_share, sd (across the condition means) and tau (`tau`). Nothing is filtered here:
    `apply_thresholds` decides what the clustering input takes."""
    on = C >= np.log2(EXPRESSED_TPM + 1)
    out = pd.DataFrame({
        "n_studies_expressed": on.T.groupby(cond.loc[C.columns, "study"]).any().sum(axis=0).astype(int),
        "n_conditions_expressed": on.sum(axis=1).astype(int),
        "n_runs_expressed": np.nan,
        "n_conditions": C.notna().sum(axis=1).astype(int),
        "n_studies": C.notna().T.groupby(cond.loc[C.columns, "study"]).any().sum(axis=0).astype(int),
        "measured_share": C.notna().mean(axis=1), "sd": C.std(axis=1), "tau": tau(C)})
    if M is not None and R is not None:
        runs = R.index[R["pass"]] if "pass" in R else R.index
        out["n_runs_expressed"] = (M.reindex(index=C.index, columns=runs) >= np.log2(EXPRESSED_TPM + 1)) \
            .sum(axis=1).astype(int)
    out.index.name = "gene_id"
    return out


def thresholds(min_studies=None, min_runs=None, flat_quantile=None, specific_tau="default") -> dict:
    """The gene thresholds of the clustering input with the defaults filled in (None = the module default:
    MIN_GENE_STUDIES, MIN_GENE_RUNS, FLAT_QUANTILE, SPECIFIC_TAU). flat_quantile 0 turns the flatness rule
    off; min_runs 0 turns the runs rule off; specific_tau None turns the rescue off."""
    return {"min_studies": int(MIN_GENE_STUDIES if min_studies is None else min_studies),
            "min_runs": int(MIN_GENE_RUNS if min_runs is None else min_runs),
            "flat_quantile": float(FLAT_QUANTILE if flat_quantile is None else flat_quantile),
            "specific_tau": SPECIFIC_TAU if specific_tau == "default" else specific_tau}


def apply_thresholds(stats: pd.DataFrame, min_studies=None, min_runs=None, flat_quantile=None,
                     specific_tau="default") -> pd.DataFrame:
    """`stats` (`gene_stats`) with one pass column per rule, "specific" (rescued by tau) and "keep".

    Rules: pass_studies (n_studies_expressed >= min_studies), pass_runs (n_runs_expressed >= min_runs; 0 = off),
    pass_measured (measured in at least half the columns), pass_flat (sd above the flat_quantile quantile of
    sd over the genes of `stats`; 0 = off). A gene that fails is left out of the clustering INPUT only; its
    values and its n stay everywhere else."""
    t = thresholds(min_studies, min_runs, flat_quantile, specific_tau)
    out = stats.copy()
    out["pass_studies"] = out["n_studies_expressed"] >= t["min_studies"]
    if t["min_runs"] > 0:
        if out["n_runs_expressed"].isna().all():
            raise ValueError("min_runs needs the runs: gene_stats(C, cond, M, R)")
        out["pass_runs"] = out["n_runs_expressed"].fillna(0) >= t["min_runs"]
    else:
        out["pass_runs"] = True
    out["pass_measured"] = out["measured_share"] >= 0.5
    out["pass_flat"] = (out["sd"] > out["sd"].quantile(t["flat_quantile"])) if t["flat_quantile"] > 0 else True
    usual = out["pass_studies"] & out["pass_runs"] & out["pass_measured"] & out["pass_flat"]
    st = t["specific_tau"]
    out["specific"] = (~usual & out["pass_measured"] & (out["n_studies_expressed"] >= 1) & (out["tau"] >= st)) \
        if st is not None else False
    out["keep"] = usual | out["specific"]
    return out


def filter_report(gf: pd.DataFrame, **given) -> dict:
    """How many genes each threshold kept and removed (`apply_thresholds` / `gene_filter` output): genes, kept,
    removed, per rule the genes failing it (a gene can fail several), the genes rescued by tau, and the
    thresholds used (`given` as passed to `apply_thresholds`)."""
    rules = ("studies", "runs", "measured", "flat")
    return {"genes": int(len(gf)), "kept": int(gf["keep"].sum()), "removed": int((~gf["keep"]).sum()),
            "fail": {r: int((~gf[f"pass_{r}"].astype(bool)).sum()) for r in rules},
            "rescued_specific": int(gf["specific"].sum()), "thresholds": thresholds(**given)}


def gene_filter(C: pd.DataFrame, cond: pd.DataFrame, specific_tau: float | None = "default", min_studies=None,
                min_runs=None, flat_quantile=None, M: pd.DataFrame | None = None,
                R: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per gene: its n (`gene_stats`), the pass column of every rule and whether it is kept (`apply_thresholds`).

    Thresholds (None = default): `min_studies` (MIN_GENE_STUDIES), `min_runs` (MIN_GENE_RUNS, needs `M`, `R`),
    `flat_quantile` (FLAT_QUANTILE). `specific_tau` (default SPECIFIC_TAU; None off): also keep a gene that the
    study or flatness rule drops, when it is expressed in at least one study and its tau is at least this
    ("specific" says which genes it added). "studies_expressed" repeats n_studies_expressed (older readers)."""
    out = apply_thresholds(gene_stats(C, cond, M, R), min_studies, min_runs, flat_quantile, specific_tau)
    out["studies_expressed"] = out["n_studies_expressed"]
    return out


#: The n of every gene, saved with the expression snapshot (item 124): <rnaseq>/GENE_STATS_FILE, written by
#: scripts/build_gene_expression_n.py, read by the app and the site builders (`load_gene_stats`).
GENE_STATS_FILE = "gene_expression_n.tsv"
GENE_STATS_COLUMNS = ("n_studies_expressed", "n_runs_expressed", "n_conditions_expressed", "n_studies",
                      "n_conditions", "measured_share", "sd", "tau")


def snapshot_gene_stats(gene_ids=None, root: str | None = None, log=None) -> tuple:
    """(gene_stats of the snapshot runs after QC, reindexed to `gene_ids` when given, the C / cond / M / R used).

    A gene of `gene_ids` the runs never quantified gets 0 for every n and NaN for sd / tau: it is kept, with
    n = 0."""
    M, R = load_runs(root, genes=None, log=log)
    R = qc(M, R)
    C, cond = condition_means(M, R)
    st = gene_stats(C, cond, M, R)
    if gene_ids is not None:
        st = st.reindex(pd.Index(gene_ids).astype(str))
        for c in GENE_STATS_COLUMNS:
            if c.startswith("n_") or c == "measured_share":
                st[c] = st[c].fillna(0)
        st.index.name = "gene_id"
    return st, (C, cond, M, R)


def load_gene_stats(root: str | None = None) -> pd.DataFrame | None:
    """The saved n of every gene (`GENE_STATS_FILE` in the rnaseq folder), indexed by gene_id; None when the
    snapshot has none yet."""
    path = os.path.join(root or default_root(), GENE_STATS_FILE)
    try:
        st = pd.read_csv(path, sep="\t", dtype={"gene_id": str}).set_index("gene_id")
    except (OSError, ValueError):
        return None
    return st


def switch_view(D: pd.DataFrame, study: pd.Series) -> tuple:
    """(genes x columns, per-column scale) of a detected yes / no table centred within each study.

    `D`: genes x conditions, 1 detected, 0 not, NaN not measured; `study`: the study of each column. A study
    with one condition, and a column where no gene switches, carry nothing and are left out. Scale
    1/sqrt(columns of the study), as the other expression views, so every study counts the same."""
    D = D.astype(float)
    parts = []
    for s, cols in study.reindex(D.columns).groupby(study.reindex(D.columns)).groups.items():
        cols = list(cols)
        if len(cols) < 2:
            continue
        X = D[cols]
        parts.append(X.sub(X.mean(axis=1), axis=0))
    if not parts:
        return pd.DataFrame(index=D.index), np.zeros(0)
    P = pd.concat(parts, axis=1)
    P = P.loc[:, (P.abs() > 0).any(axis=0)]
    st = study.reindex(P.columns)
    return P, (1.0 / np.sqrt(st.map(st.value_counts()))).to_numpy(float)


def presence(C: pd.DataFrame, cond: pd.DataFrame) -> tuple:
    """(genes x conditions, scale): RNA-seq presence / absence, detected = condition mean TPM >= EXPRESSED_TPM,
    centred within each study (`switch_view`). Every gene of C (the filter is not applied)."""
    D = (C >= np.log2(EXPRESSED_TPM + 1)).astype(float).where(C.notna())
    return switch_view(D, cond["study"])


# ------------------------------------------------------------------------------------------- controls
def control_columns(cond: pd.DataFrame, decisions: pd.DataFrame | None = None, design: pd.DataFrame | None = None) -> dict:
    """{study: [control condition columns]} from the curated reference decisions, else the design labels,
    else the words in CONTROL_WORDS. A study with no recognisable control has no contrasts."""
    out = {}
    for study, g in cond.groupby("study"):
        names = g["condition"].astype(str).str.lower()
        hit = pd.Series(False, index=g.index)
        if decisions is not None:
            refs = [r for r in decisions.loc[decisions["study"] == study, "reference"].dropna().astype(str).str.lower()
                    if r and r not in ("unstated", "nan")]
            # Exact names first: a reference such as "ckd" is also the prefix of every treated condition
            # ("ckd_iaa"), and a substring match would call the whole study control.
            for ref in refs:
                hit |= names.str.strip() == ref.strip()
            if not hit.any():
                for ref in refs:
                    hit |= names.str.contains(ref, regex=False)
        if not hit.any() and design is not None:
            d = design[(design["study"] == study) & design["control_role"].astype(str).str.startswith("control")]
            labels = set(d.get("condition_group", pd.Series(dtype=str)).astype(str).str.lower())
            hit |= names.isin(labels)
        if not hit.any():
            for w in CONTROL_WORDS:
                hit |= names.str.fullmatch(rf".*\b{w}\b.*") if w.isalnum() else names.str.contains(w, regex=False)
        if hit.any() and not hit.all():
            out[study] = list(g.index[hit])
    return out


def _tokens(name: str) -> set:
    import re
    return {t for t in re.split(r"[^a-z0-9]+", str(name).lower()) if t}


def matched_control(column: str, controls: list, cond: pd.DataFrame) -> list:
    """The control conditions that share the most name tokens with this condition (KO_stress_24h ->
    KO_unstress_24h rather than every control of the study); all controls when none shares any."""
    mine = _tokens(cond.loc[column, "condition"])
    score = {c: len(mine & _tokens(cond.loc[c, "condition"])) for c in controls}
    best = max(score.values())
    return [c for c in controls if score[c] == best] if best > 0 else list(controls)


# ------------------------------------------------------------------------------------------- representations
def _study_scale(columns, cond: pd.DataFrame) -> np.ndarray:
    st = cond.loc[columns, "study"]
    return (1.0 / np.sqrt(st.map(st.value_counts()))).to_numpy(float)


def representations(M, R, cond_mat, cond, keep_genes, controls, extra=False, design=None,
                    log=None) -> dict:
    """{name: (genes x columns DataFrame, per-column scale or None)} for a, a2, b, c, m.

    `extra=True` adds the study-identity correction arms of `batch_methods` (quantile, ComBat,
    removeBatchEffect; Infer benchmark E23). They are opt-in because they cost minutes and because
    none of them is the default: representation b already shows that removing study identity
    completely costs held-out label recovery. `design` holds the covariate columns to protect
    (`batch_methods.design_from_samples`); without it the design-aware arms fall back to design-free,
    which is the arm that removes the biology.
    """
    genes = keep_genes
    out = {}
    runs = R.index[R["pass"]]
    out["a"] = (M.loc[genes, runs], None)
    C = cond_mat.loc[genes]
    out["a2"] = (C, _study_scale(C.columns, cond))
    multi = cond.groupby("study").size()
    multi = multi[multi >= 2].index
    cols = cond.index[cond["study"].isin(multi)]
    B = []
    for s, g in cond.loc[cols].groupby("study"):
        X = C[list(g.index)]
        sd = X.std(axis=1).replace(0, np.nan)
        B.append(X.sub(X.mean(axis=1), axis=0).div(sd, axis=0))
    Bm = pd.concat(B, axis=1)
    out["b"] = (Bm, _study_scale(Bm.columns, cond))
    F = []
    for s, ctrl in controls.items():
        for c in cond.index[cond["study"] == s]:
            if c in ctrl:
                continue
            F.append((C[c] - C[matched_control(c, ctrl, cond)].mean(axis=1)).rename(c))
    Fm = pd.concat(F, axis=1)
    out["c"] = (Fm, _study_scale(Fm.columns, cond))
    out["m"] = median_mad(M, R, cond_mat, cond, keep_genes, controls)
    if extra:
        from . import batch_methods as BM
        if design is None:
            design = pd.DataFrame(index=cond.index)
        out.update(BM.extra_representations(C, cond, design, _study_scale(C.columns, cond), log=log))
    return out


#: Brieflow-style robust normalisation (Infer benchmark E22): MAD floor in log2(TPM + 1) units, and the
#: share of a study's gene MADs below which a gene's own MAD is raised (so near-constant genes do not
#: explode), and the clip of the resulting robust z-scores.
MAD_FLOOR = 0.1
MAD_FLOOR_QUANTILE = 0.25
MAD_CLIP = 10.0


def median_mad(M, R, cond_mat, cond, keep_genes, controls) -> tuple:
    """(m) robust z-scores per feature column within each study, Brieflow-style.

    For a study with a curated control: each non-control condition mean minus the median of the control
    RUNS, divided by the MAD of the control runs (per gene). For a study without one: each condition mean
    minus the median of all the study's runs, divided by their MAD. MAD x 1.4826 (normal-consistent),
    floored at max(MAD_FLOOR, the study's MAD_FLOOR_QUANTILE quantile of gene MADs), z clipped at
    +/- MAD_CLIP. Studies with fewer than two passing runs are left out."""
    genes = keep_genes
    R = R[R["pass"]]
    run_cond = R["study"].astype(str) + "|" + R["condition"].astype(str)
    out = []
    for s, g in cond.groupby("study"):
        runs = R.index[R["study"] == s]
        if len(runs) < 2:
            continue
        ctrl = controls.get(s, [])
        ref = runs[run_cond.loc[runs].isin(ctrl).to_numpy()] if ctrl else runs
        if len(ref) == 0:
            ref = runs
        X = M.loc[genes, list(ref)].to_numpy(float)
        med = np.nanmedian(X, axis=1)
        mad = 1.4826 * np.nanmedian(np.abs(X - med[:, None]), axis=1)
        pos = mad[np.isfinite(mad) & (mad > 0)]
        floor = max(MAD_FLOOR, float(np.quantile(pos, MAD_FLOOR_QUANTILE)) if len(pos) else MAD_FLOOR)
        mad = np.maximum(np.nan_to_num(mad, nan=floor), floor)
        cols = [c for c in g.index if c not in ctrl]
        Z = (cond_mat.loc[genes, cols].to_numpy(float) - med[:, None]) / mad[:, None]
        out.append(pd.DataFrame(np.clip(Z, -MAD_CLIP, MAD_CLIP), index=genes, columns=cols))
    Zm = pd.concat(out, axis=1)
    return Zm, _study_scale(Zm.columns, cond)


def study_variance(X: pd.DataFrame, cond_or_runs: pd.DataFrame) -> float:
    """Median over genes of the share of variance across columns explained by study (one-way R^2)."""
    st = cond_or_runs.loc[X.columns, "study"].to_numpy()
    A = X.to_numpy(float)
    ok = ~np.isnan(A)
    mean_all = np.nanmean(A, axis=1, keepdims=True)
    tot = np.nansum((A - mean_all) ** 2, axis=1)
    between = np.zeros(len(A))
    for s in np.unique(st):
        m = st == s
        sub = A[:, m]
        n = (~np.isnan(sub)).sum(axis=1)
        mu = np.nanmean(sub, axis=1) if m.sum() else 0
        between += n * (np.nan_to_num(mu) - mean_all[:, 0]) ** 2
    r2 = between / np.where(tot > 0, tot, np.nan)
    return float(np.nanmedian(r2))


def as_view(frame: pd.DataFrame, scale, gene_ids):
    """An ExtraView over the gene table order."""
    from .cluster_all import ExtraView
    X = frame.reindex(pd.Index(gene_ids).astype(str)).to_numpy(np.float32)
    return ExtraView(X, scale=None if scale is None else np.asarray(scale, float), fill=True)


def build(gene_ids, root: str | None = None, which=("b", "c"), log=None, specific_tau="default",
          min_studies=None, min_runs=None, flat_quantile=None, report: dict | None = None) -> dict:
    """The expression views for the app: {view name: ExtraView} for the chosen representations ("p": the
    presence / absence view, `presence`). `specific_tau`, `min_studies`, `min_runs`, `flat_quantile`: the gene
    thresholds of `gene_filter` (None = default). `report`: a dict filled with `filter_report` (how many genes
    each threshold kept and removed)."""
    log = log or (lambda *_a: None)
    root = root or default_root()
    M, R = load_runs(root, genes=None, log=log)
    R = qc(M, R)
    C, cond = condition_means(M, R)
    out = {}
    if "p" in which:
        out["rna_presence"] = as_view(*presence(C, cond), gene_ids)
    which = [k for k in which if k != "p"]
    if not which:
        return out
    gf = gene_filter(C, cond, specific_tau, min_studies, min_runs, flat_quantile, M, R)
    counts = filter_report(gf, min_studies=min_studies, min_runs=min_runs, flat_quantile=flat_quantile,
                           specific_tau=specific_tau)
    log(f"RNA-seq genes: {counts['kept']:,} of {counts['genes']:,} kept for clustering ({counts['fail']})")
    if report is not None:
        report.update(counts)
    dec = _read(os.path.join(os.path.dirname(root), "contrast_reference_decisions.tsv"))
    des = _read(os.path.join(root, "sample_design.tsv"))
    reps = representations(M, R, C, cond, gf.index[gf["keep"]], control_columns(cond, dec, des))
    names = {"a": "rna_samples", "a2": "rna_conditions", "b": "rna_centred", "c": "rna_contrasts",
             "m": "rna_median_mad"}
    return {**{names[k]: as_view(reps[k][0], reps[k][1], gene_ids) for k in which}, **out}


def _read(path):
    try:
        return pd.read_csv(path, sep="\t")
    except (OSError, ValueError):
        return None
