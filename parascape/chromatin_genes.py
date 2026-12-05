"""Per-gene chromatin columns from the ATAC-seq and ChIP-seq pipeline (instruction 104).

`scripts/chromatin/` aligns every public ATAC/ChIP study to ME49, calls peaks and writes, per study, the
promoter signal of every gene (strand-aware TSS-1000..TSS+200, log2 of fragments per million + 1). This
module turns those per-study tables into node columns:

- `atac_promoter_<study>[_<line>]`: promoter accessibility, mean over the replicates of one unperturbed arm;
- `histone_<mark>_<study>`: promoter signal of one histone mark, mean over its unperturbed replicates
  (log2 IP over input when the study has an input, otherwise log2 CPM, and then FLAGGED `no_input`).

Only unperturbed arms are read (untreated, minus-auxin, parental): a depleted arm answers a different
question and would need its own slot. Factor ChIP (AP2, MORC, HDAC3, ...), histone variants and samples whose
description is missing are listed in `chromatin_samples.tsv` with the reason they were left out.

## Positive control, per column

Each column is correlated (Spearman) with tachyzoite expression (`expr_tachy`) over the same genes; all arms
are tachyzoites in culture, so the conditions match. The sign is fixed BEFORE looking, from the mark:
active marks and accessibility must correlate positively, repressive marks must not. Against two nulls: the
expression labels shuffled across genes (1000 permutations) and the same reads counted in random windows of
the same width (computed by the pipeline). `status`:

- `pass`: expected sign and |rho| >= `MIN_ABS_RHO`;
- `weak`: expected sign but |rho| < `MIN_ABS_RHO` (kept, flagged);
- `fail`: the opposite sign (left out of the default node table, kept in the control table and, item 125,
  in the full table `TABLE_ALL`);
- `unsigned`: no a priori sign exists for the mark (kept, flagged).

## Retain everything, filter on use (item 125)

The build keeps every value: `TABLE_ALL` has every built column whatever its status, and `SAMPLE_TABLE` has the
promoter signal of EVERY non-input sample (perturbed arms, factor ChIP, histone variants, samples without a
description included), one column per sample, with the reason it is not a default column in `SAMPLES_TSV`.
`labels(statuses=...)` chooses the columns at use; the default (`KEPT`) is the shipped node table `TABLE`.

Everything the app, the registry and the development figure need comes from here: `labels` (node columns),
`columns` (names for the registry), `control_table` (the controls) and `column_control` (the one function that
computes a control, used by the build and by the test that re-derives the shipped numbers).
"""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "chromatin_genes")
TABLE = "chromatin_promoter.parquet"              # the default columns (status in KEPT)
TABLE_ALL = "chromatin_promoter_all.parquet"      # every built column, whatever its control status (item 125)
SAMPLE_TABLE = "chromatin_sample_promoter.parquet"  # every non-input sample, one column each (item 125)
COLUMNS_TSV = "chromatin_columns.tsv"
SAMPLES_TSV = "chromatin_samples.tsv"
OMICS_CHROMATIN = "/nas_mnt/carruthers/Einar/parascape_omics/chromatin"

MIN_ABS_RHO = 0.10
N_PERM = 1000
KEPT = ("pass", "weak", "unsigned")

#: Expected sign of the correlation with expression, fixed from the mark before any data were read.
ACTIVE = {"atac", "h3k4me3", "h3k4me1", "h3k9ac", "h3k14ac", "h3k27ac", "h4k31ac", "h4k5ack8ack12ack16ac"}
REPRESSIVE = {"h3k9me3", "h3k27me3", "h4k20me3"}
MARK_RE = re.compile(r"H[234][AB]?K\d+(?:me[123]|ac)(?:K\d+ac)*", re.I)
PERTURBED_RE = re.compile(r"\+\s*IAA|[_ ]IAA(?!\w)|(?<=[A-Za-z0-9])-IAA(?![A-Za-z0-9])|IAA\d+h|PruKo|\bKO\b|knock-?out|\+\s*(rapa|ATc)", re.I)


def expected_sign(mark: str) -> int:
    """+1 active, -1 repressive, 0 when no a priori sign exists."""
    return 1 if mark in ACTIVE else -1 if mark in REPRESSIVE else 0


# --------------------------------------------------------------------------- the design
def _description(row) -> str:
    t = str(row["sample_title"])
    return str(row["label"]) if t in ("", "nan", "missing") else t


def _group_key(title: str) -> str:
    t = re.sub(r"(?i)[\s_\-]*(replicate|rep|repeat)[\s_]*\d+", "", title)
    return re.sub(r"[\s_\-]*\d+\s*$", "", t).strip(" _-")


def _slug(text: str) -> str:
    t = re.sub(r"(?i)atac[\s_-]*seq|\[.*?\]|\bUT\b|[-+]IAA|\bIAA\b", " ", text)
    return re.sub(r"[^a-z0-9]+", "_", t.lower()).strip("_")


def classify(runs: pd.DataFrame) -> pd.DataFrame:
    """One row per sample of a study: what it is, and whether (and why not) it becomes a column."""
    s = runs.drop_duplicates("sample").copy()
    out = []
    for _, r in s.iterrows():
        desc = _description(r)
        d = {"sample": r["sample"], "label": r["label"], "description": desc, "assay": r["assay"],
             "role": r["role"], "has_input": isinstance(r.get("control"), str) and bool(r.get("control")),
             "mark": "", "group": "", "include": False, "why": ""}
        if r["role"] == "control":
            d["why"] = "input / control sample"
        elif desc == "missing":
            d["why"] = "no sample description deposited"
        elif re.search(r"(?i)no[_ ]FR\b", desc):
            d["why"] = "no-fixation variant of the protocol (not comparable)"
        elif PERTURBED_RE.search(desc):
            d["why"] = "perturbed arm (depleted, knocked out or treated)"
        elif r["assay"] == "atac":
            d.update(mark="atac", group=_group_key(desc), include=True)
        else:
            m = MARK_RE.search(desc)
            if m:
                d.update(mark=m.group(0).lower(), group=m.group(0).lower(), include=True)
            elif re.search(r"(?i)H2A|H2B|H3_3|H3\.3|CenH3", desc):
                d["why"] = "histone variant, no a priori sign"
            else:
                d["why"] = "factor occupancy (not a histone mark), no a priori sign"
        out.append(d)
    return pd.DataFrame(out)


def column_name(study: str, mark: str, group: str, n_groups: int) -> str:
    """Node column of one study and mark; an ATAC study with several unperturbed arms adds the arm as suffix."""
    study = study.lower()
    if mark == "atac":
        return f"atac_promoter_{study}" + (f"_{_slug(group)}" if n_groups > 1 and _slug(group) else "")
    return f"histone_{mark}_{study}"


# --------------------------------------------------------------------------- the control
def column_control(values: pd.Series, expression: pd.Series, mark: str, shuffled: pd.Series | None = None,
                   seed: int = 1) -> dict:
    """The positive control of ONE column: Spearman with expression, against the two nulls, and its status."""
    from scipy import stats
    both = pd.concat([values, expression], axis=1, keys=["x", "e"]).dropna()
    x, e = both["x"].to_numpy(), both["e"].to_numpy()
    rho = float(stats.spearmanr(x, e).statistic)
    rx, re_ = stats.rankdata(x), stats.rankdata(e)
    rng = np.random.default_rng(seed)
    null = np.array([np.corrcoef(rx, rng.permutation(re_))[0, 1] for _ in range(N_PERM)])
    win = np.nan
    if shuffled is not None:
        w = pd.concat([shuffled, expression], axis=1, keys=["x", "e"]).dropna()
        win = float(stats.spearmanr(w["x"], w["e"]).statistic)
    order = np.argsort(e)
    k = max(1, len(e) // 10)
    sign = expected_sign(mark)
    if sign == 0:
        status = "unsigned"
    elif sign * rho >= MIN_ABS_RHO:
        status = "pass"
    elif sign * rho > 0:
        status = "weak"
    else:
        status = "fail"
    return {"n_genes": int(len(e)), "spearman_rho": round(rho, 4), "label_shuffle_mean": round(float(null.mean()), 4),
            "label_shuffle_sd": round(float(null.std()), 4), "shuffled_window_rho": round(win, 4),
            "top_minus_bottom_decile": round(float(x[order[-k:]].mean() - x[order[:k]].mean()), 3),
            "expected_sign": sign, "status": status}


# --------------------------------------------------------------------------- the shipped tables
def columns(root: str = HERE, kept_only: bool = True) -> tuple:
    """Node column names of the shipped table (the registry reads these)."""
    path = os.path.join(root, COLUMNS_TSV)
    if not os.path.exists(path):
        return ()
    t = pd.read_csv(path, sep="\t")
    return tuple(t.loc[t["status"].isin(KEPT), "column"]) if kept_only else tuple(t["column"])


def control_table(root: str = HERE) -> pd.DataFrame:
    """Every column built, with its positive control, flags and the studies it came from."""
    path = os.path.join(root, COLUMNS_TSV)
    return pd.read_csv(path, sep="\t") if os.path.exists(path) else pd.DataFrame()


def sample_values(root: str = HERE) -> pd.DataFrame:
    """Promoter signal of every non-input sample (genes x `<study>|<sample>`), including the ones no default
    column uses (perturbed arms, factor ChIP, variants); `sample_table` says what each is. Item 125."""
    path = os.path.join(root, SAMPLE_TABLE)
    return pd.read_parquet(path).set_index("gene_id") if os.path.exists(path) else pd.DataFrame()


def sample_table(root: str = HERE) -> pd.DataFrame:
    """Every sample of every finished study and why it was used or left out."""
    path = os.path.join(root, SAMPLES_TSV)
    return pd.read_csv(path, sep="\t") if os.path.exists(path) else pd.DataFrame()


def labels(base: str = "", log=print, resolve=None, root: str = HERE, statuses=KEPT,
           no_input: bool = True) -> pd.DataFrame:
    """Per-gene node columns, indexed by gene id: the columns whose control status is in `statuses` (default
    `KEPT`: pass, weak, unsigned = the shipped table) and, with `no_input=False`, only histone columns that had
    an input to divide by. The choice is made here, at use (item 125), from the full table."""
    default = tuple(statuses) == tuple(KEPT) and no_input
    path = os.path.join(root, TABLE if default else TABLE_ALL)
    if not os.path.exists(path):
        log(f"chromatin columns: no table at {path}; columns left out")
        return pd.DataFrame()
    t = pd.read_parquet(path).set_index("gene_id")
    if not default:
        ctl = control_table(root)
        keep = ctl["status"].isin(tuple(statuses))
        if not no_input:
            keep &= ~ctl["no_input"].astype(bool)
        t = t[[c for c in ctl.loc[keep, "column"] if c in t.columns]]
    if resolve is not None:
        t.index = pd.Index([resolve(g) or g for g in t.index], name="gene_id")
        t = t[~t.index.duplicated()]
    log(f"chromatin columns: {t.shape[1]} columns, {int(t.notna().any(axis=1).sum()):,} genes")
    return t


def figure_data(root: str = HERE) -> pd.DataFrame:
    """The development figure's rows: one per built column, ordered by mark then study."""
    t = control_table(root)
    if t.empty:
        return t
    t["kind"] = np.where(t["mark"] == "atac", "accessibility", "histone mark")
    return t.sort_values(["kind", "mark", "study"]).reset_index(drop=True)


# --------------------------------------------------------------------------- the build
def build(omics: str = OMICS_CHROMATIN, nodes_path: str | None = None, out: str = HERE, log=print,
          studies=None) -> pd.DataFrame:
    """Build every column from the finished studies under `omics` (only `studies` when given) and write the
    shipped tables to `out`: the default table, the full table and every sample's values (item 125)."""
    import glob
    if nodes_path is None:
        from . import paths
        nodes_path = os.path.join(paths.data_dir(), "nodes.parquet")
    expr = pd.read_parquet(nodes_path, columns=["gene_id", "expr_tachy"]).set_index("gene_id")["expr_tachy"].dropna()
    cols, ctl, samples, per_sample = {}, [], [], {}
    for done in sorted(glob.glob(os.path.join(omics, "PRJ*", "done.json"))):
        sd = os.path.dirname(done)
        study = os.path.basename(sd)
        if studies is not None and study not in studies:
            continue
        runs = pd.read_csv(os.path.join(sd, "runs.tsv"), sep="\t")
        design = classify(runs)
        design.insert(0, "study", study)
        sig = pd.read_csv(os.path.join(sd, "promoter_log2cpm.tsv"), sep="\t", index_col=0)
        ipc_path = os.path.join(sd, "promoter_log2_ip_over_control.tsv")
        ipc = pd.read_csv(ipc_path, sep="\t", index_col=0) if os.path.exists(ipc_path) else None
        shuf_path = os.path.join(sd, "shuffled_window_log2cpm.tsv")
        shuf = pd.read_csv(shuf_path, sep="\t", index_col=0) if os.path.exists(shuf_path) else None
        stats_path = os.path.join(sd, "run_stats.tsv")
        rs = pd.read_csv(stats_path, sep="\t") if os.path.exists(stats_path) else None
        design["column"] = ""
        for r in design[design["role"] != "control"].itertuples():
            n = f"{r.sample}_{r.label}"
            src = ipc if ipc is not None and n in ipc.columns else sig
            if n in src.columns:
                per_sample[f"{study}|{r.sample}"] = src[n]
        use = design[design["include"]]
        for (mark, group), g in use.groupby(["mark", "group"], sort=True):
            n_groups = use[use["mark"] == mark]["group"].nunique() if mark == "atac" else 1
            name = column_name(study, mark, group, n_groups)
            names = [f"{r.sample}_{r.label}" for r in g.itertuples()]
            have_ipc = ipc is not None and all(n in ipc.columns for n in names)
            src = ipc if have_ipc else sig
            vals = src[names].mean(axis=1)
            sw = shuf[names].mean(axis=1) if shuf is not None and all(n in shuf.columns for n in names) else None
            row = {"column": name, "study": study, "mark": mark, "group": group, "n_samples": len(names),
                   "samples": ";".join(g["sample"]),
                   "value": "log2 IP over input" if have_ipc else "log2 CPM + 1",
                   "no_input": bool(mark != "atac" and not have_ipc),
                   "alignment_rate_mean": round(float(rs[rs["sample"].isin(g["sample"])]["bowtie2_overall_alignment_rate"].mean()), 1)
                   if rs is not None else np.nan}
            row.update(column_control(vals, expr, mark, sw))
            ctl.append(row)
            cols[name] = vals
            design.loc[g.index, "column"] = name
        samples.append(design)
        log(f"{study}: {len(use)} samples used, {len(design) - len(use)} left out")
    ctl = pd.DataFrame(ctl)
    os.makedirs(out, exist_ok=True)
    ctl.to_csv(os.path.join(out, COLUMNS_TSV), sep="\t", index=False)
    pd.concat(samples).to_csv(os.path.join(out, SAMPLES_TSV), sep="\t", index=False)
    kept = [c for c in ctl["column"][ctl["status"].isin(KEPT)]]
    T = pd.DataFrame({c: cols[c] for c in kept}).astype("float32")
    T.index.name = "gene_id"
    T.reset_index().to_parquet(os.path.join(out, TABLE), index=False)
    A = pd.DataFrame({c: cols[c] for c in ctl["column"]}).astype("float32")
    A.index.name = "gene_id"
    A.reset_index().to_parquet(os.path.join(out, TABLE_ALL), index=False)
    P = pd.DataFrame(per_sample).astype("float32")
    P.index.name = "gene_id"
    P.reset_index().to_parquet(os.path.join(out, SAMPLE_TABLE), index=False)
    log(f"{len(ctl)} columns built, {len(kept)} kept ({ctl['status'].value_counts().to_dict()})")
    return ctl
