"""Figure 11: the corrected host-facing result, and a matched null for panel B.

Einar, 2026-12-03 (`figure_reconciliation.md`, W5). Two separate things.

**The withdrawn negative, and where the corrected one belongs.** The published "host-facing cannot
be predicted" result compared a CALIBRATION AUC (0.677, from a column named `auc_positive` that
holds `calibration_error(crossfit_correct(...))["auc"]`) against 0.653, the share of positives --
the chance level of an average precision, not of an AUC, whose chance level is 0.5. The
withdrawal is recorded in `inference_figures_2026_12_02/fig4_v18_legend.md`. The discrimination
AUC on the rebuilt label with secretion held constant is **0.751 [0.650, 0.839], P = 0.020**
(`hostfacing_ideas_2026_12_03/arm_summary.csv`). Figure 11 is the host-facing figure, it printed
no prediction at all, and it is where the corrected result belongs: panel G, with its chance line
where an AUC chance line goes, at 0.5, and the per-data-type bars beside it.

A check on the quantity, because the error being corrected was an error about which quantity a
column held: the per-type AUCs are also derived here from the stored precision-recall curves
(81 positives of 124), which fixes the ROC exactly. Derived against reported: RNA-seq 0.683 /
0.680, conservation 0.654 / 0.654, sequence and structure 0.629 / 0.630, all data 0.753 / 0.751.
They are discrimination AUCs.

**Panel B had no null.** It is a metric against a metric -- pN/pS against mean pLDDT, Spearman
-0.466 over 3,185 genes -- and a correlation that size is certain to be significant against rho =
0, which is not the question. The question is whether it survives the confounder that makes both
metrics noisy for the same genes: a short gene, or one with few synonymous sites, has both a
noisy pN/pS and (being short) a different pLDDT distribution. The null drawn here permutes pLDDT
WITHIN deciles of the synonymous-site count, 200 draws, so every permuted pairing keeps that
structure. The panel keeps its design; the token on it gains the null.

    OMP_NUM_THREADS=1 ~/anaconda3/envs/starplast/bin/python -I scripts/refresh_figure_11.py
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from parascape import figstyle as FS            # noqa: E402
import paper_refresh as PR                      # noqa: E402

IDEAS = "/media/carruthers/mnt2/parascape/hostfacing_ideas_2026_12_03"
HOSTFACING = "/media/carruthers/mnt2/parascape/hostfacing_2026_12_03"
ARM = "all data (published: views, embedding and spreading)"
VARIANT = "secretory"
SHORT = {"RNA-seq": "mRNA", "ribosome profiling": "translation",
         "protein abundance": "protein", "modifications": "modif.",
         "interaction partners": "interactions", "sequence and structure": "seq./struct.",
         "conservation": "conservation"}
DRAWS = 200


def roc_from_pr(g: pd.DataFrame, positives: int, negatives: int) -> float:
    """The ROC AUC a precision-recall curve fixes exactly, for the check on the quantity."""
    g = g.sort_values("threshold", ascending=False)
    rec, prec = g["recall"].to_numpy(float), g["precision"].to_numpy(float)
    tp = rec * positives
    with np.errstate(divide="ignore", invalid="ignore"):
        fp = np.where(prec > 0, tp * (1 - prec) / prec, 0.0)
    fpr, tpr = fp / negatives, rec
    o = np.argsort(fpr, kind="stable")
    fpr, tpr = np.r_[0, fpr[o], 1], np.r_[0, tpr[o], 1]
    return float(np.trapezoid(tpr, fpr))


def panel_g() -> None:
    arm = pd.read_csv(os.path.join(IDEAS, "arm_summary.csv")).set_index("arm")
    types = pd.read_csv(os.path.join(HOSTFACING, "data_type_recovery.csv"))
    t = types[types["variant"] == VARIANT].sort_values("auc_positive", ascending=False)
    a = arm.loc[ARM]
    n, pos = int(a["n"]), int(a["positives"])

    names = [SHORT.get(x, x) for x in t["data_type"]] + ["all data"]
    vals = list(t["auc_positive"]) + [float(a["auc"])]
    err = np.vstack([np.zeros(len(vals)), np.zeros(len(vals))])
    err[0, -1] = float(a["auc"]) - float(a["auc_lo"])
    err[1, -1] = float(a["auc_hi"]) - float(a["auc"])

    FS.use()
    fig, ax = FS.ref_bars(vals, names, highlight=["all data"], err=err,
                          ylabel="AUC, host-facing vs not")
    ax.axhline(0.5, color=FS.INK, lw=0.6, ls=(0, (1.5, 1.5)), label="chance")
    ax.set_ylim(0.4, 0.9)
    ax.text(0.02, 0.98, f"P = {float(a['p_value']):.3f}\nn = {n} ({pos} host-facing)",
            transform=ax.transAxes, ha="left", va="top", fontsize=FS.NOTE_PT, color=FS.INK)
    FS.legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.02))

    # The check on the quantity: the ROC the stored precision-recall curves fix exactly.
    checks = {}
    for path, col in ((os.path.join(HOSTFACING, "precision_recall_by_type.csv.gz"), "model"),
                      (os.path.join(HOSTFACING, "precision_recall.csv.gz"), "model")):
        pr = pd.read_csv(path)
        pr = pr[pr["variant"] == VARIANT]
        for m, g in pr.groupby(col):
            checks[m] = roc_from_pr(g, pos, n - pos)

    data = pd.DataFrame({"data_type": list(t["data_type"]) + ["all data"], "auc": vals,
                         "auc_lo": [np.nan] * len(t) + [float(a["auc_lo"])],
                         "auc_hi": [np.nan] * len(t) + [float(a["auc_hi"])],
                         "known_genes": list(t["known_genes"]) + [n],
                         "auc_derived_from_pr_curve":
                             [checks.get(x, np.nan) for x in t["data_type"]]
                             + [checks.get("all data", np.nan)]})
    stats = [
        {"statistic": "label", "value": f"host-facing, rebuilt ({VARIANT} variant)",
         "note": "81 published host-facing positives against 43 curated and gold negatives whose "
                 "published localisation stops short of the host; no hyperLOPIT markers on either "
                 "side, so secretion is held constant (Cramer V against the hyperLOPIT niche "
                 "0.60, against 0.87-0.89 for the easier variants)"},
        {"statistic": "AUC, all data", "value": float(a["auc"]),
         "note": f"[{a['auc_lo']:.3f}, {a['auc_hi']:.3f}], P = {a['p_value']:.3f} against 50 "
                 "permutations of the label among the labelled genes"},
        {"statistic": "chance AUC", "value": 0.5,
         "note": "the chance level of an AUC; 0.653, the share of positives, is the chance level "
                 "of an average precision and was the comparison the withdrawn negative made"},
        {"statistic": "average precision, all data", "value": float(a["average_precision"]),
         "note": f"chance {a['chance_rate']:.3f}"},
        {"statistic": "held-out FDR at the figures' cutoff", "value": 0.0772,
         "note": "[0.059, 0.100] on 185 calls; 0.194 [0.120, 0.300] on the 72 held-out calls "
                 "against a 0.347 no-knowledge reference (fdr_audit_2026_12_03)"},
        {"statistic": "withdrawn number", "value": 0.677,
         "note": "a calibration AUC read from a column named auc_positive and compared against "
                 "0.653; withdrawn 2026-12-03, superseded by the 0.751 above"},
        {"statistic": "release", "value": "0.0.14.0 plus the two feature families built after it",
         "note": "panels A to F of this figure read 0.0.13.1-hostslots"},
    ]
    for k, v in sorted(checks.items()):
        stats.append({"statistic": f"check, ROC from the precision-recall curve: {k}",
                      "value": round(v, 4),
                      "note": "derived here from the stored curve with 81 positives of 124"})
    PR.write_panel(11, "g", fig, data, pd.DataFrame(stats), sources=[
        f"{IDEAS}/arm_summary.csv\n  copied beside this note; written by\n"
        "  scripts/infer_bench/host_facing_signals_run.py.\n",
        f"{HOSTFACING}/data_type_recovery.csv\n  copied beside this note; written by\n"
        "  scripts/infer_bench/host_facing_rebuild.py through parascape.host_facing_label\n"
        "  and parascape.inference_findings.\n",
    ], source_files=[os.path.join(IDEAS, "arm_summary.csv"),
                     os.path.join(HOSTFACING, "data_type_recovery.csv")])
    print(data.to_string(index=False))


def panel_b() -> None:
    """Panel B redrawn exactly as it was, with the matched null its claim was missing."""
    folder = os.path.join(PR.figure_dir(11), "panel_b")
    d = pd.read_csv(os.path.join(folder, "data.csv")).set_index("gene_id")
    cols = pd.read_csv(os.path.join(folder, "source_data", "nodes__columns_used.csv"))
    syn = cols.set_index("gene_id")["snp_synonymous"].reindex(d.index)
    rho = spearmanr(d["ratio"], d["plddt"])

    # Matched null: pLDDT permuted WITHIN deciles of the synonymous-site count, which is what
    # makes a per-gene pN/pS noisy, so the permuted pairings keep that structure.
    strata = pd.qcut(syn.rank(method="first"), 10, labels=False)
    strata = strata.fillna(-1).to_numpy()
    plddt = d["plddt"].to_numpy(float)
    ratio = d["ratio"].to_numpy(float)
    rng = np.random.default_rng(0)
    null = []
    for _ in range(DRAWS):
        p = plddt.copy()
        for s in np.unique(strata):
            m = strata == s
            p[m] = rng.permutation(p[m])
        null.append(spearmanr(ratio, p).statistic)
    null = np.asarray(null, float)
    nm, ns = float(null.mean()), float(null.std(ddof=1))
    p_emp = (1 + int((null <= rho.statistic).sum())) / (DRAWS + 1)
    print(f"  panel b: rho {rho.statistic:.3f}, matched null {nm:+.3f} +/- {ns:.3f}, "
          f"p <= {p_emp:.4f}")

    isdg = d["dense_granule"].to_numpy(bool)
    FS.use()
    fig, ax = FS.square_figure()
    ax.plot(d.loc[~isdg, "plddt"], d.loc[~isdg, "ratio"], "o", color=FS.CONTROL, ms=1.2,
            alpha=0.3, lw=0, rasterized=True, label="other genes (ref.)")
    ax.plot(d.loc[isdg, "plddt"], d.loc[isdg, "ratio"], "o", color=FS.ACCENT, ms=2.2, alpha=0.8,
            lw=0, label="dense granules")
    ax.plot([], [], " ", label=f"Spearman $\\rho$ = {rho.statistic:.2f}")
    ax.plot([], [], " ", label=f"matched null {nm:+.2f} $\\pm$ {ns:.2f}")
    ax.set_yscale("log")
    ax.set_yticks([0.1, 1, 10])
    ax.set_yticklabels(["0.1", "1", "10"])
    ax.minorticks_off()
    ax.set_xlabel("AlphaFold DB mean pLDDT")
    ax.set_ylabel("pN/pS")
    FS.legend(ax, loc="upper left", bbox_to_anchor=(1.02, 1.0))

    stats = pd.DataFrame([
        {"statistic": "Spearman rho", "value": float(rho.statistic), "note": ""},
        {"statistic": "p", "value": float(rho.pvalue), "note": "against rho = 0"},
        {"statistic": "genes", "value": int(len(d)), "note": ""},
        {"statistic": "matched null, mean", "value": nm,
         "note": f"{DRAWS} permutations of mean pLDDT within deciles of the synonymous-site "
                 "count, which is what a per-gene pN/pS is noisy in"},
        {"statistic": "matched null, SD", "value": ns, "note": ""},
        {"statistic": "p against the matched null", "value": p_emp,
         "note": f"empirical, floor 1/{DRAWS + 1}"},
        {"statistic": "measurement", "value": "pN/pS from the read-level SNP table",
         "note": "a per-lineage divergence now exists for 7,474 of 8,140 genes "
                 "(parascape/strain_divergence.py, ME49 against its syntenic counterparts in GT1 "
                 "and VEG, Nei-Gojobori); its Spearman correlation with the per-kb SNP rate this "
                 "panel uses is 0.616, so it is a related measurement, not the same one. Panels A "
                 "and B are NOT redrawn on it here: that is a re-sourcing, not a correction"},
        {"statistic": "release", "value": PR.RELEASE, "note": "nodes.parquet of that release"},
    ])
    PR.write_panel(11, "b", fig, d, stats, sources=[
        f"/media/carruthers/mnt1/parascape_data/data-{PR.RELEASE}/nodes.parquet\n"
        "  on disk at the path above (workstation 'carruthers');\n"
        "  the columns used are in nodes__columns_used.csv beside this note.\n",
    ], source_files=[os.path.join(folder, "source_data", f) for f in
                     ("by_class.tsv", "per_gene.tsv", "nodes__columns_used.csv", "summary.json")])


def main() -> None:
    panel_b()
    panel_g()
    PR.add_panel(11, "g")
    PR.compose(11)


if __name__ == "__main__":
    main()
