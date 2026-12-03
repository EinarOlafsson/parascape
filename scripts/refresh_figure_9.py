"""Figure 9, panel B: the uncertainty estimate was optimistic by about two and a half times.

Einar, 2026-12-03 (`figure_reconciliation.md`, W3). The figure claims *"ParaScape infers missing
labels with an uncertainty estimate"*, and panel B was the evidence for it: the vote share of the
predicted niche against observed accuracy on 1,773 held-out genes, from the layer-vote pipeline.

Two things are wrong with that as evidence.

* **It is one label class.** The reliability of the stated probability now exists over **6,803
  held-out genes and all eight label classes** (`tier1_2026_12_03`, `parascape.independent_checks`
  through `inference_findings.crossfit_correct`): expected calibration error **1.5 %** for the
  calibrated probability against **10.7 %** for the raw model score, Brier 0.163 against 0.198,
  AUC 0.839 against 0.786. Panel B was a weaker version of a measurement the paper now has.
* **The error rate it implies is too low.** Model FDR at certainty >= 0.8 is 5.4 %, but on the one
  class where an independent check has power (hyperLOPIT niche, checked against ToxoDB
  annotation), the annotation FDR is 13.6 % against a held-out 5.4 % -- the certainty is
  optimistic by 2.5x [1.6, 3.8]. Carried through, the honest FDR of the 3,397 calls at certainty
  >= 0.8 is **13.5 % [8.6, 20.5]**.

Panel B becomes those two measurements, side by side in the slot it already had: the reliability
diagram, and coverage and both FDRs against the certainty cutoff. Nothing else in the figure
moves, and the panel keeps its place in the layout.

Two things this panel deliberately does NOT draw, both recorded in its `stats.csv`:

* the EC class has **100 % route overlap** -- the label IS the ToxoDB field the check reads -- so
  its "0 errors of 26" is not evidence and must not appear as validation;
* host-facing certainty is not usable as a filter: **1 of 185 calls survives 0.9** (0.5 %).

    OMP_NUM_THREADS=1 ~/anaconda3/envs/starplast/bin/python -I scripts/refresh_figure_9.py
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from parascape import figstyle as FS            # noqa: E402
import paper_refresh as PR                      # noqa: E402

TIER1 = "/media/carruthers/mnt2/parascape/tier1_2026_12_03"
AUDIT = "/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03"
POOLED = "all classes pooled"


def main() -> None:
    rel = pd.read_csv(os.path.join(TIER1, "data", "check1_reliability.csv"))
    cal = pd.read_csv(os.path.join(TIER1, "data", "check1_calibration.csv"))
    cov = pd.read_csv(os.path.join(TIER1, "data", "check4_coverage.csv"))
    cut = pd.read_csv(os.path.join(AUDIT, "fdr_by_cutoff.csv"))
    R = rel[(rel["label"] == POOLED) & (rel["score"] != "shuffled labels")]
    K = cal[cal["label"] == POOLED].set_index("score")
    C = cov[cov["label"] == "all classes"].sort_values("cutoff")
    cut = cut.sort_values("cutoff")

    FS.use()
    # The slot panel B already holds, split in two: the reliability diagram and the cost of
    # certainty. Both are percentages, so neither axis has to be read against the other.
    w_mm, h_mm, gap_mm = 34.0, 34.0, 15.0
    left_mm, bottom_mm, top_mm, right_mm = 11.0, 11.0, 10.5, 2.0
    W = left_mm + w_mm + gap_mm + w_mm + right_mm
    H = bottom_mm + h_mm + top_mm
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))
    ax1 = fig.add_axes([left_mm / W, bottom_mm / H, w_mm / W, h_mm / H])
    ax2 = fig.add_axes([(left_mm + w_mm + gap_mm) / W, bottom_mm / H, w_mm / W, h_mm / H])

    ax1.plot([0, 100], [0, 100], color=FS.CONTROL, lw=0.5, ls=(0, (1.5, 1.5)), label="perfect")
    for score, colour in (("raw model score", FS.CONTROL), ("calibrated", FS.ACCENT)):
        s = R[R["score"] == score].sort_values("predicted")
        ax1.plot(s["predicted"] * 100, s["observed"] * 100, "-o", ms=2.5, lw=1.0, color=colour,
                 label=score.replace(" model score", " score"))
    ax1.set_xlabel("Stated chance of being right (%)")
    ax1.set_ylabel("Right (%)")
    ax1.set_xlim(0, 100)
    ax1.set_ylim(0, 100)
    ax1.set_xticks([0, 25, 50, 75, 100])
    ax1.set_yticks([0, 25, 50, 75, 100])
    ece_c, ece_r = K.loc["calibrated", "ece"] * 100, K.loc["raw model score", "ece"] * 100
    ax1.text(0.97, 0.03, f"ECE {ece_c:.1f} % / {ece_r:.1f} %\nn = {int(K.loc['calibrated', 'genes']):,}",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=FS.NOTE_PT, color=FS.INK)
    FS.legend(ax1, loc="upper left", bbox_to_anchor=(0.0, 1.02))

    ax2.plot(C["cutoff"], C["coverage"] * 100, "-o", ms=2.5, lw=1.0, color=FS.CONTROL,
             label="calls kept")
    ax2.plot(cut["cutoff"], cut["model_fdr"] * 100, "-o", ms=2.5, lw=1.0, color=FS.ACCENT_LIGHT,
             label="FDR, model")
    ax2.plot(cut["cutoff"], cut["corrected_fdr"] * 100, "-o", ms=2.5, lw=1.0, color=FS.ACCENT,
             label="FDR, corrected")
    ax2.fill_between(cut["cutoff"], cut["corrected_lo"] * 100, cut["corrected_hi"] * 100,
                     color=FS.ACCENT, alpha=0.2, lw=0)
    ax2.set_xlabel("Certainty cutoff")
    ax2.set_ylabel("Calls or errors (%)")
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 100)
    ax2.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax2.set_yticks([0, 25, 50, 75, 100])
    at8 = cut[cut["cutoff"] == 0.8].iloc[0]
    ax2.annotate(f"{at8['corrected_fdr'] * 100:.1f} % / {at8['model_fdr'] * 100:.1f} %",
                 xy=(0.8, at8["corrected_fdr"] * 100), xytext=(0.06, 48.0),
                 fontsize=FS.NOTE_PT, color=FS.INK,
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=FS.INK))
    FS.legend(ax2, loc="upper right", bbox_to_anchor=(1.0, 1.02))

    data = pd.concat([
        R.assign(panel="reliability")[["panel", "score", "bin", "genes", "predicted", "observed",
                                       "lo", "hi"]],
        C.assign(panel="coverage", score="calls kept")[["panel", "score", "cutoff", "calls",
                                                        "coverage"]],
        cut.assign(panel="fdr", score="model and corrected")[
            ["panel", "score", "cutoff", "calls", "model_fdr", "corrected_fdr", "corrected_lo",
             "corrected_hi"]],
    ], ignore_index=True)

    stats = [
        {"statistic": "reliability, held-out genes", "value": int(K.loc["calibrated", "genes"]),
         "note": "eight label classes pooled, each fold calibrated on the others "
                 "(inference_findings.crossfit_correct)"},
    ]
    for s in ("calibrated", "raw model score"):
        for k in ("ece", "brier", "auc", "mean_predicted", "observed"):
            stats.append({"statistic": f"{s}, {k}", "value": float(K.loc[s, k]), "note": ""})
    stats += [
        {"statistic": "calls at certainty >= 0.8", "value": int(at8["calls"]),
         "note": f"{C[C.cutoff == 0.8]['coverage'].iloc[0] * 100:.1f} % of all calls kept"},
        {"statistic": "FDR at certainty >= 0.8, model", "value": float(at8["model_fdr"]),
         "note": f"[{at8['model_lo']:.4f}, {at8['model_hi']:.4f}]"},
        {"statistic": "FDR at certainty >= 0.8, corrected", "value": float(at8["corrected_fdr"]),
         "note": f"[{at8['corrected_lo']:.4f}, {at8['corrected_hi']:.4f}]; the model FDR carried "
                 "through the 2.5x [1.6, 3.8] inflation measured on the hyperLOPIT niche class"},
        {"statistic": "classes an annotation FDR can be estimated for", "value": "1 of 8",
         "note": "hyperLOPIT niche: 17 contradicted of 125 checkable, 13.6 % [8.7, 20.7] against "
                 "a held-out 5.4 %"},
        {"statistic": "enzymatic function (EC class), route overlap", "value": "100 %",
         "note": "the label IS the ToxoDB EC field the check reads, so its 0 errors of 26 is not "
                 "evidence and is not drawn here as validation; KEGG 61 %, STRING-orthology 75 %, "
                 "CORUM 41 %; independent in kind for 3 of 8 classes"},
        {"statistic": "host-facing certainty is not usable as a filter", "value": "1 of 185",
         "note": "0.5 % of host-facing calls survive certainty 0.9"},
        {"statistic": "withdrawn panel", "value": "vote share against accuracy, 1,773 genes",
         "note": "the layer-vote calibration of one label class, superseded 2026-12-03 by the "
                 "pooled reliability diagram drawn here"},
        {"statistic": "release", "value": "0.0.14.0 plus the two feature families built after it",
         "note": "panels A, C and D of this figure read 0.0.13.1-hostslots"},
    ]

    PR.write_panel(9, "b", fig, data, pd.DataFrame(stats), sources=[
        f"{TIER1}/data/check1_reliability.csv, check1_calibration.csv, check4_coverage.csv\n"
        "  copied beside this note; written by scripts/infer_bench/tier1_checks.py through\n"
        "  parascape.independent_checks and parascape.inference_findings.\n",
        f"{AUDIT}/fdr_by_cutoff.csv\n  copied beside this note.\n",
    ], source_files=[os.path.join(TIER1, "data", f) for f in
                     ("check1_reliability.csv", "check1_calibration.csv", "check4_coverage.csv")]
       + [os.path.join(AUDIT, "fdr_by_cutoff.csv")])
    PR.compose(9)


if __name__ == "__main__":
    main()
