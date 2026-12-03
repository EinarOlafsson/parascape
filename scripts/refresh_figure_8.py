"""Figure 8, panel D and the figure's title: two of its three zeroes were never attempted.

Einar, 2026-12-03 (`figure_reconciliation.md`, W1 -- the most urgent of the six). The figure's
title read *"Function, mutant phenotype and host response are missing for most Toxoplasma genes,
and prediction does not fill them"*, and panel D was its evidence: enzyme class 0.0 % predicted,
mutant phenotype 0.0 %, host response 0.0 %.

The rule panel D's `stats.csv` stated was "best strategy where it beats the majority-class
baseline by > 5 points (Fig. 4)". Figure 4's benchmark
(`figure_4/panel_b/source_data/best_per_target.tsv`) has TWELVE TARGETS, and neither a
host-response target nor an EC target among them. Two of the three zeroes were therefore cells
nobody had attempted, printed as zeroes and then promoted into the figure's title.

What the predicted column says now, read from the label-call set and its FDR audit
(`fdr_audit_2026_12_03/fdr_by_label_class.csv`, release 0.0.14.0 plus the two feature families
built after it):

    location        hyperLOPIT niche 548 calls + compartment from papers 49    7.3 %
    enzyme (EC)     303 calls, held-out FDR 7.6 % [5.2, 11.0]                  3.7 %
    host response   185 calls, held-out FDR 7.7 % [5.9, 10.0]                  2.3 %
    phenotype       NOT ATTEMPTED in this call set -- its own mark, not a zero

Mutant phenotype is the one of the three that survives as a real negative, and it is not a zero
here: it is a cell this call set never attempted. The zero belongs to figure 4, where it WAS
attempted (`screen_*_phenotype`, five targets, every one of them at or below its majority-class
baseline), and to figure 6 panel F, where held-out prediction of the phenotype score reaches 0.31
in IFN-gamma macrophages and 0.26 in brain against 0.88 in fibroblasts.

    OMP_NUM_THREADS=1 ~/anaconda3/envs/starplast/bin/python -I scripts/refresh_figure_8.py
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from parascape import figstyle as FS            # noqa: E402
import paper_refresh as PR                      # noqa: E402

AUDIT = "/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03"
#: Toxoplasma genes in the node table, the denominator every share in panel D is taken over. It is
#: the panel's own denominator, read back from its measured shares (433/8140 host response).
GENES = 8140
#: The label classes of the call set that answer each of panel D's data types. A data type with no
#: class here was not attempted in this call set and is marked, not zeroed.
CLASSES = {
    "location": ["hyperLOPIT niche", "compartment (papers)"],
    "enzyme (EC)": ["enzymatic function (EC class)"],
    "phenotype": [],
    "host response": ["host-facing (papers)"],
}
NOT_ATTEMPTED = "n.a."


def main() -> None:
    old = pd.read_csv(os.path.join(PR.figure_dir(8), "panel_d", "data.csv"))
    audit = pd.read_csv(os.path.join(AUDIT, "fdr_by_label_class.csv"))
    audit["label"] = audit["label"].str.replace(r"\s+", " ", regex=True)
    a = audit.set_index("label")

    rows, stats = [], []
    for _, r in old.iterrows():
        kind = r["data_type"]
        classes = CLASSES[kind]
        calls = sum(int(a.loc[c, "calls"]) for c in classes)
        attempted = bool(classes)
        pred = calls / GENES * 100 if attempted else np.nan
        rows.append({"data_type": kind, "measured": r["measured"],
                     "predicted": pred if attempted else 0.0,
                     "unknown": 100 - r["measured"] - (pred if attempted else 0.0),
                     "predicted_calls": calls if attempted else pd.NA,
                     "predicted_status": "predicted" if attempted
                     else "not attempted in this call set"})
        for c in classes:
            stats.append({"statistic": f"{kind}: calls, {c}", "value": int(a.loc[c, "calls"]),
                          "note": f"held-out FDR {a.loc[c, 'held_out_fdr']:.3f} "
                                  f"[{a.loc[c, 'held_out_lo']:.3f}, {a.loc[c, 'held_out_hi']:.3f}]"
                                  f", {a.loc[c, 'held_out_status']}"})
        if not attempted:
            stats.append({"statistic": f"{kind}: predicted", "value": NOT_ATTEMPTED,
                          "note": "no label class of this kind in the call set; the zero of the "
                                  "earlier version of this panel was not a measurement"})
    d = pd.DataFrame(rows)

    stats += [
        {"statistic": "predicted column, rule",
         "value": "calls of the label classes of that kind in the current call set, over 8,140 "
                  "genes; a kind with no class in the call set is marked n.a., not zeroed",
         "note": "fdr_audit_2026_12_03/fdr_by_label_class.csv (release 0.0.14.0 plus the strain "
                 "variation and lineage breadth families built after it)"},
        {"statistic": "measured and unknown columns, release", "value": PR.RELEASE,
         "note": "unchanged from the composed figure; nodes.parquet of that release"},
        {"statistic": "calls land only on unlabelled genes", "value": "0 of 1,192",
         "note": "tier1_2026_12_03 check 2: measured and predicted do not overlap, so the three "
                 "shares of a bar add to 100"},
        {"statistic": "phenotype, why it is believed to be a true zero",
         "value": "attempted in Fig. 4 and failed",
         "note": "five screen_*_phenotype targets, each at or below its majority-class baseline "
                 "(lift -0.002 to -0.013); Fig. 6F reaches 0.31 in IFN-gamma macrophages and 0.26 "
                 "in brain against 0.88 in fibroblasts"},
        {"statistic": "withdrawn rule",
         "value": "best strategy where it beats the majority-class baseline by > 5 points (Fig. 4)",
         "note": "withdrawn 2026-12-03: figure 4's twelve targets include no host-response and no "
                 "EC target, so that rule could only ever print a zero for those two rows"},
    ]

    FS.use()
    fig, ax = FS.plot_figure(len(d) * FS.SLOT_IN * 25.4 * 1.2, FS.PLOT_H_MM)
    x = np.arange(len(d))
    bot = np.zeros(len(d))
    for col, colour in (("measured", FS.DARK_GREY), ("predicted", FS.ACCENT),
                        ("unknown", "#E6E6E6")):
        ax.bar(x, d[col], bottom=bot, width=0.6, color=colour, lw=0, label=col)
        bot += d[col].to_numpy()
    # The third state, so a cell nobody attempted cannot be read as a measured zero.
    for i, r in enumerate(d.itertuples()):
        if r.predicted_status != "predicted":
            ax.text(i, r.measured + 1.5, NOT_ATTEMPTED, ha="center", va="bottom",
                    fontsize=FS.NOTE_PT, color=FS.INK)
    ax.plot([], [], ls="", marker="", label="n.a., not attempted")
    ax.set_xticks(x)
    ax.set_xticklabels(d["data_type"], rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Genes (%)")
    FS.legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=2)

    PR.write_panel(8, "d", fig, d, pd.DataFrame(stats), sources=[
        f"/media/carruthers/mnt1/parascape_data/data-{PR.RELEASE}/nodes.parquet\n"
        "  on disk at the path above (workstation 'carruthers');\n"
        "  not included: 20.6 MB, above the 10 MB limit for this repository.\n",
        f"{AUDIT}/fdr_by_label_class.csv\n"
        "  copied beside this note; written by scripts/infer_bench/fdr_audit.py through\n"
        "  parascape.independent_checks and parascape.inference_findings.\n",
    ], source_files=[os.path.join(AUDIT, "fdr_by_label_class.csv")])
    print(d.to_string(index=False))
    PR.compose(8)


if __name__ == "__main__":
    main()
