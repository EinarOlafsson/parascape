"""Figure: what became of every RNA-seq run in the ParaScape queue (2026-11-28 completion).

DEVELOPMENT FIGURE made by a script. Runs quantified and verified (salmon + kallisto against ME49, receipt checked by
the queue supervisor) and runs removed from the plan with a recorded review because the short-read pipeline cannot
quantify them: SOLiD colour-space reads (GSE60305, PRJEB7935) and Oxford Nanopore long reads (PRJNA606986).
Counts are passed on the command line from the supervisor's completion record and the plan reviews.

    python scripts/fig_rna_queue_outcome.py OUT_DIR VERIFIED SOLID NANOPORE
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402

MM = 1 / 25.4


def main(argv=None) -> int:
    out, verified, solid, nanopore = (argv if argv is not None else sys.argv[1:])
    os.makedirs(out, exist_ok=True)
    F.use()
    T = pd.DataFrame({"fate": ["quantified and verified", "SOLiD colour space (removed)", "Nanopore long reads (removed)"],
                      "runs": [int(verified), int(solid), int(nanopore)]})
    T["share_pct"] = 100 * T.runs / T.runs.sum()
    T.to_csv(os.path.join(out, "rna_queue_outcome.csv"), index=False)
    print(T.round(2).to_string(index=False))
    slot = F.SLOT_IN * 25.4
    pw = slot * len(T)
    W, Hh = pw + 30, 60
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    ax = fig.add_axes([18 / W, 14 / Hh, pw / W, 40 / Hh])
    cols = [F.ACCENT, F.CONTROL, F.SECOND_GREY]
    ax.bar(range(len(T)), T.runs, width=F.BAR_FRACTION, color=cols, alpha=F.ALPHA, lw=0)
    ax.set_yscale("log")
    ax.set_ylim(0.5, T.runs.max() * 2)
    ax.set_xticks([])
    ax.set_xlim(-0.6, len(T) - 0.4)
    ax.set_ylabel("Runs", labelpad=2)
    from matplotlib.patches import Patch
    fig.legend([Patch(color=c, alpha=F.ALPHA) for c in cols], list(T.fate), loc="upper center", ncol=1,
               frameon=False, bbox_to_anchor=(0.5, 0.0), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_rna_queue_outcome.{ext}"), dpi=300, bbox_inches="tight")
    return 0


if __name__ == "__main__":
    sys.exit(main())
