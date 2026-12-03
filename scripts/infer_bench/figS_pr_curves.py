"""Supplementary figure: the precision-recall curves moved out of figure 1 (Einar, round 10).

"The AUPRC should replace the precision recall graphs. Put the precision recall graphs in the
supplement." Figure 1 now reports the area under these curves; this is the curves themselves, so
the summary can be checked against the shape it summarises.

The form is his: curves direct-labelled in their own colour rather than carrying a key box, square
axes, the chance line in grey (survey section 2 and section 12).

    python -I figS_pr_curves.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
for p in (ROOT, HERE):
    if p in sys.path:
        sys.path.remove(p)
    sys.path.insert(0, p)
import fig_label_transfer_v7 as V7  # noqa: E402

V4, V5, sfs = V7.V4, V7.V5, V7.sfs
import matplotlib.pyplot as plt  # noqa: E402
import fig_house_v18 as HS  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v19"
V7DATA = V7.V7DATA


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    V4.style()
    C = pd.read_csv(os.path.join(V7DATA, "pr_curves.csv"))
    AP = pd.read_csv(os.path.join(V7DATA, "average_precision.csv")).set_index(["method", "group"])[
        "average_precision"]
    groups = ["all labels"] + list(V5.CLASSES5)
    nums = {}
    W, H = 7.5, 5.30
    fig = sfs.figure(W, H)
    size, gap, cols = 1.42, 0.34, 4
    for k, g in enumerate(groups):
        r, c = divmod(k, cols)
        ax = sfs.square_axes(fig, 0.62 + c * (size + gap), H - 0.45 - r * (size + 0.72) - size, size)
        for m, col in V7.CURVES[::-1]:
            dd = C[(C["method"] == m) & (C["group"] == g)]
            ax.plot(dd["recall"], dd["precision"], color=col, lw=sfs.DATA_LW,
                    alpha=sfs.ALPHA if m != "ParaScape" else 0.9)
        ax.set_xlim(0, 1.0)
        ax.set_ylim(0, 1.02)
        HS.ticks(ax, 0, 1.0, 5, axis="x", fmt="%.2g")
        HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
        ax.set_xlim(0, 1.0)
        ax.set_ylim(0, 1.02)
        ax.set_title(g.replace("interaction modules", "interaction").replace("cell-cycle phase", "cell cycle"),
                     fontsize=sfs.FONT_PT, pad=2)
        if c == 0:
            ax.set_ylabel("Precision")
        if r == 1 or k == len(groups) - 1:
            ax.set_xlabel("Recall")
        if k == 0:
            HS.text_legend(ax, [(f"{m} ({AP[(m, g)]:.2f})", col) for m, col in V7.CURVES],
                           loc="upper right", labelspacing=0.1)
        nums[g] = {m: round(float(AP[(m, g)]), 3) for m, _c in V7.CURVES}
    HS.letter(fig, 0.02, H - 0.08, "A")
    probs = sfs.check_figure(fig)
    print("figS check_figure:", probs if probs else "clean")
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(a.out, f"figS_pr_curves.{ext}"), dpi=300)
    json.dump(nums, open(os.path.join(a.out, "figS_pr_curves_numbers.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
