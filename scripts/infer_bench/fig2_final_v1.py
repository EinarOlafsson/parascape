"""Paper figure 2, FINAL (Einar chose version 01, 2026-12-03), restructured.

What he asked for: keep v01's panels A-D, move the label-catalogue matrix and the neighbour-rank
curves to a supplement, bring the area-under-the-curve panel next to the parity scatter, and pick
whichever of his two row layouts packs better.

WHICH LAYOUT, AND WHY. Measured at A4 width (7.50 in) with 8 pt text, counting the plot area each
panel needs plus the margin its axis title and tick numbers take:

  option 1   row 1 = A (3.52 in of bars) + B (1.36 in of cells)        = 4.88 plot + 2 margins
             row 2 = C (1.76) + D (1.32) + E (1.00) + F (1.32)         = 5.40 plot + 4 margins
             -> row 2 leaves 2.10 in for four margins, 0.52 in each. Workable with one-line axis
                titles, which is what this figure uses.
  option 2   row 1 = A (3.52) + B (1.36) + C (1.76)                    = 6.64 plot + 3 margins
             -> row 1 leaves 0.86 in for three margins, 0.29 in each. Panel A alone needs more
                than that for "Held-out known genes predicted right (fraction)" and its tick
                numbers, so option 2 does not fit at 8 pt without shrinking panel A below the
                slot rule.

So OPTION 1 is used. It is the opposite of what looks even on paper: A and B are the two widest
panels, and putting a third panel beside them is what breaks, not the four-panel row.

    python -I fig2_final_v1.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE in sys.path:
    sys.path.remove(HERE)
sys.path.insert(0, HERE)
import fig2_v19_versions as F2  # noqa: E402

sfs, V4, HS, LO = F2.sfs, F2.V4, F2.HS, F2.LO
import matplotlib.pyplot as plt  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v19"


def figure2(nums):
    """Option 1: row 1 = A, B; row 2 = C, D, E, F. Letters follow reading order after the move."""
    W, H = 7.5, 5.05
    fig = sfs.figure(W, H)
    t = H - 0.16
    order = F2.p_recovery(fig, nums, 0.90, t, 1.35)
    HS.letter(fig, 0.02, t + 0.08, "A")
    F2.p_precision(fig, nums, order, 5.35, t - 0.05, 0.17)
    HS.letter(fig, 4.55, t + 0.08, "B")
    t2 = t - 2.52
    F2.p_pair_enrichment(fig, nums, 0.68, t2, 1.25, ylabel="Fold over random genes")
    HS.letter(fig, 0.02, t2 + 0.24, "C")
    F2.p_partner_recall(fig, nums, 2.88, t2, 1.25, ylabel="Partner in same cluster")
    HS.letter(fig, 2.40, t2 + 0.24, "D")
    F2.p_parity(fig, nums, 4.62, t2, 0.98, ylabel="In best cluster", key_short=True)
    HS.letter(fig, 4.10, t2 + 0.32, "E")
    F2.p_auc(fig, nums, 6.10, t2, 1.25, ylabel="Area under the curve")
    HS.letter(fig, 5.68, t2 + 0.24, "F")
    nums["layout"] = "option 1 (row 1 A B; row 2 C D E F)"
    return fig


def supplement(nums):
    """The two panels that left the main figure, with their own letters.

    The catalogue keeps the seriated form, which is the best version of it we have; it is out of
    the main figure, not improved further.
    """
    W, H = 7.5, 6.60
    fig = sfs.figure(W, H)
    t = H - 0.16
    hA = F2.p_cat_heatmap(fig, nums, 2.95, t, 0.155, brackets=True, per_type=3, max_rows=18)
    HS.letter(fig, 0.02, t + 0.10, "A")
    t2 = t - hA - 1.05
    F2.p_curves(fig, nums, 0.80, t2, 1.25)
    HS.letter(fig, 0.02, t2 + 0.22, "B")
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    V4.style()
    for stem, fn in (("fig2_final_v1", figure2), ("figS2_catalogue_and_curves", supplement)):
        nums: dict = {}
        fig = fn(nums)
        probs = sfs.check_figure(fig)
        print(f"{stem} check_figure:", probs if probs else "clean")
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(a.out, f"{stem}.{ext}"), dpi=300)
        plt.close(fig)
        json.dump(nums, open(os.path.join(a.out, f"{stem}_numbers.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
