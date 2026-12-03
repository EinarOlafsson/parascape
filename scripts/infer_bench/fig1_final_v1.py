"""Paper figure 1, FINAL (Einar chose version 01, 2026-12-03). One change: the colours in panel F.

Panel F is the AUPRC per label class, one bar per method inside each class -- NOT the confusion
matrix, which is panel E. Its colours were the five-method series: blue, amber, teal, magenta and
grey, five unrelated hues for five things that are not five unrelated kinds. Two rules in the
Lourido survey say that is wrong:

  * "One accent per comparison: the papers colour only what the reader should look at; everything
    else is grey" (section 12 / palette notes);
  * category colours are assigned "as shades within a family" (SWI/SNF Fig 5E, section 10).

and a third says ParaScape must keep the SAME blue it carries in panels C and D, because colour
carries identity across panels (section 1).

Three palettes are rendered so Einar can pick rather than iterate:

  family   (default, and my recommendation) ParaScape in its own accent blue, the three real
           baselines as lighter tints of that same blue in descending order, the shuffled control
           in grey. One family, one ordering, control grey.
  accent   ParaScape in the accent blue, every real baseline in one background grey, the shuffled
           control darker grey. His "colour only what the reader should look at", taken literally.
           Strongest emphasis, but the three baselines stop being distinguishable.
  evidence Colour carries what the evidence IS: measured data in the teal family (sequence and
           structure, RNA-seq), copied-by-orthology in amber, ParaScape in blue, shuffled in grey.

    python -I fig1_final_v1.py [--out DIR] [--palette family|accent|evidence]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for p in (HERE,):
    if p in sys.path:
        sys.path.remove(p)
    sys.path.insert(0, p)
import fig1_v19_versions as F1  # noqa: E402

sfs, V4, V7, HS = F1.sfs, F1.V4, F1.V7, F1.HS
import matplotlib.pyplot as plt  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v19"

#: ParaScape keeps #0A77B8 in every palette: it is the same blue as panels C and D, and colour
#: carries identity across panels.
PALETTES = {
    "family": [("ParaScape", "#0A77B8"), ("sequence/structure", "#62A8D6"),
               ("RNA-seq alone", "#9DC3E6"), ("orthology", "#CBDFF0"), ("shuffled labels", "#8C8C8C")],
    "accent": [("ParaScape", "#0A77B8"), ("sequence/structure", "#C8C8C8"),
               ("RNA-seq alone", "#C8C8C8"), ("orthology", "#C8C8C8"), ("shuffled labels", "#8C8C8C")],
    "evidence": [("ParaScape", "#0A77B8"), ("sequence/structure", "#0A9878"),
                 ("RNA-seq alone", "#7FC9B5"), ("orthology", "#F0A830"), ("shuffled labels", "#8C8C8C")],
}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--palette", default="family", choices=tuple(PALETTES))
    ap.add_argument("--all", action="store_true", help="render every palette")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    V4.style()
    todo = list(PALETTES) if a.all else [a.palette]
    for name in todo:
        V7.CURVES = list(PALETTES[name])          # panel F is the only user of this series
        nums: dict = {}
        fig, _cap = F1.v01(nums)
        probs = [p for p in sfs.check_figure(fig) if "schematic has" not in p]
        print(f"fig1_final ({name}) check_figure:", probs if probs else "clean")
        stem = "fig1_final_v1" if name == "family" else f"fig1_final_v1_palette_{name}"
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(a.out, f"{stem}.{ext}"), dpi=300)
        plt.close(fig)
        nums["panel_F_palette"] = {"name": name, "colours": dict(PALETTES[name])}
        json.dump(nums, open(os.path.join(a.out, f"{stem}_numbers.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
