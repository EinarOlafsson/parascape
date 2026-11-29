"""Figure: which pull-down pairs carry information? Compartment recovered from pull-down neighbours, per bait rule.

DEVELOPMENT FIGURE made by a script. Each layer alone: hide a gene's `compartment_best`, take the commonest label
among its neighbours in that layer (scripts/build_network_layers.py `recover`); bar = accuracy minus the
commonest-compartment baseline (32.7 %), in percentage points. Layers:
  - curated IP-MS (toxonet `ip_ms`, reference);
  - re-processed pull-downs with the top-enriched gene as bait (shipped in 0.0.14.0);
  - re-processed pull-downs with the bait the condition is named after (0.0.14.1);
  - co-enrichment: prey enriched (z >= 3) in the same condition, top 60 per condition, no bait needed.
Values come from the run recorded in the LOG (2026-11-29) and are passed on the command line as name=value.

    python scripts/ms/fig_pulldown_bait.py OUT_DIR "curated IP-MS (ref.)=35.4" ...
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402

MM = 1 / 25.4


def main(argv=None) -> int:
    args = argv if argv is not None else sys.argv[1:]
    out, pairs = args[0], [a.split("=") for a in args[1:]]
    os.makedirs(out, exist_ok=True)
    F.use()
    T = pd.DataFrame({"layer": [p[0] for p in pairs], "lift_points": [float(p[1]) for p in pairs]})
    T.to_csv(os.path.join(out, "pulldown_bait_lift.csv"), index=False)
    colours = [F.CONTROL, F.MAGENTA, F.ACCENT, F.TEAL][:len(T)]
    slot = F.SLOT_IN * 25.4
    pw = slot * len(T)
    W, Hh = pw + 30, 62
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    ax = fig.add_axes([18 / W, 14 / Hh, pw / W, 42 / Hh])
    ax.bar(range(len(T)), T.lift_points, width=F.BAR_FRACTION, color=colours, alpha=F.ALPHA, lw=0)
    ax.axhline(0, color=F.INK, lw=0.6, ls=":", alpha=0.6)
    ax.set_xticks([])
    ax.set_xlim(-0.6, len(T) - 0.4)
    ax.set_ylim(min(-10, T.lift_points.min() - 3), T.lift_points.max() + 4)
    ax.set_ylabel("Compartment lift (points)", labelpad=2)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    fig.legend([Patch(color=c, alpha=F.ALPHA) for c in colours] + [Line2D([], [], color=F.INK, lw=0.6, ls=":")],
               list(T.layer) + ["commonest-compartment baseline"], loc="upper center", ncol=1, frameon=False,
               bbox_to_anchor=(0.5, 0.0), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_pulldown_bait.{ext}"), dpi=300, bbox_inches="tight")
    print(T.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
