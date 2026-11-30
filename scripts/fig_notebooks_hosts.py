"""Figure: six paper analyses before and after adding the non-human-host RNA studies.

DEVELOPMENT FIGURE made by a script. For each analysis, its headline metric in three runs: the published run
(old snapshot), today's snapshot with the old human + mouse study selection (ref.: isolates snapshot growth), and
today's snapshot with all six rat/pig/hamster/cow studies, and with four of them (the hamster and one cow study,
99-100 % host reads, dropped), which is the paper version. Values from the re-run notebooks
(results/*_hosts_2026_11_29 and the human+mouse-only scratch runs, 2026-11-29), passed in as a table.

    python scripts/fig_notebooks_hosts.py OUT_DIR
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
ROWS = [  # analysis, metric, published, human+mouse today, with the six, with four (paper: hamster + cow dropped)
    ("strain fingerprint", "leave-one-study-out accuracy", 0.876, 0.927, 0.934, 0.934),
    ("condition: response", "pooled AUC", 0.934, 0.945, 0.911, 0.945),
    ("condition: conversion", "pooled AUC", 0.922, 0.937, 0.893, 0.937),
    ("expression traits", "replicate split-half r", 0.766, 0.790, 0.792, 0.792),
    ("co-expression kNN", "coarse localisation accuracy", 0.466, 0.513, 0.511, 0.511),
    ("co-expression components", "median CV AUC", 0.897, 0.895, 0.896, 0.893),
    ("RNA sample quality", "leave-out Spearman", 0.496, 0.606, 0.611, 0.607),
]


def main(argv=None) -> int:
    out = (argv if argv is not None else sys.argv[1:])[0]
    os.makedirs(out, exist_ok=True)
    F.use()
    T = pd.DataFrame(ROWS, columns=["analysis", "metric", "published", "human_mouse_today", "with_six_hosts", "with_four_hosts"])
    T.to_csv(os.path.join(out, "notebooks_hosts.csv"), index=False)
    series = [("published (old snapshot)", "published", F.CONTROL), ("today, human + mouse studies",
              "human_mouse_today", F.ACCENT_LIGHT), ("today, + all six own-host studies", "with_six_hosts", F.ACCENT_LIGHT if False else F.NAVY),
              ("today, + four (hamster and cow dropped; paper)", "with_four_hosts", F.ACCENT)]
    k = len(series)
    slot = F.SLOT_IN * 25.4
    pw = slot * (k * len(T) + len(T) - 1)
    W, Hh = pw + 30, 80
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    ax = fig.add_axes([18 / W, 30 / Hh, pw / W, 44 / Hh])
    for i, r in T.iterrows():
        for j, (_n, col, colr) in enumerate(series):
            ax.bar(i * (k + 1) + j, r[col], width=F.BAR_FRACTION, color=colr, alpha=F.ALPHA, lw=0)
    ax.set_xticks([i * (k + 1) + (k - 1) / 2 for i in range(len(T))])
    ax.set_xticklabels(T.analysis, rotation=90)
    ax.set_xlim(-0.6, (len(T) - 1) * (k + 1) + k - 0.4)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Headline metric", labelpad=2)
    from matplotlib.patches import Patch
    fig.legend([Patch(color=c, alpha=F.ALPHA) for _n, _c2, c in series], [n for n, _c2, _c in series],
               loc="upper center", ncol=1, frameon=False, bbox_to_anchor=(0.5, -0.02), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_notebooks_hosts.{ext}"), dpi=300, bbox_inches="tight")
    return 0


if __name__ == "__main__":
    sys.exit(main())
