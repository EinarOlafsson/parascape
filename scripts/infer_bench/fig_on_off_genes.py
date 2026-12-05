"""Figure for item 122 (on/off genes): held-out label recovery of the three fixes against the current default.

Reads the output of on_off_genes.py (runs.parquet, summary.csv, stage_controls.csv) and draws four panels in the
spacr-graphs house style: A F1, B precision, C largest-cluster share (untouched gene families, one point per
seed, current default grey, shuffled-label control as a dotted line), D stage-restricted genes kept together.

    python scripts/infer_bench/fig_on_off_genes.py --run DIR --out PAPER_DIR
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys

import numpy as np
import pandas as pd

ARMS = [("current", "Now"), ("+ presence", "+Pres"), ("protein amounts at 1, median fill", "Prot"),
        ("+ MS censored fill (protein amounts at 1)", "+Cens"), ("+ RNA specific genes", "+Spec"),
        ("all three", "All3")]


LONG = {"current": "current default (reference)", "+ presence": "+ on/off views",
        "protein amounts at 1, median fill": "proteins at 1, median fill",
        "+ MS censored fill (protein amounts at 1)": "proteins at 1, censored fill",
        "+ RNA specific genes": "+ RNA specific genes (tau)", "all three": "all three fixes"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")
    import spacr_figstyle as sfs
    sfs.apply_style()
    os.makedirs(args.out, exist_ok=True)
    T = pd.read_parquet(os.path.join(args.run, "runs.parquet"))
    T = T[T["stage"] == "final"]
    C = pd.read_csv(os.path.join(args.run, "stage_controls.csv"))
    colours = [sfs.CONTROL, sfs.BLUE, sfs.LIGHTBLUE, sfs.NAVY, sfs.TEAL, sfs.MAGENTA]
    names = [a for a, _ in ARMS]
    ticks = [t for _, t in ARMS]
    seeds = int(T.groupby("arm").size().min())

    fig = sfs.figure(7.0, 5.0)
    n = len(ARMS)
    h = 1.4
    pos = [(0.62, 3.2), (2.95, 3.2), (5.28, 3.2), (0.62, 0.95)]
    axes = [sfs.cond_axes(fig, x, y, n + (1 if k < 2 else 0), h) for k, (x, y) in enumerate(pos[:3])]
    for ax, metric, label in zip(axes, ("f1", "precision", "largest"),
                                 ("F1, untouched families", "Precision, untouched", "Largest cluster share")):
        data = [T.loc[T["arm"] == a, metric].to_numpy() for a in names]
        cols, tk = list(colours), list(ticks)
        if metric != "largest":                      # the shuffled-label control: every arm's partitions
            data.append(T[f"{metric}_shuffled"].to_numpy())
            cols.append(sfs.BACKGROUND)
            tk.append("Shuf")
        hi = max(np.nanmax(d) for d in data) * 1.25
        ax.set_ylim(0.0, hi)
        sfs.cond_plot(ax, data, colors=cols, control=0, rng=np.random.default_rng(0))
        ax.set_xticks(range(len(data)))
        ax.set_xticklabels(tk, rotation=45, ha="right", rotation_mode="anchor")
        ax.set_ylabel(label)
    sfs.panel_letter(fig, axes[0], "A")
    sfs.panel_letter(fig, axes[1], "B")
    sfs.panel_letter(fig, axes[2], "C")

    # D: stage-restricted genes kept together (share of within-group pairs in one cluster), seed means
    groups = list(dict.fromkeys(C["group"]))
    axd = sfs.cond_axes(fig, pos[3][0], pos[3][1], n * len(groups), h)
    data, cols = [], []
    for g in groups:
        for a, c in zip(names, colours):
            data.append(C.loc[(C["group"] == g) & (C["arm"] == a), "pairs_together"].to_numpy())
            cols.append(c)
    top = max(np.nanmax(d) for d in data if len(d)) * 1.25 or 1.0
    axd.set_ylim(0, top)
    sfs.cond_plot(axd, data, colors=cols, rng=np.random.default_rng(1))
    chance = C["chance"].mean()
    axd.axhline(chance, **sfs.REFLINE)
    axd.set_xticks(range(n * len(groups)))
    axd.set_xticklabels(ticks * len(groups), rotation=45, ha="right", rotation_mode="anchor")
    axd.set_ylabel("Pairs in one cluster")
    for k, g in enumerate(groups):
        sfs.group_line(axd, k * n, k * n + n - 1, {"bradyzoite": "bradyzoite", "sexual / oocyst": "sexual",
                                                   "rescued by the tau filter": "rescued"}.get(g, g), y_axes=-0.42)
    sfs.panel_letter(fig, axd, "D")
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=c, alpha=sfs.ALPHA, lw=0) for c in colours]
               + [Patch(color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0), Line2D([], [], **sfs.REFLINE)],
               labels=[f"{t}: " + LONG[a] for a, t in ARMS] + ["Shuf: labels shuffled (control)",
                                                                "D: chance (random pairs)"],
               loc="lower left", ncol=1, frameon=False, bbox_to_anchor=(4.75 / 7.0, 0.30 / 5.0), fontsize=sfs.SMALL_PT,
               title=f"n = {seeds} seeds per arm", title_fontsize=sfs.SMALL_PT, alignment="left")
    print("check_figure:", sfs.check_figure(fig))
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(args.out, f"figure_on_off_genes.{ext}"), dpi=300)
    for f in ("summary.csv", "dev_summary.csv", "stage_controls.csv", "stage_genes.csv", "rescued_genes.csv",
              "results.json"):
        shutil.copy(os.path.join(args.run, f), os.path.join(args.out, f))
    T.drop(columns=[c for c in T.columns if c.startswith("f1:")]).to_csv(os.path.join(args.out, "runs_final.csv"),
                                                                         index=False)
    print("wrote", args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
