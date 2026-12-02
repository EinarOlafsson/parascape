"""Supplementary figure: the full clustering and map hyperparameter search (Einar, 2026-12-01; round 4 conventions).

A  one heatmap per clustering family: rows = input x kNN (HDBSCAN: input x min samples), columns = resolution
   grid (HDBSCAN: min cluster size); colour = combined known-interaction score on development genes, ONE YlGnBu
   scale shared by every panel; the chosen set outlined in black, sets passing the guard outlined in grey.
B  maps: known-pair AUROC (held-out pairs) and trustworthiness (k 30) for every map setting, box plots per method.
C  the PHATE settings grid: rows = input x kNN, columns = t x gamma; colour = known-pair AUROC (held-out pairs).

Data: hyperparameter_grid.csv and results.json as `parascape.cluster_search.run_grid_search` writes them (the same
search the app runs from Infer, "Search clustering settings"); PARASCAPE_E24_RUN names the search directory. This
script only arranges and draws those numbers.

    python -I fig_hyperparams_v11.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

import numpy as np
import pandas as pd

for p in ("/media/carruthers/mnt2/parascape/cluster_fig_v4", "/media/carruthers/mnt2/parascape/cluster_fig_v5"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v5 as V5  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v12_prov"
E24 = os.environ.get("PARASCAPE_E24_RUN", "/media/carruthers/mnt2/parascape/infer_bench/E24_prov_2026_12_02/run")
YGB = plt.get_cmap("YlGnBu")
INPUT_NAME = {"a_whitened424": "whitened", "b_pca99": "PCA 99 %", "d_top50": "50 PCs", "d_top50w": "50 PCs, whitened"}
INPUTS = list(INPUT_NAME)
FAMILIES = [("leiden", "Leiden (modularity)"), ("leiden_cpm", "Leiden (CPM)"), ("louvain", "Louvain"),
            ("leiden_phate", "Leiden on PHATE operator"), ("infomap", "Infomap"), ("nsbm", "Nested SBM"),
            ("hdbscan", "HDBSCAN")]
MAP_ORDER = ["MDE", "densMAP", "UMAP", "PaCMAP", "TriMap", "PHATE"]


def family_matrix(C, method):
    d = C[C["method"] == method]
    ks = sorted(d["knn_or_min_samples"].dropna().unique())
    res = sorted(d["resolution_or_param"].dropna().unique())
    rows = [(i, k) for i in INPUTS for k in ks]
    M = np.full((len(rows), len(res)), np.nan)
    chosen, elig = [], []
    for r, (i, k) in enumerate(rows):
        for c, v in enumerate(res):
            x = d[(d["input"] == i) & (d["knn_or_min_samples"] == k) & (d["resolution_or_param"] == v)]
            if len(x):
                M[r, c] = x["combined_dev"].iloc[0]
                if bool(x["chosen"].fillna(False).iloc[0]):
                    chosen.append((r, c))
                elif bool(x["eligible"].fillna(False).iloc[0]):
                    elig.append((r, c))
    return M, rows, res, chosen, elig


def fmt_res(v):
    return f"{v:g}"


def figure(nums):
    G = pd.read_csv(os.path.join(E24, "hyperparameter_grid.csv"))
    R = json.load(open(os.path.join(E24, "results.json")))
    C = G[G["kind"] == "clustering"]
    vmin, vmax = 0.0, float(np.ceil(np.nanmax(C["combined_dev"]) * 10) / 10)
    norm = Normalize(vmin, vmax)
    W, H = 7.5, 9.0
    fig = sfs.figure(W, H)
    cell = 0.165
    top = H - 0.45
    # A: two rows of family heatmaps
    layout = [[0, 1, 2], [3, 4, 5, 6]]
    nums["A"] = {}
    y = top
    for li, row in enumerate(layout):
        x = 1.75
        hmax = 0
        for j, fi in enumerate(row):
            method, title = FAMILIES[fi]
            M, rows, res, chosen, elig = family_matrix(C, method)
            if method == "hdbscan":
                x += 1.85
            ax = sfs.heatmap_axes(fig, x, y - cell * len(rows), len(res), len(rows), cell_in=cell)
            ax.imshow(np.clip(M, vmin, vmax), cmap=YGB, norm=norm, aspect="auto",
                      extent=(-0.5, len(res) - 0.5, len(rows) - 0.5, -0.5))
            for r_, c_ in zip(*np.where(~np.isfinite(M))):
                ax.text(c_, r_, "×", ha="center", va="center", fontsize=sfs.FONT_PT)
            for (r, c) in elig:
                ax.add_patch(Rectangle((c - 0.5, r - 0.5), 1, 1, fill=False, edgecolor="#7A7A7A", lw=0.8))
            for (r, c) in chosen:
                ax.add_patch(Rectangle((c - 0.45, r - 0.45), 0.9, 0.9, fill=False, edgecolor="black", lw=1.6))
            ax.set_xticks(range(len(res)))
            ax.set_xticklabels([fmt_res(v) for v in res], rotation=90)
            ax.set_yticks(range(len(rows)))
            ylab = [f"{INPUT_NAME[i]}, k {int(k)}" if method != "hdbscan" else
                    f"{INPUT_NAME[i]}, {'ms = size' if k == 0 else f'ms {int(k)}'}" for i, k in rows]
            if j == 0 or method == "hdbscan":
                ax.set_yticklabels(ylab)
            else:
                ax.set_yticklabels([])
            V5.heat_axes_off(ax)
            ax.set_title(title, fontsize=sfs.FONT_PT, pad=3)
            ax.set_xlabel({"hdbscan": "min cluster size", "infomap": "Markov time", "nsbm": "level"}.get(method,
                          "resolution"), labelpad=2)
            nums["A"][title] = {"max": round(float(np.nanmax(M)), 3), "cells": int(np.isfinite(M).sum()),
                                "eligible": len(elig) + len(chosen)}
            x += len(res) * cell + 0.30
            hmax = max(hmax, cell * len(rows))
        y = y - hmax - 0.95
    V4.letter(fig, 0.02, H - 0.02, "A")
    cb_y = y + 0.95 - 0.55
    V5.colourbar(fig, (6.45, top - 12 * cell, 0.08, 12 * cell), YGB, norm,
                 [0, 0.5, 1.0, vmax], ["0", "0.5", "1 (old default)", f"{vmax:g}"],
                 "Known-interaction score")
    fig.legend(handles=[Line2D([], [], ls="", marker="s", ms=7, markerfacecolor="none", markeredgecolor="black",
                               markeredgewidth=1.6, label="chosen"),
                        Line2D([], [], ls="", marker="s", ms=7, markerfacecolor="none", markeredgecolor="#7A7A7A",
                               markeredgewidth=0.8, label="passes the guard")],
               loc="upper left", bbox_to_anchor=(6.25 / W, (top - 12 * cell - 0.15) / H), frameon=False,
               handletextpad=0.4)

    # B maps: pair AUROC and trustworthiness per method
    Mp = G[G["kind"] == "map"].copy()
    best = R["best_map"]
    btop = y + 0.05
    hB = 1.35
    nums["B"] = {}
    for j, (col, ylab, lim) in enumerate((("pair_auc_heldout", "Known-pair AUROC", (0.25, 0.9)),
                                          ("trustworthiness_30", "Trustworthiness", (0.45, 1.0)))):
        ax = sfs.cond_axes(fig, 0.60 + j * 2.05, btop - hB, len(MAP_ORDER), hB)
        ax.set_ylim(*lim)
        data = [Mp.loc[Mp["method"] == m, col].dropna().to_numpy() for m in MAP_ORDER]
        sfs.cond_plot(ax, data, colors=[sfs.BLUE] + [sfs.LIGHTBLUE] * (len(MAP_ORDER) - 1), kind="box",
                      rng=np.random.default_rng(j))
        b = Mp[Mp["map"] == best]
        if len(b):
            ax.scatter([MAP_ORDER.index(b["method"].iloc[0])], [b[col].iloc[0]], s=22, facecolor="none",
                       edgecolor="black", lw=1.0, zorder=5)
        ax.axhline(0.5, **sfs.REFLINE) if col == "pair_auc_heldout" else None
        ax.set_xticks(range(len(MAP_ORDER)))
        ax.set_xticklabels(MAP_ORDER, rotation=45, ha="right", rotation_mode="anchor")
        ax.set_ylabel(ylab)
        nums["B"][ylab] = {m: {"n": int(len(v)), "median": round(float(np.median(v)), 3)} for m, v in zip(MAP_ORDER, data)}
        nums["B"][ylab]["chosen"] = round(float(b[col].iloc[0]), 3) if len(b) else None
    V4.letter(fig, 0.02, btop + 0.25, "B")
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=5, markerfacecolor="none", markeredgecolor="black",
                               markeredgewidth=1.0, label="chosen map"),
                        Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="random pairs (AUROC 0.5)")],
               loc="upper left", bbox_to_anchor=(0.55 / W, (btop - hB - 0.62) / H), ncol=2, frameon=False,
               handletextpad=0.4, columnspacing=1.2)

    # C PHATE grid
    Ph = Mp[Mp["method"] == "PHATE"].copy()
    parse = Ph["map"].str.extract(r"__PHATE__knn(\d+)_t(\w+?)_gamma(\d)_")
    Ph["knn"], Ph["t"], Ph["gamma"] = parse[0].astype(int), parse[1], parse[2].astype(int)
    ts = ["5", "10", "20", "auto"]
    rowsP = [(i, k) for i in INPUTS for k in sorted(Ph["knn"].unique())]
    colsP = [(t, g) for g in (0, 1) for t in ts]
    MP = np.full((len(rowsP), len(colsP)), np.nan)
    for r, (i, k) in enumerate(rowsP):
        for c, (t, g) in enumerate(colsP):
            x = Ph[(Ph["input"] == i) & (Ph["knn"] == k) & (Ph["t"] == t) & (Ph["gamma"] == g)]
            if len(x):
                MP[r, c] = x["pair_auc_heldout"].iloc[0]
    pn = Normalize(0.3, 0.9)
    cx = 5.50
    axC = sfs.heatmap_axes(fig, cx, btop - cell * len(rowsP), len(colsP), len(rowsP), cell_in=cell)
    axC.imshow(MP, cmap=YGB, norm=pn, aspect="auto", extent=(-0.5, len(colsP) - 0.5, len(rowsP) - 0.5, -0.5))
    axC.set_xticks(range(len(colsP)))
    axC.set_xticklabels([f"t {t}, γ {g}" for t, g in colsP], rotation=90)
    axC.set_xlabel("diffusion time t, gamma γ", labelpad=2)
    axC.set_yticks(range(len(rowsP)))
    axC.set_yticklabels([f"{INPUT_NAME[i]}, k {k}" for i, k in rowsP])
    V5.heat_axes_off(axC)
    V5.colourbar(fig, (cx + cell * len(colsP) + 0.35, btop - cell * len(rowsP), 0.08, cell * len(rowsP)), YGB, pn,
                 [0.3, 0.5, 0.7, 0.9], ["0.3", "0.5", "0.7", "0.9"], "Known-pair AUROC")
    V4.letter(fig, cx - 1.30, btop + 0.25, "C")
    nums["C"] = {"min": round(float(np.nanmin(MP)), 3), "max": round(float(np.nanmax(MP)), 3),
                 "below_0.5": int((MP < 0.5).sum()), "cells": int(np.isfinite(MP).sum())}
    nums["winner"] = R["winner"]
    nums["guard"] = R["guard"]
    nums["winner_row"] = {k: R["winner_row"].get(k) for k in ("combined_dev", "combined_heldout_mean", "combined_heldout_sd",
                                                               "largest_share", "f1_dev", "clusters")}
    nums["unconstrained_top"] = {k: R["unconstrained_top_row"].get(k) for k in ("set", "combined_dev", "largest_share")}
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    V4.style()
    nums = {}
    fig = figure(nums)
    probs = sfs.check_figure(fig)
    print("figS_grid check_figure:", probs if probs else "clean")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(args.out, f"figS_hyperparameters.{ext}"), dpi=300)
    plt.close(fig)
    json.dump(nums, open(os.path.join(args.out, "numbers_hyperparameters.json"), "w"), indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
