"""ParaScape paper figure 2, version 9 (Einar, 2026-12-01): compartments form islands in the gene map.

A  the gene map, compact compartment clusters coloured; only island-core members are coloured (a member is
   core when most of its 15 nearest neighbours on the map belong to the same cluster)
B  enrichment of each island for its compartment over random genes (log axis, dotted line at 1)
C  one small full gene map per island: members carrying the compartment (navy), uncharacterised members (teal),
   all other genes light grey
plus the supplementary candidate table (uncharacterised, unlabelled island members with the label-model call).

Figure 1 and the supplement stay as version 8 (fig_label_transfer_v8.py).

    python -I fig_islands_v9.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
for p in (HERE, "/media/carruthers/mnt2/parascape/cluster_fig_v4", "/media/carruthers/mnt2/parascape/cluster_fig_v5",
          "/media/carruthers/mnt2/parascape/cluster_fig_v6", "/media/carruthers/mnt2/parascape/cluster_fig_v7",
          "/media/carruthers/mnt2/parascape/cluster_fig_v8"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v8 as V8  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v9"
V8DATA = V8.V8DATA
KNN = 15
LIGHT = "#D9D9D9"


def core_members(U, k=KNN):
    """Boolean per row of U: the gene is a member whose k nearest map neighbours are mostly in its cluster."""
    from sklearn.neighbors import NearestNeighbors
    X = U[["x", "y"]].to_numpy()
    _d, ind = NearestNeighbors(n_neighbors=k + 1).fit(X).kneighbors(X)
    cl = U["cluster"].to_numpy()
    same = (cl[ind[:, 1:]] == cl[:, None]).mean(axis=1)
    return same > 0.5


def figure2(nums):
    Mx, U, M = V8.cluster_metrics()
    U = U.copy()
    U["core"] = core_members(U)
    W, H = 7.5, 6.05
    fig = sfs.figure(W, H)
    top = H - 0.25
    size = 3.05
    axA = sfs.square_axes(fig, 0.32, top - size, size)
    axA.scatter(U["x"], U["y"], s=0.6, color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0, rasterized=True)
    hand = []
    nums["A"] = {}
    for (_lab, _v, k, name), col in zip(V8.CLUSTERS, V8.COLOURS):
        m = (U["cluster"] == k)
        mc = m & U["core"]
        axA.scatter(U.loc[mc, "x"], U.loc[mc, "y"], s=2.6, color=col, alpha=0.9, lw=0, rasterized=True, zorder=3)
        hand.append(Line2D([], [], ls="", marker="o", ms=4, color=col, alpha=0.9, label=name))
        nums["A"][name] = {"members": int(m.sum()), "core": int(mc.sum())}
    lo1, hi1 = U["x"].quantile([0.002, 0.998])
    lo2, hi2 = U["y"].quantile([0.002, 0.998])
    span = max(hi1 - lo1, hi2 - lo2) * 1.05
    axA.set_xlim((lo1 + hi1) / 2 - span / 2, (lo1 + hi1) / 2 + span / 2)
    axA.set_ylim((lo2 + hi2) / 2 - span / 2, (lo2 + hi2) / 2 + span / 2)
    axA.set_xticks([])
    axA.set_yticks([])
    axA.set_xlabel("UMAP 1")
    axA.set_ylabel("UMAP 2")
    axA.legend(handles=hand, loc="lower right", frameon=False, handletextpad=0.2, labelspacing=0.08,
               borderaxespad=0.15, handlelength=0.7)
    V4.letter(fig, 0.02, H - 0.02, "A")

    # B enrichment over random genes (precision / share of labelled genes carrying the compartment)
    Mx["enrichment"] = Mx["all_precision"] / Mx["all_base_rate"]
    n = len(Mx)
    bx = 4.35
    hB = 2.20
    axB = sfs.cond_axes(fig, bx, top - 0.35 - hB, n, hB)
    axB.set_ylim(0.7, 100)
    V4.log_ticks(axB, [1, 10, 100])
    for i, (_i, r) in enumerate(Mx.iterrows()):
        axB.bar(i, r["enrichment"] - 0.7, sfs.BAR_FRAC, bottom=0.7, color=V8.COLOURS[i], alpha=sfs.ALPHA, lw=0)
    axB.axhline(1, **sfs.REFLINE, zorder=0)
    axB.set_xticks(range(n))
    axB.set_xticklabels(Mx["name"], rotation=45, ha="right", rotation_mode="anchor")
    axB.set_ylabel("Enrichment over random genes")
    axB.legend(handles=[Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="random genes (= 1)")],
               loc="upper left", bbox_to_anchor=(1.04, 1.0), borderaxespad=0, handlelength=1.4)
    V4.letter(fig, bx - 0.75, H - 0.02, "B")
    nums["B"] = Mx[["name", "value", "size", "all_labelled", "all_carrying", "all_value_genes", "all_precision",
                    "all_recall", "all_base_rate", "enrichment", "heldout_labelled", "heldout_carrying"]].round(4).to_dict(
        "records")

    # C one small full gene map per island (same limits as A): carriers navy, uncharacterised members teal
    s2 = 1.32
    ctop = top - size - 1.12
    nums["C"] = {}
    xl, yl = axA.get_xlim(), axA.get_ylim()
    for i, (_lab, v, k, name) in enumerate(V8.CLUSTERS):
        ax = sfs.square_axes(fig, 0.30 + i * (s2 + 0.12), ctop - s2, s2)
        mem = M[M["name"] == name].set_index("gene_id")
        g = U.join(mem[["carries", "uncharacterised"]], on="gene_id")
        isk = g["carries"].fillna(False).astype(bool)
        isu = g["uncharacterised"].fillna(False).astype(bool) & ~isk
        ax.scatter(g.loc[~isk & ~isu, "x"], g.loc[~isk & ~isu, "y"], s=0.5, color=LIGHT, lw=0, rasterized=True)
        ax.scatter(g.loc[isu, "x"], g.loc[isu, "y"], s=4, color=V8.UNCHAR, alpha=0.9, lw=0, zorder=3)
        ax.scatter(g.loc[isk, "x"], g.loc[isk, "y"], s=4, color=V8.KNOWN, alpha=0.9, lw=0, zorder=4)
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(V8.COLOURS[i])
            sp.set_linewidth(1.0)
        ax.set_title(name, fontsize=sfs.FONT_PT, pad=2)
        nums["C"][name] = {"carrying_members": int(isk.sum()), "uncharacterised_members": int(isu.sum()),
                           "members": int(len(mem))}
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=V8.KNOWN, alpha=0.85, label="carries the compartment"),
                        Line2D([], [], ls="", marker="o", ms=4, color=V8.UNCHAR, alpha=0.85,
                               label="uncharacterised member"),
                        Line2D([], [], ls="", marker="o", ms=4, color=LIGHT, label="other gene")],
               loc="lower left", bbox_to_anchor=(0.30 / W, (ctop + 0.30) / H), ncol=3, frameon=False,
               columnspacing=1.2, handletextpad=0.3)
    V4.letter(fig, 0.02, ctop + 0.58, "C")
    return fig


def candidate_table(out):
    Cd = pd.read_csv(os.path.join(V8DATA, "candidates_all_members.csv"))
    names = [c[3] for c in V8.CLUSTERS]
    Cd = Cd[Cd["uncharacterised"] & ~Cd["labelled"] & Cd["name"].isin(names)].copy()
    Cd["agrees_with_island"] = Cd["top_class"] == Cd["value"]
    T = pd.DataFrame({"gene": Cd["gene_id"], "product": Cd["product"], "island": Cd["name"],
                      "island_compartment": Cd["value"], "ParaScape_confidence": Cd["probability"].round(3),
                      "ParaScape_top_compartment": Cd["top_class"], "agrees_with_island": Cd["agrees_with_island"],
                      "top_data_type_1": Cd["support_1"], "vote_1": Cd["support_1_p"].round(3),
                      "top_data_type_2": Cd["support_2"], "vote_2": Cd["support_2_p"].round(3)})
    T = T.sort_values(["agrees_with_island", "island", "ParaScape_confidence"], ascending=[False, True, False])
    T.to_csv(os.path.join(out, "supp_table_candidates.csv"), index=False)
    return T


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    V4.style()
    nums = {}
    fig = figure2(nums)
    probs = sfs.check_figure(fig)
    print("fig2 check_figure:", probs if probs else "clean")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(args.out, f"fig2.{ext}"), dpi=300)
    plt.close(fig)
    T = candidate_table(args.out)
    nums["candidates"] = {"rows": int(len(T)), "agree": int(T["agrees_with_island"].sum())}
    json.dump(nums, open(os.path.join(args.out, "numbers_v9.json"), "w"), indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
