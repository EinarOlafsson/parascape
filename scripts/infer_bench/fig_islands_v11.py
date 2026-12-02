"""ParaScape paper figure 2, version 11 (Einar, 2026-12-01): compartment islands, Leiden-CPM communities on the MDE map.

Clusters: the cluster_all default chosen in the hyperparameter search (Leiden-CPM, resolution 0.005, k 15, whitened
profile; infer_bench/E24_2026_12_01/run/mde_best.csv), map: MDE (minimum-distortion embedding, the best map by
known-pair AUROC). Island core (one rule for every panel): a gene is a core member when most of its 15 nearest
neighbours in the integrated profile (cosine) share its cluster; an island is a cluster of 15-150 genes whose
members are mostly core. For each compartment value (hyperLOPIT niche; compartment from papers), the island whose
core members give the best F1 on development genes is taken; islands with development F1 >= 0.33 are shown.

A  MDE map, core members of each island coloured
B  enrichment of each island core for its compartment over random genes (log axis, dotted line at 1)
C  one small full MDE map per island: core members carrying the compartment (navy), uncharacterised core
   members (teal), all other genes light grey

    python -I fig_islands_v11.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys

import numpy as np
import pandas as pd

for p in ("/media/carruthers/mnt2/parascape/cluster_fig_v4",):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v11"
E24 = "/media/carruthers/mnt2/parascape/infer_bench/E24_2026_12_01/run"
E23 = "/media/carruthers/mnt2/parascape/infer_bench/E23_2026_12_01/run"
CORE_K = 15
ISLAND = (15, 150)
KNOWN, UNCHAR, LIGHT, BG = sfs.NAVY, sfs.TEAL, "#D9D9D9", sfs.BACKGROUND
#: (label, value, cluster, display name); chosen by the rule in the docstring
ISLANDS = [("hyperLOPIT niche", "PM - integral", 34, "plasma membrane"),
           ("hyperLOPIT niche", "PM - peripheral 2", 45, "pellicle"),
           ("hyperLOPIT niche", "19S proteasome", 28, "19S proteasome"),
           ("hyperLOPIT niche", "micronemes", 20, "micronemes"),
           ("hyperLOPIT niche", "apical 2", 25, "apical"),
           ("compartment (papers)", "Golgi", 31, "Golgi"),
           ("compartment (papers)", "nucleus - chromatin", 23, "chromatin"),
           ("hyperLOPIT niche", "nucleolus", 24, "nucleolus")]
COLOURS = ["#6B3F9E", "#E8912A", "#B02418", "#C2185B", "#35A7DE", "#1E7D3C", "#2B4E9B", "#0A9878"]


def load():
    from sklearn.neighbors import NearestNeighbors
    P = pickle.load(open(os.path.join(E23, "prep.pkl"), "rb"))     # labels and the development / held-out split
    rows = P["rows"]
    E = np.load(os.path.join(E24, "inputs.npz"))["a_whitened424"]
    df = pd.read_csv(os.path.join(E24, "mde_best.csv")).rename(columns={"x": "p1", "y": "p2"})
    assert (df["gene_id"].to_numpy() == P["ids"][rows]).all()
    _d, ind = NearestNeighbors(n_neighbors=CORE_K + 1, metric="cosine").fit(E).kneighbors(E)
    cl = df["cluster"].to_numpy()
    df["core"] = (cl[ind[:, 1:]] == cl[:, None]).mean(axis=1) > 0.5
    df["dev"], df["fin"], df["hyp"] = P["dev"][rows], P["fin"][rows], P["hyp"][rows]
    return P, rows, df


def metrics(P, rows, df):
    sizes = df.groupby("cluster").size()
    out = []
    for lab, v, k, name in ISLANDS:
        y = np.asarray(P["labels"][lab][0], object)[rows]
        ok = pd.notna(y)
        inK = (df["cluster"] == k).to_numpy() & df["core"].to_numpy()
        r = {"name": name, "label": lab, "value": v, "cluster": k, "cluster_genes": int(sizes[k]), "core_genes": int(inK.sum())}
        for part_name, sel in (("all", np.ones(len(y), bool)), ("dev", df["dev"].to_numpy()), ("heldout", df["fin"].to_numpy())):
            lk = sel & inK & ok
            hit = int((lk & (y == v)).sum())
            allv = int((sel & (y == v)).sum())
            base = float((sel & ok & (y == v)).sum() / max((sel & ok).sum(), 1))
            r.update({f"{part_name}_labelled": int(lk.sum()), f"{part_name}_carrying": hit, f"{part_name}_value_genes": allv,
                      f"{part_name}_precision": hit / lk.sum() if lk.sum() else np.nan,
                      f"{part_name}_recall": hit / allv if allv else np.nan, f"{part_name}_base_rate": base})
        r["enrichment"] = r["all_precision"] / r["all_base_rate"] if r["all_base_rate"] else np.nan
        r["carrying_core"] = int((inK & (y == v)).sum())
        r["uncharacterised_core"] = int((inK & df["hyp"].to_numpy() & ~(y == v)).sum())
        out.append(r)
    return pd.DataFrame(out)


def limits(df):
    """Each axis from its own 0.3-99.7 percentile range (MDE is tall and narrow; one gene far to the right lies outside)."""
    lo1, hi1 = df["p1"].quantile([0.003, 0.997])
    lo2, hi2 = df["p2"].quantile([0.003, 0.997])
    p1, p2 = (hi1 - lo1) * 0.04, (hi2 - lo2) * 0.04
    return (lo1 - p1, hi1 + p1), (lo2 - p2, hi2 + p2)


def figure2(nums):
    P, rows, df = load()
    Mx = metrics(P, rows, df)
    xl, yl = limits(df)
    W, H = 7.5, 5.15
    fig = sfs.figure(W, H)
    top = H - 0.25
    size = 3.30
    axA = sfs.square_axes(fig, 0.32, top - size, size)
    axA.scatter(df["p1"], df["p2"], s=0.6, color=BG, alpha=sfs.ALPHA, lw=0, rasterized=True)
    hand = []
    for (_lab, _v, k, name), col in zip(ISLANDS, COLOURS):
        m = (df["cluster"] == k) & df["core"]
        axA.scatter(df.loc[m, "p1"], df.loc[m, "p2"], s=3.0, color=col, alpha=0.9, lw=0, rasterized=True, zorder=3)
        hand.append(Line2D([], [], ls="", marker="o", ms=4, color=col, alpha=0.9, label=name))
    axA.set_xlim(*xl)
    axA.set_ylim(*yl)
    axA.set_xticks([])
    axA.set_yticks([])
    axA.set_xlabel("MDE 1")
    axA.set_ylabel("MDE 2")
    fig.legend(handles=hand, loc="upper left", bbox_to_anchor=(6.25 / W, (top - 1.55) / H), frameon=False,
               handletextpad=0.3, labelspacing=0.25, handlelength=0.8, title="island", title_fontsize=sfs.FONT_PT,
               alignment="left")
    V4.letter(fig, 0.02, H - 0.02, "A")

    n = len(Mx)
    bx = 4.25
    hB = 2.25
    axB = sfs.cond_axes(fig, bx, top - 0.30 - hB, n, hB)
    axB.set_ylim(0.7, 100)
    V4.log_ticks(axB, [1, 10, 100])
    for i, (_i, r) in enumerate(Mx.iterrows()):
        axB.bar(i, r["enrichment"] - 0.7, sfs.BAR_FRAC, bottom=0.7, color=COLOURS[i], alpha=sfs.ALPHA, lw=0)
    axB.axhline(1, **sfs.REFLINE, zorder=0)
    axB.set_xticks(range(n))
    axB.set_xticklabels(Mx["name"], rotation=45, ha="right", rotation_mode="anchor")
    axB.set_ylabel("Enrichment over random genes")
    V4.letter(fig, bx - 0.75, H - 0.02, "B")
    # keys to the right of B: the reference line, and the colours of C
    fig.legend(handles=[Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="random genes (= 1)"),
                        Line2D([], [], ls="", marker="o", ms=4, color=KNOWN, alpha=0.9, label="carries the\ncompartment"),
                        Line2D([], [], ls="", marker="o", ms=4, color=UNCHAR, alpha=0.9, label="uncharacterised"),
                        Line2D([], [], ls="", marker="o", ms=4, color=LIGHT, label="other gene")],
               loc="upper left", bbox_to_anchor=((bx + n * sfs.SLOT_IN + 0.15) / W, (top - 0.25) / H), frameon=False,
               handlelength=1.3, labelspacing=0.5)
    nums["B"] = Mx.round(4).to_dict("records")

    # C one small full MDE map per island, same membership rule (core members)
    s2 = 0.80
    ctop = top - size - 0.60
    for i, (lab, v, k, name) in enumerate(ISLANDS):
        ax = sfs.square_axes(fig, 0.30 + i * (s2 + 0.11), ctop - s2, s2)
        y = np.asarray(P["labels"][lab][0], object)[rows]
        m = ((df["cluster"] == k) & df["core"]).to_numpy()
        isk = m & (y == v)
        isu = m & df["hyp"].to_numpy() & ~isk
        rest = ~(isk | isu)
        ax.scatter(df.loc[rest, "p1"], df.loc[rest, "p2"], s=0.4, color=LIGHT, lw=0, rasterized=True)
        ax.scatter(df.loc[isu, "p1"], df.loc[isu, "p2"], s=5, color=UNCHAR, alpha=0.9, lw=0, zorder=3)
        ax.scatter(df.loc[isk, "p1"], df.loc[isk, "p2"], s=5, color=KNOWN, alpha=0.9, lw=0, zorder=4)
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(COLOURS[i])
            sp.set_linewidth(1.0)
        ax.set_title(name, fontsize=sfs.FONT_PT, pad=2)
    V4.letter(fig, 0.02, ctop + 0.30, "C")
    nums["islands_total"] = int(sum(1 for c, g in df.groupby("cluster") if ISLAND[0] <= len(g) <= ISLAND[1]
                                    and g["core"].mean() > 0.5))
    nums["clusters_total"] = int(df["cluster"].nunique())
    nums["outside_view"] = int((~(df["p1"].between(*xl) & df["p2"].between(*yl))).sum())
    return fig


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
    json.dump(nums, open(os.path.join(args.out, "numbers_v11.json"), "w"), indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
