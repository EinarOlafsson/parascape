"""ParaScape paper figure 2, version 12 (Einar, 2026-12-01): the gene map coloured by cluster, MDE and PHATE side by side.

Clusters: the cluster_all default (Leiden-CPM, resolution 0.005, k 15, whitened profile; E24 winner, 48 clusters).
Maps (both on the 99 % PCA input, the best setting of each method by the development map score of the search):
MDE (10 neighbours) and PHATE (knn 30, t 10, gamma 0).

A  both maps, the 8 clusters with the highest known-pair enrichment coloured (at least 20 known pairs inside)
B  known-pair enrichment of those clusters over random genes (log axis)
C  small MDE maps of the clusters that stay compact on the map: 15-150 genes with at least 15 members that are
   core both in the profile (most of their 15 nearest profile neighbours in the cluster) and on the map (most of
   their 15 nearest map neighbours in the cluster), and a significantly enriched label; those members drawn,
   label carriers navy, uncharacterised teal

    python -I fig_clusters_v12.py [--out DIR]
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

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v12"
E24 = "/media/carruthers/mnt2/parascape/infer_bench/E24_2026_12_01/run"
MDE_MAP = "b_pca99__MDE__n_neighbors10"
PHATE_MAP = "b_pca99__PHATE__knn30_t10_gamma0_decay40"
PAIR_SETS = ("crosslink (XL-MS, measured)", "STRING, measured in Toxoplasma", "CORUM, copied by orthology")
KNOWN, UNCHAR, LIGHT, BG = sfs.NAVY, sfs.TEAL, "#D9D9D9", sfs.BACKGROUND
COLOURS = ["#B02418", "#E8912A", "#35A7DE", "#1E7D3C", "#6B3F9E", "#C2185B", "#2B4E9B", "#0A9878"]
#: cluster names from their most significantly enriched label (hypergeometric test; see the legend)
NAMES = {5: "ribosome/RNP", 23: "DNA replication", 18: "mitochondrion", 8: "pre-mRNA splicing",
         22: "spliceosome C complex", 15: "20S proteasome", 12: "nucleus (non-chromatin)",
         28: "eIF3 complex", 24: "nucleolus", 20: "micronemes", 29: "rhoptries", 30: "cytosol",
         33: "translation initiation"}
#: compact clusters (rule in the docstring) and the label value drawn in navy
COMPACT = [(20, "hyperLOPIT niche", "micronemes"),
           (22, "KEGG pathway (copied by orthology)", "Spliceosome (tgo03040)"),
           (24, "hyperLOPIT niche", "nucleolus"),
           (29, "hyperLOPIT niche", "rhoptries 1"),
           (30, "hyperLOPIT niche (copied by orthology)", "cytosol")]


def core(X, cl, metric="euclidean"):
    from sklearn.neighbors import NearestNeighbors
    _d, ind = NearestNeighbors(n_neighbors=16, metric=metric).fit(X).kneighbors(X)
    return (cl[ind[:, 1:]] == cl[:, None]).mean(axis=1) > 0.5


def load():
    m = pickle.load(open(os.path.join(E24, "meta.pkl"), "rb"))
    rows = m["rows"]
    C = pd.read_csv(os.path.join(E24, "mde_best.csv"))
    assert (C["gene_id"].to_numpy() == m["ids"][rows]).all()
    cl = C["cluster"].to_numpy()
    X_mde = np.load(os.path.join(E24, "maps", MDE_MAP + ".npy"))
    X_ph = np.load(os.path.join(E24, "maps", PHATE_MAP + ".npy"))
    E = np.load(os.path.join(E24, "inputs.npz"))["a_whitened424"]
    pc = core(E, cl, "cosine")
    mc = core(X_mde, cl)
    P = np.unique(np.sort(np.vstack([m["pairs"][k] for k in PAIR_SETS]), axis=1), axis=0)
    return m, rows, cl, X_mde, X_ph, pc, mc, P


def scores(cl, P):
    N = len(cl)
    same = cl[P[:, 0]] == cl[P[:, 1]]
    out = []
    for k, n in pd.Series(cl).value_counts().sort_index().items():
        obs = int((same & (cl[P[:, 0]] == k)).sum())
        exp = len(P) * n * (n - 1) / (N * (N - 1))
        out.append({"cluster": int(k), "genes": int(n), "pairs_inside": obs, "pairs_expected": exp,
                    "enrichment": obs / exp if exp else np.nan})
    return pd.DataFrame(out).set_index("cluster")


def limits(X, q=0.004, pad=0.04):
    lo, hi = np.quantile(X, q, axis=0), np.quantile(X, 1 - q, axis=0)
    p = (hi - lo) * pad
    return (lo[0] - p[0], hi[0] + p[0]), (lo[1] - p[1], hi[1] + p[1])


def map_panel(ax, X, cl, top, title, xlab, ylab):
    ax.scatter(X[:, 0], X[:, 1], s=0.5, color=BG, alpha=sfs.ALPHA, lw=0, rasterized=True)
    for k, col in zip(top, COLOURS):
        m = cl == k
        ax.scatter(X[m, 0], X[m, 1], s=1.8, color=col, alpha=0.85, lw=0, rasterized=True, zorder=3)
    xl, yl = limits(X)
    ax.set_xlim(*xl)
    ax.set_ylim(*yl)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.set_title(title, fontsize=sfs.FONT_PT, pad=2)
    return int((~((X[:, 0] >= xl[0]) & (X[:, 0] <= xl[1]) & (X[:, 1] >= yl[0]) & (X[:, 1] <= yl[1]))).sum())


def figure2(nums):
    m, rows, cl, X_mde, X_ph, pc, mc, P = load()
    S = scores(cl, P)
    top = list(S[S["pairs_inside"] >= 20].sort_values("enrichment", ascending=False).index[:8])
    W, H = 7.5, 6.85
    fig = sfs.figure(W, H)
    t = H - 0.30
    size = 2.50
    axM = sfs.square_axes(fig, 0.32, t - size, size)
    out_m = map_panel(axM, X_mde, cl, top, "MDE", "MDE 1", "MDE 2")
    axP = sfs.square_axes(fig, 0.32 + size + 0.40, t - size, size)
    out_p = map_panel(axP, X_ph, cl, top, "PHATE", "PHATE 1", "PHATE 2")
    V4.letter(fig, 0.02, H - 0.02, "A")
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=c, alpha=0.85, label=NAMES.get(k, f"cluster {k}"))
                        for k, c in zip(top, COLOURS)],
               loc="upper left", bbox_to_anchor=((0.32 + 2 * size + 0.55) / W, (t - 0.10) / H), frameon=False,
               handletextpad=0.3, labelspacing=0.45, handlelength=0.8, title="cluster", title_fontsize=sfs.FONT_PT,
               alignment="left")
    nums["A"] = {"maps": [MDE_MAP, PHATE_MAP], "outside_view": {"MDE": out_m, "PHATE": out_p}, "top": top}

    # B known-pair enrichment of the top clusters
    btop = t - size - 0.55
    hB = 1.45
    n = len(top)
    axB = sfs.cond_axes(fig, 0.60, btop - hB, n, hB)
    axB.set_ylim(0.7, 300)
    V4.log_ticks(axB, [1, 10, 100])
    for i, k in enumerate(top):
        axB.bar(i, S.loc[k, "enrichment"] - 0.7, sfs.BAR_FRAC, bottom=0.7, color=COLOURS[i], alpha=sfs.ALPHA, lw=0)
    axB.axhline(1, **sfs.REFLINE, zorder=0)
    axB.set_xticks(range(n))
    axB.set_xticklabels([NAMES.get(k, str(k)) for k in top], rotation=45, ha="right", rotation_mode="anchor")
    axB.set_ylabel("Known-pair enrichment\nover random genes")
    axB.legend(handles=[Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="random genes (= 1)")],
               loc="upper right", frameon=False, borderaxespad=0.2, handlelength=1.4)
    V4.letter(fig, 0.02, btop + 0.25, "B")
    nums["B"] = {NAMES.get(k, str(k)): {"cluster": int(k), "genes": int(S.loc[k, "genes"]),
                                        "pairs_inside": int(S.loc[k, "pairs_inside"]),
                                        "enrichment": round(float(S.loc[k, "enrichment"]), 1)} for k in top}

    # C compact clusters on small MDE maps
    s2 = 1.20
    cx0 = 2.95
    xl, yl = limits(X_mde)
    hyp = m["hyp"][rows]
    nums["C"] = {}
    for i, (k, lab, val) in enumerate(COMPACT):
        r, c = divmod(i, 3)
        ax = sfs.square_axes(fig, cx0 + c * (s2 + 0.25), btop - 0.10 - s2 - r * (s2 + 0.42), s2)
        both = (cl == k) & pc & mc
        y = np.asarray(m["labels"][lab][0], object)[rows]
        if val is None:
            vc = pd.Series(y[cl == k]).value_counts()
            val = vc.index[0]
        isk = both & (y == val)
        isu = both & hyp & ~isk
        other = both & ~isk & ~isu
        ax.scatter(X_mde[:, 0], X_mde[:, 1], s=0.3, color=LIGHT, lw=0, rasterized=True)
        ax.scatter(X_mde[other, 0], X_mde[other, 1], s=9, color=sfs.CONTROL, alpha=0.8, lw=0, zorder=3)
        ax.scatter(X_mde[isu, 0], X_mde[isu, 1], s=11, color=UNCHAR, alpha=0.9, lw=0, zorder=4)
        ax.scatter(X_mde[isk, 0], X_mde[isk, 1], s=11, color=KNOWN, alpha=0.9, lw=0, zorder=5)
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(NAMES.get(k, str(k)), fontsize=sfs.FONT_PT, pad=2)
        nums["C"][NAMES.get(k, str(k))] = {"cluster": int(k), "genes": int((cl == k).sum()), "compact_members": int(both.sum()),
                                           "label": lab, "value": str(val), "carrying": int(isk.sum()),
                                           "uncharacterised": int(isu.sum())}
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=KNOWN, alpha=0.9, label="carries the label"),
                        Line2D([], [], ls="", marker="o", ms=4, color=UNCHAR, alpha=0.9, label="uncharacterised"),
                        Line2D([], [], ls="", marker="o", ms=4, color=sfs.CONTROL, alpha=0.8, label="other member")],
               loc="upper left", bbox_to_anchor=((cx0 + 2 * (s2 + 0.25)) / W, (btop - 0.10 - s2 - 0.42 - 0.15) / H),
               ncol=1, frameon=False, handletextpad=0.3, labelspacing=0.6)
    V4.letter(fig, cx0 - 0.30, btop + 0.25, "C")
    allc = pd.Series(cl).value_counts()
    nums["compact_rule_all"] = {int(k): int(((cl == k) & pc & mc).sum()) for k in allc.index
                                if 15 <= allc[k] <= 150 and ((cl == k) & pc & mc).sum() >= 15}
    nums["clusters"] = int(len(allc))
    nums["pairs_total"] = int(len(P))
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
    json.dump(nums, open(os.path.join(args.out, "numbers_v12.json"), "w"), indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
