"""Paper figure 1, version 17 (Einar, 2026-12-03): ParaScape labels genes from integrated data.

What changed from v16, all four of Einar's requests of 2026-12-03 that touch this figure:

* the gene map moves here from figure 2, as panel B, immediately after the schematic and before
  the evidence-combination panels: every panel of this figure is drawn from the matrix that map
  lays out, so the map belongs where the data are introduced. It is the map
  `cluster_search.choose_map` chose (the most trustworthy map among the near-ties) and it is
  coloured by the KNOWN compartment, in the same eight categories and the same order as the
  confusion matrix in panel D, so the two read as one claim: known compartments sit together in
  the integrated space, and the model reads them back out;
* the box plot in the per-gene panel becomes bars with every point. Einar asked for violins and
  restated the house rule in the same breath; each group here holds eleven label classes, and at
  twenty or fewer the house rule is bars plus every point, not a violin;
* the compartment confusion matrix is drawn as a CIRCLE heatmap (parascape.figstyle), colour for
  the fraction and circle area for the number of held-out genes behind the cell.

strip + A schematic
B the gene map, coloured by known compartment
C per-gene evidence: UpSet plot - F1 on held-out gene families (bar = mean over the eleven label
  classes, with every class as a point) for single types and the best combinations, ParaScape and
  shuffled labels; the matrix below marks the types each column uses
D compartment confusion as a circle heatmap: colour = share of held-out genes of a known
  compartment predicted into each compartment, area = how many genes stand behind the cell
E pairwise evidence: UpSet plot - prediction of known interacting pairs (held-out pairs; average
  precision against degree-matched decoy pairs) for every combination of pairwise types
F precision-recall on held-out genes, all labels pooled; G the same per label class

Plots only. C and E from fig1_v16_compute.py (`parascape.evidence_combinations`) in
paper_figs_v16/data; D, F and G from cluster_fig_v7/data (v7_inputs.py,
`parascape.label_benchmark`); B from cluster_fig_v14/data (`parascape.cluster_search.choose_map`,
`parascape.methods.label_transfer`).

    python -I fig1_v17.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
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
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from parascape import evidence_combinations as EC  # noqa: E402
from parascape import figstyle as PFS  # noqa: E402
from parascape import label_benchmark as LB  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v17"
DATA = "/media/carruthers/mnt2/parascape/paper_figs_v16/data"
V14DATA = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
V7DATA = V7.V7DATA
NAVY = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#9CC3E4", "#2F6FB0", "#0B1F4D"])
GREY, PARA, ALONE = V7.GREY, V7.PARA, V7.ALONE
LIGHT = "#D9D9D9"
DOT_ON, DOT_OFF = "#222222", "#DDDDDD"
#: matrix row names (short; spelled out in the legend)
TYPE_SHORT = {"RNA-seq": "RNA-seq", "MS abundance": "MS abundance", "ribosome profiling": "ribosome profiling",
              "chromatin": "chromatin", "CRISPR fitness screens": "CRISPR fitness", "conservation": "conservation",
              "sequence / structure": "sequence/structure", "PTM": "PTM"}
PAIR_SHORT = {"IP-MS / proximity": "IP-MS/proximity", "crosslinks": "crosslinks", "co-mention": "co-mention",
              "co-expression": "co-expression", "profile": "ParaScape profile"}
TARGET_SHORT = {"CORUM, copied by orthology": "CORUM", "STRING, measured in Toxoplasma": "STRING"}
#: the eight compartments, in one order, used by the map key AND by both axes of the confusion
#: matrix. The abbreviations are spelled out in the legend (house rule).
COMP_SHORT = {"nucleus": "nuc", "cytosol": "cyt", "mitochondrion": "mito", "apicoplast": "apico", "ER": "ER",
              "Golgi / vesicles": "Golgi", "apical secretory": "apical", "pellicle / PM / IMC": "pell"}
#: house categorical palette, in order; the eighth slot is teal rather than the maroon, which is
#: a brown and brown is never used.
COMP_COLOURS = ["#B02418", "#E8912A", "#35A7DE", "#1E7D3C", "#6B3F9E", "#C2185B", "#2B4E9B", "#0A9878"]


# ------------------------------------------------------------------------------------ B: the map
def gene_map():
    """The chosen map, and the known compartment of every gene that has one."""
    M = pd.read_csv(os.path.join(V14DATA, "map.csv"))
    method = M["map"].iloc[0].split("__")[1]
    C = pd.read_csv(os.path.join(V14DATA, "label_calls.csv"), low_memory=False)
    N = C[(C["label"] == "hyperLOPIT niche") & C["known"].notna()]
    comp = N.set_index("gene_id")["known"].map(LB.coarse_compartment)
    return M, method, comp


def panel_b(fig, nums, left, top, size, key_left, key_w):
    M, method, comp = gene_map()
    X = M[["x", "y"]].to_numpy(float)
    ax = sfs.square_axes(fig, left, top - size, size)
    ax.scatter(X[:, 0], X[:, 1], s=0.5, color=LIGHT, lw=0, rasterized=True)
    pos = {g: i for i, g in enumerate(M["gene_id"])}
    counts = {}
    for name, col in zip(COMP_SHORT, COMP_COLOURS):
        idx = [pos[g] for g in comp[comp == name].index if g in pos]
        counts[name] = len(idx)
        ax.scatter(X[idx, 0], X[idx, 1], s=2.2, color=col, alpha=sfs.ALPHA, lw=0, rasterized=True, zorder=3)
    lo, hi = np.quantile(X, 0.004, axis=0), np.quantile(X, 0.996, axis=0)
    pad = (hi - lo) * 0.04
    ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0])
    ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(f"{method} 1")
    ax.set_ylabel(f"{method} 2")
    axk = sfs.free_axes(fig, key_left, top - size, key_w, size, kind="other")
    axk.set_axis_off()
    axk.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.5, color=c, alpha=sfs.ALPHA, label=COMP_SHORT[n])
                        for n, c in zip(COMP_SHORT, COMP_COLOURS)]
               + [Line2D([], [], ls="", marker="o", ms=2.5, color=LIGHT, label="no known")],
               loc="center left", frameon=False, handletextpad=0.3, labelspacing=0.45, borderaxespad=0.0,
               handlelength=0.4)
    nums["B"] = {"map": M["map"].iloc[0], "genes": int(len(M)), "with_known_compartment": int(sum(counts.values())),
                 "per_compartment": counts}


# ------------------------------------------------------------- C and E: UpSet intersection matrix
def matrix(ax, cols_types, rows):
    """UpSet intersection matrix: a dot per (row, column), filled when the column uses the row."""
    n = len(cols_types)
    for j in range(n):
        on = [i for i, r in enumerate(rows) if r in cols_types[j]]
        ax.scatter([j] * len(rows), range(len(rows)), s=14, color=DOT_OFF, lw=0, zorder=1)
        if on:
            ax.scatter([j] * len(on), on, s=14, color=DOT_ON, lw=0, zorder=3)
            ax.plot([j, j], [min(on), max(on)], color=DOT_ON, lw=1.0, zorder=2)
    for i in range(0, len(rows), 2):
        ax.axhspan(i - 0.5, i + 0.5, color="#F3F3F3", lw=0, zorder=0)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_yticks(range(len(rows)))
    ax.set_xticks([])
    for s in ("top", "right", "bottom", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)


def panel_c(fig, nums, left, top, slot):
    F = pd.read_csv(os.path.join(DATA, "per_gene_f1.csv"))
    shown = json.load(open(os.path.join(DATA, "per_gene_shown.json")))["shown"]
    per = F.groupby(["configuration", "label"])["f1"].mean().reset_index()   # shuffled: mean of the seeds
    vals = {c: per[per["configuration"] == c]["f1"].to_numpy() for c in shown}
    rows = list(EC.PER_GENE) + ["pair counts"]
    types = []
    for c in shown:
        t = set(EC.combination_types(c)) if c != "shuffled labels" else set(EC.PER_GENE)
        if c == EC.PARASCAPE:
            t |= {"pair counts"}
        types.append(t)
    n = len(shown)
    hb, rh = 1.25, 0.165
    ax = sfs.free_axes(fig, left, top - hb, n * slot, hb, kind="other")
    ax.set_ylim(0, 0.85)
    rng = np.random.default_rng(0)
    # Eleven label classes per configuration: at or below twenty points the house rule is a bar
    # with every point drawn over it, not a violin and not a box.
    for j, c in enumerate(shown):
        col = PARA if c == EC.PARASCAPE else GREY if c == "shuffled labels" else ALONE
        v = vals[c]
        ax.bar(j, float(np.mean(v)), sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0, zorder=1)
        sfs.jitter_points(ax, j, v, col, s=3.0, rng=rng, width=sfs.BAR_FRAC * 0.8)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_yticks([0, 0.25, 0.5, 0.75])
    ax.set_yticklabels(["0", "0.25", "0.5", "0.75"])
    ax.set_xticks([])
    ax.set_ylabel("F1, held-out\ngene families")
    ax.legend(handles=[Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="ParaScape"),
                       Patch(color=ALONE, alpha=sfs.ALPHA, lw=0, label="per-gene types"),
                       Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="shuffled labels")],
              loc="upper right", frameon=False, handlelength=1.0, labelspacing=0.2, borderaxespad=0.2)
    axm = sfs.free_axes(fig, left, top - hb - 0.06 - rh * len(rows), n * slot, rh * len(rows), kind="other")
    matrix(axm, types, rows)
    axm.set_yticklabels([TYPE_SHORT.get(r, r) for r in rows])
    m = F[F["arm"] == "real"].groupby("configuration")["f1"].mean()
    nums["C"] = {"shown": [{"configuration": c, "mean_f1": round(float(np.mean(vals[c])), 3),
                            "median_f1": round(float(np.median(vals[c])), 3), "labels": int(len(vals[c]))}
                           for c in shown],
                 "combinations_scored": int(len(m)), "best_without_parascape": str(m.drop(EC.PARASCAPE).idxmax())}
    return hb + 0.06 + rh * len(rows)


def panel_e(fig, nums, left, top, slot):
    R = pd.read_csv(os.path.join(DATA, "pairwise_scores.csv"))
    targets = list(TARGET_SHORT)
    first = R[R["target"] == targets[0]].set_index("combination")
    order = list(first.drop(index="shuffled labels").sort_values("average_precision", ascending=False).index) + \
        ["shuffled labels"]
    rows = list(EC.PAIRWISE) + ["profile"]
    types = []
    for c in order:
        t = set(c.split(" + ")) if c not in (EC.PARASCAPE, "shuffled labels") else set(rows)
        types.append(t)
    n = len(order)
    hb, gap, rh = 0.78, 0.10, 0.165
    y = top
    nums["E"] = {}
    for k, tg in enumerate(targets):
        S = R[R["target"] == tg].set_index("combination").reindex(order)
        ax = sfs.free_axes(fig, left, y - hb, n * slot, hb, kind="other")
        for j, c in enumerate(order):
            col = PARA if c == EC.PARASCAPE else GREY if c == "shuffled labels" else ALONE
            r = S.loc[c]
            ax.bar(j, r["average_precision"], sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
            ax.errorbar(j, r["average_precision"],
                        yerr=[[r["average_precision"] - r["ap_lo"]], [r["ap_hi"] - r["average_precision"]]],
                        color="black", lw=0.7, capsize=1.2)
        ax.axhline(float(S["chance"].iloc[0]), **sfs.REFLINE)
        ax.set_xlim(-0.5, n - 0.5)
        ax.set_ylim(0, 1.0)
        ax.set_yticks([0, 0.5, 1.0])
        ax.set_yticklabels(["0" if k == len(targets) - 1 else "", "0.5", "1"])
        ax.set_xticks([])
        ax.text(n - 0.6, 0.97, TARGET_SHORT[tg], ha="right", va="top", fontsize=sfs.FONT_PT)
        if k == 0:
            ax.set_ylabel("Average precision,\nheld-out pairs", y=0.0 if len(targets) == 2 else 0.5)
        nums["E"][TARGET_SHORT[tg]] = S[["average_precision", "ap_lo", "ap_hi", "auroc", "chance", "test_pairs",
                                         "test_positives", "pairs_with_evidence"]].round(3).reset_index().to_dict(
                                             "records")
        y -= hb + gap
    axm = sfs.free_axes(fig, left, y + gap - 0.06 - rh * len(rows), n * slot, rh * len(rows), kind="other")
    matrix(axm, types, rows)
    axm.set_yticklabels([PAIR_SHORT[r] for r in rows])
    return top - (y + gap - 0.06 - rh * len(rows))


# -------------------------------------------------------------- F and G: precision-recall curves
def panel_f(fig, nums, left, top, sq):
    C = pd.read_csv(os.path.join(V7DATA, "pr_curves.csv"))
    AP = pd.read_csv(os.path.join(V7DATA, "average_precision.csv")).set_index(["method", "group"])[
        "average_precision"]
    ax = sfs.square_axes(fig, left, top - sq, sq)
    hand = []
    for m, col in V7.CURVES[::-1]:
        d = C[(C["method"] == m) & (C["group"] == "all labels")]
        ax.plot(d["recall"], d["precision"], color=col, lw=sfs.DATA_LW, alpha=sfs.ALPHA if m != "ParaScape" else 0.9)
    for m, col in V7.CURVES:
        hand.append(Line2D([], [], color=col, lw=1.4, alpha=sfs.ALPHA, label=f"{m} ({AP[(m, 'all labels')]:.2f})"))
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.02)
    for f in (ax.set_xticks, ax.set_yticks):
        f([0, 0.5, 1.0])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_yticklabels(["0", "0.5", "1"])
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    ax.legend(handles=hand, loc="upper left", bbox_to_anchor=(-0.42, -0.30), frameon=False, handlelength=1.2,
              title="average precision", title_fontsize=sfs.FONT_PT, alignment="left", labelspacing=0.25,
              borderaxespad=0.0)
    nums["F"] = {m: round(float(AP[(m, "all labels")]), 3) for m, _c in V7.CURVES}
    return C, AP


def panel_g(fig, nums, C, AP, left, top, s2, gap):
    nums["G"] = {}
    for k, cl in enumerate(V5.CLASSES5):
        ax = sfs.square_axes(fig, left + k * (s2 + gap), top - s2, s2)
        for m, col in V7.CURVES[::-1]:
            d = C[(C["method"] == m) & (C["group"] == cl)]
            ax.plot(d["recall"], d["precision"], color=col, lw=0.9, alpha=sfs.ALPHA if m != "ParaScape" else 0.9)
        ax.set_xlim(0, 1.0)
        ax.set_ylim(0, 1.02)
        ax.set_xticks([0, 0.5, 1.0])
        ax.set_yticks([0, 0.5, 1.0])
        ax.set_xticklabels(["0", "", "1"])
        ax.set_yticklabels(["0", "0.5", "1"])
        ax.tick_params(labelleft=(k == 0))
        ax.set_title(cl.replace("interaction modules", "interaction"), fontsize=sfs.FONT_PT, pad=2)
        if k == 0:
            ax.set_ylabel("Precision")
        if k == 2:
            ax.set_xlabel("Recall", x=1.05)
        nums["G"][cl] = {m: round(float(AP[(m, cl)]), 3) for m, _c in V7.CURVES}


# ---------------------------------------------------------- D: compartment confusion, as circles
def panel_d(fig, nums, left, top, cell):
    """Colour = the share of a compartment predicted into each compartment; area = the genes behind it."""
    G = pd.read_csv(os.path.join(V7DATA, "compartment_confusion_genes.csv"))
    order = list(COMP_SHORT)
    X = pd.crosstab(G["known"], G["predicted"]).reindex(index=order, columns=order, fill_value=0).to_numpy(float)
    R = LB.confusion_matrix(G, order).to_numpy(float)
    n = len(order)
    norm = Normalize(0, 1)
    ax = sfs.heatmap_axes(fig, left, top - cell * n, n, n, cell_in=cell)
    # What backs a cell of a row-normalised confusion matrix is the row: a share of 0.5 read off
    # six held-out genes is not the same claim as a share of 0.5 read off thirty-two, so the area
    # is the number of held-out genes of the KNOWN compartment. A compartment with no held-out
    # gene could not be tested at all: NaN, so no circle and a cross. Every other cell is a
    # result, a zero included, and keeps a full-size circle at the pale end of the scale.
    known_n = X.sum(axis=1)
    V = np.where(known_n[:, None] > 0, R, np.nan)
    S = np.repeat(known_n[:, None], n, axis=1)
    scale = PFS.circle_heatmap(ax, V, S, NAVY, norm, cell_in=cell)
    ax.set_yticklabels([COMP_SHORT[o] for o in order])
    ax.set_xticklabels([COMP_SHORT[o] for o in order], rotation=90)
    ax.set_ylabel("Known", labelpad=2)
    ax.set_xlabel("Predicted", labelpad=2)
    V5.colourbar(fig, (left + cell * n + 0.10, top - cell * n, 0.07, cell * n), NAVY, norm, [0, 0.5, 1],
                 ["0", "0.5", "1"], "Fraction")
    # The colour bar says what the colour means; the size key says what the area means, and the
    # cross says a compartment had no held-out gene to test.
    axk = sfs.free_axes(fig, left, top - cell * n - 1.28, 0.70, 0.62, kind="other")
    PFS.circle_size_key(axk, scale, title="genes")
    nums["D"] = {"genes": int(len(G)), "per_known": dict(zip(order, X.sum(axis=1).astype(int).tolist())),
                 "diagonal": {k: round(float(R[i, i]), 2) for i, k in enumerate(order)},
                 "accuracy": round(float(np.trace(X) / X.sum()), 3),
                 "circle_area_rule": scale.rule, "largest_circle_genes": int(round(scale.support_max))}


# ---------------------------------------------------------------------------------------- figure
def figure1(nums):
    W, H = 7.5, 10.48
    fig = sfs.figure(W, H)
    axS = sfs.free_axes(fig, 0.05, H - 0.60, W - 0.10, 0.55, kind="schematic")
    V4.workflow_strip(axS, {"Integrate", "Annotate", "Predict"}, W - 0.10)
    tA = H - 0.72
    hA, mapsize = 1.40, 1.90
    axA = sfs.free_axes(fig, 0.15, tA - hA, 4.30, hA, kind="schematic")
    V5.schematic_v5(axA, 4.30, hA)
    sfs.tight_schematic(axA)
    V7.letter(fig, 0.02, H - 0.62, "A")
    panel_b(fig, nums, 4.80, tA, mapsize, 6.78, 0.55)
    V7.letter(fig, 4.55, H - 0.62, "B")
    # C per-gene UpSet (left) and D compartment confusion (right)
    tB = tA - mapsize - 0.30
    hC = panel_c(fig, nums, 1.30, tB, 0.22)
    V7.letter(fig, 0.02, tB + 0.12, "C")
    panel_d(fig, nums, 5.88, tB - 0.02, 0.150)
    V7.letter(fig, 5.50, tB + 0.12, "D")
    # E pairwise UpSet (left) and F pooled precision-recall (right)
    tC = tB - hC - 0.30
    slotc = 0.19
    hE = panel_e(fig, nums, 1.30, tC, slotc)
    V7.letter(fig, 0.02, tC + 0.12, "E")
    dx = 1.30 + 17 * slotc + 0.95
    C, AP = panel_f(fig, nums, dx, tC - 0.05, 1.30)
    V7.letter(fig, dx - 0.55, tC + 0.12, "F")
    tE = tC - hE - 0.45
    panel_g(fig, nums, C, AP, 0.55, tE, 0.98, 0.17)
    V7.letter(fig, 0.02, tE + 0.20, "G")
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    V4.style()
    nums = {}
    fig = figure1(nums)
    probs = sfs.check_figure(fig)
    print("fig1 v17 check_figure:", probs if probs else "clean")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(a.out, f"fig1_v17.{ext}"), dpi=300)
    json.dump(nums, open(os.path.join(a.out, "fig1_v17_numbers.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
