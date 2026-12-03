"""Paper figure 1, version 16 (Einar, 2026-12-02): ParaScape labels genes from integrated data.

strip + A schematic
B per-gene evidence: UpSet plot - F1 on held-out gene families (box over labels) for single types and the best
  combinations, ParaScape and shuffled labels; the matrix below marks the types each column uses
C pairwise evidence: UpSet plot - prediction of known interacting pairs (held-out pairs; average precision
  against degree-matched decoy pairs) for every combination of pairwise types, ParaScape and shuffled labels
D precision-recall on held-out genes, all labels pooled; E the same per label class; F compartment confusion

Plots only. B and C from fig1_v16_compute.py (`parascape.evidence_combinations`) in paper_figs_v16/data; D-F
from cluster_fig_v7/data (v7_inputs.py, `parascape.label_benchmark`).

    python -I fig1_v16.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
for p in (os.path.dirname(os.path.dirname(HERE)), HERE):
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
from parascape import label_benchmark as LB  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v16"
DATA = os.path.join(OUT, "data")
V7DATA = V7.V7DATA
NAVY = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#9CC3E4", "#2F6FB0", "#0B1F4D"])
GREY, PARA, ALONE = V7.GREY, V7.PARA, V7.ALONE
DOT_ON, DOT_OFF = "#222222", "#DDDDDD"
#: matrix row names (short; spelled out in the legend)
TYPE_SHORT = {"RNA-seq": "RNA-seq", "MS abundance": "MS abundance", "ribosome profiling": "ribosome profiling",
              "chromatin": "chromatin", "CRISPR fitness screens": "CRISPR fitness", "conservation": "conservation",
              "sequence / structure": "sequence/structure", "PTM": "PTM"}
PAIR_SHORT = {"IP-MS / proximity": "IP-MS/proximity", "crosslinks": "crosslinks", "co-mention": "co-mention",
              "co-expression": "co-expression", "profile": "ParaScape profile"}
TARGET_SHORT = {"CORUM, copied by orthology": "CORUM", "STRING, measured in Toxoplasma": "STRING"}
COMP_SHORT = {"nucleus": "nuc", "cytosol": "cyt", "mitochondrion": "mito", "apicoplast": "apico", "ER": "ER",
              "Golgi / vesicles": "Golgi", "apical secretory": "apical", "pellicle / PM / IMC": "pell"}


def matrix(ax, cols_types, rows, x0=0):
    """UpSet intersection matrix: a dot per (row, column), filled when the column uses the row, joined by a line."""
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


def panel_b(fig, nums, left, top, slot):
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
    rng = np.random.default_rng(0)
    for j, c in enumerate(shown):
        col = PARA if c == EC.PARASCAPE else GREY if c == "shuffled labels" else ALONE
        sfs.cond_plot(ax, [vals[c]], colors=[col], kind="box", rng=rng) if False else None
        v = vals[c]
        ax.boxplot([v], positions=[j], widths=sfs.BAR_FRAC, patch_artist=True, showfliers=False, whis=(5, 95),
                   medianprops=dict(color="black", lw=sfs.MEDIAN_LW),
                   boxprops=dict(facecolor=col, edgecolor=col, lw=0.6, alpha=sfs.ALPHA),
                   whiskerprops=dict(color="black", lw=0.8), capprops=dict(color="black", lw=0.8))
        ax.scatter(j + rng.uniform(-0.2, 0.2, len(v)), v, s=3, color=col, alpha=sfs.ALPHA, lw=0, zorder=3)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(0, 0.85)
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
    nums["B"] = {"shown": [{"configuration": c, "median_f1": round(float(np.median(vals[c])), 3),
                            "mean_f1": round(float(np.mean(vals[c])), 3), "labels": int(len(vals[c]))} for c in shown],
                 "combinations_scored": int(len(m)), "best_without_parascape": str(m.drop(EC.PARASCAPE).idxmax())}
    return hb + 0.06 + rh * len(rows)


def panel_c(fig, nums, left, top, slot):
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
    nums["C"] = {}
    for k, tg in enumerate(targets):
        S = R[R["target"] == tg].set_index("combination").reindex(order)
        ax = sfs.free_axes(fig, left, y - hb, n * slot, hb, kind="other")
        for j, c in enumerate(order):
            col = PARA if c == EC.PARASCAPE else GREY if c == "shuffled labels" else ALONE
            r = S.loc[c]
            ax.bar(j, r["average_precision"], sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
            ax.errorbar(j, r["average_precision"], yerr=[[r["average_precision"] - r["ap_lo"]], [r["ap_hi"] - r["average_precision"]]],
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
        nums["C"][TARGET_SHORT[tg]] = S[["average_precision", "ap_lo", "ap_hi", "auroc", "chance", "test_pairs",
                                         "test_positives", "pairs_with_evidence"]].round(3).reset_index().to_dict("records")
        y -= hb + gap
    axm = sfs.free_axes(fig, left, y + gap - 0.06 - rh * len(rows), n * slot, rh * len(rows), kind="other")
    matrix(axm, types, rows)
    axm.set_yticklabels([PAIR_SHORT[r] for r in rows])
    return top - (y + gap - 0.06 - rh * len(rows))


def panel_d(fig, nums, left, top, sq, W, H):
    C = pd.read_csv(os.path.join(V7DATA, "pr_curves.csv"))
    AP = pd.read_csv(os.path.join(V7DATA, "average_precision.csv")).set_index(["method", "group"])["average_precision"]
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
    nums["D"] = {m: round(float(AP[(m, "all labels")]), 3) for m, _c in V7.CURVES}
    return C, AP


def panel_e(fig, nums, C, AP, left, top, s2, gap):
    nums["E"] = {}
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
        nums["E"][cl] = {m: round(float(AP[(m, cl)]), 3) for m, _c in V7.CURVES}


def panel_f(fig, nums, left, top, cell):
    G = pd.read_csv(os.path.join(V7DATA, "compartment_confusion_genes.csv"))
    order = list(COMP_SHORT)
    X = pd.crosstab(G["known"], G["predicted"]).reindex(index=order, columns=order, fill_value=0)
    R = LB.confusion_matrix(G, order).to_numpy(float)
    n = len(order)
    ax = sfs.heatmap_axes(fig, left, top - cell * n, n, n, cell_in=cell)
    ax.imshow(R, cmap=NAVY, norm=Normalize(0, 1), aspect="auto", extent=(-0.5, n - 0.5, n - 0.5, -0.5))
    ax.set_yticks(range(n))
    ax.set_yticklabels([o.replace(" / ", "/") for o in order])
    ax.set_xticks(range(n))
    ax.set_xticklabels([COMP_SHORT[o] for o in order], rotation=90)
    ax.set_ylabel("Known", labelpad=2)
    ax.set_xlabel("Predicted", labelpad=2)
    V5.heat_axes_off(ax)
    V5.colourbar(fig, (left + cell * n + 0.12, top - cell * n, 0.07, cell * n), NAVY, Normalize(0, 1), [0, 0.5, 1],
                 ["0", "0.5", "1"], "Fraction")
    nums["F"] = {"genes": int(len(G)), "per_known": X.sum(axis=1).to_dict(),
                 "diagonal": {k: round(float(R[i, i]), 2) for i, k in enumerate(order)},
                 "accuracy": round(float(np.trace(X.to_numpy()) / X.to_numpy().sum()), 3)}


def figure1(nums):
    W, H = 7.5, 10.30
    fig = sfs.figure(W, H)
    axS = sfs.free_axes(fig, 0.05, H - 0.60, W - 0.10, 0.55, kind="schematic")
    V4.workflow_strip(axS, {"Integrate", "Annotate", "Predict"}, W - 0.10)
    hA = 1.40
    tA = H - 0.72
    axA = sfs.free_axes(fig, 0.15, tA - hA, 4.30, hA, kind="schematic")
    V5.schematic_v5(axA, 4.30, hA)
    sfs.tight_schematic(axA)
    V7.letter(fig, 0.02, H - 0.62, "A")
    # F confusion matrix, right of A
    cell = 0.16
    fx = 5.75
    panel_f(fig, nums, fx, tA - 0.02, cell)
    V7.letter(fig, 4.62, H - 0.62, "F")
    # B per-gene UpSet
    tB = tA - 2.08
    slot = 0.30
    hB = panel_b(fig, nums, 1.30, tB, slot)
    V7.letter(fig, 0.02, tB + 0.12, "B")
    # C pairwise UpSet (left) and D pooled precision-recall (right)
    tC = tB - hB - 0.30
    slotc = 0.19
    hC = panel_c(fig, nums, 1.30, tC, slotc)
    V7.letter(fig, 0.02, tC + 0.12, "C")
    dx = 1.30 + 17 * slotc + 0.95
    C, AP = panel_d(fig, nums, dx, tC - 0.05, 1.30, W, H)
    V7.letter(fig, dx - 0.55, tC + 0.12, "D")
    # E per label class, one row
    tE = tC - hC - 0.45
    s2 = 0.98
    panel_e(fig, nums, C, AP, 0.55, tE, s2, 0.17)
    V7.letter(fig, 0.02, tE + 0.20, "E")
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    V4.style()
    nums = {}
    fig = figure1(nums)
    probs = sfs.check_figure(fig)
    print("fig1 check_figure:", probs if probs else "clean")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(a.out, f"fig1.{ext}"), dpi=300)
    json.dump(nums, open(os.path.join(a.out, "fig1_numbers.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
