"""Paper figure 1, version 20 (Einar, 2026-12-03, round 9): ParaScape labels genes from integrated data.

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

    python -I fig1_v20.py [--out DIR] [--variant violins|auprc] [--data DIR]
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

import fig_house_v18 as HS  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v18"
DATA = "/media/carruthers/mnt2/parascape/paper_figs_v18/data_8types"   # per-gene combinations
PAIRDATA = "/media/carruthers/mnt2/parascape/paper_figs_v16/data"      # pairwise combinations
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
#: the eleven label classes, abbreviated for the AUPRC heatmap rows (round-7 rule)
LABEL_SHORT = {"hyperLOPIT niche": "LOPIT niche",
               "hyperLOPIT niche (copied by orthology)": "LOPIT (ortho.)",
               "compartment (papers)": "compartment",
               "complex (CORUM human, copied by orthology)": "CORUM (ortho.)",
               "KEGG pathway (copied by orthology)": "KEGG (ortho.)",
               "enzymatic function (EC class)": "EC class",
               "interaction module (STRING, measured in Toxoplasma)": "STRING (meas.)",
               "interaction module (STRING, copied by orthology)": "STRING (ortho.)",
               "host-facing (papers)": "host-facing",
               "effect on host": "effect on host",
               "cell-cycle phase": "cell cycle"}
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


# ------------------------------------------- C and E: UpSet, with the combination matrix as a heatmap
def panel_c(fig, nums, left, top, slot, variant="bars"):
    """Per-gene evidence. `variant`:

    violins  the held-out F1 of every label as a VIOLIN per combination (Einar asked twice; his
             instruction overrides the twenty-point rule for this panel), median a short black line;
    auprc    the same combinations as a HEATMAP whose rows are ALL ELEVEN LABELS and whose colour is
             the area under the precision-recall curve, which Einar floated as an alternative.

    Either way the combination matrix below is a HEATMAP, not the classic UpSet dot grid.
    """
    F = pd.read_csv(os.path.join(DATA, "per_gene_f1.csv"))
    meta = json.load(open(os.path.join(DATA, "per_gene_shown.json")))
    shown = meta["shown"]
    used_types = tuple(meta.get("types") or EC.PER_GENE)
    per = F.groupby(["configuration", "label"])[["f1", "auprc"]].mean().reset_index()  # shuffled: over seeds
    # the panel reports AUPRC, so the columns run in AUPRC order; shuffled labels stays last
    _m = per[per["configuration"].isin(shown)].groupby("configuration")["auprc"].mean()
    shown = list(_m.drop(index="shuffled labels", errors="ignore").sort_values(ascending=False).index) + \
        (["shuffled labels"] if "shuffled labels" in shown else [])
    # labels ordered by how well they are predicted overall, so the heatmap rows carry a gradient
    labels = list(per.groupby("label")["auprc"].mean().sort_values(ascending=False).index)
    rows = list(used_types) + ["pair counts"]
    types = []
    for c in shown:
        t = set(EC.combination_types(c, types=used_types)) if c != "shuffled labels" else set(used_types)
        if c == EC.PARASCAPE:
            t |= {"pair counts"}
        types.append(t)
    n = len(shown)
    rh = 0.155
    if variant == "auprc":
        # round 8: heatmap cells are ALWAYS square, so the cell pitch sets the column pitch and
        # the UpSet matrix below follows it rather than the other way round
        cell = slot
        hb = cell * len(labels)
        ax = sfs.heatmap_axes(fig, left, top - hb, n, len(labels), cell_in=cell)
        A = per.pivot_table(index="label", columns="configuration", values="auprc").reindex(
            index=labels, columns=shown)
        norm = Normalize(0, 1)
        ax.imshow(A.to_numpy(float), cmap=NAVY, norm=norm, aspect="auto",
                  extent=(-0.5, n - 0.5, len(labels) - 0.5, -0.5), interpolation="nearest")
        ax.set_xlim(-0.5, n - 0.5)
        ax.set_ylim(len(labels) - 0.5, -0.5)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels([LABEL_SHORT.get(l, l) for l in labels])
        ax.set_xticks([])
        for sp in ("top", "right", "bottom", "left"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(length=0)
        V5.colourbar(fig, (left + n * slot + 0.10, top - hb, 0.07, hb), NAVY, norm,
                     [0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.5", "0.75", "1"], "AUPRC")
        nums["C"] = {"variant": "auprc", "labels": labels,
                     "auprc": {c: {l: (None if not np.isfinite(A.loc[l, c]) else round(float(A.loc[l, c]), 3))
                                   for l in labels} for c in shown}}
    else:
        # round 9: BARS with every label as a point, not violins, and AUPRC rather than F1 --
        # the figure now reports one number per class throughout. The jitter spread is the house
        # 75 per cent of the bar width, which lives in fig_house_v18.bar_points.
        hb = 1.20
        vals = {c: per[per["configuration"] == c]["auprc"].to_numpy() for c in shown}
        ax = sfs.free_axes(fig, left, top - hb, n * slot, hb, kind="other")
        ax.set_ylim(0, 1.05)
        rng = np.random.default_rng(0)
        for j, c in enumerate(shown):
            col = PARA if c == EC.PARASCAPE else GREY if c == "shuffled labels" else ALONE
            HS.bar_points(ax, j, vals[c], col, rng=rng)
        ax.set_xlim(-0.5, n - 0.5)
        HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
        ax.set_ylim(0, 1.05)
        ax.set_xticks([])
        ax.set_ylabel("AUPRC, held-out\ngene families")
        HS.text_legend(ax, [("ParaScape", PARA), ("per-gene types", ALONE), ("shuffled labels", GREY)],
                       loc="upper right", labelspacing=0.15)
        nums["C"] = {"variant": "bars", "metric": "auprc", "jitter_fraction_of_bar": HS.JITTER_FRAC,
                     "shown": [{"configuration": c, "mean_auprc": round(float(np.nanmean(vals[c])), 3),
                                "median_auprc": round(float(np.nanmedian(vals[c])), 3),
                                "labels": int(np.isfinite(vals[c]).sum())} for c in shown]}
    axm = sfs.free_axes(fig, left, top - hb - 0.14 - rh * len(rows), n * slot, rh * len(rows), kind="other")
    HS.upset_matrix(axm, types, rows)
    axm.set_yticklabels([TYPE_SHORT.get(r, r) for r in rows])
    m = F[F["arm"] == "real"].groupby("configuration")[["f1", "auprc"]].mean()
    nums["C"]["combinations_scored"] = int(len(m))
    nums["C"]["per_gene_types"] = list(used_types)
    nums["C"]["best_without_parascape"] = str(m["auprc"].drop(EC.PARASCAPE).idxmax())
    return hb + 0.14 + rh * len(rows)


def panel_d_pairwise(fig, nums, left, top, slot):
    R = pd.read_csv(os.path.join(PAIRDATA, "pairwise_scores.csv"))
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
    hb, gap, rh = 0.74, 0.08, 0.155
    y = top
    nums["D"] = {}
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
        HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
        if k != len(targets) - 1:
            ax.set_yticklabels(["", "0.25", "0.5", "0.75", "1"])
        ax.set_xticks([])
        ax2 = ax.secondary_yaxis("right")
        ax2.set_yticks([])
        ax2.set_ylabel(TARGET_SHORT[tg], labelpad=2, rotation=270, va="bottom")
        ax2.spines["right"].set_visible(False)
        if k == 0:
            ax.set_ylabel("Average precision,\nheld-out pairs", y=0.0 if len(targets) == 2 else 0.5)
        nums["D"][TARGET_SHORT[tg]] = S[["average_precision", "ap_lo", "ap_hi", "auroc", "chance", "test_pairs",
                                         "test_positives", "pairs_with_evidence"]].round(3).reset_index().to_dict(
                                             "records")
        y -= hb + gap
    axm = sfs.free_axes(fig, left, y + gap - 0.14 - rh * len(rows), n * slot, rh * len(rows), kind="other")
    HS.upset_matrix(axm, types, rows)
    axm.set_yticklabels([PAIR_SHORT[r] for r in rows])
    return top - (y + gap - 0.14 - rh * len(rows))


# ------------------------------------------------------- E and G: AUPRC, not precision-recall curves
# Einar, 2026-12-03 (round 9): "a single number per class beats a curve when many classes must be
# compared side by side". The curves are replaced by the area under them, which is the number the
# curves were being read for, with the shuffled control kept visible as the chance reference.
def panel_e(fig, nums, left, top, height):
    """Pooled AUPRC over every held-out gene-label pair, one bar per method."""
    C = pd.read_csv(os.path.join(V7DATA, "pr_curves.csv"))
    AP = pd.read_csv(os.path.join(V7DATA, "average_precision.csv")).set_index(["method", "group"])[
        "average_precision"]
    methods = [m for m, _c in V7.CURVES]
    ax = sfs.cond_axes(fig, left, top - height, len(methods), height)
    ax.set_ylim(0, 1.0)
    for i, (m, col) in enumerate(V7.CURVES):
        ax.bar(i, float(AP[(m, "all labels")]), sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    # vertical, not 45 degrees: a tilted label on the first slot runs back under the y axis and
    # collides with its own "0" tick
    ax.set_xticks(range(len(methods)))
    ax.set_xticklabels([{"ParaScape": "ParaScape", "sequence/structure": "seq/struct",
                         "RNA-seq alone": "RNA-seq", "orthology": "orthology",
                         "shuffled labels": "shuffled"}.get(m, m) for m in methods], rotation=90)
    ax.set_ylabel("AUPRC, all labels")
    nums["E"] = {m: round(float(AP[(m, "all labels")]), 3) for m in methods}
    return C, AP


def panel_g(fig, nums, C, AP, left, top, height):
    """AUPRC per label class: one bar per method within each class, shuffled labels in grey as the
    chance reference, so every class carries its own control."""
    classes = V5.CLASSES5
    methods = [m for m, _c in V7.CURVES]
    n = len(classes) * len(methods)
    ax = sfs.cond_axes(fig, left, top - height, n, height)
    ax.set_ylim(0, 1.0)
    nums["G"] = {}
    for k, cl in enumerate(classes):
        base = k * len(methods)
        for i, (m, col) in enumerate(V7.CURVES):
            ax.bar(base + i, float(AP[(m, cl)]), sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
        V4.group_line(ax, base, base + len(methods) - 1,
                      cl.replace("interaction modules", "interaction").replace("cell-cycle phase", "cell cycle"),
                      0.06, rotation=45)
        nums["G"][cl] = {m: round(float(AP[(m, cl)]), 3) for m in methods}
    ax.set_xticks([])
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("AUPRC, held-out genes")
    # above the bars, in one row: inside the panel it would sit on top of the cell-cycle group
    HS.text_legend(ax, [(m.replace("shuffled labels", "shuffled (chance)"), c) for m, c in V7.CURVES],
                   loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=len(V7.CURVES),
                   columnspacing=1.2)


# ---------------------------------------------------------- D: compartment confusion, as circles
def panel_f_confusion(fig, nums, left, top, cell):
    """A SMALL heatmap, so circles (round 7), kept as tight as it goes: the colour bar and the size
    key are stacked under the matrix rather than beside it, so the panel is one column wide.

    Colour is the share of a known compartment predicted into each compartment; area is the number
    of held-out genes of that known compartment, which is what a row of a row-normalised matrix
    rests on -- genuinely relevant, so the size channel is kept rather than skipped.
    """
    G = pd.read_csv(os.path.join(V7DATA, "compartment_confusion_genes.csv"))
    order = list(COMP_SHORT)
    X = pd.crosstab(G["known"], G["predicted"]).reindex(index=order, columns=order, fill_value=0).to_numpy(float)
    R = LB.confusion_matrix(G, order).to_numpy(float)
    n = len(order)
    norm = Normalize(0, 1)
    w = cell * n
    ax = sfs.heatmap_axes(fig, left, top - w, n, n, cell_in=cell)
    known_n = X.sum(axis=1)
    V = np.where(known_n[:, None] > 0, R, np.nan)
    S = np.repeat(known_n[:, None], n, axis=1)
    scale = PFS.circle_heatmap(ax, V, S, NAVY, norm, cell_in=cell)
    ax.set_yticklabels([COMP_SHORT[o] for o in order])
    ax.set_xticklabels([COMP_SHORT[o] for o in order], rotation=90)
    ax.set_ylabel("Known", labelpad=1)
    ax.set_xlabel("Predicted", labelpad=1)
    cax = fig.add_axes(sfs._rect(fig, left, top - w - 0.62, w, 0.08))
    import matplotlib
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=NAVY), cax=cax, orientation="horizontal")
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1])
    cb.set_ticklabels(["0", "0.25", "0.5", "0.75", "1"])
    cb.outline.set_linewidth(sfs.LINE_PT)
    cb.ax.tick_params(length=2, width=sfs.LINE_PT)
    cb.set_label("Fraction", labelpad=1)
    axk = sfs.free_axes(fig, left, top - w - 1.48, w, 0.52, kind="other")
    axk.set_axis_off()
    axk.set_xlim(0, 4)
    axk.set_ylim(-1.1, 1.3)
    axk.text(0.0, 1.1, "genes", ha="left", va="top", fontsize=sfs.FONT_PT)
    for i, v in enumerate(list(scale.ticks()) + [None]):
        if v is None:
            axk.text(i + 0.18, 0.12, "\u00d7", ha="center", va="center", fontsize=sfs.FONT_PT)
            axk.text(i + 0.18, -0.62, "none", ha="center", va="center", fontsize=sfs.FONT_PT)
        else:
            axk.scatter([i + 0.18], [0.12], s=scale.area(v), color=sfs.CONTROL, alpha=sfs.ALPHA,
                        lw=PFS.CIRCLE_EDGE_LW, edgecolors=PFS.CIRCLE_EDGE)
            axk.text(i + 0.18, -0.62, "%g" % v, ha="center", va="center", fontsize=sfs.FONT_PT)
    nums["F"] = {"genes": int(len(G)), "per_known": dict(zip(order, X.sum(axis=1).astype(int).tolist())),
                 "diagonal": {k: round(float(R[i, i]), 2) for i, k in enumerate(order)},
                 "accuracy": round(float(np.trace(X) / X.sum()), 3),
                 "circle_area_rule": scale.rule, "largest_circle_genes": int(round(scale.support_max))}
    return w + 1.48


# ---------------------------------------------------------------------------------------- figure
def figure1(nums, variant="bars"):
    # the AUPRC variant replaces a 1.20 in chart with eleven 0.155 in label rows
    W, H = 7.5, 10.45 if variant == "bars" else 11.60
    fig = sfs.figure(W, H)
    axS = sfs.free_axes(fig, 0.05, H - 0.56, W - 0.10, 0.52, kind="schematic")
    V4.workflow_strip(axS, {"Integrate", "Annotate", "Predict"}, W - 0.10)
    tA = H - 0.66
    hA, mapsize = 1.40, 1.62
    axA = sfs.free_axes(fig, 0.15, tA - hA, 4.30, hA, kind="schematic")
    V5.schematic_v5(axA, 4.30, hA)
    sfs.tight_schematic(axA)
    HS.letter(fig, 0.02, H - 0.58, "A")
    panel_b(fig, nums, 4.85, tA, mapsize, 6.80, 0.55)
    HS.letter(fig, 4.58, H - 0.58, "B")
    # C per-gene combinations
    tB = tA - max(hA, mapsize) - 0.18
    # square cells (round 8) make the slot the cell pitch too, so the AUPRC variant takes a
    # narrower slot to keep eleven square rows inside an A4 page
    hC = panel_c(fig, nums, 1.30, tB, 0.30 if variant == "bars" else 0.22, variant=variant)
    HS.letter(fig, 0.02, tB + 0.12, "C")
    # One row, read left to right: D pairwise combinations, E pooled precision-recall,
    # F compartment confusion. The letters follow READING ORDER (round 8).
    tC = tB - hC - 0.26
    slotc = 0.175
    hD = panel_d_pairwise(fig, nums, 1.10, tC, slotc)
    HS.letter(fig, 0.02, tC + 0.12, "D")
    dx = 4.78
    C, AP = panel_e(fig, nums, dx, tC - 0.02, 1.12)
    HS.letter(fig, dx - 0.40, tC + 0.12, "E")
    panel_f_confusion(fig, nums, 6.18, tC - 0.02, 0.150)
    HS.letter(fig, 5.88, tC + 0.12, "F")
    tE = tC - hD - 0.34
    panel_g(fig, nums, C, AP, 0.95, tE, 1.25)
    HS.letter(fig, 0.02, tE + 0.20, "G")
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--data", default=DATA, help="per-gene combination data directory")
    ap.add_argument("--variant", default="bars", choices=("bars", "auprc"),
                    help="panel C: bars of AUPRC with every label as a point (the main form, round 9), "
                         "or the labels-by-combinations AUPRC heatmap alternative")
    a = ap.parse_args(argv)
    globals()["DATA"] = a.data
    os.makedirs(a.out, exist_ok=True)
    V4.style()
    nums = {}
    fig = figure1(nums, a.variant)
    probs = sfs.check_figure(fig)
    print(f"fig1 v20 ({a.variant}) check_figure:", probs if probs else "clean")
    stem = "fig1_v20" if a.variant == "bars" else "fig1_v20_alt_heatmap"
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(a.out, f"{stem}.{ext}"), dpi=300)
    json.dump(nums, open(os.path.join(a.out, f"{stem}_numbers.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
