"""Paper figure 2, version 18 (Einar, 2026-12-03, round 9): ParaScape recovers known biology,
across the whole label catalogue.

What changed from v14, following Einar's requests of 2026-12-03:

* the gene map leaves this figure for figure 1, where the data it lays out are introduced. The
  slot it leaves is taken by the two panels this figure was missing: recovery measured on EVERY
  label type, not on four of them;
* panel A is held-out recovery for all eight label types, each against its own chance rate in
  grey. Einar asked for KEGG pathways, enzyme class, compartment from papers, host-facing, and
  the STRING modules measured in Toxoplasma against those copied by orthology, and all five are
  here beside hyperLOPIT niches and CORUM complexes;
* host-facing is shown and is NOT presented as a success. Its chance rate is 0.575, so its grey
  reference bar almost reaches its blue one; the types are ordered by how far recovery rises
  above chance, which puts host-facing last, and the legend says plainly that the label is being
  rebuilt. Nothing else in this figure depends on it;
* panel B is a circle heatmap (parascape.figstyle): precision against the confidence the model
  put on the call, for every label type, with circle area for the genes behind each cell. Two
  cells of the host-facing row are the honest cases the circles exist for -- one band holds a
  single gene, and one holds none at all and is marked as not tested;
* there is no box plot in this figure to turn into a violin.

A recovery per label type, held-out known genes, against the chance rate of that label
B precision against confidence band, per label type: colour = precision, area = genes
C known-pair enrichment inside the clusters that hold the most known pairs
D held-out genes whose partner is in their own cluster, against random genes
E how deep in a gene profile the known partners are found; F known sets in their best cluster

Plots only: every number comes from ParaScape package functions -- cluster_all, cluster_evidence,
cluster_search.choose_map, methods.label_transfer (cluster_fig_v14/data, v14_compute.py) and
label_predictions.held_out_precision with the certainty controls (paper_figs_v16/data,
fig34_compute.py).

    python -I fig2_v18.py [--out DIR]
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
for p in (ROOT, HERE, "/media/carruthers/mnt2/parascape/cluster_fig_v4",
          "/media/carruthers/mnt2/parascape/cluster_fig_v5"):
    if p in sys.path:
        sys.path.remove(p)
    sys.path.insert(0, p)
sys.path.insert(0, ROOT)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v5 as V5  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from parascape import cluster_evidence as CE  # noqa: E402
from parascape import figstyle as PFS  # noqa: E402

import fig_house_v18 as HS  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v18"
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
V16 = "/media/carruthers/mnt2/parascape/paper_figs_v16/data"
NAVY = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#9CC3E4", "#2F6FB0", "#0B1F4D"])
GREY, PARA, LIGHT = sfs.CONTROL, sfs.BLUE, "#D9D9D9"
PAIR_NAMES = {"crosslink (XL-MS, measured)": "crosslinks", "STRING, measured in Toxoplasma": "STRING",
              "CORUM, copied by orthology": "CORUM"}
#: the eight label types, short enough to sit under a bar. Spelled out in the legend.
LABEL_SHORT = {
    "hyperLOPIT niche": "LOPIT niche",
    "complex (CORUM human, copied by orthology)": "CORUM (ortho.)",
    "KEGG pathway (copied by orthology)": "KEGG (ortho.)",
    "interaction module (STRING, measured in Toxoplasma)": "STRING (meas.)",
    "interaction module (STRING, copied by orthology)": "STRING (ortho.)",
    "enzymatic function (EC class)": "EC class",
    "compartment (papers)": "compartment",
    "host-facing (papers)": "host-facing",
    "hyperLOPIT niche (copied by orthology)": "LOPIT (ortho.)",
    "cell-cycle phase": "cell cycle",
}
#: the label whose chance rate is so high that its recovery says almost nothing. Another agent is
#: rebuilding it; until then it is drawn with the rest and named in the legend as unreliable.
WEAK = "host-facing (papers)"
#: cluster names shortened to fit under a bar; the full computed name is in the numbers file.
CLUSTER_SHORT = {"3'-5' exonuclease module": "3'-5' exonuclease",
                 "nucleus - non-chromatin": "nucleus, non-chrom."}


# --------------------------------------------------- A: recovery per label type, against chance
def panel_a(fig, nums, left, top, height):
    C = pd.read_csv(os.path.join(V16, "certainty_controls.csv"))
    C = C[C["label"].isin(LABEL_SHORT)].copy()
    C["lift"] = C["held_out_right"] - C["negative_chance_rate"]
    C = C.sort_values("lift", ascending=False).reset_index(drop=True)
    n = len(C)
    ax = sfs.cond_axes(fig, left, top - height, 2 * n, height)
    ax.set_ylim(0, 1.0)
    for i, r in C.iterrows():
        ax.bar(2 * i, r["negative_chance_rate"], sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        ax.bar(2 * i + 1, r["held_out_right"], sfs.BAR_FRAC, color=PARA, alpha=sfs.ALPHA, lw=0)
        V4.group_line(ax, 2 * i, 2 * i + 1, LABEL_SHORT[r["label"]], 0.06, rotation=45)
    ax.set_xticks([])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_ylabel("Held-out known genes\npredicted right (fraction)")
    ax.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="chance rate (ref.)"),
                       Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="ParaScape")],
              loc="upper right", borderaxespad=0.2, handlelength=1.0, frameon=False, labelspacing=0.2)
    nums["A"] = [{"label": r["label"], "known_genes": int(r["known_genes"]), "calls": int(r["calls"]),
                  "held_out_right": round(float(r["held_out_right"]), 3),
                  "chance_rate": round(float(r["negative_chance_rate"]), 3),
                  "above_chance": round(float(r["lift"]), 3), "auc": round(float(r["auc"]), 3)}
                 for _i, r in C.iterrows()]
    return list(C["label"])


# ----------------------------------------- B: precision against confidence, every label type
def panel_b(fig, nums, order, left, top, cell):
    """Label types across, confidence bands down: colour = precision, area = the genes behind it."""
    P = pd.read_csv(os.path.join(V16, "held_out_precision_by_label.csv"))
    bands = sorted(P["band"].unique())[::-1]                       # most confident band at the top
    V = P.pivot_table(index="band", columns="label", values="precision").reindex(index=bands, columns=order)
    N = P.pivot_table(index="band", columns="label", values="genes").reindex(
        index=bands, columns=order).fillna(0)
    nr, nc = len(bands), len(order)
    norm = Normalize(0, 1)
    ax = sfs.heatmap_axes(fig, left, top - cell * nr, nc, nr, cell_in=cell)
    # A band a label never reached holds no gene and no precision: NaN, no circle, a cross. A band
    # that was reached and came out at zero is a result and keeps its circle.
    scale = PFS.circle_heatmap(ax, V.to_numpy(float), N.to_numpy(float), NAVY, norm, cell_in=cell)
    ax.set_yticklabels([b.replace("-", "–") for b in bands])
    ax.set_xticklabels([LABEL_SHORT[o] for o in order], rotation=90)
    ax.set_ylabel("Confidence", labelpad=2)
    V5.colourbar(fig, (left + cell * nc + 0.10, top - cell * nr, 0.07, cell * nr), NAVY, norm, [0, 0.5, 1],
                 ["0", "0.5", "1"], "Precision")
    # the size key sits directly under the matrix, left edges flush and the same width: part of
    # the heatmap legend, not a floating annotation (round 8)
    axk = sfs.free_axes(fig, left, top - cell * nr - 1.52, cell * nc, 0.48, kind="other")
    axk.set_axis_off()
    axk.set_xlim(0, 4)
    axk.set_ylim(-1.1, 1.3)
    axk.text(0.0, 1.1, "genes", ha="left", va="top", fontsize=sfs.FONT_PT)
    for i, v in enumerate(list(scale.ticks()) + [None]):
        if v is None:
            axk.text(i + 0.4, 0.12, "\u00d7", ha="center", va="center", fontsize=sfs.FONT_PT)
            axk.text(i + 0.4, -0.62, "none", ha="center", va="center", fontsize=sfs.FONT_PT)
        else:
            axk.scatter([i + 0.4], [0.12], s=scale.area(v), color=sfs.CONTROL, alpha=sfs.ALPHA,
                        lw=PFS.CIRCLE_EDGE_LW, edgecolors=PFS.CIRCLE_EDGE)
            axk.text(i + 0.4, -0.62, "%g" % v, ha="center", va="center", fontsize=sfs.FONT_PT)
    nums["B"] = {"bands": bands,
                 "precision": {lab: {b: (None if not np.isfinite(V.loc[b, lab]) else round(float(V.loc[b, lab]), 3))
                                     for b in bands} for lab in order},
                 "genes": {lab: {b: int(N.loc[b, lab]) for b in bands} for lab in order},
                 "not_tested": [[lab, b] for lab in order for b in bands if not np.isfinite(V.loc[b, lab])],
                 "largest_circle_genes": int(round(scale.support_max)), "circle_area_rule": scale.rule}


# ------------------------------------------------- C-F: the cluster evidence, unchanged from v14
def panel_c(fig, nums, left, top, height):
    PE = pd.read_csv(os.path.join(V14, "pair_enrichment.csv")).set_index("cluster")
    NAMES = pd.read_csv(os.path.join(V14, "names.csv")).set_index("cluster")["name"].to_dict()
    top8 = list(PE[PE["pairs_inside"] >= 20].sort_values("enrichment", ascending=False).index[:8])
    ax = sfs.cond_axes(fig, left, top - height, len(top8), height)
    ax.set_ylim(0.7, 300)
    V4.log_ticks(ax, [1, 10, 100])
    for i, k in enumerate(top8):
        ax.bar(i, PE.loc[k, "enrichment"] - 0.7, sfs.BAR_FRAC, bottom=0.7, color=PARA, alpha=sfs.ALPHA, lw=0)
    ax.axhline(1, **sfs.REFLINE, zorder=0)
    ax.set_xticks(range(len(top8)))
    ax.set_xticklabels([CLUSTER_SHORT.get(NAMES.get(k, str(k)), NAMES.get(k, str(k))) for k in top8],
                       rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylabel("Known-pair enrichment\nover random genes")
    nums["C"] = {NAMES.get(k, str(k)): {"genes": int(PE.loc[k, "genes"]), "pairs_inside": int(PE.loc[k, "pairs_inside"]),
                                        "enrichment": round(float(PE.loc[k, "enrichment"]), 1)} for k in top8}


def panel_d(fig, nums, left, top, height):
    R = pd.read_csv(os.path.join(V14, "heldout_partner_recall.csv"))
    ax = sfs.cond_axes(fig, left, top - height, 2 * len(R), height)
    ax.set_ylim(0, 1.0)
    for i, (_i, r) in enumerate(R.iterrows()):
        ax.bar(2 * i, r["random_mean"], sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        ax.bar(2 * i + 1, r["observed"], sfs.BAR_FRAC, color=PARA, alpha=sfs.ALPHA, lw=0)
        V4.group_line(ax, 2 * i, 2 * i + 1, PAIR_NAMES[r["pairs"]], 0.06, rotation=45)
    ax.set_xticks([])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_ylabel("Held-out genes with a\npartner in their cluster")
    ax.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="random genes (ref.)"),
                       Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="ParaScape")],
              loc="upper left", borderaxespad=0.2, handlelength=1.0, frameon=False, labelspacing=0.2)
    nums["D"] = R.round(3).to_dict("records")


def panel_e(fig, nums, left, top, size, gap):
    Cv = pd.read_csv(os.path.join(V14, "pair_rank_curves.csv"))
    nums["G"] = {}
    for i, (name, short) in enumerate(PAIR_NAMES.items()):
        ax = sfs.square_axes(fig, left + i * (size + gap), top - size, size)
        d = Cv[Cv["pairs"] == name]
        ax.fill_between(d["rank"], 0, d["known"], color=PARA, alpha=0.25, lw=0)
        ax.fill_between(d["rank"], 0, d["random"], color=GREY, alpha=0.35, lw=0)
        ax.plot(d["rank"], d["random"], color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
        ax.plot(d["rank"], d["known"], color=PARA, lw=sfs.DATA_LW, alpha=0.9)
        ax.set_xscale("log")
        ax.set_xlim(1, d["rank"].max())
        ax.set_ylim(0, 1.0)
        ax.set_xticks([1, 10, 100, 1000])
        ax.set_xticklabels(["1", "10", "100", "1000"])
        ax.minorticks_off()
        ax.set_yticks([0, 0.5, 1.0])
        ax.tick_params(labelleft=(i == 0))
        ax.set_title(short, fontsize=sfs.FONT_PT, pad=2)
        if i == 1:
            ax.set_xlabel("Neighbour rank in the profile")
        if i == 0:
            ax.set_ylabel("Pairs found (fraction)")
            HS.text_legend(ax, [("known pairs", PARA), ("random pairs (ref.)", GREY)],
                           loc="upper left", labelspacing=0.1)
        at = lambda r, c: float(np.interp(np.log10(r), np.log10(d["rank"]), d[c]))  # noqa: E731
        nums["G"][short] = {"pairs": int(d["n"].iloc[0]), "known_at_15": round(at(15, "known"), 3),
                            "random_at_15": round(at(15, "random"), 3), "known_at_100": round(at(100, "known"), 3),
                            "random_at_100": round(at(100, "random"), 3)}
    return [Line2D([], [], color=PARA, lw=1.4, alpha=0.9, label="known pairs"),
            Line2D([], [], color=GREY, lw=1.4, alpha=sfs.ALPHA, label="random pairs (ref.)")]


def panel_f_auc(fig, nums, left, top, height):
    """The same three curves as ONE NUMBER each: the area under the cumulative curve, taken over
    log10(neighbour rank) and divided by the width of that axis, so it reads as a fraction of the
    maximum. 1.0 would mean every known pair is already the first neighbour.

    Added, not substituted (Einar, 2026-12-03): the curves stay, and this makes the gap between
    known and random pairs a number the reader can compare across the three evidence types.
    """
    Cv = pd.read_csv(os.path.join(V14, "pair_rank_curves.csv"))
    names = list(PAIR_NAMES)
    ax = sfs.cond_axes(fig, left, top - height, 2 * len(names), height)
    ax.set_ylim(0, 1.0)
    nums["H"] = {}
    for i, name in enumerate(names):
        d = Cv[Cv["pairs"] == name]
        a_rand = CE.rank_curve_auc(d["rank"], d["random"])
        a_known = CE.rank_curve_auc(d["rank"], d["known"])
        ax.bar(2 * i, a_rand, sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        ax.bar(2 * i + 1, a_known, sfs.BAR_FRAC, color=PARA, alpha=sfs.ALPHA, lw=0)
        V4.group_line(ax, 2 * i, 2 * i + 1, PAIR_NAMES[name], 0.06, rotation=45)
        nums["H"][PAIR_NAMES[name]] = {"known": round(a_known, 3), "random_reference": round(a_rand, 3),
                                           "difference": round(a_known - a_rand, 3)}
    ax.set_xticks([])
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("Area under the curve\n(fraction of the maximum)")


def panel_f(fig, nums, left, top, size):
    S = pd.read_csv(os.path.join(V14, "set_best_share.csv"))
    ax = sfs.square_axes(fig, left, top - size, size)
    kc = {"complex": sfs.BLUE, "compartment": sfs.TEAL, "pathway": sfs.MAGENTA}
    for kind, col in kc.items():
        d = S[S["kind"] == kind]
        ax.scatter(d["random_mean"], d["observed"], s=6 + 30 * np.sqrt(d["members"] / S["members"].max()), color=col,
                   alpha=sfs.ALPHA, lw=0, zorder=3)
    ax.plot([0, 1], [0, 1], **sfs.REFLINE)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    ax.set_xticks([0, 0.5, 1.0])
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_yticklabels(["0", "0.5", "1"])
    ax.set_xlabel("Shuffled clusters")
    ax.set_ylabel("Members in best cluster\n(fraction)")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=c, alpha=sfs.ALPHA, label=k)
                       for k, c in kc.items()]
              + [Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="equal")],
              loc="lower right", frameon=False, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.2,
              handlelength=0.9)
    nums["E_sets"] = {"sets": int(len(S)), "above_shuffled_95": int((S["observed"] > S["random_hi"]).sum()),
                 "median_by_kind": S.groupby("kind")[["observed", "random_mean"]].median().round(3).to_dict("index"),
                 "sets_by_kind": S.groupby("kind").size().to_dict()}



# ------------------------------- E: the whole label catalogue, recovered by the clusters
#: label types, in the order of panel A, each with the colour its text gets in the key
TYPE_COLOURS = {"hyperLOPIT niche": "#B02418", "interaction module (STRING, measured in Toxoplasma)": "#E8912A",
                "KEGG pathway (copied by orthology)": "#35A7DE", "enzymatic function (EC class)": "#1E7D3C",
                "interaction module (STRING, copied by orthology)": "#6B3F9E",
                "complex (CORUM human, copied by orthology)": "#C2185B", "host-facing (papers)": "#2B4E9B",
                "compartment (papers)": "#0A9878", "hyperLOPIT niche (copied by orthology)": "#4D4D4D",
                "cell-cycle phase": "#8C8C8C"}


def short_label(v, n=29):
    """A label value short enough for an 8 pt row name: the hub gene and the pathway code are
    detail, not identity, and they live in the numbers file instead."""
    v = str(v)
    for cut in (" (hub ", " (tgo", " (Ab ", ", breast", " complex, "):
        if cut in v:
            v = v.split(cut)[0]
    v = v.replace("interaction module", "module").replace(" complex", " cplx")
    # names a parasitologist reads at a glance, rather than a truncation with an ellipsis
    v = {"SNARE interactions in vesicular transport": "SNARE transport",
         "Nucleocytoplasmic transport": "Nuclear transport",
         "Protein processing in endoplasmic reticulum": "ER protein processing",
         "Ubiquitin mediated proteolysis": "Ubiquitin proteolysis",
         "Valine, leucine and isoleucine degradation": "Branched-chain aa degradation",
         "Biosynthesis of cofactors": "Cofactor biosynthesis",
         "nucleus - non-chromatin": "nucleus, non-chrom.",
         "mitochondrion - membranes": "mitochondrion, memb.",
         "mitochondrion - soluble": "mitochondrion, sol."}.get(v, v)
    return v if len(v) <= n else v[: n - 1] + "\u2026"


def seriate(M):
    """Order rows so that rows lighting up the same columns sit together.

    A matrix whose filled cells scatter reads as confetti; the same matrix with its rows ordered by
    where its mass sits reads as a band. This is the cheapest seriation that does that: each row is
    placed by the mean column index of its filled cells (its centre of mass), ties broken by the
    single strongest column. Einar, 2026-12-03: "the heatmap in 2E is very ugly".
    """
    A = np.nan_to_num(np.asarray(M, float), nan=0.0)
    j = np.arange(A.shape[1])
    mass = A.sum(axis=1)
    centre = np.where(mass > 0, (A * j).sum(axis=1) / np.maximum(mass, 1e-12), A.shape[1] + 1.0)
    peak = np.where(mass > 0, A.argmax(axis=1), A.shape[1] + 1)
    return list(np.lexsort((peak, centre)))


def panel_catalogue(fig, nums, left, top, cell, per_type=4, max_rows=26, within_type=False):
    """Every label type in the catalogue: how strongly each individual LABEL is recovered by the
    clusters. Rows are labels, columns are clusters, colour is the enrichment of the label inside
    the cluster over the same enrichment after the clusters are shuffled.

    Round 9, after "the heatmap in 2E is very ugly": the rows and the columns are SERIATED so the
    filled cells gather into a band instead of scattering, clusters with nothing enriched are
    DROPPED rather than padding the width, the row names are real words rather than ellipses, and
    the row text coloured by label type IS the key, so the column of type names on the right is
    gone. Ordering costs nothing and buys most of the legibility, which is why more labels fit:
    four per type instead of two.
    """
    full = pd.read_csv(os.path.join(V16, "cluster_enrichment.csv"))
    E = full[full["q"] < 0.05].copy()
    E["score"] = E["fold_vs_shuffled"]
    best = E.sort_values("score", ascending=False)
    rows, seen = [], set()
    for _i, r in best.iterrows():
        key = (r["label"], r["class"])
        if key in seen or sum(1 for k in rows if k[0] == r["label"]) >= per_type:
            continue
        seen.add(key)
        rows.append(key)
        if len(rows) >= max_rows:
            break
    keep = set(rows)
    sub = E[[(l, c) in keep for l, c in zip(E["label"], E["class"])]]
    cl = sorted({int(c) for c in sub["cluster"]})           # only clusters that carry a shown label
    M = np.full((len(rows), len(cl)), np.nan)
    pos = {c: j for j, c in enumerate(cl)}
    idx = {k: i for i, k in enumerate(rows)}
    for _i, r in sub.iterrows():
        i, j = idx[(r["label"], r["class"])], pos[int(r["cluster"])]
        M[i, j] = max(M[i, j] if np.isfinite(M[i, j]) else 0.0, float(r["score"]))
    # columns first, then rows, so each ordering sees the other settled
    corder = seriate(M.T)
    M, cl = M[:, corder], [cl[j] for j in corder]
    if within_type:
        types_present = [t for t in TYPE_COLOURS if any(k[0] == t for k in rows)]
        order = []
        for t in types_present:                              # seriate inside each label type
            block = [i for i, k in enumerate(rows) if k[0] == t]
            order += [block[i] for i in seriate(M[block, :])]
    else:
        order = seriate(M)
    M, rows = M[order, :], [rows[i] for i in order]
    types_present = [t for t in TYPE_COLOURS if any(k[0] == t for k in rows)]
    nr, nc = len(rows), len(cl)
    norm = Normalize(1, np.nanmax(M) if np.isfinite(M).any() else 2)
    ax = sfs.heatmap_axes(fig, left, top - cell * nr, nc, nr, cell_in=cell)
    ax.imshow(np.ma.masked_invalid(M), cmap=NAVY, norm=norm, aspect="auto",
              extent=(-0.5, nc - 0.5, nr - 0.5, -0.5), interpolation="nearest")
    ax.set_yticks(range(nr))
    ax.set_yticklabels([short_label(k[1]) for k in rows])
    ax.set_xticks(range(nc))
    ax.set_xticklabels([str(c) for c in cl], rotation=90)
    ax.set_xlabel("Cluster", labelpad=1)
    for tl, k in zip(ax.get_yticklabels(), rows):
        tl.set_color(TYPE_COLOURS.get(k[0], "#000000"))
    V5.heat_axes_off(ax)
    V5.colourbar(fig, (left + cell * nc + 0.10, top - cell * nr, 0.07, cell * nr), NAVY, norm,
                 list(np.linspace(norm.vmin, norm.vmax, 4)),
                 ["%.1f" % v for v in np.linspace(norm.vmin, norm.vmax, 4)], "Fold over shuffled")
    # the coloured row names are the key; a short coloured type line sits under the panel instead
    # of a column of names on the right, which closes the white space on that side
    axk = sfs.free_axes(fig, left + cell * nc + 0.92, top - cell * nr, 1.25, cell * nr, kind="other")
    axk.set_axis_off()
    HS.text_legend(axk, [(LABEL_SHORT.get(t, t), TYPE_COLOURS[t]) for t in types_present],
                   loc="upper left", labelspacing=0.35)
    nums["F"] = {"labels_shown": [{"type": k[0], "label": k[1]} for k in rows],
                 "clusters_shown": cl, "clusters_total": int(full["cluster"].nunique()),
                 "label_types_covered": types_present,
                 "significant_label_cluster_pairs": int(len(E)),
                 "labels_in_catalogue": int(full["class"].nunique()),
                 "row_order": "seriated within label type" if within_type else "seriated freely"}
    return cell * nr + 0.52


# ---------------------------------------------------------------------------------------- figure
def figure2(nums):
    W, H = 7.5, 10.75
    fig = sfs.figure(W, H)
    t = H - 0.22
    # Row 1: recovery on every label type, and precision against confidence
    t2 = t - 2.45
    order = panel_a(fig, nums, 0.85, t, 1.40)
    HS.letter(fig, 0.02, H - 0.02, "A")
    panel_b(fig, nums, order, 5.20, t - 0.05, 0.17)
    HS.letter(fig, 4.45, H - 0.02, "B")
    # Row 2: the cluster-level panels. C and D show the same conditions, so they share the row.
    panel_c(fig, nums, 0.95, t2, 1.30)
    HS.letter(fig, 0.02, t2 + 0.16, "C")
    panel_d(fig, nums, 3.40, t2, 1.30)
    HS.letter(fig, 2.70, t2 + 0.16, "D")
    panel_f(fig, nums, 6.10, t2, 1.25)
    HS.letter(fig, 5.42, t2 + 0.16, "E")
    # Row 3: the whole label catalogue, rows and columns seriated
    t3 = t2 - 2.40
    hE = panel_catalogue(fig, nums, 1.75, t3, 0.155, per_type=3, max_rows=18)
    HS.letter(fig, 0.02, t3 + 0.16, "F")
    # Row 4: how deep the known partners sit, and the area under each of those curves
    t4 = t3 - hE - 0.44
    panel_e(fig, nums, 0.70, t4, 1.15, 0.16)
    HS.letter(fig, 0.02, t4 + 0.24, "G")
    panel_f_auc(fig, nums, 5.55, t4, 1.15)
    HS.letter(fig, 4.85, t4 + 0.24, "H")
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    V4.style()
    nums = {}
    fig = figure2(nums)
    probs = sfs.check_figure(fig)
    print("fig2 v18 check_figure:", probs if probs else "clean")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(args.out, f"fig2_v18.{ext}"), dpi=300)
    json.dump(nums, open(os.path.join(args.out, "fig2_v18_numbers.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
