"""The metabolism figure: what ParaScape can add to a parasite metabolic pathway, and where in the cascade
the additions sit (Einar, 2026-12-03).

One question: can new members be added to a metabolic pathway, and can they be PLACED inside it?
The panels answer it in order -- how much each pathway grows (A), how often a call is right on held-out
known members (B), whether the added members move with the known ones in studies the model never saw (C),
what the expanded pathway looks like (D, E), where in the cascade each added member sits (F, G), how far
that placement can be trusted (H), whether the data can order the members at all (I), and what the
additions do under a drug that hits the pathway and under stage conversion (J).

Plots only. Every number comes from a ParaScape module:
  * membership, precision-recall, tracking, networks and per-gene responses: `parascape.pathway_atlas`
    through `fig6_compute.py` (paper_figs_v16/fig6_data);
  * placement, its leave-one-out confidence and the direction readings: `parascape.pathway_atlas` and
    `parascape.seed_set_features` through `metabolism_compute.py`.

The style is the one figures 1-4 use (spacr_figstyle plus `parascape.figstyle.circle_heatmap`), with the
2026-12-03 round-7 rules: 8 pt text everywhere, 0.5 pt lines, Open Sans SemiBold capital panel letters,
string ticks tilted 45 degrees, circle heatmaps on area="log" and no transparency.

    python -I metabolism_figure.py --data DIR --fig6 DIR --out DIR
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
sys.path.insert(0, ROOT)
for p in ("/media/carruthers/mnt2/parascape/cluster_fig_v4", "/media/carruthers/mnt2/parascape/cluster_fig_v5"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v5 as V5  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402

from parascape import figstyle as FS  # noqa: E402
from parascape import pathway_atlas as PA  # noqa: E402

SHORT = PA.PATHWAYS
GREY, LIGHT = sfs.CONTROL, sfs.BACKGROUND
NAVY, TEAL, LBLUE, MAG, ACCENT = sfs.NAVY, sfs.TEAL, sfs.LIGHTBLUE, sfs.MAGENTA, sfs.BLUE
#: one colour per call class, the classes and colours figure 3 uses
CLASS_COL = {"validated": GREY, "likely wrong": MAG, "supported": LBLUE, "new": TEAL}
CLASS_LABEL = {"validated": "validated", "likely wrong": "conflicting", "supported": "annotation supported",
               "new": "new"}
CLASS_ORDER = ["validated", "likely wrong", "supported", "new"]
#: the two pathways that gained enough members to place, and the short name of each part of their cascades
PLACED = ("ETC / OXPHOS", "glycolysis")
PART_SHORT = {"entry dehydrogenases": "entry", "coenzyme Q": "CoQ", "complex III": "cplx III",
              "cytochrome c": "cyt c", "complex IV": "cplx IV", "ATP synthase": "ATP syn.",
              "hexose": "hexose", "triose": "triose", "3-PG to PEP": "3PG-PEP",
              "pyruvate and lactate": "pyr/lac"}
DIRECTION = [("upstream", TEAL), ("downstream", LBLUE), ("cannot be ordered", GREY)]
RESPONSES = (("ATQ", "drug", "ETC / OXPHOS", "atovaquone", "ATQ \u2013 ETC"),
             ("brady 48h", "stage", "glycolysis", "bradyzoite", "brady \u2013 glyco."))
CLASSES = (("known", NAVY, "known members"), ("added", ACCENT, "added members"),
           ("other genes", LIGHT, "all other genes (ref.)"))
#: white -> navy, the sequential map figures 3 and 4 use for a 0-1 quantity
CMAP = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#78AED2", NAVY])
#: circle heatmaps: area="log" and no transparency, the two decisions taken for every figure of this paper
AREA, CIRCLE_ALPHA = "log", 1.0
LINE = 0.5                                   # round 7: every line in the figure


def style():
    """The house style, with the 2026-12-03 rules on top of it."""
    V4.style()
    plt.rcParams.update({"axes.linewidth": LINE, "xtick.major.width": LINE, "ytick.major.width": LINE,
                         "lines.linewidth": LINE, "patch.linewidth": LINE,
                         "xtick.labelsize": sfs.FONT_PT, "ytick.labelsize": sfs.FONT_PT})


def letter(fig, x_in, y_in, s):
    """Panel letter: Open Sans SemiBold, capital (round 7)."""
    W, H = fig.get_size_inches()
    fig.text(x_in / W, y_in / H, s.upper(), fontsize=sfs.FONT_PT, fontweight="semibold", va="top", ha="left")


def tilt(ax, labels):
    ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor")


def text_key(fig, x_in, y_in, entries, line_in=0.145, title=None):
    """A key written as coloured text, one line per entry (cheaper in space than a box of handles)."""
    W, H = fig.get_size_inches()
    y = y_in
    if title:
        fig.text(x_in / W, y / H, title, fontsize=sfs.FONT_PT, va="top", ha="left")
        y -= line_in
    for label, colour in entries:
        fig.text(x_in / W, y / H, label, fontsize=sfs.FONT_PT, color=colour, va="top", ha="left")
        y -= line_in
    return y


def load(data, fig6):
    r6 = lambda f, **k: pd.read_csv(os.path.join(fig6, f), **k)        # noqa: E731
    rd = lambda f, **k: pd.read_csv(os.path.join(data, f), **k)        # noqa: E731
    return {"members": r6("members_main.csv"), "pr": r6("precision_recall.csv"),
            "track": r6("tracking_lso.csv"), "null": r6("tracking_lso_null.csv"),
            "nodes": r6("network_nodes.csv"), "edges": r6("network_edges.csv"),
            "genes": r6("gene_responses.csv.gz"),
            "place": rd("placement.csv"), "recovery": rd("segment_recovery.csv"),
            "parts": rd("known_member_parts.csv"), "order": rd("order_members.csv")}


def heat_axes(fig, left, bottom, ncols, nrows, cell):
    """`figstyle.circle_heatmap_axes`, registered so `check_figure` still tests the square cells."""
    ax = FS.circle_heatmap_axes(fig, left, bottom, ncols, nrows, cell_in=cell)
    ax._fs_n, ax._fs_kind, ax._fs_cells = None, "heatmap", (ncols, nrows)
    fig._fs_axes.append(ax)
    return ax


def free(fig, left, bottom, w, h, kind="other"):
    return sfs.free_axes(fig, left, bottom, w, h, kind=kind)


def network(ax, D, pathway, seed=1):
    """The pathway as a graph: known members navy, added members in their call-class colour; grey lines join
    each gene to its closest members in the integrated map (`pathway_atlas.knn_edges`)."""
    import networkx as nx
    N = D["nodes"][D["nodes"]["network"] == pathway]
    E = D["edges"][D["edges"]["network"] == pathway]
    on_map = set(E["a"]) | set(E["b"])
    N = N[N["gene_id"].isin(on_map)]
    G = nx.Graph()
    G.add_nodes_from(N["gene_id"])
    for _, e in E.iterrows():
        G.add_edge(e["a"], e["b"], w=max(float(e["similarity"]), 0.05))
    pos = nx.spring_layout(G, weight="w", seed=seed, k=1.6 / np.sqrt(max(len(N), 1)))
    for _, e in E.iterrows():
        if e["a"] in pos and e["b"] in pos:
            ax.plot(*zip(pos[e["a"]], pos[e["b"]]), color=GREY, lw=0.4, alpha=sfs.ALPHA, zorder=1)
    known = N[N["status"] == "known"]
    ax.scatter([pos[g][0] for g in known["gene_id"]], [pos[g][1] for g in known["gene_id"]], s=10,
               color=NAVY, alpha=sfs.ALPHA, lw=0, zorder=3)
    add = N[N["status"] == "added"]
    ax.scatter([pos[g][0] for g in add["gene_id"]], [pos[g][1] for g in add["gene_id"]], s=24,
               color=[CLASS_COL.get(v, TEAL) for v in add["verdict"]], alpha=0.95, lw=0, zorder=4)
    xs = np.array([p[0] for p in pos.values()])
    ys = np.array([p[1] for p in pos.values()])
    ax.set_xlim(xs.min() - 0.08, xs.max() + 0.08)
    ax.set_ylim(ys.min() - 0.08, ys.max() + 0.08)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    return N


def placement_heat(fig, D, pathway, left, bottom, cell, support_max, order_by="part"):
    """Added members (columns) against the parts of the cascade (rows): colour is the similarity to the
    closest known member of that part, circle area the known members anchoring it, a cross a gene the
    integrated map does not hold."""
    order = [n for n, _p in PA.CASCADE_SEGMENTS[pathway]]
    P = D["place"][D["place"]["pathway"] == pathway].copy()
    cols = [f"similarity: {n}" for n in order]
    rank = {n: i for i, n in enumerate(order)}
    off = P[P["part"].isna()]
    P = P[P["part"].notna()].copy()
    P["_r"] = P["part"].map(rank).fillna(len(order))
    P = P.sort_values(["_r", "similarity"], ascending=[True, False])
    V = P[cols].to_numpy(float).T
    anchors = D["parts"][D["parts"]["pathway"] == pathway]["part"].value_counts()
    S = np.tile(np.array([float(anchors.get(n, 0)) for n in order])[:, None], (1, V.shape[1]))
    ax = heat_axes(fig, left, bottom, V.shape[1], V.shape[0], cell)
    scale = FS.circle_heatmap(ax, V, S, CMAP, Normalize(0, 0.55), cell_in=cell, area=AREA,
                              support_max=support_max, alpha=CIRCLE_ALPHA)
    ax.set_yticklabels([PART_SHORT[n] for n in order])
    ax.set_xticklabels([str(g).replace("TGME49_", "") for g in P["gene_id"]], rotation=90)
    return ax, scale, P, off


def draw(data, fig6, out, tag="v1"):
    style()
    D = load(data, fig6)
    rng = np.random.default_rng(0)
    numbers = {}
    W, H = 8.27, 8.85
    fig = sfs.figure(W, H)
    M = D["members"]
    known = M[M["status"] == "known"].groupby("pathway").size()
    add = M[M["status"] == "added"].groupby(["pathway", "verdict"]).size().unstack(fill_value=0)
    n_add = M[M["status"] == "added"].groupby("pathway").size()
    paths = sorted(SHORT, key=lambda p: (-int(n_add.get(p, 0)), -int(known.get(p, 0))))

    # ------------------------------------------------------------------ A how much each pathway grows
    top1 = H - 0.30
    hA = 1.30
    xA = 0.62
    axA = sfs.cond_axes(fig, xA, top1 - hA, len(paths), hA)
    base = np.array([float(known.get(p, 0)) for p in paths])
    axA.bar(range(len(paths)), base, sfs.BAR_FRAC, color=NAVY, alpha=sfs.ALPHA, lw=0)
    bottom = base.copy()
    for c in CLASS_ORDER:
        v = np.array([float(add.loc[p, c]) if p in add.index and c in add.columns else 0.0 for p in paths])
        axA.bar(range(len(paths)), v, sfs.BAR_FRAC, bottom=bottom, color=CLASS_COL[c], alpha=sfs.ALPHA, lw=0)
        bottom = bottom + v
    axA.set_xlim(-0.5, len(paths) - 0.5)
    axA.set_ylim(0, 1.08 * bottom.max())
    axA.set_xticks(range(len(paths)))
    tilt(axA, [SHORT[p] for p in paths])
    axA.set_yticks([0, 40, 80, 120])
    axA.set_ylabel("Genes (n)", labelpad=2)
    letter(fig, xA - 0.52, top1 + 0.16, "A")
    numbers["members"] = {SHORT[p]: {"known": int(known.get(p, 0)),
                                     **{c: int(add.loc[p, c]) if p in add.index and c in add.columns else 0
                                        for c in CLASS_ORDER}} for p in paths}

    # ------------------------------------------------------------------ B how often a call is right
    sq = hA
    xB = xA + len(paths) * sfs.SLOT_IN + 0.80
    axB = sfs.square_axes(fig, xB, top1 - sq, sq)
    PR = D["pr"]
    for name, col in (("ETC / OXPHOS", ACCENT), ("glycolysis", TEAL), ("pooled", NAVY)):
        c = PR[PR["set"] == name]
        if len(c):
            axB.plot(c["recall"], c["precision"], color=col, lw=LINE, alpha=0.95)
            axB.axhline(c["random"].iloc[0], color=GREY, lw=LINE, alpha=sfs.ALPHA, zorder=0)
    axB.set_xlim(0, 1.02)
    axB.set_ylim(0, 1.04)
    axB.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    axB.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    axB.set_xlabel("Recall", labelpad=2)
    axB.set_ylabel("Precision", labelpad=2)
    letter(fig, xB - 0.52, top1 + 0.16, "B")
    for (lab, col), yy in zip([("ETC", ACCENT), ("glycolysis", TEAL), ("all pathways", NAVY),
                               ("random genes (ref.)", GREY)], (0.36, 0.25, 0.14, 0.03)):
        axB.text(0.03, yy, lab, color=col, fontsize=sfs.FONT_PT, transform=axB.transAxes, va="center")
    numbers["precision_at_recall_half"] = {
        n: float(PR[(PR["set"] == n) & (PR["recall"] >= 0.5)]["precision"].iloc[0])
        for n in ("ETC / OXPHOS", "glycolysis", "pooled") if (PR["set"] == n).any()}

    # ------------------------------------------------------------------ C tracking in left-out studies
    T = D["track"].dropna(subset=["rho"])
    T = T[T["pathway"].isin(SHORT)].sort_values("rho", ascending=False)
    xC = xB + sq + 1.00
    nC = 2 * len(T)
    axC = sfs.cond_axes(fig, xC, top1 - hA, nC, hA)
    NU = D["null"]
    for i, (_j, r) in enumerate(T.iterrows()):
        axC.bar(2 * i, r["rho"], sfs.BAR_FRAC, color=ACCENT, alpha=sfs.ALPHA, lw=0, zorder=2)
        v = NU[NU["pathway"] == r["pathway"]]["rho"].to_numpy(float)
        parts = axC.violinplot([v], positions=[2 * i + 1], widths=sfs.BAR_FRAC, showextrema=False)
        for b in parts["bodies"]:
            b.set_facecolor(GREY)
            b.set_edgecolor("none")
            b.set_alpha(sfs.ALPHA)
        axC.plot([2 * i + 1 - sfs.BAR_FRAC / 2, 2 * i + 1 + sfs.BAR_FRAC / 2], [np.median(v)] * 2,
                 color="black", lw=LINE, zorder=3)
        V4.group_line(axC, 2 * i, 2 * i + 1, SHORT[r["pathway"]], 0.06, rotation=0)
    axC.set_xlim(-0.5, nC - 0.5)
    axC.set_ylim(-0.35, 1.0)
    axC.set_xticks([])
    axC.set_yticks([-0.25, 0, 0.25, 0.5, 0.75, 1.0])
    axC.set_ylabel("Spearman (ρ)", labelpad=2)
    letter(fig, xC - 0.56, top1 + 0.16, "C")
    numbers["tracking"] = D["track"].to_dict("records")

    # ------------------------------------------------------------------ D, E the expanded pathways
    top2 = top1 - hA - 0.80
    hN = 1.60
    xD = 0.25
    wD = 2.60
    axD = free(fig, xD, top2 - hN, wD, hN)
    nD = network(axD, D, "ETC / OXPHOS")
    letter(fig, xD - 0.20, top2 + 0.16, "D")
    xE = xD + wD + 0.20
    wE = 2.10
    axE = free(fig, xE, top2 - hN, wE, hN)
    nE = network(axE, D, "glycolysis", seed=3)
    letter(fig, xE - 0.20, top2 + 0.16, "E")
    text_key(fig, xE + wE + 0.30, top2 - 0.22,
             [("known member", NAVY)] + [(CLASS_LABEL[c], CLASS_COL[c]) for c in CLASS_ORDER] +
             [("lines: closest in the integrated map", GREY)])
    numbers["networks"] = {p: {"genes": int(len(n)), "added": int((n["status"] == "added").sum()),
                               "perturbation": str(n["perturbation"].iloc[0]),
                               "fold_left_out": int(n["fold"].iloc[0])}
                           for p, n in (("ETC / OXPHOS", nD), ("glycolysis", nE))}

    # ------------------------------------------------------------------ F, G where in the cascade
    cell = 0.15
    anchors_max = float(D["parts"]["part"].value_counts().max())
    top3 = top2 - hN - 0.42
    xF = 0.80
    axF, scaleF, PF, offF = placement_heat(fig, D, "ETC / OXPHOS", xF, top3 - 6 * cell, cell, anchors_max)
    letter(fig, 0.22, top3 + 0.14, "F")
    cb = V5.colourbar(fig, (xF + len(PF) * cell + 0.22, top3 - 6 * cell, 0.075, 6 * cell), CMAP,
                      Normalize(0, 0.55), [0, 0.2, 0.4, 0.55], ["0", "0.2", "0.4", "0.55"],
                      "Similarity to the closest\nknown member (cosine)")
    cb.ax.yaxis.set_label_position("right")
    cb.solids.set_alpha(CIRCLE_ALPHA)

    top4 = top3 - 6 * cell - 0.92
    hG = 4 * cell
    axG, scaleG, PG, offG = placement_heat(fig, D, "glycolysis", xF, top4 - hG, cell, anchors_max)
    letter(fig, 0.22, top4 + 0.14, "G")
    kax = fig.add_axes(sfs._rect(fig, 7.32, top3 - 6 * cell - 0.10, 0.85, 6 * cell + 0.10))
    FS.circle_size_key(kax, scaleF, supports=(1, 3, 10, 27), title="Known members", alpha=CIRCLE_ALPHA)
    kax._fs_n, kax._fs_kind = None, "other"
    fig._fs_axes.append(kax)
    numbers["not_on_the_map"] = {"ETC / OXPHOS": int(len(offF)), "glycolysis": int(len(offG))}
    numbers["placement"] = {p: {"placed": int(g["part"].notna().sum()), "added": int(len(g)),
                                "median_confidence": float(g["confidence"].median()),
                                "by_part": g["part"].value_counts().to_dict()}
                            for p, g in D["place"].groupby("pathway")}

    # ------------------------------------------------------------------ H can the placement be trusted
    xH = 2.90
    sH = 1.30
    axH = sfs.square_axes(fig, xH, top4 - sH, sH)
    R = D["recovery"]
    grid = np.linspace(0, 0.25, 26)
    for p, col in (("ETC / OXPHOS", ACCENT), ("glycolysis", TEAL)):
        g = R[R["pathway"] == p]
        acc = PA.placement_confidence(g, grid)
        axH.plot(grid, 100 * acc, color=col, lw=LINE, alpha=0.95)
        chance = g["true_part"].value_counts(normalize=True).max()
        axH.axhline(100 * chance, color=GREY, lw=LINE, alpha=sfs.ALPHA, ls=(0, (1.5, 1.5)), zorder=0)
    axH.set_xlim(0, 0.25)
    axH.set_ylim(0, 100)
    axH.set_xticks([0, 0.08, 0.16, 0.24])
    axH.set_xticklabels(["0", "0.08", "0.16", "0.24"])
    axH.set_yticks([0, 25, 50, 75, 100])
    axH.set_xlabel("Margin to the next part (cosine)", labelpad=2)
    axH.set_ylabel("Known members in the\nright part (%)", labelpad=2)
    letter(fig, xH - 0.68, top4 + 0.14, "H")
    for (lab, col), yy in zip([("ETC", ACCENT), ("glycolysis", TEAL), ("largest part (ref.)", GREY)],
                              (0.24, 0.13, 0.02)):
        axH.text(0.03, yy, lab, color=col, fontsize=sfs.FONT_PT, transform=axH.transAxes, va="bottom")
    numbers["recovery"] = {p: {"n": int(len(g)), "accuracy": float(g["correct"].mean()),
                               "chance": float(g["true_part"].value_counts(normalize=True).max()),
                               "accuracy_margin_0.05": float(PA.placement_confidence(g, [0.05])[0])}
                           for p, g in R.groupby("pathway")}

    # ------------------------------------------------------------------ I upstream or downstream
    O = D["order"]
    groups = [(p, s) for p in PLACED for s in ("known", "added")]
    xI = xH + sH + 0.65
    axI = sfs.cond_axes(fig, xI, top4 - sH, len(groups), sH)
    counts = {}
    for i, (p, s) in enumerate(groups):
        g = O[(O["pathway"] == p) & (O["status"] == s)]
        bottom = 0.0
        for name, col in DIRECTION:
            v = float((g["placed"] == name).sum())
            axI.bar(i, v, sfs.BAR_FRAC, bottom=bottom, color=col, alpha=sfs.ALPHA, lw=0)
            bottom += v
        counts[f"{SHORT[p]} {s}"] = {name: int((g["placed"] == name).sum()) for name, _c in DIRECTION}
    for i, p in enumerate(PLACED):
        V4.group_line(axI, 2 * i, 2 * i + 1, SHORT[p], 0.48, rotation=0)
    axI.set_xlim(-0.5, len(groups) - 0.5)
    axI.set_ylim(0, 85)
    axI.set_xticks(range(len(groups)))
    tilt(axI, [s for _p, s in groups])
    axI.set_yticks([0, 20, 40, 60, 80])
    axI.set_ylabel("Genes (n)", labelpad=2)
    letter(fig, xI - 0.56, top4 + 0.14, "I")
    for (lab, col), dx in zip([("upstream", TEAL), ("downstream", LBLUE), ("not ordered", GREY)],
                              (0.0, 0.60, 1.30)):
        fig.text((xI + dx) / W, (top4 - sH - 0.88) / H, lab, color=col, fontsize=sfs.FONT_PT,
                 va="top", ha="left")
    numbers["direction"] = counts

    # ------------------------------------------------------------------ J what the additions do
    G = D["genes"]
    xJ = xI + len(groups) * sfs.SLOT_IN + 0.45
    wJ = 3 * sfs.SLOT_IN
    for i, (lab, panel, pathway, _full, short) in enumerate(RESPONSES):
        sub = G[(G["panel"] == panel) & (G["contrast_label"] == lab)]
        ax = sfs.cond_axes(fig, xJ + i * (wJ + 0.50), top4 - sH, 3, sH)
        both = sub["log2_fold_change"].to_numpy(float)
        both = both[np.isfinite(both)]
        lo, hi = np.quantile(both, 0.01), np.quantile(both, 0.99)
        pad = 0.14 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        ax.set_ylim(lo, hi)
        ax.axhline(0, color="black", lw=LINE, alpha=sfs.ALPHA, zorder=0)
        for k, (cls, col, _nm) in enumerate(CLASSES):
            v = sub.loc[sub["set"] == cls, "log2_fold_change"].to_numpy(float)
            v = v[np.isfinite(v)]
            v = np.clip(v, lo + 0.03 * (hi - lo), hi - 0.03 * (hi - lo))
            if len(v) > sfs.AUTO_N:
                parts = ax.violinplot([v], positions=[k], widths=sfs.BAR_FRAC, showextrema=False)
                for b in parts["bodies"]:
                    b.set_facecolor(col)
                    b.set_edgecolor("none")
                    b.set_alpha(sfs.ALPHA)
                ax.plot([k - sfs.BAR_FRAC / 2, k + sfs.BAR_FRAC / 2], [np.median(v)] * 2, color="black",
                        lw=LINE, zorder=4)
            elif len(v):
                ax.bar(k, v.mean(), sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
                ax.scatter(k + rng.uniform(-0.09, 0.09, len(v)), v, s=sfs.POINT_S, color="black",
                           alpha=sfs.ALPHA, lw=0, zorder=4)
        ax.set_xlim(-0.5, 2.5)
        ax.set_xticks(range(3))
        tilt(ax, ["known", "added", "other"])
        ax.tick_params(axis="x", pad=3)
        ax.set_ylabel("log2 fold change", labelpad=2)
        V4.group_line(ax, 0, 2, short, 0.48, rotation=0)
        if i == 0:
            letter(fig, xJ - 0.62, top4 + 0.14, "J")
    numbers["responses"] = {lab: {cls: {"n": int((g["set"] == cls).sum()),
                                        "median": float(g.loc[g["set"] == cls, "log2_fold_change"].median())}
                                  for cls, _c, _n in CLASSES}
                            for lab, g in G[G["contrast_label"].isin([r[0] for r in RESPONSES])
                                            ].groupby("contrast_label")}

    probs = sfs.check_figure(fig)
    os.makedirs(out, exist_ok=True)
    stem = os.path.join(out, f"fig_metabolism_{tag}")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=300)
    # per-panel source data
    pd.DataFrame(numbers["members"]).T.to_csv(f"{stem}_panelA.csv")
    D["pr"].to_csv(f"{stem}_panelB.csv", index=False)
    D["track"].to_csv(f"{stem}_panelC.csv", index=False)
    D["nodes"].to_csv(f"{stem}_panelDE.csv", index=False)
    pd.concat([PF.drop(columns=["_r"]), offF]).to_csv(f"{stem}_panelF.csv", index=False)
    pd.concat([PG.drop(columns=["_r"]), offG]).to_csv(f"{stem}_panelG.csv", index=False)
    D["recovery"].to_csv(f"{stem}_panelH.csv", index=False)
    pd.DataFrame(numbers["direction"]).T.to_csv(f"{stem}_panelI.csv")
    G[G["contrast_label"].isin([r[0] for r in RESPONSES])].to_csv(f"{stem}_panelJ.csv", index=False)
    json.dump(numbers, open(f"{stem}_numbers.json", "w"), indent=1, default=float)
    json.dump(probs, open(f"{stem}_check.json", "w"), indent=1, default=str)
    print("check_figure:", probs if probs else "no problems")
    return numbers


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--fig6", default="/media/carruthers/mnt2/parascape/paper_figs_v16/fig6_data")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tag", default="v1")
    args = ap.parse_args(argv)
    draw(args.data, args.fig6, args.out, args.tag)
    return 0


if __name__ == "__main__":
    sys.exit(main())
