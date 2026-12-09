"""Figure 3 (publication) and the host-facing supplementary figure, round 11 (Einar, 2026-12-03).

Einar picked figure 3 version 01 and asked for a better panel C; figure 4 changes purpose, becomes a
host-facing figure in the same form as figure 3, and moves to the supplement.

Round-11 rules, applied here and nowhere broken:
  * NETWORK + HEATMAP: never paste gene names over the network. Node identity is COLOUR -- the proposed
    nodes carry coloured OUTLINES and an extra row of circles in those same colours sits directly below
    the heatmap, one per column, so a column maps to its node by colour.
  * Never a number on top of a bar (a p value is fine; a count is not).
  * Gene NAME only -- `GRA20`, never the accession with the product description.
  * A panel that is only text is never a panel.

    python -I fig34_final.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
import fig34_v19 as V  # noqa: E402
from fig34_v19 import (sfs, HS, letter, tilt, key_in_axes, square_heat, cbar, p_dependency,  # noqa: E402
                       p_classes, p_map, exemplars, group_title, union_groups, p_sptexel,
                       p_typerecovery, p_hostnull, p_hostfdr, GREY, PARA, NAVY, TEAL, MAG, AMBER,
                       LBLUE, CMAP, NOV_COL, NOV_ORDER, KNOWN_DARK, PROPOSED_LIGHT, TYPES,
                       TYPE_SHORT, LABELS8, FDR_HEADLINE, FDR_HELDOUT, is_uncharacterised, style,
                       p_secretory_auc)
import matplotlib  # noqa: E402
import matplotlib.patches  # noqa: E402
V.NO_BAR_NUMBERS = True
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v19"
#: the corrected host-facing analysis (2026-12-03). The published `auc_positive` in the earlier run was
#: a CALIBRATION measure despite its name, and 0.653 is the share of positives, which is the chance level
#: for average precision, not for an AUC. The quantity that answers the biology is the positive-class
#: AUC of the integrated model, 0.751, against a chance level of 0.5. READ, never recomputed.
IDEAS = "/media/carruthers/mnt2/parascape/hostfacing_ideas_2026_12_03"
HOST = V.HOST
#: Einar, round 11: the networks use TEAL for the established set, and the panel title is teal too, so
#: that nothing in a network can be confused with the blue of a confidence heatmap beside it.
NET_KNOWN = TEAL                      # established member
NET_PROPOSED = "#8CCFBF"              # the same hue, lighter: proposed member (one hue, dark/light)
#: one colour per proposed gene shown beside a network. The node OUTLINE and the circle under that
#: gene's heatmap column carry the same colour, which is how a reader joins the two. None of them is
#: teal or navy, so they stay distinct from the established nodes and from the heatmap.
#: Eight is the limit: every column must get its OWN colour, so a palette that wrapped would map two
#: columns to one node. A panel shows at most this many genes.
NODE_COLS = ["#C878A8", "#F0A830", "#7A4FA3", "#D1495B", "#B5651D", "#6B8E23", "#A33E9B", "#8C6D31"]


def gene_name(D, g):
    """Einar, round 11: "just write the gene number nothing else. if the protein has a name like ROP18
    write that". So: the protein name where it has one (ROP18, GRA76, UFD1AP), otherwise the NUMBER
    alone (500257) -- no TGME49_ prefix, no accession, no product. Those belong in a table."""
    nm = str(D["gname"].get(g, "") or "").strip()
    if nm not in ("", "nan", "None"):
        return nm
    m = re.search(r"(\d+)\s*$", str(g))
    return m.group(1) if m else str(g)


# ------------------------------------------------- the standing network + heatmap pattern (round 11)
#: Pale hull behind the established members of a module (Lourido XL-MS preprint, figs 4A and 5A:
#: a grey hull behind each complex with the complex NAME OUTSIDE it). It separates "already known"
#: from "proposed" by position as well as by node colour, so the panel reads at a glance.
#: Their other device -- a numbered disc on each called-out node, decoded in the legend -- is NOT
#: used: it works there because their network is hundreds of nodes with six call-outs in open space,
#: whereas ours is about twenty nodes in 1.45 in, where a readable 8 pt number does not fit. The
#: join from a node to its heatmap column therefore stays colour, which is what Einar specified.
#: A hull is drawn only when the established members are genuinely more COMPACT than the network as
#: a whole: at most this fraction of the full layout's hull area. Drawn unconditionally it covers the
#: whole panel wherever the known members are dispersed -- which greys the drawing and says nothing.
#: Measured on the four clusters of figure 3: the beta-adaptin and ribosome-biogenesis cores sit well
#: under this, the apical and 39S modules fill their panels and get no hull.
HULL_FILL, HULL_PAD, HULL_MAX_SHARE = "#E6E6E6", 0.16, 0.55


def _hull_area(P):
    """Area of the convex hull of P, or 0 when fewer than three points or degenerate."""
    P = np.asarray(P, float)
    if len(P) < 3:
        return 0.0
    from scipy.spatial import ConvexHull
    try:
        return float(ConvexHull(P).volume)       # 'volume' is the AREA in two dimensions
    except Exception:
        return 0.0


def module_hull(ax, points, label=None, color=HULL_FILL, pad=HULL_PAD, label_color=None,
                among=None, max_share=HULL_MAX_SHARE):
    """Draw a padded convex hull around `points` and put `label` outside its top-left.

    `among` is every node position in the panel. When the hull of `points` covers more than
    `max_share` of it, NOTHING is drawn and None is returned: a hull that contains the whole network
    separates nothing, and shading the panel to say so costs contrast and gains no information.

    Fewer than three points cannot make a hull; a circle is drawn instead, which is the honest
    rendering of "this module has one or two established members" rather than nothing.
    """
    P = np.asarray([p for p in points], float)
    if len(P) == 0:
        return None
    if among is not None and len(P) >= 3:
        total = _hull_area(list(among))
        if total > 0 and _hull_area(P) / total > max_share:
            return None
    span = max(P.max(axis=0) - P.min(axis=0)) if len(P) > 1 else 1.0
    r = pad * (span or 1.0)
    if len(P) < 3:
        c = P.mean(axis=0)
        patch = matplotlib.patches.Circle(c, r, facecolor=color, edgecolor="none", zorder=0, alpha=0.85)
        ax.add_patch(patch)
        top = (c[0] - r, c[1] + r)
    else:
        from scipy.spatial import ConvexHull
        try:
            h = ConvexHull(P)
        except Exception:                      # pragma: no cover - degenerate (collinear) layout
            return None
        V = P[h.vertices]
        cen = V.mean(axis=0)
        d = V - cen
        n = np.hypot(d[:, 0], d[:, 1])
        n[n == 0] = 1.0
        V = V + d / n[:, None] * r
        patch = matplotlib.patches.Polygon(V, closed=True, facecolor=color, edgecolor="none",
                                           zorder=0, alpha=0.85)
        ax.add_patch(patch)
        top = (V[:, 0].min(), V[:, 1].max())
    if label:
        ax.text(top[0], top[1] + 0.04 * (span or 1.0), label, fontsize=sfs.FONT_PT,
                ha="left", va="bottom", color=label_color or NET_KNOWN, zorder=6)
    return patch


def network_heat(fig, x, y, D, g, genes, net=1.45, cell=0.16, title=None, max_known=30, fade=False,
                 label=None):
    """A cluster as a network, and beside it the per-data-type confidence of the proposed members.

    Node identity is COLOUR: each proposed gene that has a heatmap column gets its own colour, drawn as
    the node's OUTLINE and repeated as a circle directly below that column. No text on the network.
    """
    import networkx as nx
    lab = label or g["label"]
    known = str(g["known_genes"]).split(";")
    prop = str(g["proposed_genes"]).split(";")
    E = D["edges"][D["edges"]["group"] == g.name]
    if len(known) > max_known:
        near = E[E["a"].isin(prop) | E["b"].isin(prop)]
        keep = list(dict.fromkeys([v for v in pd.concat([near["a"], near["b"]]) if v in set(known)]))
        known = (keep + [k for k in known if k not in set(keep)])[:max_known]
    nodes = set(known) | set(prop)
    E = E[E["a"].isin(nodes) & E["b"].isin(nodes)]
    G = nx.Graph()
    G.add_nodes_from(sorted(nodes))
    for _, e in E.iterrows():
        G.add_edge(e["a"], e["b"], w=max(e["weight"], 0.05))
    pos = nx.spring_layout(G, weight="w", seed=1, k=1.6 / np.sqrt(max(len(nodes), 1)))
    axN = sfs.free_axes(fig, x, y - net, net, net, kind="other")
    P = np.array(list(pos.values()))
    mid = P.mean(axis=0)
    far = {n: float(np.hypot(*(np.asarray(p) - mid))) for n, p in pos.items()}
    rmax = max(far.values()) or 1.0
    al = (lambda n, f=0.22, t=1.0: t - (t - f) * (far[n] / rmax) ** 1.3) if fade else (lambda n, f=0, t=1.0: t)
    for _, e in E[E["kind"] == "profile"].iterrows():
        axN.plot(*zip(pos[e["a"]], pos[e["b"]]), color=GREY, lw=sfs.LINE_PT,
                 alpha=min(al(e["a"], 0.1, 0.55), al(e["b"], 0.1, 0.55)), zorder=1)
    for _, e in E[E["kind"] != "profile"].iterrows():
        axN.plot(*zip(pos[e["a"]], pos[e["b"]]), color="black", lw=sfs.LINE_PT,
                 alpha=min(al(e["a"], 0.2, 1.0), al(e["b"], 0.2, 1.0)), zorder=2)
    module_hull(axN, [pos[n] for n in known if n in pos], label=None, among=list(pos.values()))
    axN.scatter([pos[n][0] for n in known], [pos[n][1] for n in known], s=11, color=NET_KNOWN,
                lw=0, zorder=3, alpha=0.95)
    genes = list(genes)[:len(NODE_COLS)]
    shown = {gn: NODE_COLS[i] for i, gn in enumerate(genes)}
    rest = [n for n in prop if n not in shown]
    if rest:
        axN.scatter([pos[n][0] for n in rest], [pos[n][1] for n in rest], s=20,
                    color=NET_PROPOSED, lw=0, zorder=4, alpha=0.95)
    for gn, c in shown.items():
        if gn in pos:
            axN.scatter(*pos[gn], s=30, color=NET_PROPOSED, lw=1.0, edgecolors=c, zorder=5)
    xs, ys = P[:, 0], P[:, 1]
    px = (xs.max() - xs.min()) * 0.07 + 1e-3
    py = (ys.max() - ys.min()) * 0.07 + 1e-3
    axN.set_xlim(xs.min() - px, xs.max() + px)
    axN.set_ylim(ys.min() - py, ys.max() + py)
    axN.set_xticks([])
    axN.set_yticks([])
    for sp in axN.spines.values():
        sp.set_visible(False)
    if title:
        axN.set_title(title, fontsize=sfs.FONT_PT, pad=1, loc="left", color=NET_KNOWN)
    # ---- the matrix: data types down the side, one column per shown gene
    tc = D["tc"][D["tc"]["label"] == lab].set_index("gene_id").reindex(genes)
    cols = [f"conf {t}" for t in TYPES]
    M = np.c_[tc[cols].to_numpy(float), tc["conf_all"].to_numpy(float)].T
    tm = D["tm"].reindex(genes)
    S = np.c_[tm[list(TYPES)].to_numpy(float), tm["all"].to_numpy(float)].T
    S = np.where(np.isfinite(S), S, 0.0)
    A = np.where(S > 0, M, np.nan)
    hx = x + net + 0.46
    nrow = len(TYPES) + 1
    axH = square_heat(fig, hx, y - nrow * cell, len(genes), nrow, cell, A, mark="×")
    axH.set_yticklabels([TYPE_SHORT[t] for t in TYPES] + ["All"])
    axH.set_xticklabels([])
    # ---- the colour row: one circle per column, in the node's colour (round 11)
    axC = fig.add_axes(sfs._rect(fig, hx, y - nrow * cell - cell, len(genes) * cell, cell))
    axC._fs_n, axC._fs_kind = None, "other"
    fig._fs_axes.append(axC)
    axC.set_xlim(-0.5, len(genes) - 0.5)
    axC.set_ylim(-0.5, 0.5)
    axC.scatter(range(len(genes)), [0] * len(genes), s=26,
                c=[shown[g_] for g_ in genes], lw=0, zorder=3)
    axC.set_xticks(range(len(genes)))
    axC.set_xticklabels([gene_name(D, g_) for g_ in genes], rotation=45, ha="right",
                        rotation_mode="anchor")
    axC.set_yticks([])
    axC.tick_params(length=0, pad=2.0)
    for sp in axC.spines.values():
        sp.set_visible(False)
    return axN, axH, axC, shown, known, prop


# ------------------------------------------------------------- panel C: three candidates to choose from
def _fdr_rows(D):
    """Per label class: the measured rate, whether it is an estimate or only a bound, how many calls
    could be checked at all, and whether the label and the check are independent of each other."""
    FC = D["fdr_class"]
    out = []
    for lab, short in LABELS8:
        if lab not in FC.index:
            continue
        r = FC.loc[lab]
        out.append({"short": short, "label": lab,
                    "fdr": 100 * float(r["annotation_fdr"]), "lo": 100 * float(r["annotation_lo"]),
                    "hi": 100 * float(r["annotation_hi"]), "n": int(r["annotation_checkable"]),
                    "estimated": str(r["annotation_status"]) == "estimated",
                    "held_out": 100 * float(r["held_out_fdr"]),
                    "indep": str(r["annotation_independent"])})
    return sorted(out, key=lambda d: (-d["n"]))


INDEP_COL = {"yes": "black", "partly": GREY, "no": "#BDBDBD"}


def c_bars(fig, x, y, h, D, labs, short):
    """Panel C -- the false discovery rate per label class as an ORDINARY BAR GRAPH (Einar, round 11:
    "normal bargraph for the FDR and no overlapping text! all the bars can be the same colour so can
    the text").

    One bar per class, all the same colour, all filled, all text black. The BAR IS THE OBSERVED RATE
    and the BLACK ERROR BAR IS THE 95 % INTERVAL, for every class alike -- which is what makes a plain
    bar graph honest here. Most classes have seen zero errors, so most bars sit at zero with a long
    upper whisker: nothing measured, and not much ruled out. hyperLOPIT stands at 13.6 % with a tight
    interval because it is the one class with the numbers to say anything. No class needs its own fill,
    colour or glyph.

    The axis is set for the BARS. One interval (STRING copied by orthology, 0 errors in 2 checkable
    calls, so anything up to 66 % is possible) runs past the top and is clipped there; the legend says
    an interval may extend beyond the axis. The circularity -- that hyperLOPIT is the only class whose
    label and whose check come from independent sources -- is a sentence in the legend, not a marking
    on the plot."""
    FC = D["fdr_class"]
    ax = sfs.cond_axes(fig, x, y, len(labs), h)
    rows = []
    for i, lab in enumerate(labs):
        if lab not in FC.index:
            continue
        r = FC.loc[lab]
        ax.bar(i, 100 * float(r["annotation_fdr"]), sfs.BAR_FRAC, color=PARA, lw=0, zorder=2)
        ax.plot([i, i], [100 * float(r["annotation_lo"]), 100 * float(r["annotation_hi"])],
                color="black", lw=sfs.LINE_PT, solid_capstyle="butt", zorder=5)
        rows.append({"label": lab, "fdr": 100 * float(r["annotation_fdr"]),
                     "lo": 100 * float(r["annotation_lo"]), "hi": 100 * float(r["annotation_hi"]),
                     "checkable": int(r["annotation_checkable"]),
                     "errors": int(r["annotation_contradicted"]),
                     "status": str(r["annotation_status"]),
                     "independent": str(r["annotation_independent"])})
    ax.axhline(100 * FDR_HEADLINE[0], color="black", lw=1.0, zorder=4)
    ax.axhline(FDR_HELDOUT * 100, color=GREY, lw=sfs.LINE_PT, ls=(0, (2, 1.5)), zorder=3)
    ax.text(len(labs) - 0.42, 100 * FDR_HEADLINE[0] + 0.5, "%.1f %%" % (100 * FDR_HEADLINE[0]), ha="right", va="bottom",
            fontsize=sfs.FONT_PT, color="black")
    ax.text(len(labs) - 0.42, FDR_HELDOUT * 100 + 0.5, "%.1f %%" % (100 * FDR_HELDOUT), ha="right", va="bottom",
            fontsize=sfs.FONT_PT, color="black")
    tilt(ax, [short[l] for l in labs])
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0, max(22, 5 * np.ceil(24 * FDR_HEADLINE[0])))   # 22 unless the headline needs room above it
    HS.ticks(ax, 0, 20, 5)
    ax.set_ylabel("False discovery rate (%)", labelpad=2)
    return ax, rows


def c_forest(fig, x, y, w, D, h_row=0.20):
    """Candidate A -- a FOREST PLOT, the standard form for an estimate with its interval per class.

    One row per label class, ordered by how many calls could be checked. A class that supports an
    estimate is a filled square with its 95 % interval; a class that does not is an open arrow at its
    upper bound, which is all the data can say. The class name is black where the label and the check
    come from independent sources and pale where they do not, because a label copied by orthology or
    read from the same ToxoDB fields the check uses cannot check itself. The corrected headline is the
    black vertical line, the held-out rate the grey one."""
    rows = _fdr_rows(D)
    ax = fig.add_axes(sfs._rect(fig, x, y - (len(rows) + 2) * h_row, w, (len(rows) + 2) * h_row))
    ax._fs_n, ax._fs_kind = None, "other"
    fig._fs_axes.append(ax)
    ax.axvspan(100 * FDR_HEADLINE[1], 100 * FDR_HEADLINE[2], color=GREY, alpha=0.22, lw=0, zorder=0)
    ax.axvline(100 * FDR_HEADLINE[0], color="black", lw=1.0, zorder=1)
    ax.axvline(FDR_HELDOUT * 100, color=GREY, lw=1.0, ls=(0, (2, 1.5)), zorder=1)
    for i, r in enumerate(rows):
        if r["estimated"]:
            ax.plot([r["lo"], r["hi"]], [i, i], color="black", lw=sfs.LINE_PT, solid_capstyle="butt",
                    zorder=3)
            ax.plot([r["fdr"]], [i], marker="s", ms=3.4, color="black", mew=0, zorder=4)
        else:
            ax.annotate("", (min(r["hi"], 39.5), i), xytext=(0, i), zorder=3,
                        arrowprops=dict(arrowstyle="-|>", lw=sfs.LINE_PT, color="#9A9A9A",
                                        mutation_scale=6))
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r["short"] for r in rows])
    for tl, r in zip(ax.get_yticklabels(), rows):
        tl.set_color(INDEP_COL.get(r["indep"], GREY))
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xlim(0, 40)
    HS.ticks(ax, 0, 40, 5, axis="x")
    ax.set_xlabel("False discovery rate (%)", labelpad=2)
    ax.tick_params(length=2, width=sfs.LINE_PT)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    # the two reference rates are labelled on their own lines, as he labels a threshold
    ax.text(100 * FDR_HEADLINE[0] + 0.6, -0.72, "13.5 % corrected", ha="left", va="center",
            fontsize=sfs.FONT_PT, color="black")
    ax.text(FDR_HELDOUT * 100 + 0.6, -1.55, "5.4 % held out", ha="left", va="center",
            fontsize=sfs.FONT_PT, color=GREY)
    ax.set_ylim(len(rows) - 0.5, -2.0)
    return ax, rows


def c_power(fig, x, y, size, D):
    """Candidate B -- the headline in CALLS, which is the quantity a reader acts on: of the 3,397 calls
    at certainty >= 0.8, how many are expected to be wrong at the held-out rate, and how many at the
    corrected rate. The third bar is the only label class that can be checked against independent
    evidence, which is where the correction comes from; the rest of the classes can set a bound only,
    and that is said in the legend rather than drawn as seven arrows."""
    FC = D["fdr_class"]
    n_calls = 3397
    bars = [("held out", FDR_HELDOUT, None, None, GREY),
            ("corrected", FDR_HEADLINE[0], FDR_HEADLINE[1], FDR_HEADLINE[2], "black"),
            ("LOPIT", float(FC.loc["hyperLOPIT niche", "annotation_fdr"]),
             float(FC.loc["hyperLOPIT niche", "annotation_lo"]),
             float(FC.loc["hyperLOPIT niche", "annotation_hi"]), NAVY)]
    ax = fig.add_axes(sfs._rect(fig, x, y - len(bars) * 0.40 - 0.30, size, len(bars) * 0.40))
    ax._fs_n, ax._fs_kind = None, "other"
    fig._fs_axes.append(ax)
    for i_, (nm, f, lo, hi, col) in enumerate(bars):
        ax.barh(i_, n_calls, 0.52, color="#E4E4E4", lw=0, zorder=1)
        ax.barh(i_, n_calls * f, 0.52, color=col, lw=0, zorder=2)
        if lo is not None:
            ax.plot([n_calls * lo, n_calls * hi], [i_, i_], color="black", lw=sfs.LINE_PT,
                    solid_capstyle="butt", zorder=4)
    ax.set_yticks(range(len(bars)))
    ax.set_yticklabels([b[0] for b in bars])
    ax.get_yticklabels()[2].set_color("black")
    ax.set_ylim(len(bars) - 0.5, -0.5)
    ax.set_xlim(0, n_calls)
    ax.set_xticks([0, 1000, 2000, 3000])
    ax.set_xticklabels(["0", "1000", "2000", "3000"])
    ax.set_xlabel("Calls at certainty >= 0.8 (n)", labelpad=2)
    ax.tick_params(length=2, width=sfs.LINE_PT)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    key_in_axes(ax, [("expected false", "black"), ("expected right", "#BDBDBD")], "lower right")
    return ax, _fdr_rows(D)


def c_ladder(fig, x, y, w, D, h_row=0.22):
    """Candidate C -- the headline as a LADDER: the held-out rate, the measured inflation that one
    independently checkable class shows, and the corrected rate it carries us to. The per-class
    evidence sits beneath it as a strip of the same axis, so the one class that carries the correction
    is visible as the only filled square."""
    rows = _fdr_rows(D)
    n = len(rows)
    ax = fig.add_axes(sfs._rect(fig, x, y - (n + 2.4) * h_row, w, (n + 2.4) * h_row))
    ax._fs_n, ax._fs_kind = None, "other"
    fig._fs_axes.append(ax)
    ax.plot([FDR_HELDOUT * 100], [0], marker="o", ms=4, color=GREY, mew=0, zorder=4)
    ax.plot([100 * FDR_HEADLINE[1], 100 * FDR_HEADLINE[2]], [1.1, 1.1], color="black",
            lw=sfs.LINE_PT, solid_capstyle="butt", zorder=3)
    ax.plot([100 * FDR_HEADLINE[0]], [1.1], marker="o", ms=4.4, color="black", mew=0, zorder=4)
    ax.annotate("", (100 * FDR_HEADLINE[0], 0.62), xytext=(FDR_HELDOUT * 100, 0.48), zorder=2,
                arrowprops=dict(arrowstyle="-|>", lw=sfs.LINE_PT, color="black", mutation_scale=7))
    ax.text(0.9 * (FDR_HELDOUT * 100 + 100 * FDR_HEADLINE[0]) / 2, 0.52, "x2.5", ha="center",
            va="bottom", fontsize=sfs.FONT_PT)
    for i, r in enumerate(rows):
        yy = i + 2.4
        if r["estimated"]:
            ax.plot([r["lo"], r["hi"]], [yy, yy], color="black", lw=sfs.LINE_PT,
                    solid_capstyle="butt", zorder=3)
            ax.plot([r["fdr"]], [yy], marker="s", ms=3.2, color="black", mew=0, zorder=4)
        else:
            ax.annotate("", (min(r["hi"], 39.5), yy), xytext=(0, yy), zorder=3,
                        arrowprops=dict(arrowstyle="-|>", lw=sfs.LINE_PT, color="#9A9A9A",
                                        mutation_scale=6))
    ax.set_yticks([0, 1.1] + [i + 2.4 for i in range(n)])
    ax.set_yticklabels(["held out", "corrected"] + [r["short"] for r in rows])
    for tl, r in zip(ax.get_yticklabels()[2:], rows):
        tl.set_color(INDEP_COL.get(r["indep"], GREY))
    ax.get_yticklabels()[0].set_color(GREY)
    ax.set_ylim(n + 2.0, -0.6)
    ax.set_xlim(0, 40)
    HS.ticks(ax, 0, 40, 5, axis="x")
    ax.set_xlabel("False discovery rate (%)", labelpad=2)
    ax.tick_params(length=2, width=sfs.LINE_PT)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.axhline(1.75, color=GREY, lw=sfs.LINE_PT, zorder=1)
    return ax, rows


#: Einar, round 11: "just show the FDR as a normal bargraph". The forest, the calls bar and the
#: ladder were the three candidates he was shown; `bars` is what he chose instead of all of them.
C_CANDIDATES = {"bars": ("bars", c_bars)}


def figure3(D, c_kind="bars"):
    """Figure 3, publication version: Einar's chosen version 01 with the round-11 rules and the new
    panel C. A how many data types reach a call alone; B what every call is against the annotation;
    C the false discovery rate; D-G four clusters of known biology holding integration-only members,
    each as a network whose nodes carry COLOURED OUTLINES matched to the circles under its matrix."""
    labs, short = V._labs(D)
    W = 7.5
    hb = 1.15
    c_h = 1.55
    nrow, cell, net = 8, 0.16, 1.45
    block_h = max(net + 0.30, nrow * cell + cell + 0.62)
    H = 0.22 + max(hb, c_h - 0.40) + 0.52 + 0.46 + 2 * (block_h + 0.30)
    fig = sfs.figure(W, H)
    t = H - 0.22
    ax, _ = p_dependency(fig, 0.66, t - hb, hb, D, labs, short)
    letter(fig, 0.02, H - 0.02, "A")
    bx = 0.66 + len(labs) * sfs.SLOT_IN + 0.70
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper right")   # upper left sat on the LOPIT bar once it passed 1,000 calls
    letter(fig, bx - 0.56, H - 0.02, "B")
    cx = bx + len(labs) * sfs.SLOT_IN + 0.72
    name, fn = C_CANDIDATES[c_kind]
    axc, crows = fn(fig, cx, t - hb, hb, D, labs, short)
    letter(fig, cx - 0.56, H - 0.02, "C")
    t2 = t - max(hb, c_h - 0.40) - 0.52 - 0.46
    nums = {"C": crows, "findings": []}
    for i, g in enumerate(exemplars(D)):
        col, rw = i % 2, i // 2
        x0 = 0.30 + col * 3.62
        y0 = t2 - rw * (block_h + 0.30)
        prop = str(g["proposed_genes"]).split(";")
        genes = prop[:6]
        axN, axH, axC, shown, known, _p = network_heat(fig, x0, y0, D, g, genes, net=net, cell=cell,
                                                       title=group_title(D, g, 26))
        cbar(fig, x0 + net + 0.46 + len(genes) * cell + 0.10, y0 - nrow * cell, 0.07, nrow * cell,
             title="Confidence" if col else "")
        letter(fig, x0 - 0.26, y0 + 0.22, "DEFG"[i])
        nums["findings"].append({"panel": "DEFG"[i], "label": g["label"], "value": g["value"],
                                 "cluster": int(g["cluster"]), "known": int(g["known"]),
                                 "proposed": int(g["proposed"]),
                                 "shown": [gene_name(D, x) for x in genes]})
    return fig, nums


def figure_s_host(D):
    """Supplementary figure: host-facing, in the same form as figure 3, on the REBUILT (union) label.

    A the cluster of known host-facing proteins with the candidates ParaScape adds, as a network, and
    B what the data types say about each candidate; C what the candidates share (signal peptide, TEXEL);
    D what each data type alone recovers; E the negative result -- held constant for secretion, the
    score is close to uninformative; F the false discovery rate of the positive calls per label variant.
    """
    known_pos, calls = union_groups(D)
    # the cluster AROUND THE KNOWN host-facing proteins, which is what the figure is about: cluster 6
    # holds 51 of the 81 known positives. The biggest call cluster (4) is the SRS surface antigens and
    # holds only 4 of them, so it is not the cluster this figure is asking about.
    kc = D["genes"].reindex(list(known_pos))["cluster"]
    cl = int(kc[kc >= 0].value_counts().idxmax())
    sub = calls[calls["cluster"] == cl].sort_values("certainty", ascending=False)
    new = [g for g in sub.loc[sub["new"], "gene_id"]]
    # the known members come from the gene table, not the call table: a gene that already carries the
    # label is not a call, so it never appears in `sub`
    gcl = D["genes"]["cluster"]
    kn = [g for g in known_pos if g in gcl.index and int(gcl.loc[g]) == cl]
    W = 7.5
    nrow, cell, net = 2, 0.16, 2.15
    genes = new[:len(NODE_COLS)]
    H = 0.22 + max(net + 0.30, 8 * cell + cell + 0.92) + 0.30 + 1.15 + 0.60 + 0.22
    fig = sfs.figure(W, H)
    t = H - 0.22
    # --- A/B the cluster and what the data types say, in the round-11 colour pattern
    g = pd.Series({"known_genes": ";".join(kn), "proposed_genes": ";".join(new),
                   "label": "host-facing (papers)", "value": "host-facing"}, name=-1)
    axN, axH, axC, shown, _k, _p = _host_network_heat(fig, 0.30, t, D, sub, kn, new, genes, net, cell)
    letter(fig, 0.02, t + 0.22, "A")
    hx = 0.30 + net + 0.46
    letter(fig, hx - 0.30, t + 0.22, "B")
    cbar(fig, hx + len(genes) * cell + 0.10, t - 8 * cell, 0.07, 8 * cell)
    # --- C what the candidates share, on the same row as the cluster
    cxp = 0.30 + net + 0.46 + len(genes) * cell + 1.06
    axc, rows = p_sptexel(fig, cxp, t - 1.15, 1.15, D)
    for k_, (t_, c_) in enumerate((("random (ref.)", GREY), ("known", KNOWN_DARK), ("new", PROPOSED_LIGHT))):
        # outside the frame: inside it, "random (ref.)" ran over the SP bars
        axc.text(1.04, 0.95 - 0.14 * k_, t_, color=c_, fontsize=sfs.FONT_PT, ha="left", va="top",
                 transform=axc.transAxes)
    letter(fig, cxp - 0.60, t + 0.22, "C")
    # --- D-F the second row: what separates exported from secretory, and what it costs
    t2 = t - max(net + 0.30, 8 * cell + cell + 0.92) - 0.30
    axd, auc = p_secretory_auc(fig, 0.72, t2 - 1.15, 1.15, D)
    letter(fig, 0.02, t2 + 0.20, "D")
    ex = 0.72 + 8 * sfs.SLOT_IN + 0.84
    axe, pres = p_prespecified(fig, ex, t2 - 1.15, 1.15, D)
    letter(fig, ex - 0.64, t2 + 0.20, "E")
    fx = ex + 9 * sfs.SLOT_IN + 0.82
    axf, fdr = p_arm_fdr(fig, fx, t2 - 1.15, 1.15, D)
    letter(fig, fx - 0.60, t2 + 0.20, "F")
    nums = {"cluster": cl, "known_in_cluster": len(kn), "candidates": len(new),
            "shown": [gene_name(D, x) for x in genes], "sptexel": rows,
            "secretory_auc": auc, "prespecified": pres, "arm_fdr": fdr}
    return fig, nums


#: short names for the nine predictions that were written down in advance, with their direction
PRESPEC_SHORT = {"invivo_minus_hff": "fit\u0394", "pn_ps": "pN/pS", "nonsynonymous_per_kb": "nsSNP",
                 "transcript_r_MYR1": "MYR1", "mature_frac_plddt_below70": "disord",
                 "lineage_specific": "linsp", "has_pf_ortholog": "PfOrth",
                 "fit_invitro_hff": "invit", "ifng_minus_naive": "IFN\u0394"}


def p_prespecified(fig, x, y, h, D):
    """Nine directional predictions, each written down in advance with its reason, each tested one-sided
    and oriented so that above 0.5 is the predicted direction. ALL NINE came out the predicted way
    (P = 0.012 on a joint permutation that carries the correlation between them; mean oriented AUC
    0.570 against 0.500). NONE survives correction on its own (q = 0.079 at best), so the panel says
    the biology is right in aggregate and too thin per gene."""
    P = pd.read_csv(os.path.join(IDEAS, "prespecified.csv")).sort_values("auc_as_predicted",
                                                                         ascending=False)
    ax = sfs.cond_axes(fig, x, y, len(P), h)
    for i, (_, r) in enumerate(P.iterrows()):
        ax.bar(i, float(r["auc_as_predicted"]), sfs.BAR_FRAC, color=PARA, lw=0, zorder=2)
        ax.plot([i, i], [float(r["auc_lo"]), float(r["auc_hi"])], color="black", lw=sfs.LINE_PT,
                solid_capstyle="butt", zorder=5)
    ax.axhline(0.5, color=GREY, lw=1.0, ls=(0, (2, 1.5)), zorder=3)
    ax.text(1.01, 0.5, "chance", ha="left", va="center", fontsize=sfs.FONT_PT,   # at the line end, off the bars
            color="black", transform=ax.get_yaxis_transform())
    tilt(ax, [PRESPEC_SHORT.get(f, str(f)[:6]) for f in P["feature"]])
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0.36, 0.80)
    HS.ticks(ax, 0.4, 0.8, 5)
    ax.set_ylabel("Predicted direction (AUC)", labelpad=2)
    return ax, P[["signal", "feature", "auc_as_predicted", "auc_lo", "auc_hi", "p_one_sided",
                  "q_nine"]].round(4).to_dict("records")


def p_arm_fdr(fig, x, y, h, D):
    """Held-out false discovery rate of the secretory proteins each model calls exported, on genes it
    never saw, against the 0.347 a model that knows nothing would reach. Only the integrated model's
    interval sits wholly below that reference."""
    F = pd.read_csv(os.path.join(IDEAS, "fdr_rows.csv"))
    want = [("all data (published", "all data"), ("new signals combined", "new sig."),
            ("polymorphism", "polym."), ("disorder_after_sp", "disord."),
            ("export_machinery", "export"), ("fitness_levels", "fitness")]
    ax = sfs.cond_axes(fig, x, y, len(want), h)
    rows = []
    for i, (key, short) in enumerate(want):
        r = F[F["result"].str.contains(key, regex=False)].iloc[0]
        ax.bar(i, 100 * float(r["fdr"]), sfs.BAR_FRAC, color=PARA, lw=0, zorder=2)
        ax.plot([i, i], [100 * float(r["fdr_lo"]), 100 * float(r["fdr_hi"])], color="black",
                lw=sfs.LINE_PT, solid_capstyle="butt", zorder=5)
        rows.append({"arm": short, "fdr": float(r["fdr"]), "lo": float(r["fdr_lo"]),
                     "hi": float(r["fdr_hi"]), "calls": int(r["cases"])})
    ax.axhline(34.7, color=GREY, lw=1.0, ls=(0, (2, 1.5)), zorder=3)
    ax.text(-0.4, 38.5, "no knowledge", ha="left", va="bottom", fontsize=sfs.FONT_PT,   # above the left error bars
            color="black")
    tilt(ax, [s_ for _k, s_ in want])
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0, 60)
    HS.ticks(ax, 0, 60, 5)
    ax.set_ylabel("False discovery rate (%)", labelpad=2)
    return ax, rows


def _host_network_heat(fig, x, y, D, sub, kn, new, genes, net, cell):
    """The host-facing cluster drawn in the standing pattern, from the rebuilt label's own call table
    (there is no proposal-group row for it, so the edges come from the gene map neighbourhood)."""
    import networkx as nx
    M = D["map"]
    members = [g for g in kn + new if g in M.index]
    X = M.reindex(members)[["x", "y"]].to_numpy(float)
    G = nx.Graph()
    G.add_nodes_from(members)
    d = np.hypot(X[:, None, 0] - X[None, :, 0], X[:, None, 1] - X[None, :, 1])
    np.fill_diagonal(d, np.inf)
    for i in range(len(members)):                      # each gene to its four closest in the map
        for j in np.argsort(d[i])[:4]:
            G.add_edge(members[i], members[j], w=1.0 / (d[i, j] + 1e-3))
    pos = nx.spring_layout(G, weight="w", seed=1, k=1.6 / np.sqrt(max(len(members), 1)))
    axN = sfs.free_axes(fig, x, y - net, net, net, kind="other")
    P = np.array([pos[m] for m in members])
    for a, b in G.edges():
        axN.plot(*zip(pos[a], pos[b]), color=GREY, lw=sfs.LINE_PT, alpha=0.45, zorder=1)
    kk = [m for m in members if m in set(kn)]
    module_hull(axN, [pos[m] for m in kk], label=None, among=list(pos.values()))
    axN.scatter([pos[m][0] for m in kk], [pos[m][1] for m in kk], s=11, color=NET_KNOWN, lw=0,
                zorder=3)
    shown = {gn: NODE_COLS[i] for i, gn in enumerate(genes)}
    rest = [m for m in members if m not in set(kn) and m not in shown]
    axN.scatter([pos[m][0] for m in rest], [pos[m][1] for m in rest], s=18, color=NET_PROPOSED,
                lw=0, zorder=4)
    for gn, c in shown.items():
        if gn in pos:
            axN.scatter(*pos[gn], s=30, color=NET_PROPOSED, lw=1.0, edgecolors=c, zorder=5)
    px = (P[:, 0].max() - P[:, 0].min()) * 0.07 + 1e-3
    py = (P[:, 1].max() - P[:, 1].min()) * 0.07 + 1e-3
    axN.set_xlim(P[:, 0].min() - px, P[:, 0].max() + px)
    axN.set_ylim(P[:, 1].min() - py, P[:, 1].max() + py)
    axN.set_xticks([])
    axN.set_yticks([])
    for sp in axN.spines.values():
        sp.set_visible(False)
    axN.set_title(f"host-facing cluster {int(sub['cluster'].iloc[0])}", fontsize=sfs.FONT_PT, pad=1,
                  loc="left", color=NET_KNOWN)
    tc = D["tc"][D["tc"]["label"] == "host-facing (papers)"].set_index("gene_id").reindex(genes)
    cols = [f"conf {t_}" for t_ in TYPES]
    A = np.c_[tc[cols].to_numpy(float), tc["conf_all"].to_numpy(float)].T
    tm = D["tm"].reindex(genes)
    S = np.c_[tm[list(TYPES)].to_numpy(float), tm["all"].to_numpy(float)].T
    A = np.where(np.where(np.isfinite(S), S, 0.0) > 0, A, np.nan)
    hx = x + net + 0.46
    axH = square_heat(fig, hx, y - 8 * cell, len(genes), 8, cell, A, mark="×")
    axH.set_yticklabels([TYPE_SHORT[t_] for t_ in TYPES] + ["All"])
    axH.set_xticklabels([])
    axC = fig.add_axes(sfs._rect(fig, hx, y - 8 * cell - cell, len(genes) * cell, cell))
    axC._fs_n, axC._fs_kind = None, "other"
    fig._fs_axes.append(axC)
    axC.set_xlim(-0.5, len(genes) - 0.5)
    axC.set_ylim(-0.5, 0.5)
    axC.scatter(range(len(genes)), [0] * len(genes), s=26, c=[shown[g_] for g_ in genes], lw=0)
    axC.set_xticks(range(len(genes)))
    axC.set_xticklabels([gene_name(D, g_) for g_ in genes], rotation=45, ha="right",
                        rotation_mode="anchor")
    axC.set_yticks([])
    axC.tick_params(length=0, pad=2.0)
    for sp in axC.spines.values():
        sp.set_visible(False)
    return axN, axH, axC, shown, kn, new


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    style()
    D = V.load()
    os.makedirs(args.out, exist_ok=True)
    report = {}
    fig, nums = figure3(D)
    probs = sfs.check_figure(fig)
    print("fig3_final_v3:", "clean" if not probs else probs, flush=True)
    p = os.path.join(args.out, "fig3_final_v3.png")
    fig.savefig(p, dpi=300, bbox_inches="tight", pad_inches=0.02)
    fig.savefig(p.replace(".png", ".pdf"), bbox_inches="tight", pad_inches=0.02)
    report["fig3_numbers"] = nums
    plt.close(fig)
    fig, nums = figure_s_host(D)
    probs = sfs.check_figure(fig)
    print("figS_host_facing_v1:", "clean" if not probs else probs, flush=True)
    p = os.path.join(args.out, "figS_host_facing_v1.png")
    fig.savefig(p, dpi=300, bbox_inches="tight", pad_inches=0.02)
    fig.savefig(p.replace(".png", ".pdf"), bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    report["figS_host_facing_v1"] = nums
    json.dump(report, open(os.path.join(args.out, "final_numbers.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
