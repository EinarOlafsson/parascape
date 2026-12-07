"""The metabolism figure, version 2: false discovery rates, named genes, and the Lourido conventions.

Version 1 (`metabolism_figure.py`) is kept. This version folds in three things that landed after it:

1. **False discovery rates, read from the audit** (`parascape/fdr_audit.py`,
   `/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03/`), never recomputed here. The audit's
   vocabulary is used as it stands: *estimated*, *upper bound only*, *cannot be estimated*. Nine of the
   ten pathways cannot support an FDR at all, and the figure says so rather than printing a number.
   The placement FDR falls with the margin, so the margin is drawn and the operating margin is marked.
2. **The conflicts are five, not eight.** Of the eight added ETC genes whose call conflicts with the
   ToxoDB annotation, three (VDAC, MPC2, mS153) are never placed in a part of the cascade at all: the
   placement rule declines them. That is a point in the method's favour and is stated as one.
3. **The Lourido conventions** (`docs/lourido_figure_conventions.md`, `lourido.py`): no force-directed
   networks of unnamed nodes, genes NAMED with his typographic code (bold = established member,
   regular coloured = characterised with a possible novel role, italic = uncharacterised), known
   against added as DARK and LIGHT of one hue, similarity matrices as filled square cells, tokens on
   the plotting area (counts, n, FDR, named threshold lines) but never sentences, keys inside the axes.

Two files are written, so the two treatments of the same two panels can be compared:
  * `fig_metabolism_v2` -- the ETC as a map with a named callout table, glycolysis as a named network;
  * `fig_metabolism_v2_altDE` -- the same two pathways with the treatments swapped.

Plots only: every number comes from `parascape.pathway_atlas`, `parascape.seed_set_features` and
`parascape.fdr_audit`, through `fig6_compute.py`, `metabolism_compute.py` and the FDR audit.

    python -I metabolism_figure_v2.py --data DIR --out DIR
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
sys.path.insert(0, HERE)
for p in ("/media/carruthers/mnt2/parascape/cluster_fig_v4", "/media/carruthers/mnt2/parascape/cluster_fig_v5"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_house_v18 as HS  # noqa: E402
import fig34_final as F34  # noqa: E402
import lourido as L  # noqa: E402
import metabolism_figure as V1  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

from parascape import pathway_atlas as PA  # noqa: E402

SHORT = PA.PATHWAYS
GREY, LIGHT = sfs.CONTROL, sfs.BACKGROUND
#: Known against added: DARK and LIGHT of ONE hue (hyperLOPIT Fig 3B, survey section 5), and that hue
#: is TEAL, not the blue of the heatmaps (Einar, round 11: "as we use blue for the heat-maps it would be
#: better to use teal for the known nodes ... that way there is no confusion between heatmap confidence
#: and the established network"). The placement matrices stay blue; nothing drawn as a gene is blue.
KNOWN, ADDED = "#0D6E5C", "#9ED9CD"
#: the network and map titles carry the same teal, for the same reason
TITLE_COL = KNOWN
#: the call classes keep their own colours, because they carry information the hue pair cannot
CLASS_COL = {"validated": GREY, "likely wrong": sfs.MAGENTA, "supported": sfs.LIGHTBLUE, "new": sfs.TEAL}
CLASS_LABEL = {"validated": "validated", "likely wrong": "conflicting", "supported": "supported",
               "new": "new"}
CLASS_ORDER = ["validated", "likely wrong", "supported", "new"]
PLACED = ("ETC / OXPHOS", "glycolysis")
PART_SHORT = V1.PART_SHORT
DIRECTION = [("upstream", sfs.TEAL), ("downstream", sfs.LIGHTBLUE), ("not ordered", GREY)]
RESPONSES = (("ATQ", "drug", "ETC / OXPHOS", "ATQ – ETC"),
             ("brady 48h", "stage", "glycolysis", "brady – glyco."))
CLASSES = (("known", KNOWN, "known"), ("added", ADDED, "added"), ("other genes", LIGHT, "other"))
#: one colour per gene shown beside a network: the node OUTLINE and the circle under its heatmap column
#: carry the same colour, which is how a reader joins the two (round 11). The list is the figures-3-and-4
#: implementation's, imported rather than re-chosen, so a colour means the same thing in both figures.
NODE_COLS = F34.NODE_COLS
#: the margin at which the placement FDR first excludes the chance rate (audit, placement_fdr.csv)
OPERATING_MARGIN = 0.05
AUDIT = os.environ.get("PARASCAPE_FDR_AUDIT", "/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03")
MAP = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/map.csv"
#: panel J (atovaquone / bradyzoite responses of known and added members); off since 2026-12-06
SHOW_RESPONSES = False


def style():
    V4.style()
    plt.rcParams.update({"axes.linewidth": sfs.LINE_PT, "xtick.major.width": sfs.LINE_PT,
                         "ytick.major.width": sfs.LINE_PT, "lines.linewidth": sfs.LINE_PT,
                         "patch.linewidth": sfs.LINE_PT, "font.size": 8.0, "axes.labelsize": 8.0,
                         "axes.titlesize": 8.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0})


def load(data, fig6):
    D = V1.load(data, fig6)
    D["pathway_fdr"] = pd.read_csv(os.path.join(AUDIT, "pathway_fdr.csv"))
    D["placement_fdr"] = pd.read_csv(os.path.join(AUDIT, "placement_fdr.csv"))
    M = pd.read_csv(MAP)
    D["map"] = M.drop_duplicates("gene_id").set_index("gene_id")[["x", "y"]]
    idt = pd.read_csv(os.path.join(ROOT, "parascape", "data", "toxodb_identity.tsv"), sep="\t")
    idt = idt.drop_duplicates("gene_id").set_index("gene_id")
    D["gname"] = idt["gene_name"].to_dict()
    D["product"] = idt["product"].to_dict()
    return D


# --------------------------------------------------------------------------------- naming genes
def gene_name_only(D, g, n=14):
    """Just the gene name for a network node, where an identifier as well would not fit; the
    identifier is in the matrices, the callouts and the per-panel CSVs."""
    nm = str(D["gname"].get(g, "") or "").strip()
    if nm in ("", "nan", "None"):
        nm = str(g).replace("TGME49_", "")
    return nm if len(nm) <= n else nm[:n - 1] + "\u2026"


def gene_label(D, g, with_id=False, n=18):
    """The gene NAME where the protein has one, otherwise THE NUMBER ALONE (Einar, round 11).

    `fig34_final.gene_name` is that rule's one implementation; this only shortens an unusually long
    name so a tilted tick label cannot widen a panel."""
    nm = F34.gene_name(D, g)
    return nm if len(nm) <= n else nm[:n - 1] + "\u2026"


def gene_name_only(D, g, n=14):
    """Just the gene name for a network node, where an identifier as well would not fit; the
    identifier is in the matrices, the callouts and the per-panel CSVs."""
    nm = str(D["gname"].get(g, "") or "").strip()
    if nm in ("", "nan", "None"):
        nm = str(g).replace("TGME49_", "")
    return nm if len(nm) <= n else nm[:n - 1] + "\u2026"


def gene_label(D, g, with_id=False, n=18):
    """The gene NAME where the protein has one (LDH2, ENO1, ATP-B), and otherwise THE NUMBER ALONE
    (211040): never the TGME49_ prefix, never the accession, never the product (Einar, round 11).
    Prefixes and product descriptions belong in a table, and are in the per-panel CSVs."""
    nm = str(D["gname"].get(g, "") or "").strip()
    if nm not in ("", "nan", "None"):
        return nm if len(nm) <= n else nm[:n - 1] + "…"
    return str(g).replace("TGME49_", "")


def uncharacterised(D, g):
    p = str(D["product"].get(g, "") or "").lower()
    return ("hypothetical" in p) or ("unspecified" in p) or p in ("", "nan")


def status_of(D, gene, verdict):
    """His typographic code: bold established, regular coloured a possible novel role, italic unknown."""
    if verdict == "known":
        return "known"
    return "unknown" if uncharacterised(D, gene) else "role"


def fdr_token(row):
    """The audit's own words, never a point estimate where there is no power."""
    if str(row["status"]) == "estimated":
        return "FDR %.0f%% (%.0f–%.0f)" % (100 * row["fdr"], 100 * row["lo"], 100 * row["hi"])
    if str(row["status"]) == "upper bound only":
        return "FDR ≤ %.0f%%" % (100 * row["hi"])
    return "FDR cannot be estimated"


# --------------------------------------------------------------------------------- panel pieces
def gene_map(ax, D, pathway, nodes, title=None):
    """The gene map, the pathway's known members dark and its added members light over a grey cloud.

    His form for "a cluster of known biology with proposed new members" is the embedding with the
    members picked out, not a force-directed graph (survey section 6)."""
    M = D["map"]
    ax.scatter(M["x"], M["y"], s=0.6, color="#E2E2E2", lw=0, zorder=1, rasterized=True)
    for status, colour, size in (("known", KNOWN, 4.0), ("added", ADDED, 7.0)):
        g = [x for x in nodes.loc[nodes["status"] == status, "gene_id"] if x in M.index]
        ax.scatter(M.loc[g, "x"], M.loc[g, "y"], s=size, color=colour, lw=0, zorder=3)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel("UMAP", labelpad=1)
    if title:
        ax.set_title(title, fontsize=sfs.FONT_PT, pad=2, loc="left", color=TITLE_COL)
    return ax


def colour_network(ax, D, pathway, shown, seed=1, title=None):
    """The pathway as a network with NO TEXT ON IT (round 11): known members dark, added members light,
    and each added member that has a column in the placement matrix outlined in its own colour, which is
    repeated as a circle under that column. The pattern and its colours are the figures-3-and-4
    implementation's (`fig34_final.network_heat`), not a second one.
    """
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
            ax.plot(*zip(pos[e["a"]], pos[e["b"]]), color=GREY, lw=sfs.LINE_PT, alpha=0.55, zorder=1)
    known = [g for g in N.loc[N["status"] == "known", "gene_id"] if g in pos]
    ax.scatter([pos[g][0] for g in known], [pos[g][1] for g in known], s=11, color=KNOWN, lw=0,
               zorder=3, alpha=0.95)
    add = [g for g in N.loc[N["status"] == "added", "gene_id"] if g in pos]
    rest = [g for g in add if g not in shown]
    if rest:
        ax.scatter([pos[g][0] for g in rest], [pos[g][1] for g in rest], s=20, color=ADDED, lw=0,
                   zorder=4, alpha=0.95)
    for g, colour in shown.items():
        if g in pos:
            ax.scatter(*pos[g], s=30, color=ADDED, lw=1.0, edgecolors=colour, zorder=5)
    P = np.array(list(pos.values()))
    px = (P[:, 0].max() - P[:, 0].min()) * 0.07 + 1e-3
    py = (P[:, 1].max() - P[:, 1].min()) * 0.07 + 1e-3
    ax.set_xlim(P[:, 0].min() - px, P[:, 0].max() + px)
    ax.set_ylim(P[:, 1].min() - py, P[:, 1].max() + py)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    if title:
        ax.set_title(title, fontsize=sfs.FONT_PT, pad=2, loc="left", color=TITLE_COL)
    return N


def callout_entries(D, pathway, place, parts_table, per_part=1):
    """A callout table of NAMED genes beside the map (Brieflow Fig 5A): one bold known anchor per
    part of the cascade, then the added members placed there, most confident first."""
    order = [n for n, _p in PA.CASCADE_SEGMENTS[pathway]]
    P = place[place["pathway"] == pathway]
    anchors = parts_table[parts_table["pathway"] == pathway]
    out = []
    for part in order:
        sub = P[P["part"] == part].sort_values("margin", ascending=False)
        if not len(sub):
            continue
        a = anchors[anchors["part"] == part]
        out.append((f"{PART_SHORT[part]}: {len(a)} known, {len(sub)} added", "title"))
        if len(a):
            out.append((gene_label(D, a["gene_id"].iloc[0], n=26), "known"))
        for _i, r in sub.head(per_part).iterrows():
            out.append((gene_label(D, r["gene_id"], n=26), status_of(D, r["gene_id"], r["verdict"])))
    return out


def draw_callout(fig, x_in, y_in, entries, line_in=0.145, colour_of=None):
    """`lourido.callout`, drawn at a figure position with per-entry colour."""
    W, H = fig.get_size_inches()
    y = y_in
    for text, status in entries:
        kw = dict(fontweight="bold") if status == "known" else (
            dict(style="italic") if status == "unknown" else {})
        if status == "title":
            kw = dict(fontweight="semibold")
        col = "black" if status in ("known", "title") else (colour_of or {}).get(text, "#333333")
        fig.text(x_in / W, y / H, text, fontsize=sfs.FONT_PT, va="top", ha="left", color=col, **kw)
        y -= line_in
    return y


def placement_matrix(fig, D, pathway, left, bottom, cell, cbar=None, cbar_gap=0.12,
                     colour_row=None, only=None):
    """Added members (columns, NAMED) against the parts of the cascade (rows): a FILLED SQUARE
    heatmap, which is his form for a similarity matrix. Circles are his idiom only for enrichment,
    where area carries a second per-cell variable; here the anchor count is a property of the ROW,
    so it is written into the row label instead of being drawn as a size."""
    order = [n for n, _p in PA.CASCADE_SEGMENTS[pathway]]
    P = D["place"][D["place"]["pathway"] == pathway].copy()
    off = P[P["part"].isna()]
    P = P[P["part"].notna()].sort_values("margin", ascending=False)
    if only is not None:
        P = P[P["gene_id"].isin(list(only))]
    cols = [f"similarity: {n}" for n in order]
    M = P[cols].to_numpy(float).T
    anchors = D["parts"][D["parts"]["pathway"] == pathway]["part"].value_counts()
    rows = [f"{PART_SHORT[n]} ({int(anchors.get(n, 0))})" for n in order]
    names = [gene_label(D, g) for g in P["gene_id"]]
    ax, cb = L.heatmap(fig, left, bottom, M, rows, names, cell=cell, cmap=L.blues(0.02, 0.95),
                       norm=Normalize(0, 0.55), cbar=cbar, cbar_gap=cbar_gap,
                       cbar_title="Similarity to the closest\nknown member (cosine)",
                       ticks=[0, 0.2, 0.4, 0.55], rotate_x=90)
    if cb is not None:
        cb.ax.yaxis.set_label_position("right")
    for t, v in zip(ax.get_xticklabels(), P["verdict"]):
        t.set_color(CLASS_COL.get(v, "black"))
    if colour_row is not None:
        # one circle per column in the node's colour, directly under the matrix (round 11)
        ax.set_xticklabels([])
        axc = fig.add_axes(sfs._rect(fig, left, bottom - cell, len(P) * cell, cell))
        axc._fs_n, axc._fs_kind = None, "other"
        fig._fs_axes.append(axc)
        axc.set_xlim(-0.5, len(P) - 0.5)
        axc.set_ylim(-0.5, 0.5)
        hit = [(i, colour_row[g]) for i, g in enumerate(P["gene_id"]) if g in colour_row]
        if hit:
            axc.scatter([i for i, _c in hit], [0] * len(hit), s=26, c=[c for _i, c in hit], lw=0,
                        zorder=3)
        axc.set_xticks(range(len(P)))
        axc.set_xticklabels([gene_label(D, g) for g in P["gene_id"]], rotation=90)
        for t, v in zip(axc.get_xticklabels(), P["verdict"]):
            t.set_color(CLASS_COL.get(v, "black"))
        axc.set_yticks([])
        axc.tick_params(length=0, pad=2.0)
        for sp in axc.spines.values():
            sp.set_visible(False)
    # the operating margin, as a named threshold line on the plotting area
    k = int((P["margin"] >= OPERATING_MARGIN).sum())
    if 0 < k < len(P):
        ax.axvline(k - 0.5, color="black", lw=sfs.LINE_PT, ls=(0, (2, 2)), zorder=5)
        ax.text(k - 0.7, -0.62, "margin ≥ %.2f" % OPERATING_MARGIN, ha="right", va="bottom",
                fontsize=sfs.FONT_PT)
    return ax, cb, P, off


def fdr_panel(ax, D):
    """The placement FDR against the margin, with the operating margin and the chance FDR named on
    the plotting area. A cutoff the audit calls "cannot be estimated" is an OPEN marker."""
    F = D["placement_fdr"]
    for pathway, colour in (("ETC / OXPHOS", sfs.BLUE), ("glycolysis", sfs.TEAL)):
        g = F[(F["pathway"] == pathway) & np.isfinite(F["margin"])].sort_values("margin")
        ax.plot(g["margin"], 100 * g["fdr"], color=colour, lw=sfs.LINE_PT, zorder=3)
        for _i, r in g.iterrows():
            est = str(r["status"]) == "estimated"
            ax.plot([r["margin"], r["margin"]], [100 * r["lo"], 100 * r["hi"]], color=colour,
                    lw=sfs.LINE_PT, zorder=2, solid_capstyle="butt")
            ax.scatter([r["margin"]], [100 * r["fdr"]], s=9, zorder=4,
                       facecolor=colour if est else "white", edgecolor=colour,
                       linewidths=sfs.LINE_PT)
    chance = 100 * float(F[F["pathway"] == "pooled"]["fdr_chance"].iloc[0])
    ax.axhline(chance, color=GREY, lw=sfs.LINE_PT, ls=(0, (1.5, 1.5)), zorder=1)
    # one key line above the frame (inside it, "guessing" sat on the last point and the line names on the error
    # bars and the operating-margin line once the data moved)
    for x_, t_, c_ in ((0.0, "ETC", sfs.BLUE), (0.2, "glycolysis", sfs.TEAL)):   # dotted grey = guessing, in the legend
        ax.text(x_, 1.03, t_, ha="left", va="bottom", fontsize=sfs.FONT_PT, color=c_, transform=ax.transAxes)
    ax.axvline(OPERATING_MARGIN, color="black", lw=sfs.LINE_PT, ls=(0, (2, 2)), zorder=1)
    ax.set_xlim(-0.012, 0.212)
    ax.set_ylim(0, 100)
    HS.ticks(ax, 0, 0.2, 5, axis="x", fmt="%g")
    HS.ticks(ax, 0, 100, 5, axis="y", fmt="%g")
    ax.set_xlabel("Margin to the next part (cosine)", labelpad=2)
    ax.set_ylabel("False discovery rate (%)", labelpad=2)
    return ax


# --------------------------------------------------------------------------------- the figure
def draw(data, fig6, out, tag="v2", swap=False):
    style()
    D = load(data, fig6)
    rng = np.random.default_rng(0)
    numbers = {}
    W = 8.27
    # panel F: one square column per placed added ETC gene. When they no longer fit beside a colour bar at the
    # 0.155 in cell (36 columns did; 46 do not), the colour bar goes below the matrix and the page grows.
    _P = D["place"]
    n_cols = int(((_P["pathway"] == "ETC / OXPHOS") & _P["part"].notna()).sum())
    f_below = (not swap) and n_cols * 0.155 > W - 1.10 - 1.15
    H = (9.55 + (0.60 if f_below else 0.0)) if not swap else 7.05
    fig = sfs.figure(W, H)
    M = D["members"]
    known = M[M["status"] == "known"].groupby("pathway").size()
    add = M[M["status"] == "added"].groupby(["pathway", "verdict"]).size().unstack(fill_value=0)
    n_add = M[M["status"] == "added"].groupby("pathway").size()
    paths = sorted(SHORT, key=lambda p: (-int(n_add.get(p, 0)), -int(known.get(p, 0))))
    PF = D["pathway_fdr"].set_index("pathway")

    if swap:
        return draw_alternative(fig, D, out, tag, numbers)

    # ------------------------------------------------------------------ A membership, one hue
    top1 = H - 0.34
    hA = 1.45
    xA = 0.62
    axA = sfs.cond_axes(fig, xA, top1 - hA, len(paths), hA)
    k = np.array([float(known.get(p, 0)) for p in paths])
    a = np.array([float(n_add.get(p, 0)) for p in paths])
    axA.set_ylim(0, 1.30 * (k + a).max())
    L.known_proposed_bars(axA, [SHORT[p] for p in paths], k, a, hue_known=KNOWN,
                          hue_proposed=ADDED, totals=False)
    HS.tilt(axA, [SHORT[p] for p in paths])
    HS.ticks(axA, 0, 120, 4)
    axA.set_ylabel("Genes (n)", labelpad=2)
    HS.text_legend(axA, [("known", KNOWN), ("added", ADDED)], loc="upper right")
    HS.letter(fig, xA - 0.52, top1 + 0.20, "A")
    numbers["members"] = {SHORT[p]: {"known": int(known.get(p, 0)), "added": int(n_add.get(p, 0)),
                                     **{c: int(add.loc[p, c]) if p in add.index and c in add.columns else 0
                                        for c in CLASS_ORDER}} for p in paths}

    # ------------------------------------------------------------------ B added members by class
    gained = [p for p in paths if n_add.get(p, 0) > 0]
    xB = xA + len(paths) * sfs.SLOT_IN + 0.95
    axB = sfs.cond_axes(fig, xB, top1 - hA, max(len(gained), 4), hA)
    bottom = np.zeros(len(gained))
    for c in CLASS_ORDER:
        v = np.array([float(add.loc[p, c]) if p in add.index and c in add.columns else 0.0
                      for p in gained])
        axB.bar(range(len(gained)), v, sfs.BAR_FRAC, bottom=bottom, color=CLASS_COL[c],
                alpha=sfs.ALPHA, lw=0)
        bottom = bottom + v
    axB.set_xlim(-0.5, max(len(gained), 4) - 0.5)
    axB.set_ylim(0, 1.30 * bottom.max())
    HS.tilt(axB, [SHORT[p] for p in gained])
    HS.ticks(axB, 0, 48, 5)
    axB.set_ylabel("Added members (n)", labelpad=2)
    HS.text_legend(axB, [(CLASS_LABEL[c], CLASS_COL[c]) for c in CLASS_ORDER], loc="upper right")
    HS.letter(fig, xB - 0.56, top1 + 0.20, "B")

    # ------------------------------------------------------------------ C held-out quality + FDR
    xC = xB + max(len(gained), 4) * sfs.SLOT_IN + 0.95
    axC = sfs.square_axes(fig, xC, top1 - hA, hA)
    PR = D["pr"]
    for name, colour in (("ETC / OXPHOS", sfs.BLUE), ("glycolysis", sfs.TEAL)):
        c = PR[PR["set"] == name]
        axC.plot(c["recall"], c["precision"], color=colour, lw=sfs.LINE_PT, zorder=3)
        axC.axhline(c["random"].iloc[0], color=GREY, lw=sfs.LINE_PT, ls=(0, (1.5, 1.5)), zorder=1)
    axC.set_xlim(0, 1.02)
    axC.set_ylim(0, 1.06)
    HS.ticks(axC, 0, 1, 5, axis="x")
    HS.ticks(axC, 0, 1, 5, axis="y")
    axC.set_xlabel("Recall", labelpad=2)
    axC.set_ylabel("Precision", labelpad=2)
    etc = PF.loc["ETC / OXPHOS"]
    axC.text(0.98, 0.95, fdr_token(etc), ha="right", va="top", fontsize=sfs.FONT_PT,
             color=sfs.BLUE, transform=axC.transAxes)
    gly = PF.loc["glycolysis"]                      # was the literal "8 calls", stale once the data moved
    # one line in the free band between the two curves; the audit status (estimated or not) is in the legend,
    # and a token is added only when there IS an estimate
    gl = "glycolysis"                               # its call count is in the legend (no room on the curve)
    if str(gly["status"]) == "estimated":
        gl += "\n" + fdr_token(gly)
    axC.text(0.20, 0.70, gl, ha="left", va="top", fontsize=sfs.FONT_PT, color=sfs.TEAL, transform=axC.transAxes)
    axC.text(0.10, 0.06, "random genes", ha="left", va="bottom", fontsize=sfs.FONT_PT, color=GREY,
             transform=axC.transAxes)
    HS.letter(fig, xC - 0.56, top1 + 0.20, "C")
    numbers["pathway_fdr"] = D["pathway_fdr"].to_dict("records")

    # ------------------------------------------------------------------ D ETC map + named callout
    top2 = top1 - hA - 0.95
    hD = 2.35
    xD = 0.30
    axD = sfs.free_axes(fig, xD, top2 - hD, 2.0, hD, kind="other")
    nD = D["nodes"][D["nodes"]["network"] == "ETC / OXPHOS"]
    gene_map(axD, D, "ETC / OXPHOS", nD, title="ETC")
    HS.text_legend(axD, [("known", KNOWN), ("added", ADDED), ("all genes", "#B4B4B4")],
                   loc="lower left")
    HS.letter(fig, xD - 0.22, top2 + 0.20, "D")
    draw_callout(fig, xD + 2.10, top2 - 0.02,
                 callout_entries(D, "ETC / OXPHOS", D["place"], D["parts"]), line_in=0.150,
                 colour_of={gene_label(D, r["gene_id"]): CLASS_COL.get(r["verdict"], "#333333")
                            for _i, r in D["place"].iterrows()})

    # ------------------------------------------------------------------ E glycolysis named network
    xE = xD + 4.15
    axE = sfs.free_axes(fig, xE, top2 - hD, 3.60, hD, kind="other")
    gly_net = D["nodes"][(D["nodes"]["network"] == "glycolysis") & (D["nodes"]["status"] == "added")]
    gly_shown = {g: NODE_COLS[i % len(NODE_COLS)] for i, g in enumerate(gly_net["gene_id"])}
    nE = colour_network(axE, D, "glycolysis", gly_shown, seed=5, title="glycolysis")
    HS.letter(fig, xE - 0.22, top2 + 0.20, "E")
    numbers["networks"] = {"ETC / OXPHOS": int(len(nD)), "glycolysis": int(len(nE))}

    # ------------------------------------------------------------------ F ETC placement matrix
    xF = 1.10
    cell = min(0.155, (W - xF - 0.30) / max(n_cols, 1)) if f_below else 0.155
    top3 = top2 - hD - 0.62
    axF, cbF, PFm, offF = placement_matrix(fig, D, "ETC / OXPHOS", xF, top3 - 6 * cell, cell,
                                           cbar=None if f_below else "right", cbar_gap=0.16)
    if f_below:                                     # horizontal key under the tilted gene names, left-aligned
        import matplotlib.cm as _cm
        _cax = fig.add_axes(sfs._rect(fig, xF, top3 - 6 * cell - 0.80, 2.0, 0.08))
        cbF = fig.colorbar(_cm.ScalarMappable(norm=Normalize(0, 0.55), cmap=L.blues(0.02, 0.95)), cax=_cax,
                           orientation="horizontal")
        cbF.set_ticks([0, 0.2, 0.4, 0.55])
        cbF.set_ticklabels(["0", "0.2", "0.4", "0.55"])
        cbF.outline.set_linewidth(sfs.LINE_PT)
        cbF.ax.tick_params(length=2, width=sfs.LINE_PT)
        cbF.ax.text(1.04, 0.5, "Similarity to the closest known member (cosine)", transform=cbF.ax.transAxes,
                    ha="left", va="center", fontsize=sfs.FONT_PT)
    HS.letter(fig, 0.22, top3 + 0.18, "F")

    # ------------------------------------------------------------------ G glycolysis placement
    top4 = top3 - 6 * cell - 0.85 - (0.60 if f_below else 0.0)
    axG, cbG, PGm, offG = placement_matrix(fig, D, "glycolysis", xF, top4 - 4 * cell, cell,
                                          colour_row=gly_shown)
    HS.letter(fig, 0.22, top4 + 0.18, "G")
    numbers["placement"] = {p: {"placed": int(g["part"].notna().sum()), "added": int(len(g)),
                                "at_operating_margin": int((g["margin"] >= OPERATING_MARGIN).sum()),
                                "by_part": g["part"].value_counts().to_dict()}
                            for p, g in D["place"].groupby("pathway")}
    numbers["not_placed"] = {"ETC / OXPHOS": int(len(offF)), "glycolysis": int(len(offG))}
    numbers["conflicts"] = {
        "placed": [gene_label(D, g) for g in D["place"].loc[
            (D["place"]["verdict"] == "likely wrong") & D["place"]["part"].notna(), "gene_id"]],
        "declined": [gene_label(D, g) for g in D["place"].loc[
            (D["place"]["verdict"] == "likely wrong") & D["place"]["part"].isna(), "gene_id"]]}

    # ------------------------------------------------------------------ H placement FDR vs margin
    xH = 2.95
    sH = 1.25
    top5 = top4
    axH = sfs.square_axes(fig, xH, top5 - sH, sH)
    fdr_panel(axH, D)
    pass                                            # the ETC / glycolysis key is drawn above the frame
    HS.letter(fig, xH - 0.68, top5 + 0.20, "H")
    numbers["placement_fdr"] = D["placement_fdr"].to_dict("records")

    # ------------------------------------------------------------------ I direction
    O = D["order"]
    groups = [(p, s) for p in PLACED for s in ("known", "added")]
    xI = xH + sH + 0.60
    axI = sfs.cond_axes(fig, xI, top5 - sH, len(groups), sH)
    counts = {}
    for i, (p, s) in enumerate(groups):
        g = O[(O["pathway"] == p) & (O["status"] == s)]
        bottom = 0.0
        for name, colour in DIRECTION:
            key = "cannot be ordered" if name == "not ordered" else name
            v = float((g["placed"] == key).sum())
            axI.bar(i, v, sfs.BAR_FRAC, bottom=bottom, color=colour, alpha=sfs.ALPHA, lw=0)
            bottom += v
        counts[f"{SHORT[p]} {s}"] = {n: int((g["placed"] == ("cannot be ordered" if n == "not ordered"
                                                             else n)).sum()) for n, _c in DIRECTION}
    axI.set_xlim(-0.5, len(groups) - 0.5)
    axI.set_ylim(0, 118)
    HS.tilt(axI, [s for _p, s in groups])
    HS.ticks(axI, 0, 100, 5)
    axI.set_ylabel("Genes (n)", labelpad=2)
    for i, p in enumerate(PLACED):
        V4.group_line(axI, 2 * i, 2 * i + 1, SHORT[p], 0.44, rotation=0)
    for (lab, colour), yy in zip(DIRECTION, (0.97, 0.84, 0.71)):
        axI.text(0.98, yy, lab, color=colour, fontsize=sfs.FONT_PT, ha="right", va="top",
                 transform=axI.transAxes)
    HS.letter(fig, xI - 0.60, top5 + 0.20, "I")
    numbers["direction"] = counts

    # ------------------------------------------------------------------ J what the additions do
    # Not drawn since 2026-12-06 (Einar, item 101): on the frozen data the known ETC members do not move apart
    # from all other genes under atovaquone, and the bradyzoite median of the added glycolytic members rests on
    # 3-7 genes and changes sign between seeds (analysis/attribution_2026_12_06). The medians stay in
    # numbers.json as "responses (not shown)".
    G = D["genes"]
    xJ = xI + len(groups) * sfs.SLOT_IN + 0.50
    wJ = 3 * sfs.SLOT_IN
    for i, (lab, panel, pathway, short) in enumerate(RESPONSES if SHOW_RESPONSES else ()):
        sub = G[(G["panel"] == panel) & (G["contrast_label"] == lab)]
        ax = sfs.cond_axes(fig, xJ + i * (wJ + 0.45), top5 - sH, 3, sH)
        v_all = sub["log2_fold_change"].to_numpy(float)
        v_all = v_all[np.isfinite(v_all)]
        lo, hi = np.quantile(v_all, 0.01), np.quantile(v_all, 0.99)
        pad = 0.14 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        ax.axhline(0, color="black", lw=sfs.LINE_PT, alpha=sfs.ALPHA, zorder=0)
        groups_v, colours = [], []
        for cls, colour, _nm in CLASSES:
            groups_v.append(sub.loc[sub["set"] == cls, "log2_fold_change"].to_numpy(float))
            colours.append(colour)
        HS.violins(ax, groups_v, colours)
        HS.tilt(ax, [nm for _c, _col, nm in CLASSES])
        ax.tick_params(axis="x", pad=3)
        HS.ticks(ax, lo - pad, hi + pad, 4, fmt="%.2f" if hi - lo < 1 else "%.1f")
        ax.set_ylabel("log2 fold change", labelpad=2)
        V4.group_line(ax, 0, 2, short, 0.44, rotation=0)
        if i == 0:
            HS.letter(fig, xJ - 0.62, top5 + 0.20, "J")
    numbers["responses (not shown)" if not SHOW_RESPONSES else "responses"] = {lab: {cls: {"n": int((g["set"] == cls).sum()),
                                        "median": float(g.loc[g["set"] == cls, "log2_fold_change"].median())}
                                  for cls, _c, _n in CLASSES}
                            for lab, g in G[G["contrast_label"].isin([r[0] for r in RESPONSES])
                                            ].groupby("contrast_label")}

    return finish(fig, D, out, tag, numbers, PFm, PGm, offF, offG, G)


def draw_alternative(fig, D, out, tag, numbers):
    """The other treatment of the same two pathways, for Einar to choose between: the ETC as a network
    whose nine most confidently placed additions are joined to the matrix BY COLOUR (the standing
    round-11 pattern), and glycolysis as a map with a named callout table."""
    W, H = fig.get_size_inches()
    top = H - 0.34
    hA = 3.40
    axA = sfs.free_axes(fig, 0.22, top - hA, 3.40, hA, kind="other")
    P = D["place"]
    best = P[(P["pathway"] == "ETC / OXPHOS") & P["part"].notna()].nlargest(9, "margin")
    shown = {g: NODE_COLS[i % len(NODE_COLS)] for i, g in enumerate(best["gene_id"])}
    nA = colour_network(axA, D, "ETC / OXPHOS", shown, seed=1, title="ETC")
    HS.text_legend(axA, [("known", KNOWN), ("added", ADDED)], loc="upper right")   # lower left sat on nodes once the network grew
    HS.letter(fig, 0.06, top + 0.20, "A")
    cell = 0.165
    axH, cb, PA, offA = placement_matrix(fig, D, "ETC / OXPHOS", 4.25, top - 6 * cell, cell,
                                         cbar="right", cbar_gap=0.18, colour_row=shown,
                                         only=list(best["gene_id"]))
    HS.letter(fig, 4.05, top + 0.20, "B")
    top2 = top - hA - 0.45
    hC = 2.60
    axC = sfs.free_axes(fig, 0.30, top2 - hC, 2.40, hC, kind="other")
    gene_map(axC, D, "glycolysis", D["nodes"][D["nodes"]["network"] == "glycolysis"],
             title="glycolysis")
    HS.text_legend(axC, [("known", KNOWN), ("added", ADDED), ("all genes", "#B4B4B4")],
                   loc="lower left")
    HS.letter(fig, 0.10, top2 + 0.20, "C")
    draw_callout(fig, 3.05, top2 - 0.06, callout_entries(D, "glycolysis", D["place"], D["parts"],
                                                         per_part=3),
                 colour_of={gene_label(D, r["gene_id"]): CLASS_COL.get(r["verdict"], "#333333")
                            for _i, r in D["place"].iterrows()})
    numbers["alternative"] = {"ETC network genes": int(len(nA)),
                              "shown": [gene_label(D, g) for g in shown]}
    probs = sfs.check_figure(fig)
    stem = os.path.join(out, f"fig_metabolism_{tag}")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=300)
    json.dump(probs, open(f"{stem}_check.json", "w"), indent=1, default=str)
    print("check_figure (alt):", probs if probs else "no problems")
    return numbers


def finish(fig, D, out, tag, numbers, PFm, PGm, offF, offG, G):
    probs = sfs.check_figure(fig)
    os.makedirs(out, exist_ok=True)
    stem = os.path.join(out, f"fig_metabolism_{tag}")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=300)
    pd.DataFrame(numbers["members"]).T.to_csv(f"{stem}_panelAB.csv")
    D["pr"].to_csv(f"{stem}_panelC.csv", index=False)
    D["pathway_fdr"].to_csv(f"{stem}_panelC_fdr.csv", index=False)
    D["nodes"].to_csv(f"{stem}_panelDE.csv", index=False)
    pd.concat([PFm, offF]).to_csv(f"{stem}_panelF.csv", index=False)
    pd.concat([PGm, offG]).to_csv(f"{stem}_panelG.csv", index=False)
    D["placement_fdr"].to_csv(f"{stem}_panelH.csv", index=False)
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
    args = ap.parse_args(argv)
    draw(args.data, args.fig6, args.out, "v2")
    draw(args.data, args.fig6, args.out, "v2_altDE", swap=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
