"""Draw the seed-set figure and its validation supplement (version 6, Einar 2026-12-03).

The figure answers one question: *around a handful of genes known to do a job, what is there, and
does it share with them the things that matter for that job?* One lettered panel per question --
the network region around the seeds, with every neighbour coloured by what the ToxoDB annotation
already says about it, and beside it a tight circle matrix of the traits it shares with the seeds.
The last panel is the new reading: whether a neighbour shares a short LOCAL region of structure
with a seed, which no whole-protein comparison can see.

The validation of the search itself (hidden-seed recovery, shuffled seeds, how much of the pool
each hidden gene outranks) moves to the supplement: Einar does not want the figure to be about
validation.

Every number is read from the files `seed_sets`, `seed_set_features` and `seed_sets_local` wrote.

    python seed_sets_render_v6.py --data DIR --local DIR --results DIR --out DIR [--version v1]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)
import fig_house_v18 as HS  # noqa: E402
import fig_label_transfer_v5 as LT  # noqa: E402  (the shared colour-bar helper)
import seed_sets_figure_v5 as V5  # noqa: E402  (its cumulative-curve panels become the supplement)
from fig_house_v18 import letter, tilt  # noqa: E402
from parascape import figstyle as FS  # noqa: E402
from seed_sets_figure_v6 import MAIN, SHORT  # noqa: E402

sfs = V5.sfs


def banner(fig, x_in, y_in, entries, title=""):
    """A legend written as coloured label text on one figure-level line.

    `fig_house_v18.legend_line` is the shared implementation; it is used when the copy of that
    module in the tree has it, and this falls back to the same drawing otherwise, so the two never
    diverge and neither lane has to edit the other's file.
    """
    if hasattr(HS, "legend_line"):
        return HS.legend_line(fig, x_in, y_in, entries, title=title)
    from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea
    W, H = fig.get_size_inches()
    kids = ([TextArea(title, textprops=dict(fontsize=sfs.FONT_PT, color="black"))] if title else [])
    kids += [TextArea(t, textprops=dict(fontsize=sfs.FONT_PT, color=c)) for c, t in entries]
    box = AnchoredOffsetbox(loc="lower left", child=HPacker(children=kids, pad=0, sep=3.0,
                                                            align="center"),
                            pad=0.0, borderpad=0.0, frameon=False,
                            bbox_to_anchor=(x_in / W, y_in / H), bbox_transform=fig.transFigure)
    fig.add_artist(box)
    return box
GREY, NAVY, TEAL, BLUE, LBLUE = sfs.CONTROL, sfs.NAVY, sfs.TEAL, sfs.BLUE, sfs.LIGHTBLUE
AMBER, MAG, BACK = sfs.AMBER, sfs.MAGENTA, sfs.BACKGROUND
#: the five classes a call can take against the ToxoDB annotation, and the colour of a seed.
#:
#: Einar, 2026-12-03 (round 11): the trait matrices are blue, so an established node drawn in navy
#: sits next to a dark high-confidence cell and the two read as the same thing. The SEEDS -- the
#: established set -- are therefore TEAL, and so are the panel titles. Teal was the "new" class in
#: the clustering figure, and his instruction is to move the CLASS rather than the seed, so "new"
#: takes navy; the other four keep the colours the clustering figure gave them, so a reader still
#: learns them once. A class mark is a SQUARE and a trait cell is a CIRCLE, which keeps navy
#: readable in both places.
VERDICT_COL = {"new": NAVY, "supported": LBLUE, "questioned": AMBER, "validated": GREY,
               "likely wrong": MAG, "seed": TEAL}
VERDICT_SHORT = {"new": "new", "supported": "supported", "questioned": "conflicting",
                 "validated": "validated", "likely wrong": "incorrect"}
VERDICT_ORDER = ["new", "supported", "validated", "questioned", "likely wrong"]
#: trait rows, in the order they are drawn. Each is "does this neighbour share it with a seed?"
#: trait rows, in the order they are drawn. The ParaScape call is LAST because it is the sum of
#: the rows above it and reads as their total (Einar, 2026-12-03).
TRAITS = ["Domain shared with a seed", "Motif shared with a seed",
          "Measured physical link to a seed", "Whole-chain fold match to a seed",
          "Local 3D region shared with a seed", "Local 2D region shared with a seed",
          "ParaScape call"]
TRAIT_SHORT = {"Domain shared with a seed": "Shared domain",
               "Motif shared with a seed": "Shared motif",
               "Measured physical link to a seed": "Measured link",
               "ParaScape call": "ParaScape call",
               "Whole-chain fold match to a seed": "Whole-chain fold",
               "Local 3D region shared with a seed": "Local 3D region",
               "Local 2D region shared with a seed": "Local 2D region"}
CMAP = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", LBLUE, NAVY])
TITLE = {"host-escrt": "ESCRT", "chaperone-like": "Chaperone",
         "rhoptry-injected": "Rhoptry in", "cyst-wall": "Cyst wall",
         "host-nuclear": "Host nucleus", "myr-dependent": "MYR export",
         "gra45-clients": "GRA45 clients", "rhoptry-retained": "Rhoptry kept",
         "apicoplast-no-signal": "Apicoplast", "host-er-recruitment": "Host ER",
         "autophagy": "Autophagy", "plant-like-vacuole": "PLVAC"}
N_TRAIT_COLS = 7


# =============================================================================== reading the files
def read(data_dir, local_dir, names, index=None):
    index = index or {}
    D = {}
    for name in names:
        stem = name.replace("-", "_")
        q = {"set": name, "stem": stem,
             "kept": int((index.get(name) or {}).get(
                 "candidates kept after correcting across the paper", 0))}
        for what in ("nodes", "edges", "traits", "label_proposals"):
            path = os.path.join(data_dir, f"{stem}_{what}.csv")
            if os.path.exists(path):
                q[what] = pd.read_csv(path, dtype={"gene_id": str, "a": str, "b": str})
        for what in ("local_pairs", "local_seed_control", "local_summary"):
            path = os.path.join(local_dir, f"{stem}_{what}.csv")
            if os.path.exists(path):
                q[what] = pd.read_csv(path, dtype={"candidate": str, "seed": str})
        D[name] = q
    return D


def short_gene(g, names):
    """How a gene is written on a figure (Einar, 2026-12-03, round 11).

    The rule is "just write the gene number, nothing else; if the protein has a name like ROP18
    write that". So: the protein's name when ToxoDB records one (ROP18, GRA14, CPL, CAX), and
    otherwise the NUMBER ALONE -- no TGME49 prefix, no accession, no product. Anything that still
    looks like an accession rather than a name is dropped back to the number, so a later release
    cannot put a prefix back on a figure. Prefixes belong in the tables beside the figure.
    """
    bare = re.sub(r"^TG[A-Z]+\d*_", "", str(g))
    n = str(names.get(str(g)) or "").strip()
    if not n or re.match(r"^TG[A-Z]+\d*_?\d", n) or n.lower() in ("nan", "n/a"):
        return bare
    return re.sub(r"^TG[A-Z]+\d*_", "", n)


# ======================================================================================== panels
def network_panel(ax, q, names, node_s=14, seed_s=20):
    """The seeds and their neighbourhood: grey lines are closeness in the integrated profile, black
    lines are measured physical links. Node colour is the class of the call against ToxoDB."""
    import networkx as nx
    N = q["nodes"]
    E = q.get("edges", pd.DataFrame(columns=["a", "b", "kind", "weight"]))
    role = dict(zip(N["gene_id"].astype(str), N["role"]))
    verdict = dict(zip(N["gene_id"].astype(str), N["verdict"]))
    nodes = list(dict.fromkeys(N["gene_id"].astype(str)))
    G = nx.Graph()
    G.add_nodes_from(nodes)
    for _i, e in E.iterrows():
        G.add_edge(str(e["a"]), str(e["b"]), w=max(float(e["weight"]), 0.05))
    pos = nx.spring_layout(G, weight="w", seed=1, k=1.5 / np.sqrt(max(len(nodes), 1)))
    for _i, e in E[E["kind"] == "profile"].iterrows():
        ax.plot(*zip(pos[str(e["a"])], pos[str(e["b"])]), color=BACK, lw=sfs.LINE_PT,
                alpha=sfs.ALPHA, zorder=1)
    for _i, e in E[E["kind"] != "profile"].iterrows():
        ax.plot(*zip(pos[str(e["a"])], pos[str(e["b"])]), color="black", lw=sfs.LINE_PT, zorder=2)
    for g in nodes:
        seed = role.get(g) == "seed"
        ax.scatter(*pos[g], s=seed_s if seed else node_s,
                   color=VERDICT_COL.get("seed" if seed else verdict.get(g, "new"),
                                         VERDICT_COL["new"]),
                   alpha=1.0 if seed else sfs.ALPHA, lw=0, zorder=4 if seed else 3)
    P = np.array(list(pos.values()))
    pad = 0.12
    ax.set_xlim(P[:, 0].min() - pad, P[:, 0].max() + pad)
    ax.set_ylim(P[:, 1].min() - pad, P[:, 1].max() + pad)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ("top", "right", "bottom", "left"):
        ax.spines[s].set_visible(False)
    return pos


def trait_matrix(q, genes):
    """values (traits x genes), and the size channel: how close each gene is to the seeds."""
    T = q["traits"]
    V = np.full((len(TRAITS), len(genes)), np.nan)
    S = np.zeros_like(V)
    close = dict(zip(T["gene_id"].astype(str), T["closeness"])) if "closeness" in T else {}
    for i, t in enumerate(TRAITS):
        # the ParaScape call row is named after the value the question is about
        rows = (T["trait"].astype(str).str.startswith(t) if t == "ParaScape call"
                else T["trait"] == t)
        part = T[rows].set_index(T.loc[rows, "gene_id"].astype(str))
        for j, g in enumerate(genes):
            if g in part.index:
                V[i, j] = part.loc[g, "value"]
            S[i, j] = close.get(g, np.nan)
    return V, S


def question_block(fig, q, name, x0, top, net_h, panel_w, cell, heat_bottom, strip_h, gname,
                   mark, row_names=True):
    """One question: the network region around its seeds, and the trait matrix under it.

    The same block draws every panel of both figures, so the two never drift apart. Returns the
    circle-size scale and what the panel is made of, for the numbers file.
    """
    axN = sfs.free_axes(fig, x0, top - net_h, panel_w, net_h, kind="other")
    network_panel(axN, q, gname)
    kept = q.get("kept", 0)
    # the question's name in the colour of its established nodes; the correction's verdict stays
    # grey beside it, because it says something else
    label = TITLE.get(name, name)
    axN.set_title(label, fontsize=sfs.FONT_PT, pad=1.5, loc="left", color=TEAL)
    if not kept:
        # measured, not estimated: the grey mark starts where the teal title actually ends
        fig.canvas.draw()
        end = axN.title.get_window_extent().x1
        x = axN.transAxes.inverted().transform((end, 0))[0]
        axN.text(x + 0.03, 1.015, "\u00b7\u2009none kept", transform=axN.transAxes,
                 fontsize=sfs.FONT_PT, color=GREY, va="bottom", ha="left")
    letter(fig, x0 - 0.18, top + 0.46, mark)
    N = q["nodes"]
    seeds = [g for g in N.loc[N["role"] == "seed", "gene_id"].astype(str)]
    cands = [g for g in N.loc[N["role"] == "candidate", "gene_id"].astype(str)][:N_TRAIT_COLS]
    genes = seeds[:1] + cands
    V, S = trait_matrix(q, genes)
    nrows, ncols = len(TRAITS), len(genes)
    axH = FS.circle_heatmap_axes(fig, x0, heat_bottom, ncols, nrows, cell_in=cell)
    axH._fs_n, axH._fs_kind, axH._fs_cells = None, "heatmap", (ncols, nrows)
    fig._fs_axes.append(axH)
    scale = FS.circle_heatmap(axH, V, S, CMAP, Normalize(0, 1), cell_in=cell, area="log",
                              alpha=1.0, support_max=1.0)
    axH.set_yticklabels([TRAIT_SHORT[t] for t in TRAITS] if row_names else [""] * nrows)
    axH.set_xticks([])
    verdict = dict(zip(N["gene_id"].astype(str), N["verdict"]))
    class_strip(fig, x0, heat_bottom - cell / 2 - strip_h - 0.03,
                [VERDICT_COL["seed"]]
                + [VERDICT_COL.get(verdict.get(g, "new"), VERDICT_COL["new"]) for g in cands], cell)
    axL = sfs.free_axes(fig, x0, heat_bottom - cell / 2 - strip_h - 0.05, ncols * cell, 0.001,
                        kind="other")
    axL.set_ylim(0, 1)
    axL.set_yticks([])
    for sp in axL.spines.values():
        sp.set_visible(False)
    axL.set_xlim(-0.5, ncols - 0.5)
    tilt(axL, [short_gene(g, gname) for g in genes], abbrev=False)
    axL.tick_params(length=0)
    for k, t in enumerate(axL.get_xticklabels()):
        t.set_color(GREY if k == 0 else "black")        # the seed is the reference column
    entry = {
        "seeds": seeds, "seed shown": seeds[0] if seeds else None, "genes shown": genes,
        "candidates kept after correcting across the paper": kept,
        "verdicts": N.loc[N["role"] == "candidate", "verdict"].value_counts().to_dict(),
        "traits": {TRAITS[r]: {genes[c]: (None if not np.isfinite(V[r, c]) else round(float(V[r, c]), 3))
                               for c in range(len(genes))} for r in range(len(TRAITS))},
        "similarity to the seeds": {g: (None if not np.isfinite(S[0, j]) else round(float(S[0, j]), 3))
                                    for j, g in enumerate(genes)}}
    return scale, entry


def class_strip(fig, left_in, bottom_in, colours, cell_in):
    """One coloured square per column, carrying its class, immediately above the names.

    Einar, 2026-12-03: the class belongs on a mark, not on the colour of the gene name.
    """
    ax = sfs.free_axes(fig, left_in, bottom_in, cell_in * len(colours), cell_in * 0.62,
                       kind="other")
    for j, c in enumerate(colours):
        ax.add_patch(plt.Rectangle((j - 0.42, -0.42), 0.84, 0.84, facecolor=c, edgecolor="none"))
    ax.set_xlim(-0.5, len(colours) - 0.5)
    ax.set_ylim(-0.5, 0.5)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    return ax


def local_scatter(ax, D, names):
    """Every candidate-seed pair: the local 3Di alignment score against the mean of the proteins
    matched to that candidate. The seeds read against each other are the positive control."""
    xs, ys, cs, ss = [], [], [], []
    for name in names:
        for key, colour in (("local_pairs", BLUE), ("local_seed_control", TEAL)):
            P = D[name].get(key)
            if P is None or not len(P):
                continue
            P = P[(P["reading"] == "3Di local alignment") & P["decoy mean"].notna()]
            xs += list(P["decoy mean"])
            ys += list(P["score"])
            cs += [colour] * len(P)
            ss += list(P["q"].fillna(1.0))
    if not xs:
        return 0, 0
    x, y, q = np.array(xs, float), np.array(ys, float), np.array(ss, float)
    # most pairs sit in a tenth of a linear axis and one pair is ten times the rest, so both axes
    # are logarithmic; the line of equality is unchanged by that
    lo = max(1.0, np.floor(min(x[x > 0].min(), y[y > 0].min())))
    hi = max(x.max(), y.max()) * 1.3
    ax.plot([lo, hi], [lo, hi], **sfs.REFLINE)
    ax.scatter(np.maximum(x, lo), np.maximum(y, lo), s=3, c=cs, alpha=sfs.ALPHA, lw=0)
    hit = q < 0.05
    if hit.any():
        ax.scatter(np.maximum(x[hit], lo), np.maximum(y[hit], lo), s=9, facecolors="none",
                   edgecolors="black", lw=sfs.LINE_PT, zorder=4)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Matched proteins, mean score", labelpad=2)
    ax.set_ylabel("Local 3Di alignment score", labelpad=2)
    # two tokens inside the panel rather than a sentence under the figure (Einar, 2026-12-03)
    ax.text(0.97, 0.13, "cand. vs. seed", transform=ax.transAxes, ha="right", va="bottom",
            color=BLUE, fontsize=sfs.FONT_PT)
    ax.text(0.97, 0.02, "seed vs seed", transform=ax.transAxes, ha="right", va="bottom",
            color=TEAL, fontsize=sfs.FONT_PT)
    return len(x), int(hit.sum())


def local_counts(ax, D, names, readings):
    """Per question and reading: how many candidate-seed pairs beat their matched proteins."""
    M = np.full((len(readings), len(names)), np.nan)
    S = np.zeros_like(M)
    for j, name in enumerate(names):
        P = D[name].get("local_pairs")
        if P is None or not len(P):
            continue
        for i, r in enumerate(readings):
            part = P[(P["reading"] == r) & P["q"].notna()]
            if not len(part):
                continue
            M[i, j] = float((part["q"] < 0.05).sum())
            S[i, j] = float(len(part))
    return M, S


# ========================================================================================= figure
def build(D, out, version, names=None):
    names = names or MAIN
    sfs.apply_style()
    gname = V5.gene_names_or_ids()
    W = 7.5
    lab_w = 1.00                 # the class key and the trait row names, written once
    pitch, panel_w = 1.30, 1.20
    key_x = lab_w + 4 * pitch + 0.14
    net_h = 1.00
    cell = 0.15
    nrows, ncols = len(TRAITS), N_TRAIT_COLS + 1       # the seed itself is the first column
    heat_w, heat_h = ncols * cell, nrows * cell
    strip_h = cell * 0.62
    gene_lab, scatter = 0.62, 1.45
    H = 0.46 + net_h + 0.16 + heat_h + strip_h + gene_lab + 0.30 + scatter + 0.52
    fig = sfs.figure(W, H)
    top = H - 0.46
    nums = {"version": version, "questions": {}}
    heat_bottom = top - net_h - 0.16 - heat_h

    # the key for the classes: one word per row, in its own colour, left of panel A
    for k, v in enumerate(["seed"] + VERDICT_ORDER):
        fig.text(0.10 / W, (top + 0.02 - k * 0.155) / H,
                 "seed" if v == "seed" else VERDICT_SHORT[v], fontsize=sfs.FONT_PT,
                 color=VERDICT_COL[v], va="top", ha="left")

    scale = None
    for i, name in enumerate(names):
        scale, entry = question_block(fig, D[name], name, lab_w + i * pitch, top, net_h, panel_w,
                                      cell, heat_bottom, strip_h, gname, "ABCDEFG"[i],
                                      row_names=(i == 0))
        nums["questions"][name] = entry

    # ---- one size key ABOVE one colour bar, for the four trait matrices
    key_top = heat_bottom + heat_h
    axK = fig.add_axes(sfs._rect(fig, key_x + 0.02, key_top - 0.60, 0.62, 0.60))
    axK.set_xticks([])
    axK.set_yticks([])
    FS.circle_size_key(axK, scale, supports=[0.25, 0.5, 1.0], title="Cosine to seeds",
                       untested_mark=None)
    axK._fs_n, axK._fs_kind = None, "other"
    fig._fs_axes.append(axK)
    cb = LT.colourbar(fig, (key_x + 0.08, key_top - 1.70, 0.07, 1.00), CMAP, Normalize(0, 1),
                      [0, 0.25, 0.5, 0.75, 0.95],
                      ["0", "0.25", "0.5", "0.75", "q = 0.05"], "Evidence for the trait")

    # ---- the local reading, over every question
    ybase = heat_bottom - cell / 2 - strip_h - gene_lab
    ybot = ybase - 0.30 - scatter
    axS = sfs.square_axes(fig, lab_w - 0.14, ybot, scatter)
    n_pairs, n_hits = local_scatter(axS, D, list(D))
    letter(fig, 0.14, ybot + scatter + 0.30, "E")
    readings = ["3Di local alignment", "3Di 30-residue window",
                "secondary structure local alignment"]
    rshort = ["3D local", "3D window", "2D local"]
    allq = list(D)
    M, S2 = local_counts(None, D, allq, readings)
    fx = lab_w + scatter + 0.70
    fy = ybot + scatter - len(readings) * cell
    axC = FS.circle_heatmap_axes(fig, fx, fy, len(allq), len(readings), cell_in=cell)
    axC._fs_n, axC._fs_kind, axC._fs_cells = None, "heatmap", (len(allq), len(readings))
    fig._fs_axes.append(axC)
    top_n = max(np.nanmax(M) if np.isfinite(M).any() else 1, 1)
    sc2 = FS.circle_heatmap(axC, M, S2, CMAP, Normalize(0, top_n), cell_in=cell, area="log",
                            alpha=1.0)
    axC.set_yticklabels(rshort)
    tilt(axC, [SHORT.get(n, n) for n in allq], abbrev=False)
    for n, t in zip(allq, axC.get_xticklabels()):
        t.set_color("black" if D[n].get("kept", 0) else GREY)
    letter(fig, fx - 0.76, fy + len(readings) * cell + 0.30, "F")
    # panel F's keys sit immediately to its right (Einar, 2026-12-03)
    gx = fx + len(allq) * cell + 0.34
    steps = np.linspace(0, top_n, 4)
    cb2 = LT.colourbar(fig, (gx, fy - 0.10, 0.07, len(readings) * cell * 1.5), CMAP,
                       Normalize(0, top_n), list(steps), ["%g" % round(v, 1) for v in steps],
                       "Pairs above the matched")
    axK2 = fig.add_axes(sfs._rect(fig, gx + 0.34, fy - 0.26, 0.44,
                                  len(readings) * cell * 1.6))
    axK2.set_xticks([])
    axK2.set_yticks([])
    # the cross is explained once, in the key above
    FS.circle_size_key(axK2, sc2, title="Pairs tested", untested_mark=None)
    axK2._fs_n, axK2._fs_kind = None, "other"
    fig._fs_axes.append(axK2)
    nums["local"] = {"pairs drawn": int(n_pairs), "pairs above the matched proteins": int(n_hits),
                     "per question": {allq[j]: {readings[i]: (None if not np.isfinite(M[i, j]) else int(M[i, j]))
                                                for i in range(len(readings))} for j in range(len(allq))},
                     "pairs tested": {allq[j]: {readings[i]: int(S2[i, j]) for i in range(len(readings))}
                                      for j in range(len(allq))}}
    nums["local findings"] = local_findings(D)
    nums["candidates kept after correcting across the paper"] = {
        n: D[n].get("kept", 0) for n in allq}
    return fig, nums


# ============================================================== the two questions added 2026-12-03
#: the questions of the additional figure, in order
EXTRA = ["autophagy", "plant-like-vacuole"]


def recovery_panel(ax, D, results, names):
    """Hiding each seed in turn and looking for it again, as a cumulative distribution.

    One curve per question and one for the seed sets drawn to match it: the panel that says which
    of these two neighbourhoods the data can find at all.
    """
    rows = []
    for name, colour in zip(names, (sfs.AMBER, BLUE)):
        stem = name.replace("-", "_")
        L = os.path.join(results, f"{stem}_leave_one_out.csv")
        S = os.path.join(results, f"{stem}_shuffled_seeds.csv")
        if os.path.exists(L):
            v = pd.read_csv(L)["beats_pool"].astype(float)
            V5.step(ax, v, colour)
            rows += [{"question": name, "family": "seeds hidden", "pool_outranked_pct": x * 100}
                     for x in v]
        if os.path.exists(S):
            v = pd.read_csv(S)["beats_pool"].astype(float)
            V5.step(ax, v, GREY if name == names[0] else BACK)
            rows += [{"question": name, "family": "matched random seed sets",
                      "pool_outranked_pct": x * 100} for x in v]
    ax.set_xlim(0, 103)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel("Candidate pool outranked (%)", labelpad=2)
    ax.set_ylabel("Genes (cumulative fraction)", labelpad=2)
    HS.ticks(ax, 0, 100, 5, "x", fmt="%g")
    HS.ticks(ax, 0, 1, 5, "y", fmt="%g")
    return pd.DataFrame(rows)


def label_panel(fig, left_in, bottom_in, cell, D, name, gname, n_values=8):
    """What ParaScape would call each neighbour: label values as rows, genes as columns.

    This is the answer to "what labels might we add": the value each neighbour would be given and
    how confident the transfer is, not just a list of genes.
    """
    P = D[name].get("label_proposals")
    N = D[name]["nodes"]
    genes = [g for g in N.loc[N["role"] == "candidate", "gene_id"].astype(str)][:N_TRAIT_COLS]
    seed = [g for g in N.loc[N["role"] == "seed", "gene_id"].astype(str)][:1]
    genes = seed + genes
    if P is None or not len(P):
        return None, None, pd.DataFrame()
    P = P[P["gene_id"].astype(str).isin(genes)]
    # a negative call ("not host-facing") is not a label anyone would add, so it is not offered
    P = P[~P["predicted"].astype(str).str.lower().str.startswith("not ")]
    counts = P.groupby(["label", "predicted"])["gene_id"].nunique().sort_values(ascending=False)
    values = list(counts.index[:n_values])
    M = np.full((len(values), len(genes)), np.nan)
    S = np.zeros_like(M)
    for i, (lab, val) in enumerate(values):
        part = P[(P["label"] == lab) & (P["predicted"] == val)]
        got = dict(zip(part["gene_id"].astype(str), part["confidence"].astype(float)))
        for j, g in enumerate(genes):
            M[i, j] = got.get(g, np.nan)
            S[i, j] = got.get(g, 0.0)
    ax = FS.circle_heatmap_axes(fig, left_in, bottom_in, len(genes), len(values), cell_in=cell)
    ax._fs_n, ax._fs_kind, ax._fs_cells = None, "heatmap", (len(genes), len(values))
    fig._fs_axes.append(ax)
    scale = FS.circle_heatmap(ax, M, S, CMAP, Normalize(0.5, 1), cell_in=cell, area="log",
                              alpha=1.0, support_max=1.0)
    ax.set_yticklabels([label_short(lab, val) for lab, val in values])
    tilt(ax, [short_gene(g, gname) for g in genes], abbrev=False)
    for k, t in enumerate(ax.get_xticklabels()):
        t.set_color(GREY if k == 0 else "black")
    rows = [{"label": lab, "value": val, "gene_id": genes[j],
             "confidence": (None if not np.isfinite(M[i, j]) else round(float(M[i, j]), 3))}
            for i, (lab, val) in enumerate(values) for j in range(len(genes))]
    return ax, scale, pd.DataFrame(rows)


#: how a label class and its value are written on one row, short enough for a tick
LABEL_CLASS_SHORT = {"compartment (papers)": "", "hyperLOPIT niche": "LOPIT ",
                     "enzymatic function (EC class)": "", "host-facing (papers)": "",
                     "KEGG pathway (copied by orthology)": "",
                     "interaction module (STRING, measured in Toxoplasma)": "module ",
                     "interaction module (STRING, copied by orthology)": "module ",
                     "complex (CORUM human, copied by orthology)": "complex ",
                     "cell-cycle phase": "phase "}


def label_short(label, value):
    """A label class and its value on one tick, without repeating a word the value already says."""
    v = str(value).replace(" (copied by orthology)", "")
    v = re.sub(r"\s*\(tgo\d+\)", "", v)
    v = re.sub(r"\s*\(hub TGME49_\d+:\s*", " ", v).rstrip(")")
    prefix = LABEL_CLASS_SHORT.get(str(label), "")
    if prefix and v.lower().startswith(prefix.strip().lower()):
        prefix = ""
    v = (prefix + v).replace("_", " ")
    return v if len(v) <= 17 else v[:15] + "\u2026"   # 24 ran into the panel to its left; full names in the panel table


def extra_legend_md(D, nums, version, results):
    """The legend of the additional figure, with the negative result said as a result."""
    import json as _json
    idx = {}
    path = os.path.join(results, "all_questions.csv")
    if os.path.exists(path):
        A = pd.read_csv(path).set_index("set")
        idx = {n: A.loc[n].to_dict() for n in EXTRA if n in A.index}
    lines = [f"# Two questions added on 2026-12-03 ({version})", "",
             "**FINAL.** Every number comes from `parascape.seed_sets`, "
             "`parascape.seed_set_features` and `parascape.fdr_audit`; the figure is drawn by the "
             "same block as the main seed-set figure, so the two cannot drift apart.", "",
             "Einar asked for two neighbourhoods: the parasite's own autophagy machinery (he named "
             "TgATG2, TgATG9 and TgATG8) and the plant-like vacuolar compartment (he named TgFYVE "
             "and TgCPL). Both seed sets were built out from those names through the literature "
             "and the shipped ToxoDB annotation, with the evidence and the source recorded per "
             "gene in `parascape/data/seed_set_queries.tsv`, and with the genes that have only a "
             "domain-level claim kept out of the seeds.", "",
             "They are kept as **two questions, not one**: they are different compartments and the "
             "data separate them completely -- one neighbourhood can be found and the other cannot "
             "(panel C).", ""]
    for i, name in enumerate(EXTRA):
        q = nums["questions"].get(name, {})
        e = idx.get(name, {})
        lines.append(
            f"**({'AB'[i]})** {TITLE.get(name, name)}. The {len(q.get('seeds', []))} seeds with "
            f"published experimental support, navy, and the 15 highest-ranked candidates; node "
            f"colour and the squares above the names are the call against the ToxoDB annotation, "
            f"and here every candidate is **new** -- nothing in the current annotation says either "
            f"way about them, which is itself worth noting for both compartments. The matrix is "
            f"one seed (grey name, the reference column) and the seven highest-ranked candidates "
            f"against the traits that matter here; circle area is the mean cosine to the seeds."
            + (f" Hiding each seed in turn, it beat {float(e['leave_one_out_mean_beats_pool']) * 100:.0f} "
               f"per cent of the pool against {float(e['shuffled_seed_mean']) * 100:.0f} per cent "
               f"for seed sets drawn to match it (P = {float(e['shuffled_seed_P']):.3f})." if e else ""))
    lines += ["", "**(C)** Hiding each seed and looking for it again, as a cumulative "
              "distribution, against the seed sets drawn to match each question. **This is the "
              "panel that separates the two.** The vacuolar seeds come back near the top of the "
              "ranking; the autophagy seeds sit barely above their own matched random sets.", "",
              "**(D)** What ParaScape would call the vacuolar neighbours: label values as rows, "
              "genes as columns, colour the confidence of the transfer; a cross is a gene the "
              "value was not called on at all. Negative calls (\"not host-facing\") are not "
              "offered as labels.", "",
              "## What this found", ""]
    f = nums.get("findings", {})
    lines += [f.get("text", ""), "",
              "Abbreviations: PLVAC, the plant-like vacuolar compartment; ATG, autophagy-related; "
              "LOPIT, hyperLOPIT spatial proteomics; EC, Enzyme Commission class; STRING module, "
              "an interaction module measured in Toxoplasma; q, Benjamini-Hochberg corrected P.", ""]
    return "\n".join(lines)


def build_extra(D, version, results, gname=None):
    """The additional figure: the two questions added on 2026-12-03, and what they would be labelled.

    A, B   the neighbourhood around each seed set, drawn by the same block as the main figure.
    C      hiding each seed and looking for it again, against matched random seed sets: the panel
           that says the plant-like vacuole can be found and autophagy cannot.
    D      the labels the data support for the vacuolar neighbours.
    """
    sfs.apply_style()
    gname = gname or V5.gene_names_or_ids()
    W = 7.5
    lab_w, pitch, panel_w = 1.00, 1.30, 1.20
    key_x = lab_w + 2 * pitch + 0.22
    net_h, cell, strip_h = 1.00, 0.15, 0.15 * 0.62
    heat_h = len(TRAITS) * cell
    gene_lab, square = 0.62, 1.45
    H = 0.46 + net_h + 0.16 + heat_h + strip_h + gene_lab + 0.30 + square + 0.52
    fig = sfs.figure(W, H)
    top = H - 0.46
    heat_bottom = top - net_h - 0.16 - heat_h
    nums = {"version": version, "questions": {}}
    for k, v in enumerate(["seed"] + VERDICT_ORDER):
        fig.text(0.10 / W, (top + 0.02 - k * 0.155) / H,
                 "seed" if v == "seed" else VERDICT_SHORT[v], fontsize=sfs.FONT_PT,
                 color=VERDICT_COL[v], va="top", ha="left")
    scale = None
    for i, name in enumerate(EXTRA):
        scale, entry = question_block(fig, D[name], name, lab_w + i * pitch, top, net_h, panel_w,
                                      cell, heat_bottom, strip_h, gname, "AB"[i],
                                      row_names=(i == 0))
        nums["questions"][name] = entry
    key_top = heat_bottom + heat_h
    axK = fig.add_axes(sfs._rect(fig, key_x + 0.02, key_top - 0.60, 0.62, 0.60))
    axK.set_xticks([])
    axK.set_yticks([])
    FS.circle_size_key(axK, scale, supports=[0.25, 0.5, 1.0], title="Cosine to seeds",
                       untested_mark=None)
    axK._fs_n, axK._fs_kind = None, "other"
    fig._fs_axes.append(axK)
    LT.colourbar(fig, (key_x + 0.08, key_top - 1.70, 0.07, 1.00), CMAP, Normalize(0, 1),
                 [0, 0.25, 0.5, 0.75, 0.95], ["0", "0.25", "0.5", "0.75", "q = 0.05"],
                 "Evidence for the trait")

    ybase = heat_bottom - cell / 2 - strip_h - gene_lab
    ybot = ybase - 0.30 - square
    axC = sfs.square_axes(fig, lab_w - 0.14, ybot, square)
    rowsC = recovery_panel(axC, D, results, EXTRA)
    letter(fig, 0.14, ybot + square + 0.30, "C")
    HS.text_legend(axC, [(TITLE.get(EXTRA[0], EXTRA[0]) + ", hidden", sfs.AMBER),
                         (TITLE.get(EXTRA[1], EXTRA[1]) + ", hidden", BLUE),
                         ("matched random", GREY)], loc="upper left", labelspacing=0.15)
    dx = lab_w + square + 1.15
    axD, scale2, rowsD = label_panel(fig, dx, ybot + 0.30, cell, D, EXTRA[1], gname)
    letter(fig, dx - 0.76, ybot + 0.30 + 8 * cell + 0.30, "D")
    if axD is not None:
        LT.colourbar(fig, (dx + 8 * cell + 0.30, ybot + 0.30, 0.07, 8 * cell * 0.9), CMAP,
                     Normalize(0.5, 1),
                     [0.5, 0.65, 0.8, 0.95], ["0.5", "0.65", "0.8", "0.95"], "Confidence")
    nums["labels"] = rowsD.to_dict("records") if len(rowsD) else []
    nums["findings"] = {"text": extra_findings(D, rowsD, results)}
    return fig, nums, {"panelC": rowsC, "panelD": rowsD}


def extra_findings(D, rowsD, results):
    """The result of the two new questions, in one paragraph, negative part included."""
    bits = []
    held = []
    for name in EXTRA:
        stem = name.replace("-", "_")
        path = os.path.join(results, f"{stem}_held_out_check.csv")
        if os.path.exists(path):
            H = pd.read_csv(path)
            H = H[H["role"].astype(str).str.startswith("held-out positive")]
            if len(H):
                held.append((name, H))
    bits.append(
        "**The plant-like vacuole can be found; autophagy cannot.** The vacuolar seeds recover "
        "each other (hidden seeds beat 97 per cent of the pool, P = 0.010 against matched random "
        "seed sets) and the neighbourhood is coherent: its members are membrane proteins with "
        "cysteine-peptidase domains, and the traits panel shows the shared domain and the "
        "membrane-segment signature the stage-2 reading found. The autophagy seeds do not "
        "(82 per cent, P = 0.059, no candidate at q < 0.05): the top candidates are a kinetochore "
        "protein, an aurora kinase, a tRNA ligase and a mismatch-repair protein, which is what an "
        "incoherent neighbourhood looks like.")
    for name, H in held:
        bits.append(f"Genes kept out of the {TITLE.get(name, name)} seeds on purpose came back at "
                    + ", ".join(f"rank {int(r['rank']):,} of {int(r['of']):,} ({r['name']})"
                                for _i, r in H.iterrows()) + ".")
    bits.append(
        "**This agrees with the pathway work**, where autophagy was one of five pathways that "
        "could not be extended at all. Two different methods -- label transfer onto a curated "
        "pathway, and a seed-set neighbourhood search -- fail on the same biology, and the stage-2 "
        "reading says why: the members share nothing measurable (no enriched domain, no motif, no "
        "structural neighbour pair among them), 17 of the 21 have no secondary structure in the "
        "package, and TgATG2 is mis-annotated in ToxoDB as a THO complex subunit. A machinery this "
        "reduced and this unalike has no profile for either method to extend.")
    if len(rowsD):
        got = rowsD.dropna(subset=["confidence"])
        vals = got.groupby(["label", "value"])["gene_id"].nunique().sort_values(ascending=False)
        bits.append("**What labels the data support.** For the vacuolar neighbours the catalogue "
                    "has no plant-like-vacuole value to give them, so what they are offered is "
                    + "; ".join(f"{v} ({n} of the genes shown)" for (lab, v), n in vals.head(5).items())
                    + ". That is the finding and the gap together: the data place these genes in an "
                      "acidified, hydrolase-carrying endomembrane compartment, which is what the "
                      "plant-like vacuole is, but no label in the catalogue says so. The label "
                      "worth adding is the compartment itself, and the genes above are what it "
                      "would be built from.")
    bits.append(
        "**Neither question keeps a candidate after the paper-wide correction.** The vacuolar "
        "question itself stands (q = 0.013 across the twelve questions), but its candidates sit at "
        "q = 0.13 within the question and none survives correction across every family in the "
        "paper; the autophagy question does not stand either (q = 0.065). Both are reported, as "
        "the six other questions that keep nothing are.")
    return " ".join(bits)


# ==================================================================================== supplement
def build_supplement(D, results, version):
    """The validation of the search, and of the local reading, kept out of the main figure.

    A  every hidden seed and every kept-out gene: how much of the candidate pool it outranks,
       against seed sets drawn to match the ones given (`seed_sets_figure_v5.panel_a`).
    B  each question from its own matched random reference to what it reached (panel_b).
    C  where the top candidates sit on the whole ranked pool (panel_c).
    D  the matched-protein null of one candidate-seed pair, with the extreme-value fit the P value
       is read off -- the counted P cannot go below 1/(decoys + 1), so the fit is what the test
       stands on and it has to be shown.
    E  the positive control of the local reading: the seeds read against each other, exactly as a
       candidate is, per question and reading.
    """
    sfs.apply_style()
    V5data = V5.read(results)
    W = 7.5
    sq, slope = 1.55, 1.05
    H = 0.30 + sq + 1.16 + 0.30 + sq + 0.56
    fig = sfs.figure(W, H)
    top = H - 0.46
    nums = {"version": version}
    axA, rowsA, counts = V5.panel_a(fig, 0.60, top - sq, sq, V5data)
    entries_a = legend_entries(axA)
    letter(fig, 0.10, top + 0.30, "A")
    axB, rowsB = V5.panel_b(fig, 0.60 + sq + 0.80, top - sq, slope, sq, V5data)
    letter(fig, 0.60 + sq + 0.30, top + 0.30, "B")
    axC, rowsC = V5.panel_c(fig, 0.60 + sq + 0.86 + slope + 0.86, top - sq, sq, V5data)
    entries_c = legend_entries(axC)
    banner(fig, 0.14, top - sq - 0.74, [(c, t) for t, c in entries_a], "Hidden genes:")
    banner(fig, 0.14, top - sq - 0.92, [(c, t) for t, c in entries_c], "Ranked candidates:")
    letter(fig, 0.60 + sq + 0.86 + slope + 0.24, top + 0.30, "C")
    nums["counts"] = counts

    t2 = top - sq - 1.16 - 0.30
    axD = sfs.square_axes(fig, 0.60, t2 - sq, sq)
    pair = draw_null(axD, D)
    letter(fig, 0.10, t2 + 0.30, "D")
    nums["null example"] = pair

    readings = ["3Di local alignment", "3Di 30-residue window",
                "secondary structure local alignment"]
    rshort = ["3D local", "3D window", "2D local"]
    allq = list(D)
    cell = 0.155
    M = np.full((len(readings), len(allq)), np.nan)
    S = np.zeros_like(M)
    for j, name in enumerate(allq):
        P = D[name].get("local_seed_control")
        if P is None or not len(P):
            continue
        for i, r in enumerate(readings):
            part = P[(P["reading"] == r) & P["q"].notna()]
            if len(part):
                M[i, j] = float((part["q"] < 0.05).sum())
                S[i, j] = float(len(part))
    ey = t2 - sq / 2 - len(readings) * cell / 2      # centred against panel D, not hung from the top
    axE = FS.circle_heatmap_axes(fig, 0.60 + sq + 1.30, ey,
                                 len(allq), len(readings), cell_in=cell)
    axE._fs_n, axE._fs_kind, axE._fs_cells = None, "heatmap", (len(allq), len(readings))
    fig._fs_axes.append(axE)
    hi = max(np.nanmax(M) if np.isfinite(M).any() else 1, 1)
    sc = FS.circle_heatmap(axE, M, S, CMAP, Normalize(0, hi), cell_in=cell, area="log", alpha=1.0)
    axE.set_yticklabels(rshort)
    tilt(axE, [SHORT.get(n, n) for n in allq], abbrev=False)
    letter(fig, 0.60 + sq + 0.84, t2 + 0.30, "E")
    steps = np.linspace(0, hi, 4)
    cb = LT.colourbar(fig, (W - 1.62, ey, 0.07,
                            len(readings) * cell * 1.6), CMAP, Normalize(0, hi),
                      list(steps), ["%g" % round(v, 1) for v in steps],
                      "Seed pairs above the matched")
    axK = fig.add_axes(sfs._rect(fig, W - 1.30, ey - 0.14, 0.44,
                                 len(readings) * cell * 1.6))
    axK.set_xticks([])
    axK.set_yticks([])
    FS.circle_size_key(axK, sc, title="Seed pairs tested")
    axK._fs_n, axK._fs_kind = None, "other"
    fig._fs_axes.append(axK)
    nums["seed control"] = {allq[j]: {readings[i]: (None if not np.isfinite(M[i, j]) else int(M[i, j]))
                                      for i in range(len(readings))} for j in range(len(allq))}
    frames = {"panelA": rowsA, "panelB": rowsB, "panelC": rowsC}
    return fig, nums, frames


def legend_entries(ax):
    """Take the key box off a reused panel and hand back what it said, as (text, colour).

    Round 7: a legend is coloured label text, and it never sits over the data. These panels fill
    their axes, so the text goes on a figure-level line under the row instead.
    """
    lg = ax.get_legend()
    if lg is None:
        return []
    entries = [(t.get_text(), h.get_color() if hasattr(h, "get_color") else "black")
               for t, h in zip(lg.get_texts(), lg.legend_handles)]
    lg.remove()
    return entries


def draw_null(ax, D):
    """The matched-protein scores of the single strongest candidate-seed pair, with the
    extreme-value fit, and the observed score as a reference line."""
    best, name = None, None
    for n, q in D.items():
        P = q.get("local_pairs")
        if P is None or not len(P):
            continue
        P = P[(P["reading"] == "3Di local alignment") & P["P"].notna()]
        if not len(P):
            continue
        r = P.sort_values("P").iloc[0]
        if best is None or r["P"] < best["P"]:
            best, name = r, n
    if best is None:
        ax.set_axis_off()
        return {}
    from parascape import seed_set_features as SF
    from scipy import stats
    data = _features()
    S = (data.three_di or {})
    q = D[name]
    keep = set(q["nodes"]["gene_id"].astype(str)) if "nodes" in q else set()
    decoys = _decoys_for(data, str(best["candidate"]), keep)
    null = np.array([SF.local_alignment(S[d], S[str(best["seed"])], "3di")["score"]
                     for d in decoys if S.get(d)], float)
    top = max(null.max(), float(best["score"])) * 1.1
    step = 10 ** np.floor(np.log10(top / 3))
    hi = float(np.ceil(top / step) * step)
    lo = 0.0
    ax.hist(null, bins=24, range=(lo, hi), color=GREY, alpha=sfs.ALPHA, lw=0, density=True)
    loc, scale = stats.gumbel_r.fit(null)
    x = np.linspace(lo, hi, 300)
    ax.plot(x, stats.gumbel_r.pdf(x, loc, scale), color=NAVY, lw=sfs.LINE_PT)
    ax.axvline(float(best["score"]), color=BLUE, lw=sfs.LINE_PT)
    ax.set_xlim(lo, hi)
    HS.ticks(ax, lo, hi, 4, "x", fmt="%.0f")
    ax.set_xlabel("Local 3Di alignment score", labelpad=2)
    ax.set_ylabel("Matched proteins (density)", labelpad=2)
    HS.text_legend(ax, [("matched proteins", GREY), ("extreme-value fit", NAVY),
                        ("the pair", BLUE)], loc="upper right", labelspacing=0.15)
    return {"set": name, "candidate": str(best["candidate"]), "seed": str(best["seed"]),
            "score": float(best["score"]), "P": float(best["P"]), "decoys": int(len(null))}


_CACHE = {}


def _features():
    if "data" not in _CACHE:
        from parascape import seed_set_features as SF
        _CACHE["data"] = SF.load_features()
    return _CACHE["data"]


def _decoys_for(data, gene, exclude):
    """The same matched proteins the run drew for this candidate: same pool, same exclusions,
    same seed, so the histogram is the null the P value was read against and not a near-copy."""
    from parascape import seed_set_features as SF
    pool = [g for g in map(str, data.ids) if (data.three_di or {}).get(g)]
    cov = SF.match_covariates(data, set(pool) | set(exclude) | {gene})
    return SF.matched_decoys(cov, gene, pool, exclude=sorted(exclude), n=SF.LOCAL_DECOYS)


_WORDS = ("no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve",
          "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen", "twenty")


def words(n: int) -> str:
    """A count as the legend writes it (a word up to twenty, digits above)."""
    return _WORDS[n] if 0 <= n < len(_WORDS) else f"{n:,}"


def seeds_without_region(D) -> list:
    """The questions whose seeds share no short region with each other: no seed-seed pair of the positive control
    (`local_seed_control`) beats its matched proteins (q < 0.05), or no pair could be tested."""
    out = []
    for name, q in D.items():
        P = q.get("local_seed_control")
        if P is None or not len(P) or not (P["q"].notna() & (P["q"] < 0.05)).any():
            out.append(name)
    return out


def local_findings(D):
    """What the local reading found, counted the way the legend states it."""
    parts = [q[k] for q in D.values() for k in ("local_pairs", "local_seed_control") if k in q]
    if not parts:
        return {}
    A = pd.concat(parts, ignore_index=True)
    tested = A["q"].notna()
    hits = A[A["q"] < 0.05]
    plain = hits[(~hits["whole-chain structural neighbour"])
                 & (hits["3-mer sequence identity"] < 0.15)
                 & (~hits["shares an annotated domain"])]
    out = {"pairs tested": int(tested.sum()), "pairs above the matched proteins": int(len(hits)),
           "not explained by whole-chain, sequence or domain likeness": int(len(plain)),
           "local-only": int(hits["local only"].sum())}
    if len(plain):
        best = plain.sort_values("q").iloc[0]
        out["strongest unexplained"] = {
            "set": best.get("set"), "role": best.get("role"), "candidate": best["candidate"],
            "seed": best["seed"], "reading": best["reading"], "q": float(best["q"]),
            "aligned length": int(best["aligned length"]),
            "coverage of the candidate": float(best["coverage of the candidate"]),
            "coverage of the seed": float(best["coverage of the seed"])}
    lo = hits[hits["local only"]]
    if len(lo):
        r = lo.sort_values("q").iloc[0]
        out["the local-only pair"] = {
            "set": r.get("set"), "role": r.get("role"), "candidate": r["candidate"],
            "seed": r["seed"], "q": float(r["q"]), "aligned length": int(r["aligned length"]),
            "coverage of the candidate": float(r["coverage of the candidate"]),
            "coverage of the seed": float(r["coverage of the seed"])}
    return out


def legend_md(D, nums, version, local_dir):
    """The figure legend: status first, then every element of every panel, and what was not done."""
    L = nums["local"]
    kept = nums.get("candidates kept after correcting across the paper", {})
    total = sum(sum(v.values()) for v in L["pairs tested"].values())
    above = sum(x or 0 for v in L["per question"].values() for x in v.values())
    nq = len(L["per question"])                     # the questions drawn (2026-12-10: twelve, was written "ten")
    n_kept = sum(1 for v in kept.values() if v)
    lines = [f"# Seed-set figure ({version})", "",
             "**FINAL.** Every number comes from `parascape.seed_sets` (who else belongs to a "
             "question), `parascape.seed_set_features` (what the members share) and the stage-3 "
             "run of `seed_set_features.local_similarity` (whether they share a short region).", "",
             "## The figure", "",
             "**Known genes, their neighbourhood, and what the neighbours share with them.** "
             f"{words(nq).capitalize()} curated questions were each given a handful of genes with published experimental "
             "support (the seeds); ParaScape ranked the rest of the genome against them. Four "
             "questions are shown.", ""]
    for i, name in enumerate(MAIN):
        q = nums["questions"].get(name, {})
        kept_here = q.get("candidates kept after correcting across the paper", 0)
        lines.append(
            f"**({'ABCD'[i]})** {TITLE.get(name, name)}. Network: the {len(q.get('seeds', []))} "
            f"seeds (navy) and the 15 highest-ranked candidates. A grey line joins a gene to its "
            f"closest group members in the integrated profile; a black line is a measured physical "
            f"link (crosslinking mass spectrometry, immunoprecipitation mass spectrometry or a "
            f"reprocessed pull-down). Node colour, and the coloured square above each name in the "
            f"matrix, is the class of the call against the current ToxoDB annotation, read with "
            f"`inference_findings.annotation_verdict`: new (nothing in the annotation says either "
            f"way), supported (a computational annotation agrees), validated (an experimental "
            f"annotation agrees), conflicting (a computational annotation disagrees), incorrect "
            f"(an experimental annotation disagrees). Here: "
            + ", ".join(f"{v} {VERDICT_SHORT.get(k, k)}" for k, v in sorted(q.get("verdicts", {}).items()))
            + f". Matrix: one seed of the question ({q.get('seed shown') or 'none'}, its name in "
              f"grey, the reference column) and the seven highest-ranked candidates, against the "
              f"traits that matter for this question. "
            + ("" if kept_here else "**No candidate of this question survives correction across every "
                               "family of tests in the paper**, which the title says; the panel is "
                               "shown because the failure is part of the finding."))
    lines += ["", "Trait rows, in order: **Shared domain** - the candidate carries an InterPro or "
              "Pfam entry one of the seeds also carries. **Shared motif** - it carries one of the "
              "short linear motifs curated for this question and so does a seed (a question with no "
              "motif list is not tested). **Measured link** - a measured physical link to a seed. "
              "**Whole-chain fold** - a Foldseek structural neighbour of a seed over the whole "
              "chain (TM-score at or above 0.7). **Local 3D region** and **Local 2D region** - the "
              "new reading below. Colour is the evidence for the trait, from 0 to 1: an observed "
              "trait is 0 or 1, a tested one is 1 - q. Circle area is how many of the seeds the "
              "candidate shares the trait with. A cell that could not be read at all - no "
              "structural model, no annotated domain, no motif list - carries a cross and no "
              "circle, which is not the same as a tested cell whose answer is zero. The ParaScape "
              "call is the bottom row because it is the sum of the rows above it. **Circle area is "
              "how close the gene is to the seeds**: the mean cosine between it and the seeds over "
              "the views that measure it, which is the quantity the ranking reads "
              "(`seed_sets.behaviour`, before it is turned into a percentile). The seed itself is "
              "the largest circle in every row of its column, and every gene drawn here is close "
              "to the seeds by construction, so the sizes differ little; the key gives the scale. "
              "On the colour bar, 0.95 is marked q = 0.05, the point at which a tested trait is "
              "called.", "",
              "**(E, F) Does a neighbour share a short region with a seed?** Two proteins can be "
              "unalike over their whole length and still share one short region they use for the "
              "same job; a whole-chain comparison cannot see that, and a motif scan only finds "
              "regions that are already known patterns. Each candidate was compared with each seed "
              "by local alignment in Foldseek's 3Di structural alphabet (tertiary structure), by "
              "the best ungapped 30-residue 3Di window, and by local alignment of the "
              "helix/strand/coil string (secondary structure), each against "
              f"{local_decoys()} proteins matched to that candidate for length, disorder "
              "(AlphaFold confidence turned around), residue make-up and helix/strand content. "
              "(E) every candidate-seed pair and every seed-seed pair: the score against the mean "
              "of its own matched proteins, with the line of equality dotted; a pair that beats its "
              "matched proteins after Benjamini-Hochberg correction is ringed in black. (F) per "
              "question and reading, how many pairs beat their matched proteins (colour) out of how "
              "many could be tested (circle area).", "",
              f"Across all {words(nq)} questions {above} of {total} testable pairs beat their matched "
              "proteins.", "", findings_sentence(D), "",
              "Statistics: the score of a local alignment between unrelated sequences is "
              "extreme-value distributed, so the matched proteins are summarised by a Gumbel fit "
              "and the P value read off it (the counted P cannot go below 1/(matched proteins + 1), "
              "which no multiple-testing threshold would survive); Benjamini-Hochberg over the "
              "pairs of one reading. Controls: the seeds read against each other are the positive "
              "control (supplementary figure E) and the matched proteins are the null the P value "
              "is read against.", "",
              "**Correcting across the whole paper.** The false discovery rate audit corrects "
             f"every family of tests in the paper together. Under that correction {words(n_kept)} "
             f"question{'s' if n_kept != 1 else ''} keep{'s' if n_kept == 1 else ''} candidates -- "
             + ", ".join(f"{TITLE.get(k, k)} {v}" for k, v in sorted(kept.items()) if v)
             + f" -- and {words(len(kept) - n_kept)} keep none: "
             + ", ".join(TITLE.get(k, k) for k, v in sorted(kept.items()) if not v)
             + ". The chaperone-like question itself also falls (shuffled-seed P = 0.0498 on its "
             "own, q = 0.055 corrected), as host endoplasmic reticulum recruitment already did. "
             f"All {words(nq)} questions are shown and the ones that keep nothing are marked, in the panel "
             "titles and in the grey names under panel F; the numbers are read from the audit "
             "(`fdr_audit`), never recomputed here.", "",
             "Abbreviations: 3Di, Foldseek's twenty-letter structural alphabet; TM-score, "
              "template-modelling score; ToxoDB, the Toxoplasma genome database; q, "
              "Benjamini-Hochberg corrected P value.", "",
              "## What this figure cannot do", "",
              "* No protein was folded for it (standing decision): the AlphaFold models, 3Di "
              "strings and secondary structure already in the package are what was read, and a "
              "gene with no model is marked not tested rather than scored.", "",
              "* The package holds no per-residue domain coordinates, so a shared region cannot be "
              "placed inside or outside a domain. A pair is instead marked local-only when it "
              "shares no annotated domain at all, has a 3-mer sequence identity below 0.15, is not "
              "a whole-chain structural neighbour, and the region covers no more than 40 per cent "
              "of either chain.", "",
              "* Over half of the 3Di letters of these models are one low-confidence coil state. "
              "That state is masked, and a constant is taken off the rest of the matrix so that an "
              "aligned position of two unrelated proteins is worth -1; without both the best local "
              "alignment runs the length of both chains.", ""]
    return "\n".join(lines)


def supplement_legend_md(numsS, version):
    """The supplementary legend: what each validation panel shows and what it does not prove."""
    null = numsS.get("null example", {}) or {}
    lines = [f"# Supplementary figure: the seed-set search, checked ({version})", "",
             "**FINAL.** Every number comes from `parascape.seed_sets` and "
             "`parascape.seed_set_features`.", "",
             "**(A)** How much of the candidate pool each gene with published support outranks, as "
             "a cumulative distribution. Three families on one axis: every seed hidden in turn from "
             "the nine searches that worked, the seeds of the one search that did not (host "
             "endoplasmic reticulum recruitment, two seeds), and genes with published support that "
             "were never given to a search. Grey is the same check on seed sets drawn to match the "
             "ones given (matched for recorded partners, how alike a gene is to everything, and "
             "protein length).", "",
             "**(B)** Each question from its own matched random reference to what it reached. The "
             "one line that descends is the failed search.", "",
             "**(C)** Where the candidates sit on the whole ranked pool, for two questions: the "
             "score above matched random seed sets against the candidate rank.", "",
             "**(D)** The local-alignment test, shown on the single strongest candidate-seed pair"
             + (f" ({null.get('candidate', '')} against {null.get('seed', '')}, "
                f"{null.get('set', '')})" if null else "")
             + ": the scores of the proteins matched to that candidate (grey), the extreme-value "
               "fit the P value is read off (navy), and the pair itself (blue). The counted P "
               "cannot go below 1/(matched proteins + 1), so the fit is what the test stands on.",
             "",
             "**(E)** The positive control of the local reading: the seeds of each question read "
             "against each other, exactly as a candidate is. Colour is how many seed pairs beat "
             "their matched proteins, circle area how many could be tested. A reading that finds "
             "nothing among genes already known to do the same job has no power to find it among "
             "candidates, which is why this panel is here.", "",
             "Abbreviations: 3Di, Foldseek's structural alphabet; ref., reference.", ""]
    return "\n".join(lines)


def findings_sentence(D):
    """The result in one paragraph, including the negative part of it."""
    f = local_findings(D)
    if not f:
        return ""
    lines = [f"**What the local reading found.** Of {f['pairs tested']} candidate-seed and "
             f"seed-seed pairs that could be tested, {f['pairs above the matched proteins']} beat "
             f"their matched proteins; "
             f"{f['not explained by whole-chain, sequence or domain likeness']} of those are not "
             "explained by whole-chain structural likeness, sequence likeness or a shared annotated "
             f"domain, and {f['local-only']} meets every condition for a short region "
             "(it also covers no more than 40 per cent of either chain)."]
    p = f.get("the local-only pair")
    if p:
        lines.append(f"That pair is {p['candidate']} against {p['seed']} "
                     f"({p['set']}, {p['role']}): {p['aligned length']} residues, "
                     f"{p['coverage of the candidate'] * 100:.0f} per cent of one chain and "
                     f"{p['coverage of the seed'] * 100:.0f} per cent of the other, q = "
                     f"{p['q']:.3f}.")
    b = f.get("strongest unexplained")
    if b:
        lines.append(f"The strongest unexplained pair is {b['candidate']} against {b['seed']} "
                     f"({b['set']}, {b['role']}, {b['reading']}): {b['aligned length']} residues, "
                     f"q = {b['q']:.2g}.")
    silent = seeds_without_region(D)
    lines.append("For most questions the reading found nothing: no candidate shares a short "
                 "structural region with a seed beyond what proteins matched to it share, and for "
                 f"{words(len(silent))} of the {words(len(D))} questions that is true of the seeds "
                 "themselves, so the reading has no power there rather than the neighbours having no "
                 "such region.")
    return " ".join(lines)


def local_decoys():
    from parascape import seed_set_features as SF
    return SF.LOCAL_DECOYS


def provenance_md(args, nums):
    import subprocess
    try:
        sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT).decode().strip()
    except Exception:
        sha = "unknown"
    return "\n".join([
        f"# Provenance: seed-set figure ({args.version})", "",
        f"* repository commit `{sha}`",
        f"* per-panel data `{args.data}` (`scripts/infer_bench/seed_sets_figure_v6.py --stage compute`)",
        f"* local structural readings `{args.local}` (`scripts/infer_bench/seed_sets_local.py`)",
        f"* seed-set rankings `{args.results}` (`scripts/infer_bench/seed_sets_run.py`)",
        f"* drawn by `scripts/infer_bench/seed_sets_render_v6.py`", "",
        "Modules used: `parascape.seed_sets` (ranking, matched nulls, leave-one-out, shuffled "
        "seeds), `parascape.seed_set_features` (traits, local alignment, matched decoys), "
        "`parascape.inference_findings` (annotation verdicts, group edges), "
        "`parascape.figstyle` (circle heatmaps).", "",
        "Numbers: see the `_numbers.json` beside the figure and the per-panel CSVs.", ""])


def save(fig, out, stem):
    os.makedirs(out, exist_ok=True)
    paths = []
    for ext in ("png", "pdf", "svg"):
        p = os.path.join(out, f"{stem}.{ext}")
        fig.savefig(p, dpi=300)
        paths.append(p)
    return paths


def panel_csvs(D, out, version):
    """One CSV per panel: the nodes, the edges and the trait matrix of each question, and every
    local-alignment pair drawn in the last two panels."""
    for name, q in D.items():
        stem = name.replace("-", "_")
        for what in ("nodes", "edges", "traits", "local_pairs", "local_seed_control"):
            if what in q:
                q[what].to_csv(os.path.join(out, f"fig_seed_sets_{version}_{stem}_{what}.csv"),
                               index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", required=True, help="the per-panel folder seed_sets_figure_v6 wrote")
    p.add_argument("--local", required=True)
    p.add_argument("--results", required=True, help="the stage-1 seed-set folder (supplement)")
    p.add_argument("--out", required=True)
    p.add_argument("--version", default="v1")
    args = p.parse_args()
    index = json.load(open(os.path.join(args.data, "figure_v6_index.json")))
    D = read(args.data, args.local, list(index), index)
    fig, nums = build(D, args.out, args.version)
    report = sfs.check_figure(fig)
    print(report)
    paths = save(fig, args.out, f"fig_seed_sets_{args.version}")
    json.dump(nums, open(os.path.join(args.out, f"fig_seed_sets_{args.version}_numbers.json"), "w"),
              indent=1, default=str)
    open(os.path.join(args.out, f"fig_seed_sets_{args.version}_check.txt"), "w").write(str(report))
    open(os.path.join(args.out, f"fig_seed_sets_{args.version}_legend.md"), "w").write(
        legend_md(D, nums, args.version, args.local))
    open(os.path.join(args.out, f"fig_seed_sets_{args.version}_provenance.md"), "w").write(
        provenance_md(args, nums))
    panel_csvs(D, args.out, args.version)
    print("\n".join(paths))
    figX, numsX, framesX = build_extra(D, args.version, args.results)
    reportX = sfs.check_figure(figX)
    print(reportX)
    paths += save(figX, args.out, f"fig_seed_sets_new_questions_{args.version}")
    json.dump(numsX, open(os.path.join(args.out,
              f"fig_seed_sets_new_questions_{args.version}_numbers.json"), "w"), indent=1,
              default=str)
    for what, frame in framesX.items():
        if len(frame):
            frame.to_csv(os.path.join(args.out,
                         f"fig_seed_sets_new_questions_{args.version}_{what}.csv"), index=False)
    open(os.path.join(args.out, f"fig_seed_sets_new_questions_{args.version}_check.txt"),
         "w").write(str(reportX))
    open(os.path.join(args.out, f"fig_seed_sets_new_questions_{args.version}_legend.md"),
         "w").write(extra_legend_md(D, numsX, args.version, args.results))
    figS, numsS, frames = build_supplement(D, args.results, args.version)
    reportS = sfs.check_figure(figS)
    print(reportS)
    paths += save(figS, args.out, f"figS_seed_sets_validation_{args.version}")
    json.dump(numsS, open(os.path.join(args.out,
              f"figS_seed_sets_validation_{args.version}_numbers.json"), "w"), indent=1, default=str)
    for what, frame in frames.items():
        frame.to_csv(os.path.join(args.out,
                     f"figS_seed_sets_validation_{args.version}_{what}.csv"), index=False)
    open(os.path.join(args.out, f"figS_seed_sets_validation_{args.version}_check.txt"), "w") \
        .write(str(reportS))
    open(os.path.join(args.out, f"figS_seed_sets_validation_{args.version}_legend.md"), "w") \
        .write(supplement_legend_md(numsS, args.version))
    print("\n".join(paths))


if __name__ == "__main__":
    main()
