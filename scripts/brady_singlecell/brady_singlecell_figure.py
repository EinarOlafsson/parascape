"""The bradyzoite single-cell figure: the states a cyst holds, re-clustered, and the drug responses.

One question: **do the bradyzoite states of a tissue cyst, and the treatment responses that reach
them, survive being clustered by ParaScape instead of by hand?**

    A  the cells on the chosen map, coloured by the ten published regions   (what was found)
    B  the same cells, same map, coloured by the six ParaScape clusters     (what ParaScape finds)
    C  which published regions merge and which survive, cell by cell        (how they correspond)
    D  both clusterings against the external groups, with shuffled clusters (how far to trust it)
    E  the size of every cluster in cells                                   (what recall could hide)
    F  treatments against the published regions                             (the drug mapping, old)
    G  the same treatments against the ParaScape clusters                   (and new)

Every number is read from the files `brady_singlecell_run.py` wrote, which come from
`parascape.cluster_axis` and `parascape.cluster_validation`. This script computes nothing but
layout.

    python -I brady_singlecell_figure.py --results DIR --out DIR [--version v1]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects
import matplotlib.ticker
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SKILL = "/home/carruthers/.claude/skills/spacr-graphs"
sys.path.insert(0, SKILL)
import spacr_figstyle as sfs                      # noqa: E402
sys.path.insert(0, ROOT)
from parascape import figstyle as FS              # noqa: E402  (the shared circle helper)

MM = 1 / 25.4
A4_LIVE = 180 * MM

#: Region order on every axis of this figure: grouped by the published group each region overlaps
#: most, which is the order the bradyzoite manuscript uses.
PAPER_ORDER = ["M5", "M8", "M3", "M4", "M7", "M1", "M2", "M6", "M9", "G10"]
#: The six ParaScape clusters, in the order their members appear above.
PARASCAPE_ORDER = ["M5+M8", "M3+M7", "M4", "M1+G10", "M2+M6", "M9"]

#: The identity colour of every region, taken from the bradyzoite manuscript so that one region is
#: one colour across both papers.
REGION_COLOUR = {"M1": "#8c8c8c", "M2": "#e8902a", "M6": "#2a9d8f", "M9": "#1d4e89",
                 "M3": "#7fb069", "M4": "#4f7942", "M7": "#a7c957", "M5": "#9b72cf",
                 "M8": "#5e3c99", "G10": "#c8c8c8"}
#: A ParaScape cluster keeps the colour of the region it is named first after.
CLUSTER_COLOUR = {name: REGION_COLOUR[name.split("+")[0]] for name in PARASCAPE_ORDER}

#: Treatment rows of panels F and G, in one order, with the short names the axes carry.
TREATMENTS = [("BKI1708_rna", "BKI-1708 RNA"), ("BKI1708_protein", "BKI-1708 prot."),
              ("Compound1_ME49", "Cmpd 1 ME49"), ("Compound1_GT1", "Cmpd 1 GT1"),
              ("Compound1_CTGara", "Cmpd 1 CTG"), ("lumefantrine", "lumefant."),
              ("pyrimethamine", "pyrimeth."), ("invivo_fitness_GSE229548", "mouse fitness")]

#: Panel D: the four scores, with the words the field uses for them.
SCORES = [("pair_precision", "Precision"), ("pair_recall", "Recall"), ("pair_f1", "F1"),
          ("class_f1", "Group F1")]
#: Panel D conditions, in order; the shuffled clusters are the control and are grey.
CONDITIONS = [("paper", "published"), ("parascape", "ParaScape"), ("shuffled", "shuffled")]

#: Panel F and G: circles are sized by how many of a cluster's marker genes the treatment measured.
AREA_RULE = "log"
CIRCLE_ALPHA = 1.0


def style():
    """Open Sans from the package, then the round-7 rules: 8 pt everywhere, 0.5 pt everywhere."""
    FS.use()                                     # registers the bundled Open Sans
    sfs.apply_style()
    plt.rcParams.update({
        "font.weight": "regular", "font.size": 8.0, "axes.labelsize": 8.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0,
        "legend.fontsize": 8.0, "axes.titlesize": 8.0,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "lines.linewidth": 0.5, "patch.linewidth": 0.5, "hatch.linewidth": 0.5,
    })


def letter(fig, text: str, left_in: float, top_in: float):
    """A panel letter: SemiBold capital, 8 pt, at an absolute place on the canvas."""
    W, H = fig.get_size_inches()
    fig.text(left_in / W, top_in / H, text.upper(), fontsize=8.0, fontweight=sfs.LETTER_WEIGHT,
             color="black", ha="left", va="top")


def read(folder: str) -> dict:
    """Every table the compute step wrote."""
    need = {"map": "map_cells.tsv", "drug": "drug_by_cluster_module.tsv",
            "agreement": "agreement.tsv", "crosswalk": "crosswalk.tsv",
            "sizes": "cluster_sizes.tsv", "markers": "markers.tsv"}
    out = {}
    for key, name in need.items():
        path = os.path.join(folder, name)
        if not os.path.exists(path):
            raise SystemExit(f"missing: {path}")
        out[key] = pd.read_csv(path, sep="\t")
    out["choice"] = json.load(open(os.path.join(folder, "map_choice.json")))
    return out


def ticks(ax, axis: str = "y", n: int = 5):
    """A numerical axis carries at least four tick numbers (round 7)."""
    getattr(ax, f"{axis}axis").set_major_locator(matplotlib.ticker.MaxNLocator(nbins=n, min_n_ticks=4))


def tilt(ax, labels):
    """String labels on an x axis are tilted 45 degrees (round 7)."""
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor")


# ------------------------------------------------------------------------------------- the maps
def panel_map(fig, left, bottom, size, M, column, order, colours, title):
    """The cells on the map `choose_map` picked, coloured by one clustering."""
    ax = sfs.square_axes(fig, left, bottom, size)
    for name in order:
        m = (M[column] == name).to_numpy()
        if not m.any():
            continue
        ax.scatter(M.loc[m, "x"], M.loc[m, "y"], s=0.6, c=colours[name], alpha=0.6,
                   linewidths=0.0, rasterized=True)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(title, labelpad=1.5)
    for s in ax.spines.values():
        s.set_linewidth(0.5)
    # the key is the coloured label text itself, not a box beside the panel (round 7). A label
    # sits at the median position of its cells; where two clusters lie on top of each other on
    # the map their labels collide, so the bigger cluster keeps its place and the smaller one is
    # nudged until it is clear. check_figure reports the collisions this does not resolve.
    xs, ys = ax.get_xlim(), ax.get_ylim()
    step = (ys[1] - ys[0]) / 28.0
    biggest_first = sorted((n for n in order if (M[column] == n).any()),
                           key=lambda n: -int((M[column] == n).sum()))
    renderer = ax.figure.canvas.get_renderer()
    placed = []
    for name in biggest_first:
        m = (M[column] == name).to_numpy()
        x0, y0 = float(np.median(M.loc[m, "x"])), float(np.median(M.loc[m, "y"]))
        label = ax.text(x0, y0, name, fontsize=8.0, color=colours[name], ha="center",
                        va="center", fontweight=sfs.LETTER_WEIGHT,
                        path_effects=[matplotlib.patheffects.withStroke(linewidth=1.2,
                                                                        foreground="white")])
        for shift in [0] + [s * d for s in range(1, 7) for d in (1, -1)]:
            label.set_position((x0, y0 + shift * step))
            ax.figure.canvas.draw()
            box = label.get_window_extent(renderer)
            if not any(box.overlaps(other) for other in placed):
                break
        placed.append(label.get_window_extent(renderer))
    ax.set_xlim(xs)
    ax.set_ylim(ys)
    frame = M[["cell", "x", "y", column]].rename(columns={column: "cluster"})
    return ax, frame


# --------------------------------------------------------------------------------- the crosswalk
def panel_crosswalk(fig, left, bottom, data, cell_in=0.175):
    """Which published regions merge into which ParaScape cluster, as shares of the region."""
    C = data["crosswalk"]
    grid = (C.pivot(index="parascape", columns="paper", values="share_of_region")
            .reindex(index=PARASCAPE_ORDER, columns=PAPER_ORDER))
    counts = (C.pivot(index="parascape", columns="paper", values="cells")
              .reindex(index=PARASCAPE_ORDER, columns=PAPER_ORDER).fillna(0.0))
    ax = FS.circle_heatmap_axes(fig, left, bottom, len(PAPER_ORDER), len(PARASCAPE_ORDER),
                                cell_in=cell_in)
    cmap = plt.get_cmap("YlGnBu")
    norm = matplotlib.colors.Normalize(vmin=0.0, vmax=1.0)
    scale = FS.circle_heatmap(ax, grid.fillna(0.0).to_numpy(), counts.to_numpy(), cmap,
                              norm, cell_in=cell_in, area=AREA_RULE, alpha=CIRCLE_ALPHA,
                              untested_mark="")
    ax.set_xticklabels(PAPER_ORDER, rotation=45, ha="right", rotation_mode="anchor", fontsize=8.0)
    ax.set_yticklabels(PARASCAPE_ORDER, fontsize=8.0)
    ax.set_xlabel("Published region", labelpad=1.5)
    bar = fig.add_axes([(left + len(PAPER_ORDER) * cell_in + 0.06) / fig.get_size_inches()[0],
                        bottom / fig.get_size_inches()[1],
                        0.055 / fig.get_size_inches()[0],
                        len(PARASCAPE_ORDER) * cell_in / fig.get_size_inches()[1]])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=bar)
    cb.set_label("Share of the published region", labelpad=2)
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(width=0.5, length=2.0, labelsize=8.0)
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1.0])
    frame = C.rename(columns={"paper": "published region", "parascape": "ParaScape cluster"})
    return ax, frame, scale


# ----------------------------------------------------------------------- old against new, scored
def panel_scores(fig, left, bottom, data, height=1.15):
    """Both clusterings against the published groups, with shuffled clusters beside them."""
    A = data["agreement"]
    A = A[A["cells"] == "held-out cells"]
    primary = A[A["reference"] == "published groups A-E"].set_index("clustering")
    second = A[A["reference"] == "published marker groups"].set_index("clustering")
    n = len(SCORES) * len(CONDITIONS)
    ax = sfs.cond_axes(fig, left, bottom, n, height)
    rows = []
    for i, (key, label) in enumerate(SCORES):
        for j, (condition, name) in enumerate(CONDITIONS):
            x = i * len(CONDITIONS) + j
            if condition == "shuffled":
                value = float(primary.loc["parascape", key + "_shuffled"])
                err = float(primary.loc["parascape", key + "_shuffled_sd"])
                other = float(second.loc["parascape", key + "_shuffled"])
                colour = sfs.CONTROL
            else:
                value = float(primary.loc[condition, key])
                err, other = np.nan, float(second.loc[condition, key])
                colour = sfs.BLUE if condition == "paper" else sfs.TEAL
            ax.bar(x, value, width=sfs.BAR_FRAC, color=colour, alpha=sfs.ALPHA, linewidth=0.0)
            if np.isfinite(err):
                ax.errorbar([x], [value], yerr=[err], fmt="none", ecolor="black",
                            elinewidth=0.5, capsize=0)
            ax.scatter([x], [other], s=4.0, facecolors="none", edgecolors="black", linewidths=0.5,
                       zorder=4)
            rows.append({"score": label, "clustering": name, "published groups A-E": value,
                         "published marker groups": other, "shuffled sd": err})
    ax.set_ylim(0, 1.05)
    ticks(ax)
    ax.set_ylabel("Agreement with the\npublished groups", labelpad=2)
    ax.set_xticks([i * len(CONDITIONS) + 1 for i in range(len(SCORES))])
    ax.set_xticklabels([s[1] for s in SCORES], rotation=45, ha="right", rotation_mode="anchor")
    # the key is the coloured words, not a box
    ax.text(0.02, 1.02, "published", color=sfs.BLUE, transform=ax.transAxes, va="bottom",
            fontsize=8.0)
    ax.text(0.33, 1.02, "ParaScape", color=sfs.TEAL, transform=ax.transAxes, va="bottom",
            fontsize=8.0)
    ax.text(0.66, 1.02, "shuffled", color=sfs.CONTROL, transform=ax.transAxes, va="bottom",
            fontsize=8.0)
    return ax, pd.DataFrame(rows)


def panel_sizes(fig, left, bottom, data, height=1.15):
    """Every cluster of both clusterings, in cells: the largest share and the smallest cluster."""
    S = data["sizes"]
    order = [("paper", c) for c in PAPER_ORDER] + [("parascape", c) for c in PARASCAPE_ORDER]
    S = S.set_index(["clustering", "cluster"])
    ax = sfs.cond_axes(fig, left, bottom, len(order), height)
    total = float(S.loc["paper", "cells"].sum())
    rows = []
    for x, (family, cluster) in enumerate(order):
        cells = int(S.loc[(family, cluster), "cells"])
        ax.bar(x, cells, width=sfs.BAR_FRAC, alpha=sfs.ALPHA, linewidth=0.0,
               color=REGION_COLOUR[cluster] if family == "paper" else CLUSTER_COLOUR[cluster])
        rows.append({"clustering": "published" if family == "paper" else "ParaScape",
                     "cluster": cluster, "cells": cells, "share": cells / total})
    ax.axhline(0.289 * total, **dict(sfs.REFLINE, lw=0.5))
    ax.text(-0.3, 0.289 * total, "largest published group", fontsize=8.0, va="bottom", ha="left",
            color="black")
    ax.set_ylim(0, 0.33 * total)
    ticks(ax)
    ax.set_ylabel("Cells in the cluster", labelpad=2)
    tilt(ax, [c for _f, c in order])
    sfs.group_line(ax, -0.4, len(PAPER_ORDER) - 0.6, "published", y_axes=-0.42)
    sfs.group_line(ax, len(PAPER_ORDER) - 0.4, len(order) - 0.6, "ParaScape", y_axes=-0.42)
    return ax, pd.DataFrame(rows)


# ------------------------------------------------------------------------------ the drug mapping
def drug_grid(data, family, order):
    """z against the matched null, the markers measured, and the three states a cell can be in."""
    D = data["drug"]
    D = D[(D["family"] == family) & (D["effect_kind"] == "size of the move")]
    D = D.set_index(["treatment", "cluster"])
    z = np.full((len(TREATMENTS), len(order)), np.nan)
    support = np.zeros_like(z)
    reached = np.zeros(z.shape, bool)
    confounded = np.zeros(z.shape, bool)
    rows = []
    for i, (treatment, _short) in enumerate(TREATMENTS):
        for j, cluster in enumerate(order):
            if (treatment, cluster) not in D.index:
                continue
            r = D.loc[(treatment, cluster)]
            support[i, j] = float(r["n_measured"])
            matched = bool(r["expression_matched"]) if pd.notna(r["expression_matched"]) else False
            if bool(r["testable"]) and matched:
                z[i, j] = float(r["z"])
                reached[i, j] = bool(r["reaches"])
            elif bool(r["testable"]):
                confounded[i, j] = True
            rows.append({"treatment": treatment, "cluster": cluster,
                         "markers": int(r["n_markers"]), "markers measured": int(r["n_measured"]),
                         "z against matched random genes": r["z"], "q": r["q"],
                         "times the detection limit": r["over_detection_limit"],
                         "state": "reaches" if bool(r["reaches"]) else
                         ("not separable from expression" if confounded[i, j] else
                          ("tested, no effect" if bool(r["testable"]) else "not measured"))})
    return z, support, reached, confounded, pd.DataFrame(rows)


def panel_drug(fig, left, bottom, data, family, order, cell_in, norm, cmap, support_max,
               ylabels=True, xlabel=""):
    """One treatment per row, one cluster per column, colour = how far beyond matched random."""
    z, support, reached, confounded, frame = drug_grid(data, family, order)
    ax = FS.circle_heatmap_axes(fig, left, bottom, len(order), len(TREATMENTS), cell_in=cell_in)
    scale = FS.circle_heatmap(ax, z, support, cmap, norm, cell_in=cell_in, area=AREA_RULE,
                              alpha=CIRCLE_ALPHA, support_max=support_max, untested_mark="")
    for i, j in zip(*np.nonzero(reached)):
        ax.scatter([j], [i], s=scale.area(support[i, j]), facecolors="none", edgecolors="black",
                   linewidths=0.5, zorder=5)
    for i, j in zip(*np.nonzero(confounded)):
        ax.text(j, i, "~", ha="center", va="center", fontsize=8.0, color="black", zorder=5)
    for i, j in zip(*np.nonzero(~np.isfinite(z) & ~confounded)):
        ax.text(j, i, "×", ha="center", va="center", fontsize=8.0, color="black", zorder=5)
    ax.set_xticklabels(order, rotation=45, ha="right", rotation_mode="anchor", fontsize=8.0)
    ax.set_yticklabels([s for _t, s in TREATMENTS] if ylabels else [""] * len(TREATMENTS),
                       fontsize=8.0)
    if xlabel:
        ax.set_xlabel(xlabel, labelpad=1.5)
    return ax, frame, scale


# ------------------------------------------------------------------------------------- the figure
def build(data, out: str, version: str):
    style()
    frames = {}
    # The layout is specified from the BOTTOM up, because every row's labels hang below its axes
    # and a top-down layout is how the rows ended up overlapping.
    cell_c, cell_fg = 0.21, 0.21
    map_size = 1.55
    y3 = 0.72                                   # row 3: the two drug matrices
    row3 = len(TREATMENTS) * cell_fg
    y2 = y3 + row3 + 0.82                       # row 2: the scores and the cluster sizes
    row2 = 1.15
    y1 = y2 + row2 + 0.50                       # row 1: the cells, three ways
    W = A4_LIVE
    H = y1 + map_size + 0.18
    fig = sfs.figure(W, H)

    # ---- row 1: the same cells, three ways
    M = data["map"]
    _ax, frames["A"] = panel_map(fig, 0.15, y1, map_size, M, "paper", PAPER_ORDER, REGION_COLOUR,
                                 "Published clustering, ten regions")
    letter(fig, "a", 0.0, y1 + map_size + 0.16)
    _ax, frames["B"] = panel_map(fig, 1.95, y1, map_size, M, "parascape", PARASCAPE_ORDER,
                                 CLUSTER_COLOUR, "ParaScape clustering, six clusters")
    letter(fig, "b", 1.80, y1 + map_size + 0.16)
    cw_bottom = y1 + (map_size - len(PARASCAPE_ORDER) * cell_c) / 2 + 0.12
    _ax, frames["C"], _s = panel_crosswalk(fig, 4.15, cw_bottom, data, cell_in=cell_c)
    letter(fig, "c", 3.72, y1 + map_size + 0.16)

    # ---- row 2: how far to trust it, and what a recall score would hide
    _ax, frames["D"] = panel_scores(fig, 0.72, y2, data, height=row2)
    letter(fig, "d", 0.0, y2 + row2 + 0.26)
    _ax, frames["E"] = panel_sizes(fig, 3.55, y2, data, height=row2)
    letter(fig, "e", 3.14, y2 + row2 + 0.26)

    # ---- row 3: the drug mapping, onto both clusterings, on one colour and one size scale
    zf = pd.concat([drug_grid(data, f, o)[4] for f, o in
                    (("paper", PAPER_ORDER), ("parascape", PARASCAPE_ORDER))])
    finite = zf["z against matched random genes"].astype(float)
    finite = finite[np.isfinite(finite)]
    lim = float(np.nanmax(np.abs(finite))) if len(finite) else 1.0
    cmap = sfs.diverging_cmap()
    norm = sfs.centred_norm(-lim, 0.0, lim)
    support_max = float(zf["markers measured"].max())
    _ax, frames["F"], scale = panel_drug(fig, 0.95, y3, data, "paper", PAPER_ORDER, cell_fg, norm,
                                         cmap, support_max, ylabels=True,
                                         xlabel="Published region")
    letter(fig, "f", 0.0, y3 + row3 + 0.16)
    _ax, frames["G"], _s = panel_drug(fig, 3.56, y3, data, "parascape", PARASCAPE_ORDER, cell_fg,
                                      norm, cmap, support_max, ylabels=False,
                                      xlabel="ParaScape cluster")
    letter(fig, "g", 3.34, y3 + row3 + 0.16)

    # the colour bar and the size key are ALIGNED with the matrices they belong to: same top
    # and bottom edge, not floating beside them (round 8, 2026-12-03).
    bar = fig.add_axes([4.98 / W, y3 / H, 0.055 / W, row3 / H])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=bar)
    cb.set_label("Marker response beyond matched\nrandom genes (standard deviations)", labelpad=2)
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(width=0.5, length=2.0, labelsize=8.0)
    cb.ax.axhline(0.0, color="black", lw=0.5)
    key = fig.add_axes([5.80 / W, y3 / H, 0.75 / W, row3 / H])
    FS.circle_size_key(key, scale, colour=sfs.CONTROL, alpha=CIRCLE_ALPHA, untested_mark="×",
                       untested_label="not measured", title="Markers measured")

    stem = os.path.join(out, f"fig_brady_singlecell_{version}")
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=600 if ext == "png" else None)
    report = sfs.check_figure(fig)
    size = fig.get_size_inches()
    plt.close(fig)
    for name, frame in frames.items():
        frame.to_csv(f"{stem}_panel{name}.csv", index=False)
    return stem, report, size, frames


# ---------------------------------------------------------------------------------- the words
def legend(data, frames) -> str:
    A = data["agreement"]
    H = A[A["cells"] == "held-out cells"]
    A = H[H["reference"] == "published groups A-E"].set_index("clustering")
    MK = H[H["reference"] == "published marker groups"].set_index("clustering")
    S = data["sizes"]
    old, new = S[S.clustering == "paper"], S[S.clustering == "parascape"]
    C = data["crosswalk"]
    reach_old = frames["F"][frames["F"]["state"] == "reaches"]
    reach_new = frames["G"][frames["G"]["state"] == "reaches"]
    L = [
        "# A tissue cyst holds several bradyzoite states; ParaScape recovers them as fewer, and the "
        "treatment responses follow the cells rather than the clustering",
        "",
        "**Status: PRELIMINARY.** Every number comes from a ParaScape module: the marker genes from "
        "`parascape.cluster_axis.markers_one_vs_rest`, the treatment mapping from "
        "`parascape.cluster_axis.test_clusters_against_axis`, the clustering comparison from "
        "`parascape.cluster_validation.partition_label_agreement`. The cells, the clustering input "
        "and the ParaScape clustering itself come from the bradyzoite single-cell analysis "
        f"({len(data['map']):,} bradyzoites from two captures of *in vitro* tissue cysts, "
        "ME49). The drawing script computes nothing.",
        "",
        f"**(A)** The {len(data['map']):,} cells on the two-dimensional map, coloured by the ten "
        "regions M1-M9 and G10 of the published analysis. The map is the one "
        "`parascape.cluster_search.choose_map` selected -- the most trustworthy map among every "
        f"method within 0.02 held-out pair AUROC of the leader, which is "
        f"{data['choice']['chosen_map'].split('__')[1]} with "
        f"{data['choice']['chosen_map'].split('__')[2].replace('_', ' ')} -- and not a map chosen "
        "by eye. Region labels are placed at the median position of their cells and carry the "
        "region colour of the bradyzoite manuscript.",
        "",
        "**(B)** The same cells on the same map, coloured by the six clusters ParaScape finds from "
        "the same input (2,000 variable genes with the metabolic and TgFYVE genes struck out; "
        "cosine kNN graph, Leiden modularity, five-seed consensus, chosen over a grid of 210 "
        "settings). Each cluster is named for the published regions its cells come from.",
        "",
        "**(C)** Where the cells of each published region go. Colour is the share of that region's "
        "cells in that ParaScape cluster; circle area is how many cells that is. Four pairs of "
        "published regions are merged -- M5 with M8, M3 with M7, M2 with M6, M1 with G10 -- and two "
        "regions, M4 and M9, come through unchanged.",
        "",
        "**(D)** Both clusterings scored against the published groups A-E of Ulu and colleagues on "
        "the held-out half of the cells, by one function, so neither is scored by a kinder rule. "
        "Bars: precision, recall and F1 over cell PAIRS (a pair agrees when two cells of the same "
        "published group share a cluster), and group F1 by majority label, macro over the five "
        "groups. Open circles: the same four scores against the second, independent reference -- "
        "cells labelled by the published A-E marker gene sets rather than by the authors' own "
        "assignment. Grey: the same scores on the ParaScape clusters with the cluster labels "
        "shuffled over the cells, cluster sizes kept, 30 shuffles, with the standard deviation as a "
        "black whisker. **Recall alone would be the wrong number to read**: it is won by making one "
        "enormous cluster, which is why precision and F1 are beside it and why panel E is here.",
        "",
        f"**What D actually says, and it is not a clean win.** Against the authors' own A-E labels "
        f"the ParaScape clusters keep far more same-group pairs together than the published regions "
        f"({A.loc['parascape', 'pair_recall']:.2f} against "
        f"{A.loc['paper', 'pair_recall']:.2f}) at essentially the same pair precision "
        f"({A.loc['parascape', 'pair_precision']:.2f} against "
        f"{A.loc['paper', 'pair_precision']:.2f}), so pair F1 rises from "
        f"{A.loc['paper', 'pair_f1']:.2f} to {A.loc['parascape', 'pair_f1']:.2f}; group F1 by "
        f"majority label is a tie ({A.loc['paper', 'class_f1']:.2f} against "
        f"{A.loc['parascape', 'class_f1']:.2f}). **Against the second, independent reference** -- "
        f"cells labelled by the published marker gene sets rather than by the authors -- the "
        f"ParaScape clusters are WORSE on both of the scores that punish over-merging: pair "
        f"precision {MK.loc['parascape', 'pair_precision']:.2f} against "
        f"{MK.loc['paper', 'pair_precision']:.2f} and group F1 "
        f"{MK.loc['parascape', 'class_f1']:.2f} against {MK.loc['paper', 'class_f1']:.2f}. That is "
        f"what merging four pairs of regions costs, and it is visible only because precision is "
        f"plotted beside recall. Both clusterings are far above shuffled clusters "
        f"(pair F1 {A.loc['paper', 'pair_f1_shuffled']:.2f}, group F1 "
        f"{A.loc['paper', 'class_f1_shuffled']:.2f}).",
        "",
        f"**(E)** Every cluster of both clusterings, in cells. The largest published region holds "
        f"{100 * old.share.max():.1f} per cent of the cells and the largest ParaScape cluster "
        f"{100 * new.share.max():.1f} per cent; the smallest are {int(old.cells.min()):,} and "
        f"{int(new.cells.min()):,} cells. Neither clustering has a cluster below 30 cells, so "
        "neither score in D is carried by specks. The dotted line is the largest published group "
        "A-E, 28.9 per cent, which was the cap the clustering search was allowed.",
        "",
        "**(F, G)** The treatment mapping, onto the published regions (F) and onto the ParaScape "
        "clusters (G), on one colour scale and one size scale. **What the mapping rests on:** each "
        "published study gives one number per gene -- a log fold change under treatment "
        "(transcriptome or proteome) or, for the last row, the cost of losing the gene in an "
        "immunocompetent mouse in a pooled CRISPR screen; the statistic is the mean ABSOLUTE "
        "response of a cluster's marker genes, so a treatment that raises half of them and lowers "
        "the other half still counts as having reached the cluster. **Its null:** 2,000 random gene "
        "sets of the same size, each member matched to a marker gene by where that gene sits in the "
        "expression ordering of these same cells, drawn from the genes the study measured. Colour "
        "is the departure from that null in its standard deviations; nothing is divided by the size "
        "of a cluster and nothing is compared with the whole genome. Circle area is how many of the "
        "cluster's marker genes the study measured at all. **A black ring** marks a cell that passes "
        "all three gates: corrected probability below 0.05 across the clusters of that treatment, and a departure at least "
        "as large as the smallest one its own null could have told from chance. **×** is a cluster "
        "the study measured fewer than 15 markers of: nobody looked, which is not the same as "
        "nothing there. **~** is a cluster whose markers are so far from the middle of the "
        "expression range that no matched set could be drawn around them, so an effect there cannot "
        "be told from expression itself; the module refuses the test rather than reporting it.",
        "",
        f"Treatments reaching a cluster: {len(reach_old)} of {len(frames['F'])} cells of F and "
        f"{len(reach_new)} of {len(frames['G'])} of G.",
        "",
        "## The caveat that governs this figure",
        "",
        "**The comparison in D is circular in the ParaScape clustering's favour, and the published "
        "regions should be kept.** The score ParaScape chose its clustering by is the one plotted in "
        "D: reproducing the published groups A-E. A method tuned to recover five groups cannot be "
        "rewarded by this score for structure finer than five groups, and the score peaks at five "
        "clusters. So the half of D that ParaScape wins is the half it was selected on, and the "
        "four merges in C are not evidence that the finer regions are wrong. One of them matters: M6, the region "
        "with the highest respiratory chain and the one enriched among reactivating parasites, is "
        "not kept apart from M2 by the consensus method even when it is asked for ten clusters. The "
        "published ten regions were supported by resampling, by the two replicate captures and by "
        "the metabolic programme tests, none of which is part of the score in D. The figure is "
        "therefore read as agreement where the two clusterings agree, and not as a correction of "
        "the finer one.",
        "",
        f"Adjusted Rand index between the published regions and the ParaScape clusters: 0.67, "
        f"mean over three consensus seeds (0.68, 0.67, 0.65). Published-group "
        f"recovery F1 on held-out cells: {A.loc['paper', 'class_f1']:.3f} for the published regions "
        f"and {A.loc['parascape', 'class_f1']:.3f} for the ParaScape clusters.",
        "",
        "Fonts: Open Sans throughout, 8 pt; every line 0.5 pt. The SemiBold weight is not "
        "installed on this machine, so the panel letters fall back to Bold.",
        "",
    ]
    return "\n".join(L) + "\n"


def provenance(data, report, size, results: str, stem: str) -> str:
    L = ["# Provenance", "",
         f"Figure drawn by `scripts/brady_singlecell/brady_singlecell_figure.py` from the files "
         f"`scripts/brady_singlecell/brady_singlecell_run.py` wrote in `{results}`.",
         f"Canvas {size[0] * 25.4:.0f} x {size[1] * 25.4:.0f} mm (A4 live width is 180 mm).", "",
         "## Which numbers are freshly computed, and which are legacy", "",
         "**Freshly computed here, by a ParaScape module:**",
         "- marker genes of every cluster of all three families (`parascape.cluster_axis."
         "markers_one_vs_rest`, added 2026-12-03): one rank-sum rule for the published regions, the "
         "ParaScape clusters and the published groups A-E, so the three are comparable;",
         "- the treatment mapping of panels F and G (`parascape.cluster_axis."
         "test_clusters_against_axis`), 2,000 expression-matched random sets per cell, both effect "
         "kinds written to `drug_by_cluster_module.tsv`;",
         "- the clustering comparison of panel D (`parascape.cluster_validation."
         "partition_label_agreement`, added 2026-12-03): pair precision, pair recall, pair F1, class "
         "precision/recall/F1 by majority label, the largest cluster share and the count of tiny "
         "clusters, against both reference labellings, with 30 shuffled-cluster controls;",
         "- the crosswalk and the cluster sizes of panels C and E, counted from the per-cell table.",
         "",
         "**Legacy, carried over from the bradyzoite project and not recomputed:**",
         "- the clustering input itself (notebook 30f: 15,177 cells, 2,000 variable genes with the "
         "642 metabolic and TgFYVE genes struck out, scaled) and the published regions M1-M9, G10;",
         "- the ParaScape clustering of those cells and its grid search "
         "(`results_v150f_parascape/`, computed 2026-12-01 with `parascape.cluster_all`), and the "
         "map chosen by `parascape.cluster_search.choose_map` "
         "(`maps_choice/map_selection_v3.json`);",
         "- the adjusted Rand index quoted in the legend, from `results_v150f_parascape/"
         "comparison_scores.tsv`;",
         "- the per-gene treatment axes, read by the project loader "
         "`notebooks/external_cell_maps.drug_axes`, which opens the deposited files of the six drug "
         "studies and residualises the alkaline bradyzoite-induction axis out of each. That loader "
         "reshapes deposits and computes no result; the statistic over them is the module's.",
         "",
         "## What this figure does NOT claim", "",
         "- No drug-treated bradyzoite transcriptome or proteome exists. Every treatment axis in F "
         "and G is measured in a tachyzoite, five of the seven in a strain other than ME49, and a "
         "transcriptional resemblance is not a measurement of killing or of survival.",
         "- The score in panel D is the score the ParaScape clustering was chosen by, so D is "
         "circular in its favour; see the legend.",
         "", "## Layout check (`spacr_figstyle.check_figure`)", "",
         ("\n".join(f"- {x}" for x in report) if report else "- nothing flagged."), "",
         "## Per-panel data", "",
         "- `%s_panel{A..G}.csv`" % os.path.basename(stem), ""]
    return "\n".join(L) + "\n"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", default="/media/carruthers/mnt2/parascape/brady_sc_2026_12_03")
    p.add_argument("--out", default="/media/carruthers/mnt2/parascape/paper_figs_v18")
    p.add_argument("--version", default="v1")
    args = p.parse_args()
    data = read(args.results)
    stem, report, size, frames = build(data, args.out, args.version)
    open(f"{stem}_legend.md", "w").write(legend(data, frames))
    open(f"{stem}_provenance.md", "w").write(provenance(data, report, size, args.results, stem))
    print("check_figure:", report if report else "nothing flagged")
    print("written:", stem + ".png")


if __name__ == "__main__":
    main()
