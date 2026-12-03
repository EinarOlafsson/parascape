"""Paper figures 3 and 4 (inference), version 17 (Einar, 2026-12-03).

Version 17 changes, on Einar's reading of version 16:
  - every heatmap already in these figures now has CIRCLE cells (the dot-plot convention): colour carries
    the value as before, circle area carries how much data backs that cell (measurements behind a
    gene x data-type cell, genes behind a cluster x set cell). Drawn by `parascape.figstyle.circle_heatmap`,
    the one implementation this paper's figures share with figure 7. Its three states are kept here:
    a cell that could not be read at all is NaN, drawn as a thin mark and no circle; a cell that was read
    and came to nothing is a full-size pale circle; a strong value is a dark circle. For the confidence
    heatmaps "could not be read" means the data type measured nothing for that gene, which is 35 % of
    genes for protein abundance. Each figure carries a size key beside its colour bar.
  - no box plots: a group of more than 20 values is a violin with its median as a short black line, and a
    group of 20 or fewer is a bar with every point on it (house rule).


Figure 3: new biology visible only by merging data. A call is "integration-only" when ParaScape (all data)
gives it a calibrated confidence >= 0.8 while a model trained on any single data type gives the same value
< 0.5. Findings are shown as clusters of known biology holding proposed new members (clustering and label
model agree), each as a network with the confidence of every data type alone and combined.
Figure 4: metabolism (A-D) and host-facing (E-H), each ending on such a network.

Plots only: every number comes from fig34_compute.py (paper_figs_v16/data), i.e. from ParaScape package
functions (cluster_all, methods.label_transfer, label_predictions, inference_findings, cluster_evidence).

    python -I fig34_v17.py [--out DIR] [--tag SUFFIX]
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
import fig34 as F15  # noqa: E402
import fig_house_v18 as HS  # noqa: E402
from fig_house_v18 import letter, tilt  # noqa: E402
from parascape import figstyle as FS  # noqa: E402
from parascape import inference_findings as IF  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v16"
#: the rebuilt host-facing label (nightly a3510bea); its numbers are READ, never recomputed here
HOSTFACING = "/media/carruthers/mnt2/parascape/hostfacing_2026_12_03/figure_4_host_facing_numbers.csv"
DATA = os.path.join(OUT, "data")
F15.DATA, F15.OUT = DATA, OUT
V4, V5, sfs = F15.V4, F15.V5, F15.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

GREY, PARA, NAVY, TEAL, LBLUE, LIGHT = F15.GREY, F15.PARA, F15.NAVY, F15.TEAL, F15.LBLUE, F15.LIGHT
KIND, KIND_COL = F15.KIND, F15.KIND_COL
TYPES = ["RNA-seq", "ribosome profiling", "protein abundance", "modifications", "interaction partners",
         "sequence and structure", "conservation"]
TYPE_SHORT = {"RNA-seq": "RNA", "ribosome profiling": "Ribo", "protein abundance": "Prot", "modifications": "PTM",
              "interaction partners": "Int", "sequence and structure": "Seq", "conservation": "Cons", "all": "All"}
KIND_SHORT = {"compartment": "Comp", "complex": "Cplx", "pathway": "Path", "interaction module": "STRING",
              "enzyme class": "EC", "host-facing": "Host"}
CMAP = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#78AED2", NAVY])
SET_SHORT = {"Aminoacyl-tRNA biosynthesis": "aa-tRNA", "Propanoate metabolism": "Propan.",
             "Pentose phosphate pathway": "PPP", "TCA cycle": "TCA", "Carbon fixation by Calvin cycle": "Calvin",
             "Pyruvate metabolism": "Pyruv.", "Pyrimidine metabolism": "Pyrim.", "Purine metabolism": "Purine",
             "Fructose and mannose metabolism": "Fru/Man", "Oxidative phosphorylation": "OXPHOS",
             "ligases": "EC 6", "oxidoreductases": "EC 1", "lyases": "EC 4", "isomerases": "EC 5",
             "transferases": "EC 2", "hydrolases": "EC 3"}


def read():
    D = F15.read()
    D["groups"] = pd.read_csv(os.path.join(DATA, "proposal_groups.csv"))
    D["edges"] = pd.read_csv(os.path.join(DATA, "proposal_edges.csv.gz"))
    D["tc"] = pd.read_csv(os.path.join(DATA, "type_confidence.csv.gz"), low_memory=False)
    D["tm"] = pd.read_csv(os.path.join(DATA, "type_measurements.csv.gz")).set_index("gene_id")
    return D


def short_gene(g):
    return str(g).replace("TGME49_", "")


MAG, AMBER = F15.MAG, F15.AMBER
NOV_COL = {"new": TEAL, "supported": LBLUE, "questioned": AMBER, "validated": GREY, "likely wrong": MAG}
#: Einar's names for the five classes a call can take against the ToxoDB annotation (round 7, 2026-12-03)
NOV_SHORT = {"new": "new", "supported": "supported", "questioned": "conflicting",
             "validated": "validated", "likely wrong": "incorrect"}
NOV_ORDER = ["validated", "likely wrong", "supported", "questioned", "new"]


def novelty_of(D, label):
    c = D["calls"][D["calls"]["label"] == label]
    return dict(zip(c["gene_id"], c["verdict"]))


def group_network(ax, D, gid, max_known=30, fade=False, node_s=(12, 30), lw=(0.4, 0.8)):
    """Known members (navy) and proposed members (coloured by the same classes as panel B) of a group; grey
    lines join each gene to its closest group members in the integrated profile, black lines are measured
    pairs.

    `fade`: a dense network is not fixed by shrinking it (round 7). Everything is faded progressively with
    its distance from the centre of the layout, so the informative middle reads while the periphery stays
    visible as context, in the same footprint."""
    import networkx as nx
    g = D["groups"].set_index("group").loc[gid]
    known = str(g["known_genes"]).split(";")
    prop = str(g["proposed_genes"]).split(";")
    nov = novelty_of(D, g["label"])
    E = D["edges"][D["edges"]["group"] == gid]
    if len(known) > max_known:
        near = E[E["a"].isin(prop) | E["b"].isin(prop)]
        keep = list(dict.fromkeys([x for x in pd.concat([near["a"], near["b"]]) if x in set(known)]))
        known = (keep + [k for k in known if k not in set(keep)])[:max_known]
    nodes = set(known) | set(prop)
    E = E[E["a"].isin(nodes) & E["b"].isin(nodes)]
    G = nx.Graph()
    G.add_nodes_from(sorted(nodes))
    for _, e in E.iterrows():
        G.add_edge(e["a"], e["b"], w=max(e["weight"], 0.05))
    pos = nx.spring_layout(G, weight="w", seed=1, k=1.6 / np.sqrt(max(len(nodes), 1)))
    P = np.array(list(pos.values()))
    mid = P.mean(axis=0)
    far = {n: float(np.hypot(*(np.asarray(p) - mid))) for n, p in pos.items()}
    rmax = max(far.values()) or 1.0

    def a_of(n, floor=0.18, top=1.0):
        return top - (top - floor) * (far[n] / rmax) ** 1.3 if fade else (top if top < 1 else 0.9)
    for _, e in E[E["kind"] == "profile"].iterrows():
        al = min(a_of(e["a"], 0.10, 0.65), a_of(e["b"], 0.10, 0.65)) if fade else sfs.ALPHA
        ax.plot(*zip(pos[e["a"]], pos[e["b"]]), color=GREY, lw=lw[0], alpha=al, zorder=1)
    for _, e in E[E["kind"] != "profile"].iterrows():
        al = min(a_of(e["a"], 0.15, 1.0), a_of(e["b"], 0.15, 1.0)) if fade else 1.0
        ax.plot(*zip(pos[e["a"]], pos[e["b"]]), color="black", lw=lw[1], alpha=al, zorder=2)
    for n in known:
        ax.scatter(*pos[n], s=node_s[0], color=NAVY, alpha=a_of(n) if fade else sfs.ALPHA, lw=0, zorder=3)
    for n in prop:
        ax.scatter(*pos[n], s=node_s[1], color=NOV_COL.get(nov.get(n), TEAL),
                   alpha=a_of(n) if fade else 0.9, lw=0, zorder=4)
    xs = np.array([p[0] for p in pos.values()])
    ys = np.array([p[1] for p in pos.values()])
    px, py = (xs.max() - xs.min()) * 0.08 + 1e-3, (ys.max() - ys.min()) * 0.08 + 1e-3
    ax.set_xlim(xs.min() - px, xs.max() + px)
    ax.set_ylim(ys.min() - py, ys.max() + py)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    return known, prop, g


#: the measurements behind the fullest cell of a gene x data-type heatmap. Every confidence heatmap of
#: figures 3 and 4 is drawn on this one support scale, so a circle means the same in all of them.
TM_MAX = 1600
#: how circle area follows the support. The support of a confidence cell runs from 1 modification value to
#: 1,147 RNA-seq values, three decades, and the package default "sqrt" puts 1, 10 and 100 measurements
#: within a tenth of a cell of each other, so the PTM, interaction and conservation rows all collapse to the
#: smallest circle. "log" spreads the same four decades evenly. Figure 7 reads tens of members and does not
#: need it; if one default is chosen for the paper, this is the figure that argues for "log".
TM_AREA = "log"
#: the size key of every confidence heatmap, in measurements
TM_KEY = (1, 10, 100, 1000)
HEAT_CELL = 0.165


def circle_axes(fig, left, bottom, ncols, nrows, cell):
    """`figstyle.circle_heatmap_axes`, registered so `check_figure` still tests the square cells."""
    ax = FS.circle_heatmap_axes(fig, left, bottom, ncols, nrows, cell_in=cell)
    ax._fs_n, ax._fs_kind, ax._fs_cells = None, "heatmap", (ncols, nrows)
    fig._fs_axes.append(ax)
    return ax


def size_key(fig, left, bottom, width, height, scale, title, **kw):
    """`figstyle.circle_size_key` on its own axes, beside a colour bar."""
    ax = fig.add_axes(sfs._rect(fig, left, bottom, width, height))
    # set_axis_off() stops the ticks being DRAWN but leaves their Text objects, which check_figure then
    # measures as phantom labels; clear them so the key really has no axis
    ax.set_xticks([])
    ax.set_yticks([])
    FS.circle_size_key(ax, scale, title=title, **kw)
    ax._fs_n, ax._fs_kind = None, "other"
    fig._fs_axes.append(ax)
    return ax


def type_heat(ax, D, label, genes, cell=HEAT_CELL):
    """Calibrated confidence in the proposed value for each gene (columns), with each data type alone and
    with all data (rows); one colour scale, 0-1.

    Each cell is a circle whose area carries how many values that data type actually measured for that gene
    (`inference_findings.type_measurements`). A data type that measured nothing for the gene could not be
    read at all, so its confidence is not a result: the cell is NOT TESTED (a thin mark, no circle), not a
    pale circle. A type that was measured and gives a low confidence keeps its full-size circle."""
    tc = D["tc"][D["tc"]["label"] == label].set_index("gene_id").reindex(genes)
    cols = [f"conf {t}" for t in TYPES]
    M = np.c_[tc[cols].to_numpy(float), tc["conf_all"].to_numpy(float)].T
    tm = D["tm"].reindex(genes)
    S = np.c_[tm[list(TYPES)].to_numpy(float), tm["all"].to_numpy(float)].T
    S = np.where(np.isfinite(S), S, 0.0)
    V = np.where(S > 0, M, np.nan)                      # measured nothing -> not tested, never a pale circle
    scale = FS.circle_heatmap(ax, V, S, CMAP, Normalize(0, 1), cell_in=cell, area=TM_AREA,
                              support_max=TM_MAX)
    ax.axhline(len(TYPES) - 0.5, color=GREY, lw=0.5, alpha=sfs.ALPHA, zorder=1)
    ax.set_yticklabels([TYPE_SHORT[t] for t in TYPES] + ["All"])
    ax.set_xticklabels([short_gene(g) for g in genes], rotation=90)
    ax._fs_scale = scale
    return pd.DataFrame(M.T, index=genes, columns=[TYPE_SHORT[t] for t in TYPES] + ["All"])


#: three supports keep a size key short enough to sit under its own colour bar
HEAT_KEY = (1, 100, 1000)


def heat_legend(fig, left, bottom, height, scale, bar_w=0.07, key_w=0.62, key_h=0.50, gap=0.36):
    """A heatmap's OWN legend, aligned with it (round 8, 2026-12-03): the colour bar shares the matrix
    top and bottom edges, and the size key sits directly beneath it, flush with its left edge."""
    colourbar(fig, (left, bottom, bar_w, height))
    # the "not tested" mark is explained once, in the figure's own legend line, so every key can be short
    size_key(fig, left, bottom - gap - key_h, key_w, key_h, scale, "Measurements", supports=HEAT_KEY,
             untested_mark=None)


def heat_legend_below(fig, left, bottom, width, scale, bar_h=0.07, key_h=0.54, gap=0.10):
    """The same legend where there is no room to the right of the matrix: a horizontal colour bar of the
    matrix's own WIDTH directly below it, with the size key beneath that."""
    import matplotlib
    cax = fig.add_axes(sfs._rect(fig, left, bottom, width, bar_h))
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=Normalize(0, 1), cmap=CMAP), cax=cax,
                      orientation="horizontal")
    cb.set_ticks([0, 0.5, 0.8, 1])
    cb.set_ticklabels(["0", "0.5", "0.8", "1"])
    cb.outline.set_linewidth(sfs.LINE_PT)
    cb.ax.tick_params(length=2, width=sfs.LINE_PT, pad=1.0)
    cb.set_label("Confidence", labelpad=2)
    cax._fs_n, cax._fs_kind = None, "other"
    fig._fs_axes.append(cax)
    size_key(fig, left, bottom - 0.46 - gap - key_h, 0.62, key_h, scale, "Measurements",
             supports=HEAT_KEY, untested_mark=None)
    return cb


def colourbar(fig, rect):
    cb = V5.colourbar(fig, rect, CMAP, Normalize(0, 1), [0, 0.5, 0.8, 1], ["0", "0.5", "0.8", "1"], "Confidence")
    cb.ax.yaxis.set_label_position("right")
    return cb


def group_title(D, g):
    m = re.match(r"module \d+ \(hub TGME49_\d+: (.*)\)", str(g["value"]))
    v = f"STRING module: {m.group(1).replace(' protein, putative', '')}" if m else \
        F15.short_value(g["label"], g["value"], D["gname"]).replace(" in eukaryotes", "")
    v = v.replace("mitochondrion", "mito.").replace("ribosomal subunit", "ribosome")
    v = v.replace("mitochondrial", "mito.").replace(" protein, putative", "")
    return v if len(v) <= 34 else v[:32] + "…"


def novelty_bars(ax, D, kinds, mask=None):
    """Composition of confident calls on unlabelled genes by novelty class, per label kind (100 % stacked)."""
    C = D["calls"]
    C = C[C["new_call"] & (mask if mask is not None else True)].copy()
    C["kind"] = C["label"].map(KIND)
    T = C.groupby(["kind", "verdict"]).size().unstack(fill_value=0).reindex(index=kinds, columns=NOV_ORDER,
                                                                             fill_value=0)
    P = 100 * T.div(T.sum(axis=1).clip(lower=1), axis=0)
    bot = np.zeros(len(T))
    for c in NOV_ORDER:
        ax.bar(range(len(T)), P[c], sfs.BAR_FRAC, bottom=bot, color=NOV_COL[c], alpha=sfs.ALPHA, lw=0)
        bot += P[c].to_numpy()
    ax.set_xticks(range(len(T)))
    ax.set_xticklabels([KIND_SHORT[k] for k in T.index])
    ax.set_ylim(0, 100)
    return T


# =============================================================================================== figure 3
#: every label class that holds new calls, with a short name (<= 6 characters, round 7)
LABELS8 = [("hyperLOPIT niche", "LOPIT"), ("compartment (papers)", "Comp"),
           ("complex (CORUM human, copied by orthology)", "Cplx"),
           ("KEGG pathway (copied by orthology)", "Path"),
           ("interaction module (STRING, measured in Toxoplasma)", "STR-Tg"),
           ("interaction module (STRING, copied by orthology)", "STR-or"),
           ("enzymatic function (EC class)", "EC"), ("host-facing (papers)", "Host")]
#: how many single data types reach the called value on their own
DEP_BINS = [(-1, 0, "0"), (0, 1, "1"), (1, 2, "2"), (2, 4, "3-4"), (4, 99, ">4")]
DEP_COL = [NAVY, PARA, LBLUE, TEAL, AMBER]


def figure3(nums):
    import parascape.inference_findings as IF
    D = read()
    C = D["calls"]
    newc = C[C["new_call"]].copy()
    labs = [l for l, _s in LABELS8 if (newc["label"] == l).any()]
    short = dict(LABELS8)
    W = 7.5
    hB, labh, legh = 1.15, 0.45, 0.56
    nN, cellh = 1.30, 0.150
    block = nN + 0.88
    H = 0.22 + hB + labh + legh + 0.34 + 2 * block + 0.32
    fig = sfs.figure(W, H)
    t = H - 0.22
    legy = t - hB - labh - legh                      # top of the three legend lines
    gap = 0.78

    # ---- A how many data types reach each new call on its own
    tcols = [f"conf {x}" for x in TYPES]
    newc["types_reaching"] = IF.types_reaching(newc[tcols])
    ax = sfs.cond_axes(fig, 0.66, t - hB, len(labs), hB)
    T = pd.DataFrame({name: [((newc["label"] == l) &
                              (newc["types_reaching"] > lo) & (newc["types_reaching"] <= hi)).sum()
                             for l in labs] for lo, hi, name in DEP_BINS}, index=labs)
    P = 100 * T.div(T.sum(axis=1).clip(lower=1), axis=0)
    bot = np.zeros(len(labs))
    for (col, name) in zip(DEP_COL, [b[2] for b in DEP_BINS]):
        ax.bar(range(len(labs)), P[name], sfs.BAR_FRAC, bottom=bot, color=col, lw=0)
        bot += P[name].to_numpy()
    tilt(ax, [short[l] for l in labs])
    ax.set_ylim(0, 100)
    HS.ticks(ax, 0, 100, 5)
    ax.set_ylabel("New calls (%)", labelpad=2)
    ax.tick_params(axis="x", pad=4.0)
    letter(fig, 0.02, H - 0.02, "A")
    HS.legend_line(fig, 0.12, (legy + 0.38), list(zip(DEP_COL, [b[2] for b in DEP_BINS])),
                "Data types that reach the call alone:")
    nums["A"] = {"counts": T.to_dict("index"), "percent": P.round(1).to_dict("index")}

    # ---- B class of every new call against the ToxoDB annotation, as counts
    bx = 0.66 + len(labs) * sfs.SLOT_IN + gap
    axB = sfs.cond_axes(fig, bx, t - hB, len(labs), hB)
    T2 = (newc.groupby(["label", "verdict"]).size().unstack(fill_value=0)
          .reindex(index=labs, columns=NOV_ORDER, fill_value=0))
    bot = np.zeros(len(labs))
    for c in NOV_ORDER:
        axB.bar(range(len(labs)), T2[c], sfs.BAR_FRAC, bottom=bot, color=NOV_COL[c], lw=0)
        bot += T2[c].to_numpy()
    tilt(axB, [short[l] for l in labs])
    axB.set_ylim(0, 3000)
    HS.ticks(axB, 0, 3000)
    axB.set_ylabel("New calls (n)", labelpad=2)
    axB.tick_params(axis="x", pad=4.0)
    letter(fig, bx - 0.56, H - 0.02, "B")
    HS.legend_line(fig, 0.12, (legy + 0.19), [(NOV_COL[c], NOV_SHORT[c]) for c in NOV_ORDER[::-1]],
                "Call against the ToxoDB annotation:")
    nums["B"] = T2.to_dict("index")

    # ---- C how often a call contradicts an experimental annotation, against the held-out error
    cx = bx + len(labs) * sfs.SLOT_IN + gap
    axC = sfs.cond_axes(fig, cx, t - hB, len(labs), hB)
    HP = pd.read_csv(os.path.join(DATA, "held_out_precision_by_label.csv"))
    rows = []
    for i, l in enumerate(labs):
        sub = C[(C["label"] == l) & C["new_call"]]
        w = int((sub["verdict"] == "likely wrong").sum())
        v = int((sub["verdict"] == "validated").sum())
        p, lo, hi = IF.rate_with_ci(w, w + v)
        axC.bar(i, 100 * p, sfs.BAR_FRAC, color=MAG, lw=0)
        axC.plot([i, i], [100 * lo, 100 * hi], color="black", lw=0.5, solid_capstyle="butt")
        h = HP[(HP["label"] == l) & (HP["band"] == "0.8-1.0")]
        ref = 100 * (1 - float(h["precision"].iloc[0])) if len(h) else np.nan
        if np.isfinite(ref):
            axC.plot([i - sfs.BAR_FRAC / 2, i + sfs.BAR_FRAC / 2], [ref, ref], color=GREY, lw=1.2,
                     solid_capstyle="butt", zorder=4)
        rows.append({"label": l, "incorrect": w, "validated": v, "error_pct": round(100 * p, 1),
                     "ci_lo_pct": round(100 * lo, 1), "ci_hi_pct": round(100 * hi, 1),
                     "held_out_error_pct": round(ref, 1) if np.isfinite(ref) else None})
    tilt(axC, [short[l] for l in labs])
    axC.set_ylim(0, 40)
    HS.ticks(axC, 0, 40, 5)
    axC.set_ylabel("Error (%)", labelpad=2)
    axC.tick_params(axis="x", pad=4.0)
    letter(fig, cx - 0.56, H - 0.02, "C")
    HS.legend_line(fig, 0.12, legy,
                [(MAG, "contradicts an experimental annotation, 95 % interval"),
                 (GREY, "same model on held-out known genes (ref.)")], "Error:")
    nums["C"] = rows

    # ---- D-G integration-only groups
    G = D["groups"]
    g3 = IF.pick_groups(G[G["scope"] == "new|integration_only"], n=3, min_enrichment=5,
                        by="proposed_poorly_annotated")
    g2 = IF.pick_groups(G[(G["scope"] == "supported|integration_only") & ~G["label"].isin(g3["label"])], n=1,
                        min_enrichment=5, by="proposed_poorly_annotated")
    picks = list(g3["group"]) + list(g2["group"])
    t2 = legy - 0.34
    nums["findings"] = []
    for i, gid in enumerate(picks[:4]):
        col, rw = i % 2, i // 2
        x0 = 0.32 + col * 3.53
        y0 = t2 - rw * block
        axN = sfs.free_axes(fig, x0, y0 - nN, nN, nN, kind="other")
        known, prop, g = group_network(axN, D, gid)
        axN.set_title(group_title(D, g), fontsize=sfs.FONT_PT, pad=1, loc="left")
        genes = prop[:9]
        hx0 = x0 + nN + 0.40
        axH = circle_axes(fig, hx0, y0 - cellh * 8, len(genes), 8, cellh)
        M = type_heat(axH, D, g["label"], genes, cellh)
        heat_legend(fig, hx0 + len(genes) * cellh + 0.10, y0 - cellh * 8, cellh * 8, axH._fs_scale)
        letter(fig, x0 - 0.26, y0 + 0.22, "DEFG"[i])
        calls = C[(C["label"] == g["label"]) & C["gene_id"].isin(prop)].set_index("gene_id")
        nums["findings"].append({
            "panel": "DEFG"[i], "scope": g.get("scope", ""), "label": g["label"], "value": g["value"],
            "cluster": int(g["cluster"]), "known_in_cluster": int(g["known"]), "proposed": int(g["proposed"]),
            "enrichment": round(float(g["enrichment"]), 2),
            "genes": [{"gene": p, "toxodb_product": calls.loc[p, "toxodb_product"] if p in calls.index else None,
                       "verdict": calls.loc[p, "verdict"] if p in calls.index else None,
                       "conf_all": round(float(M.loc[p, "All"]), 3) if p in M.index else None,
                       "best_single": round(float(M.loc[p].drop("All").max()), 3) if p in M.index else None}
                      for p in prop]})
    HS.legend_line(fig, 0.12, 0.10,
                [(NAVY, "known")] + [(NOV_COL[c], NOV_SHORT[c]) for c in ("new", "supported", "validated")] +
                [(GREY, "- closest in profile"), ("black", "- crosslink/STRING"),
                 ("black", "\u00d7 not tested")], "Networks, proposed members:")
    return fig


# =============================================================================================== figure 4
def figure4(nums):
    import parascape.inference_findings as IF
    D = read()
    C, allc, G = D["calls"], D["all"], D["groups"]
    W = 7.5
    hB, labh, legh = 1.15, 0.52, 0.20
    nN, cellh = 1.30, 0.150
    row2n = 1.65
    H = (0.22 + hB + labh + legh + 0.34 + max(row2n, hB + labh + 0.30) + 0.34
         + 8 * cellh + 0.58 + 0.52)
    fig = sfs.figure(W, H)
    t = H - 0.22

    # ---- A every metabolic set: its members in its best cluster, against its OWN shuffled clusters
    S = pd.read_csv(os.path.join(DATA, "metabolic_set_best_share.csv"))
    S["kind"] = S["set"].str.split("|").str[0]
    S["value"] = S["set"].str.split("|", n=1).str[1]
    S["category"] = [IF.kegg_category(v) if k == "pathway" else "metabolism" for k, v in zip(S["kind"], S["value"])]
    Sm = S[S["category"] == "metabolism"].copy().sort_values(["kind", "observed"], ascending=[False, False])
    Sm["coherent"] = Sm["observed"] > Sm["random_hi"]
    names = [SET_SHORT.get(F15.set_name(x), F15.set_name(x)) for x in Sm["set"]]
    axA = sfs.cond_axes(fig, 0.72, t - hB, len(Sm), hB)
    for i, (_, r) in enumerate(Sm.iterrows()):
        axA.bar(i, r["observed"], sfs.BAR_FRAC, color=PARA if r["coherent"] else LBLUE, lw=0)
        axA.plot([i - sfs.BAR_FRAC / 2, i + sfs.BAR_FRAC / 2], [r["random_mean"]] * 2, color=GREY, lw=1.2,
                 solid_capstyle="butt", zorder=4)
        axA.plot([i, i], [r["random_lo"], r["random_hi"]], color=GREY, lw=0.5, solid_capstyle="butt", zorder=3)
    tilt(axA, names)
    axA.tick_params(axis="x", pad=4.0)
    axA.set_ylim(0, 1.0)
    HS.ticks(axA, 0, 1.0, 5)
    axA.set_ylabel("Members in best\ncluster (fraction)", labelpad=2)
    axA.yaxis.set_label_coords(-0.09, 0.5)
    letter(fig, 0.02, H - 0.02, "A")
    legy = t - hB - labh - legh
    HS.legend_line(fig, 0.12, (legy + 0.02),
                [(PARA, "above its own shuffle"), (LBLUE, "not above it"),
                 (GREY, "shuffled clusters, mean and 95 % range (ref.)")], "Known metabolic set:")
    nums["A"] = Sm[["set", "members", "observed", "random_mean", "random_lo", "random_hi", "coherent"]] \
        .round(3).to_dict("records")

    # ---- B-C the strongest metabolic cluster and the confidence behind its proposed members
    Gm = G[(G["scope"] == "all|confident") & G["label"].isin(F15.METAB_LABELS)].copy()
    Gm["cat"] = [IF.kegg_category(v) if "KEGG" in l else "metabolism" for l, v in zip(Gm["label"], Gm["value"])]
    Gk = Gm[(Gm["cat"] == "metabolism") & Gm["label"].str.contains("KEGG")]
    gm = (IF.pick_groups(Gk, n=1, min_enrichment=2) if len(Gk) else
          IF.pick_groups(Gm[Gm["cat"] == "metabolism"], n=1)).iloc[0]
    bx = 0.72 + len(Sm) * sfs.SLOT_IN + 0.42
    axB = sfs.free_axes(fig, bx, t - hB - 0.12, nN, nN, kind="other")
    known, prop, g = group_network(axB, D, gm["group"])
    axB.set_title(SET_SHORT.get(str(g["value"]).split(" (tgo")[0], group_title(D, g)) + " cluster",
                  fontsize=sfs.FONT_PT, pad=1, loc="left")
    letter(fig, bx - 0.20, H - 0.02, "B")
    genes = prop[:10]
    cx = bx + nN + 0.42
    axC = circle_axes(fig, cx, t - 8 * cellh - 0.12, len(genes), 8, cellh)
    MC = type_heat(axC, D, g["label"], genes, cellh)
    heat_legend_below(fig, cx, t - 8 * cellh - 0.12 - 0.62, len(genes) * cellh, axC._fs_scale)
    letter(fig, cx - 0.24, H - 0.02, "C")
    nov = novelty_of(D, g["label"])
    calls = C[(C["label"] == g["label"]) & C["gene_id"].isin(prop)]
    nums["B"] = {"group": gm["group"], "value": g["value"], "cluster": int(g["cluster"]), "known": int(g["known"]),
                 "proposed": int(g["proposed"]), "enrichment": round(float(g["enrichment"]), 2),
                 "proposed_by_verdict": pd.Series([nov.get(p) for p in prop]).value_counts().to_dict(),
                 "integration_only": int(calls["integration_only"].sum()),
                 "genes": calls[["gene_id", "toxodb_product", "verdict", "conf_all", "best_single"]].round(3)
                 .to_dict("records")}
    nums["C"] = MC.round(3).to_dict("index")

    # ---- D how well the host-facing score recovers known host-facing proteins, on the rebuilt label
    t2 = legy - 0.34
    HF = pd.read_csv(HOSTFACING).query("section == 'prediction'")
    HF = HF.pivot(index="variant", columns="name", values="value").astype(float)
    variants = [("union", "union"), ("secretory", "secret.")]
    axD = sfs.cond_axes(fig, 0.80, t2 - hB, len(variants), hB)
    for i_, (v, _short) in enumerate(variants):
        axD.bar(i_, HF.loc[v, "average_precision"], sfs.BAR_FRAC, color=PARA, lw=0)
        axD.plot([i_ - sfs.BAR_FRAC / 2, i_ + sfs.BAR_FRAC / 2], [HF.loc[v, "chance_rate"]] * 2,
                 color=GREY, lw=1.2, solid_capstyle="butt", zorder=4)
    tilt(axD, [s_ for _v, s_ in variants])
    axD.tick_params(axis="x", pad=4.0)
    axD.set_ylim(0, 1.0)
    HS.ticks(axD, 0, 1.0, 5)
    axD.set_ylabel("Area under precision-\nrecall curve", labelpad=2)
    letter(fig, 0.02, t2 + 0.20, "D")
    nums["D"] = {v: {k: float(HF.loc[v, k]) for k in HF.columns} for v, _s in variants}

    # ---- E signs of a host-facing protein
    R = pd.read_csv(os.path.join(DATA, "host_evidence_rates.csv"))
    flags = ["signal peptide", "TEXEL motif"]
    FLAG_SHORT = {"signal peptide": "SP", "TEXEL motif": "TEXEL"}
    grp = [("random genes", GREY), ("known host-facing", NAVY), ("new candidates", TEAL)]
    ex = 0.80 + 2 * sfs.SLOT_IN + 0.95
    axE = sfs.cond_axes(fig, ex, t2 - hB, 3 * len(flags), hB)
    for i, f in enumerate(flags):
        for j, (gname, col) in enumerate(grp):
            r = R[(R["flag"] == f) & (R["group"] == gname)].iloc[0]
            axE.bar(3 * i + j, 100 * r["share"], sfs.BAR_FRAC, color=col, lw=0)
            axE.plot([3 * i + j] * 2, [100 * r["lo"], 100 * r["hi"]], color="black", lw=0.5,
                     solid_capstyle="butt")
    tilt(axE, [FLAG_SHORT[f] if j == 1 else "" for f in flags for j in range(3)])
    axE.tick_params(axis="x", pad=4.0)
    axE.set_ylim(0, 100)
    HS.ticks(axE, 0, 100, 5)
    axE.set_ylabel("Genes (%)", labelpad=2)
    letter(fig, ex - 0.56, t2 + 0.20, "E")
    HS.legend_line(fig, (ex - 0.10), (t2 - hB - labh - 0.14),
                [(c, gname + (" (ref.)" if gname == "random genes" else "")) for gname, c in grp], "")
    nums["E"] = R[R["flag"].isin(flags)].round(3).to_dict("records")

    # ---- F the host-facing cluster, faded with distance from its centre
    Gh = G[(G["scope"] == "all|confident") & (G["label"] == "host-facing (papers)")]
    gh = IF.pick_groups(Gh, n=1).iloc[0]
    fx = ex + 3 * len(flags) * sfs.SLOT_IN + 0.85
    axF = sfs.free_axes(fig, fx, t2 - row2n, row2n, row2n, kind="other")
    known, prop, g2 = group_network(axF, D, gh["group"], max_known=40, fade=True,
                                    node_s=(7, 18), lw=(0.3, 0.6))
    axF.set_title("host-facing cluster", fontsize=sfs.FONT_PT, pad=1, loc="left")
    letter(fig, fx - 0.20, t2 + 0.20, "F")

    # ---- G confidence for the proposed members of F
    t3 = t2 - max(row2n, hB + labh + 0.30) - 0.34
    ch = C[(C["label"] == "host-facing (papers)") & C["gene_id"].isin(prop)].set_index("gene_id")
    ch = ch.assign(_n=(ch["verdict"] != "new").astype(int)).sort_values(["_n", "confidence"],
                                                                       ascending=[True, False])
    order = list(ch.index)[:22]
    axG = circle_axes(fig, 0.66, t3 - 8 * cellh, len(order), 8, cellh)
    MG = type_heat(axG, D, "host-facing (papers)", order, cellh)
    for tl, gname in zip(axG.get_xticklabels(), order):
        tl.set_color({"new": "black"}.get(ch.loc[gname, "verdict"], GREY))
    letter(fig, 0.02, t3 + 0.20, "G")
    heat_legend(fig, 0.66 + len(order) * cellh + 0.10, t3 - 8 * cellh, cellh * 8, axG._fs_scale)
    he = pd.read_csv(os.path.join(DATA, "host_evidence.csv")).set_index("gene_id")
    nov = novelty_of(D, "host-facing (papers)")
    nums["F"] = {"group": gh["group"], "cluster": int(g2["cluster"]), "known": int(g2["known"]),
                 "proposed": int(g2["proposed"]), "enrichment": round(float(g2["enrichment"]), 2),
                 "proposed_by_verdict": pd.Series([nov.get(p) for p in prop]).value_counts().to_dict(),
                 "proposed_new_with_signal_peptide": int(he.reindex(
                     [p for p in prop if nov.get(p) == "new"])["signal_peptide"].astype(bool).sum()),
                 "proposed_new": int(sum(nov.get(p) == "new" for p in prop))}
    nums["G"] = MG.round(3).to_dict("index")
    HS.legend_line(fig, 0.12, 0.10,
                [(NAVY, "known")] + [(NOV_COL[c], NOV_SHORT[c]) for c in
                                     ("new", "supported", "validated", "questioned")] +
                [(GREY, "- closest in profile"), ("black", "- crosslink"),
                 ("black", "\u00d7 not tested")], "Networks, proposed members:")
    return fig




#: certainty of each call (fig34_compute.py --stages certainty, data/call_certainty.csv), added to table S8
CERTAINTY_COLS = ["stacked_probability", "p_correct", "p_correct_lo", "p_correct_hi", "p_correct_class", "p_value",
                  "q_value", "label_members", "label_share_genome", "label_information_bits", "label_chance_rate",
                  "certainty"]


def with_certainty(S, data=None):
    """Table S8 rows with the certainty columns appended (unchanged when the certainty stage has not run)."""
    path = os.path.join(data or DATA, "call_certainty.csv")
    if not os.path.exists(path):
        return S
    cert = pd.read_csv(path, dtype={"predicted": str})
    S = S.drop(columns=[c for c in CERTAINTY_COLS if c in S.columns])
    M = S.merge(cert[["gene_id", "label", "predicted"] + CERTAINTY_COLS], on=["gene_id", "label", "predicted"],
                how="left")
    assert len(M) == len(S) and M["p_correct"].notna().all(), "a call of table S8 has no certainty"
    return M


#: certainty cutoffs the headline counts are recounted under (Einar 2026-12-02: the main figures count only
#: calls that survive the chance test; every call keeps its scores in table S8)
def certainty_cutoffs(S):
    return {"q < 0.05": S["q_value"] < 0.05,
            "q < 0.05 and probability of being right >= 0.8": (S["q_value"] < 0.05) & (S["p_correct"] >= 0.8),
            "q < 0.05 and certainty >= 0.8": (S["q_value"] < 0.05) & (S["certainty"] >= 0.8),
            "q < 0.05 and lower bound of the probability >= 0.5": (S["q_value"] < 0.05) & (S["p_correct_lo"] >= 0.5)}


def headline_counts(S, out):
    """Recount the figures' headline tallies under each certainty cutoff (inference_findings.headline_counts)
    and write them next to table S8, as CSV and JSON, for the figure scripts to read."""
    T = IF.headline_counts(S, certainty_cutoffs(S))
    T.to_csv(os.path.join(out, "headline_counts_by_certainty.csv"), index=False)
    A = T[T["label"] == "all"]
    j = {c: {t: (int(g["calls"].iloc[0]) if t in ("calls", "integration_only", "independent_support")
                 else dict(zip(g["value"], g["calls"].astype(int))))
             for t, g in d.groupby("tally")} for c, d in A.groupby("cutoff")}
    json.dump(j, open(os.path.join(out, "headline_counts_by_certainty.json"), "w"), indent=1)
    return T


def figureS_metab(nums):
    """Supplement: which cluster each metabolic set's members fall into. This was figure 4A up to v17; it
    is a LARGE matrix, so it keeps the classical filled-square cells (round 7), and it is in the supplement
    because the main figure answers the same question in one row of bars (figure 4A of v18)."""
    import parascape.inference_findings as IF
    D = read()
    allc, Gn, names = D["all"], D["genes"], D["names"]["unique_name"].to_dict()
    S = pd.read_csv(os.path.join(DATA, "metabolic_set_best_share.csv"))
    S["kind"] = S["set"].str.split("|").str[0]
    S["value"] = S["set"].str.split("|", n=1).str[1]
    S["category"] = [IF.kegg_category(v) if k == "pathway" else "metabolism" for k, v in zip(S["kind"], S["value"])]
    Sm = S[S["category"] == "metabolism"].copy().sort_values(["kind", "observed"], ascending=[False, False])
    labs = {"pathway": "KEGG pathway (copied by orthology)", "EC": "enzymatic function (EC class)"}
    sets = list(Sm["set"])
    share, count = {}, {}
    for s_ in sets:
        kind, v = s_.split("|", 1)
        c = Gn.reindex(F15.members_of(allc, labs[kind], v))["cluster"]
        c = c[c >= 0]
        count[s_] = c.value_counts()
        share[s_] = c.value_counts() / max(len(c), 1)
    Mx = pd.DataFrame(share).fillna(0.0)
    Cx = pd.DataFrame(count).fillna(0.0)
    Mx = Mx.loc[sorted({int(Mx[s_].idxmax()) for s_ in sets})]
    Mx = Mx.loc[Mx.idxmax(axis=1).map({s_: i for i, s_ in enumerate(sets)}).sort_values().index]
    Cx = Cx.reindex(index=Mx.index, columns=Mx.columns).fillna(0.0)
    cell = 0.165
    W, H = 7.5, 0.22 + cell * len(Mx) + 0.62
    fig = sfs.figure(W, H)
    t = H - 0.22
    hx = 1.55
    ax = sfs.heatmap_axes(fig, hx, t - cell * len(Mx), len(sets), len(Mx), cell_in=cell)
    ax.imshow(Mx.to_numpy(float), cmap=CMAP, norm=Normalize(0, 0.6), aspect="auto",
              extent=(-0.5, len(sets) - 0.5, len(Mx) - 0.5, -0.5))
    ax.set_xticks(range(len(sets)))
    ax.set_xticklabels([SET_SHORT.get(F15.set_name(x), F15.set_name(x)) for x in sets], rotation=45,
                       ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", pad=3.0)
    rn = []
    for k in Mx.index:
        nm = names.get(int(k), f"cluster {k}")
        m = re.match(r"(.*), (\d+) genes$", nm)
        rn.append((f"{m.group(1)} ({m.group(2)})" if m else nm).replace("hypothetical module", "hyp. module")
                  .replace("mitochondrion", "mito.").replace("exonuclease module", "exonucl. mod."))
    ax.set_yticks(range(len(Mx)))
    ax.set_yticklabels(rn)
    V5.heat_axes_off(ax)
    cb = V5.colourbar(fig, (hx + cell * len(sets) + 0.10, t - cell * len(Mx), 0.07, cell * len(Mx)), CMAP,
                      Normalize(0, 0.6), [0, 0.2, 0.4, 0.6], ["0", "0.2", "0.4", "\u22650.6"],
                      "Members (fraction)")
    cb.ax.yaxis.set_label_position("right")
    letter(fig, 0.02, H - 0.02, "A")
    nums["S_metabolic_clusters"] = {"sets": [F15.set_name(x) for x in sets], "clusters": rn,
                                    "matrix": Mx.round(3).to_dict(), "members": Cx.astype(int).to_dict()}
    return fig


def tables(out=OUT, s8_only=False):
    """Supplementary tables S5-S8 (S8 alone into `out` when `s8_only`)."""
    C = pd.read_csv(os.path.join(DATA, "confident_calls_scored.csv"), low_memory=False)
    keep = ["gene_id", "toxodb_product", "toxodb_name", "label", "predicted", "verdict", "verdict_basis",
            "verdict_source", "novelty", "novelty_reason",
            "poorly_annotated", "confidence", "conf_all", "best_single"] + \
        [c for c in C.columns if c.startswith("conf ")] + ["cluster", "uncharacterised", "integration_only", "finding",
                                                          "combined_P", "q"]
    S8 = C[C["new_call"]].sort_values(["label", "verdict"])[keep]
    S8["predicted"] = S8["predicted"].astype(str)
    S8 = with_certainty(S8)
    S8.to_csv(os.path.join(out, "supp_table_S8_novelty_of_all_calls.csv"), index=False)
    if "q_value" in S8.columns:
        headline_counts(S8, out)
    if s8_only:
        return
    C[C["integration_only"]].sort_values(["verdict", "label", "conf_all"], ascending=[True, True, False])[keep].to_csv(
        os.path.join(OUT, "supp_table_S5_integration_only_calls.csv"), index=False)
    G = pd.read_csv(os.path.join(DATA, "proposal_groups.csv"))
    G.to_csv(os.path.join(OUT, "supp_table_S6_proposal_groups.csv"), index=False)
    H = pd.read_csv(os.path.join(DATA, "host_evidence.csv")).set_index("gene_id")
    hc = C[(C["label"] == "host-facing (papers)") & C["new_call"]].set_index("gene_id")
    hc[[c for c in keep if c != "gene_id"]].join(H[["signal_peptide", "texel", "pvm_proximity", "host_response_padj"]]) \
        .sort_values("confidence", ascending=False).reset_index().to_csv(
        os.path.join(OUT, "supp_table_S7_host_facing_candidates.csv"), index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--tag", default="_v18", help="suffix of the written file names (fig3<tag>.png)")
    args = ap.parse_args(argv)
    V4.style()
    # round 7 (2026-12-03): all figure text 8 pt, all lines 0.5 pt
    plt.rcParams.update({"axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "lines.linewidth": 0.5, "patch.linewidth": 0.5,
                         "font.size": 8.0, "axes.labelsize": 8.0, "axes.titlesize": 8.0,
                         "xtick.labelsize": 8.0, "ytick.labelsize": 8.0, "legend.fontsize": 8.0})
    allnums = {}
    for name, fn in (("fig3", figure3), ("fig4", figure4),
                     ("figS_metabolic_clusters", figureS_metab)):
        nums = {}
        fig = fn(nums)
        probs = sfs.check_figure(fig)
        print(name, "check_figure:", probs if probs else "clean")
        for ext in ("png", "svg", "pdf"):
            fig.savefig(os.path.join(args.out, f"{name}{args.tag}.{ext}"), dpi=300)
        plt.close(fig)
        allnums[name] = nums
    if args.out == OUT:
        tables()
    json.dump(allnums, open(os.path.join(args.out, f"numbers{args.tag}.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
