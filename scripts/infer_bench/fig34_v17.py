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
from parascape import figstyle as FS  # noqa: E402
from parascape import inference_findings as IF  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v16"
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
NOV_SHORT = {"new": "new", "supported": "annotation supported", "questioned": "annotation questioned",
             "validated": "validated", "likely wrong": "likely wrong"}
NOV_ORDER = ["validated", "likely wrong", "supported", "questioned", "new"]


def novelty_of(D, label):
    c = D["calls"][D["calls"]["label"] == label]
    return dict(zip(c["gene_id"], c["verdict"]))


def group_network(ax, D, gid, max_known=30):
    """Known members (navy) and proposed members (coloured by novelty class) of a group; grey lines join each
    gene to its closest group members in the integrated profile, black lines are measured pairs."""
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
    for _, e in E[E["kind"] == "profile"].iterrows():
        ax.plot(*zip(pos[e["a"]], pos[e["b"]]), color=GREY, lw=0.4, alpha=sfs.ALPHA, zorder=1)
    for _, e in E[E["kind"] != "profile"].iterrows():
        ax.plot(*zip(pos[e["a"]], pos[e["b"]]), color="black", lw=0.8, zorder=2)
    for n in known:
        ax.scatter(*pos[n], s=12, color=NAVY, alpha=sfs.ALPHA, lw=0, zorder=3)
    for n in prop:
        ax.scatter(*pos[n], s=30, color=NOV_COL.get(nov.get(n), TEAL), alpha=0.9, lw=0, zorder=4)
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


def colourbar(fig, rect):
    cb = V5.colourbar(fig, rect, CMAP, Normalize(0, 1), [0, 0.5, 0.8, 1], ["0", "0.5", "0.8", "1"], "Confidence")
    cb.ax.yaxis.set_label_position("right")
    fade(cb)
    return cb


def fade(cb):
    """The circles are drawn at the house 60 % opacity, so the colour bar has to be too, or a reader
    cannot match a circle to a value on it."""
    cb.solids.set_alpha(sfs.ALPHA)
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
def figure3(nums):
    import parascape.inference_findings as IF
    D = read()
    C, NU = D["calls"], D["null"]
    newc = C[C["new_call"]].copy()
    newc["kind"] = newc["label"].map(KIND)
    kinds = [k for k in KIND_COL if (newc["kind"] == k).any()]
    W = 7.5
    sA, hB = 1.70, 1.35
    row1 = sA + 0.45
    nN = 1.50
    block = nN + 0.70
    H = 0.25 + row1 + 0.30 + 1.20 + 0.65 + 2 * block + 0.30 + 0.30 + 0.70
    fig = sfs.figure(W, H)
    t = H - 0.25

    # A integration gain, coloured by novelty class
    axA = sfs.square_axes(fig, 0.50, t - sA, sA)
    x, y = newc["best_single"].to_numpy(float), newc["conf_all"].to_numpy(float)
    for c in NOV_ORDER:
        m = (newc["verdict"] == c).to_numpy()
        axA.scatter(x[m], y[m], s=2.5, color=NOV_COL[c], alpha=sfs.ALPHA, lw=0, rasterized=True, zorder=2)
    axA.axvline(0.5, color="black", lw=0.6, ls=(0, (3, 2)), alpha=sfs.ALPHA)
    axA.axhline(0.8, color="black", lw=0.6, ls=(0, (3, 2)), alpha=sfs.ALPHA)
    axA.set_xlim(-0.02, 1.02)
    axA.set_ylim(0.745, 1.01)
    axA.set_xticks([0, 0.5, 1])
    axA.set_yticks([0.8, 0.9, 1.0])
    axA.set_xticklabels(["0", "0.5", "1"])
    axA.set_xlabel("Best single data type", labelpad=2)
    axA.set_ylabel("All data combined", labelpad=2)
    V4.letter(fig, 0.02, H - 0.04, "A")
    io = newc["integration_only"]
    nums["A"] = {"new_calls": int(len(newc)), "integration_only": int(io.sum()),
                 "by_class": newc["verdict"].value_counts().to_dict(),
                 "integration_only_by_class": newc[io]["verdict"].value_counts().to_dict()}

    # B independent support vs shuffled labels (the same genes)
    bx = 2.70
    axB = sfs.cond_axes(fig, bx, t - hB, 2 * len(kinds), hB)
    rows = []
    for i, k in enumerate(kinds):
        labs = [l for l, kk in KIND.items() if kk == k]
        real, nul = newc[newc["label"].isin(labs)], NU[NU["label"].isin(labs)]
        rs, ns = (real["lines_supporting"] > 0).mean(), (nul["lines_supporting"] > 0).mean()
        axB.bar(2 * i, 100 * ns, sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        axB.bar(2 * i + 1, 100 * rs, sfs.BAR_FRAC, color=PARA if k in ("compartment", "enzyme class") else LBLUE,
                alpha=sfs.ALPHA, lw=0)
        V4.group_line(axB, 2 * i, 2 * i + 1, KIND_SHORT[k], 0.05)
        rows.append({"kind": k, "supported_pct": round(100 * rs, 1), "supported_shuffled_pct": round(100 * ns, 1)})
    axB.set_xticks([])
    axB.set_ylim(0, 60)
    axB.set_ylabel("Independently\nsupported (%)", labelpad=2)
    axB.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="shuffled (ref.)"),
                        Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="above shuffled"),
                        Patch(color=LBLUE, alpha=sfs.ALPHA, lw=0, label="not above")],
               loc="upper right", frameon=False, handlelength=0.9, borderaxespad=0.1, labelspacing=0.25)
    V4.letter(fig, bx - 0.60, H - 0.04, "B")
    nums["B"] = rows

    # C novelty class of the integration-only calls per label kind (100 % stacked)
    cx = bx + 2 * len(kinds) * sfs.SLOT_IN + 0.62
    axC = sfs.cond_axes(fig, cx, t - hB, len(kinds), hB)
    T2 = novelty_bars(axC, D, kinds, C["integration_only"])
    for i, k in enumerate(T2.index):
        if T2.loc[k].sum() == 0:
            axC.text(i, 3, "none", rotation=90, ha="center", va="bottom", fontsize=sfs.SMALL_PT, color=GREY)
    plt.setp(axC.get_xticklabels(), rotation=90)
    axC.set_ylabel("Integration-only\ncalls (%)", labelpad=2)
    V4.letter(fig, cx - 0.62, H - 0.04, "C")
    T1 = newc.groupby(["kind", "verdict"]).size().unstack(fill_value=0)
    nums["C"] = {"all_calls": T1.to_dict("index"), "integration_only": T2.to_dict("index")}
    fig.legend(handles=[Patch(color=NOV_COL[c], alpha=sfs.ALPHA, lw=0, label=NOV_SHORT[c]) for c in NOV_ORDER[::-1]],
               loc="upper left", bbox_to_anchor=(5.05 / W, (t - row1 - 0.40) / H), ncol=1, frameon=False,
               handlelength=0.9, labelspacing=0.3, title="Call against ToxoDB annotation", title_fontsize=sfs.FONT_PT,
               alignment="left")

    # D accuracy: calls that contradict an experimental annotation, against the held-out error at this confidence
    hD = 1.20
    dtop = t - row1 - 0.30
    akinds = [("hyperLOPIT niche", "LOPIT"), ("compartment (papers)", "Papers"), ("host-facing (papers)", "Host")]
    axD = sfs.cond_axes(fig, 0.60, dtop - hD, 2 * len(akinds), hD)
    VC = pd.read_csv(os.path.join(DATA, "verdict_counts.csv")).set_index("label")
    HP = pd.read_csv(os.path.join(DATA, "held_out_precision_by_label.csv"))
    acc = []
    for i, (lab, short) in enumerate(akinds):
        hp = HP[(HP["label"] == lab) & (HP["band"] == "0.8-1.0")]
        ref = 100 * (1 - float(hp["precision"].iloc[0])) if len(hp) else np.nan
        w, v = int(VC.loc[lab, "likely wrong"]), int(VC.loc[lab, "validated"])
        obs = 100 * w / max(w + v, 1)
        axD.bar(2 * i, ref, sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        axD.bar(2 * i + 1, obs, sfs.BAR_FRAC, color=MAG, alpha=sfs.ALPHA, lw=0)
        for x_, v_ in ((2 * i, ref), (2 * i + 1, obs)):
            if v_ == 0:
                axD.text(x_, 0.6, "none", rotation=90, ha="center", va="bottom", fontsize=sfs.SMALL_PT, color=GREY)
        V4.group_line(axD, 2 * i, 2 * i + 1, short, 0.05)
        acc.append({"label": lab, "likely_wrong": w, "validated": v, "error_pct": round(obs, 1),
                    "held_out_error_pct": round(ref, 1)})
    axD.set_xticks([])
    axD.set_ylim(0, 20)
    axD.set_ylabel("Error (%)", labelpad=2)
    axD.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="held-out genes (ref.)"),
                        Patch(color=MAG, alpha=sfs.ALPHA, lw=0, label="vs experimental annotation")],
               loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, handlelength=0.9, borderaxespad=0)
    V4.letter(fig, 0.02, dtop + 0.22, "D")
    nums["D"] = acc

    # D-G integration-only groups: novelty class "new" first (one per label), then "computationally predicted"
    G = D["groups"]
    g3 = IF.pick_groups(G[G["scope"] == "new|integration_only"], n=3, min_enrichment=5, by="proposed_poorly_annotated")
    g2 = IF.pick_groups(G[(G["scope"] == "supported|integration_only") & ~G["label"].isin(g3["label"])], n=1,
                        min_enrichment=5, by="proposed_poorly_annotated")
    picks = list(g3["group"]) + list(g2["group"])
    t2 = t - row1 - 0.30 - 1.20 - 0.60
    nums["findings"] = []
    for i, gid in enumerate(picks[:4]):
        col, rw = i % 2, i // 2
        x0 = 0.15 + col * 3.70
        y0 = t2 - rw * (block + 0.30)
        axN = sfs.free_axes(fig, x0, y0 - nN, nN, nN, kind="other")
        known, prop, g = group_network(axN, D, gid)
        axN.set_title(group_title(D, g), fontsize=sfs.FONT_PT, pad=1)
        genes = prop[:9]
        cell = HEAT_CELL
        axH = circle_axes(fig, x0 + nN + 0.50, y0 - cell * 8, len(genes), 8, cell)
        M = type_heat(axH, D, g["label"], genes, cell)
        V4.letter(fig, x0 - 0.12, y0 + 0.25, "EFGH"[i])
        calls = C[(C["label"] == g["label"]) & C["gene_id"].isin(prop)].set_index("gene_id")
        nums["findings"].append({
            "panel": "EFGH"[i], "scope": g.get("scope", ""), "label": g["label"], "value": g["value"],
            "cluster": int(g["cluster"]), "known_in_cluster": int(g["known"]), "proposed": int(g["proposed"]),
            "enrichment": round(float(g["enrichment"]), 2),
            "genes": [{"gene": p, "toxodb_product": calls.loc[p, "toxodb_product"] if p in calls.index else None,
                       "verdict": calls.loc[p, "verdict"] if p in calls.index else None,
                       "conf_all": round(float(M.loc[p, "All"]), 3) if p in M.index else None,
                       "best_single": round(float(M.loc[p].drop("All").max()), 3) if p in M.index else None,
                       "independent_support_q": float(calls.loc[p, "q"]) if p in calls.index and np.isfinite(calls.loc[p, "q"]) else None}
                      for p in prop]})
    colourbar(fig, (W - 0.62, 0.50, 0.08, 0.85))
    size_key(fig, W - 2.00, 0.50, 1.00, 0.85, axH._fs_scale, "Measurements", supports=TM_KEY)
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=NAVY, alpha=sfs.ALPHA, label="known member"),
                        Line2D([], [], ls="", marker="o", ms=5, color=TEAL, alpha=0.9, label="proposed, new"),
                        Line2D([], [], ls="", marker="o", ms=5, color=LBLUE, alpha=0.9, label="proposed, supported"),
                        Line2D([], [], color=GREY, lw=0.6, alpha=sfs.ALPHA, label="closest in profile"),
                        Line2D([], [], color="black", lw=0.8, label="crosslink or STRING")],
               loc="lower center", bbox_to_anchor=(0.41, 0.0), ncol=5, frameon=False, handlelength=1.2, columnspacing=1.0)
    return fig


# =============================================================================================== figure 4
def figure4(nums):
    import parascape.inference_findings as IF
    D = read()
    C, allc, G = D["calls"], D["all"], D["groups"]
    W, H = 7.5, 8.15
    fig = sfs.figure(W, H)
    t = H - 0.25
    Gn = D["genes"]
    names = D["names"]["unique_name"].to_dict()

    # A which metabolic sets form clusters
    S = pd.read_csv(os.path.join(DATA, "metabolic_set_best_share.csv"))
    S["kind"] = S["set"].str.split("|").str[0]
    S["value"] = S["set"].str.split("|", n=1).str[1]
    S["category"] = [IF.kegg_category(v) if k == "pathway" else "metabolism" for k, v in zip(S["kind"], S["value"])]
    Sm = S[S["category"] == "metabolism"].copy().sort_values(["kind", "observed"], ascending=[False, False])
    Sm["coherent"] = Sm["observed"] > Sm["random_hi"]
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
    cell = 0.15
    hx = 1.30
    axA = circle_axes(fig, hx, t - cell * len(Mx), len(sets), len(Mx), cell)
    Cx = Cx.reindex(index=Mx.index, columns=Mx.columns).fillna(0.0)
    # every (cluster, set) pair was read, so there is no untested cell here: a set with no member in a
    # cluster is a result, drawn as the smallest pale circle, not as a blank
    a_scale = FS.circle_heatmap(axA, Mx.to_numpy(float), Cx.to_numpy(float), CMAP, Normalize(0, 0.6),
                                cell_in=cell, area=TM_AREA, support_max=float(Cx.to_numpy().max()))
    axA.set_xticklabels([SET_SHORT.get(F15.set_name(s_), F15.set_name(s_)) for s_ in sets], rotation=90)
    rn = []
    for k in Mx.index:
        nm = names.get(int(k), f"cluster {k}")
        m = re.match(r"(.*), (\d+) genes$", nm)
        rn.append((f"{m.group(1)} ({m.group(2)})" if m else nm).replace("hypothetical module", "hyp. module")
                  .replace("mitochondrion", "mito.").replace("exonuclease module", "exonucl. mod."))
    axA.set_yticklabels(rn)
    cb = V5.colourbar(fig, (hx + cell * len(sets) + 0.08, t - cell * len(Mx), 0.07, cell * len(Mx)), CMAP,
                      Normalize(0, 0.6), [0, 0.3, 0.6], ["0", "0.3", "≥0.6"], "Members\n(fraction)")
    cb.ax.yaxis.set_label_position("right")
    fade(cb)
    size_key(fig, hx + cell * len(sets) + 0.02, t - cell * len(Mx) - 0.85, 0.68, 0.56,
             a_scale, "Members (count)", supports=(1, 10, 77), untested_mark=None)
    V4.letter(fig, 0.02, H - 0.04, "A")
    nums["A"] = {"sets": [F15.set_name(s_) for s_ in sets], "clusters": rn, "matrix": Mx.round(3).to_dict(),
                 "members": Cx.astype(int).to_dict()}

    # B recovery vs shuffled clusters
    hB = 1.30
    bx = hx + cell * len(sets) + 1.40
    axB = sfs.cond_axes(fig, bx, t - hB, 4, hB)
    data, cols = [], []
    for kind in ("pathway", "EC"):
        d = Sm[Sm["kind"] == kind]
        data += [d["random_mean"].to_numpy(), d["observed"].to_numpy()]
        cols += [GREY, PARA]
    axB.set_ylim(0, 1.05)
    # house rule: a violin only above 20 values; these groups hold 10 pathways and 6 enzyme classes, so
    # each is a bar (the mean) with every set drawn on it
    kinds_used = sfs.cond_plot(axB, data, colors=cols, kind="auto", many="violin",
                               rng=np.random.default_rng(0))
    V4.group_line(axB, 0, 1, "Path", 0.05)
    V4.group_line(axB, 2, 3, "EC", 0.05)
    axB.set_xticks([])
    axB.set_yticks([0, 0.5, 1.0])
    axB.set_ylabel("Members in best\ncluster (fraction)", labelpad=2)
    nums["B"] = {"drawn_as": kinds_used}
    nums["B"].update({k: {"sets": int((Sm["kind"] == k).sum()), "median_observed": round(float(Sm[Sm["kind"] == k]["observed"].median()), 3),
                     "median_shuffled": round(float(Sm[Sm["kind"] == k]["random_mean"].median()), 3),
                     "above_shuffled_95": int(Sm[Sm["kind"] == k]["coherent"].sum())} for k in ("pathway", "EC")})
    V4.letter(fig, bx - 0.55, H - 0.04, "B")

    # C novelty of the confident calls: metabolism (pathways, enzyme classes) and host-facing
    cx = bx + 4 * sfs.SLOT_IN + 0.75
    axC = sfs.cond_axes(fig, cx, t - hB, 3, hB)
    kinds = ["pathway", "enzyme class", "host-facing"]
    TC = novelty_bars(axC, D, kinds)
    plt.setp(axC.get_xticklabels(), rotation=90)
    axC.set_ylabel("Calls (%)", labelpad=2)
    fig.legend(handles=[Patch(color=NOV_COL[c], alpha=sfs.ALPHA, lw=0, label=NOV_SHORT[c]) for c in NOV_ORDER[::-1]],
               loc="upper right", bbox_to_anchor=(0.995, (t - hB - 0.60) / H), ncol=3, frameon=False, handlelength=0.9,
               columnspacing=0.6, borderaxespad=0)
    V4.letter(fig, cx - 0.55, H - 0.04, "C")
    nums["C"] = TC.to_dict("index")

    # D-E metabolic network: a metabolism KEGG pathway cluster with proposed members, and per-gene confidence
    Gm = G[(G["scope"] == "all|confident") & G["label"].isin(F15.METAB_LABELS)].copy()
    Gm["cat"] = [IF.kegg_category(v) if "KEGG" in l else "metabolism" for l, v in zip(Gm["label"], Gm["value"])]
    Gk = Gm[(Gm["cat"] == "metabolism") & Gm["label"].str.contains("KEGG")]
    gm = (IF.pick_groups(Gk, n=1, min_enrichment=2) if len(Gk) else IF.pick_groups(Gm[Gm["cat"] == "metabolism"], n=1)).iloc[0]
    t2 = t - max(cell * len(Mx) + 0.75, hB + 0.75) - 0.60
    nN = 1.55
    axD = sfs.free_axes(fig, 0.15, t2 - nN, nN, nN, kind="other")
    known, prop, g = group_network(axD, D, gm["group"])
    axD.set_title(group_title(D, g), fontsize=sfs.FONT_PT, pad=1)
    V4.letter(fig, 0.02, t2 + 0.22, "D")
    hc = HEAT_CELL
    genes = prop[:10]
    axE = circle_axes(fig, 2.25, t2 - hc * 8, len(genes), 8, hc)
    ME_ = type_heat(axE, D, g["label"], genes, hc)
    V4.letter(fig, 1.75, t2 + 0.22, "E")
    nov = novelty_of(D, g["label"])
    calls = C[(C["label"] == g["label"]) & C["gene_id"].isin(prop)]
    nums["D"] = {"group": gm["group"], "value": g["value"], "cluster": int(g["cluster"]), "known": int(g["known"]),
                 "proposed": int(g["proposed"]), "enrichment": round(float(g["enrichment"]), 2),
                 "proposed_by_verdict": pd.Series([nov.get(p) for p in prop]).value_counts().to_dict(),
                 "proposed_supported": int(calls["finding"].sum()), "integration_only": int(calls["integration_only"].sum()),
                 "genes": calls[["gene_id", "toxodb_product", "verdict", "conf_all", "best_single"]].round(3).to_dict("records")}
    nums["E"] = ME_.round(3).to_dict("index")

    # F host-facing recovery (precision-recall, out of fold)
    sF = 1.30
    fx = 2.25 + len(genes) * hc + 0.75
    axF = sfs.square_axes(fig, fx, t2 - sF, sF)
    B = pd.read_csv(os.path.join(DATA, "binary_scores_host_facing_papers.csv"))
    B = B[B["known"].notna()]
    pos = (B["known"] == "host-facing").to_numpy()
    pr = IF.pr_curve(B["score"].to_numpy(float), pos)
    axF.plot(pr["recall"], pr["precision"], color=PARA, lw=sfs.DATA_LW, alpha=0.9)
    axF.plot([0, 1], [pos.mean()] * 2, color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
    axF.set_xlim(0, 1)
    axF.set_ylim(0, 1.02)
    for f in (axF.set_xticks, axF.set_yticks):
        f([0, 0.5, 1])
    axF.set_xticklabels(["0", "0.5", "1"])
    axF.set_yticklabels(["0", "0.5", "1"])
    axF.set_xlabel("Recall", labelpad=2)
    axF.set_ylabel("Precision", labelpad=2)
    axF.legend(handles=[Line2D([], [], color=PARA, lw=1.2, label="ParaScape"),
                        Line2D([], [], color=GREY, lw=1.2, alpha=sfs.ALPHA, label="random (ref.)")],
               loc="upper right", frameon=False, handlelength=1.2, borderaxespad=0.1)
    from sklearn.metrics import average_precision_score
    nums["F"] = {"known": int(len(B)), "host_facing": int(pos.sum()), "chance": round(float(pos.mean()), 3),
                 "average_precision": round(float(average_precision_score(pos, B["score"])), 3)}
    V4.letter(fig, fx - 0.50, t2 + 0.22, "F")

    # G signal peptide etc.: random genes, known host-facing, new host-facing calls
    R = pd.read_csv(os.path.join(DATA, "host_evidence_rates.csv"))
    flags = ["signal peptide", "TEXEL motif"]
    FLAG_SHORT = {"signal peptide": "SP", "TEXEL motif": "TEXEL"}
    grp = [("random genes", GREY), ("known host-facing", NAVY), ("new candidates", TEAL)]
    gx = fx + sF + 0.55
    axG = sfs.cond_axes(fig, gx, t2 - sF, 3 * len(flags), sF)
    for i, f in enumerate(flags):
        for j, (gname, col) in enumerate(grp):
            r = R[(R["flag"] == f) & (R["group"] == gname)].iloc[0]
            axG.bar(3 * i + j, 100 * r["share"], sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
            axG.plot([3 * i + j] * 2, [100 * r["lo"], 100 * r["hi"]], color="black", lw=0.6)
        V4.group_line(axG, 3 * i, 3 * i + 2, FLAG_SHORT[f], 0.05)
    axG.set_ylim(0, 105)
    axG.set_xticks([])
    axG.set_ylabel("Genes (%)", labelpad=2)
    nums["G"] = R[R["flag"].isin(flags)].round(3).to_dict("records")
    V4.letter(fig, gx - 0.50, t2 + 0.22, "G")
    fig.legend(handles=[Patch(color=c, alpha=sfs.ALPHA, lw=0, label=gname + (" (ref.)" if gname == "random genes" else ""))
                        for gname, c in grp], loc="upper left", bbox_to_anchor=((fx - 0.45) / W, (t2 - sF - 0.30) / H),
               ncol=3, frameon=False, handlelength=0.9, columnspacing=0.8)

    # H-I host-facing network and per-gene confidence
    t3 = t2 - max(nN + 0.20, hc * 8 + 0.65, sF + 0.70) - 0.20
    Gh = G[(G["scope"] == "all|confident") & (G["label"] == "host-facing (papers)")]
    gh = IF.pick_groups(Gh, n=1).iloc[0]
    nN2 = 1.75
    axH = sfs.free_axes(fig, 0.15, t3 - nN2, nN2, nN2, kind="other")
    known, prop, g2 = group_network(axH, D, gh["group"], max_known=40)
    axH.set_title("host-facing cluster", fontsize=sfs.FONT_PT, pad=1)
    V4.letter(fig, 0.02, t3 + 0.22, "H")
    ch = C[(C["label"] == "host-facing (papers)") & C["gene_id"].isin(prop)].set_index("gene_id")
    ch = ch.assign(_n=(ch["verdict"] != "new").astype(int)).sort_values(["_n", "confidence"], ascending=[True, False])
    order = list(ch.index)[:22]
    axI = circle_axes(fig, 2.55, t3 - hc * 8, len(order), 8, hc)
    MI = type_heat(axI, D, "host-facing (papers)", order, hc)
    for tl, gname in zip(axI.get_xticklabels(), order):
        tl.set_color({"new": "black"}.get(ch.loc[gname, "verdict"], GREY))
    V4.letter(fig, 2.05, t3 + 0.22, "I")
    cbx = 2.55 + len(order) * hc + 0.12
    colourbar(fig, (cbx, t3 - hc * 8, 0.07, hc * 8))
    size_key(fig, cbx + 0.05, t3 - hc * 8 - 1.15, 1.00, 0.85, axI._fs_scale, "Measurements", supports=TM_KEY)
    he = pd.read_csv(os.path.join(DATA, "host_evidence.csv")).set_index("gene_id")
    nov = novelty_of(D, "host-facing (papers)")
    nums["H"] = {"group": gh["group"], "cluster": int(g2["cluster"]), "known": int(g2["known"]), "proposed": int(g2["proposed"]),
                 "enrichment": round(float(g2["enrichment"]), 2),
                 "proposed_by_verdict": pd.Series([nov.get(p) for p in prop]).value_counts().to_dict(),
                 "proposed_new_with_signal_peptide": int(he.reindex([p for p in prop if nov.get(p) == "new"])["signal_peptide"].astype(bool).sum()),
                 "proposed_new": int(sum(nov.get(p) == "new" for p in prop)),
                 "integration_only": int(ch["integration_only"].sum())}
    nums["I"] = MI.round(3).to_dict("index")
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=NAVY, alpha=sfs.ALPHA, label="known member"),
                        Line2D([], [], ls="", marker="o", ms=5, color=TEAL, alpha=0.9, label="proposed, new"),
                        Line2D([], [], ls="", marker="o", ms=5, color=LBLUE, alpha=0.9, label="proposed, supported"),
                        Line2D([], [], ls="", marker="o", ms=5, color=GREY, alpha=0.9, label="proposed, validated"),
                        Line2D([], [], color=GREY, lw=0.6, alpha=sfs.ALPHA, label="closest in profile"),
                        Line2D([], [], color="black", lw=0.8, label="crosslink or STRING")],
               loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=6, frameon=False, handlelength=1.2, columnspacing=0.8)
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
    ap.add_argument("--tag", default="_v17", help="suffix of the written file names (fig3<tag>.png)")
    args = ap.parse_args(argv)
    V4.style()
    allnums = {}
    for name, fn in (("fig3", figure3), ("fig4", figure4)):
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
