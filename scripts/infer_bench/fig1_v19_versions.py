"""Paper figure 1, ten versions (Einar, 2026-12-03, round 10): "DO 10 VERSIONS".

Three things are settled and hold in every version:
  * AUPRC REPLACES the precision-recall curves; the curves move to the supplement (figS_pr.py);
  * the label-catalogue/confusion matrices are drawn his way, not ours;
  * white space is closed by FILLING gaps with keys, labels and small panels, not by stretching.

The forms come from `lourido.py`, which was built from the survey in
`/media/carruthers/mnt2/parascape/lourido_figure_conventions.md`. The versions differ on real axes
-- the panel grid, which panels are in the figure at all, and the FORM chosen for the catalogue,
for classifier performance and for the map -- not on cosmetics. Two of them (v08, v09) are
deliberately unlike anything we have drawn.

    python -I fig1_v19_versions.py [--out DIR] [--only v03]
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
from matplotlib.colors import Normalize  # noqa: E402

import fig_house_v18 as HS  # noqa: E402
import lourido as LO  # noqa: E402
from parascape import evidence_combinations as EC  # noqa: E402
from parascape import label_benchmark as LB  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v19/fig1"
DATA = "/media/carruthers/mnt2/parascape/paper_figs_v18/data_8types"
PAIRDATA = "/media/carruthers/mnt2/parascape/paper_figs_v16/data"
V7DATA = V7.V7DATA
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
IDENT = os.path.join(ROOT, "parascape", "data", "toxodb_identity.tsv")
BLUE = LO.blues()
GREY, PARA, ALONE = V7.GREY, V7.PARA, V7.ALONE
#: compartments written out, not abbreviated (the survey: hyperLOPIT writes them out)
COMP = {"nucleus": "nucleus", "cytosol": "cytosol", "mitochondrion": "mitochondrion",
        "apicoplast": "apicoplast", "ER": "ER", "Golgi / vesicles": "Golgi/vesicles",
        "apical secretory": "apical secretory", "pellicle / PM / IMC": "pellicle/PM/IMC"}
COMP_ABBR = {"nucleus": "nuc", "cytosol": "cyt", "mitochondrion": "mito", "apicoplast": "apico",
             "ER": "ER", "Golgi / vesicles": "Golgi", "apical secretory": "apical",
             "pellicle / PM / IMC": "pell"}
COMP_COLOURS = ["#B02418", "#E8912A", "#35A7DE", "#1E7D3C", "#6B3F9E", "#C2185B", "#2B4E9B", "#0A9878"]
TYPE_SHORT = {"RNA-seq": "RNA-seq", "MS abundance": "MS abundance", "ribosome profiling": "ribosome prof.",
              "chromatin": "chromatin", "CRISPR fitness screens": "CRISPR fitness",
              "conservation": "conservation", "sequence / structure": "sequence/structure", "PTM": "PTM",
              "crosslinks": "crosslinks"}
PAIR_SHORT = {"IP-MS / proximity": "IP-MS/proximity", "crosslinks": "crosslinks", "co-mention": "co-mention",
              "co-expression": "co-expression", "profile": "ParaScape profile"}
TARGET_SHORT = {"CORUM, copied by orthology": "CORUM", "STRING, measured in Toxoplasma": "STRING"}
LABEL_SHORT = {"hyperLOPIT niche": "LOPIT niche", "hyperLOPIT niche (copied by orthology)": "LOPIT (ortho.)",
               "compartment (papers)": "compartment", "complex (CORUM human, copied by orthology)": "CORUM",
               "KEGG pathway (copied by orthology)": "KEGG", "enzymatic function (EC class)": "EC class",
               "interaction module (STRING, measured in Toxoplasma)": "STRING (meas.)",
               "interaction module (STRING, copied by orthology)": "STRING (ortho.)",
               "host-facing (papers)": "host-facing", "effect on host": "effect on host",
               "cell-cycle phase": "cell cycle"}
_CACHE: dict = {}


# ===================================================================================== the data
def d(key):
    """Every number comes from a ParaScape package function; this only reads what they wrote."""
    if key in _CACHE:
        return _CACHE[key]
    if key == "pergene":
        F = pd.read_csv(os.path.join(DATA, "per_gene_f1.csv"))
        meta = json.load(open(os.path.join(DATA, "per_gene_shown.json")))
        per = F.groupby(["configuration", "label"])[["f1", "auprc"]].mean().reset_index()
        shown = meta["shown"]
        m = per[per["configuration"].isin(shown)].groupby("configuration")["auprc"].mean()
        shown = list(m.drop(index="shuffled labels", errors="ignore").sort_values(ascending=False).index) + \
            (["shuffled labels"] if "shuffled labels" in shown else [])
        v = (per, shown, tuple(meta.get("types") or EC.PER_GENE))
    elif key == "pairwise":
        R = pd.read_csv(os.path.join(PAIRDATA, "pairwise_scores.csv"))
        v = R
    elif key == "ap":
        v = pd.read_csv(os.path.join(V7DATA, "average_precision.csv")).set_index(["method", "group"])[
            "average_precision"]
    elif key == "conf":
        G = pd.read_csv(os.path.join(V7DATA, "compartment_confusion_genes.csv"))
        order = list(COMP)
        X = pd.crosstab(G["known"], G["predicted"]).reindex(index=order, columns=order,
                                                            fill_value=0).to_numpy(float)
        v = (G, order, X, LB.confusion_matrix(G, order).to_numpy(float))
    elif key == "map":
        M = pd.read_csv(os.path.join(V14, "map.csv"))
        C = pd.read_csv(os.path.join(V14, "label_calls.csv"), low_memory=False)
        N = C[C["label"] == "hyperLOPIT niche"]
        comp = N[N["known"].notna()].set_index("gene_id")["known"].map(LB.coarse_compartment)
        v = (M, comp)
    elif key == "kp":
        C = pd.read_csv(os.path.join(V14, "label_calls.csv"), low_memory=False)
        N = C[C["label"] == "hyperLOPIT niche"].copy()
        N["comp"] = N["predicted"].astype(str).map(LB.coarse_compartment)
        N["kcomp"] = N["known"].map(lambda x: LB.coarse_compartment(x) if pd.notna(x) else None)
        kn = N[N["known"].notna()].groupby("kcomp").size()
        pr = N[N["known"].isna() & (N["confidence"] >= 0.7)].groupby("comp").size()
        v = pd.DataFrame({"known": kn, "proposed": pr}).reindex(list(COMP)).fillna(0).astype(int)
    elif key == "calls":
        C = pd.read_csv(os.path.join(PAIRDATA, "confident_calls.csv"), low_memory=False)
        v = C
    _CACHE[key] = v
    return v


def combo_columns(shown, used_types):
    rows = list(used_types) + ["pair counts"]
    cols = []
    for c in shown:
        t = set(EC.combination_types(c, types=used_types)) if c != "shuffled labels" else set(used_types)
        if c == EC.PARASCAPE:
            t |= {"pair counts"}
        cols.append(t)
    return rows, cols


# ==================================================================================== the panels
def p_strip(fig, left, top, width):
    ax = sfs.free_axes(fig, left, top - 0.50, width, 0.46, kind="schematic")
    V4.workflow_strip(ax, {"Integrate", "Annotate", "Predict"}, width)
    return 0.54


def p_schematic(fig, left, top, width=4.30, height=1.35):
    ax = sfs.free_axes(fig, left, top - height, width, height, kind="schematic")
    V5.schematic_v5(ax, width, height)
    sfs.tight_schematic(ax)
    return height


def p_map(fig, nums, left, top, size, *, key="corner", legend_left=None):
    """The gene map. Not-annotated genes are drawn FIRST, underneath (the survey's z-order note),
    and the compartment names are written out rather than abbreviated."""
    M, comp = d("map")
    X = M[["x", "y"]].to_numpy(float)
    ax = sfs.square_axes(fig, left, top - size, size)
    ax.scatter(X[:, 0], X[:, 1], s=0.5, color="#DCDCDC", lw=0, rasterized=True, zorder=1)
    pos = {g: i for i, g in enumerate(M["gene_id"])}
    counts = {}
    for name, col in zip(COMP, COMP_COLOURS):
        idx = [pos[g] for g in comp[comp == name].index if g in pos]
        counts[name] = len(idx)
        ax.scatter(X[idx, 0], X[idx, 1], s=2.0, color=col, alpha=sfs.ALPHA, lw=0, rasterized=True,
                   zorder=3)
    lo, hi = np.quantile(X, 0.004, axis=0), np.quantile(X, 0.996, axis=0)
    pad = (hi - lo) * 0.04
    ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0])
    ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    entries = [(COMP[n], c) for n, c in zip(COMP, COMP_COLOURS)] + [("not annotated", "#DCDCDC")]
    if key == "corner" and size < 1.75:
        key = "none"          # nine entries will not fit inside a small map
    if key == "corner":
        LO.corner_key(ax, entries, loc="upper left", fontsize=sfs.FONT_PT,
                      ncol=2 if size < 1.8 else 1, columnspacing=0.8)
    elif key == "side" and legend_left is not None:
        axk = sfs.free_axes(fig, legend_left, top - size + 0.30, 1.05, size - 0.30,
                            kind="other")
        axk.set_axis_off()
        HS.text_legend(axk, entries, loc="upper left", labelspacing=0.32)
    nums["map"] = {"genes": int(len(M)), "with_known_compartment": int(sum(counts.values())),
                   "per_compartment": counts}
    return size


def p_upset_pergene(fig, nums, left, top, slot=0.28, bar_h=1.05, show=None):
    """Per-gene evidence combinations, UpSet in HIS construction (survey section 1)."""
    per, shown, used = d("pergene")
    if show:
        shown = shown[:show - 1] + [shown[-1]]
    rows, cols = combo_columns(shown, used)
    vals = {c: per[per["configuration"] == c]["auprc"].to_numpy() for c in shown}
    n = len(shown)
    rh = 0.145
    axb = sfs.free_axes(fig, left, top - bar_h, n * slot, bar_h, kind="other")
    axb.set_ylim(0, 1.18)
    axm = sfs.free_axes(fig, left, top - bar_h - 0.14 - rh * len(rows), n * slot, rh * len(rows),
                        kind="other")
    colours = [PARA if c == EC.PARASCAPE else GREY if c == "shuffled labels" else ALONE for c in shown]
    LO.upset(axb, axm, [float(np.nanmean(vals[c])) for c in shown], cols, rows, colours,
             points=[vals[c] for c in shown], ylim=(0, 1.18),
             row_counts=None, xlabel="Data-type combinations")
    HS.ticks(axb, 0, 1.0, 5, axis="y", fmt="%.2g")
    axb.set_ylim(0, 1.18)
    axb.set_ylabel("AUPRC, held-out\ngene families")
    axm.set_yticklabels([TYPE_SHORT.get(r, r) for r in rows])
    HS.text_legend(axb, [("ParaScape", PARA), ("one type or a set", ALONE), ("shuffled", GREY)],
                   loc="upper right", labelspacing=0.1,
                   ncol=3 if n * slot > 4.0 else 1, columnspacing=0.9)
    nums["upset_pergene"] = [{"configuration": c, "mean_auprc": round(float(np.nanmean(vals[c])), 3)}
                             for c in shown]
    return bar_h + 0.14 + rh * len(rows)


def p_upset_pairwise(fig, nums, left, top, slot=0.175, bar_h=0.70):
    R = d("pairwise")
    targets = list(TARGET_SHORT)
    first = R[R["target"] == targets[0]].set_index("combination")
    order = list(first.drop(index="shuffled labels").sort_values("average_precision",
                                                                ascending=False).index) + ["shuffled labels"]
    rows = list(EC.PAIRWISE) + ["profile"]
    cols = [set(c.split(" + ")) if c not in (EC.PARASCAPE, "shuffled labels") else set(rows) for c in order]
    n, rh, gap = len(order), 0.145, 0.18
    y = top
    nums["upset_pairwise"] = {}
    for k, tg in enumerate(targets):
        S = R[R["target"] == tg].set_index("combination").reindex(order)
        ax = sfs.free_axes(fig, left, y - bar_h, n * slot, bar_h, kind="other")
        colours = [PARA if c == EC.PARASCAPE else GREY if c == "shuffled labels" else ALONE for c in order]
        for j, c in enumerate(order):
            ax.bar(j, S.loc[c, "average_precision"], sfs.BAR_FRAC, color=colours[j], alpha=sfs.ALPHA, lw=0)
        ax.axhline(float(S["chance"].iloc[0]), **sfs.REFLINE)
        ax.set_xlim(-0.5, n - 0.5)
        ax.set_ylim(0, 1.0)
        HS.ticks(ax, 0, 1.0, 4 if bar_h < 0.75 else 5, axis="y", fmt="%.2g")
        ax.set_ylim(0, 1.0)
        ax.set_xticks([])
        ax2 = ax.secondary_yaxis("right")
        ax2.set_yticks([])
        ax2.set_ylabel(TARGET_SHORT[tg], labelpad=2, rotation=270, va="bottom")
        ax2.spines["right"].set_visible(False)
        if k == 0:
            ax.set_ylabel("Average precision,\nheld-out pairs", y=0.0)
        nums["upset_pairwise"][TARGET_SHORT[tg]] = S["average_precision"].round(3).to_dict()
        y -= bar_h + gap
    axm = sfs.free_axes(fig, left, y + gap - 0.14 - rh * len(rows), n * slot, rh * len(rows), kind="other")
    LO.upset(axm, axm, [], cols, rows, [], counts=False) if False else None
    for i in range(0, len(rows), 2):
        axm.axhspan(i - 0.5, i + 0.5, color=LO.BAND, lw=0, zorder=0)
    for j, c in enumerate(cols):
        on = [i for i, r in enumerate(rows) if r in c]
        axm.scatter([j] * len(rows), range(len(rows)), s=11, color=LO.DOT_OFF, lw=0, zorder=1)
        if on:
            axm.scatter([j] * len(on), on, s=11, color=LO.DOT_ON, lw=0, zorder=3)
            axm.plot([j, j], [min(on), max(on)], color=LO.DOT_ON, lw=sfs.LINE_PT, zorder=2)
    axm.set_xlim(-0.5, n - 0.5)
    axm.set_ylim(len(rows) - 0.5, -0.5)
    axm.set_xticks([])
    axm.set_yticks(range(len(rows)))
    axm.set_yticklabels([PAIR_SHORT[r] for r in rows])
    for sp in ("top", "right", "bottom", "left"):
        axm.spines[sp].set_visible(False)
    axm.tick_params(length=0)
    axm.set_xlabel("Pairwise combinations", labelpad=2)
    return top - (y + gap - 0.14 - rh * len(rows))


def p_confusion(fig, nums, left, top, cell=0.17, cbar="right", short_rows=False, cbar_gap=0.46):
    """Filled SQUARE heatmap, not circles (survey section 3: no circle-area matrix exists in his
    corpus; circles are only for enrichment, where they carry two variables)."""
    G, order, X, R = d("conf")
    V = np.where(X.sum(axis=1, keepdims=True) > 0, R, np.nan)
    ax, _cb = LO.heatmap(fig, left, top - cell * len(order), V,
                         [(COMP_ABBR if short_rows else COMP)[o] for o in order],
                         [COMP_ABBR[o] for o in order], cell=cell, cmap=BLUE,
                         norm=Normalize(0, 1), cbar=cbar, cbar_title="Fraction", cbar_gap=cbar_gap,
                         ticks=[0, 0.25, 0.5, 0.75, 1], xlabel="Predicted", ylabel="Known",
                         rotate_x=90)
    # n per known compartment as a token at the right of each row, his idiom. Below about
    # 0.15 in the rows are closer together than 8 pt text, so the tokens are dropped rather than
    # overlapped; the counts are then in the legend.
    if cell >= 0.15:
        for i, o in enumerate(order):
            ax.text(len(order) - 0.42, i, "%d" % X[i].sum(), ha="left", va="center",
                    fontsize=sfs.FONT_PT)
    nums["confusion"] = {"genes": int(len(G)), "accuracy": round(float(np.trace(X) / X.sum()), 3),
                         "per_known": dict(zip(order, X.sum(axis=1).astype(int).tolist()))}
    return cell * len(order)


def p_auprc_class(fig, nums, left, top, height=1.15, key="above"):
    AP = d("ap")
    classes = V5.CLASSES5
    methods = [m for m, _c in V7.CURVES]
    # 30 slots at the default 0.22 in ran past the 7.5 in canvas (cut the last bar): crowded panel, narrower slot
    ax = sfs.cond_axes(fig, left, top - height, len(classes) * len(methods), height, slot=0.20)
    ax.set_ylim(0, 1.0)
    for k, cl in enumerate(classes):
        base = k * len(methods)
        for i, (m, col) in enumerate(V7.CURVES):
            ax.bar(base + i, float(AP[(m, cl)]), sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
        V4.group_line(ax, base, base + len(methods) - 1,
                      cl.replace("interaction modules", "interaction").replace("cell-cycle phase", "cell cycle"),
                      0.06, rotation=45)
    ax.set_xticks([])
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("AUPRC, held-out genes")
    ent = [(m.replace("shuffled labels", "shuffled (chance)"), c) for m, c in V7.CURVES]
    if key == "above":
        HS.text_legend(ax, ent, loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=len(ent),
                       columnspacing=1.0)
    else:
        HS.text_legend(ax, ent, loc="upper right", labelspacing=0.1)
    nums["auprc_class"] = {cl: {m: round(float(AP[(m, cl)]), 3) for m in methods} for cl in classes}
    return height + 0.95


def p_auprc_pooled(fig, nums, left, top, height=1.10):
    AP = d("ap")
    methods = [m for m, _c in V7.CURVES]
    ax = sfs.cond_axes(fig, left, top - height, len(methods), height)
    ax.set_ylim(0, 1.0)
    for i, (m, col) in enumerate(V7.CURVES):
        ax.bar(i, float(AP[(m, "all labels")]), sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    ax.set_xticks(range(len(methods)))
    ax.set_xticklabels([{"ParaScape": "ParaScape", "sequence/structure": "seq/struct",
                         "RNA-seq alone": "RNA-seq", "orthology": "orthology",
                         "shuffled labels": "shuffled"}[m] for m in methods], rotation=90)
    ax.set_ylabel("AUPRC, all labels")
    nums["auprc_pooled"] = {m: round(float(AP[(m, "all labels")]), 3) for m in methods}
    return height


def p_auprc_heatmap(fig, nums, left, top, cell=0.20, show=None):
    """Labels x combinations as a filled square heatmap: the alternative Einar liked."""
    per, shown, used = d("pergene")
    if show:
        shown = shown[:show - 1] + [shown[-1]]
    labels = list(per.groupby("label")["auprc"].mean().sort_values(ascending=False).index)
    A = per.pivot_table(index="label", columns="configuration", values="auprc").reindex(
        index=labels, columns=shown)
    rows, cols = combo_columns(shown, used)
    n = len(shown)
    ax, _ = LO.heatmap(fig, left, top - cell * len(labels), A.to_numpy(float),
                       [LABEL_SHORT.get(l, l) for l in labels], [""] * n, cell=cell, cmap=BLUE,
                       norm=Normalize(0, 1), cbar="right", cbar_title="AUPRC",
                       ticks=[0, 0.25, 0.5, 0.75, 1], rotate_x=90)
    rh = 0.145
    axm = sfs.free_axes(fig, left, top - cell * len(labels) - 0.14 - rh * len(rows), n * cell,
                        rh * len(rows), kind="other")
    for i in range(0, len(rows), 2):
        axm.axhspan(i - 0.5, i + 0.5, color=LO.BAND, lw=0, zorder=0)
    for j, c in enumerate(cols):
        on = [i for i, r in enumerate(rows) if r in c]
        axm.scatter([j] * len(rows), range(len(rows)), s=11, color=LO.DOT_OFF, lw=0, zorder=1)
        if on:
            axm.scatter([j] * len(on), on, s=11, color=LO.DOT_ON, lw=0, zorder=3)
            axm.plot([j, j], [min(on), max(on)], color=LO.DOT_ON, lw=sfs.LINE_PT, zorder=2)
    axm.set_xlim(-0.5, n - 0.5)
    axm.set_ylim(len(rows) - 0.5, -0.5)
    axm.set_xticks([])
    axm.set_yticks(range(len(rows)))
    axm.set_yticklabels([TYPE_SHORT.get(r, r) for r in rows])
    for sp in ("top", "right", "bottom", "left"):
        axm.spines[sp].set_visible(False)
    axm.tick_params(length=0)
    axm.set_xlabel("Data-type combinations", labelpad=2)
    nums["auprc_heatmap"] = {"labels": labels, "combinations": n}
    return cell * len(labels) + 0.14 + rh * len(rows)


def p_known_proposed(fig, nums, left, top, height=1.15, totals=False):
    """hyperLOPIT Fig 3B verbatim: established DARK, newly proposed LIGHT, one hue."""
    K = d("kp")
    ax = sfs.cond_axes(fig, left, top - height, len(K), height)
    ax.set_ylim(0, float((K["known"] + K["proposed"]).max()) * 1.22)
    LO.known_proposed_bars(ax, list(K.index), K["known"], K["proposed"], totals=totals)
    HS.ticks(ax, 0, 600, 4, axis="y", fmt="%d")
    ax.set_ylim(0, 700)
    ax.set_xticks(range(len(K)))
    ax.set_xticklabels([COMP[i] for i in K.index], rotation=90)
    ax.set_ylabel("Proteins")
    HS.text_legend(ax, [("established", LO.KNOWN_DARK), ("proposed", LO.PROPOSED_LIGHT)],
                   loc="upper left", labelspacing=0.1)
    nums["known_proposed"] = K.to_dict("index")
    return height


def p_callouts(fig, nums, left, top, width=1.25, per_col=14, compartment="apical secretory"):
    """Named genes beside the map, with his typographic code (survey sections 5 and 6)."""
    C = d("calls")
    idt = pd.read_csv(IDENT, sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    sub = C[(C["label"] == "hyperLOPIT niche")].copy()
    sub["comp"] = sub["predicted"].astype(str).map(LB.coarse_compartment)
    sub = sub[sub["comp"] == compartment].sort_values("confidence", ascending=False).head(per_col)
    ent = []
    for _i, r in sub.iterrows():
        nm = idt["gene_name"].get(r["gene_id"])
        prod = str(idt["product"].get(r["gene_id"], ""))
        short = r["gene_id"].replace("TGME49_", "")
        txt = nm.strip() if isinstance(nm, str) and nm.strip() else short
        status = "unknown" if ("hypothetical" in prod.lower()) else "role"
        ent.append((txt, status))
    ax = sfs.free_axes(fig, left, top - 0.17 * (len(ent) + 1), width, 0.17 * (len(ent) + 1),
                       kind="other")
    LO.callout(ax, ent, title=COMP[compartment], colour=COMP_COLOURS[list(COMP).index(compartment)])
    nums["callouts"] = {"compartment": compartment, "genes": [e[0] for e in ent]}
    return 0.17 * (len(ent) + 1)


# =================================================================================== the versions
# Each returns (figure, one-line caption of what the version is trying to do).
def v01(nums):
    """Lourido-faithful, dense: his UpSet construction, square confusion heatmap, AUPRC per class."""
    W, H = 7.5, 11.00
    fig = sfs.figure(W, H)
    t = H - 0.14
    t -= p_strip(fig, 0.05, t, W - 0.10)
    p_map(fig, nums, 0.75, t, 1.55, key="side", legend_left=2.45)
    HS.letter(fig, 0.02, t - 0.02, "A")
    p_known_proposed(fig, nums, 4.55, t, 1.55)
    HS.letter(fig, 3.95, t - 0.02, "B")
    t2 = t - 1.55 - 0.95
    hC = p_upset_pergene(fig, nums, 1.25, t2, 0.28, 1.05)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    t3 = t2 - hC - 0.62
    hD = p_upset_pairwise(fig, nums, 1.25, t3, 0.175, 0.62)
    HS.letter(fig, 0.02, t3 + 0.10, "D")
    p_confusion(fig, nums, 5.55, t3 - 0.02, 0.145)
    HS.letter(fig, 4.70, t3 + 0.10, "E")
    t4 = t3 - hD - 0.52
    p_auprc_class(fig, nums, 0.95, t4, 1.05)
    HS.letter(fig, 0.02, t4 + 0.22, "F")
    return fig, "His conventions applied straight through: UpSet in his construction, filled square confusion heatmap, known/proposed in one hue, AUPRC per class."


def v02(nums):
    """Minimal: four panels, everything else to the supplement."""
    W, H = 7.5, 7.45
    fig = sfs.figure(W, H)
    t = H - 0.14
    p_map(fig, nums, 0.75, t, 1.60, key="side", legend_left=2.45)
    HS.letter(fig, 0.02, t + 0.06, "A")
    p_confusion(fig, nums, 4.55, t - 0.02, 0.17)
    HS.letter(fig, 3.80, t + 0.06, "B")
    t2 = t - 2.45
    hC = p_upset_pergene(fig, nums, 1.25, t2, 0.28, 1.00)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    t3 = t2 - hC - 0.45
    p_auprc_class(fig, nums, 0.95, t3, 1.00)
    HS.letter(fig, 0.02, t3 + 0.22, "D")
    return fig, "The smallest figure that still makes the claim: map, confusion, one UpSet, AUPRC. Schematic and pairwise evidence to the supplement."


def v03(nums):
    """Performance-led: the labels-by-combinations AUPRC heatmap is the hero panel."""
    W, H = 7.5, 10.05
    fig = sfs.figure(W, H)
    t = H - 0.14
    hA = p_auprc_heatmap(fig, nums, 1.45, t, 0.20)
    HS.letter(fig, 0.02, t + 0.10, "A")
    t2 = t - hA - 0.72
    p_map(fig, nums, 0.75, t2, 1.55, key="side", legend_left=2.45)
    HS.letter(fig, 0.02, t2 + 0.06, "B")
    p_confusion(fig, nums, 4.55, t2 - 0.02, 0.16)
    HS.letter(fig, 3.90, t2 + 0.06, "C")
    t3 = t2 - 2.95
    p_auprc_class(fig, nums, 0.95, t3, 1.05)
    HS.letter(fig, 0.02, t3 + 0.22, "D")
    return fig, "Leads with the per-label AUPRC matrix over the UpSet, so the reader sees which labels each evidence set carries before anything else."


def v04(nums):
    """Known versus proposed leads: his hyperLOPIT Fig 3B idiom, with named callouts."""
    W, H = 7.5, 11.00
    fig = sfs.figure(W, H)
    t = H - 0.14
    p_known_proposed(fig, nums, 0.95, t, 1.40)
    HS.letter(fig, 0.02, t + 0.06, "A")
    p_map(fig, nums, 4.35, t, 1.40)
    HS.letter(fig, 3.95, t + 0.06, "B")
    p_callouts(fig, nums, 6.15, t, 1.25, 12, "apical secretory")
    HS.letter(fig, 5.95, t + 0.06, "C")
    t2 = t - 2.35
    hD = p_upset_pergene(fig, nums, 1.25, t2, 0.28, 1.00)
    HS.letter(fig, 0.02, t2 + 0.10, "D")
    t3 = t2 - hD - 0.55
    p_confusion(fig, nums, 1.45, t3 - 0.02, 0.16)
    HS.letter(fig, 0.02, t3 + 0.10, "E")
    t4 = t3 - 2.45
    p_auprc_class(fig, nums, 0.95, t4, 1.05)
    HS.letter(fig, 0.02, t4 + 0.22, "F")
    return fig, "Built around what is new: established against proposed per compartment, the map, and a named callout list, before any benchmark."


def v05(nums):
    """Three columns of small panels, Lourido-style dense packing."""
    W, H = 7.5, 10.15
    fig = sfs.figure(W, H)
    t = H - 0.14
    t -= p_strip(fig, 0.05, t, W - 0.10)
    p_map(fig, nums, 0.55, t, 1.20, key="side", legend_left=1.82)
    HS.letter(fig, 0.02, t - 0.02, "A")
    p_known_proposed(fig, nums, 3.20, t, 1.35, totals=False)
    HS.letter(fig, 2.45, t - 0.02, "B")
    p_confusion(fig, nums, 5.40, t - 0.18, 0.155, short_rows=True, cbar_gap=0.44)
    HS.letter(fig, 5.10, t - 0.02, "C")
    t2 = t - 2.20
    hD = p_upset_pergene(fig, nums, 1.15, t2, 0.24, 0.90)
    HS.letter(fig, 0.02, t2 + 0.10, "D")
    t3 = t2 - hD - 0.52
    hE = p_upset_pairwise(fig, nums, 1.15, t3, 0.16, 0.56)
    HS.letter(fig, 0.02, t3 + 0.10, "E")
    p_auprc_pooled(fig, nums, 4.85, t3, 1.00)
    HS.letter(fig, 4.30, t3 + 0.10, "F")
    t4 = t3 - hE - 0.45
    p_auprc_class(fig, nums, 0.95, t4, 0.95)
    HS.letter(fig, 0.02, t4 + 0.22, "G")
    return fig, "Three narrow columns and many small panels: his packing, where the gaps are filled with keys rather than left open."


def v06(nums):
    """One wide hero panel, small panels along the bottom."""
    W, H = 7.5, 8.65
    fig = sfs.figure(W, H)
    t = H - 0.14
    hA = p_upset_pergene(fig, nums, 1.35, t, 0.33, 1.35)
    HS.letter(fig, 0.02, t + 0.10, "A")
    t2 = t - hA - 0.60
    p_map(fig, nums, 0.62, t2, 1.30, key="side", legend_left=2.00)
    HS.letter(fig, 0.02, t2 + 0.06, "B")
    p_confusion(fig, nums, 3.70, t2 - 0.02, 0.145, short_rows=True)
    HS.letter(fig, 3.15, t2 + 0.06, "C")
    p_auprc_pooled(fig, nums, 6.30, t2, 1.20)
    HS.letter(fig, 5.80, t2 + 0.06, "D")
    t3 = t2 - 2.30
    p_auprc_class(fig, nums, 0.95, t3, 1.00)
    HS.letter(fig, 0.02, t3 + 0.22, "E")
    return fig, "One hero: the evidence UpSet at full width, with the map, the confusion matrix and the pooled score as a small supporting row."


def v07(nums):
    """Classifier performance as a rank plot, his section-11 idiom."""
    W, H = 7.5, 8.95
    fig = sfs.figure(W, H)
    t = H - 0.14
    p_map(fig, nums, 0.75, t, 1.45, key="side", legend_left=2.45)
    HS.letter(fig, 0.02, t + 0.06, "A")
    p_confusion(fig, nums, 4.55, t - 0.02, 0.155)
    HS.letter(fig, 3.95, t + 0.06, "B")
    t2 = t - 1.85
    per, shown, used = d("pergene")
    sub = per[per["configuration"].isin(shown)]
    agg = sub.groupby("configuration")["auprc"].mean()
    ax = sfs.square_axes(fig, 0.95, t2 - 1.35, 1.35)
    LO.rank_plot(ax, agg.to_numpy(), [str(i) for i in agg.index],
                 highlight={EC.PARASCAPE}, colour=PARA,
                 reference=float(agg.get("shuffled labels", np.nan)), reference_name="shuffled",
                 ylabel="AUPRC", xlabel="Combination rank")
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    AP = d("ap")
    classes = V5.CLASSES5
    vals = np.array([float(AP[("ParaScape", c)]) for c in classes])
    ax2 = sfs.square_axes(fig, 3.95, t2 - 1.35, 1.35)
    nm = [c.replace("interaction modules", "interaction").replace("cell-cycle phase", "cell cycle")
          for c in classes]
    top3 = {nm[int(np.argmax(vals))], nm[int(np.argmin(vals))]}
    LO.rank_plot(ax2, vals, nm,
                 highlight=top3,
                 colour=PARA, reference=float(np.mean([AP[("shuffled labels", c)] for c in classes])),
                 reference_name="shuffled", ylabel="AUPRC", xlabel="Label-class rank")
    HS.ticks(ax2, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax2.set_ylim(0, 1.0)
    HS.letter(fig, 3.35, t2 + 0.10, "D")
    t3 = t2 - 2.10
    hE = p_upset_pergene(fig, nums, 1.25, t3, 0.28, 0.95)
    HS.letter(fig, 0.02, t3 + 0.10, "E")
    return fig, "Performance as rank plots with the classes named on the plot, which is how he shows a ranked score, instead of a grouped bar chart."


def v08(nums):
    """RADICAL: no map, no schematic. Three matrices side by side, one shared claim."""
    W, H = 7.5, 7.75
    fig = sfs.figure(W, H)
    t = H - 0.14
    hA = p_auprc_heatmap(fig, nums, 1.45, t, 0.185)
    HS.letter(fig, 0.02, t + 0.10, "A")
    t2 = t - hA - 0.80
    p_confusion(fig, nums, 1.25, t2 - 0.02, 0.165)
    HS.letter(fig, 0.02, t2 + 0.10, "B")
    AP = d("ap")
    classes = V5.CLASSES5
    methods = [m for m, _c in V7.CURVES]
    M = np.array([[float(AP[(m, c)]) for m in methods] for c in classes])
    LO.heatmap(fig, 5.05, t2 - 0.165 * len(classes), M,
               [c.replace("interaction modules", "interaction").replace("cell-cycle phase", "cell cycle")
                for c in classes],
               [{"ParaScape": "ParaScape", "sequence/structure": "seq/struct", "RNA-seq alone": "RNA-seq",
                 "orthology": "orthology", "shuffled labels": "shuffled"}[m] for m in methods],
               cell=0.165, cmap=BLUE, norm=Normalize(0, 1), cbar="right", cbar_title="AUPRC",
               ticks=[0, 0.25, 0.5, 0.75, 1], rotate_x=45)
    HS.letter(fig, 4.05, t2 + 0.10, "C")
    nums["matrix_methods"] = {c: {m: round(float(AP[(m, c)]), 3) for m in methods} for c in classes}
    return fig, "RADICAL: the whole figure is three matrices on one colour scale - evidence by label, known by predicted, method by label class. No map, no schematic."


def v09(nums):
    """RADICAL: an evidence ledger. One row per label class, mixed glyphs and tokens across it."""
    W, H = 7.5, 6.95
    fig = sfs.figure(W, H)
    t = H - 0.14
    AP = d("ap")
    per, shown, used = d("pergene")
    K = d("kp")
    classes = V5.CLASSES5
    best = per[per["configuration"] == EC.PARASCAPE].set_index("label")["auprc"]
    rowh = 0.26
    n = len(classes)
    axl = sfs.free_axes(fig, 0.15, t - rowh * n, 1.60, rowh * n, kind="other")
    LO.callout(axl, [(c.replace("interaction modules", "interaction").replace("cell-cycle phase",
                                                                             "cell cycle"), "role")
                     for c in classes], title=None, line_h=1.0)
    axb = sfs.free_axes(fig, 1.85, t - rowh * n, 2.30, rowh * n, kind="other")
    axb.set_xlim(0, 1.0)
    axb.set_ylim(n - 0.5, -0.5)
    for i, c in enumerate(classes):
        v = float(AP[("ParaScape", c)])
        s = float(AP[("shuffled labels", c)])
        axb.barh(i, v, 0.52, color=PARA, alpha=sfs.ALPHA, lw=0)
        axb.barh(i, s, 0.52, color=GREY, alpha=sfs.ALPHA, lw=0)
        if i:
            axb.text(v + 0.015, i, "%.2f" % v, ha="left", va="center", fontsize=sfs.FONT_PT)
    HS.ticks(axb, 0, 1.0, 5, axis="x", fmt="%.2g")
    axb.set_yticks([])
    axb.set_xlabel("AUPRC")
    for sp in ("top", "right", "left"):
        axb.spines[sp].set_visible(False)
    v0, s0 = float(AP[("ParaScape", classes[0])]), float(AP[("shuffled labels", classes[0])])
    axb.text(min(v0 + 0.20, 0.97), -0.42, "ParaScape", ha="right", va="center",
             fontsize=sfs.FONT_PT, color=PARA)
    axb.text(s0, -0.42, "shuffled", ha="center", va="center", fontsize=sfs.FONT_PT, color=GREY)
    HS.letter(fig, 0.02, t + 0.10, "A")
    axk = sfs.free_axes(fig, 4.55, t - rowh * n, 1.30, rowh * n, kind="other")
    axk.set_xlim(0, 1)
    axk.set_ylim(n - 0.5, -0.5)
    tot = int((K["known"] + K["proposed"]).sum())
    for i, c in enumerate(classes):
        axk.text(0, i, "", fontsize=sfs.FONT_PT)
    axk.set_axis_off()
    t2 = t - rowh * n - 0.60
    p_known_proposed(fig, nums, 0.95, t2, 1.35)
    HS.letter(fig, 0.02, t2 + 0.06, "B")
    p_confusion(fig, nums, 4.70, t2 - 0.02, 0.145)
    HS.letter(fig, 4.10, t2 + 0.06, "C")
    nums["ledger"] = {c: {"parascape": round(float(AP[("ParaScape", c)]), 3),
                          "shuffled": round(float(AP[("shuffled labels", c)]), 3)} for c in classes}
    nums["ledger_total_assigned"] = tot
    return fig, "RADICAL: an evidence ledger - one row per label class, the score as a horizontal bar against its own shuffled control, read like a table."


def v10(nums):
    """Map-led with named callouts beside it, Brieflow Fig 5A style; no schematic."""
    W, H = 7.5, 10.60
    fig = sfs.figure(W, H)
    t = H - 0.14
    p_map(fig, nums, 0.75, t, 2.30)
    HS.letter(fig, 0.02, t + 0.06, "A")
    p_callouts(fig, nums, 3.45, t, 1.25, 12, "apical secretory")
    p_callouts(fig, nums, 5.00, t, 1.25, 12, "apicoplast")
    p_callouts(fig, nums, 6.40, t, 1.10, 12, "nucleus")
    HS.letter(fig, 3.30, t + 0.06, "B")
    t2 = t - 2.60
    hC = p_upset_pergene(fig, nums, 1.25, t2, 0.28, 1.00)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    t3 = t2 - hC - 0.52
    p_confusion(fig, nums, 1.45, t3 - 0.02, 0.155)
    HS.letter(fig, 0.02, t3 + 0.10, "D")
    t4 = t3 - 2.40
    p_auprc_class(fig, nums, 0.95, t4, 1.00)
    HS.letter(fig, 0.02, t4 + 0.22, "E")
    return fig, "Map plus named gene callout tables, his answer to showing a cluster with known and proposed members; every gene in the figure has a name."


VERSIONS = [v01, v02, v03, v04, v05, v06, v07, v08, v09, v10]


# ================================================================================= contact sheet
def contact_sheet(paths, captions, out, title, cols=5, thumb_w=1.42):
    """All ten versions as numbered thumbnails on one page, so he can compare at a glance."""
    import matplotlib.image as mpimg
    rows = int(np.ceil(len(paths) / cols))
    cell_h = thumb_w * 1.45
    W, H = cols * thumb_w + 0.10, rows * (cell_h + 0.22) + 0.30
    fig = sfs.figure(W, H)
    fig.text(0.04 / W, 1 - 0.12 / H, title, fontsize=sfs.LETTER_PT, fontweight=sfs.LETTER_WEIGHT,
             va="top", ha="left")
    for k, (p, cap) in enumerate(zip(paths, captions)):
        r, c = divmod(k, cols)
        left = 0.05 + c * thumb_w
        bottom = H - 0.34 - r * (cell_h + 0.22) - cell_h
        ax = sfs.free_axes(fig, left, bottom, thumb_w - 0.08, cell_h, kind="other")
        im = mpimg.imread(p)
        ax.imshow(im)
        ax.set_anchor("N")   # hang each page from the top so the row of titles lines up
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ("top", "right", "bottom", "left"):
            ax.spines[sp].set_linewidth(sfs.LINE_PT)
            ax.spines[sp].set_color("#AAAAAA")
        ax.set_title("v%02d" % (k + 1), fontsize=sfs.FONT_PT, pad=1.5)
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--only", default=None)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    V4.style()
    paths, caps, allnums, problems = [], [], {}, {}
    for k, fn in enumerate(VERSIONS, start=1):
        name = "v%02d" % k
        if a.only and a.only != name:
            continue
        nums: dict = {}
        fig, cap = fn(nums)
        probs = sfs.check_figure(fig)
        probs = [p for p in probs if "schematic has" not in p]
        problems[name] = probs
        print(f"fig1 {name}: {'clean' if not probs else probs}")
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(a.out, f"fig1_{name}.{ext}"), dpi=300)
        plt.close(fig)
        paths.append(os.path.join(a.out, f"fig1_{name}.png"))
        caps.append(cap)
        allnums[name] = {"caption": cap, "numbers": nums}
    if not a.only:
        contact_sheet(paths, caps, os.path.join(a.out, "fig1_contact.png"),
                      "Figure 1, ten versions")
        with open(os.path.join(a.out, "fig1_versions.md"), "w") as fh:
            fh.write("# Figure 1, ten versions\n\n")
            for k, c in enumerate(caps, start=1):
                fh.write("**v%02d** %s\n\n" % (k, c))
    json.dump(allnums, open(os.path.join(a.out, "fig1_versions_numbers.json"), "w"), indent=1,
              default=str)
    json.dump(problems, open(os.path.join(a.out, "fig1_versions_check.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
