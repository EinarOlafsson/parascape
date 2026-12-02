"""ParaScape paper figures, version 7 (Einar, 2026-12-01): field conventions (precision-recall curves, small
multiples, confusion matrix, map coloured by cluster, community rings, dot matrix), few bars, full page.

fig1 "ParaScape labels genes from integrated data"
    strip + A schematic; B F1 of every data type alone (box plots, one point per label); C precision-recall
    on held-out genes, all labels pooled; D the same per label class (small multiples); E compartment
    confusion matrix (held-out genes, row-normalised)
fig2 "Clusters ParaScape finds"
    A gene map coloured by the best cluster for each label, with outlines; B rings of five clusters;
    C best-cluster metrics as a dot matrix (all 11 labels); D predicted probability of the cluster label
    for uncharacterised members against known members
figS A leave-one-data-type-out heatmap; B RNA-seq normalisation (box plots); C held-out crosslink and IP-MS
    pairs; D coarse known sets (dot matrix)

Data: infer_bench/E22_2026_12_01/run, cluster_fig_v7/data (v7_inputs.py), cluster_fig_v6/data
(v6_clusters.py), cluster_fig_v2/curated/data, cluster_fig_v4/data.

    python -I fig_label_transfer_v7.py [--out DIR] [--only fig1,fig2,figS]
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
# the repo copies only (one implementation; the cluster_fig_v* folders hold frozen copies)
for p in (os.path.dirname(os.path.dirname(HERE)), HERE):
    if p in sys.path:
        sys.path.remove(p)
    sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v5 as V5  # noqa: E402
sys.path.remove(HERE)
sys.path.insert(0, HERE)              # v5/v6 add the frozen folders; the repo stays first
import fig_label_transfer_v6 as V6  # noqa: E402

sfs = V4.sfs
import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm, Normalize, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v7"
E22 = V6.E22
V7DATA = os.path.join(OUT, "data")
V6DATA = "/media/carruthers/mnt2/parascape/cluster_fig_v6/data"
YGB = plt.get_cmap("YlGnBu")
GREY, PARA, ORTHO, ALONE = V6.GREY, V6.PARA, V6.ORTHO, V6.ALONE
SEQ, RNA = sfs.AMBER, sfs.TEAL
KNOWN, UNCHAR = V6.KNOWN, V6.UNCHAR
CURVES = [("ParaScape", PARA), ("sequence/structure", SEQ), ("RNA-seq alone", RNA), ("orthology", ORTHO),
          ("shuffled labels", GREY)]
CLUSTER_COLOURS = ["#B02418", "#E8912A", "#35A7DE", "#1E7D3C", "#6B3F9E", "#C2185B", "#2B4E9B", "#0A9878"]
RING_ROWS = [("ribosome_RNP", "ribosome/RNP"), ("PA28-20S proteasome", "proteasome"), ("host-facing", "host-facing"),
             ("mitochondrion", "mitochondrion"), ("PM - peripheral 1", "pellicle")]
PROB = {"ribosome_RNP": "hyperLOPIT niche (copied by orthology)", "mitochondrion": "hyperLOPIT niche (copied by orthology)",
        "PA28-20S proteasome": "complex (CORUM human, copied by orthology)", "host-facing": "host-facing (papers)",
        "PM - peripheral 1": "hyperLOPIT niche"}


def hbox(ax, y, vals, col, h=sfs.BAR_FRAC, rng=None):
    """Horizontal box (median, IQR, 5-95 % whiskers in black) with every value as a point."""
    vals = np.asarray(vals, float)
    vals = vals[np.isfinite(vals)]
    ax.boxplot([vals], positions=[y], widths=h, orientation="horizontal", patch_artist=True, showfliers=False, whis=(5, 95),
               medianprops=dict(color="black", lw=sfs.MEDIAN_LW), boxprops=dict(facecolor=col, edgecolor=col, lw=0.6,
                                                                              alpha=sfs.ALPHA),
               whiskerprops=dict(color="black", lw=0.8), capprops=dict(color="black", lw=0.8))
    rng = rng if rng is not None else np.random.default_rng(0)
    ax.scatter(vals, y + rng.uniform(-h * 0.35, h * 0.35, len(vals)), s=4, color=col, alpha=sfs.ALPHA, lw=0, zorder=3)


def letter(fig, x, y, s):
    V4.letter(fig, x, y, s)


# =============================================================================================== fig 1
def figure1(nums):
    W, H = 7.5, 6.75
    fig = sfs.figure(W, H)
    rng = np.random.default_rng(0)
    axS = sfs.free_axes(fig, 0.05, H - 0.60, W - 0.10, 0.55, kind="schematic")
    V4.workflow_strip(axS, {"Integrate", "Annotate", "Predict"}, W - 0.10)
    hA = 1.40
    axA = sfs.free_axes(fig, 0.15, H - 0.72 - hA, 4.30, hA, kind="schematic")
    V5.schematic_v5(axA, 4.30, hA)
    sfs.tight_schematic(axA)
    letter(fig, 0.02, H - 0.62, "A")

    # B every data type alone: horizontal boxes over the 11 labels
    L = pd.read_csv(os.path.join(E22, "f1_per_label_long.csv"))
    L = L.groupby(["method", "label"])["f1"].mean().reset_index()
    entries = [(k, v, ALONE) for k, v in V6.SINGLE.items()] + [("orthology", "orthology transfer", ORTHO),
                                                              ("ParaScape", V6.PARASCAPE, PARA),
                                                              ("shuffled labels", V6.SHUFFLED, GREY)]
    vals = {n: L[L["method"] == m]["f1"].to_numpy() for n, m, _c in entries}
    entries.sort(key=lambda e: np.median(vals[e[0]]))
    n = len(entries)
    bx, btop = 5.75, H - 0.78
    axB = sfs.free_axes(fig, bx, btop - n * sfs.SLOT_IN, 1.62, n * sfs.SLOT_IN, kind="other")
    for i, (name, _m, col) in enumerate(entries):
        hbox(axB, i, vals[name], col, rng=rng)
    axB.set_ylim(-0.5, n - 0.5)
    axB.set_xlim(-0.03, 1.0)
    axB.set_yticks(range(n))
    axB.set_yticklabels([e[0] for e in entries])
    axB.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    axB.set_xlabel("F1 score")
    letter(fig, 4.55, H - 0.62, "B")
    nums["B"] = {e[0]: {"median": round(float(np.median(vals[e[0]])), 3), "mean": round(float(np.mean(vals[e[0]])), 3),
                        "labels": int(len(vals[e[0]]))} for e in entries}

    # C precision-recall, all labels pooled
    C = pd.read_csv(os.path.join(V7DATA, "pr_curves.csv"))
    AP = pd.read_csv(os.path.join(V7DATA, "average_precision.csv")).set_index(["method", "group"])["average_precision"]
    ctop = H - 0.72 - hA - 0.45
    sq = 1.55
    axC = sfs.square_axes(fig, 0.50, ctop - sq, sq)
    hand = []
    for m, col in CURVES[::-1]:
        d = C[(C["method"] == m) & (C["group"] == "all labels")]
        axC.plot(d["recall"], d["precision"], color=col, lw=sfs.DATA_LW, alpha=sfs.ALPHA if m != "ParaScape" else 0.9)
    for m, col in CURVES:
        hand.append(Line2D([], [], color=col, lw=1.4, alpha=sfs.ALPHA, label=f"{m} ({AP[(m, 'all labels')]:.2f})"))
    axC.set_xlim(0, 1.0)
    axC.set_ylim(0, 1.02)
    axC.set_xticks([0, 0.5, 1.0])
    axC.set_yticks([0, 0.5, 1.0])
    axC.set_xticklabels(["0", "0.5", "1"])
    axC.set_yticklabels(["0", "0.5", "1"])
    axC.set_xlabel("Recall")
    axC.set_ylabel("Precision")
    fig.legend(handles=hand, loc="upper left", bbox_to_anchor=(0.30 / W, (ctop - sq - 0.42) / H), frameon=False,
               handlelength=1.2, title="average precision", title_fontsize=sfs.FONT_PT, alignment="left")
    letter(fig, 0.02, ctop + 0.20, "C")
    nums["C"] = {m: round(float(AP[(m, "all labels")]), 3) for m, _c in CURVES}

    # D small multiples per label class (3 rows x 2 columns, shared axes)
    s2 = 0.92
    dx = 2.55
    nums["D"] = {}
    for k, cl in enumerate(V5.CLASSES5):
        r, c = divmod(k, 2)
        ax = sfs.square_axes(fig, dx + c * (s2 + 0.10), ctop - s2 - r * (s2 + 0.30), s2)
        for m, col in CURVES[::-1]:
            d = C[(C["method"] == m) & (C["group"] == cl)]
            ax.plot(d["recall"], d["precision"], color=col, lw=0.9, alpha=sfs.ALPHA if m != "ParaScape" else 0.9)
        ax.set_xlim(0, 1.0)
        ax.set_ylim(0, 1.02)
        ax.set_xticks([0, 0.5, 1.0])
        ax.set_yticks([0, 0.5, 1.0])
        ax.tick_params(labelleft=(c == 0), labelbottom=(r == 2))
        ax.set_xticklabels(["0", "0.5", "1"])
        ax.set_yticklabels(["0", "0.5", "1"])
        ax.set_title(cl.replace("interaction modules", "interaction"), fontsize=sfs.FONT_PT, pad=2)
        if r == 2 and c == 0:
            ax.set_xlabel("Recall")
        if r == 1 and c == 0:
            ax.set_ylabel("Precision")
        nums["D"][cl] = {m: round(float(AP[(m, cl)]), 3) for m, _c in CURVES}
    letter(fig, dx - 0.40, ctop + 0.20, "D")

    # E confusion matrix
    G = pd.read_csv(os.path.join(V7DATA, "compartment_confusion_genes.csv"))
    order = ["nucleus", "cytosol", "mitochondrion", "apicoplast", "ER", "Golgi / vesicles", "apical secretory",
             "pellicle / PM / IMC"]
    from parascape import label_benchmark as LB
    X = pd.crosstab(G["known"], G["predicted"]).reindex(index=order, columns=order, fill_value=0)  # counts, legend
    R = LB.confusion_matrix(G, order).to_numpy(float)
    cell = 0.165
    etop = btop - n * sfs.SLOT_IN - 0.62
    ex = 5.52
    axE = sfs.heatmap_axes(fig, ex, etop - cell * len(order), len(order), len(order), cell_in=cell)
    axE.imshow(R, cmap=YGB, norm=Normalize(0, 1), aspect="auto", extent=(-0.5, len(order) - 0.5, len(order) - 0.5, -0.5))
    short = ["nucleus", "cytosol", "mitochondrion", "apicoplast", "ER", "Golgi/vesicles", "apical secretory",
             "pellicle/PM/IMC"]
    axE.set_yticks(range(len(order)))
    axE.set_yticklabels(short)
    axE.set_xticks(range(len(order)))
    axE.set_xticklabels(short, rotation=90)
    axE.set_ylabel("Known", labelpad=2)
    axE.set_xlabel("Predicted", labelpad=2)
    V5.heat_axes_off(axE)
    cbE = V5.colourbar(fig, (ex + cell * len(order) + 0.33, etop - cell * len(order), 0.07, cell * len(order)), YGB,
                       Normalize(0, 1), [0, 0.5, 1], ["0", "0.5", "1"], "Fraction")
    letter(fig, 4.55, etop + 0.22, "E")
    nums["E"] = {"genes": int(len(G)), "per_known": X.sum(axis=1).to_dict(),
                 "diagonal": {k: round(float(R[i, i]), 2) for i, k in enumerate(order)},
                 "accuracy": round(float(np.trace(X.to_numpy()) / X.to_numpy().sum()), 3)}
    return fig


# =============================================================================================== fig 2
def hull(ax, x, y, col):
    from scipy.spatial import ConvexHull
    from scipy.stats import gaussian_kde
    pts = np.c_[x, y]
    if len(pts) < 5:
        return
    # outline the densest 60 % of members around the density peak (members scattered elsewhere stay unoutlined)
    c = pts[np.argmax(gaussian_kde(pts.T)(pts.T))]
    dist = np.linalg.norm(pts - c, axis=1)
    core = pts[dist <= np.percentile(dist, 60)]
    if len(core) < 3:
        return
    h = ConvexHull(core)
    v = np.r_[h.vertices, h.vertices[:1]]
    ax.plot(core[v, 0], core[v, 1], color=col, lw=0.8, alpha=0.9, zorder=4)


def figure2(nums):
    W, H = 7.5, 8.15
    fig = sfs.figure(W, H)
    rng = np.random.default_rng(3)
    U = pd.read_csv(os.path.join(E22, "umap.csv"))
    best = pd.read_csv(os.path.join(E22, "best_cluster_per_label.csv"))
    v6 = pd.read_csv(os.path.join(V6DATA, "best_clusters.csv")).set_index("value")
    # A: map with each best cluster coloured and outlined
    names = {20: "ribosome/RNP", 24: "proteasome", 15: "host-facing", 13: "pellicle (PM)", 52: "micronemes",
             7: "oxidoreductases (EC 1)", 5: "mitosis (M phase)", 11: "mitochondrion"}
    clusters = [20, 24, 11, 13, 15, 52, 5, 7]
    size = 2.95
    top = H - 0.25
    axA = sfs.square_axes(fig, 0.32, top - size, size)
    axA.scatter(U["x"], U["y"], s=0.6, color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0, rasterized=True)
    hand = []
    for k, col in zip(clusters, CLUSTER_COLOURS):
        m = U["cluster"] == k
        axA.scatter(U.loc[m, "x"], U.loc[m, "y"], s=2.0, color=col, alpha=sfs.ALPHA, lw=0, rasterized=True, zorder=3)
        hull(axA, U.loc[m, "x"].to_numpy(), U.loc[m, "y"].to_numpy(), col)
        hand.append(Line2D([], [], ls="", marker="o", ms=4, color=col, alpha=sfs.ALPHA, label=names[k]))
    lo1, hi1 = U["x"].quantile([0.002, 0.998])
    lo2, hi2 = U["y"].quantile([0.002, 0.998])
    span = max(hi1 - lo1, hi2 - lo2) * 1.05
    cx_, cy_ = (lo1 + hi1) / 2, (lo2 + hi2) / 2
    axA.set_xlim(cx_ - span / 2, cx_ + span / 2)
    axA.set_ylim(cy_ - span / 2, cy_ + span / 2)
    axA.set_xticks([])
    axA.set_yticks([])
    axA.set_xlabel("UMAP 1")
    axA.set_ylabel("UMAP 2")
    axA.legend(handles=hand, loc="lower right", frameon=False, handletextpad=0.2, labelspacing=0.08, borderaxespad=0.15,
               handlelength=0.7)
    letter(fig, 0.02, H - 0.02, "A")
    nums["A"] = {names[k]: int((U["cluster"] == k).sum()) for k in clusters}

    # C dot matrix: rows = labels, columns = precision, recall, enrichment, cohesion (held-out genes)
    cols = [("heldout_precision", "precision"), ("heldout_recall", "recall"), ("heldout_enrichment", "enrichment"),
            ("cohesion", "cohesion")]
    nr = len(best)
    cw = 0.30
    rh = 0.20
    cx0 = 4.70
    ctop = top - 0.45
    axC = sfs.free_axes(fig, cx0, ctop - nr * rh, len(cols) * cw, nr * rh, kind="other")
    smax = best["size"].max()
    frac = Normalize(0, 1)
    enr = LogNorm(1, 30)
    for i, (_i, r) in enumerate(best.iterrows()):
        for j, (k, _l) in enumerate(cols):
            v = r[k]
            s = 10 + 70 * r["size"] / smax
            if not np.isfinite(v):
                axC.text(j, i, "×", ha="center", va="center", fontsize=sfs.FONT_PT)
                continue
            col = YGB(enr(max(v, 1))) if k == "heldout_enrichment" else YGB(frac(v))
            axC.scatter(j, i, s=s, color=col, edgecolor="#4D4D4D", lw=0.3, zorder=3)
    axC.set_xlim(-0.5, len(cols) - 0.5)
    axC.set_ylim(nr - 0.5, -0.5)
    axC.set_xticks(range(len(cols)))
    axC.set_xticklabels([c[1] for c in cols], rotation=45, ha="left", rotation_mode="anchor")
    axC.xaxis.tick_top()
    axC.set_yticks(range(nr))
    axC.set_yticklabels([V6.LABEL_SHORT[l] for l in best["label"]])
    axC.tick_params(length=0)
    V5.colourbar(fig, (cx0 + len(cols) * cw + 0.45, ctop - nr * rh, 0.07, nr * rh * 0.46), YGB, frac, [0, 0.5, 1],
                 ["0", "0.5", "1"], "Fraction")
    V5.colourbar(fig, (cx0 + len(cols) * cw + 0.45, ctop - nr * rh * 0.46, 0.07, nr * rh * 0.46), YGB, enr, [1, 3, 10, 30],
                 ["1", "3", "10", "30"], "Enrichment")
    sz = [Line2D([], [], ls="", marker="o", ms=np.sqrt(10 + 70 * g / smax), markerfacecolor="white",
                 markeredgecolor="#4D4D4D", markeredgewidth=0.3, label=f"{g}") for g in (50, 100, 200)]
    fig.legend(handles=sz, loc="upper left", bbox_to_anchor=(cx0 / W, (ctop - nr * rh - 0.08) / H), ncol=3, frameon=False,
               title="cluster size (genes)", title_fontsize=sfs.FONT_PT, alignment="left", handletextpad=0.2,
               columnspacing=0.8)
    letter(fig, cx0 - 1.45, H - 0.02, "C")
    nums["C"] = best[["label", "value", "cluster", "size", "cohesion", "heldout_precision", "heldout_recall",
                      "heldout_enrichment", "heldout_labelled_members"]].round(3).to_dict("records")

    # B rings: five clusters with real held-out metrics
    M = pd.read_csv(os.path.join(V6DATA, "best_cluster_members.csv"))
    idt = pd.read_csv(V4.IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["gene_name"]
    gnames = {g: n for g, n in idt.dropna().astype(str).items() if n not in ("N/A", "nan", "")}
    kp = V6.known_pairs()
    btop = top - size - 0.62
    rw, rhh = 1.46, 1.40
    nums["B"] = {}
    for i, (val, title) in enumerate(RING_ROWS):
        mem = M[M["value"] == val]
        ids = set(mem["gene_id"])
        E = [(a, b) for a, b in kp if a in ids and b in ids]
        deg = {g: 0 for g in ids}
        for a, b in E:
            deg[a] += 1
            deg[b] += 1
        car = sorted(mem.loc[mem["carries"], "gene_id"], key=lambda g: (-deg[g], g))[:6]
        unc = sorted(mem.loc[mem["uncharacterised"] & ~mem["carries"], "gene_id"], key=lambda g: (-deg[g], g))[:3]
        shown = car + unc
        ax = sfs.free_axes(fig, 0.05 + i * (rw + 0.03), btop - rhh, rw, rhh, kind="other")
        V6.ring(ax, shown, set(car), [(a, b) for a, b in E if a in shown and b in shown], gnames)
        ax.set_title(title, fontsize=sfs.FONT_PT, pad=0)
        nums["B"][title] = {"cluster": int(v6.loc[val, "cluster"]), "genes": int(v6.loc[val, "size"]),
                            "held_out_precision": round(float(v6.loc[val, "heldout_precision"]), 3),
                            "held_out_recall": round(float(v6.loc[val, "heldout_recall"]), 3),
                            "held_out_labelled": int(v6.loc[val, "heldout_labelled_members"])}
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=KNOWN, alpha=sfs.ALPHA, label="carries the label"),
                        Line2D([], [], ls="", marker="o", ms=4, color=UNCHAR, alpha=sfs.ALPHA, label="uncharacterised"),
                        Line2D([], [], color=GREY, lw=0.8, alpha=sfs.ALPHA, label="known interaction")],
               loc="lower left", bbox_to_anchor=(0.30 / W, (btop + 0.10) / H), ncol=3, frameon=False,
               columnspacing=1.2, handletextpad=0.3)
    letter(fig, 0.02, btop + 0.32, "B")

    # D probability of the cluster label: uncharacterised members vs known members
    rows = []
    for val, title in RING_ROWS:
        lab = PROB[val]
        z = np.load(os.path.join(V7DATA, "probabilities_" + "".join(ch if ch.isalnum() else "_" for ch in lab) + ".npz"),
                    allow_pickle=True)
        P, classes, ids = z["P"], list(z["classes"]), z["ids"]
        j = classes.index(str(val))
        pos = {g: i for i, g in enumerate(ids)}
        mem = M[M["value"] == val]
        kn = [P[pos[g], j] for g in mem.loc[mem["carries"], "gene_id"] if g in pos]
        un = [P[pos[g], j] for g in mem.loc[mem["uncharacterised"] & ~mem["carries"], "gene_id"] if g in pos]
        rows.append((title, np.array(kn, float), np.array(un, float)))
    nrow = len(rows)
    dtop = btop - rhh - 0.42
    dh = 2 * nrow * 0.17
    axD = sfs.free_axes(fig, 1.20, dtop - dh, 3.10, dh, kind="other")
    yt = []
    nums["D"] = {}
    for i, (title, kn, un) in enumerate(rows):
        y0 = 2 * i
        hbox(axD, y0, kn, GREY, h=0.75, rng=rng)
        hbox(axD, y0 + 1, un, UNCHAR, h=0.75, rng=rng)
        yt.append(y0 + 0.5)
        nums["D"][title] = {"known": int(len(kn)), "known_median": round(float(np.nanmedian(kn)), 3) if len(kn) else None,
                            "uncharacterised": int(len(un)),
                            "uncharacterised_median": round(float(np.nanmedian(un)), 3) if len(un) else None,
                            "uncharacterised_over_0.5": int((un >= 0.5).sum())}
    axD.set_ylim(2 * nrow - 0.4, -0.6)
    axD.set_yticks(yt)
    axD.set_yticklabels([r[0] for r in rows])
    axD.set_xlim(-0.03, 1.03)
    axD.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axD.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    axD.set_xlabel("Predicted probability of the label")
    axD.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="known members (ref.)"),
                        Patch(color=UNCHAR, alpha=sfs.ALPHA, lw=0, label="uncharacterised members")],
               loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0, handlelength=1.0)
    letter(fig, 0.02, dtop + 0.20, "D")
    return fig


# =============================================================================================== supplement
def supplement(nums):
    W, H = 7.5, 7.65
    fig = sfs.figure(W, H)
    rng = np.random.default_rng(2)
    kept, dropped, cols, loss, beyond, within, nulls, _lab = V4.leaveout_matrix()
    cell = 0.20
    top = H - 0.30
    hA = cell * len(kept)
    axA = sfs.heatmap_axes(fig, 1.50, top - hA, len(V4.CLASSES), len(kept), cell_in=cell)
    Mx = beyond.loc[kept, V4.CLASSES].to_numpy(float)
    vmax = float(np.ceil(np.nanmax(np.abs(Mx)) / 2) * 2)
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    axA.imshow(Mx, cmap=V6.DIVERGE, norm=norm, aspect="auto",
               extent=(-0.5, len(V4.CLASSES) - 0.5, len(kept) - 0.5, -0.5))
    axA.set_yticks(range(len(kept)))
    axA.set_yticklabels([f"{V4.DISPLAY[t]} ({int(cols.loc[t, 'columns'])})" for t in kept])
    axA.set_xticks(range(len(V4.CLASSES)))
    axA.set_xticklabels(V4.CLASSES, rotation=45, ha="right", rotation_mode="anchor")
    V5.heat_axes_off(axA)
    V5.colourbar(fig, (1.50 + cell * len(V4.CLASSES) + 0.42, top - hA, 0.07, hA), V6.DIVERGE, norm,
                 [-vmax, 0, vmax], [f"−{vmax:g}", "0 (random columns)", f"{vmax:g}"],
                 "Accuracy lost without\nthis data (F1, points)")
    letter(fig, 0.02, H - 0.02, "A")

    # B held-out crosslinks and IP-MS by prey rank (right of A)
    hC = 1.30
    cx = 4.65
    axC = sfs.cond_axes(fig, cx, top - hC - 0.40, 10, hC)
    T, g = V4.strata_trend()
    order = ["crosslinks", "top 5", "top 10", "top 20", "all"]
    axC.set_ylim(0.3, 60)
    V4.log_ticks(axC, [1, 10])
    for i, p in enumerate(order):
        d = T[T["pairs"] == p]
        V4.bars_points(axC, 2 * i, d["null_pct"], GREY, bottom=0.3, rng=rng)
        V4.bars_points(axC, 2 * i + 1, d["kept_pct"], ALONE, bottom=0.3, rng=rng)
        V4.group_line(axC, 2 * i, 2 * i + 1, p, 0.06, rotation=45)
    axC.set_xticks([])
    axC.set_ylabel("Pairs in the same module (%)")
    axC.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="random genes"),
                        Patch(color=ALONE, alpha=sfs.ALPHA, lw=0, label="map, interaction data left out")],
               loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.15, handlelength=1.0)
    letter(fig, cx - 0.60, H - 0.02, "B")

    # C known sets: dot matrix (columns = sets, grouped; rows = enrichment and pairs together)
    Sx = V4.sets_final()
    agg = Sx.groupby("set").agg(enr=("enrichment", "mean"), kept=("kept", "mean"), genes=("genes", "first"))
    groups = [("complexes, organelles", ["ribosome", "proteasome", "spliceosome", "OXPHOS", "IMC", "mito. ribosome"]),
              ("secretory", ["rhoptry", "dense granule", "microneme"]),
              ("hyperLOPIT compartments", [s for s in agg.index if s.startswith("LOPIT: ")]),
              ("crosslink modules", [s for s in agg.index if s.startswith("XL-MS module")])]
    groups = [(gname, sorted(m, key=lambda s: -agg.loc[s, "enr"])) for gname, m in groups]
    sets_ = [s for _g, m in groups for s in m]

    def short(s):
        if s.startswith("LOPIT: "):
            return V4.LOPIT_SHORT.get(s[7:], s[7:])
        if s.startswith("XL-MS module "):
            return s.split()[-1]
        return {"rhoptry": "ROP", "dense granule": "GRA", "microneme": "MIC"}.get(s, s)
    enr = LogNorm(1, 100)
    keptn = Normalize(0, 100)
    gmax = agg["genes"].max()
    cw = 0.205
    dtop = top - hA - 1.35
    axD = sfs.free_axes(fig, 1.30, dtop - 2 * 0.26, len(sets_) * cw, 2 * 0.26, kind="other")
    nums["C"] = {}
    for i, s_ in enumerate(sets_):
        sz = 6 + 50 * np.sqrt(agg.loc[s_, "genes"] / gmax)
        e = agg.loc[s_, "enr"]
        axD.scatter(i, 0, s=sz, color=YGB(enr(min(max(e, 1), 100))), edgecolor="#4D4D4D", lw=0.3)
        axD.scatter(i, 1, s=sz, color=YGB(keptn(100 * agg.loc[s_, "kept"])), edgecolor="#4D4D4D", lw=0.3)
        nums["C"][short(s_)] = {"genes": int(agg.loc[s_, "genes"]), "enrichment": round(float(e), 2),
                                "pairs_together_pct": round(float(100 * agg.loc[s_, "kept"]), 1)}
    axD.set_xlim(-0.5, len(sets_) - 0.5)
    axD.set_ylim(1.5, -0.5)
    axD.set_yticks([0, 1])
    axD.set_yticklabels(["enrichment", "pairs together"])
    axD.set_xticks(range(len(sets_)))
    axD.set_xticklabels([short(s_) for s_ in sets_], rotation=90)
    axD.tick_params(length=0)
    for sp in axD.spines.values():
        sp.set_visible(False)
    i0 = 0
    for gname, m in groups:
        V4.group_line(axD, i0, i0 + len(m) - 1, gname, 0.92)
        i0 += len(m)
    letter(fig, 0.02, dtop + 0.25, "C")

    # D normalisation: boxes over the 11 labels; keys of C beside it
    L = pd.read_csv(os.path.join(E22, "f1_per_label_long.csv")).groupby(["method", "label"])["f1"].mean().reset_index()
    norms = [("centred", "RNA centred", "centred"), ("vs control", "RNA vs control", "vs control"),
             ("centred + vs control", "RNA centred + vs control (current)", "centred + vs control (current)"),
             ("median/MAD", "RNA median/MAD", "median/MAD")]
    btop = dtop - 0.52 - 1.55
    hB = 1.35
    axB = sfs.cond_axes(fig, 0.55, btop - hB, 8, hB)
    axB.set_ylim(-0.03, 1.0)
    data, colsB = [], []
    nums["D"] = {}
    for gi, (grp, col) in enumerate((("all combined", PARA), ("RNA-seq alone", ALONE))):
        for nm, a, b in norms:
            m = f"all combined | {a}" if gi == 0 else f"RNA-seq only | {b}"
            v = L[L["method"] == m]["f1"].to_numpy()
            data.append(v)
            colsB.append(col)
            nums["D"].setdefault(grp, {})[nm] = round(float(np.median(v)), 3)
    sfs.cond_plot(axB, data, colors=colsB, kind="box", rng=rng)
    axB.set_xticks(range(8))
    axB.set_xticklabels([n[0] for n in norms] * 2, rotation=45, ha="right", rotation_mode="anchor")
    axB.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_ylabel("F1 score")
    axB.legend(handles=[Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="all data combined"),
                        Patch(color=ALONE, alpha=sfs.ALPHA, lw=0, label="RNA-seq alone")],
               loc="upper left", bbox_to_anchor=(1.04, 1.0), borderaxespad=0, handlelength=1.0)
    letter(fig, 0.02, btop + 0.20, "D")
    # keys for C
    kx = 4.35
    for k, (cm_norm, ticks, labels, title) in enumerate(
            ((enr, [1, 10, 100], ["1 (random)", "10", "100"], "Enrichment over random genes"),
             (keptn, [0, 50, 100], ["0", "50", "100"], "Pairs in the same module (%)"))):
        cax = fig.add_axes(sfs._rect(fig, kx, btop - 0.25 - k * 0.72, 2.2, 0.07))
        cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=cm_norm, cmap=YGB), cax=cax, orientation="horizontal")
        cb.set_ticks(ticks)
        cb.set_ticklabels(labels)
        cb.outline.set_linewidth(0.4)
        cb.ax.tick_params(length=2, width=0.6)
        cb.ax.set_title(title, fontsize=sfs.FONT_PT, pad=3, loc="left")
    sz = [Line2D([], [], ls="", marker="o", ms=np.sqrt(6 + 50 * np.sqrt(g_ / gmax)), markerfacecolor="white",
                 markeredgecolor="#4D4D4D", markeredgewidth=0.3, label=f"{g_}") for g_ in (10, 100, 1000)]
    fig.legend(handles=sz, loc="upper left", bbox_to_anchor=(kx / W, (btop - 1.45) / H), ncol=3, frameon=False,
               title="set size (genes)", title_fontsize=sfs.FONT_PT, alignment="left", handletextpad=0.2,
               columnspacing=0.8)
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--only", default="fig1,fig2,figS")
    args = ap.parse_args(argv)
    V4.style()
    path = os.path.join(args.out, "numbers_v7.json")
    allnums = json.load(open(path)) if os.path.exists(path) else {}
    for name, fn in (("fig1", figure1), ("fig2", figure2), ("figS", supplement)):
        if name not in args.only.split(","):
            continue
        nums = {}
        fig = fn(nums)
        probs = sfs.check_figure(fig)
        print(name, "check_figure:", probs if probs else "clean")
        for ext in ("png", "svg", "pdf"):
            fig.savefig(os.path.join(args.out, f"{name}.{ext}"), dpi=300)
        plt.close(fig)
        allnums[name] = nums
    json.dump(allnums, open(path, "w"), indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
