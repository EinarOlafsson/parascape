"""ParaScape paper figures, version 6 (Einar, 2026-12-01): held-out genes only, every data type alone,
precision by confidence, the best cluster for each label.

fig1 "ParaScape labels genes from integrated data"
    strip + A schematic; B F1 on held-out genes for every data type alone, orthology, ParaScape and
    shuffled labels (sorted; points = label classes); C precision per confidence bin (ParaScape,
    orthology); D F1 per label class (ParaScape, orthology, sequence/structure)
fig2 "The best cluster for each label"
    six rows (ribosome/RNP, proteasome, host-facing, mitochondrion, apicoplast, IMC): gene map with the
    cluster members, the ring of its top members, its held-out metrics; last panel: best-cluster
    precision and recall for every label
figS  A leave-one-data-type-out heatmap; B RNA-seq normalisations; C held-out crosslink and IP-MS pairs;
    D coarse known sets kept together (bars)

Data: infer_bench/E22_2026_12_01/run (held-out genes: summary, f1_per_label_long, confidence_bins_pooled,
umap, best_cluster_per_label), cluster_fig_v6/data (v6_clusters.py: best clusters for the six values,
cohesion), cluster_fig_v2/curated/data (leave-one-out, coarse sets), cluster_fig_v4/data (IP-MS strata).

    python -I fig_label_transfer_v6.py [--out DIR] [--only fig1,fig2,figS]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import textwrap

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
for p in (HERE, "/media/carruthers/mnt2/parascape/cluster_fig_v4", "/media/carruthers/mnt2/parascape/cluster_fig_v5"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v5 as V5  # noqa: E402

sfs = V4.sfs
import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v6"
E22 = "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run"
V6DATA = os.path.join(OUT, "data")
LABELS_DIR = "/media/carruthers/mnt2/parascape/labels/interaction_2026_11_25"

GREY = sfs.CONTROL
PARA, ORTHO, ALONE = sfs.BLUE, "#C2185B", sfs.LIGHTBLUE
KNOWN, UNCHAR = sfs.NAVY, sfs.TEAL
MEMBER_OTHER, NONMEMBER = "#A8A8A8", "#E6E6E6"
DIVERGE = LinearSegmentedColormap.from_list("rdbu_sat", ["#08306B", "#2F6FB0", "#FFFFFF", "#C2185B", "#67001F"])
PARASCAPE = "all combined | RNA vs control"
RNA_ALONE = "RNA-seq only | vs control"
SHUFFLED = "shuffled labels (all combined | RNA centred + vs control (current))"
SINGLE = {"RNA-seq": RNA_ALONE, "MS abundance": "MS abundance only", "IP-MS/proximity": "IP-MS / proximity only",
          "CRISPR fitness": "CRISPR fitness screens only", "crosslinks": "crosslinks only",
          "chromatin": "chromatin only", "ribosome profiling": "ribosome profiling only", "PTM": "PTM only",
          "conservation": "conservation only", "sequence/structure": "sequence / structure only"}
ROWS = [("ribosome_RNP", "ribosome/RNP"), ("PA28-20S proteasome", "proteasome"), ("host-facing", "host-facing"),
        ("mitochondrion", "mitochondrion"), ("apicoplast", "apicoplast"), ("IMC", "IMC")]
LABEL_SHORT = {"host-facing (papers)": "host-facing", "effect on host": "host effect",
               "hyperLOPIT niche": "hyperLOPIT", "compartment (papers)": "compartment",
               "enzymatic function (EC class)": "EC class", "cell-cycle phase": "cell cycle",
               "interaction module (STRING, measured in Toxoplasma)": "STRING",
               "interaction module (STRING, copied by orthology)": "STRING (orth.)",
               "complex (CORUM human, copied by orthology)": "CORUM",
               "KEGG pathway (copied by orthology)": "KEGG",
               "hyperLOPIT niche (copied by orthology)": "hyperLOPIT (orth.)"}


def per_class(method):
    L = pd.read_csv(os.path.join(E22, "f1_per_label_long.csv"))
    d = L[L["method"] == method].groupby("label")["f1"].mean()
    c = pd.Series({k: V5.V5_CLASS[k] for k in d.index})
    return d, d.groupby(c).mean()


def bars(ax, x, v, col, pts=None, rng=None, bottom=0.0):
    ax.bar(x, v - bottom, sfs.BAR_FRAC, bottom=bottom, color=col, alpha=sfs.ALPHA, lw=0, zorder=1)
    if pts is not None and len(pts) > 1:
        sfs.jitter_points(ax, x, np.asarray(pts, float), col, rng=rng)


# =============================================================================================== fig 1
def figure1(nums):
    W, H = 7.5, 7.05
    fig = sfs.figure(W, H)
    rng = np.random.default_rng(0)
    axS = sfs.free_axes(fig, 0.05, H - 0.60, W - 0.10, 0.55, kind="schematic")
    V4.workflow_strip(axS, {"Integrate", "Annotate", "Predict"}, W - 0.10)
    hA = 1.40
    axA = sfs.free_axes(fig, 0.15, H - 0.75 - hA, 4.95, hA, kind="schematic")
    V5.schematic_v5(axA, 4.95, hA)
    V4.letter(fig, 0.02, H - 0.65, "A")

    # B every data type alone
    S = pd.read_csv(os.path.join(E22, "summary.csv")).set_index("method")["f1"]
    entries = [(k, v, ALONE) for k, v in SINGLE.items()] + [("orthology", "orthology transfer", ORTHO),
                                                           ("ParaScape", PARASCAPE, PARA),
                                                           ("shuffled labels", SHUFFLED, GREY)]
    entries.sort(key=lambda e: S[e[1]])
    rtop = H - 0.75 - hA - 0.50
    hR = 1.30
    axB = sfs.cond_axes(fig, 0.55, rtop - hR, len(entries), hR)
    axB.set_ylim(-0.03, 1.0)
    nums["B"] = {}
    for i, (name, m, col) in enumerate(entries):
        _d, cls = per_class(m)
        bars(axB, i, float(S[m]), col, cls.values, rng)
        nums["B"][name] = {"f1": round(float(S[m]), 3), "classes": cls.round(3).to_dict()}
    axB.set_xticks(range(len(entries)))
    axB.set_xticklabels([e[0] for e in entries], rotation=45, ha="right", rotation_mode="anchor")
    axB.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_ylabel("F1 score")
    V4.letter(fig, 0.02, rtop + 0.25, "B")

    # C precision per confidence bin
    P = pd.read_csv(os.path.join(E22, "confidence_bins_pooled.csv"))
    binsl = ["0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"]
    cx = 4.40
    axC = sfs.cond_axes(fig, cx, rtop - hR, 10, hR)
    axC.set_ylim(0, 1.0)
    nums["C"] = {}
    for i, b in enumerate(binsl):
        for j, (name, m, col) in enumerate((("ParaScape", PARASCAPE, PARA), ("orthology", "orthology transfer", ORTHO))):
            r = P[(P["method"] == m) & (P["bin"] == b)].iloc[0]
            axC.bar(2 * i + j, r["precision"], sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
            nums["C"].setdefault(b, {})[name] = {"precision": round(float(r["precision"]), 3), "genes": int(r["genes"])}
        V4.group_line(axC, 2 * i, 2 * i + 1, b.replace("-", "–"), 0.06, rotation=45)
    axC.set_xticks([])
    axC.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axC.set_ylabel("Precision")
    axC.set_xlabel("Confidence", labelpad=34)
    axC.legend(handles=[Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="ParaScape"),
                        Patch(color=ORTHO, alpha=sfs.ALPHA, lw=0, label="orthology")],
               loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, borderaxespad=0.15, handlelength=1.0)
    V4.letter(fig, cx - 0.55, rtop + 0.25, "C")

    # D per label class
    dtop = rtop - hR - 1.30
    meths = [("ParaScape", PARASCAPE, PARA), ("orthology", "orthology transfer", ORTHO),
             ("sequence/structure", "sequence / structure only", ALONE)]
    axD = sfs.cond_axes(fig, 0.55, dtop - hR, 3 * len(V5.CLASSES5), hR)
    axD.set_ylim(-0.03, 1.0)
    per = {m: per_class(code) for m, code, _c in meths}
    nums["D"] = {}
    for i, c in enumerate(V5.CLASSES5):
        for j, (m, _code, col) in enumerate(meths):
            d, cls = per[m]
            pts = [v for k, v in d.items() if V5.V5_CLASS[k] == c]
            bars(axD, 3 * i + j, float(cls[c]), col, pts, rng)
            nums["D"].setdefault(c, {})[m] = round(float(cls[c]), 3)
        V4.group_line(axD, 3 * i, 3 * i + 2, c.replace("interaction modules", "interaction\nmodules")
                      .replace("cell-cycle phase", "cell-cycle\nphase"), 0.06)
    axD.set_xticks([])
    axD.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axD.set_ylabel("F1 score")
    axD.legend(handles=[Patch(color=c, alpha=sfs.ALPHA, lw=0, label=m) for m, _x, c in meths],
               loc="upper left", bbox_to_anchor=(1.03, 1.0), borderaxespad=0, handlelength=1.0)
    V4.letter(fig, 0.02, dtop + 0.25, "D")
    return fig


# =============================================================================================== fig 2
def known_pairs():
    s = set()
    for f in ("pairs_corum_copied_by_orthology.parquet", "pairs_string_measured_in_toxoplasma.parquet"):
        t = pd.read_parquet(os.path.join(LABELS_DIR, f), columns=["gene_a", "gene_b"])
        s |= {tuple(sorted((a, b))) for a, b in zip(t.gene_a, t.gene_b)}
    return s


def ring(ax, shown, carriers, edges, names):
    k = len(shown)
    ang = np.pi / 2 - 2 * np.pi * (np.arange(k) + 0.5) / k
    pos = {g: (np.cos(a), np.sin(a)) for g, a in zip(shown, ang)}
    for a_, b_ in edges:
        ax.plot([pos[a_][0], pos[b_][0]], [pos[a_][1], pos[b_][1]], color=GREY, lw=0.5, alpha=sfs.ALPHA, zorder=1)
    for g, a in zip(shown, ang):
        x, y = pos[g]
        ax.scatter(x, y, s=22, color=KNOWN if g in carriers else UNCHAR, alpha=sfs.ALPHA, lw=0, zorder=2)
        deg = np.degrees(a) % 360
        right = np.cos(a) >= 0
        ax.text(1.2 * x, 1.2 * y, names.get(g, g.replace("TGME49_", "")), rotation=deg if right else deg - 180,
                rotation_mode="anchor", ha="left" if right else "right", va="center", fontsize=sfs.SMALL_PT)
    bw, bh = (ax.get_position().width * ax.figure.get_size_inches()[0],
              ax.get_position().height * ax.figure.get_size_inches()[1])
    ax.set_ylim(-2.75, 2.75)
    ax.set_xlim(-2.75 * bw / bh, 2.75 * bw / bh)
    ax.patch.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def figure2(nums):
    W, H = 7.3, 11.3
    fig = sfs.figure(W, H)
    B = pd.read_csv(os.path.join(V6DATA, "best_clusters.csv")).set_index("value")
    M = pd.read_csv(os.path.join(V6DATA, "best_cluster_members.csv"))
    U = pd.read_csv(os.path.join(E22, "umap.csv"))
    idt = pd.read_csv(V4.IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["gene_name"]
    names = {g: n for g, n in idt.dropna().astype(str).items() if n not in ("N/A", "nan", "")}
    kp = known_pairs()
    lo1, hi1 = U["x"].quantile([0.002, 0.998])
    lo2, hi2 = U["y"].quantile([0.002, 0.998])
    span = max(hi1 - lo1, hi2 - lo2) * 1.06
    rowh, gap = 1.20, 0.10
    top = H - 0.42
    ux, rx, mx, ex = 0.42, 1.80, 4.25, 5.95
    nums["rows"] = {}
    axes_m, axes_e = [], []
    for i, (val, title) in enumerate(ROWS):
        y0 = top - (i + 1) * rowh - i * gap
        r = B.loc[val]
        mem = M[M["value"] == val]
        # (i) map
        ax = sfs.square_axes(fig, ux, y0, rowh)
        ax.scatter(U["x"], U["y"], s=0.4, color=NONMEMBER, lw=0, rasterized=True)
        g = U.merge(mem[["gene_id", "carries", "uncharacterised"]], on="gene_id")
        for sel, col, s in ((~g["carries"] & ~g["uncharacterised"], MEMBER_OTHER, 1.6),
                            (g["uncharacterised"] & ~g["carries"], UNCHAR, 2.2), (g["carries"], KNOWN, 2.2)):
            ax.scatter(g.loc[sel, "x"], g.loc[sel, "y"], s=s, color=col, alpha=sfs.ALPHA, lw=0, rasterized=True)
        ax.set_xlim((lo1 + hi1) / 2 - span / 2, (lo1 + hi1) / 2 + span / 2)
        ax.set_ylim((lo2 + hi2) / 2 - span / 2, (lo2 + hi2) / 2 + span / 2)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_ylabel(title, labelpad=4)
        if i == len(ROWS) - 1:
            ax.set_xlabel("UMAP 1")
        # (ii) ring: top carriers and uncharacterised members by known interactions inside the cluster
        ids = set(mem["gene_id"])
        deg = {gg: 0 for gg in ids}
        E = [(a, b) for a, b in kp if a in ids and b in ids]
        for a, b in E:
            deg[a] += 1
            deg[b] += 1
        car = sorted(mem.loc[mem["carries"], "gene_id"], key=lambda gg: (-deg[gg], gg))[:7]
        unc = sorted(mem.loc[mem["uncharacterised"] & ~mem["carries"], "gene_id"], key=lambda gg: (-deg[gg], gg))[:3]
        shown = car + unc
        axr = sfs.free_axes(fig, rx, y0, 2.0, rowh, kind="other")
        ring(axr, shown, set(car), [(a, b) for a, b in E if a in shown and b in shown], names)
        # (iii) metrics on held-out genes
        axm = sfs.cond_axes(fig, mx, y0 + 0.08, 5, rowh - 0.16)
        axm.set_ylim(0, 1.05)
        vals = [(r["heldout_base_rate"], GREY), (r["heldout_precision"], PARA), (r["random_recall"], GREY),
                (r["heldout_recall"], PARA), (r["cohesion"], PARA)]
        for j, (v, col) in enumerate(vals):
            if np.isfinite(v):
                axm.bar(j, v, sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
        axm.set_xticks([])
        axm.set_yticks([0, 0.5, 1.0])
        axe = sfs.cond_axes(fig, ex, y0 + 0.08, 2, rowh - 0.16)
        V4.log_ticks(axe, [1, 10, 100])
        axe.set_ylim(0.5, 100)
        axe.bar(0, 1 - 0.5, sfs.BAR_FRAC, bottom=0.5, color=GREY, alpha=sfs.ALPHA, lw=0)
        if np.isfinite(r["heldout_enrichment"]):
            axe.bar(1, r["heldout_enrichment"] - 0.5, sfs.BAR_FRAC, bottom=0.5, color=PARA, alpha=sfs.ALPHA, lw=0)
        axe.set_xticks([])
        axes_m.append(axm)
        axes_e.append(axe)
        if i == 0:
            V4.letter(fig, 0.02, y0 + rowh + 0.30, "A")
        nums["rows"][title] = {k: (round(float(r[k]), 3) if isinstance(r[k], (float, np.floating)) else int(r[k]))
                               for k in ("size", "cohesion", "uncharacterised_members", "heldout_labelled_members",
                                         "heldout_carrying", "heldout_value_genes", "heldout_precision",
                                         "heldout_recall", "heldout_enrichment", "heldout_base_rate", "random_recall",
                                         "dev_precision", "dev_recall", "dev_f1", "dev_enrichment")}
        nums["rows"][title]["label"] = B.loc[val, "label"]
        nums["rows"][title]["carriers_in_cluster"] = int(mem["carries"].sum())
        nums["rows"][title]["ring"] = {"carriers": len(car), "uncharacterised": len(unc), "edges": len(
            [1 for a, b in E if a in shown and b in shown])}
    axm, axe = axes_m[-1], axes_e[-1]
    for j0, j1, lab in ((0, 1, "precision"), (2, 3, "recall"), (4, 4, "cohesion")):
        V4.group_line(axm, j0, j1, lab, 0.06, rotation=45)
    V4.group_line(axe, 0, 1, "enrichment", 0.06, rotation=45)
    axes_m[len(ROWS) // 2].set_ylabel("Fraction", labelpad=2)
    axes_e[len(ROWS) // 2].set_ylabel("Enrichment over random genes", labelpad=2)
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=KNOWN, alpha=sfs.ALPHA, label="carries the label"),
                        Line2D([], [], ls="", marker="o", ms=4, color=UNCHAR, alpha=sfs.ALPHA, label="uncharacterised"),
                        Line2D([], [], ls="", marker="o", ms=4, color=MEMBER_OTHER, alpha=sfs.ALPHA,
                               label="other member"),
                        Line2D([], [], color=GREY, lw=0.8, alpha=sfs.ALPHA, label="known interaction"),
                        Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="random genes"),
                        Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="cluster")],
               loc="upper left", bbox_to_anchor=(0.30 / W, (H - 0.02) / H), ncol=6, frameon=False,
               handlelength=1.0, columnspacing=0.9, handletextpad=0.4)

    # B summary: best-cluster precision and recall for every label (held-out genes)
    C = pd.read_csv(os.path.join(E22, "best_cluster_per_label.csv"))
    sb = top - len(ROWS) * rowh - (len(ROWS) - 1) * gap - 1.00
    axs = sfs.cond_axes(fig, 0.55, sb - 1.10, 2 * len(C), 1.10)
    axs.set_ylim(0, 1.05)
    nums["B"] = {}
    for i, (_i, r) in enumerate(C.iterrows()):
        for j, (k, col) in enumerate((("heldout_precision", PARA), ("heldout_recall", sfs.NAVY))):
            if np.isfinite(r[k]):
                axs.bar(2 * i + j, r[k], sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
        V4.group_line(axs, 2 * i, 2 * i + 1, LABEL_SHORT[r["label"]], 0.06, rotation=45)
        nums["B"][LABEL_SHORT[r["label"]]] = {"value": r["value"], "cluster": int(r["cluster"]),
                                              "precision": r["heldout_precision"], "recall": r["heldout_recall"],
                                              "labelled": int(r["heldout_labelled_members"])}
    axs.set_xticks([])
    axs.set_yticks([0, 0.5, 1.0])
    axs.set_ylabel("Fraction")
    axs.legend(handles=[Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="precision"),
                        Patch(color=sfs.NAVY, alpha=sfs.ALPHA, lw=0, label="recall")],
               loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0, handlelength=1.0)
    V4.letter(fig, 0.02, sb + 0.25, "B")
    return fig


# =============================================================================================== supplement
def supplement(nums):
    W, H = 7.5, 8.3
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
    axA.imshow(Mx, cmap=DIVERGE, norm=norm, aspect="auto", extent=(-0.5, len(V4.CLASSES) - 0.5, len(kept) - 0.5, -0.5))
    axA.set_yticks(range(len(kept)))
    axA.set_yticklabels([f"{V4.DISPLAY[t]} ({int(cols.loc[t, 'columns'])})" for t in kept])
    axA.set_xticks(range(len(V4.CLASSES)))
    axA.set_xticklabels(V4.CLASSES, rotation=45, ha="right", rotation_mode="anchor")
    V5.heat_axes_off(axA)
    V5.colourbar(fig, (1.50 + cell * len(V4.CLASSES) + 0.42, top - hA, 0.08, hA), DIVERGE, norm,
                 [-vmax, 0, vmax], [f"−{vmax:g}", "0 (random columns)", f"{vmax:g}"],
                 "Accuracy lost without\nthis data (F1, points)")
    V4.letter(fig, 0.02, H - 0.02, "A")

    # B normalisation
    S = pd.read_csv(os.path.join(E22, "summary.csv")).set_index("method")["f1"]
    norms = [("centred", "RNA centred", "centred"), ("vs control", "RNA vs control", "vs control"),
             ("centred + vs control", "RNA centred + vs control (current)", "centred + vs control (current)"),
             ("median/MAD", "RNA median/MAD", "median/MAD")]
    bx = 5.05
    hB = 1.30
    axB = sfs.cond_axes(fig, bx, top - hB, 8, hB)
    axB.set_ylim(-0.03, 1.0)
    nums["B"] = {}
    for gi, (grp, col) in enumerate((("all combined", PARA), ("RNA-seq alone", ALONE))):
        for j, (nm, a, b) in enumerate(norms):
            m = f"all combined | {a}" if gi == 0 else f"RNA-seq only | {b}"
            _d, cls = per_class(m)
            bars(axB, 4 * gi + j, float(S[m]), col, cls.values, rng)
            nums["B"].setdefault(grp, {})[nm] = round(float(S[m]), 3)
    axB.set_xticks(range(8))
    axB.set_xticklabels([n[0] for n in norms] * 2, rotation=45, ha="right", rotation_mode="anchor")
    axB.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_ylabel("F1 score")
    axB.legend(handles=[Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="all data combined"),
                        Patch(color=ALONE, alpha=sfs.ALPHA, lw=0, label="RNA-seq alone")],
               loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, borderaxespad=0.15, handlelength=1.0)
    V4.letter(fig, bx - 0.55, H - 0.02, "B")

    # C held-out crosslinks and IP-MS by prey rank
    ctop = top - hA - 1.25
    hC = 1.30
    axC = sfs.cond_axes(fig, 0.55, ctop - hC, 10, hC)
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
                        Patch(color=ALONE, alpha=sfs.ALPHA, lw=0, label="ParaScape, interaction data left out")],
               loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.15, handlelength=1.0)
    V4.letter(fig, 0.02, ctop + 0.50, "C")

    # D coarse known sets: bars, grouped, log axis, dotted line at random genes
    Sx = V4.sets_final()
    agg = Sx.groupby("set").agg(enr=("enrichment", "mean"), genes=("genes", "first"))
    groups = [("complexes and organelles", ["ribosome", "proteasome", "spliceosome", "OXPHOS", "IMC", "mito. ribosome"]),
              ("secretory organelles", ["rhoptry", "dense granule", "microneme"]),
              ("hyperLOPIT compartments", [s for s in agg.index if s.startswith("LOPIT: ")]),
              ("crosslink modules", [s for s in agg.index if s.startswith("XL-MS module")])]
    groups = [(gname, sorted(m, key=lambda s: -agg.loc[s, "enr"])) for gname, m in groups]
    order = [s for _g, m in groups for s in m]
    dtop = ctop - hC - 1.25
    axD = sfs.cond_axes(fig, 0.75, dtop - hC, len(order), hC)
    axD.set_ylim(0.3, 150)
    V4.log_ticks(axD, [1, 10, 100])
    for i, s in enumerate(order):
        V4.bars_points(axD, i, Sx[Sx["set"] == s]["enrichment"].to_numpy(), PARA, bottom=0.3, rng=rng)
    axD.axhline(1, **sfs.REFLINE, zorder=0)

    def short(s):
        if s.startswith("LOPIT: "):
            return V4.LOPIT_SHORT.get(s[7:], s[7:])
        if s.startswith("XL-MS module "):
            return s.split()[-1]
        return {"rhoptry": "ROP", "dense granule": "GRA", "microneme": "MIC"}.get(s, s)
    axD.set_xticks(range(len(order)))
    axD.set_xticklabels([short(s) for s in order], rotation=90)
    i0 = 0
    for gname, m in groups:
        V4.group_line(axD, i0, i0 + len(m) - 1, gname if len(m) > 3 else "secretory", 0.98)
        i0 += len(m)
    axD.set_ylabel("Enrichment over\nrandom genes")
    axD.legend(handles=[Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="gene map"),
                        Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="random genes (= 1)")],
               loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, borderaxespad=0.15, handlelength=1.4)
    V4.letter(fig, 0.02, dtop + 0.50, "D")
    nums["D"] = {short(s): round(float(agg.loc[s, "enr"]), 2) for s in order}
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--only", default="fig1,fig2,figS")
    args = ap.parse_args(argv)
    V4.style()
    path = os.path.join(args.out, "numbers_v6.json")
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
