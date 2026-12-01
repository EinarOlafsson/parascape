"""ParaScape paper figures, version 5: label transfer (Einar, 2026-12-01).

fig1 "ParaScape learns gene labels from integrated data"
    strip + A schematic (data tiles -> matrix -> model -> labelled genes with confidence)
    B held-out gene families: mean F1 across labels per method (points = labels)
    C F1 per label class x method (heatmap, white -> navy, shuffled-label baseline on the colour bar)
    D precision against the share of held-out genes labelled
fig2 "ParaScape anticipates later discoveries"
    A time-split schematic
    B localisation, precision of the top 25 % of calls per forward window, bootstrap 95 % CI
    C host-facing, the same
    D gene map: uncharacterised genes coloured by their predicted compartment (top 25 % confidence)
    E four module rings, members predicted by ParaScape marked
figS supplementary: data types (leave one out), coarse sets, IP-MS by prey rank, essentiality forward test

Data: the label-transfer benchmark run (held-out families: infer_bench/E18_2026_12_01/run), the dated
forward test (infer_bench/E21_2026_12_01/run), v5_inputs.py outputs (cluster_fig_v5/data), the curated
clustering run (cluster_fig_v2/curated/data) and cluster_fig_v4/data (IP-MS strata).
ParaScape = the stacked model without the orthology input (stack_all), the same model in both figures.

    python -I fig_label_transfer_v5.py [--out DIR]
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
for p in (HERE, "/media/carruthers/mnt2/parascape/cluster_fig_v4"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402

sfs = V4.sfs
import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle, FancyArrowPatch  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v5"
E18 = "/media/carruthers/mnt2/parascape/infer_bench/E18_2026_12_01/run"
E21 = "/media/carruthers/mnt2/parascape/infer_bench/E21_2026_12_01/run"
V5DATA = os.path.join(OUT, "data")
NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"

GREY = sfs.CONTROL
METHOD = {"ParaScape": ("stack_all", sfs.BLUE), "orthology": ("ortho", "#C2185B"),
          "sequence": ("esm_1nn", sfs.AMBER), "RNA-seq alone": ("gbm:rna_centred", sfs.TEAL)}
NAVY_MAP = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#9CC3E4", "#2F6FB0", "#0B1F4D"])
DIVERGE = LinearSegmentedColormap.from_list("blue_white_magenta", ["#0A4F8A", "#FFFFFF", "#A3155A"])
V5_CLASS = {"hyperLOPIT niche": "location", "compartment (papers)": "location",
            "hyperLOPIT niche (copied by orthology)": "location",
            "complex (CORUM human, copied by orthology)": "complexes",
            "enzymatic function (EC class)": "function", "KEGG pathway (copied by orthology)": "function",
            "host-facing (papers)": "host-facing", "effect on host": "host-facing",
            "interaction module (STRING, measured in Toxoplasma)": "interaction modules",
            "interaction module (STRING, copied by orthology)": "interaction modules",
            "cell-cycle phase": "cell-cycle phase"}
CLASSES5 = ["location", "complexes", "function", "host-facing", "interaction modules", "cell-cycle phase"]
COMPARTMENT_COLOURS = {"nucleus": "#B02418", "cytosol": "#E8912A", "mitochondrion": "#35A7DE",
                       "apical secretory": "#1E7D3C", "pellicle / PM / IMC": "#6B3F9E", "ER": "#C2185B",
                       "Golgi / vesicles": "#2B4E9B", "apicoplast": "#0A9878"}


def heat_axes_off(ax):
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)


def colourbar(fig, rect, cmap, norm, ticks, labels, title):
    cax = fig.add_axes(sfs._rect(fig, *rect))
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_ticks(ticks)
    cb.set_ticklabels(labels)
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(length=2, width=0.6)
    cb.set_label(title, labelpad=3)
    cax.yaxis.set_label_position("left")
    return cb


# =============================================================================================== data
def heldout_scores():
    S = pd.read_csv(os.path.join(E18, "scores.csv"))
    S = S[S["split"] == "label"]
    rows = []
    for name, (code, _c) in METHOD.items():
        d = S[(S["arm"] == "real") & (S["method"] == code)].groupby("label")["f1"].mean()
        rows += [{"method": name, "label": k, "f1": v} for k, v in d.items()]
    d = S[(S["arm"] == "shuffled labels") & (S["method"] == "stack_all")].groupby("label")["f1"].mean()
    rows += [{"method": "shuffled labels", "label": k, "f1": v} for k, v in d.items()]
    return pd.DataFrame(rows)


def forward():
    f = pd.read_csv(os.path.join(E21, "forward_scores.csv"))
    rng = np.random.default_rng(0)
    chance = {}
    for (w, c), g in f.groupby(["window", "class"]):
        r = g.iloc[0]
        n, p = int(r["test_genes"]), float(r["base_rate"])
        b = rng.binomial(n, p, 2000) / n           # bootstrap of a proportion over the test genes
        chance[(w, c)] = (p, float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5)))
    return f, chance


def uncharacterised_ids():
    n = pd.read_parquet(NODES, columns=["gene_id", "product", "lit_n_papers"])
    u = n["product"].astype(str).str.lower().str.contains(r"hypothetical|uncharacteri|unknown function", regex=True) \
        & (pd.to_numeric(n["lit_n_papers"], errors="coerce").fillna(0) == 0)
    return set(n.loc[u, "gene_id"].astype(str))


def coarse(niche):
    import re
    k = re.sub(r"\s+\d+$", "", str(niche))
    k = {"60S ribosome": "cytosol", "40S ribosome": "cytosol", "19S proteasome": "cytosol", "20S proteasome": "cytosol",
         "nucleolus": "nucleus"}.get(k, k)
    return COARSE_MAP.get(k, k)


COARSE_MAP = {"nucleus - chromatin": "nucleus", "nucleus - non-chromatin": "nucleus", "cytosol": "cytosol",
              "mitochondrion - membranes": "mitochondrion", "mitochondrion - soluble": "mitochondrion",
              "rhoptries": "apical secretory", "micronemes": "apical secretory", "dense granules": "apical secretory",
              "apical": "apical secretory", "conoid": "apical secretory", "IMC": "pellicle / PM / IMC",
              "PM - integral": "pellicle / PM / IMC", "PM - peripheral": "pellicle / PM / IMC",
              "basal complex": "pellicle / PM / IMC", "tubulin cytoskeleton": "pellicle / PM / IMC", "ER": "ER",
              "Golgi": "Golgi / vesicles", "endomembrane vesicles": "Golgi / vesicles", "apicoplast": "apicoplast"}


# =============================================================================================== schematics
def model_tile(ax, x, y, s):
    """Several per-data-type learners feeding one combiner."""
    cols = [V4.TILE_TEAL, V4.TILE_PINK, V4.TILE_YELLOW, V4.TILE_BLUE]
    for i, c in enumerate(cols):
        yy = y + (0.14 + 0.2 * i) * s
        ax.add_patch(Rectangle((x + 0.12 * s, yy), 0.22 * s, 0.12 * s, color=c, lw=0))
        ax.plot([x + 0.34 * s, x + 0.62 * s], [yy + 0.06 * s, y + 0.5 * s], color=V4.LINE, lw=0.5)
    ax.add_patch(Rectangle((x + 0.62 * s, y + 0.38 * s), 0.24 * s, 0.24 * s, facecolor="white", edgecolor="#1B2A5E",
                           lw=0.9))


def labels_tile(ax, x, y, s):
    """Genes with a predicted label (colour chip) and a confidence bar."""
    chips = [V4.TILE_TEAL, V4.TILE_PINK, V4.TILE_TEAL, V4.TILE_YELLOW, V4.TILE_BLUE]
    conf = [0.95, 0.8, 0.62, 0.45, 0.3]
    for i, (c, v) in enumerate(zip(chips, conf)):
        yy = y + (0.80 - 0.15 * i) * s
        ax.scatter([x + 0.13 * s], [yy], s=6, color="#4D4D4D", lw=0, zorder=3)
        ax.add_patch(Rectangle((x + 0.22 * s, yy - 0.045 * s), 0.14 * s, 0.09 * s, color=c, lw=0))
        ax.add_patch(Rectangle((x + 0.44 * s, yy - 0.03 * s), 0.46 * s, 0.06 * s, facecolor="none", edgecolor=V4.INK_OFF,
                               lw=0.4))
        ax.add_patch(Rectangle((x + 0.44 * s, yy - 0.03 * s), 0.46 * s * v, 0.06 * s, color="#1B2A5E", lw=0))


def schematic_v5(ax, W_, H_):
    ax.set_xlim(0, W_)
    ax.set_ylim(0, H_)
    ax.set_axis_off()
    s = 0.42
    kinds = ["RNA-seq", "MS", "IP-MS", "crosslinks", "chromatin", "structure"]
    ytop, ybot = H_ - s - 0.02, H_ - 2 * s - 0.30
    for i, k in enumerate(kinds):
        x = 0.02 + (i % 3) * (s + 0.22)
        y = ytop if i < 3 else ybot
        on = k != "chromatin"
        V4.tile(ax, x, y, s, k, active=on)
        V4.data_tile(ax, k, x, y, s, active=on)
    S = 0.62
    ym = (ytop + ybot + s) / 2 - S / 2
    mx = 0.02 + 3 * (s + 0.22) + 0.25
    V4.arrow(ax, (mx - 0.28, ym + S / 2), (mx - 0.05, ym + S / 2))
    V4.tile(ax, mx, ym, S, "matrix")
    rng = np.random.default_rng(1)
    cols = [V4.TILE_TEAL] * 3 + [V4.TILE_PINK] * 2 + [V4.TILE_YELLOW, V4.TILE_BLUE]
    for i in range(7):
        for j in range(7):
            ax.add_patch(Rectangle((mx + 0.06 * S + j * 0.126 * S, ym + 0.06 * S + i * 0.126 * S), 0.11 * S, 0.11 * S,
                                   color=cols[j], alpha=float(rng.uniform(0.2, 0.9)), lw=0))
    gx = mx + S + 0.30
    V4.arrow(ax, (mx + S + 0.05, ym + S / 2), (gx - 0.05, ym + S / 2))
    V4.tile(ax, gx, ym, S, "model")
    model_tile(ax, gx, ym, S)
    lx = gx + S + 0.30
    V4.arrow(ax, (gx + S + 0.05, ym + S / 2), (lx - 0.05, ym + S / 2))
    V4.tile(ax, lx, ym, S, "labels")
    labels_tile(ax, lx, ym, S)


def timeline_schematic(ax, W_, H_):
    """Known before the cut-off year, tested after; datasets published after it are removed (crossed out)."""
    ax.set_xlim(0, W_)
    ax.set_ylim(0, H_)
    ax.set_axis_off()
    x0, x1, xc = 0.05, W_ - 0.05, W_ * 0.55
    yt = 0.38
    V4.arrow(ax, (x0, yt), (x1, yt))
    ax.plot([xc, xc], [yt - 0.08, H_ - 0.20], color="black", lw=0.8, ls=(0, (2, 1.5)))
    ax.text(xc, H_ - 0.02, "cut-off", ha="center", va="top", fontsize=sfs.FONT_PT)
    bw = 0.22
    yb = H_ - 0.52
    for i in range(3):
        ax.add_patch(Rectangle((x0 + 0.12 + i * 0.33, yb), bw, bw, facecolor="#E4E4E4", edgecolor=V4.LINE, lw=0.5))
    for i in range(2):
        bx = xc + 0.20 + i * 0.33
        ax.add_patch(Rectangle((bx, yb), bw, bw, facecolor="#E4E4E4", edgecolor=V4.LINE, lw=0.5))
        ax.plot([bx, bx + bw], [yb, yb + bw], color="black", lw=0.8)
        ax.plot([bx, bx + bw], [yb + bw, yb], color="black", lw=0.8)
    gy = yt + 0.16
    for i in range(6):
        ax.scatter([x0 + 0.12 + i * 0.165], [gy + 0.07 * (i % 2)], s=14,
                   color=[V4.TILE_TEAL, V4.TILE_PINK, V4.TILE_YELLOW][i % 3], lw=0)
    for i in range(4):
        ax.scatter([xc + 0.18 + i * 0.2], [gy + 0.07 * (i % 2)], s=14, facecolor="white", edgecolor="#1B2A5E", lw=0.8)
    ax.text((x0 + xc) / 2, yt - 0.07, "known", ha="center", va="top", fontsize=sfs.FONT_PT)
    ax.text((xc + x1) / 2, yt - 0.07, "tested", ha="center", va="top", fontsize=sfs.FONT_PT)
    V4.tight_schematic(ax) if hasattr(V4, "tight_schematic") else sfs.tight_schematic(ax)


# =============================================================================================== fig 1
def figure1(nums):
    W, H = 7.75, 5.15
    fig = sfs.figure(W, H)
    axS = sfs.free_axes(fig, 0.05, H - 0.60, W - 0.10, 0.55, kind="schematic")
    V4.workflow_strip(axS, {"Integrate", "Annotate", "Predict"}, W - 0.10)
    hA = 1.40
    axA = sfs.free_axes(fig, 0.15, H - 0.75 - hA, 4.95, hA, kind="schematic")
    schematic_v5(axA, 4.95, hA)
    V4.letter(fig, 0.02, H - 0.65, "A")

    T = heldout_scores()
    order = ["shuffled labels", "orthology", "sequence", "RNA-seq alone", "ParaScape"]
    cols = [GREY] + [METHOD[m][1] for m in order[1:]]
    rtop = H - 0.75 - hA - 0.65
    hR = 1.35
    axB = sfs.cond_axes(fig, 0.55, rtop - hR, len(order), hR)
    axB.set_ylim(-0.03, 1.0)
    rng = np.random.default_rng(0)
    for i, (m, c) in enumerate(zip(order, cols)):
        V4.bars_points(axB, i, T[T["method"] == m]["f1"], c, rng=rng)
    axB.set_xticks(range(len(order)))
    axB.set_xticklabels(order, rotation=45, ha="right", rotation_mode="anchor")
    axB.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_ylabel("F1 score")
    V4.letter(fig, 0.02, rtop + 0.50, "B")
    nums["B"] = {m: {"mean": round(float(T[T["method"] == m]["f1"].mean()), 3), "labels": int((T["method"] == m).sum())}
                 for m in order}

    # C heatmap: label classes x methods
    T["class"] = T["label"].map(V5_CLASS)
    meths = ["ParaScape", "orthology", "sequence"]
    M = T[T["method"].isin(meths)].groupby(["class", "method"])["f1"].mean().unstack().loc[CLASSES5, meths]
    base = float(T[T["method"] == "shuffled labels"]["f1"].mean())
    cell = 0.22
    cx = 2.95
    axC = sfs.heatmap_axes(fig, cx, rtop - cell * len(CLASSES5), len(meths), len(CLASSES5), cell_in=cell)
    norm = Normalize(0, 1)
    axC.imshow(M.to_numpy(float), cmap=NAVY_MAP, norm=norm, aspect="auto",
               extent=(-0.5, len(meths) - 0.5, len(CLASSES5) - 0.5, -0.5))
    axC.set_yticks(range(len(CLASSES5)))
    axC.set_yticklabels(CLASSES5)
    axC.set_xticks(range(len(meths)))
    axC.set_xticklabels(meths, rotation=45, ha="right", rotation_mode="anchor")
    heat_axes_off(axC)
    colourbar(fig, (cx + cell * len(meths) + 0.42, rtop - cell * len(CLASSES5), 0.08, cell * len(CLASSES5)), NAVY_MAP,
              norm, [base, 0.5, 1.0], [f"{base:.2f} (shuffled labels)", "0.5", "1"], "F1 score")
    V4.letter(fig, 1.85, rtop + 0.50, "C")
    nums["C"] = {"F1": M.round(3).to_dict("index"), "shuffled_labels_mean": round(base, 3)}

    # D precision vs genes labelled
    Cv = pd.read_csv(os.path.join(V5DATA, "precision_coverage.csv"))
    sq = 1.35
    dx = 5.75
    axD = sfs.square_axes(fig, dx, rtop - sq, sq)
    sh = Cv[Cv["arm"] == "shuffled labels"].groupby("labelled_pct")["precision"].mean()
    axD.plot(sh.index, sh.values, color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
    hand = [Line2D([], [], color=GREY, lw=1.2, alpha=sfs.ALPHA, label="shuffled labels")]
    curves = {}
    for m in ["orthology", "sequence", "ParaScape"]:
        code, col = METHOD[m]
        d = Cv[(Cv["arm"] == "real") & (Cv["method"] == code)].groupby("labelled_pct")["precision"].mean()
        axD.plot(d.index, d.values, color=col, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
        hand.append(Line2D([], [], color=col, lw=1.2, alpha=sfs.ALPHA, label=m))
        curves[m] = {int(k): round(float(v), 3) for k, v in d.items() if k in (10, 25, 50, 100)}
    curves["shuffled labels"] = {int(k): round(float(v), 3) for k, v in sh.items() if k in (10, 25, 50, 100)}
    axD.set_xlim(0, 103)
    axD.set_ylim(0, 1.0)
    axD.set_xticks([0, 25, 50, 75, 100])
    axD.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axD.set_xlabel("Genes labelled (%)")
    axD.set_ylabel("Precision")
    axD.legend(handles=hand[::-1], loc="lower left", bbox_to_anchor=(-0.22, 1.0), ncol=2, borderaxespad=0.15,
               handlelength=1.2, columnspacing=0.8)
    V4.letter(fig, dx - 0.55, rtop + 0.50, "D")
    nums["D"] = curves
    return fig


# =============================================================================================== fig 2
def forward_panel(ax, f, chance, cls, windows, rng):
    meths = [("chance", None, GREY), ("orthology", "ortho", METHOD["orthology"][1]),
             ("sequence", "esm_1nn", METHOD["sequence"][1]), ("ParaScape", "stack_all", METHOD["ParaScape"][1])]
    out = {}
    for wi, Y in enumerate(windows):
        w = f"forward from {Y}"
        for mi, (name, code, col) in enumerate(meths):
            x = wi * len(meths) + mi
            if code is None:
                v, lo, hi = chance[(w, cls)]
            else:
                r = f[(f["window"] == w) & (f["class"] == cls) & (f["method"] == code)].iloc[0]
                v, lo, hi = float(r["p25"]), float(r["p25_lo"]), float(r["p25_hi"])
            ax.bar(x, v, sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0, zorder=1)
            ax.errorbar(x, v, yerr=[[max(v - lo, 0)], [max(hi - v, 0)]], fmt="none", ecolor="black", elinewidth=0.8,
                        zorder=3)
            out.setdefault(str(Y), {})[name] = [round(v, 3), round(lo, 3), round(hi, 3)]
        V4.group_line(ax, wi * len(meths), wi * len(meths) + len(meths) - 1, str(Y), 0.06)
        r0 = f[(f["window"] == w) & (f["class"] == cls)].iloc[0]
        out[str(Y)]["test_genes"] = int(r0["test_genes"])
        out[str(Y)]["train_genes"] = int(r0["train_genes"])
        if pd.notna(r0["test_positives"]):
            out[str(Y)]["test_positives"] = int(r0["test_positives"])
    ax.set_xticks([])
    ax.set_ylim(0, 1.05)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("Precision")
    return out, meths


def network_pred(ax, shown, ann, edges, names, title, predicted):
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(shown)
    for e in str(edges).split(";"):
        if "-" in e:
            a, b = e.split("-", 1)
            if a in G and b in G:
                G.add_edge(a, b)
    k0 = len(shown)
    ang0 = np.pi / 2 - 2 * np.pi * (np.arange(k0) + 0.5) / k0
    pos = {g: (np.cos(a), np.sin(a)) for g, a in zip(shown, ang0)}
    for a_, b_ in G.edges:
        ax.plot([pos[a_][0], pos[b_][0]], [pos[a_][1], pos[b_][1]], color=GREY, lw=0.5, alpha=sfs.ALPHA, zorder=1)
    for g, a in zip(shown, ang0):
        x, y = pos[g]
        isk = g in ann
        ax.scatter(x, y, s=26, color=V4.KNOWN if isk else V4.OTHER, edgecolor="none" if isk else "#7A7A7A",
                   lw=0 if isk else 0.5, alpha=sfs.ALPHA if isk else 1.0, zorder=2)
        deg = np.degrees(a) % 360
        right = np.cos(a) >= 0
        ax.text(1.30 * x, 1.30 * y, names.get(g, g.replace("TGME49_", "")), rotation=deg if right else deg - 180,
                rotation_mode="anchor", ha="left" if right else "right", va="center", fontsize=sfs.SMALL_PT)
    bw, bh = (ax.get_position().width * ax.figure.get_size_inches()[0],
              ax.get_position().height * ax.figure.get_size_inches()[1])
    ax.set_xlim(-2.45, 2.45)
    ax.set_ylim(-2.45 * bh / bw, 2.45 * bh / bw)
    ax.patch.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("\n".join(textwrap.wrap(title, 26)), fontsize=sfs.FONT_PT, pad=2)
    k = len(shown)
    ang = np.pi / 2 - 2 * np.pi * (np.arange(k) + 0.5) / k
    for g, a in zip(shown, ang):
        if g in predicted:
            ax.scatter(np.cos(a), np.sin(a), s=70, facecolor="none", edgecolor=METHOD["ParaScape"][1], lw=1.1, zorder=4)


def figure2(nums):
    W, H = 7.5, 7.30
    fig = sfs.figure(W, H)
    rng = np.random.default_rng(1)
    f, chance = forward()
    # ---------------- row 1: A schematic, B localisation
    r1 = H - 0.45
    hP = 1.35
    axA = sfs.free_axes(fig, 0.10, r1 - 1.25, 2.25, 1.25, kind="schematic")
    timeline_schematic(axA, 2.25, 1.25)
    V4.letter(fig, 0.02, H - 0.02, "A")
    bx = 3.00
    axB = sfs.cond_axes(fig, bx, r1 - hP, 16, hP)
    nums["B"], meths = forward_panel(axB, f, chance, "localisation (9 coarse)", (2018, 2020, 2022, 2024), rng)
    V4.letter(fig, bx - 0.55, H - 0.02, "B")
    fig.legend(handles=[Patch(color=c, alpha=sfs.ALPHA, lw=0, label=n) for n, _c, c in meths],
               loc="lower left", bbox_to_anchor=(bx / W, (r1 + 0.04) / H), ncol=4, frameon=False, handlelength=1.0,
               columnspacing=1.2, borderaxespad=0, borderpad=0)
    # ---------------- row 2: C host-facing, D map
    r2 = r1 - hP - 0.75
    axC = sfs.cond_axes(fig, 0.55, r2 - hP, 12, hP)
    nums["C"], _m = forward_panel(axC, f, chance, "host-facing", (2018, 2020, 2022), rng)
    V4.letter(fig, 0.02, r2 + 0.20, "C")

    P = pd.read_csv(os.path.join(V5DATA, "predictions_all_genes.csv"), low_memory=False)
    L = P[P["label"] == "hyperLOPIT niche"].copy()
    pcols = [c for c in L.columns if c.startswith("p_")]
    agg = {}
    for c in pcols:
        agg.setdefault(coarse(c[2:]), []).append(c)
    Q = pd.DataFrame({k: L[v].sum(axis=1) for k, v in agg.items()})
    L["coarse"] = Q.idxmax(axis=1)
    L["coarse_conf"] = Q.max(axis=1)
    unc = uncharacterised_ids()
    U = V4.load("umap_final.csv").dropna(subset=["u1", "u2"])
    U = U.merge(L[["gene_id", "coarse", "coarse_conf", "training"]], on="gene_id", how="left")
    cand = U["gene_id"].isin(unc) & ~U["training"].fillna(False).astype(bool) & U["coarse_conf"].notna()
    thr = U.loc[cand, "coarse_conf"].quantile(0.75)
    hi = cand & (U["coarse_conf"] >= thr)
    lo1, hi1 = U["u1"].quantile([0.005, 1.0])
    lo2, hi2 = U["u2"].quantile([0.0, 1.0])
    inside = U["u1"].between(lo1, hi1) & U["u2"].between(lo2, hi2)
    size = 2.05
    ux = 4.10
    axD = sfs.square_axes(fig, ux, r2 - size + 0.35, size)
    V = U[inside]
    axD.scatter(V.loc[~hi, "u1"], V.loc[~hi, "u2"], s=0.8, color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0, rasterized=True)
    hand = []
    counts = {}
    for comp, col in COMPARTMENT_COLOURS.items():
        m = hi[inside] & (V["coarse"] == comp)
        counts[comp] = int((hi & (U["coarse"] == comp)).sum())
        if counts[comp] == 0:
            continue
        axD.scatter(V.loc[m, "u1"], V.loc[m, "u2"], s=2.2, color=col, alpha=sfs.ALPHA, lw=0, rasterized=True)
        hand.append(Line2D([], [], ls="", marker="o", ms=4, color=col, alpha=sfs.ALPHA, label=comp))
    span = max(hi1 - lo1, hi2 - lo2) * 1.08
    axD.set_xlim((lo1 + hi1) / 2 - span / 2, (lo1 + hi1) / 2 + span / 2)
    axD.set_ylim((lo2 + hi2) / 2 - span / 2, (lo2 + hi2) / 2 + span / 2)
    axD.set_xticks([])
    axD.set_yticks([])
    axD.set_xlabel("UMAP 1")
    axD.set_ylabel("UMAP 2")
    axD.legend(handles=hand, loc="upper left", bbox_to_anchor=(1.03, 1.0), borderaxespad=0, handletextpad=0.3,
               labelspacing=0.45, handlelength=0.8)
    V4.letter(fig, ux - 0.35, r2 + 0.55, "D")
    nums["D"] = {"uncharacterised_on_map_untrained": int(cand.sum()), "coloured": int(hi.sum()),
                 "confidence_threshold": round(float(thr), 3), "per_compartment": counts,
                 "outside_view": int((~inside).sum())}

    # ---------------- row 3: E rings with predicted members
    idt = pd.read_csv(V4.IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["gene_name"]
    names = {g: n for g, n in idt.dropna().astype(str).items() if n not in ("N/A", "nan", "")}
    N = V4.load("networks.csv")
    R = V4.load("clusters_ranked_fig.csv").set_index("cluster")
    r3 = r2 - hP - 0.95
    nw = 1.80
    nums["E"] = []
    for i, (_i, r) in enumerate(N.iterrows()):
        lab, cls = R.loc[r["cluster"], "label"], R.loc[r["cluster"], "class"]
        Pp = P[P["label"] == lab].set_index("gene_id")
        shown = str(r["shown"]).split(";")
        pred = {g for g in shown if g in Pp.index and str(Pp.loc[g, "top"]) == str(cls)}
        ax = sfs.free_axes(fig, 0.12 + i * (nw + 0.06), r3 - 1.85, nw, 1.85, kind="other")
        ann = set(str(r["shown_annotated"]).split(";"))
        network_pred(ax, shown, ann, r["edges"], names, r["name"], pred)
        nums["E"].append({"name": r["name"], "label": lab, "shown": len(shown), "known_shown": len(ann),
                          "predicted": len(pred), "predicted_known": len(pred & ann),
                          "predicted_other": len(pred - ann)})
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=5, color=V4.KNOWN, alpha=sfs.ALPHA, label="known member"),
                        Line2D([], [], ls="", marker="o", ms=5, markerfacecolor=V4.OTHER, markeredgecolor="#7A7A7A",
                               markeredgewidth=0.5, label="other member"),
                        Line2D([], [], ls="", marker="o", ms=8, markerfacecolor="none",
                               markeredgecolor=METHOD["ParaScape"][1], markeredgewidth=1.1,
                               label="predicted by ParaScape"),
                        Line2D([], [], color=GREY, lw=0.8, alpha=sfs.ALPHA, label="known interaction")],
               loc="upper center", bbox_to_anchor=(0.5, (r3 - 1.85) / H), ncol=4, frameon=False, columnspacing=1.5)
    V4.letter(fig, 0.02, r3 + 0.30, "E")
    return fig


# =============================================================================================== supplement
def supplement(nums):
    W, H = 7.5, 7.75
    fig = sfs.figure(W, H)
    rng = np.random.default_rng(2)
    # A data types (leave one out), diverging blue (low) - white - magenta (high)
    kept, dropped, cols, loss, beyond, within, nulls, _lab = V4.leaveout_matrix()
    cell = 0.20
    top = H - 0.30
    hA = cell * len(kept)
    axA = sfs.heatmap_axes(fig, 1.50, top - hA, len(V4.CLASSES), len(kept), cell_in=cell)
    M = beyond.loc[kept, V4.CLASSES].to_numpy(float)
    vmax = float(np.ceil(np.nanmax(np.abs(M)) / 2) * 2)
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    axA.imshow(M, cmap=DIVERGE, norm=norm, aspect="auto", extent=(-0.5, len(V4.CLASSES) - 0.5, len(kept) - 0.5, -0.5))
    axA.set_yticks(range(len(kept)))
    axA.set_yticklabels([f"{V4.DISPLAY[t]} ({int(cols.loc[t, 'columns'])})" for t in kept])
    axA.set_xticks(range(len(V4.CLASSES)))
    axA.set_xticklabels(V4.CLASSES, rotation=45, ha="right", rotation_mode="anchor")
    heat_axes_off(axA)
    colourbar(fig, (1.50 + cell * len(V4.CLASSES) + 0.42, top - hA, 0.08, hA), DIVERGE, norm,
              [-vmax, 0, vmax], [f"−{vmax:g}", "0 (random columns)", f"{vmax:g}"],
              "Accuracy lost without\nthis data (F1, points)")
    V4.letter(fig, 0.02, H - 0.02, "A")
    nums["A"] = {"loss_beyond_null": beyond.loc[kept, V4.CLASSES].round(2).to_dict("index"), "vmax": vmax}

    # B coarse sets: white -> navy over log10 enrichment (1 to 100)
    S = V4.sets_final()
    agg = S.groupby("set").agg(enr=("enrichment", "mean"), genes=("genes", "first"))
    groups = [("complexes and\norganelles", ["ribosome", "proteasome", "spliceosome", "OXPHOS", "IMC", "mito. ribosome"]),
              ("host-facing\nsecretory organelles", ["rhoptry", "dense granule", "microneme"]),
              ("hyperLOPIT\ncompartments", [s for s in agg.index if s.startswith("LOPIT: ")]),
              ("crosslink\nmodules", [s for s in agg.index if s.startswith("XL-MS module")])]
    names = {"rhoptry": "rhoptry (ROP)", "dense granule": "dense granule (GRA)", "microneme": "microneme (MIC)"}

    def short(s):
        if s.startswith("LOPIT: "):
            return V4.LOPIT_SHORT.get(s[7:], s[7:])
        if s.startswith("XL-MS module "):
            return "module " + s.split()[-1]
        return names.get(s, s)
    bnorm = Normalize(0, 2)
    btop = top - hA - 1.45
    c2 = 0.17
    x = 0.05
    nums["Csets"] = {}
    for (g, mem), lw_ in zip(groups, [1.05, 1.15, 0.85, 0.62]):
        mem = sorted(mem, key=lambda s: -agg.loc[s, "enr"])
        x += lw_
        ax = sfs.heatmap_axes(fig, x, btop - c2 * len(mem), 1, len(mem), cell_in=c2)
        v = np.clip(np.log10(agg.loc[mem, "enr"].to_numpy(float)), 0, 2)[:, None]
        ax.imshow(v, cmap=NAVY_MAP, norm=bnorm, aspect="auto", extent=(-0.5, 0.5, len(mem) - 0.5, -0.5))
        ax.set_yticks(range(len(mem)))
        ax.set_yticklabels([short(s) for s in mem])
        ax.set_xticks([])
        heat_axes_off(ax)
        ax.set_title(g, fontsize=sfs.FONT_PT, pad=3)
        x += c2 + 0.18
        nums["Csets"].update({short(s): round(float(agg.loc[s, "enr"]), 2) for s in mem})
    colourbar(fig, (x + 0.42, btop - 11 * c2, 0.08, 11 * c2), NAVY_MAP, bnorm, [0, 1, 2],
              ["1 (random genes)", "10", "100"], "Enrichment over\nrandom genes")
    V4.letter(fig, 0.02, btop + 0.45, "C")

    # C IP-MS by prey rank; D essentiality forward
    hC = 1.30
    ctop = top - 0.30
    axC = sfs.cond_axes(fig, 5.00, ctop - hC, 10, hC)
    T, g = V4.strata_trend()
    order = ["crosslinks", "top 5", "top 10", "top 20", "all"]
    axC.set_ylim(0.3, 60)
    V4.log_ticks(axC, [1, 10])
    for i, p in enumerate(order):
        d = T[T["pairs"] == p]
        V4.bars_points(axC, 2 * i, d["null_pct"], GREY, bottom=0.3, rng=rng)
        V4.bars_points(axC, 2 * i + 1, d["kept_pct"], V4.PARA_LIGHT, bottom=0.3, rng=rng)
        V4.group_line(axC, 2 * i, 2 * i + 1, p, 0.06, rotation=45)
    axC.set_xticks([])
    axC.set_ylabel("Pairs in the same module (%)")
    axC.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="random genes"),
                        Patch(color=V4.PARA_LIGHT, alpha=sfs.ALPHA, lw=0, label="ParaScape, interaction data left out")],
               loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.15, handlelength=1.0)
    V4.letter(fig, 4.45, H - 0.02, "B")
    nums["Bpairs"] = {k: {"pairs": int(g.loc[k, "n"]), "ParaScape_pct": round(float(g.loc[k, "kept_pct"]), 2),
                     "random_pct": round(float(g.loc[k, "null_pct"]), 2)} for k in order}

    f, chance = forward()
    dx = 0.55
    dtop = btop - 11 * c2 - 0.75
    axD = sfs.cond_axes(fig, dx, dtop - hC, 16, hC)
    nums["D"], meths = forward_panel(axD, f, chance, "required (phenotype)", (2018, 2020, 2022, 2024), rng)
    axD.legend(handles=[Patch(color=c, alpha=sfs.ALPHA, lw=0, label=n) for n, _c, c in meths],
               loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, borderaxespad=0.15, handlelength=1.0,
               columnspacing=1.0)
    V4.letter(fig, 0.02, dtop + 0.45, "D")
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--only", default="fig1,fig2,figS")
    args = ap.parse_args(argv)
    V4.style()
    allnums = {}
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
    path = os.path.join(args.out, "numbers_v5.json")
    old = json.load(open(path)) if os.path.exists(path) else {}
    old.update(allnums)
    json.dump(old, open(path, "w"), indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
