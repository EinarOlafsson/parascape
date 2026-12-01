"""ParaScape paper, clustering figures 1 and 2, version 4 (Einar review of v3, 2026-12-01).

Data: the curated-control run (cluster_fig_v2/curated/data) plus two small computations in cluster_fig_v4/data:
precision_recall.py (precision / recall / F1 per label) and ipms_strata.py (IP-MS pairs by prey rank).

fig1 "ParaScape data recover known biology"
    workflow strip (Download ... Predict; the steps shown in colour)
    A schematic: data-type tiles -> gene x feature matrix -> map -> modules -> new members
    B positive-control sets kept together, fold over shuffled genes (grouped single-column heatmaps)
    C held-out gene families: (i) precision / recall / F1 heatmap, (ii) precision vs recall; both offered
fig2 "Where the information is, and what is new"
    A F1 loss beyond the size-matched null when one data type is left out (blue = low)
    B gene map coloured by the six best-ranked modules
    C four module networks on a ring
    D best-ranked modules: members carrying the module label, other annotation, uncharacterised
    E IP-MS pairs by prey rank (top 5 / 10 / 20 / all) and crosslinks, map built without interaction data

    python -I fig_cluster_v4.py [--out DIR] [--strata main|supplement]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import textwrap

import numpy as np
import pandas as pd

SKILL = "/home/carruthers/.claude/skills/spacr-graphs"
sys.path.insert(0, SKILL)
import spacr_figstyle as sfs  # noqa: E402
import matplotlib  # noqa: E402
from matplotlib import font_manager  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle, Ellipse, FancyArrowPatch  # noqa: E402

CURATED = "/media/carruthers/mnt2/parascape/cluster_fig_v2/curated/data"
FALLBACK = "/media/carruthers/mnt2/parascape/cluster_fig_v2/data"
OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v4"
IDENTITY = "/media/carruthers/mnt2/parascape/wt-ui/parascape/data/toxodb_identity.tsv"
FONTS = "/home/carruthers/.local/share/fonts"

PARA = sfs.BLUE            # ParaScape
PARA_LIGHT = sfs.LIGHTBLUE  # ParaScape, interaction data left out
GREY = sfs.CONTROL          # shuffled genes / shuffled labels / as measured
KNOWN, UNCHAR, OTHER = sfs.NAVY, sfs.TEAL, "#CFCFCF"
MODULE_COLOURS = ["#B02418", "#E8912A", "#35A7DE", "#1E7D3C", "#6B3F9E", "#C2185B"]

#: label -> label class (cell-cycle phase only enters "all")
LABEL_CLASS = {"hyperLOPIT niche": "location", "compartment (papers)": "location",
               "hyperLOPIT niche (copied by orthology)": "location",
               "complex (CORUM human, copied by orthology)": "complexes",
               "enzymatic function (EC class)": "function", "KEGG pathway (copied by orthology)": "function",
               "host-facing (papers)": "host-facing", "effect on host": "host-facing",
               "interaction module (STRING, measured in Toxoplasma)": "interaction modules",
               "interaction module (STRING, copied by orthology)": "interaction modules",
               "cell-cycle phase": None}
CLASSES = ["location", "complexes", "function", "host-facing", "interaction modules", "all"]
#: data types in schematic / heatmap order (by column count); display names
DISPLAY = {"RNA-seq": "RNA-seq", "sequence / structure": "sequence/structure",
           "ribosome profiling": "ribosome profiling", "MS abundance": "MS abundance",
           "conservation": "conservation", "IP-MS / proximity": "IP-MS/proximity", "PTM": "PTM",
           "crosslinks": "crosslinks", "chromatin": "chromatin", "fitness screens": "fitness screens"}
SET_GROUPS = [("complexes and organelles", ["ribosome", "proteasome", "spliceosome", "OXPHOS", "IMC", "rhoptry",
                                            "microneme", "dense granule", "mito. ribosome"]),
              ("hyperLOPIT compartments", None), ("crosslink modules", None)]
LOPIT_SHORT = {"golgi_secretory_vesicular": "Golgi/vesicles", "pellicle_PM_IMC": "pellicle/IMC",
               "apical_secretory": "apical", "ribosome_RNP": "ribosome/RNP"}
USED = {}


def load(name, **kw):
    p = os.path.join(CURATED, name)
    if not os.path.exists(p):
        p = os.path.join(FALLBACK, name)
        USED[name] = "FALLBACK " + FALLBACK
    else:
        USED[name] = "curated"
    return pd.read_csv(p, **kw)


def style():
    for fn in os.listdir(FONTS):
        if fn.lower().endswith(".ttf"):
            font_manager.fontManager.addfont(os.path.join(FONTS, fn))
    sfs.apply_style()
    plt.rcParams.update({"font.weight": "normal", "font.family": ["Open Sans"]})


def group_line(ax, x1, x2, label, below_in, rotation=0):
    """Group line `below_in` inches under the axis, label under it (paper style)."""
    h = ax.get_position().height * ax.figure.get_size_inches()[1]
    y = -below_in / h
    tr = ax.get_xaxis_transform()
    ax.plot([x1 - 0.35, x2 + 0.35], [y, y], color="black", lw=0.6, transform=tr, clip_on=False)
    kw = dict(ha="center", va="top") if rotation == 0 else dict(ha="right", va="top", rotation=rotation,
                                                                 rotation_mode="anchor")
    ax.text((x1 + x2) / 2, y - 0.03 / h, label, transform=tr, fontsize=sfs.TICK_PT, **kw)


def letter(fig, x_in, y_in, s):
    W, H = fig.get_size_inches()
    fig.text(x_in / W, y_in / H, s, fontsize=sfs.LETTER_PT, fontweight="bold", va="top", ha="left")


def log_ticks(ax, ticks):
    ax.set_yscale("log")
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{t:g}" for t in ticks])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def bars_points(ax, x, vals, colour, bottom=0.0, rng=None):
    vals = np.asarray(vals, float)
    m = float(np.mean(vals))
    ax.bar(x, m - bottom, sfs.BAR_FRAC, bottom=bottom, color=colour, alpha=sfs.ALPHA, lw=0, zorder=1)
    if len(vals) > 1:
        sfs.jitter_points(ax, x, vals, colour, rng=rng)
    return m


# =============================================================================================== data
def class_f1(frame_cols, get):
    """{class: value} from a getter label -> value (mean over labels of each class; all = all labels)."""
    out = {}
    for cl in CLASSES[:-1]:
        out[cl] = float(np.mean([get(k) for k, v in LABEL_CLASS.items() if v == cl]))
    out["all"] = float(np.mean([get(k) for k in LABEL_CLASS]))
    return out


def f1_by_class():
    f = load("f1_validation_data.csv")
    f = f[f["arm"].isin(["chosen", "shuffled"])]
    rows = []
    for (arm, seed), g in f.groupby(["arm", "seed"]):
        d = g.set_index("label")["f1"]
        rows += [{"arm": arm, "seed": seed, "class": c, "f1": v} for c, v in class_f1(None, d.get).items()]
    return pd.DataFrame(rows)


def leaveout_matrix():
    L = load("leaveout.csv")
    cols = load("data_type_columns.csv").set_index("data type")
    lab = [c for c in L.columns if c.startswith("f1:")]

    def cls(row):
        return class_f1(None, lambda k: row[f"f1:{k}"])
    full = {s: cls(r) for s, r in L[L["arm"] == "full"].set_index("seed").iterrows()}
    kept = [t for t in cols.index if cols.loc[t, "columns"] > 0 and cols.loc[t, "weighted"] > 0]
    dropped = [t for t in cols.index if t not in kept]
    kept = sorted(kept, key=lambda t: -cols.loc[t, "columns"])
    val, beyond, within, nulls = {}, {}, {}, {}
    for t in kept:
        arm = L[(L["arm"] == t)]
        loss = {c: 100 * np.mean([full[s][c] - cls(r)[c] for s, r in arm.set_index("seed").iterrows()]) for c in CLASSES}
        nl = L[L["arm"] == f"null:{t}"]
        nloss = {c: np.array([100 * (full[int(r["seed"])][c] - cls(r)[c]) for _i, r in nl.iterrows()]) for c in CLASSES}
        val[t] = loss
        beyond[t] = {c: loss[c] - nloss[c].mean() for c in CLASSES}
        within[t] = {c: bool(nloss[c].min() <= loss[c] <= nloss[c].max()) for c in CLASSES}
        nulls[t] = {c: [float(nloss[c].min()), float(nloss[c].max())] for c in CLASSES}
    return kept, dropped, cols, pd.DataFrame(val).T, pd.DataFrame(beyond).T, pd.DataFrame(within).T, nulls, lab


def sets_final():
    s = load("sets.csv")
    s = s[s["method"] == "final"]
    return s


# =============================================================================================== v4 data
V4DATA = os.path.join(OUT, "data")
TILE_TEAL, TILE_PINK, TILE_YELLOW, TILE_BLUE = "#5DBFA6", "#E3A6C8", "#F2C76E", "#6AA8D6"
INK_OFF, LINE = "#C8C8C8", "#8C8C8C"


def pr_by_class():
    """Precision, recall, F1 per label class and arm, one row per seed / draw (precision_recall.py)."""
    T = pd.read_csv(os.path.join(V4DATA, "precision_recall.csv"))
    rows = []
    for (arm, seed), g in T.groupby(["arm", "seed"]):
        d = g.set_index("label")
        for c in CLASSES:
            labs = list(LABEL_CLASS) if c == "all" else [k for k, v in LABEL_CLASS.items() if v == c]
            rows.append({"arm": arm, "seed": seed, "class": c,
                         **{m: float(d.loc[labs, m].mean()) for m in ("precision", "recall", "f1")}})
    return pd.DataFrame(rows)


# =============================================================================================== schematic
def tile(ax, x, y, s, label=None, active=True, below=True):
    ax.add_patch(Rectangle((x, y), s, s, facecolor="white", edgecolor=LINE if active else INK_OFF, lw=0.6))
    if label:
        ax.text(x + s / 2, y - 0.04 if below else y + s + 0.04, label, ha="center", va="top" if below else "bottom",
                fontsize=sfs.FONT_PT, color="black" if active else LINE)


def arrow(ax, a, b, colour="black", lw=0.7):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=6, lw=lw, color=colour, shrinkA=0,
                                 shrinkB=0))


def icon(ax, kind, cx, cy, r, col):
    """Line icons for the workflow strip (r = half size)."""
    kw = dict(color=col, lw=0.9, solid_capstyle="round")
    if kind == "Download":
        ax.plot([cx, cx], [cy + r, cy - 0.2 * r], **kw)
        ax.plot([cx - 0.35 * r, cx, cx + 0.35 * r], [cy + 0.15 * r, cy - 0.2 * r, cy + 0.15 * r], **kw)
        ax.plot([cx - r, cx - r, cx + r, cx + r], [cy - 0.4 * r, cy - r, cy - r, cy - 0.4 * r], **kw)
    elif kind == "Quantify":
        for i, h in enumerate([0.5, 1.3, 0.8, 1.7, 0.6]):
            x = cx - r + i * 0.5 * r
            ax.plot([x, x], [cy - r, cy - r + h * r], **kw)
    elif kind == "Normalise":
        for dy, off in ((0.45 * r, 0.25 * r), (-0.55 * r, 0.0)):
            ax.plot([cx - r, cx - 0.1 * r], [cy + dy, cy + dy], **kw)
            ax.plot([cx + 0.1 * r, cx + r], [cy + dy + off, cy + dy + off], **kw)
    elif kind == "Integrate":
        for dy in (0.8, 0, -0.8):
            ax.plot([cx - r, cx - 0.1 * r, cx + 0.2 * r], [cy + dy * r, cy + dy * r, cy], **kw)
        ax.plot([cx + 0.2 * r, cx + r], [cy, cy], **kw)
    elif kind == "Cluster":
        rng = np.random.default_rng(4)
        for (dx, dy) in ((-0.5, 0.45), (0.5, 0.4), (0.0, -0.5)):
            p = rng.normal(0, 0.16, (5, 2)) * r
            ax.scatter(cx + dx * r + p[:, 0], cy + dy * r + p[:, 1], s=2.5, color=col, lw=0)
    elif kind == "Annotate":
        xs = cx + r * np.array([-0.9, 0.35, 0.9, 0.35, -0.9, -0.9])
        ys = cy + r * np.array([0.55, 0.55, 0.0, -0.55, -0.55, 0.55])
        ax.plot(xs, ys, **kw)
        ax.scatter([cx - 0.45 * r], [cy], s=3, color=col, lw=0)
    elif kind == "Predict":
        pts = [(-0.8, -0.6), (-0.2, 0.5), (0.3, -0.5)]
        for (a, b) in ((0, 1), (1, 2), (0, 2)):
            ax.plot([cx + pts[a][0] * r, cx + pts[b][0] * r], [cy + pts[a][1] * r, cy + pts[b][1] * r], **kw)
        ax.plot([cx + 0.3 * r, cx + 0.85 * r], [cy - 0.5 * r, cy + 0.55 * r], color=col, lw=0.9, ls=(0, (1.2, 1.2)))
        ax.scatter([cx + p[0] * r for p in pts], [cy + p[1] * r for p in pts], s=5, color=col, lw=0, zorder=3)
        ax.scatter([cx + 0.85 * r], [cy + 0.55 * r], s=7, facecolor="white", edgecolor=col, lw=0.8, zorder=3)


STEPS = ["Download", "Quantify", "Normalise", "Integrate", "Cluster", "Annotate", "Predict"]


def workflow_strip(ax, active, W_):
    ax.set_xlim(0, W_)
    ax.set_ylim(0, 0.52)
    ax.set_axis_off()
    xs = np.linspace(0.35, W_ - 0.35, len(STEPS))
    for i, (x, s) in enumerate(zip(xs, STEPS)):
        on = s in active
        icon(ax, s, x, 0.36, 0.11, TILE_TEAL if on else INK_OFF)
        ax.text(x, 0.17, s, ha="center", va="top", fontsize=sfs.FONT_PT, color="black" if on else LINE)
        if i:
            both = on and STEPS[i - 1] in active
            arrow(ax, (xs[i - 1] + 0.25, 0.36), (x - 0.25, 0.36), colour="black" if both else INK_OFF)


def data_tile(ax, kind, x, y, s, active=True):
    c = lambda col: col if active else INK_OFF  # noqa: E731
    rng = np.random.default_rng(len(kind))
    if kind == "RNA-seq":     # short reads piled on a gene
        for i in range(6):
            x0 = x + 0.1 * s + rng.uniform(0, 0.45) * s
            ax.plot([x0, x0 + 0.32 * s], [y + (0.2 + 0.11 * i) * s] * 2, color=c(TILE_TEAL), lw=1.4,
                    solid_capstyle="butt")
        ax.plot([x + 0.08 * s, x + 0.92 * s], [y + 0.12 * s] * 2, color=c(LINE), lw=0.6)
    elif kind == "MS":        # spectrum
        for i, h in enumerate([0.25, 0.6, 0.3, 0.75, 0.2, 0.45, 0.15]):
            xx = x + (0.15 + 0.115 * i) * s
            ax.plot([xx, xx], [y + 0.15 * s, y + (0.15 + h) * s], color=c(TILE_PINK), lw=1.1)
        ax.plot([x + 0.1 * s, x + 0.9 * s], [y + 0.15 * s] * 2, color=c(LINE), lw=0.6)
    elif kind == "IP-MS":     # bait with prey
        bx_, by_ = x + 0.42 * s, y + 0.5 * s
        for a in np.linspace(0.3, 2 * np.pi + 0.3, 5, endpoint=False):
            px, py = bx_ + 0.28 * s * np.cos(a), by_ + 0.28 * s * np.sin(a)
            ax.plot([bx_, px], [by_, py], color=c(LINE), lw=0.5)
            ax.add_patch(plt.Circle((px, py), 0.06 * s, color=c(TILE_YELLOW), lw=0))
        ax.add_patch(plt.Circle((bx_, by_), 0.12 * s, color=c(TILE_TEAL), lw=0))
    elif kind == "crosslinks":  # two proteins joined by a crosslinker
        ax.add_patch(Ellipse((x + 0.3 * s, y + 0.5 * s), 0.34 * s, 0.5 * s, color=c(TILE_BLUE), lw=0, alpha=0.8))
        ax.add_patch(Ellipse((x + 0.72 * s, y + 0.5 * s), 0.3 * s, 0.44 * s, color=c(TILE_PINK), lw=0, alpha=0.8))
        ax.plot([x + 0.4 * s, x + 0.5 * s, x + 0.55 * s, x + 0.62 * s], [y + 0.55 * s, y + 0.62 * s, y + 0.48 * s,
                                                                          y + 0.55 * s], color="black" if active else LINE, lw=0.8)
    elif kind == "chromatin":   # peaks on a track
        t = np.linspace(0, 1, 80)
        yy = 0.05 + 0.55 * np.exp(-((t - 0.3) / 0.05) ** 2) + 0.35 * np.exp(-((t - 0.7) / 0.06) ** 2)
        ax.fill_between(x + (0.1 + 0.8 * t) * s, y + 0.18 * s, y + (0.18 + yy) * s, color=c(TILE_YELLOW), lw=0)
        ax.plot([x + 0.1 * s, x + 0.9 * s], [y + 0.18 * s] * 2, color=c(LINE), lw=0.6)
    elif kind == "structure":   # sequence bar + helix
        for i, col in enumerate([TILE_TEAL, TILE_PINK, TILE_YELLOW, TILE_BLUE, TILE_TEAL, TILE_PINK]):
            ax.add_patch(Rectangle((x + (0.12 + 0.127 * i) * s, y + 0.15 * s), 0.11 * s, 0.11 * s, color=c(col), lw=0))
        t = np.linspace(0, 1, 60)
        ax.plot(x + (0.15 + 0.7 * t) * s, y + (0.62 + 0.16 * np.sin(t * 6 * np.pi)) * s, color=c(TILE_BLUE), lw=1.2)


def schematic_v4(ax, W_, H_, inactive=("chromatin",)):
    ax.set_xlim(0, W_)
    ax.set_ylim(0, H_)
    ax.set_axis_off()
    s = 0.42
    kinds = ["RNA-seq", "MS", "IP-MS", "crosslinks", "chromatin", "structure"]
    ytop, ybot = H_ - s - 0.02, H_ - 2 * s - 0.30
    pos = []
    for i, k in enumerate(kinds):
        x = 0.02 + (i % 3) * (s + 0.22)
        y = ytop if i < 3 else ybot
        on = k not in inactive
        tile(ax, x, y, s, k, active=on)
        data_tile(ax, k, x, y, s, active=on)
        pos.append((x, y))
    # gene x feature matrix
    S = 0.62
    ym = (ytop + ybot + s) / 2 - S / 2
    mx = 0.02 + 3 * (s + 0.22) + 0.25
    arrow(ax, (mx - 0.28, ym + S / 2), (mx - 0.05, ym + S / 2))
    tile(ax, mx, ym, S, "matrix")
    rng = np.random.default_rng(1)
    cols = [TILE_TEAL] * 3 + [TILE_PINK] * 2 + [TILE_YELLOW, TILE_BLUE] * 1
    n = 7
    for i in range(n):
        for j in range(n):
            ax.add_patch(Rectangle((mx + 0.06 * S + j * 0.126 * S, ym + 0.06 * S + i * 0.126 * S), 0.11 * S, 0.11 * S,
                                   color=cols[j], alpha=float(rng.uniform(0.2, 0.9)), lw=0))
    # map
    gx = mx + S + 0.30
    arrow(ax, (mx + S + 0.05, ym + S / 2), (gx - 0.05, ym + S / 2))
    tile(ax, gx, ym, S, "map")
    groups = [((0.3, 0.68), TILE_TEAL), ((0.7, 0.62), TILE_PINK), ((0.45, 0.28), TILE_YELLOW)]
    for (u, v), col in groups:
        p = rng.normal(0, 0.07, (9, 2))
        ax.scatter(gx + (u + p[:, 0]) * S, ym + (v + p[:, 1]) * S, s=3, color=col, lw=0)
    p = rng.uniform(0.1, 0.9, (10, 2))
    ax.scatter(gx + p[:, 0] * S, ym + p[:, 1] * S, s=2, color=INK_OFF, lw=0)
    # modules
    kx = gx + S + 0.30
    arrow(ax, (gx + S + 0.05, ym + S / 2), (kx - 0.05, ym + S / 2))
    tile(ax, kx, ym, S, "modules")
    for (u, v), col in zip([(0.3, 0.68), (0.7, 0.62), (0.45, 0.28)], [TILE_TEAL, TILE_PINK, TILE_YELLOW]):
        ax.add_patch(plt.Circle((kx + u * S, ym + v * S), 0.17 * S, facecolor="none", edgecolor=LINE, lw=0.5))
        a = np.linspace(0, 2 * np.pi, 5, endpoint=False)
        ax.scatter(kx + (u + 0.09 * np.cos(a)) * S, ym + (v + 0.09 * np.sin(a)) * S, s=4, color=col, lw=0)
    # new members: known (navy) and new (teal outline) in one module
    nx_ = kx + S + 0.30
    arrow(ax, (kx + S + 0.05, ym + S / 2), (nx_ - 0.05, ym + S / 2))
    tile(ax, nx_, ym, S, "new")
    ax.add_patch(plt.Circle((nx_ + 0.5 * S, ym + 0.5 * S), 0.33 * S, facecolor="none", edgecolor=LINE, lw=0.5))
    a = np.linspace(0, 2 * np.pi, 7, endpoint=False) + 0.3
    new = np.array([0, 0, 1, 0, 0, 1, 0], bool)
    px, py = nx_ + (0.5 + 0.19 * np.cos(a)) * S, ym + (0.5 + 0.19 * np.sin(a)) * S
    ax.scatter(px[~new], py[~new], s=9, color=KNOWN, lw=0)
    ax.scatter(px[new], py[new], s=9, facecolor="white", edgecolor=UNCHAR, lw=1.2)
    return nx_ + S


# =============================================================================================== fig 1
def fig1_sets_heatmap(fig, left, top, cell, cmap, norm, nums):
    S = sets_final()
    agg = S.groupby("set").agg(enr=("enrichment", "mean"), genes=("genes", "first"))
    groups = [("complexes and\norganelles", ["ribosome", "proteasome", "spliceosome", "OXPHOS", "IMC",
                                              "mito. ribosome"]),
              ("host-facing\nsecretory organelles", ["rhoptry", "dense granule", "microneme"]),
              ("hyperLOPIT\ncompartments", [s for s in agg.index if s.startswith("LOPIT: ")]),
              ("crosslink\nmodules", [s for s in agg.index if s.startswith("XL-MS module")])]
    names = {"rhoptry": "rhoptry (ROP)", "dense granule": "dense granule (GRA)", "microneme": "microneme (MIC)"}

    def short(s):
        if s.startswith("LOPIT: "):
            return LOPIT_SHORT.get(s[7:], s[7:])
        if s.startswith("XL-MS module "):
            return "module " + s.split()[-1]
        return names.get(s, s)
    label_w = [1.05, 1.15, 0.85, 0.62]
    x = left
    axes = []
    for (g, mem), lw_ in zip(groups, label_w):
        mem = sorted(mem, key=lambda s: -agg.loc[s, "enr"])
        x += lw_
        ax = sfs.heatmap_axes(fig, x, top - cell * len(mem), 1, len(mem), cell_in=cell)
        v = np.log10(agg.loc[mem, "enr"].to_numpy(float))[:, None]
        ax.imshow(v, cmap=cmap, norm=norm, alpha=sfs.ALPHA, aspect="auto",
                  extent=(-0.5, 0.5, len(mem) - 0.5, -0.5))
        ax.set_yticks(range(len(mem)))
        ax.set_yticklabels([short(s) for s in mem])
        ax.set_xticks([])
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(g, fontsize=sfs.FONT_PT, pad=3, loc="center")
        axes.append(ax)
        x += cell + 0.18
        nums[g.replace("\n", " ")] = {short(s): {"genes": int(agg.loc[s, "genes"]),
                                                 "fold_mean": round(float(agg.loc[s, "enr"]), 2)} for s in mem}
    return axes, x


def figure1(out):
    nums = {}
    W, H = 7.5, 7.45
    fig = sfs.figure(W, H)

    # workflow strip
    axS = sfs.free_axes(fig, 0.05, H - 0.60, W - 0.10, 0.55, kind="schematic")
    workflow_strip(axS, {"Integrate", "Cluster", "Annotate", "Predict"}, W - 0.10)

    # A schematic
    hA = 1.40
    axA = sfs.free_axes(fig, 0.15, H - 0.75 - hA, 6.0, hA, kind="schematic")
    schematic_v4(axA, 6.0, hA)
    letter(fig, 0.02, H - 0.65, "A")

    # C positive-control sets: grouped single-column heatmaps, log10 fold over shuffled genes
    cmap = sfs.diverging_cmap(low=sfs.BLUE, high=sfs.MAGENTA)
    norm = sfs.centred_norm(-1, 0, 2)
    cell = 0.17
    ctop = H - 0.75 - hA - 0.62
    nums["B"] = {}
    axes, xr = fig1_sets_heatmap(fig, 0.05, ctop, cell, cmap, norm, nums["B"])
    cax = fig.add_axes(sfs._rect(fig, xr + 0.30, ctop - 11 * cell, 0.08, 11 * cell))
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.solids.set_alpha(sfs.ALPHA)
    cb.set_ticks([-1, 0, 1, 2])
    cb.set_ticklabels(["0.1", "1 (shuffled genes)", "10", "100"])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(length=2, width=0.6)
    cb.set_label("Kept together\n(fold over shuffled genes)", labelpad=3)
    cax.yaxis.set_label_position("left")
    letter(fig, 0.02, ctop + 0.45, "B")

    # D (i) precision / recall / F1 heatmap; D (ii) precision vs recall
    T = pr_by_class()
    M = T.groupby(["arm", "class"])[["precision", "recall", "f1"]].mean()
    dtop = ctop - 11 * cell - 0.55
    c2 = 0.22
    axD = sfs.heatmap_axes(fig, 1.20, dtop - c2 * len(CLASSES), 3, len(CLASSES), cell_in=c2)
    V = M.loc["ParaScape"].loc[CLASSES, ["precision", "recall", "f1"]].to_numpy(float)
    base = float(M.loc["shuffled genes"].loc[CLASSES, ["precision", "recall", "f1"]].to_numpy().mean())
    seqmap = matplotlib.colors.LinearSegmentedColormap.from_list("w_blue", ["white", sfs.BLUE])
    dn = matplotlib.colors.Normalize(0, 0.8)
    axD.imshow(V, cmap=seqmap, norm=dn, alpha=sfs.ALPHA, aspect="auto",
               extent=(-0.5, 2.5, len(CLASSES) - 0.5, -0.5))
    axD.set_yticks(range(len(CLASSES)))
    axD.set_yticklabels(CLASSES)
    axD.set_xticks(range(3))
    axD.set_xticklabels(["precision", "recall", "F1"], rotation=45, ha="right", rotation_mode="anchor")
    axD.tick_params(length=0)
    for sp in axD.spines.values():
        sp.set_visible(False)
    cax = fig.add_axes(sfs._rect(fig, 1.20 + 3 * c2 + 0.30, dtop - c2 * len(CLASSES), 0.08, c2 * len(CLASSES)))
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=dn, cmap=seqmap), cax=cax)
    cb.solids.set_alpha(sfs.ALPHA)
    cb.set_ticks([base, 0.2, 0.4, 0.6, 0.8])
    cb.set_ticklabels([f"{base:g} (shuffled genes)", "0.2", "0.4", "0.6", "0.8"])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(length=2, width=0.6)
    cb.set_label("Score", labelpad=3)
    cax.yaxis.set_label_position("left")
    letter(fig, 0.02, dtop + 0.20, "C (i)")

    sq = 1.45
    sx = 4.25
    axE = sfs.square_axes(fig, sx, dtop - sq, sq)
    ccol = dict(zip(CLASSES, MODULE_COLOURS[:5] + ["black"]))
    sh = T[T["arm"] == "shuffled genes"]
    axE.scatter(sh["recall"], sh["precision"], s=6, color=GREY, alpha=sfs.ALPHA, lw=0, zorder=2)
    hand = [Line2D([], [], ls="", marker="o", ms=3, color=GREY, alpha=sfs.ALPHA, label="shuffled genes (ref.)")]
    for c in CLASSES:
        m = M.loc[("ParaScape", c)]
        axE.scatter([m["recall"]], [m["precision"]], s=22, color=ccol[c], alpha=sfs.ALPHA, lw=0, zorder=3)
        hand.append(Line2D([], [], ls="", marker="o", ms=5, color=ccol[c], alpha=sfs.ALPHA, label=c))
    axE.set_xlim(-0.03, 0.8)
    axE.set_ylim(-0.03, 0.8)
    axE.set_xticks([0, 0.2, 0.4, 0.6, 0.8])
    axE.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
    axE.set_xlabel("Recall")
    axE.set_ylabel("Precision")
    axE.legend(handles=hand, loc="upper left", bbox_to_anchor=(1.04, 1.0), borderaxespad=0, handletextpad=0.3,
               handlelength=0.8)
    letter(fig, sx - 0.55, dtop + 0.20, "C (ii)")
    nums["C"] = {a: {c: {k: round(float(M.loc[(a, c), k]), 3) for k in ("precision", "recall", "f1")}
                     for c in CLASSES} for a in ("ParaScape", "shuffled genes", "shuffled labels")}
    nums["C"]["n"] = T.groupby("arm")["seed"].nunique().to_dict()
    nums["C"]["baseline_tick"] = base
    return fig, nums


# =============================================================================================== fig 2
MODULE_ABBR = {"cytochrome c1, heme protein module": ("cyt. c1 module", "cytochrome c1 (heme protein) interaction module"),
               "mitochondrion 1": ("mito. 1", "mitochondrion, first of two modules"),
               "apicoplast": ("apicoplast", None),
               "SNARE interactions in vesicular transport": ("SNARE", "SNARE interactions in vesicular transport"),
               "Nucleocytoplasmic transport": ("nucl.-cyt. transport", "nucleocytoplasmic transport"),
               "12S U11 snRNP": ("U11 snRNP", "12S U11 small nuclear ribonucleoprotein"),
               "golgi secretory vesicular": ("Golgi/vesicles", "Golgi, secretory and vesicular compartment"),
               "eIF3 complex": ("eIF3", "eukaryotic translation initiation factor 3 complex")}


def network(ax, shown, ann, edges, names, title):
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(shown)
    for e in str(edges).split(";"):
        if "-" in e:
            a, b = e.split("-", 1)
            if a in G and b in G:
                G.add_edge(a, b)
    k = len(shown)
    ang = np.pi / 2 - 2 * np.pi * (np.arange(k) + 0.5) / k
    pos = {g: (np.cos(a), np.sin(a)) for g, a in zip(shown, ang)}
    for a_, b_ in G.edges:
        ax.plot([pos[a_][0], pos[b_][0]], [pos[a_][1], pos[b_][1]], color=GREY, lw=0.5, alpha=sfs.ALPHA, zorder=1)
    for g, a in zip(shown, ang):
        x, y = pos[g]
        isk = g in ann
        ax.scatter(x, y, s=26, color=KNOWN if isk else OTHER, edgecolor="none" if isk else "#7A7A7A",
                   lw=0 if isk else 0.5, alpha=sfs.ALPHA if isk else 1.0, zorder=2)
        deg = np.degrees(a) % 360
        right = np.cos(a) >= 0
        ax.text(1.16 * x, 1.16 * y, names.get(g, g.replace("TGME49_", "")), rotation=deg if right else deg - 180,
                rotation_mode="anchor", ha="left" if right else "right", va="center", fontsize=sfs.SMALL_PT)
    bw, bh = (ax.get_position().width * ax.figure.get_size_inches()[0],
              ax.get_position().height * ax.figure.get_size_inches()[1])
    ax.set_xlim(-2.3, 2.3)
    ax.set_ylim(-2.3 * bh / bw, 2.3 * bh / bw)
    ax.patch.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("\n".join(textwrap.wrap(title, 26)), fontsize=sfs.FONT_PT, pad=2)


def strata_trend():
    T = pd.read_csv(os.path.join(V4DATA, "ipms_strata.csv"))
    g = T.groupby("pairs")[["n", "kept_pct", "null_pct"]].mean()
    g["ratio"] = g["kept_pct"] / g["null_pct"]
    return T, g


def figure2(out, strata_in_main=True):
    nums = {}
    W, H = 7.6, 8.35
    fig = sfs.figure(W, H)
    rng = np.random.default_rng(1)
    kept, dropped, cols, loss, beyond, within, nulls, _lab = leaveout_matrix()

    # ---------------- row 1: A heatmap, B map
    cell = 0.20
    r1_top = H - 0.25
    hA = cell * len(kept)
    axA = sfs.heatmap_axes(fig, 1.50, r1_top - hA, len(CLASSES), len(kept), cell_in=cell)
    M = beyond.loc[kept, CLASSES].to_numpy(float)
    vmax = float(np.ceil(np.nanmax(np.abs(M)) / 2) * 2)
    norm = sfs.centred_norm(-vmax, 0, vmax)
    cmap = sfs.diverging_cmap(low=sfs.BLUE, high=sfs.MAGENTA)
    axA.imshow(M, cmap=cmap, norm=norm, alpha=sfs.ALPHA, aspect="auto",
               extent=(-0.5, len(CLASSES) - 0.5, len(kept) - 0.5, -0.5))
    axA.set_yticks(range(len(kept)))
    axA.set_yticklabels([f"{DISPLAY[t]} ({int(cols.loc[t, 'columns'])})" for t in kept])
    axA.set_xticks(range(len(CLASSES)))
    axA.set_xticklabels(CLASSES, rotation=45, ha="right", rotation_mode="anchor")
    axA.tick_params(length=0)
    for sp in axA.spines.values():
        sp.set_visible(False)
    cax = fig.add_axes(sfs._rect(fig, 1.50 + cell * len(CLASSES) + 0.10, r1_top - hA, 0.08, hA))
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.solids.set_alpha(sfs.ALPHA)
    tk = [-vmax, -vmax / 2, 0, vmax / 2, vmax]
    cb.set_ticks(tk)
    cb.set_ticklabels([f"{v:g}" for v in tk])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(length=2, width=0.6)
    cb.set_label("F1 loss beyond null (points)", labelpad=2)
    letter(fig, 0.02, H - 0.02, "A")
    nums["A"] = {"loss_beyond_null": beyond.loc[kept, CLASSES].round(2).to_dict("index"),
                 "within_null": within.loc[kept, CLASSES].to_dict("index"), "vmax": vmax, "dropped": dropped}

    R = load("clusters_ranked_fig.csv")
    R = R[np.isfinite(R["score"])].reset_index(drop=True)
    top8, top6 = R.head(8), R.head(6)
    U = load("umap_final.csv").dropna(subset=["u1", "u2"])
    lo1, hi1 = U["u1"].quantile([0.005, 1.0])
    lo2, hi2 = U["u2"].quantile([0.0, 1.0])
    inside = U["u1"].between(lo1, hi1) & U["u2"].between(lo2, hi2)
    V = U[inside]
    size = 2.20
    ux = 3.70
    axC = sfs.square_axes(fig, ux, r1_top - size, size)
    rest = ~V["cluster"].isin(top6["cluster"])
    axC.scatter(V.loc[rest, "u1"], V.loc[rest, "u2"], s=0.8, color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0,
                rasterized=True)
    hand = []
    for (_i, r), col in zip(top6.iterrows(), MODULE_COLOURS):
        m = V["cluster"] == r["cluster"]
        axC.scatter(V.loc[m, "u1"], V.loc[m, "u2"], s=1.8, color=col, alpha=sfs.ALPHA, lw=0, rasterized=True)
        hand.append(Line2D([], [], ls="", marker="o", ms=4, color=col, alpha=sfs.ALPHA,
                           label=MODULE_ABBR.get(r["name"], (r["name"],))[0]))
    span = max(hi1 - lo1, hi2 - lo2) * 1.08
    axC.set_xlim((lo1 + hi1) / 2 - span / 2, (lo1 + hi1) / 2 + span / 2)
    axC.set_ylim((lo2 + hi2) / 2 - span / 2, (lo2 + hi2) / 2 + span / 2)
    axC.set_xticks([])
    axC.set_yticks([])
    axC.set_xlabel("UMAP 1")
    axC.set_ylabel("UMAP 2")
    axC.legend(handles=hand, loc="upper left", bbox_to_anchor=(1.03, 1.0), borderaxespad=0, handletextpad=0.3,
               labelspacing=0.5, handlelength=0.8)
    letter(fig, ux - 0.35, H - 0.02, "B")
    nums["B"] = {"genes_on_map": int(len(U)), "genes_outside_view": int((~inside).sum()),
                 "modules": top6[["name", "genes"]].to_dict("records")}

    # ---------------- row 2: C networks
    idt = pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["gene_name"]
    names = {g: n for g, n in idt.dropna().astype(str).items() if n not in ("N/A", "nan", "")}
    N = load("networks.csv")
    r2_top = r1_top - size - 0.62
    nw = 1.80
    for i, (_i, r) in enumerate(N.iterrows()):
        ax = sfs.free_axes(fig, 0.12 + i * (nw + 0.06), r2_top - 1.85, nw, 1.85, kind="other")
        network(ax, str(r["shown"]).split(";"), set(str(r["shown_annotated"]).split(";")), r["edges"], names,
                r["name"])
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=5, color=KNOWN, alpha=sfs.ALPHA, label="known member"),
                        Line2D([], [], ls="", marker="o", ms=5, markerfacecolor=OTHER, markeredgecolor="#7A7A7A",
                               markeredgewidth=0.5, label="other member"),
                        Line2D([], [], color=GREY, lw=0.8, alpha=sfs.ALPHA, label="known interaction")],
               loc="upper center", bbox_to_anchor=(0.5, (r2_top - 1.85) / H), ncol=3, frameon=False,
               columnspacing=1.5)
    letter(fig, 0.02, r2_top + 0.30, "C")

    # ---------------- row 3: D new members, E IP-MS strata
    r3_top = r2_top - 1.85 - 0.95
    ex = 0.55
    hE = 1.30
    axE = sfs.cond_axes(fig, ex, r3_top - hE, 8, hE)
    bottoms = np.zeros(8)
    cats = (("known", KNOWN, "carries the module label"), ("other", OTHER, "other annotation"),
            ("uncharacterised", UNCHAR, "uncharacterised (hypothetical)"))
    for key, col, _l in cats:
        v = top8[key].to_numpy(float)
        axE.bar(range(8), v, sfs.BAR_FRAC, bottom=bottoms, color=col, alpha=sfs.ALPHA, lw=0)
        bottoms += v
    axE.set_ylim(0, 140)
    axE.set_yticks([0, 40, 80, 120])
    axE.set_ylabel("Genes")
    axE.set_xticks(range(8))
    axE.set_xticklabels([MODULE_ABBR.get(nm, (nm,))[0] for nm in top8["name"]], rotation=45, ha="right",
                        rotation_mode="anchor")
    axE.tick_params(axis="x", pad=4)
    axE.legend(handles=[Patch(color=c, alpha=sfs.ALPHA, lw=0, label=l) for _k, c, l in cats[::-1]],
               loc="upper left", bbox_to_anchor=(1.04, 1.0), borderaxespad=0, handlelength=1.0)
    letter(fig, 0.02, r3_top + 0.20, "D")
    nums["D"] = top8[["name", "genes", "known", "other", "uncharacterised", "fold_vs_shuffled", "label"]].to_dict("records")

    T, g = strata_trend()
    order = ["crosslinks", "top 5", "top 10", "top 20", "all"]
    nums["E"] = {k: {"pairs": int(g.loc[k, "n"]), "ParaScape_pct": round(float(g.loc[k, "kept_pct"]), 2),
                     "shuffled_pct": round(float(g.loc[k, "null_pct"]), 2), "fold": round(float(g.loc[k, "ratio"]), 2)}
                 for k in order}
    if strata_in_main:
        fx = 4.55
        axF = sfs.cond_axes(fig, fx, r3_top - hE, 10, hE)
        axF.set_ylim(0.3, 60)
        log_ticks(axF, [1, 10])
        for i, p in enumerate(order):
            d = T[T["pairs"] == p]
            bars_points(axF, 2 * i, d["null_pct"], GREY, bottom=0.3, rng=rng)
            bars_points(axF, 2 * i + 1, d["kept_pct"], PARA_LIGHT, bottom=0.3, rng=rng)
            group_line(axF, 2 * i, 2 * i + 1, p, 0.06, rotation=45)
        axF.set_xticks([])
        axF.set_ylabel("Pairs in the same module (%)")
        axF.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="shuffled genes"),
                            Patch(color=PARA_LIGHT, alpha=sfs.ALPHA, lw=0, label="ParaScape, interaction data left out")],
                   loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.15, handlelength=1.0)
        letter(fig, fx - 0.55, r3_top + 0.20, "E")
    return fig, nums


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--strata", choices=("main", "supplement"), default="main")
    args = ap.parse_args(argv)
    style()
    allnums = {}
    for name, fn in (("fig1", figure1), ("fig2", lambda o: figure2(o, args.strata == "main"))):
        fig, nums = fn(args.out)
        probs = sfs.check_figure(fig)
        print(name, "check_figure:", probs if probs else "clean")
        for ext in ("png", "svg", "pdf"):
            fig.savefig(os.path.join(args.out, f"{name}.{ext}"), dpi=300)
        plt.close(fig)
        allnums[name] = nums
    allnums["sources"] = USED
    json.dump(allnums, open(os.path.join(args.out, "numbers_v4.json"), "w"), indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
