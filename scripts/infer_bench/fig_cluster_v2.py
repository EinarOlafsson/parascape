"""Draw the clustering paper figures, version 2 (drafts), from cluster_fig_v2.py output.

fig1_draft  "Normalised ParaScape data recover known biology": A schematic; B what study explains,
            before and after (runs vs contrasts) with run-level UMAPs; C coarse positive-control sets over
            the size-matched null; D held-out F1 by label class (final, E15, shuffled labels).
fig2_draft  "What each data type contributes, and what is new": A leave one data type out against a
            size-matched random-column null, with column counts; B host-facing labels; C the map with named
            modules; D networks; E new knowledge (ranked clusters, prospective checks).
dev_fig     normalisation arms, positive-control heatmap, EFAAR pair recall, single-study dominance,
            weight/coverage sweep, and the cell-cycle-removed arm.

    python scripts/infer_bench/fig_cluster_v2.py --out /media/carruthers/mnt2/parascape/cluster_fig_v2
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys
import textwrap

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
import fig_cluster_all as FA  # noqa: E402

sfs = FA.sfs
NORM = "/media/carruthers/mnt2/parascape/infer_bench/cluster_all_norm_2026_11_30"
SELECT = "/media/carruthers/mnt2/parascape/infer_bench/cluster_all_select_2026_11_30"
OLD = "/media/carruthers/mnt2/parascape/cluster_all_fig"
LABEL_CLASS = {"hyperLOPIT niche": "location", "compartment (papers)": "location",
               "hyperLOPIT niche (copied by orthology)": "location",
               "complex (CORUM human, copied by orthology)": "complexes",
               "interaction module (STRING, measured in Toxoplasma)": "complexes",
               "interaction module (STRING, copied by orthology)": "complexes",
               "KEGG pathway (copied by orthology)": "function", "enzymatic function (EC class)": "function",
               "host-facing (papers)": "host", "effect on host": "host", "cell-cycle phase": "cell cycle"}
SHORT = {"golgi_secretory_vesicular": "Golgi/vesicles", "pellicle_PM_IMC": "pellicle", "apical_secretory": "apical",
         "ribosome_RNP": "RNP", "mito. ribosome": "mito. ribos.", "dense granule": "dense gran."}
UNCHARACTERISED = r"hypothetical|uncharacteri|unknown function"
#: Labels that name a process or a complex, preferred when a cluster is named (location only when nothing else).
NAME_ORDER = ("KEGG pathway (copied by orthology)", "complex (CORUM human, copied by orthology)",
              "interaction module (STRING, measured in Toxoplasma)", "interaction module (STRING, copied by orthology)",
              "enzymatic function (EC class)", "host-facing (papers)", "compartment (papers)", "hyperLOPIT niche",
              "hyperLOPIT niche (copied by orthology)", "cell-cycle phase")


def short(name):
    n = str(name).replace("LOPIT: ", "")
    n = SHORT.get(n, n)
    return n.replace("XL-MS module", "XL").replace("_", " ")


def clean_class(c):
    import re
    c = re.sub(r"\s*\(tgo\d+\)", "", str(c))
    m = re.match(r"module \d+ \(hub [^:]+: (.*)\)", c)
    if m:
        c = re.sub(r",? putative", "", m.group(1)) + " module"
    return c.split(" (")[0].replace("_", " ")


CLASSES = ["location", "complexes", "function", "host", "cell cycle", "all"]
FINAL, E15C, SHUF = sfs.TEAL, sfs.MAGENTA, sfs.CONTROL


def class_means(row_or_frame):
    """{label class: mean F1} from f1:<label> columns."""
    out = {}
    for cl in CLASSES[:-1]:
        cols = [f"f1:{k}" for k, v in LABEL_CLASS.items() if v == cl]
        out[cl] = row_or_frame[cols].mean(axis=1) if isinstance(row_or_frame, pd.DataFrame) else \
            np.nanmean([row_or_frame[c] for c in cols])
    return out


def status(fig):
    note = ("DRAFT (curated controls, 88 of 180 studies)" if "curated" in os.environ.get("PARASCAPE_DECISIONS", "")
            else "DRAFT (controls for 31 of 133 studies)")
    fig.text(0.995, 0.997, note, ha="right", va="top", fontsize=sfs.SMALL_PT, color=sfs.CONTROL)


# ------------------------------------------------------------------------------------------- figure 1
def schematic(ax):
    """Inputs -> per-study QC and normalisation -> one gene map -> clusters -> held-out check."""
    from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch
    grey, edge = "#E0E0E0", "#9A9A9A"
    inputs = ["RNA-seq", "MS", "IP-MS", "XL-MS", "chromatin", "sequence"]
    for i, t in enumerate(inputs):
        y = 5 - i
        ax.add_patch(FancyBboxPatch((0, y - 0.38), 1.9, 0.76, boxstyle="round,pad=0.02,rounding_size=0.15",
                                    fc=grey, ec=edge, lw=0.6))
        ax.text(0.95, y, t, ha="center", va="center", fontsize=sfs.SMALL_PT)
        ax.add_patch(FancyArrowPatch((2.0, y), (3.0, 2.5), arrowstyle="-|>", mutation_scale=6, lw=0.6, color="black"))
    # normalise: three per-study bars brought to one level
    ax.add_patch(FancyBboxPatch((3.1, 1.3), 2.0, 2.4, boxstyle="round,pad=0.02,rounding_size=0.15", fc=grey, ec=edge, lw=0.6))
    for j, (h0, h1) in enumerate(((0.5, 0.9), (1.1, 0.9), (0.8, 0.9))):
        ax.add_patch(Rectangle((3.35 + 0.55 * j, 1.65), 0.18, h0, fc=sfs.CONTROL, alpha=sfs.ALPHA, lw=0))
        ax.add_patch(Rectangle((3.55 + 0.55 * j, 1.65), 0.18, h1, fc=sfs.TEAL, alpha=sfs.ALPHA, lw=0))
    ax.text(4.1, 3.35, "normalise", ha="center", va="center", fontsize=sfs.SMALL_PT)
    ax.add_patch(FancyArrowPatch((5.2, 2.5), (5.9, 2.5), arrowstyle="-|>", mutation_scale=7, lw=0.7, color="black"))
    # gene map: a genes x columns grid
    rng = np.random.default_rng(1)
    for r in range(6):
        for c in range(5):
            ax.add_patch(Rectangle((6.0 + 0.32 * c, 1.0 + 0.5 * r), 0.3, 0.46, fc=sfs.BLUE,
                                   alpha=0.15 + 0.5 * rng.random(), lw=0))
    ax.add_patch(FancyArrowPatch((7.75, 2.5), (8.45, 2.5), arrowstyle="-|>", mutation_scale=7, lw=0.7, color="black"))
    # clusters: three groups of dots
    for (cx, cy), col in zip(((9.1, 3.3), (9.9, 1.9), (8.9, 1.6)), (sfs.TEAL, sfs.NAVY, sfs.AMBER)):
        p = rng.normal(0, 0.22, (7, 2))
        ax.scatter(cx + p[:, 0], cy + p[:, 1], s=6, color=col, alpha=sfs.ALPHA, lw=0)
    ax.text(9.4, 4.3, "clusters", ha="center", va="center", fontsize=sfs.SMALL_PT)
    ax.add_patch(FancyArrowPatch((10.45, 2.5), (11.15, 2.5), arrowstyle="-|>", mutation_scale=7, lw=0.7, color="black"))
    # held-out check: a bar against a grey control bar
    ax.add_patch(Rectangle((11.4, 1.2), 0.4, 0.3, fc=sfs.CONTROL, alpha=sfs.ALPHA, lw=0))
    ax.add_patch(Rectangle((11.95, 1.2), 0.4, 2.0, fc=sfs.TEAL, alpha=sfs.ALPHA, lw=0))
    ax.plot([11.3, 12.5], [1.2, 1.2], color="black", lw=0.6)
    ax.text(11.9, 3.75, "held-out", ha="center", va="center", fontsize=sfs.SMALL_PT)
    ax.set_xlim(-0.1, 12.6)
    ax.set_ylim(-0.5, 5.5)
    ax.axis("off")


def umap_by_study(ax, frame, top_studies):
    cols = [sfs.BLUE, sfs.TEAL, sfs.NAVY, sfs.MAGENTA, sfs.AMBER, sfs.LIGHTBLUE]
    other = ~frame["study"].isin(top_studies)
    ax.scatter(frame.loc[other, "u1"], frame.loc[other, "u2"], s=1.5, color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0,
               rasterized=True)
    for s_, c in zip(top_studies, cols):
        m = frame["study"] == s_
        ax.scatter(frame.loc[m, "u1"], frame.loc[m, "u2"], s=3, color=c, alpha=sfs.ALPHA, lw=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")


def figure1(d, out):
    r2 = pd.read_csv(os.path.join(d, "study_r2.csv"))
    before = pd.read_csv(os.path.join(d, "runumap_before.csv"))
    after = pd.read_csv(os.path.join(d, "runumap_after.csv"))
    sets = pd.read_csv(os.path.join(d, "sets.csv"))
    f1 = pd.read_csv(os.path.join(d, "f1_validation_data.csv") if os.path.exists(os.path.join(d, "f1_validation_data.csv")) else os.path.join(OLD, "f1_validation_data.csv"))
    fig = sfs.figure(7.8, 7.9)
    status(fig)
    a = sfs.free_axes(fig, 0.3, 6.25, 6.8, 1.3, kind="schematic")
    schematic(a)
    sfs.panel_letter(fig, a, "A", dx_in=0.25)
    # B
    b1 = sfs.cond_axes(fig, 0.55, 4.1, 2, 1.45)
    b1.set_ylim(-5, 105)
    sfs.cond_plot(b1, [100 * r2["raw_runs"].dropna().to_numpy(), 100 * r2["contrasts"].dropna().to_numpy()],
                  colors=[sfs.CONTROL, FINAL], kind="violin")
    b1.set_xticks([0, 1]); b1.set_xticklabels(["runs", "contrasts"], rotation=45, ha="right", rotation_mode="anchor")
    b1.set_ylabel("Variance explained by study (%)")
    sfs.panel_letter(fig, b1, "B")
    order = after["study"].value_counts().index.tolist()[:6]
    top_before = [s for s in order if s in set(before["study"])]
    top_before += [s for s in before["study"].value_counts().index if s not in top_before][: max(0, 6 - len(top_before))]
    b2 = sfs.square_axes(fig, 1.6, 4.1, 1.45)
    umap_by_study(b2, before, top_before[:6])
    b2.set_title("runs (log TPM)", fontsize=sfs.FONT_PT)
    b3 = sfs.square_axes(fig, 3.3, 4.1, 1.45)
    umap_by_study(b3, after, top_before[:6])
    b3.set_title("contrasts", fontsize=sfs.FONT_PT)
    # D (beside B)
    seeds = f1[f1["arm"].isin(["chosen", "E15 chosen", "shuffled"])].copy()
    seeds["class"] = seeds["label"].map(LABEL_CLASS)
    byc = seeds.groupby(["arm", "seed", "class"])["f1"].mean().reset_index()
    allm = seeds.groupby(["arm", "seed"])["f1"].mean().reset_index().assign(**{"class": "all"})
    byc = pd.concat([byc, allm])
    dax = sfs.cond_axes(fig, 5.55, 4.1, 3 * 3, 1.45)
    data, cols, ctrl, ticks = [], [], [], []
    for cl in ("location", "complexes", "all"):
        for arm, colour, tick in (("shuffled", SHUF, "shuffled"), ("E15 chosen", E15C, "E15"), ("chosen", FINAL, "final")):
            data.append(byc[(byc["arm"] == arm) & (byc["class"] == cl)]["f1"].to_numpy(float))
            cols.append(colour); ticks.append(tick)
            if arm == "shuffled":
                ctrl.append(len(data) - 1)
    dax.set_ylim(0, 0.6)
    sfs.cond_plot(dax, data, colors=cols, control=ctrl)
    dax.set_xticks(range(len(ticks))); dax.set_xticklabels(ticks, rotation=45, ha="right", rotation_mode="anchor")
    dax.tick_params(axis="x", pad=4)
    dax.set_ylabel("F1, unseen families")
    for i, cl in enumerate(("location", "complexes", "all")):
        sfs.group_line(dax, 3 * i, 3 * i + 2, cl, y_axes=-0.5)
    sfs.panel_letter(fig, dax, "D", dx_in=0.5)
    # C: coarse sets, final seeds as points, null 95 % band in grey
    fs_ = sets[sets["method"] == "final"]
    names = list(dict.fromkeys(fs_["set"]))
    cax = sfs.cond_axes(fig, 0.55, 1.45, len(names), 1.3)
    vals = [fs_.loc[fs_["set"] == n, "enrichment"].to_numpy(float) for n in names]
    top = np.nanmax(np.concatenate(vals))
    cax.set_yscale("log")
    cax.set_ylim(0.3, top * 1.6)
    for i, n in enumerate(names):
        g = fs_[fs_["set"] == n]
        cax.bar(i, g["null_hi"].mean() - g["null_lo"].mean(), bottom=g["null_lo"].mean(), width=sfs.BAR_FRAC,
                color=SHUF, alpha=sfs.ALPHA, lw=0, zorder=1)
        cax.bar(i, np.nanmean(vals[i]) - 1, bottom=1, width=sfs.BAR_FRAC * 0.55, color=FINAL, alpha=sfs.ALPHA, lw=0,
                zorder=2)
        sfs.jitter_points(cax, i, vals[i], FINAL, width=0.2)
    cax.axhline(1, **sfs.REFLINE)
    cax.set_xlim(-0.5, len(names) - 0.5)
    cax.set_xticks(range(len(names)))
    cax.set_xticklabels([short(n) for n in names], rotation=45, ha="right", rotation_mode="anchor")
    cax.set_ylabel("Kept together over null")
    nb = sum(not n.startswith(("LOPIT", "XL-MS")) for n in names)
    nl = sum(n.startswith("LOPIT") for n in names)
    sfs.group_line(cax, 0, nb - 1, "complexes and organelles", y_axes=-0.5)
    sfs.group_line(cax, nb, nb + nl - 1, "hyperLOPIT compartments", y_axes=-0.5)
    sfs.group_line(cax, nb + nl, len(names) - 1, "crosslink modules", y_axes=-0.5)
    sfs.panel_letter(fig, cax, "C")
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    fig.legend([Patch(color=FINAL, alpha=sfs.ALPHA, lw=0), Patch(color=E15C, alpha=sfs.ALPHA, lw=0),
                Patch(color=SHUF, alpha=sfs.ALPHA, lw=0), Line2D([], [], **sfs.REFLINE)],
               ["final method", "E15", "shuffled / null (95 %)", "chance (1)"], loc="lower center", ncol=4,
               frameon=False)
    print("fig1 check_figure:", sfs.check_figure(fig))
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(out, f"fig1_draft.{ext}"), dpi=300)
    byc.to_csv(os.path.join(out, "fig1_D_data.csv"), index=False)
    return {"study_r2_median_runs": float(r2["raw_runs"].median()), "study_r2_median_contrasts": float(r2["contrasts"].median()),
            "study_r2_median_centred": float(r2["centred"].median()),
            "f1_all": byc[byc["class"] == "all"].groupby("arm")["f1"].mean().round(4).to_dict(),
            "sets": fs_.groupby("set")["enrichment"].mean().round(1).to_dict()}


# ------------------------------------------------------------------------------------------- figure 2
def figure2(d, out):
    L = pd.read_csv(os.path.join(d, "leaveout.csv"))
    ncols = pd.read_csv(os.path.join(d, "data_type_columns.csv")).set_index("data type")
    sets = pd.read_csv(os.path.join(d, "sets.csv"))
    fpath = os.path.join(d, "f1_validation_data.csv")
    f1 = pd.read_csv(fpath if os.path.exists(fpath) else os.path.join(OLD, "f1_validation_data.csv"))
    T = pd.read_csv(os.path.join(d, "clusters_ranked_fig.csv"))
    ts = pd.read_csv(os.path.join(d, "timesplit.csv"))
    ho = pd.read_csv(os.path.join(d, "heldout_pairs.csv"))
    res = pickle.load(open(os.path.join(d, "final_seed0.pkl"), "rb"))
    cm = pd.concat([L[["arm", "draw", "seed"]], pd.DataFrame(class_means(L)),
                    L[["mean_f1"]].rename(columns={"mean_f1": "all"})], axis=1)
    full = cm[cm["arm"] == "full"][CLASSES].mean()
    types = list(ncols.index)
    loss = pd.DataFrame(index=types, columns=CLASSES, dtype=float)
    beyond = loss.copy()
    for t in types:
        own = cm[cm["arm"] == t][CLASSES].mean()
        nul = cm[cm["arm"] == f"null:{t}"][CLASSES]
        loss.loc[t] = 100 * (full - own)
        beyond.loc[t] = 100 * ((full - own) - ((full - nul.mean()) if len(nul) else 0))
    beyond.to_csv(os.path.join(out, "fig2_A_loss_beyond_null_points.csv"))
    loss.to_csv(os.path.join(out, "fig2_A_loss_points.csv"))
    fig = sfs.figure(7.8, 10.3)
    status(fig)
    cell = 0.24
    y0 = 7.35
    aax = sfs.free_axes(fig, 1.5, y0, len(CLASSES) * cell, len(types) * cell, kind="other")
    V = beyond.to_numpy(float)
    hi = max(np.nanmax(np.abs(V)), 1.0)
    im = aax.imshow(V, cmap=sfs.diverging_cmap(), norm=sfs.centred_norm(-hi, 0.0, hi), aspect="equal", alpha=sfs.ALPHA)
    aax.set_yticks(range(len(types))); aax.set_yticklabels(types)
    aax.set_xticks(range(len(CLASSES))); aax.set_xticklabels(CLASSES, rotation=45, ha="right", rotation_mode="anchor")
    for sp in aax.spines.values():
        sp.set_visible(False)
    cbx = sfs.free_axes(fig, 1.5 + len(CLASSES) * cell + 0.08, y0, 0.08, len(types) * cell, kind="other")
    cb = fig.colorbar(im, cax=cbx)
    cb.set_label("F1 loss beyond null (points)")
    cb.outline.set_visible(False)
    nax = sfs.free_axes(fig, 3.6, y0, 0.75, len(types) * cell, kind="other")
    nax.barh(np.arange(len(types)), ncols.loc[types, "columns"].to_numpy(float), height=sfs.BAR_FRAC, color=sfs.NAVY,
             alpha=sfs.ALPHA, lw=0)
    nax.set_ylim(len(types) - 0.5, -0.5)
    nax.set_yticks([])
    nax.set_xscale("symlog", linthresh=1)
    nax.set_xlim(0, 2000)
    nax.set_xticks([1, 100]); nax.set_xticklabels(["1", "100"])
    nax.set_xlabel("Columns")
    sfs.panel_letter(fig, aax, "A", dx_in=1.4)
    # B: host-facing labels and secretory sets
    hb = sfs.cond_axes(fig, 5.0, y0 + 0.3, 6, 1.3)
    data, cols, ctrl, ticks = [], [], [], []
    for lab in ("host-facing (papers)", "effect on host"):
        for arm, colour, sh in (("shuffled", SHUF, "shuffled"), ("E15 chosen", E15C, "E15"), ("chosen", FINAL, "final")):
            data.append(f1[(f1["arm"] == arm) & (f1["label"] == lab)]["f1"].to_numpy(float))
            cols.append(colour); ticks.append(sh)
            if arm == "shuffled":
                ctrl.append(len(data) - 1)
    hb.set_ylim(0, 0.8)
    sfs.cond_plot(hb, data, colors=cols, control=ctrl)
    hb.set_xticks(range(6)); hb.set_xticklabels(ticks, rotation=45, ha="right", rotation_mode="anchor")
    hb.tick_params(axis="x", pad=4)
    hb.set_ylabel("F1, unseen families")
    sfs.group_line(hb, 0, 2, "host-facing", y_axes=-0.6)
    sfs.group_line(hb, 3, 5, "host effect", y_axes=-0.6)
    sfs.panel_letter(fig, hb, "B", dx_in=0.5)
    hs = sfs.cond_axes(fig, 6.95, y0 + 0.3, 3, 1.3)
    fs_ = sets[sets["method"] == "final"]
    nm3 = ["rhoptry", "dense granule", "microneme"]
    hs.set_ylim(0, max(fs_[fs_["set"].isin(nm3)]["enrichment"].max() * 1.15, 2))
    for i, n in enumerate(nm3):
        g = fs_[fs_["set"] == n]
        hs.bar(i, g["null_hi"].mean() - g["null_lo"].mean(), bottom=g["null_lo"].mean(), width=sfs.BAR_FRAC, color=SHUF,
               alpha=sfs.ALPHA, lw=0)
        hs.bar(i, g["enrichment"].mean() - 1, bottom=1, width=sfs.BAR_FRAC * 0.55, color=FINAL, alpha=sfs.ALPHA, lw=0)
        sfs.jitter_points(hs, i, g["enrichment"].to_numpy(float), FINAL, width=0.2)
    hs.axhline(1, **sfs.REFLINE)
    hs.set_xticks(range(3)); hs.set_xticklabels(["ROP", "GRA", "MIC"], rotation=45, ha="right", rotation_mode="anchor")
    hs.set_ylabel("Over null")
    # C: map
    um = pd.read_csv(os.path.join(d, "umap_final.csv"))
    xy = um[["u1", "u2"]].to_numpy(float)
    part = res.partition
    named = pd.read_csv(os.path.join(d, "networks.csv"))
    ranked = T[np.isfinite(T["score"])]
    palette = FA.BOX + [sfs.TEAL, sfs.BLUE, sfs.LIGHTBLUE]
    show = list(named["cluster"]) + [c for c in ranked["cluster"].head(3) if c not in set(named["cluster"])]
    cmap = {c: palette[i % len(palette)] for i, c in enumerate(show)}
    names_c = {int(r["cluster"]): r["name"] for _i, r in T.iterrows()}
    mx = sfs.square_axes(fig, 0.5, 3.15, 2.85)
    other = ~np.isin(part, show)
    mx.scatter(xy[other, 0], xy[other, 1], s=1.0, color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0, rasterized=True)
    for c in show:
        m = part == c
        mx.scatter(xy[m, 0], xy[m, 1], s=2.4, color=cmap[c], alpha=sfs.ALPHA, lw=0, rasterized=True)
    lo_, hi_ = np.nanpercentile(xy, 0.5, axis=0), np.nanpercentile(xy, 99.5, axis=0)
    pad = 0.04 * (hi_ - lo_)
    mx.set_xlim(lo_[0] - pad[0], hi_[0] + pad[0]); mx.set_ylim(lo_[1] - pad[1], hi_[1] + pad[1])
    mx.set_xticks([]); mx.set_yticks([]); mx.set_xlabel("UMAP 1"); mx.set_ylabel("UMAP 2")
    sfs.panel_letter(fig, mx, "C")
    from matplotlib.patches import Patch
    mx.legend([Patch(color=cmap[c], alpha=sfs.ALPHA, lw=0) for c in show],
              ["\n".join(textwrap.wrap(names_c.get(c, str(c)), 24)[:2]) for c in show], loc="upper left",
              bbox_to_anchor=(1.02, 1.0), frameon=False, handlelength=0.8)
    # E (right of C): new knowledge
    top = ranked.head(8)
    ex = sfs.cond_axes(fig, 5.55, 4.6, len(top), 1.25)
    xs = np.arange(len(top))
    b0 = np.zeros(len(top))
    for col, colour, lab in (("known", sfs.NAVY, "annotated"), ("other", sfs.BACKGROUND, "other"),
                             ("uncharacterised", sfs.TEAL, "uncharacterised")):
        v = top[col].to_numpy(float)
        ex.bar(xs, v, bottom=b0, width=sfs.BAR_FRAC, color=colour, alpha=sfs.ALPHA, lw=0, label=lab)
        b0 += v
    ex.set_xticks(xs)
    ex.set_xticklabels([textwrap.shorten(n, 16, placeholder="…") for n in top["name"]], rotation=45, ha="right",
                       rotation_mode="anchor")
    ex.set_ylabel("Genes")
    ex.tick_params(axis="x", pad=4)
    ex.set_ylim(0, b0.max() * 1.6)
    ex.legend(loc="upper left", ncol=3, frameon=False, handlelength=0.8, columnspacing=0.6, handletextpad=0.3,
              bbox_to_anchor=(-0.05, 1.02))
    sfs.panel_letter(fig, ex, "E", dx_in=0.5)
    tx = sfs.cond_axes(fig, 5.55, 2.75, 3, 0.9)
    data = [ts[ts["arm"] == a_]["f1"].to_numpy(float) for a_ in ("shuffled", "E15", "final")]
    tx.set_ylim(0, max(0.05, np.nanmax(np.concatenate(data)) * 1.25))
    sfs.cond_plot(tx, data, colors=[SHUF, E15C, FINAL], control=0)
    tx.set_xticks(range(3)); tx.set_xticklabels(["shuffled", "E15", "final"], rotation=45, ha="right",
                                               rotation_mode="anchor")
    tx.set_ylabel("F1, 2024-26")
    hx = sfs.cond_axes(fig, 6.65, 2.75, 4, 0.9)
    data, cols = [], []
    for pr in ("crosslinks", "IP-MS"):
        for arm, colour in (("final", FINAL), ("without interaction columns", sfs.NAVY)):
            data.append(ho[(ho["pairs"] == pr) & (ho["arm"] == arm)]["excess_points"].to_numpy(float))
            cols.append(colour)
    hx.set_ylim(-2, max(2, np.nanmax(np.concatenate(data)) * 1.2))
    sfs.cond_plot(hx, data, colors=cols)
    hx.axhline(0, **sfs.REFLINE)
    hx.set_xticks(range(4)); hx.set_xticklabels(["XL all", "XL held", "IP all", "IP held"], rotation=45, ha="right",
                                               rotation_mode="anchor")
    hx.set_ylabel("Above null (pts)")
    # D: networks
    for i, (_i, r) in enumerate(named.iterrows()):
        kax = sfs.free_axes(fig, 0.1 + i * 1.93, 0.45, 1.82, 1.3, kind="other")
        shown = str(r["shown"]).split(";")
        ann = set(str(r["shown_annotated"]).split(";")) if isinstance(r["shown_annotated"], str) else set()
        draw_network(kax, shown, ann, r["edges"], FA.BOX[i])
        kax.set_title("\n".join(textwrap.wrap(r["name"], 28)[:2]), fontsize=sfs.FONT_PT)
        if i == 0:
            sfs.panel_letter(fig, kax, "D", dx_in=0.05)
    print("fig2 check_figure:", sfs.check_figure(fig))
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(out, f"fig2_draft.{ext}"), dpi=300)
    return {"loss_beyond_null_all": beyond["all"].round(2).to_dict(), "loss_all": loss["all"].round(2).to_dict(),
            "columns": ncols["columns"].to_dict(),
            "full_f1": float(full["all"]), "timesplit": ts.groupby("arm")["f1"].mean().round(3).to_dict(),
            "timesplit_genes": [int(ts["train_genes"].iloc[0]), int(ts["test_genes"].iloc[0])],
            "heldout": {f"{k[0]} | {k[1]}": v for k, v in ho.groupby(["pairs", "arm"])["excess_points"].mean().round(2).items()},
            "top_clusters": top[["name", "genes", "known", "uncharacterised", "fold_vs_shuffled"]].to_dict("records")}


def draw_network(ax, shown, ann, edges, colour_box):
    """The stored network of figure 2D (genes in `shown`, edges 'a-b;...'), laid out as FA.network does."""
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(shown)
    for e in str(edges).split(";"):
        if "-" in e:
            a, b = e.split("-", 1)
            if a in G and b in G:
                G.add_edge(a, b)
    comps = sorted(nx.connected_components(G), key=len, reverse=True)
    main = [g for g in shown if comps and g in comps[0]] if comps and len(comps[0]) >= 3 else []
    rest = [g for g in shown if g not in main]
    cx = -0.75 if rest else 0.0
    pos = {}
    for i, g in enumerate(main):
        a = np.pi / 2 - 2 * np.pi * i / len(main)
        pos[g] = (cx + 0.95 * np.cos(a), 0.95 * np.sin(a))
    for i, g in enumerate(rest):
        pos[g] = (1.05 if main else 0.0, 1.0 - 2.0 * i / max(len(rest) - 1, 1) if len(rest) > 1 else 0.0)
    for a_, b_ in G.edges:
        ax.plot([pos[a_][0], pos[b_][0]], [pos[a_][1], pos[b_][1]], color=sfs.CONTROL, lw=0.6, alpha=sfs.ALPHA, zorder=1)
    names = NAMES
    for g in shown:
        x, y = pos[g]
        ax.scatter(x, y, s=20, color=sfs.NAVY if g in ann else sfs.TEAL, alpha=sfs.ALPHA, lw=0, zorder=2)
        nm = names.get(g, g.replace("TGME49_", ""))
        if g in main:
            dx = x - cx
            ax.text(cx + dx * 1.17, y * 1.17, nm, ha="left" if dx > 0.15 else ("right" if dx < -0.15 else "center"),
                    va="center", fontsize=sfs.SMALL_PT)
        else:
            ax.text(x + 0.12, y, nm, ha="left", va="center", fontsize=sfs.SMALL_PT)
    ax.set_xlim(-2.55, 2.45); ax.set_ylim(-1.4, 1.4)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(colour_box)


NAMES: dict = {}


def prepare_networks(d, nodes):
    """Name and rank the clusters, choose the four networks, and store them with the UMAP.

    A cluster is named after its enriched label (q < 0.05, at least 1.25x the shuffled choice) from the
    first label in NAME_ORDER that has one, so a process or complex names it before a compartment does.
    Ranked for new knowledge: at least 3 annotated members and 2 uncharacterised ones (hypothetical or
    uncharacterised product, no paper in the literature findings), at most 150 genes; rank = rank of the
    enrichment + rank of the number of uncharacterised members."""
    res = pickle.load(open(os.path.join(d, "final_seed0.pkl"), "rb"))
    ids = nodes["gene_id"].astype(str).to_numpy()
    pairs, _c = FA.pair_sets(ids)
    known = np.unique(np.vstack([pairs["CORUM"], pairs["STRING meas."]]), axis=0)
    upath = os.path.join(d, "umap_final.csv")
    if not os.path.exists(upath):
        import umap
        U = umap.UMAP(n_neighbors=15, min_dist=0.1, metric="cosine", random_state=0).fit_transform(res.embedding)
        xy = np.full((len(ids), 2), np.nan)
        xy[res.rows] = U
        pd.DataFrame({"gene_id": ids, "u1": xy[:, 0], "u2": xy[:, 1], "cluster": res.partition}).to_csv(upath, index=False)
    from parascape import cluster_all as CA
    labels = CA.known_labels(nodes)
    part = res.partition
    e = pd.read_csv(os.path.join(d, "final_enrichment.csv"))
    e = e[e["fold_vs_shuffled"] >= CA.KNOWN_FOR_MIN].copy()
    e["order"] = e["label"].map({n: i for i, n in enumerate(NAME_ORDER)}).fillna(99)
    prod = nodes["product"].astype(str)
    lit = pd.to_numeric(nodes.get("lit_n_papers", pd.Series(0, index=nodes.index)), errors="coerce").fillna(0)
    unchar = prod.str.lower().str.contains(UNCHARACTERISED, regex=True).to_numpy() & (lit.to_numpy() == 0)
    a, b = known[:, 0], known[:, 1]
    same = (part[a] == part[b]) & (part[a] >= 0)
    rows = []
    for c, g in e.sort_values(["order", "q"]).groupby("cluster", sort=False):
        r = g.iloc[0]
        mem = np.flatnonzero(part == c)
        y = labels[r["label"]]
        ann = mem[np.asarray([str(v) == str(r["class"]) for v in y[mem]])]
        rows.append({"cluster": int(c), "name": clean_class(r["class"]), "label": r["label"], "class": r["class"],
                     "genes": len(mem), "known": len(ann), "uncharacterised": int(unchar[mem].sum() - unchar[ann].sum()),
                     "fold_vs_shuffled": float(r["fold_vs_shuffled"]), "q": float(r["q"]),
                     "known_pairs": int((same & (part[a] == c)).sum())})
    T = pd.DataFrame(rows)
    T["other"] = T["genes"] - T["known"] - T["uncharacterised"]
    ok = (T["known"] >= 3) & (T["uncharacterised"] >= 2) & (T["genes"] <= 150)
    T["score"] = np.where(ok, T["fold_vs_shuffled"].rank(ascending=False) + T["uncharacterised"].rank(ascending=False),
                          np.inf)
    T = T.sort_values(["score", "fold_vs_shuffled"], ascending=[True, False]).reset_index(drop=True)
    dup = T["name"].duplicated(keep=False)
    T.loc[dup, "name"] = T.loc[dup, "name"] + " " + T.loc[dup].groupby("name").cumcount().add(1).astype(str)
    T.to_csv(os.path.join(d, "clusters_ranked_fig.csv"), index=False)
    # candidates: uncharacterised members of the ten best-ranked clusters, with their evidence
    top = T[np.isfinite(T["score"])].head(10)
    genes = [g for c in top["cluster"] for g in np.flatnonzero((part == c) & unchar)]
    ev = CA.gene_evidence(res, genes)
    ev = ev[ev["toward_cluster"] >= 0.3].assign(s=lambda x: x["toward_cluster"] * x["cluster_vs_random"])
    best = {g: "; ".join(f"{CA.VIEW_NAMES.get(v, v)} ({t:.2f})" for v, t in zip(x["view"].head(4), x["toward_cluster"].head(4)))
            for g, x in ev.sort_values("s", ascending=False).groupby("gene")}
    nm = top.set_index("cluster")["name"]
    pd.DataFrame([{"cluster": int(part[g]), "cluster_name": nm.loc[part[g]], "gene_id": ids[g], "product": prod.iloc[g],
                   "confidence": round(float(res.confidence[g]), 3), "pulled_toward_cluster_by": best.get(g, ""),
                   "hyperLOPIT": nodes["lopit_unified"].fillna("").astype(str).iloc[g]} for g in genes]) \
        .sort_values(["cluster", "confidence"], ascending=[True, False]).to_csv(
            os.path.join(d, "uncharacterised_candidates_fig.csv"), index=False)
    # networks: the four named clusters (process names, <= 250 genes) with the most known pairs
    pick = T[(T["genes"] <= 250) & (T["label"] != "hyperLOPIT niche")].sort_values("known_pairs", ascending=False) \
        .drop_duplicates("name").head(4)
    out = []
    for _i, r in pick.iterrows():
        mem = np.flatnonzero(part == r["cluster"])
        y = labels[r["label"]]
        ann = set(mem[np.asarray([str(v) == str(r["class"]) for v in y[mem]])])
        ms = set(mem)
        edges = [(int(x), int(y_)) for x, y_ in known if x in ms and y_ in ms]
        deg = pd.Series(0, index=list(mem))
        for x, y_ in edges:
            deg[x] += 1; deg[y_] += 1
        a_ = sorted([g for g in mem if g in ann], key=lambda g: (-deg[g], -np.nan_to_num(res.confidence[g])))[:7]
        n_ = sorted([g for g in mem if g not in ann], key=lambda g: (-deg[g], -np.nan_to_num(res.confidence[g])))[:4]
        shown = a_ + n_
        sset = set(shown)
        out.append({"cluster": int(r["cluster"]), "name": r["name"], "genes": len(mem), "annotated": len(ann),
                    "known_pairs": int(r["known_pairs"]), "shown": ";".join(ids[g] for g in shown),
                    "shown_annotated": ";".join(ids[g] for g in a_),
                    "edges": ";".join(f"{ids[x]}-{ids[y_]}" for x, y_ in edges if x in sset and y_ in sset)})
    pd.DataFrame(out).to_csv(os.path.join(d, "networks.csv"), index=False)


# ------------------------------------------------------------------------------------------- development
def dev_figure(d, out):
    T = pd.read_parquet(os.path.join(NORM, "results.parquet"))
    Cs = pd.read_parquet(os.path.join(NORM, "controls.parquet"))
    stats = json.load(open(os.path.join(NORM, "expression_stats.json")))
    Hd = pd.read_csv(os.path.join(OLD, "panel_d_pair_recall_data.csv"))
    S = pd.read_parquet(os.path.join(SELECT, "select.parquet"))
    cf = pd.read_csv(os.path.join(d, "cellcycle_f1.csv"))
    cs = pd.read_csv(os.path.join(d, "cellcycle_sets.csv"))
    fig = sfs.figure(7.8, 8.4)
    status(fig)
    ax = sfs.cond_axes(fig, 0.5, 6.55, 14, 1.3)
    FA.panel_normalisation(fig, ax, T, "c")
    sfs.panel_letter(fig, ax, "A")
    bax = sfs.free_axes(fig, 4.7, 6.55, 12 * 0.2, 7 * 0.2, kind="other")
    cbx = sfs.free_axes(fig, 4.7 + 12 * 0.2 + 0.1, 6.55, 0.08, 7 * 0.2, kind="other")
    FA.panel_controls(fig, bax, cbx, Cs, "c")
    sfs.panel_letter(fig, bax, "B", dx_in=1.0)
    hax = sfs.cond_axes(fig, 0.5, 3.95, 20, 1.3)
    FA.draw_bars(fig, hax, Hd, ["CORUM", "STRING meas.", "STRING orth.", "crosslinks"], "recalled_pct", "Recalled (%)")
    hax.axhline(10, **sfs.REFLINE)
    sfs.panel_letter(fig, hax, "C")
    f1 = sfs.cond_axes(fig, 5.6, 3.95, 4, 1.3)
    f2 = sfs.cond_axes(fig, 6.85, 3.95, 4, 1.3)
    FA.panel_study(fig, f1, f2, stats, T)
    sfs.panel_letter(fig, f1, "D", dx_in=0.5)
    # E: sweep, development F1 by coverage x weight of untested kinds, per RNA-seq representation
    sx = []
    for i, rep in enumerate(("current", "b", "c", "d")):
        g = S[(S["protein"] == 0.0) & (S["rna"] == rep)].pivot_table(index="min_cover", columns="new_kinds", values="dev_f1")
        a = sfs.free_axes(fig, 0.6 + i * 1.25, 2.25, 3 * 0.26, 3 * 0.26, kind="other")
        im = a.imshow(g.to_numpy(float), cmap="Blues", vmin=S["dev_f1"].min(), vmax=S["dev_f1"].max(), alpha=sfs.ALPHA,
                      origin="lower")
        a.set_xticks(range(3)); a.set_xticklabels([f"{x:g}" for x in g.columns])
        a.set_yticks(range(3)); a.set_yticklabels([f"{100 * x:g}" for x in g.index] if i == 0 else [])
        a.set_title(FA.REP_SHORT[rep], fontsize=sfs.FONT_PT)
        a.set_xlabel("weight")
        if i == 0:
            a.set_ylabel("coverage (%)")
            sfs.panel_letter(fig, a, "E", dx_in=0.5)
        for sp in a.spines.values():
            sp.set_visible(False)
        sx.append(a)
    cb = fig.colorbar(im, cax=sfs.free_axes(fig, 0.6 + 4 * 1.25 - 0.3, 2.25, 0.08, 3 * 0.26, kind="other"))
    cb.set_label("F1, development")
    cb.outline.set_visible(False)
    # F: cell-cycle removed arm, change in set enrichment (log2) per set
    m = cs.groupby(["set", "arm"])["enrichment"].mean().unstack()
    ch = np.log2(m["cell cycle removed"] / m["final"]).dropna()
    ch = ch.reindex([s for s in dict.fromkeys(cs["set"]) if s in ch.index])
    fx = sfs.cond_axes(fig, 0.5, 0.65, len(ch), 0.8)
    fx.bar(range(len(ch)), ch.to_numpy(), width=sfs.BAR_FRAC, color=[sfs.NAVY if v >= 0 else sfs.MAGENTA for v in ch],
           alpha=sfs.ALPHA, lw=0)
    fx.axhline(0, **sfs.REFLINE)
    fx.set_xticks(range(len(ch)))
    fx.set_xticklabels([short(x).replace("cell cycle ", "cc ") for x in ch.index], rotation=45, ha="right",
                       rotation_mode="anchor")
    fx.set_ylabel("Change, log2")
    sfs.panel_letter(fig, fx, "F")
    print("dev check_figure:", sfs.check_figure(fig))
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(out, f"dev_fig.{ext}"), dpi=300)
    ch.to_csv(os.path.join(out, "dev_F_cellcycle_change_log2.csv"))
    return {"cellcycle_f1": cf.groupby("arm")["mean_f1"].mean().round(4).to_dict(),
            "cellcycle_gain": ch.sort_values().round(2).to_dict()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    d = os.path.join(args.out, "data")
    sfs.apply_style()
    nodes = pd.read_parquet(FA.NODES15)
    ident = pd.read_csv(FA.IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["gene_name"]
    NAMES.update({g: n for g, n in ident.dropna().astype(str).items() if n not in ("N/A", "nan", "")})
    prepare_networks(d, nodes)
    numbers = {"fig1": figure1(d, args.out), "fig2": figure2(d, args.out), "dev": dev_figure(d, args.out)}
    json.dump(numbers, open(os.path.join(args.out, "numbers.json"), "w"), indent=1, default=float)
    print(json.dumps(numbers, indent=1, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
