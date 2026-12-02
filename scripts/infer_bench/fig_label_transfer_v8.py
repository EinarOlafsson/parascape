"""ParaScape paper figures, version 8 (Einar, 2026-12-01, round 5).

fig1  as v7, with the compartment confusion matrix on a white -> dark navy scale
fig2  "Clusters ParaScape finds": A compact clusters on the gene map (points, no outlines); B their rings;
      C one heatmap (precision, recall, cohesion; white -> navy, one colour bar); D candidate table
      (uncharacterised members whose label-model call agrees with their cluster)
figS  A data types left out (heatmap); B held-out crosslinked pairs in the same module (map vs random genes)

Data: infer_bench/E22_2026_12_01/run, cluster_fig_v8/data (v8_select.py, v8_candidates.py),
cluster_fig_v6/data (cohesion), cluster_fig_v7 (figure 1), cluster_fig_v2/curated and cluster_fig_v4/data.

    python -I fig_label_transfer_v8.py [--out DIR] [--only fig1,fig2,figS]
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
sys.path.remove(HERE)
sys.path.insert(0, HERE)              # v5/v6 add the frozen folders; the repo stays first
import fig_label_transfer_v7 as V7  # noqa: E402
assert all(os.path.dirname(os.path.abspath(m.__file__)) == HERE for m in (V4, V5, V6, V7)), "frozen figure copies imported"

sfs = V4.sfs
import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v8"
E22 = V6.E22
V8DATA = os.path.join(OUT, "data")
NAVY = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#9CC3E4", "#2F6FB0", "#0B1F4D"])
GREY, KNOWN, UNCHAR = V6.GREY, V6.KNOWN, V6.UNCHAR
#: compact clusters shown (label, value, cluster, name): v8_select rules, development F1 >= 0.33, >= 1 carrier per 3
CLUSTERS = [("hyperLOPIT niche", "PM - integral", 57, "plasma membrane"),
            ("hyperLOPIT niche", "PM - peripheral 2", 85, "pellicle"),
            ("hyperLOPIT niche", "apical 2", 65, "apical"),
            ("hyperLOPIT niche", "rhoptries 1", 23, "rhoptries"),
            ("hyperLOPIT niche", "nucleolus", 21, "nucleolus")]
RINGS = [c[3] for c in CLUSTERS]
COLOURS = ["#6B3F9E", "#E8912A", "#C2185B", "#1E7D3C", "#2B4E9B"]


# =============================================================================================== fig 1
def figure1(nums):
    V7.YGB = NAVY            # confusion matrix: white -> dark navy (round 5); one colour bar as before
    return V7.figure1(nums)


# =============================================================================================== fig 2
def cluster_metrics():
    D = pickle.load(open(os.path.join(E22, "inputs.pkl"), "rb"))
    U = pd.read_csv(os.path.join(E22, "umap.csv"))
    comp = pd.read_csv(os.path.join(V8DATA, "cluster_compactness.csv")).set_index("cluster")
    pos = {g: i for i, g in enumerate(D["ids"])}
    part = np.full(len(D["ids"]), -1)
    for g, c in zip(U.gene_id, U.cluster):
        part[pos[g]] = c
    rows, mem = [], []
    for lab, v, k, name in CLUSTERS:
        y = np.asarray(D["labels"][lab][0], object)
        ok = pd.notna(y)
        inK = part == k
        out = {"name": name, "label": lab, "value": v, "cluster": k, "size": int(inK.sum()),
               "cohesion": float(comp.loc[k, "cohesion"]), "spread": float(comp.loc[k, "spread"])}
        for part_name, sel in (("all", np.ones(len(y), bool)), ("heldout", D["fin"])):
            lk = sel & inK & ok
            hit = int((lk & (y == v)).sum())
            allv = int((sel & (y == v)).sum())
            out[f"{part_name}_labelled"] = int(lk.sum())
            out[f"{part_name}_carrying"] = hit
            out[f"{part_name}_value_genes"] = allv
            out[f"{part_name}_precision"] = hit / lk.sum() if lk.sum() else np.nan
            out[f"{part_name}_recall"] = hit / allv if allv else np.nan
            out[f"{part_name}_base_rate"] = float((sel & ok & (y == v)).sum() / max((sel & ok).sum(), 1))
        rows.append(out)
        hyp = pd.Series(D["product"]).astype(str).str.contains("hypothetical", case=False).to_numpy()
        for i in np.flatnonzero(inK):
            mem.append({"name": name, "gene_id": D["ids"][i], "carries": bool(y[i] == v),
                        "uncharacterised": bool(hyp[i])})
    return pd.DataFrame(rows), U, pd.DataFrame(mem)


def table_panel(ax, T, cols, widths, fs=sfs.FONT_PT):
    """A plain table: header, a thin rule under it, one line per row; widths in axes fractions."""
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    n = len(T)
    ax.set_ylim(n + 0.9, -0.9)
    x = np.r_[0, np.cumsum(widths)[:-1]]
    for j, (c, title) in enumerate(cols):
        ax.text(x[j], -0.35, title, ha="left", va="center", fontsize=fs, fontweight="bold")
    ax.plot([0, 1], [0.15, 0.15], color="black", lw=0.6)
    ax.plot([0, 1], [n + 0.45, n + 0.45], color="black", lw=0.6)
    prev = None
    for i, (_i, r) in enumerate(T.iterrows()):
        if prev is not None and r[cols[0][0]] != prev:
            ax.plot([0, 1], [i + 0.5 - 0.5 + 0.15, i + 0.15], color="#C8C8C8", lw=0.4)
        for j, (c, _t) in enumerate(cols):
            val = r[c]
            s = "" if (j == 0 and val == prev) else (f"{val:.2f}" if isinstance(val, float) else str(val))
            ax.text(x[j], i + 0.65, s, ha="left", va="center", fontsize=fs)
        prev = r[cols[0][0]]


def figure2(nums):
    W, H = 7.5, 7.75
    fig = sfs.figure(W, H)
    Mx, U, M = cluster_metrics()
    top = H - 0.25
    # A map: compact clusters as coloured points
    size = 2.85
    axA = sfs.square_axes(fig, 0.32, top - size, size)
    axA.scatter(U["x"], U["y"], s=0.6, color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0, rasterized=True)
    hand = []
    for (_lab, _v, k, name), col in zip(CLUSTERS, COLOURS):
        m = U["cluster"] == k
        axA.scatter(U.loc[m, "x"], U.loc[m, "y"], s=2.4, color=col, alpha=0.85, lw=0, rasterized=True, zorder=3)
        hand.append(Line2D([], [], ls="", marker="o", ms=4, color=col, alpha=0.85, label=name))
    lo1, hi1 = U["x"].quantile([0.002, 0.998])
    lo2, hi2 = U["y"].quantile([0.002, 0.998])
    span = max(hi1 - lo1, hi2 - lo2) * 1.05
    axA.set_xlim((lo1 + hi1) / 2 - span / 2, (lo1 + hi1) / 2 + span / 2)
    axA.set_ylim((lo2 + hi2) / 2 - span / 2, (lo2 + hi2) / 2 + span / 2)
    axA.set_xticks([])
    axA.set_yticks([])
    axA.set_xlabel("UMAP 1")
    axA.set_ylabel("UMAP 2")
    axA.legend(handles=hand, loc="lower right", frameon=False, handletextpad=0.2, labelspacing=0.08, borderaxespad=0.15,
               handlelength=0.7)
    V4.letter(fig, 0.02, H - 0.02, "A")
    nums["A"] = Mx[["name", "cluster", "size", "cohesion", "spread"]].round(3).to_dict("records")

    # C one heatmap: precision, recall, cohesion (0-1), white -> navy, one colour bar
    cols = [("all_precision", "precision"), ("all_recall", "recall"), ("cohesion", "cohesion")]
    cell = 0.40
    cx = 4.75
    ctop = top - 0.62
    axC = sfs.heatmap_axes(fig, cx, ctop - cell * len(Mx), len(cols), len(Mx), cell_in=cell)
    V = Mx[[c for c, _l in cols]].to_numpy(float)
    norm = Normalize(0, 1)
    axC.imshow(V, cmap=NAVY, norm=norm, aspect="auto", extent=(-0.5, len(cols) - 0.5, len(Mx) - 0.5, -0.5))
    axC.set_yticks(range(len(Mx)))
    axC.set_yticklabels(Mx["name"])
    axC.set_xticks(range(len(cols)))
    axC.set_xticklabels([l for _c, l in cols], rotation=45, ha="left", rotation_mode="anchor")
    axC.xaxis.tick_top()
    V5.heat_axes_off(axC)
    V5.colourbar(fig, (cx + cell * len(cols) + 0.35, ctop - cell * len(Mx), 0.08, cell * len(Mx)), NAVY, norm,
                 [0, 0.5, 1], ["0", "0.5", "1"], "Fraction")
    V4.letter(fig, cx - 1.45, H - 0.02, "C")
    nums["C"] = Mx.round(3).to_dict("records")

    # B rings for five of the clusters
    idt = pd.read_csv(V4.IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["gene_name"]
    gnames = {g: n for g, n in idt.dropna().astype(str).items() if n not in ("N/A", "nan", "")}
    kp = V6.known_pairs()
    btop = top - size - 0.62
    rw, rh = 1.46, 1.40
    nums["B"] = {}
    for i, name in enumerate(RINGS):
        mem = M[M["name"] == name]
        ids = set(mem["gene_id"])
        E = [(a, b) for a, b in kp if a in ids and b in ids]
        deg = {g: 0 for g in ids}
        for a, b in E:
            deg[a] += 1
            deg[b] += 1
        car = sorted(mem.loc[mem["carries"], "gene_id"], key=lambda g: (-deg[g], g))[:6]
        unc = sorted(mem.loc[mem["uncharacterised"] & ~mem["carries"], "gene_id"], key=lambda g: (-deg[g], g))[:3]
        shown = car + unc
        ax = sfs.free_axes(fig, 0.05 + i * (rw + 0.03), btop - rh, rw, rh, kind="other")
        V6.ring(ax, shown, set(car), [(a, b) for a, b in E if a in shown and b in shown], gnames)
        ax.set_title(name, fontsize=sfs.FONT_PT, pad=0)
        nums["B"][name] = {"shown_carriers": len(car), "shown_uncharacterised": len(unc),
                           "edges": len([1 for a, b in E if a in shown and b in shown])}
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=KNOWN, alpha=sfs.ALPHA, label="carries the label"),
                        Line2D([], [], ls="", marker="o", ms=4, color=UNCHAR, alpha=sfs.ALPHA, label="uncharacterised")],
               loc="lower left", bbox_to_anchor=(0.30 / W, (btop + 0.10) / H), ncol=2, frameon=False,
               columnspacing=1.2, handletextpad=0.3)
    V4.letter(fig, 0.02, btop + 0.32, "B")

    # D candidate table: uncharacterised, unlabelled members whose most likely class is the cluster's value
    Cd = pd.read_csv(os.path.join(V8DATA, "candidates_all_members.csv"))
    Cd = Cd[Cd["uncharacterised"] & ~Cd["labelled"] & (Cd["top_class"] == Cd["value"]) & Cd["name"].isin(RINGS)]
    Cd = Cd.sort_values(["name", "probability"], ascending=[True, False]).groupby("name").head(4)
    Cd["gene"] = Cd["gene_id"]
    Cd["prod"] = Cd["product"].str.replace("hypothetical protein", "hypothetical", regex=False)
    Cd["support"] = [f"{a} ({pa:.2f}), {b} ({pb:.2f})" for a, pa, b, pb in
                     zip(Cd["support_1"], Cd["support_1_p"], Cd["support_2"], Cd["support_2_p"])]
    order = [c[3] for c in CLUSTERS]
    Cd["o"] = Cd["name"].map({n: i for i, n in enumerate(order)})
    Cd = Cd.sort_values(["o", "probability"], ascending=[True, False])
    dtop = btop - rh - 0.40
    dh = 0.19 * (len(Cd) + 2)
    axD = sfs.free_axes(fig, 0.25, dtop - dh, 7.05, dh, kind="table")
    table_panel(axD, Cd, [("name", "Cluster"), ("gene", "Gene"), ("prod", "Product"), ("probability", "Confidence"),
                          ("support", "Top two supporting data types (vote)")],
                [0.16, 0.17, 0.20, 0.12, 0.35])
    V4.letter(fig, 0.02, dtop + 0.12, "D")
    nums["D"] = Cd[["name", "gene_id", "product", "probability", "support_1", "support_1_p", "support_2",
                    "support_2_p"]].round(3).to_dict("records")
    allu = pd.read_csv(os.path.join(V8DATA, "candidates_all_members.csv"))
    allu = allu[allu["uncharacterised"] & ~allu["labelled"]]
    nums["D_summary_all_computed"] = {n: {"uncharacterised_unlabelled": int((allu["name"] == n).sum()),
                             "agree": int(((allu["name"] == n) & (allu["top_class"] == allu["value"])).sum()),
                             "max_probability": round(float(allu.loc[allu["name"] == n, "probability"].max()), 3)
                             if (allu["name"] == n).any() else None} for n in allu["name"].unique()}
    return fig


# =============================================================================================== supplement
def supplement(nums):
    W, H = 6.1, 3.05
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
    V4.letter(fig, 0.02, H - 0.02, "A")
    nums["A"] = {"loss_beyond_null": beyond.loc[kept, V4.CLASSES].round(2).to_dict("index"), "vmax": vmax}

    T, g = V4.strata_trend()
    d = T[T["pairs"] == "crosslinks"]
    bx = 5.25
    axB = sfs.cond_axes(fig, bx, top - hA, 2, hA)
    axB.set_ylim(0, 35)
    V4.bars_points(axB, 0, d["null_pct"], GREY, rng=rng)
    V4.bars_points(axB, 1, d["kept_pct"], V6.ALONE, rng=rng)
    axB.set_xticks([0, 1])
    axB.set_xticklabels(["random genes", "gene map"], rotation=45, ha="right", rotation_mode="anchor")
    axB.set_yticks([0, 10, 20, 30])
    axB.tick_params(axis="x", pad=4)
    axB.set_ylabel("Crosslinked pairs in\nthe same module (%)")
    V4.letter(fig, bx - 0.70, H - 0.02, "B")
    nums["B"] = {"pairs": int(d["n"].iloc[0]), "map_pct": [round(float(v), 2) for v in d["kept_pct"]],
                 "random_pct": [round(float(v), 2) for v in d["null_pct"]]}
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--only", default="fig1,fig2,figS")
    ap.add_argument("--e22", default=None, help="label benchmark run (parascape.label_benchmark.run_benchmark)")
    ap.add_argument("--curves", default=None, help="precision-recall tables (label_benchmark.precision_recall)")
    args = ap.parse_args(argv)
    if args.e22:
        V7.E22 = args.e22
    if args.curves:
        V7.V7DATA = args.curves
    V4.style()
    path = os.path.join(args.out, "numbers_v8.json")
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
