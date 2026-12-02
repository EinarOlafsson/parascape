"""Paper figures 2 and 3, version 14 (Einar, 2026-12-02): ParaScape clusters recover known biology; new knowledge.

Plots only: every number comes from v14_compute.py (ParaScape package functions: cluster_all, cluster_evidence,
cluster_search, methods.label_transfer) in cluster_fig_v14/data. The map is data/map.csv, the map
`cluster_search.choose_map` chose (the most trustworthy map among all near-ties); cluster names are data/names.csv.

    python -I fig_v14.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import re
import sys

import numpy as np
import pandas as pd

for p in ("/media/carruthers/mnt2/parascape/cluster_fig_v4", "/media/carruthers/mnt2/parascape/cluster_fig_v5"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v5 as V5  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v14"
DATA = os.path.join(OUT, "data")
E24 = os.environ.get("PARASCAPE_E24_RUN", "/media/carruthers/mnt2/parascape/infer_bench/E24_v14_2026_12_02/run")
IDENTITY = "/media/carruthers/mnt2/parascape/wt-ui/parascape/data/toxodb_identity.tsv"
YGB = plt.get_cmap("YlGnBu")
GREY, PARA, KNOWN, UNCHAR, LIGHT = sfs.CONTROL, sfs.BLUE, sfs.NAVY, sfs.TEAL, "#D9D9D9"
COLOURS = ["#B02418", "#E8912A", "#35A7DE", "#1E7D3C", "#6B3F9E", "#C2185B", "#2B4E9B", "#0A9878"]
NAMES: dict = {}
AXIS = "map"
PAIR_NAMES = {"crosslink (XL-MS, measured)": "crosslinks", "STRING, measured in Toxoplasma": "STRING",
              "CORUM, copied by orthology": "CORUM"}
COMP_COLOURS = {"apical": "#C2185B", "rhoptries": "#1E7D3C", "micronemes": "#E8912A"}
VIEW_NAMES = {"translation": "translation", "domain": "domains", "esm": "protein language model",
              "conservation": "conservation", "structure_computed": "predicted structure", "sequence": "sequence",
              "secondary_structure": "secondary structure", "3di": "fold alphabet (3Di)",
              "protein_abundance": "protein amounts", "modification": "modifications", "rna_centred": "RNA-seq, centred",
              "rna_contrasts": "RNA-seq, vs control", "transcript": "RNA-seq", "interaction": "interaction partners",
              "chromatin": "chromatin", "fitness": "fitness", "structure_measured": "measured structure",
              "host_response": "host response", "phenotype": "phenotype", "place": "place"}


def mde():
    """The chosen map (data/map.csv) and the computed cluster names (data/names.csv)."""
    global AXIS
    M = pd.read_csv(os.path.join(DATA, "map.csv"))
    AXIS = M["map"].iloc[0].split("__")[1]                   # method name: "UMAP", "MDE", ...
    NAMES.clear()
    NAMES.update(pd.read_csv(os.path.join(DATA, "names.csv")).set_index("cluster")["name"].to_dict())
    return M["gene_id"].to_numpy(), M[["x", "y"]].to_numpy(float)


def limits(X, q=0.004, pad=0.04):
    lo, hi = np.quantile(X, q, axis=0), np.quantile(X, 1 - q, axis=0)
    p = (hi - lo) * pad
    return (lo[0] - p[0], hi[0] + p[0]), (lo[1] - p[1], hi[1] + p[1])


def blank_map(ax, X, xl, yl):
    ax.scatter(X[:, 0], X[:, 1], s=0.5, color=LIGHT, lw=0, rasterized=True)
    ax.set_xlim(*xl)
    ax.set_ylim(*yl)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(f"{AXIS} 1")
    ax.set_ylabel(f"{AXIS} 2")


# =============================================================================================== figure 2
def figure2(nums):
    G = pd.read_csv(os.path.join(DATA, "genes.csv")).set_index("gene_id")
    ids, X = mde()
    cl = G.loc[ids, "cluster"].to_numpy()
    PE = pd.read_csv(os.path.join(DATA, "pair_enrichment.csv")).set_index("cluster")
    top = list(PE[PE["pairs_inside"] >= 20].sort_values("enrichment", ascending=False).index[:8])
    W, H = 7.5, 6.15
    fig = sfs.figure(W, H)
    t = H - 0.25
    size = 2.60
    axA = sfs.square_axes(fig, 0.32, t - size, size)
    xl, yl = limits(X)
    blank_map(axA, X, xl, yl)
    for k, col in zip(top, COLOURS):
        m = cl == k
        axA.scatter(X[m, 0], X[m, 1], s=1.8, color=col, alpha=0.85, lw=0, rasterized=True, zorder=3)
    V4.letter(fig, 0.02, H - 0.02, "A")

    hB = 1.45
    bx = 3.55
    axB = sfs.cond_axes(fig, bx, t - 0.05 - hB, len(top), hB)
    axB.set_ylim(0.7, 300)
    V4.log_ticks(axB, [1, 10, 100])
    for i, k in enumerate(top):
        axB.bar(i, PE.loc[k, "enrichment"] - 0.7, sfs.BAR_FRAC, bottom=0.7, color=COLOURS[i], alpha=sfs.ALPHA, lw=0)
    axB.axhline(1, **sfs.REFLINE, zorder=0)
    axB.set_xticks(range(len(top)))
    axB.set_xticklabels([NAMES.get(k, str(k)) for k in top], rotation=45, ha="right", rotation_mode="anchor")
    axB.set_ylabel("Known-pair enrichment\nover random genes")
    V4.letter(fig, bx - 0.62, H - 0.02, "B")
    nums["B"] = {NAMES.get(k, str(k)): {"genes": int(PE.loc[k, "genes"]), "pairs_inside": int(PE.loc[k, "pairs_inside"]),
                                        "enrichment": round(float(PE.loc[k, "enrichment"]), 1)} for k in top}

    R = pd.read_csv(os.path.join(DATA, "heldout_partner_recall.csv"))
    cx = 6.05
    axC = sfs.cond_axes(fig, cx, t - 0.05 - hB, 2 * len(R), hB)
    axC.set_ylim(0, 1.0)
    for i, (_i, r) in enumerate(R.iterrows()):
        axC.bar(2 * i, r["random_mean"], sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        axC.bar(2 * i + 1, r["observed"], sfs.BAR_FRAC, color=PARA, alpha=sfs.ALPHA, lw=0)
        V4.group_line(axC, 2 * i, 2 * i + 1, PAIR_NAMES[r["pairs"]], 0.06, rotation=45)
    axC.set_xticks([])
    axC.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axC.set_ylabel("Held-out genes with a\npartner in their cluster")
    axC.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="random genes"),
                        Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="ParaScape")],
               loc="upper left", borderaxespad=0.2, handlelength=1.0, frameon=False)
    V4.letter(fig, cx - 0.62, H - 0.02, "C")
    nums["C"] = R.round(3).to_dict("records")

    # D rank curves, one small square per pair set
    Cv = pd.read_csv(os.path.join(DATA, "pair_rank_curves.csv"))
    dtop = t - size - 0.75
    s2 = 1.40
    nums["D"] = {}
    for i, (name, short) in enumerate(PAIR_NAMES.items()):
        ax = sfs.square_axes(fig, 0.55 + i * (s2 + 0.18), dtop - s2, s2)
        d = Cv[Cv["pairs"] == name]
        # Einar 2026-12-02: fill the area under each curve in the line colour, translucent
        ax.fill_between(d["rank"], 0, d["known"], color=PARA, alpha=0.25, lw=0)
        ax.fill_between(d["rank"], 0, d["random"], color=GREY, alpha=0.35, lw=0)
        ax.plot(d["rank"], d["random"], color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
        ax.plot(d["rank"], d["known"], color=PARA, lw=sfs.DATA_LW, alpha=0.9)
        ax.set_xscale("log")
        ax.set_xlim(1, d["rank"].max())
        ax.set_ylim(0, 1.0)
        ax.set_xticks([1, 10, 100, 1000])
        ax.set_xticklabels(["1", "10", "100", "1000"])
        ax.minorticks_off()
        ax.set_yticks([0, 0.5, 1.0])
        ax.tick_params(labelleft=(i == 0))
        ax.set_title(f"{short}", fontsize=sfs.FONT_PT, pad=2)
        if i == 1:
            ax.set_xlabel("Neighbour rank in the profile")
        if i == 0:
            ax.set_ylabel("Pairs found (fraction)")
        at = lambda r, c: float(np.interp(np.log10(r), np.log10(d["rank"]), d[c]))  # noqa: E731
        nums["D"][short] = {"pairs": int(d["n"].iloc[0]), "known_at_15": round(at(15, "known"), 3),
                            "random_at_15": round(at(15, "random"), 3), "known_at_100": round(at(100, "known"), 3),
                            "random_at_100": round(at(100, "random"), 3)}
    fig.legend(handles=[Line2D([], [], color=PARA, lw=1.4, alpha=0.9, label="known pairs"),
                        Line2D([], [], color=GREY, lw=1.4, alpha=sfs.ALPHA, label="random pairs")],
               loc="lower left", bbox_to_anchor=(0.55 / W, (dtop + 0.22) / H), ncol=2, frameon=False,
               handlelength=1.3, columnspacing=1.2)
    V4.letter(fig, 0.02, dtop + 0.45, "D")

    # E known sets: share in best cluster, observed vs shuffled (parity)
    S = pd.read_csv(os.path.join(DATA, "set_best_share.csv"))
    ex = 5.75
    se = 1.55
    axE = sfs.square_axes(fig, ex, dtop - se, se)
    kc = {"complex": sfs.BLUE, "compartment": sfs.TEAL, "pathway": sfs.MAGENTA}
    for kind, col in kc.items():
        d = S[S["kind"] == kind]
        axE.scatter(d["random_mean"], d["observed"], s=6 + 30 * np.sqrt(d["members"] / S["members"].max()), color=col,
                    alpha=sfs.ALPHA, lw=0, zorder=3, label=kind)
    axE.plot([0, 1], [0, 1], **sfs.REFLINE)
    axE.set_xlim(0, 1)
    axE.set_ylim(0, 1.02)
    axE.set_xticks([0, 0.5, 1.0])
    axE.set_yticks([0, 0.5, 1.0])
    axE.set_xticklabels(["0", "0.5", "1"])
    axE.set_yticklabels(["0", "0.5", "1"])
    axE.set_xlabel("Shuffled clusters")
    axE.set_ylabel("Members in best cluster\n(fraction)")
    axE.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=c, alpha=sfs.ALPHA, label=k) for k, c in kc.items()]
               + [Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="equal")],
               loc="lower right", frameon=False, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.2, handlelength=0.9)
    V4.letter(fig, ex - 0.62, dtop + 0.45, "E")
    nums["E"] = {"sets": int(len(S)), "above_shuffled_95": int((S["observed"] > S["random_hi"]).sum()),
                 "median_by_kind": S.groupby("kind")[["observed", "random_mean"]].median().round(3).to_dict("index"),
                 "sets_by_kind": S.groupby("kind").size().to_dict()}
    return fig


# =============================================================================================== figure 3
def figure3(nums):
    ids, X = mde()
    xl, yl = limits(X)
    idx = {g: i for i, g in enumerate(ids)}
    C = pd.read_csv(os.path.join(DATA, "label_calls.csv"), low_memory=False)
    idt = pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    N = C[C["label"] == "hyperLOPIT niche"].copy()
    N["comp"] = N["predicted"].astype(str).str.replace(r"\s+\d+$", "", regex=True)
    N["known_comp"] = N["known"].astype(str).str.replace(r"\s+\d+$", "", regex=True)
    cand = N[N["agrees"] & N["uncharacterised"] & (N["confidence"] >= 0.7) & N["comp"].isin(list(COMP_COLOURS))]
    W, H = 7.5, 7.55
    fig = sfs.figure(W, H)
    t = H - 0.25
    size = 2.60
    axA = sfs.square_axes(fig, 0.32, t - size, size)
    blank_map(axA, X, xl, yl)
    hand = []
    for comp, col in COMP_COLOURS.items():
        kn = N[N["known_comp"] == comp]["gene_id"]
        ki = [idx[g] for g in kn if g in idx]
        axA.scatter(X[ki, 0], X[ki, 1], s=3, color=col, alpha=0.35, lw=0, zorder=2)
        ci = [idx[g] for g in cand[cand["comp"] == comp]["gene_id"] if g in idx]
        axA.scatter(X[ci, 0], X[ci, 1], s=14, facecolor=col, edgecolor="black", lw=0.4, alpha=0.95, zorder=4)
        hand.append(Line2D([], [], ls="", marker="o", ms=5, markerfacecolor=col, markeredgecolor="black",
                           markeredgewidth=0.4, label=comp))
    hand.append(Line2D([], [], ls="", marker="o", ms=3, color=GREY, alpha=0.5, label="known members (light)"))
    axA.legend(handles=hand, loc="lower left", frameon=False, handletextpad=0.2, labelspacing=0.15, borderaxespad=0.15,
               handlelength=0.8)
    V4.letter(fig, 0.02, H - 0.02, "A")
    nums["A"] = {"candidates": cand.groupby("comp").size().to_dict(),
                 "genes": cand.sort_values("confidence", ascending=False)[["gene_id", "comp", "confidence", "cluster"]]
                 .assign(product=lambda d: d["gene_id"].map(idt["product"])).round(3).to_dict("records")}

    # B confidence: known members (reference) vs candidates
    hB = 1.45
    bx = 3.60
    comps = list(COMP_COLOURS)
    axB = sfs.cond_axes(fig, bx, t - 0.05 - hB, 2 * len(comps), hB)
    axB.set_ylim(0.0, 1.05)
    data, cols = [], []
    for comp in comps:
        kn = N[(N["known_comp"] == comp) & (N["comp"] == comp)]["confidence"].to_numpy()
        ca = cand[cand["comp"] == comp]["confidence"].to_numpy()
        data += [kn, ca]
        cols += [GREY, COMP_COLOURS[comp]]
    sfs.cond_plot(axB, data, colors=cols, kind="box", rng=np.random.default_rng(0))
    for i, comp in enumerate(comps):
        V4.group_line(axB, 2 * i, 2 * i + 1, comp, 0.06, rotation=45)
    axB.set_xticks([])
    axB.set_yticks([0, 0.5, 1.0])
    axB.set_ylabel("Calibrated confidence")
    from matplotlib.legend_handler import HandlerTuple
    axB.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0),
                        tuple(Patch(color=c, alpha=sfs.ALPHA, lw=0) for c in COMP_COLOURS.values())],
               labels=["known members", "new candidates"], handler_map={tuple: HandlerTuple(ndivide=None, pad=0)},
               loc="lower left", frameon=False, handlelength=1.6, labelspacing=0.25, borderaxespad=0.2)
    V4.letter(fig, bx - 0.62, H - 0.02, "B")
    nums["B"] = {comp: {"known_n": int(len(data[2 * i])), "known_median": round(float(np.median(data[2 * i])), 3)
                        if len(data[2 * i]) else None, "candidates_n": int(len(data[2 * i + 1])),
                        "candidates_median": round(float(np.median(data[2 * i + 1])), 3) if len(data[2 * i + 1]) else None}
                 for i, comp in enumerate(comps)}

    # C complex member supported by crosslinks: ring of the complex, candidate in the centre
    K = C[(C["label"] != "hyperLOPIT niche") & C["agrees"] & ((C["crosslinks"] > 0) | (C["IP-MS"] > 0))]
    cx0 = 5.25
    axC = sfs.free_axes(fig, cx0, t - 2.92, 2.15, 2.92, kind="other")
    axC.set_axis_off()
    axC.set_xticks([])
    axC.set_yticks([])
    nums["C"] = []
    if len(K):
        r = K.sort_values("crosslinks", ascending=False).iloc[0]
        meta = pickle.load(open(os.path.join(E24, "meta.pkl"), "rb"))
        mid = meta["ids"]
        erow = meta["rows"]
        P = meta["pairs"]["crosslink (XL-MS, measured)"]
        xl_pairs = {(mid[erow[a]], mid[erow[b]]) for a, b in P}
        xl_pairs |= {(b, a) for a, b in xl_pairs}
        mem = C[(C["label"] == r["label"]) & (C["known"] == r["predicted"])]["gene_id"].tolist()
        k = len(mem)
        ang = np.pi / 2 - 2 * np.pi * (np.arange(k) + 0.5) / k
        pos = {g: (np.cos(a), np.sin(a)) for g, a in zip(mem, ang)}
        names = idt["gene_name"].dropna().astype(str).to_dict()
        for g in mem:
            if (r["gene_id"], g) in xl_pairs:
                axC.plot([0, pos[g][0]], [0, pos[g][1]], color="black", lw=0.8, zorder=1)
        for a in mem:
            for b in mem:
                if a < b and (a, b) in xl_pairs:
                    axC.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], color=GREY, lw=0.5, alpha=sfs.ALPHA, zorder=1)
        for g, a in zip(mem, ang):
            x, y = pos[g]
            axC.scatter(x, y, s=24, color=KNOWN, alpha=sfs.ALPHA, lw=0, zorder=2)
            right = np.cos(a) >= 0
            deg = np.degrees(a) % 360
            axC.text(1.16 * x, 1.16 * y, names.get(g, g.replace("TGME49_", "")), rotation=deg if right else deg - 180,
                     rotation_mode="anchor", ha="left" if right else "right", va="center", fontsize=sfs.SMALL_PT)
        axC.scatter(0, 0, s=40, color=UNCHAR, alpha=0.95, lw=0, zorder=3)
        axC.set_xlim(-2.0, 2.0)
        axC.set_ylim(-3.45, 2.0)
        axC.set_aspect("equal")
        axC.set_title("eIF3 complex", fontsize=sfs.FONT_PT, pad=0)
        nums["C"] = {"gene": r["gene_id"], "product": idt["product"].get(r["gene_id"]), "complex": r["predicted"],
                     "confidence": float(r["confidence"]), "crosslinks_to_members": int(r["crosslinks"]),
                     "members": int(k), "other_supported": int(len(K) - 1)}
    axC.legend(handles=[Line2D([], [], ls="", marker="o", ms=5, color=UNCHAR, label="candidate (centre)"),
                        Line2D([], [], ls="", marker="o", ms=4, color=KNOWN, alpha=sfs.ALPHA, label="known subunit"),
                        Line2D([], [], color="black", lw=0.8, label="crosslink to candidate"),
                        Line2D([], [], color=GREY, lw=0.8, alpha=sfs.ALPHA, label="crosslink between subunits")],
               loc="lower center", frameon=False, handlelength=1.2, labelspacing=0.25, borderaxespad=0.0)
    V4.letter(fig, cx0 - 0.10, H - 0.02, "C")

    # D clusters with no enriched known label, E what drives them
    T = pd.read_csv(os.path.join(DATA, "cluster_table.csv"))
    Dr = pd.read_csv(os.path.join(DATA, "cluster_drivers.csv"))
    Gn = pd.read_csv(os.path.join(DATA, "genes.csv")).set_index("gene_id")
    cl = Gn.loc[ids, "cluster"].to_numpy()
    Nm = pd.read_csv(os.path.join(DATA, "names.csv"))            # no enriched known label: named from its members
    nol = list(Nm[(Nm["named_by"] == "members") & (Nm["genes"] >= 15)].sort_values("genes", ascending=False)["cluster"])
    dtop = t - size - 0.75
    s3 = 2.35
    axD = sfs.square_axes(fig, 0.32, dtop - s3, s3)
    blank_map(axD, X, xl, yl)
    pal = ["#B02418", "#E8912A", "#35A7DE", "#1E7D3C", "#6B3F9E", "#C2185B", "#2B4E9B", "#0A9878"]
    for k, col in zip(nol, pal):
        m = cl == k
        axD.scatter(X[m, 0], X[m, 1], s=1.8, color=col, alpha=0.85, lw=0, rasterized=True, zorder=3)
    V4.letter(fig, 0.02, dtop + 0.30, "D")
    unc = Gn.groupby("cluster")["uncharacterised"].mean()
    labels_ = [f"{NAMES.get(k, f'cluster {k}')} ({int(T.set_index('cluster').loc[k, 'genes'])})" for k in nol]
    views = (Dr[Dr["cluster"].isin(nol)].groupby("view")["vs_random"].max().sort_values(ascending=False).index[:8])
    M = Dr[Dr["cluster"].isin(nol)].pivot_table(index="view", columns="cluster", values="vs_random").reindex(
        index=views, columns=nol)                               # rows = data types, columns = clusters
    cell = 0.26
    ex = 4.75
    etop = dtop - 0.05
    axE = sfs.heatmap_axes(fig, ex, etop - cell * len(views), len(nol), len(views), cell_in=cell)
    norm = LogNorm(1, 30)
    axE.imshow(np.clip(M.to_numpy(float), 1, 30), cmap=YGB, norm=norm, aspect="auto",
               extent=(-0.5, len(nol) - 0.5, len(views) - 0.5, -0.5))
    for r_, c_ in zip(*np.where(~np.isfinite(M.to_numpy(float)))):
        axE.text(c_, r_, "×", ha="center", va="center", fontsize=sfs.FONT_PT)
    axE.set_yticks(range(len(views)))
    axE.set_yticklabels([VIEW_NAMES.get(v, v) for v in views])
    axE.set_xticks(range(len(nol)))
    axE.set_xticklabels(labels_, rotation=45, ha="right", rotation_mode="anchor")
    for tl, col in zip(axE.get_xticklabels(), pal):
        tl.set_color(col)
    V5.heat_axes_off(axE)
    V5.colourbar(fig, (ex + cell * len(nol) + 0.30, etop - cell * len(views), 0.08, cell * len(views)), YGB, norm,
                 [1, 3, 10, 30], ["1 (random)", "3", "10", "30"], "Separation\nover random")
    V4.letter(fig, ex - 1.75, dtop + 0.30, "E")
    nums["D"] = [{"cluster": int(k), "name": labels_[i], "genes": int(T.set_index("cluster").loc[k, "genes"]),
                  "uncharacterised_share": round(float(unc.get(k, np.nan)), 2),
                  "driven_by": T.set_index("cluster").loc[k, "driven by"]} for i, k in enumerate(nol)]
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    V4.style()
    allnums = {}
    for name, fn in (("fig2", figure2), ("fig3", figure3)):
        nums = {}
        fig = fn(nums)
        probs = sfs.check_figure(fig)
        print(name, "check_figure:", probs if probs else "clean")
        for ext in ("png", "svg", "pdf"):
            fig.savefig(os.path.join(args.out, f"{name}.{ext}"), dpi=300)
        plt.close(fig)
        allnums[name] = nums
    json.dump(allnums, open(os.path.join(args.out, "numbers_v14.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
