"""Paper figure 6, version 5: the biology of the expanded pathways (Einar, 2026-12-02, after the figure review).

Rebuilt on the forms the field uses (fig6_literature_review.md): counts as horizontal stacked bars, held-out
quality as precision-recall curves (CAFA), one condition heatmap ordered so the expected hits fall on the
diagonal (PROGENy, Schubert et al. 2018 Fig. 2a), per-gene distributions against all other genes for the
expected drugs and for stage conversion (Huet et al. 2018 Fig. 3D), and the added-vs-known agreement as a
square scatter. No networks, no second axis, no numbers on the plotting areas.

Plots only: every number comes from fig6_compute.py (parascape.pathway_atlas) in --data.

    python fig6_v5_draw.py --data DIR --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.expanduser("~/.claude/skills/spacr-graphs"))
import spacr_figstyle as sfs  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from parascape import pathway_atlas as PA  # noqa: E402
from fig6_compute import DRUG_PAIRS, STAGE_PAIRS  # noqa: E402
from fig6_draw import ROWS, cols_of  # noqa: E402

SHORT = PA.PATHWAYS
GREY = sfs.CONTROL
LIGHT = sfs.BACKGROUND
VERDICT = [("validated", "annotated, experimental", sfs.TEAL), ("supported", "annotated, computational", sfs.LIGHTBLUE),
           ("new", "new", sfs.BLUE), ("likely wrong", "conflicting", sfs.MAGENTA)]
CURVES = [("ETC / OXPHOS", sfs.BLUE), ("glycolysis", sfs.TEAL), ("pooled", sfs.NAVY)]
MIN_BOX = 5
CLASSES = [("known", GREY, "known members"), ("added", sfs.BLUE, "added members"),
           ("other genes", LIGHT, "all other genes (ref.)")]


def div_cmap():
    return LinearSegmentedColormap.from_list("rw", ["#7A2E62", sfs.MAGENTA, "#FFFFFF", sfs.LIGHTBLUE, sfs.NAVY])


def load(d):
    r = lambda f, **k: pd.read_csv(os.path.join(d, f), **k)  # noqa: E731
    return {"members": r("members_main.csv"), "pr": r("precision_recall.csv"), "atlas": r("atlas.csv"),
            "table": r("contrast_table.csv", index_col=0), "resp": r("response_lso.csv"),
            "ref": r("scatter_reference.csv.gz"), "genes": r("gene_responses.csv.gz"),
            "expected": r("expected_perturbations.csv"), "track": r("tracking_lso.csv")}


def draw_slot(ax, x, values, colour, rng):
    """One element at slot x, house geometry: a box above 20 values, a bar plus every point at or below 20."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) < 2:
        return None
    w = sfs.BAR_FRAC
    if len(v) < MIN_BOX:                                     # too few genes for a bar: the genes themselves
        ax.scatter(x + rng.uniform(-0.09, 0.09, len(v)), v, s=sfs.POINT_S, color=colour, alpha=sfs.ALPHA,
                   lw=0, zorder=4)
        return "points"
    if len(v) > sfs.AUTO_N:
        ax.boxplot([v], positions=[x], widths=w, patch_artist=True, showfliers=False, whis=(5, 95),
                   medianprops=dict(color="black", lw=sfs.MEDIAN_LW, alpha=sfs.ALPHA),
                   boxprops=dict(facecolor=colour, edgecolor=colour, lw=0.6, alpha=sfs.ALPHA),
                   whiskerprops=dict(color="black", lw=0.8, alpha=sfs.ALPHA),
                   capprops=dict(color="black", lw=0.8, alpha=sfs.ALPHA), zorder=2)
        return "box"
    ax.bar(x, v.mean(), w, color=colour, alpha=sfs.ALPHA, lw=0, zorder=1)
    ax.scatter(x + rng.uniform(-0.09, 0.09, len(v)), v, s=sfs.POINT_S, color="black", alpha=sfs.ALPHA, lw=0,
               zorder=4)
    return "bar"


def draw(data, out):
    sfs.apply_style()
    D = load(data)
    rng = np.random.default_rng(0)
    numbers = {}
    cmap = div_cmap()
    W, H = 7.85, 10.45
    fig = sfs.figure(W, H)
    E = D["members"]
    known = E[E["status"] == "known"].groupby("pathway").size()
    add = E[E["status"] == "added"].groupby(["pathway", "verdict"]).size().unstack(fill_value=0)
    n_add = E[E["status"] == "added"].groupby("pathway").size()
    paths = sorted(SHORT, key=lambda p: (-int(n_add.get(p, 0)), -int(known.get(p, 0))))
    numbers["row_order"] = [SHORT[p] for p in paths]

    # ------------------------------------------------------------------ A: how much each pathway grew
    slot = sfs.SLOT_IN
    hA = len(paths) * slot
    topA, xA = H - 0.32, 0.78
    axA = sfs.free_axes(fig, xA, topA - hA, 1.25, hA, kind="other")
    ys = np.arange(len(paths))[::-1]
    left = np.array([float(known.get(p, 0)) for p in paths])
    axA.barh(ys, left, sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
    for key, _lab, col in VERDICT:
        v = np.array([float(add.loc[p, key]) if p in add.index and key in add else 0.0 for p in paths])
        axA.barh(ys, v, sfs.BAR_FRAC, left=left, color=col, alpha=sfs.ALPHA, lw=0)
        left = left + v
    axA.set_ylim(-0.5, len(paths) - 0.5)
    axA.set_xlim(0, 1.06 * left.max())
    axA.set_yticks(ys)
    axA.set_yticklabels([SHORT[p] for p in paths])
    axA.set_xlabel("Genes (n)", labelpad=2)
    axA.set_xticks([0, 50, 100])
    sfs.panel_letter(fig, axA, "A")
    numbers["expansion"] = {p: {"known": int(known.get(p, 0)),
                                **{k: int(add.loc[p, k]) if p in add.index and k in add else 0
                                   for k, _l, _c in VERDICT}} for p in paths}
    legA = [Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="known")] + \
           [Patch(color=c, alpha=sfs.ALPHA, lw=0, label=lab) for _k, lab, c in VERDICT]
    fig.legend(handles=legA, loc="upper left", bbox_to_anchor=(xA / W, (topA - hA - 0.50) / H), frameon=False,
               fontsize=sfs.SMALL_PT, handlelength=1.0, labelspacing=0.25, ncol=5, columnspacing=0.9,
               title="Members", title_fontsize=sfs.SMALL_PT, alignment="left")

    # ------------------------------------------------------------------ B: how often a call is right
    sq = hA
    xB = xA + 1.25 + 0.60
    axB = sfs.square_axes(fig, xB, topA - sq, sq)
    PR = D["pr"]
    for name, col in CURVES:
        c = PR[PR["set"] == name]
        if len(c):
            axB.plot(c["recall"], c["precision"], color=col, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
            axB.axhline(c["random"].iloc[0], color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA, zorder=0)
    axB.set_xlim(0, 1.02)
    axB.set_ylim(0, 1.02)
    axB.set_xlabel("Recall", labelpad=2)
    axB.set_ylabel("Precision", labelpad=2)
    sfs.panel_letter(fig, axB, "B")
    legB = [Line2D([], [], color=c, lw=sfs.DATA_LW, alpha=sfs.ALPHA, label=SHORT.get(n, n)) for n, c in CURVES] + \
           [Line2D([], [], color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA, label="random genes (ref.)")]
    axB.legend(handles=legB, loc="upper right", frameon=False, fontsize=sfs.SMALL_PT, handlelength=1.1,
               labelspacing=0.25, borderaxespad=0.2)
    numbers["precision_recall_tail"] = {n: PR[PR["set"] == n][["recall", "precision", "random"]].iloc[-1].to_dict()
                                        for n, _c in CURVES if (PR["set"] == n).any()}

    # ------------------------------------------------------------------ C: added members track known members
    xC = xB + sq + 0.72
    axC = sfs.square_axes(fig, xC, topA - sq, sq)
    R = D["resp"]
    ref = D["ref"]
    lim = 7.5
    axC.plot([-lim, lim], [-lim, lim], **sfs.REFLINE, zorder=1)
    rx = np.clip(ref["known_z"].to_numpy(float), -lim, lim)
    ry = np.clip(ref["shuffled_z"].to_numpy(float), -lim, lim)
    ok = np.isfinite(rx) & np.isfinite(ry)
    edges = np.linspace(-lim, lim, 26)
    Hd, _xe, _ye = np.histogram2d(rx[ok], ry[ok], bins=[edges, edges])
    flat = np.sort(Hd.ravel())[::-1]
    share = np.cumsum(flat) / max(flat.sum(), 1)
    levels = [flat[np.searchsorted(share, q)] for q in (0.95, 0.50)]
    centres = 0.5 * (edges[1:] + edges[:-1])
    axC.contourf(centres, centres, Hd.T, levels=sorted(set(levels)) + [Hd.max() + 1],
                 colors=["#ECECEC", "#D2D2D2"], alpha=sfs.ALPHA, zorder=0)
    kx = np.clip(R["known_z"].to_numpy(float), -lim, lim)
    ky = np.clip(R["added_z"].to_numpy(float), -lim, lim)
    axC.scatter(kx, ky, s=sfs.POINT_S, color=sfs.BLUE, alpha=sfs.ALPHA, lw=0, zorder=3)
    axC.set_xlim(-lim, lim)
    axC.set_ylim(-lim, lim)
    axC.set_xlabel("Pathway score of known members (z)", labelpad=2)
    axC.set_ylabel("Pathway score of added members (z)", labelpad=2)
    sfs.panel_letter(fig, axC, "C")
    legC = [Line2D([], [], marker="o", ls="", color=sfs.BLUE, markersize=3, alpha=sfs.ALPHA, label="contrast"),
            Patch(color="#DCDCDC", alpha=sfs.ALPHA, lw=0, label="shuffled genes (ref.)"),
            Line2D([], [], **sfs.REFLINE, label="equal scores")]
    axC.legend(handles=legC, loc="upper left", frameon=False, fontsize=sfs.SMALL_PT, handlelength=1.1,
               labelspacing=0.25, borderaxespad=0.2)
    d_real = np.abs(R["added_z"] - R["known_z"]) / np.sqrt(2)
    d_ref = np.abs(ref["shuffled_z"] - ref["known_z"]) / np.sqrt(2)
    numbers["distance_to_equality"] = {
        "contrasts_median": float(d_real.median()), "shuffled_median": float(d_ref.median()),
        "contrasts_rms": float(np.sqrt((d_real ** 2).mean())), "shuffled_rms": float(np.sqrt((d_ref ** 2).mean())),
        "per_pathway": {p: {"contrasts_median": float((np.abs(g["added_z"] - g["known_z"]) / np.sqrt(2)).median()),
                            "shuffled_median": float((np.abs(ref.loc[ref["pathway"] == p, "shuffled_z"] -
                                                             ref.loc[ref["pathway"] == p, "known_z"]) /
                                                      np.sqrt(2)).median())}
                        for p, g in R.groupby("pathway") if (ref["pathway"] == p).any()}}
    numbers["tracking_lso"] = D["track"].drop(columns=[c for c in D["track"].columns if c.startswith("added_fold")]
                                              ).to_dict("records")

    # ------------------------------------------------------------------ D: what the parasite does, all contrasts
    T, A = D["table"], D["atlas"]
    Zk = A[A["set"] == "known"].pivot(index="contrast", columns="pathway", values="z")
    exp = D["expected"].drop_duplicates("contrast").set_index("contrast")["pathway"]
    entries = []
    for short, full, study, pat, grp in ROWS:
        cs = cols_of(T, study, pat)
        if cs:
            hits = [exp[c] for c in cs if c in exp.index]
            entries.append({"short": short, "full": full, "study": study, "group": grp, "contrasts": cs,
                            "expected": hits[0] if hits else None})
    rank = {p: i for i, p in enumerate(paths)}
    entries = [e for e in entries if e["expected"] in rank]          # the perturbations with a known target
    entries.sort(key=lambda e: (rank[e["expected"]], e["short"]))
    rows = [p for p in paths if any(e["expected"] == p for e in entries)]
    centre = Zk.median(axis=0)                                       # each pathway's median over all 298 contrasts
    M = np.array([[np.nanmean(Zk.reindex(e["contrasts"])[p].to_numpy()) - centre[p] for e in entries]
                  for p in rows])
    cell = 0.30
    nr, nc = M.shape
    topD = topA - hA - 1.22
    xD = 1.35
    axD = sfs.heatmap_axes(fig, xD, topD - nr * cell, nc, nr, cell_in=cell)
    vlim = 6.0
    im = axD.imshow(np.clip(M, -vlim, vlim), cmap=cmap, norm=TwoSlopeNorm(0, -vlim, vlim), aspect="auto",
                    interpolation="nearest", alpha=sfs.ALPHA)
    axD.set_xlim(-0.5, nc - 0.5)
    axD.set_ylim(nr - 0.5, -0.5)
    axD.set_xticks(range(nc))
    axD.set_xticklabels([e["short"] for e in entries], rotation=90)
    axD.set_yticks(range(nr))
    axD.set_yticklabels([SHORT[p] for p in rows])
    for sp in axD.spines.values():
        sp.set_visible(False)
    axD.tick_params(length=0)
    sfs.panel_letter(fig, axD, "D", dx_in=1.3, dy_in=0.12)
    cax = fig.add_axes(sfs._rect(fig, xD + nc * cell + 0.14, topD - nr * cell, 0.085, nr * cell))
    cb = fig.colorbar(im, cax=cax, ticks=[-6, 0, 6])
    cb.ax.set_yticklabels(["\u2264\u22126", "0", "\u22656"])
    cb.set_label("Pathway score, pathway median removed (z)", labelpad=2)
    cb.outline.set_linewidth(0.4)
    numbers["expected_block_columns"] = [{k: e[k] for k in ("short", "full", "study", "group", "expected")}
                                         for e in entries]
    numbers["expected_block_rows"] = [SHORT[p] for p in rows]
    numbers["expected_block_matrix"] = np.round(M, 3).tolist()
    numbers["pathway_median_z"] = {SHORT[p]: float(centre[p]) for p in paths}

    # ------------------------------------------------------------------ E: each drug on its own scale
    G = D["genes"]
    bottomD = topD - nr * cell
    hE = 1.05
    topE = bottomD - 0.80
    wE = 3 * sfs.SLOT_IN
    gapE = 0.62
    x0 = 0.78
    for i, (lab, _study, _pat, pth) in enumerate(DRUG_PAIRS):
        sub = G[(G["panel"] == "drug") & (G["contrast_label"] == lab)]
        mem = sub.loc[sub["set"].isin(("known", "added")), "log2_fold_change"].to_numpy(float)
        rest = sub.loc[sub["set"] == "other genes", "log2_fold_change"].to_numpy(float)
        both = np.concatenate([mem[np.isfinite(mem)], rest[np.isfinite(rest)]])
        lo, hi = float(np.quantile(both, 0.01)), float(np.quantile(both, 0.99))
        pad = 0.12 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        ax = sfs.cond_axes(fig, x0 + i * (wE + gapE), topE - hE, 3, hE)
        ax.set_ylim(lo, hi)
        ax.axhline(0, color="black", lw=0.4, zorder=0)
        for k, (cls, col, _nm) in enumerate(CLASSES):
            v = sub.loc[sub["set"] == cls, "log2_fold_change"].to_numpy(float)
            v = np.clip(v[np.isfinite(v)], lo + 0.04 * (hi - lo), hi - 0.04 * (hi - lo))
            draw_slot(ax, k, v, col, rng)
        ax.set_xlim(-0.5, 2.5)
        ax.set_xticks([1])
        ax.set_xticklabels([f"{lab} \u2013 {SHORT[pth]}"], rotation=90)
        if i == 0:
            ax.set_ylabel("log2 fold change", labelpad=2)
            sfs.panel_letter(fig, ax, "E")
    legE = [Patch(color=c, alpha=sfs.ALPHA, lw=0, label=nm) for _c, c, nm in CLASSES]
    fig.legend(handles=legE, loc="upper left", bbox_to_anchor=(x0 / W, (topE + 0.30) / H), frameon=False,
               fontsize=sfs.SMALL_PT, handlelength=1.0, ncol=3, columnspacing=1.0)
    numbers["panel_E"] = {lab: {cls: {"n": int((g["set"] == cls).sum()),
                                      "median": float(g.loc[g["set"] == cls, "log2_fold_change"].median())}
                                for cls, _c, _n in CLASSES}
                          for lab, g in G[G["panel"] == "drug"].groupby("contrast_label")}

    # ------------------------------------------------------------------ F: the bradyzoite switch
    labels = [p[0] for p in STAGE_PAIRS]
    n = 3 * len(labels)
    hF = 1.15
    topF = topE - hE - 1.15
    axF = sfs.cond_axes(fig, x0, topF - hF, n, hF)
    mem = G[(G["panel"] == "stage") & G["set"].isin(("known", "added"))]["log2_fold_change"].to_numpy(float)
    mem = mem[np.isfinite(mem)]
    lo, hi = float(np.quantile(mem, 0.01)), float(np.quantile(mem, 0.99))
    pad = 0.10 * (hi - lo)
    lo, hi = lo - pad, hi + pad
    axF.set_ylim(lo, hi)
    axF.axhline(0, color="black", lw=0.4, zorder=0)
    for i, lab in enumerate(labels):
        sub = G[(G["panel"] == "stage") & (G["contrast_label"] == lab)]
        for k, (cls, col, _nm) in enumerate(CLASSES):
            v = sub.loc[sub["set"] == cls, "log2_fold_change"].to_numpy(float)
            v = np.clip(v[np.isfinite(v)], lo + 0.04 * (hi - lo), hi - 0.04 * (hi - lo))
            draw_slot(axF, 3 * i + k, v, col, rng)
        if i:
            axF.axvline(3 * i - 0.5, color="#E0E0E0", lw=0.5, zorder=0)
    axF.set_xlim(-0.5, n - 0.5)
    axF.set_xticks([3 * i + 1 for i in range(len(labels))])
    axF.set_xticklabels(labels, rotation=90)
    axF.set_ylabel("log2 fold change", labelpad=2)
    sfs.panel_letter(fig, axF, "F")
    numbers["panel_F"] = {lab: {cls: {"n": int((g["set"] == cls).sum()),
                                      "median": float(g.loc[g["set"] == cls, "log2_fold_change"].median())}
                                for cls, _c, _n in CLASSES}
                          for lab, g in G[G["panel"] == "stage"].groupby("contrast_label")}
    iso = G[(G["panel"] == "stage") & G["isoform"].notna()]
    numbers["isoforms"] = {f"{a} | {b}": float(v) for (a, b), v in
                           iso.groupby(["isoform", "contrast_label"])["log2_fold_change"].mean().round(2).items()}

    probs = sfs.check_figure(fig)
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(out, f"fig6_v5.{ext}"), dpi=300)
    json.dump(numbers, open(os.path.join(out, "fig6_v5_numbers.json"), "w"), indent=1, default=float)
    json.dump(probs, open(os.path.join(out, "fig6_v5_check.json"), "w"), indent=1, default=str)
    print("check_figure:", probs if probs else "no problems")
    return numbers


def draw_supplement(data, out):
    """Supplementary figure: the full atlas, every pathway in every perturbation, raw scores."""
    sfs.apply_style()
    D = load(data)
    T, A, E = D["table"], D["atlas"], D["members"]
    known = E[E["status"] == "known"].groupby("pathway").size()
    n_add = E[E["status"] == "added"].groupby("pathway").size()
    paths = sorted(SHORT, key=lambda p: (-int(n_add.get(p, 0)), -int(known.get(p, 0))))
    Zk = A[A["set"] == "known"].pivot(index="contrast", columns="pathway", values="z")
    exp = D["expected"].drop_duplicates("contrast").set_index("contrast")["pathway"]
    entries = []
    for short, full, study, pat, grp in ROWS:
        cs = cols_of(T, study, pat)
        if cs:
            hits = [exp[c] for c in cs if c in exp.index]
            entries.append({"short": short, "full": full, "study": study, "group": grp, "contrasts": cs,
                            "expected": hits[0] if hits else None})
    rank = {p: i for i, p in enumerate(paths)}
    entries.sort(key=lambda e: (rank.get(e["expected"], len(rank)), e["group"], e["short"]))
    M = np.array([[np.nanmean(Zk.reindex(e["contrasts"])[p].to_numpy()) for e in entries] for p in paths])
    cell = 0.22
    nr, nc = M.shape
    W, H = 1.5 + nc * cell + 0.9, 1.1 + nr * cell + 1.6
    fig = sfs.figure(W, H)
    ax = sfs.heatmap_axes(fig, 1.2, H - 0.45 - nr * cell, nc, nr, cell_in=cell)
    im = ax.imshow(np.clip(M, -6, 6), cmap=div_cmap(), norm=TwoSlopeNorm(0, -6, 6), aspect="auto",
                   interpolation="nearest", alpha=sfs.ALPHA)
    ax.set_xlim(-0.5, nc - 0.5)
    ax.set_ylim(nr - 0.5, -0.5)
    ax.set_xticks(range(nc))
    ax.set_xticklabels([e["short"] for e in entries], rotation=90)
    ax.set_yticks(range(nr))
    ax.set_yticklabels([SHORT[p] for p in paths])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    cax = fig.add_axes(sfs._rect(fig, 1.2 + nc * cell + 0.14, H - 0.45 - nr * cell, 0.085, nr * cell))
    cb = fig.colorbar(im, cax=cax, ticks=[-6, 0, 6])
    cb.ax.set_yticklabels(["\u2264\u22126", "0", "\u22656"])
    cb.set_label("Pathway score (z)", labelpad=2)
    cb.outline.set_linewidth(0.4)
    probs = sfs.check_figure(fig)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(out, f"fig6_v5_supp_atlas.{ext}"), dpi=300)
    pd.DataFrame(M, index=[SHORT[p] for p in paths], columns=[e["short"] for e in entries]).to_csv(
        os.path.join(out, "fig6_v5_supp_atlas.csv"))
    print("supplement check_figure:", probs if probs else "no problems")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    draw(args.data, args.out)
    draw_supplement(args.data, args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
