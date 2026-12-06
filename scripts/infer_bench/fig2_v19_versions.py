"""Paper figure 2, ten versions (Einar, 2026-12-03, round 10): "DO 10 VERSIONS".

What varies across the ten is the FORM of the label catalogue -- the panel he has twice called
ugly -- plus the panel grid and which panels are in the figure at all. The forms come from
`lourido.py` and from the survey: a seriated square heatmap, his enrichment DOT PLOT (size =
enrichment, colour = significance, open-circle size key), group BRACKETS instead of coloured row
text, the non-empty submatrix only, a named CALLOUT TABLE, grouped bars, and two layouts we have
not tried at all.

    python -I fig2_v19_versions.py [--out DIR] [--only v03]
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
for p in (ROOT, HERE, "/media/carruthers/mnt2/parascape/cluster_fig_v4",
          "/media/carruthers/mnt2/parascape/cluster_fig_v5"):
    if p in sys.path:
        sys.path.remove(p)
    sys.path.insert(0, p)
sys.path.insert(0, ROOT)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v5 as V5  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

import fig_house_v18 as HS  # noqa: E402
import lourido as LO  # noqa: E402
from parascape import cluster_evidence as CE  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v19/fig2"
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
V16 = "/media/carruthers/mnt2/parascape/paper_figs_v16/data"
BLUE = LO.blues()
GREY, PARA = sfs.CONTROL, sfs.BLUE
PAIR_NAMES = {"crosslink (XL-MS, measured)": "crosslinks", "STRING, measured in Toxoplasma": "STRING",
              "CORUM, copied by orthology": "CORUM"}
LABEL_SHORT = {"hyperLOPIT niche": "LOPIT niche", "hyperLOPIT niche (copied by orthology)": "LOPIT (ortho.)",
               "compartment (papers)": "compartment", "complex (CORUM human, copied by orthology)": "CORUM",
               "KEGG pathway (copied by orthology)": "KEGG", "enzymatic function (EC class)": "EC class",
               "interaction module (STRING, measured in Toxoplasma)": "STRING (meas.)",
               "interaction module (STRING, copied by orthology)": "STRING (ortho.)",
               "host-facing (papers)": "host-facing", "cell-cycle phase": "cell cycle"}
TYPE_ORDER = list(LABEL_SHORT)
_CACHE: dict = {}


def d(key):
    if key in _CACHE:
        return _CACHE[key]
    if key == "ctl":
        v = pd.read_csv(os.path.join(V16, "certainty_controls.csv"))
    elif key == "prec":
        v = pd.read_csv(os.path.join(V16, "held_out_precision_by_label.csv"))
    elif key == "enr":
        v = pd.read_csv(os.path.join(V16, "cluster_enrichment.csv"))
    elif key == "pair":
        v = (pd.read_csv(os.path.join(V14, "pair_enrichment.csv")).set_index("cluster"),
             pd.read_csv(os.path.join(V14, "names.csv")).set_index("cluster")["unique_name"].to_dict())   # unique: two clusters can share a best label
    elif key == "recall":
        v = pd.read_csv(os.path.join(V14, "heldout_partner_recall.csv"))
    elif key == "curves":
        v = pd.read_csv(os.path.join(V14, "pair_rank_curves.csv"))
    elif key == "sets":
        v = pd.read_csv(os.path.join(V14, "set_best_share.csv"))
    _CACHE[key] = v
    return v


def short_label(v, n=26):
    v = str(v)
    for cut in (" (hub ", " (tgo", " (Ab ", ", breast", " complex, "):
        if cut in v:
            v = v.split(cut)[0]
    v = {"SNARE interactions in vesicular transport": "SNARE transport",
         "Nucleocytoplasmic transport": "Nuclear transport",
         "Protein processing in endoplasmic reticulum": "ER protein processing",
         "Ubiquitin mediated proteolysis": "Ubiquitin proteolysis",
         "nucleus - non-chromatin": "nucleus, non-chrom.",
         "mitochondrion - membranes": "mitochondrion, memb.",
         "mitochondrion - soluble": "mitochondrion, sol."}.get(v, v)
    v = v.replace("interaction module", "module").replace(" complex", " cplx")
    return v if len(v) <= n else v[: n - 1] + "…"


def catalogue(per_type=3, max_rows=18, seriate_rows=True):
    """The label-by-cluster matrix: rows are labels, columns the clusters carrying them."""
    full = d("enr")
    E = full[full["q"] < 0.05].copy()
    E["score"] = E["fold_vs_shuffled"]
    rows, seen = [], set()
    for _i, r in E.sort_values("score", ascending=False).iterrows():
        key = (r["label"], r["class"])
        if key in seen or sum(1 for k in rows if k[0] == r["label"]) >= per_type:
            continue
        seen.add(key)
        rows.append(key)
        if len(rows) >= max_rows:
            break
    keep = set(rows)
    sub = E[[(l, c) in keep for l, c in zip(E["label"], E["class"])]]
    cl = sorted({int(c) for c in sub["cluster"]})
    M = np.full((len(rows), len(cl)), np.nan)
    N = np.full((len(rows), len(cl)), np.nan)
    pos = {c: j for j, c in enumerate(cl)}
    idx = {k: i for i, k in enumerate(rows)}
    for _i, r in sub.iterrows():
        i, j = idx[(r["label"], r["class"])], pos[int(r["cluster"])]
        if not np.isfinite(M[i, j]) or r["score"] > M[i, j]:
            M[i, j] = float(r["score"])
            N[i, j] = float(r["labelled_in_cluster"])
    order = _seriate(M.T)
    M, N, cl = M[:, order], N[:, order], [cl[j] for j in order]
    if seriate_rows:
        o = _seriate(M)
        M, N, rows = M[o, :], N[o, :], [rows[i] for i in o]
    else:
        o = sorted(range(len(rows)), key=lambda i: (TYPE_ORDER.index(rows[i][0]), rows[i][1]))
        M, N, rows = M[o, :], N[o, :], [rows[i] for i in o]
    return M, N, rows, cl, int(full["cluster"].nunique()), int(full["class"].nunique())


def _seriate(M):
    A = np.nan_to_num(np.asarray(M, float), nan=0.0)
    j = np.arange(A.shape[1])
    mass = A.sum(axis=1)
    centre = np.where(mass > 0, (A * j).sum(axis=1) / np.maximum(mass, 1e-12), A.shape[1] + 1.0)
    peak = np.where(mass > 0, A.argmax(axis=1), A.shape[1] + 1)
    return list(np.lexsort((peak, centre)))


def type_groups(rows):
    groups, i = [], 0
    while i < len(rows):
        j = i
        while j + 1 < len(rows) and rows[j + 1][0] == rows[i][0]:
            j += 1
        groups.append((LABEL_SHORT.get(rows[i][0], rows[i][0]), i, j))
        i = j + 1
    return groups


# ==================================================================================== the panels
def p_recovery(fig, nums, left, top, height=1.35):
    """Held-out recovery per label type against its own chance rate."""
    C = d("ctl")
    C = C[C["label"].isin(LABEL_SHORT)].copy()
    C["lift"] = C["held_out_right"] - C["negative_chance_rate"]
    C = C.sort_values("lift", ascending=False).reset_index(drop=True)
    n = len(C)
    ax = sfs.cond_axes(fig, left, top - height, 2 * n, height)
    ax.set_ylim(0, 1.0)
    for i, r in C.iterrows():
        ax.bar(2 * i, r["negative_chance_rate"], sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        ax.bar(2 * i + 1, r["held_out_right"], sfs.BAR_FRAC, color=PARA, alpha=sfs.ALPHA, lw=0)
        V4.group_line(ax, 2 * i, 2 * i + 1, LABEL_SHORT[r["label"]], 0.06, rotation=45)
    ax.set_xticks([])
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("Held-out known genes\npredicted right (fraction)")
    HS.text_legend(ax, [("chance", GREY), ("ParaScape", PARA)], loc="upper center", labelspacing=0.1)   # upper right sat on the host-facing bar
    nums["recovery"] = [{"label": r["label"], "right": round(float(r["held_out_right"]), 3),
                         "chance": round(float(r["negative_chance_rate"]), 3)} for _i, r in C.iterrows()]
    return list(C["label"])


def p_precision(fig, nums, order, left, top, cell=0.17):
    """Precision against confidence, as a filled SQUARE heatmap (the survey's fix for our circles)."""
    P = d("prec")
    bands = sorted(P["band"].unique())[::-1]
    V = P.pivot_table(index="band", columns="label", values="precision").reindex(index=bands, columns=order)
    N = P.pivot_table(index="band", columns="label", values="genes").reindex(
        index=bands, columns=order).fillna(0)
    und = [(i, j) for i in range(len(bands)) for j in range(len(order))
           if not np.isfinite(V.to_numpy(float)[i, j])]
    ax, cb = LO.heatmap(fig, left, top - cell * len(bands), V.to_numpy(float),
                       [b.replace("-", "–") for b in bands], [LABEL_SHORT[o] for o in order],
                       cell=cell, cmap=BLUE, norm=Normalize(0, 1), cbar="right",
                       cbar_title="Precision", ticks=[0, 0.25, 0.5, 0.75, 1], ylabel="Confidence",
                       rotate_x=90, undefined=und)
    cb.ax.yaxis.set_label_position("right")          # on the left it sat on the last heatmap column
    nums["precision"] = {"not_tested": [[order[j], bands[i]] for i, j in und],
                         "genes_total": int(N.to_numpy().sum())}
    return cell * len(bands)


def p_cat_heatmap(fig, nums, left, top, cell=0.155, brackets=True, per_type=3, max_rows=18):
    """The catalogue as a seriated square heatmap, with his LEFT-HAND GROUP BRACKETS."""
    M, N, rows, cl, ncl, ncat = catalogue(per_type, max_rows, seriate_rows=not brackets)
    ax, cb = LO.heatmap(fig, left, top - cell * len(rows), M,
                       [short_label(k[1]) for k in rows], [str(c) for c in cl], cell=cell,
                       cmap=BLUE, norm=Normalize(1, np.nanmax(M)), cbar="right",
                       cbar_title="Fold over shuffled",
                       ticks=list(np.linspace(1, np.nanmax(M), 4)),
                       ticklabels=["%.1f" % v for v in np.linspace(1, np.nanmax(M), 4)],
                       xlabel="Cluster", rotate_x=90)
    cb.ax.yaxis.set_label_position("right")          # on the left it sat on the last heatmap column
    if brackets:
        wide = max(len(short_label(k[1])) for k in rows) * 0.064 + 0.12
        LO.group_brackets(ax, type_groups(rows), x=-wide / (cell * M.shape[1]))
    nums["catalogue"] = {"rows": len(rows), "clusters_shown": cl, "clusters_total": ncl,
                         "labels_in_catalogue": ncat, "form": "heatmap"}
    return cell * len(rows)


def p_cat_dotplot(fig, nums, left, top, cell=0.165, per_type=3, max_rows=18):
    """The catalogue as HIS enrichment dot plot: area = fold, colour = significance, open-circle
    size key (survey section 9 -- the one place a dot plot is in style)."""
    full = d("enr")
    E = full[full["q"] < 0.05].copy()
    E["score"] = E["fold_vs_shuffled"]
    M, N, rows, cl, ncl, ncat = catalogue(per_type, max_rows, seriate_rows=True)
    Q = np.full(M.shape, np.nan)
    pos = {c: j for j, c in enumerate(cl)}
    idx = {k: i for i, k in enumerate(rows)}
    for _i, r in E.iterrows():
        k = (r["label"], r["class"])
        if k in idx and int(r["cluster"]) in pos:
            Q[idx[k], pos[int(r["cluster"])]] = -np.log10(max(float(r["q"]), 1e-30))
    ax = LO.dotplot(fig, left, top - cell * len(rows), M, Q, [short_label(k[1]) for k in rows],
                    [str(c) for c in cl], cell=cell, cmap=LO.GREENS,
                    size_title="fold over shuffled", colour_title="-log10 q", xlabel="Cluster")
    wide = max(len(short_label(k[1])) for k in rows) * 0.064 + 0.12
    LO.group_brackets(ax, type_groups(rows), x=-wide / (cell * M.shape[1]))
    nums["catalogue"] = {"rows": len(rows), "clusters_shown": cl, "clusters_total": ncl,
                         "labels_in_catalogue": ncat, "form": "dot plot"}
    return cell * len(rows)


def p_cat_bars(fig, nums, left, top, height=1.30, per_type=2, max_rows=14):
    """The catalogue as grouped bars: one bar per label, the best cluster it lands in."""
    M, N, rows, cl, ncl, ncat = catalogue(per_type, max_rows, seriate_rows=False)
    best = np.nanmax(M, axis=1)
    ax = sfs.cond_axes(fig, left, top - height, len(rows), height)
    cols = [LO.KNOWN_DARK if i % 2 else LO.PROPOSED_LIGHT for i in range(len(rows))]
    for i, v in enumerate(best):
        ax.bar(i, v, sfs.BAR_FRAC, color=PARA, alpha=sfs.ALPHA, lw=0)
    ax.axhline(1, **sfs.REFLINE)
    ax.set_ylim(0, float(np.nanmax(best)) * 1.15)
    HS.ticks(ax, 0, 12, 5, axis="y", fmt="%g")
    ax.set_ylim(0, 12)
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels([short_label(k[1], 18) for k in rows], rotation=90)
    ax.set_ylabel("Fold over shuffled,\nbest cluster")
    nums["catalogue"] = {"rows": len(rows), "clusters_total": ncl, "labels_in_catalogue": ncat,
                         "form": "bars"}
    return height


def p_cat_callout(fig, nums, left, top, width=1.55, per_type=2, max_rows=16, cols=3):
    """The catalogue as named callout tables, his Brieflow Fig 5A device."""
    M, N, rows, cl, ncl, ncat = catalogue(per_type, max_rows, seriate_rows=False)
    best = np.nanmax(M, axis=1)
    bestcl = [cl[int(np.nanargmax(M[i]))] for i in range(len(rows))]
    groups = type_groups(rows)
    per = int(np.ceil(len(rows) / cols))
    h = 0.17 * (per + 2)
    for c in range(cols):
        ent = []
        for i in range(c * per, min((c + 1) * per, len(rows))):
            ent.append(("%s  %.1f x  cl %d" % (short_label(rows[i][1], 20), best[i], bestcl[i]),
                        "known" if best[i] >= 5 else "role"))
        if not ent:
            continue
        ax = sfs.free_axes(fig, left + c * (width + 0.10), top - h, width, h, kind="other")
        LO.callout(ax, ent, title=None)
    nums["catalogue"] = {"rows": len(rows), "clusters_total": ncl, "labels_in_catalogue": ncat,
                         "form": "callout table", "groups": [g[0] for g in groups]}
    return h


def p_pair_enrichment(fig, nums, left, top, height=1.30, ylabel=None):
    PE, NAMES = d("pair")
    top8 = list(PE[PE["pairs_inside"] >= 20].sort_values("enrichment", ascending=False).index[:8])
    ax = sfs.cond_axes(fig, left, top - height, len(top8), height)
    ax.set_ylim(0.7, 300)
    V4.log_ticks(ax, [1, 10, 100])
    for i, k in enumerate(top8):
        ax.bar(i, PE.loc[k, "enrichment"] - 0.7, sfs.BAR_FRAC, bottom=0.7, color=PARA,
               alpha=sfs.ALPHA, lw=0)
    ax.axhline(1, **sfs.REFLINE, zorder=0)
    ax.set_xticks(range(len(top8)))
    ax.set_xticklabels([short_label(NAMES.get(k, str(k)), 24) for k in top8], rotation=45,
                       ha="right", rotation_mode="anchor")
    ax.set_ylabel(ylabel or "Known-pair enrichment\nover random genes")
    nums["pair_enrichment"] = {NAMES.get(k, str(k)): round(float(PE.loc[k, "enrichment"]), 1) for k in top8}
    return height


def p_partner_recall(fig, nums, left, top, height=1.30, ylabel=None):
    R = d("recall")
    ax = sfs.cond_axes(fig, left, top - height, 2 * len(R), height)
    ax.set_ylim(0, 1.0)
    for i, (_i, r) in enumerate(R.iterrows()):
        ax.bar(2 * i, r["random_mean"], sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        ax.bar(2 * i + 1, r["observed"], sfs.BAR_FRAC, color=PARA, alpha=sfs.ALPHA, lw=0)
        V4.group_line(ax, 2 * i, 2 * i + 1, PAIR_NAMES[r["pairs"]], 0.06, rotation=45)
    ax.set_xticks([])
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    ax.set_ylabel(ylabel or "Held-out genes with a\npartner in their cluster")
    HS.text_legend(ax, [("random", GREY), ("ParaScape", PARA)], loc="upper left", labelspacing=0.1)
    nums["partner_recall"] = R.round(3).to_dict("records")
    return height


def p_curves(fig, nums, left, top, size=1.20, gap=0.16):
    Cv = d("curves")
    nums["curves"] = {}
    for i, (name, short) in enumerate(PAIR_NAMES.items()):
        ax = sfs.square_axes(fig, left + i * (size + gap), top - size, size)
        q = Cv[Cv["pairs"] == name]
        ax.fill_between(q["rank"], 0, q["known"], color=PARA, alpha=0.25, lw=0)
        ax.fill_between(q["rank"], 0, q["random"], color=GREY, alpha=0.35, lw=0)
        ax.plot(q["rank"], q["random"], color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
        ax.plot(q["rank"], q["known"], color=PARA, lw=sfs.DATA_LW, alpha=0.9)
        ax.set_xscale("log")
        ax.set_xlim(1, q["rank"].max())
        ax.set_ylim(0, 1.0)
        ax.set_xticks([1, 10, 100, 1000])
        ax.set_xticklabels(["1", "10", "100", "1000"])
        ax.minorticks_off()
        HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
        ax.set_ylim(0, 1.0)
        ax.tick_params(labelleft=(i == 0))
        ax.set_title(short, fontsize=sfs.FONT_PT, pad=2)
        if i == 1:
            ax.set_xlabel("Neighbour rank in the profile")
        if i == 0:
            ax.set_ylabel("Pairs found (fraction)")
            HS.text_legend(ax, [("known pairs", PARA), ("random", GREY)], loc="upper left",
                           labelspacing=0.1)
        nums["curves"][short] = int(q["n"].iloc[0])
    return size


def p_auc(fig, nums, left, top, height=1.20, ylabel=None):
    """The area under those curves as one number each, a fraction of the maximum."""
    Cv = d("curves")
    names = list(PAIR_NAMES)
    ax = sfs.cond_axes(fig, left, top - height, 2 * len(names), height)
    ax.set_ylim(0, 1.0)
    nums["auc"] = {}
    for i, name in enumerate(names):
        q = Cv[Cv["pairs"] == name]
        a_r = CE.rank_curve_auc(q["rank"], q["random"])
        a_k = CE.rank_curve_auc(q["rank"], q["known"])
        ax.bar(2 * i, a_r, sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        ax.bar(2 * i + 1, a_k, sfs.BAR_FRAC, color=PARA, alpha=sfs.ALPHA, lw=0)
        V4.group_line(ax, 2 * i, 2 * i + 1, PAIR_NAMES[name], 0.06, rotation=45)
        nums["auc"][PAIR_NAMES[name]] = {"known": round(a_k, 3), "random": round(a_r, 3)}
    ax.set_xticks([])
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_ylim(0, 1.0)
    ax.set_ylabel(ylabel or "Area under the curve\n(fraction of the maximum)")
    return height


def p_parity(fig, nums, left, top, size=1.25, ylabel=None, key_short=False):
    S = d("sets")
    ax = sfs.square_axes(fig, left, top - size, size)
    kc = {"complex": sfs.BLUE, "compartment": sfs.TEAL, "pathway": sfs.MAGENTA}
    for kind, col in kc.items():
        q = S[S["kind"] == kind]
        ax.scatter(q["random_mean"], q["observed"],
                   s=6 + 30 * np.sqrt(q["members"] / S["members"].max()), color=col,
                   alpha=sfs.ALPHA, lw=0, zorder=3)
    ax.plot([0, 1], [0, 1], **sfs.REFLINE)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    HS.ticks(ax, 0, 1.0, 5, axis="x", fmt="%.2g")
    HS.ticks(ax, 0, 1.0, 5, axis="y", fmt="%.2g")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("Shuffled clusters")
    ax.set_ylabel(ylabel or "Members in best cluster\n(fraction)")
    names = {"complex": "cplx", "compartment": "compart.", "pathway": "pathway"} if key_short \
        else {k: k for k in kc}
    LO.corner_key(ax, [(names[k], c) for k, c in kc.items()], loc="lower right",
                  labelspacing=0.15)
    nums["parity"] = {"sets": int(len(S)), "above_shuffled_95": int((S["observed"] > S["random_hi"]).sum())}
    return size


# =================================================================================== the versions
def v01(nums):
    W, H = 7.5, 10.60
    fig = sfs.figure(W, H)
    t = H - 0.16
    order = p_recovery(fig, nums, 0.90, t, 1.35)
    HS.letter(fig, 0.02, t + 0.08, "A")
    p_precision(fig, nums, order, 5.35, t - 0.05, 0.17)
    HS.letter(fig, 4.55, t + 0.08, "B")
    t2 = t - 2.55
    p_pair_enrichment(fig, nums, 0.95, t2, 1.25)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    p_partner_recall(fig, nums, 3.40, t2, 1.25)
    HS.letter(fig, 2.62, t2 + 0.18, "D")
    p_parity(fig, nums, 6.00, t2, 1.25)
    HS.letter(fig, 5.25, t2 + 0.18, "E")
    t3 = t2 - 2.45
    hF = p_cat_heatmap(fig, nums, 2.95, t3, 0.155, brackets=True)
    HS.letter(fig, 0.02, t3 + 0.10, "F")
    t4 = t3 - hF - 0.95
    p_curves(fig, nums, 0.80, t4, 1.15)
    HS.letter(fig, 0.02, t4 + 0.22, "G")
    p_auc(fig, nums, 5.60, t4, 1.15)
    HS.letter(fig, 4.82, t4 + 0.26, "H")
    return fig, "The catalogue as a seriated square heatmap with his left-hand group brackets, everything else as it stands."


def v02(nums):
    W, H = 7.5, 11.30
    fig = sfs.figure(W, H)
    t = H - 0.16
    order = p_recovery(fig, nums, 0.90, t, 1.35)
    HS.letter(fig, 0.02, t + 0.08, "A")
    p_precision(fig, nums, order, 5.35, t - 0.05, 0.17)
    HS.letter(fig, 4.55, t + 0.08, "B")
    t2 = t - 2.55
    p_pair_enrichment(fig, nums, 0.95, t2, 1.25)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    p_partner_recall(fig, nums, 3.40, t2, 1.25)
    HS.letter(fig, 2.62, t2 + 0.18, "D")
    p_parity(fig, nums, 6.00, t2, 1.25)
    HS.letter(fig, 5.25, t2 + 0.18, "E")
    t3 = t2 - 2.45
    hF = p_cat_dotplot(fig, nums, 2.95, t3, 0.165)
    HS.letter(fig, 0.02, t3 + 0.10, "F")
    t4 = t3 - hF - 0.95
    p_curves(fig, nums, 0.80, t4, 1.15)
    HS.letter(fig, 0.02, t4 + 0.22, "G")
    p_auc(fig, nums, 5.60, t4, 1.15)
    HS.letter(fig, 4.82, t4 + 0.26, "H")
    return fig, "The catalogue as HIS enrichment dot plot: circle area is the fold, colour is significance, size key in open circles."


def v03(nums):
    W, H = 7.5, 7.40
    fig = sfs.figure(W, H)
    t = H - 0.16
    order = p_recovery(fig, nums, 0.90, t, 1.30)
    HS.letter(fig, 0.02, t + 0.08, "A")
    p_precision(fig, nums, order, 5.35, t - 0.05, 0.17)
    HS.letter(fig, 4.55, t + 0.08, "B")
    t2 = t - 2.50
    hC = p_cat_heatmap(fig, nums, 2.95, t2, 0.20, brackets=True, per_type=1, max_rows=9)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    t3 = t2 - hC - 0.95
    p_partner_recall(fig, nums, 0.95, t3, 1.20)
    HS.letter(fig, 0.02, t3 + 0.10, "D")
    p_auc(fig, nums, 3.60, t3, 1.20)
    HS.letter(fig, 2.82, t3 + 0.18, "E")
    p_parity(fig, nums, 6.10, t3, 1.20)
    HS.letter(fig, 5.35, t3 + 0.18, "F")
    return fig, "Minimal and cropped: only the single strongest label per type in the catalogue, at a readable cell size, and the curves to the supplement."


def v04(nums):
    W, H = 7.5, 9.00
    fig = sfs.figure(W, H)
    t = H - 0.16
    order = p_recovery(fig, nums, 0.90, t, 1.30)
    HS.letter(fig, 0.02, t + 0.08, "A")
    p_precision(fig, nums, order, 5.35, t - 0.05, 0.17)
    HS.letter(fig, 4.55, t + 0.08, "B")
    t2 = t - 2.50
    hC = p_cat_bars(fig, nums, 0.95, t2, 1.30)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    t3 = t2 - hC - 1.35
    p_pair_enrichment(fig, nums, 0.95, t3, 1.20)
    HS.letter(fig, 0.02, t3 + 0.10, "D")
    p_partner_recall(fig, nums, 3.40, t3, 1.20)
    HS.letter(fig, 2.62, t3 + 0.18, "E")
    p_auc(fig, nums, 5.95, t3, 1.20)
    HS.letter(fig, 5.15, t3 + 0.18, "F")
    return fig, "No matrix at all: the catalogue becomes one bar per label, its best cluster, against the shuffled line."


def v05(nums):
    W, H = 7.5, 8.60
    fig = sfs.figure(W, H)
    t = H - 0.16
    order = p_recovery(fig, nums, 0.90, t, 1.30)
    HS.letter(fig, 0.02, t + 0.08, "A")
    p_precision(fig, nums, order, 5.35, t - 0.05, 0.17)
    HS.letter(fig, 4.55, t + 0.08, "B")
    t2 = t - 2.50
    hC = p_cat_callout(fig, nums, 0.35, t2, 2.30, per_type=2, max_rows=18, cols=3)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    t3 = t2 - hC - 0.45
    p_pair_enrichment(fig, nums, 0.95, t3, 1.20)
    HS.letter(fig, 0.02, t3 + 0.10, "D")
    p_partner_recall(fig, nums, 3.40, t3, 1.20)
    HS.letter(fig, 2.62, t3 + 0.18, "E")
    p_parity(fig, nums, 6.10, t3, 1.20)
    HS.letter(fig, 5.35, t3 + 0.18, "F")
    return fig, "The catalogue as named callout tables with the fold and the cluster as tokens, his device for naming what is in a cluster."


def v06(nums):
    W, H = 7.5, 7.15
    fig = sfs.figure(W, H)
    t = H - 0.16
    order = p_recovery(fig, nums, 0.90, t, 1.30)
    HS.letter(fig, 0.02, t + 0.08, "A")
    p_precision(fig, nums, order, 5.35, t - 0.05, 0.17)
    HS.letter(fig, 4.55, t + 0.08, "B")
    t2 = t - 2.50
    hC = p_cat_heatmap(fig, nums, 2.95, t2, 0.175, brackets=True, per_type=1, max_rows=8)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    t3 = t2 - hC - 0.95
    p_auc(fig, nums, 0.95, t3, 1.15)
    HS.letter(fig, 0.02, t3 + 0.10, "D")
    return fig, "Four panels only: recovery, trust, the strongest label per type, and the profile summary. Everything else to the supplement."


def v07(nums):
    W, H = 7.5, 9.70
    fig = sfs.figure(W, H)
    t = H - 0.16
    hA = p_cat_dotplot(fig, nums, 2.75, t, 0.175, per_type=4, max_rows=22)
    HS.letter(fig, 0.02, t + 0.10, "A")
    t2 = t - hA - 1.05
    order = p_recovery(fig, nums, 0.90, t2, 1.25)
    HS.letter(fig, 0.02, t2 + 0.10, "B")
    p_precision(fig, nums, order, 5.35, t2 - 0.05, 0.165)
    HS.letter(fig, 4.55, t2 + 0.10, "C")
    t3 = t2 - 2.45
    p_partner_recall(fig, nums, 0.95, t3, 1.20)
    HS.letter(fig, 0.02, t3 + 0.10, "D")
    p_auc(fig, nums, 3.60, t3, 1.20)
    HS.letter(fig, 2.82, t3 + 0.18, "E")
    p_parity(fig, nums, 6.10, t3, 1.20)
    HS.letter(fig, 5.35, t3 + 0.18, "F")
    return fig, "The catalogue leads, as a dot plot carrying twice as many labels, because a well-ordered matrix can hold more rows than a scattered one."


def v08(nums):
    """RADICAL: one row per label type, small multiples."""
    W, H = 7.5, 9.30
    fig = sfs.figure(W, H)
    t = H - 0.16
    full = d("enr")
    E = full[full["q"] < 0.05].copy()
    types = [t_ for t_ in TYPE_ORDER if (E["label"] == t_).any()]
    size, gap, cols = 1.18, 0.20, 5
    nums["small_multiples"] = {}
    for k, ty in enumerate(types[:10]):
        r, c = divmod(k, cols)
        ax = sfs.square_axes(fig, 0.62 + c * (size + gap), t - r * (size + 0.72) - size, size)
        q = E[E["label"] == ty].sort_values("fold_vs_shuffled", ascending=False).head(12)
        ax.scatter(np.arange(len(q)), q["fold_vs_shuffled"], s=9, color=PARA, alpha=sfs.ALPHA, lw=0)
        ax.axhline(1, **sfs.REFLINE)
        ax.set_ylim(0, 12)
        HS.ticks(ax, 0, 12, 5, axis="y", fmt="%g")
        ax.set_ylim(0, 12)
        HS.ticks(ax, 0, 12, 4, axis="x", fmt="%g")
        ax.set_xlim(-0.8, 12)
        ax.set_title(LABEL_SHORT.get(ty, ty), fontsize=sfs.FONT_PT, pad=2)
        ax.tick_params(labelleft=(c == 0))
        if c == 0:
            ax.set_ylabel("Fold over shuffled")
        if r == 1:
            ax.set_xlabel("Label rank")
        nums["small_multiples"][ty] = int(len(q))
    HS.letter(fig, 0.02, t + 0.10, "A")
    t3 = t - 2 * (size + 0.72) - 0.45
    order = p_recovery(fig, nums, 0.90, t3, 1.25)
    HS.letter(fig, 0.02, t3 + 0.10, "B")
    p_precision(fig, nums, order, 5.35, t3 - 0.05, 0.165)
    HS.letter(fig, 4.55, t3 + 0.10, "C")
    t4 = t3 - 2.45
    p_auc(fig, nums, 0.95, t4, 1.20)
    HS.letter(fig, 0.02, t4 + 0.10, "D")
    p_parity(fig, nums, 3.80, t4, 1.20)
    HS.letter(fig, 3.05, t4 + 0.18, "E")
    return fig, "RADICAL: one small panel per label type, each ranking its own labels against the shuffled line, instead of one shared matrix."


def v09(nums):
    """RADICAL: the figure as one evidence table, every row a label type."""
    W, H = 7.5, 7.85
    fig = sfs.figure(W, H)
    t = H - 0.16
    C = d("ctl")
    C = C[C["label"].isin(LABEL_SHORT)].copy()
    C["lift"] = C["held_out_right"] - C["negative_chance_rate"]
    C = C.sort_values("lift", ascending=False).reset_index(drop=True)
    n = len(C)
    rowh = 0.26
    axl = sfs.free_axes(fig, 0.15, t - rowh * n, 1.45, rowh * n, kind="other")
    LO.callout(axl, [(LABEL_SHORT[r["label"]], "role") for _i, r in C.iterrows()])
    axb = sfs.free_axes(fig, 1.70, t - rowh * n, 2.60, rowh * n, kind="other")
    axb.set_xlim(0, 1.0)
    axb.set_ylim(n - 0.5, -0.5)
    for i, r in C.iterrows():
        axb.barh(i, r["held_out_right"], 0.5, color=PARA, alpha=sfs.ALPHA, lw=0)
        axb.barh(i, r["negative_chance_rate"], 0.5, color=GREY, alpha=sfs.ALPHA, lw=0)
    HS.ticks(axb, 0, 1.0, 5, axis="x", fmt="%.2g")
    axb.set_yticks([])
    axb.set_xlabel("Held-out genes predicted right")
    for sp in ("top", "right", "left"):
        axb.spines[sp].set_visible(False)
    r0 = C.iloc[0]
    axb.text(min(r0["held_out_right"] + 0.22, 0.98), -0.42, "ParaScape", ha="right", va="center",
             fontsize=sfs.FONT_PT, color=PARA)
    axb.text(r0["negative_chance_rate"], -0.42, "chance", ha="center", va="center",
             fontsize=sfs.FONT_PT, color=GREY)
    HS.letter(fig, 0.02, t + 0.10, "A")
    axn = sfs.free_axes(fig, 4.60, t - rowh * n, 1.05, rowh * n, kind="other")
    LO.callout(axn, [("n = %d" % r["known_genes"], "role") for _i, r in C.iterrows()])
    t2 = t - rowh * n - 0.70
    hC = p_cat_heatmap(fig, nums, 2.95, t2, 0.155, brackets=True, per_type=1, max_rows=9)
    HS.letter(fig, 0.02, t2 + 0.10, "B")
    t3 = t2 - hC - 0.95
    p_auc(fig, nums, 0.95, t3, 1.15)
    HS.letter(fig, 0.02, t3 + 0.10, "C")
    p_parity(fig, nums, 3.80, t3, 1.15)
    HS.letter(fig, 3.05, t3 + 0.18, "D")
    nums["table"] = [{"label": r["label"], "right": round(float(r["held_out_right"]), 3),
                      "chance": round(float(r["negative_chance_rate"]), 3),
                      "known_genes": int(r["known_genes"])} for _i, r in C.iterrows()]
    return fig, "RADICAL: the recovery panel becomes a table - label type, a horizontal bar against its own chance rate, and n - read top to bottom."


def v10(nums):
    W, H = 7.5, 10.75
    fig = sfs.figure(W, H)
    t = H - 0.16
    order = p_recovery(fig, nums, 0.90, t, 1.25)
    HS.letter(fig, 0.02, t + 0.08, "A")
    p_precision(fig, nums, order, 5.35, t - 0.05, 0.165)
    HS.letter(fig, 4.55, t + 0.08, "B")
    t2 = t - 2.45
    hC = p_cat_heatmap(fig, nums, 2.30, t2, 0.155, brackets=False, per_type=3, max_rows=18)
    HS.letter(fig, 0.02, t2 + 0.10, "C")
    t3 = t2 - hC - 0.95
    p_pair_enrichment(fig, nums, 0.95, t3, 1.15)
    HS.letter(fig, 0.02, t3 + 0.10, "D")
    p_partner_recall(fig, nums, 3.40, t3, 1.15)
    HS.letter(fig, 2.62, t3 + 0.18, "E")
    p_auc(fig, nums, 5.95, t3, 1.15)
    HS.letter(fig, 5.15, t3 + 0.18, "F")
    t4 = t3 - 2.40
    p_curves(fig, nums, 0.80, t4, 1.15)
    HS.letter(fig, 0.02, t4 + 0.22, "G")
    p_parity(fig, nums, 6.10, t4, 1.15)
    HS.letter(fig, 5.35, t4 + 0.26, "H")
    return fig, "Dense three-column packing with every panel kept, rows seriated freely rather than grouped by type."


VERSIONS = [v01, v02, v03, v04, v05, v06, v07, v08, v09, v10]


def main(argv=None) -> int:
    from fig1_v19_versions import contact_sheet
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
        problems[name] = probs
        print(f"fig2 {name}: {'clean' if not probs else probs}")
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(a.out, f"fig2_{name}.{ext}"), dpi=300)
        plt.close(fig)
        paths.append(os.path.join(a.out, f"fig2_{name}.png"))
        caps.append(cap)
        allnums[name] = {"caption": cap, "numbers": nums}
    if not a.only:
        contact_sheet(paths, caps, os.path.join(a.out, "fig2_contact.png"), "Figure 2, ten versions")
        with open(os.path.join(a.out, "fig2_versions.md"), "w") as fh:
            fh.write("# Figure 2, ten versions\n\n")
            for k, c in enumerate(caps, start=1):
                fh.write("**v%02d** %s\n\n" % (k, c))
    json.dump(allnums, open(os.path.join(a.out, "fig2_versions_numbers.json"), "w"), indent=1,
              default=str)
    json.dump(problems, open(os.path.join(a.out, "fig2_versions_check.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
