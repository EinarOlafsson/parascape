"""Paper figures 3 and 4 (inference), version 15 (Einar, 2026-12-02).

Figure 3: the new biology ParaScape is most certain of. Figure 4: parasite metabolism clusters (A) and
host-facing clusters (B), each as known biology recovered (control) then new members.

Plots only: every number comes from fig34_compute.py (ParaScape package functions: cluster_all,
cluster_search.choose_map, methods.label_transfer, label_predictions, inference_findings, cluster_evidence)
in paper_figs_v15/data.

    python -I fig34.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
for p in ("/media/carruthers/mnt2/parascape/cluster_fig_v4", "/media/carruthers/mnt2/parascape/cluster_fig_v5"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v5 as V5  # noqa: E402

sfs = V4.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/paper_figs_v15"
DATA = os.path.join(OUT, "data")
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
ROOT_DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "parascape", "data")
GREY, PARA, NAVY, TEAL, MAG, AMBER, LBLUE = sfs.CONTROL, sfs.BLUE, sfs.NAVY, sfs.TEAL, sfs.MAGENTA, sfs.AMBER, sfs.LIGHTBLUE
LIGHT, LOWDATA = "#E0E0E0", "#7A7A7A"
LINES = ("crosslinks", "co-purification", "structure", "Plasmodium location", "Plasmodium name")
LINE_SHORT = {"crosslinks": "crosslinks", "co-purification": "IP-MS", "structure": "structure",
              "Plasmodium location": "Pf location", "Plasmodium name": "Pf name"}
KIND = {"hyperLOPIT niche": "compartment", "compartment (papers)": "compartment",
        "complex (CORUM human, copied by orthology)": "complex", "KEGG pathway (copied by orthology)": "pathway",
        "interaction module (STRING, measured in Toxoplasma)": "interaction module",
        "interaction module (STRING, copied by orthology)": "interaction module",
        "enzymatic function (EC class)": "enzyme class", "host-facing (papers)": "host-facing"}
KIND_COL = {"compartment": TEAL, "complex": PARA, "pathway": MAG, "interaction module": NAVY,
            "enzyme class": AMBER, "host-facing": LBLUE}
FIND_COL = [PARA, TEAL, MAG, AMBER]
AXIS = "UMAP"


def load_map():
    M = pd.read_csv(os.path.join(V14, "map.csv"))
    return M["gene_id"].to_numpy(), M[["x", "y"]].to_numpy(float)


def limits(X, q=0.004, pad=0.04):
    lo, hi = np.quantile(X, q, axis=0), np.quantile(X, 1 - q, axis=0)
    p = (hi - lo) * pad
    return (lo[0] - p[0], hi[0] + p[0]), (lo[1] - p[1], hi[1] + p[1])


def blank_map(ax, X, xl, yl, colour=LIGHT, s=0.5):
    ax.scatter(X[:, 0], X[:, 1], s=s, color=colour, lw=0, rasterized=True)
    ax.set_xlim(*xl)
    ax.set_ylim(*yl)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(f"{AXIS} 1", labelpad=2)
    ax.set_ylabel(f"{AXIS} 2", labelpad=2)



def short_value(label, value, names=None):
    """A short display name for a label value (STRING modules after their hub gene, CORUM without the
    subunit list, KEGG without the map number, EC classes by name)."""
    v = str(value)
    m = re.match(r"module \d+ \(hub (TGME49_\d+): (.*)\)", v)
    if m:
        hub = (names or {}).get(m.group(1))
        return f"{hub} module" if isinstance(hub, str) and hub not in ("N/A", "nan", "") else f"{m.group(2)[:22]} module"
    if "EC class" in str(label):
        return EC_NAMES.get(v.replace("EC ", ""), v)
    v = re.sub(r"\s*\(tgo\d+\)", "", v)
    v = re.sub(r"\s*\(.*\)\s*$", "", v)
    return v


EC_NAMES = {"1": "oxidoreductases", "2": "transferases", "3": "hydrolases", "4": "lyases", "5": "isomerases",
            "6": "ligases"}
SHOW_MARK = ["o", "s", "^", "D"]
EDGE_STYLE = {"crosslinks": dict(color="black", lw=0.9, ls="-"),
              "co-purification": dict(color="black", lw=0.9, ls=(0, (2.5, 1.2))),
              "structure": dict(color=GREY, lw=0.9, ls=(0, (0.8, 1.0)))}


def read():
    D = {}
    D["calls"] = pd.read_csv(os.path.join(DATA, "confident_calls_scored.csv"), low_memory=False)
    D["null"] = pd.read_csv(os.path.join(DATA, "null_shuffled_calls.csv"), low_memory=False)
    D["find"] = pd.read_csv(os.path.join(DATA, "findings.csv"), low_memory=False)
    D["genes"] = pd.read_csv(os.path.join(DATA, "genes.csv")).set_index("gene_id")
    D["cov"] = pd.read_csv(os.path.join(DATA, "cluster_data_coverage.csv")).set_index("cluster")
    D["pe"] = pd.read_csv(os.path.join(DATA, "protein_evidence.csv")).set_index("gene_id")
    D["hop"] = pd.read_csv(os.path.join(DATA, "held_out_precision.csv"))
    D["names"] = pd.read_csv(os.path.join(V14, "names.csv")).set_index("cluster")
    idt = pd.read_csv(os.path.join(ROOT_DATA, "toxodb_identity.tsv"), sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    D["gname"] = idt["gene_name"].astype(str).to_dict()
    D["product"] = idt["product"].to_dict()
    D["all"] = pd.read_csv(os.path.join(DATA, "all_calls.csv.gz"), low_memory=False)
    return D


def members_of(allc, label, value):
    return allc[(allc["label"] == label) & (allc["known"].astype(str) == str(value))]["gene_id"].tolist()


def network(ax, members, hits, member_edges, colour, marker):
    """New call in the centre, the label's known members on a ring (linked members first); lines from the
    centre are the call's independent partners, grey lines crosslinks between members."""
    k = len(members)
    ang = np.pi / 2 - 2 * np.pi * (np.arange(k) + 0.5) / k
    pos = {g: (np.cos(a), np.sin(a)) for g, a in zip(members, ang)}
    for a, b in member_edges:
        if a in pos and b in pos:
            ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], color=GREY, lw=0.4, alpha=sfs.ALPHA, zorder=1)
    for g, kind in hits:
        if g in pos:
            ax.plot([0, pos[g][0]], [0, pos[g][1]], zorder=2, **EDGE_STYLE[kind])
    hit = {g for g, _ in hits}
    for g in members:
        x, y = pos[g]
        ax.scatter(x, y, s=16 if g in hit else 7, color=NAVY if g in hit else GREY, alpha=sfs.ALPHA, lw=0, zorder=3)
    ax.scatter(0, 0, s=40, marker=marker, facecolor=colour, edgecolor="black", lw=0.6, zorder=4)
    ax.set_xlim(-1.12, 1.12)
    ax.set_ylim(-1.12, 1.12)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_axis_off()


def evidence_bars(ax, row, colour, ymax):
    """One finding: -log10 P of each independent line (bars), dotted line at P = 0.05; a line without data
    for the gene is marked "n/t" (not testable) in its slot."""
    for i, k in enumerate(LINES):
        p = row.get(f"P {k}")
        if p is None or not np.isfinite(p):
            ax.text(i, 0.03 * ymax, "n/t", ha="center", va="bottom", fontsize=sfs.SMALL_PT, color=GREY, rotation=90)
            continue
        v = min(-np.log10(max(p, 1e-300)), ymax * 0.96)
        ax.bar(i, max(v, 0.15), sfs.BAR_FRAC, color=colour, alpha=sfs.ALPHA, lw=0)
    ax.axhline(-np.log10(0.05), **sfs.REFLINE)
    ax.set_xlim(-0.5, len(LINES) - 0.5)
    ax.set_ylim(0, ymax)
    ax.set_xticks(range(len(LINES)))
    ax.set_xticklabels([LINE_SHORT[k] for k in LINES], rotation=45, ha="right", rotation_mode="anchor")


# =============================================================================================== figure 3
def figure3(nums):
    import parascape.inference_findings as IF
    D = read()
    C, NU, F, allc = D["calls"], D["null"], D["find"], D["all"]
    newc = C[C["new_confident"]].copy()
    newc["kind"] = newc["label"].map(KIND)
    S = IF.showcase(F, KIND, n=4, lines=LINES).reset_index(drop=True)
    ids, X = load_map()
    idx = {g: i for i, g in enumerate(ids)}
    xl, yl = limits(X)
    pairs = pd.read_csv(os.path.join(DATA, "evidence_pairs.csv.gz"))
    sA, hB, sD, hE, sN, hN = 2.05, 1.55, 2.30, 1.55, 1.40, 1.25
    row1 = max(sA + 0.50, hB + 1.10)
    row2 = max(sD + 0.40, hE + 1.15)
    block = hN + 0.80
    W = 7.5
    H = 0.28 + row1 + 0.45 + row2 + 0.45 + 2 * block + 0.45 + 0.30
    fig = sfs.figure(W, H)
    t = H - 0.28
    kinds = [k for k in KIND_COL if (newc["kind"] == k).any()]
    lg = -np.log10(newc["combined_P"].clip(lower=1e-300))
    cap = 40.0

    # A overview: every new confident call, calibrated confidence against independent support
    axA = sfs.square_axes(fig, 0.55, t - sA, sA)
    rng = np.random.default_rng(0)
    jit = rng.uniform(-0.003, 0.003, len(newc))
    tested = newc["combined_P"].notna().to_numpy()
    fnd = newc["finding"].to_numpy(bool)
    m = tested & ~fnd
    axA.scatter(newc["confidence"].to_numpy()[m] + jit[m], lg.to_numpy()[m].clip(max=cap), s=2, color=sfs.BACKGROUND,
                alpha=sfs.ALPHA, lw=0, rasterized=True, zorder=1)
    for k in kinds:
        m = fnd & (newc["kind"] == k).to_numpy()
        axA.scatter(newc["confidence"].to_numpy()[m] + jit[m], lg.to_numpy()[m].clip(max=cap), s=6, color=KIND_COL[k],
                    alpha=sfs.ALPHA, lw=0, zorder=2)
    for i, r in S.iterrows():
        axA.scatter(r["confidence"], min(-np.log10(max(r["combined_P"], 1e-300)), cap), s=32, marker=SHOW_MARK[i],
                    facecolor=FIND_COL[i], edgecolor="black", lw=0.6, zorder=4)
    axA.set_xlim(0.79, 1.01)
    axA.set_ylim(-1.5, cap + 2.5)
    axA.set_xticks([0.8, 0.9, 1.0])
    axA.set_xlabel("Calibrated confidence", labelpad=2)
    axA.set_ylabel("Independent support (−log$_{10}$ P)", labelpad=2)
    V4.letter(fig, 0.02, H - 0.05, "A")
    nums["A"] = {"new_confident_calls": int(len(newc)), "tested": int(tested.sum()), "findings": int(fnd.sum()),
                 "findings_by_kind": newc[fnd]["kind"].value_counts().to_dict(),
                 "findings_uncharacterised": int(newc[fnd]["uncharacterised"].sum()),
                 "excluded_low_evidence": int(C[C["low_data"]].shape[0])}

    # B control: calls with at least one independent line at P < 0.05, ParaScape calls vs shuffled labels
    bx = 3.35
    axB = sfs.cond_axes(fig, bx, t - hB, 2 * len(kinds), hB)
    rows = []
    for i, k in enumerate(kinds):
        labs = [l for l, kk in KIND.items() if kk == k]
        real = newc[newc["label"].isin(labs)]
        nul = NU[NU["label"].isin(labs)]
        rs, ns = (real["lines_supporting"] > 0).mean(), (nul["lines_supporting"] > 0).mean()
        axB.bar(2 * i, 100 * ns, sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
        axB.bar(2 * i + 1, 100 * rs, sfs.BAR_FRAC, color=KIND_COL[k], alpha=sfs.ALPHA, lw=0)
        V4.group_line(axB, 2 * i, 2 * i + 1, k.replace("interaction module", "STRING module"), 0.06, rotation=45)
        rows.append({"kind": k, "calls": int(len(real)), "shuffled_calls": int(len(nul)),
                     "supported_pct": round(100 * rs, 1), "supported_shuffled_pct": round(100 * ns, 1),
                     "findings": int(real["finding"].sum())})
    axB.set_xticks([])
    axB.set_ylabel("Calls with independent\nsupport (%)", labelpad=2)
    axB.set_ylim(0, 40)
    V4.letter(fig, bx - 0.62, H - 0.05, "B")
    nums["B"] = rows
    # shared key for A and B, right of B
    key = [Line2D([], [], ls="", marker="s", ms=5, color=GREY, alpha=sfs.ALPHA, label="shuffled labels (ref.)")]
    key += [Line2D([], [], ls="", marker="o", ms=4, color=KIND_COL[k], alpha=sfs.ALPHA,
                   label=k.replace("interaction module", "STRING module")) for k in kinds]
    key += [Line2D([], [], ls="", marker="o", ms=3, color=sfs.BACKGROUND, label="no significant support")]
    key += [Line2D([], [], ls="", marker=SHOW_MARK[i], ms=5, markerfacecolor=FIND_COL[i], markeredgecolor="black",
                   label=f"panel {'FGHI'[i]}") for i in range(len(S))]
    fig.legend(handles=key, loc="upper left", bbox_to_anchor=((bx + 2 * len(kinds) * sfs.SLOT_IN + 0.12) / W, t / H),
               frameon=False, handletextpad=0.3, labelspacing=0.25, handlelength=0.9)

    # C held-out precision by confidence band
    t2 = t - row1 - 0.45
    sC = 1.55
    cx = W - sC - 0.15
    axC = sfs.square_axes(fig, cx, t2 - sC, sC)
    P = D["hop"]
    mid = np.array([0.1, 0.3, 0.5, 0.7, 0.9])
    axC.plot([0, 1], [0, 1], **sfs.REFLINE)
    axC.plot(mid, P["precision"], color=PARA, lw=sfs.DATA_LW, alpha=sfs.ALPHA, marker="o", ms=3.5)
    axC.set_xlim(0, 1)
    axC.set_ylim(0, 1.02)
    for f in (axC.set_xticks, axC.set_yticks):
        f([0, 0.5, 1])
    axC.set_xticklabels(["0", "0.5", "1"])
    axC.set_yticklabels(["0", "0.5", "1"])
    axC.set_xlabel("Calibrated confidence", labelpad=2)
    axC.set_ylabel("Precision", labelpad=2)
    axC.legend(handles=[Line2D([], [], color=PARA, marker="o", ms=3.5, alpha=sfs.ALPHA, label="held-out genes"),
                        Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="equal")],
               loc="lower right", frameon=False, handlelength=1.2, borderaxespad=0.1)
    V4.letter(fig, cx - 0.55, t2 + 0.30, "E")
    nums["E"] = P.round(3).to_dict("records")

    # C map: the showcased calls, their labels' members, and the low-evidence cluster
    axD = sfs.square_axes(fig, 0.55, t2 - sD, sD)
    cl = D["genes"].reindex(ids)["cluster"].to_numpy()
    low = list(D["cov"].index[D["cov"]["low_data"]])
    blank_map(axD, X, xl, yl)
    lm = np.isin(cl, low)
    axD.scatter(X[lm, 0], X[lm, 1], s=0.8, color=LOWDATA, alpha=sfs.ALPHA, lw=0, rasterized=True, zorder=2)
    for i, r in S.iterrows():
        mi = [idx[g] for g in members_of(allc, r["label"], r["predicted"]) if g in idx]
        axD.scatter(X[mi, 0], X[mi, 1], s=3, color=FIND_COL[i], alpha=sfs.ALPHA, lw=0, zorder=3)
        if r["gene_id"] in idx:
            j = idx[r["gene_id"]]
            axD.scatter(X[j, 0], X[j, 1], s=36, marker=SHOW_MARK[i], facecolor=FIND_COL[i], edgecolor="black",
                        lw=0.6, zorder=5)
    axD.legend(handles=[Line2D([], [], ls="", marker="o", ms=3, color=LOWDATA, alpha=sfs.ALPHA, label="low-evidence genes"),
                        Line2D([], [], ls="", marker="o", ms=3, color=PARA, alpha=sfs.ALPHA, label="known members (panel colour)")],
               loc="lower left", frameon=False, handletextpad=0.2, labelspacing=0.15, borderaxespad=0.1, handlelength=0.8)
    V4.letter(fig, 0.02, t2 + 0.30, "C")

    # D the low-evidence cluster: signs of an expressed, folded protein; ticks = all other clustered genes
    pe = D["pe"]
    signs = ["protein detected (MS)", "domain", "confident structure", "expressed"]
    ex = 3.55
    axE = sfs.cond_axes(fig, ex, t2 - hE, len(signs), hE)
    inlow = pe["cluster"].isin(low)
    other = (pe["cluster"] >= 0) & ~inlow
    nums["D"] = {"clusters": [int(c) for c in low], "genes": int(inlow.sum()),
                 "mean_signs": D["cov"].loc[low, "mean_evidence"].round(2).tolist(),
                 "mean_signs_others": D["cov"].loc[low, "mean_evidence_others"].round(2).tolist()}
    for i, sg in enumerate(signs):
        a = 100 * pe.loc[other, sg].astype(bool).mean()
        b = 100 * pe.loc[inlow, sg].astype(bool).mean()
        axE.bar(i, b, sfs.BAR_FRAC, color=LOWDATA, alpha=sfs.ALPHA, lw=0)
        axE.plot([i - 0.38, i + 0.38], [a, a], color="black", lw=1.2, solid_capstyle="butt")
        nums["D"][sg] = {"other_genes_pct": round(a, 1), "low_evidence_pct": round(b, 1)}
    axE.set_ylim(0, 100)
    axE.set_xticks(range(len(signs)))
    axE.set_xticklabels([s.replace(" (MS)", "") for s in signs], rotation=45, ha="right", rotation_mode="anchor")
    axE.set_ylabel("Genes (%)", labelpad=2)
    axE.legend(handles=[Patch(color=LOWDATA, alpha=sfs.ALPHA, lw=0, label="low-evidence genes"),
                        Line2D([], [], color="black", lw=1.2, label="other genes (ref.)")],
               loc="lower left", bbox_to_anchor=(-0.05, 1.0), frameon=False, handlelength=1.0, borderaxespad=0.1)
    V4.letter(fig, ex - 0.62, t2 + 0.30, "D")

    # F-I the showcased findings: independent partners (network) or orthologue location, then every line
    t3 = t2 - row2 - 0.45
    ymax = 40.0
    nums["showcase"] = []
    for i, r in S.iterrows():
        col, rowi = i % 2, i // 2
        x0 = 0.20 + col * 3.80
        y0 = t3 - rowi * (block + 0.45)
        mem = members_of(allc, r["label"], r["predicted"])
        hits = []
        for k in ("crosslinks", "co-purification", "structure"):
            h = r.get(f"hit {k}")
            if isinstance(h, str) and h:
                hits += [(g, k) for g in h.split(";")]
        title = short_value(r["label"], r["predicted"], D["gname"])
        if hits:
            axN = sfs.free_axes(fig, x0, y0 - sN, sN, sN, kind="other")
            hitg = [g for g, _ in hits]
            ring = list(dict.fromkeys([g for g in mem if g in set(hitg)] + mem))[:max(24, len(set(hitg)))]
            sub = pairs[(pairs["kind"] == "crosslinks") & pairs["gene_a"].isin(ring) & pairs["gene_b"].isin(ring)]
            network(axN, ring, hits, list(zip(sub["gene_a"], sub["gene_b"])), FIND_COL[i], SHOW_MARK[i])
            axN.set_title(title, fontsize=sfs.FONT_PT, pad=1)
            bx0 = x0 + sN + 0.65
        else:                                           # orthologue location: members vs all genes
            axN = sfs.cond_axes(fig, x0 + 0.62, y0 - hN, 2, hN)
            share, bg = r["share Plasmodium location"], r["background Plasmodium location"]
            axN.bar(0, 100 * bg, sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=0)
            axN.bar(1, 100 * share, sfs.BAR_FRAC, color=FIND_COL[i], alpha=sfs.ALPHA, lw=0)
            axN.set_ylim(0, 105)
            axN.set_yticks([0, 50, 100])
            axN.set_xticks([0, 1])
            axN.set_xticklabels(["all genes", "members"], rotation=45, ha="right", rotation_mode="anchor")
            axN.set_ylabel(f"Orthologues in Pf\n{r['pf_location']} (%)", labelpad=2)
            axN.set_title(title, fontsize=sfs.FONT_PT, pad=1, loc="left")
            bx0 = x0 + 0.62 + 2 * sfs.SLOT_IN + 1.05
        axB2 = sfs.cond_axes(fig, bx0, y0 - hN, len(LINES), hN)
        evidence_bars(axB2, r, FIND_COL[i], ymax)
        axB2.set_ylabel("Independent support\n(−log$_{10}$ P)", labelpad=2)
        V4.letter(fig, x0 - 0.15, y0 + 0.32, "FGHI"[i])
        nums["showcase"].append({
            "panel": "FGHI"[i], "gene": r["gene_id"], "name": D["gname"].get(r["gene_id"]), "product": r["product"],
            "label": r["label"], "predicted": r["predicted"], "confidence": round(float(r["confidence"]), 3),
            "cluster": int(r["cluster"]), "combined_P": float(r["combined_P"]), "q": float(r["q"]),
            "q_shuffled": float(r["q_shuffled"]), "members": len(mem),
            **{f"P {k}": (None if not np.isfinite(r[f"P {k}"]) else float(r[f"P {k}"])) for k in LINES},
            **{f"{a} {k}": int(r[f"{a} {k}"]) for k in ("crosslinks", "co-purification", "structure")
               for a in ("observed", "partners")},
            "hits": hits, "pf_orthologues": r.get("pf_orthologues"), "pf_product": r.get("pf_product"),
            "pf_location": r.get("pf_location"), "share_pf_location": r.get("share Plasmodium location"),
            "background_pf_location": r.get("background Plasmodium location"),
            "words_pf_name": r.get("words Plasmodium name")})
    leg = [Line2D([], [], ls="", marker="o", ms=4, color=NAVY, alpha=sfs.ALPHA, label="linked member"),
           Line2D([], [], ls="", marker="o", ms=3, color=GREY, alpha=sfs.ALPHA, label="other member"),
           Line2D([], [], **EDGE_STYLE["crosslinks"], label="crosslink"),
           Line2D([], [], **EDGE_STYLE["co-purification"], label="IP-MS"),
           Line2D([], [], color=GREY, lw=0.5, alpha=sfs.ALPHA, label="crosslink between members"),
           Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="P = 0.05")]
    fig.legend(handles=leg, loc="lower center", bbox_to_anchor=(0.5, 0.005), ncol=6, frameon=False, handlelength=1.4,
               columnspacing=1.0, handletextpad=0.4)
    return fig, S


# =============================================================================================== figure 4
METAB_LABELS = ("KEGG pathway (copied by orthology)", "enzymatic function (EC class)")
SECRETORY = {"rhoptries": ("rhoptries 1", "rhoptries 2"), "dense granules": ("dense granules",),
             "micronemes": ("micronemes",)}
SEC_COL = {"rhoptries": TEAL, "dense granules": MAG, "micronemes": AMBER}


def set_name(s):
    kind, v = s.split("|", 1)
    if kind == "EC":
        return EC_NAMES.get(str(v), f"EC {v}")
    return re.sub(r"\s*\(tgo\d+\)", "", v).replace("Citrate cycle (TCA cycle)", "TCA cycle")


def figure4(nums):
    import parascape.inference_findings as IF
    D = read()
    C, allc = D["calls"], D["all"]
    ids, X = load_map()
    idx = {g: i for i, g in enumerate(ids)}
    xl, yl = limits(X)
    G = D["genes"]
    W, H = 7.5, 9.45
    fig = sfs.figure(W, H)
    t = H - 0.28

    # ----------------------------------------------------------------------- A metabolism: which sets cluster
    S = pd.read_csv(os.path.join(DATA, "metabolic_set_best_share.csv"))
    S["kind"] = S["set"].str.split("|").str[0]
    S["value"] = S["set"].str.split("|", n=1).str[1]
    S["category"] = [IF.kegg_category(v) if k == "pathway" else "metabolism" for k, v in zip(S["kind"], S["value"])]
    Sm = S[S["category"] == "metabolism"].copy()
    Sm["coherent"] = Sm["observed"] > Sm["random_hi"]
    Sm = Sm.sort_values(["kind", "observed"], ascending=[False, False])
    labs = {"pathway": "KEGG pathway (copied by orthology)", "EC": "enzymatic function (EC class)"}
    cols_sets = list(Sm["set"])
    share = {}
    for s_ in cols_sets:
        kind, v = s_.split("|", 1)
        mem = members_of(allc, labs[kind], v)
        c = G.reindex(mem)["cluster"]
        c = c[c >= 0]
        share[s_] = c.value_counts() / max(len(c), 1)
    Mx = pd.DataFrame(share).fillna(0.0)                       # clusters x sets
    best = sorted({int(Mx[s_].idxmax()) for s_ in cols_sets})
    Mx = Mx.loc[best]
    order = Mx.idxmax(axis=1).map({s_: i for i, s_ in enumerate(cols_sets)}).sort_values().index
    Mx = Mx.loc[order]
    cell = 0.16
    names = D["names"]["unique_name"].to_dict()
    hx = 1.70
    axA = sfs.heatmap_axes(fig, hx, t - cell * len(Mx), len(cols_sets), len(Mx), cell_in=cell)
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#78AED2", NAVY])
    norm = Normalize(0, 0.6)
    axA.imshow(Mx.to_numpy(float), cmap=cmap, norm=norm, aspect="auto",
               extent=(-0.5, len(cols_sets) - 0.5, len(Mx) - 0.5, -0.5))
    axA.set_xticks(range(len(cols_sets)))
    axA.set_xticklabels([set_name(s_) for s_ in cols_sets], rotation=45, ha="right", rotation_mode="anchor")
    axA.set_yticks(range(len(Mx)))
    axA.set_yticklabels([names.get(int(k), f"cluster {k}") for k in Mx.index])
    V5.heat_axes_off(axA)
    cb = V5.colourbar(fig, (hx + cell * len(cols_sets) + 0.12, t - cell * len(Mx), 0.08, cell * len(Mx)), cmap, norm,
                      [0, 0.3, 0.6], ["0", "0.3", "≥0.6"], "Members (fraction)")
    cb.ax.yaxis.set_label_position("right")
    cb.ax.yaxis.labelpad = 6
    V4.letter(fig, 0.02, H - 0.05, "A")
    nums["A"] = {"sets": [set_name(s_) for s_ in cols_sets], "clusters": [names.get(int(k)) for k in Mx.index],
                 "matrix": Mx.round(3).to_dict()}

    # B known biology recovered: share of a set's members in its best cluster vs shuffled clusters
    hB = 1.55
    bx = hx + cell * len(cols_sets) + 1.95
    axB = sfs.cond_axes(fig, bx, t - hB, 4, hB)
    data, cols = [], []
    groups = [("pathway", "pathways"), ("EC", "enzyme classes")]
    for kind, _n in groups:
        d = Sm[Sm["kind"] == kind]
        data += [d["random_mean"].to_numpy(), d["observed"].to_numpy()]
        cols += [GREY, PARA]
    axB.set_ylim(0, 1.25)
    sfs.cond_plot(axB, data, colors=cols, kind="box", rng=np.random.default_rng(0))
    for i, (_k, n) in enumerate(groups):
        V4.group_line(axB, 2 * i, 2 * i + 1, n, 0.06, rotation=45)
    axB.set_xticks([])
    axB.set_yticks([0, 0.5, 1.0])
    axB.set_ylabel("Members in best cluster\n(fraction)", labelpad=2)
    axB.legend(handles=[Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="shuffled (ref.)"),
                        Patch(color=PARA, alpha=sfs.ALPHA, lw=0, label="ParaScape")],
               loc="upper left", frameon=False, handlelength=0.6, handletextpad=0.3, borderaxespad=0.1,
               borderpad=0.1, labelspacing=0.3)
    nums["B"] = {k: {"sets": int((Sm["kind"] == k).sum()),
                     "median_observed": round(float(Sm[Sm["kind"] == k]["observed"].median()), 3),
                     "median_shuffled": round(float(Sm[Sm["kind"] == k]["random_mean"].median()), 3),
                     "above_shuffled_95": int(Sm[Sm["kind"] == k]["coherent"].sum())} for k, _ in groups}
    V4.letter(fig, bx - 0.62, H - 0.05, "B")

    # C new members per set: confident calls on unlabelled genes, by independent support
    t2 = t - max(cell * len(Mx), hB) - 1.85
    M = C[C["label"].isin(METAB_LABELS) & C["new_confident"]].copy()
    M["set"] = [("EC|" + str(v).replace("EC ", "")) if "EC" in l else f"pathway|{v}" for l, v in zip(M["label"], M["predicted"])]
    M = M[M["set"].isin(cols_sets)]
    strong = (M[[f"P {k}" for k in LINES if k != "structure"]] < 0.05).any(axis=1)
    M["status"] = np.where(M["finding"] & strong, "supported", np.where(M["finding"], "structure",
                           np.where(M["combined_P"].notna(), "tested", "untested")))
    STAT = ["supported", "structure", "tested", "untested"]
    T = M.groupby(["set", "status"]).size().unstack(fill_value=0).reindex(columns=STAT, fill_value=0)
    T = T.reindex([s_ for s_ in cols_sets if s_ in T.index])
    hC = 1.55
    axC = sfs.cond_axes(fig, 1.30, t2 - hC, len(T), hC)
    bot = np.zeros(len(T))
    scol = {"supported": NAVY, "structure": PARA, "tested": LBLUE, "untested": LIGHT}
    for st in STAT:
        axC.bar(range(len(T)), T[st], sfs.BAR_FRAC, bottom=bot, color=scol[st], alpha=sfs.ALPHA, lw=0)
        bot += T[st].to_numpy()
    axC.set_xticks(range(len(T)))
    axC.set_xticklabels([set_name(s_) for s_ in T.index], rotation=45, ha="right", rotation_mode="anchor")
    axC.set_ylabel("New members (genes)", labelpad=2)
    axC.set_ylim(0, max(bot.max() * 1.45, 5))
    axC.legend(handles=[Patch(color=scol[s], alpha=sfs.ALPHA, lw=0, label=n) for s, n in
                        (("supported", "independent support"), ("structure", "structure only"),
                                                     ("tested", "not supported"), ("untested", "no data"))],
               loc="upper left", frameon=False, handlelength=1.0, borderaxespad=0.1)
    V4.letter(fig, 0.02, t2 + 0.30, "C")
    nums["C"] = {set_name(s_): T.loc[s_].to_dict() for s_ in T.index}
    nums["C_supported_genes"] = M[M["finding"]][["gene_id", "predicted", "confidence", "q", "uncharacterised"]].to_dict("records")

    # ----------------------------------------------------------------------- D-G host-facing
    sD = 1.85
    dx = 1.30 + len(T) * sfs.SLOT_IN + 0.62
    axD = sfs.square_axes(fig, dx, t2 - sD, sD)
    blank_map(axD, X, xl, yl)
    niche = allc[allc["label"] == "hyperLOPIT niche"].set_index("gene_id")
    hand = []
    for comp, vals in SECRETORY.items():
        mi = [idx[g] for g in niche.index[niche["known"].isin(vals)] if g in idx]
        axD.scatter(X[mi, 0], X[mi, 1], s=4, color=SEC_COL[comp], alpha=sfs.ALPHA, lw=0, zorder=3)
        hand.append(Line2D([], [], ls="", marker="o", ms=4, color=SEC_COL[comp], alpha=sfs.ALPHA, label=comp))
    hc = C[(C["label"] == "host-facing (papers)") & C["new_confident"]]
    hi_ = [idx[g] for g in hc["gene_id"] if g in idx]
    axD.scatter(X[hi_, 0], X[hi_, 1], s=12, facecolor="none", edgecolor="black", lw=0.5, zorder=4)
    hand.append(Line2D([], [], ls="", marker="o", ms=4.5, markerfacecolor="none", markeredgecolor="black",
                       label="new host-facing call"))
    axD.legend(handles=hand, loc="lower left", frameon=False, handletextpad=0.2, labelspacing=0.15, borderaxespad=0.1,
               handlelength=0.8)
    V4.letter(fig, dx - 0.45, t2 + 0.30, "D")
    nums["D"] = {"new_host_facing_calls": int(len(hc)), "supported": int(hc["finding"].sum())}

    # E recovery of known host-facing proteins (out of fold) against random genes
    sE = 1.55
    ex = dx + sD + 0.55
    axE = sfs.square_axes(fig, ex, t2 - sE, sE)
    B = pd.read_csv(os.path.join(DATA, "binary_scores_host_facing_papers.csv"))
    B = B[B["known"].notna()]
    pos = (B["known"] == "host-facing").to_numpy()
    pr = IF.pr_curve(B["score"].to_numpy(float), pos)
    axE.plot(pr["recall"], pr["precision"], color=PARA, lw=sfs.DATA_LW, alpha=0.9)
    axE.plot([0, 1], [pos.mean(), pos.mean()], color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
    axE.set_xlim(0, 1)
    axE.set_ylim(0, 1.02)
    for f in (axE.set_xticks, axE.set_yticks):
        f([0, 0.5, 1])
    axE.set_xticklabels(["0", "0.5", "1"])
    axE.set_yticklabels(["0", "0.5", "1"])
    axE.set_xlabel("Recall", labelpad=2)
    axE.set_ylabel("Precision", labelpad=2)
    axE.legend(handles=[Line2D([], [], color=PARA, lw=1.2, label="ParaScape"),
                        Line2D([], [], color=GREY, lw=1.2, alpha=sfs.ALPHA, label="random (ref.)")],
               loc="upper right", frameon=False, handlelength=1.2, borderaxespad=0.1)
    from sklearn.metrics import average_precision_score
    nums["E"] = {"known": int(len(B)), "host_facing": int(pos.sum()), "chance": round(float(pos.mean()), 3),
                 "average_precision": round(float(average_precision_score(pos, B["score"])), 3)}
    V4.letter(fig, ex - 0.55, t2 + 0.30, "E")

    # F independent evidence for the new host-facing calls; known host-facing = positive control
    t3 = t2 - max(sD + 0.45, hC + 1.45) - 0.30
    R = pd.read_csv(os.path.join(DATA, "host_evidence_rates.csv"))
    flags = ["signal peptide", "TEXEL motif", "PVM proximity", "host response"]
    flags = [f for f in flags if f in set(R["flag"])]
    grp = [("random genes", GREY), ("known host-facing", NAVY), ("new candidates", PARA)]
    hF = 1.55
    axF = sfs.cond_axes(fig, 0.60, t3 - hF, 3 * len(flags), hF)
    for i, f in enumerate(flags):
        for j, (g, col) in enumerate(grp):
            r = R[(R["flag"] == f) & (R["group"] == g)].iloc[0]
            x = 3 * i + j
            if r["measured"] == 0:
                axF.text(x, 3, "n/m", ha="center", va="bottom", fontsize=sfs.SMALL_PT, color=GREY, rotation=90)
                continue
            axF.bar(x, 100 * r["share"], sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
            axF.plot([x, x], [100 * r["lo"], 100 * r["hi"]], color="black", lw=0.6)
        V4.group_line(axF, 3 * i, 3 * i + 2, f, 0.06, rotation=45)
    axF.set_ylim(0, 100)
    axF.set_xticks([])
    axF.set_ylabel("Genes (%)", labelpad=2)
    axF.legend(handles=[Patch(color=c, alpha=sfs.ALPHA, lw=0, label=g + (" (ref.)" if g == "random genes" else ""))
                        for g, c in grp], loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, handlelength=1.0,
               borderaxespad=0)
    nums["F"] = R.round(3).to_dict("records")
    V4.letter(fig, 0.02, t3 + 0.30, "F")

    # G new host-facing calls by predicted compartment, split by how many host lines support them
    Hh = pd.read_csv(os.path.join(DATA, "host_evidence.csv")).set_index("gene_id")
    comp = niche.reindex(hc["gene_id"])
    pred = comp["predicted"].astype(str).str.replace(r"\s+\d+$", "", regex=True)
    pred = pred.where(pred.isin(list(SECRETORY)), "other")
    ev = Hh.reindex(hc["gene_id"])
    nlines = (ev["signal_peptide"].astype(bool).astype(int) + ev["texel"].astype(bool).astype(int)
              + (ev["pvm_proximity"] > 0).astype(int) + (ev["host_response_padj"] < 0.05).astype(int)
              + ev["host_ip_partners"].astype(bool).astype(int)).to_numpy()
    cats = ["0", "1", "2+"]
    lab = np.where(nlines >= 2, "2+", nlines.astype(str))
    order = list(SECRETORY) + ["other"]
    Tg = pd.crosstab(pred.to_numpy(), lab).reindex(index=order, columns=cats, fill_value=0)
    gx = 0.60 + 3 * len(flags) * sfs.SLOT_IN + 2.05
    axG = sfs.cond_axes(fig, gx, t3 - hF, len(order), hF)
    bot = np.zeros(len(order))
    gcol = {"0": LIGHT, "1": LBLUE, "2+": PARA}
    for c in cats:
        axG.bar(range(len(order)), Tg[c], sfs.BAR_FRAC, bottom=bot, color=gcol[c], alpha=sfs.ALPHA, lw=0)
        bot += Tg[c].to_numpy()
    axG.set_xticks(range(len(order)))
    axG.set_xticklabels(order, rotation=45, ha="right", rotation_mode="anchor")
    axG.set_ylabel("New host-facing calls\n(genes)", labelpad=2)
    axG.set_ylim(0, bot.max() * 1.10)
    axG.legend(handles=[Patch(color=gcol[c], alpha=sfs.ALPHA, lw=0, label={"0": "none", "1": "1 line", "2+": "2+ lines"}[c]) for c in cats[::-1]],
               loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, handlelength=1.0, borderaxespad=0)
    V4.letter(fig, gx - 0.62, t3 + 0.30, "G")
    nums["G"] = Tg.to_dict()
    return fig


def tables(S):
    """Supplementary tables: the candidate lists behind figures 3 and 4."""
    C = pd.read_csv(os.path.join(DATA, "confident_calls_scored.csv"), low_memory=False)
    keep = ["gene_id", "gene_name", "product", "label", "predicted", "confidence", "cluster", "uncharacterised",
            "lines_supporting", "combined_P", "q", "q_shuffled"] + [f"P {k}" for k in LINES] + \
        [f"{a} {k}" for k in ("crosslinks", "co-purification", "structure") for a in ("observed", "partners")] + \
        [f"hit {k}" for k in ("crosslinks", "co-purification", "structure")] + \
        ["pf_orthologues", "pf_product", "pf_location", "share Plasmodium location", "background Plasmodium location",
         "words Plasmodium name"]
    F = C[C["finding"]].sort_values(["combined_P", "confidence"], ascending=[True, False])[keep]
    F.assign(shown_in_panel=F["gene_id"].map(dict(zip(S["gene_id"], "FGHI")))).to_csv(
        os.path.join(OUT, "supp_table_S5_new_findings.csv"), index=False)
    M = C[C["label"].isin(METAB_LABELS) & C["new_confident"]].sort_values(["finding", "combined_P"], ascending=[False, True])
    M[keep + ["finding"]].to_csv(os.path.join(OUT, "supp_table_S6_metabolic_new_members.csv"), index=False)
    H = pd.read_csv(os.path.join(DATA, "host_evidence.csv")).set_index("gene_id")
    hc = C[(C["label"] == "host-facing (papers)") & C["new_confident"]].set_index("gene_id")
    allc = pd.read_csv(os.path.join(DATA, "all_calls.csv.gz"), low_memory=False)
    niche = allc[allc["label"] == "hyperLOPIT niche"].set_index("gene_id")
    out = hc[[c for c in keep if c != "gene_id"] + ["finding"]].join(
        H[["signal_peptide", "texel", "pvm_proximity", "host_response_padj", "host_ip_partners", "pf_exported"]]).join(
        niche[["predicted", "confidence"]].rename(columns={"predicted": "predicted_compartment",
                                                           "confidence": "compartment_confidence"}))
    out.sort_values(["finding", "confidence"], ascending=[False, False]).reset_index().to_csv(
        os.path.join(OUT, "supp_table_S7_host_facing_candidates.csv"), index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    V4.style()
    allnums = {}
    S = None
    for name, fn in (("fig3", figure3), ("fig4", figure4)):
        nums = {}
        res = fn(nums)
        fig = res
        if isinstance(res, tuple):
            fig, S = res
            S.to_csv(os.path.join(DATA, "showcase.csv"), index=False)
        probs = sfs.check_figure(fig)
        print(name, "check_figure:", probs if probs else "clean")
        for ext in ("png", "svg", "pdf"):
            fig.savefig(os.path.join(args.out, f"{name}.{ext}"), dpi=300)
        plt.close(fig)
        allnums[name] = nums
    if args.out == OUT:
        tables(S)
    json.dump(allnums, open(os.path.join(args.out, "numbers_v15.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
