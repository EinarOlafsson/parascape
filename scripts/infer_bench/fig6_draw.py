"""Paper figure 6: pathways expanded genome-wide and tracked across conditions (Einar, 2026-12-02).

Plots only: every number comes from fig6_compute.py (parascape.pathway_atlas) in --data.

    python fig6_draw.py --data DIR --out DIR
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
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

from parascape import pathway_atlas as PA  # noqa: E402

SHORT = PA.PATHWAYS
GREY = sfs.CONTROL
VERDICT = [("validated", "added, annotated (exp.)", sfs.TEAL), ("supported", "added, annotated (pred.)", sfs.LIGHTBLUE),
           ("new", "added, new", sfs.BLUE), ("likely wrong", "added, conflict", sfs.MAGENTA)]
#: heatmap rows: (short label, full label for the legend, study, condition pattern, group)
ROWS = [
    ("ATQ", "atovaquone, main effect in a 5-drug factorial design", "PRJEB95133", "^atovaquone$", "drug"),
    ("OLI", "oligomycin, main effect (same design)", "PRJEB95133", "^oligomycin$", "drug"),
    ("BDQ", "bedaquiline", "PRJNA951079", "^BDQ$", "drug"),
    ("TCS", "triclosan, main effect (same design)", "PRJEB95133", "^triclosan$", "drug"),
    ("PYR", "pyrimethamine, main effect (same design)", "PRJEB95133", "^pyrimethamine$", "drug"),
    ("MON", "monensin, main effect (same design)", "PRJEB95133", "^monensin$", "drug"),
    ("TartE", "tartrolon E, 20 ng/ml, 4-12 h", "GSE140197", "20ng", "drug"),
    ("HDACi", "HDAC inhibitor MC1742", "GSE175919", "MC1742", "drug"),
    ("PIC", "piceatannol", "PRJNA1252425", "^PIC$", "drug"),
    ("DTX", "docetaxel", "PRJNA1282873", "^D\\d$", "drug"),
    ("DNT", "dinitolmide", "PRJNA866912", "TgDNT", "drug"),
    ("DFO", "deferoxamine (iron limitation)", "PRJEB83013", "^DFO$", "drug"),
    ("ActD", "actinomycin D, 3-5 h", "PRJEB83011", "^ActD_\\dh$", "drug"),
    ("arsenite", "sodium arsenite (oxidative stress)", "GSE158231", "treated", "drug"),
    ("brady 48h", "bradyzoites (48 h alkaline pH) vs tachyzoites", "GSE132248", "bradyzoite", "stage"),
    ("pH8.2", "alkaline pH 8.2, Pru parental", "PRJNA819218", "^Pru_\\d_pH8.2$", "stage"),
    ("pH8.2 Δbfd1", "alkaline pH 8.2, Pru Δbfd1", "PRJNA819218", "bfd1_\\d_pH8.2$", "stage"),
    ("stress WT", "alkaline stress, wild type (24-72 h)", "GSE132238", "^WT_stress", "stage"),
    ("pH8.2 48h", "alkaline pH 8.2, 48 h (ME49)", "GSE208647", "pH8.2", "stage"),
    ("FBXL2 kd", "F-box protein L2 knockdown (apicoplast function)", "PRJNA1111515", "tATC", "gene"),
    ("ALG11 kd", "ALG11 knockdown", "GSE314937", "iALG11_ATc", "gene"),
    ("GRA1 depl.", "GRA1 depletion (nutrient salvage)", "GSE280122", "\\+Rapa", "gene"),
    ("AMPKγ KO", "AMPK gamma knockout", "PRJNA782309", "iKO", "gene"),
    ("6PGDH1 KO", "6-phosphogluconate dehydrogenase 1 knockout", "PRJNA884543", "6PGDH1", "gene"),
    ("PiT KO", "inorganic phosphate transporter knockout", "GSE145660", "^pit$", "gene"),
    ("CaM kd", "calmodulin knockdown", "GSE198001", "CaM", "gene"),
    ("Trx1 mut.", "thioredoxin 1 mutant", "PRJNA1008424", "Trx1", "gene"),
    ("RH vs ME49", "type I (RH) vs type II (ME49) tachyzoites", "GSE159515", "RH.Tz", "strain"),
]
GROUP_NAME = {"drug": "drugs", "stage": "stage", "gene": "genes", "strain": "strain"}
#: expected-perturbation bars (panel C, right): (short label, study, condition pattern, pathway)
EXPECTED = [("ATQ", "PRJEB95133", "^atovaquone$", "ETC / OXPHOS"), ("OLI", "PRJEB95133", "^oligomycin$", "ETC / OXPHOS"),
            ("BDQ", "PRJNA951079", "^BDQ$", "ETC / OXPHOS"),
            ("brady 48h", "GSE132248", "bradyzoite", "glycolysis"), ("pH8.2", "PRJNA819218", "^Pru_\\d_pH8.2$", "glycolysis"),
            ("stress WT", "GSE132238", "^WT_stress", "glycolysis"), ("AMPKγ KO", "PRJNA782309", "iKO", "glycolysis"),
            ("TCS", "PRJEB95133", "^triclosan$", "apicoplast FASII"), ("FBXL2 kd", "PRJNA1111515", "tATC", "apicoplast FASII")]
NET_LABEL = {"ETC / OXPHOS": "atovaquone", "glycolysis": "bradyzoites"}
#: held-out precision is shown only for pathways with at least this many held-out calls
MIN_CALLS = 5
ISOFORMS = {"TGME49_232350": "LDH1", "TGME49_291040": "LDH2", "TGME49_268850": "ENO2", "TGME49_268860": "ENO1"}


def div_cmap():
    return LinearSegmentedColormap.from_list("rw", ["#7A2E62", sfs.MAGENTA, "#FFFFFF", sfs.LIGHTBLUE, sfs.NAVY])


def load(d):
    r = lambda f, **k: pd.read_csv(os.path.join(d, f), **k)  # noqa: E731
    return {"members": r("members_main.csv"), "lso": r("members_lso.csv"), "prec": r("held_out_precision.csv"),
            "atlas": r("atlas.csv"), "table": r("contrast_table.csv", index_col=0), "track": r("tracking_lso.csv"),
            "null": r("tracking_lso_null.csv"), "resp": r("response_lso.csv"), "nodes": r("network_nodes.csv"),
            "edges": r("network_edges.csv"), "expected": r("expected_perturbations.csv"),
            "L": pd.read_parquet(os.path.join(d, "contrasts.parquet"))}


def cols_of(T, study, pat):
    return list(T.index[(T["study"] == study) & T["condition"].astype(str).str.contains(pat, regex=True)])


def draw(data, out):
    sfs.apply_style()
    D = load(data)
    T, A, E = D["table"], D["atlas"], D["members"]
    rng = np.random.default_rng(0)
    numbers = {}
    W, H = 7.85, 8.15
    fig = sfs.figure(W, H)
    paths = list(SHORT)
    bw = sfs.BAR_FRAC
    cmap = div_cmap()

    # ------------------------------------------------------------------ A: expansion per pathway
    hA, topA, xA = 1.2, H - 0.28, 0.55
    axA = sfs.cond_axes(fig, xA, topA - hA, len(paths), hA)
    known = E[E["status"] == "known"].groupby("pathway").size().reindex(paths, fill_value=0)
    add = E[E["status"] == "added"].groupby(["pathway", "verdict"]).size().unstack(fill_value=0).reindex(
        index=paths, fill_value=0)
    bottom = known.to_numpy().astype(float)
    axA.bar(range(len(paths)), bottom, bw, color=GREY, alpha=sfs.ALPHA, lw=0)
    for key, _lab, col in VERDICT:
        v = add[key].to_numpy() if key in add else np.zeros(len(paths))
        axA.bar(range(len(paths)), v, bw, bottom=bottom, color=col, alpha=sfs.ALPHA, lw=0)
        bottom = bottom + v
    axA.set_ylim(0, 1.06 * bottom.max())
    axA.set_xticks(range(len(paths)))
    axA.set_xticklabels([SHORT[p] for p in paths], rotation=90)
    axA.set_ylabel("Genes", labelpad=2)
    sfs.panel_letter(fig, axA, "A")
    numbers["expansion"] = {p: {"known": int(known[p]), **{k: int(add.loc[p, k]) if k in add else 0
                                                           for k, _l, _c in VERDICT}} for p in paths}
    # held-out precision on a second axis, where there are enough held-out calls (a line, not a marker)
    P = D["prec"][D["prec"]["threshold"] == PA.MIN_CONFIDENCE].set_index("pathway").reindex(paths)
    axQ = axA.twinx()
    axQ.set_ylim(0, 100)
    axQ.set_xlim(*axA.get_xlim())
    axQ.set_ylabel("Held-out precision (%)", labelpad=2, color=sfs.NAVY)
    axQ.tick_params(axis="y", colors=sfs.NAVY)
    axQ.spines["right"].set_color(sfs.NAVY)
    for j, p in enumerate(paths):
        v = P.loc[p, "precision"]
        if np.isfinite(v) and P.loc[p, "calls"] >= MIN_CALLS:
            axQ.plot([j - 0.46, j + 0.46], [100 * v] * 2, color=sfs.NAVY, lw=2.0, alpha=sfs.ALPHA,
                     solid_capstyle="butt", zorder=5)
    numbers["held_out_precision_at_0.5"] = P[["calls", "correct", "precision", "recall", "known"]].to_dict("index")
    legA = [Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="known")] + \
           [Patch(color=c, alpha=sfs.ALPHA, lw=0, label=lab) for _k, lab, c in VERDICT] + \
           [Line2D([], [], color=sfs.NAVY, lw=2.0, alpha=sfs.ALPHA, label="held-out precision")]
    fig.legend(handles=legA, loc="upper left", bbox_to_anchor=((xA + len(paths) * sfs.SLOT_IN + 0.62) / W,
                                                               topA / H + 0.005),
               frameon=False, fontsize=sfs.SMALL_PT, handlelength=1.0, labelspacing=0.3,
               title="Members", title_fontsize=sfs.SMALL_PT, alignment="left")

    # ------------------------------------------------------------------ B: condition x pathway atlas
    Zk = A[A["set"] == "known"].pivot(index="contrast", columns="pathway", values="z")
    Za = A[A["set"] == "added"].pivot(index="contrast", columns="pathway", values="z")
    addcols = [p for p in paths if p in Za.columns and A[(A["set"] == "added") & (A["pathway"] == p)]["genes"].max() >= 5]
    columns = []
    for p in paths:
        columns.append((p, "known"))
        if p in addcols:
            columns.append((p, "added"))
    rows, rowinfo = [], []
    for short, full, study, pat, grp in ROWS:
        cs = cols_of(T, study, pat)
        if not cs:
            continue
        rows.append([np.nanmean((Zk if s == "known" else Za).reindex(cs)[p].to_numpy()) for p, s in columns])
        rowinfo.append((short, full, study, grp, len(cs), cs))
    M = np.array(rows)
    cell = 0.152
    nr, nc = M.shape
    topB = topA - hA - 1.55
    xB = 1.12
    axB = sfs.heatmap_axes(fig, xB, topB - nr * cell, nc, nr, cell_in=cell)
    lim = 6.0
    im = axB.imshow(np.clip(M, -lim, lim), cmap=cmap, norm=TwoSlopeNorm(0, -lim, lim), aspect="auto",
                    interpolation="nearest", alpha=sfs.ALPHA)
    exp = D["expected"]
    for i, r in enumerate(rowinfo):
        hit = set(exp[exp["contrast"].isin(r[5])]["pathway"])
        for j, (p, _s) in enumerate(columns):
            if p in hit:
                axB.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="black", lw=0.8))
    axB.set_xlim(-0.5, nc - 0.5)
    axB.set_ylim(nr - 0.5, -0.5)
    axB.set_xticks(range(nc))
    axB.set_xticklabels([SHORT[p] + (" +" if s == "added" else "") for p, s in columns], rotation=90)
    axB.xaxis.tick_top()
    axB.set_yticks(range(nr))
    axB.set_yticklabels([r[0] for r in rowinfo])
    for sp in axB.spines.values():
        sp.set_visible(False)
    axB.tick_params(length=0)
    import matplotlib.transforms as mtr
    tr = mtr.blended_transform_factory(axB.transAxes, axB.transData)
    xg = -0.80 / (nc * cell)
    groups = [r[3] for r in rowinfo]
    gstart = 0
    for k in range(1, nr + 1):
        if k == nr or groups[k] != groups[gstart]:
            y0, y1 = gstart - 0.4, k - 1 + 0.4
            axB.plot([xg, xg], [y0, y1], color="black", lw=0.6, clip_on=False, transform=tr)
            axB.text(xg - 0.02, (y0 + y1) / 2, GROUP_NAME[groups[gstart]], rotation=90, ha="right", va="center",
                     fontsize=sfs.SMALL_PT, clip_on=False, transform=tr)
            if k < nr:
                axB.axhline(k - 0.5, color="white", lw=1.5)
            gstart = k
    sfs.panel_letter(fig, axB, "B", dx_in=1.1, dy_in=0.95)
    cax = fig.add_axes(sfs._rect(fig, xB, topB - nr * cell - 0.30, nc * cell, 0.08))
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-6, 0, 6])
    cb.ax.set_xticklabels(["≤−6", "0", "≥6"])
    cb.set_label("Pathway score (z)", labelpad=2)
    cb.outline.set_linewidth(0.4)
    numbers["atlas_rows"] = [{"short": r[0], "full": r[1], "study": r[2], "group": r[3], "contrasts": r[4]}
                             for r in rowinfo]
    numbers["atlas_columns"] = [f"{p} ({s})" for p, s in columns]
    numbers["atlas_matrix"] = np.round(M, 3).tolist()
    spec = []
    for short, study, pat, p in EXPECTED:
        z = Zk.reindex(cols_of(T, study, pat))[paths].mean(axis=0)
        spec.append({"perturbation": short, "pathway": p, "z": float(z[p]),
                     "rank_by_abs_z": int((z.abs() > abs(z[p])).sum() + 1), "of": len(paths)})
    numbers["expected_specificity_known"] = spec

    # ------------------------------------------------------------------ C: validation
    R = D["resp"]
    xE = xB + nc * cell + 0.62
    hE = 1.25
    topE = topB + 0.68
    nE = 2 * len(EXPECTED)
    axE = sfs.cond_axes(fig, xE, topE - hE, nE, hE)
    ylo, yhi = -6, 9
    axE.set_ylim(ylo, yhi)
    axE.axhline(0, color="black", lw=0.4, zorder=0)
    for yv in (-1.96, 1.96):
        axE.axhline(yv, **sfs.REFLINE, zorder=0)
    resp = []
    for i, (short, study, pat, p) in enumerate(EXPECTED):
        cs = cols_of(T, study, pat)
        r = R[(R["pathway"] == p) & R["contrast"].isin(cs)]
        kz = Zk.reindex(cs)[p].to_numpy()
        az = r["added_z"].to_numpy()
        for k, (v, col) in enumerate(((kz, GREY), (az, sfs.BLUE))):
            x = 2 * i + k
            v = v[np.isfinite(v)]
            if len(v):
                axE.bar(x, np.clip(v.mean(), ylo, yhi), bw, color=col, alpha=sfs.ALPHA, lw=0)
                axE.scatter(x + rng.uniform(-0.12, 0.12, len(v)), np.clip(v, ylo + 0.3, yhi - 0.3), s=sfs.POINT_S,
                            color="black", alpha=sfs.ALPHA, lw=0, zorder=4)
        resp.append({"perturbation": short, "pathway": p, "contrasts": len(cs),
                     "known_z_mean": float(np.nanmean(kz)) if np.isfinite(kz).any() else None,
                     "added_z_mean": float(np.nanmean(az)) if np.isfinite(az).any() else None,
                     "agreement": r["agreement"].tolist()})
    axE.set_xticks([2 * i + 0.5 for i in range(len(EXPECTED))])
    axE.set_xticklabels([e[0] for e in EXPECTED], rotation=90)
    axE.set_ylabel("Pathway score (z)", labelpad=2)
    gs = 0
    for k in range(1, len(EXPECTED) + 1):
        if k == len(EXPECTED) or EXPECTED[k][3] != EXPECTED[gs][3]:
            import matplotlib.transforms as mtr2
            tb = mtr2.blended_transform_factory(axE.transData, axE.transAxes)
            axE.text((2 * gs + 2 * k - 1) / 2, 1.03, SHORT[EXPECTED[gs][3]], transform=tb, ha="center", va="bottom",
                     fontsize=sfs.FONT_PT)
            if k < len(EXPECTED):
                axE.axvline(2 * k - 0.5, color="#E0E0E0", lw=0.5, zorder=0)
            gs = k
    sfs.panel_letter(fig, axE, "C", dy_in=0.28)
    legE = [Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="known"),
            Patch(color=sfs.BLUE, alpha=sfs.ALPHA, lw=0, label="added"),
            Line2D([], [], **sfs.REFLINE, label="|z| = 1.96")]
    axE.legend(handles=legE, loc="upper right", frameon=False, fontsize=sfs.SMALL_PT, handlelength=1.2,
               borderaxespad=0.2, ncol=3, columnspacing=0.8)
    numbers["expected_response"] = resp
    # tracking across all contrasts, against random genes
    trk = D["track"].set_index("pathway")
    tp = [p for p in paths if p in trk.index and np.isfinite(trk.loc[p, "rho"])]
    size = 1.45
    hC = size
    topC = topE - hE - 1.02
    axC = sfs.cond_axes(fig, xE, topC - hC, len(tp), hC)
    nul = D["null"]
    axC.set_ylim(-0.6, 1.75)
    sfs.cond_plot(axC, [nul.loc[nul["pathway"] == p, "rho"].to_numpy() for p in tp], colors=[GREY] * len(tp),
                  kind="violin", points=False, rng=rng)
    for j, p in enumerate(tp):
        axC.plot([j - bw / 2, j + bw / 2], [trk.loc[p, "rho"]] * 2, color=sfs.BLUE, lw=2.0, solid_capstyle="butt",
                 zorder=5)
    axC.axhline(0, **sfs.REFLINE, zorder=0)
    axC.set_xticks(range(len(tp)))
    axC.set_xticklabels([SHORT[p] for p in tp], rotation=90)
    axC.set_ylabel("Spearman (ρ)", labelpad=2)
    axC.set_yticks([-0.5, 0, 0.5, 1.0])
    sfs.panel_letter(fig, axC, "D")
    legC = [Line2D([], [], color=sfs.BLUE, lw=2.0, label="added"),
            Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="random (ref.)")]
    axC.legend(handles=legC, loc="upper left", frameon=False, fontsize=sfs.SMALL_PT, handlelength=0.8,
               borderaxespad=0.15, ncol=1, labelspacing=0.2)
    numbers["tracking_lso"] = D["track"].drop(columns=[c for c in D["track"].columns if c.startswith("added_fold")]
                                              ).to_dict("records")

    # ------------------------------------------------------------------ D: pathway networks
    import networkx as nx
    Nn, Ne = D["nodes"], D["edges"]
    xD = xE + len(tp) * sfs.SLOT_IN + 0.22
    vlim = 0.5
    nets = list(pd.unique(Nn["network"]))
    for k, net in enumerate(nets):
        nd = Nn[Nn["network"] == net].reset_index(drop=True)
        ed = Ne[Ne["network"] == net]
        G = nx.Graph()
        G.add_edges_from(zip(ed["a"], ed["b"]))
        shown = nd[nd["gene_id"].isin(G.nodes) & nd["lfc"].notna()]
        G = G.subgraph(shown["gene_id"]).copy()
        pos = nx.spring_layout(G, seed=1, k=1.0 / np.sqrt(max(len(G), 1)), iterations=300)
        ax = sfs.free_axes(fig, xD + k * (size + 0.1), topC - size, size, size, kind="other")
        for a, b in G.edges:
            ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], color="#C8C8C8", lw=0.35, zorder=1)
        for status, marker, s_ in (("known", "o", 10), ("added", "o", 13)):
            sub = shown[shown["status"] == status]
            if not len(sub):
                continue
            xy = np.array([pos[g] for g in sub["gene_id"]])
            ax.scatter(xy[:, 0], xy[:, 1], c=np.clip(sub["lfc"], -vlim, vlim), cmap=cmap,
                       norm=TwoSlopeNorm(0, -vlim, vlim), s=s_, marker=marker,
                       edgecolors="black" if status == "added" else "none", linewidths=0.6, alpha=0.85,
                       zorder=4 if status == "added" else 3)
        if net == "glycolysis":
            numbers["isoform_lfc_brady"] = {lab: float(nd.set_index("gene_id")["lfc"].get(g, np.nan))
                                            for g, lab in ISOFORMS.items()}
        xs = np.array(list(pos.values()))
        span = xs.max(axis=0) - xs.min(axis=0)
        c0 = xs.min(axis=0) + span / 2
        half = 0.62 * span.max()
        ax.set_xlim(c0[0] - half, c0[0] + half)
        ax.set_ylim(c0[1] - half, c0[1] + half)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_linewidth(0.4)
            sp.set_color("#B4B4B4")
        ax.set_title(f"{SHORT[net]}: {NET_LABEL[net]}", fontsize=sfs.FONT_PT, pad=2)
        if k == 0:
            sfs.panel_letter(fig, ax, "E", dx_in=0.15)
        numbers.setdefault("networks", {})[net] = {
            "genes_in_set": int(len(nd)), "genes_shown": int(len(shown)),
            "added_shown": int((shown["status"] == "added").sum()), "fold": int(nd["fold"].iloc[0]),
            "perturbation": nd["perturbation"].iloc[0], "contrasts": int(nd["contrasts"].iloc[0]),
            "edges_shown": int(G.number_of_edges()),
            "median_lfc_known": float(shown.loc[shown["status"] == "known", "lfc"].median()),
            "median_lfc_added": float(shown.loc[shown["status"] == "added", "lfc"].median())}
    cax = fig.add_axes(sfs._rect(fig, xD, topC - size - 0.30, 1.1, 0.08))
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=TwoSlopeNorm(0, -vlim, vlim))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", ticks=[-0.5, 0, 0.5])
    cb.ax.set_xticklabels(["≤−0.5", "0", "≥0.5"])
    cb.set_label("log2 fold change", labelpad=2)
    cb.outline.set_linewidth(0.4)
    legD = [Line2D([], [], marker="o", ls="", color=GREY, markersize=3.5, markeredgecolor="none", label="known"),
            Line2D([], [], marker="o", ls="", color=GREY, markeredgecolor="black", markersize=3.8, label="added")]
    fig.legend(handles=legD, loc="upper left", bbox_to_anchor=((xD - 0.05) / W, (topC - size - 0.78) / H),
               frameon=False, fontsize=sfs.SMALL_PT, handlelength=0.8, ncol=2, labelspacing=0.2, columnspacing=0.8)

    # glycolysis isoform switch in bradyzoites (the defining contrasts of the glycolysis network)
    cs = cols_of(T, "GSE132248", "bradyzoite")
    iso = list(ISOFORMS)
    xI = xD + 2 * size + 0.1 - len(iso) * sfs.SLOT_IN
    hI = 0.8
    axI = sfs.cond_axes(fig, xI, topC - size - 0.22 - hI, len(iso), hI)
    vals = [D["L"].loc[g, cs].to_numpy(float) if g in D["L"].index else np.array([]) for g in iso]
    axI.set_ylim(-3, 12)
    axI.set_yticks([0, 5, 10])
    axI.axhline(0, color="black", lw=0.4, zorder=0)
    for j, v in enumerate(vals):
        axI.bar(j, np.nanmean(v), bw, color=sfs.NAVY if np.nanmean(v) > 0 else sfs.MAGENTA, alpha=sfs.ALPHA, lw=0)
        axI.scatter(j + rng.uniform(-0.12, 0.12, len(v)), v, s=sfs.POINT_S, color="black", alpha=sfs.ALPHA, lw=0,
                    zorder=4)
    axI.set_xticks(range(len(iso)))
    axI.set_xticklabels([ISOFORMS[g] for g in iso], rotation=90)
    axI.set_ylabel("log2 fold change", labelpad=2)
    sfs.panel_letter(fig, axI, "F")
    numbers["isoform_switch_GSE132248"] = {ISOFORMS[g]: [float(x) for x in v] for g, v in zip(iso, vals)}

    probs = sfs.check_figure(fig)
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(out, f"fig6_v3.{ext}"), dpi=300)
    json.dump(numbers, open(os.path.join(out, "fig6_v3_numbers.json"), "w"), indent=1, default=float)
    json.dump(probs, open(os.path.join(out, "fig6_v3_check.json"), "w"), indent=1, default=str)
    print("check_figure:", probs if probs else "no problems")
    return numbers


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    draw(args.data, args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
