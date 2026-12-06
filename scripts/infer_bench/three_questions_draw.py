"""Three figures, one question each: life-cycle stage, strain type, organism (Einar, 2026-12-03).

Plots only. Every number comes from `three_questions.py` (which is a thin caller of `parascape.distinguishing`
and `parascape.confounders`); nothing is computed here beyond reading, sorting and counting those tables.

    python -I three_questions_draw.py --data DIR --out DIR --figure stage|strain|organism|all
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")
import spacr_figstyle as sfs  # noqa: E402
sys.path.insert(0, HERE)
import fig_house_v18 as HS  # noqa: E402  (the shared round-7 helpers: letter, ticks, tilt, legend, violins)
sys.path.insert(0, ROOT)
from parascape import distinguishing as DG  # noqa: E402
from parascape import figstyle as FS  # noqa: E402  (the shared circle-heatmap helper)

#: settled for every circle heatmap in the paper (2026-12-03): area on a log scale, full opacity
CIRCLE_AREA, CIRCLE_ALPHA = "log", 1.0
MM = 1 / 25.4
A4_LIVE = 180 * MM
UP_B, UP_A, GREY = sfs.BLUE, sfs.MAGENTA, sfs.CONTROL
IDENTITY = os.path.join(ROOT, "parascape", "data", "toxodb_identity.tsv")
NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
#: short names for long labels; the full name goes in the legend and the data CSV
SHORT = {"apical_secretory": "apical sec.", "pellicle_PM_IMC": "pellicle", "ribosome_RNP": "ribosome", "golgi_secretory_vesicular": "Golgi ves.",
         "Toxoplasmosis (tgo05145)": "toxoplasm.", "Motor proteins (tgo04814)": "motor", "PVM": "PV mem.",
         "host nucleus": "host nucl.", "mitochondrion - soluble": "mito. sol.", "nucleus - chromatin": "chromatin",
         "nucleus - non-chromatin": "nucleus", "mitochondrion - membranes": "mito. mem.",
         "dense granules": "dense gr.", "micronemes": "micron.", "rhoptries": "rhoptries",
         "tubulin cytoskeleton": "tubulin", "cytoplasmic ribosome": "ribosome", "CCT chaperonin": "CCT",
         "glideosome / motility": "glideosome", "moving junction / invasion": "invasion",
         "inner membrane complex": "IMC", "dense granule / PV": "dense gr.", "rhoptry effectors": "rhoptry",
         "surface antigens": "surface", "cytosol": "cytosol", "ER": "ER", "Golgi": "Golgi",
         "apicoplast": "apicoplast", "proteasome": "proteasome", "mitochondrion": "mito.",
         "ring": "ring", "trophozoite": "troph.", "schizont": "schizont", "gametocyte": "gameto.",
         "all P. falciparum": "all Pf", "unknown stage": "unknown"}


def short(x, n=10):
    x = SHORT.get(str(x), str(x).replace("_", " "))
    return x if len(x) <= n else x[: n - 1] + "."


def identity():
    T = pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    return T


def tilt(ax, labels, rotation=45, abbrev=False):
    """String x labels through the shared helper (`fig_house_v18.tilt`): tilted 45 degrees, abbreviated."""
    if rotation != 45:                      # one-character lineage labels read upright and need no tilt
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels([str(x) for x in labels], rotation=rotation)
        return list(labels)
    return HS.tilt(ax, labels, abbrev=abbrev)


def pad(ax, values, frac=0.10):
    """No data element touches the frame (round 5): the limits are padded past the data."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    lo, hi = float(v.min()), float(v.max())
    m = (hi - lo) * frac or 1.0
    ax.set_ylim(lo - m, hi + m)


def ticks(ax, axis="y", n=5, fmt="%g"):
    """Four or more tick numbers, through the shared helper (`fig_house_v18.ticks`).

    The limits are first rounded OUTWARD to values a reader would write, so the shared helper's even
    spacing lands on round numbers and the data still sits inside the frame."""
    lo, hi = ax.get_ylim() if axis == "y" else ax.get_xlim()
    v = plt.MaxNLocator(nbins=n - 1, min_n_ticks=4, steps=[1, 2, 2.5, 5, 10]).tick_values(lo, hi)
    lo2, hi2 = float(v[0]), float(v[-1])
    (ax.set_ylim if axis == "y" else ax.set_xlim)(lo2, hi2)
    return HS.ticks(ax, lo2, hi2, n=len(v), axis=axis, fmt=fmt)


def letters(fig, axes):
    """Panel letters through the shared helper: Open Sans SemiBold capitals, 10 pt, outside the axes."""
    W, H = fig.get_size_inches()
    for ax, L in axes:
        bb = ax.get_position()
        HS.letter(fig, bb.x0 * W - 0.42, bb.y1 * H + 0.30, L)


def stacked_counts(ax, groups: dict, order, colours, width=None):
    """Counts, never a 100 % stack: the height of a bar is how many genes it rests on (round 7)."""
    width = width or sfs.SLOT_IN / sfs.SLOT_IN * sfs.BAR_FRAC
    for i, (name, parts) in enumerate(groups.items()):
        bottom = 0.0
        for key, col in zip(order, colours):
            v = float(parts.get(key, 0))
            ax.bar(i, v, width, bottom=bottom, color=col, alpha=sfs.ALPHA, lw=sfs.LINE_PT,
                   edgecolor="black")
            bottom += v
    return list(groups)


def coloured_key(ax, entries, loc="upper left"):
    """A legend of coloured label text through the shared helper (`fig_house_v18.text_legend`)."""
    return HS.text_legend(ax, entries, loc=loc, labelspacing=0.25)


def bound(real_calls, chance_frame, column="called"):
    """The false discovery bound a shuffled-label control gives, through `fdr_audit.zero_null_bound`."""
    from parascape import fdr_audit as FA
    n = chance_frame[column].to_numpy(int)
    return FA.zero_null_bound(int(real_calls), draws=int(len(n)), null_calls=int(n.sum()))


def save(fig, stem, numbers, tables):
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".pdf")
    fig.savefig(stem + ".svg")
    json.dump(numbers, open(stem + "_numbers.json", "w"), indent=1, default=float)
    for name, T in tables.items():
        T.to_csv(f"{stem}_{name}.csv", index=False)
    report = sfs.check_figure(fig)
    json.dump(report, open(stem + "_check.json", "w"), indent=1, default=str)
    return report


# ==================================================================================== figure: stage
def circle_panel(fig, left, bottom, E, cols, cell=0.26, colname="class"):
    """A small label-enrichment matrix as circles: colour is the q value, area the genes behind it."""
    E = E.copy()
    E["term"] = [short(c, 12) for c in E[colname]]
    rows = list(dict.fromkeys(E["term"]))
    V = np.full((len(rows), len(cols)), np.nan)
    S = np.zeros((len(rows), len(cols)))
    for _, r in E.iterrows():
        j = 0 if r["direction"] == "A higher" else 1
        i = rows.index(r["term"])
        V[i, j] = -np.log10(max(float(r["q"]), 1e-300))
        S[i, j] = float(r["genes"])
    ax = FS.circle_heatmap_axes(fig, left, bottom, len(cols), len(rows), cell_in=cell)
    cmap = plt.get_cmap("YlGnBu")
    norm = plt.Normalize(0, float(np.nanmax(V)))
    scale = FS.circle_heatmap(ax, V, S, cmap, norm, cell_in=cell, area=CIRCLE_AREA, alpha=CIRCLE_ALPHA)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows)
    tilt(ax, cols)
    W, H = fig.get_size_inches()
    cax = fig.add_axes([(left + len(cols) * cell + 0.10) / W, bottom / H, 0.12 / W, len(rows) * cell / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label("$-$log$_{10}$ q", labelpad=12)
    cb.outline.set_linewidth(sfs.LINE_PT)
    FS.circle_size_key(fig.add_axes([(left + len(cols) * cell + 1.00) / W,
                                     (bottom + len(rows) * cell - 0.85) / H, 0.75 / W, 0.80 / H]),
                       scale, title="Genes")
    return ax, E


def draw_stage(data, out):
    d = os.path.join(data, "stage")
    T = DG.corrected(DG.read_table(os.path.join(d, "typeII.csv")))
    L = pd.read_csv(os.path.join(d, "literature.csv"))
    N = pd.read_csv(os.path.join(d, "called_genes.csv"), index_col=0)
    E = pd.read_csv(os.path.join(d, "enrichment.csv"))
    chance = pd.read_csv(os.path.join(d, "chance.csv"))
    counts = json.load(open(os.path.join(d, "counts.json")))
    nodes = pd.read_parquet(NODES, columns=["gene_id", "lopit_unified"])
    numbers, tables = {"study_counts": counts}, {}

    W, H = 7.60, 4.80
    fig = sfs.figure(W, H)
    axes = []

    # ---- A: the published markers, and whether they come out the published way
    L = L.sort_values("effect", ascending=False).reset_index(drop=True)
    axA = sfs.cond_axes(fig, 0.72, 3.20, len(L), 1.25)
    for i, r in L.iterrows():
        e = float(r["effect"])
        col = GREY if r["agreement"] != "agrees" else (UP_B if e > 0 else UP_A)
        axA.bar(i, e, sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=col)
    axA.axhline(0, color="black", lw=sfs.LINE_PT)
    axA.set_ylabel("log$_2$ fold change\n(bradyzoite / tachyzoite)", labelpad=2)
    tilt(axA, [short(x, 12) for x in L["name"]])
    pad(axA, L["effect"])
    ticks(axA)
    coloured_key(axA, [("higher in bradyzoites", UP_B), ("higher in tachyzoites", UP_A),
                       ("not called here (ref.)", GREY)], loc="upper right")
    axes.append((axA, "A"))
    tables["panelA_literature"] = L
    numbers["literature"] = L["agreement"].value_counts().to_dict()

    # ---- B: how many genes, how new they are, against chance and against the published counts
    piv = N.groupby(["call", "status"]).size().unstack(fill_value=0)
    order = ["in the literature", "annotated", "never studied"]
    cols3 = [sfs.NAVY, sfs.LIGHTBLUE, sfs.AMBER]
    pub = DG.STAGE_LITERATURE_SCALE["Waldman 2020 Cell, bradyzoite vs tachyzoite (ME49)"]
    axB = sfs.cond_axes(fig, 0.72, 1.05, 6, 1.25)
    for slot, side in ((0, "A higher"), (3, "B higher")):
        parts = piv.loc[side].to_dict() if side in piv.index else {}
        bottom = 0.0
        for key, col in zip(order, cols3):
            v = float(parts.get(key, 0))
            axB.bar(slot, v, sfs.BAR_FRAC, bottom=bottom, color=col, alpha=sfs.ALPHA,
                    lw=sfs.LINE_PT, edgecolor=col)
            bottom += v
    for slot, col in ((1, "called_a"), (4, "called_b")):
        axB.bar(slot, float(chance[col].mean()), sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA,
                lw=sfs.LINE_PT, edgecolor=GREY)
    axB.bar(2, pub[1], sfs.BAR_FRAC, color=UP_A, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=UP_A, hatch="///")
    axB.bar(5, pub[0], sfs.BAR_FRAC, color=UP_B, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=UP_B, hatch="///")
    axB.set_ylim(0, max(pub) * 1.18)
    for slot, col in ((1, "called_a"), (4, "called_b")):
        sfs.jitter_points(axB, slot, chance[col].to_numpy(float), "black")
    axB.set_ylabel("Genes", labelpad=2)
    tilt(axB, ["ParaScape", "chance", "published"] * 2)
    sfs.group_line(axB, 0, 2, "tachyzoite", y_axes=-0.62)
    sfs.group_line(axB, 3, 5, "bradyzoite", y_axes=-0.62)
    ticks(axB)
    coloured_key(axB, list(zip(["never studied", "annotated", "in the literature"], cols3[::-1])))
    axes.append((axB, "B"))
    obs = [int((T["call"] == "A higher").sum()), int((T["call"] == "B higher").sum())]
    tables["panelB_counts"] = pd.DataFrame({"side": ["tachyzoite"] * 3 + ["bradyzoite"] * 3,
                                            "source": ["ParaScape", "shuffled labels", "Waldman et al."] * 2,
                                            "genes": [obs[0], float(chance["called_a"].mean()), pub[1],
                                                      obs[1], float(chance["called_b"].mean()), pub[0]]})
    tables["panelB_novelty"] = piv.reset_index()
    numbers["false_discovery_bound"] = bound(obs[0] + obs[1], chance)
    numbers["called"] = {"tachyzoite higher": obs[0], "bradyzoite higher": obs[1],
                         "shuffled mean": float(chance["called"].mean()),
                         "shuffled max": int(chance["called"].max()), "shuffled runs": int(len(chance)),
                         "published (Waldman 2020)": {"bradyzoite higher": pub[0], "tachyzoite higher": pub[1]}}
    numbers["novelty"] = {k: {kk: int(vv) for kk, vv in piv.loc[k].items()} for k in piv.index}

    # ---- C: where in the cell the difference sits
    n = nodes.set_index("gene_id")["lopit_unified"].astype(str)
    niche = n.reindex(T.index)
    keep = [x for x in niche.value_counts().index if x not in ("nan", "None", "unknown")][:7]
    groupsC = [T["effect"].dropna().to_numpy()] + [
        T.loc[niche[niche == k].index, "effect"].dropna().to_numpy() for k in keep]
    namesC = ["all genes"] + [short(k) for k in keep]
    axC = sfs.cond_axes(fig, 2.70, 1.05, len(namesC), 1.25)
    pad(axC, np.concatenate([np.percentile(g, [3, 97]) for g in groupsC]), frac=0.12)
    HS.violins(axC, groupsC, [GREY] + [UP_B] * len(keep))
    axC.axhline(0, color="black", lw=sfs.LINE_PT)
    axC.set_ylabel("log$_2$ fold change\n(bradyzoite / tachyzoite)", labelpad=2)
    tilt(axC, namesC)
    ticks(axC)
    axes.append((axC, "C"))
    tables["panelC_niches"] = pd.DataFrame(
        [{"compartment": nm, "genes": len(g), "median": float(np.median(g))}
         for nm, g in zip(["all genes"] + list(keep), groupsC)])

    # ---- D: which known labels are enriched on each side
    # the top edge is fixed (where five rows put it) and extra rows grow downwards: grown upwards, a sixth
    # row put the panel letter into panel A's gene labels
    nD = len(dict.fromkeys(short(c, 12) for c in E["class"]))
    axD, Ed = circle_panel(fig, 5.15, 1.05 + 0.26 * (5 - nD), E, ["tachyzoite", "bradyzoite"])
    axes.append((axD, "D"))
    tables["panelD_enrichment"] = Ed

    letters(fig, axes)
    report = save(fig, os.path.join(out, "fig_stage_v3"), numbers, tables)
    return report, numbers


# =================================================================================== figure: strain
CONTRASTS = [("tachyzoite__I_vs_II", "I vs II", "type I", "type II"),
             ("tachyzoite_or_unknown__I_vs_III", "I vs III", "type I", "type III"),
             ("tachyzoite_or_unknown__II_vs_III", "II vs III", "type II", "type III")]


def draw_strain(data, out):
    d = os.path.join(data, "strain")
    counts = json.load(open(os.path.join(d, "counts.json")))
    N = pd.read_csv(os.path.join(d, "called_genes.csv"), index_col=0)
    E = pd.read_csv(os.path.join(d, "enrichment.csv"))
    U = pd.read_csv(os.path.join(d, "unit_values.csv"), index_col=0)
    lits = {}
    for stem, label, _a, _b in CONTRASTS:
        p = os.path.join(d, "literature.csv") if stem.endswith("I_vs_II") else os.path.join(
            d, f"literature_{stem}.csv")
        if os.path.exists(p):
            lits[label] = pd.read_csv(p)
    numbers, tables = {"study_counts": counts}, {}

    W, H = 8.20, 5.35
    fig = sfs.figure(W, H)
    axes = []

    # ---- A: the published lineage loci, in every contrast the data can carry
    names = [v[0] for v in DG.STRAIN_LITERATURE.values()]
    cols = [lab for _s, lab, _a, _b in CONTRASTS if lab in lits]
    V = np.full((len(names), len(cols)), np.nan)
    S = np.zeros((len(names), len(cols)))
    for j, lab in enumerate(cols):
        Lf = lits[lab].set_index("name")
        stem = [s for s, l, _a, _b in CONTRASTS if l == lab][0]
        support = min(counts[stem]["studies_a"], counts[stem]["studies_b"])
        for i, nm in enumerate(names):
            if nm in Lf.index and np.isfinite(Lf.loc[nm, "effect"]):
                V[i, j] = float(Lf.loc[nm, "effect"])
                S[i, j] = support
    lim = float(np.nanmax(np.abs(V)))
    cell = 0.26
    axA = FS.circle_heatmap_axes(fig, 1.05, 3.00, len(cols), len(names), cell_in=cell)
    cmapA, normA = sfs.diverging_cmap(), sfs.centred_norm(-lim, 0.0, lim)
    scaleA = FS.circle_heatmap(axA, V, S, cmapA, normA, cell_in=cell, area=CIRCLE_AREA, alpha=CIRCLE_ALPHA)
    axA.set_yticks(range(len(names)))
    axA.set_yticklabels(names)
    tilt(axA, cols)
    caxA = fig.add_axes([(1.05 + len(cols) * cell + 0.10) / W, 3.00 / H, 0.12 / W, len(names) * cell / H])
    cbA = fig.colorbar(plt.cm.ScalarMappable(norm=normA, cmap=cmapA), cax=caxA)
    cbA.set_label("log$_2$ fold change", labelpad=12)
    cbA.outline.set_linewidth(sfs.LINE_PT)
    FS.circle_size_key(fig.add_axes([(1.05 + len(cols) * cell + 1.00) / W, 4.05 / H, 0.70 / W, 0.70 / H]),
                       scaleA, title="Studies")
    axes.append((axA, "A"))
    tables["panelA_literature"] = pd.concat([v.assign(contrast=k) for k, v in lits.items()])

    # ---- B: ROP18 study by study, the locus the lineages are known to differ at
    rop18 = [g for g, v in DG.STRAIN_LITERATURE.items() if v[0] == "ROP18"][0]
    lin = ["type I", "type II", "type III"]
    groupsB = [U.loc[U["lineage"] == l, rop18].dropna().to_numpy() for l in lin]
    axB = sfs.cond_axes(fig, 4.15, 3.57, 3, 1.25)
    pad(axB, np.concatenate(groupsB), frac=0.12)
    # type III holds three studies; three values are points with their median, never a violin
    HS.violins(axB, [groupsB[0], groupsB[1], np.array([])], [sfs.NAVY, sfs.TEAL, sfs.AMBER])
    sfs.jitter_points(axB, 2, groupsB[2], sfs.AMBER)
    axB.plot([2 - sfs.BAR_FRAC / 2.6, 2 + sfs.BAR_FRAC / 2.6], [np.median(groupsB[2])] * 2,
             color="black", lw=sfs.LINE_PT, zorder=4, solid_capstyle="butt")
    axB.set_xlim(-0.5, 2.5)
    axB.set_ylabel("ROP18 level (log$_2$)", labelpad=2)
    tilt(axB, ["I", "II", "III"], rotation=0)
    ticks(axB)
    axes.append((axB, "B"))
    tables["panelB_rop18"] = pd.DataFrame([{"lineage": l, "value": float(v)}
                                           for l, g in zip(lin, groupsB) for v in g])
    numbers["ROP18_median"] = {l: (float(np.median(g)) if len(g) else None) for l, g in zip(lin, groupsB)}

    # ---- C: what the data can support -- studies per lineage, and calls against chance
    axC1 = sfs.cond_axes(fig, 5.35, 3.57, 3, 1.25)
    nstud = [counts["tachyzoite_or_unknown__I_vs_II"]["studies_a"],
             counts["tachyzoite_or_unknown__I_vs_II"]["studies_b"],
             counts["tachyzoite_or_unknown__I_vs_III"]["studies_b"]]
    for i, v in enumerate(nstud):
        axC1.bar(i, v, sfs.BAR_FRAC, color=sfs.NAVY, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=sfs.NAVY)
    tilt(axC1, ["I", "II", "III"], rotation=0)
    axC1.set_ylabel("Studies", labelpad=2)
    ticks(axC1)
    axes.append((axC1, "C"))

    chance = {t: pd.read_csv(os.path.join(d, f"chance_{t}.csv")) for t in ("typeII_size", "typeIII_size")
              if os.path.exists(os.path.join(d, f"chance_{t}.csv"))}
    axC2 = sfs.cond_axes(fig, 6.62, 3.57, 6, 1.25)   # 6.25 put its axis title inside panel C
    bars, labels, colours, nulls = [], [], [], {}
    for stem, label, _a, _b in CONTRASTS:
        c = counts.get(stem, {})
        bars.append(int(c.get("called_a", 0)) + int(c.get("called_b", 0)))
        labels.append(label.replace(" vs ", "/"))
        colours.append(sfs.NAVY)
        key = "typeII_size" if label == "I vs II" else "typeIII_size"
        ch = chance.get(key)
        bars.append(float(ch["called"].mean()) if ch is not None else 0.0)
        labels.append("chance")
        colours.append(GREY)
        nulls[len(bars) - 1] = key
    for i, (v, c) in enumerate(zip(bars, colours)):
        axC2.bar(i, v, sfs.BAR_FRAC, color=c, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=c)
    axC2.set_ylim(0, max(bars) * 1.15)
    for i, key in nulls.items():
        if key in chance:
            sfs.jitter_points(axC2, i, chance[key]["called"].to_numpy(float), "black")
    axC2.set_ylabel("Genes called", labelpad=2)
    tilt(axC2, labels)
    ticks(axC2)
    axes.append((axC2, "D"))
    tables["panelCD_power"] = pd.DataFrame({"bar": labels, "genes": bars})
    numbers["calls_vs_chance"] = {l: b for l, b in zip(labels, bars)}
    if "typeII_size" in chance:
        numbers["false_discovery_bound"] = bound(int(counts["tachyzoite__I_vs_II"]["called_a"])
                                                 + int(counts["tachyzoite__I_vs_II"]["called_b"]),
                                                 chance["typeII_size"])
    if "typeIII_size" in chance:
        numbers["false_discovery_bound_type_III"] = bound(
            max(int(counts["tachyzoite_or_unknown__I_vs_III"].get("called_a", 0))
                + int(counts["tachyzoite_or_unknown__I_vs_III"].get("called_b", 0)), 1),
            chance["typeIII_size"])
    numbers["studies_per_lineage"] = dict(zip(lin, nstud))

    # ---- E: how much of the type I / type II answer is new
    piv = N.groupby(["call", "status"]).size().unstack(fill_value=0)
    order = ["in the literature", "annotated", "never studied"]
    cols3 = [sfs.NAVY, sfs.LIGHTBLUE, sfs.AMBER]
    axE = sfs.cond_axes(fig, 0.95, 0.70, 2, 1.25)
    for slot, side in ((0, "A higher"), (1, "B higher")):
        parts = piv.loc[side].to_dict() if side in piv.index else {}
        bottom = 0.0
        for key, col in zip(order, cols3):
            v = float(parts.get(key, 0))
            axE.bar(slot, v, sfs.BAR_FRAC, bottom=bottom, color=col, alpha=sfs.ALPHA,
                    lw=sfs.LINE_PT, edgecolor=col)
            bottom += v
    tilt(axE, ["I", "II"], rotation=0)
    axE.set_ylabel("Genes", labelpad=2)
    ticks(axE)
    HS.legend_line(fig, 0.95, 0.05, list(zip(cols3[::-1], ["never studied", "annotated", "in the literature"])))
    axes.append((axE, "E"))
    tables["panelE_novelty"] = piv.reset_index()
    numbers["novelty"] = {k: {kk: int(vv) for kk, vv in piv.loc[k].items()} for k in piv.index}

    # ---- F: whether the stage filter changes the type I / type II answer
    FSen = pd.read_csv(os.path.join(d, "filter_sensitivity.csv"), index_col=0)
    sup = FSen["support"].value_counts()
    axF = sfs.cond_axes(fig, 2.20, 0.70, 2, 1.25)
    keysF, colsF = ["every stratum", "some strata"], [sfs.BLUE, sfs.AMBER]
    for i, (k, c) in enumerate(zip(keysF, colsF)):
        axF.bar(i, int(sup.get(k, 0)), sfs.BAR_FRAC, color=c, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=c)
    axF.set_xlim(-0.5, 1.5)
    tilt(axF, ["both", "one only"])
    axF.set_ylabel("Genes called", labelpad=2)
    ticks(axF)
    axes.append((axF, "F"))
    tables["panelF_filters"] = sup.rename("genes").reset_index()
    numbers["filter_sensitivity"] = {k: int(sup.get(k, 0)) for k in keysF}

    # ---- G: which known labels the type I / type II genes carry
    axG, Eg = circle_panel(fig, 4.20, 0.90, E, ["type I", "type II"], cell=0.30)
    axes.append((axG, "G"))
    tables["panelG_enrichment"] = Eg

    letters(fig, axes)
    report = save(fig, os.path.join(out, "fig_strain_v3"), numbers, tables)
    return report, numbers


# ================================================================================= figure: organism
def draw_organism(data, out):
    d = os.path.join(data, "organism")
    counts = json.load(open(os.path.join(d, "counts.json")))
    comp = pd.read_csv(os.path.join(d, "composition.csv"))
    proc = pd.read_csv(os.path.join(d, "processes.csv"))
    Tl = DG.corrected(DG.read_table(os.path.join(d, "pooled_level.csv")))
    Tr = DG.corrected(DG.read_table(os.path.join(d, "pooled_rank.csv")))
    Hl = pd.read_csv(os.path.join(d, "housekeeping_level.csv"))
    Hr = pd.read_csv(os.path.join(d, "housekeeping_rank.csv"))
    Ar = pd.read_csv(os.path.join(d, "agreement_rank.csv"), index_col=0)
    nullr = pd.read_csv(os.path.join(d, "pairing_null_rank.csv"))
    sets = ["cytoplasmic ribosome", "proteasome"]
    ids = control_ids(data)
    numbers, tables = {"counts": counts}, {}

    W, H = 7.60, 4.62
    fig = sfs.figure(W, H)
    axes = []

    # ---- A: what the P. falciparum side is made of
    cc = comp[comp["stratum"] != "all P. falciparum"].reset_index(drop=True)
    axA = sfs.cond_axes(fig, 0.80, 3.05, len(cc), 1.25)
    for i, r in cc.iterrows():
        col = GREY if r["stratum"] == "unknown stage" else (sfs.AMBER if r["stratum"] == "gametocyte" else sfs.NAVY)
        axA.bar(i, r["columns"], sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=col)
    axA.set_ylabel("Conditions", labelpad=2)
    tilt(axA, [short(x) for x in cc["stratum"]])
    ticks(axA)
    for t, r in zip(axA.get_xticklabels(), cc["stratum"]):
        t.set_color(GREY if r == "unknown stage" else (sfs.AMBER if r == "gametocyte" else sfs.NAVY))
    axes.append((axA, "A"))
    tables["panelA_composition"] = comp

    # ---- B, C: the control that decides whether levels may be compared at all
    for key, T, lab, x0, letter in (("level", Tl, "log$_2$ fold change\n(P. falciparum / T. gondii)", 2.55, "B"),
                                    ("rank", Tr, "Percentile difference\n(P. falciparum $-$ T. gondii)", 4.45, "C")):
        groups = [T["effect"].dropna().to_numpy()] + [
            T["effect"].reindex([g for g in ids.get(sname, []) if g in T.index]).dropna().to_numpy()
            for sname in sets]
        ax = sfs.cond_axes(fig, x0, 3.05, 3, 1.25)
        pad(ax, np.concatenate([np.percentile(g, [2, 98]) for g in groups if len(g)]), frac=0.12)
        HS.violins(ax, groups, [GREY, sfs.MAGENTA, sfs.TEAL])
        ax.axhline(0, color="black", lw=sfs.LINE_PT)
        ax.set_ylabel(lab, labelpad=2)
        tilt(ax, ["all", "ribos.", "proteas."])
        ticks(ax)
        axes.append((ax, letter))
        names3 = ["all orthologues"] + sets
        tables[f"panel{letter}_controls"] = pd.DataFrame(
            [{"set": n, "genes": len(g), "median": float(np.median(g)) if len(g) else None}
             for n, g in zip(names3, groups)])
        H_ = Hl if key == "level" else Hr
        numbers[f"control_{key}"] = {
            "median": {n: (float(np.median(g)) if len(g) else None) for n, g in zip(names3, groups)},
            "called_share": H_.set_index("set")["called_share"].to_dict()}

    # ---- D: how much correspondence there is at all, against random pairing
    axD = sfs.cond_axes(fig, 6.35, 3.05, 2, 1.25)
    obs = float(nullr[nullr["kind"] == "orthologues"]["share_within_delta"].iloc[0]) * 100
    nul = nullr[nullr["kind"] == "random pairing"]["share_within_delta"].to_numpy() * 100
    axD.bar(0, obs, sfs.BAR_FRAC, color=sfs.BLUE, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=sfs.BLUE)
    axD.bar(1, float(np.mean(nul)), sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=GREY)
    axD.set_ylim(0, max(obs, nul.max()) * 1.2)
    sfs.jitter_points(axD, 1, nul, "black")
    tilt(axD, ["orthol.", "random"])
    axD.set_ylabel("Orthologues within 10\npercentile points (%)", labelpad=2)
    ticks(axD)
    axes.append((axD, "D"))
    tables["panelD_pairing"] = nullr
    numbers["pairing"] = {"orthologues_pct": obs, "random_pct_mean": float(np.mean(nul)),
                          "random_pct_max": float(np.max(nul)), "pairings": int(len(nul))}

    # ---- E: what the difference means once the P. falciparum stage is held fixed, against chance
    sup = Ar["support"].value_counts()
    chance = pd.read_csv(os.path.join(d, "chance_rank.csv"))
    keys = ["every stratum", "some strata", "none"]
    vals = [int(sup.get(k, 0)) for k in keys]
    axE = sfs.cond_axes(fig, 0.80, 0.70, 4, 1.25)
    # the null gets its own grey slot beside the bar it is the control for, never a bar underneath it
    order = [(vals[0], sfs.BLUE), (float(chance["every_stratum"].mean()), GREY),
             (vals[1], sfs.AMBER), (vals[2], GREY)]
    for i, (v, c) in enumerate(order):
        axE.bar(i, v, sfs.BAR_FRAC, color=c, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=c)
    axE.set_ylim(0, max(v for v, _c in order) * 1.18)
    sfs.jitter_points(axE, 1, chance["every_stratum"].to_numpy(float), "black")
    tilt(axE, ["every", "chance", "some", "none"])
    axE.set_ylabel("Orthologues", labelpad=2)
    ticks(axE)
    axes.append((axE, "E"))
    tables["panelE_support"] = pd.concat([sup.rename("orthologues").reset_index(),
                                          pd.DataFrame({"support": ["shuffled labels (mean of 20)"],
                                                        "orthologues": [float(chance["every_stratum"].mean())]})])
    numbers["stage_support"] = {k: int(sup.get(k, 0)) for k in keys}
    numbers["false_discovery_bound"] = {
        "every asexual stage": bound(vals[0], chance, "every_stratum"),
        "pooled, ranks": bound(int((Tr["call"] != "").sum()), chance, "called"),
        "pooled, levels": bound(int((Tl["call"] != "").sum()),
                                pd.read_csv(os.path.join(d, "chance_level.csv")), "called")}
    tables["panelE_chance"] = chance

    # ---- F: process by process, what the literature expects and what comes out
    P = proc[(proc["representation"] == "rank") & proc["genes"].ge(3)].copy().sort_values("median_effect")
    axF = sfs.cond_axes(fig, 2.35, 0.70, len(P), 1.25)
    allmed = float(Tr["effect"].median())
    for i, (_, r) in enumerate(P.iterrows()):
        col = sfs.TEAL if str(r["expected"]).startswith("conserved") else sfs.MAGENTA
        axF.bar(i, r["median_effect"], sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=col)
    axF.axhline(allmed, **sfs.REFLINE)
    axF.plot([], [], label="all orthologues (ref.)", **sfs.REFLINE)
    axF.set_ylabel("Percentile difference\n(P. falciparum $-$ T. gondii)", labelpad=2)
    tilt(axF, [short(x) for x in P["process"]])
    ticks(axF)
    pad(axF, list(P["median_effect"]) + [allmed])
    coloured_key(axF, [("conserved in the literature", sfs.TEAL), ("diverged in the literature", sfs.MAGENTA)],
                 loc="lower right")
    axes.append((axF, "F"))
    tables["panelF_processes"] = P
    numbers["processes"] = P.set_index("process")["median_effect"].to_dict()

    # ---- G: the same processes, how many of their orthologues hold against every asexual stage
    axG = sfs.cond_axes(fig, 5.15, 0.70, len(P), 1.25)
    for i, (_, r) in enumerate(P.iterrows()):
        bottom = 0.0
        for k, c in (("every_stratum", sfs.BLUE), ("some_strata", sfs.AMBER), ("no_stratum", GREY)):
            axG.bar(i, float(r[k]), sfs.BAR_FRAC, bottom=bottom, color=c, alpha=sfs.ALPHA,
                    lw=sfs.LINE_PT, edgecolor=c)
            bottom += float(r[k])
    axG.set_ylabel("Orthologues", labelpad=2)
    tilt(axG, [short(x) for x in P["process"]])
    ticks(axG)
    coloured_key(axG, [("every asexual stage", sfs.BLUE), ("some stages", sfs.AMBER),
                       ("none (ref.)", GREY)])
    axes.append((axG, "G"))

    letters(fig, axes)
    report = save(fig, os.path.join(out, "fig_organism_v3"), numbers, tables)
    return report, numbers


def control_ids(data) -> dict:
    """The gene ids of the housekeeping control sets, as `rewiring.control_sets` defines them."""
    from parascape import rewiring as RW
    nodes = pd.read_parquet(NODES)
    ids = nodes["gene_id"].astype(str)
    return {k: list(map(str, v)) for k, v in RW.control_sets(nodes, ids).items()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--figure", default="all", choices=["stage", "strain", "organism", "all"])
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    sfs.apply_style()
    which = ["stage", "strain", "organism"] if a.figure == "all" else [a.figure]
    for name in which:
        fn = {"stage": draw_stage, "strain": draw_strain, "organism": draw_organism}[name]
        report, numbers = fn(a.data, a.out)
        print(f"{name}: check_figure -> {report if report else 'no problems'}")
        plt.close("all")
    return 0


if __name__ == "__main__":
    sys.exit(main())
