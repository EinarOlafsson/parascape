"""Draw the P. falciparum ParaScape paper figures (instruction 131) from pf_paper.py output. Computes nothing:
every number drawn is read from the stage folders under --work/out, and written back beside the figure as
numbers.json and data/*.csv.

    python -I scripts/plasmodium/pf_paper_draw.py --work DIR --out PAPER/plasmodium [--only fig1 fig2 ...]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
import spacr_figstyle as sfs  # noqa: E402

PAL = ["#B02418", "#E8912A", "#35A7DE", "#1E7D3C", "#6B3F9E", "#C2185B", "#2B4E9B", "#0A9878"]
NAVYMAP = LinearSegmentedColormap.from_list("wn", ["#FFFFFF", "#283868"])
COMP_ORDER = ["nucleus", "cytosol", "ribosome / eIF3", "proteasome", "mitochondrion", "apicoplast", "ER",
              "vesicles", "apical organelles", "PM / IMC", "host cell", "mitotic apparatus"]
COMP_SHORT = {"nucleus": "nuc", "cytosol": "cyt", "ribosome / eIF3": "ribo", "proteasome": "prot",
              "mitochondrion": "mito", "apicoplast": "apico", "ER": "ER", "vesicles": "ves",
              "apical organelles": "apical", "PM / IMC": "PM/IMC", "host cell": "host", "mitotic apparatus": "mitot"}
LABEL_SHORT = {"hyperLOPIT compartment": "LOPIT", "export (ExportPred)": "export",
               "blood-stage essentiality (P. berghei orthologue)": "essential", "enzyme class (EC)": "EC class",
               "signal peptide": "SP", "transmembrane helices": "TM"}
VIEW_SHORT = {"translation": "ribo.", "modification": "PTM", "interaction": "inter.", "sequence": "seq.",
              "structure_computed": "struct.", "structure_measured": "Tm", "conservation": "cons.",
              "domain": "domain", "rna_centred": "RNA-seq", "arrays": "arrays", "tables": "tables",
              "ParaScape (all combined)": "ParaScape", "shuffled labels": "shuffled"}
DATA_VERSION = ("pf1209: P. falciparum 3D7 gene table data-2026-11-18-slots (5,720 genes) with the tier-1 store "
                "views built 2026-12-08 19:26 (569 of 672 queued tier-1 datasets), frozen in "
                "mnt2/parascape/pf_paper_2026_12_09/frozen (SHA256SUMS)")


def rd(work, *p):
    return os.path.join(work, "out", *p)


def save(fig, out, name, numbers, legend, data: dict, source: str):
    d = os.path.join(out, name)
    os.makedirs(os.path.join(d, "data"), exist_ok=True)
    probs = sfs.check_figure(fig)
    fig.savefig(os.path.join(d, f"{name}.png"), dpi=300)
    fig.savefig(os.path.join(d, f"{name}.pdf"))
    plt.close(fig)
    numbers = {"data_version": "pf1209", **numbers}
    json.dump(numbers, open(os.path.join(d, "numbers.json"), "w"), indent=1, default=float)
    open(os.path.join(d, "legend.md"), "w").write(legend.strip() + "\n")
    open(os.path.join(d, "SOURCE.md"), "w").write(source.strip() + "\n")
    for k, v in data.items():
        v.to_csv(os.path.join(d, "data", f"{k}.csv"), index=isinstance(v.index, pd.MultiIndex) or v.index.name is not None)
    print(name, "check_figure:", probs)


def colored_key(ax, items, x=0.03, y=0.97, dy=0.085, ha="left"):
    for i, (txt, c) in enumerate(items):
        ax.text(x, y - i * dy, txt, color=c, transform=ax.transAxes, ha=ha, va="top", fontsize=8)


def tilt(ax, labels):
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor")


PNEP_WORDS = ("RIF", "VAR", "STEVOR", "SURF", "SBP1", "MAHRP", "REX", "PTP", "GEXP", "RESA", "MC-2TM", "PHIST",
              "FIKK", "PfEMP")


def export_class(name: str) -> str:
    n = (name or "").upper()
    if not n or n in ("N/A", "NAN"):
        return "unnamed"
    if n.startswith("SERA"):
        return "SERA"
    if any(n.startswith(w) for w in PNEP_WORDS):
        return "PNEP family"
    return "other named"


def nodes():
    import pf_paper as P
    n, ids = P.nodes_ids()
    return n, ids


# ===================================================================================================== figure 1
def fig1(work, out):
    import pf_paper as P
    n, ids = nodes()
    T = json.load(open(rd(work, "transfer", "transfer.json")))
    xy = np.load(rd(work, "map", "map.npz"))["xy"]
    L = P.labels(n)["hyperLOPIT compartment"]
    cm = pd.read_csv(rd(work, "transfer", "compartment_confusion.csv"), index_col=0)
    sfs.apply_style()
    fig = sfs.figure(7.4, 6.05)
    # A map
    ax = sfs.square_axes(fig, 0.35, 3.55, 2.2)
    ok = np.isfinite(xy[:, 0])
    unk = ok & pd.isna(L)
    ax.scatter(xy[unk, 0], xy[unk, 1], s=0.6, color=sfs.BACKGROUND, lw=0, alpha=sfs.ALPHA, rasterized=True)
    shown = ["nucleus", "cytosol", "ribosome / eIF3", "mitochondrion", "apicoplast", "ER", "apical organelles",
             "host cell"]
    cols = dict(zip(shown, PAL))
    for c in COMP_ORDER:
        m = ok & (L == c)
        ax.scatter(xy[m, 0], xy[m, 1], s=1.6, color=cols.get(c, "#4D4D4D"), lw=0, alpha=sfs.ALPHA, rasterized=True)
    lo, hi = np.nanpercentile(xy[ok], 3, axis=0), np.nanpercentile(xy[ok], 97, axis=0)
    pad = 0.08 * (hi - lo)
    ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0]), ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
    off_map = int((ok & ((xy[:, 0] < lo[0] - pad[0]) | (xy[:, 0] > hi[0] + pad[0]) | (xy[:, 1] < lo[1] - pad[1])
                         | (xy[:, 1] > hi[1] + pad[1]))).sum())
    ax.set_xticks([]), ax.set_yticks([])
    ax.set_xlabel("UMAP 1"), ax.set_ylabel("UMAP 2")
    kx = fig.add_axes(sfs._rect(fig, 2.62, 3.55, 1.2, 2.2))
    kx.axis("off")
    colored_key(kx, [(c, cols[c]) for c in shown] + [("other compartments", "#4D4D4D"), ("not in hyperLOPIT", "#B0B0B0")],
                x=0.0, y=1.0, dy=0.1)
    sfs.panel_letter(fig, ax, "A", dx_in=0.3)
    # B established vs proposed
    lop = T["hyperLOPIT compartment"]
    est = [lop["known_per_class"].get(c, 0) for c in COMP_ORDER]
    pro = [lop["proposed_per_class_conf07"].get(c, 0) for c in COMP_ORDER]
    ax = sfs.cond_axes(fig, 4.55, 3.85, len(COMP_ORDER), 1.9)
    ax.bar(range(12), est, sfs.BAR_FRAC, color=sfs.NAVY, alpha=sfs.ALPHA, lw=0)
    ax.bar(range(12), pro, sfs.BAR_FRAC, bottom=est, color=sfs.LIGHTBLUE, alpha=sfs.ALPHA, lw=0)
    tilt(ax, [COMP_SHORT[c] for c in COMP_ORDER])
    ax.set_ylabel("Proteins")
    top = max(np.add(est, pro))
    ax.set_ylim(0, top * 1.25)
    colored_key(ax, [("established", sfs.NAVY), ("proposed", sfs.LIGHTBLUE)], x=0.42, y=0.97, dy=0.11)
    sfs.panel_letter(fig, ax, "B")
    # C per-label macro F1, ParaScape vs shuffled
    labs = list(LABEL_SHORT)
    vals, colsC = [], []
    for lb in labs:
        vals += [T[lb]["real"]["macro_f1"], T[lb]["shuffled"]["macro_f1"]]
        colsC += [sfs.BLUE, sfs.CONTROL]
    ax = sfs.cond_axes(fig, 0.75, 1.0, len(vals), 1.75)
    ax.set_ylim(0, 1.22)
    sfs.cond_plot(ax, vals, colors=colsC, kind="bar")
    ax.set_xticks([])
    for i, lb in enumerate(labs):
        sfs.group_line(ax, 2 * i, 2 * i + 1, LABEL_SHORT[lb], y_axes=-0.05)
    for t in ax.texts:
        t.set_rotation(45), t.set_ha("right"), t.set_rotation_mode("anchor")
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("Macro F1, out-of-fold\ngene families")
    colored_key(ax, [("ParaScape", sfs.BLUE), ("shuffled labels", sfs.CONTROL)], x=0.03, y=0.99, dy=0.12)
    sfs.panel_letter(fig, ax, "C")
    # D confusion
    order = [c for c in COMP_ORDER if c in cm.index]
    cmn = cm.reindex(index=order, columns=order).fillna(0)
    frac = cmn.div(cmn.sum(axis=1), axis=0)
    ax = sfs.heatmap_axes(fig, 4.45, 0.75, len(order), len(order), cell_in=0.19)
    ax.imshow(frac.to_numpy(), cmap=NAVYMAP, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([COMP_SHORT[c] for c in order], rotation=90)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([COMP_SHORT[c] for c in order])
    ax.set_xlabel("Predicted"), ax.set_ylabel("Known")
    for s in ax.spines.values():
        s.set_visible(False)
    cax = fig.add_axes(sfs._rect(fig, 4.45 + 12 * 0.19 + 0.1, 0.75, 0.08, 12 * 0.19))
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=NAVYMAP, norm=plt.Normalize(0, 1)), cax=cax)
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1]), cb.set_label("Fraction of known")
    cb.outline.set_linewidth(0.5)
    sfs.panel_letter(fig, ax, "D", dx_in=0.55)
    numbers = {"genes": int(len(ids)), "map_genes": int(ok.sum()), "map_genes_outside_view": off_map,
               "labels": {lb: {"macro_f1": T[lb]["real"]["macro_f1"], "accuracy": T[lb]["real"]["accuracy"],
                               "shuffled_macro_f1": T[lb]["shuffled"]["macro_f1"],
                               "shuffled_accuracy": T[lb]["shuffled"]["accuracy"], "known": T[lb]["real"]["known"]}
                          for lb in labs},
               "compartment_established": dict(zip(COMP_ORDER, est)),
               "compartment_proposed_conf07": dict(zip(COMP_ORDER, pro)),
               "compartment_recall_diagonal": {c: float(frac.loc[c, c]) for c in order},
               "compartment_heldout": {c: int(cmn.loc[c].sum()) for c in order}}
    fdr = json.load(open(rd(work, "transfer", "fdr.json")))
    numbers["compartment_heldout_fdr_conf07"] = fdr
    f1 = numbers["labels"]
    legend = f"""
**Figure 1 (P. falciparum). ParaScape labels P. falciparum genes from integrated data.**

PRELIMINARY. Data {DATA_VERSION}. All text 8 pt, lines 0.5 pt.

The integrated profile is `cluster_all` on {numbers['map_genes']:,} protein-coding and other genes with enough data
(RNA-seq condition means of 13 studies centred within study, 6,972 microarray samples of 150 studies and 78
published table columns at half weight, ribosome profiling, PTM, interaction, sequence, computed structure,
thermal stability, conservation and domain columns; protein amounts and fitness at weight 0, as for
*Toxoplasma*). Every column a label below is read from is left out of the profile.

**(A)** The gene map: UMAP of the first 50 whitened components (30 neighbours, minimum distance 0.1, the
*Toxoplasma* paper setting). Colour is the schizont hyperLOPIT compartment (Chisholm et al. 2026, 24 niches read
as 12 compartments; eight coloured, four in dark grey); genes outside the hyperLOPIT set are the grey cloud. The view is cut at the 3rd and 97th percentile of each axis plus 8 %, which leaves {off_map} genes in small outlying islands off the panel.

**(B)** Proteins per compartment: established in hyperLOPIT (dark) and proposed by ParaScape on proteins
hyperLOPIT did not place, at calibrated confidence 0.7 or above (light). Established:
{', '.join(f'{c} {e}' for c, e in zip(COMP_ORDER, est))}; proposed: {', '.join(str(p) for p in pro)}.

**(C)** Each label predicted for genes whose label is known, out of fold with whole OrthoMCL gene families held
out together (five folds, `methods.label_transfer`), macro F1 over classes; grey, the same model with the known
labels shuffled. LOPIT, the 12 hyperLOPIT compartments ({f1['hyperLOPIT compartment']['macro_f1']:.2f} vs
{f1['hyperLOPIT compartment']['shuffled_macro_f1']:.2f}); export, ExportPred score >= 1
({f1['export (ExportPred)']['macro_f1']:.2f} vs {f1['export (ExportPred)']['shuffled_macro_f1']:.2f});
essential, PlasmoGEM *P. berghei* blood-stage phenotype carried by orthology (essential / slow / dispensable;
{f1['blood-stage essentiality (P. berghei orthologue)']['macro_f1']:.2f} vs
{f1['blood-stage essentiality (P. berghei orthologue)']['shuffled_macro_f1']:.2f}); EC class, first digit of the
PlasmoDB EC number; SP, signal peptide; TM, transmembrane helices (0, 1, 2+). One seed; no spread is shown.

**(D)** Compartment confusion for the {fdr['calls'] if False else sum(numbers['compartment_heldout'].values())}
proteins with a known compartment, out of fold: share of each known compartment (row) predicted into each
compartment (column). At calibrated confidence 0.7 or above, {fdr['correct']} of {fdr['calls']} calls are right
(held-out false discovery rate {100 * fdr['compartment_conf07'].get('fdr', np.nan):.1f} %, `fdr_audit`).
Abbreviations: nuc, nucleus; cyt, cytosol; ribo, ribosome and eIF3; prot, proteasome; mito, mitochondrion;
apico, apicoplast; ves, transport vesicles; apical, rhoptries and micronemes; PM/IMC, plasma membrane and inner
membrane complex; host, erythrocyte membrane, Maurer's clefts and PVM; mitot, mitotic apparatus.

The *Toxoplasma* figure 1 also shows an UpSet of data-type combinations; its single-type counterpart for
P. falciparum is figure 3.
"""
    data = {"panel_B": pd.DataFrame({"compartment": COMP_ORDER, "established": est, "proposed_conf07": pro}),
            "panel_C": pd.DataFrame([{"label": lb, **numbers["labels"][lb]} for lb in labs]),
            "panel_D": cmn.rename_axis("known")}
    save(fig, out, "figure_1", numbers, legend, data, source(work, "figure_1", "profile, partition, map, transfer"))


def source(work, name, stages):
    return f"""# {name} (P. falciparum)

Data release `pf1209` (tools/figure_registry.json): {DATA_VERSION}.
Computed by starplast `scripts/plasmodium/pf_paper.py --work {work} --stage <{stages}>` in capped units
(systemd-run, MemoryMax 12G, CPUs 0-5,16-21, nice 10, 2 threads; `step.sh`, `chain.sh`, logs/ in the work folder);
drawn by `scripts/plasmodium/pf_paper_draw.py`, which computes nothing. Modules: cluster_all, cluster_stability,
methods.label_transfer, fdr_audit, cluster_validation, known_sets, pathway_atlas, seed_sets, distinguishing,
aggregate_corpus. The paper partition is the 500-seed consensus (Leiden CPM, resolution 0.005, 15 neighbours).
"""


# ===================================================================================================== figure 2
def fig2(work, out):
    PR = pd.read_csv(rd(work, "known", "pair_recall.csv"))
    KS = pd.read_csv(rd(work, "known", "known_sets.csv"))
    part = json.load(open(rd(work, "partition", "partition.json")))
    sfs.apply_style()
    fig = sfs.figure(4.6, 2.45)
    # A pairs in one cluster, observed vs gene shuffles vs same-gene random pairs
    vals, cols = [], []
    for _i, r in PR.iterrows():
        vals += [r.kept_pct, r.null_pct, r.same_genes_null_pct]
        cols += [sfs.BLUE, sfs.CONTROL, "#CFCFCF"]
    ax = sfs.cond_axes(fig, 0.6, 0.55, len(vals), 1.5)
    ax.set_ylim(0, 56)
    ax.set_yticks([0, 10, 20, 30, 40, 50])
    sfs.cond_plot(ax, vals, colors=cols, kind="bar")
    ax.set_xticks([])
    names = {"crosslinks (XL-MS)": "XL-MS", "IP-MS pairs": "IP-MS", "complex members": "complexes"}
    for i, p in enumerate(PR.pairs):
        sfs.group_line(ax, 3 * i, 3 * i + 2, names.get(p, p), y_axes=-0.05)
    ax.set_ylabel("Known pairs in one\ncluster (%)")
    sfs.panel_letter(fig, ax, "A")
    colored_key(ax, [("ParaScape", sfs.BLUE), ("shuffled genes", sfs.CONTROL), ("same genes", "#A8A8A8")],
                x=0.03, y=0.97, dy=0.1)
    # B known sets: share of member pairs in one cluster, observed vs shuffled clusters, per kind of set
    kinds = {"niche": "niche", "complex": "cplx", "pathway": "pathw."}
    data, cols = [], []
    for k in kinds:
        m = KS.kind == k
        data += [KS.kept_together[m].to_numpy(float), KS.null[m].to_numpy(float)]
        cols += [sfs.BLUE, sfs.CONTROL]
    ax = sfs.cond_axes(fig, 0.6 + len(vals) * sfs.SLOT_IN + 0.75, 0.55, len(data), 1.5)
    ax.set_ylim(-0.03, 1.05)
    sfs.cond_plot(ax, data, colors=cols, kind="bar")
    ax.set_xticks([])
    for i, k in enumerate(kinds):
        sfs.group_line(ax, 2 * i, 2 * i + 1, kinds[k], y_axes=-0.05)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_ylabel("Member pairs in one\ncluster (fraction)")
    sfs.panel_letter(fig, ax, "B")
    above = int((KS.kept_together > KS.null).sum())
    numbers = {"partition": part, "pair_recall": PR.to_dict("records"),
               "known_sets": int(len(KS)), "known_sets_above_shuffle": above,
               "median_ratio_by_kind": KS.groupby("kind").ratio.median().to_dict()}
    rows = PR.set_index("pairs")
    legend = f"""
**Figure 2 (P. falciparum). The merged profile recovers biology that is already known.**

PRELIMINARY. Data {DATA_VERSION}. Paper partition: the 500-seed consensus of the profile of figure 1
({part['genes_clustered']:,} genes, {part['clusters']} clusters; Supplementary figure S1 for its stability).

**(A)** Known interacting pairs whose two genes share a cluster (blue), against the same partition with the
genes shuffled (cluster sizes kept, 1,000 shuffles; dark grey) and against random pairs drawn among the same
genes (light grey; `cluster_validation.pair_recall_same_genes`, 1,000 draws), because the genes an
interaction experiment reaches are not a random sample. XL-MS, crosslinked pairs and IP-MS, bait-prey pairs of
the P. falciparum interaction layers of the gene table (n = {int(rows.loc['crosslinks (XL-MS)', 'n'])} and
{int(rows.loc['IP-MS pairs', 'n'])} pairs with both genes clustered); complexes, pairs inside the
{42} annotated complexes (n = {int(rows.loc['complex members', 'n'])}). Observed
{rows.kept_pct.round(1).tolist()} %, shuffled {rows.null_pct.round(1).tolist()} %.

**(B)** Every known set with three or more members: share of member pairs in one cluster (blue), against the
mean of 50 cluster shuffles of the same partition (grey; `known_sets.control_scores`); one point per set, bar at
the mean. Key: niche, hyperLOPIT niches; cplx, complexes; pathw., pathways copied by orthology. Sets: the 24 schizont hyperLOPIT niches, the annotated complexes, and the ten curated *Toxoplasma*
pathways copied to P. falciparum by OrthoMCL group. {above} of {len(KS)} sets are kept together more often than in the shuffles; median fold over the shuffles: niches {numbers['median_ratio_by_kind'].get('niche', np.nan):.1f}, complexes {numbers['median_ratio_by_kind'].get('complex', np.nan):.1f}, pathways {numbers['median_ratio_by_kind'].get('pathway', np.nan):.1f}.

The *Toxoplasma* figure 2 also scores each label type on held-out genes (here figure 1C) and the calibration
of each call; the neighbour-rank curves need STRING / CORUM pairs measured in the organism, which the P.
falciparum store does not hold, so they are not drawn.
"""
    save(fig, out, "figure_2", numbers, legend, {"panel_A": PR, "panel_B": KS},
         source(work, "figure_2", "partition, known"))


# ===================================================================================================== figure 3
def fig3(work, out):
    V = pd.read_csv(rd(work, "transfer", "per_view.csv"))
    T = json.load(open(rd(work, "transfer", "transfer.json")))
    sfs.apply_style()
    labs = ["hyperLOPIT compartment", "blood-stage essentiality (P. berghei orthologue)", "export (ExportPred)"]
    views = [v for v in V.view.unique() if v not in ("ParaScape (all combined)", "shuffled labels")]
    order = ["ParaScape (all combined)"] + views + ["shuffled labels"]
    fig = sfs.figure(7.5, 2.45)
    axes = []
    numbers = {}
    for k, lb in enumerate(labs):
        sub = V[V.label == lb].set_index("view").reindex(order)
        sub = pd.concat([sub.iloc[:1], sub.iloc[1:-1].sort_values("macro_f1", ascending=False), sub.iloc[-1:]])
        vals = sub.macro_f1.to_numpy(float)
        cols = [sfs.BLUE] + [sfs.LIGHTBLUE] * (len(vals) - 2) + [sfs.CONTROL]
        ax = sfs.cond_axes(fig, 0.75 + k * 2.27, 0.68, len(vals), 1.4, slot=0.15)
        ax.set_ylim(0, 1)
        sfs.cond_plot(ax, list(vals), colors=cols, kind="bar")
        for i, v in enumerate(vals):
            if not np.isfinite(v):
                ax.text(i, 0.02, "n/s", rotation=90, ha="center", va="bottom", color=sfs.CONTROL, fontsize=6)
        tilt(ax, [VIEW_SHORT.get(v, v) for v in sub.index])
        for t in ax.get_xticklabels():
            t.set_fontsize(6.5)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
        if k == 0:
            ax.set_ylabel("Macro F1, out-of-fold\ngene families")
        else:
            ax.tick_params(labelleft=False)
        ax.set_title({"hyperLOPIT compartment": "Compartment", "export (ExportPred)": "Export",
                      "blood-stage essentiality (P. berghei orthologue)": "Essentiality"}[lb], fontsize=8)
        sfs.panel_letter(fig, ax, "ABC"[k], dx_in=0.5 if k == 0 else 0.15)
        axes.append(ax)
        best_single = sub.iloc[1:-1].macro_f1.max()
        numbers[lb] = {"ParaScape": float(vals[0]), "best_single_view": sub.iloc[1:-1].macro_f1.idxmax(),
                       "best_single_f1": float(best_single), "shuffled": float(vals[-1]),
                       "per_view": sub.macro_f1.to_dict()}
    fdr = json.load(open(rd(work, "transfer", "fdr.json")))
    numbers["compartment_heldout_fdr_conf07"] = fdr
    n3 = numbers
    legend = f"""
**Figure 3 (P. falciparum). Combining the data types reaches compartment calls that no single type reaches; export gains little and essentiality nothing.**

PRELIMINARY. Data {DATA_VERSION}.

Each label predicted from each data type alone (light blue, ordered by F1) and from all of them combined in the
ParaScape profile (blue), out of fold with OrthoMCL families held out together (`methods.label_transfer`, same
folds and model as figure 1C); grey, all combined with the labels shuffled. n/s, a type too sparse to train on.
**(A)** hyperLOPIT compartment: ParaScape {n3['hyperLOPIT compartment']['ParaScape']:.2f}, best single type
{VIEW_SHORT.get(n3['hyperLOPIT compartment']['best_single_view'])} {n3['hyperLOPIT compartment']['best_single_f1']:.2f}.
**(B)** PlasmoGEM blood-stage essentiality by orthology: ParaScape
{n3['blood-stage essentiality (P. berghei orthologue)']['ParaScape']:.2f}, best single
{VIEW_SHORT.get(n3['blood-stage essentiality (P. berghei orthologue)']['best_single_view'])}
{n3['blood-stage essentiality (P. berghei orthologue)']['best_single_f1']:.2f} (the P. falciparum piggyBac
scores are a fitness view at weight 0 and not part of the profile). **(C)** Export (ExportPred score >= 1; the
ExportPred score itself is left out of the profile): ParaScape {n3['export (ExportPred)']['ParaScape']:.2f}, best
single {VIEW_SHORT.get(n3['export (ExportPred)']['best_single_view'])} {n3['export (ExportPred)']['best_single_f1']:.2f}.

Abbreviations: ribo., ribosome profiling; PTM, post-translational modification; inter., interaction (chromatin
proximity, target engagement, RNA dependence); seq., sequence properties; struct., computed structure (AlphaFold
pLDDT); Tm, thermal stability; cons., conservation and field variation; tables, published gene tables.

Against the existing annotation: held-out false discovery rate of the compartment calls at calibrated
confidence 0.7, {100 * fdr['compartment_conf07'].get('fdr', np.nan):.1f} % ({fdr['calls'] - fdr['correct']} wrong of
{fdr['calls']}). The *Toxoplasma* figure 3 also gives an annotation FDR against experimental GO / ToxoDB
annotation; the P. falciparum store holds no experimental GO, so that rate is not computed.
"""
    save(fig, out, "figure_3", numbers, legend, {"panels_ABC": V}, source(work, "figure_3", "transfer"))


# ===================================================================================================== figure 4
def fig4(work, out):
    from parascape import pathway_atlas as PA
    E = pd.read_csv(rd(work, "metab", "members.csv"))
    PRc = pd.read_csv(rd(work, "metab", "precision_recall.csv"))
    H = pd.read_csv(rd(work, "metab", "held_out_precision.csv"))
    F = pd.read_csv(rd(work, "metab", "fdr.csv"))
    T = json.load(open(rd(work, "transfer", "transfer.json")))
    names = list(PA.PATHWAYS)
    cnt = E.groupby(["pathway", "status"]).size().unstack(fill_value=0).reindex(names).fillna(0)
    sfs.apply_style()
    fig = sfs.figure(7.8, 2.75)
    ax = sfs.cond_axes(fig, 0.55, 0.85, len(names), 1.6)
    short = [PA.PATHWAYS[p] for p in names]
    k = cnt.get("known", pd.Series(0, index=names)).to_numpy(float)
    a = cnt.get("added", pd.Series(0, index=names)).to_numpy(float)
    ax.bar(range(len(names)), k, sfs.BAR_FRAC, color=sfs.NAVY, alpha=sfs.ALPHA, lw=0)
    ax.bar(range(len(names)), a, sfs.BAR_FRAC, bottom=k, color=sfs.LIGHTBLUE, alpha=sfs.ALPHA, lw=0)
    tilt(ax, short)
    ax.set_ylim(0, max(k + a) * 1.3)
    ax.set_ylabel("Genes")
    colored_key(ax, [("known (orthology)", sfs.NAVY), ("added", sfs.LIGHTBLUE)], x=0.35, y=0.97, dy=0.11)
    sfs.panel_letter(fig, ax, "A")
    # B precision-recall
    ax = sfs.square_axes(fig, 3.4, 0.85, 1.6)
    show = [p for p in ("ETC / OXPHOS", "glycolysis", "TCA cycle", "apicoplast FASII") if p in set(PRc.set)]
    for c, p in zip([sfs.BLUE, sfs.TEAL, sfs.MAGENTA, sfs.AMBER], show):
        s = PRc[PRc.set == p]
        ax.plot(s.recall, s.precision, color=c, lw=sfs.LINE_PT * 2, alpha=sfs.ALPHA)
        ax.axhline(s.random.iloc[0], color=c, lw=sfs.LINE_PT, ls=(0, (1.5, 1.5)), alpha=sfs.ALPHA)
    ax.set_xlim(0, 1), ax.set_ylim(0, 1.02)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1]), ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xlabel("Recall"), ax.set_ylabel("Precision")
    colored_key(ax, [(PA.PATHWAYS[p], c) for c, p in zip([sfs.BLUE, sfs.TEAL, sfs.MAGENTA, sfs.AMBER], show)],
                x=0.97, y=0.97, dy=0.1, ha="right")
    sfs.panel_letter(fig, ax, "B")
    # C exported proteins: ParaScape vs shuffled; D the proteins the profile calls exported that ExportPred does not
    ex = T["export (ExportPred)"]
    vals = [ex["real"]["macro_f1"], ex["shuffled"]["macro_f1"]]
    ax = sfs.cond_axes(fig, 5.75, 0.85, 2, 1.6)
    ax.set_ylim(0, 1)
    sfs.cond_plot(ax, vals, colors=[sfs.BLUE, sfs.CONTROL], kind="bar")
    tilt(ax, ["ParaS.", "shuffled"])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_ylabel("Export, macro F1")
    sfs.panel_letter(fig, ax, "C")
    import pf_paper as P
    ident = P.identity()
    X = pd.read_csv(rd(work, "transfer", "export_calls.csv"))
    dis = X[(X.known == "not exported") & (X.predicted == "exported") & (X.confidence >= 0.7)].copy()
    dis["name"] = dis.gene_id.map(ident["gene_name"]).fillna("").astype(str)
    dis["class"] = [export_class(n) for n in dis.name]
    order = ["PNEP family", "SERA", "other named", "unnamed"]
    cc = dis["class"].value_counts().reindex(order).fillna(0).astype(int)
    ax = sfs.cond_axes(fig, 6.75, 0.85, len(order), 1.6)
    ax.set_ylim(0, max(cc) * 1.2)
    sfs.cond_plot(ax, cc.tolist(), colors=[sfs.TEAL, sfs.CONTROL, sfs.LIGHTBLUE, "#CFCFCF"], kind="bar")
    tilt(ax, ["PNEP", "SERA", "named", "unnam."])
    ax.set_ylabel("Proteins")
    sfs.panel_letter(fig, ax, "D")
    pr50 = {}
    for p in show:
        s = PRc[PRc.set == p]
        j = (s.recall - 0.5).abs().idxmin()
        pr50[p] = float(s.loc[j, "precision"])
    numbers = {"members": cnt.astype(int).to_dict("index"), "precision_at_half_recall": pr50,
               "held_out_precision": H.to_dict("records"), "fdr_at_0.5": F.to_dict("records"),
               "export": {"macro_f1": vals[0], "shuffled": vals[1],
                          "known_exported": ex["known_per_class"].get("exported", 0),
                          "profile_exported_exportpred_negative_conf07": int(len(dis)), "by_class": cc.to_dict(),
                          "pnep_named": sorted(set(dis[dis["class"] == "PNEP family"].name))}}
    mem = pd.read_csv(rd(work, "metab", "pf_pathway_members_by_orthology.csv"))
    legend = f"""
**Figure 4 (P. falciparum). Metabolic pathways gain members, and exported proteins are predicted from the
profile.**

PRELIMINARY. Data {DATA_VERSION}.

**What is predicted.** The ten pathways curated gene by gene for *Toxoplasma* (`pathway_seed_members.tsv`) copied
to P. falciparum genes of the same OrthoMCL group ({len(mem)} gene-pathway pairs); no P. falciparum pathway list
is in the store (no KEGG / GO), so the known members are orthology calls, not P. falciparum annotation. One
`methods.label_transfer` problem with an "other function" class (named genes outside every pathway); an added
member is a non-member whose calibrated pathway confidence is 0.5 or more (`pathway_atlas.expand`).

**(A)** Members per pathway, known by orthology (dark) and added (light):
{'; '.join(f'{PA.PATHWAYS[p]} {int(k[i])} and {int(a[i])}' for i, p in enumerate(names))}.

**(B)** Precision against recall for the out-of-fold pathway calls on genes whose pathway is known
(cross-fitted calibration, `pathway_atlas.precision_recall`); dotted line, the share of members among the ranked
genes (random). At half the known members recovered: {', '.join(f'{PA.PATHWAYS[p]} {v:.2f}' for p, v in pr50.items())}.

**(C)** The P. falciparum counterpart of the *Toxoplasma* host-facing question: proteins exported into the
erythrocyte (ExportPred score >= 1, {numbers['export']['known_exported']} proteins), predicted out of fold from the
profile with the ExportPred score left out: macro F1 {vals[0]:.2f} against {vals[1]:.2f} with shuffled labels.

**(D)** The {len(dis)} proteins ExportPred scores below 1 (no PEXEL call) that the profile calls exported at calibrated
confidence 0.7, out of fold, by PlasmoDB gene name: PNEP family, the PEXEL-negative exported protein families
and residents named by a written rule (`export_class`: RIF, VAR / PfEMP1, STEVOR, SURFIN, SBP1, MAHRP, REX, PTP,
GEXP, RESA, MC-2TM, PHIST, FIKK; {cc['PNEP family']}, among them {', '.join(numbers['export']['pnep_named'][:12])}); SERA, the
serine-repeat antigens (parasitophorous vacuole, not exported; {cc['SERA']}); other named ({cc['other named']}); unnamed
({cc['unnamed']}). ExportPred cannot call PEXEL-negative exported proteins by construction; the profile places
them with the exported set from their expression and sequence behaviour.

Not drawn (no honest counterpart in the store): placement inside the electron transport cascade (needs the
*Toxoplasma* segment curation), drug responses of pathway members (no curated P. falciparum drug contrasts with
controls: no RNA-seq study in the store has a control word).
"""
    save(fig, out, "figure_4", numbers, legend, {"panel_A": cnt.rename_axis("pathway"), "panel_B": PRc, "held_out_precision": H, "panel_D": dis},
         source(work, "figure_4", "metab, transfer"))


# ===================================================================================================== figure 5
def fig5(work, out):
    import pf_paper as P
    T = pd.read_csv(rd(work, "stage", "asexual_vs_gametocyte.csv"), index_col=0)
    U = pd.read_csv(rd(work, "stage", "units.csv"), index_col=0)
    C = pd.read_csv(rd(work, "stage", "controls.csv"), index_col=0)
    nullf = rd(work, "stage", "label_null.csv")
    N = pd.read_csv(nullf) if os.path.exists(nullf) else None
    sfs.apply_style()
    fig = sfs.figure(7.3, 2.75)
    ax = sfs.square_axes(fig, 0.6, 0.75, 1.6)
    y = -np.log10(T.q.clip(lower=1e-6))
    called = T.call.fillna("") != ""
    XL = 6.0
    off_x = int((T.effect.abs() > XL).sum())
    T0 = T
    T = T.assign(effect=T.effect.clip(-XL, XL))
    ax.scatter(T.effect[~called], y[~called], s=1, color=sfs.BACKGROUND, lw=0, alpha=sfs.ALPHA, rasterized=True)
    ax.scatter(T.effect[called], y[called], s=1.5, color=sfs.LIGHTBLUE, lw=0, alpha=sfs.ALPHA, rasterized=True)
    g = C[C.index.isin(P.GAMETOCYTE_CONTROLS)]
    s = C[C.index.isin(P.ASEXUAL_CONTROLS)]
    ax.scatter(g.effect, -np.log10(g.q.clip(lower=1e-6)), s=10, color=sfs.MAGENTA, lw=0, alpha=0.9)
    ax.scatter(s.effect, -np.log10(s.q.clip(lower=1e-6)), s=10, color=sfs.TEAL, lw=0, alpha=0.9)
    ax.axvline(1, **sfs.REFLINE), ax.axvline(-1, **sfs.REFLINE), ax.axhline(-np.log10(0.05), **sfs.REFLINE)
    ax.set_xlim(-XL - 0.3, XL + 0.3), ax.set_xticks([-6, -3, 0, 3, 6])
    ax.set_xlabel("Gametocyte - asexual (log2)"), ax.set_ylabel("-log10 q")
    colored_key(ax, [("gametocyte markers", sfs.MAGENTA), ("asexual markers", sfs.TEAL)], x=0.97, y=0.2, dy=0.1, ha="right")
    sfs.panel_letter(fig, ax, "A")
    # B controls effect per gene
    Cc = pd.concat([g.sort_values("effect", ascending=False), s.sort_values("effect", ascending=False)])
    ax = sfs.cond_axes(fig, 3.0, 0.75, len(Cc), 1.6)
    vals = Cc.effect.to_numpy(float)
    lo, hi = min(vals.min(), 0) * 1.2 - 0.2, max(vals.max(), 0) * 1.2 + 0.2
    ax.set_ylim(lo, hi)
    sfs.cond_plot(ax, list(vals), colors=[sfs.MAGENTA] * len(g) + [sfs.TEAL] * len(s), kind="bar")
    ax.axhline(0, color="black", lw=sfs.LINE_PT)
    tilt(ax, Cc.name.tolist())
    ax.set_ylabel("Gametocyte - asexual\n(log2)")
    sfs.panel_letter(fig, ax, "B")
    numbers = {"units": U.group.value_counts().rename({"A": "asexual studies", "B": "gametocyte studies"}).to_dict(),
               "genes_tested": int(len(T0)), "called": T0.call.fillna("").value_counts().to_dict(),
               "controls": Cc[["name", "effect", "q", "call"]].fillna("").to_dict("index")}
    if N is not None:
        ax = sfs.cond_axes(fig, 3.0 + len(Cc) * sfs.SLOT_IN + 0.7, 0.75, 2, 1.6)
        real = int(called.sum())
        top = max(real, N.called.max()) * 1.2 + 1
        ax.set_ylim(0, top)
        sfs.cond_plot(ax, [real, N.called.to_numpy(float)], colors=[sfs.BLUE, sfs.CONTROL], kind="bar",
                      bar_values=[real, float(N.called.mean())])
        tilt(ax, ["observed", "relab."])
        ax.set_yticks(np.round(np.linspace(0, top, 5), -1))
        ax.set_ylabel("Genes called")
        sfs.panel_letter(fig, ax, "C")
        numbers["off_axis_genes"] = off_x
        numbers["label_null"] = {"mean": float(N.called.mean()), "max": int(N.called.max()), "repeats": int(len(N))}
    gm = g.effect
    legend = f"""
**Figure 5 (P. falciparum). Gametocytes against asexual blood stages across microarray studies, with the
known stage markers as the positive control.**

PRELIMINARY. Data {DATA_VERSION}.

The *Toxoplasma* figure 5 asks three questions: life-cycle stage, strain lineage and organism. For P. falciparum
only the stage question has data: every RNA-seq run in the store is 3D7 (no strain or isolate panel with
expression), and the organism comparison is the same *Toxoplasma* - P. falciparum comparison already drawn in the
*Toxoplasma* figure 5. The stage question is asked of the {numbers['units'].get('asexual studies', 0)} asexual and
{numbers['units'].get('gametocyte studies', 0)} gametocyte study units of the Agilent GPL15130 arrays (one platform and its
common reference, so log ratios are comparable between studies); samples are assigned by a written keyword rule
on title and characteristics (`pf_paper.array_stage_table`; every assignment in data/ of the stage folder).
RNA-seq has a gametocyte condition in one study only, too few for a between-study test.

**(A)** Every gene: difference of study-unit means, gametocyte minus asexual (log2, each sample median-centred),
against the permutation q (10,000 label permutations between units, `distinguishing.compare`); dotted lines,
|effect| = 1 and q = 0.05; {off_x} genes with |effect| > 6 (extreme array values) are drawn at the edge. Light blue, called genes ({numbers['called']}); magenta, published gametocyte markers;
teal, asexual markers.

**(B)** The controls: Pfs16, Pfs25, Pfs48/45, Pfs230, Pfg27, Pfs47, Pfg377, MDV1 and GEXP5 should be higher in
gametocytes (effects {', '.join(f'{v:.1f}' for v in gm)}); MSP1, AMA1, KAHRP and EBA175 lower.

**(C)** Genes called (blue), against the same pipeline run with nine of the asexual studies relabelled as
gametocyte at random (relab., grey: bar the mean, points the 20 repeats; `distinguishing.label_null`, 1,000
permutations each), the chance level of a comparison of this size.
"""
    save(fig, out, "figure_5", numbers, legend, {"panel_A": T0, "panel_B": Cc, "units": U},
         source(work, "figure_5", "stage"))


# ===================================================================================================== figure 6
def fig6(work, out):
    import pf_paper as P
    ident = P.identity()
    qs = list(P.QUESTIONS)
    rows, loo, ctl, cand = [], {}, {}, {}
    for q in qs:
        stem = __import__("re").sub("[^a-z0-9]+", "_", q.lower())
        res = pickle.load(open(rd(work, "seeds", f"{stem}.pkl"), "rb"))
        loo[q] = res.leave_one_out["beats_pool"].to_numpy(float)
        ctl[q] = np.asarray(res.shuffled_seeds.get("gene_values", []), float)
        c = res.candidates.copy()
        cand[q] = c
        qcol = "q" if "q" in c.columns else None
        allq = res.all_scores
        kept = int((allq["q"] < 0.05).sum()) if "q" in allq else np.nan
        rows.append({"question": q, "seeds": len(res.seeds), "pool": res.pool_size,
                     "loo_median": float(np.median(loo[q])), "control_median": float(np.median(ctl[q])) if len(ctl[q]) else np.nan,
                     "kept_q05": kept})
    S = pd.DataFrame(rows)
    sfs.apply_style()
    fig = sfs.figure(5.6, 3.75)
    data, cols = [], []
    for q in qs:
        data += [loo[q], ctl[q]]
        cols += [sfs.BLUE, sfs.CONTROL]
    ax = sfs.cond_axes(fig, 0.65, 0.95, len(data), 1.9)
    ax.set_ylim(0, 1.32)
    sfs.cond_plot(ax, data, colors=cols, many="violin")
    ax.set_xticks([])
    shortq = {"PTEX translocon": "PTEX", "Maurer's clefts": "MC", "AMA1-RON junction": "AMA1-RON",
              "RH5-CyRPA-RIPR": "RH5"}
    for i, q in enumerate(qs):
        sfs.group_line(ax, 2 * i, 2 * i + 1, shortq[q], y_axes=-0.05)
    for t in ax.texts:
        t.set_rotation(45), t.set_ha("right"), t.set_rotation_mode("anchor")
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_ylabel("Seed rank, share of\ngenome beaten")
    colored_key(ax, [("seeds, hidden in turn", sfs.BLUE), ("matched random seeds", sfs.CONTROL)],
                x=0.03, y=0.98, dy=0.08)
    sfs.panel_letter(fig, ax, "A")
    # B top candidates per question as a heat strip of the combined score percentile
    x0 = 0.65 + len(data) * sfs.SLOT_IN + 1.05
    numbers = {"questions": S.to_dict("records"), "top_candidates": {}}
    cell = 0.2
    for k, q in enumerate(qs):
        c = cand[q].head(8)
        gid = c["gene_id"].astype(str).tolist()
        nm = [str(ident["gene_name"].get(g, "")) if str(ident["gene_name"].get(g, "")) not in ("", "N/A", "nan")
              else g.split("_")[-1] for g in gid]
        sc = -np.log10(c["P"].to_numpy(float))
        qv = c["q"].to_numpy(float)
        ax2 = sfs.heatmap_axes(fig, x0, 2.95 - k * 0.74, len(gid), 1, cell_in=cell)
        ax2.imshow([sc], cmap=NAVYMAP, vmin=0, vmax=4, aspect="auto")
        ax2.set_yticks([0]), ax2.set_yticklabels([shortq[q]])
        ax2.set_xticks(range(len(nm)))
        ax2.set_xticklabels(nm, rotation=45, ha="left", rotation_mode="anchor")
        ax2.xaxis.tick_top()
        for s_ in ax2.spines.values():
            s_.set_visible(False)
        if k == 0:
            sfs.panel_letter(fig, ax2, "B", dx_in=0.95, dy_in=0.3)
        numbers["top_candidates"][q] = [{"gene_id": g, "name": n_, "minus_log10_p": float(v), "q": float(qq)}
                                        for g, n_, v, qq in zip(gid, nm, sc, qv)]
    cax = fig.add_axes(sfs._rect(fig, x0, 0.55, 8 * cell, 0.07))
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=NAVYMAP, norm=plt.Normalize(0, 4)), cax=cax, orientation="horizontal")
    cb.set_ticks([0, 1, 2, 3, 4]), cb.set_label("-log10 P, matched seed sets")
    cb.outline.set_linewidth(0.5)
    legend = f"""
**Figure 6 (P. falciparum). What the map proposes around a set of genes the reader names.**

PRELIMINARY. Data {DATA_VERSION}. Every number from `parascape.seed_sets` (10,000 matched null draws per
question, 1,000 for the shuffled-seed control; evidence channels: behaviour across every view and the
integrated profile, and location (hyperLOPIT niche, signal peptide); the host-edge channel is not used because
the P. falciparum store holds 10 parasite-host edges, and no motifs are supplied).

Four questions, each given proteins with published experimental support: PTEX, the translocon of exported
proteins (EXP2, PTEX150, HSP101, PTEX88); MC, Maurer's cleft residents (SBP1, MAHRP1, REX1, PTP1); AMA1-RON, the
moving-junction proteins (AMA1, RON2, RON4, RON5); RH5, the RH5-CyRPA-RIPR invasion complex.

**(A)** Leave-one-out: each seed hidden in turn and searched for from the others, as the share of the genome it
outranks (1 = ranked first), blue; grey, the same check on matched random seed sets (the control). Medians:
{'; '.join(f"{shortq[r.question]} {r.loo_median:.2f} vs {r.control_median:.2f}" for r in S.itertuples())}.

**(B)** The eight highest-ranked candidates of each question (names where PlasmoDB has one, else the gene number),
colour -log10 of the candidate P against the 10,000 matched seed sets (P cannot go below 1/10,001, so the scale
ends at 4). Genes kept at q < 0.05 (Benjamini-Hochberg over the pool of 5,720):
{'; '.join(f"{shortq[r.question]} {r.kept_q05}" for r in S.itertuples())}.

The *Toxoplasma* figure 6 also classes each candidate against the ToxoDB annotation; without an experimental
P. falciparum annotation table in the store that class is not given.
"""
    save(fig, out, "figure_6", numbers, legend, {"summary": S, **{f"candidates_{shortq[q]}": cand[q] for q in qs}},
         source(work, "figure_6", "seeds"))


# ===================================================================================================== figure 7
def fig7(work, out):
    D = json.load(open(rd(work, "corpus", "corpus.json")))
    cov = pd.DataFrame(D["coverage"])
    AG = pd.read_csv(rd(work, "corpus", "agreement.csv"))
    dims = json.load(open(rd(work, "corpus", "dimensionality.json")))
    cas = pd.DataFrame(D["cascade"])
    from parascape import aggregate_corpus as AC
    sfs.apply_style()
    fig = sfs.figure(5.6, 4.9)
    exp = cov[cov.kind == "experiment"].sort_values("share_pct", ascending=False)
    ax = sfs.cond_axes(fig, 0.6, 3.05, len(exp), 1.4)
    ax.set_ylim(0, 100)
    sfs.cond_plot(ax, exp.share_pct.tolist(), colors=[sfs.BLUE if c in AC.GENE_SPECIFIC else sfs.CONTROL
                                                       for c in exp.category], kind="bar")
    ab = {"transcript": "RNA", "fitness": "Fitn.", "interaction": "Inter.", "protein_abundance": "Prot.",
          "translation": "Ribo.", "place": "Loc.", "modification": "Mod.", "structure_measured": "Struct.",
          "phenotype": "Phen.", "host_response": "Host", "chromatin": "Chrom."}
    tilt(ax, [ab.get(c, c) for c in exp.category])
    ax.set_yticks([0, 25, 50, 75, 100]), ax.set_ylabel("Genes measured (%)")
    sfs.panel_letter(fig, ax, "A")
    pg = pd.Series({int(k): v for k, v in D["per_gene_counts"].items()}).sort_index()
    ax = sfs.cond_axes(fig, 0.6 + len(exp) * sfs.SLOT_IN + 0.75, 3.05, len(pg), 1.4)
    xb = 0.6 + len(exp) * sfs.SLOT_IN + 0.75 + len(pg) * sfs.SLOT_IN
    sfs.cond_plot(ax, pg.tolist(), colors=[sfs.NAVY] + [sfs.LIGHTBLUE] * (len(pg) - 1), kind="bar")
    ax.set_xticks(range(len(pg))), ax.set_xticklabels([str(i) for i in pg.index], rotation=0)
    ax.set_xlabel("Gene-specific kinds"), ax.set_ylabel("Genes")
    sfs.panel_letter(fig, ax, "B")
    # C reproducibility
    groups = [("transcript (RNA-seq)", "within study"), ("transcript (RNA-seq)", "between studies"),
              ("protein (MS)", "between studies")]
    data = [AG[(AG.quantity == q) & (AG.pairing == p)].spearman.to_numpy(float) for q, p in groups]
    ax = sfs.cond_axes(fig, xb + 0.7, 3.05, 3, 1.4)
    ax.set_ylim(-0.05, 1.05)
    sfs.cond_plot(ax, data, colors=[sfs.CONTROL, sfs.BLUE, sfs.BLUE], many="violin")
    tilt(ax, ["RNA within", "RNA betw.", "MS betw."])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1]), ax.set_ylabel("Spearman (ρ)")
    sfs.panel_letter(fig, ax, "C")
    # D effective dimensionality
    ax = sfs.square_axes(fig, 0.6, 0.45, 1.65)
    for (k, v), c in zip(dims.items(), [sfs.BLUE, sfs.TEAL]):
        cum = np.asarray(v["cum"])
        x = np.arange(1, len(cum) + 1)
        ax.plot(x, cum * 100, color=c, lw=1, alpha=sfs.ALPHA)
        ax.plot(x, np.asarray(v["null_cum"]) * 100, color=c, lw=sfs.LINE_PT, ls=(0, (1.5, 1.5)), alpha=sfs.ALPHA)
    ax.set_xscale("log"), ax.set_ylim(0, 100), ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Components"), ax.set_ylabel("Variance explained (%)")
    colored_key(ax, [("RNA-seq", sfs.BLUE), ("arrays", sfs.TEAL)], x=0.97, y=0.25, dy=0.1, ha="right")
    sfs.panel_letter(fig, ax, "D")
    # E cascade
    ax = sfs.cond_axes(fig, 3.2, 0.75, len(cas), 1.4)
    ax.set_ylim(0, max(0.85, np.nanmax(cas.hi) * 1.08))
    sfs.cond_plot(ax, cas.r2.tolist(), colors=[sfs.BLUE] * len(cas), kind="bar")
    for i, r in cas.iterrows():
        ax.plot([i, i], [r.lo, r.hi], color="black", lw=sfs.LINE_PT)
        if np.isfinite(r.ceiling_r2):
            ax.plot([i - 0.3, i + 0.3], [r.ceiling_r2] * 2, color="black", lw=1)
    tilt(ax, ["RNA→ribo", "ribo→prot", "RNA→prot", "ribo|RNA"])
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8]), ax.set_ylabel("Spearman (r²)")
    sfs.panel_letter(fig, ax, "E")
    numbers = {k: D[k] for k in ("dark_genes", "genome", "dark_with_publication", "published_genes",
                                 "published_without_gene_specific", "reliability", "agreement_medians",
                                 "dimensionality")}
    numbers["coverage"] = exp[["category", "genes", "share_pct"]].to_dict("records")
    numbers["cascade"] = cas.to_dict("records")
    dm = D["dimensionality"]
    rl = D["reliability"]
    legend = f"""
**Figure 7 (P. falciparum). Questions answered only by aggregating the whole corpus.**

PRELIMINARY. Data {DATA_VERSION}. All numbers from `parascape.aggregate_corpus` (organism Pf).

**(A)** Share of the {D['genome']:,} P. falciparum 3D7 genes with at least one measurement in each kind of
experimental knowledge (`information_categories`, organism Pf; derived indicators, flags and zero counts are not
measurements, `aggregate_corpus.countable`, column list in data/). Blue, gene-specific kinds; grey, assays that
measure every gene by construction. Abbreviations: RNA, transcript level; Fitn., fitness (piggyBac, PlasmoGEM by
orthology); Inter., physical or proximity interaction; Prot., protein abundance; Ribo., ribosome profiling; Loc.,
localisation; Mod., post-translational modification; Struct., thermal stability.

**(B)** Genes by how many gene-specific kinds they have (seven are defined; P. falciparum has columns in five, none for perturbation phenotype or host response, so 4 is the most seen); navy, the dark genome:
{D['dark_genes']:,} genes with none, {D['dark_with_publication']} of them with a publication;
{D['published_without_gene_specific']} of the {D['published_genes']:,} published genes have no gene-specific
measurement.

**(C)** The reproducibility ceiling: gene-level Spearman between condition means of RNA-seq within one study
(grey, reference) and between studies (blue), and between MS re-search projects. Between-study reliability:
RNA-seq rho {rl['transcript']['rho']:.2f} ({rl['transcript']['lo']:.2f}-{rl['transcript']['hi']:.2f}), protein
rho {rl['protein_abundance']['rho']:.2f} ({rl['protein_abundance']['lo']:.2f}-{rl['protein_abundance']['hi']:.2f}).

**(D)** Cumulative variance of the gene x condition matrices (solid) against each gene permuted across
conditions (dotted): RNA-seq condition means, components for 50 / 90 %:
{dm['RNA-seq conditions']['pc50']} / {dm['RNA-seq conditions']['pc90']} (null
{dm['RNA-seq conditions']['null_pc50']:.0f} / {dm['RNA-seq conditions']['null_pc90']:.0f}); GPL15130 arrays
{dm['GPL15130 microarrays']['pc50']} / {dm['GPL15130 microarrays']['pc90']} (null
{dm['GPL15130 microarrays']['null_pc50']:.0f} / {dm['GPL15130 microarrays']['null_pc90']:.0f}).

**(E)** Transcript to ribosome to protein in schizonts: mRNA and ribosome footprints from the ribosome-profiling
study in the gene table (Caro et al. 2014), protein as the mean over the MS re-search projects. Bars, Spearman
r² with bootstrap 95 % intervals; black tick, the ceiling set by the between-study reliabilities. RNA→ribo, ribo→prot,
RNA→prot, and ribosome to protein beyond transcript (ribo|RNA). Only one ribosome-profiling study exists, so the
translation reliability and every ceiling involving it are not available and not drawn.

Not drawn: variance shares by study, strain, stage and host (no curated condition annotation for P. falciparum
runs yet), and dark genome by lineage (no lineage-specificity feature for P. falciparum).
"""
    save(fig, out, "figure_7", numbers, legend, {"panel_A": exp, "panel_B": pg.rename("genes").to_frame().rename_axis("kinds"),
                                                 "panel_C": AG, "panel_E": cas}, source(work, "figure_7", "corpus"))


# ===================================================================================================== S1 stability
def figS1(work, out):
    T = pd.read_csv(rd(work, "stability", "stability_table.csv"))
    per = json.load(open(rd(work, "stability", "stability.json")))
    sizes = [int(s) for s in T["consensus seeds"]]
    sfs.apply_style()
    fig = sfs.figure(5.6, 2.1)
    panels = [("A", "Pairwise ARI", [per[str(n)]["ari"] for n in sizes], (0, 1.0)),
              ("B", "Genes with stable\npartners (%)", [[100 * v for v in per[str(n)]["stable_share"]] for n in sizes],
               (0, 100)),
              ("C", "Reproducible\nclusters", [per[str(n)]["reproducible"] for n in sizes], None)]
    for i, (L, ylab, data, ylim) in enumerate(panels):
        ax = sfs.cond_axes(fig, 0.7 + i * (len(sizes) * sfs.SLOT_IN + 0.78), 0.5, len(sizes), 1.25)
        if ylim is None:
            top = max(max(per[str(n)]["clusters"]) for n in sizes)
            ylim = (0, top * 1.15)
        ax.set_ylim(*ylim)
        sfs.cond_plot(ax, data, colors=[sfs.BLUE] * len(sizes))
        if L == "A":
            ax.axhline(0.9, **sfs.REFLINE)
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
        if L == "C":
            for k, n in enumerate(sizes):
                ax.plot([k - 0.3, k + 0.3], [np.mean(per[str(n)]["clusters"])] * 2, color="black", lw=sfs.LINE_PT)
        ax.set_xticks(range(len(sizes))), ax.set_xticklabels([str(s) for s in sizes])
        if L == "C":
            ax.set_yticks([0, 10, 20, 30])
        ax.set_xlabel("Seeds"), ax.set_ylabel(ylab)
        sfs.panel_letter(fig, ax, L)
    numbers = {"table": T.to_dict("records"), "chosen_consensus": 500}
    r500 = T.set_index("consensus seeds").loc[500]
    legend = f"""
**Supplementary figure S1 (P. falciparum). Stability of the P. falciparum clustering against the size of its
consensus.**

PRELIMINARY. Data {DATA_VERSION}. As the *Toxoplasma* stability supplement (analysis/stability_2026_12_08):
the whitened integrated profile of figure 1, 15-nearest-neighbour graph, Leiden with the constant Potts model at
resolution 0.005, average-linkage consensus cut (`cluster_all.consensus_partition`); for each consensus size,
five consensus clusterings from disjoint seed sets; every value from `parascape.cluster_stability`.

**(A)** Adjusted Rand index between every pair of the five runs (10 pairs per size), bar at the mean; dotted
line ARI 0.9. **(B)** Genes whose cluster partners are at least 80 % the same between two runs. **(C)** Clusters
reproducible across runs (best match Jaccard >= 0.75 in every other run); black tick, clusters per run.

{md_table(T)}

The paper partition of the P. falciparum figures is the 500-seed run with base 0 (mean pairwise ARI
{r500['pairwise ARI mean']:.2f}, minimum {r500['ARI min']:.2f}).
"""
    save(fig, out, "figure_S1_stability", numbers, legend, {"stability": T}, source(work, "figure_S1", "stability"))


def md_table(T):
    head = '| ' + ' | '.join(T.columns) + ' |\n|' + '---|' * len(T.columns) + '\n'
    return head + '\n'.join('| ' + ' | '.join(str(v) for v in r) + ' |' for r in T.itertuples(index=False))


FIGS = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig5": fig5, "fig6": fig6, "fig7": fig7,
        "figS1": figS1}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", nargs="*", default=list(FIGS))
    a = ap.parse_args(argv)
    for f in a.only:
        FIGS[f](a.work, a.out)


if __name__ == "__main__":
    main()
