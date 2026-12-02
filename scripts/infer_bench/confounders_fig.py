"""Supplementary figure: the major confounding variables of the RNA-seq compendium, and how much of the
per-gene variance each normalisation removes (Einar, 2026-12-01).

Every run of the RNA-seq snapshot is annotated with the technical and biological variables that differ
between studies, read from the run metadata (ENA run report, BioSample attributes, GEO series matrix text,
the salmon run reports); a value that cannot be read is left unknown, never guessed. Each variable is
then scored, per gene, as the share of the gene variance across conditions it explains (adjusted R^2),
in each representation ParaScape can use:

  as measured          condition means of log2(TPM + 1) (`expression_views` QC and gene filter);
  centred within study each gene z-scored within its study;
  relative to control  log2 fold change against the curated study control
                       (parascape/data/contrast_reference_decisions.tsv);
  centred + control    the two together (each gene scaled to unit variance in each, then joined);
  housekeeping genes   every run rescaled by its mean log expression over the 100 genes whose expression
                       varies least between studies (lowest coefficient of variation of study means).

Single-cell (Xue et al. 2020, eLife 9:e54129, GEO GSE145800; per-cell phase as published): the share of
gene variance explained by the published cell-cycle phase, depth, mapping rate, plate and day, as
measured and after regressing out per-cell phase scores computed from the published phase genes.

Known biology: each bulk representation clustered alone with the ParaScape clustering (cluster_all),
and coarse sets (ribosome, proteasome, organelles) kept together over the size-matched null, as in
cluster_all_normalisation.py; shuffled genes as the reference.

Every number is computed by `parascape.confounders` (and `parascape.known_sets`); this script only runs the
stages, writes their outputs and draws (Einar 2026-12-01: figure data are the output of a parascape module).
Panel E reads the label benchmark table (`parascape.label_benchmark`, f1_per_label_long.csv), --label-bench.

Stages (resumable, each writes DATA/<stage>.DONE): annotate, variance, singlecell, biology, figure.

    PARASCAPE_CACHE=.../data-0.0.13.1-hostslots python scripts/infer_bench/confounders_fig.py --out DIR \
        [--stages annotate,variance] [--pilot] [--label-bench CSV]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from parascape import confounders as CF  # noqa: E402

NODES15 = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
STAGES = ("annotate", "variance", "singlecell", "biology", "figure")
#: held-out-genes label benchmark: F1 per label for each RNA-seq normalisation, all data combined
LABEL_BENCH = "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run/f1_per_label_long.csv"
FIGSTYLE = os.path.expanduser("~/.claude/skills/spacr-graphs")


# =========================================================================================== stages (thin)
def stage_annotate(out_root, out, log):
    ann = CF.annotate_snapshot(CF.SNAP, ena_dir=os.path.join(out_root, "data", "ena"), log=log)
    ann.to_csv(os.path.join(out, "data", "runs_annotated.csv"))
    log(f"annotated runs: { {k: int(ann[k].notna().sum()) for k, _n, _k in CF.CONFOUNDERS if k in ann} }")


def stage_variance(out, log, pilot=False, ann_path=None):
    d = os.path.join(out, "data")
    ann = pd.read_csv(ann_path or os.path.join(d, "runs_annotated.csv"), index_col=0)
    r = CF.variance_explained(ann, CF.SNAP, CF.DECISIONS, pilot_studies=25 if pilot else None, log=log)
    r["housekeeping"].to_csv(os.path.join(d, "housekeeping_cv.csv"))
    r["runs"].to_csv(os.path.join(d, "qc_runs.csv"))
    r["conditions"].to_csv(os.path.join(d, "conditions.csv"))
    json.dump(r["controls"], open(os.path.join(d, "controls.json"), "w"), indent=1)
    r["condition_annotation"].to_csv(os.path.join(d, "conditions_annotated.csv"))
    r["table"].to_csv(os.path.join(d, "variance_explained.csv"), index=False)
    r["per_gene"].to_parquet(os.path.join(d, "variance_per_gene.parquet"))
    json.dump(r["stats"], open(os.path.join(d, "variance_stats.json"), "w"), indent=1, default=float)
    log(r["table"].pivot(index="confounder", columns="representation", values="median_r2").round(3).to_string())
    for rep, F in r["frames"].items():
        F.astype(np.float32).to_parquet(os.path.join(d, f"rep_{rep}.parquet"))
    json.dump(r["scales"], open(os.path.join(d, "rep_scales.json"), "w"))


def stage_singlecell(out, log):
    nodes = pd.read_parquet(NODES15, columns=["gene_id", "cellcycle_phase"])
    res, pg = CF.singlecell_variance(CF.phase_gene_sets(nodes), log=log)
    res.to_csv(os.path.join(out, "data", "singlecell_variance.csv"), index=False)
    pg.to_parquet(os.path.join(out, "data", "singlecell_per_gene.parquet"))
    log(res.pivot_table(index=["dataset", "confounder"], columns="representation", values="median_r2").round(3).to_string())


def stage_biology(out, log, seeds=3):
    d = os.path.join(out, "data")
    path = os.path.join(d, "biology.csv")
    scales = json.load(open(os.path.join(d, "rep_scales.json")))
    frames = {r: pd.read_parquet(os.path.join(d, f"rep_{r}.parquet")) for r in ("measured", "centred", "control",
                                                                                 "housekeeping")}
    rows = pd.read_csv(path).to_dict("records") if os.path.exists(path) else []
    CF.known_biology(pd.read_parquet(NODES15), frames, scales, seeds=seeds, rows=rows, log=log,
                     on_row=lambda rr: pd.DataFrame(rr).to_csv(path, index=False))


# =========================================================================================== figure (plots only)
def _low_blue():
    """Sequential map, blue = low variance explained (Einar, figure 2A preference)."""
    from matplotlib.colors import LinearSegmentedColormap
    import spacr_figstyle as sfs
    return LinearSegmentedColormap.from_list("blue_low", [sfs.BLUE, sfs.LIGHTBLUE, "#EEF3F7"])


def _heat(fig, sfs, left, bottom, V, rows, cols, cell, cmap, norm, rowlabels=True):
    ax = sfs.heatmap_axes(fig, left, bottom, len(cols), len(rows), cell_in=cell)
    im = ax.imshow(V, cmap=cmap, norm=norm, aspect="equal", alpha=sfs.ALPHA, interpolation="nearest")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows if rowlabels else [""] * len(rows))
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    return ax, im


def _violins(ax, sfs, groups, colors, ylim):
    ax.set_ylim(*ylim)
    sfs.cond_plot(ax, groups, colors=colors, kind="violin", points=False)


def draw(out, log, label_bench=LABEL_BENCH):
    sys.path.insert(0, FIGSTYLE)
    import spacr_figstyle as sfs
    from matplotlib.colors import PowerNorm, LogNorm
    from matplotlib.patches import Patch
    sfs.apply_style()
    d = os.path.join(out, "data")
    stats = json.load(open(os.path.join(d, "variance_stats.json")))
    SV = pd.read_csv(os.path.join(d, "singlecell_variance.csv"))
    BIO = pd.read_csv(os.path.join(d, "biology.csv"))
    T = CF.figure_tables(pd.read_csv(os.path.join(d, "variance_explained.csv")),
                         pd.read_parquet(os.path.join(d, "variance_per_gene.parquet")), SV,
                         pd.read_parquet(os.path.join(d, "singlecell_per_gene.parquet")), BIO,
                         pd.read_csv(os.path.join(d, "runs_annotated.csv"), index_col=0),
                         pd.read_csv(label_bench) if label_bench and os.path.exists(label_bench) else None)
    A, scA, cover = T["A"], T["A_singlecell"], T["coverage"]
    A.to_csv(os.path.join(out, "panel_A_bulk_median_variance_pct.csv"))
    scA.to_csv(os.path.join(out, "panel_A_singlecell_median_variance_pct.csv"))
    SV.to_csv(os.path.join(out, "panel_A_singlecell_per_dataset.csv"), index=False)
    cover.to_csv(os.path.join(out, "confounder_coverage.csv"), index=False)

    W, H = 8.2, 8.1
    fig = sfs.figure(W, H)
    cell = 0.24
    cmap = _low_blue()
    hi = float(np.ceil(max(np.nanmax(A.to_numpy()), np.nanmax(scA.to_numpy())) / 10) * 10)
    norm = PowerNorm(0.4, vmin=0, vmax=hi)  # square-root-like: small shares stay readable next to study
    topA = H - 0.35
    axA, im = _heat(fig, sfs, 1.45, topA - len(A) * cell, A.to_numpy(float), list(A.index), list(A.columns), cell,
                    cmap, norm)
    sfs.panel_letter(fig, axA, "A", dx_in=1.40)
    axS, _ = _heat(fig, sfs, 4.55, topA - len(scA) * cell, scA.to_numpy(float), list(scA.index), list(scA.columns),
                   cell, cmap, norm)
    axA.set_title("Bulk RNA-seq", fontsize=sfs.FONT_PT)
    axS.set_title("Single cell", fontsize=sfs.FONT_PT)
    cbx = sfs.free_axes(fig, 5.15 + 0.2, topA - len(scA) * cell, 0.08, len(scA) * cell, kind="other")
    cb = fig.colorbar(im, cax=cbx)
    cb.set_label("Variance explained (%)")
    cb.set_ticks([t for t in (0, 1, 10, 20, 40, 60, 80) if t <= hi])
    cb.outline.set_visible(False)
    cb.solids.set_alpha(sfs.ALPHA)

    # ---- B: per-gene distributions, the three biggest confounders, as measured vs least confounded
    big, ticks = T["B_biggest"], T["B_best"]
    T["B"].to_csv(os.path.join(out, "panel_B_per_gene.csv"), index=False)
    groups, colors = [], []
    for name, best in ticks:
        for rep, col in (("As measured", sfs.CONTROL), (best, sfs.BLUE)):
            g = T["B"]
            groups.append(g[(g["confounder"] == name) & (g["representation"] == rep)]["variance_pct"].to_numpy())
            colors.append(col)
    rowB = topA - len(A) * cell
    hB = 0.95
    axB = sfs.cond_axes(fig, 4.55, rowB, len(groups), hB)
    _violins(axB, sfs, groups, colors, (-4, 104))
    axB.set_xticks([0.5 + 2 * i for i in range(len(big))])
    axB.set_xticklabels([t[0] for t in ticks], rotation=45, ha="right", rotation_mode="anchor")
    axB.set_ylabel("Variance explained (%)")
    sfs.panel_letter(fig, axB, "B")

    # ---- C: single cell, variance explained by the published phase, before / after regression
    T["C"].to_csv(os.path.join(out, "panel_C_per_gene.csv"), index=False)
    groups, colors = [], []
    for ds in CF.SC_DATASETS:
        for (_rep, rname), col in zip(CF.SC_REPS, (sfs.CONTROL, sfs.BLUE)):
            g = T["C"]
            groups.append(g[(g["dataset"] == ds) & (g["representation"] == rname)]["variance_pct"].to_numpy())
            colors.append(col)
    axC = sfs.cond_axes(fig, 6.45, rowB, len(groups), hB)
    _violins(axC, sfs, groups, colors, (-4, 104))
    axC.set_xticks([0.5 + 2 * i for i in range(len(CF.SC_DATASETS))])
    axC.set_xticklabels(list(CF.SC_DATASETS), rotation=45, ha="right", rotation_mode="anchor")
    axC.set_ylabel("By phase (%)")
    sfs.panel_letter(fig, axC, "C")
    fig.legend([Patch(color=sfs.CONTROL, alpha=sfs.ALPHA, lw=0), Patch(color=sfs.BLUE, alpha=sfs.ALPHA, lw=0)],
               ["As measured (ref.)", "Normalised"], loc="upper left", bbox_to_anchor=(4.55 / W, (rowB - 0.95) / H),
               ncol=2, handlelength=1.0, borderaxespad=0)

    # ---- D: known biology kept together, fold over the size-matched null
    D = T["D"]
    D.to_csv(os.path.join(out, "panel_D_fold_over_null.csv"))
    BIO.to_csv(os.path.join(out, "panel_D_per_seed.csv"), index=False)
    vals = D.to_numpy(float)
    lo = max(np.nanmin(vals[vals > 0]), 0.3)
    dnorm = LogNorm(vmin=min(lo, 0.5), vmax=max(np.nanmax(vals), 2))
    rowD = rowB - 1.3 - len(D) * cell
    axD, imD = _heat(fig, sfs, 5.9, rowD, vals, list(D.index), list(D.columns), cell,
                     "Blues", dnorm)
    sfs.panel_letter(fig, axD, "D", dx_in=5.9 - 4.13)
    cbd = sfs.free_axes(fig, 5.9 + len(D.columns) * cell + 0.08, rowD, 0.08, len(D) * cell,
                        kind="other")
    cbD = fig.colorbar(imD, cax=cbd)
    cbD.set_label("Kept together\n(fold over null)")
    cbD.outline.set_visible(False)
    cbD.solids.set_alpha(sfs.ALPHA)

    # ---- E: label prediction on held-out genes with each normalisation (all data combined)
    T["E"].to_csv(os.path.join(out, "panel_E_f1_per_label.csv"), index=False)
    E = {n: T["E"][T["E"]["representation"] == n]["f1"].to_numpy() for _k, _m, n in CF.NORM_E}
    axE = sfs.cond_axes(fig, 0.75, 1.25, len(E), 1.35)
    axE.set_ylim(-0.03, 1.0)
    sfs.cond_plot(axE, list(E.values()), colors=[sfs.BLUE] * len(E), kind="box", rng=np.random.default_rng(0))
    axE.set_xticks(range(len(E)))
    axE.set_xticklabels(list(E), rotation=45, ha="right", rotation_mode="anchor")
    axE.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axE.set_ylabel("F1 score")
    sfs.panel_letter(fig, axE, "E", dx_in=0.70)
    Estats = T["E_stats"]

    problems = sfs.check_figure(fig)
    log(f"check_figure: {problems if problems else 'no problems'}")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(out, f"supp_confounders.{ext}"), dpi=300)
    json.dump({"check_figure": [str(p) for p in problems], "biggest": list(big),
               "best": {t[0]: t[1] for t in ticks}}, open(os.path.join(out, "figure_check.json"), "w"), indent=1)
    write_legend(out, A, scA, cover, D, stats, ticks, SV, Estats)


def write_legend(out, A, scA, cover, D, stats, ticks, SV, Estats=None):
    shuffled = pd.read_csv(os.path.join(out, "data", "variance_explained.csv"))
    sh = shuffled[shuffled["confounder"] == "shuffled_study"].set_index("representation")["median_r2"] * 100
    cov = cover.set_index("confounder")
    n_line = "; ".join(f"{c}: {int(r.studies_scored)} studies, {int(r.conditions_scored)} conditions"
                       for c, r in cov.iterrows())
    best = "; ".join(f"{a}: {b.lower()}" for a, b in ticks)
    cells = SV.groupby("dataset")["cells"].first()
    txt = f"""PRELIMINARY (data snapshot of 2026-12-01; metadata parsed by rules, not yet checked study by study)

**Supplementary Figure. Confounding variables in the Toxoplasma RNA-seq compendium, and how much of each
the normalisations remove.**

**(A)** Median share of per-gene variance explained by each variable (adjusted R², %) in each representation
of the bulk compendium (left; {stats['runs_pass']} runs passing quality control, {stats['studies_pass']} studies,
{stats['conditions']} conditions, {stats['genes_evaluated']} genes) and of three single-cell datasets (right;
Xue et al., 2020, GEO GSE145800: RH {cells.get('RH (type I)', 0)} cells, ME49 {cells.get('ME49 (type II)', 0)} cells,
Pru {cells.get('Pru (type II)', 0)} cells; median over the datasets that record the variable). Bulk values are
computed over condition means (replicate runs averaged); a categorical variable is scored over the conditions
where it is known and each of its levels occurs at least twice, a numeric one as a linear fit. Representations:
*as measured*, log2(TPM + 1); *centred within study*, each gene z-scored within its study; *relative to control*,
log2 fold change against the curated control of the study ({stats['studies_with_control']} studies with a
control); *centred + control*, both representations joined, each gene scaled to unit variance in each;
*housekeeping genes*, each run shifted by its mean log expression over the {CF.N_HOUSEKEEPING} genes whose
study-mean TPM varies least between studies (lowest coefficient of variation; genes at ≥ 10 TPM in every study;
these genes are left out of the scores). A data-driven set was used because the published qPCR reference genes
of *Toxoplasma* are few and were validated in single conditions; in these data their coefficient-of-variation
ranks are {', '.join(f'{k} {int(v) if v is not None else "n/a"}' for k, v in stats['qpcr_reference_cv_rank'].items())}
of {stats['genes_with_cv']}. Single cell: *cell cycle regressed*, each gene minus a linear fit on five per-cell
phase scores (mean z-scored expression of the published phase genes of each phase, G1a, G1b, S, M and C; Xue et
al., 2020, supplementary file 3); scored on the {CF.SC_TOP_GENES} most variable genes outside the phase gene sets.
Study labels permuted over the conditions explain {sh.max():.2f} % or less in every representation (reference).
Number of studies and conditions per variable: {n_line}.
Variables: parasite strain type, life stage, host cell type and host species from the sample title,
BioSample attributes and GEO characteristics, else the study title (parasites in a cultured cell line with no
stage-conversion cue anywhere in the study were called tachyzoites; neurons and muscle cells excluded);
library prep (poly(A) selection or rRNA depletion) from the library protocol (ENA, GEO); strandedness from the
strand bias of the reads (salmon); sequencer and single / paired end from ENA; read length = bases / reads
(ENA); sequencing depth = log10 reads; mapping rate = % of reads mapped to the parasite + host transcriptome
(salmon); parasite read share = parasite-assigned reads / all reads; infection time = hours given in the sample
text (log2). Single cell: depth = reads per cell, mapping rate as published, plate / batch and day of
differentiation (days in alkaline medium) as published.

**(B)** Per-gene variance explained by the three variables that explain most as measured (grey, reference),
and in the representation that removes most of each (blue; {best}). Violins; black line, median.

**(C)** Per-gene variance explained by the published cell-cycle phase of each cell, as measured (grey,
reference) and after regressing out the phase scores (blue), in each single-cell dataset. Violins; black line,
median.

**(D)** Known biology kept together when the genes are clustered on each representation alone (ParaScape
default clustering, Leiden with the constant Potts model, resolution 0.005, 15 neighbours; three seeds). The folds
are about half those of the first version of this panel, which clustered with Louvain at 10 neighbours; the
default changed after the known-interaction search chose Leiden-CPM (with Louvain the package reproduces the first
values exactly). No representation keeps every set together best; as measured leads for ribosome, IMC
and the organelle ribosomes, relative to control for the proteasome. Share of within-set gene pairs placed in the same cluster, as fold over the same
share in the clustering with genes shuffled (size-matched null, 30 permutations); last column, a shuffled
clustering scored the same way (reference). The housekeeping column equals the as-measured one: the clustering
standardises every column, which removes a per-run shift. Sets: cytoplasmic ribosome (KEGG tgo03010, outside apicoplast and
mitochondrion), proteasome (KEGG tgo03050), inner membrane complex and glideosome, rhoptry and microneme
(product names), apicoplast and mitochondrial ribosomal proteins (hyperLOPIT). Log colour scale.

**(E)** Gene-label prediction on held-out genes (the untouched 20 % of gene families) by the ParaScape label
model with all data combined, for each RNA-seq normalisation; median/MAD is each column against the median and
median absolute deviation of the study controls. Box plots (median, interquartile range, 5-95 % whiskers) of the
F1 score over the n = {next(iter(Estats.values()))[2] if Estats else 11} labels (points). Mean F1:
{"; ".join(f"{k[0].lower() + k[1:]} {v[1]:.3f}" for k, v in (Estats or {}).items())}. The choice changes the mean F1 by
at most {(max(v[1] for v in Estats.values()) - min(v[1] for v in Estats.values())) if Estats else 0:.3f}.

Sources: ENA read-run reports (cached in data/ena/), BioSample attributes and GEO series matrices of the
ParaScape omics store; Xue Y, Theisen TC, Rastogi S, et al. A single-parasite transcriptional atlas of
*Toxoplasma gondii* reveals novel control of antigen expression. eLife 2020;9:e54129.
"""
    open(os.path.join(out, "legend.md"), "w").write(txt)


# =========================================================================================== main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default=",".join(STAGES))
    ap.add_argument("--pilot", action="store_true", help="first 25 studies only, into OUT/pilot")
    ap.add_argument("--label-bench", default=LABEL_BENCH, help="label benchmark f1_per_label_long.csv (panel E)")
    args = ap.parse_args(argv)
    stages = [s for s in args.stages.split(",") if s]
    bad = [s for s in stages if s not in STAGES]
    if bad:
        ap.error(f"unknown stage(s): {', '.join(bad)}")
    out = os.path.join(args.out, "pilot") if args.pilot else args.out
    os.makedirs(os.path.join(out, "data"), exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    for s in stages:
        marker = os.path.join(out, "data", f"{s}.DONE")
        if os.path.exists(marker) and s != "figure":
            log(f"{s}: done before")
            continue
        if s == "annotate":
            stage_annotate(args.out, out, log)
        elif s == "variance":
            stage_variance(out, log, pilot=args.pilot, ann_path=os.path.join(args.out, "data", "runs_annotated.csv"))
        elif s == "singlecell":
            stage_singlecell(out, log)
        elif s == "biology":
            stage_biology(out, log, seeds=1 if args.pilot else 3)
        elif s == "figure":
            draw(out, log, args.label_bench)
        open(marker, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log("all stages done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
