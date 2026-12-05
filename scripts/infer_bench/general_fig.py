#!/usr/bin/env python3
"""Figure: what the aggregated corpus reveals that no single study can.

Six panels, each one a question that needs many studies, many data types and many conditions at once:

    A  how much of the genome has ever been measured, by kind of knowledge, and how many genes have
       no gene-specific experiment of any kind -- the dark genome;
    B  the reproducibility ceiling: how well one study predicts another of the SAME quantity. This
       bounds every other number in the figure and in the paper, and panel E is read against it;
    C  what fraction of each data type's variance is study, strain, life stage, host cell, cell cycle;
    D  how many independent axes of variation the expression programme has across all conditions;
    E  how much of protein abundance is explained by transcript level and by ribosome occupancy, each
       step against its panel-B ceiling;
    F  whether the genes nothing is known about are the lineage-restricted ones, and whether that is
       separable from their having been studied less.

Every number comes from `parascape.aggregate_corpus`; this script only assembles the matrices, calls
it, writes the per-panel CSVs and draws. Resumable: each stage writes `data/<stage>.DONE`.

    python scripts/infer_bench/general_fig.py --out DIR --stages coverage,ceiling,variance,dims,cascade,blindspot,figure
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from parascape import aggregate_corpus as ag          # noqa: E402
from parascape import information_categories as ic    # noqa: E402

SKILL = "/home/carruthers/.claude/skills/spacr-graphs"
CACHE = os.environ.get("PARASCAPE_CACHE",
                       "/media/carruthers/mnt1/parascape_data/data-0.0.14.0")
#: The RNA-seq compendium as condition means, with every run annotated: built by the confounder
#: supplement and reused read-only here, so one annotation serves both figures.
RNA = "/media/carruthers/mnt2/parascape/confounders_fig/data"

# --------------------------------------------------------------------------- what each matrix is
#: Panel C asks the same five questions of every data type. These are the questions.
VARIABLES = (("study", "Study", "cat"), ("strain_type", "Strain", "cat"),
             ("life_stage", "Stage", "cat"), ("host_cell", "Host", "cat"),
             ("cell_cycle", "Cycle", "cat"))

#: Ribosome profiling: three studies, every sample a tachyzoite or a differentiating tachyzoite.
#: GSE99395 Holmes et al. (intracellular/extracellular), GSE129869 Hassan et al. (host confluence),
#: GSE245775 (eIF1.2 and differentiation).
RPF = {
    "rpf99395_intracellular_r1": ("GSE99395", "type I", "tachyzoite", "fibroblast"),
    "rpf99395_intracellular_r2": ("GSE99395", "type I", "tachyzoite", "fibroblast"),
    "rpf99395_extracellular_r1": ("GSE99395", "type I", "tachyzoite", "none"),
    "rpf99395_extracellular_r2": ("GSE99395", "type I", "tachyzoite", "none"),
    "rpf129869_confluent_r1": ("GSE129869", "type I", "tachyzoite", "fibroblast"),
    "rpf129869_confluent_r2": ("GSE129869", "type I", "tachyzoite", "fibroblast"),
    "rpf129869_confluent_r3": ("GSE129869", "type I", "tachyzoite", "fibroblast"),
    "rpf129869_subconfluent_r1": ("GSE129869", "type I", "tachyzoite", "fibroblast"),
    "rpf129869_subconfluent_r2": ("GSE129869", "type I", "tachyzoite", "fibroblast"),
    "rpf129869_subconfluent_r3": ("GSE129869", "type I", "tachyzoite", "fibroblast"),
    "rpf245775_parent_tachy_r1": ("GSE245775", "type II", "tachyzoite", "fibroblast"),
    "rpf245775_parent_tachy_r2": ("GSE245775", "type II", "tachyzoite", "fibroblast"),
    "rpf245775_parent_tachy_r3": ("GSE245775", "type II", "tachyzoite", "fibroblast"),
    "rpf245775_parent_prebrady_r1": ("GSE245775", "type II", "bradyzoite", "fibroblast"),
    "rpf245775_parent_prebrady_r2": ("GSE245775", "type II", "bradyzoite", "fibroblast"),
    "rpf245775_parent_prebrady_r3": ("GSE245775", "type II", "bradyzoite", "fibroblast"),
}
#: The tachyzoite arm of each ribosome-profiling study, for the cascade and for the ceiling.
RPF_TACHY = [c for c, v in RPF.items() if v[2] == "tachyzoite"]

#: Whole-parasite proteomes of tachyzoites, uniformly re-searched from PRIDE (`parascape.ms_genes`)
#: plus the one deposited total proteome. An IP, a proximity-labelling experiment, a secretome and a
#: subcellular fraction measure ENRICHMENT, not abundance, and are not comparable with these: the
#: registry's own admission rule, applied again here.
WHOLE_PROTEOME = {("PXD001042", "RH tachyzoite gel-band pools"),
                  ("PXD024210", "RHKu80 control"),
                  ("PXD024210", "FER2 conditional knockdown"),
                  ("PXD024210", "dominant-negative FER1"),
                  ("PXD024210", "tsDOC2 temperature-sensitive"),
                  ("PXD044588", "TMT_multiplex_Test1"),
                  ("PXD044588", "TMT_multiplex_Test2")}

#: Pooled CRISPR fitness screens: which screen each column came from, and in what host. Only ABSOLUTE
#: fitness scores; a difference between two of them (serum differential, glucose dependence, density
#: dependence, synthetic lethality) is a contrast and not the same quantity.
FIT = {
    "fit_invitro_hff": ("Sidik et al.", "fibroblast"),
    "fit_invivo_PE": ("in vivo screen", "mouse"),
    "fit_invivo_lung": ("in vivo screen", "mouse"),
    "fit_invivo_liver": ("in vivo screen", "mouse"),
    "fit_invivo_spleen": ("in vivo screen", "mouse"),
    "fit_invivo_heart": ("in vivo screen", "mouse"),
    "fit_invivo_brain": ("in vivo screen", "mouse"),
    "fit_naive_bmdm": ("macrophage screen", "macrophage"),
    "fit_ifng": ("macrophage screen", "macrophage"),
    "fit_lipid_rich_p8": ("lipid screen", "fibroblast"),
    "fit_lipid_limited_p8": ("lipid screen", "fibroblast"),
    "fit_lipid_rich_p4p5": ("lipid screen", "fibroblast"),
    "fit_lipid_limited_p4p5": ("lipid screen", "fibroblast"),
    "fit_complete_medium_2025": ("carbon source screen", "fibroblast"),
    "fit_no_glutamine": ("carbon source screen", "fibroblast"),
    "fit_no_glucose": ("carbon source screen", "fibroblast"),
    "fit_density_low": ("density screen", "fibroblast"),
    "fit_density_high": ("density screen", "fibroblast"),
    "crispr_gra17ko_phenotype": ("GRA17 screen", "fibroblast"),
    "oxidative_stress_screen_score": ("oxidative stress screen", "fibroblast"),
}

#: The screens run in UNPERTURBED fibroblast growth. Fitness in a mouse organ and fitness in a dish
#: are different quantities, so pooling them would charge a real biological difference to
#: irreproducibility; the ceiling is read on these.
FIT_MATCHED = ("fit_invitro_hff", "fit_complete_medium_2025", "fit_lipid_rich_p8",
               "fit_lipid_rich_p4p5", "fit_density_low", "crispr_gra17ko_phenotype",
               "oxidative_stress_screen_score")

#: Panel labels. Short, because long tick names widen every panel.
SHORT = {"transcript": "RNA", "translation": "Ribo.", "protein_abundance": "Prot.",
         "place": "Loc.", "fitness": "Fitn.", "modification": "Mod.",
         "interaction": "Inter.", "structure_measured": "Struct.", "chromatin": "Chrom.",
         "phenotype": "Phen.", "host_response": "Host", "function": "Funct.",
         "sequence": "Seq.", "domain": "Domain", "conservation": "Consv.",
         "structure_computed": "Fold"}


def log_to(path):
    fh = open(path, "a", buffering=1)

    def log(*a):
        print(*a)
        print(*a, file=fh)
    return log


def done(out, stage):
    open(os.path.join(out, "data", stage + ".DONE"), "w").write("ok\n")


def is_done(out, stage):
    return os.path.exists(os.path.join(out, "data", stage + ".DONE"))


# --------------------------------------------------------------------------- inputs
def nodes():
    n = pd.read_parquet(os.path.join(CACHE, "nodes.parquet"))
    return n


def gene_names():
    ident = pd.read_csv(os.path.join(CACHE, "toxodb_identity.tsv"), sep="\t")
    ident = ident.drop_duplicates("gene_id").set_index("gene_id")
    return ident.gene_name


def rna_matrix(representation="measured"):
    """The RNA-seq compendium as condition means, and the annotation of every condition."""
    M = pd.read_parquet(os.path.join(RNA, f"rep_{representation}.parquet"))
    ann = pd.read_csv(os.path.join(RNA, "conditions_annotated.csv")).set_index("column")
    ann = ann.reindex(M.columns)
    ann["cell_cycle"] = np.nan          # not resolvable in a bulk condition mean
    return M, ann


def rpf_matrix(n):
    M = n.set_index("gene_id")[list(RPF)]
    ann = pd.DataFrame({k: dict(zip(("study", "strain_type", "life_stage", "host_cell"), v))
                        for k, v in RPF.items()}).T
    ann["cell_cycle"] = np.nan
    return M, ann


def drop_imputed(dep: pd.DataFrame) -> pd.DataFrame:
    """Blank the imputed values of a deposited proteome.

    The deposit's own column name says `imputated`: genes the run did not detect were given a value
    drawn near the bottom of the intensity scale. Eighty-four genes share one value to two decimals.
    An imputed number is not a measurement, and left in it would be read here as a real low
    abundance, so every value equal to a column's modal low value is set missing.
    """
    out = dep.copy()
    for c in out.columns:
        v = out[c].dropna().round(2)
        if not len(v):
            continue
        mode = v.value_counts()
        if mode.iloc[0] >= 20:
            out.loc[out[c].round(2) == mode.index[0], c] = np.nan
    return out


def protein_matrix(repo, n):
    """Whole-tachyzoite proteomes: the uniform PRIDE re-search plus the deposited total proteome."""
    d = pd.read_parquet(os.path.join(repo, "parascape/data/ms_uniform/ms_condition_abundance.parquet"))
    d = d[[(p, c) in WHOLE_PROTEOME for p, c in zip(d.project, d.condition)]]
    wide = d.pivot_table(index="gene_id", columns=["project", "condition"], values="mean_log2")
    wide.columns = [f"{p}|{c}" for p, c in wide.columns]
    ann = pd.DataFrame({c: {"study": c.split("|")[0]} for c in wide.columns}).T
    dep = n.set_index("gene_id")[[c for c in n.columns
                                  if c.startswith("proteome_log2") and "_UT_" in c]]
    dep.columns = [f"PXD039400|UT_R{i + 1}" for i in range(dep.shape[1])]
    dep = drop_imputed(dep)
    M = wide.join(dep, how="outer")
    ann = pd.concat([ann, pd.DataFrame({c: {"study": "PXD039400"} for c in dep.columns}).T])
    ann = ann.reindex(M.columns)
    for extra in ("strain_type", "life_stage", "host_cell", "cell_cycle"):
        ann[extra] = np.nan
    ann["life_stage"] = "tachyzoite"
    return M, ann


def fitness_matrix(n):
    M = n.set_index("gene_id")[list(FIT)]
    ann = pd.DataFrame({k: {"study": v[0], "host_cell": v[1]} for k, v in FIT.items()}).T
    ann["strain_type"] = "type I"
    ann["life_stage"] = "tachyzoite"
    ann["cell_cycle"] = np.nan
    return M, ann


def singlecell_cellcycle():
    """The published per-cell cell-cycle variance of the three single-parasite datasets, as computed
    for the confounder supplement (Xue et al. 2020; phase scores from its supplementary file 3)."""
    p = os.path.join(RNA, "singlecell_variance.csv")
    if not os.path.exists(p):
        return None
    sc = pd.read_csv(p)
    sc = sc[(sc.representation == "measured") & (sc.confounder == "cell_cycle")]
    return sc


# --------------------------------------------------------------------------- stages
def stage_coverage(out, log):
    n = nodes()
    cov = ag.coverage(n)
    cov["label"] = [SHORT.get(c, c) for c in cov.category]
    cov.to_csv(os.path.join(out, "panel_A_coverage.csv"), index=False)
    per = ag.measurements_per_gene(n, ag.GENE_SPECIFIC)
    hist = per.value_counts().sort_index().rename("genes").reset_index()
    hist.columns = ["data_types", "genes"]
    hist.to_csv(os.path.join(out, "panel_A_types_per_gene.csv"), index=False)
    dark_all = ag.dark_genes(n, ag.EXPERIMENTAL)
    dark = ag.dark_genes(n, ag.GENE_SPECIFIC)
    names = gene_names()
    pd.DataFrame({"gene_id": dark, "gene_name": names.reindex(dark).to_numpy(),
                  "product": n.set_index("gene_id")["product"].reindex(dark).to_numpy()}
                 ).to_csv(os.path.join(out, "panel_A_dark_genes.csv"), index=False)
    ag.countable(n).to_csv(os.path.join(out, "panel_A_columns.csv"), index=False)
    json.dump({"genome": int(len(n)), "dark_any_experiment": int(len(dark_all)),
               "dark_gene_specific": int(len(dark)),
               "gene_specific_categories": list(ag.GENE_SPECIFIC),
               "experimental_categories": list(ag.EXPERIMENTAL)},
              open(os.path.join(out, "data", "coverage.json"), "w"), indent=1)
    log(f"coverage: genome {len(n)}, dark over all experiment {len(dark_all)}, "
        f"dark over gene-specific experiment {len(dark)}")
    done(out, "coverage")


def _types():
    """Every data type panels B-D are computed on: its matrix, its annotation, how to label it."""
    n = nodes()
    repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    M, ann = rna_matrix("measured")
    tachy = [c for c in M.columns if ann.loc[c, "life_stage"] == "tachyzoite"]
    out = [("transcript", "RNA-seq", M, ann, tachy),
           ("translation", "Ribosome profiling", *rpf_matrix(n), RPF_TACHY),
           ("protein_abundance", "Protein abundance", *protein_matrix(repo, n), None),
           ("fitness", "CRISPR fitness", *fitness_matrix(n), list(FIT_MATCHED))]
    return [(k, lab, Mx, an, (cols if cols is not None else list(Mx.columns)))
            for k, lab, Mx, an, cols in out]


def stage_ceiling(out, log):
    rows, rel = [], {}
    for key, label, M, ann, matched in _types():
        Mm = M[matched]
        study = ann.loc[matched, "study"]
        between = ag.agreement(Mm, study, within=False, min_genes=50, max_pairs_per_study=6)
        within = ag.agreement(Mm, study, within=True, min_genes=50, max_pairs_per_study=6)
        for frame, kind in ((within, "same study"), (between, "different studies")):
            f = frame.assign(data=label, category=key, comparison=kind)
            rows.append(f)
        r = ag.reliability(Mm, study, min_genes=50, max_pairs_per_study=6)
        rel[key] = r
        log(f"{label}: {len(matched)} samples, {study.nunique()} studies; "
            f"between-study rho {r['rho']:.3f} [{r['lo']:.3f}-{r['hi']:.3f}] "
            f"over {r['study_pairs']} study pairs; within-study median "
            f"{within.spearman.median() if len(within) else float('nan'):.3f}")
    pairs = pd.concat(rows, ignore_index=True)
    pairs.to_csv(os.path.join(out, "panel_B_pairs.csv"), index=False)
    json.dump(rel, open(os.path.join(out, "data", "ceiling.json"), "w"), indent=1)
    done(out, "ceiling")


def stage_variance(out, log):
    rows = []
    for key, label, M, ann, _matched in _types():
        v = ag.variance_shares(M, ann, VARIABLES, label=label)
        perm = ag.permuted_variance(M, ann, "study", "cat", draws=10)
        v["permuted_study_pct"] = perm
        rows.append(v)
        log(f"{label}: " + "; ".join(
            f"{r.variable} {r.median_pct:.2f}%" if np.isfinite(r.median_pct)
            else f"{r.variable} n/e ({r.reason})" for r in v.itertuples())
            + f"; permuted study {perm:.3f}%")
    sc = singlecell_cellcycle()
    if sc is not None:
        rows.append(pd.DataFrame([{"data": "Single parasite", "variable": "Cycle",
                                   "median_pct": 100.0 * sc.median_r2.median(),
                                   "levels": int(len(sc)), "samples": int(sc.cells.sum()),
                                   "genes": 2000, "reason": "",
                                   "permuted_study_pct": np.nan}]))
        for var in ("Study", "Strain", "Stage", "Host"):
            rows.append(pd.DataFrame([{"data": "Single parasite", "variable": var,
                                       "median_pct": np.nan, "levels": 0,
                                       "samples": int(sc.cells.sum()), "genes": 2000,
                                       "reason": "one study, one stage, one host cell",
                                       "permuted_study_pct": np.nan}]))
        log(f"single parasite: cell cycle {100.0 * sc.median_r2.median():.2f}% "
            f"over {len(sc)} datasets")
    pd.concat(rows, ignore_index=True).to_csv(os.path.join(out, "panel_C_variance.csv"), index=False)
    done(out, "variance")


def stage_dims(out, log):
    rows, curves = [], {}
    for key, label, M, ann, _matched in _types():
        d = ag.effective_dimensionality(M, n_shuffle=5)
        rows.append({"data": label, "category": key, "genes": d["genes"], "samples": d["samples"],
                     "pc50": d["pc50"], "pc90": d["pc90"], "participation": d["participation"],
                     "null_pc50": d["null_pc50"], "null_pc90": d["null_pc90"],
                     "null_participation": d["null_participation"], "draws": d["draws"]})
        curves[label] = (d["cum"], d["null_cum"])
        log(f"{label}: {d['genes']} genes x {d['samples']} samples; "
            f"{d['pc90']} components for 90% (null {d['null_pc90']:.0f}), "
            f"participation ratio {d['participation']:.1f} (null {d['null_participation']:.1f})")
    Mc, annc = rna_matrix("centred")
    dc = ag.effective_dimensionality(Mc, n_shuffle=5)
    rows.append({"data": "RNA-seq, centred within study", "category": "transcript",
                 "genes": dc["genes"], "samples": dc["samples"], "pc50": dc["pc50"],
                 "pc90": dc["pc90"], "participation": dc["participation"],
                 "null_pc50": dc["null_pc50"], "null_pc90": dc["null_pc90"],
                 "null_participation": dc["null_participation"], "draws": dc["draws"]})
    curves["RNA-seq, centred within study"] = (dc["cum"], dc["null_cum"])
    log(f"RNA-seq centred within study: {dc['pc90']} components for 90% "
        f"(null {dc['null_pc90']:.0f}), participation ratio {dc['participation']:.1f}")
    pd.DataFrame(rows).to_csv(os.path.join(out, "panel_D_dimensionality.csv"), index=False)
    long = []
    for label, (cum, null) in curves.items():
        for i, (c, nu) in enumerate(zip(cum, null), start=1):
            long.append({"data": label, "component": i, "cumulative": c, "null_cumulative": nu})
    pd.DataFrame(long).to_csv(os.path.join(out, "panel_D_curves.csv"), index=False)
    done(out, "dims")


def _consensus(M: pd.DataFrame, study: pd.Series) -> pd.Series:
    """One level per gene: z-scored within each study, then averaged over studies.

    Scaling inside the study is what makes the studies comparable at all -- they differ in
    normalisation and in dynamic range -- and it is why the ceiling for this quantity is the
    Spearman-Brown reliability of a mean of that many studies, not of one.
    """
    parts = []
    for s in pd.unique(study.dropna()):
        cols = [c for c in M.columns if study.get(c) == s]
        v = M[cols].mean(axis=1)
        parts.append((v - v.mean()) / v.std())
    return pd.concat(parts, axis=1).mean(axis=1)


def stage_cascade(out, log):
    rel = json.load(open(os.path.join(out, "data", "ceiling.json")))
    n = nodes()
    repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    Mr, annr = rna_matrix("measured")
    tachy = [c for c in Mr.columns if annr.loc[c, "life_stage"] == "tachyzoite"]
    tx = _consensus(Mr[tachy], annr.loc[tachy, "study"])
    k_tx = annr.loc[tachy, "study"].nunique()

    Mp, annp = rpf_matrix(n)
    rb = _consensus(Mp[RPF_TACHY], annp.loc[RPF_TACHY, "study"])
    k_rb = annp.loc[RPF_TACHY, "study"].nunique()

    Mq, annq = protein_matrix(repo, n)
    pr = _consensus(Mq, annq["study"])
    k_pr = annq["study"].nunique()

    eff = {k: ag.spearman_brown(rel[k]["rho"], kk)
           for k, kk in (("transcript", k_tx), ("translation", k_rb), ("protein_abundance", k_pr))}
    c = ag.cascade(tx, rb, pr, eff)
    c["ceiling_source"] = ("between-study Spearman of each quantity (panel B), raised to the "
                           "reliability of a mean of its studies (Spearman-Brown)")
    c.to_csv(os.path.join(out, "panel_E_cascade.csv"), index=False)
    names = gene_names()
    plain = pd.Series(ag.np.nan, index=names.index) if False else names.copy()
    missing = plain.isna()
    plain[missing] = [g.split("_")[-1] for g in plain.index[missing]]
    ex = ag.residual_extremes(tx, pr, plain, n=6)
    ex.to_csv(os.path.join(out, "panel_E_extremes.csv"))
    pd.DataFrame({"transcript": tx, "ribosome": rb, "protein": pr}).to_csv(
        os.path.join(out, "panel_E_levels.csv"))
    json.dump({"studies_averaged": {"transcript": int(k_tx), "translation": int(k_rb),
                                    "protein_abundance": int(k_pr)},
               "single_study_rho": {k: rel[k]["rho"] for k in eff},
               "consensus_reliability": eff},
              open(os.path.join(out, "data", "cascade.json"), "w"), indent=1)
    for r in c.itertuples():
        log(f"{r.step}: rho2 {r.r2:.3f} [{r.lo:.3f}-{r.hi:.3f}] on n={r.n}; "
            f"ceiling {r.ceiling_r2:.3f}; "
            f"{r.explainable_pct:.0f}% of the explainable variance"
            if np.isfinite(r.r2) else f"{r.step}: {r.reason}")
    log("extremes, less protein than transcript: "
        + ", ".join(str(x) for x in ex[ex.side.str.startswith("less")].gene_name))
    log("extremes, more protein than transcript: "
        + ", ".join(str(x) for x in ex[ex.side.str.startswith("more")].gene_name))
    done(out, "cascade")


#: Phylogenetic depth per gene, from the dedicated lineage-specificity feature (built 2026-12-03;
#: five levels over Sarcocystidae, Eimeriidae, other Apicomplexa and a eukaryote outgroup). One
#: operation, one implementation: this figure does not compute a phyletic profile of its own.
LINEAGE = ("/media/carruthers/mnt2/parascape/strain_lineage_features_2026_12_03/"
           "strain_lineage_features.tsv")
LINEAGE_ORDER = ["Eukaryota beyond Apicomplexa", "Apicomplexa beyond Coccidia", "Coccidia",
                 "Sarcocystidae", "Toxoplasma gondii only"]
LINEAGE_SHORT = {"Eukaryota beyond Apicomplexa": "Eukar.", "Apicomplexa beyond Coccidia": "Apicom.",
                 "Coccidia": "Coccid.", "Sarcocystidae": "Sarco.",
                 "Toxoplasma gondii only": "Toxo."}


def lineage_classes(n: pd.DataFrame) -> pd.Series:
    """How deep each gene's orthologs reach, from the lineage-specificity feature."""
    d = pd.read_csv(LINEAGE, sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    return d.lineage_depth_name.reindex(n.gene_id.to_numpy())


def stage_blindspot(out, log):
    n = nodes()
    dark = ag.dark_genes(n, ag.GENE_SPECIFIC)
    cls = lineage_classes(n)
    papers = n.set_index("gene_id").n_publications.fillna(0)
    strata = pd.Series(np.where(papers > 0, "named in a paper", "never named"), index=cls.index)
    a = ag.darkness_by_class(dark, cls, reference=LINEAGE_ORDER[0])
    b = ag.darkness_by_class(dark, cls, reference=LINEAGE_ORDER[0], strata=strata)
    tab = pd.concat([a, b], ignore_index=True)
    tab["q"] = ag.bh(tab.p)
    tab.to_csv(os.path.join(out, "panel_F_blindspot.csv"), index=False)
    for r in tab.itertuples():
        log(f"{r.stratum} / {r._2}: {r.dark}/{r.genes} dark = {r.dark_pct:.1f}% "
            f"[{r.dark_pct_lo:.1f}-{r.dark_pct_hi:.1f}]"
            + (f", p = {r.p:.2g}, q = {r.q:.2g}" if np.isfinite(r.p) else " (reference)"))
    rows = [{"result": f"dark genome enriched in {r._2} genes ({r.stratum})",
             "module": "aggregate_corpus.darkness_by_class",
             "discovery": "a lineage class has a different share of genes with no gene-specific "
                          "experiment than the broadly conserved class",
             "null": "the broadly conserved class, Fisher exact",
             "family": "corpus-level questions", "kind": "annotation",
             "errors": int(r.dark), "cases": int(r.genes), "fdr": "", "fdr_lo": "", "fdr_hi": "",
             "status": "p and q only: a share, not a call set",
             "corrected_within": "BH over the six Fisher tests of this panel",
             "corrected_across": "to be pooled into q_paper by the FDR audit",
             "note": f"p = {r.p:.3g}, q = {r.q:.3g}; dark share {r.dark_pct:.1f}%"}
            for r in tab.itertuples() if np.isfinite(r.p)]
    pd.DataFrame(rows).to_csv(os.path.join(out, "fdr_rows_general.csv"), index=False)
    done(out, "blindspot")


# --------------------------------------------------------------------------- the figure
def draw(out, log):
    sys.path.insert(0, SKILL)
    import spacr_figstyle as sfs
    sfs._FONT_DIRS = ("/home/carruthers/.local/share/fonts",
                      "/home/carruthers/.local/share/fonts/open_sans")
    sfs.apply_style()
    import matplotlib.pyplot as plt
    from matplotlib import cm, colors as mcolors
    from parascape import figstyle as pfs

    cov = pd.read_csv(os.path.join(out, "panel_A_coverage.csv"))
    hist = pd.read_csv(os.path.join(out, "panel_A_types_per_gene.csv"))
    pairs = pd.read_csv(os.path.join(out, "panel_B_pairs.csv"))
    var = pd.read_csv(os.path.join(out, "panel_C_variance.csv"))
    dims = pd.read_csv(os.path.join(out, "panel_D_dimensionality.csv"))
    curves = pd.read_csv(os.path.join(out, "panel_D_curves.csv"))
    casc = pd.read_csv(os.path.join(out, "panel_E_cascade.csv"))
    lev = pd.read_csv(os.path.join(out, "panel_E_levels.csv"), index_col=0)
    ex = pd.read_csv(os.path.join(out, "panel_E_extremes.csv"), index_col=0)
    blind = pd.read_csv(os.path.join(out, "panel_F_blindspot.csv"))
    meta = json.load(open(os.path.join(out, "data", "coverage.json")))

    S = sfs.SLOT_IN
    BW = sfs.BAR_FRAC                      # one bar width, in slot units: the same in every panel
    H = 1.10                               # one plot-area height, shared by rows 1 and 2
    HE = 1.30                              # row 3, the headline panel
    fig = sfs.figure(8.27, 6.25)
    axes = {}

    def tick(ax, i, v, half=BW / 2):
        ax.plot([i - half, i + half], [v, v], color="black", lw=sfs.LINE_PT,
                solid_capstyle="butt")

    # ================================================= row 1: A (coverage) and B (ceiling)
    exp = cov[cov.kind == "experiment"].sort_values("share_pct", ascending=False)
    axA = sfs.cond_axes(fig, 0.56, 4.70, len(exp), H)
    axes["A"] = axA
    xs = np.arange(len(exp))
    gene_specific = set(ag.GENE_SPECIFIC)
    axA.bar(xs, exp.share_pct, width=BW, linewidth=0, alpha=sfs.ALPHA,
            color=[sfs.BLUE if c in gene_specific else sfs.CONTROL for c in exp.category])
    axA.set_xticks(xs)
    axA.set_xticklabels([SHORT.get(c, c) for c in exp.category], rotation=45, ha="right",
                        rotation_mode="anchor")
    axA.set_ylim(-4, 104)
    axA.set_yticks([0, 25, 50, 75, 100])
    axA.set_ylabel("Genes measured (%)")
    axA.set_xlim(-0.5, len(exp) - 0.5)
    axA.text(0.97, 0.97, "gene-specific", color=sfs.BLUE, fontsize=sfs.SMALL_PT,
             ha="right", va="top", transform=axA.transAxes)
    axA.text(0.97, 0.83, "genome-wide", color=sfs.CONTROL, fontsize=sfs.SMALL_PT,
             ha="right", va="top", transform=axA.transAxes)

    axA2 = sfs.cond_axes(fig, 0.56 + len(exp) * S + 0.58, 4.70, len(hist), H)
    axes["A2"] = axA2
    hx = np.arange(len(hist))
    axA2.bar(hx, hist.genes, width=BW, linewidth=0, alpha=sfs.ALPHA,
             color=[sfs.NAVY if t == 0 else sfs.CONTROL for t in hist.data_types])
    axA2.set_xticks(hx)
    axA2.set_xticklabels([str(t) for t in hist.data_types])
    axA2.set_xlabel("Gene-specific data types")
    axA2.set_ylabel("Genes")
    axA2.set_ylim(0, hist.genes.max() * 1.22)
    axA2.set_yticks([0, 1000, 2000])
    axA2.set_xlim(-0.5, len(hist) - 0.5)
    axA2.annotate(f"n = {meta['dark_gene_specific']}", (0, hist.genes.iloc[0]),
                  xytext=(-0.3, hist.genes.max() * 1.02), textcoords="data", fontsize=sfs.SMALL_PT,
                  ha="left", va="bottom",
                  arrowprops=dict(arrowstyle="-", lw=sfs.LINE_PT, color="black"))

    order = ["RNA-seq", "Ribosome profiling", "Protein abundance", "CRISPR fitness"]
    SHORTD = {"RNA-seq": "RNA", "Ribosome profiling": "Ribo.", "Protein abundance": "Prot.",
              "CRISPR fitness": "Fitn."}
    groups, colours, ticks = [], [], []
    for d in order:
        for kind, colour in (("same study", sfs.CONTROL), ("different studies", sfs.BLUE)):
            groups.append(pairs[(pairs.data == d) & (pairs.comparison == kind)].spearman.to_numpy())
            colours.append(colour)
            ticks.append("same" if kind == "same study" else "diff.")
    axB = sfs.cond_axes(fig, 0.56 + len(exp) * S + 0.58 + len(hist) * S + 0.66, 4.70,
                        len(groups), H)
    axes["B"] = axB
    axB.set_ylim(-0.06, 1.06)
    sfs.cond_plot(axB, groups, colours, kind="box", points=False)
    axB.set_xticks(range(len(groups)))
    axB.set_xticklabels(ticks, rotation=45, ha="right", rotation_mode="anchor")
    axB.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_ylabel("Spearman (" + r"$\rho$" + ")")
    for i, d in enumerate(order):
        sfs.group_line(axB, 2 * i, 2 * i + 1, SHORTD[d], y_axes=-0.42)

    # ================================================= row 2: C, D, F
    rows_c = ["RNA-seq", "Ribosome profiling", "Single parasite", "Protein abundance",
              "CRISPR fitness"]
    cols_c = [v[1] for v in VARIABLES]
    V = np.full((len(rows_c), len(cols_c)), np.nan)
    for i, r in enumerate(rows_c):
        for j, c in enumerate(cols_c):
            m = var[(var.data == r) & (var.variable == c)]
            if len(m):
                V[i, j] = m.median_pct.iloc[0]
    axC = sfs.heatmap_axes(fig, 0.82, 2.77, len(cols_c), len(rows_c), cell_in=0.22)
    axes["C"] = axC
    cmap = plt.get_cmap("YlGnBu").copy()
    norm = mcolors.PowerNorm(0.45, 0, 70)
    axC.imshow(np.ma.masked_invalid(V), cmap=cmap, norm=norm, alpha=sfs.ALPHA, aspect="equal")
    axC.set_xticks(range(len(cols_c)))
    axC.set_xticklabels(cols_c, rotation=45, ha="right", rotation_mode="anchor")
    axC.set_yticks(range(len(rows_c)))
    axC.set_yticklabels(["RNA", "Ribo.", "Single", "Protein", "Fitness"])
    axC.tick_params(length=0)
    sfs.mark_undefined(axC, [(i, j) for i in range(len(rows_c)) for j in range(len(cols_c))
                             if not np.isfinite(V[i, j])])
    pos = axC.get_position()
    cax = fig.add_axes([pos.x1 + 0.010, pos.y0, 0.009, pos.height])
    fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cax.set_ylabel("Variance explained (%)", labelpad=2)
    cax.set_yticks([0, 20, 40, 60])
    for s in cax.spines.values():
        s.set_linewidth(sfs.LINE_PT)

    axD = sfs.square_axes(fig, 2.98, 2.77, H)
    axes["D"] = axD
    for label, colour in (("RNA-seq", sfs.BLUE), ("RNA-seq, centred within study", sfs.TEAL)):
        c = curves[curves.data == label]
        axD.plot(c.component, 100 * c.cumulative, color=colour, lw=sfs.LINE_PT, alpha=sfs.ALPHA)
        axD.plot(c.component, 100 * c.null_cumulative, color=sfs.CONTROL, lw=sfs.LINE_PT,
                 alpha=sfs.ALPHA, ls=(0, (1.5, 1.5)))
    axD.set_xlim(0, 200)
    axD.set_ylim(0, 102)
    axD.set_xticks([0, 50, 100, 150, 200])
    axD.set_yticks([0, 25, 50, 75, 100])
    axD.set_xlabel("Principal component")
    axD.set_ylabel("Cumulative variance (%)")
    # two keys fit between the within-study curve and the dotted shuffled line; the dotted line itself
    # (shuffled genes, grey) is named in the legend -- a third key here always sat on the line or a curve
    for k, (txt, colour) in enumerate((("as measured", sfs.BLUE), ("within study", sfs.TEAL))):
        axD.text(0.97, 0.62 - 0.145 * k, txt, color=colour, fontsize=sfs.SMALL_PT,
                 ha="right", va="top", transform=axD.transAxes)

    dd = dims[dims.data.isin(order)].set_index("data").reindex(order)
    axD2 = sfs.cond_axes(fig, 4.62, 2.77, len(dd), H)
    axes["D2"] = axD2
    dx = np.arange(len(dd))
    axD2.bar(dx, dd.pc90, width=BW, color=sfs.BLUE, alpha=sfs.ALPHA, linewidth=0)
    for i, v in enumerate(dd.null_pc90):
        tick(axD2, i, v)
    axD2.set_yscale("log")
    axD2.set_ylim(1, 1500)
    axD2.set_yticks([1, 10, 100, 1000])
    axD2.set_xticks(dx)
    axD2.set_xticklabels([SHORTD[d] for d in order], rotation=45, ha="right", rotation_mode="anchor")
    axD2.set_ylabel("Components for 90 %")
    axD2.set_xlim(-0.5, len(dd) - 0.5)

    classes = LINEAGE_ORDER
    strata = ["all genes", "never named"]
    shade = ["#B8D6E8", "#8FC0DC", sfs.LIGHTBLUE, sfs.BLUE]
    CCOL = {classes[0]: sfs.CONTROL}
    CCOL.update({c: shade[i] for i, c in enumerate(classes[1:])})
    CTICK = LINEAGE_SHORT
    fx, fc, fv, flo, fhi, fticks = [], [], [], [], [], []
    for s in strata:
        for c in classes:
            m = blind[(blind.stratum == s) & (blind["class"] == c)]
            if not len(m):
                continue
            fx.append(len(fx))
            fv.append(m.dark_pct.iloc[0])
            flo.append(m.dark_pct_lo.iloc[0])
            fhi.append(m.dark_pct_hi.iloc[0])
            fc.append(CCOL[c])
            fticks.append(CTICK[c])
    axF = sfs.cond_axes(fig, 5.86, 2.77, len(fx), H)
    axes["F"] = axF
    axF.bar(fx, fv, width=BW, color=fc, alpha=sfs.ALPHA, linewidth=0)
    axF.errorbar(fx, fv, yerr=[np.array(fv) - np.array(flo), np.array(fhi) - np.array(fv)],
                 fmt="none", ecolor="black", elinewidth=sfs.LINE_PT, capsize=0)
    axF.set_xticks(fx)
    axF.set_xticklabels(fticks, rotation=45, ha="right", rotation_mode="anchor")
    axF.set_ylabel("Dark genes (%)")
    axF.set_ylim(-0.5, 12.5)
    axF.set_yticks([0, 3, 6, 9, 12])
    axF.set_xlim(-0.5, len(fx) - 0.5)
    for k, s in enumerate(strata):
        nc = len(classes)
        sfs.group_line(axF, nc * k, nc * k + nc - 1, {"all genes": "all",
                                                      "never named": "unnamed"}[s], y_axes=-0.42)
        m = blind[(blind.stratum == s) & (blind["class"] == classes[-1])]
        if len(m) and np.isfinite(m.p.iloc[0]):
            sfs.bracket(axF, nc * k, nc * k + nc - 1, 11.0,
                        f"p = {m.p.iloc[0]:.0e}")

    # ================================================= row 3: E, the headline question
    steps = [("transcript", "ribosome", "Transcript to ribosome",
              "Transcript level (z)", "Ribosome occupancy (z)", False),
             ("ribosome", "protein", "Ribosome to protein",
              "Ribosome occupancy (z)", "Protein abundance (z)", False),
             ("transcript", "protein", "Transcript to protein",
              "Transcript level (z)", "Protein abundance (z)", True)]
    lefts = [0.62, 2.52, 4.42]
    for (a, b, _name, xlab, ylab, label_them), left in zip(steps, lefts):
        key = "E" if left == lefts[0] else f"E{lefts.index(left) + 1}"
        axe = sfs.square_axes(fig, left, 0.78, HE)
        axes[key] = axe
        j = lev.dropna(subset=[a, b])
        axe.scatter(j[a], j[b], s=1.2, color=sfs.BACKGROUND, alpha=sfs.ALPHA, linewidths=0,
                    rasterized=True)
        axe.set_xlabel(xlab)
        axe.set_ylabel(ylab)
        lim = (-3.6, 3.6)
        axe.set_xlim(*lim)
        axe.set_ylim(*lim)
        axe.set_xticks([-3, -1.5, 0, 1.5, 3])
        axe.set_yticks([-3, -1.5, 0, 1.5, 3])
        if label_them:
            pts, labels, lcol = [], [], []
            keep = pd.concat([ex[ex.side.str.startswith("less")].head(3),
                              ex[ex.side.str.startswith("more")].head(2)])
            for r in keep.itertuples():
                if r.Index in j.index and pd.notna(r.gene_name):
                    pts.append((j[a][r.Index], j[b][r.Index]))
                    labels.append(str(r.gene_name))
                    lcol.append(sfs.MAGENTA if str(r.side).startswith("less") else sfs.NAVY)
            axe.scatter([p[0] for p in pts], [p[1] for p in pts], s=4.0, color=lcol,
                        alpha=sfs.ALPHA, linewidths=0)
            pfs.place_labels(axe, fig, pts, labels, lcol, fontsize=sfs.SMALL_PT)

    axE4 = sfs.cond_axes(fig, 6.45, 0.78, len(casc), HE)
    axes["E4"] = axE4
    cx = np.arange(len(casc))
    axE4.bar(cx, casc.r2, width=BW, color=sfs.BLUE, alpha=sfs.ALPHA, linewidth=0)
    axE4.errorbar(cx, casc.r2, yerr=[casc.r2 - casc.lo, casc.hi - casc.r2], fmt="none",
                  ecolor="black", elinewidth=sfs.LINE_PT, capsize=0)
    for i, v in enumerate(casc.ceiling_r2):
        tick(axE4, i, v)
    axE4.set_xticks(cx)
    axE4.set_xticklabels(["RNA-rb.", "rb.-pro.", "RNA-pro.", "rb. extra"], rotation=45,
                         ha="right", rotation_mode="anchor")
    axE4.set_ylabel("Spearman (" + r"$\rho^2$" + ")")
    axE4.set_ylim(-0.035, 1.08)
    axE4.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axE4.set_xlim(-0.5, len(casc) - 0.5)
    axE4.text(0.97, 0.80, "ceiling", color="black", fontsize=sfs.SMALL_PT,
              ha="right", va="top", transform=axE4.transAxes)

    for letter in ("A", "B", "C", "D", "E", "F"):
        sfs.panel_letter(fig, axes[letter], letter)

    base = os.path.join(out, "fig_general_v1")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(base + "." + ext, dpi=300, facecolor="white")
    problems = sfs.check_figure(fig)
    json.dump(problems, open(os.path.join(out, "figure_check.json"), "w"), indent=1)
    for p in problems:
        log("CHECK: " + str(p))
    log(f"wrote {base}.png/.pdf/.svg; {len(problems)} check lines")
    plt.close(fig)
    done(out, "figure")




STAGES = {"coverage": stage_coverage, "ceiling": stage_ceiling, "variance": stage_variance,
          "dims": stage_dims, "cascade": stage_cascade, "blindspot": stage_blindspot,
          "figure": draw}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(allow_abbrev=False)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default=",".join(STAGES))
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    wanted = [s for s in a.stages.split(",") if s]
    unknown = [s for s in wanted if s not in STAGES]
    if unknown:
        ap.error("unknown stage(s): " + ", ".join(unknown))
    os.makedirs(os.path.join(a.out, "data"), exist_ok=True)
    log = log_to(os.path.join(a.out, "run.log"))
    for s in wanted:
        if is_done(a.out, s) and not a.force:
            log(f"skip {s} (done)")
            continue
        log(f"--- {s}")
        STAGES[s](a.out, log)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
