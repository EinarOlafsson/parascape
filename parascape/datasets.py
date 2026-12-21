#!/usr/bin/env python3
"""The dataset registry — one machine-readable record of what parascape is built from.

This is the single source of truth for provenance. The download notebook fetches from it, the methods
documentation is generated from it, and the application shows it when asked where a number came from.
Previously that information lived in three prose documents that could drift apart; here a dataset is
described once.

    from parascape import datasets
    datasets.registry()                 # every entry
    datasets.registry(level="DNA")      # filter
    datasets.provenance("fit_ifng")     # which dataset produced a node column
    datasets.unresolved()               # entries whose citation still needs confirming

`level` follows the on-disk layout (`datasets/<level>/<type>/<PMID>/`):

    DNA              genetic perturbation or DNA-level readout   CRISPR screens, ChIP-seq
    transcription    RNA abundance                               RNAseq, scRNAseq
    translation      protein abundance                           LFQ / iBAQ / iTRAQ, Ribo-seq
    post_translation properties of the folded protein            IPMS, BioID, XLMS, phospho, LOPIT
    reference        not a study result                          orthology, domains, identity tables

`citation` is None where the originating publication is not recorded in the pipeline. That is a real gap,
not an oversight to paper over: the data is verified on disk, the citation is not, and `unresolved()`
lists exactly those so they cannot reach a manuscript unchecked.
"""
from __future__ import annotations

import json
import os
import re

from dataclasses import dataclass, field, asdict
from . import organisms


@dataclass(frozen=True)
class Dataset:
    """One dataset the map is built from, and everything known about where it came from.

    The unit of provenance for the whole project: the README table, the methods document and the
    per-dataset scripts are all generated from these, so a source is described once and cannot drift
    between three prose documents. `citation` is None where the originating publication has not been
    confirmed -- a real gap, listed by `unresolved()`, rather than a guess that could reach a paper.
    """
    key: str
    name: str
    level: str
    kind: str
    provides: str
    organism: str = field(kw_only=True)  # the species measured, independent of the dataset key
    columns: tuple = ()          # node-table columns this produces
    coverage: str = ""           # genes covered, as measured at build time
    pmid: str | None = None
    accession: str | None = None
    citation: str | None = None  # None = confirm before citing
    url: str | None = None       # direct download, where one exists
    path: str | None = None      # where it lands under toxoplasma_projects/
    derived_from: tuple = ()     # node columns this was COMPUTED from, if it is a derivation
    # What each column MEASURED, whether the depositor called it the reference arm, and which
    # repeat of that condition it is: a tuple of (column, measure, condition, role, repeat).
    # `measure` is the quantity held, which a dataset shipping several assays of one condition
    # needs ("ribosome footprints", "transcript abundance", "translation efficiency"), because two
    # assays of the same biological condition are NOT repeats of each other. `role` is one of
    # ROLES; `repeat` is the depositor own label for the repeat ("biological 1", "technical 2") or
    # "single" where the condition was measured once. A column absent from `design` is reported
    # as "not stated", never guessed: Einar 2026-12-21 asked for the depositor own words, so that a
    # weighting can see how much of the corpus has no declared reference instead of being handed an
    # inference dressed up as a fact.
    #
    # Repeats matter as much as the condition does (Einar 2026-12-21): two repeats of one condition
    # are one measurement observed twice, not two independent columns, and anything that weights the
    # corpus has to be able to tell the difference. Columns of one dataset sharing a measure AND a
    # condition are repeats of each other, which `repeats_of` reads back.
    design: tuple = ()
    note: str = ""
    # GEO deposits whose processed tables sit under each SAMPLE rather than under the series: the
    # suffix that names them. Declared rather than inferred, because "fetch every per-sample file"
    # would pull the coverage tracks too -- 139 MB of wiggle for 250 kB of per-gene numbers.
    geo_file_suffix: str | None = None

    def __post_init__(self):
        if self.organism not in declared_organisms():
            raise ValueError(f"unknown dataset organism: {self.organism}")


def declared_organisms() -> frozenset:
    """Every space code a dataset may name.

    The two maps shipped in the wheel are in `organisms.SPACES` and the host protein tables in
    `organisms.HOST_TABLES`, but a space distributed as a downloadable pack is declared in
    `parascape.spaces.<name>` and registered only once its pack is installed. A dataset could therefore
    not name one, which is why the PlasmoGEM screens were recorded against P. falciparum as transfers
    and the species actually measured had no provenance entry of its own (fixed 2026-12-03).
    """
    from . import space_catalogue
    return (frozenset(organisms.SPACES) | frozenset(organisms.HOST_TABLES)
            | frozenset(space_catalogue.PACK_SPACES))


# Springer and PLOS serve supplementary directly; PMC's /bin/ path 404s.
SPRINGER = "https://static-content.springer.com/esm/art%3A10.1038%2F{doi}/MediaObjects/{f}"
PLOS = "https://journals.plos.org/plospathogens/article/file?id=10.1371/{doi}.{s}&type=supplementary"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
TOXODB = ("https://toxodb.org/toxo/service/record-types/transcript/searches/GenesByTaxon"
          "/reports/attributesTabular")
PLASMODB = ("https://plasmodb.org/plasmo/service/record-types/transcript/searches/GenesByTaxon"
            "/reports/attributesTabular")

# Exact shipped columns for multi-column assays.  These are deliberately explicit rather than
# prefixes: provenance is a statement about which measurements a dataset produced, and a future
# column that happens to share a prefix must not silently inherit the wrong paper.  The same tuples
# are used by the slot/embedding audit, so adding a column to the cache without assigning its source
# becomes visible immediately.
GSE108740_COLUMNS = (
    "expr_tachy", "expr_cyst", "expr_max",
    "rna108740_Tachyzoites_T2_FPKM", "rna108740_Tachyzoites_T4_FPKM",
    "rna108740_Tissue_cysts_A_FPKM", "rna108740_Tissue_cysts_B_FPKM",
    "rna108740_Day3_CS4_FPKM", "rna108740_Day3_CS5_FPKM", "rna108740_Day3_CS6_FPKM",
    "rna108740_Day5_CS2_FPKM", "rna108740_Day5_K4_14_FPKM",
    "rna108740_Day7_CS7_FPKM", "rna108740_Day7_CS8_FPKM", "rna108740_Day7_CS9_FPKM",
)
GSE206344_COLUMNS = (
    "expr_sporulated", "rna206344_Unsporulated_R1", "rna206344_Unsporulated_R2",
    "rna206344_Sporulating_R1", "rna206344_Sporulating_R2",
    "rna206344_Sporulated_R1", "rna206344_Sporulated_R2",
)
GSE22258_COLUMNS = ("rna22258_tachyzoite", "rna22258_bradyzoite")
GSE168465_COLUMNS = tuple(
    f"brain168465_{day}_{measure}"
    for day in ("1d", "2d", "4d", "7d", "14d")
    for measure in ("base_mean", "lfc")
)

# ---------------------------------------------------------------------------------------------
# Designs: what each column measured, under which condition, which arm the DEPOSITOR called the
# reference, and which repeat it is (Einar 2026-12-21). A role is recorded only where the
# depositor labelled the arm -- parental, wild type, untreated, mock. Where nobody said, the role
# is "not stated" and stays that way: a guess here would be invisible once it reached a weighting.
RIBO_MEASURE = {"rpf": "ribosome footprints", "rna": "transcript abundance",
                "te": "translation efficiency"}


def _repeat(n):
    """The depositor own repeat label, as a biological repeat."""
    return f"biological {n}"


GSE99395_COLUMNS = tuple(
    f"{assay}99395_{context}_r{rep}"
    for assay in ("rpf", "rna", "te")
    for context in ("extracellular", "intracellular")
    for rep in (1, 2)
)
GSE129869_COLUMNS = tuple(
    f"{assay}129869_{context}_r{rep}"
    for assay in ("rpf", "rna", "te")
    for context in ("confluent", "subconfluent")
    for rep in (1, 2, 3)
)
GSE19092_COLUMNS = tuple(
    f"cellcycle19092_{condition}_r{rep}"
    for condition in ("async", "blocked", *(f"{hour}h" for hour in range(1, 13)))
    for rep in (1, 2)
)
GSE51780_COLUMNS = tuple(
    [f"rna51780_tachy_r{rep}" for rep in (1, 2)]
    + [f"rna51780_mero_r{rep}" for rep in (3, 4, 5, 6)]
)
GSE168155_COLUMNS = tuple(
    f"cpsf4rna168155_{condition}"
    for condition in ("ut_1", "ut_2", "iaa_7h_1", "iaa_7h_2",
                      "iaa_24h_1", "iaa_24h_2", "iaa_48h_1", "iaa_48h_2")
)
GSE200962_COLUMNS = tuple(f"restriction200962_{name}" for name in (
    "7th_gt_2_kk31_kim_s1_l001", "7th_gt_20_kk27_kim_s14_l001",
    "7th_gt_22_kk29_kim_s15_l001", "7th_gt_4_kk32_kim_s2_l001",
    "kk17_p2wo_ph8_2_s5", "kk18_p2wo_ph8_2_s1", "kk19_p2w_ph8_2_s22",
    "kk20_p2w_ph8_2_s16", "kk21_p5wo_ph8_2_s13", "kk22_p5wo_ph8_2_s15",
    "kk23_p5w_ph8_2_s12", "kk24_p5w_ph8_2_s11", "kk5_p2wo_ph7_4_s6",
    "kk6_p2wo_ph7_4_s19", "kk7_p2w_ph7_4_s14", "kk8_p2w_ph7_4_s23",
))
GSE245775_COLUMNS = tuple(
    f"{assay}245775_{context}_r{rep}"
    for assay in ("rpf", "rna", "te")
    for context in ("parent_tachy", "parent_prebrady", "eif12ko_tachy", "eif12ko_prebrady")
    for rep in (1, 2, 3)
)


# GSE99395: parasites profiled outside and inside the host cell. The paper (PMID 29228904) plots
# "Log2FC (Extracellular/Intracellular)" throughout, so intracellular is the denominator.
GSE99395_DESIGN = tuple(
    (f"{assay}99395_{context}_r{rep}", RIBO_MEASURE[assay],
     {"extracellular": "extracellular parasites",
      "intracellular": "intracellular parasites"}[context],
     "reference" if context == "intracellular" else "treatment", _repeat(rep))
    for assay in ("rpf", "rna", "te")
    for context in ("extracellular", "intracellular")
    for rep in (1, 2)
)

# GSE129869: the same parasite in a confluent (quiescent) and a subconfluent (proliferative) host
# monolayer. CHECKED in the paper (PMID 31167946), which says "using EITHER proliferative OR
# quiescent host cell" and designates no baseline. Confirmed absent, not merely unexamined.
GSE129869_DESIGN = tuple(
    (f"{assay}129869_{context}_r{rep}", RIBO_MEASURE[assay],
     {"confluent": "confluent host monolayer",
      "subconfluent": "subconfluent host monolayer"}[context], "not stated", _repeat(rep))
    for assay in ("rpf", "rna", "te")
    for context in ("confluent", "subconfluent")
    for rep in (1, 2, 3)
)

# GSE19092: a thymidine block released into a 12-hour time course. Walker et al. (PMID 20865045)
# twice call the asynchronous population "the asynchronous control", so it is a stated reference.
GSE19092_DESIGN = tuple(
    (f"cellcycle19092_{condition}_r{rep}", "transcript abundance",
     {"async": "asynchronous culture",
      "blocked": "thymidine-blocked culture"}.get(condition, f"{condition[:-1]} h after release"),
     "reference" if condition == "async" else "treatment", _repeat(rep))
    for condition in ("async", "blocked", *(f"{hour}h" for hour in range(1, 13)))
    for rep in (1, 2)
)

# GSE245775: a two-factor design, the parental line against an eIF1.2 knockout, each as a
# tachyzoite and after 48 hours in RPMI pH 8.3. The parental tachyzoite is the arm the submitters
# label parental and unconverted, and it is the reference for both factors.
GSE245775_DESIGN = tuple(
    (f"{assay}245775_{context}_r{rep}", RIBO_MEASURE[assay],
     {"parent_tachy": "parental line, tachyzoite",
      "parent_prebrady": "parental line, pre-bradyzoite (48 h, RPMI pH 8.3)",
      "eif12ko_tachy": "eIF1.2 knockout, tachyzoite",
      "eif12ko_prebrady": "eIF1.2 knockout, pre-bradyzoite (48 h, RPMI pH 8.3)"}[context],
     "reference" if context == "parent_tachy" else "treatment", _repeat(rep))
    for assay in ("rpf", "rna", "te")
    for context in ("parent_tachy", "parent_prebrady", "eif12ko_tachy", "eif12ko_prebrady")
    for rep in (1, 2, 3)
)


# morc_depletion: three lines, each with the untreated culture the submitters label UT and the
# degron induction they label IAA or Shield1. UT is a stated untreated arm, so it is the
# reference for its own line.
MORC_LINES = {"MORC": "MORC knockdown line", "MORC-KD-BFD1-KO": "MORC knockdown, BFD1 knockout",
              "DD-BFD1-Ty": "DD-BFD1-Ty line"}
MORC_TREAT = {"UT": "untreated", "IAA": "auxin", "Shield": "Shield-1"}
MORC_DESIGN = tuple(
    (f"morc_{line}_{treat}{rep}", "transcript abundance",
     f"{MORC_LINES[line]}, {MORC_TREAT[treat]}",
     "reference" if treat == "UT" else "treatment", _repeat(rep))
    for line, treat in (("MORC", "UT"), ("MORC", "IAA"),
                        ("MORC-KD-BFD1-KO", "UT"), ("MORC-KD-BFD1-KO", "IAA"),
                        ("DD-BFD1-Ty", "UT"), ("DD-BFD1-Ty", "Shield"))
    for rep in (1, 2, 3)
)

# proteome_total: an untreated arm the submitters label UT against three induction times. The
# three fold-change columns are contrasts the submitters computed, not arms of the design.
PROTEOME_TOTAL_DESIGN = tuple(
    (f"proteome_log2_normalized_and_imputated_abundances_{arm}_R{rep}", "protein abundance",
     "untreated" if arm == "UT" else f"induced, {arm.split('_')[1]}",
     "reference" if arm == "UT" else "treatment", _repeat(rep))
    for arm in ("UT", "T_24h", "T_32h", "T_48h")
    for rep in (1, 2, 3)
) + (
    ("proteome_lfc_UT_Vs_T_24h_log2_fold_change", "log2 fold change",
     "untreated against induced, 24h", "single arm", "single"),
    ("proteome_lfc_UT_Vs_T_32h_log2_fold_change_1", "log2 fold change",
     "untreated against induced, 32h", "single arm", "single"),
    ("proteome_lfc_UT_Vs_T_48h_log2_fold_change_2", "log2 fold change",
     "untreated against induced, 48h", "single arm", "single"),
)

# gse108740: tachyzoites and tissue cysts harvested at several days. The paper (PMID 30728393)
# compares the other stages against tachyzoites ("EES1 versus tachyzoites"), so the tachyzoite
# samples are the reference. The three expr_ columns are summaries the project computed across
# those samples, not arms of the design.
GSE108740_DESIGN = (
    ("expr_tachy", "mean transcript abundance", "tachyzoite samples", "single arm", "single"),
    ("expr_cyst", "mean transcript abundance", "tissue cyst samples", "single arm", "single"),
    ("expr_max", "mean transcript abundance", "highest of either", "single arm", "single"),
) + tuple(
    (col, "transcript abundance",
     {"Tachyzoites": "tachyzoites", "Tissue": "tissue cysts", "Day3": "tissue cysts, day 3",
      "Day5": "tissue cysts, day 5", "Day7": "tissue cysts, day 7"}[col.split("_")[1]],
     "reference" if col.split("_")[1] == "Tachyzoites" else "treatment",
     f"sample {col.split('_')[-2]}")
    for col in GSE108740_COLUMNS if col.startswith("rna108740_")
)

GSE25388_COLUMNS = ("fit_hyperlopit_unassigned_invivo_lib1",
                    "fit_hyperlopit_unassigned_invivo_lib2")
INVIVO_BRAIN_COLUMNS = (
    "invivo_TZ_1", "invivo_TZ_2",
    "invivo_WholeBrain_Acute_1", "invivo_WholeBrain_Acute_2", "invivo_WholeBrain_Acute_3",
    "invivo_WholeBrain_Chronic_1", "invivo_WholeBrain_Chronic_2",
    "invivo_WholeBrain_Chronic_3", "invivo_BZ_28DPI_1", "invivo_BZ_28DPI_3",
    "invivo_BZ_90DPI_1", "invivo_BZ_90DPI_2", "invivo_BZ_120DPI_2",
    "invivo_BZ_120DPI_3",
)
# invivo_brain_transcriptome: cultured tachyzoites and infected mouse brain at several times.
# The paper (PMID 31726967) states TWO baselines, and a multi-contrast design really does have
# two: chronic values are reported "relative to tachyzoite and acute whole brain sample", and the
# late-chronic series as "log2 fold change at 90 DPI and 120 DPI relative to 28 DPI".
INVIVO_BRAIN_DESIGN = tuple(
    (col, "transcript abundance",
     {"TZ": "cultured tachyzoites", "WholeBrain_Acute": "whole brain, acute infection",
      "WholeBrain_Chronic": "whole brain, chronic infection",
      "BZ_28DPI": "purified bradyzoites, 28 days after infection",
      "BZ_90DPI": "purified bradyzoites, 90 days after infection",
      "BZ_120DPI": "purified bradyzoites, 120 days after infection"}[col[len("invivo_"):].rsplit("_", 1)[0]],
     "reference" if col[len("invivo_"):].rsplit("_", 1)[0] in ("TZ", "BZ_28DPI") else "treatment",
     _repeat(col.rsplit("_", 1)[1]))
    for col in INVIVO_BRAIN_COLUMNS
)



# hosttx_effectors: a pooled knockout screen read out by single-cell RNA-seq. Every column is a
# SUMMARY of the knockout-against-control contrast, not an arm of it, so each is a single arm.
# The paper (PMID 37827122) compares against sg(UPRT) - a guide cutting the non-essential UPRT
# gene - not against a non-targeting guide. The difference matters: an sg(UPRT) control carries
# the cutting itself, so the contrast is to a CUT cell, not to an unperturbed one.
HOSTTX_DESIGN = (
    ("hosttx_T2", "Hotelling T squared on the host response",
     "effector knockout against the sg(UPRT) control", "single arm", "single"),
    ("hosttx_padj", "adjusted p value of the host response",
     "effector knockout against the sg(UPRT) control", "single arm", "single"),
    ("hosttx_signature_norm", "size of the host response",
     "effector knockout against the sg(UPRT) control", "single arm", "single"),
    ("hosttx_signature_n_de", "host genes changed",
     "effector knockout against the sg(UPRT) control", "single arm", "single"),
) + tuple(
    (f"hosttx_signature_pc{i:02d}", f"host response, component {i}",
     "effector knockout against the sg(UPRT) control", "single arm", "single")
    for i in range(1, 21)
)

# gse200962: the column names are the submitters' RAW FILE names, which are not the design. The
# design comes from the GEO sample titles (GSE200962_family.soft, `!Sample_title`) read together
# with the paper (Naumov et al. 2022, Microbiol Spectr 10:e00702-22, which cites GSE200962 by
# name). Decoded: `p2` is the TgCycP2-AID line, `p5` the TgCyc5-AID line, `7th_gt` the untagged
# ME49dKu80dhxgprt AtTIR1 parent; `wo` is WITHOUT auxin and `w` is WITH auxin; `ph7_4` is the
# tachyzoite condition (pH 7.4, 5 % CO2) and `ph8_2` the alkaline bradyzoite condition (pH 8.2,
# ambient CO2). Methods: "we fit a model with three factors: strain, growth conditions (pH), and
# factor expression (+/- auxin)", so WITHIN a line and pH the no-auxin culture is the reference
# arm. (The `cell type` characteristic in GEO contradicts the sample titles for four samples -
# KK7, KK8, KK17 say the opposite stage - so the titles and the pH token are used, not it.)
_GSE200962_SAMPLES = (
    # raw-file token,                 line,             stage,        auxin, repeat
    ("kk5_p2wo_ph7_4_s6",             "TgCycP2-AID",    "tachyzoite", False, 1),
    ("kk6_p2wo_ph7_4_s19",            "TgCycP2-AID",    "tachyzoite", False, 2),
    ("kk7_p2w_ph7_4_s14",             "TgCycP2-AID",    "tachyzoite", True,  1),
    ("kk8_p2w_ph7_4_s23",             "TgCycP2-AID",    "tachyzoite", True,  2),
    ("kk17_p2wo_ph8_2_s5",            "TgCycP2-AID",    "bradyzoite", False, 1),
    ("kk18_p2wo_ph8_2_s1",            "TgCycP2-AID",    "bradyzoite", False, 2),
    ("kk19_p2w_ph8_2_s22",            "TgCycP2-AID",    "bradyzoite", True,  1),
    ("kk20_p2w_ph8_2_s16",            "TgCycP2-AID",    "bradyzoite", True,  2),
    ("kk21_p5wo_ph8_2_s13",           "TgCyc5-AID",     "bradyzoite", False, 1),
    ("kk22_p5wo_ph8_2_s15",           "TgCyc5-AID",     "bradyzoite", False, 2),
    ("kk23_p5w_ph8_2_s12",            "TgCyc5-AID",     "bradyzoite", True,  1),
    ("kk24_p5w_ph8_2_s11",            "TgCyc5-AID",     "bradyzoite", True,  2),
    ("7th_gt_20_kk27_kim_s14_l001",   "untagged parent", "tachyzoite", False, 1),
    ("7th_gt_22_kk29_kim_s15_l001",   "untagged parent", "tachyzoite", True,  1),
    ("7th_gt_2_kk31_kim_s1_l001",     "untagged parent", "bradyzoite", True,  1),
    ("7th_gt_4_kk32_kim_s2_l001",     "untagged parent", "bradyzoite", True,  2),
)
GSE200962_DESIGN = tuple(
    (f"restriction200962_{name}", "transcript abundance",
     f"{line} {stage}, {'auxin' if auxin else 'no auxin'}",
     "treatment" if auxin else "reference", _repeat(rep))
    for name, line, stage, auxin, rep in _GSE200962_SAMPLES
)

# gse168155: an untreated culture the submitters label ut, against auxin at three times.
GSE168155_DESIGN = tuple(
    (f"cpsf4rna168155_{arm}_{rep}", "transcript abundance",
     "untreated" if arm == "ut" else f"auxin, {arm.split('_')[1]}",
     "reference" if arm == "ut" else "treatment", _repeat(rep))
    for arm in ("ut", "iaa_7h", "iaa_24h", "iaa_48h")
    for rep in (1, 2)
)

# gse132248_stress: the submitters label one arm unstressed and the other alkaline-stressed, so
# the unstressed culture is a stated reference. The leading token is their own sample identifier.
GSE132248_DESIGN = tuple(
    (col, "transcript abundance",
     "unstressed, 24 h" if "unstress" in col else "alkaline stress, 48 h",
     "reference" if "unstress" in col else "treatment",
     f"sample {col.split('_')[1]}")
    for col in ("stress_5-1_unstress_red_24", "stress_5-2_unstress_red_24",
                "stress_5-24_stress_green_48", "stress_5-27_stress_green_48",
                "stress_6-1_unstress_red_24", "stress_6-4_unstress_red_24",
                "stress_6-16_stress_green_48", "stress_6-18_stress_green_48",
                "stress_7-1_unstress_red_24", "stress_7-18_stress_green_48")
)

# oocyst_itraq: every column is already a ratio between two iTRAQ channels, so each is a single
# arm rather than one side of a contrast. The _1 suffix is the submitters second repeat.
OOCYST_ITRAQ_DESIGN = tuple(
    (col, "iTRAQ ratio",
     f"channel {col.split('_')[2]} against channel {col.split('_')[3]}",
     "single arm", "biological 2" if col.endswith("_1") else "biological 1")
    for col in ("oocyst_itraq_115_113", "oocyst_itraq_116_113", "oocyst_itraq_115_114",
                "oocyst_itraq_116_114", "oocyst_itraq_115_113_1", "oocyst_itraq_116_113_1",
                "oocyst_itraq_115_114_1", "oocyst_itraq_116_114_1")
)

# rip_merip_enrichment: each column is already an immunoprecipitation measured against its own
# input, so it is a single arm. The condition is the target and sample the submitters named.
# The three PRJNA1250472 columns are CHECKED against the paper (Zheng et al. 2025, Infect Dis
# Poverty 14:87, GSE294543 = PRJNA1250472): RNA was split so that "one was used as the input RNA
# control for" the m5C MeRIP, and "matched input samples served as controls", which is exactly the
# denominator used here. The three strains are compared pairwise (RH vs ME49, RH vs VEG, ME49 vs
# VEG) with NO strain designated as the baseline, so none of the three is a reference arm; each
# genotype has three biological replicates, which this re-quantification collapses into one column.
RIP_MERIP_DESIGN = tuple(
    (col, "enrichment over input", " ".join(col.split("_")[2:]), "single arm", "single")
    for col in ("rip_PRJNA1017398_eIF4E1_eIF4E1", "rip_PRJNA1017398_eIF4E2_eIF4E2",
                "rip_PRJNA1250472_m5C_ME49", "rip_PRJNA1250472_m5C_RH",
                "rip_PRJNA1250472_m5C_VEG", "rip_PRJNA1450078_TgPRO_RH_WT",
                "rip_PRJNA1450078_TgPRO_cMUT_TgPRO", "rip_PRJNA1450078_TgPRO_cWT_TgPRO",
                "rip_PRJNA693180_m6A_bradyzoite", "rip_PRJNA693180_m6A_tachyzoite",
                "rip_PRJNA873055_ROCY1_ROCY1", "rip_PRJNA926983_HA_BFD2_stress")
)

# lopit_tgon: a spatial assignment with no second arm. The paper (PMID 33053376) applied
# hyperLOPIT to EXTRACELLULAR tachyzoites, "the parasite form that is primed for host-cell
# invasion", and the shipped assignment is the combination of THREE independent experiments
# (3,832 proteins measured across all three), not a single run.
LOPIT_TGON_DESIGN = tuple(
    (col, "subcellular compartment assignment", "extracellular tachyzoites", "single arm",
     "three independent experiments, combined")
    for col in ("compartment", "compartment_best", "compartment_source", "lopit_map",
                "lopit_mcmc", "lopit_prob_map", "lopit_prob_mcmc", "lopit_methods_agree",
                "lopit_confident", "lopit_unified")
)

# gse168465: parasites differentiating in primary brain cells. The paper (PMID 34610266) says
# "reads assigned to the parasite genome were compared to purified tachyzoite-derived sequencing
# reads", so the denominator of every lfc is purified tachyzoites - a reference arm that is NOT a
# column of this corpus. The base mean is an abundance and only the lfc is a contrast.
GSE168465_DESIGN = tuple(
    (f"brain168465_{day}_{measure}",
     "mean transcript abundance" if measure == "base_mean" else "log2 fold change",
     (f"{day[:-1]} days in primary brain cells" if measure == "base_mean"
      else f"{day[:-1]} days in primary brain cells, against purified tachyzoites"),
     "not stated" if measure == "base_mean" else "single arm", "single")
    for day in ("1d", "2d", "4d", "7d", "14d")
    for measure in ("base_mean", "lfc")
)

HOST_SIGNATURE_COLUMNS = tuple(f"hosttx_signature_pc{i:02d}" for i in range(1, 21)) + (
    "hosttx_signature_norm", "hosttx_signature_n_de")
STRESS_COLUMNS = (
    "stress_5-1_unstress_red_24", "stress_5-2_unstress_red_24",
    "stress_5-24_stress_green_48", "stress_5-27_stress_green_48",
    "stress_6-1_unstress_red_24", "stress_6-4_unstress_red_24",
    "stress_6-16_stress_green_48", "stress_6-18_stress_green_48",
    "stress_7-1_unstress_red_24", "stress_7-18_stress_green_48",
)
MORC_COLUMNS = (
    "morc_MORC_UT1", "morc_MORC_UT2", "morc_MORC_UT3",
    "morc_MORC_IAA1", "morc_MORC_IAA2", "morc_MORC_IAA3",
    "morc_MORC-KD-BFD1-KO_UT1", "morc_MORC-KD-BFD1-KO_UT2",
    "morc_MORC-KD-BFD1-KO_UT3", "morc_MORC-KD-BFD1-KO_IAA1",
    "morc_MORC-KD-BFD1-KO_IAA2", "morc_MORC-KD-BFD1-KO_IAA3",
    "morc_DD-BFD1-Ty_UT1", "morc_DD-BFD1-Ty_UT2", "morc_DD-BFD1-Ty_UT3",
    "morc_DD-BFD1-Ty_Shield1", "morc_DD-BFD1-Ty_Shield2", "morc_DD-BFD1-Ty_Shield3",
)
TOTAL_PROTEOME_COLUMNS = (
    "proteome_log2_normalized_and_imputated_abundances_UT_R1",
    "proteome_log2_normalized_and_imputated_abundances_UT_R2",
    "proteome_log2_normalized_and_imputated_abundances_UT_R3",
    "proteome_log2_normalized_and_imputated_abundances_T_24h_R1",
    "proteome_log2_normalized_and_imputated_abundances_T_24h_R2",
    "proteome_log2_normalized_and_imputated_abundances_T_24h_R3",
    "proteome_log2_normalized_and_imputated_abundances_T_32h_R1",
    "proteome_log2_normalized_and_imputated_abundances_T_32h_R2",
    "proteome_log2_normalized_and_imputated_abundances_T_32h_R3",
    "proteome_log2_normalized_and_imputated_abundances_T_48h_R1",
    "proteome_log2_normalized_and_imputated_abundances_T_48h_R2",
    "proteome_log2_normalized_and_imputated_abundances_T_48h_R3",
    "proteome_lfc_UT_Vs_T_24h_log2_fold_change",
    "proteome_lfc_UT_Vs_T_32h_log2_fold_change_1",
    "proteome_lfc_UT_Vs_T_48h_log2_fold_change_2",
)
QUANTITATIVE_PHOSPHO_COLUMNS = (
    "phospho_up_sites", "phospho_up_ratio", "phospho_down_sites",
    "phospho_down_ratio", "phospho_sites_measured",
)
OOCYST_ITRAQ_COLUMNS = (
    "oocyst_itraq_115_113", "oocyst_itraq_116_113", "oocyst_itraq_115_114",
    "oocyst_itraq_116_114", "oocyst_itraq_115_113_1", "oocyst_itraq_116_113_1",
    "oocyst_itraq_115_114_1", "oocyst_itraq_116_114_1",
)


#: Datasets whose columns `build_graph` joins, but which reach the COMMITTED node table only at the
#: next data release. Rewriting `parascape/data/nodes.parquet` between releases broke the frozen
#: functional benchmarks bound to its bytes and its column manifest (2026-11-25), so the table is
#: rebuilt at a release and nowhere else. Key -> the release that ships the columns.
JOINED_AT_NEXT_RELEASE = {"rip_merip_enrichment": "0.0.17.0", "literature_affinage_pb": "0.0.17.0",
                          "plasmogem_lifecycle_labels": "0.0.17.0", "plasmogem_lifecycle_labels_pf": "0.0.17.0", "pulldown_reprocessed": "0.0.14.0", "literature_affinage": "0.0.14.0", "literature_affinage_pf": "0.0.17.0", "ms_uniform_research": "0.0.14.0",
                          "string_tgon_measured": "0.0.14.0",
                          "string_tgon_transferred": "0.0.14.0", "corum_human_by_orthology": "0.0.14.0",
                          "chromatin_atac_promoter": "0.0.16.0", "chromatin_histone_promoter": "0.0.16.0"}

def _chromatin_columns(prefix: str) -> tuple:
    """Chromatin node columns that passed their positive control (parascape/chromatin_genes.py)."""
    from . import chromatin_genes
    return tuple(c for c in chromatin_genes.columns() if c.startswith(prefix))


def _ms_uniform_columns() -> tuple:
    """The admitted uniform-MS project columns, read from the shipped project list (instruction 104)."""
    import csv
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "ms_uniform",
                        "ms_project_abundance_projects.tsv")
    if not os.path.exists(path):
        return ()
    with open(path, newline="") as fh:
        return tuple(r["column"] for r in csv.DictReader(fh, delimiter="\t") if r["admitted"] == "True")


def _rip_columns() -> tuple:
    """The RIP/MeRIP enrichment columns, read from the shipped column list (instruction 104)."""
    from . import rip_merip
    return rip_merip.columns()


REGISTRY = [
    Dataset("esm2_protein", "Frozen ESM-2 protein representations", "reference", "computed sequence features",
            "320 sequence representation coordinates in a separate gene-keyed feature table",
            coverage="8,064 T. gondii genes with valid bundled CDS translations",
            citation="Lin et al., Science (2023); frozen ESM-2 8M model, local sequence encoding",
            url="https://huggingface.co/facebook/esm2_t6_8M_UR50D",
            path="parascape/data/esm_features.parquet",
            note="Computed representation, not an experimentally measured trait. Model revision and "
                 "sequence hashes are in esm_manifest.parquet. Long proteins use overlapping windows "
                 "with residue-complete pooling. Features are loaded for prediction rather than "
                 "adding 320 uninterpretable colour controls to the display map.", organism=organisms.TOXOPLASMA),
    Dataset("local_af3", "Local AlphaFold 3 protein models", "post_translation", "computed structure",
            "sequence-verified AF3 confidence, coverage and confident-region geometry",
            columns=("af3_sequence_coverage", "af3_mean_plddt", "af3_plddt_q25",
                     "af3_confident_sequence_fraction", "af3_very_confident_sequence_fraction",
                     "af3_low_confidence_modelled_fraction", "af3_confident_rg_angstrom",
                     "af3_confident_contacts_per_residue", "af3_ptm"),
            coverage="1,210 T. gondii genes with exactly matched local AF3 sequences",
            citation="Einar Olafsson, unpublished local AF3 model collection (2026)",
            url="https://github.com/EinarOlafsson/parascape/blob/main/docs/structures.md",
            path="parascape/data/af3_features.parquet",
            note="Computed predictions, not experimental measurements. Fragments retain residue ranges; "
                 "confidence summaries combine overlapping fragments per residue. Geometry only from "
                 "complete models. Coordinates remain on the local shared drive; see source manifest.", organism=organisms.TOXOPLASMA),
    # ------------------------------------------------------------------ transcription
    Dataset("xue_singlecell", "Single-parasite transcriptional atlas (cell cycle)", "transcription",
            "scRNAseq",
            "Measured cell-cycle phase per gene, and pseudotime cluster",
            ("cellcycle_phase", "cellcycle_pseudotime"),
            "873 genes phased, 7,499 clustered", pmid="32065584",
            citation="Xue Y et al. eLife 2020;9:e54129",
            url="https://cdn.elifesciences.org/articles/54129/elife-54129-supp3-v2.csv",
            path="datasets/transcription/scRNAseq/32065584/cellcycle_phase_RH.csv",
            note="Tab-separated despite the .csv extension. RH files use TGGT1_ accessions and the "
                 "Pru files in the same supplement use TGME49_; the prefix is the only thing that "
                 "distinguishes them. The only MEASURED discrete cell-cycle label in the project.", organism=organisms.TOXOPLASMA),
    # kind names the ASSAY, not the provenance. This was "derived", which answers how the column was
    # produced rather than what kind of measurement is underneath it -- and left the one entry in the
    # registry whose type you could not read off its type field. It is bulk RNA-seq: the argmax of
    # three expression columns that come from GSE108740 and GSE206344. That it is a derivation is
    # said by the name, by the note, and machine-readably by derived_from being non-empty.
    Dataset("stage_enriched", "Life-cycle stage enrichment (DERIVED)", "transcription", "RNAseq",
            "Which stage a gene's own expression is highest in",
            ("stage_enriched_derived", "stage_margin_derived"),
            "1,911 of 8,140 genes called",
            derived_from=("expr_tachy", "expr_cyst", "expr_sporulated"),
            note="DERIVED, not measured: computed here from expr_tachy / expr_cyst / expr_sporulated "
                 "by z-scoring each and taking the argmax where it leads by 0.5 z. It is a "
                 "restatement of those columns, so holding it out against an embedding built on them "
                 "is circular by construction. Left unlabeled where no stage leads clearly.", organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ reference
    Dataset("toxodb_identity", "ToxoDB gene identity", "reference", "identity",
            "Symbols, previous IDs, product descriptions", ("gene_id", "product"),
            "8,843 ME49 genes", accession="ToxoDB ME49", url=TOXODB,
            path="parascape/data/toxodb_identity.tsv",
            note="Retrieved 2026-08-11 via the REST API; strain tables for GT1 and VEG alongside.", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.TOXOPLASMA),
    Dataset("toxodb_strain_snps", "Strain variation (ToxoDB HTS SNPs)", "reference", "variation",
            "SNPs per gene across every sequenced strain, split by effect",
            ("snp_total_all_strains", "snp_nonsynonymous", "snp_synonymous", "snp_noncoding",
             "snp_stop_codon"), "8,140 genes (100%)", accession="ToxoDB ME49",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/GenesByTaxon"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_strain_snps.tsv",
            note="Retrieved 2026-08-16 through the same REST report as the identity table, asking "
                 "for the five gene_hts_*_snps attributes. Verified against known biology rather "
                 "than against a metadata field: nonsynonymous SNPs per kb come out at 112 for the "
                 "SRS surface antigens, 55 for the ROP5/ROP18/GRA15 virulence loci, 30 across all "
                 "genes and 2.9 for ribosomal proteins. That ordering -- what immunity sees, then "
                 "the strain-typing markers, then the conserved core -- is the check. Zero is a "
                 "measurement here, not a gap: 690 genes carry no SNP in any sequenced strain.", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.TOXOPLASMA),
    Dataset("toxodb_strain_divergence", "Between-strain sequence variance (COMPUTED)", "reference",
            "variation",
            "How far a gene's sequence differs between the type I, II and III reference strains",
            ("strain_aa_identity_mean", "strain_aa_identity_min", "strain_aa_diff_per_kaa",
             "strain_aa_polymorphic_sites", "strain_aa_polymorphic_per_kaa", "strain_pn", "strain_ps",
             "strain_pn_ps", "strain_nt_diff_per_kb", "strain_n_strains", "strain_pairs_compared"),
            "see parascape/data/toxodb_strain_lineage_provenance.json", accession="ToxoDB ME49 / GT1 / VEG",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/GenesByTaxon"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_strain_divergence.tsv",
            note="Protein and coding sequences of ME49 (type II), GT1 (type I) and VEG (type III), "
                 "each gene against its SYNTENIC counterpart, compared by "
                 "scripts/build_strain_lineage_features.py (banded global alignment, Nei-Gojobori "
                 "1986 for the per-site rates). Since release 71 the public Current_Release download "
                 "paths answer 404 and the service answers 401 anonymously, so the sequences come "
                 "through the WDK service with a logged-in session; the release and date are in "
                 "toxodb_strain_lineage_provenance.json. Verified against known biology: "
                 "amino-acid differences per 1000 residues come out at 38 for the SRS/SAG surface "
                 "antigens and the ROP16/ROP18/ROP5/GRA15 virulence loci, 7.5 for ribosomal "
                 "proteins and 6.6 for a random 150 genes. Distinct from toxodb_strain_snps, which "
                 "is read-level SNP counts over dozens of isolates with no length normalisation.",
            pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.TOXOPLASMA),
    Dataset("toxodb_lineage_breadth", "Lineage breadth (COMPUTED)", "reference", "orthology",
            "In which lineages an orthologue exists, as a depth and as the raw presence profile",
            ("lineage_depth", "lineage_in_sarcocystidae", "lineage_in_eimeriidae",
             "lineage_in_apicomplexa_other", "lineage_in_eukaryote_outgroup",
             "lineage_n_sarcocystidae_genomes", "lineage_n_eimeriidae_genomes",
             "lineage_n_coccidia_genomes", "lineage_n_lineages"),
            "8,140 genes (100%)", accession="ToxoDB ME49",
            url="https://toxodb.org/toxo/service/record-types/gene/searches/GenesByTaxonGene"
                "/reports/tableTabular",
            path="parascape/data/toxodb_lineage_breadth.tsv",
            derived_from=("orthogroup",),
            note="One orthology layer, the OrthoMCL OG6 assignment the map already carries in "
                 "`orthogroup`: inside Coccidia read from ToxoDB's ortholog table (38 coccidian "
                 "genomes), beyond it from the OrthoMCL per-organism tables of the dataset tree "
                 "(Plasmodium falciparum 3D7, Cryptosporidium parvum Iowa II, Trypanosoma brucei "
                 "TREU927). No alveolate outside Apicomplexa is in that layer, so the step between "
                 "Apicomplexa and eukaryotes broadly rests on one outgroup and is not resolved. "
                 "Read with the caveat in parascape/lineage_breadth.py: a lineage-restricted gene "
                 "is also, on average, a shorter and less measured gene.",
            pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.TOXOPLASMA),
    Dataset("toxodb_codon_usage", "Codon usage bias (COMPUTED)", "reference", "sequence",
            "Effective number of codons, GC3, and codon adaptation index",
            ("codon_enc", "codon_gc3", "codon_cai_ribosomal"), "8,140 genes (100%)",
            accession="ToxoDB ME49",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/GenesByTaxon"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_cds.tsv.gz",
            note="COMPUTED here from the coding sequences fetched 2026-08-16. ENC is Wright's "
                 "effective number of codons and GC3 the synonymous third-position GC, both "
                 "reference-free. CAI's reference set is the 158 ribosomal proteins, chosen by "
                 "product annotation and NOT by this map's expression columns -- the usual choice, "
                 "'the most highly expressed genes', would have built a sequence column out of an "
                 "expression column and then found them correlated. Verified by the signs "
                 "translational selection predicts: ribosomal proteins are more biased than the rest "
                 "(ENC 46.5 against 54.0), and CAI rises with transcription (rho +0.37) and with "
                 "protein abundance (rho +0.24) while ENC falls with both. Those correlations are a "
                 "finding here rather than a construction.", organism=organisms.TOXOPLASMA),
    Dataset("orthomcl", "OrthoMCL orthogroups", "reference", "orthology",
            "Orthogroup assignment and cross-species bridge", ("orthogroup",),
            "16,793 groups", accession="OrthoMCL release 6.21",
            url="https://orthomcl.org/common/downloads/release-6.21/groups_OrthoMCL-6.21.txt.gz",
            path="datasets/MASTER_parasite_wide_by_orthogroup.csv",
            note="The RELEASE is load-bearing, not decoration: all 16,793 groups reproduce exactly "
                 "from 6.21, while 6.20 differs in 180 cells and Current_Release (v7) renumbers "
                 "every group into an OG7_ namespace that matches nothing here. The shipped CSV is "
                 "derived from this file -- filter to tgon/pfal/cpar/tbrt, then pivot wide. Note the "
                 "T. brucei taxon code is tbrt, though the CSV column is tbru.", pmid="12952885",
            citation="Li L et al., OrthoMCL: identification of ortholog groups for eukaryotic genomes. Genome Res 2003",
            organism=organisms.TOXOPLASMA),
    Dataset("interpro", "InterPro domains", "reference", "domains",
            "Domain identity and count", ("n_interpro", "interpro_id", "interpro_desc", "pfam_id"),
            "8,140",
            url=TOXODB + ("?organism=%5B%22Toxoplasma%20gondii%20ME49%22%5D&reportConfig=%7B%22"
                          "attributes%22%3A%5B%22gene_source_id%22%2C%22interpro_id%22%2C%22"
                          "interpro_description%22%2C%22pfam_id%22%2C%22pfam_description%22%5D%2C%22"
                          "includeHeader%22%3Atrue%2C%22attachmentType%22%3A%22plain%22%7D"),
            path="datasets/interpro_tgon.csv",
            note="Domain annotation partly records study effort, not conserved architecture.", pmid="33156333",
            citation="Blum M et al., The InterPro protein families and domains database: 20 years on. Nucleic Acids Res 2021",
            organism=organisms.TOXOPLASMA),
    Dataset("alphafold", "AlphaFold DB", "reference", "structure",
            "Per-gene mean pLDDT; coordinates fetched on demand", ("mean_plddt",),
            "6,480 (79.6%)", accession="UP000001529 (taxid 508771), AlphaFold DB",
            citation="Varadi et al. 2024 NAR (database); Jumper et al. 2021 Nature (method)",
            url="https://alphafold.ebi.ac.uk/api/prediction/{acc}",
            note="Missing for the largest proteins, which here are disproportionately secreted "
                 "effectors. NO ANONYMOUS BULK DOWNLOAD: the per-proteome tar exists at "
                 "gs://public-datasets-deepmind-alphafold-v4/proteomes/proteome-tax_id-508771-0_v4"
                 ".tar but plain HTTPS returns 403, so it needs `gcloud storage cp` and a Google "
                 "account. The per-accession API above is the credential-free route and is what "
                 "structures.py uses. The database paper is Varadi et al., not Jumper et al. -- "
                 "Jumper is the method, and there is no paper by Jumper titled after the database.", organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ localization
    Dataset("lopit_tgon", "T. gondii hyperLOPIT", "post_translation", "LOPIT",
            "Subcellular compartment, MAP and MCMC, with posteriors",
            # Every column this experiment produces, including the ones `localization.py` computes
            # from it. Listing them all is not bookkeeping: `search.excluded_for` reads provenance to
            # decide what a map may SEE when the target came from here, and the five that were
            # missing are the five that leaked -- `lopit_prob_map`, `lopit_prob_mcmc` and
            # `lopit_methods_agree` together recover `compartment` better than any measurement block
            # in the cache.
            ("compartment", "compartment_best", "compartment_source", "lopit_map", "lopit_mcmc",
             "lopit_prob_map", "lopit_prob_mcmc", "lopit_methods_agree", "lopit_confident",
             "lopit_unified"),
            "3,827 (47.0%)", pmid="33053376",
            design=LOPIT_TGON_DESIGN,
            citation="A Comprehensive Subcellular Atlas of the Toxoplasma Proteome via hyperLOPIT "
                     "(Barylyuk et al. 2020)",
            url="https://ars.els-cdn.com/content/image/1-s2.0-S193131282030514X-mmc5.xls",
            path="datasets/lopit_toxoplasma_gondii_ME49.csv",
            note="MAP and MCMC disagree for 980 of 3,827 (26%). Assignment tracks abundance, so the "
                 "unassigned half is biased toward low-abundance proteins.", organism=organisms.TOXOPLASMA),
    Dataset("lopit_pfal", "P. falciparum LOPIT", "post_translation", "LOPIT",
            "Donor labels for orthoLOPIT transfer", (), "1,646 usable", pmid="42218142",
            citation="Chisholm SA et al., The spatial proteome of the Plasmodium falciparum "
                     "schizont. Nat Commun 2026;17:6192 -- CONFIRM against the file on disk",
            url="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2F"
                "s41467-026-73664-2/MediaObjects/41467_2026_73664_MOESM3_ESM.xlsx",
            path="datasets/lopit_plasmodium_falciparum_3D7.csv",
            note="The URL downloads and is the right kind of data, but this file predates the "
                 "registry entry, so that this paper is the source of THIS csv is inference, not "
                 "verification. Confirm against the file before citing.", organism=organisms.TOXOPLASMA),
    Dataset("lopit_cpar", "C. parvum hyperLOPIT", "post_translation", "LOPIT",
            "Donor labels for orthoLOPIT transfer", (), "1,107 usable",
            citation="Guerin et al. 2023",
            url="https://ars.els-cdn.com/content/image/1-s2.0-S1931312823001051-mmc4.xlsx",
            path="datasets/lopit_cryptosporidium_parvum_MEASURED_Guerin2023.csv",
            note="MASTER_parasite_wide_by_orthogroup.csv has an empty cpar_lopit_native column; this "
                 "data is joined from source instead.", organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ transcription
    Dataset("gse108740", "Stage transcriptome", "transcription", "RNAseq",
            "Tachyzoite, day 3/5/7, in vivo tissue cyst (12 columns)",
            GSE108740_COLUMNS, "7,739 (95.1%)", design=GSE108740_DESIGN, accession="GSE108740",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108740", pmid="30728393",
            citation="Ramakrishnan C et al., An experimental genetically attenuated live vaccine to prevent transmission of Toxoplasma gondii by cats. Sci Rep 2019",
            organism=organisms.TOXOPLASMA),
    Dataset("gse206344", "Oocyst sporulation series", "transcription", "RNAseq",
            "Unsporulated / sporulating / sporulated, 2 replicates (6 columns)",
            GSE206344_COLUMNS, "7,974 (98.0%)", accession="GSE206344",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206344", organism=organisms.TOXOPLASMA),
    Dataset("gse22258", "Pru tachyzoite / 72-hour bradyzoite stage array", "transcription",
            "microarray", "Matched tachyzoite and alkaline-induced bradyzoite expression",
            GSE22258_COLUMNS, "7,253 genes", accession="GSE22258",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22258",
            path="datasets/stagetranscriptome_GSE22258_series_matrix.txt.gz",
            note="Already keyed by TGME49 accessions. Kept separate from the newer RNA-seq stage "
                 "series; it is not averaged as though microarray intensity were FPKM.", organism=organisms.TOXOPLASMA),
    Dataset("gse168465", "Primary brain-cell parasite differentiation time course",
            "transcription", "RNAseq",
            "Parasite base mean and log2 fold-change at days 1, 2, 4, 7 and 14",
            GSE168465_COLUMNS, "measured at build time", pmid="34610266", accession="GSE168465",
            design=GSE168465_DESIGN,
            citation="Mouveaux T et al., Primary brain cell infection by Toxoplasma gondii reveals "
                     "spontaneous bradyzoite differentiation and modification of neuron biology",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168465",
            path="datasets/stagetranscriptome_GSE168465_DESeq2-Toxo-all-time-points.xlsx",
            note="Dual host-parasite RNA-seq; only the workbook explicitly containing Toxoplasma "
                 "gene results enters this map. p-values remain evidence metadata, not features.", organism=organisms.TOXOPLASMA),
    Dataset("gse99395", "Intracellular/extracellular ribosome profiling", "translation",
            "Ribo-seq", "Ribosome footprints, matched RNA and relative translation efficiency",
            GSE99395_COLUMNS, "measured at build time", design=GSE99395_DESIGN,
            pmid="29228904", accession="GSE99395",
            citation="Hassan MA et al., Comparative ribosome profiling uncovers a dominant role "
                     "for translational control in Toxoplasma gondii. BMC Genomics 2017;18:961",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99395/suppl/"
                "GSE99395_Raw_counts.txt.gz",
            path="datasets/toxoplasma_acquisition_2026_08_14/GSE99395_Raw_counts.txt.gz", organism=organisms.TOXOPLASMA),
    Dataset("gse129869", "Host-context parasite ribosome profiling", "translation", "Ribo-seq",
            "Parasite ribosome footprints, RNA and translation efficiency in two HFF states",
            GSE129869_COLUMNS, "measured at build time", design=GSE129869_DESIGN,
            pmid="31167946", accession="GSE129869",
            citation="Holmes MJ et al., Simultaneous Ribosome Profiling of Human Host Cells "
                     "Infected with Toxoplasma gondii. mSphere 2019;4:e00292-19",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129869/suppl/"
                "GSE129869_RAW.tar",
            path="datasets/toxoplasma_acquisition_2026_08_14/GSE129869_RAW.tar", organism=organisms.TOXOPLASMA),
    Dataset("gse19092", "Synchronized tachyzoite cell-cycle transcriptome", "transcription",
            "microarray", "Two replicates across blocked, asynchronous and hourly release states",
            GSE19092_COLUMNS, "measured at build time", design=GSE19092_DESIGN,
            pmid="20865045", accession="GSE19092",
            citation="Behnke MS et al., Coordinated progression through two subtranscriptomes "
                     "underlies the tachyzoite cycle of Toxoplasma gondii. PLoS ONE 2010;5:e12354",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19092/matrix/"
                "GSE19092_series_matrix.txt.gz",
            path="datasets/toxoplasma_acquisition_2026_08_14/GSE19092_series_matrix.txt.gz",
            note="Legacy GPL7186 probes are mapped through the platform ToxoDB field and the "
                 "project's previous-ID resolver.", organism=organisms.TOXOPLASMA),
    Dataset("gse51780", "Feline merozoite transcriptome", "transcription", "microarray",
            "Merozoite expression with matched tachyzoite comparators", GSE51780_COLUMNS,
            "measured at build time", pmid="24885521", accession="GSE51780",
            citation="Behnke MS et al., Toxoplasma gondii merozoite gene expression analysis with "
                     "comparison to the life cycle. BMC Genomics 2014;15:350",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE51nnn/GSE51780/matrix/"
                "GSE51780_series_matrix.txt.gz",
            path="datasets/toxoplasma_acquisition_2026_08_14/GSE51780_series_matrix.txt.gz", organism=organisms.TOXOPLASMA),
    Dataset("gse168155", "CPSF4 RNA-processing perturbation transcriptome", "transcription",
            "RNAseq", "RNA response at 7, 24 and 48 hours after CPSF4 depletion",
            GSE168155_COLUMNS, "measured at build time", pmid="34263725", accession="GSE168155",
            design=GSE168155_DESIGN,
            citation="Farhat DC et al., A plant-like mechanism coupling m6A reading to "
                     "polyadenylation safeguards transcriptome integrity. eLife 2021;10:e68312",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168155/suppl/"
                "GSE168155_Matrix_table_processed_data.xlsx",
            path="datasets/toxoplasma_acquisition_2026_08_14/"
                 "GSE168155_Matrix_table_processed_data.xlsx",
            note="This is a perturbation-response transcriptome, not a direct gene-wise m6A map.", organism=organisms.TOXOPLASMA),
    Dataset("gse200962", "Bradyzoite restriction-checkpoint transcriptome", "transcription",
            "RNAseq", "Cyclin perturbations in tachyzoite and bradyzoite conditions",
            GSE200962_COLUMNS, "measured at build time", accession="GSE200962",
            design=GSE200962_DESIGN,
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200962/suppl/"
                "GSE200962_gene_count_matrix_geo.csv.gz",
            path="datasets/toxoplasma_acquisition_2026_08_14/"
                 "GSE200962_gene_count_matrix_geo.csv.gz",
            note="No publication is linked from GEO; raw sample identifiers are retained verbatim "
                 "in column names rather than assigned conditions by guesswork.", organism=organisms.TOXOPLASMA),
    Dataset("gse253884_5", "In-vivo fitness of hyperLOPIT-unassigned proteins", "DNA",
            "CRISPR_screen", "Two targeted libraries tested during mouse infection",
            GSE25388_COLUMNS, "measured at build time", pmid="39082802", accession="GSE253884;GSE253885",
            citation="Tachibana Y et al., CRISPR screens identify genes essential for in vivo "
                     "virulence among proteins of hyperLOPIT-unassigned localization. mBio 2024",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253884",
            path="datasets/toxoplasma_acquisition_2026_08_14/",
            note="Only the newly measured in-vivo fitness values enter; copied comparator columns "
                 "in the summary workbook are not duplicated.", organism=organisms.TOXOPLASMA),
    Dataset("invivo_brain_transcriptome", "In vivo brain-stage transcriptome", "transcription",
            "RNAseq", "Tachyzoites, acute/chronic whole brain, and purified bradyzoites",
            INVIVO_BRAIN_COLUMNS, "7,663 (94.1%)", design=INVIVO_BRAIN_DESIGN, pmid="31726967",
            citation="Garfoot AL et al., Proteomic and transcriptomic analyses of early and "
                     "late-chronic Toxoplasma gondii infection shows novel and stage specific "
                     "transcripts. BMC Genomics 2019;20:859",
            url=SPRINGER.format(doi="s12864-019-6213-0",
                                f="12864_2019_6213_MOESM4_ESM.csv"),
            path="datasets/translation/proteomics/31726967/12864_2019_6213_MOESM4_ESM.csv",
            note="These columns are FPKM-derived transcript abundance, despite the mixed "
                 "transcriptome/proteome paper and the legacy proteomics directory. They belong "
                 "to transcription slots, never fitness.", organism=organisms.TOXOPLASMA),
    Dataset("gse132248_stress", "Alkaline-stress differentiation transcriptome", "transcription",
            "RNAseq", "Unstressed tachyzoites and alkaline-stressed bradyzoites",
            STRESS_COLUMNS, "7,880 (96.8%)", pmid="31955846", accession="GSE132248",
            design=GSE132248_DESIGN,
            citation="Waldman BS et al., Identification of a Master Regulator of Differentiation "
                     "in Toxoplasma. Cell 2020;180:359-372.e16",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132248",
            path="toxo_stage_atlas/data/transcriptomics/GSE132248_STAR_counts_matrix.tsv", organism=organisms.TOXOPLASMA),
    Dataset("morc_depletion", "MORC depletion and BFD1 perturbation transcriptome",
            "transcription", "RNAseq",
            "MORC knockdown, BFD1 knockout and BFD1 stabilization series", MORC_COLUMNS,
            "7,841 (96.3%)", design=MORC_DESIGN, accession="PXD058095",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD058095",
            path="toxo_stage_atlas/data/proteomics/"
                 "PXD058095_supp_DatasetEV1_MORC_RNAseq_counts_TPM.xlsx",
            note="The accession and file location sit in a proteomics collection, but the shipped "
                 "workbook is explicitly RNA-seq counts/TPM and is normalized as transcription. "
                 "The originating publication still needs confirmation before citation.", citation="Robert MG, Swale C, Pachano B, Dépéry L, Bellini V, Dard C, Cannella D, Corrao C, Belmudes L, Couté Y, Bougdour A, Pelloux H, Chapey E, Wallon M, Brenier-Pinchart MP, Hakimi MA. Uncovering biomarkers for chronic toxoplasmosis detection highlights alternative pathways shaping parasite dormancy. EM...",
            organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ genetic screens
    Dataset("crispr_invitro", "In vitro CRISPR fitness (HFF)", "DNA", "CRISPR_screen",
            "Competitive growth in fibroblasts", ("fit_invitro_hff",), "7,325 (90.0%)",
            pmid="27594426",
            citation="A Genome-wide CRISPR Screen in Toxoplasma Identifies Essential Apicomplexan Genes "
                     "(Sidik et al. 2016)",
            url="https://ars.els-cdn.com/content/image/1-s2.0-S0092867416310704-mmc3.xlsx",
            note="Competitive growth, NOT essentiality. Predicted from protein features at R2 = 0.453, "
                 "while the other screens are predicted at -0.105 to +0.102.", organism=organisms.TOXOPLASMA),
    Dataset("crispr_invivo_composite", "In vivo CRISPR composite scores", "DNA", "CRISPR_screen",
            "Differential fitness x significance in six mouse tissues after acute infection",
            ("fit_invivo_PE", "fit_invivo_lung", "fit_invivo_liver", "fit_invivo_spleen",
             "fit_invivo_heart", "fit_invivo_brain"),
            "7,395 (90.8%)", pmid="38977907",
            accession="Nat Microbiol 2024 Supplementary Data 5, sheet Genome-Wide Differential",
            citation="Giuliano CJ et al., CRISPR-based functional profiling of the Toxoplasma "
                     "gondii genome during acute murine infection. Nat Microbiol 2024;9:2323-2343",
            url="https://static-content.springer.com/esm/art%3A10.1038%2Fs41564-024-01754-2/"
                "MediaObjects/41564_2024_1754_MOESM3_ESM.zip",
            path="datasets/DNA/CRISPR_screen/38977907/"
                 "Supplementary Data 5 (Genome-wide mouse screen scores).xlsx",
            note="CITATION CORRECTED 2026-09-26. The four original tissues were fetched from "
                 "ToxoDB's tgonGt1CrisprFunc* tracks and cited to the 2019 platform paper "
                 "(PMID 31481656), whose own supplements are 36-620-gene libraries. They are this "
                 "study's genome-wide composite scores: Spearman 0.9991-0.9993 and a maximum "
                 "absolute difference of 5e-8 against the supplement, each tissue matching itself "
                 "best among all 32 numeric columns. Heart and brain come from the same sheet "
                 "(scripts/derive_deposits.py; parascape/deposits.py) and are the only in vivo "
                 "heart and brain CRISPR fitness there is; both are bottleneck-limited (medians "
                 "-7.9 and -7.1 raw), so most genes carry little information there. The ToxoDB "
                 "attributes are gone from release 71, so the supplement is now the durable "
                 "source. GT1 accessions; the 68 loci GT1 splits into A/B and ME49 does not are "
                 "averaged onto the one ME49 gene.", organism=organisms.TOXOPLASMA),
    Dataset("crispr_serum_restriction", "Serum-restriction CRISPR screens (10% vs 1% FBS)",
            "DNA", "CRISPR_screen",
            "Fitness in lipid-rich and lipid-limited medium, and the lipid-dependence difference",
            ("fit_lipid_rich_p8", "fit_lipid_limited_p8", "fit_lipid_rich_p4p5",
             "fit_lipid_limited_p4p5", "fit_serum_differential_p8",
             "fit_serum_differential_p4p5"),
            "7,395 (90.8%)", pmid="41407671",
            accession="Nat Commun 2025 Supplementary Data 2 (MOESM4)",
            citation="Bitew MA et al., A genome-wide CRISPR screen identifies GRA38 as a key "
                     "regulator of lipid homeostasis during Toxoplasma gondii adaptation to "
                     "lipid-rich conditions. Nat Commun 2025;16:11177",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12711892/supplementaryFiles",
            path="datasets/DNA/CRISPR_screen/41407671/41467_2025_66137_MOESM4_ESM.xlsx",
            note="Two independent genome-wide screens in HFF (Exp1 at passage 8; Exp2 at "
                 "passages 4, 5, 8), each in 10% and 1% serum. Replicate screens of one passage "
                 "are averaged. Sign as published and verified on the data: negative fitness = "
                 "depleted = needed (ribosomal proteins median -7.8 against -4.9, AUC 0.79-0.84); "
                 "a NEGATIVE differential means needed in lipid-RICH medium -- GRA38 "
                 "(TGGT1_312420), the paper's gene, is -6.66 in 10% and +0.33 in 1%. Fitness in "
                 "either serum IS fibroblast fitness again (rho 0.79-0.85 with fit_invitro_hff) "
                 "and is grouped with it for leakage; the differential is orthogonal to it "
                 "(rho 0.06) and is the new axis. The workbook's lipidomics sheets are not "
                 "gene-level and are not used.", organism=organisms.TOXOPLASMA),
    Dataset("crispr_glucose_limitation", "CRISPR screen without glucose or glutamine", "DNA",
            "CRISPR_screen",
            "Fitness on glucose alone, on glutamine alone, and which carbon source a gene needs",
            ("fit_complete_medium_2025", "fit_no_glutamine", "fit_no_glucose",
             "fit_glucose_dependence", "fit_glucose_dependence_fdr"), "7,393 (90.8%)",
            accession="bioRxiv 10.1101/2025.07.27.667068 Table S1",
            citation="Uboldi AD et al., Differentiation of Toxoplasma into latent forms is linked "
                     "to central carbon metabolism and requires a GID/CTLH-type E3 ligase. "
                     "bioRxiv 2025, doi:10.1101/2025.07.27.667068 (preprint)",
            url="https://www.biorxiv.org/content/10.1101/2025.07.27.667068v1.supplementary-material",
            path="datasets/DNA/CRISPR_screen/glucose_limitation_2025/TableS1.xlsx",
            note="An eighth genome-wide knockout screen, and the first that changes the carbon "
                 "source. Arms are measured against the post-selection library, so they are not "
                 "directly comparable with the input-referenced screens; the dependence column is "
                 "the authors' own contrast. Verified against the paper's biology: GDH1 ranks 1 of "
                 "8,155 and PEPCK 2 among genes needed without glucose, with BFD1 and all four GID "
                 "subunits on the other side. The differential is NOISY -- replicates agree at rho "
                 "0.10-0.17 and only 175 genes reach FDR 0.05 -- so the FDR ships beside it and the "
                 "column is a screen, not a measurement of one gene. A preprint: cite the journal "
                 "version once it exists.", organism=organisms.TOXOPLASMA),
    Dataset("crispr_parasite_density", "CRISPR screen at low and high parasite density", "DNA",
            "CRISPR_screen",
            "Fitness at low and high infection density, and which genes high density needs",
            ("fit_density_low", "fit_density_high", "fit_density_dependence",
             "fit_density_dependence_log10padj", "fit_density_dim"), "7,461 (91.7%)",
            pmid="42580337",
            accession="Cell 2026 Supplementary Table 1 (mmc2)",
            citation="Giuliano CJ, Kalluraya CA, Kloehn J, Sloan MA, Bunkofske ME, Hunter CA, "
                     "Soldati-Favre D, Harding CR, Lourido S. Convergent evolution of metabolic "
                     "regulation governs redox adaptation in Toxoplasma. Cell 2026 Aug, "
                     "doi:10.1016/j.cell.2026.07.029",
            url="https://ars.els-cdn.com/content/image/1-s2.0-S0092867426008275-mmc2.xlsx",
            path="datasets/DNA/CRISPR_screen/42580337/mmc2.xlsx",
            note="A genome-wide knockout library selected for four passages at MOI 1, then split "
                 "for four more at MOI 0.3 (low density) and MOI 3 (high). The arms are the "
                 "authors' passage-8 gene scores (mean gRNA log2 fold change to input; negative = "
                 "needed) and are fibroblast fitness again: r = 0.995 between them, as the paper "
                 "states, and rho 0.70 with fit_invitro_hff, so they are held out with it. The "
                 "dependence column is the authors' contrast on barcoded gRNA-UMI clones, "
                 "log2(high / low): NEGATIVE = needed at high density. It is orthogonal to bulk "
                 "fitness (rho -0.08) and is the new axis; -log10 of its Bonferroni-adjusted "
                 "t-test p ships beside it, and fit_density_dim marks the paper's 31 "
                 "density-inhibited mutants (NMNAT, NAD synthetase, NAD kinase, nicotinamidase, "
                 "the glucose transporter, TgPRO) among the ~6,150 genes the contrast scored. "
                 "Verified: r = 0.9951, 31 hits within the 32 genes at adj. p < 0.05, the 12 "
                 "high-confidence hits exactly from the stated rule. The 266-gene targeted "
                 "follow-up screen (with nicotinamide) is not shipped. GT1 accessions, resolved "
                 "to ME49 through the identity layer. The article is not open access; PMC blocks "
                 "scripted download, the publisher CDN serves the table.",
            organism=organisms.TOXOPLASMA),
    Dataset("crispr_macrophage", "Macrophage CRISPR screens", "DNA", "CRISPR_screen",
            "Naive BMDM and IFN-gamma survival", ("fit_naive_bmdm", "fit_ifng"), "7,402 (90.9%)",
            pmid="33067458",
            citation="Wang Y et al., Genome-wide screens identify Toxoplasma gondii determinants of "
                     "parasite fitness in IFN-gamma-activated murine macrophages. Nat Commun "
                     "2020;11:5258",
            url=SPRINGER.format(doi="s41467-020-18991-8", f="41467_2020_18991_MOESM5_ESM.xlsx"),
            note="Sign convention is INVERTED relative to the other screens. THE PREVIOUS CITATION "
                 "WAS WRONG and its own 'CONFIRM this is the source' warning was justified: PMID "
                 "25867017 is a 2015 JoVE video protocol using CHEMICAL mutagenesis, verified "
                 "against PubMed -- not a CRISPR screen, and it predates the first one. The entry "
                 "had copied that protocol's title verbatim. A video protocol cannot be the source "
                 "of 7,402 per-gene fitness scores; Wang 2020 is genome-wide in IFN-gamma-activated "
                 "macrophages, which is exactly what these two columns are.", organism=organisms.TOXOPLASMA),
    Dataset("crispr_young2019", "Young 2019 in vivo screen", "DNA", "CRISPR_screen",
            "In vivo fitness", ("fit_invivo_young2019",), "115", pmid="31481656",
            citation="Young J et al., A CRISPR platform for targeted in vivo screens identifies "
                     "Toxoplasma gondii virulence factors in mice. Nat Commun 2019;10:3963",
            url=SPRINGER.format(doi="s41467-019-11855-w", f="41467_2019_11855_MOESM6_ESM.xlsx"),
            note="Same paper as invivo_platform, a different supplementary table (MOESM6 vs MOESM5). "
                 "TARGETED, not genome-wide: the libraries are 200, 800 and 3200 gRNAs, which is why "
                 "this covers 115 genes rather than the proteome.", organism=organisms.TOXOPLASMA),
    Dataset("gra17_synthlethal", "GRA17 synthetic-lethal screen", "DNA", "CRISPR_screen",
            "RH and RH-delta-gra17 phenotype by passage; MAGeCK p-values",
            ("crispr_gra17ko_phenotype", "crispr_gra17_synthlethal_delta", "crispr_gra17_candidate"),
            "7,553 (genome-wide)", pmid="37498952",
            citation="Genome-wide CRISPR screen identifies genes synthetically lethal with GRA17, "
                     "a nutrient channel encoding gene in Toxoplasma",
            url=PLOS.format(doi="journal.ppat.1011543", s="s001"),
            path="datasets/DNA/CRISPR_screen/37498952/", organism=organisms.TOXOPLASMA),
    Dataset("invivo_platform", "In vivo CRISPR platform", "DNA", "CRISPR_screen",
            "Mean log fold-change across replicates", ("crispr_invivo_platform_lfc",), "168",
            pmid="31481656",
            citation="A CRISPR platform for targeted in vivo screens identifies Toxoplasma gondii "
                     "virulence factors in mice",
            url=SPRINGER.format(doi="s41467-019-11855-w", f="41467_2019_11855_MOESM5_ESM.xlsx"),
            path="datasets/DNA/CRISPR_screen/31481656/",
            note="Cites pre-2012 TGME49_0xxxxx accessions for every gene; must go through identity.py.", organism=organisms.TOXOPLASMA),
    Dataset("gra12", "GRA12 strains and mouse subspecies", "DNA", "CRISPR_screen",
            "Median L2FC in vitro and in vivo, DISCO score; two screens",
            ("crispr_gra12s1_l2fc_invitro", "crispr_gra12s1_l2fc_invivo",
             "crispr_gra12s1_disco", "crispr_gra12s2_l2fc_invitro",
             "crispr_gra12s2_l2fc_invivo", "crispr_gra12s2_disco"), "236 / 232",
            pmid="40240328",
            citation="GRA12 is a common virulence factor across Toxoplasma gondii strains and "
                     "mouse subspecies",
            url=SPRINGER.format(doi="s41467-025-58876-2", f="41467_2025_58876_MOESM5_ESM.xlsx"),
            path="datasets/DNA/CRISPR_screen/40240328/",
            note="The two screens are NOT replicates: in-vivo L2FC correlate at r = 0.41.", organism=organisms.TOXOPLASMA),
    Dataset("hosttx_effectors", "Host-transcription effector screen", "DNA", "CRISPR_screen",
            "Hotelling T2 plus full per-effector host-response signature",
            ("hosttx_T2", "hosttx_padj") + HOST_SIGNATURE_COLUMNS, "252 screened / 22 full signatures",
            design=HOSTTX_DESIGN,
            pmid="37827122", accession="GSE229505",
            citation="Butterworth S, Sanchez L et al., High-throughput identification of "
                     "Toxoplasma gondii effector proteins that target host cell transcription. "
                     "Cell Host Microbe 2023;31:1748-1762.e8",
            url=EPMC.format(pmcid="PMC12033024"),
            path="datasets/DNA/CRISPR_screen/37827122/",
            note="THIS IS THE DUAL PERTURB-SEQ STUDY: pooled CRISPR knockout of parasite effectors "
                 "read out by single-cell RNA-seq of BOTH the parasite and the infected host cell. "
                 "What is loaded is the per-effector SUMMARY, not the single-cell matrix: the "
                 "737,726-row host differential-expression table is represented by 20 PCA "
                 "coordinates, its L2 norm and substantial-DE count; PCA is a dimensional summary, "
                 "not a host-gene measurement. So this answers which effectors change the host and "
                 "how much, and cannot answer WHICH host gene any effector moves -- that needs the "
                 "differential-expression table imported per host gene, from GSE229505.",
            organism=organisms.TOXOPLASMA),

    Dataset("bioid_corpus_membership", "BioID/TurboID supplement membership corpus",
            "post_translation", "proximity_labelling",
            "Number of downloaded proximity-labeling studies whose supplement names each gene",
            ("n_bioid_studies",), "measured at build time",
            url=EPMC.format(pmcid="{pmcid}"),
            path="datasets/post_translation/BioID/",
            note="Membership is not enrichment and is never converted to an interaction edge.", organism=organisms.TOXOPLASMA),
    Dataset("ipms_corpus_membership", "IP-MS supplement membership corpus",
            "post_translation", "IP-MS",
            "Number of downloaded pulldown studies whose supplement names each gene",
            ("n_ipms_studies",), "measured at build time",
            url=EPMC.format(pmcid="{pmcid}"),
            path="datasets/post_translation/IPMS/",
            note="Membership is not enrichment and is never converted to an interaction edge.", organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ protein level
    Dataset("proteome_pru", "Pru proteome and IP abundance", "translation", "proteomics",
            "Median log2 iBAQ across replicates", ("protein_ibaq_log2",), "748 (9.2%)",
            accession="PXD043808, PXD065585",
            url="https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD065585",
            path="toxo_stage_atlas/data/proteomics/",
            note="Immunoprecipitation experiments of 424 and 594 proteins. Enrichment, NOT a deep "
                 "proteome; do not report as proteome-wide.", citation="Wang JL, Li TT, Zhang NZ, Wang M, Sun LX, Zhang ZW, Fu BQ, Elsheikha HM, Zhu XQ. The transcription factor AP2XI-2 is a key negative regulator of Toxoplasma gondii merogony. Nat Commun. 2024 15(1):793",
            organism=organisms.TOXOPLASMA),
    Dataset("proteome_total", "AP2XII-1/AP2XI-2 perturbation total proteome", "translation",
            "proteomics", "Replicate abundance and log2 fold-change during pre-sexual conversion",
            TOTAL_PROTEOME_COLUMNS, "3,005 (36.9%)", design=PROTEOME_TOTAL_DESIGN,
            pmid="38093015",
            accession="PXD039400, PXD042658",
            citation="Antunes AV et al., In vitro production of cat-restricted Toxoplasma "
                     "pre-sexual stages. Nature 2024;625:366-376",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD039400",
            path="toxo_stage_atlas/data/proteomics/"
                 "PXD039400_PXD042658_supp_SupplTable3_total_proteome.xlsx",
            note="An actual total proteome, not IP enrichment. The abundance and fold-change "
                 "columns are distinct quantification types and expression.total_proteome "
                 "normalizes them separately before they enter the cache.", organism=organisms.TOXOPLASMA),
    Dataset("phosphosites", "Phosphosite counts", "post_translation", "phosphoproteomics",
            "Count of phosphosites per protein, no positions", ("n_phosphosites", "has_phospho"),
            "1,175 (14.4%)",
            citation="Treeck M et al. 2011 -- CONFIRM against the file on disk",
            url="https://ars.els-cdn.com/content/image/1-s2.0-S1931312811002885-mmc2.xls",
            note="The URL downloads a real phosphoproteomics table, but that it is the source of "
                 "THIS column is inference rather than verification; confirm before citing. "
                 "Missing for 85.6% of genes; effectively an indicator of having been in a "
                 "phosphoproteomics experiment.", organism=organisms.TOXOPLASMA),
    Dataset("phospho_quantitative", "Oocyst-versus-tachyzoite phosphoproteome",
            "post_translation", "phosphoproteomics",
            "Measured-site counts and strongest up/down phosphosite ratios",
            QUANTITATIVE_PHOSPHO_COLUMNS, "1,603 (19.7%)", pmid="35164288",
            accession="PXD017032",
            citation="Wang Z-X et al., Comparative Phosphoproteomic Analysis of Sporulated "
                     "Oocysts and Tachyzoites of Toxoplasma gondii Reveals Stage-Specific "
                     "Patterns. Molecules 2022;27:1109",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD017032",
            path="toxo_stage_atlas/data/proteomics/"
                 "PXD017032_supp_TableS1_upregulated_phosphosites_oocyst_vs_tachy.xlsx",
            note="A per-gene cache cannot retain residue positions. It carries how many sites were "
                 "measured, how many moved each way and the median ratios; the source workbooks "
                 "remain the residue-level record.", organism=organisms.TOXOPLASMA),
    Dataset("oocyst_itraq", "Oocyst developmental-stage iTRAQ proteome", "translation",
            "proteomics", "iTRAQ abundance ratios across oocyst developmental stages",
            OOCYST_ITRAQ_COLUMNS, "2,079 (25.5%)", pmid="28626452", accession="PXD003765",
            design=OOCYST_ITRAQ_DESIGN,
            citation="Possenti A et al., Proteomic Differences between Developmental Stages of "
                     "Toxoplasma gondii Revealed by iTRAQ-Based Quantitative Proteomics. Front "
                     "Microbiol 2017;8:1732",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD003765",
            path="toxo_stage_atlas/data/proteomics/"
                 "PXD003765_supp_mmc2_iTRAQ_ratios_2095proteins.xls",
            note="The legacy XLS needs conversion before pandas can read it. Ratios are retained as "
                 "ratios rather than logged or centered, because moving their reference changes "
                 "the measurement.", organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ interactions
    Dataset("starpath_xlms", "StarPath crosslink MS", "post_translation", "XLMS",
            "Measured physical proximity; residue-level crosslinks and Chai-1 complexes",
            ("n_xlink_partners", "best_model_agreement"), "2,842 pairs / 1,630 genes",
            accession="bioRxiv 2026.09.01.748362",
            citation="StarPath: proteome-wide crosslinking mass spectrometry of Toxoplasma gondii. "
                     "bioRxiv 2026.09.01.748362",
            url="https://www.biorxiv.org/content/10.64898/2026.09.01.748362v1",
            path="starpath_crosslinks.json, starpath_dump/cifs/",
            note="RH88 accessions do NOT map to ME49 by suffix; use the alias column. 60% of predicted "
                 "complexes place no crosslink within reach; only 162 pairs are trustworthy.", organism=organisms.TOXOPLASMA),
    Dataset("pulldown_reprocessed", "Re-processed public pull-downs (PRIDE)", "post_translation", "IPMS",
            "Named bait conditions vs their project's controls, uniform Sage search", ("n_pulldown_partners",),
            "1,246 pairs / 31 named baits / 67 projects searched",
            accession="67 PRIDE projects, see parascape/data/ms_uniform/ms_curated_projects.tsv",
            url="https://www.ebi.ac.uk/pride/",
            note="Bait = the gene the condition is named after (ToxoDB symbol), prey = z >= 2; conditions whose "
                 "bait is not named are dropped. 0.0.14.0 took the top-enriched gene as bait, which matched the "
                 "named bait for 5 of 55 conditions; named baits recover compartment 6.6 points above the "
                 "baseline, the 0.0.14.0 pairs 5 points below it.",
            citation="Perez-Riverol Y et al. The PRIDE database at 20 years: 2025 update. Nucleic Acids Res. 2025",
            organism=organisms.TOXOPLASMA),
    Dataset("ipms_baits", "IP-MS of tagged baits", "post_translation", "IPMS",
            "Replicated pulldown vs untagged control", ("n_ipms_partners",), "64 pairs / 48 genes",
            accession="PXD043808, PXD065585",
            url="https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD043808/files",
            note="The PRIDE API lists the files for one accession; swap the accession in the path "
                 "for PXD065585. It returns JSON metadata, not the data -- follow the download "
                 "links it gives.", citation="Wang JL, Li TT, Zhang NZ, Wang M, Sun LX, Zhang ZW, Fu BQ, Elsheikha HM, Zhu XQ. The transcription factor AP2XI-2 is a key negative regulator of Toxoplasma gondii merogony. Nat Commun. 2024 15(1):793",
            organism=organisms.TOXOPLASMA),
    Dataset("foldseek_struct", "Foldseek structural similarity", "post_translation", "structure",
            "TM-align over Toxoplasma AlphaFold models, TM >= 0.7", ("n_struct_similar",),
            "11,684 pairs / 2,338 genes",
            derived_from=("mean_plddt",),
            note="COMPUTED HERE, so there is nothing to download: Foldseek all-vs-all over the "
                 "Toxoplasma AlphaFold models (see the alphafold entry for how to obtain those), "
                 "keeping pairs at TM >= 0.7. Needs no orthology, so it reaches lineage-specific effectors homology edges cannot.", organism=organisms.TOXOPLASMA),
    Dataset("bioid_corpus", "Proximity-labeling corpus", "post_translation", "BioID",
            "42 BioID/TurboID/APEX studies with a tagged Toxoplasma protein", (),
            "28 studies with data, 127 files",
            url=EPMC.format(pmcid="{pmcid}"),
            path="datasets/post_translation/BioID/",
            note="Downloaded and indexed; NOT yet parsed into edges. HOW TO REFETCH: this is a "
                 "harvest of many papers, so there is no single URL -- but nothing is lost. Every "
                 "one of the 97 studies has its PMCID and every file its filename recorded in "
                 "interaction_studies.parquet and interaction_study_members.parquet, so the whole "
                 "corpus reconstructs by substituting each PMCID into the URL above.", organism=organisms.TOXOPLASMA),
    Dataset("pulldown_corpus", "Pulldown corpus", "post_translation", "IPMS",
            "55 IP-MS / co-IP studies with a tagged Toxoplasma protein", (),
            "29 studies with data, 140 files",
            url=EPMC.format(pmcid="{pmcid}"),
            path="datasets/post_translation/IPMS/",
            note="Downloaded and indexed; NOT yet parsed into edges. Refetch as for bioid_corpus: "
                 "substitute each recorded PMCID into the URL above.", organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ literature
    Dataset("pubmed", "PubMed abstracts", "reference", "literature",
            "Titles and abstracts for co-mention and attention",
            # The per-tier paper counts belong here too, and `attention_depth` is declared as what it
            # is: np.select over exactly those three columns (`literature.attention_depth`). Without
            # the declaration the NEGATIVE control was embedding its own inputs -- the counts score
            # 0.25-0.43 against the tiering, under any workable threshold, because a count is not a
            # restatement of a tier while determining it completely.
            ("n_publications", "n_papers_focal", "n_papers_substantive", "n_papers_incidental",
             "attention_depth"), "33,924 records",
            derived_from=("n_papers_focal", "n_papers_substantive", "n_papers_incidental"),
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                "?db=pubmed&term=Toxoplasma&retmax=100000",
            path=".claude/skills/toxoplasma-scientist/corpus/pubmed_toxoplasma.jsonl",
            note="ASSEMBLED HERE from an E-utilities query rather than downloaded as a file: the "
                 "esearch above returns the PMID set, and efetch retrieves each record. The count "
                 "grows over time, so a rebuild will not reproduce 33,924 exactly -- record the "
                 "date. This corpus was built 2026.", organism=organisms.TOXOPLASMA),
    Dataset("pmc_oa", "PubMed Central open-access full texts", "reference", "literature",
            "Sectioned JATS XML", ("n_fulltext",), "6,667 articles",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
            path="/mnt/wd4tb/skill_corpora/toxoplasma-scientist/",
            note="A biased subset: only what publishers deposited open access. ASSEMBLED HERE: for "
                 "each PMID in the pubmed corpus that has a PMCID, fetch the JATS from the URL "
                 "above. Machine-local by size, which is why the built cache is what ships.", organism=organisms.TOXOPLASMA),

    Dataset("gse223620_bfd2_rip", "BFD2-bound transcriptome (RIP-seq, COMPUTED)", "transcription",
            "RIPseq", "Enrichment of each transcript in the BFD2 immunoprecipitation",
            ("bfd2_rip_log2_ip_over_input",), "7,463 genes (92%)", accession="GSE223620",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223620/suppl/"
                "GSE223620_ProcessedDataFile_BFD2.RIPseq.xls.gz",
            path="datasets/quarantine/2026_08_16_unverified/Tg/rna_binding_protein_targets/",
            note="COMPUTED: the deposit publishes read counts for the IP and the input, not the "
                 "ratio. Both are scaled to a common library size and the log2 taken, at a floor of "
                 "20 reads across the pair -- deliberately low, because the point of a RIP is the "
                 "enriched tail and a stricter floor would drop the genes the slot asks about. "
                 "Verified against the published mechanism: BFD2 binds and stabilises the BFD1 "
                 "transcript, and BFD1 comes out at +3.52, rank 32 of 8,090, the top 0.4%. BFD2's "
                 "own transcript is unremarkable at +0.31, which is what says the enrichment is not "
                 "an artefact of the tagged locus. One column and not a set: the slot holds one "
                 "protein's targets, and a second RIP would sit beside this rather than be averaged "
                 "into it.", pmid="37081202",
            citation="Licon MH et al., A positive feedback loop controls Toxoplasma chronic differentiation. Nat Microbiol 2023",
            organism=organisms.TOXOPLASMA),
    Dataset("gse245775", "Differentiation ribosome profiling (eIF1.2)", "translation", "RiboSeq",
            "RPF and RNA counts, and their ratio, in tachyzoites and pre-bradyzoites",
            GSE245775_COLUMNS, "7,880 genes (97%)", design=GSE245775_DESIGN,
            accession="GSE245775",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245775/suppl/"
                "GSE245775_RAW.tar",
            path="datasets/quarantine/2026_08_16_unverified/Tg/stage_conversion_phenotype/",
            note="The `prebrady` arms are 48 hours in RPMI pH 8.3 at ambient CO2, which the "
                 "submitters label `cell type: pre-bradyzoites`. Named for that and not for "
                 "`bradyzoite`: these are not tissue cysts. Verified by reproducing the paper's own "
                 "result from the counts -- BFD1 rises 3.6 log2 on conversion in the parental line "
                 "and 2.6 in the knockout, and BFD2 rises 1.4 and 0.1, so the knockout's failure to "
                 "induce BFD2 is visible in the column itself. LDH2, BAG1 and SRS also rise on "
                 "conversion, which is what confirms the arms are not swapped. Reached the map "
                 "proposed for `stage-conversion phenotype`, which it is not.", pmid="38782906",
            citation="Wang F et al., Translation initiation factor eIF1.2 promotes Toxoplasma stage conversion by regulating levels of key differentiation factors. Nat Commun 2024",
            organism=organisms.TOXOPLASMA),

    Dataset("gse313048_atac", "Promoter accessibility (ATAC-seq, COMPUTED)", "DNA", "ATACseq",
            "Mean ATAC coverage over the promoter, relative to the genome mean",
            ("atac_promoter_ut",), "7,988 genes (98%)", accession="GSE313048",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313048/suppl/"
                "GSE313048_ATACseq_GCN5b-KD_UT.bw",
            path="datasets/quarantine/2026_08_16_unverified/Tg/acetylation/",
            note="COMPUTED here: GEO serves this as a bigWig with no peak calls and no per-gene "
                 "table, so the summary is the mean coverage 1 kb either side of the transcription "
                 "start, over the genome mean. No peak calling and no thresholds -- those would be "
                 "modelling choices invented here rather than taken from the authors. Only the "
                 "UNTREATED arm is read; the deposit is a GCN5b knockdown and the depleted arm "
                 "answers a different question. Verified against expression: rho +0.50, and the top "
                 "decile of expressed genes carries 2.0 log2 more promoter signal than the bottom "
                 "decile. Correlates with fitness at rho +0.02, so it is not merely tracking "
                 "essentiality.", pmid="42778561",
            citation="Cannella D et al., Divergent SAGA complexes shape the Toxoplasma transcriptome for lytic cycle progression and host interaction. Nat Commun 2026",
            organism=organisms.TOXOPLASMA),
    Dataset("gse277553_cuttag", "HDAC3 occupancy (CUT&TAG, COMPUTED)", "DNA", "CUTandTAG",
            "Mean HDAC3 CUT&TAG coverage over the promoter, relative to the genome mean",
            ("cuttag_hdac3_promoter_ut",), "8,140 genes (100%)", accession="GSE277553",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277553/suppl/"
                "GSE277553_RAW.tar",
            path="datasets/quarantine/2026_08_16_unverified/Tg/chromatin_accessibility/",
            note="COMPUTED the same way as the ATAC column, from the untreated arm; the deposit's "
                 "other arm is an AP2XII-5 knockout. Two replicates and not three: "
                 "GSM8524430_UT_2.bw begins with eight 0xFF bytes and is not a bigWig, identically "
                 "whether taken from the series tar or fetched from GEO as a sample file, so the "
                 "corruption is in the deposit. It is skipped with a message rather than silently, "
                 "because a replicate dropped without saying so makes the mean smaller than the "
                 "note beside the column claims.", organism=organisms.TOXOPLASMA),

    Dataset("toxodb_palmitome", "S-palmitoylome (Foe 2015, via ToxoDB)", "post_translation",
            "proteomics", "17-ODYA enrichment per gene, against hydroxylamine and against palmitate",
            ("palmitome_odya_vs_hydroxylamine_log2", "palmitome_odya_vs_palmitate_log2"),
            "470 and 488 genes", pmid="26468752", accession="ToxoDB Foe palmitome",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/"
                "GenesByProteomicsDirecttgonGT1_quantitativeMassSpec_Foe_Lipidome_Palmitoylome_RSRC"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_palmitome_hydroxylamine.tsv",
            note="The paper is not open access and PMC serves its supplementary spreadsheets only "
                 "through a download interstitial, so the numbers come from ToxoDB's own query "
                 "service for the same dataset -- the authors' fold differences, not a re-analysis. "
                 "Two comparisons and only one is palmitoylation: hydroxylamine cleaves thioester "
                 "bonds, which is the bond an S-palmitoyl group makes, so that column is "
                 "thioester-specific; the palmitate competition shows only that the label is "
                 "fatty-acid-dependent and includes N-myristoylated proteins. Verified against known "
                 "substrates: ROP5 +2.20, GAP45 +1.34, AMA1 +0.93, MLC1 +0.71, IMC proteins +0.34, "
                 "against a measured-gene median of -0.17. ToxoDB reports a SIGNED fold difference "
                 "and not a ratio -- -3.12 means three-fold down -- so reading it as a ratio would "
                 "have made every depleted protein NaN and dropped half the table.", organism=organisms.TOXOPLASMA),

    Dataset("iedb_bcell", "Antibody epitopes (IEDB)", "reference", "immunity",
            "Distinct antibody epitope sequences per gene", ("n_bcell_epitopes",),
            "34 genes, 222 distinct epitopes", accession="IEDB bcell_search",
            url="https://query-api.iedb.org/bcell_search"
                "?parent_source_antigen_source_org_name=ilike.*Toxoplasma*",
            path="parascape/data/iedb_bcell_epitopes.tsv",
            note="From IEDB directly, NOT through ToxoDB, because ToxoDB's epitope integration is "
                 "not split by type and antigenicity is a question about antibodies. 189 of the 221 "
                 "genes in the ToxoDB epitope column have no antibody record at all, so the two are "
                 "genuinely different measurements filling different slots. Distinct epitope "
                 "SEQUENCES and not assay records: a protein studied by twenty groups accumulates "
                 "twenty records for one peptide, and counting records would rank antigens by "
                 "fashion. Verified by what tops it -- SRS29B (SAG1) 47, GRA6 29, GRA1 26, GRA4 20, "
                 "GRA7 16, MIC3 11, which is the panel commercial Toxoplasma serodiagnostic kits "
                 "are built from. Antigens are mapped by their product description, because IEDB "
                 "names them verbatim from ToxoDB; the trailing-symbol route resolves ten fewer and "
                 "loses SRS29B, the most studied antigen in the organism.", pmid="39558162",
            citation="Vita R et al., The Immune Epitope Database (IEDB): 2024 update. Nucleic Acids Res 2025",
            organism=organisms.TOXOPLASMA),
    Dataset("toxodb_epitopes", "IEDB epitopes mapped to genes (via ToxoDB)", "reference",
            "immunity", "How many IEDB epitopes ToxoDB maps to this gene",
            ("iedb_epitope_count",), "221 genes", accession="ToxoDB / IEDB",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/"
                "GenesWithEpitopes/reports/attributesTabular",
            path="parascape/data/toxodb_epitopes.tsv",
            note="ToxoDB's own join of IEDB against the ME49 proteome, at all three confidence "
                 "levels. NOT split by epitope type -- the integration does not expose that -- so "
                 "the count is T-cell and B-cell epitopes alike, which is why the column is named "
                 "iedb_ and not t_cell_. Verified by what comes out on top: SRS29B (SAG1) with 45, "
                 "then GRA6, GRA7, GRA2 and ROP18. Those are the canonical Toxoplasma serology "
                 "antigens, in the order a serologist would put them.", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.TOXOPLASMA),
    Dataset("toxodb_h4_acetylation", "Histone H4 acetylation (ChIP-chip, via ToxoDB)", "DNA",
            "ChIPchip", "Genome-wide H4 K5/K8/K12/K16 acetylation score within 1 kb of the gene",
            ("h4_acetylation_chip_score",), "7,515 genes (92%)",
            accession="ToxoDB Hakimi/Ali H4 acetylation",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/"
                "GenesByChIPchiptgonME49_chipChipExper_Hakimi_Ali_RSRC/reports/attributesTabular",
            path="parascape/data/toxodb_h4_acetylation.tsv",
            note="Verified as an ACTIVE mark must behave: rho +0.36 with transcription, +0.43 with "
                 "promoter ATAC, -0.02 with fitness, and genes in its top decile are expressed four "
                 "times as highly as those in its bottom. The Einstein H3K4me1 report from the same "
                 "site, the same assay type and the same query shape does the opposite -- its marked "
                 "genes have LESS accessible promoters -- and is in quarantine. This entry is the "
                 "counter-example that says that refusal is about the data and not about the reader.", organism=organisms.TOXOPLASMA),
    Dataset("toxodb_macrophage", "Expression in infected macrophages (via ToxoDB)",
            "transcription", "RNAseq",
            "Expression percentile in ME49-infected murine macrophages",
            ("macrophage_expression_percentile",), "8,140 genes (100%)",
            accession="ToxoDB Saeij 29 strains",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/"
                "GenesByRNASeqtgonME49_Saeij_Jeroen_strains_rnaSeq_RSRCPercentile"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_macrophage.tsv",
            note="The ME49 arm of a 29-strain panel, so the strain matches the rest of the map. "
                 "Correlates at rho +0.89 with the fibroblast transcriptome (`expr_tachy`). That is "
                 "a FINDING -- the parasite's transcriptional programme is largely independent of "
                 "which host cell it is in -- and not a construction: it is an independent "
                 "measurement in a different host context, with nothing to declare in derived_from. "
                 "It is written down here so that nobody counts the two as independent evidence when "
                 "they agree, which they mostly will.", organism=organisms.TOXOPLASMA),
    Dataset("toxodb_ec_numbers", "Enzyme classification (ToxoDB)", "reference", "annotation",
            "EC number per gene, and whether it has one", ("ec_number", "has_ec"),
            "1,313 enzymes of 8,140 genes", accession="ToxoDB ME49",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/GenesByTaxon"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_ec_numbers.tsv",
            note="An annotation rather than a measurement, with the same standing as the InterPro "
                 "domains that fill `domain content`. It matters because it is the ONLY gene-indexed "
                 "metabolic datum there is -- every other metabolism question in the catalog is "
                 "about metabolites, and a metabolite is not a gene. Verified against conservation: "
                 "enzymes have a Plasmodium ortholog 59.6% of the time against 30.4% for other "
                 "genes (odds 3.39, p = 8e-88), are lineage-specific a third as often, and are more "
                 "costly to lose in vitro. `has_ec` is 0 and not missing where ToxoDB reports no EC: "
                 "the whole proteome was asked, so no assignment is an answer about the gene.", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.TOXOPLASMA),
    Dataset("crosslink_interactome", "Crosslinking MS interactome", "post_translation", "XLMS",
            "How many proteins this one crosslinks to", ("n_crosslink_partners",),
            "494 proteins", accession="mBio 02159-25 supplementary file s0004",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12505969/supplementaryFiles",
            path="parascape/data/crosslink_partners.tsv",
            note="395 high-confidence protein pairs, counted per protein. Verified against the two "
                 "largest obligate complexes any cell has: 21 of 32 proteasome subunits are in the "
                 "interactome (odds 30.8, p = 1e-18) and 57 of 158 ribosomal proteins (odds 9.7, "
                 "p = 4e-30). Crosslinking finds stable abundant complexes, and if it did not find "
                 "those two it would not be finding complexes. Absent is absent: a protein with no "
                 "partner here may be in no complex or may simply not have crosslinked.", pmid="40874616",
            citation="Tomita T et al., Mapping a Toxoplasma gondii interactome by crosslinking mass spectrometry and machine learning. mBio 2025",
            organism=organisms.TOXOPLASMA),
    Dataset("toxonet", "ToxoNet cofractionation interactome", "post_translation", "coelution_MS",
            "How many proteins this one co-elutes with in the published high-confidence network",
            ("n_toxonet_partners",),
            "652 proteins / 2,063 pairs", accession="MassIVE MSV000092051",
            url="https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012208",
            path="parascape/data/toxonet_partners.tsv",
            note="Six biochemical cofractionation experiments, 420 fractions by LC-MS/MS, scored into "
                 "supervised and unsupervised networks and combined. The per-fraction peptide counts "
                 "(1,438 proteins x 420 fractions, the authors' GitHub Raw_Peptide_Counts) are a "
                 "profile view and are not in the node table yet. Absent is absent: a protein that "
                 "never eluted in these six experiments has no partner count, which is not evidence "
                 "that it binds nothing.", pmid="38900844",
            citation="Swapna LS, Stevens GC et al., ToxoNet: a high confidence map of protein-protein "
                     "interactions in Toxoplasma gondii. PLOS Comput Biol 2024",
            organism=organisms.TOXOPLASMA),
    Dataset("pvm_proximity", "PVM proximity labelling", "post_translation", "proteomics",
            "Whether the study placed this protein at the parasitophorous vacuole membrane",
            ("pvm_proximity_positive",), "1,274 genes (73 positive)", accession="mBio 00260-21 Data Set S1",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8576527/supplementaryFiles",
            path="parascape/data/pvm_proximity.tsv",
            note="One of the few binaries in the map with REAL zeros: the study publishes a "
                 "likely-negative list of 1,201 genes beside its 73 positives, so a zero here is a "
                 "measurement and not a gap -- for those 1,201 and only for them. Everything else "
                 "is NaN. Verified by what the positives are: 53 of 73 are dense granule proteins "
                 "against 0 of 1,201 negatives (Fisher p = 2e-77), and dense granule proteins are "
                 "exactly what Toxoplasma secretes into the vacuole and inserts into the membrane "
                 "it shares with the host cytosol.", pmid="34749525",
            citation="Cygan AM et al., Proximity-Labeling Reveals Novel Host and Parasite Proteins at the Toxoplasma Parasitophorous Vacuole Membrane. mBio 2021",
            organism=organisms.TOXOPLASMA),
    Dataset("cdpk1_substrates", "CDPK1 substrates (thiophosphate labelling)", "post_translation",
            "proteomics", "Thiophosphorylated peptides per gene from analog-sensitive CDPK1",
            ("cdpk1_thiophospho_peptides",), "361 genes", accession="eLife 85654 supplementary file 6",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10629828/supplementaryFiles",
            path="parascape/data/cdpk1_substrates.tsv",
            note="The enriched fraction only, one gene per peptide from the master accession the "
                 "search engine assigned -- counting every protein a shared peptide maps to would "
                 "credit ambiguous peptides several times. The count tracks abundance, as every "
                 "phosphoproteomic count does, and the top of it is HSP70, HSP90 and BiP. What says "
                 "it is nonetheless CDPK1's substrate set is the enrichment: microneme proteins are "
                 "11-fold over-represented (Fisher p = 2e-05) and CDPK1 is the kinase that governs "
                 "microneme secretion, myosin A is in it, and so is the HOOK protein that the paper "
                 "exists to report.", pmid="37933960",
            citation="Chan AW et al., Analysis of CDPK1 targets identifies a trafficking adaptor complex that regulates microneme exocytosis in Toxoplasma. Elife 2023",
            organism=organisms.TOXOPLASMA),
    Dataset("mrna_stability", "mRNA stability after actinomycin D", "transcription", "RNAseq",
            "Proportion of transcript remaining after five hours of transcription block",
            ("mrna_remaining_5h_actinomycin",), "412 genes", accession="PLoS Pathogens 1012857 Table S12",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11801735/supplementaryFiles",
            path="parascape/data/mrna_stability.tsv",
            note="A direct measurement: block transcription, wait, see what is left. Untreated "
                 "parasites at five hours, so the column is stability and not the iron response the "
                 "paper is about. BIASED BY CONSTRUCTION and the bias is worth stating -- the table "
                 "is the 426 transcripts that fell below 75% remaining, so it describes the unstable "
                 "tail and a gene absent from it is stable OR was not measured, which the column "
                 "cannot distinguish. Consistent with that: ribosomal-protein transcripts, which are "
                 "classically stable, are under-represented among the responders at odds 0.37.", pmid="39899594",
            citation="Sloan MA et al., Iron-mediated post-transcriptional regulation in Toxoplasma gondii. PLoS Pathog 2025",
            organism=organisms.TOXOPLASMA),
    Dataset("mrna_decay_gse329845", "Genome-wide mRNA decay after actinomycin D",
            "transcription", "RNAseq",
            "Wild-type mRNA remaining after 4 h of transcription block, relative to the median",
            ("mrna_log2_remaining_4h_actinomycin",), "5,944 (73%)", pmid="42580337",
            accession="GSE329845",
            citation="Giuliano CJ et al., Convergent evolution of metabolic regulation governs "
                     "redox adaptation in Toxoplasma. Cell 2026",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE329nnn/GSE329845/suppl/"
                "GSE329845_Processed_Data.csv.gz",
            path="datasets/transcription/RNAseq/GSE329845/GSE329845_Processed_Data.csv.gz",
            note="Raw counts, one 4 h time point, three replicates of vehicle and actinomycin D in "
                 "wild type (the TgPRO knockout arms are not used). Median-of-ratios size factors, "
                 "a moderated linear model with replicate blocking (parascape/deposits.py). No "
                 "spike-in, so a global loss of RNA is normalized away: 0 means as stable as the "
                 "typical transcript, not fully stable, and this is a relative decay, never a "
                 "half-life. Replicates agree at rho 0.96; ribosomal-protein mRNAs are stable "
                 "(+1.4 against -0.15, p = 6e-14). Genome-wide where mrna_stability is the "
                 "412-gene unstable tail of another study; the two do not correlate (rho -0.03 on "
                 "286 shared genes), which that tail's selection explains, so they are kept as "
                 "separate columns in different units.", organism=organisms.TOXOPLASMA),
    Dataset("gse302107_riboseq", "High-resolution ribosome profiling (5'UTR study)",
            "translation", "Ribo-seq",
            "Translation efficiency per replicate, footprints over matched RNA",
            ("te302107_tachy_r1", "te302107_tachy_r2"), "5,992 (73.6%)",
            accession="GSE302107",
            citation="Peters ML et al., 5' untranslated regions tune Toxoplasma translation. "
                     "bioRxiv 2025, doi:10.1101/2025.07.14.664749 (preprint)",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE302nnn/GSE302107/suppl/"
                "GSE302107_RPKM_and_TE.xlsx",
            path="datasets/translation/riboseq/GSE302107/GSE302107_RPKM_and_TE.xlsx",
            note="ME49 in HFF, two replicates of paired footprints and total RNA. The authors' TE is "
                 "a LINEAR ratio (verified: footprint RPKM / RNA RPKM for every row); shipped as "
                 "log2 to match the other TE columns, with a zero ratio -- no footprints counted -- "
                 "as missing rather than minus infinity. The most reproducible TE in the organism "
                 "(replicates rho 0.973, against 0.87 for GSE99395 and 0.67 for GSE245775) and "
                 "concordant with both (rho 0.78-0.79). Ribosomal proteins are the high-TE class "
                 "(median ratio 2.86 against 1.08). A preprint: cite the journal version once it "
                 "exists. The host sheet (7,943 human genes) is not used yet.", organism=organisms.TOXOPLASMA),
    Dataset("gse302108_utr5", "5' UTR architecture from reannotated transcripts", "transcription",
            "RNAseq",
            "Length, upstream AUGs and ORFs, and start-context strength of each 5' UTR",
            ("utr5_length", "utr5_n_uaugs", "utr5_n_uorfs", "utr5_n_oorfs",
             "utr5_n_inframe_ext", "utr5_kozak_score"), "5,992 (73.6%)",
            accession="GSE302108 / bioRxiv 10.1101/2025.07.14.664749 Supplementary Data 4",
            citation="Peters ML et al., 5' untranslated regions tune Toxoplasma translation. "
                     "bioRxiv 2025, doi:10.1101/2025.07.14.664749 (preprint)",
            url="https://www.biorxiv.org/content/10.1101/2025.07.14.664749v1.supplementary-material",
            path="datasets/translation/riboseq/GSE302108/"
                 "SupplementaryData4_TE_info_and_UTRfeatures.xlsx",
            note="Sequence properties of the untranslated region, from a reannotation built on "
                 "long reads and ribosome footprints -- not a measurement of the gene's behaviour, "
                 "which is why they are their own slot rather than part of translation. They "
                 "predict translation the way they should: upstream AUGs against efficiency at rho "
                 "-0.47, Kozak strength with it at +0.22. The study's reporter assay is NOT here: "
                 "its 30,235 scored sequences are variants of twelve endogenous UTRs, so it "
                 "describes sequences, not genes.", organism=organisms.TOXOPLASMA),
    Dataset("brady_subtypes", "Bradyzoite subtypes in the mouse brain (single-cell)",
            "transcription", "scRNAseq",
            "Average expression in each of five subtypes of in vivo bradyzoite",
            ("bzsub_A_expr", "bzsub_B_expr", "bzsub_C_expr", "bzsub_D_expr", "bzsub_E_expr"),
            "7,739 (95%)", pmid="41580398", accession="GSE311669 / Supplementary Data 1",
            citation="Ulu A et al., Bradyzoite subtypes rule the crossroads of Toxoplasma "
                     "development. Nat Commun 2026;17:1783",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12917143/supplementaryFiles",
            path="datasets/transcription/scRNAseq/41580398/41467_2026_68489_MOESM3_ESM.xlsx",
            note="Five columns because a tissue cyst is not one transcriptional state, which is "
                 "the paper's finding. All five are bradyzoites -- BAG1, LDH2, ENO1, SRS9 and CST1 "
                 "above the 92nd percentile in every group, SAG1 below the 41st -- and Group B "
                 "carries SRS22A at 3.27 against 0.34-0.66 elsewhere, the subtype signature. Mean "
                 "expression agrees with the shipped in vivo bradyzoite column at rho 0.75.", organism=organisms.TOXOPLASMA),
    Dataset("iron_depletion_proteome", "Proteome and transcriptome without iron", "translation",
            "proteomics",
            "Change in each protein, and in each transcript, after 24 h of iron depletion",
            ("iron_depletion_protein_log2fc", "iron_depletion_protein_padj",
             "iron_depletion_rna_log2fc"), "5,047 protein / 3,113 RNA", pmid="41925342",
            accession="mBio Tables S1 and S2",
            citation="Hanna JC et al., Global translational and metabolic remodeling during iron "
                     "deprivation in Toxoplasma gondii. mBio 2026;17:e0378825",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13170339/supplementaryFiles",
            path="datasets/translation/proteomics/41925342/mbio.03788-25-s0002.xlsx",
            note="The same paper the metabolome_iron row cites, whose proteome and RNA-seq that "
                 "row never took. Genome-scale on the protein side (5,052 groups, 3 + 3 "
                 "replicates); the RNA side is only the 3,113 genes of the paper's joint analysis, "
                 "a significance-filtered subset, so a missing RNA value is 'not reported' rather "
                 "than 'unchanged'. The paper's 61 iron-sulfur proteins shift down on balance "
                 "(median -0.04 against +0.02; 12 of the 16 that change significantly fall), a "
                 "modest effect. Despite the "
                 "title there is NO ribosome profiling in this paper -- translation is measured by "
                 "microscopy -- so it fills protein abundance under stress, not translation, and "
                 "the earlier reading of it as a translation dataset was wrong.", organism=organisms.TOXOPLASMA),
    Dataset("organelle_surface_turboid", "Organelle-surface proximity proteomes", "post_translation",
            "BioID",
            "Enrichment near the cytosolic face of the apicoplast, mitochondrion and ER",
            ("surface_apicoplast_log2fc", "surface_apicoplast_stringent",
             "surface_mitochondrion_log2fc", "surface_mitochondrion_stringent",
             "surface_er_log2fc", "surface_er_stringent"), "742 proteins",
            accession="bioRxiv 10.64898/2026.08.05.743015 Table S1",
            citation="Parker KV, Huet D. A proximity biotinylation approach for the identification "
                     "of membrane contact site proteins in Toxoplasma gondii. bioRxiv 2026, "
                     "doi:10.64898/2026.08.05.743015 (preprint)",
            url="https://www.biorxiv.org/content/10.64898/2026.08.05.743015v1."
                "supplementary-material",
            path="datasets/post_translation/BioID/organelle_surface_turboid_2026/media-1.xlsx",
            note="Baits anchored in each outer membrane with their tail in the cytosol, so this is "
                 "the OUTSIDE of an organelle -- a different question from hyperLOPIT, which says "
                 "which organelle a protein is in. Checked against it anyway: stringent "
                 "mitochondrial hits are mitochondrial at odds 13.8 and ER hits ER at 7.6, but the "
                 "apicoplast bait shows no enrichment for apicoplast proteins (odds 1.2, p = 0.8), "
                 "so that arm is recorded as proximity and not as a location. A protein a "
                 "bait never detected keeps a MISSING flag, not a zero: that bait did not test it. "
                 "One accession in the deposit is a backtick, repaired from its product text only "
                 "because that text names exactly one gene. A preprint.", organism=organisms.TOXOPLASMA),
    Dataset("myristoylome", "N-myristoylated proteome", "post_translation", "proteomics",
            "The authors' confidence that this protein is myristoylated, 3 high to 1 low",
            ("myristoylation_confidence",), "65 substrates", accession="eLife 57861 supplementary file 4",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7373427/supplementaryFiles",
            path="parascape/data/myristoylome.tsv",
            note="A category the catalog did not have. N-myristoylation is co-translational and "
                 "irreversible, has its own enzyme in NMT and its own drug programme, and its "
                 "substrates are published. Verified against chemistry rather than against "
                 "annotation: myristoylation happens on an N-terminal glycine, and all 65 of 65 "
                 "substrates have glycine at position 2 against 5.8% of every other gene "
                 "(Fisher p = 4e-79). No other column in the map can be checked that cleanly. "
                 "Taken from the paper rather than from PXD019677, its PRIDE deposit, which ships "
                 "MaxQuant archives of 250-340 MB apiece; the answer is a 65-row table in "
                 "supplementary file 4.", pmid="32618271",
            citation="Broncel M et al., Profiling of myristoylation in Toxoplasma gondii reveals an N-myristoylated protein important for host cell penetration. Elife 2020",
            organism=organisms.TOXOPLASMA),
    Dataset("toxodb_arginine_methylation", "Monomethylarginine proteome (via ToxoDB)",
            "post_translation", "proteomics",
            "Monomethylarginine sites reported per gene", ("n_arginine_methylation_sites",),
            "368 genes", accession="ToxoDB Yakubu monomethylarginine",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/GenesByPTM"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_arginine_methylation.tsv",
            note="Yakubu et al.'s RH proteomics, through ToxoDB's PTM search. Verified by substrate "
                 "class rather than by a metadata field: RNA-binding, RRM and helicase proteins are "
                 "enriched 2.9-fold among the methylated (Fisher p = 0.002) and transporters and "
                 "membrane proteins are depleted at odds 0.43. That is the PRMT substrate profile -- "
                 "RG and RGG motifs sit in RNA-binding proteins. The slot it fills did not exist "
                 "before: arginine methylation has its own writers, its own substrate class and its "
                 "own deposit, and its absence from the catalog was a gap rather than a lack of "
                 "data.", organism=organisms.TOXOPLASMA),
    Dataset("toxodb_nanopore_isoforms", "Novel transcript models (Nanopore, via ToxoDB)",
            "transcription", "LongRead",
            "How many novel TALON transcript models long reads support for this gene",
            ("novel_transcript_models",), "798 genes (10%)",
            accession="ToxoDB Stuart/Ralph nanopore",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/"
                "GenesByLongReadEvidence_tgonME49_Stuart_Ralph_nanopore_rnaSeqNextflow_RSRC"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_nanopore_isoforms.tsv",
            note="Incomplete-splice-match, novel-in-collection and novel-not-in-collection models, "
                 "at five supporting reads or more. `Known` is excluded because the annotated model "
                 "says nothing about isoform use, and `Genomic` because it is unspliced. Its power "
                 "is in PRESENCE rather than magnitude -- most genes that have a novel model have "
                 "one. Verified on that basis: genes with a novel model have a median of 6 exons "
                 "against 4 for genes without, Mann-Whitney p = 9e-43, which is the relationship "
                 "alternative splicing has to produce. Absent is NOT zero: a gene with no novel "
                 "model here may simply not have been sequenced deeply enough.", organism=organisms.TOXOPLASMA),
    Dataset("toxodb_enteroepithelial", "Enteroepithelial stage transcriptome (via ToxoDB)",
            "transcription", "RNAseq",
            "Expression in the feline enteroepithelial stages against tachyzoites",
            ("ees_vs_tachyzoite_log2",), "7,739 genes (95%)",
            accession="ToxoDB Ramakrishnan enteroepithelial",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/"
                "GenesByRNASeqtgonME49_Ramakrishnan_enteroepithelial_stages_ebi_rnaSeq_RSRC"
                "/reports/attributesTabular",
            path="parascape/data/toxodb_enteroepithelial.tsv",
            note="EES1-5 averaged against tachyzoites, sense strand, no fold-change floor. The only "
                 "life stage in the map that happens inside a cat. Verified against stage markers: "
                 "GRA11B, which is merozoite-specific, comes out at +8.99 log2 and the family A/B/C "
                 "merozoite antigens at +2.66, against a genome median of -0.14. ToxoDB reports a "
                 "SIGNED fold difference, so -1257.4 means 1257-fold down and is converted rather "
                 "than logged.", organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ PRIDE deposits
    # Counted from the submitters' own search output by `proteomics.deposit_counts`, never from the
    # raw spectra. Each column is "how many sites did THIS STUDY report on this gene", which is a
    # smaller claim than "how many sites does this gene have" and the only one the deposit supports.
    # Genes the study never saw are NaN rather than zero.
    Dataset("pride_acetylation", "Lysine acetylome (GCN5b)", "post_translation", "proteomics",
            "Acetylation sites reported per gene", ("n_acetylation_sites",),
            "3,921 genes measured", accession="PXD079431",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD079431",
            path="datasets/quarantine/2026_08_16_pride/Tg/acetylation/",
            note="Read from the deposit's own MaxQuant Sites tables. Held in quarantine rather than "
                 "the dataset archive: a deposit is promoted by being checked, not by being "
                 "downloaded, and the check here was reading the files and finding both Toxoplasma "
                 "genes and the modification named.", citation="Cannella D, Pachano B, Shahinas M, Belmudes L, deVries J, Corrao C, Pounot L, Hesse AM, Couté Y, Bougdour A, Swale C, Hakimi MA. Divergent SAGA complexes shape the Toxoplasma transcriptome for lytic cycle progression and host interaction. Nat Commun. 2026 17(1):10158",
            organism=organisms.TOXOPLASMA),
    Dataset("pride_proximity", "Proximity labelling", "post_translation", "proteomics",
            "Proximity partners reported per gene", ("n_proximity_partners",),
            "1,734 genes measured", accession="PXD059579",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD059579",
            path="datasets/quarantine/2026_08_16_pride/Tg/interaction_proximity_labelling/",
            note="mzIdentML rather than MaxQuant, and shipped as a lone .gz -- which is one "
                 "compressed file and not an archive, a distinction that read as an empty deposit "
                 "until it was handled.", citation="Diaz-Martin S, Swale C, Bellini V, Dobrescu I, Wenker J, Brenier-Pinchart MP, Braun L, Tollec A, Corrao C, Couté Y, Mas C, Laurent F, Bowler M, Hakimi MA, Bougdour A. Structural and functional characterization of TgGSK3, a druggable kinase in Toxoplasma gondii. Nat Commun. 2025 16(1):9765",
            organism=organisms.TOXOPLASMA),
    Dataset("pride_glycosylation", "O-fucosylated glycoproteins (AAL pulldown)",
            "post_translation", "proteomics",
            "Peptide identifications in the AAL lectin pulldown, per gene",
            ("n_o_fucosyl_peptides",), "394 genes", pmid=None, accession="PXD004426",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD004426",
            path="datasets/quarantine/2026_08_16_pride/Tg/glycosylation/",
            note="Aleuria aurantia lectin affinity purification, so the count is peptide "
                 "IDENTIFICATIONS and not sites -- the same standing as the proximity-labelling "
                 "column, which is also a claim about what came down rather than about a residue. "
                 "Verified against compartment: the pulldown is enriched for nucleus-chromatin at "
                 "odds 3.71 (p = 1.5e-22) and cytosol at 2.61, and not enriched for mitochondrion. "
                 "O-fucosylation through SPY is a nucleocytoplasmic modification and the paper "
                 "describes punctiform signal beside the nuclei, so that is the right answer. Keyed "
                 "on TGGT1_ accessions throughout.", citation="Bandini G, Haserick JR, Motari E, Ouologuem DT, Lourido S, Roos DS, Costello CE, Robbins PW, Samuelson J. O-fucosylated glycoproteins form assemblies in close proximity to the nuclear pore complexes of Toxoplasma gondii. Proc Natl Acad Sci U S A. 2016 Oct 11;113(41):11567-11572",
            organism=organisms.TOXOPLASMA),
    Dataset("pride_nitrosylation", "S-nitrosylation (iodoTMT)", "post_translation", "proteomics",
            "S-nitrosylation sites reported per gene", ("n_nitrosylation_sites",),
            "660 genes measured", accession="PXD046083",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD046083",
            path="datasets/quarantine/2026_08_16_pride/Tg/S_nitrosylation/",
            note="Counted only from the iodoTMT tables. Counting the whole txt folder put 90% of the "
                 "proteome in this slot, which is what a modification measured on nearly every gene "
                 "should always look like: a bug.", citation="Wang Z, Li J, Yang Q, Sun X. Global Proteome-Wide Analysis of Cysteine S-Nitrosylation in <i>Toxoplasma gondii</i>. Molecules. 2023 28(21):7329",
            organism=organisms.TOXOPLASMA),
    Dataset("pride_lactylation", "Lysine lactylome", "post_translation", "proteomics",
            "Lactylation sites reported per gene", ("n_lactylation_sites",),
            "515 genes measured", accession="PXD031526",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD031526",
            path="datasets/quarantine/2026_08_16_pride/Tg/lactylation/",
            note="The second lactylation deposit tried. PXD022700 ships a RAR that bsdtar cannot "
                 "open, and the 0 genes that produced was a fact about the reader, not about a study "
                 "that names 537 proteins. This one reads, and its `La (K)Sites` table is MaxQuant's "
                 "lactylation search. Keyed entirely on TGGT1_ accessions -- 515 of its 524 genes "
                 "reach the map through the identity layer and would reach none without it.", citation="Zhao W, Yu H, Liu X, Wang T, Yao Y, Zhou Q, Zheng X, Tan F. Systematic identification of the lysine lactylation in the protozoan parasite Toxoplasma gondii. Parasit Vectors. 2022 15(1):180",
            organism=organisms.TOXOPLASMA),
    Dataset("pride_ubiquitination", "Ubiquitination / SUMOylation (GlyGly)", "post_translation", "proteomics",
            "GlyGly sites reported per gene", ("n_ubiquitination_sites",),
            "128 genes measured", accession="PXD042937",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD042937",
            path="datasets/quarantine/2026_08_16_pride/Tg/ubiquitination_SUMOylation/", organism=organisms.TOXOPLASMA),

    Dataset("oxidative_stress_screen", "Oxidative-stress CRISPR screen", "DNA", "CRISPR_screen",
            "Screening score per gene under oxidative challenge",
            ("oxidative_stress_screen_score",), "7,384 genes (91%)", accession="PMC8216390 Data Sheet 1",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8216390/supplementaryFiles",
            path="datasets/quarantine/2026_08_16_unverified/Tg/fitness_oxidative_stress/",
            note="The authors' own `Screening score` sheet, not a recomputation from the guide "
                 "counts beside it in the same workbook -- they published the score, so it is "
                 "theirs to define. Negative is required. Verified by the sign and the extreme: "
                 "catalase comes out at -6.15, essentially the bottom of the whole screen, and it "
                 "is the enzyme that disposes of hydrogen peroxide. Peroxiredoxin (-1.57), "
                 "superoxide dismutase (-1.01), glutaredoxin (-0.71) and thioredoxin (-0.63) all "
                 "sit below the genome median of -0.38.", pmid="34163449",
            citation="Chen Y et al., Genome-Wide CRISPR/Cas9 Screen Identifies New Genes Critical for Defense Against Oxidant Stress in Toxoplasma gondii. Front Microbiol 2021",
            organism=organisms.TOXOPLASMA),
    # UNPUBLISHED. Manuscript under submission; this ships inside the data cache, so it is the first
    # thing to remove before any package release. Flagged here rather than only in a note because
    # `datasets.registry()` is what a release check would read.
    Dataset("spacr_escrt_screen", "Host ESCRT recruitment screen (UNPUBLISHED)", "DNA",
            "CRISPR_screen",
            "Per-gene effect on host TSG101 recruitment to the vacuole, by two models",
            ("escrt_recruitment_xgboost", "escrt_recruitment_maxvit"),
            "13 and 8 genes", accession="spaCR screen, bioRxiv 10.64898/2026.07.08.737057",
            citation="Olafsson EB et al., A pooled image-based CRISPR screen identifies EAF1 as a "
                     "T. gondii modulator of ESCRT subversion. bioRxiv 2026 (under submission)",
            url="https://doi.org/10.64898/2026.07.08.737057",
            path="datasets/quarantine/2026_08_16_unverified/Tg/escrt_screen/",
            note="A pooled image-based screen of secretory proteins, deconvolved to gene effects by "
                 "regression. The phenotype is host ESCRT recruitment and NOT invasion or egress, "
                 "so it fills a slot of its own rather than the invasion slot whose "
                 "high-content-imaging context it matches -- a slot names a question, not a method. "
                 "Both deconvolution models are shipped because their agreement is the "
                 "verification, and the agreement is close: TGGT1_244480 is rank 1 in each, "
                 "TGGT1_409250 and GRA14 fill out the top three of each, and EAF1 -- which the "
                 "PRIDE deposit PXD080696 identifies as TGGT1_225160 -- is rank 7 in BOTH. Two "
                 "independent deconvolutions landing the same gene at the same rank is a stronger "
                 "statement than any single ordering. An earlier version of this note called "
                 "TGGT1_244480 EAF1 and said EAF1 was rank 1; both were wrong, and the deposit's "
                 "own abstract is what settled it. "
                 "The MYR1 host bridge added the same day is verified by ESCRT machinery topping "
                 "it, so two unrelated datasets in this map now point at the same biology.", organism=organisms.TOXOPLASMA),
    Dataset("myr1_host_ip", "MYR1 host interactome (bridge)", "post_translation", "IPMS",
            "Host proteins co-immunoprecipitating with the parasite protein MYR1",
            ("bridge:host",), "219 host proteins, 1 parasite gene", pmid="32075880",
            accession="PXD016383",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD016383",
            path="parascape/data/host_bridges.parquet",
            note="The first BRIDGE in the project: pairs whose two ends are in different tables, "
                 "which `graph.npz` cannot hold because its edges are index pairs into the parasite "
                 "table. Verified twice over. The parasite side: MYR1 is rank 1 of 325 in its own "
                 "pulldown at +34.4, with MYR3 at 47 and GRA44, GRA7 and GRA9 in the top ten. The "
                 "host side against independent literature: PDCD6, which is ALG-2, is rank 1 of "
                 "219, and a 2026 paper reports Toxoplasma GRA8 engaging host ALG-2 at the vacuole; "
                 "its partner ALIX is rank 12 and VPS28 rank 62, so ESCRT as a class sits at "
                 "p = 0.006 against the rest of the host proteins. Two filters do the work and both "
                 "were got wrong first: a group is a contaminant group if ANY entry in it is one -- "
                 "MaxQuant prefixes only on the leading entry, so keratin hides mid-group and is "
                 "otherwise the four most enriched host proteins -- and two unique peptides are "
                 "required in BOTH bait replicates, which takes 674 host groups to 219.", citation="Cygan AM, Theisen TC, Mendoza AG, Marino ND, Panas MW, Boothroyd JC. Coimmunoprecipitation with MYR1 Identifies Three Additional Proteins within the Toxoplasma gondii Parasitophorous Vacuole Required for Translocation of Dense Granule Effectors into Host Cells. mSphere. 2020 5(1)",
            organism=organisms.TOXOPLASMA),
    Dataset("pv_host_uptake", "Host proteins at the vacuole", "post_translation", "proteomics",
            "How enriched a host protein is at the parasitophorous vacuole",
            ("pv_enrichment_log2",), "12 host proteins — 0.1% of the 21,020-row host space", accession="PLoS Pathogens 1010138 supplementary table",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8700025/supplementaryFiles",
            path="parascape/data/hs_host_proteins.parquet",
            note="A property OF a host protein rather than a bridge, because the bait is the "
                 "compartment and not a named parasite gene -- a bridge needs a parasite gene at one "
                 "end. Averaged over three infection contexts: tachyzoite-infected fibroblast, "
                 "bradyzoite-infected fibroblast and neuron. The sheet lists parasite and host "
                 "proteins together, which is how the authors show the experiment worked -- the "
                 "dense granule proteins top it -- and only the host rows are kept. Top of those: "
                 "PDCD6/ALG-2 at +5.90, VPS37C at +4.47, then CHMP4B, PEF1 and VPS28. That is the "
                 "FOURTH independent dataset in this map to put ALG-2 at the host-parasite "
                 "interface, after the MYR1, EAF1 and GRA35 pulldowns.", pmid="34898650",
            citation="Rivera-Cuevas Y et al., Toxoplasma gondii exploits the host ESCRT machinery for parasite uptake of host cytosolic proteins. PLoS Pathog 2021",
            organism=organisms.HUMAN),
    Dataset("metabolome_iron", "Metabolome and isotope labelling under iron deprivation",
            "reference", "metabolomics",
            "Steady-state metabolite levels and the fraction labelled from glucose or glutamine",
            ("metabolite_level_log2fc_iron_depleted", "metabolite_level_padj",
             "labelled_fraction_glucose", "labelled_fraction_glutamine"),
            "1,102 metabolites", accession="mBio 03788-25 Tables S3 and S5",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13170339/supplementaryFiles",
            path="parascape/data/metabolites.parquet",
            note="Rows are COMPOUNDS, not genes -- the first table in the project that is not the "
                 "node table, and the shape instruction 39 describes for host tables. The flux "
                 "column is one minus the unlabelled isotopologue, which is the only labelling "
                 "readout comparable between molecules of different carbon number. The archive's "
                 "two labelling sheets differ in whether they carry a title row, and assuming they "
                 "did not silently dropped the glucose arm: the sheet read fine and had no column "
                 "called `Metabolite`. Joining a second study means matching compound NAMES, which "
                 "is lossy; that cost is unpaid with one study and is the first thing to fix when a "
                 "second arrives.", pmid="41925342",
            citation="Hanna JC et al., Global translational and metabolic remodeling during iron deprivation in Toxoplasma gondii. mBio 2026",
            organism=organisms.TOXOPLASMA),
    Dataset("lipidome_vesicles", "Membrane lipid composition of parasite vesicles",
            "reference", "lipidomics",
            "Lipid species abundance, and its proportion against the host cell",
            ("lipid_ev_level_log2", "lipid_ev_vs_host_clr"),
            "194 lipid species", pmid="41716462",
            accession="Front Cell Infect Microbiol 1745625 Tables 1-3",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12913473/supplementaryFiles",
            path="parascape/data/metabolites.parquet",
            note="The SECOND study in the metabolite table, and the name-matching cost the entry "
                 "above warns about is not paid here: lipid shorthand and polar compound names are "
                 "different naming systems and none of the 194 species collides with the 1,102 "
                 "compounds. Rows are appended, not joined. These are read as PARASITE lipids "
                 "because the vesicles came from post-egress tachyzoites in host-cell-free medium, "
                 "and because the composition does not move when the host does: across four host "
                 "backgrounds the host cells differ in 1,018-1,362 species and the vesicles the "
                 "same parasite released in them differ in 0-4. A lipidome of an infected culture "
                 "would not have supported this slot at all -- most of that lipid is host. The "
                 "`vs_host` column is COMPUTED here, sample-centred so it compares proportion "
                 "rather than amount; the archive's own EV-minus-cell column is not used because "
                 "its transform could not be reproduced to better than 3 log units.", organism=organisms.TOXOPLASMA),
    Dataset("ms_uniform_research", "Uniform re-search of Toxoplasma PRIDE projects (protein abundance)",
            "post_translation", "proteomics",
            "Per gene and admitted PRIDE project: mean log2 Top3 protein abundance (median-centred per raw file) "
            "from one uniform Sage search of every project's raw files",
            _ms_uniform_columns(), "PRIDE projects curated as abundance-meaningful (see ms_curated_projects.tsv)",
            accession="PRIDE (ProteomeXchange); per-project list in parascape/data/ms_uniform/",
            url="https://ftp.pride.ebi.ac.uk/pride/data/archive/",
            path="parascape/data/ms_uniform/ms_project_abundance.parquet",
            note="RE-SEARCHED, not deposited: raw files streamed from PRIDE, converted (ThermoRawFileParser), searched "
                 "with Sage against ME49 + human + mouse + contaminants with reversed decoys "
                 "(scripts/ms_uniform_search.py); peptides at q <= 0.01 unique to one Toxoplasma gene, Top3 "
                 "(Silva et al. 2006), log2, median-centred per file (parascape/ms_genes.py). Admitted: curated as "
                 "abundance-meaningful (whole proteome, subcellular fraction or secretome; IP, proximity labelling, "
                 "crosslinking and PTM enrichment measure enrichment, not abundance), >= 100 genes and Spearman >= "
                 "0.15 with the existing proteome; the reason for every folder left out is in "
                 "ms_project_abundance_projects.tsv. Isobaric projects are per raw file (channels summed). "
                 "Per-condition values follow when sample designs are curated (instruction 104).",
            organism=organisms.TOXOPLASMA),
    Dataset("chromatin_atac_promoter", "Promoter accessibility, every public ATAC-seq study (COMPUTED)", "DNA", "ATACseq",
            "Per gene and unperturbed ATAC arm: mean log2 CPM + 1 of fragments in TSS-1000..TSS+200",
            _chromatin_columns("atac_promoter_prjna"), "~8,100 genes per column",
            accession="ENA/SRA BioProjects listed in parascape/data/chromatin_genes/chromatin_columns.tsv",
            url="https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&accession=<study>",
            path="parascape/data/chromatin_genes/chromatin_promoter.parquet",
            note="COMPUTED, not deposited: raw reads aligned to ME49 (bowtie2 --very-sensitive, MAPQ >= 30, duplicates "
                 "removed), MACS3 peaks, promoter fragment counts (scripts/chromatin/, parascape/chromatin_genes.py). "
                 "Unperturbed arms only. Positive control per column: Spearman with tachyzoite expression, rho +0.46 to "
                 "+0.54, random windows 0.02-0.03. Studies still running join when finished "
                 "(scripts/chromatin/rebuild_chromatin_columns.sh).", organism=organisms.TOXOPLASMA),
    Dataset("chromatin_histone_promoter", "Promoter histone-mark signal, public ChIP-seq (COMPUTED)", "DNA", "ChIPseq",
            "Per gene and histone mark: mean promoter log2 CPM + 1 (log2 IP over input when the study has an input)",
            _chromatin_columns("histone_"), "~8,100 genes per column",
            accession="ENA/SRA BioProjects listed in parascape/data/chromatin_genes/chromatin_columns.tsv",
            url="https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&accession=<study>",
            path="parascape/data/chromatin_genes/chromatin_promoter.parquet",
            note="COMPUTED like the ATAC columns. Studies without an input are FLAGGED `no_input` in "
                 "chromatin_columns.tsv (MACS3 local background only): every histone column so far. Sign fixed before "
                 "looking: active marks must correlate positively with expression, repressive ones not. Passed: "
                 "H4K31ac, H3K14ac, H3K4me3, H4 K5/8/12/16ac; weak (kept, flagged): H3K9me3; DROPPED: H3K4me1 "
                 "(rho -0.13) and H4K20me3 (+0.20), wrong sign; H4K31me1 has no a priori sign and correlates "
                 "-0.34 in two independent studies (kept, flagged). Factor ChIP, histone variants and perturbed arms "
                 "are listed with the reason in chromatin_samples.tsv.", organism=organisms.TOXOPLASMA),
    Dataset("rip_merip_enrichment", "RIP-seq / MeRIP / m5C-IP / eCLIP enrichment over input (re-quantified)",
            "transcription", "RIPseq",
            "Per gene, per immunoprecipitated factor or RNA modification: log2((IP TPM + 1) / (input TPM + 1)), the median "
            "over replicate pairs",
            _rip_columns(), "12 columns from 6 studies (30 IP/input pairs), 8,157 genes",
            design=RIP_MERIP_DESIGN,
            accession="PRJNA1017398, PRJNA1250472, PRJNA1450078, PRJNA693180, PRJNA873055, PRJNA926983 (SRA)",
            url="https://www.ncbi.nlm.nih.gov/sra/",
            path="parascape/data/rip_merip/rip_merip_enrichment.parquet",
            note="RE-QUANTIFIED, not deposited: raw IP and input runs quantified with salmon against ME49 "
                 "(scripts/rip/rip_merip_enrichment.py). The columns are ENRICHMENT, not abundance. Replicate Spearman "
                 "0.35-0.83 (rip_merip_columns.tsv; HA-BFD2 and TgPRO cMUT have one pair, so no replicate check). "
                 "Specificity against known targets (shuffled-gene null, parascape/rip_merip.py `specificity`): m6A "
                 "MeRIP ranks the independent GSE168155 peak genes higher (AUC 0.76-0.77), eIF4E1/2 rank ribosomal-protein "
                 "mRNAs higher (AUC 0.76-0.77; the target set is an assumption, not taken from those papers), "
                 "HA-BFD2 ranks BFD1 mRNA in the top 1.2 % (AUC 0.99; one gene), and ROCY1 eCLIP does NOT rank BFD1 "
                 "(AUC 0.47). m5C IP and TgPRO have no known-target set to test against. The authors' own HA-BFD2 "
                 "column (`bfd2_rip_log2_ip_over_input`) agrees at Spearman 0.94.", organism=organisms.TOXOPLASMA),
    Dataset("string_tgon_measured", "STRING v12.0, T. gondii VEG, organism's own evidence",
            "reference", "interaction",
            "Modules (Louvain communities of 10 or more genes) of STRING pairs with Toxoplasma's own experimental "
            "or curated-database evidence",
            ("string_module_measured",), "199 genes, 8 modules",
            pmid="36370105", citation="Szklarczyk D et al. Nucleic Acids Res 2023;51:D638-D646",
            url="https://stringdb-downloads.org/download/protein.links.full.v12.0/432359.protein.links.full.v12.0.txt.gz",
            path="parascape/data/interaction_labels/interaction_labels.parquet",
            note="Observed evidence only (channels `experiments` and `database`, nothing transferred). VEG locus "
                 "numbers equal ME49 ones. Built by scripts/labels/build_interaction_labels.py; source files "
                 "and SHA-256 in parascape/data/interaction_labels/sources.json (instruction 103).",
            organism=organisms.TOXOPLASMA),
    Dataset("string_tgon_transferred", "STRING v12.0, T. gondii VEG, evidence transferred from orthologs",
            "reference", "orthology",
            "Modules of STRING pairs whose transferred experimental or database score is at least 700",
            ("string_module_orthology",), "2,469 genes, 14 modules",
            pmid="36370105", citation="Szklarczyk D et al. Nucleic Acids Res 2023;51:D638-D646",
            url="https://stringdb-downloads.org/download/protein.links.full.v12.0/432359.protein.links.full.v12.0.txt.gz",
            path="parascape/data/interaction_labels/interaction_labels.parquet",
            note="COPIED from other organisms: a label, never a measurement of Toxoplasma. STRING co-expression "
                 "and text mining are not used (co-expression is circular with the transcript features).",
            organism=organisms.TOXOPLASMA),
    Dataset("corum_human_by_orthology", "CORUM human complexes via OrthoMCL 6.21 orthogroups",
            "reference", "orthology",
            "The most specific human CORUM complex that keeps 10 Toxoplasma genes, mapped through orthogroups",
            ("corum_complex_orthology",), "414 genes, 26 complexes",
            pmid="36382402",
            citation="Tsitsiridis G et al. Nucleic Acids Res 2023;51:D539-D545; OrthoMCL release 6.21",
            url="https://mips.helmholtz-muenchen.de/corum/",
            path="parascape/data/interaction_labels/interaction_labels.parquet",
            note="COPIED by orthology: subunit UniProt -> Ensembl gene (HGNC) -> OrthoMCL 6.21 orthogroup -> "
                 "Toxoplasma genes; orthogroups with more than 3 Toxoplasma genes are not used and a complex "
                 "needs 2 mapped orthogroups.",
            organism=organisms.TOXOPLASMA),
    Dataset("literature_affinage", "Experimental findings read from single-gene papers",
            "reference", "literature",
            "Per gene: the compartment shown by experiment, whether it is shown to act on the host, "
            "and how many papers report location, phenotype, activity, partners, complexes and structure",
            ("lit_compartment", "lit_host_facing", "lit_n_papers", "lit_n_localisation", "lit_n_phenotype",
             "lit_n_activity", "lit_n_partner", "lit_n_complex", "lit_n_host_facing", "lit_n_structure",
             "lit_evidence_type", "lit_species", "lit_strains", "lit_stages", "lit_n_direct",
             "lit_n_orthology", "lit_n_contexts", "lit_source_species", "lit_phylo_distance",
             "lit_orthology_weight"),
            "766 genes, 1,094 papers", accession="PubMed abstracts via NCBI E-utilities",
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            path="parascape/data/literature_affinage/literature_gene_labels.parquet",
            note="READ, not deposited: 2,963 abstracts linked to genes by the release literature scan "
                 "(catalogue papers naming more than 50 genes dropped, at most 20 per gene) were each "
                 "read by Claude Code subagents under fixed rules (scripts/literature_affinage/"
                 "READING_RULES.md), once for the genes it was selected for and once more for every "
                 "other gene its abstract names: a finding is kept only when THIS paper shows it by a direct "
                 "experiment for a protein the abstract itself names. Fixed checks A1-A7 with no model "
                 "screened the output; seven ATP synthase subunits credited from their product names "
                 "were excluded by hand, and 46 findings whose protein the abstract names only as a "
                 "family are kept in the findings table but not used here. Where hyperLOPIT also "
                 "places the gene, 64.7% of 340 agree on the compartment and 68.5% on the organelle "
                 "against 9.6% and 10.7% for the same comparison with the labels shuffled between the "
                 "genes (a secreted destination counts as its organelle of origin). SECOND RUN, "
                 "2026-12-10: the papers published since were read the same way (+104 findings) and "
                 "every finding now carries the context it was measured in -- strain and life-cycle "
                 "stage, Einar's item 134. CONTEXT FROM DEPOSITS AND METHODS, 2026-12-11 (Einar: 'look "
                 "at the accession database metadata ... if it is not there it should be in the "
                 "methods section'): the strain of each paper was read from the GEO/SRA/BioSample/"
                 "PRIDE records linked to it (107 papers), else the Methods of its PMC full text "
                 "(554), and 433 papers stay unspecified (384 have no full text in PMC); see "
                 "scripts/literature_affinage/stage4_*. Findings: RH 1,087, PRU 121, ME49 67, GT1 "
                 "13, a paper strain set written 'A|B' 398, unspecified 904. Einar counts another "
                 "strain as orthology, ranked by lineage: ME49 (the reference genome) is `direct` "
                 "(67 findings), another type II strain or another lineage is `orthology` "
                 "(1,641; weights 0.95 / 0.9), and a finding with no strain is `unspecified` (904). "
                 "These labels come from the same papers as literature co-mention and "
                 "attention depth, so those must never be used to score them. Method after Di Bernardo "
                 "and Cheeseman, arXiv 2607.02217 (2026).",
            organism=organisms.TOXOPLASMA),
    Dataset("literature_affinage_pf", "Experimental findings read from single-gene papers (Plasmodium)",
            "reference", "literature",
            "Per gene: the compartment shown by experiment, whether it is shown to act on the host, "
            "and how many papers report location, phenotype, activity, partners, complexes and structure",
            ("lit_compartment", "lit_host_facing", "lit_n_papers", "lit_n_localisation", "lit_n_phenotype",
             "lit_n_activity", "lit_n_partner", "lit_n_complex", "lit_n_host_facing", "lit_n_structure",
             "lit_evidence_type", "lit_species", "lit_strains", "lit_stages", "lit_n_direct",
             "lit_n_orthology", "lit_n_contexts", "lit_source_species", "lit_phylo_distance",
             "lit_orthology_weight"),
            "882 genes, 1,977 papers", accession="PubMed abstracts via NCBI E-utilities",
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            path="parascape/data/literature_affinage_pf/literature_gene_labels.parquet",
            note="READ, not deposited, 2026-12-10: the same run as the Toxoplasma arm over the "
                 "P. falciparum literature, with that organism's reading rules "
                 "(scripts/literature_affinage/READING_RULES_PF.md): the compartments are the 24 "
                 "niches of the falciparum schizont hyperLOPIT map plus the places a schizont map "
                 "has no niche for (the food vacuole, exonemes, osmiophilic bodies), and the rules "
                 "turn away the two kinds of paper that dominate this corpus but say nothing about "
                 "a protein -- resistance-allele frequency surveys and vaccine-antigen "
                 "immunogenicity. 3,729 findings, 887 genes, 1,977 papers. EVERY finding carries "
                 "its context (item 134): species, strain and life-cycle stage. The strain is read "
                 "from the paper's deposits (130 papers) or the Methods of its PMC full text (700), "
                 "1,147 papers unspecified (2026-12-11). Every strain separate (Einar, 2026-12-11): "
                 "941 findings were measured in 3D7, the reference genome (`direct`); NF54, the "
                 "parent of 3D7 (weight 0.95), and every other line or isolate (0.9) are "
                 "`orthology` with the other species, 1,002 findings in all; 1,786 name no line "
                 "(`unspecified`). Before the context stage 3,505 findings were direct, "
                 "222 on another Plasmodium or Toxoplasma orthologue "
                 "(`orthology`, Einar 2026-12-10: 'treat cross species and cross strain labels as "
                 "a type of orthology'), and 2 in a paper that does not say which species. A "
                 "falciparum sequence expressed in P. berghei is direct; another species' sequence "
                 "carried in a falciparum line is orthology, because what was measured is the other "
                 "protein. 14 genes rest on orthology alone. Where the falciparum schizont "
                 "hyperLOPIT map also places the gene, 65.9% of 220 direct labels agree on the "
                 "compartment and 67.3% on the organelle, against 10.4% and 11.0% with the labels "
                 "shuffled; the 2 orthology-only genes with a compartment both disagree, which at "
                 "n=2 is a number to report and not to read. 242 genes are placed by a paper and "
                 "not by the map at all. These labels come from the same papers as the Pf "
                 "literature co-mention and attention columns, so those must never be used to "
                 "score them.",
            organism=organisms.FALCIPARUM),
    Dataset("literature_affinage_pb", "Experimental findings read from single-gene papers (rodent malaria)",
            "reference", "literature",
            "Per gene: the compartment shown by experiment, whether it is shown to act on the host, "
            "and how many papers report location, phenotype, activity, partners, complexes and structure",
            ("lit_compartment", "lit_host_facing", "lit_n_papers", "lit_n_localisation", "lit_n_phenotype",
             "lit_n_activity", "lit_n_partner", "lit_n_complex", "lit_n_host_facing", "lit_n_structure",
             "lit_evidence_type", "lit_species", "lit_strains", "lit_stages", "lit_n_direct",
             "lit_n_orthology", "lit_n_contexts", "lit_source_species", "lit_phylo_distance",
             "lit_orthology_weight"),
            "251 genes, 323 papers", accession="PubMed abstracts via NCBI E-utilities",
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            path="parascape/data/literature_affinage_pb/literature_gene_labels.parquet",
            note="READ, not deposited, 2026-12-12 (Einar: 'why do you compare to p.f. Most studies are on "
                 "berghei right?'): the same run as the other two arms over the RODENT-MALARIA "
                 "literature -- P. berghei, P. yoelii, P. chabaudi -- with its own reading rules "
                 "(scripts/literature_affinage/READING_RULES_PB.md). The corpus is the whole PubMed "
                 "result for the three species (8,258 papers); 689 of them name a PBANKA gene, and the "
                 "130 gene-paper pairs already read on the falciparum arm were skipped, leaving 601 "
                 "papers read in 10 batches. 623 findings, 251 genes, 323 papers; 101 genes get a "
                 "compartment, 21 are shown acting on the host, 36 partner pairs, 91 doubts. The "
                 "compartments are the 24 falciparum schizont hyperLOPIT niches plus the places a "
                 "blood-stage map has no niche for -- the hepatocyte and its vacuole membrane, the "
                 "sporozoite surface, the ookinete crystalloid and micropyle. EVERY finding carries its "
                 "context (item 134): species, strain and life-cycle stage, the strain read from the "
                 "deposits linked to the paper (22 papers) or the Methods of its PMC full text (135); "
                 "166 papers state none. The reference is ANKA, the strain of the reference genome: 274 "
                 "findings are direct, 34 come from a clone or reporter line of ANKA (weight 0.95) and "
                 "13 from another berghei line (0.9), 78 from another rodent-malaria species -- which "
                 "share the subgenus Vinckeia with berghei and are therefore the CLOSEST other species, "
                 "0.8, not the 0.4 the falciparum arm gives them -- 38 from a primate-infecting "
                 "Plasmodium (0.6) and 2 from Toxoplasma (0.2); 184 findings name no line. Einar, "
                 "2026-12-12: an experiment on another species orthologue is a finding with that "
                 "species, not a doubt. P. berghei has no hyperLOPIT map, so the agreement check of the "
                 "other arms runs against the falciparum schizont map through the one-to-one "
                 "orthologue: 59.3 % of the 27 genes both place agree at the organelle level against "
                 "10.8 % with the labels shuffled (63.2 % of 19 for the findings measured in ANKA). "
                 "`pbanka_orthologues.parquet` beside the tables holds the mapping to PF3D7 and TGME49 "
                 "(OrthoMCL release 6.21 groups file; the PlasmoDB ortholog tables need a login since "
                 "VEuPathDB release 71, so they were not used): 2,217 one-to-one pairs with T. gondii "
                 "and 3,640 with P. falciparum.", organism="Pb"),
    # The PlasmoGEM screens above are measurements; these are the LABELS built from them (item 138,
    # step 2) -- one three-class call per life-cycle step, carried onto the Toxoplasma and falciparum
    # one-to-one orthologues. Both records point at the same long table, which also holds the native
    # berghei rows; `parascape.plasmogem_labels` holds the rules and `scripts/labels/
    # build_plasmogem_labels.py` writes it.
    Dataset("plasmogem_lifecycle_labels", "PlasmoGEM life-cycle knockout phenotypes (copied by orthology)",
            "reference", "orthology",
            "Whether the P. berghei orthologue can be lost at each step of the malaria life cycle",
            ("pgem_label_blood", "pgem_label_male_gametocyte", "pgem_label_female_gametocyte",
             "pgem_label_male_fertility", "pgem_label_female_fertility", "pgem_label_oocyst",
             "pgem_label_sporozoite", "pgem_label_liver"),
            "1,353 of 8,140 Toxoplasma genes (16.6%); blood stage 1,351", pmid="28708996",
            citation="Bushell E et al. Cell 2017;170:260-272.e8; Stanway RR et al. Cell 2019;179:1112-1128.e26; "
                     "Russell AJC et al. Cell Host Microbe 2023;31:305-319.e10; Sayers CP et al. Cell Systems "
                     "2024;15:1075-1091.e6; OrthoMCL release 6.21",
            url="https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes",
            path="parascape/data/plasmogem_labels/plasmogem_lifecycle_labels.parquet",
            note="LABELS, not a measurement of this organism: the knockout phenotypes of the four "
                 "PlasmoGEM screens above (the `pb_plasmogem_*` datasets, which hold the numbers as "
                 "measured in P. berghei) turned into one call per life-cycle step and carried onto the "
                 "ONE-TO-ONE P. berghei orthologue of each gene (OrthoMCL release 6.21 orthogroups, the "
                 "same groups file every other orthology bridge here uses; PlasmoDB ortholog tables now "
                 "need a login, so they are not used). An orthogroup with paralogues on either side names "
                 "no single orthologue and transfers nothing. Classes: `essential` (the knockout cannot be "
                 "made, or the step is lost), `dispensable` (lost at no measured cost) and, for the blood "
                 "stage alone, `slow`, the only step that measures a growth rate. 'Insufficient data', "
                 "'No power' and 'No data' are the screen declining to answer and are left UNLABELLED, "
                 "never read as 'not reduced' -- at the mosquito and liver steps that is a third to a half "
                 "of the genes measured. Every row records the evidence type (`orthology`), the berghei "
                 "gene it came from, the item-134 distance class (`outside Plasmodium`) and its weight "
                 "(0.2), which is recorded and applied nowhere. Rules and columns: "
                 "`parascape.plasmogem_labels`; built by `scripts/labels/build_plasmogem_labels.py`; "
                 "label-catalogue entries, one per step, under 'knockout phenotype, ... (PlasmoGEM "
                 "P. berghei, copied by orthology)'.", organism=organisms.TOXOPLASMA),
    Dataset("plasmogem_lifecycle_labels_pf", "PlasmoGEM life-cycle knockout phenotypes, P. falciparum "
            "(copied by orthology)", "reference", "orthology",
            "Whether the P. berghei orthologue can be lost at each step of the malaria life cycle",
            ("pgem_label_blood", "pgem_label_male_gametocyte", "pgem_label_female_gametocyte",
             "pgem_label_male_fertility", "pgem_label_female_fertility", "pgem_label_oocyst",
             "pgem_label_sporozoite", "pgem_label_liver"),
            "2,155 of 5,720 P. falciparum genes (37.7%); blood stage 2,150", pmid="28708996",
            citation="Bushell E et al. Cell 2017;170:260-272.e8; Stanway RR et al. Cell 2019;179:1112-1128.e26; "
                     "Russell AJC et al. Cell Host Microbe 2023;31:305-319.e10; Sayers CP et al. Cell Systems "
                     "2024;15:1075-1091.e6; OrthoMCL release 6.21",
            url="https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes",
            path="parascape/data/plasmogem_labels/plasmogem_lifecycle_labels.parquet",
            note="The same labels on the falciparum side of the map, from the same long table, built the "
                 "same way: the PlasmoGEM call of the ONE-TO-ONE P. berghei orthologue (OrthoMCL 6.21; "
                 "3,640 one-to-one pairs, the pairing `fitness_inference` also found and which agrees with "
                 "the pairing the PlasmoGEM consortium publishes, Spearman 0.999). What differs from the "
                 "Toxoplasma record is the distance crossed: berghei is `rodent-infecting Plasmodium` from "
                 "P. falciparum (weight 0.4), not `outside Plasmodium` (0.2). NOTE for a benchmark: the "
                 "eight PlasmoGEM conditions of the falciparum fitness matrix "
                 "(`fitness_inference.PB_CONDITIONS`) are the SAME measurement, so a model scored on these "
                 "labels must not be given those columns.", organism=organisms.FALCIPARUM),
    Dataset("curated_enteric_fitness", "Enteric / sexual-cycle fitness per gene (CURATED)",
            "reference", "literature",
            "Gene disruptions carried through the feline stage with oocyst output measured",
            ("enteric_oocyst_yield", "enteric_sporulation", "enteric_measurements"),
            "8 genes, 4 studies", accession="PMIDs 28288194, 30728393, 36809045 and PMC12942651",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5363998/fullTextXML",
            note="THIRD curated source, and it exists because the sweeps that closed this slot "
                 "looked for a POOLED SCREEN through the enteroepithelial stages and correctly "
                 "found none -- nobody has put a barcoded library through a cat. But the slot asks "
                 "whether disrupting a gene costs the parasite oocysts, and feeding one knockout to "
                 "a cat answers that one gene at a time. Two papers were found and REFUSED for "
                 "failing the bar: one says the cat experiment 'should be carried out', one says "
                 "oocysts were seen but the numbers were 'not quantified'. Four of the ten rows are "
                 "unchanged, and they are the strongest rows here -- deleting all four LEA genes at "
                 "once left oocyst yield alone (30 against 34 million from paired kittens), which a "
                 "single knockout could not have established because redundancy could have hidden "
                 "it. Yield and sporulation are separate columns because HAP2 sheds a few oocysts "
                 "that never sporulate while Grx5 sheds fewer that sporulate poorly, and those are "
                 "different events. Magnitudes stay in the evidence text: they are not comparable "
                 "across cats, strains and inocula, and one numeric column would invent a precision "
                 "the experiments do not have.", pmid="28288194",
            citation="Wang ZT et al., The aromatic amino acid hydroxylase genes AAH1 and AAH2 in Toxoplasma gondii contribute to transmission in the cat. PLoS Pathog 2017",
            organism=organisms.TOXOPLASMA),
    Dataset("curated_drug_sensitivity", "Drug sensitivity per gene (CURATED)", "reference",
            "literature",
            "Knockouts with a measured shift in sensitivity to a named compound",
            ("drug_compounds_tested", "drug_sensitivity_shifts", "drug_sensitivity_directions"),
            "3 genes, 2 compounds", accession="mBio, PMID 41025776",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12607627/fullTextXML",
            note="SECOND curated source, and it exists because six catalogue sweeps looked for a "
                 "genome-wide chemogenomic screen and correctly found none -- while the sentence they "
                 "tested, 'no screen exists', is not the same statement as 'the question cannot be "
                 "answered'. That is the same error the lipid slot took three passes to notice. The "
                 "bar is a MEASURED shift under a NAMED compound, not 'an inhibitor of this protein "
                 "kills the parasite', which is target engagement and has its own slot; a test "
                 "asserts no row's evidence reads that way. `unchanged` rows are KEPT -- a "
                 "transporter deleted with no effect on analog sensitivity is a result, and dropping "
                 "those would leave the column looking like a list of hits. TgENT3's two rows were "
                 "measured in a ΔTgAT1 background and say so, because reading a double mutant's "
                 "phenotype off one of its genes is its own error. The per-row product check earned "
                 "its keep immediately: the annotation calls TGME49_244440 'adenosine transporter "
                 "AT1', which is independent confirmation the accession is TgAT1.", pmid="41025776",
            citation="Messina G et al., Impact of equilibrative nucleoside transporters on Toxoplasma gondii infection and differentiation. mBio 2025",
            organism=organisms.TOXOPLASMA),
    Dataset("curated_resistance_alleles", "Validated resistance-conferring mutations (CURATED)",
            "reference", "literature",
            "Mutations shown to CAUSE drug resistance by putting them back into a clean background",
            ("resistance_allele_count", "resistance_compound_count", "resistance_substitutions",
             "resistance_compounds"),
            "1 gene, 3 substitutions, 3 compounds", accession="Int J Parasitol Drugs Drug Resist, PMIDs 24533298 and 25941623",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3862444/fullTextXML",
            note="The ONLY curated source in the map: Toxoplasma has no resistome to parse, so this "
                 "is read out of papers one allele at a time and every row carries its paper, "
                 "substitution, compound and how causality was shown. The bar is that the mutation "
                 "was put BACK -- introduced into a clean background and shown to produce the "
                 "resistance -- and that bar is why this holds one gene rather than ten. Nine genes "
                 "were curated from the artemisinin and auranofin in-vitro-evolution studies and "
                 "then DROPPED: the artemisinin table is titled 'Mutations found in candidate "
                 "genes', and the auranofin paper names SOD2 as its likeliest locus and then "
                 "reports that SOD2 L201P was not sufficient to confer resistance when introduced "
                 "into wild-type parasites. Three well-known alleles are deliberately absent and "
                 "the module says why: DHFR-TS pyrimethamine alleles (primary text pre-PMC and "
                 "unreachable), DHODH N302S (primary not open access), and cytochrome b atovaquone "
                 "alleles (mitochondrially encoded, so no row exists in a table of nuclear genes -- "
                 "the eighteen nuclear cytochrome b hits are b-c1 subunits and would be the wrong "
                 "gene). Absence here is ignorance rather than a negative result: nobody selected "
                 "resistance in most genes, so only curated genes carry a value.", pmid="24533298",
            citation="Sugi T et al., Identification of mutations in TgMAPK1 of Toxoplasma gondii conferring resistance to 1NM-PP1. Int J Parasitol Drugs Drug Resist 2013",
            organism=organisms.TOXOPLASMA),
    Dataset("splitcas9_imaging_screen", "Arrayed splitCas9 imaging screen", "DNA",
            "imaging_screen",
            "What a parasite looks like when a gene is off: egress, actin, apicoplast, replication",
            ("screen_egress_phenotype", "screen_actin_phenotype", "screen_apicoplast_phenotype",
             "screen_replication_phenotype", "screen_any_phenotype", "screen_scorers_agree"),
            "319 genes screened, 99 with a phenotype, 35 at egress", pmid="35538310",
            accession="Nat Microbiol 41564-2022-01114 Supplementary Tables 2 and 3B",
            url="https://static-content.springer.com/esm/art%3A10.1038%2Fs41564-022-01114-y/"
                "MediaObjects/41564_2022_1114_MOESM4_ESM.xlsx",
            path="datasets/DNA/imaging_screen/35538310/41564_2022_1114_MOESM4_ESM.xlsx",
            note="The only per-gene invasion-or-egress phenotype table published for Toxoplasma, "
                 "and it covers the EGRESS half: the screen's own figure legend calls it a screen "
                 "for actin dynamics, apicoplast segregation and egress, and invasion is a property "
                 "its hits were shown to have afterwards rather than a category anything was scored "
                 "into. Two earlier passes read this slot as blocked because the other candidates "
                 "promise invasion and egress in their titles and deliver it by characterising one "
                 "gene. The category codes had to be EARNED: the workbook ships no legend, it lives "
                 "in a figure that is an image, so `E` is read as egress because the paper names "
                 "exactly four categories in three places and because the two genes it names as its "
                 "egress mutants, CGP TGGT1_240380 and SLF TGGT1_208420, both carry an E -- which "
                 "the test asserts, so the mapping can fail. The SUBSCRIPT is deliberately not "
                 "read: E3 and E4 differ in something no accessible text defines, and a severity "
                 "invented from a digit is a number with no measurement behind it. Missingness "
                 "carries the other half of the meaning -- a screened gene with no egress call was "
                 "looked at and was normal, and the 7,800 unscreened genes stay missing, because "
                 "collapsing those would tell the map that nearly every gene has been checked.", organism=organisms.TOXOPLASMA),
    Dataset("plasmodb_pf3d7_attributes", "Plasmodium falciparum 3D7 gene attributes",
            "reference", "annotation",
            "The second species: gene structure and the protein's sequence properties",
            ("length", "molecular_weight", "isoelectric_point", "transcript_length", "exon_count",
             "n_tm", "is_tm", "has_signal_peptide"),
            "5,720 P. falciparum genes",
            accession="PlasmoDB GenesByTaxon attributesTabular",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="parascape/data/pf_nodes.parquet",
            note="The FIRST parasite table beyond Toxoplasma, and it is its own table -- nothing is "
                 "merged, because PF3D7 and TGME49 identifiers do not align and neither does the "
                 "data behind them, so a merged frame would encode which species was convenient to "
                 "work on as though it were biology. Column names deliberately match the "
                 "Toxoplasma table where the quantity is the same, so a slot pattern reads the "
                 "same on both arms, but the Pf slots name their own patterns rather than "
                 "inheriting Toxoplasma's -- inheriting them would have claimed falciparum slots "
                 "with gondii numbers. The report is served by the TRANSCRIPT record type, so "
                 "5,791 rows describe 5,720 genes and the rows are collapsed on the longest "
                 "transcript; taking the row count at face value double-weights 71 genes. One "
                 "download carries five unrelated sources, which were one registry entry until "
                 "2026-09-25: its columns' median association with each other was 0.13, with 70% "
                 "of pairs under 0.2 -- the loosest 'experiment' in either table -- so holding out "
                 "the piggyBac screen also removed codon usage, orthology and SNPs. They are five "
                 "entries now, and the closure's 'shared experiment' rule means what it says.", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.FALCIPARUM),
    Dataset("plasmodb_pf3d7_orthology", "Plasmodium falciparum 3D7 orthology and paralogy",
            "reference", "orthology",
            "OrthoMCL group, ortholog and paralog counts from the same PlasmoDB report",
            ("ortholog_number", "orthogroup", "paralog_number", "has_paralog"),
            "5,720 P. falciparum genes",
            accession="PlasmoDB GenesByTaxon attributesTabular",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="parascape/data/pf_nodes.parquet",
            note="Split from the attribute report on 2026-09-25 (see plasmodb_pf3d7_attributes): "
                 "orthology is computed from sequence across species, not measured on this gene, "
                 "and grouping it with the piggyBac screen closed one over the other for nothing.", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.FALCIPARUM),
    Dataset("plasmodb_pf3d7_domains", "Plasmodium falciparum 3D7 InterPro domains",
            "reference", "domains",
            "InterPro and Pfam domain content from the same PlasmoDB report",
            ("n_interpro", "has_domain", "interpro_ids", "pfam_ids"),
            "5,720 P. falciparum genes",
            accession="PlasmoDB GenesByTaxon attributesTabular",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="parascape/data/pf_nodes.parquet",
            note="Split from the attribute report on 2026-09-25 (see plasmodb_pf3d7_attributes).", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.FALCIPARUM),
    Dataset("plasmodb_pf3d7_snps", "Plasmodium falciparum strain variation",
            "reference", "variation",
            "SNP counts across sequenced strains, from the same PlasmoDB report",
            ("snp_total_all_strains", "snp_nonsynonymous", "snp_synonymous", "snp_noncoding",
             "snp_stop_codon", "snp_nonsyn_syn_ratio"),
            "5,720 P. falciparum genes",
            accession="PlasmoDB GenesByTaxon attributesTabular",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="parascape/data/pf_nodes.parquet",
            note="Split from the attribute report on 2026-09-25 (see plasmodb_pf3d7_attributes): "
                 "population sequencing is its own experiment, and its columns are the only ones "
                 "of the report that are associated with each other.", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.FALCIPARUM),
    Dataset("pf_latency_transcriptome", "Transcription in a drug-tolerant latent state",
            "transcription", "scRNAseq",
            "Change in each gene in latent parasites, and the paper's 200-gene latency classifier",
            ("latency_log2fc", "latency_classifier_member"), "4,887 genes (85%)",
            accession="bioRxiv 10.64898/2026.09.13.751295 Supplementary Tables 7 and 24",
            citation="Aryal A et al., Environmental stress promotes entry into a pre-existing "
                     "latent state in Plasmodium falciparum. bioRxiv 2026, "
                     "doi:10.64898/2026.09.13.751295 (preprint)",
            url="https://www.biorxiv.org/content/10.64898/2026.09.13.751295v1."
                "supplementary-material",
            path="datasets/transcription/scRNAseq/pf_latency_2026/ST07_media-4.xlsx",
            note="Dormancy is how this parasite survives artemisinin, and the slot for it was "
                 "empty. Two things the deposit offers are deliberately NOT shipped. Its FDR: "
                 "cells were treated as replicates, so 87% of genes reach padj 0.05 and the column "
                 "would call almost everything significant. And absence as evidence: ribosomal "
                 "protein genes and most var and rifin genes are missing from the table entirely, "
                 "so a gene with no value was not shown to be unchanged. No GEO or SRA accession "
                 "is given in the preprint, which is why the accession field names the supplement.", organism=organisms.FALCIPARUM),
    Dataset("pf_m6a_nanopore", "m6A methylation per transcript", "transcription",
            "RNAseq",
            "How many canonical methylation sites a transcript has, and how fully methylated",
            ("m6a_n_canonical_sites", "m6a_canonical_stoichiometry"), "5,285 genes (92%)",
            accession="bioRxiv 10.64898/2026.05.19.726191 Supplementary Tables 6-8",
            citation="Levendis JM et al., m6A positions polyadenylation in Plasmodium falciparum. "
                     "bioRxiv 2026, doi:10.64898/2026.05.19.726191 (preprint)",
            url="https://www.biorxiv.org/content/10.64898/2026.05.19.726191v1."
                "supplementary-material",
            path="datasets/transcription/m6a/pf_m6a_2026/SupplementaryTables_media-2.xlsx",
            note="Nanopore direct RNA sequencing, which reads the modification on the molecule "
                 "rather than inferring it from an antibody pulldown -- so the numbers are per "
                 "transcript and per site rather than per peak. Sites are the union over three "
                 "time points; stoichiometry is averaged only over time points where the "
                 "transcript was read at least 20 times, because below that a fraction is a "
                 "coin-flip. Validated against an orthogonal chemistry: 67% of GLORI-seq sites "
                 "fall within one nucleotide of a nanopore site. Only the control arm is used. The "
                 "deposit's two groups are UNLABELLED; the second has about half the methylation, "
                 "consistent with the paper's knock-sideways of the methyltransferase, which is "
                 "enough to choose the control arm but not enough to ship a difference, so no "
                 "difference is shipped.", organism=organisms.FALCIPARUM),
    Dataset("pf_gametocyte_proteome", "Mature gametocyte proteome and translatome",
            "translation", "proteomics",
            "What a stage V gametocyte contains, and which proteins it is still making",
            ("gametocyte_proteome_log2", "gametocyte_newly_made"), "2,544 proteins (44%)",
            accession="PXD075878 / bioRxiv 10.64898/2026.03.24.713170 Extended Data Tables 1, 3",
            citation="Alves E et al., The translatome of quiescent Plasmodium falciparum "
                     "gametocytes reveals parasite pyridoxal kinase as a target. bioRxiv 2026, "
                     "doi:10.64898/2026.03.24.713170 (preprint)",
            url="https://www.biorxiv.org/content/10.64898/2026.03.24.713170v1."
                "supplementary-material",
            path="datasets/translation/proteomics/pf_gametocyte_2026/Extended Datasets.xlsx",
            note="The transmission stage, and the first protein abundance in the map for any stage "
                 "other than the blood stage. Newly made means found with the click-chemistry "
                 "label and in no control -- the deposit's group 4, which is the paper's 705 "
                 "proteins; taking the whole sheet would call 1,179 newly made, because the other "
                 "groups also appear without the label or when synthesis is blocked. Shipped as "
                 "MEMBERSHIP rather than an enrichment on purpose: there is one pooled sample per "
                 "condition and most labelled proteins are absent from the controls, so a ratio "
                 "would be a ratio to nothing. A protein the label found but the abundance run did "
                 "not quantify keeps its flag and has no abundance.", organism=organisms.FALCIPARUM),
    Dataset("pf_target_engagement", "Antimalarial target engagement (thermal profiling)",
            "post_translation", "proteomics",
            "How many of 25 antimalarials measurably engage each protein, and how many tested it",
            ("engaged_n_compounds_tested", "engaged_n_compounds_hit"), "3,126 proteins (55%)",
            accession="PXD048737-PXD048772 / bioRxiv 10.64898/2026.01.30.702724 Table S3",
            citation="Pazicky S et al., Thermal proteome profiling identifies new drug targets in "
                     "Plasmodium falciparum parasites. bioRxiv 2026, "
                     "doi:10.64898/2026.01.30.702724 (preprint)",
            url="https://www.biorxiv.org/content/10.64898/2026.01.30.702724v1."
                "supplementary-material",
            path="datasets/post_translation/thermal/pf_tpp_2026/SupplTable3_media-6.csv",
            note="COUNTS, not the continuous response, and the reason is the reason: the "
                 "continuous response agrees between replicates at r 0.0-0.55, so a per-compound "
                 "number would be mostly noise, while the hit call reproduces the paper (99 "
                 "stabilised hits; cladosporine-KRS, MMV665915-ACS10 and KAF156-prohibitin all in "
                 "the top thirteen; PfATP4 with cipargamin; DHODH with the DSM compounds). The "
                 "denominator ships with the count, because a protein hit twice out of five assays "
                 "is not the evidence of one hit twice out of 25. NOT a melting temperature: this "
                 "design holds temperature fixed and varies dose, so it cannot give one -- the "
                 "melting points are the separate MAP-X meltome, a different experiment from the "
                 "same laboratory.", organism=organisms.FALCIPARUM),
    Dataset("pf_febrile_phospho", "Phosphorylation under febrile heat stress",
            "post_translation", "proteomics",
            "How far each protein's phosphorylation moves at 39 degrees, and at how many sites",
            ("febrile_phospho_max_abs_log2fc", "febrile_phospho_n_sites_up",
             "febrile_phospho_n_sites_down"), "1,874 proteins (33%)", pmid="42126964",
            accession="PXD073843 / eLife Supplementary File 1",
            citation="Jones D et al., Physiological febrile heat stress increases cytoadhesion "
                     "through increased protein trafficking. Elife 2026;14:RP107860",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13171106/supplementaryFiles",
            path="datasets/post_translation/phosphosites/pf_febrile_2026/"
                 "elife-107860-supp1-v1.xlsx",
            note="A fever is a condition this parasite actually meets, which is what makes this a "
                 "different question from the phosphoproteome already in the map. THIRTY-NINE "
                 "degrees, not forty: the methods give the temperature the cultures were held at, "
                 "and the preprint's abstract does not. The paper's 143 up and 53 down reproduce "
                 "exactly, but those count ROWS, and a row is a site at one phosphorylation "
                 "multiplicity; collapsed to unique sites, each taking its strongest change, it is "
                 "128 and 51, which is what these columns count. Specific rather than global: 60% "
                 "of proteins with a rising site are exported to the host cell against 7% of all "
                 "quantified proteins. A site whose peptide could belong to more than one gene is "
                 "dropped rather than assigned to the first.", organism=organisms.FALCIPARUM),
    Dataset("pf_chromatin_proxiome", "Chromatin-state proximity proteomes", "post_translation",
            "BioID",
            "How enriched each protein is near heterochromatin, active marks and the centromere",
            ("chromprox_hp1_log2fc", "chromprox_hp1_hit", "chromprox_h3k27ac_log2fc",
             "chromprox_h3k27ac_hit", "chromprox_h3k4me3_log2fc", "chromprox_h3k4me3_hit",
             "chromprox_centromere_log2fc", "chromprox_centromere_hit"), "2,020 proteins (35%)",
            accession="bioRxiv 10.1101/2025.09.23.678001 Tables S1, S5, S7",
            citation="Ramon-Zamorano G et al., Protein landscape of the chromatin states in the "
                     "malaria parasite Plasmodium falciparum. bioRxiv 2025, "
                     "doi:10.1101/2025.09.23.678001 (preprint)",
            url="https://www.biorxiv.org/content/10.1101/2025.09.23.678001v1."
                "supplementary-material",
            path="datasets/post_translation/BioID/pf_chromatin_proxiome_2026/"
                 "TableS1_HP1_proximity_proteome_media-3.xlsx",
            note="Two empty slots at once -- chromatin state, and proximity labelling -- for an "
                 "organism whose gene regulation is largely chromatin. Four of the seven baits "
                 "ship. The thresholds are the paper's own and differ per bait, because the baits "
                 "differ in signal; one threshold for all of them would be tidier and wrong. The "
                 "two euchromatin counts reproduce exactly (H3K27ac 99, H3K4me3 48); the HP1 "
                 "column gives 91, which is NOT the paper's 61 -- that is its combined "
                 "heterochromatin group over two HP1 baits and this is one of them, so they are "
                 "not the same quantity. Controls land correctly: HP1, HDA2, GDV1 and AP2-HC in "
                 "heterochromatin, CENH3 at the centromere, BDP1 and GCN5 in active chromatin. "
                 "SIR2A is in none, because no bait detected it -- absence of evidence. A protein "
                 "group spanning two genes is dropped, not assigned to the first.", organism=organisms.FALCIPARUM),
    Dataset("pf_meltome", "Protein melting temperature across the blood-stage cycle",
            "translation", "proteomics",
            "The temperature at which each protein leaves solution in an intact cell",
            ("melting_temperature_tm", "melting_temperature_sd"), "2,039 proteins (35.6%)",
            pmid="41315737", accession="PXD056075 / Nat Microbiol Supplementary Table 1",
            citation="Pazicky S et al., MAP-X reveals distinct protein complex dynamics across "
                     "Plasmodium falciparum blood stages. Nat Microbiol 2025;10:3229-3244",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12615847/supplementaryFiles",
            path="datasets/translation/proteomics/41315737/41564_2025_2173_MOESM3_ESM.xlsx",
            derived_from=(),
            note="DERIVED, and it has to be: no melting temperature is published anywhere. PRIDE "
                 "holds 281 GB of raw mass spectrometry and nothing else, the paper tabulates "
                 "per-temperature abundances, and the authors' own package computes the melting "
                 "point inside a fitting step without tabulating it. `scripts/fit_meltome.py` fits "
                 "it with the acceptance the Toxoplasma column already uses (R-squared at least "
                 "0.8, 30-80 degrees), keeping 68.9% of 22,764 curves. Self-validating the way a "
                 "melting point should be: replicates agree at rho 0.84 with a spread of 1.15 "
                 "degrees; subunits of one complex melt together (0.19 degrees across the "
                 "T-complex, 0.42 across the proteasome alpha ring, against 5.57 for size-matched "
                 "random sets, p = 9e-5); glycolysis and the proteasome are stable near 62.5 "
                 "degrees and HSP70/90 labile at 50.4; and it agrees with the independent "
                 "Toxoplasma measurement through orthology at +0.28. ONE column, not seven: a "
                 "protein's melting point varies 3.7 degrees across the cycle against 1.15 of "
                 "replicate noise, so per-stage columns would claim a resolution the data lacks. "
                 "The worst run by fit acceptance is the replicate the authors themselves "
                 "excluded, found independently here and dropped.", organism=organisms.FALCIPARUM),
    Dataset("pf_pb_fertility_transfer", "Male and female fertility, transferred from P. berghei",
            "DNA", "CRISPR_screen",
            "Whether a knockout loses male or female fertility, measured in the rodent parasite",
            ("fertility_female", "fertility_male"), "1,121 orthologs (19.6%)", pmid="39541984",
            accession="Cell Systems Table S1 sheet A",
            citation="Sayers C et al., Systematic screens for fertility genes essential for "
                     "malaria parasite transmission reveal conserved aspects of sex in a divergent "
                     "eukaryote. Cell Syst 2024;15:1075-1091.e6",
            url="https://www.cell.com/cms/10.1016/j.cels.2024.10.008/attachment/"
                "mmc2.xlsx/mmc2.xlsx",
            path="datasets/DNA/transmission_screen/39541984/mmc2.xlsx",
            note="Barcoded P. berghei knockouts crossed and scored through the mosquito, so the "
                 "sexes are measured SEPARATELY on the same mutant -- which is the point, and which "
                 "the controls confirm: HAP2, P48/45, P230, CDPK4 and MAPK2 fail in males only, "
                 "P47, NEK4 and DMC1 in females only, and the redundant P25/P28 pair is correctly "
                 "not called. The union of reduced mutants is 348, the paper's own number. The "
                 "table names the falciparum ortholog itself, so no orthology call is made here; a "
                 "gene named by two mutants, or a mutant covering two genes, is dropped rather "
                 "than averaged. A TRANSFER, grouped with orthology for leakage: an ortholog's "
                 "phenotype is not an independent measurement of this gene.", organism=organisms.FALCIPARUM),
    Dataset("plasmodb_pf3d7_piggybac", "Plasmodium falciparum piggyBac saturation mutagenesis",
            "DNA", "insertion screen",
            "Mutagenesis index and fitness score from a genome-saturating transposon screen",
            ("piggybac_mis", "piggybac_mfs"),
            "5,720 P. falciparum genes",
            pmid="29724925",
            citation="Zhang M et al. Uncovering the essential genes of the human malaria parasite "
                     "Plasmodium falciparum by saturation mutagenesis. Science 2018",
            accession="PlasmoDB GenesByTaxon attributesTabular",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="parascape/data/pf_nodes.parquet",
            note="PMID resolved by E-utilities on 2026-09-25 (esearch 'Plasmodium falciparum "
                 "saturation mutagenesis piggyBac essential genes 2018' returns only 29724925; "
                 "esummary confirms the title and Zhang M as first author). Served through the "
                 "PlasmoDB attribute report and split from it the same day. The direction is the "
                 "trap: a LOW mutagenesis index means the gene resists disruption and is therefore "
                 "essential, and inverting it would swap the essential and dispensable genomes "
                 "without crashing, so the test checks it against biology -- ribosomal proteins "
                 "come out at median MIS 0.15 and the var, rifin and stevor families at 0.94.", organism=organisms.FALCIPARUM),
    Dataset("plasmodb_pf3d7_expression", "Plasmodium falciparum life-stage and polysomal RNA",
            "transcription", "RNAseq",
            "Transcript abundance across seven life stages, and what is on ribosomes",
            ("expr_ring", "expr_early_trophozoite", "expr_late_trophozoite", "expr_schizont",
             "expr_gametocyte_ii", "expr_gametocyte_v", "expr_ookinete", "expr_asexual_blood",
             "expr_oocyst", "expr_sporozoite", "polysomal_ring", "polysomal_trophozoite",
             "polysomal_schizont", "steady_state_ring", "steady_state_trophozoite",
             "steady_state_schizont", "protein_stage_share_ring",
             "protein_stage_share_trophozoite", "protein_stage_share_schizont",
             "antisense_asexual_blood", "antisense_oocyst", "antisense_sporozoite"),
            "5,720 P. falciparum genes",
            accession="PlasmoDB: Su seven stages, Bunnik polysomal IDC, Gomez-Diaz mosquito stages",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="parascape/data/pf_nodes.parquet",
            note="Three studies in one report, split across slots so that no column answers two "
                 "questions: the seven-stage study answers the individual stages, and the polysomal "
                 "study is an IDC time course at 0h, 18h and 36h whose steady-state arm answers "
                 "cell-cycle phase while its polysomal arm answers translation. Polysome-associated "
                 "RNA is what is ON ribosomes rather than a transcript level, and keeping its "
                 "steady-state partner is what makes that distinction measurable instead of "
                 "assumed. Stage labels are checked against marker genes rather than trusted, "
                 "because the columns are matched by substring out of one wide report and a "
                 "mislabelling would silently shift a stage: CSP peaks in sporozoite, MSP1 in "
                 "schizont, Pfs16 in gametocyte II. Pfs25 is the informative one -- its TRANSCRIPT "
                 "peaks in gametocyte V rather than in the ookinete where the protein acts, which "
                 "is the textbook translational-repression stockpile and would look like an "
                 "off-by-one error to anyone who checked the protein instead. The antisense columns "
                 "sit beside their sense partners rather than being reduced to a ratio, because the "
                 "denominator is what makes the ratio interpretable. Adding them exposed a silent "
                 "matcher fault worth recording: `sense - asexual blood stages` is a SUBSTRING of "
                 "`antisense - asexual blood stages`, so plain containment made each sense entry "
                 "match two headers, fail its one-match test and vanish -- fetching antisense DELETED "
                 "sense and the slot count fell by two while a slot was being added. The matcher now "
                 "requires the label to start the header or follow a non-alphanumeric character, and "
                 "a test asserts no declared sample goes missing. The TMT proteome in "
                 "the same report is COMPOSITIONAL and is named for it: PlasmoDB serves the "
                 "channels row-normalised, so a gene's three values sum to a constant and the "
                 "columns anti-correlate by construction. They say which stage a protein sits in, "
                 "not how much there is, so `protein abundance · asexual blood stage` is left EMPTY "
                 "rather than filled with a share. The tell would have been well hidden: ring "
                 "protein correlates -0.25 with ring mRNA, which reads as a biological puzzle and "
                 "is only the normalisation showing through.", organism=organisms.FALCIPARUM),
    Dataset("pf_alphafold_confidence", "Plasmodium model confidence and disorder (AlphaFold DB)",
            "reference", "structure",
            "Mean pLDDT per protein, and the fraction of it at each confidence band",
            ("mean_plddt", "plddt_fraction_very_low", "plddt_fraction_low",
             "plddt_fraction_confident", "plddt_fraction_very_high", "alphafold_accession"),
            "5,098 of 5,720 genes",
            accession="AlphaFold DB API, per UniProt accession",
            url="https://alphafold.ebi.ac.uk/api/prediction/",
            path="datasets/reference/plasmodb/plasmodb_pf3d7_alphafold.tsv",
            note="Fetched per protein because the bulk proteome archive for this organism is not "
                 "where the documented path says it is. The FRACTIONS matter as much as the mean: a "
                 "protein half well-folded and half disordered has the same mean as one uniformly "
                 "mediocre, and the slot asks about disorder as well as confidence. A gene can "
                 "carry several UniProt accessions -- 876 do, mostly the variant surface families "
                 "where each field isolate's allele has its own entry -- so the fetch tries them in "
                 "order and `alphafold_accession` records which one supplied the model, or a number "
                 "could not be traced back to a structure. Validated on an ordering rather than a "
                 "total: proteins carrying a recognised InterPro domain model at median pLDDT 73.5 "
                 "against 56.0 for those without (p = 2e-159), because a domain is a thing that "
                 "folds. The correlation with protein length is NEGATIVE at -0.555, which is not a "
                 "fault -- it is this proteome's low-complexity asparagine insertions, which are "
                 "long and disordered.", organism=organisms.FALCIPARUM),
    Dataset("pf_febrile_stress", "Plasmodium transcription at febrile temperature",
            "transcription", "RNAseq",
            "Wild type and two mutants at 37 C and at the 41 C of a malarial fever",
            ("febrile_wt_37c", "febrile_wt_41c", "febrile_lrr5ko_37c", "febrile_lrr5ko_41c",
             "febrile_dhcko_37c", "febrile_dhcko_41c"), "5,791 genes",
            accession="PlasmoDB Pfal3D7 Febrile temps RNA-Seq",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="datasets/reference/plasmodb/plasmodb_pf3d7_febrile.tsv",
            note="Shipped as CONDITIONS rather than as a 41-versus-37 contrast, the same restraint as "
                 "the Sir2 entry and for a different reason. There the check on the contrast "
                 "contradicted itself; here it came out NULL. Heat shock proteins move by a median "
                 "log2 of +0.08 against -0.07 for everything else (p = 0.2), so a fever does not "
                 "measurably induce them -- which is consistent with what is known, since this "
                 "organism's chaperones are constitutively high rather than stress-induced, and the "
                 "genes that do rise are Maurer's cleft two-TM proteins and stevor at four to five "
                 "log2, matching published fever-driven surface remodelling. But a null result on "
                 "the one available prediction is not a validation, and a derived column would imply "
                 "it had passed one. A test asserts the arms are on a comparable scale, which is the "
                 "precondition for the caller making the contrast themselves.", organism=organisms.FALCIPARUM),
    Dataset("pf_sir2_perturbation", "Plasmodium transcription under Sir2 knockout",
            "transcription", "microarray",
            "Wild type and sir2a / sir2b knockout at ring, trophozoite and schizont",
            ("sir2_wt_ring", "sir2_wt_trophozoite", "sir2_wt_schizont", "sir2a_ko_ring",
             "sir2a_ko_trophozoite", "sir2a_ko_schizont", "sir2b_ko_ring",
             "sir2b_ko_trophozoite", "sir2b_ko_schizont"), "5,615 genes",
            accession="PlasmoDB Sir2 KO Marray",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="datasets/reference/plasmodb/plasmodb_pf3d7_sir2_perturbation.tsv",
            note="Shipped as stated CONDITIONS and not as a knockout-minus-wild-type contrast, "
                 "which is the quantity anyone will want. The independent check on that contrast "
                 "came out ambiguous and the column would have stated more confidence than there "
                 "is: Sir2a silences subtelomeric var genes, so var should rise in the sir2a "
                 "knockout, and it does in ring (+0.135, p = 4e-12) and schizont (+0.130, "
                 "p = 2e-38) but FALLS in trophozoite (-0.240, p = 3e-22), with effects small "
                 "against a spread of 0.7. That fits the canonical result being subset-specific "
                 "and var probes cross-hybridising across sixty paralogues, but it is not a clean "
                 "confirmation. The conditions themselves are unambiguous -- PlasmoDB names them, "
                 "the values are log intensities, and the medians align across arrays within 0.1, "
                 "which a test asserts because it is the precondition that makes differencing them "
                 "meaningful at all.", organism=organisms.FALCIPARUM),
    # `kind` names the measurement underneath, not the fact of derivation -- the same rule the
    # Toxoplasma `stage_enriched` entry records. It is RNA-seq: the argmax of nine expression columns.
    Dataset("pf_iedb_bcell", "Plasmodium antibody epitopes (IEDB)", "reference", "immunity",
            "Distinct antibody epitope sequences per gene", ("n_bcell_epitopes",),
            "434 antigens, 7,366 distinct epitopes", accession="IEDB bcell_search",
            url="https://query-api.iedb.org/bcell_search"
                "?parent_source_antigen_source_org_name=ilike.*Plasmodium%20falciparum*",
            path="datasets/reference/plasmodb/iedb_pf_bcell_epitopes.tsv",
            note="DISTINCT sequences, not assay records. MSP1 alone carries 1,739 epitopes out of "
                 "14,610 records, so counting records would rank antigens by how many groups have "
                 "studied them rather than by how much of the protein antibodies recognise. Reached "
                 "through UniProt rather than through product descriptions -- the Toxoplasma arm has "
                 "to match descriptions because IEDB's Toxoplasma antigen names are verbatim ToxoDB "
                 "text, while the falciparum names carry the accession, which is a better key. The "
                 "209 PlasmoDB accessions naming more than one gene are dropped: an epitope belongs "
                 "to a protein, and attaching it to whichever paralogue sorted first would be "
                 "inventing the answer. 434 of 444 antigens resolve. Absent is absent and not zero, "
                 "because IEDB records what somebody tested. Validated on the history of the field: "
                 "MSP1 is the top antigen and CSP, the RTS,S vaccine antigen, is present.", pmid="39558162",
            citation="Vita R et al., The Immune Epitope Database (IEDB): 2024 update. Nucleic Acids Res 2025",
            organism=organisms.FALCIPARUM),
    Dataset("pf_iedb_tcell", "Plasmodium T-cell epitopes (IEDB)", "reference", "immunity",
            "Distinct T-cell epitope sequences per gene", ("n_tcell_epitopes",),
            "44 antigens, 1,542 distinct epitopes", accession="IEDB tcell_search",
            url="https://query-api.iedb.org/tcell_search"
                "?parent_source_antigen_source_org_name=ilike.*Plasmodium%20falciparum*",
            path="datasets/reference/plasmodb/iedb_pf_tcell_epitopes.tsv",
            note="Kept apart from the antibody half on purpose, and the numbers show why they are "
                 "not interchangeable: 434 antigens carry an antibody epitope and only 44 carry a "
                 "T-cell one. Pooling them, or filling either slot with the other, would answer one "
                 "question with the other's number. Same UniProt keying and same distinct-sequence "
                 "counting as the antibody table, and the loader reads whichever halves are present "
                 "so one fetch failing does not cost the other column.", pmid="39558162",
            citation="Vita R et al., The Immune Epitope Database (IEDB): 2024 update. Nucleic Acids Res 2025",
            organism=organisms.FALCIPARUM),
    Dataset("pf_derived_stage_labels", "Plasmodium peak expression and stage label (DERIVED)",
            "transcription", "RNAseq",
            "Maximum expression across stages, and which stage a gene belongs to",
            ("expr_max", "stage_enriched_derived", "stage_margin_derived"),
            "5,720 genes for the maximum, 310 labelled",
            derived_from=("expr_ring", "expr_early_trophozoite", "expr_late_trophozoite",
                          "expr_schizont", "expr_gametocyte_ii", "expr_gametocyte_v",
                          "expr_ookinete", "expr_oocyst", "expr_sporozoite"),
            path="parascape/data/pf_nodes.parquet",
            note="COMPUTED from the stage columns and declaring it, so leakage closure excludes them "
                 "together. The stage call reuses `cellcycle.stage_enrichment` rather than "
                 "reimplementing it, which is deliberate: if the two arms' stage labels are ever "
                 "compared, a difference should mean the biology differs and not that one z-scored "
                 "and the other did not. Only 310 of 5,720 genes are labelled, because a gene is "
                 "left unlabelled unless one stage leads the next by half a z-unit -- a label that "
                 "is really a coin toss looks like a measurement in every table it reaches. Read the "
                 "class counts with the same caveat the Toxoplasma arm carries: ookinete takes 181 "
                 "of the 310 not because it uses more genes but because ring, trophozoite and "
                 "schizont are highly correlated with one another and rarely win by a margin, while "
                 "the mosquito stages are separable. The margin rule is working; the interpretation "
                 "is what needs care.", organism=organisms.FALCIPARUM),
    Dataset("plasmodb_identity", "PlasmoDB gene identity", "reference", "identity",
            "Symbols, previous IDs, product descriptions for the Plasmodium arm",
            ("gene_id", "product"), "5,791 P. falciparum 3D7 transcripts", accession="PlasmoDB 3D7",
            url=PLASMODB, path="parascape/data/plasmodb_identity.tsv",
            note="The Plasmodium arm's identity layer, fetched 2026-08-18 through the same WDK "
                 "report as the ToxoDB tables and kept in its own file -- two identifier spaces in "
                 "one index is the merge this project refuses everywhere else. It exists because "
                 "the first Pf source keyed on anything but current accessions joined ZERO rows: "
                 "the 2014 ribosome-profiling deposit reports the pre-2012 chromosome-based ids "
                 "(`PFE0630c`, `PF13_0222`), and a string join found none of its 3,629 genes. 9,106 "
                 "previous ids resolve; 66 are claimed by two current genes each -- a gene model "
                 "SPLIT, seen from the other side -- and those are withdrawn rather than assigned "
                 "to whichever came first, the same rule the Toxoplasma layer applies to 153 "
                 "strings.", pmid="37953350",
            citation="Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
            organism=organisms.FALCIPARUM),
    Dataset("pf_riboseq", "Plasmodium ribosome profiling across the asexual cycle",
            "translation", "riboseq",
            "Ribosome-footprint and mRNA density per gene at five points of the blood-stage cycle",
            ("riboseq_rpf_ring", "riboseq_rpf_early_trophozoite", "riboseq_rpf_late_trophozoite",
             "riboseq_rpf_schizont", "riboseq_rpf_merozoite",
             "riboseq_mrna_ring", "riboseq_mrna_early_trophozoite",
             "riboseq_mrna_late_trophozoite", "riboseq_mrna_schizont", "riboseq_mrna_merozoite"),
            "3,501 genes (61%), 2,182 at the ring and 1,174 at the merozoite", accession="GSE58402", geo_file_suffix="_rpkm.txt.gz",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58402/suppl/",
            path="datasets/translation/riboseq/25493618/",
            note="The first MEASURED translation on this arm: the slot was previously answerable "
                 "only through polysome-associated RNA, which is what is on ribosomes rather than "
                 "how much ribosome is on it. Both arms of the experiment ship as conditions and "
                 "the ratio between them does NOT, which is the second time this project has "
                 "computed a Plasmodium translation efficiency and refused it -- and this time on a "
                 "different instrument, a different strain and a different decade. Ribosomal "
                 "proteins carry far more footprint than the rest at every stage (median log1p 5.6 "
                 "to 7.9 against 3.5 to 4.1, p <= 2e-18), which is the check that says the "
                 "measurement behaves; but the ratio puts them BELOW the rest at the schizont, and "
                 "correlates negatively with codon adaptation at every stage (rho -0.01 to -0.12), "
                 "where the textbook expectation is positive. Two checks disagreeing is the "
                 "contradictory case, whose answer is to ship the conditions. What the replication "
                 "adds is where to look: `codon_cai_ribosomal` does not separate the very "
                 "ribosomal proteins it is built from in this genome (0.710 against 0.717, "
                 "p = 0.37) while it does in Toxoplasma (0.771 against 0.714, p = 4e-22), so the "
                 "quantity that fails to behave is the codon index, not the footprints. Stage "
                 "labels are the deposit's own and are CHECKED against the independent PlasmoDB "
                 "stage series: ring, early trophozoite, late trophozoite and schizont each "
                 "correlate highest with their own stage (rho 0.65 to 0.77). The merozoite arm has "
                 "no counterpart there and lands on the ring, which is the neighbouring point of "
                 "the cycle rather than a contradiction. Strain W2, not 3D7, so the surface-antigen "
                 "families are the place to distrust it. Keyed on pre-2012 accessions and resolved "
                 "through `plasmodb_identity`; the deposit's `-a`/`-b` split entries are dropped "
                 "rather than summed, since RPKM is already length-normalised.", pmid="25493618",
            citation="Caro F et al., Genome-wide regulatory dynamics of translation in the Plasmodium falciparum asexual blood stages. Elife 2014",
            organism=organisms.FALCIPARUM),
    Dataset("pf_berghei_liver_transfer", "P. berghei liver-stage fitness, transferred to falciparum",
            "DNA", "CRISPR_screen",
            "How a berghei knockout fares through the liver, carried onto its falciparum ortholog",
            ("pb_transferred_liver_log2fc", "pb_transferred_liver_reduced"),
            "754 falciparum genes; 180 reduced", pmid="31730853",
            accession="Cell 2019 Table S2 (PlasmoGEM liver stage)",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6904910/supplementaryFiles",
            path="datasets/reference/plasmodb/pb_transfer/31730853/mmc2.xlsx",
            note="Two borrowings, both deliberate. The falciparum id comes from the BLOOD-STAGE "
                 "screen's table -- the same consortium pairing the same mutants -- rather than "
                 "from an orthology this project derived. And the value is the authors' own "
                 "blood-stage-CORRECTED figure for the salivary-gland-to-blood transition, because "
                 "that transition ends in blood and the uncorrected column would call every "
                 "blood-essential gene liver-essential. The sheet has two header rows and repeats "
                 "`Log2-FC / SD / Power` per transition, so columns are read by position and the "
                 "loader refuses the file if the transition is not where it expects it. 507 genes "
                 "are dropped for `no power`: too few barcodes to say anything, which is not a "
                 "measurement of no effect. Validated on the genes the field would name -- LISP1, "
                 "the UIS/ETRAMP early transcribed membrane proteins and perforin-like protein 1 "
                 "all come out reduced, which is the textbook set for liver development and "
                 "hepatocyte egress. The same file's two MOSQUITO transitions are NOT shipped: the "
                 "markers available to check them (P25, P28, SOAP, chitinase) are the redundant "
                 "ones, so nothing in the data confirms the direction, and a transmission slot "
                 "filled on an unchecked axis is what this campaign refuses.", organism=organisms.FALCIPARUM),
    Dataset("host_erythrocyte_proteome", "Human red blood cell proteome, by fraction",
            "reference", "proteomics",
            "Which human proteins are present in the cell the blood stage lives in",
            ("rbc_membrane_psms", "rbc_cytoplasm_psms"),
            "5,264 human proteins: 4,777 membrane, 2,350 cytoplasmic — 25.0% of the 21,020-row host space", pmid="41654503",
            accession="Sci Data 06792 Supplementary Table S1",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12992542/supplementaryFiles",
            path="datasets/host/erythrocyte/41654503/41597_2026_6792_MOESM2_ESM.xlsx",
            note="The first HOST TISSUE reference in this project, and the thing instruction 39's "
                 "host slots have been waiting for: a proteome of the cell the parasite lives in "
                 "answers a question no pulldown can, since a pulldown says what a bait touched and "
                 "this says what was there to touch. The two fractions are kept apart because they "
                 "are different measurements -- a protein in the membrane extract is at the surface "
                 "the merozoite invades through, one in the cytoplasm is in the haemoglobin around "
                 "it. Self-validating as a fractionation should be: spectrin beta heads the "
                 "membrane list and haemoglobin alpha the cytoplasmic one. Rows are HUMAN proteins "
                 "keyed by UniProt accession and live in the host table, never in a parasite one; a "
                 "row can name several genes (`HBA1; HBA2`) and the string is kept as given rather "
                 "than one of them chosen.", organism=organisms.HUMAN),
    Dataset("pf_foldseek_struct", "Foldseek structural similarity (Plasmodium)",
            "post_translation", "structure",
            "Which parasite proteins fold alike, without asking whether they are related",
            ("n_struct_similar", "edge:struct"),
            "4,571 pairs / 1,620 genes at TM >= 0.7",
            # Same declaration as the Toxoplasma layer: the models are the input, and `mean_plddt`
            # is the column that says this project has them.
            derived_from=("mean_plddt",),
            note="COMPUTED HERE by `scripts/run_foldseek.py`, so there is nothing to download; the "
                 "models come from the AlphaFold reference proteome UP000001450 (5,168 of them). "
                 "TM-align rather than foldseek's faster 3Di+AA mode, and the same TM >= 0.7 cut "
                 "as the Toxoplasma layer, because two arms whose `structural similarity` means "
                 "two different numbers cannot be compared. The threshold is applied by the "
                 "LOADER, not the search, so the shipped pair table keeps everything above the "
                 "e-value cut and the cut can be revisited without re-running an hour of "
                 "alignment.\n\n"
                 "PREFILTERED, not exhaustive, and that is a caveat rather than a detail. The "
                 "exhaustive search -- every one of the 26.7 million pairs TM-aligned -- was "
                 "attempted twice and finished neither time, so no exhaustive result exists to "
                 "compare this against and it CANNOT be claimed that no pair was missed. Two "
                 "things argue the loss is small: at TM >= 0.7 the 3Di k-mer prefilter is "
                 "retaining exactly what it was built to retain, and the per-query cap provably "
                 "does not bind -- the busiest query returned 159 rows against a ceiling of 300. "
                 "If a later run needs certainty, the tell that the cap has started to bind is "
                 "queries returning exactly `--max-seqs` rows.\n\n"
                 "Validated on what it should and should not say: structural neighbours share an "
                 "orthogroup 13.9% of the time against 0.35% for random pairs, a 39-fold "
                 "enrichment, which is the positive control; and 3,937 of the 4,571 pairs (86%) "
                 "join genes in DIFFERENT orthogroups, which is the layer's whole reason to "
                 "exist. The Toxoplasma claim that it `reaches genes homology cannot` does NOT "
                 "transfer verbatim: PlasmoDB gives all 5,720 genes an orthogroup, so there are "
                 "none without one to reach, and the cross-orthogroup share is the honest form of "
                 "that statement here.", organism=organisms.FALCIPARUM),
    Dataset("host_erythrocyte_surface", "Human red blood cell SURFACE proteome, by population",
            "reference", "proteomics",
            "Which host proteins are reachable from outside the cell the merozoite invades",
            ("rbc_surface_copies_uk", "rbc_surface_copies_senegal",
             "rbc_surface_found_uk", "rbc_surface_found_senegal"),
            "267 plasma-membrane proteins, 230 in both populations — 1.3% of the 21,020-row host space", pmid="31552303",
            accession="Commun Biol 0596 Supplementary Data 2A",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6754445/supplementaryFiles",
            path="datasets/host/erythrocyte/31552303/42003_2019_596_MOESM6_ESM.xlsx",
            note="Plasma membrane profiling, so this is the OUTSIDE of an intact red cell rather "
                 "than everything in it -- a different question from the fractionated proteome "
                 "beside it, and the one an invasion receptor slot asks. The authors' stated aim "
                 "is candidate Plasmodium receptors. The two donor populations, nine UK and nine "
                 "Senegalese, ship as their own columns because the difference IS the result: "
                 "averaging a Duffy-positive population with a Duffy-negative one would erase the "
                 "best-known receptor polymorphism in malaria. A zero is the paper's own encoding "
                 "for `not identified in this population`, which is why the found flags ship "
                 "beside the counts -- for ACKR1 the zero is the West African Duffy-negative "
                 "phenotype and not a detection failure, and only the flag separates those. "
                 "Reconciles with the paper's own sheets: 230 proteins in both populations, 11 in "
                 "UK donors only, 26 in Senegalese donors only. Self-validating against numbers "
                 "measured long before mass spectrometry -- band 3 at 1.3 million copies per cell "
                 "and glycophorin A at 3.3 million, with basigin present in both populations.", organism=organisms.HUMAN),
    Dataset("host_mouse_tissue_transcriptome", "FANTOM5 mouse brain and skeletal muscle",
            "reference", "transcription",
            "How much of each gene the mouse tissues a bradyzoite persists in transcribe",
            ("brain_tpm", "skeletal_muscle_tpm"),
            "13,739 mouse genes; brain 9,763, skeletal muscle 8,635 — 64.5% of the 16,473-row host space", pmid="24670764",
            accession="E-MTAB-3579",
            url="https://www.ebi.ac.uk/gxa/experiments-content/E-MTAB-3579/download/"
                "zip?fileType=rnaseq-baseline-rpkms&accessKey=",
            path="datasets/host/fantom5/24670764/E-MTAB-3579-mouse-tissue-tpm.tsv",
            note="Two caveats that must travel with these numbers.\n\n"
                 "First, a BLANK here does not mean unmeasured. This is the Expression Atlas's "
                 "protein-coding, above-cutoff export, and both columns bottom out at exactly 0.5 "
                 "-- so a gene present in the table with no value was measured and fell below 0.5 "
                 "TPM. It is still left as missing rather than written as zero, because the file "
                 "does not say which of the two it is for genes absent from it entirely.\n\n"
                 "Second, SKELETAL MUSCLE is juvenile. It is the only skeletal-muscle sample in "
                 "the atlas; biceps femoris is skeletal muscle so the tissue is right and the age "
                 "is not, and it ships with the age said rather than quietly relabelled adult. "
                 "Brain, by contrast, is the mean of the four ADULT regions -- cerebral cortex, "
                 "cerebellum, hippocampal formation, olfactory brain -- an average across regions "
                 "rather than replicates, which is what the slot wants because a cyst is not "
                 "confined to one region.\n\n"
                 "These are CAGE tag values labelled TPM; they order genes within a tissue and "
                 "across tissues, but are not interchangeable with RNA-seq TPM. Validated on "
                 "markers that must separate and do, by four to five orders of magnitude in both "
                 "directions: Acta1 is 102,086 in muscle against 1.0 in brain and Ckm 54,636 "
                 "against 0.6, while Snap25 is 1,171 in brain and below cutoff in muscle, as is "
                 "Gfap at 34.", organism=organisms.MOUSE),
    Dataset("host_gtex_transcriptome", "GTEx median expression in two host cell types",
            "reference", "transcription",
            "How much of each gene the host cell transcribes, in the cell each parasite lives in",
            ("fibroblast_tpm", "hepatocyte_tpm"),
            "19,087 human genes over 2 tissues — 90.8% of the 21,020-row host space", pmid="32913098", accession="GTEx v10",
            url="https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/"
                "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
            path="datasets/host/gtex/32913098/"
                 "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
            note="TWO of GTEx's sixty-eight tissues, and which two is the whole judgement. "
                 "`Cells_Cultured_fibroblasts` IS the cell Toxoplasma is grown in, and v10's "
                 "`Liver_Hepatocyte` is laser-captured hepatocyte rather than liver tissue -- the "
                 "difference between answering a cell-type slot and substituting the organ around "
                 "it. `Liver` and `Skin_*` are in the same file and are deliberately NOT taken: a "
                 "liver is not a hepatocyte and skin is not dermis, which is the substitution this "
                 "campaign already measured and refused when it looked at the Human Protein Atlas "
                 "for cell-type slots.\n\n"
                 "Keyed through `host.uniprot_index`, because GTEx is Ensembl and the host table is "
                 "UniProt. Reviewed entries only: the raw mapping is 74% ambiguous since it lists "
                 "every TrEMBL fragment beside the canonical entry, and restricting to Swiss-Prot "
                 "takes that to 0.9%, of which the remainder is dropped rather than guessed. "
                 "39,808 of 59,033 GTEx rows have no reviewed accession at all -- non-coding RNA "
                 "and pseudogenes -- and are left out rather than carried as blanks.\n\n"
                 "Validated on markers that must separate: albumin is 12,448 TPM in hepatocyte "
                 "against 0.24 in fibroblast, APOA1 3,330 against 0.40, and in the other direction "
                 "COL1A1 is 4,009 in fibroblast against 3.4 in hepatocyte and fibronectin 21,268 "
                 "against 200. Three to four orders of magnitude the right way round in both "
                 "directions is the check that the Ensembl keying is correct.", organism=organisms.HUMAN),
    Dataset("host_k562_rhoptry_screen", "Host genes required for rhoptry discharge", "reference",
            "CRISPR_screen",
            "Whether knocking out a human gene stops Toxoplasma discharging its rhoptries",
            ("rhoptry_discharge_score", "rhoptry_discharge_beta", "rhoptry_discharge_fdr"),
            "18,700 unambiguous protein projections; all 20,010 gene scores retained; 39 ambiguous symbols withheld — 89.0% of the 21,020-row host space",
            pmid="42791346",
            accession="bioRxiv 10.1101/2025.10.16.682961 v2 Table S1",
            citation="Valleau D et al., Clustering of host N-glycans by the microneme MIC1/4/6 "
                     "complex licenses Toxoplasma rhoptry discharge. EMBO J 2026, "
                     "doi:10.1038/s44318-026-00911-z",
            url="https://www.biorxiv.org/content/10.1101/2025.10.16.682961v2."
                "supplementary-material",
            path="datasets/host/k562_rhoptry_screen/v2_media-1.xlsx",
            note="The first host-gene screen in the map, and it opens the host side of invasion: "
                 "positive means the knockout blocks discharge, so the gene is required for it. "
                 "Recovers its own biology -- SLC35A2, the transporter the paper is about, ranks 1 "
                 "of 20,010, and a twenty-gene N-glycan panel has median rank 135 with 85% in the "
                 "top tenth, while B4GALT1, FUT8 and ST6GAL1, which the paper argues are not "
                 "involved, are not hits. The Wald FDR is shipped rather than the permutation one, "
                 "which is quantised into a few values and would read as ties. Keyed by reviewed "
                 "UniProt through gene symbol. The 2026 journal Dataset EV1 matches all 20,010 "
                 "source genes and all three score fields exactly; the original v2 source file "
                 "and all gene scores are retained. First-publication lineage is bioRxiv "
                 "doi:10.1101/2025.10.16.682961 (2025), not a new experiment in 2026. "
                 "Mapping correction: 18,700 unambiguous protein projections; 39 ambiguous "
                 "symbols are withheld and 1,271 unmapped symbols remain gene evidence. All "
                 "20,010 original gene rows, including mapping alternatives, are preserved in "
                 "deposit_host_k562_rhoptry_gene_evidence.parquet. The source-verified ledger "
                 "host_projection_withdrawals.json records the 117 corrected protein cells "
                 "and separate source/legacy decimal encodings. Withheld does not mean absent "
                 "or a negative experiment. See results/host_symbol_mapping_2026_10_08/.", organism=organisms.HUMAN),
    Dataset("host_hff_tg_infection", "Human fibroblast response to Toxoplasma infection",
            "reference", "transcription",
            "Infected against uninfected HFF, per host gene: moderated log2 change and FDR",
            ("hff_tg_infection_log2fc", "hff_tg_infection_padj"), "10,631 human genes — 50.6% of the 21,020-row host space",
            accession="GSE335016",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE335nnn/GSE335016/suppl/"
                "GSE335016_245740-HOMO-gene_fpkm.txt.gz",
            path="datasets/host/fibroblast_infection/GSE335016/"
                 "GSE335016_245740-HOMO-gene_fpkm.txt.gz",
            note="No paper is attached to the series (Europe PMC and GEO searched 2026-09-26), so "
                 "the citation is the accession. FPKM only; the contrast is computed here "
                 "(parascape/deposits.py): moderated t on log2(FPKM + 1), three replicates per "
                 "arm, genes at a mean FPKM of 1, wild-type infection against uninfected. The "
                 "TGGT1_245740 knockout arm is not shipped -- it answers a question about one "
                 "parasite gene. Textbook response: CXCL8 +5.4, IL6 +2.7, CXCL10 +2.3, ISG15 "
                 "+2.1; GAPDH and ACTB flat. 315 genes at padj < 0.05.", organism=organisms.HUMAN),
    Dataset("host_bmdm_baseline", "Baseline mouse bone-marrow macrophage transcriptome",
            "reference", "transcription",
            "How much of each gene an unstimulated macrophage transcribes (TPM)",
            ("bmdm_tpm",), "15,437 mouse genes — 93.7% of the 16,473-row host space", pmid="40759751", accession="GSE267544",
            citation="John SV et al., Classically activated macrophages undergo functionally "
                     "significant nucleotide metabolism remodelling driven by nitric oxide. "
                     "Nat Metab 2025;7:1681-1702",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE267nnn/GSE267544/suppl/"
                "GSE267544_fpkm_BMDM.txt.gz",
            path="datasets/host/bmdm/GSE267544/GSE267544_fpkm_BMDM.txt.gz",
            note="The three unstimulated M0 samples only; the LPS + IFN-gamma arms are a "
                 "stimulus, not infection, and do not answer any slot. Keyed on Ensembl through "
                 "reviewed UniProt, never on the deposit's symbols, which are old (Emr1, Irg1). "
                 "Markers behave: Lyz2 27,505 TPM, Cd68 2,791, Csf1r 1,276, Adgre1 903, Alb 0.", organism=organisms.MOUSE),
    Dataset("host_hepatocyte_pf_infection", "Human hepatocyte response to P. falciparum",
            "reference", "transcription",
            "Infected against uninfected primary hepatocytes, per host gene: log2 change and FDR",
            ("hepatocyte_pf_infection_log2fc", "hepatocyte_pf_infection_padj"),
            "12,550 human genes — 59.7% of the 21,020-row host space", pmid="41428747", accession="GSE263643",
            citation="Kanyal A et al., Inhibition of Wnt signaling in primary human hepatocytes "
                     "promotes Plasmodium falciparum liver stage development. PLoS Pathog "
                     "2025;21:e1013800",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263643/suppl/"
                "GSE263643_deseq2-normalized_counts.txt.gz",
            path="datasets/host/hepatocyte_infection/GSE263643/"
                 "GSE263643_deseq2-normalized_counts.txt.gz",
            note="The paper never compares infected with uninfected wells; the contrast is made "
                 "here from its DESeq2-normalized counts, treatment and donor blocked, freshly "
                 "isolated cells excluded. WEAK by construction -- bulk wells in which few cells "
                 "are infected, two donors -- and only 25 genes reach padj < 0.05; what does is a "
                 "type-I interferon response in both strains (IFI44L, CXCL10, CXCL11, RSAD2, "
                 "IFIT1). Whether the uninfected wells received mock mosquito material is not "
                 "described, so part of that signal may come from the sporozoite preparation.", organism=organisms.HUMAN),
    Dataset("host_macrophage_surfaceome", "Mouse bone-marrow macrophage cell-surface repertoire",
            "reference", "proteomics",
            "Which host proteins are EXPOSED on the surface of the macrophage a tachyzoite invades",
            ("bmdm_surface_detected", "bmdm_surface_intensity"),
            "1,296 mouse surface proteins, 150 of them on primary BMDM — 7.9% of the 16,473-row host space", accession="PLoS ONE 0121314 S1 File",
            url="https://journals.plos.org/plosone/article/file?id=10.1371/"
                "journal.pone.0121314.s002&type=supplementary",
            path="datasets/host/cspa/25894527/S1_File.xlsx",
            note="Cell-surface capture, so this is a REPERTOIRE and not a proteome: a protein here "
                 "is on the outside of an intact cell, which is the surface the parasite meets, "
                 "rather than merely present somewhere in it. The row space is every protein the "
                 "atlas saw on the surface of ANY mouse cell type. `False` records non-detection "
                 "by this capture protocol, not proven biological absence; proteins outside the "
                 "atlas remain unmeasured. Neither group supplies verified biological absence "
                 "labels. The shipped flag is a NULLABLE boolean: mouse reference rows outside "
                 "the assayed atlas remain missing rather than becoming `False`. Human and mouse "
                 "references are separate. Of the 41 human and 31 mouse cell types in the atlas, "
                 "this is the only one either parasite lives in -- there is no erythrocyte, no "
                 "hepatocyte and no primary fibroblast in it, so it fills one slot and not six. "
                 "The lab's own copy of the file is a git-lfs pointer served as the spreadsheet "
                 "(132 bytes that open as nothing); the journal's supplement is the same bytes and "
                 "is what this fetches. The deposit's two matrices disagree for twelve proteins, "
                 "nine with a macrophage intensity and no detection mark and three the other way; "
                 "either sheet counts as the authors having measured it there, and the count of "
                 "disagreements is logged rather than smoothed. Self-validating: the strongest "
                 "signals are Emr1 (F4/80), Siglec1 (CD169), Itgb2, Cd47 and H2-K1.", pmid="25894527",
            citation="Bausch-Fluck D et al., A mass spectrometric-derived cell surface protein atlas. PLoS One 2015",
            organism=organisms.MOUSE),
    Dataset("pf_literature", "Plasmodium falciparum abstract corpus (COMPUTED layer)",
            "reference", "literature",
            "Who is named in the malaria literature, how deeply, and which genes appear together",
            ("n_publications", "n_papers_focal", "n_papers_substantive", "attention_depth",
             "edge:comention"),
            "43,482 abstracts; 732 genes named in the first 10,000", accession="PubMed",
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            path=".claude/skills/plasmodium-scientist/corpus/pubmed_plasmodium.jsonl",
            note="Fetched by `scripts/fetch_pubmed_corpus.py`, which slices the query by YEAR "
                 "because NCBI stops at ten thousand twice over: esearch will not page past it and "
                 "efetch answers 400 for a retstart beyond it. Both limits are silent -- the first "
                 "version of that script fetched 9,989 abstracts of 43,482 and reported success. "
                 "The scan itself is the Toxoplasma arm's, unchanged: `identity` for who is named, "
                 "`corpus` for what a document is, `literature` for the counting and the attention "
                 "correction, so the two arms' attention numbers mean the same thing. What is "
                 "organism-specific is the accession shapes -- this literature cites `PF3D7_`, "
                 "`PFA0110w`, `PF13_0222` and `MAL1P4.01` in the same paragraph -- and the `Pf` "
                 "symbol prefix, both of which are now arguments to `identity.build_index` rather "
                 "than constants in it. Hard-coded to Toxoplasma they registered 9 of 9,106 "
                 "previous accessions and the corpus read as one that never mentions a gene. "
                 "Abstracts only: there is no `incidental` tier, since that means a mention in a "
                 "body or a caption, and no full-text corpus is loaded for this arm.", organism=organisms.FALCIPARUM),
    # ---------------------------------------------------------------- the native P. berghei arm
    # The four PlasmoGEM screens on the species they were measured in (2026-12-03). The three
    # `pf_*_transfer` records below stay: a transfer onto falciparum orthologs is useful, and it is
    # what the falciparum columns hold. These are the same screens without that projection, so a
    # berghei gene with no falciparum ortholog keeps its phenotype, two berghei genes are never
    # collapsed into one, and the two screens no falciparum column carries -- gametocyte development
    # and the mosquito transitions -- are in the map at all. All four arrive through the database's own
    # public API, because PlasmoGEM publishes no bulk download; `scripts/fetch_plasmogem_phenotypes.py`
    # caches it and writes `deposit_plasmogem_phenotypes.tsv`.
    Dataset("pb_plasmogem_blood", "PlasmoGEM blood-stage knockout fitness (P. berghei)",
            "DNA", "barcode_screen",
            "How fast a berghei knockout grows in blood stage, and whether the gene can be lost at all",
            ("plasmogem_phenotype", "plasmogem_growth_rate", "plasmogem_rgr_ci_low",
             "plasmogem_rgr_ci_high", "plasmogem_confidence", "pf_ortholog",
             "pgem_blood_value", "pgem_blood_sd", "pgem_blood_call"),
            "2,901 of 4,945 PBANKA genes (58.7%)", pmid="28708996",
            accession="PMC5509546",
            citation="Bushell E et al., Functional profiling of a Plasmodium genome reveals an "
                     "abundance of essential genes. Cell 2017;170:260-272.e8",
            url="https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes",
            path="parascape/data/deposit_plasmogem_phenotypes.tsv",
            note="The blood stage is the one track that arrives twice, and both copies are kept "
                 "because neither contains the other. The published supplement (Table S1, the same "
                 "file `pf_berghei_transfer` was built from) is the only source of the growth-rate "
                 "interval, the confidence score and the falciparum ortholog the authors name; the "
                 "live database track carries a between-replicate standard deviation the supplement "
                 "does not, and reaches genes whose identifiers in the 2017 table no longer resolve. "
                 "They are checked against each other gene by gene in the build: identical phenotype "
                 "class for 2,564 of the 2,565 genes in both, growth rates within 0.036. The one "
                 "exception is AP2-SP3 (PBANKA_1121800), which the supplement calls essential and the "
                 "database now calls insufficient data at the same growth rate of 0.42 with a standard "
                 "deviation of 0.27 -- a curation difference, listed by the build, not a conflicting "
                 "measurement. The database reaches 339 genes the supplement does not. 'Insufficient data' is kept "
                 "as stated and is not a phenotype. Of the 2,578 mutants in the supplement, 130 name "
                 "no falciparum ortholog, so the transfer into P. falciparum can hold nothing for "
                 "them; here they keep their measurement.", organism="Pb"),
    Dataset("pb_plasmogem_gametocyte", "PlasmoGEM male and female gametocyte development (P. berghei)",
            "DNA", "barcode_screen",
            "Whether a knockout still makes male, or female, gametocytes",
            ("pgem_male_gametocyte_value", "pgem_male_gametocyte_sd", "pgem_male_gametocyte_call",
             "pgem_female_gametocyte_value", "pgem_female_gametocyte_sd", "pgem_female_gametocyte_call"),
            "1,032 of 4,945 PBANKA genes (20.9%)", pmid="36634679",
            accession="PMC7616090",
            citation="Russell AJC et al., Regulators of male and female sexual development are "
                     "critical for the transmission of a malaria parasite. Cell Host Microbe "
                     "2023;31:305-319.e10",
            url="https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes",
            path="parascape/data/deposit_plasmogem_phenotypes.tsv",
            note="A SLOT NOTHING ELSE IN THE MAP FILLS: no P. falciparum column carries gametocyte "
                 "development, so until this arm there was no sexual-development phenotype for either "
                 "Plasmodium species. Male and female abundance are read from sex-specific fluorescent "
                 "reporters, each as a log2 fold change in relative barcode abundance against spiked-in "
                 "control mutants. The screen deliberately omits most blood-stage essential genes (it "
                 "takes the 1,302 genes with a relative growth rate above 0.5), so a gene missing here "
                 "is usually a gene that cannot be knocked out at all rather than one with no sexual "
                 "phenotype. A call of 'No power' means the screen could not answer for that gene; it "
                 "is kept verbatim and must never be read as 'not reduced'.", organism="Pb"),
    Dataset("pb_plasmogem_fertility", "PlasmoGEM male and female fertility (P. berghei)",
            "DNA", "barcode_screen",
            "Whether a knockout can still father, or mother, an oocyst in the mosquito",
            ("pgem_male_fertility_value", "pgem_male_fertility_sd", "pgem_male_fertility_call",
             "pgem_female_fertility_value", "pgem_female_fertility_sd", "pgem_female_fertility_call"),
            "1,245 of 4,945 PBANKA genes (25.2%)", pmid="39541984",
            accession="PMID39541984",
            citation="Sayers CP et al., Systematic screens for fertility genes essential for malaria "
                     "parasite transmission reveal conserved aspects of sex in a divergent eukaryote. "
                     "Cell Systems 2024;15:1075-1091.e6",
            url="https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes",
            path="parascape/data/deposit_plasmogem_phenotypes.tsv",
            note="The same measurement `pf_pb_fertility_transfer` carries, on the species it was made "
                 "in. Male-only and female-only mutagenised lines were crossed with a spiked-in line of "
                 "the other sex and transmitted to Anopheles stephensi, so each side reports the "
                 "fertility of ONE sex: functions needed after fertilisation are complemented by the "
                 "partner. The endpoint is the oocyst, which is why the same number can also be read as "
                 "transmission; the paper's argument for calling it fertility is that complementation "
                 "removes the post-fertilisation functions. Same 1,302-gene set as the gametocyte "
                 "screens, so blood-stage essential genes are mostly absent by design. 'No data' is "
                 "kept as itself.", organism="Pb"),
    Dataset("pb_plasmogem_transmission", "PlasmoGEM liver stage and the mosquito transitions (P. berghei)",
            "DNA", "barcode_screen",
            "Where in the mosquito and the liver a knockout drops out of the life cycle",
            ("pgem_oocyst_value", "pgem_oocyst_sd", "pgem_oocyst_call",
             "pgem_sporozoite_value", "pgem_sporozoite_sd", "pgem_sporozoite_call",
             "pgem_liver_value", "pgem_liver_sd", "pgem_liver_call"),
            "1,357 of 4,945 PBANKA genes (27.4%), liver 1,354", pmid="31730853",
            accession="PMC6904910",
            citation="Stanway RR et al., Genome-scale identification of essential metabolic processes "
                     "for targeting the Plasmodium liver stage. Cell 2019;179:1112-1128.e26",
            url="https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes",
            path="parascape/data/deposit_plasmogem_phenotypes.tsv",
            note="Three transitions of one screen, kept apart because they ask different questions: "
                 "blood to oocyst, oocyst to salivary-gland sporozoite, and sporozoite to liver. "
                 "`pf_berghei_liver_transfer` carries the liver step onto falciparum orthologs; the "
                 "two mosquito steps were in no ParaScape column before this arm. The mutant pools come "
                 "from heterozygous zygotes, so a gene whose product is supplied by the other parent is "
                 "masked at the two mosquito steps -- which is exactly why the fertility screens above, "
                 "with their single-sex lines, are a separate measurement and not a duplicate of these. "
                 "'No power' is the screen declining to answer.", organism="Pb"),
    Dataset("pb_plasmogem_resource", "PlasmoGEM vector availability and gene names (P. berghei)",
            "reference", "resource",
            "Whether a knockout vector exists for a gene, and what PlasmoGEM calls it",
            ("plasmogem_name", "plasmogem_product", "knockout_vector"), "4,855 of 4,945 PBANKA genes (98.2%)",
            pmid="25766975", accession="PMC4350748",
            citation="Gomes ARM et al., A genome-scale vector resource enables high-throughput reverse "
                     "genetic screening in a malaria parasite. Cell Host Microbe 2015;17:404-413",
            url="https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}",
            path="parascape/data/deposit_plasmogem_phenotypes.tsv",
            note="Not a measurement: what the resource holds, which is what makes a gene testable "
                 "next. `knockout_vector` is 'available', 'design_only' or 'unavailable'. The product "
                 "name is PlasmoGEM's own copy of the PlasmoDB annotation and is kept beside the "
                 "PlasmoDB-68 term rather than instead of it. The two wordings differ for 2,837 of the "
                 "4,853 genes both name, but 2,430 of those are one placeholder against another "
                 "(unknown function, conserved rodent malaria protein, pir/bir, fam-a, fam-b, fam-c) and "
                 "368 are a name on one side and a placeholder on the other; only 39 are two substantive "
                 "names, and those are the same protein said differently (ARP1 against actin-related "
                 "protein, P28 against 28 kDa ookinete surface protein). There is no gene the two "
                 "databases call a different protein. The space keeps the PlasmoDB term, because the "
                 "space is declared on PlasmoDB identifiers, and the build reports the disagreement "
                 "rather than reconciling it.", organism="Pb"),
    Dataset("pf_berghei_transfer", "P. berghei knockout fitness, transferred to falciparum",
            "DNA", "CRISPR_screen",
            "Relative growth of berghei knockouts, carried onto their falciparum orthologs",
            ("pb_transferred_phenotype", "pb_transferred_growth_rate", "pb_transfer_confidence"),
            "2,448 falciparum genes of 2,578 berghei mutants", pmid="28708996",
            accession="Cell 2017 Table S1 (PlasmoGEM)",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5509546/supplementaryFiles",
            path="datasets/reference/plasmodb/pb_transfer/28708996/mmc1.xlsx",
            note="A TRANSFER, and it says so in every column name, because instruction 39 requires "
                 "one to be visible rather than folded into the measured slot -- transfer berghei "
                 "fitness onto falciparum, hold out falciparum fitness and recover it, and you have "
                 "measured orthology. What makes this one safe is that the orthology is not ours: "
                 "the screen's own table names a falciparum gene per row, and no falciparum gene is "
                 "named by two berghei ones, so nothing is dropped for ambiguity and nothing is "
                 "derived. Forty rows name a transcript rather than a gene and are stripped, the "
                 "same suffix the phosphosite loader handles; kept whole they would have vanished "
                 "for not matching an accession. CHECKED AGAINST THE RECEIVING ARM'S OWN SCREEN, "
                 "which is the check a transfer has to pass: berghei-essential genes have a median "
                 "piggyBac mutagenesis index of 0.160, slow ones 0.394 and dispensable ones 0.996 "
                 "-- monotonic across two species and two unrelated methods, barcoded knockouts in "
                 "mice against saturation mutagenesis in culture, p = 7e-107 -- and 65 of 71 "
                 "ribosomal proteins come out essential. The 12 mutants the screen calls "
                 "`Insufficient data` keep their confidence and lose their phenotype and growth "
                 "rate: that phrase is the absence of a measurement, not a middle value. The other "
                 "3,272 falciparum genes are UNSCREENED, not dispensable, and stay missing.", organism=organisms.FALCIPARUM),
    Dataset("pf_idc_timing", "Plasmodium intraerythrocytic cycle timing", "transcription", "RNAseq",
            "When in the 48-hour cycle each transcript peaks, and how strongly it cycles",
            ("idc_peak_hour", "idc_cycling_amplitude"),
            "5,038 genes timed of 5,499; 461 do not cycle strongly enough to place",
            accession="GSE163144", geo_file_suffix=".csv.gz",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163144/suppl/",
            # NOT a `derived_from`, though a computation sits inside the loader. That field names
            # shipped COLUMNS this was computed from, so the leakage closure can exclude an input
            # together with its output; these columns are computed from the deposit's own sample
            # files, which are not columns of anything. Declaring the deposit there would point the
            # guard at a string no dataset provides.
            path="datasets/transcription/idc_timecourse/34668757/",
            note="Sixteen timepoints three hours apart across 48 hours, two replicates, read from "
                 "ONE cell of the deposit's square: the 3D7 line in normal (HbAA) red cells. The "
                 "study's variable is sickle-trait haemoglobin and its second line is FUP, so the "
                 "other three cells are perturbations rather than a reference -- and which sample is "
                 "which comes from the deposit's own metadata file rather than from the sample "
                 "titles, which encode the genotype and not the hour. Samples are TPM and sum to "
                 "1e6 exactly, checked rather than assumed. The peak is a PHASE, not the largest "
                 "column: the axis wraps, since hour 48 is hour 0 of the next cycle, and an argmax "
                 "splits the invasion peak between the last timepoint and the first -- it put AMA1 "
                 "and PTRAMP, textbook invasion transcripts, at hour 3, where a culture "
                 "synchronised at invasion is still carrying the merozoite's mRNA. Fitted through "
                 "the first Fourier harmonic (`cellcycle.cyclic_phase`, shared rather than written "
                 "here) the markers land where the biology says: MSP1 45.7 h, SERA5 42.9 h, RhopH2 "
                 "36.2 h, KAHRP 25.1 h, SBP1 15.1 h -- and AMA1 at 2.5 h, which is five hours from "
                 "MSP1 across the wrap and not the other way round. READ IT AS A CIRCLE. Genes "
                 "whose first harmonic explains less than 40% of their variation are left missing, "
                 "because a flat profile still has an angle.", pmid="34668757",
            citation="Saelens JW et al., Impact of Sickle Cell Trait Hemoglobin on the Intraerythrocytic Transcriptional Program of Plasmodium falciparum. mSphere 2021",
            organism=organisms.FALCIPARUM),
    Dataset("pf_ip_ms", "Plasmodium co-immunoprecipitation interactome (EPIC)",
            "post_translation", "IP-MS",
            "Which parasite proteins came down with each tagged bait, against its own control",
            ("n_ip_ms_partners",), "98 edges over 65 partners and 3 baits", pmid="28691708",
            accession="Nat Commun 16044 Supplementary Tables 1-5",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5508133/supplementaryFiles",
            path="datasets/reference/plasmodb/ip_ms/28691708/ncomms16044-s1.pdf",
            note="Published as PAGES OF A PDF rather than as a table, and its captions are wrong: "
                 "the table headed `parasite interacting proteins` holds human ones and the table "
                 "headed `human` holds parasite ones. So no caption is read for what a table "
                 "contains -- the bait comes from the column header, which names the pulldown and "
                 "its control, and the organism from the identifier space. The check that licenses "
                 "the assignment is that a BAIT MUST TOP ITS OWN TABLE: PV1 leads the PV1 pulldown "
                 "at 97 and 120 spectra, PV2 leads PV2's, EXP3 leads EXP3's, and a page whose first "
                 "row is not its bait is a continuation rather than a new table. Read two ways "
                 "before it was trusted -- pypdf and poppler independently give 38, 44, 13, 11 and "
                 "37 rows on the five table pages. The count layout is the trap: eight numbers are "
                 "TWO experiments of four (bait, bait, control, control), so splitting them down "
                 "the middle compares experiment 1 with experiment 2 and reports an enriched "
                 "partner with 145 spectra in the untagged line. Caught because that is impossible; "
                 "read correctly, no pair has more spectra in its control than in its bait and the "
                 "median control is 0. Two things are deliberately not carried: the 38 rows of the "
                 "PfEMP1B pulldown, whose bait is a var-gene transgene with no accession in the "
                 "table, and one PV2 row (PIESP2) that carries seven counts instead of eight, since "
                 "the missing number could be either arm. Degree is missing outside the experiment "
                 "-- four pulldowns are not a survey, and a zero would say `nothing binds this` "
                 "about a protein nobody tested.", organism=organisms.FALCIPARUM),
    Dataset("pf_cdpk1_dependent_sites", "Plasmodium CDPK1-dependent phosphosites",
            "post_translation", "phosphoproteomics",
            "Phosphosites per gene that are lost when PfCDPK1 is knocked down",
            ("cdpk1_dependent_sites",), "62 genes, 73 sites", pmid="28680058",
            accession="Nat Commun 00053 Supplementary Data 2a",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5498596/supplementaryFiles",
            path="datasets/post_translation/kinase_substrate/28680058/"
                 "41467_2017_53_MOESM3_ESM.xls",
            note="Keyed by SEQUENCE, because nothing else in the file can be resolved: the sites "
                 "are numbered in a 2017 annotation (`3885720(S422)`) that neither current "
                 "accessions nor PlasmoDB's previous-id list carries. The 15-residue window around "
                 "each site is an identifier when it occurs in exactly one protein -- 73 of 79 "
                 "match one gene, 6 match none, none matches two -- and the translation comes from "
                 "`codons.translate` over the CDS table this project already ships, so the "
                 "genetic code is not written down twice. The mapping is then CHECKED against a "
                 "field it did not use: 69 of 73 rows agree with the current product description, "
                 "and the four that do not are re-annotations rather than wrong genes (a "
                 "`conserved membrane protein` now named basal complex protein bleb, a `formin 2` "
                 "now an Eps15-like protein, and two that my word matcher split on a digit). The "
                 "set then reproduces the paper's own conclusion from the other side: 14.5% of the "
                 "62 genes are motor, IMC or invasion machinery against 1.6% of the proteome, and "
                 "GAP45, myosin A, actin I and IMC1c/1g are all in it. Named for DEPENDENCE and "
                 "not for substrate -- a site lost under knockdown may be phosphorylated by this "
                 "kinase or by something downstream of it, and the file cannot tell them apart. "
                 "The paper's PfPKA-R result is not in this sheet and is not claimed here.", organism=organisms.FALCIPARUM),
    Dataset("pf_secretome", "Plasmodium extracellular vesicle proteome",
            "post_translation", "proteomics",
            "Parasite proteins found in extracellular vesicles, and how many preparations found them",
            ("ev_studies",), "184 proteins, 53 of them in both preparations", pmid="28944300",
            accession="Wellcome Open Res 11910 S2 (PRIDE PXD006925)",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5583745/supplementaryFiles",
            path="datasets/post_translation/secretome/28944300/"
                 "5c097a1c-efe5-4ed8-b97b-f9ba656268a6.xlsx",
            note="The columns say `extracellular vesicle` and not `secreted`, because the second "
                 "word would assert a route this measurement does not establish. The sheet read is "
                 "the paper's own compilation: the union of two independent EV preparations with a "
                 "membership column each, so 'how many studies saw this' is a fact in the file "
                 "rather than a join. Its other columns are seroreactivity and antibody-array "
                 "results from unrelated studies -- claims about immunity, not about vesicles -- "
                 "and are deliberately not read. The deposit itself is raw-only (24 RAW files, no "
                 "RESULT), which is the usual shape here: per-protein numbers come from the "
                 "supplement. Checked in the direction a secretome should go -- 20.1% carry a "
                 "signal peptide against 10.2% of the proteome (p = 8e-05), exported proteins run "
                 "6.0% against 3.3% (p = 0.06, same direction and not significant at 184 genes) -- "
                 "and RESA, KAHRP, MSP1 and Ag332 are all present. The confound that must travel "
                 "with the column is abundance: EV genes have a median blood-stage expression of "
                 "71.3 against 12.2 for the rest (p = 8e-31), so this is what mass spectrometry "
                 "found in a vesicle preparation and not a list of what the parasite exports. Same "
                 "caveat as hyperLOPIT assignment on the other arm, and for the same reason. "
                 "Absence is unknown and stays missing. A companion boolean completed with "
                 "False would have read as 5,720 genes tested and 5,536 negative, and graded the "
                 "slot A at 100% for an experiment that identified 184 proteins -- so this one "
                 "ships a single column whose presence is the evidence.", citation="Abdi A, Yu L, Goulding D, Rono MK, Bejon P, Choudhary J, Rayner J. Proteomic analysis of extracellular vesicles from a <i>Plasmodium falciparum</i> Kenyan clinical isolate defines a core parasite secretome. Wellcome Open Res. 2017 2:50",
            organism=organisms.FALCIPARUM),
    Dataset("pf_isoforms", "Plasmodium long-read transcript models", "transcription", "nanopore",
            "Transcript models per gene, and how many the annotation does not contain",
            ("n_transcript_models", "novel_transcript_models"),
            "1,857 genes, 2,498 models, 238 novel", pmid="40316999",
            accession="Malar J 05376 Supplementary Data 2",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12046715/supplementaryFiles",
            path="datasets/transcription/isoforms/40316999/SupplementaryData2.xlsx",
            note="SQANTI classifications of long-read models. `full-splice_match` is the reference "
                 "transcript recovered and is NOT counted as novel -- only novel_in_catalog, "
                 "novel_not_in_catalog and fusion are, which is what the Toxoplasma column of the "
                 "same name counts. Absence is sequencing depth rather than a statement that a gene "
                 "has one transcript, so unseen genes stay missing instead of reading as 1. Found "
                 "while looking for something else: this paper was opened for its m6A data, whose "
                 "Pf arm turned out to be a 43-gene intersection with P. vivax rather than a "
                 "methylome, and was refused for that -- the isoform table beside it is the usable "
                 "one. The obvious correlation holds: more expressed genes yield more models "
                 "(rho +0.36), which is detection depth and is why the count is not read as "
                 "isoform diversity.", organism=organisms.FALCIPARUM),
    Dataset("pf_lactylome", "Plasmodium lysine lactylome (resolved from NF54)",
            "post_translation", "lactylation",
            "Lactylated lysines per gene, reported against NF54 and resolved to 3D7",
            ("n_lactylsites", "has_lactyl"), "144 genes", accession="PLoS Genet 1011991 S1",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12742760/supplementaryFiles",
            path="datasets/post_translation/lactylome/41417877/pgen.1011991.s014.xlsx",
            note="Reported against the NF54 annotation, not 3D7, so joining on the accession string "
                 "would have dropped all 186 genes without a word -- the exact failure the "
                 "Toxoplasma identity layer exists to prevent, met here for the first time on this "
                 "arm. `plasmodium.strain_map` resolves it through orthogroups holding exactly one "
                 "gene on each side, which drops the paralogous surface families rather than "
                 "guessing which member a measurement belongs to. Orthology is a claim about "
                 "ancestry, so it is CHECKED against one about identity: 96.8% of the 4,310 pairs "
                 "have exactly the same protein length and 99.2% are within 5%, which is what it "
                 "should look like when one line was cloned from the other, and a test fails if a "
                 "future release breaks it. 144 of 186 genes resolve; the rest are in multi-gene "
                 "groups. Site counts use a 0.75 localisation cut and the flag does not, the same "
                 "split as acetylation.", pmid="41417877",
            citation="Jabre I et al., Histone lactylation: A new epigenetic mark in the malaria parasite Plasmodium. PLoS Genet 2025",
            organism=organisms.FALCIPARUM),
    Dataset("pf_acetylome", "Plasmodium lysine acetylome", "post_translation", "acetylation",
            "Acetylated lysines per gene, and whether the gene was seen acetylated at all",
            ("n_acetylsites", "has_acetyl"), "1,145 genes, 2,163 localised sites", pmid="26813983",
            accession="Sci Rep 19722 S2",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4728587/supplementaryFiles",
            path="datasets/post_translation/acetylome/26813983/srep19722-s2.xls",
            note="Two columns built to two standards, because identifying an acetylated PEPTIDE and "
                 "localising the acetyl group to a particular lysine are different claims. The FLAG "
                 "uses every identification; the COUNT uses only sites with an Ascore of 0.75 or "
                 "better, since a site count is meaningless if you do not know which lysine. The "
                 "list is titled Final and is not pre-filtered on localisation -- Ascores run down "
                 "to 0 -- so taking its length as a site count would have been wrong by about a "
                 "quarter. Self-validating: fourteen histones appear, and the most heavily "
                 "acetylated proteins are the PHD finger proteins, the MYST acetyltransferase and "
                 "the coactivator ADA2, which is to say the acetylation machinery itself.", organism=organisms.FALCIPARUM),
    Dataset("pf_myristoylome", "Plasmodium N-myristoylome (NMT-inhibitor sensitive)",
            "post_translation", "myristoylation",
            "Proteins whose click-chemistry capture drops when N-myristoyltransferase is blocked",
            ("is_myristoylated",), "16 substrates of 609 assayed", accession="PLoS Biol 3001408 S11",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8544853/supplementaryFiles",
            path="datasets/post_translation/myristoylome/34695132/pbio.3001408.s011.xlsx",
            note="The evidence for a substrate is not being pulled down -- background comes down "
                 "too -- but coming down LESS when the transferase is inhibited, so the loader "
                 "requires significance AND a negative difference. A positive difference under a "
                 "blocked transferase would be a protein that came down MORE without it, which is "
                 "not what a substrate does. THREE states, not two: 16 substrates, 593 assayed and "
                 "not substrates, and 5,111 genes never in the pulldown, which stay missing -- "
                 "collapsing the last two would claim the whole proteome had been tested for "
                 "myristoylation by one experiment that saw 609 proteins. Sparse because the "
                 "biology is: Plasmodium has roughly thirty predicted NMT substrates. The list "
                 "validates itself -- GAP45, ARO, CDPK1, Rab-5B, ARF1 and ISP3 are the canonical "
                 "N-myristoylated families in apicomplexans and all are present.", pmid="34695132",
            citation="Schlott AC et al., Inhibition of protein N-myristoylation blocks Plasmodium falciparum intraerythrocytic development, egress and invasion. PLoS Biol 2021",
            organism=organisms.FALCIPARUM),
    Dataset("pf_palmitome", "Plasmodium palmitome (observed only)", "post_translation",
            "palmitoylation",
            "Proteins observed S-palmitoylated, with the motif prediction deliberately excluded",
            ("is_palmitoylated",), "503 proteins", pmid="36250062",
            accession="Front Cell Infect Microbiol Table 3",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9556994/supplementaryFiles",
            path="datasets/post_translation/palmitome/36250062/Table_3.xlsx",
            note="Read from the OBSERVED column and not from the sheet named for it. The same "
                 "workbook carries `nrPalmitoylatedProteins`, whose name says palmitoylated and "
                 "whose 3,105 rows are the union of palmitoyl-ABLE -- a motif prediction over 2,902 "
                 "proteins -- and the 503 actually observed. Taking that sheet at its name would "
                 "have called 54% of the proteome palmitoylated, against published palmitomes of "
                 "400 to 500, and the first rows being PfEMP1 and rifin is what gave it away. "
                 "Validated on substrates and on mechanism rather than on a total: GAP45 and CDPK1, "
                 "the canonical Plasmodium substrates, are both present, and membrane proteins are "
                 "enriched 2.1-fold among the palmitoylated (44% against 27%, p = 7e-15), which is "
                 "what a membrane-anchoring modification has to do. ARO is a known miss -- no "
                 "palmitome is complete, and absence here means not observed.", organism=organisms.FALCIPARUM),
    Dataset("pf_phosphoproteome_meta", "Plasmodium phosphosites (re-analysis of all public data)",
            "post_translation", "phosphoproteomics",
            "Distinct phosphorylated residues per gene, pooled across every public study",
            ("n_phosphosites", "has_phospho"), "16,318 sites over 2,503 genes",
            accession="PXD046874",
            url="https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/11/PXD046874/",
            path="datasets/reference/plasmodb/phosphosites/",
            note="A re-analysis of every public Plasmodium phosphoproteomics dataset through one "
                 "pipeline, which is what makes a per-gene count meaningful: the same serine found "
                 "by three groups is one site rather than three. Counted as distinct (gene, "
                 "position) pairs and NOT as rows -- a site-centric table still carries one row per "
                 "peptidoform and per source run, so summing rows would count how often a protein "
                 "was looked at instead of how many sites it has, and the files hold millions of "
                 "rows for 16,318 sites. Accessions are stripped of their transcript and product "
                 "suffix (`PF3D7_1346300.1-p1`), or a gene with two products counts its sites "
                 "twice. Where a source has a merged table the merged one is used and its per-run "
                 "siblings are skipped. Missingness mirrors the Toxoplasma arm: the COUNT stays "
                 "missing where nothing was detected, because how many sites a protein has is "
                 "genuinely unknown if mass spectrometry never saw it, while the FLAG is False, "
                 "because whether it was ever observed phosphorylated is a question about the "
                 "evidence and the answer is no. Validated on orderings rather than totals: 67% of "
                 "kinases carry a site against 44% of genes at large, and site count rises with "
                 "protein length at rho +0.46.", citation="Camacho OJM, Ramsbottom KA, Prakash A, Sun Z, Perez Riverol Y, Bowler-Barnett E, Martin M, Fan J, Deutsch EW, Vizcaíno JA, Jones AR. Phosphorylation in the &lt;i&gt;Plasmodium falciparum&lt;/i&gt; Proteome: A Meta-Analysis of Publicly Available Data Sets. J Proteome Res. 2024 23(12):5326-5341",
            organism=organisms.FALCIPARUM),
    Dataset("plasmodb_pf3d7_exportpred", "Plasmodium export prediction (ExportPred)",
            "reference", "annotation",
            "Predicted export to the erythrocyte, as an ordinal confidence tier",
            ("export_pred_tier", "is_exported"), "440 genes called at some threshold, 191 at the default",
            accession="PlasmoDB GenesByExportPrediction",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByExportPrediction/reports/attributesTabular",
            path="datasets/reference/plasmodb/exportpred/",
            note="PREDICTED, not measured, which is why it answers `export / PEXEL trafficking` and "
                 "not `exposure to host cytosol` -- that slot wants a measured exportome and a "
                 "sequence model filling it would be a model answering for an experiment. PlasmoDB "
                 "serves ExportPred as a search with a score threshold rather than as a per-gene "
                 "attribute, so the score is recovered by asking at several thresholds and keeping "
                 "the highest a gene survives; the scale saturates, since asking for 20 returns "
                 "nothing, so 10 is the algorithm's own default and the top tier rather than an "
                 "arbitrary cut. It is a TIER and not a boolean because the default loses real "
                 "biology: MESA and PfEMP3 are exported by any textbook and both fall below 10, "
                 "while KAHRP and the FIKK kinases sit above it. Absence is a real negative here "
                 "and not a gap -- a sequence model was evaluated on every protein, so its silence "
                 "is a prediction of not-exported, which is the opposite of the screen columns.", pmid="16507167",
            citation="Sargeant TJ et al., Lineage-specific expansion of proteins exported to erythrocytes in malaria parasites. Genome Biol 2006",
            organism=organisms.FALCIPARUM),
    Dataset("pf_host_degree", "Plasmodium host interaction degree (COMPUTED)", "reference",
            "crosslink_MS",
            "How many host proteins a gene was crosslinked to, where it was looked at",
            ("n_host_targets",), "117 genes seen, 10 with a host partner",
            derived_from=("bridge:host",),
            path="parascape/data/pf_nodes.parquet",
            note="THREE states, and the middle one is why this is not a fillna(0). The Toxoplasma "
                 "column of the same name is 0 everywhere without a curated host target, which is "
                 "right there because its source is a curated table covering the literature. This "
                 "source is ONE experiment: a gene it never detected has not been shown to lack host "
                 "partners. So the 117 genes seen in the crosslink data carry a count -- zero "
                 "included, because being crosslinked only to parasite proteins is a real observation "
                 "-- and the other 5,603 stay missing. Classification is three-way for a reason a "
                 "test found: a PF3D7 accession the node table does not carry is a PARASITE protein "
                 "with no row, and reading it as host inflated this count. The shipped numbers were "
                 "unaffected, because every accession in this file is in the table, but the fix is "
                 "what stops the next file from being wrong.", organism=organisms.FALCIPARUM),
    Dataset("pf_enzyme_classification", "Plasmodium enzyme classification (PlasmoDB)",
            "reference", "annotation",
            "EC numbers reported directly and inferred from orthologs, kept apart",
            ("ec_number", "has_ec", "ec_number_orthology"),
            "Declared coverage: 1,220 direct annotations; orthology-derived field separate",
            accession="PlasmoDB ec_numbers and ec_numbers_derived",
            url="https://plasmodb.org/plasmo/service/record-types/transcript/searches/"
                "GenesByTaxon/reports/attributesTabular",
            path="datasets/reference/plasmodb/plasmodb_pf3d7_ec.tsv",
            note="PlasmoDB reports direct EC annotations separately from EC numbers derived from "
                 "orthologs. Gene-level curation/prediction provenance and the assignment release "
                 "remain unresolved for the installed table. `has_ec` reports a direct assignment; "
                 "experimental enzyme activity has not been independently verified. The slot "
                 "selects the direct field by default. Orthology-derived annotations require an "
                 "explicit selection and retain their transfer lineage.", organism=organisms.FALCIPARUM),
    Dataset("pf_codon_usage", "Plasmodium codon usage (COMPUTED)", "reference", "annotation",
            "Effective number of codons, GC3, and CAI against the ribosomal proteins",
            ("codon_enc", "codon_gc3", "codon_cai_ribosomal"), "5,318 genes",
            accession="PlasmoDB-68 Pfalciparum3D7 AnnotatedCDSs",
            url="https://plasmodb.org/common/downloads/Current_Release/Pfalciparum3D7/fasta/data/"
                "PlasmoDB-68_Pfalciparum3D7_AnnotatedCDSs.fasta",
            path="parascape/data/plasmodb_cds.tsv.gz",
            derived_from=("length",),
            note="COMPUTED through the SAME code as the Toxoplasma arm rather than reimplemented -- "
                 "`codons.codon_usage` gained a table and node-table parameter for it. ENC and GC3 "
                 "are definitions and the CAI reference set is 'the ribosomal proteins' in both arms, "
                 "so two implementations could only differ by being wrong in one of them. Sharing it "
                 "buys the first measurement the two arms can be COMPARED on, and the comparison is "
                 "the validation: GC3 median 0.150 here against 0.583 in Toxoplasma, and ENC 37.6 "
                 "against 53.9 -- P. falciparum has the most AT-rich genome of any eukaryote, so "
                 "extreme codon bias is what has to appear, and a test fails if the two arms ever "
                 "converge. The sequence report API returned 422, 400 and 500 to three different "
                 "request shapes; the static release FASTA is what works.", organism=organisms.FALCIPARUM),
    Dataset("pf_host_bridge_xlms", "Plasmodium to human contacts (crosslinking MS)", "reference",
            "crosslink_MS",
            "Parasite protein to erythrocyte protein, measured as a crosslink",
            ("bridge:host",), "10 pairs, 10 parasite genes, 7 human proteins", pmid="41966402",
            accession="Cell Rep mmc1 sheet D",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13200099/supplementaryFiles",
            path="parascape/data/pf_host_bridges.parquet",
            note="The half of the crosslink file the edge layer throws away, and it is a BRIDGE "
                 "rather than an edge for the reason instruction 39 gives: the pair's two ends live "
                 "in different tables and a human protein has no index in this one. Second bridge in "
                 "the project after the Toxoplasma host IP-MS one, and the first thing it needed was "
                 "a species-aware bridge lookup -- both arms key their bridge `host`, because both "
                 "cross to a human protein, so the name cannot say whose contacts these are and only "
                 "the parasite end can. Validated on an interaction that is in the textbooks: MESA "
                 "(PF3D7_0500800) crosslinks to erythrocyte ankyrin, and the rest of the human side "
                 "is stomatin, calpain, actin and spectrin beta -- the membrane skeleton, which is "
                 "what an exported parasite protein should be touching.", organism=organisms.FALCIPARUM),
    Dataset("pf_complexes", "Plasmodium complexes from crosslinking MS", "reference",
            "crosslink_MS",
            "Which crosslink-derived complex a gene belongs to, and whether it reaches the host",
            ("complex_id", "complex_size", "complex_spans_host"),
            "128 genes in 42 complexes", pmid="41966402", accession="Cell Rep mmc5 Clusters",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13200099/supplementaryFiles",
            path="datasets/reference/plasmodb/complexes/41966402/mmc5.xlsx",
            note="`complex_spans_host` is the informative column and is kept rather than dropped. "
                 "Seven of the 47 clusters contain human proteins as well as parasite ones, which is "
                 "not contamination -- the experiment crosslinked parasite inside erythrocyte, so a "
                 "complex reaching into the host is a finding. But a parasite gene in one of those "
                 "has partners this table cannot name, and a reader taking `complex_size` at face "
                 "value would over-count its parasite neighbours. Only parasite members get a row; "
                 "the host members belong to a bridge table. Same study as the crosslink edge layer "
                 "and a different question: that one is which pairs touch, this one is which "
                 "assembly a protein sits in.", organism=organisms.FALCIPARUM),
    Dataset("pf_crosslink_ms", "Plasmodium crosslinking MS contacts", "reference", "crosslink_MS",
            "Protein pairs joined by a measured crosslink", ("edge:xlms",),
            "79 parasite-parasite pairs", pmid="41966402",
            accession="Cell Rep mmc1 sheet D",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13200099/supplementaryFiles",
            path="datasets/reference/plasmodb/crosslink/41966402/mmc1.xlsx",
            note="Two filters, neither optional. The experiment crosslinked PARASITE INSIDE "
                 "ERYTHROCYTE, so a third of the 106 protein pairs have a human protein at one or "
                 "both ends -- spectrin, band 3, protein 4.2. Those are real contacts and they are a "
                 "HOST BRIDGE rather than a parasite-parasite edge, so they are dropped from this "
                 "layer instead of being indexed against a table with no row for them. And a pair "
                 "whose ends resolve to one gene is a homomeric crosslink: evidence the protein "
                 "self-associates, not an edge, and drawing it would put a zero-length line in the "
                 "graph. Validated on complexes that have to be there: EXP2, PTEX150 and HSP101 -- "
                 "three subunits of the PTEX translocon -- crosslink to one another, prohibitin 1 to "
                 "prohibitin 2, and RAP1 to RAP2. A contact map that missed those would not be "
                 "measuring contacts. Which end is host and which is parasite goes through the "
                 "ACCESSION INDEX and not through a pattern: the first version matched PF3D7_ in the "
                 "mapping field and shipped 73 edges, but the source writes some rows with a UniProt "
                 "symbol instead -- `sp|Q6ZMA7|Pfs16` is PF3D7_0406200, a parasite gene -- so six "
                 "real contacts were dropped as host-at-one-end and a parasite protein was on its "
                 "way into a host bridge. Resolving recovers all 79, and a test fails if the count "
                 "ever drops back.", organism=organisms.FALCIPARUM),
    Dataset("pf_relation_layers", "Plasmodium relation layers (COMPUTED)", "reference", "graph",
            "Gene pairs sharing an orthogroup or a domain, and pairs whose stages covary",
            ("edge:orthogroup", "edge:domain", "edge:coexpression"),
            "1,741 + 24,123 + 63,158 pairs",
            derived_from=("orthogroup", "interpro_ids", "expr_ring", "expr_schizont",
                          "expr_sporozoite"),
            path="parascape/data/pf_graph.npz",
            note="A SECOND graph file, because an edge is a pair of indices into a table and a "
                 "falciparum gene has no index in the Toxoplasma one. Constructions are copied from "
                 "the Toxoplasma arm rather than re-invented, so that a difference between the arms "
                 "means the biology differs and not that the edges were drawn by different rules. "
                 "The one deliberate change is the domain weight. Two proteins can share more than "
                 "one InterPro domain, and emitting the pair once per shared domain draws the same "
                 "edge repeatedly, which reads as repeated evidence; the naive construction gave "
                 "10,764 duplicate emissions among 34,887 here, nearly all inside the var, rifin "
                 "and stevor families that share whole multi-domain architectures. The count is now "
                 "the weight, so a pair sharing eleven domains says so. The Toxoplasma arm emits no "
                 "duplicates at all today -- checked rather than assumed -- and would acquire the "
                 "same fault the moment its annotation gained a pair sharing two domains.", organism=organisms.FALCIPARUM),
    Dataset("cotranslation_edges", "Co-translation layer (COMPUTED)", "translation", "RiboSeq",
            "Gene pairs whose ribosome footprints covary", ("edge:cotranslation",),
            "6,231 edges over 7,437 genes",
            derived_from=("rpf99395_intracellular_r1", "rpf129869_confluent_r1",
                          "rpf245775_parent_tachy_r1"),
            note="COMPUTED here: the same construction co-expression uses over transcripts, applied "
                 "to the 22 ribosome-footprint columns, at r >= 0.95 and the top 25 neighbours. "
                 "DERIVED, so it is declared -- an embedding built on the RPF columns must not then "
                 "be validated against this layer. It is not a copy of co-expression: 97% of its "
                 "edges are not co-expression edges, Jaccard 0.003. What says it is co-TRANSLATION "
                 "is that ribosomal proteins pair with each other 464 times where chance gives 3; "
                 "they are made together stoichiometrically, which is the textbook case of "
                 "co-translational regulation. 85 of its edges are also measured crosslink "
                 "contacts.", organism=organisms.TOXOPLASMA),
    Dataset("m6a_peaks", "m6A methylome (MeRIP peaks)", "transcription", "MeRIP",
            "How many m6A peaks the authors called on this gene in tachyzoites",
            ("n_m6a_peaks",), "837 genes (10%)", accession="PLoS Pathogens 1009335 Table S3A",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8354455/supplementaryFiles",
            path="parascape/data/m6a_peaks.tsv",
            note="GEO carries no MeRIP for Toxoplasma -- its deposit for this study is depletion "
                 "RNA-seq, which says which transcripts DEPEND on m6A and not which CARRY it. The "
                 "peaks are in the paper. This slot had already been written up as unservable in "
                 "instruction 41 when the supplement turned up, and that entry is now struck "
                 "through rather than deleted. 866 of 8,922 genes carry a peak, which is the right "
                 "order for m6A. Verified against the paper's own second dataset: marked genes are "
                 "enriched among those responding to METTL3 depletion, odds 1.35, p = 2e-03 -- "
                 "modest because removing a writer has broad indirect effects, but the direction a "
                 "writer's own substrates have to take.", pmid="34324585",
            citation="Holmes MJ et al., m6A RNA methylation facilitates pre-mRNA 3'-end formation and is essential for viability of Toxoplasma gondii. PLoS Pathog 2021",
            organism=organisms.TOXOPLASMA),
    Dataset("sexual_stages", "Sexual development in the cat (single-cell atlas)", "transcription",
            "scRNAseq", "Enrichment at 8 days post-infection, when gametogony happens",
            ("sexual_stage_8dpi_log2fc",), "4,463 genes (55%)", pmid="42020723",
            citation="Alrubaye HS et al., A single-cell atlas of Toxoplasma sexual development in "
                     "the feline intestinal tract. Nat Microbiol 2026;11:1450-1462",
            accession="PMC13042011 supplementary media-2",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13042011/supplementaryFiles",
            path="parascape/data/sexual_stages.tsv",
            note="The only stage in the map that is both inside a cat and sexual; the "
                 "enteroepithelial column holds the asexual stages that precede it. Verified by "
                 "what rises: oocyst wall protein sits at the 97th percentile, and the oocyst wall "
                 "is built at the end of the sexual cycle, while ribosomal housekeeping genes sit "
                 "at the 23rd. Accessions arrive as `DEAD/DEAHboxhelicase-TGME49-220860` -- product "
                 "description glued to the accession with hyphens for underscores -- so they are "
                 "extracted and normalised rather than matched.", organism=organisms.TOXOPLASMA),
    Dataset("secretome_partition", "Secreted-fraction partition", "post_translation", "proteomics",
            "How a secreted protein splits between the soluble and vesicular fractions",
            ("secretome_soluble_over_vesicle_log2",), "165 proteins", pmid="40874616",
            accession="ToxoDB Ramirez-Flores vesicles",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/"
                "GenesByProteomicstgonGT1_quantitativeMassSpec_Ramirez_Flores_Vesicles_RSRC"
                "/reports/attributesTabular",
            path="parascape/data/secretome_partition.tsv",
            note="REFUSED earlier in the same session and then accepted, which is worth stating "
                 "rather than reversing quietly. It was first asked which proteins are enriched in "
                 "secreted VESICLES, and the answer was incoherent -- dense granule proteins "
                 "depleted, ribosomal proteins the most enriched thing in it. The two fractions it "
                 "compares are BOTH secreted material, so the question it can answer is how a "
                 "secreted protein partitions between them, and asked that way it behaves: "
                 "micronemes, which dominate classical excretory-secretory antigen preparations, at "
                 "+3.72, and the GPI-anchored surface antigens at -0.68. Its limit is that there is "
                 "no negative list -- 171 proteins were seen in secreted material and nothing says "
                 "what was looked for and missed, so absence is not evidence.", organism=organisms.TOXOPLASMA),
    Dataset("antisense_level", "Antisense transcription (via ToxoDB)", "transcription", "RNAseq",
            "Percentile of antisense signal at this gene, across the life cycle",
            ("antisense_expression_percentile",), "8,140 genes (100%)",
            accession="ToxoDB full life-cycle transcriptome, Antisense",
            url="https://toxodb.org/toxo/service/record-types/transcript/searches/"
                "GenesByRNASeqtgonME49_tgme49_spor_ocyst_rnaseq_ebi_rnaSeq_RSRCPercentile"
                "/reports/attributesTabular",
            path="parascape/data/antisense_level.tsv",
            note="The LEVEL of antisense transcription and not its change. An earlier attempt at "
                 "this slot used the sense/antisense CHANGE across a tachyzoite time course and was "
                 "refused because two strain time courses of it shared 12 of their top 200 genes "
                 "where chance gives 28. The level reproduces: against the independent Gregory ME49 "
                 "series it shares 197 of its top 500 where chance gives 31, a six-fold enrichment. "
                 "How much antisense a gene has is a property of the gene; how much it changed was a "
                 "property of the run. Correlates with sense transcription at only rho = +0.23, so "
                 "it is not a restatement of expression.", organism=organisms.TOXOPLASMA),
    Dataset("melting_temperature", "Protein melting temperature (mineCETSA)", "post_translation",
            "proteomics", "Where this protein's melting curve sits, in degrees",
            ("melting_temperature_tm",), "3,120 proteins (38%)", accession="eLife 80336 supplementary file 3",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9436416/supplementaryFiles",
            path="parascape/data/melting_temperature.tsv",
            note="The same file as the thermal-shift column and a different question: that one asks "
                 "how far the curve MOVES when calcium is added, this asks where it SITS. Median "
                 "55.1 C, which is where protein melting temperatures live. Curves with R2 below "
                 "0.8 or a Tm outside 30-80 C are dropped -- the fit reports values up to 8,563, "
                 "which is a failed fit and not a thermophile. Verified by reproducing across "
                 "independent replicates at rho = +0.78 over 1,623 proteins; a Tm that did not "
                 "reproduce would be describing the run.", pmid="35976251",
            citation="Herneisen AL et al., Temporal and thermal profiling of the Toxoplasma proteome implicates parasite Protein Phosphatase 1 in the regulation of Ca(2+)-responsive pathways. Elife 2022",
            organism=organisms.TOXOPLASMA),
    Dataset("thermal_shift_cetsa", "Calcium thermal-shift proteome (mineCETSA)", "post_translation",
            "proteomics", "How far a protein's melting curve moves when calcium is added",
            ("cetsa_calcium_ed_score",), "2,348 proteins", accession="PMC9436416 Supplementary file 3",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9436416/supplementaryFiles",
            path="datasets/quarantine/2026_08_16_unverified/Tg/thermal_shift/",
            note="The authors' own Euclidean-distance score, not recomputed from the ten "
                 "temperature points published beside it. Verified against the calcium sensors: "
                 "CAM1 and CAM2 sit at the 98th percentile and CAM3 at the 83rd, and a protein "
                 "whose melting curve does not move when calcium is added is not calcium-binding. "
                 "One caveat for anyone comparing against the paper -- its headline conclusion is "
                 "about PP1, and PP1 is unremarkable in THIS column. That claim comes from the "
                 "zaprinast time course in the same paper, a different experiment; this is the "
                 "calcium mineCETSA sheet. PXD033642, the deposit for the same study, publishes "
                 "only identifications and could not have filled this slot.", pmid="35976251",
            citation="Herneisen AL et al., Temporal and thermal profiling of the Toxoplasma proteome implicates parasite Protein Phosphatase 1 in the regulation of Ca(2+)-responsive pathways. Elife 2022",
            organism=organisms.TOXOPLASMA),
    Dataset("cyst_wall_interactome", "Cyst wall interactome", "post_translation", "IPMS",
            "Strongest bait signal and how many baits saw the protein",
            ("cyst_wall_max_spectral", "cyst_wall_n_baits"), "56 proteins", accession="PMC7002340 Data Set S1",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7002340/supplementaryFiles",
            path="datasets/quarantine/2026_08_16_unverified/Tg/cyst_wall/",
            note="Two numbers because the bait count is the more honest one: a protein found by "
                 "thirteen independent pulldowns is in the cyst wall in a way a single strong hit "
                 "is not. Verified by what comes out on top -- MAG1 and MAG2, the canonical cyst "
                 "matrix proteins, with MCP3, MCP4 and SRS44 beside them. 57 of the table's 265 "
                 "rows name a Toxoplasma accession; the rest are human, because the pulldowns were "
                 "done on infected cultures and the table lists everything identified.", pmid="32019789",
            citation="Tu V et al., The Toxoplasma gondii Cyst Wall Interactome. mBio 2020",
            organism=organisms.TOXOPLASMA),

    # ------------------------------------------------------------------ differentiation
    Dataset("second_background_fitness", "Fitness in the reporter strain (COMPUTED)", "DNA",
            "CRISPR_screen", "Guide depletion over eight passages of ordinary growth",
            ("crispr_reporter_strain_p8_log2",), "262 genes", accession="GSE132237",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132237/suppl/"
                "GSE132237_RAW.tar",
            path="datasets/quarantine/2026_08_16_pride/Tg/"
                 "essentiality_in_a_second_background/",
            note="The SAME archive as the differentiation screen, answering its other question. Its "
                 "passage arms -- p8 against the input library -- are ordinary tachyzoite growth, "
                 "and the reporter line is not the type I RH the genome-wide screens use, which is "
                 "what makes this a second background rather than a repeat. A targeted library of "
                 "nucleic-acid binding genes, so 262 genes and not the genome. Verified by agreeing "
                 "with the RH screen where it should: rho = +0.62 against fit_invitro_hff over 130 "
                 "shared genes, close enough that the direction and the join are right and far "
                 "enough that it is not a copy. The deposit sat in a folder named for this slot all "
                 "day while only its differentiation arms were read.", pmid="31955846",
            citation="Waldman BS et al., Identification of a Master Regulator of Differentiation in Toxoplasma. Cell 2020",
            organism=organisms.TOXOPLASMA),
    Dataset("differentiation_screen", "Differentiation reporter CRISPR screen (COMPUTED)",
            "DNA", "CRISPR_screen",
            "Guide enrichment in reporter-positive parasites against the bulk population",
            ("diff_reporter_log2_mNG_over_bulk",), "235 genes",
            accession="GSE132237",
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132237/suppl/"
                "GSE132237_RAW.tar",
            path="datasets/quarantine/2026_08_16_pride/Tg/"
                 "essentiality_in_a_second_background/GSE132237_RAW.tar",
            note="COMPUTED here: the deposit publishes guide counts, not the ratio. Guides are summed "
                 "per gene, scaled to a common library size, and log2((mNG+ + 1)/(bulk + 1)) is "
                 "averaged over the two reporter lines at 10 days. It is the comparison the authors' "
                 "design names, and the column says ratio rather than phenotype so nobody mistakes "
                 "it for a number they reported. A targeted screen against nucleic-acid binding "
                 "proteins, so 240 genes is its full extent and not a coverage failure. Which member "
                 "is which sample comes from the series matrix, never from the file name.", pmid="31955846",
            citation="Waldman BS et al., Identification of a Master Regulator of Differentiation in Toxoplasma. Cell 2020",
            organism=organisms.TOXOPLASMA),
    Dataset("pf_spatial_proteome", "Spatial proteome of the schizont (hyperLOPIT)",
            "post_translation", "LOPIT",
            "Which of 24 cellular niches each protein sits in, and the classifier's confidence",
            ("lopit_pf_location", "lopit_pf_svm_score"), "1,646 classified of 3,000 (29%)",
            pmid="42218142", accession="PXD070842 / Nat Commun Supplementary Data 1",
            citation="Chisholm SA et al., The spatial proteome of the Plasmodium falciparum "
                     "schizont illuminates the composition and evolutionary trajectories of its "
                     "organelles. Nat Commun 2026;17:6192",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13369866/supplementaryFiles",
            path="datasets/post_translation/LOPIT/42218142/41467_2026_73664_MOESM3_ESM.xlsx",
            note="The FIRST subcellular localization of any kind in the Plasmodium table, which had "
                 "no compartment at all -- the question hyperLOPIT answers for Toxoplasma in this "
                 "same map. Reproduces the paper exactly: 3,000 proteins mapped, 1,646 classified, "
                 "24 niches, and the markers where they must be (RAP1 rhoptries, MAHRP1 Maurer's "
                 "cleft, ACP apicoplast, EXP2 and HSP101 at the PVM, GAPDH cytosol). `unknown` is "
                 "shipped as a MISSING label, not a 25th niche. The two-experiment classifier "
                 "(S1-S2) ships rather than the three-experiment one: it is the paper's headline and "
                 "classifies more proteins, and shipping both would be one measurement twice.", organism=organisms.FALCIPARUM),
    Dataset("pf_field_variation", "Population and between-species variation per gene",
            "reference", "sequence",
            "Non-synonymous variation in field isolates, and dN/dS against Plasmodium orthologs",
            ("field_pnps_adj", "field_variant_fraction", "dnds_laverania", "dnds_plasmodium"),
            "4,282-5,232 genes", pmid="42218142",
            accession="Nat Commun Supplementary Data 3",
            citation="Chisholm SA et al., The spatial proteome of the Plasmodium falciparum "
                     "schizont illuminates the composition and evolutionary trajectories of its "
                     "organelles. Nat Commun 2026;17:6192",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13369866/supplementaryFiles",
            path="datasets/post_translation/LOPIT/42218142/41467_2026_73664_MOESM5_ESM.xlsx",
            note="The second half of the spatial-proteome paper, and a different question from its "
                 "first: pN/pS and variant fraction are computed over FIELD isolates, so they answer "
                 "the field-variation slot that had nothing, while dN/dS over Laverania and over "
                 "Plasmodium orthologs measures selection since the species split. They are not "
                 "restatements of the PlasmoDB lab-strain SNP columns already shipped: pN/pS agrees "
                 "with them at rho 0.29, which is a related quantity measured on a different "
                 "population, not a copy. Registered as its own entry because the columns belong to "
                 "different slots from the localization ones and provenance is a statement about "
                 "which measurements a dataset produced.", organism=organisms.FALCIPARUM),
    Dataset("pf_mrna_dynamics", "mRNA synthesis and decay rates through the blood-stage cycle",
            "transcription", "RNAseq",
            "Transcripts made per minute, and transcripts lost per minute, at each gene's peak",
            ("transcription_rate_4tu", "mrna_decay_rate_4tu"), "4,373 / 4,420 genes",
            pmid="29985403", accession="GSE66669 / Nat Commun Supplementary Data 2",
            citation="Painter HJ, Chung NC, Sebastian A, Albert I, Storey JD, Llinas M. "
                     "Genome-wide real-time in vivo transcriptional dynamics during Plasmodium "
                     "falciparum blood-stage development. Nat Commun 2018;9:2656",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6037754/supplementaryFiles",
            path="datasets/transcription/RNAseq/29985403/41467_2018_4966_MOESM5_ESM.xlsx",
            note="4-thiouracil labelling at every one of the 48 hours, which is why this is the only "
                 "RNA-stability measurement for this organism. FLUXES, in transcripts per minute at "
                 "the gene's own peak -- NOT half-lives, and not comparable with the Toxoplasma "
                 "actinomycin columns, which are fractions remaining: an abundant transcript loses "
                 "more transcripts per minute than a scarce stable one, and the decay column tracks "
                 "abundance at rho 0.42 for exactly that reason. The paper's claim that transcription "
                 "runs in every stage reproduces (616-962 genes peak in each of the six windows), and "
                 "the timing agrees with a series this study had no part in: of the genes whose "
                 "transcription peaks in a ring window, 87-92% also peak in the shipped ring "
                 "expression column. The peak-stage labels in the deposit are NOT shipped -- they "
                 "would restate the stage expression series the table already carries.", organism=organisms.FALCIPARUM),
    Dataset("pf_hsp90_chemoproteome", "Blood-stage proteome and Hsp90 dependence",
            "translation", "proteomics",
            "Protein abundance in a DMSO control, what two Hsp90 inhibitors do to it, and the "
            "paper's chaperone-dependent call",
            ("proteome_blood_log2", "hsp90_inhibition_ga_log2fc", "hsp90_inhibition_xl_log2fc",
             "hsp90_dependent"), "3,049 proteins (53%)",
            accession="PXD079493 / bioRxiv 10.64898/2026.08.28.747854 Tables S1-S2",
            citation="Ibrasheva N et al., Chemoproteomic profiling of Plasmodium falciparum Hsp90 "
                     "inhibition reveals functional link to DNA replication pathways. bioRxiv 2026, "
                     "doi:10.64898/2026.08.28.747854 (preprint)",
            url="https://www.biorxiv.org/content/10.64898/2026.08.28.747854v1."
                "supplementary-material",
            path="datasets/translation/proteomics/pf_hsp90_2026/TableS1_media-2.xlsx",
            note="Two empty slots and one new question. The DMSO arm is the first protein abundance "
                 "in the map for the asexual blood stage -- the stage this parasite spends its life "
                 "in, confirmed from the PRIDE record rather than assumed -- and the two inhibitors "
                 "are the first abundance under stress. Chaperone dependence is the new question: "
                 "which proteins need Hsp90 to stay folded, measured with two chemically unrelated "
                 "inhibitors so the answer is the chaperone's and not one compound's -- and that "
                 "conjunction is doing real work, because the two continuous responses agree only at "
                 "rho 0.17. The paper's "
                 "131 hits reproduce EXACTLY from its own rule (down by at least 0.5 log2 at p < "
                 "0.05 under both), all 131 of them; 124 survive into the table, because seven "
                 "protein groups name more than one gene and are dropped rather than assigned to the "
                 "first. UniProt accessions are mapped to genes through the deposit's own "
                 "Spectronaut report, not an external lookup. The PRIDE description says 133 hits "
                 "where the table lists 131; the reproducible number ships and the discrepancy is "
                 "recorded. A preprint.", organism=organisms.FALCIPARUM),
    Dataset("pf_rna_dependence", "RNA-dependent proteins (R-DeeP)", "post_translation", "RDeeP",
            "Whether a protein's complex falls apart when the RNA is digested",
            ("rna_dependent", "rna_dependence_qvalue"), "3,671 proteins (64%)",
            pmid="38355719", accession="MassIVE MSV000091565 / Nat Commun Supplementary Data 1",
            citation="Hollin T et al., Proteome-wide identification of RNA-dependent proteins and "
                     "an emerging role for RNAs in Plasmodium falciparum protein complexes. "
                     "Nat Commun 2024;15:1365",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10866993/supplementaryFiles",
            path="datasets/post_translation/RDeeP/38355719/41467_2024_45519_MOESM4_ESM.xlsx",
            note="A question nothing in either table asked: not what a protein binds, but whether "
                 "RNA is holding its complex together. One lysate down a sucrose gradient twice, "
                 "with and without RNase, 25 fractions each; a protein that shifts towards the light "
                 "fractions was being held by RNA. It is NOT RNA binding -- a protein can shift "
                 "because its partner binds RNA, which is why the authors call them RNA-dependent. "
                 "The 898 significant shifters at q < 0.05 are the paper's own number, reproduced "
                 "from the deposit's q-values, and the flag is 0 rather than blank for the other "
                 "2,773 proteins the run quantified: that experiment did test them. The classes come "
                 "out the right way round -- RNA helicases enriched (28 of 61, odds 2.7, p 2e-4), the "
                 "proteasome 0 of 14 -- while ribosomal proteins are DEPLETED (23 of 137), which is "
                 "the reminder that this is not a column about binding RNA.", organism=organisms.FALCIPARUM),
    Dataset("pf_committed_proteome", "Proteome of sexually committed parasites",
            "translation", "proteomics",
            "How much more or less of each protein a committed parasite carries",
            ("committed_vs_asexual_log2fc", "committed_vs_asexual_fdr"), "1,950 proteins (34%)",
            pmid="41482054", accession="PXD059080 / MCP Table S3",
            citation="Venugopal K et al., Defining the proteome of sexually committed parasites in "
                     "Plasmodium falciparum. Mol Cell Proteomics 2026;25:101505",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12878696/supplementaryFiles",
            path="datasets/translation/proteomics/41482054/mmc4.xlsx",
            note="Commitment, not the gametocyte: the decision a cycle before the stage V proteome "
                 "already in the map, isolated by sorting on MSRP1, which this study establishes as "
                 "the marker. The combined contrast over both reporter lines and both sorting "
                 "directions ships, because the four arms are one comparison done four ways. MSRP1 "
                 "itself is +1.68 at FDR 0 and that is a positive control and nothing more -- it is "
                 "what the sort was done on. The check that means something is the paper's finding "
                 "that merozoite surface proteins separate the populations: MSP1 +0.34 at FDR 0, "
                 "MSP2 +0.67.", organism=organisms.FALCIPARUM),
    Dataset("pf_resistome", "In vitro evolution resistome and field variation", "DNA",
            "in_vitro_evolution",
            "How often a gene mutated under compound selection, and whether the paper calls it a "
            "target",
            ("resistance_selection_clones", "resistance_selection_compounds",
             "resistance_selection_variants", "resistance_target_compounds",
             "pf6_field_dnds", "pf6_field_nonsyn_snvs"),
            "735 selected / 4,941 field genes", pmid="39607932",
            accession="Science Supplementary Data 3, 5, 6",
            citation="Luth MR et al., Systematic in vitro evolution in Plasmodium falciparum "
                     "reveals key determinants of drug resistance. Science 2024;386:eadk9893",
            url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11809290/supplementaryFiles",
            path="datasets/DNA/in_vitro_evolution/39607932/SupplementaryData3_SNVs-INDELs.xlsx",
            note="724 clones, each evolved against one of 118 compounds and sequenced whole-genome; "
                 "both numbers reproduce from the deposit. Two kinds of column, and the difference "
                 "is the point. The COUNTS are of coding variants per gene and their top is AP2-G "
                 "(13 compounds) and PfEMP1, genes that mutate under prolonged culture whatever the "
                 "drug, so a count is not a claim of resistance. `resistance_target_compounds` is "
                 "the paper's own classification, restricted to the two classes its hypergeometric "
                 "test supports, and its top is the canonical set: PfATP4 and PfMDR1 at 5 compounds "
                 "each, the prodrug-activating esterase at 4, then cytochrome b, CARL, PI4K beta and "
                 "the Niemann-Pick C1-related protein at 3, with DHODH, PfCRT, the tRNA ligases and "
                 "DHFR-TS behind them. Cytochrome b is in the deposit under the pre-2010 name "
                 "`mal_mito_3` and matches no accession pattern: it is mapped on the deposit's own "
                 "description naming exactly one product in the shipped table, because dropping it "
                 "would lose the atovaquone gene and its 32 selected clones. A gene with no selected "
                 "mutation gets NO value rather than a "
                 "zero -- 118 compounds are not a test of the other 4,600 genes -- which is the "
                 "opposite of the choice made for the R-DeeP flag, where the run did quantify every "
                 "protein it reports. The Pf6 columns are field variation over 5,970 isolates, with "
                 "the deposit's -1 for 'not computable' read as missing.", organism=organisms.FALCIPARUM),
    Dataset("pf_liver_transcriptome", "Liver-stage transcription, late (day 6)", "transcription",
            "RNAseq",
            "How much each gene is transcribed in the late liver stage, in a humanised mouse",
            ("expr_pf_liver_day6",),
            "5,720 genes", pmid="41428747", accession="GSE220039",
            citation="GSE220039, Plasmodium falciparum and P. vivax liver stages in humanised mice",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE220039",
            path="datasets/transcription/RNAseq/GSE220039/"
                 "GSE220039_PfHsMmu_GRCh38_GRCm39_Pf3D7v58_raw_counts.csv.gz",
            note="Reads mapped jointly to parasite, human and mouse; only the PF3D7 rows are kept and "
                 "renormalised to the PARASITE total, because the parasite is a small minority of a "
                 "liver biopsy and a joint CPM would describe hepatocytes. ONLY DAY 6 IS SHIPPED, and "
                 "the reason is the measurement: the series holds 408 parasite reads on day 0, 27,260 "
                 "on day 2 and 71,738 on day 4, against 9,165,928 on day 6 -- across 5,720 genes that "
                 "is twelve reads a gene on day 4 and under five on day 2, so an early-day column "
                 "would be noise wearing a number. Day 6 is the late liver stage before merozoite "
                 "release, which is what the slot asks for. The P. vivax arm of the same series is not "
                 "read here: there is no shipped vivax table to put it in.", organism=organisms.FALCIPARUM),
    Dataset("pf_translation_efficiency", "Translation efficiency, asexual blood stage", "translation",
            "riboseq",
            "How much each transcript is translated, as ribosome footprints over its own mRNA",
            ("pf_ribosome_footprint_cpm",),
            "5,720 genes", pmid="41099697", accession="GSE286083",
            citation="GSE286083, ribosome profiling with matched RNA in P. falciparum trophozoites",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286083",
            path="datasets/translation/riboseq/GSE286083/GSE286083_raw_counts.txt.gz",
            note="Only the DMSO arms are used. The series also holds an i14G1-12 inhibitor arm, and a "
                 "drug-treated sample answers a different question from how well a transcript is "
                 "translated. Cycloheximide footprints, because the harringtonine arms have no matched "
                 "RNA and so cannot give a ratio. A gene with no footprints AND no mRNA is missing "
                 "rather than zero: it was not measured, not measured as untranslated. One stage only "
                 "(trophozoite), so this is not a cycle-wide efficiency.", organism=organisms.FALCIPARUM),
    # `pf_derived_translation_efficiency` was added on 2026-11-09 and REMOVED on 2026-11-10: the ratio
    # does not ship. Translation efficiency was computed twice before, from two instruments, and
    # refused twice -- it correlates NEGATIVELY with codon adaptation where the textbook expects
    # positive, and ribosome profiling reproduces that. The conditions ship; the contrast does not.
    # See tests/test_plasmodium.py::test_translation_efficiency_is_not_a_column_on_either_arm.
    Dataset("pf_dbsp_occupancy", "PfDBSP occupancy per gene", "DNA", "ChIPseq",
            "How much PfDBSP sits on each gene and its promoter, as ChIP coverage over input",
            ("dbsp_occupancy",),
            "5,318 genes", accession="GSE337518",
            citation="GSE337518, PfDBSP ChIP-seq in P. falciparum 3D7",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337518",
            path="datasets/DNA/ChIPseq/GSE337518/GSM9856928_PfDBSP_inputnormalized.bedgraph.gz",
            note="An interval track, not a peak list, so the per-gene value is input-normalised coverage "
                 "averaged over the gene and 2 kb upstream of its start on the strand it is read from; the "
                 "gene coordinates come from Ensembl Protists r63, since neither shipped table carries them "
                 "and PlasmoDB is behind a login. ONE REPLICATE: a single ChIP and a single input, so "
                 "replicate agreement cannot be checked -- unlike the AP2-HS series refused the same day, "
                 "whose replicates disagreed 25 peaks against 1,727, here there is nothing to disagree with. "
                 "A continuous occupancy and never a bound/not-bound flag, because a threshold would invent a "
                 "confidence one replicate does not support. Its target is described as a double-stranded-DNA "
                 "binding protein rather than a classical ApiAP2; Einar took the call to use it on 2026-11-09.",
            organism=organisms.FALCIPARUM),
    Dataset("pf_midgut_transcriptome", "Mosquito-midgut transcription, ookinete to oocyst", "transcription",
            "scRNAseq",
            "How much each gene is transcribed in the mosquito midgut, at four points after the blood meal",
            ("expr_midgut_36h", "expr_midgut_48h", "expr_midgut_4d", "expr_midgut_7d"),
            "5,720 genes at four timepoints", accession="GSE284537",
            citation="GSE284537, single-cell RNA of infected Anopheles midguts",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284537",
            path="datasets/transcription/scRNAseq/GSE284537/",
            note="Single-cell matrices summed over every cell, replicates added, log2(CPM + 1) per timepoint. "
                 "Only the dsGFP CONTROL arms: the series pairs each timepoint with an ecdysone-receptor "
                 "knockdown, which is a perturbation and a different question, and its Anopheles arm is not a "
                 "Plasmodium table. 36 h is the late ookinete and 48 h to 7 d the developing oocyst -- there is "
                 "NO sporozoite timepoint, so the mosquito-stage slot is filled for two stages of three. Depth "
                 "differs sharply by timepoint (371,390 summed counts at 48 h against 3,866,156 at 7 d), and a "
                 "zero is a non-detection at that depth rather than a measured absence: 4,281 of 5,720 genes "
                 "are seen at all at 36 h against 5,591 at 7 d. Einar took the call to use it on 2026-11-09 "
                 "knowing it covers part of the slot.", organism=organisms.FALCIPARUM),
    Dataset("host_immune_cell_rna", "Human immune-cell transcription (blood atlas)", "transcription",
            "RNAseq",
            "How much each gene is transcribed in a human monocyte and in a myeloid dendritic cell",
            ("monocyte_tpm", "myeloid_dc_tpm"),
            "19,135 reviewed proteins — 91.0% of the 21,020-row host space",
            citation="Human Protein Atlas blood atlas, consensus immune-cell RNA (rna_immune_cell.tsv)",
            url="https://www.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip",
            path="datasets/host/immune_cell_rna/rna_immune_cell.tsv.zip",
            note="The monocyte is the cell Toxoplasma is carried in and the one the host-transcriptome slot "
                 "asks about, and NO GTEx tissue is a monocyte -- whole blood is a mixture dominated by "
                 "neutrophil and erythroid genes, so that question could not be answered from the tissue "
                 "atlas at all. nTPM rather than TPM, because the Atlas normalises across cell types so two "
                 "columns can be compared, which is what a repertoire question does. Two of the eighteen cell "
                 "types are carried: the rest are lymphocyte subsets no slot of this map names, and eighteen "
                 "columns answering two questions is a denominator problem, not coverage.",
            organism=organisms.HUMAN),
    Dataset("host_brain_cell_rna", "Human brain-cell transcription by cell type", "transcription",
            "scRNAseq",
            "How much each gene is transcribed in a neuron, an astrocyte or a microglial cell",
            ("neuron_excitatory_ncpm", "neuron_inhibitory_ncpm", "astrocyte_ncpm", "microglia_ncpm"),
            "18,939 reviewed proteins — 90.1% of the 21,020-row host space",
            citation="Human Protein Atlas single-cell RNA (rna_single_cell_type.tsv)",
            url="https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip",
            path="datasets/host/single_cell_rna/rna_single_cell_type.tsv.zip",
            note="The bradyzoite cyst sits inside a NEURON, and the cells around it are astrocytes and "
                 "microglia. Bulk brain tissue cannot answer that: a tissue average mixes the cell the "
                 "parasite lives in with the ones reacting to it, and the question is the difference. "
                 "Excitatory and inhibitory neurons are kept apart because the Atlas measures them "
                 "separately; collapsing them would be our averaging rather than theirs. nCPM is the "
                 "Atlas's cross-cell-type normalisation, so two columns can be compared.",
            organism=organisms.HUMAN),
    Dataset("host_tissue_proteome", "Human tissue protein abundance (PaxDb)", "translation", "proteomics",
            "How abundant each protein is in a human tissue, in parts per million of the proteome",
            ("astrocyte_protein_ppm", "brain_protein_ppm", "liver_protein_ppm"),
            "9,930 to 15,108 proteins per tissue — 76.6% of the 21,020-row host space",
            citation="PaxDb v6.1 integrated datasets (https://pax-db.org)",
            url="https://pax-db.org/downloads/latest/datasets/9606/",
            path="datasets/host/paxdb/",
            note="Parts per million of the proteome, which is what makes two tissues comparable: a raw "
                 "intensity is a property of the run, a ppm is a property of the sample. The INTEGRATED sets "
                 "are used, a weighted average over the studies PaxDb holds for that tissue, rather than any "
                 "single deposit. Joined by gene SYMBOL, which is the weaker join and is why coverage is "
                 "reported per column: PaxDb identifies proteins by Ensembl PROTEIN id and no ENSP-to-gene "
                 "map is on disk, so a symbol no reviewed protein claims is dropped rather than guessed.",
            organism=organisms.HUMAN),
    Dataset("host_mouse_tissue_proteome", "Mouse tissue protein abundance (PaxDb)", "translation",
            "proteomics",
            "How abundant each protein is in mouse brain, macrophage or muscle, in parts per million",
            ("mouse_brain_protein_ppm", "bmdm_protein_ppm", "skeletal_muscle_protein_ppm"),
            "4,603 to 10,347 proteins per tissue — 68.5% of the 16,473-row host space",
            citation="PaxDb v6.1 integrated datasets (https://pax-db.org)",
            url="https://pax-db.org/downloads/latest/datasets/10090/",
            path="datasets/host/paxdb/",
            note="The three tissues a Toxoplasma question asks about in the mouse: brain, where the cyst "
                 "sits; macrophage, the cell that carries the parasite; muscle, the other tissue cysts are "
                 "found in. Same measure and same symbol join as the human sets, against the mouse index -- "
                 "a mouse protein is not a human one and the two host tables stay separate. Coverage is "
                 "reported per column because the symbol join drops what it cannot resolve. The names differ "
                 "from the human set on purpose: a host slot resolves to ONE organism, and the generator "
                 "refuses a column name two species claim.",
            organism=organisms.MOUSE),
    Dataset("host_anopheles_midgut_transcriptome",
            "Anopheles midgut transcription through a Plasmodium infection", "transcription",
            "scRNAseq",
            "How much each mosquito gene is transcribed in the midgut at four points after an "
            "infectious blood meal",
            ("anopheles_midgut_36h_cpm", "anopheles_midgut_48h_cpm", "anopheles_midgut_4d_cpm",
             "anopheles_midgut_7d_cpm"),
            "12,574 of 12,614 AGAP genes — 100.0% of the 12,574-row host space", pmid="41125888", accession="GSE284537",
            citation="GSE284537 (PMID 41125888), single-cell RNA of infected Anopheles gambiae "
                     "midguts, dual-organism with Plasmodium falciparum",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284537",
            path="datasets/transcription/scRNAseq/GSE284537/",
            note="A PSEUDOBULK OF SINGLE-CELL DATA, which is not the same thing as a bulk library: a "
                 "value is the average of a cell mixture whose composition changes between "
                 "timepoints, so a rise can be a gene transcribed harder or a cell type becoming "
                 "commoner, and the two cannot be told apart here. The only genuinely midgut series "
                 "in the archive -- 32 of 32 samples record tissue and source name as midgut, where "
                 "every bulk candidate whose title named the midgut held whole bodies or salivary "
                 "glands. Einar admitted it on 2026-11-13: the single-cell exclusion is about "
                 "pipeline fit, not about the evidence. The deposit ships RAW unfiltered Cell Ranger "
                 "matrices, so counts are summed over barcodes carrying at least 500 molecules "
                 "rather than over every droplet; cells per sample run 355 to 71,918 and the share "
                 "of molecules inside called barcodes runs 2.1 to 97.3 per cent, so the threshold "
                 "changes the answer rather than rounding it. The dsGFP CONTROL arm only, four "
                 "replicates per timepoint, counts per million within a sample then the mean of the "
                 "replicates; the dsEcR arm is an ecdysone-receptor knockdown and answers a "
                 "different question. The 4 d control arm is the weak one: three of its four "
                 "replicates call 1,153, 1,243 and 1,592 cells and hold under a fifth of their "
                 "molecules in them. Keyed on VectorBase AGAP gene ids, joined on the identifier "
                 "itself, and 40 space genes plus 1,271 deposit features do not meet -- those stay "
                 "missing rather than zero. Redistributed with its accession and paper cited, per "
                 "Einar on 2026-11-13.",
            organism=organisms.ANOPHELES),
    Dataset("host_fibroblast_proteome", "Human skin fibroblast protein abundance (PaxDb, PXD032893)",
            "translation", "proteomics",
            "How abundant each protein is in untreated human skin fibroblasts, in parts per million",
            ("fibroblast_protein_ppm",), "6,390 proteins (95.3% of the 6,703 in the source file) — 30.4% of the 21,020-row host space",
            pmid="35743299", accession="PXD032893",
            citation="Martinez-Martinez E et al., Int J Mol Sci 2022 (PMID 35743299), PRIDE PXD032893, via "
                     "PaxDb v6.1 (https://pax-db.org)",
            url="https://pax-db.org/downloads/latest/datasets/9606/9606-SKIN_FIBROBLAST-integrated.txt",
            path="datasets/host/paxdb/",
            note="PaxDb calls this set integrated, but it integrates the two VEHICLE arms (DMSO, high and low "
                 "glucose) of ONE study, so it is one deposit and not a consensus. The cells are normal human "
                 "PRIMARY SKIN fibroblasts, serum-starved (0.25% FBS) for 24 h with vehicle, not the "
                 "foreskin line (HFF) Toxoplasma is grown in: the slot asks about a human fibroblast and this "
                 "is the closest unperturbed proteome that exists, which is a judgement and not an identity. "
                 "NSAF-based, in parts per million; joined by gene symbol, so a symbol no reviewed protein "
                 "claims is dropped (the join keeps 91.3% of the abundance mass). Redistributed with its "
                 "accession and paper cited.",
            organism=organisms.HUMAN),
    Dataset("host_monocyte_proteome", "Human monocyte protein abundance (PaxDb, Kim 2014 draft map)",
            "translation", "proteomics",
            "How abundant each protein is in adult human monocytes, in parts per million",
            ("monocyte_protein_ppm",), "4,989 proteins (94.8% of the 5,265 in the source file) — 23.7% of the 21,020-row host space",
            pmid="24870542", accession="PXD000561",
            citation="Kim MS et al., A draft map of the human proteome, Nature 2014 (PMID 24870542, "
                     "doi 10.1038/nature13302), PRIDE PXD000561, via PaxDb v6.1 (https://pax-db.org)",
            url="https://pax-db.org/downloads/latest/datasets/9606/9606-Adult_Monocytes_Kim_2014_SEQUEST.txt",
            path="datasets/host/paxdb/",
            note="ONE study, spectral counting, not an integrated set: a value is a count-based estimate and "
                 "the deep tail rests on few spectra. Monocytes from healthy adult donors, not infected and "
                 "not sorted into subsets. Parts per million; joined by gene symbol, so a symbol no reviewed "
                 "protein claims is dropped (the join keeps 95.2% of the abundance mass). Redistributed with "
                 "its accession and paper cited.",
            organism=organisms.HUMAN),
    Dataset("host_bone_marrow_proteome", "Human bone marrow protein abundance (PaxDb, PXD020192)",
            "translation", "proteomics",
            "How abundant each protein is in human bone marrow, in parts per million",
            ("bone_marrow_protein_ppm",), "2,059 proteins (93.8% of the 2,195 in the source file) — 9.8% of the 21,020-row host space",
            pmid="33107741", accession="PXD020192",
            citation="Di Meo A et al., Proteomic Profiling of the Human Tissue and Biological Fluid "
                     "Proteome, J Proteome Res 2021 (PMID 33107741), PRIDE PXD020192, via PaxDb v6.1 "
                     "(https://pax-db.org)",
            url="https://pax-db.org/downloads/latest/datasets/9606/9606-PXD020192_bone_marrow.txt",
            path="datasets/host/paxdb/",
            note="ONE autopsy study, label-free, NSAF: the shallowest of the host proteomes (2,059 proteins "
                 "against 15,108 for liver) because the sample is a marrow aspirate dominated by a few "
                 "abundant proteins, one of which holds 16.7% of the whole. Whole marrow is a mixture of "
                 "erythroid, myeloid and stromal cells, so a value is not a cell type. Parts per million; "
                 "joined by gene symbol, and this join keeps only 76.7% of the abundance mass, so the "
                 "dropped symbols include abundant proteins and the shipped values do not sum to a "
                 "million. Redistributed with its accession and paper cited.",
            organism=organisms.HUMAN),
    Dataset("host_dermis_proteome", "Human dermis protein abundance (PaxDb, PXD027093)",
            "translation", "proteomics",
            "How abundant each protein is in the superficial and the deep dermis, in parts per million",
            ("dermis_superficial_protein_ppm", "dermis_deep_protein_ppm"),
            "4,437 superficial and 4,090 deep proteins (4,723 in all) — 22.5% of the 21,020-row host space",
            pmid="35817779", accession="PXD027093",
            citation="Li J et al., Spatially resolved proteomic map shows that extracellular matrix "
                     "regulates epidermal growth, Nat Commun 2022 (PMID 35817779), PXD027093, via PaxDb "
                     "v6.1 (https://pax-db.org)",
            url="https://pax-db.org/downloads/latest/datasets/9606/9606-PXD027093_deep_dermis.txt",
            path="datasets/host/paxdb/",
            note="Two layers kept apart, because the sporozoite is deposited in the dermis and the layers "
                 "differ: laser-microdissected human skin, data-independent acquisition, NSAF. The "
                 "accession is not served by PRIDE (the PRIDE API returns 404) and was confirmed from the "
                 "paper's own text through Europe PMC full-text search, where PXD027093 occurs once. The "
                 "whole-skin integrated set is NOT used: it is skin, not dermis. Parts per million; joined "
                 "by gene symbol, so a symbol no reviewed protein claims is dropped (the join keeps 82.3% "
                 "and 83.8% of the abundance mass). Redistributed with its accession and paper cited.",
            organism=organisms.HUMAN),
    Dataset("host_monocyte_surface", "Human monocyte cell-surface proteome (PXD013832)",
            "translation", "proteomics",
            "Which proteins a primary human monocyte carries at the surface, and how strongly "
            "(TMT reporter intensity)",
            ("monocyte_surface_classical_intensity",),
            "432 proteins (436 of 437 quantified rows joined, one more outside the shipped host table) — 2.1% of the 21,020-row host space",
            pmid="32165698", accession="PXD013832",
            citation="Ravenhill BJ et al., Comprehensive cell surface proteomics defines markers of "
                     "classical, intermediate and non-classical monocytes, Sci Rep 2020 (PMID 32165698), "
                     "PRIDE PXD013832",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD013832",
            path="datasets/translation/proteomics/PXD013832/",
            note="Plasma membrane profiling (surface sialic acid oxidised and biotinylated, then "
                 "streptavidin capture), TMT, FACS-sorted CLASSICAL monocytes from three blood donors; "
                 "the value is the mean reporter intensity over the three donors. The spreadsheet is "
                 "padded to 9,999 rows and 437 of them carry a classical measurement. A protein not "
                 "quantified is missing, which is UNKNOWN and not absent: the study reports no negatives. "
                 "The list includes proteins the authors flag as nuclear or intracellular carry-over, so a "
                 "value means recovered by the surface capture, not proven exposed. The intermediate and "
                 "non-classical subsets belong to a second experiment and are not shipped. Keyed by "
                 "reviewed UniProt accession with the isoform suffix removed (429 of 437), and by symbol "
                 "for 7 more. Redistributed with its accession and paper cited.",
            organism=organisms.HUMAN),
    Dataset("host_anopheles_salivary_gland_proteome",
            "Anopheles salivary gland proteome, with and without a Plasmodium berghei infection",
            "translation", "proteomics",
            "How abundant each mosquito protein is in the salivary gland (parts per million, uninfected), "
            "and how it changes 21 days after a Plasmodium berghei infection",
            ("anopheles_salivary_gland_protein_ppm", "anopheles_salivary_gland_infection_log2fc",
             "anopheles_salivary_gland_infection_padj"),
            "2,936 mosquito genes; 2,458 with an abundance, 2,366 with a contrast — 19.5% of the 12,574-row host space",
            pmid="41266344", accession="PXD057628",
            citation="Alves e Silva TL et al., High-resolution proteomics unveils salivary gland "
                     "disruption and saliva-hemolymph protein exchange in Plasmodium-infected mosquitoes, "
                     "Nat Commun 2025 (PMID 41266344, doi 10.1038/s41467-025-64837-6), PRIDE PXD057628 "
                     "(CC0)",
            url="https://www.ebi.ac.uk/pride/archive/projects/PXD057628",
            path="datasets/translation/proteomics/PXD057628/",
            note="Glands dissected 21 days after the blood meal, when sporozoites sit in them: the stage "
                 "the slot names. Mosquito: Anopheles gambiae, searched against the PEST gene set. The "
                 "parasite is Plasmodium BERGHEI ANKA (GFPcon 259cl2), not falciparum, which the "
                 "Plasmodium arm accepts by design; the same paper's saliva proteome also covers "
                 "falciparum but saliva is not the gland. Three independent infections, each a pool of 25 "
                 "gland pairs, uninfected (fed on uninfected blood) against infected; three replicates a "
                 "side, so the test is weak: the smallest adjusted p is 0.093 and NO protein passes 0.05. "
                 "Abundance is the uninfected arm only: each replicate's LFQ share of the summed LFQ of "
                 "the kept host groups, in parts per million, then the mean. The contrast is Welch's t on log2 LFQ with "
                 "Benjamini-Hochberg, needing two quantified values a side; the authors imputed missing "
                 "values and this does not, so a protein seen in one arm only has no fold change. Groups "
                 "that also hold a P. berghei protein (22) or span several genes (135) are dropped, and 15 AGAP "
                 "ids the shipped gene build does not hold. Keyed on VectorBase AGAP gene ids. Redistributed with its accession and paper cited.",
            organism=organisms.ANOPHELES),
]

_BY_KEY = {d.key: d for d in REGISTRY}
#: The registry serves several organisms and column names can occur
#: in both tables -- `stage_enriched_derived`, `mean_plddt`, the codon and literature columns -- so
#: a lookup by name alone answered for whichever organism's dataset came first. The Plasmodium stage
#: label was closed over Toxoplasma's `expr_tachy`, `expr_cyst` and `expr_sporulated`, columns that
#: table does not even have, and its own sources were left in.
def organism_of(dataset) -> str:
    """The explicitly declared organism; dataset names are not species identifiers."""
    return dataset.organism


_BY_COLUMN = {c: d for d in REGISTRY for c in d.columns}
_BY_ORGANISM_COLUMN = {(organism_of(d), c): d for d in reversed(REGISTRY) for c in d.columns}


def registry(level: str | None = None, kind: str | None = None) -> list:
    """Every dataset, optionally filtered by level or kind."""
    out = REGISTRY
    if level:
        out = [d for d in out if d.level == level]
    if kind:
        out = [d for d in out if d.kind == kind]
    return list(out)


def get(key: str) -> Dataset:
    """The dataset with this key. Raises KeyError naming the key if there is none."""
    return _BY_KEY[key]


def provenance(column: str, organism: str | None = None) -> Dataset | None:
    """Which dataset produced a given node-table column -- of `organism`'s table, when given.

    Pass the organism wherever the table is known: without it, a column name both organisms use
    resolves to whichever dataset was registered first.
    """
    if organism:
        return _BY_ORGANISM_COLUMN.get((organism, column))
    return _BY_COLUMN.get(column)


#: What a column can be, as a role in the design its depositor described.
ROLES = ("reference", "treatment", "single arm", "not stated", "not applicable")

#: Levels whose columns describe a gene rather than measure it under a condition: a domain, an
#: orthogroup, a predicted structure, a count of papers. There is no condition to state and no
#: control to compare against, so these report "not applicable" rather than a missing fact.
NO_CONDITION_LEVELS = ("reference",)
NO_CONDITION_KINDS = ("computed structure", "annotation", "domains", "orthology", "sequence",
                      "identity", "variation", "structure", "immunity", "interaction",
                      "literature", "crosslink_MS")


def design_of(column: str, organism: str | None = None) -> dict:
    """What a column measured, whether its depositor called it the reference, and which repeat.

    Returns `condition`, `role`, `repeat` and `stated`. A dataset that describes a gene rather
    than measuring it under a condition reports role "not applicable"; a measured column its
    depositor left undescribed reports "not stated". Neither is ever inferred from the design.
    """
    miss = {"dataset": None, "measure": None, "condition": None, "role": "not stated",
            "repeat": "not stated", "stated": False}
    d = provenance(column, organism)
    if d is None:
        return miss
    for col, measure, condition, role, repeat in d.design:
        if col == column:
            if role not in ROLES:
                raise ValueError(f"{d.key}: unknown role {role!r} for {col}")
            return {"dataset": d.key, "measure": measure, "condition": condition,
                    "role": role, "repeat": repeat, "stated": True}
    if d.level in NO_CONDITION_LEVELS or d.kind in NO_CONDITION_KINDS:
        return {"dataset": d.key, "measure": d.provides, "condition": None,
                "role": "not applicable", "repeat": "not applicable", "stated": True}
    return {**miss, "dataset": d.key}


def repeats_of(column: str, organism: str | None = None) -> tuple:
    """The other columns that are repeats of the same condition, as the depositor described it.

    Two repeats of one condition are one measurement observed twice. Anything that weights the
    corpus by how much independent evidence a column carries has to read this rather than count
    columns (Einar 2026-12-21).
    """
    d = provenance(column, organism)
    if d is None:
        return ()
    this = design_of(column, organism)
    if not this["stated"] or this["condition"] is None:
        return ()
    return tuple(col for col, measure, condition, _role, _rep in d.design
                 if condition == this["condition"] and measure == this["measure"]
                 and col != column)


def undescribed_designs(organism: str | None = None) -> list:
    """Every dataset that measures under a condition but has not said what its columns measured.

    The work list for the master table: Einar 2026-12-21 asked that no column reach figure 2
    without its condition and its reference arm recorded, or recorded as not stated.
    """
    out = []
    for d in REGISTRY:
        if d.level in NO_CONDITION_LEVELS or d.kind in NO_CONDITION_KINDS:
            continue
        if organism and organism_of(d) != organism:
            continue
        missing = tuple(c for c in d.columns if not any(c == x[0] for x in d.design))
        if missing:
            out.append((d.key, len(missing), missing))
    return sorted(out, key=lambda r: -r[1])


def derived_sources(column: str, organism: str | None = None) -> tuple:
    """The node columns a derived column was computed from, as DECLARED by whoever derived it.

    Declaration is needed in addition to measurement, not instead of it. Measured association is
    pairwise, and a label computed as the argmax of three columns is a JOINT function of them: each
    source individually explains only about 0.6 of it, under any sensible exclusion threshold, so a
    pairwise measure cannot see the derivation however good the statistic is. Measurement catches the
    undeclared leak -- a renamed copy -- and declaration catches the joint one. Neither alone is enough,
    and this project has already been burnt by trusting one of them.
    """
    candidates = [d for d in REGISTRY if column in d.columns and d.derived_from]
    if organism:
        candidates = [d for d in candidates if organism_of(d) == organism]
    return tuple(candidates[0].derived_from) if candidates else ()


def derived_dependents(columns, organism: str | None = None) -> tuple:
    """Transitive derived outputs that depend on any supplied column.

    Leakage travels both directions in the dependency graph: holding out a derived target removes its
    raw inputs, while holding out a raw measurement must also remove every summary or label computed
    from it.  The registry is small, so an explicit fixed-point walk is clearer than a cached graph.
    """
    seen = set(columns if not isinstance(columns, str) else (columns,))
    changed = True
    while changed:
        changed = False
        for dataset in REGISTRY:
            if organism and organism_of(dataset) != organism:
                continue
            if dataset.derived_from and set(dataset.derived_from) & seen:
                new = set(dataset.columns) - seen
                if new:
                    seen.update(new)
                    changed = True
    return tuple(sorted(seen - set(columns if not isinstance(columns, str) else (columns,))))


def unresolved() -> list:
    """Entries whose originating publication is not recorded. Confirm before citing."""
    return [d for d in REGISTRY if d.citation is None]


def downloadable() -> list:
    """Entries with a direct download URL, in the order the notebook should fetch them."""
    return [d for d in REGISTRY if d.url]


def as_table() -> "object":
    """The registry as a DataFrame, for the methods table and the application's provenance view."""
    import pandas as pd
    return pd.DataFrame([asdict(d) for d in REGISTRY])


# --------------------------------------------------------------------------- locating and fetching
def local_path(key: str) -> str | None:
    """Where this dataset's file is on THIS machine, or None if it is not here.

    The registry's `path` is recorded relative to the dataset root, which differs between a clone, the
    historical layout and a download cache -- so it is resolved through paths.find rather than opened
    directly. Opening it directly is what made the build work on exactly one machine.
    """
    from . import paths
    d = get(key)
    if not d.path:
        return None
    rel = d.path[len("datasets/"):] if d.path.startswith("datasets/") else d.path
    if d.path.startswith("parascape/data/"):        # part of the committed cache, not a raw input
        p = paths.cache_file(d.path[len("parascape/data/"):])
        return p if __import__("os").path.exists(p) else None
    return paths.find(rel)


# A URL that names a file can be fetched. A URL that names a landing page cannot -- GEO's acc.cgi and
# ProteomeXchange's GetDataset return HTML describing the data, and saving that HTML as though it were
# the dataset is the kind of failure that stays invisible until something tries to parse it.
_PAGE_HOSTS = ("ncbi.nlm.nih.gov/geo/query", "proteomecentral", "toxodb.org/toxo/service")
_FILE_SUFFIXES = (".xlsx", ".xls", ".csv", ".tsv", ".txt", ".zip", ".gz", ".docx", ".pdf")


def fetchable(key: str) -> tuple:
    """(can_fetch, how). Says which of the three situations a dataset is in, rather than guessing."""
    d = get(key)
    if not d.url:
        return False, "no download URL recorded"
    if d.url.startswith((TOXODB, PLASMODB)):
        # A POST with a JSON body, so the URL alone looks like a landing page while the data is
        # entirely fetchable -- fetch_names has done it all along. It now needs an API key: VEuPathDB
        # closed these reports to anonymous use in August 2026, and a guest session is not enough.
        # Saying "yes, with a key you do not have" would be the same overstatement the old
        # "unfetchable" was, one direction over.
        from . import fetch_names
        site = "toxodb" if d.url.startswith(TOXODB) else "plasmodb"
        if not fetch_names.api_key():
            return False, f"needs a VEuPathDB API key ({fetch_names.API_KEY_ENV})"
        return True, site
    if d.accession and d.accession.startswith("GSE"):
        return True, "geo"                       # the FTP supplementary listing, not the landing page
    if any(h in d.url for h in _PAGE_HOSTS):
        return False, "URL is a landing page, not a file"
    if d.url.lower().endswith(_FILE_SUFFIXES) or "MediaObjects" in d.url or "type=supplementary" in d.url:
        return True, "direct"
    return False, "URL is not recognizably a file"


def ensure(key: str, log=print) -> str | None:
    """Return a local path for this dataset, downloading it if it is absent and can be fetched.

    Returns None rather than raising when the data genuinely cannot be obtained automatically. Several
    of these datasets exist only inside a paper's supplementary section and one exists only as raw
    instrument files; pretending otherwise would produce a path to something that is not the dataset.
    """
    from . import paths, sources

    p = local_path(key)
    if p:
        return p

    d = get(key)
    ok, how = fetchable(key)
    if not ok:
        log(f"{key}: cannot fetch automatically -- {how}")
        return None

    dest = os.path.join(paths.dataset_root(create=True), "_downloads", key)
    os.makedirs(dest, exist_ok=True)
    if how == "geo":
        got = (sources.geo_sample_files(d.accession, dest, d.geo_file_suffix, log=log)
               if d.geo_file_suffix else sources.geo_supplementary(d.accession, dest, log=log))
        return got[0] if got else None

    if how in ("toxodb", "plasmodb"):
        from . import fetch_names
        organism, url = (("Toxoplasma gondii ME49", fetch_names.URL) if how == "toxodb"
                         else ("Plasmodium falciparum 3D7", fetch_names.PLASMODB_URL))
        out = os.path.join(dest, os.path.basename(d.path or f"{key}.tsv"))
        try:
            fetch_names.write(fetch_names.fetch(organism,
                                                ["primary_key", "gene_name", "gene_previous_ids",
                                                 "gene_product"], url), out)
        except Exception as e:                    # noqa: BLE001 -- any transport failure is the same
            log(f"{key}: ToxoDB request failed ({e})")
            return None
        record_checksum(key, out)
        return out

    name = d.url.rsplit("/", 1)[-1].split("?")[0] or f"{key}.dat"
    out = os.path.join(dest, name)
    if not os.path.exists(out):
        try:
            data = sources._get(d.url)
        except Exception as e:                    # noqa: BLE001 -- any transport failure is the same answer
            log(f"{key}: download failed ({e})")
            return None
        # An HTML error page is a successful HTTP response, so size alone does not prove a file arrived.
        if data[:15].lstrip().lower().startswith(b"<!doctype html") or data[:6].lower() == b"<html>":
            log(f"{key}: server returned a web page, not a file")
            return None
        with open(out, "wb") as fh:
            fh.write(data)
        # Pinned only now, after the content has been accepted as a file rather than as an HTML error
        # page -- otherwise the first bad download becomes the truth every good one is measured against.
        record_checksum(key, out)
        log(f"{key}: fetched {len(data)/1e6:.1f} MB -> {out}")
    else:
        verify_checksum(key, out, log=log)
    return out


def missing() -> list:
    """Registry entries whose data is not on this machine. The honest first-run report."""
    return [d.key for d in REGISTRY if d.path and not local_path(d.key)]


# --------------------------------------------------------------------------- checksums
# Recorded on first fetch and checked on every one after. A publisher reissuing a supplement under the
# same URL is the failure this exists for: the file changes, the build re-runs, every number moves a
# little, and nothing anywhere says why.
#
# The checksum is recorded AFTER the content has been accepted as a file rather than as an HTML error
# page, because otherwise the first bad download becomes the pinned truth and every good one after it
# is reported as the corruption.
CHECKSUMS = "checksums.json"


def _checksum_path(paths_mod) -> str:
    return os.path.join(paths_mod.dataset_root(create=True), CHECKSUMS)


def digest(path: str) -> str:
    """SHA-256 of a file, streamed -- some of these are gigabytes."""
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def recorded_checksums() -> dict:
    """The SHA-256 recorded for each downloaded file, so a reissued supplement is caught."""
    from . import paths
    p = _checksum_path(paths)
    if not os.path.exists(p):
        return {}
    try:
        with open(p) as fh:
            return json.load(fh)
    except (ValueError, OSError):
        return {}


def record_checksum(key: str, path: str) -> str:
    """Pin what was fetched. Returns the digest."""
    from . import paths
    d = digest(path)
    store = recorded_checksums()
    store[key] = {"sha256": d, "bytes": os.path.getsize(path),
                  "file": os.path.basename(path)}
    with open(_checksum_path(paths), "w") as fh:
        json.dump(store, fh, indent=1, sort_keys=True)
    return d


def verify_checksum(key: str, path: str, log=print) -> bool:
    """True when the file matches what was pinned, or when nothing was pinned yet.

    An unpinned file is not a failure -- most of this tree arrived before checksums existed -- so the
    honest answer for it is "no claim", and the digest is recorded so the NEXT fetch has something to
    check against.
    """
    store = recorded_checksums()
    if key not in store:
        record_checksum(key, path)
        return True
    want = store[key]["sha256"]
    got = digest(path)
    if got == want:
        return True
    log(f"{key}: CHECKSUM MISMATCH -- the file on disk is not the one that was pinned.\n"
        f"  pinned {want[:16]}...  now {got[:16]}...\n"
        f"  A publisher reissuing a supplement under the same URL looks exactly like this. Delete "
        f"{path} to re-fetch, or re-pin deliberately with record_checksum().")
    return False


# --------------------------------------------------------------------------- documentation
LEVEL_ORDER = ("DNA", "transcription", "translation", "post_translation", "reference")
LEVEL_TITLE = {
    "DNA": "DNA — genetic perturbation and DNA-level readouts",
    "transcription": "Transcription — RNA abundance",
    "translation": "Translation — protein abundance",
    "post_translation": "Post-translation — properties of the folded protein",
    "reference": "Reference — not a study result",
}


def _reference(d: "Dataset") -> str:
    """What a reader needs to judge the data: the publication, not the file path.

    A path is an implementation detail that changes with the layout; a PMID does not. Where neither a
    citation nor an accession is recorded, that is stated rather than left blank -- `unresolved()`
    exists so those cannot reach a manuscript unchecked, and a blank cell would hide them.
    """
    bits = []
    if d.citation:
        bits.append(d.citation)
    if d.pmid:
        bits.append(f"PMID [{d.pmid}](https://pubmed.ncbi.nlm.nih.gov/{d.pmid}/)")
    if d.accession:
        accession = re.sub(r"\bGSE\d+\b", lambda m:
                           f"[{m[0]}](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={m[0]})",
                           d.accession)
        accession = re.sub(r"\bPXD\d+\b", lambda m:
                           f"[{m[0]}](https://www.ebi.ac.uk/pride/archive/projects/{m[0]})",
                           accession)
        bits.append(accession)
    return "; ".join(bits) if bits else "*citation not yet confirmed*"


def _catalogue_source(d: "Dataset") -> str:
    """Link the registered download, publication, or inputs of a computed layer.

    Shared column names such as mean_plddt occur in both organisms. Resolve those
    against the registry's organism namespaces before linking a derived input.
    """
    if d.url:
        return f"[Source data]({d.url})"
    if d.pmid:
        return f"[Source publication](https://pubmed.ncbi.nlm.nih.gov/{d.pmid}/)"
    sources = []
    for column in d.derived_from:
        candidates = [source for source in REGISTRY if column in source.columns and source != d]
        if len(candidates) > 1:
            is_pf = d.key.startswith(("pf_", "plasmodb_pf"))
            candidates = [source for source in candidates
                          if source.key.startswith(("pf_", "plasmodb_pf")) == is_pf]
        for source in candidates:
            link = f"[{source.name}](#dataset-{source.key})"
            if link not in sources:
                sources.append(link)
    if sources:
        return "Computed from " + "; ".join(sources)
    return "Source link not yet recorded"


def readme_table() -> str:
    """The linked dataset catalogue, generated as Markdown from this registry.

    Generated rather than written by hand because a hand-written table drifts the moment a dataset is
    added, and a README that misstates which data is inside is worse than one that omits it. A test
    asserts the committed README matches what this produces.
    """
    lines = []
    for level in LEVEL_ORDER:
        entries = [d for d in REGISTRY if d.level == level]
        if not entries:
            continue
        lines.append(f"### {LEVEL_TITLE[level]}")
        lines.append("")
        lines.append("| Dataset | Type of data | Coverage | Reference | Source |")
        lines.append("|---|---|---|---|---|")
        for d in sorted(entries, key=lambda x: x.name):
            lines.append(f'| <a id="dataset-{d.key}"></a>{d.name} | {d.provides} | '
                         f"{d.coverage or '—'} | {_reference(d)} | {_catalogue_source(d)} |")
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"
