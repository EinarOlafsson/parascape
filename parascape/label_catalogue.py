"""The label catalogue: every label the Infer benchmark scores, where it comes from and how it was made.

Einar, 2026-11-25: every label carries metadata saying where its column comes from, how it was
treated and generated, and what classes it contains; and a label NAME says what kind of evidence
it is when that is not obvious (observed in Toxoplasma, or copied from another organism).

`ENTRIES` is written by hand, once per label: the evidence type, the source datasets (resolved
through `parascape.datasets`, so citations are never typed twice), the steps that turn the source
into the label, and what the benchmark leaves out of the features to avoid circularity.
`catalogue(L, exclusions)` adds what can only be measured on the data: genes labelled, the classes
and their sizes, the columns actually left out. Every benchmark run writes it next to its results.

Evidence types (internal provenance; the user-facing CATEGORY is below -- experimental / orthology /
computational, item 139):

- **observed** - measured in Toxoplasma (an experiment, or a curator reading one);
- **copied by orthology** - measured in another organism and carried over through orthologs: a
  claim about the ortholog, not about the Toxoplasma protein; never mixed with observed labels;
- **read from papers** - experimental findings read from Toxoplasma papers by the literature run;
- **read from papers, another species** - the same reading, but the experiment was done on another
  species' orthologue of the gene, or (Toxoplasma) in another strain than the reference ME49; its
  label is `compartment (papers, another strain or species)`. Einar, 2026-12-10: "you can treat cross species and cross strain
  labels as a type of orthology", so these are a provenance group of their own: the finding is
  trusted as a finding, and is still a claim about the orthologue. Mixing it with the direct
  readings would let one species' biology be scored as another's, which is the whole point of
  carrying the context (item 134).
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

from . import plasmogem_labels as PG

OBSERVED = "observed"
COPIED = "copied by orthology"
PAPERS = "read from papers"
ORTHOLOGY_PAPERS = "read from papers, another species"
COMPUTED = "predicted from sequence or structure"
EVIDENCE = (OBSERVED, COPIED, PAPERS, ORTHOLOGY_PAPERS, COMPUTED)

#: The evidence CATEGORY a user sees (Einar 2026-12-12, item 139): "direct" is called "experimental", papers are
#: merged into experimental, and labels predicted from sequence or structure are "computational". `evidence`
#: above stays the internal provenance, so circularity checks and item-134 contexts still know a label came from
#: papers. Full tables of the item-139 label types: `parascape.label_types`.
CATEGORY = {OBSERVED: "experimental", PAPERS: "experimental", COPIED: "orthology", ORTHOLOGY_PAPERS: "orthology",
            COMPUTED: "computational"}


def category(evidence: str) -> str:
    """The user-facing evidence category of an internal evidence type."""
    return CATEGORY[evidence]


def source_datasets(name: str) -> tuple:
    """Registry keys (or EXTRA_SOURCES keys) of every dataset a label is derived from; () for an unknown label.
    `infer_benchmark.exclusions` drops every feature column these datasets produce (item 139)."""
    e = ENTRIES.get(name)
    return tuple(e["sources"]) if e else ()

ENTRIES: dict = {
    "effect on host": dict(
        evidence=OBSERVED, sources=("pvm_proximity", "hosttx_effectors", "organelle_surface_turboid"),
        column="information map trait `host_facing`",
        made=("`host_facing` of the information map (a protein, or part of it, found beyond the parasite "
              "plasma membrane): yes for genes with that evidence, 'other' for every other gene "
              "(positive-unlabelled). The first version used hyperLOPIT internal markers as negatives and "
              "copied the niche (Cramer V 0.99), so it was dropped."),
        left_out=("the trait's own assays (PVM proximity, host-transcription effectors, organelle-surface "
                  "proximity); none of their columns is in any view, so nothing has to be dropped")),
    "enzymatic function (EC class)": dict(
        evidence=OBSERVED, sources=("toxodb_ec_numbers",), column="ec_number",
        made=("First digit of the ToxoDB EC number (1 oxidoreductase ... 7 translocase). ToxoDB EC numbers "
              "mix curated and sequence-based assignments; the evidence code is not in the column."),
        left_out="ec_number"),
    "hyperLOPIT niche": dict(
        evidence=OBSERVED, sources=("lopit_tgon",), column="information map trait `compartment_hyperlopit`",
        made="Curated hyperLOPIT marker niche of Barylyuk 2020; non-markers unlabelled.",
        left_out="the whole place view and every lopit column"),
    "phenotype score, fibroblasts": dict(
        evidence=OBSERVED, sources=("crispr_invitro",), column="fit_invitro_hff",
        made="Fitness score of the genome-wide CRISPR screen in human foreskin fibroblasts (continuous).",
        left_out="fit_invitro_hff; NOTE the other fibroblast screens stay in, so this is close to a "
                 "repeat measurement, not an inference"),
    "phenotype score, IFN-gamma macrophages": dict(
        evidence=OBSERVED, sources=("crispr_macrophage",), column="fit_ifng",
        made="Wang 2020 IFN-gamma macrophage screen; sign flipped so negative = loss costs growth.",
        left_out="every column of the same screen"),
    "phenotype score, in vivo (brain)": dict(
        evidence=OBSERVED, sources=("crispr_invivo_composite",), column="fit_invivo_brain",
        made="Giuliano 2024 in vivo composite score, brain (continuous).",
        left_out="every column of the same screen"),
    "cell-cycle phase": dict(
        evidence=OBSERVED, sources=("xue_singlecell",), column="cellcycle_phase",
        made="Peak cell-cycle phase from the single-parasite atlas of Xue 2020.",
        left_out="every cellcycle column"),
    "nutrient dependence (glucose)": dict(
        evidence=OBSERVED, sources=("crispr_glucose_limitation",), column="fit_glucose_dependence",
        made="Fitness without glucose relative to complete medium (continuous).",
        left_out="every column of the same screen"),
    "imaging phenotype": dict(
        evidence=OBSERVED, sources=("splitcas9_imaging_screen",), column="screen_any_phenotype",
        made=("Any visible defect (replication, apicoplast, F-actin or egress) in the arrayed splitCas9 "
              "imaging screen, scored by eye; 320 genes screened, 99 with a defect; unscreened genes "
              "unlabelled, not 'normal'."),
        left_out="screen_any_phenotype"),
    "KEGG pathway (copied by orthology)": dict(
        evidence=COPIED, sources=("kegg_tgo",), column="parascape/data/interaction_labels/kegg_pathway_label.tsv",
        made=("KEGG T. gondii ME49 (tgo) gene-pathway links, NCBI gene ids mapped to TGME49 through NCBI E-utilities "
              "(857 of 881 genes); global and overview maps (tgo011xx/012xx) left out; each gene takes its most "
              "specific pathway with >= 10 genes (763 genes, 35 pathways). KEGG Human Diseases and Organismal Systems "
              "maps (`kegg_is_host_map`; here only Toxoplasmosis tgo05145, 51 genes) are host or human biology, not "
              "parasite pathways: their genes are unlabelled (Einar via coordinator, 2026-12-12, item 137)."),
        left_out="nothing (no feature is built from KEGG)"),
    "hyperLOPIT niche (copied by orthology)": dict(
        evidence=COPIED, sources=("ortholopit",), column="ortholopit_label",
        made="The hyperLOPIT niche of the gene's orthologs in other apicomplexan hyperLOPIT maps (localization.py).",
        left_out="the whole place view and every lopit column"),
    "compartment (papers)": dict(
        evidence=PAPERS, sources=("literature_affinage",), column="lit_compartment",
        made=("Compartment found experimentally in single-gene papers (place findings only); genes with "
              "several compartments are unlabelled; classes under 10 genes dropped."),
        left_out="the whole place view and every lopit column"),
    "compartment (papers, another strain or species)": dict(
        evidence=ORTHOLOGY_PAPERS, sources=("literature_affinage", "literature_affinage_pf"),
        column="lit_compartment where lit_evidence_type == 'orthology'",
        made=("The same reading as `compartment (papers)`, for the genes whose only place finding was "
              "measured on another Plasmodium or Toxoplasma orthologue, or, on the Toxoplasma arm, in "
              "another strain than the reference ME49 (Einar, 2026-12-11: cross-strain is orthology, "
              "weighted 0.95 for type II and 0.9 for other lineages) -- `evidence_type` of "
              "`literature_findings.parquet`, strain read from the paper's deposits or Methods. Its own "
              "group, never pooled with the direct labels, so the provenance is recorded rather than "
              "quietly folded in."),
        left_out="the whole place view and every lopit column"),
    "host-facing (papers)": dict(
        evidence=PAPERS, sources=("literature_affinage",), column="lit_host_facing",
        made=("Host-facing by a paper finding (72 genes); 'not host-facing' only for genes some paper "
              "studied (679). KNOWN DEFECT (Einar, 2026-12-03): the negative class is the ABSENCE of a "
              "reported finding, not evidence that the protein stays inside the parasite, so it holds "
              "unrecognised positives and the calls reach a median calibrated chance of being right of "
              "0.57 against 0.92-0.97 for every other label. Rebuilt in "
              "`parascape.host_facing_label`; use the entries below instead."),
        left_out="nothing (no feature is read from papers)"),
    "host-facing (evidence-backed negatives)": dict(
        evidence=OBSERVED, sources=("literature_affinage", "lopit_tgon", "pvm_proximity"),
        column="parascape.host_facing_label.label(..., 'union')",
        made=("`host_facing_label.DEFINITION`: a protein, or a cleaved part of it, found beyond the "
              "parasite plasma membrane facing the host. Positive (81): Einar's 2026-11-04 review of 140 "
              "published claims, experimental GO host-cell components, published host-protein "
              "interactions, and the literature run's host-facing findings. Negative (520): the same "
              "review's rejected dense granule and PV proteins, the curated gold negatives, and Barylyuk "
              "2020 hyperLOPIT markers of niches inside the parasite or resident in the secretory route "
              "(`host_facing_label.NICHE_VERDICT`). Markers of dense granules, rhoptries, micronemes, the "
              "apical complex, endomembrane vesicles and the plasma membrane are NOT negatives."),
        left_out=("the whole place view and every lopit column (most negatives come from a hyperLOPIT "
                  "marker), PVM proximity labelling, the host-transcription effector screen, "
                  "organelle-surface proximity labelling, n_host_targets and n_proximity_partners")),
    "host-facing (secretory route only)": dict(
        evidence=OBSERVED, sources=("literature_affinage", "pvm_proximity"),
        column="parascape.host_facing_label.label(..., 'secretory')",
        made=("The same positives (81) against the curated and gold negatives ALONE (43): proteins of the "
              "secretory route whose published localisation stops at the parasite surface, in the vacuole "
              "or in its membrane. No hyperLOPIT marker is used, so the label does not restate the niche "
              "and the question it asks is the biological one: among proteins that are secreted at all, "
              "which reach the host?"),
        left_out=("PVM proximity labelling, the host-transcription effector screen, organelle-surface "
                  "proximity labelling, n_host_targets and n_proximity_partners")),
    "interaction module (STRING, measured in Toxoplasma)": dict(
        evidence=OBSERVED, sources=("string_tgon_measured",), column="node column (interaction_labels.COLUMNS)",
        made=("STRING v12.0 T. gondii VEG pairs with Toxoplasma's own experimental or curated-database "
              "evidence (channels `experiments`, `database`; nothing transferred), joined to ME49 by locus "
              "number; Louvain communities (resolution 1, seed 0); communities under 10 genes dropped; "
              "named by their best-connected gene."),
        left_out="nothing (no feature is built from STRING)"),
    "interaction module (STRING, copied by orthology)": dict(
        evidence=COPIED, sources=("string_tgon_transferred",), column="node column (interaction_labels.COLUMNS)",
        made=("STRING v12.0 T. gondii VEG pairs whose `experiments_transferred` or `database_transferred` "
              "score is at least 700, i.e. evidence measured in other organisms; co-expression and text "
              "mining NOT used (co-expression is circular with the transcript view). Louvain communities "
              "as above."),
        left_out="nothing; families (orthogroups) keep paralogs in one fold"),
    "complex (CORUM human, copied by orthology)": dict(
        evidence=COPIED, sources=("corum_human_by_orthology",), column="node column (interaction_labels.COLUMNS)",
        made=("CORUM human complexes; subunit UniProt -> Ensembl gene (HGNC) -> OrthoMCL 6.21 orthogroup -> "
              "Toxoplasma genes of that orthogroup (orthogroups with more than 3 Toxoplasma genes not used); "
              "a complex needs 2 mapped orthogroups; each gene takes the most specific complex that keeps "
              "10 Toxoplasma genes. Overlapping CORUM entries (spliceosome A/B/C) stay separate classes."),
        left_out="nothing; families (orthogroups) keep paralogs in one fold"),
    "Process, by evidence (GO)": dict(
        evidence=OBSERVED, sources=("toxodb_go", "goa_quickgo", "go_ontology"),
        column="site_labels/go_process_evidence.parquet (long table go_process_evidence_long.parquet)",
        made=("Gene Ontology biological-process annotations of ME49 genes (ToxoDB GOTerms snapshot 2026-12-02; "
              "UniProt-GOA via QuickGO, ME49 entries plus the non-IEA rows of other T. gondii strain entries mapped "
              "to TGME49) with an EXPERIMENTAL code (EXP IDA IPI IMP IGI IEP HTP HDA HMP HGI HEP); each of ~50 "
              "curated processes (parascape/process_labels.py PROCESS_TERMS) is GO terms plus all descendants "
              "(is_a, part_of). One value per gene for colouring: its least common process in this label."),
        left_out="nothing (GO annotations are not features)"),
    "Process, copied by orthology or predicted (GO)": dict(
        evidence=COPIED, sources=("toxodb_go", "goa_quickgo", "go_ontology"),
        column="site_labels/go_process_orthology.parquet (long table go_process_orthology_long.parquet)",
        made=("The same GO sources and processes as 'Process, by evidence (GO)', but only gene-process pairs "
              "supported by similarity, phylogenetic or electronic codes (ISS ISO ISA ISM IGC IBA IBD IKR IRD RCA "
              "IEA: InterPro2GO, PANTHER TreeGrafter, UniProt keyword/rule transfers) and WITHOUT experimental "
              "support for the same pair, so no pair is in both labels. A claim about the family, not an "
              "experiment on the Toxoplasma protein."),
        left_out="nothing (GO annotations are not features)"),
}

# The PlasmoGEM life-cycle labels (item 138, 2026-12-12). Eight steps of one resource, built by one
# rule, so they are written as one loop rather than eight hand-copied blocks that could drift apart:
# what differs between them is the step, the dataset it was measured in and the classes it can hold.
# Every one is COPIED BY ORTHOLOGY -- the phenotype was measured in *P. berghei*, and on a Toxoplasma
# or a falciparum gene it is a claim about the orthologue (`parascape.plasmogem_labels`).
for _step in PG.STEPS:
    ENTRIES[PG.label_name(_step.key)] = dict(
        evidence=COPIED, sources=(_step.dataset,),
        column=f"parascape/data/plasmogem_labels/plasmogem_lifecycle_labels.parquet "
               f"(step {_step.key!r}) -> pgem_label_{_step.key}",
        made=(f"PlasmoGEM barcoded knockout phenotype of {_step.measures}, carried onto the gene from its "
              "ONE-TO-ONE P. berghei orthologue (OrthoMCL 6.21 orthogroups; a group with paralogues on "
              "either side names no single orthologue and transfers nothing). Classes: `essential` (the "
              "knockout cannot be made, or the step is lost), `dispensable` (lost at no measured cost) and, "
              "for the blood stage alone, `slow` (the only step that measures a growth rate). The screen "
              "declining to answer -- 'Insufficient data', 'No power', 'No data' -- is left UNLABELLED, "
              "never read as 'not reduced'. Distance class and weight of the transfer are recorded on every "
              "row (rodent-infecting Plasmodium 0.4 onto P. falciparum, outside Plasmodium 0.2 onto "
              "T. gondii; item 134) and applied nowhere."),
        left_out=("nothing in this organism is built from PlasmoGEM; for P. falciparum the eight PlasmoGEM "
                  "conditions of the fitness matrix (`fitness_inference.PB_CONDITIONS`) are the same "
                  "measurement and must be left out"))
del _step

# Sources that are not datasets of the node table are described here (KEGG, orthoLOPIT, the GO files; STRING and CORUM
# joined the dataset registry for release 0.0.14.0).
EXTRA_SOURCES: dict = {
    "kegg_tgo": dict(name="KEGG PATHWAY, Toxoplasma gondii ME49 (tgo)", citation="Kanehisa M et al. Nucleic Acids Res "
                     "2023;51:D587-D592", pmid="36300620", url="https://rest.kegg.jp/link/pathway/tgo"),
    "toxodb_go": dict(name="ToxoDB GO terms (GOTerms table, Toxoplasma gondii ME49; snapshot 2026-12-02)",
                      citation="Alvarez-Jarreta J et al. Nucleic Acids Res 2024;52:D808-D816", pmid="37953350",
                      url="https://toxodb.org/toxo/service"),
    "goa_quickgo": dict(name="UniProt-GOA annotations via QuickGO (T. gondii taxa 508771, 5811, 507601, 432359, 383379)",
                        citation="Huntley RP et al. Nucleic Acids Res 2015;43:D1057-D1063", pmid="25378336",
                        url="https://www.ebi.ac.uk/QuickGO/annotations?taxonId=508771&taxonUsage=exact"),
    "go_ontology": dict(name="Gene Ontology (go-basic.obo, release 2026-07-26)",
                        citation="The Gene Ontology Consortium. Genetics 2023;224:iyad031", pmid="36866529",
                        url="http://purl.obolibrary.org/obo/go/go-basic.obo"),
    "ortholopit": dict(name="hyperLOPIT niches transferred from orthologs (ParaScape localization.py)",
                       citation="", pmid="", url=""),
}


#: KEGG map-number ranges of the Human Diseases (05xxx, drug development 07xxx) and Organismal Systems
#: (immune, endocrine, circulatory, digestive, excretory, nervous, sensory, development, aging, environmental
#: adaptation) branches: host or human biology, never a parasite pathway label.
KEGG_HOST_RANGES = ((5000, 5999), (7000, 7999), (4210, 4213), (4260, 4272), (4360, 4382), (4610, 4672),
                    (4710, 4714), (4720, 4750), (4910, 4980))


def kegg_is_host_map(label: str) -> bool:
    """True for a KEGG pathway label ("Name (tgo05145)") of the Human Diseases or Organismal Systems branch."""
    import re
    m = re.search(r"\((?:tgo|map|ko)(\d{5})\)\s*$", str(label))
    if not m:
        return False
    n = int(m.group(1))
    return any(lo <= n <= hi for lo, hi in KEGG_HOST_RANGES)


def source_record(key: str) -> dict:
    """Name, citation, PubMed id and URL of one source, from the dataset registry or EXTRA_SOURCES."""
    if key in EXTRA_SOURCES:
        return {"key": key, **EXTRA_SOURCES[key]}
    from parascape import datasets
    try:
        d = datasets.get(key)
    except Exception:  # noqa: BLE001 - an unknown key is reported, not fatal
        return {"key": key, "name": "UNKNOWN SOURCE", "citation": "", "pmid": "", "url": ""}
    return {"key": key, "name": d.name, "citation": d.citation or "", "pmid": d.pmid or "", "url": d.url or ""}


def catalogue(L: dict, excluded: dict | None = None) -> pd.DataFrame:
    """One row per label: its metadata plus what is measured on the data (genes, classes, exclusions).

    `L` is the benchmark label dict (name -> (values, kind, target columns)); `excluded` maps a label
    to the feature columns actually left out for it. A label without an entry raises: a label nobody
    has described must not reach a result.
    """
    rows = []
    for name, (y, kind, _t) in L.items():
        if name not in ENTRIES:
            raise KeyError(f"label {name!r} has no catalogue entry in parascape/label_catalogue.py")
        e = ENTRIES[name]
        srcs = [source_record(k) for k in e["sources"]]
        lab = pd.notna(y)
        if kind == "continuous":
            v = np.asarray(y, float)[lab]
            classes = f"continuous: median {np.median(v):.3g}, range {v.min():.3g} to {v.max():.3g}" if len(v) else ""
        else:
            counts = pd.Series(np.asarray(y, object)[lab]).value_counts()
            classes = "; ".join(f"{c} ({n})" for c, n in counts.items())
        ex = sorted(excluded.get(name, [])) if excluded else []
        rows.append({"label": name, "evidence": e["evidence"], "evidence_category": category(e["evidence"]),
                     "kind": kind, "source_datasets": ", ".join(e["sources"]),
                     "genes_labelled": int(lab.sum()), "genes_unlabelled": int((~lab).sum()), "classes": classes,
                     "source_column": e["column"], "how_made": e["made"],
                     "left_out_rule": e["left_out"], "left_out_columns": len(ex),
                     "left_out_list": ", ".join(ex),
                     "sources": "; ".join(f"{s['name']} ({s['citation'] or 'citation to confirm'}"
                                          f"{', PMID ' + s['pmid'] if s['pmid'] else ''})" for s in srcs),
                     "source_urls": " ".join(s["url"] for s in srcs if s["url"])})
    return pd.DataFrame(rows)


def write(L: dict, out_dir: str, excluded: dict | None = None) -> pd.DataFrame:
    """Write `label_catalogue.tsv` and `.json` into a run folder and return the table."""
    t = catalogue(L, excluded)
    t.to_csv(os.path.join(out_dir, "label_catalogue.tsv"), sep="\t", index=False)
    json.dump(t.to_dict("records"), open(os.path.join(out_dir, "label_catalogue.json"), "w"), indent=1)
    return t
