#!/usr/bin/env python3
"""Experimental findings read from single-gene papers (rodent malaria)

Per gene: the compartment shown by experiment, whether it is shown to act on the host, and how many papers report location, phenotype, activity, partners, complexes and structure

    level / kind : reference / literature
    provides     : lit_compartment, lit_host_facing, lit_n_papers, lit_n_localisation, lit_n_phenotype, lit_n_activity, lit_n_partner, lit_n_complex, lit_n_host_facing, lit_n_structure, lit_evidence_type, lit_species, lit_strains, lit_stages, lit_n_direct, lit_n_orthology, lit_n_contexts, lit_source_species, lit_phylo_distance, lit_orthology_weight
    coverage     : 251 genes, 323 papers
    accession    : PubMed abstracts via NCBI E-utilities
    url          : https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi
    local path   : parascape/data/literature_affinage_pb/literature_gene_labels.parquet

Quirks that cost time once:
    READ, not deposited, 2026-12-12 (Einar: 'why do you compare to p.f. Most studies are on
    berghei right?'): the same run as the other two arms over the RODENT-MALARIA literature --
    P. berghei, P. yoelii, P. chabaudi -- with its own reading rules
    (scripts/literature_affinage/READING_RULES_PB.md). The corpus is the whole PubMed result for
    the three species (8,258 papers); 689 of them name a PBANKA gene, and the 130 gene-paper
    pairs already read on the falciparum arm were skipped, leaving 601 papers read in 10
    batches. 623 findings, 251 genes, 323 papers; 101 genes get a compartment, 21 are shown
    acting on the host, 36 partner pairs, 91 doubts. The compartments are the 24 falciparum
    schizont hyperLOPIT niches plus the places a blood-stage map has no niche for -- the
    hepatocyte and its vacuole membrane, the sporozoite surface, the ookinete crystalloid and
    micropyle. EVERY finding carries its context (item 134): species, strain and life-cycle
    stage, the strain read from the deposits linked to the paper (22 papers) or the Methods of
    its PMC full text (135); 166 papers state none. The reference is ANKA, the strain of the
    reference genome: 274 findings are direct, 34 come from a clone or reporter line of ANKA
    (weight 0.95) and 13 from another berghei line (0.9), 78 from another rodent-malaria species
    -- which share the subgenus Vinckeia with berghei and are therefore the CLOSEST other
    species, 0.8, not the 0.4 the falciparum arm gives them -- 38 from a primate-infecting
    Plasmodium (0.6) and 2 from Toxoplasma (0.2); 184 findings name no line. Einar, 2026-12-12:
    an experiment on another species orthologue is a finding with that species, not a doubt. P.
    berghei has no hyperLOPIT map, so the agreement check of the other arms runs against the
    falciparum schizont map through the one-to-one orthologue: 59.3 % of the 27 genes both place
    agree at the organelle level against 10.8 % with the labels shuffled (63.2 % of 19 for the
    findings measured in ANKA). `pbanka_orthologues.parquet` beside the tables holds the mapping
    to PF3D7 and TGME49 (OrthoMCL release 6.21 groups file; the PlasmoDB ortholog tables need a
    login since VEuPathDB release 71, so they were not used): 2,217 one-to-one pairs with T.
    gondii and 3,640 with P. falciparum.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/literature_affinage_pb.py
"""
from _common import run

KEY = "literature_affinage_pb"

if __name__ == "__main__":
    run(KEY)
