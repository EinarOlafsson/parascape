#!/usr/bin/env python3
"""Experimental findings read from single-gene papers

Per gene: the compartment shown by experiment, whether it is shown to act on the host, and how many papers report location, phenotype, activity, partners, complexes and structure

    level / kind : reference / literature
    provides     : lit_compartment, lit_host_facing, lit_n_papers, lit_n_localisation, lit_n_phenotype, lit_n_activity, lit_n_partner, lit_n_complex, lit_n_host_facing, lit_n_structure, lit_evidence_type, lit_species, lit_strains, lit_stages, lit_n_direct, lit_n_orthology, lit_n_contexts, lit_source_species, lit_phylo_distance, lit_orthology_weight
    coverage     : 766 genes, 1,094 papers
    accession    : PubMed abstracts via NCBI E-utilities
    url          : https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi
    local path   : parascape/data/literature_affinage/literature_gene_labels.parquet

Quirks that cost time once:
    READ, not deposited: 2,963 abstracts linked to genes by the release literature scan
    (catalogue papers naming more than 50 genes dropped, at most 20 per gene) were each read by
    Claude Code subagents under fixed rules (scripts/literature_affinage/READING_RULES.md), once
    for the genes it was selected for and once more for every other gene its abstract names: a
    finding is kept only when THIS paper shows it by a direct experiment for a protein the
    abstract itself names. Fixed checks A1-A7 with no model screened the output; seven ATP
    synthase subunits credited from their product names were excluded by hand, and 46 findings
    whose protein the abstract names only as a family are kept in the findings table but not
    used here. Where hyperLOPIT also places the gene, 64.7% of 340 agree on the compartment and
    68.5% on the organelle against 9.6% and 10.7% for the same comparison with the labels
    shuffled between the genes (a secreted destination counts as its organelle of origin).
    SECOND RUN, 2026-12-10: the papers published since were read the same way (+104 findings)
    and every finding now carries the context it was measured in -- strain and life-cycle stage,
    Einar's item 134. CONTEXT FROM DEPOSITS AND METHODS, 2026-12-11 (Einar: 'look at the
    accession database metadata ... if it is not there it should be in the methods section'):
    the strain of each paper was read from the GEO/SRA/BioSample/PRIDE records linked to it (107
    papers), else the Methods of its PMC full text (554), and 433 papers stay unspecified (384
    have no full text in PMC); see scripts/literature_affinage/stage4_*. Findings: RH 1,087, PRU
    121, ME49 67, GT1 13, a paper strain set written 'A|B' 398, unspecified 904. Einar counts
    another strain as orthology, ranked by lineage: ME49 (the reference genome) is `direct` (67
    findings), another type II strain or another lineage is `orthology` (1,641; weights 0.95 /
    0.9), and a finding with no strain is `unspecified` (904). These labels come from the same
    papers as literature co-mention and attention depth, so those must never be used to score
    them. Method after Di Bernardo and Cheeseman, arXiv 2607.02217 (2026).

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/literature_affinage.py
"""
from _common import run

KEY = "literature_affinage"

if __name__ == "__main__":
    run(KEY)
