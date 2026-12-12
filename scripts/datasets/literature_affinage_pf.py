#!/usr/bin/env python3
"""Experimental findings read from single-gene papers (Plasmodium)

Per gene: the compartment shown by experiment, whether it is shown to act on the host, and how many papers report location, phenotype, activity, partners, complexes and structure

    level / kind : reference / literature
    provides     : lit_compartment, lit_host_facing, lit_n_papers, lit_n_localisation, lit_n_phenotype, lit_n_activity, lit_n_partner, lit_n_complex, lit_n_host_facing, lit_n_structure, lit_evidence_type, lit_species, lit_strains, lit_stages, lit_n_direct, lit_n_orthology, lit_n_contexts, lit_source_species, lit_phylo_distance, lit_orthology_weight
    coverage     : 882 genes, 1,977 papers
    accession    : PubMed abstracts via NCBI E-utilities
    url          : https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi
    local path   : parascape/data/literature_affinage_pf/literature_gene_labels.parquet

Quirks that cost time once:
    READ, not deposited, 2026-12-10: the same run as the Toxoplasma arm over the P. falciparum
    literature, with that organism's reading rules
    (scripts/literature_affinage/READING_RULES_PF.md): the compartments are the 24 niches of the
    falciparum schizont hyperLOPIT map plus the places a schizont map has no niche for (the food
    vacuole, exonemes, osmiophilic bodies), and the rules turn away the two kinds of paper that
    dominate this corpus but say nothing about a protein -- resistance-allele frequency surveys
    and vaccine-antigen immunogenicity. 3,729 findings, 887 genes, 1,977 papers. EVERY finding
    carries its context (item 134): species, strain and life-cycle stage. The strain is read
    from the paper's deposits (130 papers) or the Methods of its PMC full text (700), 1,147
    papers unspecified (2026-12-11). Every strain separate (Einar, 2026-12-11): 941 findings
    were measured in 3D7, the reference genome (`direct`); NF54, the parent of 3D7 (weight
    0.95), and every other line or isolate (0.9) are `orthology` with the other species, 1,002
    findings in all; 1,786 name no line (`unspecified`). Before the context stage 3,505 findings
    were direct, 222 on another Plasmodium or Toxoplasma orthologue (`orthology`, Einar
    2026-12-10: 'treat cross species and cross strain labels as a type of orthology'), and 2 in
    a paper that does not say which species. A falciparum sequence expressed in P. berghei is
    direct; another species' sequence carried in a falciparum line is orthology, because what
    was measured is the other protein. 14 genes rest on orthology alone. Where the falciparum
    schizont hyperLOPIT map also places the gene, 65.9% of 220 direct labels agree on the
    compartment and 67.3% on the organelle, against 10.4% and 11.0% with the labels shuffled;
    the 2 orthology-only genes with a compartment both disagree, which at n=2 is a number to
    report and not to read. 242 genes are placed by a paper and not by the map at all. These
    labels come from the same papers as the Pf literature co-mention and attention columns, so
    those must never be used to score them.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/literature_affinage_pf.py
"""
from _common import run

KEY = "literature_affinage_pf"

if __name__ == "__main__":
    run(KEY)
