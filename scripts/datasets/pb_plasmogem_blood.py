#!/usr/bin/env python3
"""PlasmoGEM blood-stage knockout fitness (P. berghei)

How fast a berghei knockout grows in blood stage, and whether the gene can be lost at all

    level / kind : DNA / barcode_screen
    provides     : plasmogem_phenotype, plasmogem_growth_rate, plasmogem_rgr_ci_low, plasmogem_rgr_ci_high, plasmogem_confidence, pf_ortholog, pgem_blood_value, pgem_blood_sd, pgem_blood_call
    coverage     : 2,901 of 4,945 PBANKA genes (58.7%)
    citation     : Bushell E et al., Functional profiling of a Plasmodium genome reveals an abundance of essential genes. Cell 2017;170:260-272.e8
    PMID         : 28708996
    accession    : PMC5509546
    url          : https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes
    local path   : parascape/data/deposit_plasmogem_phenotypes.tsv

Quirks that cost time once:
    The blood stage is the one track that arrives twice, and both copies are kept because
    neither contains the other. The published supplement (Table S1, the same file
    `pf_berghei_transfer` was built from) is the only source of the growth-rate interval, the
    confidence score and the falciparum ortholog the authors name; the live database track
    carries a between-replicate standard deviation the supplement does not, and reaches genes
    whose identifiers in the 2017 table no longer resolve. They are checked against each other
    gene by gene in the build: identical phenotype class for 2,564 of the 2,565 genes in both,
    growth rates within 0.036. The one exception is AP2-SP3 (PBANKA_1121800), which the
    supplement calls essential and the database now calls insufficient data at the same growth
    rate of 0.42 with a standard deviation of 0.27 -- a curation difference, listed by the
    build, not a conflicting measurement. The database reaches 339 genes the supplement does
    not. 'Insufficient data' is kept as stated and is not a phenotype. Of the 2,578 mutants in
    the supplement, 130 name no falciparum ortholog, so the transfer into P. falciparum can hold
    nothing for them; here they keep their measurement.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/pb_plasmogem_blood.py
"""
from _common import run

KEY = "pb_plasmogem_blood"

if __name__ == "__main__":
    run(KEY)
