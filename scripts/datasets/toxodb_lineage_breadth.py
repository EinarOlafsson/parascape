#!/usr/bin/env python3
"""Lineage breadth (COMPUTED)

In which lineages an orthologue exists, as a depth and as the raw presence profile

    level / kind : reference / orthology
    provides     : lineage_depth, lineage_in_sarcocystidae, lineage_in_eimeriidae, lineage_in_apicomplexa_other, lineage_in_eukaryote_outgroup, lineage_n_sarcocystidae_genomes, lineage_n_eimeriidae_genomes, lineage_n_coccidia_genomes, lineage_n_lineages
    coverage     : 8,140 genes (100%)
    citation     : Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024
    PMID         : 37953350
    accession    : ToxoDB ME49
    url          : https://toxodb.org/toxo/service/record-types/gene/searches/GenesByTaxonGene/reports/tableTabular
    local path   : parascape/data/toxodb_lineage_breadth.tsv
    derived from : orthogroup

Quirks that cost time once:
    One orthology layer, the OrthoMCL OG6 assignment the map already carries in `orthogroup`:
    inside Coccidia read from ToxoDB's ortholog table (38 coccidian genomes), beyond it from the
    OrthoMCL per-organism tables of the dataset tree (Plasmodium falciparum 3D7, Cryptosporidium
    parvum Iowa II, Trypanosoma brucei TREU927). No alveolate outside Apicomplexa is in that
    layer, so the step between Apicomplexa and eukaryotes broadly rests on one outgroup and is
    not resolved. Read with the caveat in parascape/lineage_breadth.py: a lineage-restricted
    gene is also, on average, a shorter and less measured gene.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/toxodb_lineage_breadth.py
"""
from _common import run

KEY = "toxodb_lineage_breadth"

if __name__ == "__main__":
    run(KEY)
