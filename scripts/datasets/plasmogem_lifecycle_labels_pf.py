#!/usr/bin/env python3
"""PlasmoGEM life-cycle knockout phenotypes, P. falciparum (copied by orthology)

Whether the P. berghei orthologue can be lost at each step of the malaria life cycle

    level / kind : reference / orthology
    provides     : pgem_label_blood, pgem_label_male_gametocyte, pgem_label_female_gametocyte, pgem_label_male_fertility, pgem_label_female_fertility, pgem_label_oocyst, pgem_label_sporozoite, pgem_label_liver
    coverage     : 2,155 of 5,720 P. falciparum genes (37.7%); blood stage 2,150
    citation     : Bushell E et al. Cell 2017;170:260-272.e8; Stanway RR et al. Cell 2019;179:1112-1128.e26; Russell AJC et al. Cell Host Microbe 2023;31:305-319.e10; Sayers CP et al. Cell Systems 2024;15:1075-1091.e6; OrthoMCL release 6.21
    PMID         : 28708996
    url          : https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes
    local path   : parascape/data/plasmogem_labels/plasmogem_lifecycle_labels.parquet

Quirks that cost time once:
    The same labels on the falciparum side of the map, from the same long table, built the same
    way: the PlasmoGEM call of the ONE-TO-ONE P. berghei orthologue (OrthoMCL 6.21; 3,640 one-
    to-one pairs, the pairing `fitness_inference` also found and which agrees with the pairing
    the PlasmoGEM consortium publishes, Spearman 0.999). What differs from the Toxoplasma record
    is the distance crossed: berghei is `rodent-infecting Plasmodium` from P. falciparum (weight
    0.4), not `outside Plasmodium` (0.2). NOTE for a benchmark: the eight PlasmoGEM conditions
    of the falciparum fitness matrix (`fitness_inference.PB_CONDITIONS`) are the SAME
    measurement, so a model scored on these labels must not be given those columns.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/plasmogem_lifecycle_labels_pf.py
"""
from _common import run

KEY = "plasmogem_lifecycle_labels_pf"

if __name__ == "__main__":
    run(KEY)
