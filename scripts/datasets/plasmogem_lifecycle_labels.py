#!/usr/bin/env python3
"""PlasmoGEM life-cycle knockout phenotypes (copied by orthology)

Whether the P. berghei orthologue can be lost at each step of the malaria life cycle

    level / kind : reference / orthology
    provides     : pgem_label_blood, pgem_label_male_gametocyte, pgem_label_female_gametocyte, pgem_label_male_fertility, pgem_label_female_fertility, pgem_label_oocyst, pgem_label_sporozoite, pgem_label_liver
    coverage     : 1,353 of 8,140 Toxoplasma genes (16.6%); blood stage 1,351
    citation     : Bushell E et al. Cell 2017;170:260-272.e8; Stanway RR et al. Cell 2019;179:1112-1128.e26; Russell AJC et al. Cell Host Microbe 2023;31:305-319.e10; Sayers CP et al. Cell Systems 2024;15:1075-1091.e6; OrthoMCL release 6.21
    PMID         : 28708996
    url          : https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes
    local path   : parascape/data/plasmogem_labels/plasmogem_lifecycle_labels.parquet

Quirks that cost time once:
    LABELS, not a measurement of this organism: the knockout phenotypes of the four PlasmoGEM
    screens above (the `pb_plasmogem_*` datasets, which hold the numbers as measured in P.
    berghei) turned into one call per life-cycle step and carried onto the ONE-TO-ONE P. berghei
    orthologue of each gene (OrthoMCL release 6.21 orthogroups, the same groups file every other
    orthology bridge here uses; PlasmoDB ortholog tables now need a login, so they are not
    used). An orthogroup with paralogues on either side names no single orthologue and transfers
    nothing. Classes: `essential` (the knockout cannot be made, or the step is lost),
    `dispensable` (lost at no measured cost) and, for the blood stage alone, `slow`, the only
    step that measures a growth rate. 'Insufficient data', 'No power' and 'No data' are the
    screen declining to answer and are left UNLABELLED, never read as 'not reduced' -- at the
    mosquito and liver steps that is a third to a half of the genes measured. Every row records
    the evidence type (`orthology`), the berghei gene it came from, the item-134 distance class
    (`outside Plasmodium`) and its weight (0.2), which is recorded and applied nowhere. Rules
    and columns: `parascape.plasmogem_labels`; built by
    `scripts/labels/build_plasmogem_labels.py`; label-catalogue entries, one per step, under
    'knockout phenotype, ... (PlasmoGEM P. berghei, copied by orthology)'.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/plasmogem_lifecycle_labels.py
"""
from _common import run

KEY = "plasmogem_lifecycle_labels"

if __name__ == "__main__":
    run(KEY)
