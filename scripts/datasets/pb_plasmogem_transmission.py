#!/usr/bin/env python3
"""PlasmoGEM liver stage and the mosquito transitions (P. berghei)

Where in the mosquito and the liver a knockout drops out of the life cycle

    level / kind : DNA / barcode_screen
    provides     : pgem_oocyst_value, pgem_oocyst_sd, pgem_oocyst_call, pgem_sporozoite_value, pgem_sporozoite_sd, pgem_sporozoite_call, pgem_liver_value, pgem_liver_sd, pgem_liver_call
    coverage     : 1,357 of 4,945 PBANKA genes (27.4%), liver 1,354
    citation     : Stanway RR et al., Genome-scale identification of essential metabolic processes for targeting the Plasmodium liver stage. Cell 2019;179:1112-1128.e26
    PMID         : 31730853
    accession    : PMC6904910
    url          : https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes
    local path   : parascape/data/deposit_plasmogem_phenotypes.tsv

Quirks that cost time once:
    Three transitions of one screen, kept apart because they ask different questions: blood to
    oocyst, oocyst to salivary-gland sporozoite, and sporozoite to liver.
    `pf_berghei_liver_transfer` carries the liver step onto falciparum orthologs; the two
    mosquito steps were in no ParaScape column before this arm. The mutant pools come from
    heterozygous zygotes, so a gene whose product is supplied by the other parent is masked at
    the two mosquito steps -- which is exactly why the fertility screens above, with their
    single-sex lines, are a separate measurement and not a duplicate of these. 'No power' is the
    screen declining to answer.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/pb_plasmogem_transmission.py
"""
from _common import run

KEY = "pb_plasmogem_transmission"

if __name__ == "__main__":
    run(KEY)
