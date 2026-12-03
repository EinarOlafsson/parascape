#!/usr/bin/env python3
"""PlasmoGEM male and female gametocyte development (P. berghei)

Whether a knockout still makes male, or female, gametocytes

    level / kind : DNA / barcode_screen
    provides     : pgem_male_gametocyte_value, pgem_male_gametocyte_sd, pgem_male_gametocyte_call, pgem_female_gametocyte_value, pgem_female_gametocyte_sd, pgem_female_gametocyte_call
    coverage     : 1,032 of 4,945 PBANKA genes (20.9%)
    citation     : Russell AJC et al., Regulators of male and female sexual development are critical for the transmission of a malaria parasite. Cell Host Microbe 2023;31:305-319.e10
    PMID         : 36634679
    accession    : PMC7616090
    url          : https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes
    local path   : parascape/data/deposit_plasmogem_phenotypes.tsv

Quirks that cost time once:
    A SLOT NOTHING ELSE IN THE MAP FILLS: no P. falciparum column carries gametocyte
    development, so until this arm there was no sexual-development phenotype for either
    Plasmodium species. Male and female abundance are read from sex-specific fluorescent
    reporters, each as a log2 fold change in relative barcode abundance against spiked-in
    control mutants. The screen deliberately omits most blood-stage essential genes (it takes
    the 1,302 genes with a relative growth rate above 0.5), so a gene missing here is usually a
    gene that cannot be knocked out at all rather than one with no sexual phenotype. A call of
    'No power' means the screen could not answer for that gene; it is kept verbatim and must
    never be read as 'not reduced'.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/pb_plasmogem_gametocyte.py
"""
from _common import run

KEY = "pb_plasmogem_gametocyte"

if __name__ == "__main__":
    run(KEY)
