#!/usr/bin/env python3
"""PlasmoGEM male and female fertility (P. berghei)

Whether a knockout can still father, or mother, an oocyst in the mosquito

    level / kind : DNA / barcode_screen
    provides     : pgem_male_fertility_value, pgem_male_fertility_sd, pgem_male_fertility_call, pgem_female_fertility_value, pgem_female_fertility_sd, pgem_female_fertility_call
    coverage     : 1,245 of 4,945 PBANKA genes (25.2%)
    citation     : Sayers CP et al., Systematic screens for fertility genes essential for malaria parasite transmission reveal conserved aspects of sex in a divergent eukaryote. Cell Systems 2024;15:1075-1091.e6
    PMID         : 39541984
    accession    : PMID39541984
    url          : https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}/phenotypes
    local path   : parascape/data/deposit_plasmogem_phenotypes.tsv

Quirks that cost time once:
    The same measurement `pf_pb_fertility_transfer` carries, on the species it was made in.
    Male-only and female-only mutagenised lines were crossed with a spiked-in line of the other
    sex and transmitted to Anopheles stephensi, so each side reports the fertility of ONE sex:
    functions needed after fertilisation are complemented by the partner. The endpoint is the
    oocyst, which is why the same number can also be read as transmission; the paper's argument
    for calling it fertility is that complementation removes the post-fertilisation functions.
    Same 1,302-gene set as the gametocyte screens, so blood-stage essential genes are mostly
    absent by design. 'No data' is kept as itself.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/pb_plasmogem_fertility.py
"""
from _common import run

KEY = "pb_plasmogem_fertility"

if __name__ == "__main__":
    run(KEY)
