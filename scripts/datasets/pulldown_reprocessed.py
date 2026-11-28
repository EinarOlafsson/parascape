#!/usr/bin/env python3
"""Re-processed public pull-downs (PRIDE)

Bait conditions vs their project's controls, uniform Sage search

    level / kind : post_translation / IPMS
    provides     : n_pulldown_partners
    coverage     : 6,505 pairs / 245 baits / 67 projects
    citation     : Perez-Riverol Y et al. The PRIDE database at 20 years: 2025 update. Nucleic Acids Res. 2025
    accession    : 67 PRIDE projects, see parascape/data/ms_uniform/ms_curated_projects.tsv
    url          : https://www.ebi.ac.uk/pride/

Quirks that cost time once:
    Bait = the top-enriched gene of a bait condition, prey = z >= 2. 10x enriched for STRING
    pairs measured in Toxoplasma, 7x for StarPath crosslinks over same-bait random prey.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/pulldown_reprocessed.py
"""
from _common import run

KEY = "pulldown_reprocessed"

if __name__ == "__main__":
    run(KEY)
