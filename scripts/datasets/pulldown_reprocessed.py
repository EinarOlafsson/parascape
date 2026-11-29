#!/usr/bin/env python3
"""Re-processed public pull-downs (PRIDE)

Named bait conditions vs their project's controls, uniform Sage search

    level / kind : post_translation / IPMS
    provides     : n_pulldown_partners
    coverage     : 1,246 pairs / 31 named baits / 67 projects searched
    citation     : Perez-Riverol Y et al. The PRIDE database at 20 years: 2025 update. Nucleic Acids Res. 2025
    accession    : 67 PRIDE projects, see parascape/data/ms_uniform/ms_curated_projects.tsv
    url          : https://www.ebi.ac.uk/pride/

Quirks that cost time once:
    Bait = the gene the condition is named after (ToxoDB symbol), prey = z >= 2; conditions
    whose bait is not named are dropped. 0.0.14.0 took the top-enriched gene as bait, which
    matched the named bait for 5 of 55 conditions; named baits recover compartment 6.6 points
    above the baseline, the 0.0.14.0 pairs 5 points below it.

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
