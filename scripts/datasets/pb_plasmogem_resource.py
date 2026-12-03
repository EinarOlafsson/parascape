#!/usr/bin/env python3
"""PlasmoGEM vector availability and gene names (P. berghei)

Whether a knockout vector exists for a gene, and what PlasmoGEM calls it

    level / kind : reference / resource
    provides     : plasmogem_name, plasmogem_product, knockout_vector
    coverage     : 4,855 of 4,945 PBANKA genes (98.2%)
    citation     : Gomes ARM et al., A genome-scale vector resource enables high-throughput reverse genetic screening in a malaria parasite. Cell Host Microbe 2015;17:404-413
    PMID         : 25766975
    accession    : PMC4350748
    url          : https://plasmogem.serve.scilifelab.se/pgem/api/v1/genes/{id}
    local path   : parascape/data/deposit_plasmogem_phenotypes.tsv

Quirks that cost time once:
    Not a measurement: what the resource holds, which is what makes a gene testable next.
    `knockout_vector` is 'available', 'design_only' or 'unavailable'. The product name is
    PlasmoGEM's own copy of the PlasmoDB annotation and is kept beside the PlasmoDB-68 term
    rather than instead of it. The two wordings differ for 2,837 of the 4,853 genes both name,
    but 2,430 of those are one placeholder against another (unknown function, conserved rodent
    malaria protein, pir/bir, fam-a, fam-b, fam-c) and 368 are a name on one side and a
    placeholder on the other; only 39 are two substantive names, and those are the same protein
    said differently (ARP1 against actin-related protein, P28 against 28 kDa ookinete surface
    protein). There is no gene the two databases call a different protein. The space keeps the
    PlasmoDB term, because the space is declared on PlasmoDB identifiers, and the build reports
    the disagreement rather than reconciling it.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/pb_plasmogem_resource.py
"""
from _common import run

KEY = "pb_plasmogem_resource"

if __name__ == "__main__":
    run(KEY)
