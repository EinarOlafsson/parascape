#!/usr/bin/env python3
"""Promoter histone-mark signal, public ChIP-seq (COMPUTED)

Per gene and histone mark: mean promoter log2 CPM + 1 (log2 IP over input when the study has an input)

    level / kind : DNA / ChIPseq
    provides     : histone_h3k14ac_prjna386277, histone_h3k4me3_prjna386277, histone_h3k9me3_prjna386277, histone_h4k31ac_prjna386277, histone_h4k31me1_prjna386277, histone_h3k4me3_prjna416926, histone_h4k31me1_prjna561145, histone_h4k5ack8ack12ack16ac_prjna561145
    coverage     : ~8,100 genes per column
    accession    : ENA/SRA BioProjects listed in parascape/data/chromatin_genes/chromatin_columns.tsv
    url          : https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&accession=<study>
    local path   : parascape/data/chromatin_genes/chromatin_promoter.parquet

Quirks that cost time once:
    COMPUTED like the ATAC columns. Studies without an input are FLAGGED `no_input` in
    chromatin_columns.tsv (MACS3 local background only): every histone column so far. Sign fixed
    before looking: active marks must correlate positively with expression, repressive ones not.
    Passed: H4K31ac, H3K14ac, H3K4me3, H4 K5/8/12/16ac; weak (kept, flagged): H3K9me3; DROPPED:
    H3K4me1 (rho -0.13) and H4K20me3 (+0.20), wrong sign; H4K31me1 has no a priori sign and
    correlates -0.34 in two independent studies (kept, flagged). Factor ChIP, histone variants
    and perturbed arms are listed with the reason in chromatin_samples.tsv.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/chromatin_histone_promoter.py
"""
from _common import run

KEY = "chromatin_histone_promoter"

if __name__ == "__main__":
    run(KEY)
