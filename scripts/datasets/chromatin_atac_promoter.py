#!/usr/bin/env python3
"""Promoter accessibility, every public ATAC-seq study (COMPUTED)

Per gene and unperturbed ATAC arm: mean log2 CPM + 1 of fragments in TSS-1000..TSS+200

    level / kind : DNA / ATACseq
    provides     : atac_promoter_prjna1047515, atac_promoter_prjna1119404, atac_promoter_prjna1133890_morc_kd_ut_replicate, atac_promoter_prjna1133890_rfts_kd_ut_replicate, atac_promoter_prjna1133890_snf2l_kd_ut_replicate, atac_promoter_prjna1133890_snf2h_kd_ut_replicate, atac_promoter_prjna923619
    coverage     : ~8,100 genes per column
    accession    : ENA/SRA BioProjects listed in parascape/data/chromatin_genes/chromatin_columns.tsv
    url          : https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&accession=<study>
    local path   : parascape/data/chromatin_genes/chromatin_promoter.parquet

Quirks that cost time once:
    COMPUTED, not deposited: raw reads aligned to ME49 (bowtie2 --very-sensitive, MAPQ >= 30,
    duplicates removed), MACS3 peaks, promoter fragment counts (scripts/chromatin/,
    parascape/chromatin_genes.py). Unperturbed arms only. Positive control per column: Spearman
    with tachyzoite expression, rho +0.46 to +0.54, random windows 0.02-0.03. Studies still
    running join when finished (scripts/chromatin/rebuild_chromatin_columns.sh).

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/chromatin_atac_promoter.py
"""
from _common import run

KEY = "chromatin_atac_promoter"

if __name__ == "__main__":
    run(KEY)
