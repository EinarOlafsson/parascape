#!/usr/bin/env python3
"""RIP-seq / MeRIP / m5C-IP / eCLIP enrichment over input (re-quantified)

Per gene, per immunoprecipitated factor or RNA modification: log2((IP TPM + 1) / (input TPM + 1)), the median over replicate pairs

    level / kind : transcription / RIPseq
    provides     : rip_PRJNA1017398_eIF4E1_eIF4E1, rip_PRJNA1017398_eIF4E2_eIF4E2, rip_PRJNA1250472_m5C_ME49, rip_PRJNA1250472_m5C_RH, rip_PRJNA1250472_m5C_VEG, rip_PRJNA1450078_TgPRO_RH_WT, rip_PRJNA1450078_TgPRO_cMUT_TgPRO, rip_PRJNA1450078_TgPRO_cWT_TgPRO, rip_PRJNA693180_m6A_bradyzoite, rip_PRJNA693180_m6A_tachyzoite, rip_PRJNA873055_ROCY1_ROCY1, rip_PRJNA926983_HA_BFD2_stress
    coverage     : 12 columns from 6 studies (30 IP/input pairs), 8,157 genes
    accession    : PRJNA1017398, PRJNA1250472, PRJNA1450078, PRJNA693180, PRJNA873055, PRJNA926983 (SRA)
    url          : https://www.ncbi.nlm.nih.gov/sra/
    local path   : parascape/data/rip_merip/rip_merip_enrichment.parquet

Quirks that cost time once:
    RE-QUANTIFIED, not deposited: raw IP and input runs quantified with salmon against ME49
    (scripts/rip/rip_merip_enrichment.py). The columns are ENRICHMENT, not abundance. Replicate
    Spearman 0.35-0.83 (rip_merip_columns.tsv; HA-BFD2 and TgPRO cMUT have one pair, so no
    replicate check). Specificity against known targets (shuffled-gene null,
    parascape/rip_merip.py `specificity`): m6A MeRIP ranks the independent GSE168155 peak genes
    higher (AUC 0.76-0.77), eIF4E1/2 rank ribosomal-protein mRNAs higher (AUC 0.76-0.77; the
    target set is an assumption, not taken from those papers), HA-BFD2 ranks BFD1 mRNA in the
    top 1.2 % (AUC 0.99; one gene), and ROCY1 eCLIP does NOT rank BFD1 (AUC 0.47). m5C IP and
    TgPRO have no known-target set to test against. The authors' own HA-BFD2 column
    (`bfd2_rip_log2_ip_over_input`) agrees at Spearman 0.94.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/rip_merip_enrichment.py
"""
from _common import run

KEY = "rip_merip_enrichment"

if __name__ == "__main__":
    run(KEY)
