# 122 Genes present in only one condition (on/off) — log2 does not carry it
Einar 2026-12-05: "Log 2 doesn't capture that which is only in one condition, how is that handled?"
FOUND (code, 2026-12-05):
- RNA: log2(TPM+1) pseudocount, so 0 -> X keeps a finite fold change (compressed at low TPM). BUT gene_filter (expression_views.py) keeps a gene only if TPM >= 1 in >= 3 studies: a gene switched on in a single study is dropped from the clustering input (card values kept).
- Proteomics: not detected = NaN (ms_genes.py), then cluster_all.block() median-fills -> a protein absent in a condition gets an average value; on/off is lost (missing-not-at-random treated as missing-at-random).
PROPOSED: (1) presence/absence block per study (detected yes/no per condition); (2) MS left-censored fill (just below the file's lowest detected intensity) instead of median; (3) RNA filter keeps 1-2-study genes with high specificity (tau); (4) every change gated on held-out label recovery vs shuffled control, and must not change the gene universe.
Einar 2026-12-05 chose "All three, tested". STATE: agent building + benchmarking.
