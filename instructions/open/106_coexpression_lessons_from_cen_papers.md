================================================================================
106 Co-expression: adopt what the CEN papers (ToxoCEN's lineage) do better
================================================================================

Einar, 2026-12-03/04: ToxoCEN (Matt and Vern, unpublished, Einar involved) is built on the
O'Meara lab's CEN method; read the published sister papers, find what they do better, adopt it.

STATE (2026-12-04)
    Read: CryptoCEN (O'Meara et al., PLoS Genet 2024, e1011158). NOT yet read: CalCEN (the Candida
    albicans network Einar referred to) -- read it next and add anything it does differently.
    Learned and done (starplast nightly b2c7f9ca, `parascape/coexpression_network.py`, 15 tests):
    - Spearman WITHIN each study, averaged over studies (studies weigh equally), instead of one
      correlation over all runs pooled. A within-study correlation never sees the between-study
      offset (study identity = 64.5 % of transcript variance). Measured on our labels:
      neighbour-voting AUROC 0.7505 pooled -> 0.7667 per study.
    - Judge a network by EGAD neighbour-voting AUROC with the node-degree null beside it
      (`neighbour_voting_auroc`); CryptoCEN reports 0.74, so the benchmark is comparable.
    - ToxoCEN overlap tool (`parascape/toxocen_overlap.py`): 43 of 101 ToxoCEN genes reachable.
    Learned, NOT yet done:
    - The production co-expression layer (network links and features) still uses the pooled form.
    - EGAD rank-standardisation of each network (build_binary_network / extend_network: rank per
      gene, inverse path length) before networks are combined.
    - Complementarity: CryptoCEN sums edge weights over every combination of networks (co-expression,
      BLAST, CryptoNet) and reports the AUROC of each combination. ParaScape should report the same
      for its layers (co-expression, crosslinks, IP-MS, STRING, co-mention).

WHAT TO DO
    1. Read CalCEN; append any further method differences here.
    2. Switch the co-expression layer of the network and the expression features to
       `per_study_spearman`; rebuild; compare link-recovery AUROC before/after.
    3. Rank-standardise each evidence network (EGAD style) and re-score the combined network;
       keep whichever scores higher on held-out known pairs.
    4. Layer complementarity table + figure: AUROC of every combination of layers (CryptoCEN Fig. 5
       style), for the paper's Methods/Results.
    5. When Matt and Vern share ToxoCEN: run `toxocen_overlap` on the full network and compare AUROCs.

HOW TO KNOW IT WORKED
    Per-study AUROC beats pooled on held-out labels in the production build (not only the benchmark);
    the complementarity table shows each layer's added value with the degree null beside it.

TRAPS
    - Spearman between genes ranks each GENE across runs; ranking each RUN across genes gave
      "correlations" of 1.175 (now refused by an assertion).
    - ToxoCEN is unpublished: compare, never publish its numbers without Matt and Vern.
