# 141. Host-facing binding screen: what the host-facing parasite proteins bind to

**Einar, 2026-12-30, high priority.** Once the host-facing class is trustworthy, screen what those
proteins bind on the host side: a motif search, a structure comparison, an AlphaFold co-folding
screen and whatever else the host candidates warrant. He asked explicitly that the class be
*reliable first*, "so that we don't do an AlphaFold screen and then have to redo it, because that
takes quite a lot of resources". This file therefore carries the gate before it carries the screen.

## STATE (measured 2026-12-30 on `infer_bench/host_clusters_2026_11_25`, the latest host-facing run)

What holds up:

* One secretory cluster gathers the host-facing proteins: 876 genes carrying **58 of the 65** genes
  with a measured protein beyond the parasite plasma membrane (8.0-fold over the genome rate of
  0.8 %, Benjamini-Hochberg q = 3.65e-47) and **58 of the 72** host-facing genes from single-gene
  papers (q = 3.26e-20). 12 of the 58 sit in the untouched 20 % of gene families, so the signal is
  not leakage from the families the method saw (`clusters.csv`).
* Inside it, sub-cluster 11 is pure and stable: 13 genes, 12 of them labelled host-facing,
  stability 0.95, mean gene confidence 0.95 — ROP5, ROP16, ROP17, ROP18, GRA14, GRA15, GRA16,
  GRA18, GRA24, GRA28, GRA64, GRA83, GRA4 (`stability/subcluster_stability.csv`). Recovering the
  canonical effector set as one tight group is the positive control, and it passes.

What does not yet hold up, and is exactly what would force a re-run:

* The cluster is a **recall net, not a precision filter**: 58 known host-facing genes among 876
  members is 6.6 % of the cluster. Folding the cluster means folding mostly non-effectors.
* The pure sub-cluster is pure because it is **already known**; it proposes nothing to screen.
* The 56 novel candidates the run does propose top out at **confidence 0.56 and stability 0.56**,
  medians 0.38 and 0.49, and **not one** reaches confidence >= 0.7 with stability >= 0.7
  (`stability/candidates.csv`). At stability near 0.5 half the seeds put the gene elsewhere.
* They concentrate in sub-cluster 23, the MYR translocon group, which is itself at stability 0.56.

## THE GATE (fold nothing until all four are true)

1. A **calibrated per-gene host-facing probability** exists, from the three-level readout
   (pair / complex / gene), so a candidate carries a number meaning "x % of calls at this level
   were right on held-out known genes", not a cluster share.
2. **Precision >= 0.7 at the chosen cut-off**, measured by hiding known host-facing genes entirely
   (gene families withheld) and asking whether they are called back.
3. **Sub-cluster stability >= 0.8 at 500 seeds.** The 0.56 above comes from a shallower consensus
   than the published 500-seed one, so first establish whether it is the gene or the seed noise.
4. The run includes the data added since 2026-11-25 — re-quantified RNA-seq, the 17 chromatin
   columns and the uniform MS re-search — none of which any host-facing run has seen, and all of
   which bear on a secretion and trafficking class.

## WHAT TO DO, once the gate is passed

1. **Candidate set.** Freeze the gene list with its calibrated confidence, with the known effectors
   kept in as positive controls and a matched set of internal proteins as negatives.
2. **Motif search.** Short linear motifs against the host proteome (ELM classes, and the
   phosphosite and domain-binding motifs the known effectors use), scored against a null of
   shuffled candidate sequences, not against nothing.
3. **Structure comparison.** Foldseek over the host structure set. Note that mimicry was already
   rejected across four screens ([[foldseek-mimicry-null-result]]), so the question here is
   interface complementarity, not fold mimicry.
4. **AlphaFold co-folding.** Through `mnt2/af3_queue` with the MSA on the CPU and the fold on the
   GPU, at a priority below spaCR. Pairs chosen by 2 and 3 rather than all-against-all. Einar
   stopped the large folding run on 2026-11-25 and says himself when folding restarts, so this
   step needs his word even after the gate passes.
5. **Readout.** Per candidate: the host partners proposed, by which evidence, with the controls
   beside them; and a figure in the paper style.

## HOW TO KNOW IT WORKED

The known effectors come back with their published partners (ROP16 with STAT3/STAT6, GRA16 with
HAUSP/PP2A, GRA24 with p38, MYR-dependent cargo with its host targets) before any novel pair is
believed. A screen that misses those is not calibrated, whatever it proposes.

## TRAPS

* A cluster share is not a probability. 6.6 % of a cluster being known host-facing does not make a
  member 6.6 % likely to be host-facing, and does not make it 93 % likely not to be.
* Stability measured at few seeds flatters nothing and warns of everything: check it at 500 before
  reading any sub-cluster as real.
* AF3 hours are the expensive part, so every cheap filter (motif, structure, expression timing,
  secretion signal) runs first and narrows the pair list.

## SCORING: USE THE EXISTING SCREEN, DO NOT WRITE A SECOND ONE

**Einar, 2026-12-30: consult the AlphaFold session, which already saves far more than ipTM, pTM and
interface PAE.** It does. The scorer is `parascape/cofold_screen.py`, driven by
`scripts/run_cofold_screen.py` (build / run / score, each resumable behind DONE markers). It writes
**50 fields per prediction** — the header of
`/media/carruthers/mnt1/af3/host_cofold_output/af3_session_scored_2folds.csv`:

* complex confidence: `iptm`, `ptm`, `ranking`, `chain_pair_iptm`, `fraction_disordered`, `has_clash`
* **predicted DockQ**: `pdockq`, `pdockq2` — and `pdockq2` is the **primary call**
  (`cofold_screen.PRIMARY_SCORE`), not ipTM
* interface PAE: `pae_min`, `pae_mean`, `pae_median`, `pae_frac_lt5`, `pae_frac_lt12`, `pae_asym`
* local interaction scores: `LIA`, `LIA_frac`, `LIS`, `LIR`, `cLIA`, `cLIS`, `cLIR`, `iLIS`
* ipSAE at two cut-offs: `ipsae_10`, `ipsae_15`
* interface geometry and chemistry: `n_contacts`, `n_if_res`, `contact_density`, `if_plddt`,
  `if_hydrophobic`, `if_charged`, `salt_bridges`, `bsa`, `bsa_per_res`
* per-chain confidence: `plddt_A`, `plddt_B`, `plddt_mean`, `plddt_if_minus_bulk`
* seed spread: `iptm_sample_mean`, `iptm_sample_sd`, `iptm_sample_max`, `n_samples`
* inputs, so a weak call can be read against its evidence: `msa_A`, `msa_B`, `msa_min`,
  `msa_log_ratio`, `len_A`, `len_B`, `len_total`, `len_min`

Both screens call that module. Writing a second scorer would break "one operation, one
implementation" and would produce numbers that cannot be compared with the folds already done.

**Its thresholds are published, not fitted on our data** (`cofold_screen.THRESHOLDS`): ipTM 0.80
confident and below 0.60 likely wrong (Evans et al. 2021), pDockQ 0.23 acceptable and 0.50 usually
correct (Bryant et al. 2022), pDockQ2 scaled to DockQ so the 0.23 line holds (Zhu et al. 2023),
minimum inter-chain PAE below 15 A (Humphreys et al. 2021), LIS >= 0.073 separating interacting from
non-interacting (Kim et al. 2024). Keep it that way: a cut-off fitted on our own screen would make
the false discovery rate meaningless.

It also already carries the calibration machinery these two screens were going to need:
`empirical_fdr` from decoy arms, `passes`, `sensitivity` and positive-control recovery, with a
compartment-matched decoy pool and a wrong-complex arm. Use those rather than inventing controls.

**What this means for storage.** Keeping these 50 fields plus the ranked model is small; it is the
rest of the AlphaFold output tree that is 50 MB a pair. Score on completion, keep the row and the
ranked model, delete the tree.

## HOW A PROTEIN IS CUT INTO WHAT IS ACTUALLY FOLDED

**Einar, 2026-12-30.** This rule is the same in instruction 141 and instruction 142; change it in
both or in neither. Nothing is folded as a bare full-length sequence when the protein crosses a
membrane or carries a cleaved segment.

**Membrane proteins.** DeepTMHMM locates the membrane spans and nothing else. It does **not** decide
which part is worth folding: a span called cytoplasmic is folded all the same, because the
orientation call is a prediction and the cost of believing a wrong one is a missed interaction.

* One membrane span: fold the **N-terminal** segment and the **C-terminal** segment, both of them,
  whatever side DeepTMHMM assigns to each.
* More than one span: fold the **N-terminal** segment, the **C-terminal** segment, and **every
  segment between two spans that is longer than 30 residues**. The threshold is there because a
  short connecting loop carries no binding surface, while a long inter-span region is often a real
  domain; 30 is the starting value and is recorded with the run so it can be moved.
* Each segment keeps a few residues of the flanking span, so a domain boundary is not cut flush
  against the membrane.
* A segment shorter than the threshold is still recorded as skipped, with its length, so a later
  reader can tell a loop that was judged too short from a region nobody looked at.

**Segments removed before the protein meets the host.** Fold the form that actually reaches the
host, not the form the gene encodes:

* the **signal peptide**, always;
* **propeptides** cleaved during maturation (the micronemal and rhoptry propeptides among them);
* any other segment known to be removed before the protein reaches the host cytoplasm.

For *T. gondii* specifically, the **ASP5 (TEXEL, RRLxx) cleavage** applies to the GRA proteins that
are translocated into the host cell: where a protein carries that motif, the fragment folded is the
one on the host side of the cut, not the full chain. Each removal is recorded per protein with the
evidence for it (a database annotation, a motif, or a paper), so no segment is silently dropped.

**Both screens use the same segment table**, written once per protein and reused: the segments, their
coordinates, what was removed and why. A pair fold then names the two segment ids rather than two
accessions, so a result can never be read as a full-length interaction when it was a fragment pair.
