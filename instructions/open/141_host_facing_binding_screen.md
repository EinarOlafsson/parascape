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
