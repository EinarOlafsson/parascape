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
interface PAE.** It does, and it answered on 2026-12-30. The writer is **`fold_features.py`** in
`/media/carruthers/mnt3/claude/toxoplasma_projects/af3_folding`. **Call it; do not re-parse output
trees.**

```
AF3_OUT=/path/to/your_output python3 fold_features.py <queue.csv> <out.csv>
```

It takes a queue CSV with a `job` column (the output directory name) and writes **one row per pair**,
not per seed; `AF3_OUT` is overridable precisely so another session can score folds written
elsewhere. Reference output: `reports/features_master.csv`, **67 columns x 1,571 rows** (verified
2026-12-30). The scoring thresholds, decoy FDR, positive-control recovery and the
compartment-matched decoy pool live in `parascape/cofold_screen.py`, driven by
`scripts/run_cofold_screen.py` (build / run / score, each resumable behind DONE markers). Both
screens use these; a second scorer would break "one operation, one implementation" and produce
numbers that cannot be compared with the 6,162 folds already done.

### The 67 fields

* queue metadata carried through (18): `priority`, `compartment`, `bait_class`, `go_term`, `job`,
  `bait_chain`, `host_chain`, `bait_acc`, `bait_start`, `bait_end`, `bait_product`, `host_acc`,
  `host_symbol`, `bait_len`, `host_len`, `total_res`, `evidence_class`, `status`
* AlphaFold native confidence (6): `iptm`, `ptm`, `ranking`, `fraction_disordered`, `has_clash`,
  `chain_pair_iptm`
* interface PAE (6): `pae_min`, `pae_mean`, `pae_median`, `pae_frac_lt5`, `pae_frac_lt12`, `pae_asym`
* LIS family (8): `LIA`, `LIA_frac`, `LIS`, `LIR`, `cLIA`, `cLIS`, `cLIR`, `iLIS`. LIS counts pairs
  at PAE <= 12 A; the cLIS variants also require CB-CB <= 8 A; `iLIS` = sqrt(LIS x cLIS)
* ipSAE (2): `ipsae_10`, `ipsae_15`, the two PAE cut-offs
* interface geometry and chemistry (11): `n_contacts`, `pdockq`, `pdockq2`, `if_plddt`, `n_if_res`,
  `contact_density`, `if_hydrophobic`, `if_charged`, `salt_bridges`, `bsa`, `bsa_per_res`
* pLDDT (4): `plddt_A`, `plddt_B`, `plddt_mean`, `plddt_if_minus_bulk`
* across samples (4): `iptm_sample_mean`, `iptm_sample_sd`, `iptm_sample_max`, `n_samples` — the
  only self-consistency measure in the schema, the spread of ipTM over the 5 samples per job
* MSA depth (4): `msa_A`, `msa_B`, `msa_min`, `msa_log_ratio`
* composition (4): `len_A`, `len_B`, `len_total`, `len_min`. Keep these: length confounds nearly
  every interface metric and is needed as a covariate

### DockQ is NOT available to a screen, and must not be asked for

Einar asked for "docQ and docQ1 and so on". DockQ, Fnat, iRMS and LRMS exist in this codebase, but in
a **separate** file, `reports/dockq_benchmark.csv` (17 columns, 408 rows), written by `dockq.py`,
which downloads the **experimental** structure from RCSB and scores the model against that native.
A binding screen has no native structure, so DockQ, Fnat, iRMS and LRMS are **undefined** for these
two screens and are not fields to record. (There is no "DockQ1"; that is DockQ plus its components.)

What the 408-pair redocking benchmark is for is **calibration**: it is the only labelled set either
screen has, and it is how we learn which computable metric tracks interface quality.

### ipTM cannot rank. Interface pLDDT can.

Spearman against true DockQ on those 408 pairs, recomputed 2026-12-30:

| metric | rho |
|---|---|
| `if_plddt` | **+0.503** |
| `pae_min` | **-0.497** (negative is correct: low PAE is good) |
| `pdockq2` | +0.474 |
| `n_contacts` | -0.455 |
| `pdockq` | -0.193 — **inverted; do not use it as a score** |
| `iptm` | -0.012 |
| `iLIS` | -0.036 |
| `ipsae_10` | -0.029 |

ipTM, iLIS and ipSAE have essentially **zero rank correlation** with interface quality on this data
because they saturate: 353 of 408 pairs sit between 0.88 and 0.96. They still work as a yes/no
detector (ipTM reaches AUC 0.832 on bound versus unbound) but they cannot order candidates. A screen
that records only ipTM and interface PAE therefore has one metric that cannot rank and one that can.

The fitted ranker is `reports/screen_calibration.json`: logistic regression on 10 standardised
features with isotonic calibration, interface pLDDT carrying by far the largest weight (0.975).
Leak-free nested cross-validation (`reports/calibration_model_comparison.json`): AUC 0.807 and
precision@10 0.80 for the multi-feature model against 0.806 and 0.60 for interface pLDDT alone, with
the difference in average precision **not distinguishable** at this sample size (delta -0.046,
CI -0.149 to +0.035).

**State this limit wherever the number is used.** It was calibrated on 30 positives from 11 baits,
one bait contributing 7, against 102 negatives, and the positives are crosslink-derived — a
crosslink shows two lysines were close, not that the proteins interact. Precision@10 of 0.80 against
a 0.23 base rate is a real 3.5-fold enrichment and makes it a usable **ranker for choosing what to
look at**. It is **not a probability to quote per pair**, and no fixed threshold is published off 30
positives.

### Metrics published in the last year that are NOT yet computed, and should be

**Einar, 2026-12-30: "It doesn't take time to calculate these, so you should include as many as
exist."** Every one of these is a function of the PAE matrix, the pLDDT vector and the coordinates,
so each costs milliseconds per pair once the fold exists — and that is the whole argument for
computing all of them rather than choosing one. **It is also the reason the retention rule below
keeps the top `confidences.json`, not only the model**: without the PAE matrix none of these can be
added later without refolding.

| metric | what it is | source |
|---|---|---|
| **ipSAE2** | 2026 rewrite of ipSAE: directional (align on A, score B), molecule-dependent direction for mixed pairs, fixed non-protein d0, valid alignment frames, inclusive PAE cut-off (<= 10 for polymers), 5 A heavy-atom contact gate | Dunbrack 2026, bioRxiv 10.64898/2026.11.02.763449; code `DunbrackLab/IPSAE2` |
| **ipSAE_d0chn, ipSAE_d0dom, and both directions** | the same score with d0 from the chain lengths, or from the residues with any interchain PAE below the cut-off, rather than per residue; plus `asym` A->B and B->A and their `max` | Dunbrack 2025 reference implementation `DunbrackLab/IPSAE` |
| **ipTM_d0chn** | ipTM recomputed from the PAE matrix with no PAE cut-off and d0 from chain lengths — a length-controlled ipTM, which is what a fragment screen needs | same |
| **actifpTM** | ipTM restricted to the confident part of the interface, so unstructured flanks stop dragging it down. Two models of the same motif-domain contact differing only in flank length get very different ipTM and similar actifpTM | Varga, Ovchinnikov and Schueler-Furman, Bioinformatics 41(3) btaf107 (2025), arXiv 2412.15970; in ColabFold |
| **Pinc** | mean contact probability: PAE is read as a sphere of positional uncertainty and the score is the fraction of it within a fixed radius (12 A) of the partner residue. Length-independent **by construction**, because only interface residues enter | Badonyi and Toth-Petroczy, Protein Science 2026, 10.1002/pro.70760; code `git.mpi-cbg.de/tothpetroczylab/Pinc` |
| **RL-ipTM** | ipTM restricted to the receptor-ligand interface instead of all chains. With two chains this is close to the `chain_pair_iptm` we already store; record it explicitly so the two are comparable | bioRxiv 10.64898/2026.07.04.736425 (Jul 2026) |
| **I-pLDDT at 4 A** | mean pLDDT over interface residues at a **4 A** contact cut-off. Our `if_plddt` uses a different cut-off, and I-pLDDT is the variant that beat model confidence and ipTM on TCR-pMHC | same |
| **pDockQ2max, and which pDockQ2** | the max of the two directional values; and record the variant, because the Dunbrack/ColabFold form (CB, union of both interfaces, counted once) and the `zhu2023` form (CA, scored chain only, contact-weighted) give different numbers for the same model | Zhu 2023; `foldmetrics` README |
| **mpDockQ** | the >2-chain form, needed only if a bait is ever folded with two partners at once | Bryant 2022 |
| **calibrated P(DockQ >= 0.23 / 0.49 / 0.80)** | threshold-specific **isotonic regression** of any one score onto the probability that the interface reaches each CAPRI level. Barely changes AUROC but cuts expected calibration error to about 0.01-0.03, and lets a selected set carry an **estimated number of correct interfaces** rather than a rank | Sagadinov, Viliuga and Elofsson, arXiv 2610.17108, 12 Oct 2026 (ML4Molecules) |

The last row is the one to build first, because **we already hold the only thing it needs**: 408
pairs with real DockQ. Fit `g_t(s) = P(DockQ >= t | s)` per threshold t in {0.23, 0.49, 0.80} with
any monotone isotonic fit, and the screen reports a calibrated probability instead of a bare score.
Two warnings from that paper, both of which apply to us: a **frozen** mapping transfers badly across
domains (theirs was worse than raw ipTM at the two lower thresholds on an external set), and
recalibrating on about 10 % of the local domain fixed it — so the mapping must be refitted on
Toxoplasma pairs before it is trusted on them, and on Ab-Ag their fit was already beating raw ipTM
at 50 models and saturated by 500-1,000. They also refit pDockQ2 on their own domain
(L = 2.0, k = 0.0195, x0 = 40.22, b = -0.659 against the published 1.31 / 0.075 / 84.733 / 0.005),
which is the same lesson: the sigmoid parameters are domain-specific.

**One contradiction to keep in view rather than resolve by preference.** On their external set
ipSAEmax gave the **strongest** AUROC of every score tested (0.911, 0.894, 0.892 at the three
thresholds); on our own 408 pairs `ipsae_10` has a Spearman of -0.03. Both can be true, because
AUROC asks whether a score separates good from bad and Spearman asks whether it orders them. It
means ipSAE stays in the table as a **detector** and interface pLDDT remains the **ranker**, and
that the local benchmark, not the literature, decides which column a decision is taken on.

**Implementation.** `foldmetrics` 0.2.2 (PyPI, 4 Nov 2026, `github.com/ChiaChunL/foldmetrics`,
BSD-3) computes ipSAE, ipSAE2, pDockQ, pDockQ2 in both variants, LIS, ipLDDT, iPAE and DockQ in one
pass, and reports that it matches `ipsae.py` digit for digit at cut-offs 10/10, ColabFold to 1e-5,
the official DockQ v2 package to 1e-4 and the IPSAE2 reference to 1e-12 on 326 real models. That
makes it the cheapest route to most of this table, but it needs a Python environment, and new
environments are Einar's call ([[conda-env-constraints]]) — so either ask, or vendor the formulas
into `cofold_screen.py`, which is the safer option for the ones already validated there. **Do not
re-derive a formula from memory**: Pinc and actifpTM are in this table from their abstracts and from
secondary citations, their exact equations have not yet been read (bioRxiv rate-limited every
request on 2026-12-30 and both publisher pages refused), and a guessed sigmoid is worse than no
column.

**Published thresholds, for the fields that have them.** pLDDT > 90 very high and 70-90 confident;
ipTM/pTM > 0.8 confident, 0.6-0.8 ambiguous, < 0.6 likely wrong (Evans 2021); pDockQ > 0.23
acceptable, > 0.5 confident (Bryant 2022); pDockQ2 read on the DockQ classes 0.23 / 0.49 / 0.80
(Zhu 2023); LIS about 0.2 as an interaction cut-off (Kim 2024); ipSAE has **no published universal
cut-off**. Keep them published rather than fitted, so the decoy-based false discovery rate stays
meaningful.

**And a bound on what any of them can do.** An oligomeric-state study found that ipSAE, pDockQ,
pDockQ2 and LIS do **not** improve the call for well-predicted proteins, and a 2026 standardised
benchmark of open-source co-folding models found that every model keeps some **high-confidence
decoys** after the antigen is swapped for a non-cognate one. The decoy arm is therefore not optional
in either screen, however many metrics the table grows.

### Storage, which is what actually binds

The AlphaFold session measured one typical pair at **33 MB**: `_data.json` (the MSA) 9.5 MB (29 %),
six `confidences.json` at 3.7 MB each = 22.3 MB (68 %), six `model.cif` at 0.43 MB each = 2.6 MB
(8 %). There is **no pruning script anywhere in that tree** — nothing has ever been deleted, which
is how `af_output` reached 684 GB over 13,780 entries against 53 GB free on mnt1.

Once `fold_features.py` has run, the 67 fields are in the CSV. Keep per pair the top-ranked
`model.cif` (0.43 MB) **and the top `confidences.json` (3.7 MB)**, because that is the PAE matrix
every metric in the table above is computed from; drop the other five samples and the MSA JSON.
That is 4.1 MB a pair rather than 33 MB — 8,000 pairs becomes **33 GB, not 400 GB**.

Two cautions, both of which cost a refold if ignored:

* `_data.json` holds the MSA and is what makes a refold cheap. It is keyed **per chain**, and these
  screens reuse baits heavily, so cache MSAs **once per chain outside the per-pair directory**
  before deleting anything, or the MSA cost is paid again on every refold.
* **Score before pruning.** `iptm_sample_sd` and `n_samples` need all five samples present.

### Do not refold what is already folded

`reports/computed_pairs.csv` in the af3_folding directory is the deduplication list: **6,162 rows**
(verified 2026-12-30), columns `bait_acc,bait_start,bait_end,host_acc,host_start,host_end`.
Subtract it from any candidate list before queueing. It covers **247 bait fragments from 137
Toxoplasma bait accessions against 185 host protein fragments**, out of 11,453 jobs with a model
(6,446 bait-host co-folds before removing timestamped re-runs, 1,244 PDB benchmark, 329 crosslink,
160 decoy peptide).

**Both sides are fragments with residue ranges, not full-length chains.** A screen that co-folds
full-length proteins is not running the same job and will not deduplicate by accession alone — which
is the other reason the segment table below is shared between the two screens.

**There are zero Toxoplasma-versus-Toxoplasma pairs.** So instruction 141, host-facing binding,
overlaps heavily with what is already done, and instruction 142, bait against pull-down partner,
overlaps with **nothing**: all of it is new work.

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
