# 142. Co-fold every IP-MS bait with the proteins it pulls down

**Einar, 2026-12-30, high priority.** For every immunoprecipitation mass-spectrometry experiment in
the corpus, fold the bait together with (a) all of its significantly enriched proteins, and (b) the
proteins that come down with the tagged protein of interest but not with the control. Two candidate
sets, deliberately, because they are built on different evidence and they barely overlap.

## STATE (measured 2026-12-30 on `/media/carruthers/mnt2/parascape/ms_enrichment`)

**Set (a), significantly enriched** (`pairs.parquet`, z >= 2.00): 1,246 rows over **24 projects, 51
conditions, 31 baits and 932 preys**, giving **1,094 unique bait-prey pairs**; median 17 preys per
bait, maximum 238.

**Set (b), in the pull-down but not the control** (`pairs_v1_with_controls.parquet`): 7,438 rows,
**283 baits, 2,940 preys, 7,060 unique pairs**.

**They overlap in 171 pairs.** The union is **7,983 unique pairs**.

**One thing to settle before folding anything.** Set (b) validates and set (a) does not. Against
STRING measured pairs, set (b) sits at 0.38 % with a **9.3-fold enrichment over the same-bait
random-prey control** (`grading_v1_with_controls.csv`); set (a) has a share of **0.000** — not one
of its 1,094 pairs is a STRING measured pair (`grading.csv`). Either the z >= 2 set is mostly noise,
or its identifiers are not mapping to the reference. That is a one-afternoon question and it decides
whether set (a) is worth a single GPU hour.

## WHAT THIS COSTS, measured rather than guessed

* **GPU.** The stopped run managed a median of **191 s per fold** (29 consecutive fold logs in
  `mnt2/af3_queue/logs`), but those were mostly single chains and bait fragments of 200-500
  residues. A two-chain fold of two full-length proteins is several times that; plan on 10-15
  minutes. At 12 minutes, the 7,983-pair union is about **1,600 GPU hours**, roughly 66 days of
  solid card time, on a card shared with spaCR. An unfiltered screen is therefore not on.
* **Disk, which binds first.** `mnt1/af3/af_output` holds **684 GB over 13,780 outputs**, about
  **50 MB each**; individual complexes run 160-276 MB. 8,000 pairs is therefore **~400 GB**, against
  **55 GB free on mnt1** today. Nothing can start until that is answered, and the answer is probably
  to keep only the ranked model and the scores per pair, not the full output tree.
* **MSAs.** About **3,000 unique chains** (283 baits + 2,940 preys). One MSA per chain, reusable
  across every pair that chain appears in, on the CPU. Watch the jackhmmer memory hazard
  ([[af3-jackhmmer-oom-hazard]]): stock HMMER has no `--seq_limit` and a single run reached 118 GB.

## WHAT TO DO

1. **Resolve the STRING discrepancy** for set (a) first. If it is an identifier mapping fault, fix it
   and re-grade; if the set is genuinely unvalidated, fold set (b) only and say so.
2. **Prune before folding, by evidence rather than by taste.** Collapse a pair seen in several
   conditions to one fold. Drop pairs where neither protein has a confident structure. Rank by the
   evidence that is cheap: reproducibility across conditions and projects, z, and whether the pair is
   already in STRING or the crosslinking interactome ([[starpath-crosslink-resource]]), which gives a
   positive control set that must come back right.
3. **Fold in waves, each with its controls.** Wave 1: the pairs with published structural or
   crosslink support, as calibration. Wave 2: the reproducible novel pairs. Wave 3: the rest, only
   if the first two waves show the screen separates true from false.
4. **Keep only what is read.** Per pair: the ranked model and the 50 scored fields of
   `parascape/cofold_screen.py` (below), then discard the output tree, or the 400 GB above becomes
   real.
5. **Run it through `mnt2/af3_queue`** with the MSA on the CPU and the fold on the GPU at a priority
   below spaCR, as the queue already does.

## HOW TO KNOW IT WORKED

The known complexes in the corpus come back as complexes: the MYR translocon (MYR1 with MYR2 and
MYR3), the dense-granule and rhoptry complexes already in the pull-downs, and any pair carried by
the crosslinking interactome. Interface ipTM on those sets the cut-off for everything else. A
screen that cannot separate them from the same baits paired with random preys of the same size and
abundance is not ready, and that random-prey set is the negative control to fold alongside.

## TRAPS

* A pull-down is not a binary partner list: abundance and stickiness drive a great deal of it. The
  same-bait random-prey control exists for exactly this reason and must be folded, not assumed.
* ipTM on a pair of large multi-domain proteins is weak evidence on its own; the contact residues
  are the thing to carry forward, because they are what an experiment can test.
* Einar stopped the large folding run on 2026-11-25 and says himself when folding restarts
  ([[af3-folding-run-control]]). This instruction prepares the queue; it does not start it.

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
