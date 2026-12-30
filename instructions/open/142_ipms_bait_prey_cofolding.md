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

## WHERE THE SCREEN STARTS (Einar, 2026-12-30)

**Start with the 10 most highly enriched proteins in each screen, and with the top 10 % or the top
10 — whichever gives more targets — of the proteins that come down with the bait and not with the
control.** Per screen means per project x condition x bait, so a bait tagged in two conditions
contributes two sets and a pair seen in both is folded once.

Measured on the two tables on 2026-12-30:

| | conditions | baits | rows | unique pairs |
|---|---|---|---|---|
| top 10 most enriched, set (a) | 51 | 31 | 433 | **398** |
| top 10 or top 10 %, set (b), controls excluded | 321 | 258 | 2,880 | **2,687** |
| union | | | | **3,037** |

That is **3,037 pairs over 1,591 unique chains** — 38 % of the 7,983-pair union, and the MSA work
drops from about 3,000 chains to 1,591.

Two honest notes on the rule as given:

* **The 10 % branch almost never fires.** Pull-downs here are short: the median condition has 14
  preys past the control and the largest has 113, so 10 % beats 10 in only **2 of 321** conditions,
  and 103 conditions have 10 preys or fewer, meaning the whole list is taken. The rule is
  implemented as stated, but what it mostly does is cap the handful of very large pull-downs.
* **Set (b) here excludes the conditions whose own name marks them a control** (589 of 7,438 rows,
  leaving 6,849). An untagged control IP appearing as a bait in its own right is not a pull-down
  partner of anything.

Rank set (a) by `z` and set (b) by `z` as well, since that is the only ordering either table carries
(`bait, prey, project, condition, z`). If the STRING discrepancy below turns out to be an identifier
fault rather than noise, re-rank set (a) after the fix and before folding.

## WHAT TO DO

1. **Resolve the STRING discrepancy** for set (a) first. If it is an identifier mapping fault, fix it
   and re-grade; if the set is genuinely unvalidated, fold set (b) only and say so.
2. **Prune before folding, by evidence rather than by taste.** Collapse a pair seen in several
   conditions to one fold. Drop pairs where neither protein has a confident structure. Rank by the
   evidence that is cheap: reproducibility across conditions and projects, z, and whether the pair is
   already in STRING or the crosslinking interactome ([[starpath-crosslink-resource]]), which gives a
   positive control set that must come back right.
3. **Fold in waves, each with its controls.** Wave 0: the 3,037 pairs of the starting set above,
   with the pairs carrying published structural or crosslink support folded first inside it as
   calibration. Wave 1: the rest of the reproducible novel pairs. Wave 2: everything else, only if
   the earlier waves show the screen separates true from false.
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
interface PAE.** It does, and it answered on 2026-12-30. The writer is **`fold_features.py`** in
`/media/carruthers/mnt3/claude/toxoplasma_projects/af3_folding`. **Call it; do not re-parse output
trees.**

```
AF3_OUT=/path/to/your_output python3 fold_features.py <queue.csv> <out.csv>
```

It takes a queue CSV with a `job` column (the output directory name) and writes **one row per pair**,
not per seed; `AF3_OUT` is overridable precisely so another session can score folds written
elsewhere. Reference output: `reports/features_master.csv`, **67 columns x 1,571 rows** (verified
2026-12-30). `fold_features.py` emits **66 feature columns** plus whatever metadata the queue
carries, so the width of the file depends on the queue — do not quote a single total. The scoring thresholds, decoy FDR, positive-control recovery and the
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

### ipTM cannot rank. Interface pLDDT can. And the two regimes must be read apart.

Recomputed independently from `reports/dockq_benchmark.csv` on 2026-12-30. Spearman against true
DockQ over all 408 pairs, then over only the **382 already-acceptable** models (DockQ >= 0.23), and
AUROC at the three CAPRI thresholds:

| metric | rho, all 408 | rho, acceptable only | AUROC >=0.23 | >=0.49 | >=0.80 |
|---|---|---|---|---|---|
| `if_plddt` | **+0.502** | **+0.394** | 0.991 | 0.989 | 0.971 |
| `pdockq2` | **+0.473** | **+0.360** | 0.994 | 0.990 | 0.974 |
| `iptm` | -0.014 | **-0.255** | 0.984 | 0.984 | 0.832 |
| `ipsae_10` | -0.028 | -0.238 | 0.970 | 0.971 | 0.831 |
| `iLIS` | -0.033 | -0.244 | 0.968 | 0.894 | 0.804 |
| `pdockq` | -0.192 | -0.383 | 0.864 | 0.785 | 0.583 |
| `pae_min` | -0.585 | -0.478 | 0.004 | 0.044 | 0.176 |
| `n_contacts` | -0.519 | -0.478 | 0.264 | 0.240 | 0.193 |

`pae_min` and `n_contacts` are inverted by construction, which is why their AUROC is near zero and
their Spearman negative; read their sign, not their magnitude.

**`pdockq` is worse than ipTM in the regime that matters.** It is -0.192 over all 408 pairs but
**-0.383 among acceptable models**, so it gets *more* strongly inverted as the models get better.
It is not a score here under any reading.

**All of these are tie-averaged rank correlations, and that is not a detail.** `dockq_benchmark.csv`
is full of ties — 366 of 408 `pae_min` values and 344 of 408 `n_contacts` values — because AlphaFold
writes PAE at low precision and contact counts are integers. Ranking by sort order and giving tied
values distinct ranks biases the correlation toward zero: it put `pae_min` at -0.497 instead of
-0.585, `n_contacts` at -0.455 instead of -0.519, and ipTM acceptable-only at -0.232 instead of
-0.255, while leaving the tie-poor metrics unmoved to three decimals. Any recomputation of this
table averages tied ranks.

**The all-408 figure for ipTM is a mixture of two regimes and must not be quoted on its own.** The
near-zero -0.014 is a positive detection signal across the 26 catastrophic failures cancelling a
negative ranking signal across the 382 successes. Among models that are already acceptable, ipTM is
not merely uninformative but **mildly anti-correlated with quality at -0.26**, and ipSAE and iLIS
behave the same way. `if_plddt` and `pdockq2` are the only families that stay **positive in both
regimes**, and that, rather than the mixed correlation, is the reason they are the ranker.

### The length-controlled ipTM does not work, and the reason is saturation

All 408 pairs were re-scored with the new columns on 2026-12-30. Tie-averaged Spearman, and AUROC at
the hardest threshold:

| metric | rho, all | rho, acceptable | AUROC >=0.80 |
|---|---|---|---|
| `if_plddt` | **+0.502** | **+0.394** | 0.971 |
| `if_plddt_heavy5` | +0.489 | +0.380 | 0.970 |
| `pdockq2max` | +0.486 | +0.375 | 0.972 |
| `if_plddt_heavy4` | +0.483 | +0.372 | **0.975** |
| `pdockq2` | +0.473 | +0.360 | 0.974 |
| `ipsae_d0dom_max` | -0.035 | -0.246 | 0.832 |
| `iptm_d0chn` | -0.034 | -0.246 | 0.830 |
| `ipsae_d0chn_max` | -0.030 | -0.242 | 0.834 |
| `ipsae_10` / `ipsae_d0res_max` | -0.028 | -0.238 | 0.831 |
| `iptm` | -0.014 | -0.255 | 0.832 |

**`iptm_d0chn` gives no gain over ipTM — a clean negative, not an untestable one.** I first argued
that this benchmark might lack the length spread the column was built for. It does not, and three
checks settle it: `len_total` runs 141 to 768 with a median of 566 and `len_min` 58 to 384 with a
median of 258; the confound is present, at Spearman(`len_total`, `iptm`) = **-0.265**; and the
control is doing its job, since Spearman(`iptm`, `iptm_d0chn`) = **+0.893**, not 1.0, so removing the
length dependence genuinely reorders the pairs. The confound exists, the control removes it, the
ranking changes, and quality prediction does not improve. **So ipTM failing to rank is not a length
artefact — it is saturation, and removing the length dependence does not un-saturate it.** Write it
that way.

Every d0 variant lands within 0.02 of plain ipTM on all three measures: what d0 is derived from —
chain length, interface domain, or the residues passing the cutoff — changes nothing. The ipSAE
direction split is near-dead too: the median |`_ab` - `_ba`| is 0.034 and it exceeds 0.05 in only 18
of 408 pairs, so the asymmetry is not where the missing signal is either.

**Keep `iptm_d0chn` in the schema anyway, but never as the answer to the length confound.** It now
costs nothing, and one regime really is untested: these screens fold fragments down to 30 residues,
below the 58-residue minimum on this benchmark, against full host domains. Nobody should expect it
to rank.

**What the paired bootstrap says** (2,000 resamples on the same pairs, run twice on 2026-12-30 by
two sessions with different seeds, agreeing to the third decimal in both directions; scored file
`reports/dockq_benchmark_extended.csv`, 408 rows). `pdockq2max` against `pdockq2` is
**+0.0130 [+0.0007, +0.0258]** over all pairs and **+0.0158 [+0.0010, +0.0328]** among acceptable
models. Pairing on the same pairs is what made that visible at all, and it should still be written
down honestly: the lower bound is touching zero, the one-sided p is about 0.018 before any
correction, roughly twelve metrics and four paired comparisons were screened on this one 408-pair
set (Bonferroni over the four alone puts it near 0.07), and +0.013 is about 2.5 % of the signal
`if_plddt` already carries at +0.502. `pdockq2max` is therefore no worse than `pdockq2` and
probably trivially better **on the benchmark**. **Do NOT act on that: the full re-score below shows
both columns are constants on the real corpus, so the gain was real and irrelevant.**

Two things that looked like improvements are not: `if_plddt_heavy4` has the best AUROC at the 0.80
threshold (0.975) but is **not** a better ranker than plain `if_plddt`
(-0.0185 [-0.0439, +0.0041], if anything slightly worse), and `if_plddt` against `pdockq2max` is not
distinguishable (+0.0153 [-0.0157, +0.0515]). **Plain `if_plddt` remains the column to sort on**, on
the ground that it is no worse and simpler.

### The result that matters: raw measurements keep their resolution, fitted composite scores do not

**This supersedes the earlier "interface-derived versus global-confidence" split, which held on the
408-pair benchmark and does NOT transfer to the real corpus.** All 7,995 two-chain folds were
re-scored on 2026-12-30 (`reports/features_all_extended.csv`: 6,446 screen folds, 414 benchmark, 176
crosslink, 160 decoy peptide, 799 other). On the 6,446 screen folds — the share of folds crowded into
the bottom tenth of each score own range, and the interquartile spread as a fraction of that range,
verified independently:

| column | share at the bottom | IQR / range |
|---|---|---|
| `pae_min` | 0.052 | **0.332** |
| `iptm` | 0.125 | 0.174 |
| `if_plddt_heavy4` | 0.012 | 0.135 |
| `n_contacts` | 0.264 | 0.133 |
| `if_plddt` | **0.013** | 0.133 |
| `contact_density` | 0.013 | 0.106 |
| `iLIS` | 0.765 | 0.087 |
| `iptm_d0chn` | 0.471 | 0.083 |
| `ipsae_10`, `ipsae_d0dom_max` | 0.79-0.89 | 0.014 |
| `pdockq2max` | 0.967 | 0.007 |
| `pdockq2` | **0.975** | **0.006** |

**`pdockq2` and `pdockq2max` put 97 % of the corpus in the bottom decile with an interquartile spread
of 0.006. They are constants here.** pdockq2 is interface-derived and it collapses harder than
anything else measured, which is what kills the earlier split.

**The mechanism is confirmed rather than inferred, and it is not a bug.** pDockQ2 pushes
`if_plddt x pae_norm` through a sigmoid centred at 84.733. That input has a median of **96.7** on the
benchmark — sitting on the centre of the curve — and **11.9** on the screen, with 96.9 % of folds
more than 40 units below the centre. The upstream cause is interface pLDDT itself: median **98.1** on
the benchmark against **62.9** on the screen, because the benchmark is built from solved complexes
whose interfaces are near-perfect and the screen interfaces are not. pDockQ2 is being evaluated 70+
units outside the range it was fitted on, where its output is pinned regardless of input. **A
calibrated score used outside its calibration.**

So the distinction that survives on real data is **raw measurements against squashed composite
scores**, not interface against global:

* **Keep their resolution — direct readings.** `pae_min` (the widest spread of anything at 0.332),
  `if_plddt`, `contact_density`, `n_contacts`.
* **Lose the information — anything pushed through a curve fitted on solved complexes**, whichever
  family it belongs to: pDockQ, pDockQ2, and the ipSAE family at 0.014, which cannot order the corpus
  either.

**Rank on `if_plddt`. Do NOT rank on `pae_min`.** `if_plddt` is the best single feature on the
benchmark *and* on the corpus population, and it is the one column supported in both regimes.
`pae_min` has the widest spread of anything (0.332) and the **worst average precision of the ten
features** on the corpus (0.403 against 0.579), so it is a **diagnostic, not a ranker** — a case where
spread is not merely insufficient but actively misleading.

**What on-corpus support actually exists** (`reports/calibration_model_comparison.json`, fitted on
screen folds rather than on the redocking benchmark; verified independently). Single-feature AUC and
average precision: `if_plddt` **0.807 / 0.579**, LIS 0.753 / 0.567, iLIS 0.751 / 0.548, `pdockq2`
0.741 / 0.568, `pae_min` 0.738 / **0.403**, cLIS 0.737 / 0.489, `plddt_if_minus_bulk` 0.722 / 0.498,
`ipsae_10` 0.705 / 0.565, `iptm` 0.698 / 0.490, `LIA_frac` 0.677 / 0.452.

**It is weak support and must always be quoted with its size**: 30 positives and 102 negatives across
**11 baits**, one bait supplying 7, grouped by bait, so the effective sample is 11 clusters rather
than 132 rows, and the labels are crosslink-derived — a crosslink shows two lysines were close, not
that the proteins interact. Note too that `pdockq2` scores 0.741 on this subset while being a
near-constant corpus-wide, which is either small-sample noise or a subset that happens to span a
usable part of the range, and is a further reason to distrust any figure from 30 positives. **And the
sample cannot resolve which feature is best.** On-corpus single-feature AUC runs **0.68 to 0.81 across
all ten with overlapping intervals at 30 positives**; `if_plddt` is top on both AUC and average
precision but **not distinguishably so** — the paired bootstrap on this same data gave a difference in
average precision of -0.046 with an interval of -0.149 to +0.035, explicitly not distinguishable at
this size, and that applies to ranking one single feature above another just as much as to ranking
models. So `if_plddt` is a **reasonable default because it is top on both populations and keeps its
spread, not because the corpus shows it beating the alternatives**: the runner-up (LIS, 0.753 / 0.567)
is 0.05 away with overlapping intervals, not far behind. Anyone choosing a column should know that.

**The two regimes are not the same population, and that is the general lesson.** Benchmark interfaces
are median 98.1 pLDDT, the corpus 62.9. Any value fitted on solved complexes is checked against the
corpus distribution before use — **and a fitted transform fails differently from a fitted threshold,
so they get different treatment**:

* **A fitted TRANSFORM destroys ordering outside its range.** Every input maps to the same output and
  no cut-off anywhere recovers the information. Presume it **unusable** until the range of its input
  on this corpus is confirmed. pDockQ and pDockQ2 are in this category and are unusable here.
* **A fitted THRESHOLD on a raw measurement only misplaces the cut.** The score still orders
  correctly, the line is simply in the wrong place. Presume it **misplaced and refittable** on local
  data; the ranking was never lost.

So the published cut-offs in this instruction are not all in question the same way: those that publish
a transform are out, those that publish a line on a raw measurement stay in with the line moved. It also still predicts that **ipSAE2, Pinc and actifpTM will not help
much**: ipSAE2 is in the family that sits at 0.014 here, and Pinc and actifpTM are both fitted
composites of exactly the kind that collapsed. They stay unimplemented, and installing `foldmetrics`
for them has lower value than this morning.

**Equally, do not quote the AUROCs as evidence the metrics are good.** The DockQ distribution here
is median 0.923 with a first quartile of 0.839 and only 26 of 408 below 0.23, and the failures are
catastrophic (ipTM around 0.15-0.21), so almost anything separates them. These AUROCs measure
separation of catastrophic failures from everything else, which is an easy task and **not the task
either screen faces**: a screen is asked to order plausible candidates, which is the
acceptable-only column.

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

**The last row is listed, NOT planned, and here is why it cannot be fitted yet.** I first wrote that
it should be built first, since `dockq_benchmark.csv` is the only labelled set either project has.
The AlphaFold session showed that set is the wrong **shape** for it, and the counts confirm it: 382
of 408 pairs are positive at DockQ >= 0.23, 378 at >= 0.49 and 362 at >= 0.80. Fitting
P(DockQ >= 0.23) therefore means fitting a near-constant 0.94 against 26 negatives, and the
advertised calibration error of 0.01-0.03 is reachable by predicting the base rate and learning
nothing. A redocking benchmark built from solved complexes is, by construction, mostly successes, so
it cannot calibrate a probability of success. What it would need is decoys spanning the failure
range: there are 160 decoy-peptide jobs and 112 plus 248 hard negatives in
`reports/features_hardneg.csv` and `features_hardneg2.csv`, but **none carries a DockQ label**,
because none has a native structure. The labelled axis and the negative-rich axis are disjoint in
this project. So the calibration waits on a labelled set that does not exist — and the Elofsson
warning cuts the same way, since a frozen mapping transferred badly and needed refitting on about
10 % of the local domain, and our local domain is Toxoplasma fragment against host fragment, where
there are **no DockQ labels at all**. They also refit pDockQ2 on their own domain (L = 2.0,
k = 0.0195, x0 = 40.22, b = -0.659 against the published 1.31 / 0.075 / 84.733 / 0.005), which is
the same lesson in miniature: the sigmoid parameters are domain-specific, so none of the published
cut-offs should be assumed to hold here without a labelled check.

**The apparent contradiction with the literature resolves, and is worth stating so nobody reopens
it.** On an external set ipSAEmax gave the strongest AUROC of every score tested (0.911, 0.894,
0.892); on our own benchmark `ipsae_10` reaches AUROC 0.970 at the acceptable threshold while its
Spearman among acceptable models is -0.24. These agree. AUROC asks whether a score separates good
from bad, Spearman whether it orders them, and ipSAE answers the first well and the second not at
all. So ipSAE and ipTM stay in the table as **detectors**, interface pLDDT and pDockQ2 are the
**rankers**, and a decision says which of the two questions it is asking before it picks a column.

**Implementation** (and see the families result above, which lowers the expected gain from all of
this). `foldmetrics` 0.2.2 (PyPI, 4 Nov 2026, `github.com/ChiaChunL/foldmetrics`,
BSD-3) computes ipSAE, ipSAE2, pDockQ, pDockQ2 in both variants, LIS, ipLDDT, iPAE and DockQ in one
pass, and reports that it matches `ipsae.py` digit for digit at cut-offs 10/10, ColabFold to 1e-5,
the official DockQ v2 package to 1e-4 and the IPSAE2 reference to 1e-12 on 326 real models. That
makes it the cheapest route to most of this table, but it needs a Python environment, and new
environments are Einar's call ([[conda-env-constraints]]) — so either ask, or vendor the formulas
into `cofold_screen.py`, which is the safer option for the ones already validated there. The
**most of this is already done — Einar approved extending the scorer on 2026-12-30, so do not write a
parallel one.** `fold_features.py` now writes **17 further columns** (backup
`fold_features.py.bak_20261230`), and the regression check is clean: the new `ipsae_d0res_max`
reproduces the existing `ipsae_10` exactly. They are `iptm_d0chn` (the length-controlled ipTM, and
the reason to want it: every job in these screens is a fragment and length confounds nearly every
interface metric); `ipsae_d0res_ab/_ba/_max`, `ipsae_d0chn_ab/_ba/_max` and
`ipsae_d0dom_ab/_ba/_max`, exposing both directions and all three d0 choices;
`if_plddt_heavy4`/`n_if_res_heavy4` and `if_plddt_heavy5`/`n_if_res_heavy5`, interface pLDDT over
real heavy-atom contacts at 4 A and 5 A; and `pdockq2_a`/`pdockq2_b`/`pdockq2max`. Cost measured at
about **1 to 1.5 seconds per fold** (1 s on 400-residue crosslink pairs, nearer 1.5 s on the
benchmark), peak 242 MB, heavy-atom contacts chunked at 2,048 atoms, so re-scoring all 13,780
existing folds is about **6 hours** of one idle core and no GPU at all.

**Label the pDockQ2 variant correctly.** The existing `pdockq2` column is the Dunbrack/ColabFold
form: CB, the union of both interfaces, each contact counted once. The new `_a`/`_b` columns score
one chain interface at a time, which is the asymmetry the `zhu2023` form introduces, but they are
**not** zhu2023, because that code has no CA-only contact map. Do not call them zhu2023 anywhere.

**ipSAE2, Pinc and actifpTM are deliberately NOT implemented**, in that scorer or here, and the code
says so. **Do not re-derive a formula from memory**: Pinc and actifpTM are in this table from their abstracts and from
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

### One test that was run and must NOT be used

A detection check comparing the screen folds against the 160 decoy peptides was run on 2026-12-30
and is **discarded as a bad design**, with its numbers (best AUROC 0.595, several below 0.5) recorded
here only so nobody re-derives them and believes them. Two faults, either sufficient: the screen set
is **not a positive class** — it is mostly unknowns and probably mostly non-binders — so this was
never positives against negatives; and the decoy peptides differ systematically from
bait-against-host-fragment pairs in length and composition, so any separation could be that instead.
It says nothing in either direction.

### What is NOT done behind these numbers (stated 2026-12-30, so nobody reads them as complete)

Every figure above is measured, but the data under them is partial, and four instruction files now
cite it:

* The main co-folding screen stands at **4,724 of 40,675 pairs**, with 13,780 fold directories on
  disk.
* The re-score **has** now been run (2026-12-30): all **7,995 two-chain folds** carry the 17 new
  columns in `reports/features_all_extended.csv`, and it is what overturned the pDockQ2 conclusion
  above. The remaining fold directories are not two-chain jobs and are unscored.
* The 684 GB retention problem is **diagnosed, not fixed**: nothing has been pruned and mnt1 is still
  at 99 % with 53 GB free.
* **293 of 8,140 TGME49 genes still have no structure**, 209 of them unreachable by accession.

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
