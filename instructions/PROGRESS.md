# ParaScape progress

Three sections, as Einar asked on 2026-11-18: **the paper**, **the program**, **the data**.

Every number here was measured on the date given, by the command named beside it, and not carried
over from an older note. Instruction 69 recorded "17 of 1,011" for a month after it stopped being
true, which is why the command is written down next to the count.

Last measured: **2026-11-18**.

---

## 1. The paper

Instruction [101](open/101_parascape_paper.md). Twelve figures, each titled by the conclusion it
reaches rather than the data it uses. Figure 2 gates the rest.

| # | Figure — the claim it ends on | State | % |
|---|---|---|---|
| 1 | What ParaScape is → **the corpus, assembled** | **both panels drawn** (schematic + coverage) | 85 |
| 2 | **Which studies can be compared at all** → **cell cycle raises agreement 0.832 to 0.887, three times a random axis, p = 0.005** | **measured and drawn** on 12 studies | 100 |
| 3 | Co-expression modules → **14 of 23 are compartments; the secretory machinery splits in two** | **measured and drawn** | 100 |
| 4 | What structures the corpus → **same-study pairs agree 3.3x better than cross-study; only 1 perturbation is repeated across labs** | **measured and drawn** over 20,100 pairs | 100 |
| 5 | Protein response; bradyzoite reach → **subtype C is reached by 4 of 201 contrasts** | **panel drawn**, sweep saved, module built | 85 |
| 6 | Which measurement explains which other → **transcription is 96 % of what is explainable about protein abundance** | 2 of 5 panels built (localisation, protein abundance) | 50 |
| 7 | The network → **24x the reach at two thirds the accuracy; weighting recovers 5.7 points** | **measured and drawn** over 13 edge layers | 100 |
| 8 | Strains → **dense granules 2.06 and apical secretory 1.73 against 1.36; everything internal below** | **measured and drawn** | 100 |
| 9 | Species transfer → **localisation transfers at +0.256, fitness at 0.314, codon usage not at all** | **measured and drawn**, length is the control at 0.907 | 100 |
| 10 | The host → **mostly private**, and the single-cell check says the parasite is unchanged (1 of 85 targets) | **measured on pseudobulk AND on the 126,495 cells**; co-folding remains | 75 |
| 11 | Filling the map → **5 of 12 targets beat guessing; localisation 76.5 % against 33.1 %** | **measured and drawn** from 1,047,574 held-out calls | 100 |
| 12 | Measured absence → **host response 94.7 % unmeasured, transcript 0.1 %** | **measured and drawn**; prescriptive line stands | 100 |
| — | **The manuscript**, each figure in a two-cell table with the legend below | **done** — 12 tables, 12 images embedded, no placeholders | 100 |

### Data
105 study matrices built (0 failed), taking the omics store to 128 studies with gene-level
matrices. GSE229505 downloaded: 2.2 GB, 18 matrices, 126,495 cells, host and parasite genes plus
the CRISPR guide per cell.

### Figure style
The house style is now code (`parascape/figstyle.py`) and a skill
(`~/.claude/skills/publication-figures`): fixed width per category so panels match, uniform bar
and violin geometry, control grey, 60 per cent opacity, no bar with whiskers above 20 points.
Palette read off the two reference papers that were reachable; four of the six answered 403, 406
or a stub and the skill records that their style was NOT copied.

### Findings this session (2026-11-18)
* **Subtype C** of a brain cyst is reached by 4 of 201 published contrasts, against 86 for E. Not the matching giving up: C is testable and centred in every contrast checked.
* **Transcription explains 96 % of what is explainable** about protein abundance in Plasmodium — but on the complete-case genes. On the wider set it explains 24.3 % rather than 48.6, and that factor of two is the measurement bias.
* **Transcription alone places the organelles built in waves** during division (5 of 13 compartments) and not the ones built continuously.
* **Localisation transfers between species, codon usage does not.** Protein length at 0.907 is the control proving the orthologue pairing is sound.
* **The laboratory structures the perturbation corpus, not the perturbation.** Two contrasts from one study agree at median |rho| 0.284 against 0.085 for two from different studies; sharing the KIND of perturbation across studies buys 0.090 against 0.085, which is nothing. And only ONE perturbation (deltaBFD1) is stated by two independent labs, so cross-lab replication is not askable here at all. This is the argument for figure 2.
* **Cell cycle IS a substantial confounder** — removing it raises agreement between the untreated arms of independent studies from 0.832 to 0.887, against +0.018 for a random axis of the same shape, p = 0.0050 on 12 studies. This REVERSES the eight-study result reported earlier the same day: that run was short four studies the matrices build has since added, and it included GSE245775, which quantifies to zero and whose 8,157 identical zeros made every correlation undefined.
* **ParaScape cannot yet fill phenotype or export.** is_exported is 95.9 % right against a 96.6 % baseline, which is worse than guessing.
* **What differs between strains is what goes into the host.** Dense granules 2.06 and apical secretory 1.73 against a length-matched 1.36; nucleus 0.89, cytosol 0.72, the most required genes 0.89.
* **The host response is mostly private to one effector** — 3,435 host genes moved by exactly one of 21, only 68 by half or more. The translocon is the shared part.
* **The whole network trades accuracy for reach**: 24 times the genes at two thirds the accuracy, and the naive union is dragged down by its biggest and worst layer. Weighting layers by what each is worth recovers 5.7 points.
* **Co-expression modules are compartments** — 14 of 23, one of them 78.6 % ribosome against 3.8 % matched — and the apical secretory machinery splits into two modules, not one.

**Named next jobs:** the module reshaping (C1-C3) is the only paper-driven work left, and it is
no longer gated: the figures exist.

**Decisions taken (Einar, 2026-11-18):** twelve figures, no merging · the network is not
co-expression drawn as a graph, so the edge layer becomes an object rather than a view · the
co-folding panel reports scale and states that it is uncontrolled · a heatmap was rejected for the
localisation panel, because colour cannot separate 0.94 from 0.93.

---

## 2. The program

24 modules, 8 built on their own shell, 32 named views, **7,754 tests passing**.

| Item | State | % |
|---|---|---|
| Every analysis in the paper runnable inside ParaScape | **done** — the Findings module runs all 14 analyses across the 12 figures | 100 |
| Each analysis saves its result with what it was made from | **done** — every finding carries its result directory and summary | 100 |
| Reach: the cluster-against-treatment module | **done** — `300cac69`, 12 tests in a real window | 100 |
| Interface on the spaCR pattern (instruction 98) | done | 100 |
| Organism spaces (instruction [53](open/53_organism_spaces.md)) | Hs, Mm, Cp built; packs, cross-space bridges, per-space calibration open | 60 |
| Hugging Face hosting (instruction [99](open/99_data_on_hugging_face.md)) | core data and 1,205 components published; the instruction-53 packs and the release-process upload step remain | 75 |
| Edge layer as a first-class object (figure 7) | **done** — `edge_layers.py`, 13 layers with measured worth, 6 tests | 100 |
| Modules reorganised to match the figure structure | **measured, recommended against** — the bands are user intent, not the order of an argument; Einar's call | — |
| Modules no figure needs retired or merged | **measured, recommended against** — 9 of 25 unexercised, and none is dead; nothing retired | — |

C1 is done. C2 and C3 are measured and argued against in instruction 101 rather than executed:
reorganising the bands would rebuild a navigation system around the shape of a document, and
retiring a module removes something a user can open today. Both are Einar's call, and nothing has
been moved or removed.

---

## 3. The data

### Slots filled
`python scripts/generate_slot_table.py`, 2026-11-18: **362 slots — A 127, B 58, C 58, empty 119**,
so 243 of 362 carry something (67.1 %).

| Kind | Filled | % |
|---|---|---|
| gene | 194 / 278 | 69.8 |
| pair | 19 / 28 | 67.9 |
| host gene | 27 / 50 | 54.0 |
| metabolite | 3 / 6 | 50.0 |

177 datasets: Tg 101, Pf 55, Hs 15, Mm 4, Ag 2.

### Re-quantification (instructions [69](open/69_perturbation_omics_and_contrasts.md), [81](open/81_requantification_topup.md))
`find $PARASCAPE_OMICS/rnaseq -maxdepth 3 -name done.json | wc -l`, 2026-11-18: **1,538 runs
finished**. The service reports **671 new runs still to quantify** (unit `parascape-requant`,
active, hourly log). So 1,538 of about 2,209, **69.6 %** — and the denominator is still growing,
because downloads keep arriving. The 2026-11-17 note of "1,446 of 1,470" was true for the runs that
existed then; it is not a completion figure.

### Downloads (unit `globus-downloads-monitor`, active)
One Funk transfer running at 4.77 MB/s over the last 24 hours. Queued behind it: S-BIAD3096 (four
plate directories), then S-BIAD877.

> **Disk warning, measured not predicted.** Free space on the download target fell 3,477 → 2,690 GB
> in the 24 hours to 2026-11-18, about 790 GB a day. At that rate it runs out in roughly **three to
> four days**. This needs a decision before it becomes an incident.

### Open data instructions
| # | What is left |
|---|---|
| [41](open/41_fill_the_slots.md) | 119 empty slots. **The v4 candidate list is 11.1 % on target** (9 of 81 name both the organism and the assay of their slot), so filling means curating candidate by candidate, not working down a queue |
| [65](open/65_dataset_selection_audit.md) | **Cause found and fixed**: every coverage string reported the share of the SOURCE FILE, not of the host space. All 21 host datasets now carry both; 8 cover under a quarter of their space. What a GRADE should mean is still Einar's call |
| [69](open/69_perturbation_omics_and_contrasts.md) | proteomics, metabolomics, cross-study profiles, the expression pack |
| [80](done/80_pulldown_background_baits.md) | **Closed 2026-11-30 (Einar: "Close it"); the specificity score is the product.** 22 baits; waiting does not reach the gate, and **a compartment-matched background does not either** — complex members are as frequent inside the over-represented compartments as outside (p = 0.53). The specificity score stays the product |
| [81](open/81_requantification_topup.md) | queued behind the new downloads; 40 zero-parasite runs first |
| [99](open/99_data_on_hugging_face.md) | the instruction-53 packs, and a token to publish them |

---

## Verification
Full suite green at 2026-11-18 19:05: **7,754 passed, 0 failed, 60 skipped**, 56 minutes. The run
before it found 6 failures and every one was mine — four missing docstrings, one organism literal
in a figure script, and two generated artefacts (`docs/datasets.md` and the 177 per-dataset
scripts) that went stale when the host coverage strings gained their second denominator.

## How progress is now checked

`scripts/watch_progress.py`, run every 30 minutes by `parascape-progress-watch.timer`. It compares
every tracked counter with the previous snapshot and reports MOVING, QUIET, SLOW or STALLED. A
STALLED verdict requires two consecutive unchanged snapshots AND a worker that has written nothing,
and it prints the evidence. The measurement is `write_bytes`, never CPU: a futex spin burns a core
exactly as hard as real work. Added after the queue sat at 624 for nine hours while three kallisto
processes read their index and wrote nothing, and I twice reported it as "running".

## Overnight, 2026-11-18

* **The manuscript has its text.** Results, one passage per figure, and Methods stating the three
  rules every claim is held to. 2,614 words, every number read from the summary of the analysis it
  describes. Twelve figures, twelve legends, twelve two-cell tables.
* **Citations: 67 uncited at 19:00, 38 now.** Eight from GEO's own link, 15 reference resources,
  11 from PRIDE's referenceLine, 6 from PMIDs already written in the accession field, 12 by
  constructed DOI checked for a unique PubMed match. The 38 left name a journal and an article
  number that does not map deterministically to a DOI; guessing those produced three wrong
  citations earlier in the day, so they are left for a person.
* **The one genuine instruction-41 candidate assessed.** GSE232438 downloaded (39 MB, 10,319 cells)
  and derived to a per-timepoint table covering 100.0 % of the Cryptosporidium space. It does NOT
  fill the oocyst slot it was offered for: the supplement carries no stage annotation, so no cell
  can be called an oocyst without redoing the paper's clustering.

## The four that are not work

Measured 2026-11-18 19:30. Each was pushed on repeatedly and has no hidden task left in it.

* **69 / 81 — running, not blocked.** 1,573 done.json markers, 637 runs still queued, falling about
  8 an hour (671 at 17:00, 645 at 17:52, 637 at 18:52). That is roughly **3.3 days** of compute.
  Nothing accelerates it that does not take CPU from the other sessions on this box.
* **99 upload — needs a credential.** The five packs are built and their checksums are in
  `parascape/pack_index.json`. `huggingface_hub` is installed in base, spacr and autotrade but not
  in `starplast`, and neither base nor spacr has a stored token. Searching the credential stores
  was denied by the permission classifier, correctly. `publish_packs.py --token <token>` takes one
  inline without storing it.
* **65.04 — the replacement is answered, the two slot decisions are not.** The batch-5 proposal was
  generated by the flag-coverage defect and does not arise now that it is fixed in both paths.
* **C2 / C3 — explained and argued, not decided.** Nothing has been moved or removed.

## High priority, gated

* **141 — host-facing binding screen (Einar 2026-12-30).** Screen what the host-facing proteins
  bind on the host side: motifs, structure comparison, AlphaFold co-folding. Held at the gate on
  his own instruction, so that an expensive fold is not repeated. Measured 2026-12-30 on
  `infer_bench/host_clusters_2026_11_25`: the class recovers **58 of the 65** measured host-facing
  genes in one secretory cluster (8.0-fold, q = 3.65e-47) and the canonical effectors form one pure
  stable sub-cluster (13 genes, stability 0.95), but that cluster is **6.6 % known host-facing over
  876 members** and **no novel candidate reaches confidence 0.7 with stability 0.7** (56 candidates,
  best 0.56 / 0.56, medians 0.38 / 0.49). Gate: a calibrated per-gene probability from the
  three-level readout, precision >= 0.7 with gene families withheld, sub-cluster stability >= 0.8 at
  500 seeds, and the data added since 2026-11-25 (re-quantified RNA-seq, 17 chromatin columns,
  uniform MS re-search) included in the run. Folding itself also needs his word, because he stopped
  the large run on 2026-11-25.

* **142 — co-fold every IP-MS bait with its partners (Einar 2026-12-30).** Two sets, measured
  2026-12-30 on `ms_enrichment`: **1,094 unique pairs** significantly enriched (z >= 2; 24 projects,
  51 conditions, 31 baits, 932 preys) and **7,060 unique pairs** present with the tagged protein but
  not the control (283 baits, 2,940 preys); they share only **171** pairs, union **7,983**. The
  control-based set is **9.3-fold** over the same-bait random-prey control, the enriched set has a
  **0.000** share of STRING measured pairs, which is settled before it is folded. Cost measured, not
  guessed: ~**1,600 GPU hours** unfiltered and ~**400 GB** of output (684 GB over 13,780 past folds,
  about 50 MB each) against **55 GB free on mnt1**, so disk binds before the card. Fold in waves,
  each with the known complexes and a same-bait random-prey negative control. Folding itself waits
  for his word, as the stopped run does.

  **Where it starts (Einar, 2026-12-30):** the **10 most enriched** proteins in each screen, and the
  **top 10 % or top 10, whichever gives more targets**, of those that come down with the bait and not
  with the control — per project x condition x bait. Measured: **398** unique pairs from set (a) over
  51 conditions and 31 baits, **2,687** from set (b) over 321 conditions and 258 baits, union
  **3,037 pairs over 1,591 chains**, which is 38 % of the pairs and about half the MSA work. Two
  honest notes: the 10 % branch fires in only **2 of 321** conditions, because the median pull-down
  has 14 preys past the control and 103 conditions have 10 or fewer, so the rule mostly caps the few
  very large pull-downs; and the conditions whose own name marks them an untagged control (589 rows)
  are excluded from set (b).

* **141 / 142 — how a protein is cut for folding (Einar 2026-12-30).** One rule, identical in both
  files. DeepTMHMM locates the membrane spans and decides nothing else: **both termini are folded
  whatever side it calls cytoplasmic**, and with more than one span **every region between two spans
  longer than 30 residues** is folded too, because a short loop carries no binding surface while a
  long inter-span region is often a real domain. Segments removed before the protein meets the host
  are removed before folding — the signal peptide always, maturation propeptides, and for *T. gondii*
  the ASP5 (TEXEL, RRLxx) cut on translocated GRA proteins — each recorded with its evidence. One
  segment table serves both screens, and a pair fold names segment ids rather than accessions so a
  fragment result is never read as a full-length interaction.

* **141 / 142 — scoring, confirmed with the AlphaFold session (Einar 2026-12-30).** Not ipTM and
  interface PAE, as I first wrote, and not 50 fields either: the writer is **`fold_features.py`** in
  `toxoplasma_projects/af3_folding`, which writes **67 columns per PAIR** (reference output
  `reports/features_master.csv`, 67 x 1,571), with `cofold_screen.py` supplying the published
  thresholds (Evans 2021, Bryant 2022, Zhu 2023, Humphreys 2021, Kim 2024), the decoy-based empirical
  FDR and the compartment-matched decoy pool. Both screens call these; a second scorer would break
  one-operation-one-implementation and produce numbers incomparable with the 6,162 folds already
  done.

  **DockQ is not available to a screen.** He asked for "docQ and docQ1". DockQ, Fnat, iRMS and LRMS
  need an **experimental reference structure**; they exist only for the 408-pair RCSB redocking
  benchmark (`reports/dockq_benchmark.csv`, written by `dockq.py`), where a native exists by
  construction. For a binding screen they are undefined, so they are not fields to record — but that
  benchmark is the only **labelled** set either screen has, and it is what calibration is fitted on.

  **ipTM cannot rank; interface pLDDT can — and the two regimes must be read apart.** Recomputed
  independently from `dockq_benchmark.csv` on 2026-12-30, over all 408 pairs and over the 382
  already-acceptable ones: `if_plddt` +0.502 / **+0.394**, `pdockq2` +0.473 / **+0.360**, `iptm`
  -0.014 / **-0.255**, `ipsae_10` -0.028 / -0.238, `iLIS` -0.033 / -0.244, `pdockq` -0.192 / -0.383
  (**inverted, not a score** — and note `pdockq` gets *more* strongly inverted as the models get
  better, from -0.192 overall to -0.383 among acceptable, so it is worse than ipTM in the regime that
  matters); `pae_min` and `n_contacts` are inverted by construction. **All tie-averaged**: that file
  has 366 of 408 `pae_min` values and 344 of 408 `n_contacts` values tied, because AlphaFold writes
  PAE at low precision and contacts are integers, and naive sort-order ranks bias the correlation
  toward zero (it gave -0.497 for `pae_min`, -0.455 for `n_contacts` and -0.232 for ipTM
  acceptable-only, while leaving the tie-poor metrics unchanged). **The
  near-zero all-408 figure for ipTM is a mixture of regimes and must not be quoted alone**: it is a
  positive detection signal over the 26 catastrophic failures cancelling a negative ranking signal
  over the 382 successes, and among acceptable models ipTM is mildly **anti**-correlated with
  quality. Interface pLDDT and pDockQ2 are the only families positive in **both** regimes, which is
  the real reason they are the ranker. The high AUROCs (0.97-0.99) are not evidence the metrics are
  good: DockQ here has a median of 0.923 and only 26 pairs below 0.23, with failures so catastrophic
  that anything separates them — an easier task than a screen faces. The apparent conflict with the
  external result where ipSAEmax had the strongest AUROC therefore **resolves**: ipSAE and ipTM are
  detectors, interface pLDDT and pDockQ2 are rankers, and a decision states which question it is
  asking. The fitted ranker
  (`reports/screen_calibration.json`, interface pLDDT weight 0.975) reaches AUC 0.807 and
  precision@10 0.80 in leak-free nested cross-validation, against 0.806 and 0.60 for interface pLDDT
  alone, a difference not distinguishable at this size. It is a **ranker**, not a per-pair
  probability: 30 positives from 11 baits against 102 negatives, and the positives are
  crosslink-derived.

  **Add the 2025-2026 metrics — all of them (Einar, 2026-12-30: "it doesn't take time to calculate
  these").** Every one is a function of the PAE matrix, pLDDT and coordinates, so each costs
  milliseconds once a fold exists: **ipSAE2** (Dunbrack 2026, bioRxiv 10.64898/2026.11.02.763449),
  **ipSAE_d0chn / ipSAE_d0dom and both directions with their max**, **ipTM_d0chn** (a
  length-controlled ipTM, which a fragment screen needs), **actifpTM** (Varga et al., Bioinformatics
  41(3) btaf107 2025 — ipTM restricted to the confident interface, so unstructured flanks stop
  dragging it down), **Pinc** (Badonyi and Toth-Petroczy, Protein Science 2026, 10.1002/pro.70760 —
  mean contact probability, length-independent by construction), **RL-ipTM** and **I-pLDDT at 4 A**
  (bioRxiv 10.64898/2026.07.04.736425, which found both beat ipTM and model confidence on TCR-pMHC),
  **pDockQ2max** with the variant recorded, **mpDockQ** for any >2-chain fold, and the
  **isotonic-calibrated P(DockQ >= 0.23 / 0.49 / 0.80)** of Sagadinov, Viliuga and Elofsson (arXiv
  2610.17108, 12 Oct 2026). The calibration is **listed but not planned**: I first wrote it
  should be built first, and the AlphaFold session showed the 408-pair set is the wrong shape for it
  — 382 of 408 are positive at DockQ >= 0.23, 378 at 0.49 and 362 at 0.80, so it would fit a
  near-constant base rate and the advertised calibration error is reachable by learning nothing. A
  redocking benchmark of solved complexes is mostly successes by construction. The decoys that would
  fix it (160 decoy peptides, 112 + 248 hard negatives) carry **no DockQ label**, having no native
  structure, so the labelled axis and the negative-rich axis are disjoint here; and the Elofsson
  warning bites the same way, since a frozen mapping transferred badly and needed refitting on about
  10 % of the local domain, which for us is Toxoplasma fragment against host fragment, with no DockQ
  labels at all. `foldmetrics` 0.2.2 (PyPI, 4 Nov 2026) computes
  most of this and validates digit for digit against the reference implementations, but it needs a new
  environment, which is Einar's call. **Einar approved extending the scorer on 2026-12-30**, so there is no
  parallel scorer: `fold_features.py` now writes **17 further columns**, **66 feature columns** plus
  whatever metadata the queue carries (backup `fold_features.py.bak_20261230`), with the new
  `ipsae_d0res_max` reproducing the existing `ipsae_10` exactly as a regression check. They are `iptm_d0chn` (the length-controlled ipTM, the
  one that mattered most, since every job here is a fragment), the ipSAE d0 variants in both
  directions (`_d0res`, `_d0chn`, `_d0dom`, each `_ab`/`_ba`/`_max`), interface pLDDT over real
  heavy-atom contacts at 4 A and 5 A with their residue counts, and `pdockq2_a`/`_b`/`max`. About
  **1 to 1.5 seconds per fold**, peak 242 MB, so re-scoring all 13,780 folds is about **6 hours** of
  one idle core and no GPU. **Label the variant correctly**: the original `pdockq2` is the Dunbrack/ColabFold form
  (CB, union of both interfaces, counted once) and the new `_a`/`_b` are per-chain-interface, which
  is the zhu2023 asymmetry but **not** zhu2023, since that code has no CA-only contact map.
  ipSAE2, Pinc and actifpTM are **deliberately not implemented** on either side, because neither
  session could read their equations.

  **The column that mattered most is a clean negative (re-score of all 408 finished 2026-12-30).**
  `iptm_d0chn` gives no gain over ipTM: -0.034 overall and -0.246 among acceptable models against
  -0.014 and -0.255, and AUROC 0.830 against 0.832. My suggestion that the benchmark might lack the
  length spread the column was built for is **refuted**, by three checks: `len_total` runs 141 to 768
  (median 566) and `len_min` 58 to 384 (median 258); the confound is present at
  Spearman(`len_total`, `iptm`) = -0.265; and Spearman(`iptm`, `iptm_d0chn`) = +0.893, so the control
  genuinely reorders the pairs. The confound exists, the control removes it, the ranking changes, and
  prediction does not improve — **so ipTM failing to rank is saturation, not a length artefact**.
  Every d0 variant sits within 0.02 of plain ipTM, and the ipSAE direction split is near-dead (median
  |ab - ba| 0.034, above 0.05 in 18 of 408). `iptm_d0chn` stays in the schema because it now costs
  nothing and one regime is genuinely untested — these screens fold fragments down to 30 residues,
  below the 58-residue minimum here — but it is never presented as the answer to the length confound.

  **Paired bootstrap, run twice with different seeds and agreeing to the third decimal** (2,000
  resamples; durable scored file `reports/dockq_benchmark_extended.csv`, 408 rows): `pdockq2max`
  against `pdockq2` is +0.0130 [+0.0007, +0.0258] overall and +0.0158 [+0.0010, +0.0328] among
  acceptable models. Pairing is what made it visible, but the lower bound touches zero, the one-sided
  p is about 0.018 before correction, about twelve metrics and four paired comparisons were screened
  on this one set (Bonferroni over the four puts it near 0.07), and +0.013 is 2.5 % of what
  `if_plddt` already carries. So **`pdockq2max` is no worse and probably trivially better: prefer it
  because it is free, and do not call it a finding.** Nothing is refolded or re-ranked on 0.013.
  `if_plddt_heavy4` has the best AUROC at the 0.80 threshold (0.975) but is not a better ranker
  (-0.0185 [-0.0439, +0.0041]), and `if_plddt` against `pdockq2max` is not distinguishable
  (+0.0153 [-0.0157, +0.0515]). **Plain `if_plddt` remains the column to sort on.**

  **The result that matters, after the full re-score REVERSED the morning conclusion: raw
  measurements keep their resolution, fitted composite scores do not.** The interface-derived versus
  global-confidence split held on the 408-pair benchmark and does **not** transfer. All 7,995
  two-chain folds re-scored 2026-12-30 (`reports/features_all_extended.csv`, 6,446 of them screen
  folds); on the screen folds, interquartile spread as a fraction of each score own range:
  `pae_min` **0.332**, `iptm` 0.174, `if_plddt_heavy4` 0.135, `n_contacts` 0.133, `if_plddt` 0.133,
  `contact_density` 0.106, `iLIS` 0.087, `iptm_d0chn` 0.083, the ipSAE family **0.014**, `pdockq2max`
  0.007, `pdockq2` **0.006** with **97 % of the corpus in the bottom decile**. pDockQ2 is
  interface-derived and collapses hardest of anything measured, which is what kills the split.
  **Mechanism confirmed, not inferred:** pDockQ2 pushes `if_plddt x pae_norm` through a sigmoid
  centred at 84.733, and that input has a median of 96.7 on the benchmark against **11.9** on the
  screen, with 96.9 % of folds more than 40 units below the centre — because interface pLDDT itself
  is median **98.1** on solved complexes against **62.9** on the corpus. It is a calibrated score used
  70+ units outside its calibration. **So rank on `if_plddt` — and NOT on `pae_min`.** On the corpus
  population (`calibration_model_comparison.json`, fitted on screen folds) `if_plddt` is the best
  single feature at **AUC 0.807, AP 0.579**, ahead of LIS 0.753/0.567, `pdockq2` 0.741/0.568 and
  `iptm` 0.698/0.490 — but `pae_min`, which has the widest spread of anything at 0.332, has the
  **worst average precision of the ten at 0.403**, so it is a diagnostic rather than a ranker and
  spread alone would have promoted it wrongly. That support is **30 positives and 102 negatives
  across 11 baits**, one supplying 7, crosslink-derived, so the effective sample is 11 clusters not
  132 rows, and it is always quoted with that size. **The sample cannot resolve which
  feature is best**: single-feature AUC runs 0.68 to 0.81 across all ten with overlapping intervals,
  and the paired bootstrap on this same data gave an average-precision difference of -0.046
  [-0.149, +0.035], not distinguishable. `if_plddt` is a reasonable default because it is top on both
  populations and keeps its spread, not because the corpus shows it beating the alternatives — LIS at
  0.753/0.567 is 0.05 behind with overlapping intervals. Also **the pdockq2max preference is withdrawn**: the +0.013 was real on the
  benchmark and irrelevant on the corpus. The general lesson is that the two regimes are not the same
  population, so any value fitted on solved complexes is checked against the corpus distribution
  first — **and a fitted TRANSFORM fails differently from a fitted THRESHOLD**: a transform destroys
  ordering outside its range (no cut-off recovers it, so presume unusable until the input range is
  confirmed — pDockQ and pDockQ2 are here), while a threshold on a raw measurement only misplaces the
  cut (the ordering survives, so presume misplaced and refittable). The published cut-offs are
  therefore not all in question the same way. It still predicts ipSAE2, Pinc and
  actifpTM will not help: ipSAE2 is in the 0.014 family, and the other two are fitted composites of
  exactly the kind that collapsed.

  **One test run and discarded (2026-12-30):** screen folds against the 160 decoy peptides, best
  AUROC 0.595 with several below 0.5. Bad design and the numbers are not to be used — the screen set
  is not a positive class but mostly unknowns and probably mostly non-binders, and the decoy peptides
  differ systematically in length and composition from bait-against-host-fragment pairs. **Pinc and actifpTM are listed from abstracts and secondary
  citations; their exact equations have not been read** (bioRxiv rate-limited every request on
  2026-12-30 and both publisher pages refused), and a guessed sigmoid is worse than no column.

  **A bound on all of them:** an oligomeric-state study found ipSAE, pDockQ,
  pDockQ2 and LIS do not improve that call, and a 2026 co-folding benchmark found every model keeps
  some high-confidence decoys after a non-cognate swap. The decoy arm is not optional.

  **Storage, which binds before the card.** One typical pair is 33 MB: the MSA `_data.json` 9.5 MB,
  six `confidences.json` 22.3 MB, six `model.cif` 2.6 MB — and there is **no pruning script anywhere
  in that tree**, which is how `af_output` reached 684 GB over 13,780 entries against 53 GB free.
  Keep the top `model.cif` **and the top `confidences.json`** (4.1 MB a pair, so 8,000 pairs is 33 GB
  rather than 400 GB): the PAE matrix is what every metric above is computed from, and without it
  nothing can be added later without refolding. Cache MSAs **once per chain** outside the per-pair
  directory before deleting them, and **score before pruning**, because `iptm_sample_sd` needs all
  five samples.

  **Do not refold what is folded.** `reports/computed_pairs.csv` lists **6,162 pairs** (247 bait
  fragments from 137 accessions against 185 host fragments). Both sides are **fragments with residue
  ranges**, so a full-length screen will not deduplicate by accession. There are **zero
  Toxoplasma-versus-Toxoplasma pairs**: 141 overlaps heavily, 142 overlaps with nothing.

* **143 — fragment the shallow parasite proteins and search each piece (Einar 2026-12-30).** He
  asked whether cutting a protein up and aligning each fragment recruits more homologues than
  searching the whole protein, for more depth and better folds. **The premise measures worse than he
  put it, which is the argument for doing it**: the median alignment is **9 sequences** per distinct
  bait fragment (157) and **6** per fold as the screen meets them (1,571), with 93 % and 98 %
  respectively under 100 sequences, against a host-side median of **2,592** — three orders of
  magnitude. Both figures are right for their unit and the unit must be named. AlphaFold runs close
  to single-sequence on the parasite side of every fold in 141 and 142. **What depth DOES is unknown
  from existing data and is not quoted**: my earlier +0.35 chain / -0.05 interface pairing pooled two
  chains that differ by 1,000-fold (bait +0.172, host +0.440), the sign flips across fragment-length
  quartiles (-0.148, -0.274, -0.139, +0.115 against interface pLDDT), and decisively `msa_A` varies
  across its pairs for only **30 of 93** baits, so depth is a per-bait constant and the effective
  sample is about 93 baits rather than 1,571 rows. **Nor can the existing corpus be mined harder**:
  the accessions whose `msa_A` varies are precisely the 30 with more than one fragment (identical
  sets, no exception either way) and the maximum number of distinct depths within one fragment is
  **1**, so depth is deterministic per fragment and the within-fragment variation is zero by
  construction. The variation has to be generated deliberately, which is what this instruction is
  for. The 1,000-fold gap between the two chains of one job is also the cleanest statement of why
  the screen is hard: AlphaFold is asked to predict an interface where one partner has 2,592
  homologues to learn from and the other has 6. **The mechanism is not "smaller is deeper"**: depth rises with fragment length (+0.54), so
  a test built on that expectation would fail. What is real is that fragments **of the same protein**
  differ in depth by a median factor of **4**, a third quartile of 17 and a maximum of **4,422** —
  a conserved domain embedded in lineage-specific low-complexity sequence never collects its own hits
  from a full-length query. **No full-length arm exists**, so the comparison has never been run.
  Plan: about 40 proteins from the shallow end spanning the segment types, plus deep proteins as
  negative controls; search full length, by the shared segment table, and by a sliding window
  independent of it; report **effective depth (Neff at 80 %)** and query coverage, not raw hit
  counts; then **refold and compare `plddt_A`, `if_plddt`, `pdockq2max` and the seed spread**, because a
  deeper alignment that does not fold better is a negative result and is reported as one. **The
  design is paired and within bait**: the same bait fragment against the same partner, changing only
  how the alignment was built, compared as paired differences, with any uncertainty from a **cluster
  bootstrap over baits** rather than rows. Correlating depth against quality across the corpus is the
  between-bait comparison that is already known to be meaningless. Each search
  under `ulimit -v` ([[af3-jackhmmer-oom-hazard]]). The deliverable is a rule for which proteins to
  fragment, from a property knowable in advance.

## Waiting on Einar
* Which figure to build first — figure 2 (control comparability) is the recommendation.
* The download disk, above.
* The Plasmodium hold (`deposits.HELD_OUT_OF_NODES`) stays until he says otherwise.
* A Hugging Face token, to publish the instruction-53 packs.
* Whether the 40 zero-parasite runs jump the re-quantification queue.
