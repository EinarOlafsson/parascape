# 104 · Integrate all RNA-seq and the uniform MS re-search into the app

**Einar, 2026-11-26** (asked "Are all the rnaseq and ms datasets downloaded/ redownloaded and integrated?", then chose
"Both, RNA first").

## State found (2026-11-26 ~08:30)

- RNA-seq: 2,535 runs planned (priority plan), 2,498 quantified, 2,129 verified by the queue. The app's
  snapshot (`app_snapshots/current`) was 20261121T120206Z-2002: 2,002 runs, 135 studies. The snapshot service
  was killed by the 2026-11-21 09:49 reboot mid-build and its timer never fired again.
- MS: 207 PRIDE projects selected; 156 searched (Sage, uniform), 13 unsupported formats, 38 left (3 held:
  PXD000297, PXD078724, PXD052656). Nothing from the uniform search reaches the gene table.
- PRIDE deposited tables: 3,474 of 3,519 files acquired; measurements not admitted.

## Done

- [x] Snapshot service restarted (timer + one build of 2,129 verified runs); later batches follow automatically.
- [x] `parascape/ms_genes.py` + `scripts/ms/build_ms_gene_tables.py` + `tests/test_ms_genes.py`: per project a
      Toxoplasma gene x raw-file table (q <= 0.01, peptides unique to one parasite gene, Top3, log2,
      median-centred) and `prepared_ms_genes/summary.csv`.

## Result of the first MS build (2026-11-26, sched 5053, 3 min 46 s)

- 163 project/instrument folders (155 projects); Toxoplasma genes quantified: >= 100 in 101, >= 500 in 74,
  >= 1,000 in 35, >= 2,000 in 10 (top: PXD044081 3,042 genes, PXD014133 2,736 over 72 files). 1,458 raw files in
  the 101 usable folders; 11 folders are isobaric (iTRAQ/TMT; values per raw file). Median parasite share of
  confident peptides 0.64.
- Positive control: per-gene mean abundance against the proteome already in the app (`proteome_log2_normalized*`):
  median Spearman 0.38 (IQR 0.31-0.53, max 0.81) over the 74 projects with >= 500 genes; against tachyzoite RNA
  median 0.37 (the usual protein-mRNA level). Near 0 only for PXD004426, PXD031649, PXD044091, PXD049694, which
  are candidates for enrichment / pull-down designs rather than whole proteomes - check before admission.

## To do

- [x] Snapshot 20261126T133001Z-2129 validated (snapshot_ready, 2026-11-26 ~09:54) and is `app_snapshots/current`:
      2,129 runs, 146 studies, 632 matrices (was 2,002 runs, 135 studies). The timer builds the next batches as
      the queue verifies the remaining quantified runs (2,498 quantified, 2,535 planned).
- [x] Release the new snapshot to users (data release 0.0.14.0, with the STRING/CORUM and MS columns). Done 2026-11-29: PyPI 0.0.14.0, data on Hugging Face + GitHub release; 2,512 runs / 167 studies.
- [x] MS admission, per project (Einar 2026-11-26: "per-project now, designs later"): 93 of 158 folders admitted
      (>= 100 genes and Spearman >= 0.15 with the existing proteome; 57 too few genes, 8 enrichment-like), 5,422
      genes. `parascape/data/ms_uniform/` (table + per-folder reasons), registry entry `ms_uniform_research`
      (JOINED_AT_NEXT_RELEASE 0.0.14.0), joined in `build_graph.load_nodes` as `msu_<project>` columns.
- [x] CORRECTION (2026-11-26, after curation): the 91 admitted projects were curated by 4 Sonnet agents from
      PRIDE descriptions, protocols and file names (`parascape/data/ms_uniform/ms_curated_projects.tsv`,
      `ms_curated_files.tsv`; rules in mnt2/parascape/ms_design_curation/RULES.md; 40 low / 38 medium / 13 high
      confidence). Only 6 measure abundance (2 whole proteome, 3 secretome, 1 subcellular fraction); 54 IP, 16
      proximity labelling, 10 PTM enrichment, 2 crosslinking, 3 other. The abundance filter (Spearman >= 0.15) let
      enrichment projects through, so admission now also requires the curated type: 6 folders, 2,626 genes.
- [x] (2026-11-28) Enrichment projects as interaction evidence (`scripts/ms/build_ms_enrichment_pairs.py`; output
      mnt2/parascape/ms_enrichment/): 67 projects with >= 2 curated conditions, 352 conditions, per-condition
      log2 enrichment and z against the project's other files; top gene = putative bait, z >= 2 = prey: 7,438
      pairs, 283 baits. Pairs are 9.3x enriched for STRING-measured pairs and 3.9x for StarPath crosslinks over the
      same baits with random prey (crosslinks are the independent check; STRING's Toxoplasma evidence may include
      some of these IPs). Next: join as an edge layer / partner feature.
- [x] (old item, superseded above; done as a020ddac and 8a9c27ca, the `pulldown_reprocessed` edge layer) The 80 enrichment projects as INTERACTION evidence: bait (from the curated design) x prey enrichment over the
      project's controls, into the binding-partner benchmark (E12) and the network layers.
- [ ] Per-condition values for the 31 usable projects with an SDRF design
      (processing_audit/pride_sample_designs), then curated designs for the other 68 (Sonnet agents).
- [ ] Retry PXD000297 at 48 GB; re-download the corrupt PXD052656 file.
- [x] (2026-11-28) MS queue stalled on the largest projects: Sage OOM-killed at the unit's 16 GB (twice) and one
      truncated zip download. Unit MemoryMax raised to 32 GB (drop-in 70-memory-32g.conf; lease line in
      mnt3/claude/ram_leases.md; revert when the queue completes).

## 2026-11-28 request (Einar): rescan the literature for missing omics after 0.0.14.0

Einar's words: "Check the literature for more rna seq, ms, etc. after the release and add whatever is missing"

- [ ] After data release 0.0.14.0 ships: rescan for Toxoplasma omics not yet in ParaScape.
  - RNA-seq: ENA read_run by taxon tax_tree(5811), library_source TRANSCRIPTOMIC, not GEO-only. Mixed GEO series hide RNA-seq runs. Deduplicate by read counts.
  - MS: PRIDE v3 search, plus MassIVE and jPOST.
  - Other omics ("etc."): ribosome profiling, ATAC/ChIP/CUT&Tag, proteomics with PTM sites, single-cell (recorded, not quantified), CRISPR screens in supplements.
  - Method follows the 2026-11-23 rescan (processing_audit/literature_rescan_2026-11-23).
- [ ] Add everything missing:
  - append RNA runs to plan.jsonl and priority-plan.jsonl, with a plan review;
  - add MS projects to pride_ms_uniform_selection.json;
  - register other datasets;
  - one figure of what was found against what was already held, logged in parascape-paper.

### 2026-11-29 progress on the rescan request

- [x] Rescan (read-only): ENA, PRIDE, MassIVE and jPOST; outputs in processing_audit/literature_rescan_2026-11-29; figure in parascape-paper omics_rescan/.
- [x] RNA-seq: 6 studies, 71 runs of plain bulk mRNA-seq queued (plan sha 61c5a9e2) and in the catalogue.
- [x] MS jPOST: 6 projects, 72 files, 161 GB, added to the MS queue selection.
- [ ] MS MassIVE: 17 projects staged, about 288 GB (ms_*_staged.json). Waits on Einar. MassIVE serves files only over FTPS and its certificate chain does not verify; a downloader change that switches off verification was refused by the session's safety check.
- [ ] Recorded, not queued: 16 RNA-based binding or modification studies; 20 chromatin studies (no raw-chromatin pipeline); 1 single-cell study.
- [ ] Host references other than human (rat, pig, hamster, cow): 6 verified studies wait, among them GSE168465, withdrawn from 0.0.14.0.

## 2026-11-29 Einar's decisions (morning)

- MassIVE: "Allow unverified TLS (Recommended)". Done: ms_uniform_search.fetch uses curl --ssl-reqd -k for massive-ftp only, and the declared size still guards each file. 17 projects, 520 files, 270 GB queued; tested on one 731 MB file.
- Sage upgrade for PXD052656: "Upgrade Sage (Recommended)". Tested: Sage 0.15.0-beta.2 also crashes on the same TIMS run, which 0.14.6 cannot read either, so the environment was not changed. That one run is excluded instead (processing_audit/ms_uniform_file_exclusions.json, new in ms_uniform_search), and the project is un-held so it runs on its other 11 files.
- Non-human host cells: "Full host support". Add rat, pig, hamster and cow host matrices to the app RNA snapshot, so the six verified studies (103 runs, GSE168465 among them) ship with their own host reference.
  - [ ] design: snapshot builder, app reader, release
  - [ ] implement and test
  - [x] ship in the next data release: ParaScape 0.0.15.0, 2026-11-29 (PyPI, Hugging Face, GitHub).
  - [x] design, implement and test: 1af132bd, full suite 7,902 passed. Live snapshot worker swapped 2026-11-29 (backup refresh_rna_snapshot.py.before-host-builds-20261129); host-aware snapshot building.
  - [ ] Decide with Einar: six analysis notebook builders still read only `salmon_ME49_host.parquet`, so they leave the 6 own-host studies out. Switching them to `expression_contrast.load(..., 'ME49_host')` would CHANGE published analyses (more studies), so they stay pinned until he says. The builders: build_expression_traits, build_strain_fingerprint, build_coexpression_components_localization, build_coexpression_localization, build_rna_sample_quality, build_condition_fingerprints.

## 2026-11-29 evening, Einar's decisions on the rescan's other omics

- Chromatin (20 studies, 185 runs, 698 GB; ChIP, ATAC, MNase, Hi-C): "Build a peak pipeline (Recommended)".
  - Align to ME49, call peaks, and summarise per gene (promoter signal per study) as new columns.
  - Start with the ATAC and ChIP studies; report before any release.
  - [ ] tools and environment  [ ] pipeline + positive control  [ ] queue  [ ] per-gene columns  [ ] report
- RNA binding/modification (16 studies): "Process the RIP/MeRIP ones".
  - Quantify per-gene enrichment of IP over input for the RIP-seq and MeRIP studies (8) as new columns.
  - The others (m5C, pseudouridine, MPRA, small RNA) stay recorded.
  - [x] pair IP and input runs  [x] quantify (same salmon pipeline)  [x] enrichment columns + positive control  [x] report
  - STATE 2026-12-10 21:00: done for the next release (0.0.17.0). 0.0.16.0 shipped WITHOUT the rip_* columns (its node table is the 2026-11-29 one,
    no rip_merip/ in the archive), so `JOINED_AT_NEXT_RELEASE['rip_merip_enrichment']` is now 0.0.17.0 (slot notes say so too).
    6 of the 8 candidate studies, 30 IP/input pairs, 12 columns over all 8,157 genes; pairs + reason per pair (GEO sample titles)
    in parascape-paper rip_merip/rip_pairs_v1.csv. Not processed: PRJNA389978 (pseudouridine CMCT probing, no IP) and PRJNA1513055
    (plain eIF5A-mutant RNA-seq); PRJNA342414 is SOLiD tRNA-seq. Positive controls, fold over shuffled in the top 10 %
    (`rip_merip.specificity` now reports fold_top10 and percentile): m6A tachy 3.6x, brady 3.4x (GSE168155 peak genes, n 837);
    eIF4E1 5.0x, eIF4E2 6.4x (ribosomal-protein mRNAs, ASSUMED set, n 158); HA-BFD2 puts BFD1 at the 98.8th percentile;
    ROCY1 eCLIP does not (46.9th). Figure: parascape-paper rip_merip/fig_rip_enrichment_v1 (scripts/rip/fig_rip_enrichment.py).
    Value = median over replicate pairs (not mean); replicate consistency is per column (replicate Spearman 0.35-0.83, shuffled 0),
    not per gene. Sample design: the 22 SOLiD runs now read 'skipped' (enrich_rna_samples.py reads the queue's skipped.json).
    2026-12-10 later (Einar: install the colour-space software, include every dataset): the 22 SOLiD runs are being quantified
    with bowtie 1.1.2 -C + featureCounts -> item 133; once verified they count as verified, not skipped (2,948 of 2,948).
- 2026-11-29 late, Einar:
  - Paper notebooks: "Switch, drop 2 low-quality (Recommended)". Use today's snapshot with the own-host studies but without PRJNA394179 (hamster) and PRJNA785130 (cow), which are almost all host reads; re-run as the paper versions (suffix _hosts_q_2026_11_29).
  - Chromatin env: "Allow micromamba (Recommended)". micromamba 2.10.0 at ~/.local/share/micromamba builds parascape-chromatin, capped at 12 GB, after conda 4.12's solver went past 30 GB of RAM.
- 2026-11-30, chromatin: pilot ATAC passes (rho 0.51-0.54 vs expression; shuffled 0; scripts/chromatin, 6ad0bca2).
  - Einar: "Keep peaks + tables only": BAMs are deleted after each run.
  - Einar: "ATAC + ChIP, no-input allowed": ChIP without input uses MACS3 local lambda and is flagged. MNase, Hi-C and CUT&RUN are recorded for later.
- 2026-11-30 morning, Einar:
  - 48 GB retries (PXD000297, PXD033120): after the MS queue, one at a time.
  - PXD052656: test each run, exclude the unreadable ones, search the rest.
  - Release 0.0.16.0: after MS + chromatin, with the RIP/MeRIP enrichment, each validated.

## 2026-11-30 Einar: discovery watchdog, the progress list, inference strategies

Einar's words, in short: keep downloading the new datasets; add a watchdog that checks for new datasets automatically, prepares and download-tests them, and keeps a catalogue of omics and IP-MS for Toxoplasma, other human-pathogenic apicomplexans, Giardia and Trypanosoma, and for the hosts human, mouse, rat, cat, dog, hamster, cow and sheep, each with a list of download-tested datasets; implement all ParaScape software items; keep working on inference strategies (clustering, feature importance for specific labels), consulting the spaCR sessions.

- [ ] discovery watchdog: scripts/discovery, a daily systemd timer, per-organism catalogues in catalogue/discovery/. Host studies limited to infection-related ones (recommended default).
- [~] software inventory (instructions/open/SOFTWARE_INVENTORY_2026_11_30.md) written; implementation item by item, recorded there.
- [ ] inference: spaCR lessons requested from "spacr work"; then E17, per-label feature importance with stability and shuffled-label controls.

### 2026-12-01 Einar: clustering figures for the paper
Feedback on figure_cluster_all: A, B, C, D, F need work; E, G good but could be better. A paper figure tells a story (data, then proper processing, then the method works on known biology, then new knowledge); intermediate steps go to a development figure. Start with COARSE multi-member sets (complexes, organelles), not pairs.
Decisions (question tool): two figures (Fig 1: schematic, normalisation, coarse positive controls, held-out recovery; Fig 2: data-type contribution, host-facing labels, map, networks, new genes) plus a development figure; curate matched controls for the ~102 RNA-seq studies without one BEFORE the final figures (drafts first with the 31 studies); cell cycle: test regressing out the phase axis as a development arm.
Also Einar: the leave-one-data-type-out loss must account for how many columns each data type has (size-matched random-column null); new knowledge = the best clusters have several known genes plus some unknown new genes, ranked and validated prospectively (time split, held-out crosslinks/IP-MS).
- [ ] control curation (Sonnet agent, controls_curation/) -> merge into contrast_reference_decisions.tsv
- [ ] Fig 1 / Fig 2 / development drafts (cluster_fig_v2/) -> Einar feedback -> rerun on curated controls -> final

### 2026-12-01 Einar: clustering figures v3 -> v4 (cluster_fig_v4/, scripts/infer_bench/fig_cluster_v4.py)
- Schematic: spaCR-paper Figure 2 style. A strip of workflow icons (Download, Quantify, Normalise, Integrate, Cluster, Annotate, Predict; steps shown in colour), then small data-type tiles -> matrix -> map -> modules -> new. One-word labels, no sentences.
- Normalisation violins (old 1B) move to a confounder supplementary figure, built separately.
- Positive-control sets become a heatmap (fold over shuffled genes, colour bar), with ROP/GRA/MIC merged in (old 2B removed).
- Held-out recovery: both a precision/recall/F1 heatmap and a precision-vs-recall square scatter, for Einar to choose.
- Leave-one-out heatmap: blue = low, no x marks.
- New-members bars: abbreviated names at 45 degrees, self-explanatory stack names, abbreviations in the legend.
- IP-MS (Einar idea): stratify pairs by bait prey rank (top 5/10/20/all; scripts/infer_bench/ipms_strata.py, pairs from ms_enrichment/pairs.parquet). Recovery falls with depth (top 5 2.2x shuffled, all 1.3x), so the panel stays in Fig 2.
- General: one statistic for the error bars in a panel; seed points never mixed with 95 % bars; n = 3 clustering restarts (technical), said in every legend.
- [ ] Einar: choose 1C (i) heatmap or (ii) scatter.

### 2026-12-01 P. falciparum RNA-seq as its own release component (rnaseq_pf/)
Einar asleep; recommended options taken.
- [x] `rnaseq_pf/` component beside `rnaseq/`: `scripts/stage_rnaseq_pf.py` stages the Pf snapshot (organism pf, reference Pf3D7 / Pf3D7_host); `store.PACKED_PER_SUBFOLDER` and `build_data_release.py` pack `rnaseq_pf/matrices` and `host_matrices` one pack per study.
- [x] PRJNA1001644 excluded at staging (maps 0.02 % to Pf3D7; small-RNA or host library mislabelled), recorded as `excluded_studies` with its reason in the staged snapshot.json, the same way the SOLiD/Nanopore removals are recorded. Shipped: 19 studies, 135 runs.
- [x] Pf space wiring: `expression_contrast.NAS_PF`, `rna_organisms.route` (PF3D7_ genes read the Pf snapshot, Toxoplasma genes unchanged, mixed requests refused), `rna_profiles.profiles` accepts Pf3D7 / Pf3D7_host, the Gene expression panel routes by gene, the Condition comparison panel has an organism choice (shown only when the component is installed).
- [x] Tests: tests/test_rnaseq_pf_release.py. Release NOT published; the next release build (0.0.16.0) needs `stage_rnaseq_pf.py` run into its stage folder first.
- [ ] Open: Pf expression is not yet in expression_views (cluster_all) or coexpression; Pf control pairing is unverified (manifest says so).
### 2026-12-01 chromatin columns (overnight, recommended options)
- [x] per-gene columns from the 10 finished studies: `parascape/chromatin_genes.py`, `scripts/chromatin/build_chromatin_columns.py`; shipped `parascape/data/chromatin_genes/` (table, `chromatin_columns.tsv` with controls and `no_input` flag, `chromatin_samples.tsv` with the reason for every sample left out). 12 columns built, 10 kept: 3 ATAC (rho +0.46 to +0.54, random windows 0.02-0.03), 7 histone-mark.
- [x] positive control (sign fixed beforehand, Spearman with tachyzoite expression, 1000 label shuffles + random windows): pass H4K31ac, H3K14ac, H3K4me3, H4 K5/8/12/16ac; weak H3K9me3 (kept, flagged); DROPPED H3K4me1 (-0.13) and H4K20me3 (+0.20), wrong sign; H4K31me1 has no a priori sign and is -0.34 in two independent studies (kept, flagged). Every histone column is `no_input`. Factor ChIP (AP2, MORC, HDAC3, IWS1, BDP3), histone variants, perturbed arms, "no FR" samples and PRJNA791485 (no description) are left out, with reasons.
- [x] development figure `results/chromatin_columns_2026_12_01/fig_chromatin_columns.png` from `chromatin_genes.figure_data()`.
- [x] app wiring: registry `chromatin_atac_promoter`, `chromatin_histone_promoter` (joined at 0.0.16.0, `JOINED_AT_NEXT_RELEASE`), `build_graph.release_tables` and `load_nodes`, slots (`atac_promoter_`, `histone_`), `tests/test_chromatin_genes.py`. The node table gains the columns only at the 0.0.16.0 release (`build_graph --augment`).
- [ ] last 2 studies (PRJNA1133890 ATAC, PRJNA416926 H3K4me3 with input): `scripts/chromatin/wait_then_rebuild.sh` runs detached, rebuilds via `rebuild_chromatin_columns.sh` when the chain ends and writes `chromatin_scratch/columns_rebuilt.txt`. Whoever sees that marker: run the chromatin tests, commit `parascape/data/chromatin_genes` and the figure folder with explicit paths, update the registry notes (counts) and push.
### 2026-12-01 RIP/MeRIP enrichment wired into the app (release 0.0.16.0)
- [x] 12 columns over 8,157 genes (6 studies, 30 IP/input pairs; rule log2((IP TPM+1)/(input TPM+1)), median over replicate pairs) shipped as `parascape/data/rip_merip/rip_merip_enrichment.parquet` + `rip_merip_columns.tsv` (`scripts/rip/build_rip_table.py`); module `parascape/rip_merip.py`; registry entry `rip_merip_enrichment` (JOINED_AT_NEXT_RELEASE 0.0.16.0, joined in `build_graph.load_nodes` and `release_tables`, so `--augment` adds them at the release); information categories transcript + interaction + modification; two slots (RNA binding; RNA modification), both "unreachable" until the release; dataset script generated; `tests/test_rip_merip.py`.
- [x] Specificity (shuffled-gene null, 2,000 shuffles, `rip_merip.specificity`, development figure `rip_fig/fig_rip_specificity.png` from `scripts/rip/fig_rip_specificity.py`): m6A MeRIP vs the independent GSE168155 peak genes, z 25, AUC 0.76-0.77 (p < 0.001); eIF4E1/2 vs ribosomal-protein mRNAs (an ASSUMED target set, those papers' lists are not local), z 11-13, AUC 0.76-0.77; HA-BFD2 vs BFD1 mRNA, rank in top 1.2 % (AUC 0.99, one gene, one pair); ROCY1 eCLIP does NOT rank BFD1 (AUC 0.47). The authors' own HA-BFD2 column agrees at Spearman 0.94. m5C IP and TgPRO have no known-target set to test.
- [ ] at release 0.0.16.0: run `python -m parascape.build_graph --augment`, re-bind the layout, re-count NODE_COLUMNS and the documented column counts, regenerate slots (they will fill), and decide whether the ROCY1 result means the eCLIP columns should stay out of the inference feature set.
- Note: `rip_merip/` was copied into `parascape_data/stage-0.0.15.0/` so the shipped-cache tests resolve the new registry path before the release exists.


### 2026-12-01 Infer: "Predict labels" view (label transfer E18-E22 in the app)
Asked: show the stacked label-transfer predictions, with calibrated confidence, in the Infer module.
- [x] `parascape/label_predictions.py`: the labels to predict (known labels; host-facing against observed negatives,
      as E1/E18), gene families, circular columns left out (lopit*, ortholopit*, cellcycle*), `load_or_compute`
      (a table shipped in the data folder as `label_predictions.parquet`, else the per-user cache keyed on genes +
      labels + data release + recipe version, else computed in a worker thread), per-band held-out precision
      (E22 benchmark bands 0.20/0.28/0.45/0.65/0.91, n 164-370; and the same out-of-fold check on the app data,
      overall and per label), trust in words ("about 9 in 10 right"), the filtered reading and the sentences.
- [x] `methods.label_transfer` returns per-view support (times chance the view neighbours carry the predicted
      label); `cluster_all.predict_labels` adds `supported_by` (top 3 views at >= 1.5x).
- [x] `parascape/label_predict_panel.py` in Infer: settings "Predict labels" (whose genes, kind of label, confidence
      threshold); sections "Predicted labels" (sentences for your genes + table, double-click opens the gene) and
      "How far to trust the predictions"; actions Predict labels, Save the predictions as a table, Keep the chosen
      predictions (kept claims, never training data).
- [x] Precompute: `scripts/build_label_predictions.py --out DIR [--ship]` (fills the cache; writes the table and the
      per-band CSVs that figures read; `--ship` copies it into a data release). Run on stage-0.0.15.0:
      infer_bench/label_predictions_2026_12_01/.
- [x] Tests: tests/test_label_predictions.py (pure), tests/test_label_predict_panel.py (real Window),
      tests/test_cluster_all.py (supported_by). Offscreen renders in infer_bench/label_predictions_2026_12_01/.
- [ ] Release 0.0.16.0: build with `--ship` so the predictions open at once on every machine.

### 2026-12-02 Einar rule (2026-12-01): figure data from ParaScape modules only
"Make sure that the data shown in all figures is naturally generated as the output of a parascape module."
- [x] Audit of figure 1 (label prediction), figure 2 v12, supplement S v11, the hyperparameter supplement, and the
      confounder supplement. Every panel number was traced and classified. Before: all were (b), computed only in a
      script, except the cluster_all call itself. See `mnt2/parascape/figure_provenance_2026_12_02.md`.
- [x] Moved into the package, each with tests:
      - `infer_benchmark`: labels, families, held-out split, circular columns, BenchmarkContext, pair_sets,
        recovery_f1;
      - `label_benchmark`: held-out label benchmark, scoring, PR curves and confusion. It uses the
        `methods.knn_votes / label_spreading / boost_proba / stack_proba` that `label_transfer` uses;
      - `cluster_search`: the E24 grid, the known-interaction scorer, map scores, figure-2 helpers, and the app
        button "Search clustering settings";
      - `cluster_validation`: leave one data type out, held-out pairs, IP-MS strata;
      - `confounders` and `known_sets`.
      - `cluster_all` now shares knn_graph and the consensus with E24; `consensus_partition` output is bit-identical.
      - The scripts in `scripts/infer_bench` (e0/e1/e7/e11/e12/e15/e18/e22/e24, cluster_fig_v2, v7_inputs,
        ipms_strata, confounders_fig, and the figure scripts) are now thin callers.
- [x] Regenerated: cluster_fig_v8_prov (fig1), cluster_fig_v12_prov (fig2, figS_hyperparameters),
      cluster_fig_v11_prov (figS) and confounders_fig_prov, with runs in infer_bench/E22_prov_2026_12_02 and
      E24_prov_2026_12_02. Differences are recorded in the provenance file:
      - fig1 B medians move by at most 0.02 because the per-view PCA now runs in float64;
      - fig2 cluster names are now computed;
      - the chosen map flips from MDE to densMAP, a near-tie;
      - confounder D halves under the Leiden CPM default.
- [ ] Einar: accept the computed cluster names, or pin the names and the chosen map. Then update the legends of
      fig2, the hyperparameter supplement and the confounder supplement.

2026-12-04: three MS searches hung (PXD043539, PXD008574, PXD024491: no I/O or CPU for hours, threads in futex wait). All held in held.json for a later retry. autoheal.sh (mnt2/parascape/watchdog, every 15 min) now holds and kills a search automatically when status.json is >90 min old and the search shows no I/O or CPU over 30 s. TO DO: find the root cause (urllib fallback read or a thread-pool deadlock in ms_uniform_search.py) and retry the held projects.

2026-12-07: MS downloads that stall on an open socket (no I/O, futex wait, no child) recur: PXD050478, JPST003754, JPST001600 held + killed by the watchdog. TO DO: an overall per-file download deadline (like the conversion timeout) in ms_uniform_search.py so a stalled transfer fails and retries by itself; then retry the held projects.
STATE 2026-12-07: ms_uniform_search.py per-file download deadline (30 min + size/0.2 MB/s, kill, retry other transport, 3 timeouts then file recorded in unsupported and project carries on); deployed for next project; held projects (PXD050478, JPST003754, JPST001600, PXD052656) can be retried.

2026-12-08: the 71dc9a1e download deadline did NOT catch MSV000100157 (python download thread blocked: no child, no I/O, 2.2 h). TO DO: enforce the deadline from outside the blocking read (run the urllib copy in a subprocess or use socket-level timeout + watchdog thread that closes the socket), and verify with a server that accepts and never sends.
STATE 2026-12-08: MSV000100157 hung in a blocked urllib read despite the deadline; the urllib copy now runs in a child python killed at the deadline, and job.result() in the main path has a bound; tested with stalled and 1 byte/s local servers. Deployed (repo == deployed).
STATE 2026-12-08 (from instruction 126, library facts): 97 runs are submitted as PAIRED but their archive copy is a single FASTQ, so they were quantified single-end. Checked read by read (references/strain_panel/paired_as_single.tsv): they hold genuine single reads (consecutive SRA spot numbers, declared read length), not interleaved or concatenated mates, so NO re-quantification is needed and the RNA queue is unchanged. Should a run ever hold interleaved pairs, instruction 126's library_facts flags it with 'needs re-quantification as paired' and that run -- and only that run -- is queued for a paired re-quantification from its kept 2 M-read subsample or the archive.

2026-12-09: PXD052656 (timsTOF .d.zip) hung a second time even with cfed4bd6 (no child process, idle; the wait is outside the download child — e.g. the bounded job.result wait can be ~18 h for multi-GB files). Held. TO DO: find where it waits (py-spy dump / faulthandler on SIGUSR1) and cap the overall per-project idle time.
STATE 2026-12-09: every failed download attempt (any exception, non-zero exit, socket timeout, deadline) now counts toward a 6-attempt cap and a 3x-deadline+1h budget per file, each logged with its reason; then DownloadTimeout -> unsupported, project continues. Deployed (repo == deployed).

Einar 2026-12-10 04:15 (MS): "Fix + retry held" - MS worker stall fix (8a0c95e2: URL encoding, curl exit 3 not retried, max wait 600 s, 15-min heartbeat watchdog -> exit 75 + retry, self-hold after 3) installed; 10 hung/stalled projects released. PRIDE outages handled by watchdog PAUSE_PRIDE + chains/pride_outage_waiter.sh. Held now (2026-12-11): PXD000297, PXD033120 (OOM), JPST002391 (RAM), PXD078724, PXD039400 (slow), PXD052656 (Sage "Data corruption detected" - find corrupt file), PXD018818 (truncated PRIDE files). Toxo RNA queue complete 2026-12-10 (2,926 + 22 SOLiD -> item 133); final snapshot 20261211T014049Z-2779.
