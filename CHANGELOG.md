# Changelog

## 0.0.16.0 — 2026-12-11

**The app is now the ParaScape network page, as software.** Everything else in the old window has been taken
out for now and will come back feature by feature. The old app is kept whole in git under the tag
`pre-network-app-2026-12-08`; any part of it can be restored from there.

### The new app

- **Open it with `parascape`.** The window starts at the Navigator (unchanged). Type "toxoplasma network" or
  "plasmodium network" to open that organism's network page, or type a gene to open its network focused on
  that gene. The dot at the end of the search field opens the dataset panel: an overview, the QC summary, and
  one tab per kind of data (RNA-seq, proteomics, arrays and so on), for either organism.
- **The network page is the same page as on the website**: the network and clusters views, the gene card,
  the View panel with Data quality, and the help. It is one implementation shared with the website, so the
  two cannot drift apart.
- **What the app adds: computing on your own computer.** Under View, "Compute on this computer" lets you
  choose which kinds of data go in, include or leave out each study, leave out what Data quality flags, and
  pick the clustering method, the map method and their settings. The result opens in the page like the
  precomputed clusterings and maps. This now works for both *T. gondii* and *P. falciparum*.
- **Saving your analyses.** "Saved analyses" saves a result (settings, data choices and result) as a
  `.parascape.json.gz` file in `Documents/ParaScape analyses`, or anywhere you choose with "Save as…".
  Saved files are listed and can be reopened later, also in a newer version of the page.
- **Password protected, as on the website.** The page data and the local-compute inputs of both organisms
  are part of the data download (`network_page/` in the data release), so an installed app no longer needs
  a copy of the website source. They ship encrypted (AES-256-GCM, sealed the way the website seals its page
  files); only the page code is readable. Opening an organism's network asks for that organism's password
  (the same as on the website). A wrong one is refused and asked again. The right one unlocks the data into
  the user cache, once per release, and can be remembered in the system keyring when one is available. The
  first launch offers the data download as before.

### Removed (restore from `pre-network-app-2026-12-08`)

- The old main window and its 51 interface modules: the module shells, landing page, home tiles and module
  tree, the docks and panels, the 3-D map, the menus, the UMAP gallery and the UI capture scripts, with the
  tests that only exercised them. The analysis code they called (clustering, inference, data loaders, the
  command-line tools) is still here.
- The animated background behind the Navigator is switched off: it crashed beside the web page (a PySide
  problem with QtWebEngine). It comes back once that is fixed.

### Data in this release

- **RNA-seq, *T. gondii*:** 2,779 verified runs in 187 studies (2,801 planned; the 22 still being processed
  go into the next release). 0.0.15.0 had 2,582 runs in 178 studies.
- **RNA-seq, *P. falciparum*:** 147 runs in 20 studies, now shipped beside the *T. gondii* runs
  (`rnaseq_pf/`).
- **Proteomics:** the uniform re-search of public mass-spectrometry projects has finished 192 of 229 project
  folders; the ones still running or held go into the next release.
- **The network pages** carry the data as of 8 December 2026: *T. gondii* 8,140 genes; *P. falciparum* 5,720
  genes with RNA-seq (13 studies past QC), 150 microarray studies, 4 published gene tables and protein
  amounts from 37 MS projects.
- **Sample quality checks** (read-based: strain, species, host, mycoplasma, viruses, library facts) are
  shown per sample in the dataset panel. *T. gondii*: 6,303 samples listed, 17 with a mycoplasma flag and 97
  whose library facts conflict with the archive record; most older runs are marked "not checked" because
  their reads were deleted before the checks existed. *P. falciparum*: 1,242 samples, 34 with a mycoplasma
  flag. A flag never removes data; the Data quality setting decides what is left out.
- The node table and graphs are unchanged from 0.0.15.0.

### Next release

- The remaining *T. gondii* RNA-seq runs and the held proteomics projects.
- Re-adding features from the old app, one at a time, on top of the network page.
- The animated Navigator background, once it no longer crashes beside the web page.

## 0.0.15.0 — 2026-11-29

### Added

- **RNA-seq from studies in non-human host cells.** Six studies quantified against ME49 competing with their own
  host now ship: GSE168465 (rat), GSE146715 and GSE153330 (pig), PRJNA394179 (hamster), PRJNA646376 and
  PRJNA785130 (cow), 103 runs. Their parasite profiles read exactly like every other study's. Their host genes
  are kept apart, in `host_matrices/`, with the exact Ensembl ids of that one species, and never enter the
  human/mouse host axes. GSE168465, withdrawn from 0.0.14.0 for its wrong host reference, is back with the
  right one.
- **70 more RNA-seq runs** from a repository rescan (ENA by taxon): two mRNA-stability time courses and four
  small annotation sets. The snapshot holds 2,582 verified runs in 178 studies, 0 excluded.

## 0.0.14.1 — 2026-11-29

### Fixed

- **Re-processed pull-down partners named the wrong bait.** 0.0.14.0 took each pull-down condition's
  most-enriched protein as its bait. Of the 55 conditions whose name gives the bait, that matched in 5. The
  layer recovered subcellular compartment 5 points below chance, against 35 above for the curated IP-MS layer.
  The bait is now the gene the condition is named after, and a condition whose bait cannot be named is dropped:
  1,093 partner pairs over 955 genes, recovering compartment 6.6 points above chance. The layer never carried
  weight in the weighted vote, so no inference changed; the edges drawn and the `n_pulldown_partners` counts did.
- The two frozen Toxoplasma function tests were re-run on the corrected table, with the same splits.

## 0.0.14.0 — 2026-11-29

### Added

- **RNA-seq across the whole public record.** The bundled expression snapshot grows from 337 runs in 25
  studies to 2,512 verified runs in 167 studies, every one quantified uniformly (salmon and kallisto against
  ME49, receipts checked by the queue supervisor).
- **Re-processed public pull-downs as a partner layer.** 67 PRIDE pull-down projects, re-searched uniformly,
  each bait condition compared with its own project's controls: 5,943 bait-prey pairs over 2,657 genes
  (`pulldown_reprocessed` edge layer, `n_pulldown_partners`). They are 10x enriched for STRING pairs measured in
  Toxoplasma and 7x for StarPath crosslinks over the same baits with random prey. Kept apart from the curated
  IP-MS layer, and excluded whenever interaction is the hidden answer.
- **Uniform protein abundance** from the six PRIDE projects curated as abundance-meaningful (`msu_*`), and
  **interaction-module labels** from STRING (measured in Toxoplasma, and copied by orthology) and CORUM, and the
  **literature findings** read from single-gene papers.

### Changed

- The two frozen Toxoplasma function tests were re-run on the wider table with the same splits: EC accuracy
  0.4185 unchanged, Pfam unchanged.

### Not yet included

- GSE168465 (rat host cells) is withdrawn from the snapshot until host references other than human ship:
  0.0.13.0 carried it quantified against the human host index, which is the wrong host. Five other verified
  studies wait for the same reason (pig, hamster, cow host cells; 85 runs).

## 0.0.13.0 — 2026-11-14

### Changed

- **The data is fetched from Hugging Face, with the GitHub release behind it.** Every ParaScape
  artefact now lives in the dataset repository
  [einarolafsson/parascape-data](https://huggingface.co/datasets/einarolafsson/parascape-data): the
  core archive under `releases/<version>/` and all 1,205 optional component parts, 43.2 GB of them,
  under `components/<kind>/<part>`. The client asks Hugging Face first and the GitHub release asset
  second, so an installation keeps working while the move settles and an older installation, which
  reads only the address inside its own descriptor, is untouched. The identical copies stay
  published on the GitHub releases deliberately; removing them is a separate decision. This matters
  because the optional parts alone would fill the GitHub quota, and with it the ability to publish
  anything at all.
- **The host is a setting, not something written into the code.** `$PARASCAPE_DATA_HOST` moves the
  core archive, `$PARASCAPE_DATA_URL` names one exact archive, and `$PARASCAPE_COMPONENT_HOST` moves
  every optional part at once. A download reports which host it came from, and a failure names every
  address it tried rather than only the last. The pinned checksums are unchanged and are still
  checked after the download and again for every extracted file, so trying a second host can never
  widen what gets installed. An address outside the two known hosts is refused before any request is
  made.
- An optional component part moved to another host without a new core release: the address is built
  from the configured host, the kind and the part name, and the address recorded inside the already
  published index is the fallback.

### Added

- **The Anopheles midgut has values instead of a name.** `Pf_host transcriptome · Anopheles midgut`
  is filled from GSE284537 as a per-sample pseudobulk of the dsGFP control arm, four replicates per
  timepoint, counts per million within a sample and then the mean of the replicates. Host slots go
  from 19 to 20 of 50. A pseudobulk of single-cell data is not a bulk library: a value is the average
  of a cell mixture whose composition changes between 36 hours and 7 days, and the registry note says
  so.
- **Anopheles has its own gene table**, `ag_host_genes.parquet`, keyed on VectorBase AGAP gene
  identifiers. A host table keys on the canonical identifier of its own organism and says which; the
  human and mouse tables are untouched. 12,574 of 12,614 genes of the space carry a value (99.7 %);
  the rest stay missing rather than zero.
- **Host protein spaces open through their own lenses**, tissue and parasite-facing, and an installed
  host gene pack is a live entry in the menu rather than something only the file system knows about.
- The quantifier runs host salmon in a later pass for the three slow projects only, so a deep run is
  not held behind a host index it does not need yet.

### Data

- Data release 0.0.13.0: 10,934 files, 945.9 MB. The same files as 0.0.12.0 with `slots.json`
  replaced and five added -- the Anopheles gene table, the Anopheles midgut deposit and the three
  host graphs the protein lenses read. An installed copy gets the Anopheles slot only from this
  download.

## 0.0.12.0 — 2026-11-13

### Added

- **Cryptosporidium has its first measured transcription slot.** `Cp_transcription · oocyst` is filled from
  GSE271211 (PMID 39354600): the three time-zero inoculum samples, undigested oocysts in triplicate, and not
  the twelve digestion arms. It grades B with 2,566 of 3,923 genes (65.4 %). Genes the identifier map does
  not reach stay missing rather than zero. The slot definition ships in this release; the Cryptosporidium
  gene table is still built locally and is not part of the data download.
- **The rail down the left is a tree of what ParaScape can do.** It was a flat list of six headings with the
  modules of each under them. It now opens on a progression: under **Start**, the subject you have -- one
  gene, a list of genes, a trait, a screen of your own, a question, a job -- and under each of those, the
  modules that read it, ready ones first and a blocked one kept with the reason it cannot be taken. Under
  every module sit the views behind it and the modules that follow it, so all 32 named views are reachable
  from the rail. Every row is computed from the one module catalogue and the declared subjects
  (`parascape.tree`, drawn by `parascape.module_tree`); nothing about what leads where is written down twice.
- **The navigator search finds a module by what it does and by what you would call it.** Module names and the
  names of the 32 views are ranked together, so "coexpression" opens on the tab of the Expression panel and
  "expression" on the module. A module is also found by the subjects it reads, which come from its declared
  ports, and by the words a parasitologist uses rather than the name on the tile -- "interactome",
  "pulldown", "LOPIT", "rhoptry", "CRISPR", "UMAP", "AlphaFold", "RNA-seq", "gene set" -- none of which
  matched anything before. The eight bands of the ranking are declared in `parascape.modules`. A search with
  matches shows cards, as before; only a search with no match asks the assistant.
- **Five more modules can save their settings under a name.** The Gene card, the Gene list card, Infer,
  Predict and Screen each have a Recipes group, as Map and Network already did and as every spaCR screen does.
  A recipe keeps the settings of a module and never the subject it is acting on, so a Gene card recipe says
  how a gene is read and applies to whichever gene is in the card. The Predict recipe is the one that was
  most obviously missing: a run is only comparable with another run made the same way.
- **Infer offers what to do next with an answer**, as Predict already did. Both hand on a claim, and both
  read the same list of what follows one.

### Fixed

- **Six modules asked for a gene they do not read.** Jobs offered "a gene id or a word of its product, then
  Return" above the list of what is running, and Console, Gallery, Drop, Strategies and Scorecard did the
  same. A module now offers a control for a subject only where it declares that it reads one, and the six
  give the room to what they actually show instead.
- **The name on a tile and the name on the module behind it are the same name.** Five modules disagreed with
  themselves: the tile said "Gene" and the module said "Gene card", the tile said Network was "a gene and its
  neighbourhood, edges you define" and the module said "every gene and the links between them, yours in
  focus". The masthead is read from the one catalogue, and where the module had the plainer words those are
  now what the tile, the tree and the search say too. The Gene module is called **Gene card** throughout.
- **A crowded row of buttons cut its labels at both ends.** "Open a saved bundle…" was drawn as "pen a saved
  bundle" and "Save everything as a bundle…" as "everything as a bur", so neither said which button it was. A
  label too wide for its button is shortened with an ellipsis and given in full in the tooltip.
- **Tables said what their columns were before anything was loaded into them.** The Drop module said
  "NTIFIER IN THE F" for "identifier in the file", the Scorecard said "NFERRED CLAIMS", and the Information
  module cut "evidence (reference · dataset)" in half.
- The Gallery told you to "run walk hyperparameters on the Map tab". There has been no Map tab since the Map
  module was built; it says to open the Map module and use "Find the best map for a label".

- The landing could vanish the moment the main window appeared, depending on whether a 400 ms timer fired
  before the window manager reported its panels visible. The guard is a deadline read when the signal arrives
  rather than a timer that arms, so there is nothing left to race.
- A result card drew a long name over its own edge: a strategy named by a whole sentence ran to four lines in
  a square with room for three.

- **The Toxoplasma bradyzoite slot was two thirds cat gut.** `transcription · bradyzoite / tissue cyst` read
  14 samples of `rna108740_Day` that the submitter declares enteroepithelial stages from *Felis catus*. They
  now belong to `transcription · in vivo enteric`, as an alternative under policy `one`, so a log2 ratio is
  never averaged with FPKM.
- **The Toxoplasma tachyzoite protein slot was mostly not tachyzoites.** `protein abundance · tachyzoite`
  read nine AP2XII-1-depleted abundance columns and three fold changes beside the untreated ones. It now
  reads the untreated columns only, and the twelve have two slots of their own, `protein abundance ·
  pre-sexual reprogramming` and `protein change · pre-sexual reprogramming`, kept apart.
- The Toxoplasma map is rebuilt on the corrected slots: 8,140 genes, 331 features (was 319).

### Data

- Data release 0.0.12.0: 10,929 files, 944.3 MB, the same files as 0.0.11.0 with three replaced --
  `slots.json`, `slot_hierarchy.json` and `graph.npz`. An installed copy gets the slot corrections above
  only from this download.

### Changed

- The word "recipe" now means one thing: a saved bundle of module settings, as in spaCR. The way of asking one
  biological question in the Infer module, which was also called a recipe, is now a **question template**.
  `parascape.recipes` became `parascape.question_templates` (`Recipe` is `QuestionTemplate`, `RecipeResult` is
  `TemplateResult`, `RecipeStore` is `TemplateStore`, `questions.as_recipe` is `as_template`,
  `report.recipe_pdf` is `question_pdf`), and the settings recipes took the plain name, `parascape.recipes`.
  Files written by the old store have the same fields and still load. Code that still imports `run`, `close`
  or the other old names from `parascape.recipes` fails with a message that names the new place.

## 0.0.11.0 — 2026-11-10

### Added

- Five further organism spaces, declared and installable as data packs: rat, cat, *Anopheles gambiae*,
  *Anopheles stephensi* and *Plasmodium vivax*. Each carries its Ensembl gene build, and the rat and cat
  spaces also Bgee expression calls and Ensembl Compara human orthologs. They are listed with their real
  state and never shown as calibrated: a space that holds a gene build and no measurements can name genes
  and hold data, and can answer no question until measurements arrive.
- Acceptance checks for those spaces, with the measure chosen per species rather than applied blindly. The
  95 % reviewed-proteome bar needs a reviewed proteome, and the less-studied species barely have one: rat has
  8,239 reviewed proteins, cat 234, *A. gambiae* 303, but *A. stephensi* has 9 and *P. vivax* 11. Where the
  bar would be a statement about nine proteins, coverage is checked instead against an independent gene list
  that someone else's pipeline produced.
- Leakage attacks for the new spaces, so a question answered in one organism cannot quietly borrow another
  organism's labels, and a slot generator that refuses any column two organisms both claim.
- Which labels may legitimately stand beside each other when a question is asked
  (`parascape.label_pairing`): 228 of the 420 ordered label pairs are allowed, the rest refused by name.
- Which strategy is applicable to which space, from the evidence that space actually holds
  (`parascape.strategy_applicability`), rather than offering every method everywhere.
- A multi-task strategy (cross-fitted auxiliary tasks appended as features), completing the five-rung
  strategy ladder.
- Frozen prospective localisation claims and a frozen filled-matrix manifest, so a later run can be held to
  what was predicted before the answer was known.
- Host transcriptome and proteome columns: monocyte and brain cell-type expression from the Human Protein
  Atlas single-cell data, and human and mouse tissue proteomes from PaxDb v6.1 as parts per million of the
  proteome, which is what makes two tissues comparable.
- Plasmodium liver-stage, PfDBSP occupancy and mosquito-stage measurements, derived and shipped as their own
  tables (see the fix below for why they are not merged into the node table).
- A verdict sheet of 27 open source decisions, each with the evidence behind it, for Einar to rule on.

### Fixed

- The mass-spectrometry search no longer runs out of memory. A timsTOF `.d` acquisition is a directory, so
  measuring it with one file size gave 0 bytes, the batch size was chosen as though the run were small, and
  four large runs were searched at once; directories are now measured by their contents. The search cap is
  24 GiB, because the dominant cost is the fragment index rather than the batch.
- Every column of both shipped tables now resolves to an information category, and the loader refuses a
  shipped table carrying a column that does not — an uncategorised column was previously silent.
- The Plasmodium node table is held at the 168 columns the frozen functional recovery benchmarks were
  measured on. Those runs chose 132 features out of that table; from a wider table the same method chooses
  differently, so a wider table is a different experiment rather than the same one with more context. Four
  new Plasmodium deposits are therefore derived and shipped as their own tables but held out of the node
  table (`deposits.HELD_OUT_OF_NODES`) until the benchmark is re-prepared.
- Removed a derived translation-efficiency ratio that had been computed and refused twice before, from two
  instruments. The footprint count stays, because a count is a condition; the ratio does not.
- The column picker reports how many columns were excluded to keep a question from answering itself, instead
  of excluding them silently.
- The Species menu lists every pack space with the state read from disk, rather than a written-in list.
- 144 of 160 candidate studies for empty slots are refused with the reason recorded, so a later pass does not
  re-litigate them.

## 0.0.10.0 — 2026-11-08

- Requires Python 3.12. With PySide6 6.12, Python 3.10 and 3.11 can abort at exit (shiboken over-releases
  `None`, which is immortal only from 3.12).
- Fix the Toxoplasma stage expression summaries: the GSE108740 columns arrive as ln(FPKM + 1), and
  `expr_tachy`, `expr_cyst` and `expr_max` took a second log on top. They are now log2(FPKM + 1) of the GEO
  values; `expr_max` covers the GSE108740 genes only. The map layout, track record, claims, frozen functional
  recoveries (re-run on fresh splits) and the Toxoplasma calibration were rebuilt on the corrected table.
- Human and mouse gene spaces as installable data packs: genes, Human Protein Atlas annotations (human), Bgee
  expression and human-ortholog locations kept as inferred (mouse), reviewed gene-protein links kept apart from
  genes. Listed in the Species menu with their state, never shown as calibrated.
- A gene's links to other organisms open the other end in its own organism (Gene module).
- Per-class records (recall, precision, F1, coverage, confusion) for every method and label, derived from the
  per-gene held-out rows; the harness now keeps per-gene rows too.
- Curated units on value scorecards; measured redundancy between columns reported on every harness run.
- Inference atlas manifests for both parasites, a resumable track-record builder, and human and mouse pilot
  benchmarks on their own truth.

- Browse the information map: one row per gene trait with its value, calibrated
  probability, source tier and the published reference behind it, plus that gene's
  measured binding partners. An observed fact, a measured negative and a cell that
  was never measured are three visually distinct states, so an empty cell is never
  read as "no". A trait view gives coverage by source tier and the value
  distribution. The banner stating that no predicted values are present is computed
  from the loaded release rather than written in, so it cannot go stale.
- Record the map as three aligned tables of 8,140 genes: values, calibrated
  probabilities and sources, with a long-form evidence table and a pair table
  behind the per-gene summaries. Adding a trait is one registration plus its
  evidence rows, and no other column changes.
- Add 266 expression columns from the uniform reprocessing, preferring values
  relative to a control, then internally normalised, then absolute. A strong
  perturbation reproduces across two independent studies at a Spearman of 0.85,
  the sign inverts for the opposite perturbation, and a no-effect control gives
  nothing.
- Add 313 protein-domain columns and the named classes, and sequence, mature,
  transmembrane-flanking and Foldseek 3Di regions for every gene, 92 % covered.
- Record 66 host-facing and 32 not-host-facing genes from a review of 140
  published claims, with the three-valued distinction between exported, retained
  and untested; and 242 genes with an experimental or curator-stated function
  class, up from about 25.
- Score host-facing, function and binding-partner prediction against held-out
  labels and publish every scoreboard. Nothing is written into the map as a
  prediction: no strategy reached the required 90 % held-out precision, and the
  reason differs per trait.


## 0.0.9.0 — 2026-10-31

- Keep all 574 original quantitative tables in independently verified GitHub
  components. The core retains their source metadata and processing identities;
  the browser offers a download when a selected table is missing, with progress,
  cancellation, retry and offline reuse. Preserve all 452 earlier quantity tables.
- Include 48 original transcript quantity layers and 74 original target-table
  layers, retaining exact identifiers, literal tokens, reported quantities and
  sample annotations. Target and transcript estimates remain distinct from
  gene-level sums and independent biological replicates.
- Browse 180 source matrix/layer entries, including 38 HDF5 CSC matrices and
  76 original AnnData layers. Preserve source orientation, typed axes, explicit
  zeros, duplicates and numeric representations; keep each layer separate.
- Include 337 verified RNA study/run entries across 25 studies. Preserve all
  43,143,873 earlier RNA cells exactly. Record source-specific units and numerical
  QC without assigning unvalidated biological quality or stage/strain scores.

- Label HDF5 value strings as derived decimal values in sparse tables and
  tooltips, matching the binary-source provenance retained in exports.
- Read checked binary HDF5 CSC source records with their original axes and
  numeric values. Keep derived decimal coordinate/value strings explicitly
  distinct from original text tokens in query and export provenance.
- Find original transcript measurements by their exact reported parent gene_id.
  Retain separate transcript rows, source units and query evidence in exports;
  do not infer gene-version equivalence or sum alternative transcript analyses.
- Reject repeated, overlapping or absent RNA comparison runs and known shared
  submitted samples. Refuse invalid numerical inputs and mismatched TPM axes.
  Comparison exports now include checksum-bound sample, normalization, input
  and processing records while keeping biological independence unverified.
- Inspect source-bound binary-workbook QC before downloading cell payloads.
  Filter complete source verification separately from decoded-value reader
  agreement; retain encoding differences, original errors and formula-cache
  bytes in source details and export sidecars. Preserve earlier receipts and
  CSV values, and keep biological quality and measurement roles unreviewed.

- Browse complete original workbook rows, including hidden worksheets, duplicate
  cells, source numeric text, legacy binary64 values and formula caches. Search
  literal text labels in a chosen column and export every selected cell with
  source, checksum, verification and treatment records. Unknown biological
  quality, units and sample roles remain explicit.
- Keep workbook payloads outside the wheel and core data archive. Offer selected
  GitHub component downloads with verification, cancellation, retry and offline
  reopen; preserve explicit local collections and all existing sparse datasets.

## 0.0.8.0 — 2026-10-31

- Expand the portable snapshot to 452 original quantity tables, including all
  313 newly reconciled archive and gene-table quantities. Keep original integer,
  fractional, missing and source-token values and all earlier quantity files.
- Include 330 verified RNA entries across 25 studies and 124 matrices. Preserve
  every earlier feature/sample axis and all 42,752,169 prior RNA cells exactly.
- Browse 66 original sparse matrices with their 130 complete source feature/cell
  metadata tables. Download selected matrix/axis components from GitHub as needed,
  reuse shared metadata, verify checksums, cancel/retry and reopen offline. Large
  files use bounded parts outside the wheel and core bundle.
- Stream billion-record queries one physical row group at a time. Keep original
  coordinates, duplicate records, labels, metadata and numeric tokens; complete
  exports include records beyond the preview and an explicit treatment sidecar.
- Inspect whole-source coordinate QC and optionally require proven zero repeated
  coordinates. The audit covers 2,264,669,823 stored records without aggregation.
  Unknown counts remain unknown. These checks do not assign biological quality,
  stage/strain confidence, gene equivalence or independent-sample status.
- Preserve all processing and source-context records. Dataset acquisition,
  remaining formats and broader scientific comparison QC remain incomplete.

## 0.0.7.0 — 2026-10-30

- Expand the separately downloaded snapshot to 139 original quantity tables,
  including source-labelled accession abundance groups, log2 quantities and
  row-wise protein reports. Preserve every earlier quantity file and keyed RNA
  value; extend the snapshot with independently verified RNA runs.
- Keep accession-cell components distinct from protein-group identifiers, with
  76,260 original component occurrences across three tables. Expose missing
  reference declarations without treating unavailable mappings as absent expression.
- Inspect individual original rows and columns, including original conditions,
  replicate declarations, qualified evidence, repeated/duplicate metadata fields
  and review-only filename-stem candidates. Preserve selection identity through
  sorting and clear stale details when the query or context changes.
- Include recurring source-row ambiguity audits and immutable processing records.
  These descriptions do not infer biological sample independence, gene equivalence,
  scale compatibility or biological quality scores.

- Show original protein source flags with an opt-in exclusion of literal source
  `+` flags. Preserve missing/unfamiliar declarations, repeated original rows and
  all source files. CSV exports now carry a separate source-bound treatment record;
  all-excluded results remain auditable and whole-source QC stays unfiltered.

## 0.0.6.0 — 2026-10-30

- Filter Other measurements by study, source file, assay or quantity label, with
  visible source counts and selection preserved on refresh. Clear prior values,
  exports and source dialogs when the source filter changes; editing feature
  queries also invalidates earlier results so CSV exports retain the right source.

- Expose 62 original aggregate/channel intensity and reported-ratio fields from
  29 acquired protein files. Reconcile all 85,899 cells, preserving 8,662 missing
  cells, source flags and literal tokens. Keep quantity families and unresolved
  source roles explicit without treating scalar fields as independent samples or
  applying normalization again. Existing measurements remain unchanged.

- Admit original corrected and uncorrected reporter-channel intensity tables as
  separate quantity families. The first source retains 59,280 cells across twelve
  family/channel columns and 4,940 original protein-group rows per family. Preserve
  counts, flags and source tokens without inferring sample identity from channel
  numbers. These tables follow the frozen 0.0.5.0 data snapshot.

- Search whole original protein-group values through exact group components,
  submitted gene labels and separately qualified reference declarations. Preserve
  ambiguous occurrences, original row identities and full CSV provenance without
  duplicating measurements or asserting unique-gene abundance. The first native
  collection reconciles 601,605 evidence occurrences across 129 quantity tables;
  it is outside the frozen 0.0.5.0 data snapshot.

## 0.0.5.0 — 2026-10-29

- Browse original reference header identifiers and explicit source gene
  declarations in Compare → Reference identifiers. Preserve repeated records,
  case, version suffixes and source hashes; do not convert symbols or approve
  canonical gene equivalence. The first local index covers 46 acquired FASTA
  occurrences / 30 distinct file contents / 297,621 header records.

- Show exact submitted experiment-label candidates for 357 protein quantity
  columns across six projects. Preserve all source rows and fractions without
  inferring the correct quantification input table or biological replication.
  Sixteen consistent design tables are independently reconciled; four irregular
  tables retain their original cells as explicit review gaps.

- Browse source columns and submitted factors without a feature query. Bind exact
  filename associations to measurement manifests, preserve repeated SDRF rows and
  duplicate fields, and retain provenance in value CSV exports. Eleven filename
  matches and five submitted-row associations are represented; unmatched filenames
  and unreviewed column roles remain explicit.

- Import original wide `PG.Quantity` protein-group matrices with exact source
  headers and group identities. Two additional files add 135,116 source cells;
  earlier quantity data, tokens, column metadata and row annotations are unchanged.
  Full source-cell validation and original-row QC remain required.

- Show original PRIDE project metadata and submitted SDRF designs in Dataset
  coverage. Independently reconcile 52 design files / 1,392 rows across 49 projects,
  preserving duplicate headings, repeated labels, exact filename links and five
  unresolved references. Projects without represented designs remain explicit.

- Add 63 original protein-group quantity tables from 26 source files across 14
  projects, independently checking all 928,590 cells. Keep Intensity, LFQ and iBAQ
  separate, retain original quality flags in tooltips/CSV, and preserve Workbench
  data in an independent collection. Source-column roles and cross-study
  compatibility remain under review; no filtering or imputation is applied.

- Add Other measurements browsing and full-matrix QC for independently reconciled
  deposited values. Seven Workbench tables retain all 57,468 source cells, literal
  tokens, original units, sample factors and row identities; missing cells remain
  missing and repeated feature names are never averaged.

- Browse independently reconciled Metabolomics Workbench sample factors, analysis
  metadata, original units and source-representation discrepancies in Dataset
  coverage. Acquired source responses and pending quantitative admission remain
  distinct; submitted raw filenames are not counted as downloaded payloads.

- Add whole-matrix sample technical QC export to Deposited matrices, preserving
  original signed scales, probe denominators, sample/channel metadata and source
  hashes without assigning uncalibrated biological quality scores.

## 0.0.4.0 — 2026-10-29

- Expand the external data snapshot to 307 verified RNA entries and add 147
  original-value matrices, including 131 microarray matrices. Retain original
  sample metadata, assay labels, missing values and source scales.
- Add the Deposited matrices browser, CSV export and optional matching through
  4,127,284 source-declared identifier links across 54 platforms. Preserve
  individual probes, ambiguous associations and annotation provenance.
- Export whole-matrix technical QC for RNA and deposited expression, distinguishing
  missingness, measured zeros and numerical validity. Biological quality scores
  remain unavailable without independent calibration.
- Include expanded acquisition coverage, processing receipts and PRIDE metadata
  in the portable data asset. Original raw sources are not bundled; source scales,
  sample roles and gene versions still require review before cross-study pooling.

## 0.0.3.0 — 2026-10-29

- Update the external RNA snapshot to 305 verified study/run entries from 24 studies, including all eight PRJNA1008424 runs. Retain the existing gene-map features and saved coordinates.
- Include deposited expression and primary metadata for all 371 GEO records in the versioned GitHub data download. Preserve source adapter code, input/output hashes, sample links and processing records; verify the portable data with network and NAS access disabled. The full catalogue remains only partially integrated as measurements.

- Add Dataset coverage browsing for the complete catalogue with separate acquisition and local measurement status. Browse primary GEO sample labels, source factors, multiple channels and shared submitted identities from a separately installed audit pack; preserve missing metadata and processing gaps explicitly.

- Browse deposited expression packs in Compare → Published expression. Preserve original RSEM units, exact identifiers, sample metadata, software and source checksums; keep annotation variants separate and verify pack integrity before export. The initial pack contains six GSE134099 samples against two annotation variants.

## 0.0.2.0 — 2026-10-29

- Host all processed application data in a checksum-pinned GitHub release asset, outside the PyPI wheel and source distribution. Offer a first-launch download popup with progress, cancellation, retry, safe extraction and offline reuse. Add `parascape-data --download` for headless setup.
- Include a provenance-preserving offline RNA-seq snapshot of 296 verified study/run entries from 23 studies, with Salmon and kallisto host-competitive ME49 gene counts, TPM and sample metadata and effective lengths. Coverage remains partial; all already-verified ME49, ME49_host, GT1 and VEG variants for these runs are included in the GitHub data download.
- Add a searchable study/condition/sample/run browser for all 1,011 planned entries, source ENA sample attributes for completed and prioritized Trx1 runs, explicit control/replicate evidence, repeated-sample links and a guard against pseudoreplication.
- Add a Gene expression browser to the Compare dock and `parascape-expression` CSV export command. Compare multiple exact Toxoplasma gene accessions across samples without requiring a NAS. Keep missing measurements distinct from zeros and describe cross-study TPM limitations.
- Avoid deferred Qt deletion crashes in the comparison volcano by rendering the scientific scatter plot through Matplotlib Agg.
- Preserve exact packaged matrix replay across pandas versions with a fixed float64 row-reduction buffer; retain the original matrix, input and coordinate hashes. Check replay early in CI.
- Default the expression comparison engine to the downloaded snapshot; retain `PARASCAPE_OMICS` for external packs. Record input/output checksums, reference lineage, tool versions, transformations and storage precision; verify snapshot contents in release wheels.
- Report signal-paused queue workers accurately rather than treating every active systemd unit as actively processing.

- Avoid a CPU-guard feedback loop where ten background threads restricted to five CPUs report
  high PSI despite idle host capacity. Measure host CPU headroom before restoring the existing
  ten-CPU allowance; tutorial detection and IO/memory protections continue to yield independently.
- Run the existing download/processing queue independently of chat tokens with a persistent
  systemd supervisor. Recover missing workers, retry unfinished passes with bounded backoff,
  verify every planned output and stop owned services only after verified completion. Preserve
  both study entries when a raw accession is shared, and retain corrupt receipts for review.
- Add a CPU-affinity guard for the background processing worker: allow extra CPU capacity during
  sustained quiet, give it back when tutorial capture/validation or resource pressure appears,
  and restore conservative affinity when the guard stops. Other sessions' processes are untouched.
- Add an optional bounded, resumable archive download cache. Downloads can overlap the existing
  sequential worker, with a transfer-rate limit, a free-space reserve and pauses under measured
  CPU, IO or memory pressure. Cached inputs are checksum-checked, validated by the existing worker,
  and removed after expansion; processing methods and the run plan remain unchanged.
- Compare expression between two groups of samples -- strains, a knockout and its parent, a drug and
  its vehicle -- in a new **Compare** tab (`parascape/compare_panel.py`,
  `parascape/expression_contrast.py`, instruction 69). Every convention is a visible choice:
  quantifier (salmon with genome decoys and bias correction, or kallisto), reference (ME49 + host
  transcripts competing for each read, ME49 alone, or the strain's own GT1 / VEG genome),
  normalisation (TMM, median-of-ratios, upper quartile, CPM, TPM), and within-study scaling of every
  sample against its own control so studies can be laid side by side. The test is limma-trend
  (moderated variances), checked on simulations for uniform null p-values and controlled FDR, and
  against a paper: in the TgCRT knockout (GSE116539) it reproduces the published drop in
  endolysosomal proteases (SUB1, CPC2, ASP1).
- A catalogue of 692 Toxoplasma-related omics study records from GEO, SRA, PRIDE and the Metabolomics Workbench,
  classified by what was perturbed and what was read out (`parascape/data/omics_catalogue.tsv`,
  `notebooks/omics_catalogue_2026_10_17.ipynb`). `scripts/omics_quant.py` streams the 1,011 runs of
  79 knockout, drug and strain RNA-seq studies from SRA, quantifies each every documented way and
  keeps only the results; the matrices ship separately as an expression pack.

## 0.0.1.0

- Browse all recorded labels and functions in Discoveries, with separate source
  annotations, strategy coverage and host-source status.
- Add organism-qualified queries, dataset inventories, provenance and mapping-loss
  audits. Record citation-rate, recency and coverage factors for dataset selection;
  unsuitable sources and missing bibliometrics remain explicit gaps.
- Add protected benchmark roles, source exclusions, training-only controls,
  versioned inference artifacts and row-level scorecards. Preserve abstentions,
  unsupported profiles and both coverage and accuracy denominators.
- Ship frozen functional annotation-recovery tests for Toxoplasma EC/Pfam profiles
  and Plasmodium complete EC-major profiles, including native kNN and random forest.
  These tests measure recorded annotation recovery, not independent biological accuracy.
- Compare paired Plasmodium methods by gene, major class and complete profile.
  Inspect agreement, conflicts, shared errors, native method cards and exact exports.
  Pooled profile rates include descriptive whole-group intervals; class-specific
  paired intervals and calibrated probabilities remain unavailable.
- Recover missing processed sources, review host expression/reference versions and
  withhold ambiguous host-symbol projections. Independent human/mouse gene spaces,
  inference packs and broader literature replacements remain unfinished.
- Add a local continuation monitor that logs observed activity and stop reasons.
  Update the action ledger and handoff without treating partial work as completion.

## 0.54.0

- Claims: ParaScape now generates knowledge about genes nobody has labelled and tests it by evidence
  measured to be independent of the inference that produced it (`parascape/claims.py`,
  `instructions/open/63_claims_generate_and_verify.md`, `notebooks/claims_2026_10_04.ipynb`).
  Every number is measured on held-out genes: a strategy's support becomes a certainty (isotonic,
  calibration error 0.014-0.032 on Toxoplasma compartment); leakage is quantified, not assumed --
  the shared-mistake ratio says how often a verifier repeats the generator's wrong calls beyond
  independence (physical partners 1.1-1.3x, coexpression ~2x, a random forest 3.5x), and each
  evidence family's recovery alone is compared with all evidence together; certainty and
  independent verdicts combine into a verified certainty fit on held-out genes (claims at 0.9 or
  more were right 90-96% of the time). Each label gets the generator that independent evidence can
  test -- stacking, the strongest single predictor, absorbs every kind of evidence and so cannot
  be tested by anything separate. Claims say whether they were tested, untested, or outside the
  range certainty was measured on (42% of unlabelled Toxoplasma genes on compartment, mostly genes
  LOPIT could not detect), and carry their class's prior and the lift over it. Uncalibrated
  recipes make no claims: the binary screen phenotypes would otherwise have offered thousands of
  "confident" claims that were the base rate of "no phenotype". 19,641 claims ship
  (`scripts/build_claims.py`); 43 Toxoplasma and 680 Plasmodium discoveries are tested, at least
  80% confident and at least twice their prior.
- The gene card opens with *What ParaScape claims*; each claim clicks to how it was made, how it was
  tested and what the recipe was worth on held-out genes. A new Discoveries tab lists claims with
  visible, loosenable filters and saves them as a table; a "claims" colour mode draws measured labels
  in full and claimed ones faded toward grey by uncertainty; Start here leads to Discoveries.

## 0.53.0

- The track record now holds every biological label, not only each organism's default: for
  Toxoplasma compartment, LOPIT, membrane topology, any-screen phenotype, cell-cycle phase and the
  actin, apicoplast, egress and replication screen phenotypes; for *P. falciparum* localization,
  the transferred *P. berghei* phenotype and export (12 labels, 1,038,372 rows, 7.0 MB). Columns
  that say where a label came from are left out, and so are `_derived` labels: the stage label is
  the argmax of the expression columns. The first build "recovered" it at 91-100% because the
  record's own runner walked label diffusion's default layer, coexpression, which the strategy
  itself refuses for that label; the runner now applies the same ban (no recorded label changed). Every view names one label and defaults to the organism's
  first; a gene card opens its other labels at once from the record and computes only what the
  record lacks. The build takes `--workers` (about an hour on four) and no longer skips set
  hold-outs for slow strategies, which had made the file depend on how busy the machine was.
- The category page of the track record also lists every strategy with two measures, right overall
  and right per class averaged so small classes count equally, beside what guessing the commonest
  class scores on the same genes (Tg compartment: 20% and 4%).
- Every gene-list setting in the Strategies tab has *Test these*: the same hold-out as Start here's
  *Test on my genes*, for whatever list is in the box.

## 0.52.0

- The track record: every labelled gene held out once, for every one of the 14 strategies that
  call labels, in five folds that never split an orthogroup (`parascape/track_record.py`). Genes
  are also hidden together -- each class at once, and random sets of 1, 5, 20, 100 and 500 -- so a
  strategy that only works when a gene's neighbours are known shows it. Abstaining is counted
  apart from being wrong, rates carry a Wilson 95% interval and are not printed from fewer than
  five answered genes. The record for each organism's default label ships as
  `parascape/data/track_record.parquet` (190,624 rows, 1.4 MB, built by
  `scripts/build_track_record.py`) and is read four ways, each a click from the next: a gene
  card's *If this gene were unknown* section, a class page reached from it (per strategy: right,
  rate, what it was called instead), up again to the whole category (every class, its best
  strategy and rate, and the classes nothing recovers), and a line on each strategy card naming
  where it is weakest, which links to that category page.
  `track_record.my_list` hides a pasted list of your own genes together and asks every strategy.
  `track_record.alone` hides one gene with its orthogroup for any label, not only the shipped
  one, asks the five fast strategies (about 10 s on the Toxoplasma table) and caches the answer;
  the gene card links each of the gene's other labels to it, run as a background job.
  Start here's recommendations quote the record for the label in hand, beside what always naming
  the commonest class would score. Judged on two measures, accuracy and the mean of per-class
  recall, because strategies trade one for the other: label diffusion seeds every class with the
  same mass, and so is right on 15% of held-out Toxoplasma compartments (the commonest-class guess:
  18%) while averaging 23% per class (chance: 4%) -- seeding each gene equally gives 25% and 18%
  instead. It says so. Only a strategy below the guess on both is listed last.
  `notebooks/track_record_2026_10_03.ipynb` (written by `scripts/notebook_track_record.py`) states
  what the record says.
  `instructions/open/62_holdout_track_record.md`.
- Start here: with a gene list given, the results page offers *Test on my genes*. The list's labels
  are hidden together, the five fast strategies are asked for them back on a background job, and the
  evidence panel shows a line per strategy (right of answered, where it placed them) above a gene by
  strategy grid of ✓ ✗ ·, each gene linking to its card (`track_record.list_html`).

## 0.51.0

- Tutorial videos: six silent screen captures of the real application, recorded by the new
  `scripts/tutorial_video.py`, which drives the real `Window` offscreen, grabs each frame with
  `QWidget.grab()`, paints a synthetic pointer, a highlight on the control about to be used and a
  burned-in caption over it, and encodes the frames with `/usr/bin/ffmpeg` to H.264 / yuv420p at
  12 fps. Each clip is 60-65 seconds and uses a different entry point: the find box and the
  evidence panel, the guided Start-here tab end to end, a strategy card and its hold-out test, the
  pregenerated map gallery sorted by how well a label maps, the star map walked from one gene to a
  neighbour, and question 13 of `instructions/open/59_biological_questions.md` run live from the
  question to the genes it names. Nothing is staged: every number and table on screen was computed
  by the shipped code while the clip was recorded. The clips and their posters are written to
  `docs/tutorial/video/` (6.1 MB in all), linked from each written tutorial and from
  `docs/tutorial/index.html` as posters that play on click, and copied into the site by
  `scripts/build_docs.py`, which also gains a Tutorials link in its navigation -- the written
  tutorials were previously built but never published. `scripts/build_tutorials.py` relinks them
  after its own run. They are documentation, not package data, and the wheel is unchanged.
  `notebooks/tutorial_videos_2026_10_03.ipynb` records what they came to and checks that the genes
  named in the sixth clip are the genes the recorded run of question 13 produced.
  `instructions/done/61_tutorial_videos.md`.

## 0.50.0

- Add `instructions/open/59_biological_questions.md`: one hundred biological questions about
  *Toxoplasma gondii* and *Plasmodium falciparum* that the shipped data can answer, each with its
  organism, entry point (Start here, Strategies, Analysis, maps, star map), strategy, exact settings,
  what a good answer looks like, and a literature anchor resolved through Europe PMC and NCBI (no
  identifier typed from memory; every query recorded). `scripts/run_biological_questions.py` runs the
  executed subset and writes `results/questions_2026_09_30/` and
  `notebooks/biological_questions_2026_09_30.ipynb`; `docs/questions.md` lists the questions that
  yielded a result, each reproducible as a panel path or a one-line API call. No strategy, calibration
  number, shipped table or UI behaviour changed.
- Fix the blank panel: with **Background = blobs**, switching between the tabbed right-hand docks --
  Evidence, Analysis, Maps, Strategies, star map, start here -- left the panel switched back to
  painted as nothing but the drifting background, and it stayed that way until the program was
  restarted. Qt lowers the dock it switches away from, which put it under the background; the
  background is an ordinary child of the window, so it then covered a panel that was laid out,
  correctly sized and repainting the whole time. `AmbientWidget.keep_behind` puts the field back at
  the bottom of the stack, called on every tab switch and on each frame, so no reordering can bury a
  panel. Held down by a regression test that compares the pixels over the panel before and after a
  round trip rather than asking whether it is visible, which it always was.
- **Fix: the maps panel's score table only changed for the first map chosen.** `refresh` filtered the
  table by the view and the label alone, so in the panel's default view ("One label, every map" —
  whose rows *are* the maps) picking a second map moved nothing: no marked row, no selected row, no
  change to the sentence underneath. Both views now follow the current map. The label view marks the
  map on screen with ▶, selects and scrolls to its row, and the line under the list names it with its
  recipe and structure score; the map view is filtered as before. Choosing a map from the list, from
  the map combo (which previously refreshed only when its index actually moved) or by double-clicking
  a row all take the same path. The regression test picks map A, then B, then A again in both views and
  compares every cell's text.
- **Many more pregenerated maps per organism**, in six groups instead of three kinds: all measurements
  at n_neighbors 10 / 25 / 60; *all but one family* for every substantial family, not only
  localization; one map per evidence family; one map per individual experiment block with at least 3
  columns (each screen, each expression atlas, each proteomics set, structure, sequence); and curated
  pairs and triples of families, each carrying the biological question it asks — expression end to
  end, fitness + proteomics, sequence + localization, the whole transcript-to-protein cascade, a
  structure-first map with no expression in it at all. A gene is placed at the strictest coverage
  threshold that still places enough genes, so dense and sparse evidence are both buildable.
- **The maps are tuned for structure, without labels.** Every map except the three fixed reference
  maps is searched over six UMAP settings × six HDBSCAN settings and the combination with the best
  `umap_gallery.structure` ships. That score is the geometric mean of `search.map_quality`'s score (the
  partition: share of genes clustered × evenness, zero on a degenerate clustering) and the mean
  silhouette of the clustered points rescaled to 0–1 (the geometry) — either alone is gameable, so a
  map has to be good at both. The search is successive halving as `search.tune_umap` does it: every
  UMAP setting ranked on a 1,500-gene sample, only the best two rebuilt in full. No label is read, so
  the labels are still scored honestly afterwards. Every setting tried, with its score, is recorded in
  the manifest beside the map that won. `search.map_quality` itself is unchanged.
- **The maps panel is navigable at that size**: a tree grouped by what each map was built from, a
  filter box, a sort box (gallery order, structure score, how well the chosen label maps, genes
  placed) and a Group checkbox that flattens it into one best-first list. Every row states the map's
  size, cluster count, structure score and the chosen label's skill, and its tooltip has the full
  recipe and how many settings were searched. Thumbnails are drawn lazily per expanded heading and
  subsampled, since they are painted point by point. Every control has a tooltip.
- The gallery build is checkpointed one map at a time into `results/umap_gallery_checkpoint`, so a
  stopped or frozen run resumes instead of starting over, and `--out` writes a gallery outside the
  package. `docs/guide.md` documents the groups, the structure score, the navigation and the command
  for building a larger gallery locally.
- **The star map no longer twitches when a gene is hovered.** The hover text went into a
  word-wrapping label in the same layout as the view, so a longer line made the label taller, the
  view shorter and the resize handler re-framed the whole graph: moving the pointer moved the map.
  The hover box and the headline now have fixed heights and a size policy that ignores their text;
  the view re-frames only when it really changed size; `fit` uses the rectangle the *layout* fixed
  instead of `scene.itemsBoundingRect()`, which answers differently while an item is hovered; a
  hovered link changes its colour and no longer its pen width, and its bounding rectangle has a
  fixed margin; and hover text is rebuilt on a 40 ms timer rather than on every mouse-move event.
  Positions are cached per centre, mode and connection rules, so the same picture is laid out once.
  A test hovers every visible gene and link in turn and requires the transform, the visible scene
  rectangle, the scene bounds and every item position to be identical, to the bit, throughout.
- **Two larger views of the network**, chosen beside the gene box. *neighbourhood* grows outwards
  from the centre gene for up to four hops, strongest links first, up to 2,000 genes. *whole
  network* lays out everything the connection rules leave, up to 3,000 genes and 30,000 links, with
  the twelve largest clusters coloured (label propagation, deterministic). Both degrade by keeping
  the strongest links and the best-linked genes, and say on screen what they left out. Drag to pan,
  scroll to zoom around the pointer, click a gene to re-centre, double-click to select it on the 3D
  map, **Fit** to re-frame, and a minimap in the corner shows where the view is and jumps on click.
  They are drawn by a new canvas that builds one `QPainterPath` per source and strength bucket once
  and paints it into a cached pixmap: panning, zooming and hovering rebuild nothing, and the spring
  layout never runs from a paint handler.
- **The user defines what counts as a link.** Per-source toggles (each measured layer, each
  strategy, your own runs) as before, plus a minimum-strength slider, a maximum-links-per-gene cap
  and an "at least N different sources must agree" rule. The resulting network is counted live --
  "4,812 links between 3,104 genes from 3 sources" -- with what each rule removed. A definition can
  be saved and reloaded by name and is kept with the user's other state
  (`star_edges/star_definitions.json` under `paths.user_cache_dir()`), so "crosslink +
  co-expression, 2+ sources" comes back next session. Every control has a tooltip saying what it
  does and why.
- `parascape.star_edges` gains the Qt-free half of all of this: `Definition`, `apply_definition`,
  `counts_text`, `DefinitionStore`, `adjacency`, `neighbourhood`, `overview`, `clusters` and
  `layout`, each with a named bound, and all of it testable without a display.

## 0.49.0

- Add a **start here** tab beside Strategies, which is unchanged: a guided path from what a user
  has to the strategies worth running. One question per screen -- what do you have (a gene, a gene
  list, your own measurement, a label, nothing yet), which organism, the gene / gene set / label /
  measurement itself, and the goal (more genes like mine, predict it, explain it, partners,
  compare two conditions, is it learnable) -- with a clickable trail of the answers to go back to
  any of them. Label and measurement choices show their coverage, so an almost-empty column is not
  picked blind. It ends at three to six recommended strategies, each shown with the Strategies
  tab's own card summary (name, method, grade, the four `scorecard.HEADLINE` bars), one line on why
  it is recommended, the settings the answers decided, and **Run it here** / **Open in Strategies**;
  the map gallery and the star map are offered where they answer the goal better. Ranking prefers
  what the goal is for, then a matching scorecard task, then the calibration grade *for that
  organism*, and says plainly when nothing better than weak exists. The question tree and the
  ranking are Qt-free in `parascape/guided.py`, the view is `parascape/guided_panel.py`, and both
  are reachable from the help search.
- Add a **maps** tab beside Analysis with pregenerated 3D UMAPs for each organism. There are three
  maps of all measurements (n_neighbors 10, 25 and 60), one of all measurements except
  localization, and one per evidence family (12 maps for *T. gondii*, 14 for *P. falciparum*).
  Maps are built from measurements only and clustered with HDBSCAN. Clicking a map shows it in
  the central view with its clusters. A sortable table scores every categorical label on every
  map, read by label or by map. It reports categories → clusters (size-weighted best-cluster F1,
  precision and recall) and the best single category, scored on the F1 of Wilson 95% lower
  bounds so a 2-gene category cannot score 1. Both scores come with a shuffled-label chance level
  and skill, plus coverage and a circularity flag from the leakage closure. **Color by label** is
  one click. **Score map on screen** runs the same scoring on a map built in the app.
  `parascape.umap_gallery`, `scripts/build_umap_gallery.py`,
  `notebooks/umap_gallery_2026_09_29.ipynb`; about 2 MB of data.
- Add the **star map** tab (`parascape/star_map.py`): a navigable network centred on one gene,
  with its linked genes on rings around it. Edges are coloured by source (each measured layer,
  each strategy, your own runs), solid when measured and dashed when inferred, and as wide as
  their strength. Hover shows the gene or the link's layer, strategy, run, setting and score.
  Click to re-centre, Back to return, depth 1-2 hops, per-source toggles and link counts, and
  selection follows the rest of the application and can be sent to the 3D map.
- Add `parascape/star_edges.py`, one store of gene-gene links with provenance. Measured links are
  read from each space's graph. Strategy links are bounded: modules link each member to its 3
  nearest co-members, set expansions link each hit to its 3 nearest seeds, neighbour and partner
  calls link to the genes that made them, and no run adds more than 20,000 links. Ships
  `data/star_edges.parquet`, the links of the default-setting runs of 13 strategies on both
  shipped tables, built by `scripts/build_star_edges.py` and recorded in
  `notebooks/star_edges_2026_09_29.ipynb`. Strategy runs made in the application are kept under
  the user cache (`star_edges/`) and appear in the map at once.
- Add the Lourido lab's parasite-density CRISPR screen (Giuliano et al., Cell 2026, PMID 42580337)
  as the Toxoplasma slot "fitness · parasite density". It has five columns: fitness at low (MOI
  0.3) and high (MOI 3) density, the authors' high-versus-low contrast (negative means needed at
  high density), its Bonferroni p, and the paper's 31 density-inhibited mutants. The arms cover
  7,461 genes and the contrast 5,291. Table S1 reproduces the paper's numbers: r = 0.995 between
  the arms, 31 hits, and the 12 high-confidence hits from the stated rule. The arms are held out
  with fibroblast fitness. The contrast is its own leakage family, and the leakage audit finds 0
  gaps and 0 residual leaks (instruction 56).

## 0.48.0

- The Strategies tab opens each strategy on a card instead of prose. The card shows the name,
  method, task and calibration grade, one line saying what the strategy answers, and four painted
  bars in the same places for every strategy: **Better than chance** (skill), **Reach** (coverage,
  or its task's stated analogue) and two task metrics in plain words (for example "Right calls"
  and "Fair across classes" for label calls). Each bar shows its 95% interval from the shipped
  calibration, a marker at chance, the technical name in small type, and a plain sentence on hover.
  **Run**, **Test** and **Details ▸** sit under the bars. The Guide, Settings and Results tabs keep
  all their controls and move behind Details. A test started from the card shows its result on the
  card in the same four bars.
- Add `scorecard.HEADLINE`, `REACH`, `headline()` and `headline_bars()`, which define the four
  headline bars for each task once, including where their chance levels come from.
- Add an "About this test" box for all 39 strategies (`parascape/strategy_explainers.py`). It has
  four short fields: what the strategy does, how it is evaluated, what failure looks like and why,
  and what success looks like and why. Each field was written from the strategy's own explanation
  and test description. The box is collapsed to one line per field and opens on click.
- Add worked examples: one real failure and one real success per strategy and organism
  (`parascape/data/strategy_examples.json`). They are chosen from the 7,640 calibration runs by
  `scripts/build_strategy_examples.py` and recorded in
  `notebooks/strategy_examples_2026_09_28.ipynb`. Each failure explains its failure mode from its
  own numbers. Each success is re-run once and lists its top five calls for genes without a known
  label. Where a strategy never failed on real data, the failure shown is its self-test on the
  noise table, and the card labels it as such.
- Add `docs/strategy_cards.md`, which renders the same cards, explainers and examples for the
  docs. Help search now opens a strategy on its card, and the Guide, Settings and Results entries
  open Details. Tutorial captions now name the moved controls; the tutorials have not been rebuilt.

## 0.47.0

- Add `NEXT_SESSION.md`, the handoff for resuming work: current state, working rules, the prioritised plan for the per-organism spaces and the traps already met. `HANDOFF.md` points to it.

- Rebuild the Pf display from its own feature slots: 118 resolved features now place all 5,720
  genes, instead of the 20-feature legacy fallback. Display recipes are separate from the shipped
  calibration's inference recipe. Seventeen strategy groupings and both compatibility input matrices
  were checked unchanged; edges, node tables, Tg coordinates and calibration values were preserved.

- Add versioned data packs with SHA256 manifests, per-column license declarations, checked HTTPS
  downloads and atomic activation. A shared space builder refuses lost identifiers, columns or
  measured cells and validates graph order and indices. Pack paths resolve from the user's cache;
  organism builders and published download URLs remain pending.

- Publishing a calibration sweep now merges by organism and strategy, preserving unswept results
  and their original provenance. Writes are atomic; malformed existing files are refused. Generated
  calibration pages include every published space and distinguish the latest sweep from older results.

- Split host protein references into separate human and mouse tables, retaining all 36,579
  identifiers, names and measurements. Resolve the 54 identity-only rows from local UniProt and
  bridge records; keep the migration and source checksums in an executed notebook and manifest.
- Require an explicit organism for every dataset and distinguish human/mouse deposits. Provenance
  queries for one species no longer fall back to another. Host loaders, merges, slot coverage and
  the slot audit now read separate species tables; merges refuse lost values even when new rows
  keep the total coverage unchanged.

## 0.46.0

- **Name each strategy's method.** Every strategy's name now ends with the method it runs in brackets, for example "Hold out a category and search for a map that finds it (UMAP + HDBSCAN)" or "Diffuse a label across one measured network (random walk with restart)". The label is taken from the code each strategy calls, not from its prose. The name appears in the Strategies tab, its Guide, the README calibration table, the strategy and calibration pages and the tutorials. The tab's filter matches it, so typing "HDBSCAN" or "logistic" lists every strategy that uses that method.
- Add `Strategy.method` and `Strategy.name`. A strategy that does not name its method is refused at registration. `strategies.overview()` now has `name` and `method` columns in place of `title`.
- **Give every strategy a scorecard.** Each strategy declares one of six tasks: label calls, ranking, set retrieval, cluster recovery, values or replication. Its self-test reports that task's standard metrics, in a fixed order, on the same hidden genes as its verdict. Label calls report accuracy, coverage, precision of calls, macro precision, macro recall (balanced accuracy), macro F1, weighted F1, Cohen's kappa, MCC, and macro AUROC and AUPRC. Rankings report AUROC, AUPRC and its lift over prevalence, partial AUROC, R-precision, precision and enrichment at the top 1%, recall at the top 10%, best F1 and nDCG. Values report Spearman, Pearson, Kendall, R-squared, normalised RMSE, MAE and top- and bottom-decile recall. Cluster recovery reports weighted F1, precision and recall, ARI, NMI, homogeneity, completeness and the unclustered share. Every metric is checked against scikit-learn and defined once in `parascape.scorecard`, with its range, its chance level and how to read it. The Strategies tab shows the card after every test, with each metric explained on hover. Calibration records every card, and the README and [docs/scorecards.md](docs/scorecards.md) give each metric's mean and 95% interval for every strategy.
- **Explain every technique.** Each strategy lists the techniques its method is built from, and `parascape.techniques` explains each: what it does and why a strategy uses it. The Guide shows them under the strategy's name. `strategies.metrics()`, `strategies.techniques()`, `Strategy.techniques_table()`, `Strategy.scorecard_table()`, `TestResult.card()` and `TestResult.skill` expose the same from Python.
- **Add five strategies (35-39) in a ninth family, Advanced models.**
  - **Conformal label calls** call a gene only where its conformal prediction set holds one label, with a stated error rate that the self-test checks on hidden genes. They also list the genes whose data leaves two labels possible.
  - **Graph convolution** lets a logistic regression learn from each gene's network neighbourhood as well as its own measurements, and reports how much weight it puts on each.
  - **Random forest** ranks measurements by permutation importance on held-out orthogroups.
  - **Stacking** learns out of fold how far to trust measurement neighbours, a linear model and the networks, for each label and class.
  - **Conformal values** wraps a predicted measurement in an interval that holds for a stated share of new genes, and lists the measured genes outside theirs.
- Label-calling strategies now pass their per-class scores to the scorecard (k-nearest neighbours, network vote, random walk, logistic regression, weighted vote, triangulation, map neighbours, cluster guilt), so macro AUROC and AUPRC are measured rather than missing.
- Document the strategies API in [docs/API.md](docs/API.md): overview, run, test, card, calibration, tuned settings, contexts, and scoring predictions made outside ParaScape.
- Add `parascape.organisms`, one declaration per species space: code, reference, id pattern, tables, partner, life stages, calibration targets and record links. It declares *T. gondii* and *P. falciparum* today, and tests hold it to every literal it will replace. The slot tables, the window's species list and record links, the strategy contexts, the calibration targets and the slot generator's life stages now read it. This is the first step towards separate host and vector spaces ([instruction 53](instructions/open/53_organism_spaces.md)).
- `import parascape` now reaches the main modules as attributes (`parascape.strategies`, `parascape.scorecard`, `parascape.techniques`, `parascape.calibration`, ...), each loaded on first use. Importing the strategies no longer imports Qt: the `Stopped` exception moved to `parascape.stopping`, and `jobs.Stopped` is the same class.
- **Search ParaScape from beside the Help menu**, as in spaCR. The box to the right of **Help** (**Ctrl+Shift+H**, or **Help → Search ParaScape…**) finds every menu command, panel and tab, strategy (by number, name, method, family or question), setting in the analysis panel and Preferences, information slot of both organisms, registered dataset, heading of the guide and tutorial section, and goes to the exact place: the command runs, the panel is raised on its tab, the strategy is selected in the Strategies tab, the setting is scrolled to and outlined, the slot is selected in the slot tree, the guide opens at the heading. The index is built from the menus, panels and registries themselves (`parascape.help_index`, testable without a display); the field is `parascape.help_search`. **Help → Keyboard shortcuts** lists every key the menus bind, and every menu command now carries a tooltip and a status tip.
- Keep the glass style installed once per application, keyed on the Qt application rather than on a Python wrapper that can be collected and remade. The test suite now shares one application for the whole session and closes each module's windows. It had been destroying and rebuilding the application between modules, which left the second one styled with freed memory and segfaulted full runs.
- **Format the menus like spaCR's, and draw everything that floats as translucent black glass.** The menu bar is flat and its words light up when pointed at; menus, tooltips and drop-down lists are rounded panes of translucent black (white on a light theme) with rounded item pills, in spaCR's Open Sans. Preferences, the guided workflows, the slot tree, the import and export dialogs and the explanations are rounded glass cards without a title bar: drag the background to move them, an edge to resize, **✕** or **Esc** to close. The explanations and About no longer freeze the map behind a modal box. Without a compositor (X11) the same panes are opaque near-black with their corners cut; `PARASCAPE_TRANSLUCENT=0/1` overrides the check (`parascape.glass`). Text typed into fields is now light on the dark field grey in the light themes, where it could not be read.
- **Add six verified Plasmodium deposits, and the questions they answer that nothing could ask before.** The *P. falciparum* table goes from 146 to 168 columns and slot coverage from 169/215 to 180/221. It now has a subcellular localization for the first time -- 1,646 of 3,000 schizont proteins in 24 niches from hyperLOPIT, with RAP1, MAHRP1, ACP, EXP2 and GAPDH each where they belong -- plus protein abundance in the asexual blood stage and under Hsp90 inhibition, mRNA synthesis and decay rates from hourly 4-thiouracil labelling, RNA dependence of complexes (898 of 3,671 proteins), the sexually committed proteome, field and between-species variation, and an in vitro evolution resistome whose classified top is PfATP4, PfMDR1, the prodrug esterase, cytochrome b, CARL and PI4K. Five empty slots are answered and six new ones exist because the catalogue could not express these measurements. Every headline number is reproduced from the raw deposit in `notebooks/derive_deposits_2026_09.ipynb`; five further candidates were refused, one of them because the paper's own count of 29 drug-sensitive mutants came back as 40. The audit, with every refusal and its evidence, is [instruction 52](instructions/done/52_data_audit_2026_09_b.md).
- Carry LABEL columns through the deposit merge: a compartment has no mean, so where two accessions resolve to one gene the label survives only if they agree. Before this, `parasite_columns` dropped any non-numeric column in silence.
- Declare seven more same-quantity families for the leakage closure and re-run the audit with eight new held-out targets: 0 closure gaps and 0 residual leaks on both tables.

## 0.45.0

- **Calibrate every strategy.** Each strategy's self-test was run over a grid of its settings, several held-out known labels and five seeds: 5,940 tests in all. The README table gives every strategy's skill at its defaults and at its best setting, with 95% intervals and pass rates. Skill puts every metric on one scale, from 0 for the same procedure on shuffled data to 1 for perfect. The best setting is chosen on seeds 1-3 and reported on seeds 4-5, so the table does not report the luckiest of many settings. Intervals resample held-out targets, then runs within each target, because runs on one label are not independent. On *T. gondii* 26 strategies are reliable, 7 weak and 1 untestable. On *P. falciparum* 20 are reliable, 8 weak, 3 work only when tuned, 2 are untestable and 1 has no skill. [Every number, per target and per setting](docs/calibration.md).
- Show the calibration in the Strategies tab: each strategy's grade in the list, a calibration paragraph in its Guide, and a **Use tuned settings** button. `strategies.overview()`, `strategies.calibration(key)` and `strategies.tuned(key)` expose the same from Python.
- **Correct three self-tests that flattered themselves.** Strategies 01, 04 and 15 were judged against a second search on shuffled labels. That search picks the largest cluster for every label, which scores an F1 near twice the label's share on size alone, and it beat the real labels on four targets of eight. The null now permutes the hidden genes' labels over the same chosen clusters, so a large cluster earns nothing. Strategy 01, the founding question, passes its *T. gondii* self-test under the fair null (0.132 against 0.039), though across all targets and seeds its calibration grades it weak.
- **Stop strategy 16 reporting AUROC 0.99 for arithmetic.** Held-out edges are now scored against degree-matched non-pairs, not random ones. The layer's own source measurements leave its similarity feature. Layers that cannot honestly be held out are refused as targets: derived layers, annotation cliques, literature, and correlation layers whose visible edges determine their hidden ones. On held-out crosslinks it now reads 0.78.
- Make strategies 01 and 02 walk the settings they are given (genes per map, feature sets, grids). Calibrating over settings the test ignored measured nothing.
- Add strategies 33 and 34 and `parascape.graphspace`: one integrated neighbour space from every permitted layer, with per-edge evidence, and a model trained to rank the edges the networks miss. Every number is reported against random, degree-matched and configuration-model non-pairs, with the gap between the first two as its own quantity. A learned embedding was tried and did not beat the interpretable baseline, so the baseline ships. [The measured comparison](docs/graphspace.md).
- **Correct a citation.** The four in vivo CRISPR columns are Giuliano et al. 2024 (PMID 38977907), not the 2019 platform paper: they match that supplement to 5e-8. Re-reading it adds heart and brain fitness and 65 genes.
- Add 21 verified deposits through `parascape.deposits`, each re-derived by an executed notebook (`notebooks/derive_deposits_2026_09.ipynb`). *T. gondii* goes from 402 to 438 columns, *P. falciparum* from 123 to 146, and the host table from 34,630 to 36,579 proteins. Slot coverage rises from 156/204 to 169/215. The audit, with every refusal and its evidence, is [instruction 50](instructions/done/50_data_audit_2026_09.md).
- Measure the slot grouping for leakage instead of asserting it (`scripts/leakage_audit.py`, `parascape.leakage`). The audit found and closed two leaks: the *P. berghei* transfers predicted one another at 0.58, and withdrawing a nutrient predicted fibroblast fitness at 0.76. Afterwards there are 0 closure gaps and 0 residual leaks, and the closure's threshold sits at the 99th percentile of what unrelated columns reach.
- Add five tutorials, each as a GUI walkthrough and a notebook, and a complete guide to every feature ([docs/tutorial](docs/tutorial/index.html)). All are built from the running application by `scripts/build_tutorials.py`.
- Schedule the calibration sweep against measured memory. Each chunk of work runs in a fresh process that reports its peak, and a chunk starts only when it fits under both a job and a system budget. The pooled version grew to 106 GB and took the machine down.
- Fix a chi-squared crash in strategy 05 when filtering a contingency table left a zero margin.

## 0.44.0

- Add a **Strategies** tab to the right of Evidence and Analysis: 32 named ways of using the combined data for inference, grouped into eight families, each with a tooltip, an explanation, a walkthrough, settings that explain themselves, and Run / Test / Stop.
- Give every strategy a self-test that hides known information -- labels, gene-set members, edges or values -- asks for it back, and compares the answer with the same procedure on shuffled labels, random sets or permuted identities. A strategy passes only above its null's 95th percentile by a stated margin.
- Include the two founding questions as strategies 01 and 02: hold out a category and search maps for the structure that recovers it, and find the map where a gene list forms one cluster with high precision and recall.
- Measure every strategy on the shipped tables and show the verdict beside it: 26 pass, 5 fail and 1 is inconclusive on *T. gondii*; 24, 5 and 3 on *P. falciparum*. The [strategy catalogue](docs/strategies.md) and `results/strategies_2026-09-25/` record every number, failures included.
- Add `parascape.strategies` (context, leakage guard, five holdout test patterns, a planted organism for testing) and `parascape.strategy_catalog`; strategies run headless as well as from the tab.
- Add a `join="louvain"` option to `methods.multiplex_communities`: joining agreed pairs by connected components chains every gene into one community when layers agree about different genes.
- Group evidence into families by the slot catalogue's axis, so knockout screens named for a second background or a genetic interaction count as fitness.

## 0.43.0

- Add a 40-slide introduction and practical guide, presented like spaCR's deck: README cover, linked GitHub slide pages, web viewer, PDF and editable PowerPoint.
- Add guided Explore a gene, Predict a trait and Compare a screen workflows with settings help and full run exports.
- Evaluate feature, linear, boosted, PCA, UMAP, masked-factor and weighted-network predictions with grouped folds, target exclusions, calibration and unsupported-call abstention.
- Add classification, regression and multi-label APIs; preserve unknown outcomes and report fixed-class metrics.
- Include 320 frozen ESM-2 sequence features for 8,064 proteins and nine local AF3 summaries for 1,210 exactly mapped genes. Add model-indexing and sequence-encoding commands.
- Publish 29 reproducible localization and abundance comparisons, source ablations, shuffled controls and uncertainty estimates in the [benchmark report](docs/benchmark-0.43.md).
- Use one balanced embedding builder for packaged and interactive maps; record actual algorithms, input hashes and ordered gene identities.
- Add source-level observation records, reviewed literature assertions, candidate explanations and an explicitly heuristic budget API.
- Restore the Plasmodium evidence ledger and prevent fixture builds from overwriting packaged data.
- Share OpenGL resources between organism windows so switching species retains valid shader programs.
- Expand CI to the complete non-slow test suite, repair documentation and display regressions, and declare numerical thread-control dependencies.
- Repair download badges, retain the linked 130-source catalogue and publish forty additional monochrome logo proposals; keep the approved logo active.

## 0.42.1

- Use the GitHub README as the PyPI project description.
- Use full URLs for README artwork, the rotating gene map, and documentation links.

## 0.42.0

- Simplify the map to individual genes; remove Galaxy and Orthogroup summary modes.
- Adopt the Toxoplasma constellation logo, SVG wordmarks, and window icon.
- Rewrite the README and add a user guide and Python API guide.
- Publish generated API documentation through GitHub Pages.
- Add settings help and document application callbacks.
- Fix importing screen tables whose identifier column is already named `gene_id`.
- Fix Plasmodium gene selection and link its evidence panel to PlasmoDB.
- Publish the application and bundled data as one PyPI project, `parascape`.
- Make CUDA dependencies optional through `parascape[gpu]`.
- Include SVG artwork and compressed sequence tables in wheels; exclude saved embeddings.
- Add synchronized version bumps, build checks, and automatic PyPI publishing.
- Develop on `nightly`; publish version increases on `main` to PyPI and GitHub Releases.
- Link all 128 registered datasets and computed layers to their sources.
- Show a 1440×1080, 30 fps gene-map rotation with selected-gene lighting in the README.

## 0.41.0

Existing development baseline before the packaging and documentation overhaul.
Earlier changes are recorded in [HANDOFF.md](HANDOFF.md) and the Git history.
