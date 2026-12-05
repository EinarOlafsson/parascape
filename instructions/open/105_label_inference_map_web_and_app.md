================================================================================
105 Label inference on the gene map: one implementation, on the website AND in the ParaScape app
================================================================================

Einar, 2026-12-04 (approved plan, then: "all of this should also be wired into the parascape
application itself ... same user interface, only with more options so the user can choose the
hyperparameters for clustering and has control over how labels are called").

STATE (2026-12-04)
    - `parascape/site_inference.py` + `tests/test_site_inference.py` (7 pass): per clustering and label,
      a cluster's known members vote; unknown members get the top value; confidence is an isotonic
      calibration of the vote share against leave-one-out calls on known genes. Positive-only labels
      (host-facing) use positives / members and call only clusters >= 3x the base rate.
    - Website (site-src, protected/parascape-network): being wired with ParaScape defaults first.
    - App (steps 7-9): BUILT 2026-12-04 -- see "APP, AS BUILT" below.

WHAT TO DO
    Website (same data shape the app will use):
    1. Colour by any of the 10 categorical catalogue labels + ParaScape clusters; legend with counts,
       click = select, colour picker, hide; source box from `label_catalogue.source_record`.
    2. Known (filled) / Inferred (ring) / Confidence (ring arc from the bottom, length = confidence;
       greyed unless Inferred is on) toggles.
    3. Gene card: Inference section first, every label known or inferred + confidence, from the
       clustering chosen in the dropdowns; no "(paper)" wording.
    4. Dropdowns: feature step (a_whitened424, b_pca99, d_top50, d_top50w) -> map method
       (UMAP, densMAP, PHATE, PaCMAP, MDE, TriMap) -> setting; and feature step -> clustering
       algorithm (Leiden, Leiden CPM, Louvain, Infomap, nSBM, Leiden-on-PHATE, HDBSCAN) -> k / resolution.
       The chosen ones are named "ParaScape map" / "ParaScape clusters". Changing the clustering
       re-rings within ~1 s (precomputed per clustering).
    5. Everything sealed in the locked page (`{{SEALED_DIR:...}}` in tools/build.mjs).
    6. Release trigger: WS timer polls starplast releases; new tag -> sched low-priority recompute of
       the full grid (`cluster_search` grid + `site_inference`) -> write into site-src -> push.

    App (starplast):
    7. The same map view and controls in the Infer / map module, calling the SAME functions
       (`cluster_search` for maps and partitions, `site_inference.infer_label` for calls).
    8. More options than the web: any clustering hyperparameter (input, k, resolution, seeds,
       consensus runs, HDBSCAN sizes), and the calling thresholds `min_known`, `min_calibration`,
       `enrich` (positive-only), plus a minimum-confidence filter for showing a call.
    9. Export: the current calls (gene, label, value, known/inferred, confidence, clustering) as a table.

HOW TO KNOW IT WORKED
    - Web: switching clustering changes rings and the card; legend select/hide/colour work; source box
      links resolve; the build's leak check passes.
    - App: for the ParaScape default settings the app's calls equal the website's calls gene for gene
      (a test compares them).

TRAPS
    - One implementation: the app must not reimplement the vote or the calibration.
    - The partitions cover only genes with a profile; unprofiled genes are -1 (no call), never cluster 0.
    - Display names are tidied for the legend; raw values stay in the data.

APP, AS BUILT (2026-12-04)
    Where: the Infer module (Navigator > Ask > A question, or Home > Infer), sections "Labels on the map"
    and "The chosen gene: what is known and inferred", installed like Cluster all information
    (`parascape/label_map_panel.py`, `install(module)`, called from `infer_module.py`). No parallel module.
    - Left of the section: the map, painted in software (`LabelMapView`: wheel zoom about the pointer, drag,
      click a gene), a "find a gene" field, the source box (citation, PMID link).
    - Right of the section: the web View panel in its order -- Map (feature step -> method -> setting),
      Clustering (feature step -> algorithm -> setting; "Computed here" joins it), Data used in the
      clustering (the 9 tick boxes, chromatin and CRISPR fitness off; a precomputed subset loads at once,
      any other combination is computed here), Colour by (clusters or any of the 15 labels), Known /
      Inferred / Confidence, the confidence floor, Find where my genes cluster (gene_set_search over every
      map and clustering, in the background), the legend (untick = hide, click name = pick, click swatch =
      colour, unlabelled / not-in-a-cluster row), Edges (most similar profiles | evidence with type ticks
      and colours, minimum types | same cluster | same label value; partners per gene; partner ring).
    - App-only, folded: "Your own clustering, computed here" (feature step, algorithm incl. Infomap where
      installed, k, resolution / Markov time, consensus runs, seed, HDBSCAN min cluster size / min samples,
      map method + its parameters + map profile, similar genes kept, weight of every export view, studies
      left out), "How labels are called" (min_known, min_calibration, enrich; calibration line per label).
    - Compute: `live_compute.cached_compute` through the window job runner (Jobs panel), progress bar from
      the 4 steps, Cancel (cooperative: `compute(..., cancel=)` checks before each step; the panel is free at
      once and a late result is dropped); results cached on disk by `spec_key`
      (`<user cache>/label_map_compute/results/<key>.json.gz`), so a repeat loads at once.
    - Presets: every file of `network_browser/inference_v2/{clusterings,maps}` and `subsets/` (catalogued
      from index.json where it lists them, else from the file names), plus the two maps of nodes.json.
      Data folder: `PARASCAPE_LABEL_MAP_DATA` (default /media/carruthers/mnt2/parascape/network_browser);
      study blocks: `PARASCAPE_LIVE_INPUTS` (default /media/carruthers/mnt2/parascape/live_inputs).
    - Export (Actions: "Export the label calls…"): gene_id, gene_name, label, value, value_shown,
      status (known / inferred), confidence, clustering (name, id, thresholds, floor, spec).
    - Gene card: Inference first (every label known, or inferred with its calibrated confidence and a
      below-the-floor mark, or no call), then the cluster mates and the linked genes (links select them).
    One implementation: calls = `site_inference.infer_label` (via `label_map.calls`, value order remapped
    to labels.json); search = `gene_set_search`; compute = `live_compute`. The reading the page does in its
    script (catOf/ringOf/legend/card/links) is `parascape/label_map.py` (no Qt).
    Package changes: `live_compute` gained `Cancelled` + `cancel=` and step progress, `SITE_VIEWS` /
    `site_view_spec` (the tick boxes -> spec; default ticks = the paper spec "all"), Infomap where
    installed (`available_algorithms`); `site_inference` no longer fails when a positive-only label has no
    cluster above the enrichment bar (sklearn refused to predict on 0 samples).
    Tests: tests/test_label_map.py (10, incl. the app calls == the web page script `site_inference.js` run
    by node on the real ParaScape clustering, gene for gene, all 15 labels, and == the counts in
    clusterings/index.json), tests/test_label_map_panel.py (8, real Window: sections and folds, default
    calls == web gene for gene, toggles/floor/hide/pick change the drawing, thresholds reach the calls,
    presets + card + edges, export, compute then cache hit without recompute, cancel), and 3 new in
    tests/test_live_compute.py, 1 in tests/test_site_inference.py.

    STILL OPEN (app)
    - The study blocks (`live_inputs`, scripts/site/export_live_inputs.py) were not yet exported on
      2026-12-04, so a real local compute has not been run in the app (the tests compute on a synthetic
      export of 240 genes). When the export exists the weights and study lists fill themselves.
    - inference_v2/clusterings/index.json was last written by a --default-only run and lists only the
      ParaScape clustering; the app catalogues the 905 grid files from their names, so their display names
      are rebuilt from the file name, not read from the index.
    - "Most similar profiles" edges for the precomputed clusterings need profile_knn.json.gz in the data
      folder (the page has it sealed); without it the app starts on evidence edges, as the page does.
    - The overview of all links (the page draws every link faintly when nothing is chosen) is not drawn;
      the app draws the links of the chosen gene only.
    - The data folder is a workstation path: shipping the presets with a release (Hugging Face pack) is
      step 6 territory.

STATE 2026-12-05 12:45: live-export (run outside sched) stops: the export must reproduce the paper result, but the data grew (item 125: chromatin 11->15 columns, more MS) so a block is (8140,107) vs (8140,293) in the paper pickle. Shape guard committed (clean refusal instead of a numpy crash). DECISION needed: export against current data (paper result kept frozen separately) or rebuild the paper result.
Einar 2026-12-05 13:10: chose "Export current data". DONE: export_live_inputs exports current data by default, manifest records matches_paper / differs_from_paper (--require-paper = strict). Live export written 13:13 (/media/carruthers/mnt2/parascape/live_inputs: 16 views, 738 columns, 91 studies, 18.4 MB) incl. the item 124/125 optional files.
