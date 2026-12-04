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
    - App: not started.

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
