# 135 Functional inference from the fitness screens (co-fitness and fitness-profile classifiers)
Einar 2026-12-11: "Can we add co-fitness?" ... "We could also do machine learning approaches using the label catalog as ground truth and treating gene annotation more like a classification task." Asked what to start: "I want to do functional inference based on the fitness screens."
UNDERSTOOD AS: infer gene function from the fitness screens. Today co-fitness is one edge layer (7 screens, r>=0.9, k=25, 88,997 edges) whose measured worth for compartment recovery is 0 (edge_layers.WEIGHT). Rebuild it on all screens with the shared essentiality axis removed, and score function from fitness profiles both as co-fitness neighbours and as supervised classifiers on the label catalogue - against shuffled labels, with family/orthogroup splits and the dated-forward test.
STATE 2026-12-11: started.
- [ ] fitness matrix: every registered screen (20 CRISPR, 4 barcode, imaging, insertion; T. gondii), Pf piggyBac + P. berghei PlasmoGEM barcode screens via orthology (orthology evidence, item 134 weights recorded)
- [ ] normalisation: per-screen scaling, essentiality axis removed (residual/whitening as in DepMap co-essentiality); missing-value handling recorded
- [ ] co-fitness v2 edges; score on complexes/pathways (CORUM, STRING, XL-MS, IP-MS bait-prey) and labels, vs shuffled genes; update edge_layers weight with provenance
- [ ] fitness-profile classifiers per label (logistic, gradient boosting) vs kNN co-fitness vs Infer; family split, held-out genes, dated-forward, shuffled floor; AUPRC, calibration, FDR at certainty
- [ ] which screens/conditions carry which function (feature attribution) - figure
- [ ] calls with calibrated certainty into Infer / gene card if they beat the floor
