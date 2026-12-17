================================================================================
Figure 2: every ParaScape choice decided by a test, in the order the choices are made
================================================================================

STATE
    Einar, 2026-12-17: "every decision, including weighting and exclusion criteria
    should be made based on data, on tests we do on our data ... the tests and their
    figures should be done in order of which level in ParaScape they affect, with what
    data to include and how to weight included data at the first level."

    What is true today, and why the instruction exists:
      - INCLUSION is gated on coherence, never on measured usefulness. A dataset enters
        if it passes QC (mapping rate, strain and mycoplasma checks, replicate
        correlation) and curation. The recorded refusals are incoherence arguments
        (a measurement anti-correlated with its own replicate; the H3K4me1 ChIP-on-chip
        whose marked genes have LESS accessible promoters), not performance ones. No
        dataset has ever been excluded for predicting poorly, and none has been kept
        because it was shown to predict well.
      - WEIGHTING is per view, not per dataset: twelve numbers (transcript, translation,
        chromatin, protein abundance, fitness, interaction, sequence, structure,
        conservation, ESM, secondary structure, 3Di) from the 614-trial E15 search,
        scored on cross-validated label recovery. The winner sets chromatin, protein
        abundance and fitness to zero -- a strong claim made about whole data families.
      - EVALUATION is one fixed held-out fifth of gene families, one number per label.
        Einar wants 5-fold cross-validation everywhere it is possible.
      - The published precedent for weighting by measured value is the YeastNet /
        HumanNet family: each data type scored by how well it reproduces a gold standard
        of known gene pairs, then merged. ParaScape scores label recovery instead, and
        at a coarser grain.

WHY IT MATTERS
    Figure 2 is the methods figure of the paper. Any reviewer asks why chromatin is
    weighted zero, why a study with one replicate is in, and why this learner. Today the
    answers are "a search said so", "nothing excluded it" and "it was the default". Each
    is a decision that a test could settle, and the figure is the record of those tests.

WHAT TO DO
    Every test below: macro F1 over all label types, 5-fold cross-validation grouped by
    gene family, the shuffled-label arm as the SIGNIFICANCE TEST ONLY (>= 20 shuffles,
    empirical p, Benjamini-Hochberg across the panel; never a drawn condition). UpSet
    plots (bar or heatmap form) where combinations are compared.

    Level 1 -- which data is included
      1.1 Replicate minimum: 1, 2, 3 replicates per dataset.
      1.2 Each QC filter in turn, at its levels: mapping rate, strain mismatch,
          mycoplasma, replicate self-correlation, host-read fraction.
      1.3 Per-dataset value: leave-one-dataset-out on the held-out labels, and the
          known-pair recovery the network papers use, so we can say whether the two
          agree. The result is a value per dataset, not per view.
      1.4 Decide, from 1.3, whether a dataset is EXCLUDED or merely down-weighted.
          Recommendation on record: weight, do not exclude, because exclusion on average
          performance throws away unique coverage (ATAC is weak on average and is the
          only accessible-chromatin measurement we have). Keep exclusion for failed QC
          and demonstrable incoherence.

    Level 2 -- how included data is weighted
      2.1 Uniform weights against the searched view weights against per-dataset weights
          derived from 1.3.
      2.2 Weighting by coverage (how many genes a dataset reaches).
      2.3 Bias check: a weight fitted on known labels or known pairs rewards datasets
          that concentrate on well-studied genes. Measure it (weight against mean
          publication count of the genes the dataset covers) and report it.

    Level 3 -- preprocessing of the values
      3.1 RNA-seq representation: centred, against control, both, median/MAD, TVN.
      3.2 Replicate summary: mean against median.
      3.3 Per-column scaling and z-scoring.

    Level 4 -- representation
      4.1 Dimensional reduction: none, PCA at several component counts, whitening.
      4.2 Integration: concatenation against similarity-network fusion (the ToxoNet
          method) against the graph embedding.

    Level 5 -- clustering
      5.1 Algorithm and resolution; consensus over seeds.

    Level 6 -- learners
      6.1 Logistic regression, gradient boosting, k-nearest-neighbour vote, label
          spreading, ESM nearest neighbour, orthology transfer. NOTE: the task harness
          already fits all of these on every task and keeps only the stacker, so this
          level costs one run, not six.

    Level 7 -- layering
      7.1 Which layers add: clustering-style learners first, boosting second, logistic
          stacker on top, against each alone. The thought on record (Einar): clustering
          may capture one kind of information and boosting another.

    Level 8 -- the information value of each data modality, with the winner
      8.1 UpSet over the seven data categories (RNA, protein, chromatin, fitness,
          interaction, sequence/structure, ESM): 127 combinations x 11 label classes,
          5-fold. This is the second part of figure 2 and may become its own figure.

    Running already (2026-12-17): the current configuration, every label type, 20 label
    shuffles -- `scripts/infer_bench/f2_heldout.py`, out
    `mnt2/parascape/infer_bench/F2_heldout_2026_12_17`. That is the significance
    backbone, not one of the levels.

HOW TO KNOW IT WORKED
    Each level has a figure panel whose caption states the decision it settles and the
    q value behind it, and the chosen setting in the code matches the winner of its own
    test. A level whose test cannot separate the options says so in the caption, and the
    setting stays where it is for a stated reason.

TRAPS
    - One fold is not cross-validation. The present benchmark reports one number per
      label on a fixed held-out fifth; five folds is a harness change, not a rerun.
    - The 127-combination run at five folds is about 7,000 tasks (about 30 h on three
      workers). Cost it before launching, and reuse `inputs.pkl` rather than rebuilding.
    - A per-dataset weight on a dataset covering few genes is noise. Report the coverage
      beside the weight.
    - Shuffles are the test. They never appear as a condition on an axis.

ALSO FROM THIS SESSION (2026-12-17)
    - ToxoNet (Swapna and Stevens, PLOS Comput Biol 2024) added: n_toxonet_partners for
      652 proteins over 2,063 pairs, and the 1,438 x 420 cofractionation profile stored
      for the next asset build. DONE, nightly 5cff0649.
    - The StarPath entry cited the mBio paper; it now cites bioRxiv 2026.09.01.748362.
      DONE, same commit.
    - OPEN: the MassIVE FTP lister sees only the FASTA folder, because MassIVE answers
      `LIST <path>` with nothing on these subtrees. `scripts/discovery/discover.py`
      `Lister.ls` needs a cwd + NLST fallback, and every MassIVE project listed so far
      should be re-listed afterwards.
    - OPEN: the ToxoNet cofractionation profile is not in the node table; a view has to
      be wired into the asset build.
