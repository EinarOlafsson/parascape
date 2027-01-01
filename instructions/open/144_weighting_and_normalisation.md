# 144 — How studies and kinds of information should be weighted, and how the columns are made comparable

**Einar, 2026-12-31:** "I think we still have some work to do on figuring out how to weight the
different studies and data modalities. The data are currently inconclusive in normalization and
weighting in my opinion."

This item exists because the answer is NOT settled, and the figure 2 staircase must stop being read
as if it were. The profile question is closed: no PCA, every weighted column (`cluster_all.COMPONENTS`
None, Einar 2026-12-31, every column 66.52 against 66.51 for the 99 % PCA). The two levels BELOW the
profile are the open ones.

## What is currently done, and on what evidence

| Step | What runs now | Where it was decided | How strong the evidence is |
|---|---|---|---|
| Per study | each column centred and scaled within its own study, plus the log2 fold change against the matched control of that study | preprocessing level of the staircase | 66.5 against 57.1 for median-centring, q = 0.003 over five folds — the one level with a real gap |
| Making columns comparable | z-score per column across genes | `comparable` level, winner `rank:study` | the four arms (z-score, rank, normal scores, quantile) sit within about 1.5 points of each other on replication and within the error bars on labels |
| Per study size | each study scaled by 1/sqrt(its columns) | `column_weight` level | the level decided with an EMPTY winner: no arm beat doing nothing |
| Per kind of information | each view scaled by weight/sqrt(its columns), weights from `cluster_all_select` | `block_weight` level | also decided EMPTY |

So two of the four levels that this item covers were kept only because nothing beat them, which is not
the same as evidence that they are right.

## The column-weight level is INERT, not tied (measured 2026-12-31)

Before re-running anything, this has to be fixed, because the level never tested its own question.

In `labels_lstair_column_weight.csv` the three arms (`cw:study`, `cw:sqrt`, `cw:cap10`) and the
do-nothing arm sum to **19.9062282489** over the same 25 label-by-fold rows. Identical to ten decimal
places: not a tie, the same computation.

The cause is the order in `scripts/infer_bench/f2_pairs.py`: `weighted_columns` (line 409) multiplies
each column by its weight, then `within_study` (line 413) replaces every column by the RANK of a gene
across the conditions of its study. The ranks of *x w* are the ranks of *x* for any w > 0, so the rank
transform erases the weighting exactly. The level was swept underneath `rank:study`, chosen at the
PREVIOUS level, and that choice silently voided this one.

So the "empty winner" at `column_weight` is not weak evidence that weighting does not help. It is no
evidence at all.

To test the question the level is meant to ask, the weighting has to survive the comparable step:
weight after the rank transform (rank first, then scale the ranked column), or sweep the two together
as said below, or use an arm that ranks cannot erase (dropping or duplicating columns rather than
scaling them). Any arm that is a per-column multiplication under a rank or z-score transform is inert
by construction, and the sweep should assert that an arm changes the embedding before scoring it.

**General warning for the staircase:** a later level can be annihilated by an earlier winner, and the
only symptom is a suspiciously empty result. Every level checks that its arms actually differ.

## How sensitive the current test is (measured 2026-12-31)

Cluster bootstrap over label types on the stored arm scores:

| Level | Best minus worst | 95 % CI | Smallest detectable difference, 80 % power |
|---|---|---|---|
| block weight | +1.26 points | -0.10 to +3.45 | ~2.7 points, paired |
| comparable | +1.28 points | -2.48 to +5.99 | ~6.0 points, paired |

5 folds, but only **5 label types**, and the label type is the unit that generalises. The design can
see a few points and nothing finer, so the 66.52 against 66.51 that closed the profile question is
some 300 times below its resolution: that tie means "not measurable here", never "equal".

Averaging AUPRC to one number per arm also discards the pairing that is already in the data (the same
labels and folds are run under every arm); read unpaired, the same numbers give a worse detectable
difference still.

## A better test, in the order worth doing it

1. **Score per gene and compare paired.** Each held-out gene gets a score under both arms (rank of the
   correct label among the candidates, or the log-loss of its calibrated probability), and the arms are
   compared as a paired difference with a cluster bootstrap over gene families. That is thousands of
   paired units instead of five, costs no new compute, and is the largest single gain available.
2. **Raise the number of label types.** Five is the ceiling on this design whatever else improves.
3. **Planted signal as the primary readout for weighting** (next section): a dose-response curve
   instead of one accuracy number.
4. **Always report the smallest detectable difference** beside the result, so "no arm won" can be told
   apart from "the design could not have seen it".
5. **When arms genuinely tie, decide on another axis**: stability across seeds and across study
   bootstraps, and the calibration of the confidence the app shows. Two settings that predict equally
   well but differ in robustness are not equivalent for a tool people use.

## Why this is inconclusive rather than finished

1. **The staircase cannot see a difference it has no power to measure.** The label arm scores five
   seeds per arm; differences of a point or two sit inside the seed spread. An arm that "did not win"
   may simply not have been separable.
2. **The levels are not independent.** Column weighting and view weighting both answer "what should
   not outvote what", and the staircase fixes one before sweeping the other, so an interaction between
   them is invisible by construction.
3. **The scoring task may not be the one that matters.** Both the weighting levels are scored on
   held-out labels, which reward whatever makes well-measured genes cluster tightly; a weighting that
   helps SPARSELY measured genes would not show there.
4. **The corpus moved.** The weights come from `cluster_all_select` on the 2026-12-01 curated
   selection, with 653 feature columns in 13 views on the frozen snapshot; the release now has 302
   measured columns in 10 table views, and 13 RNA-seq studies were added on 2026-12-30.

## What to do

1. **Re-run the two weighting levels with enough seeds to say something.** Report an interval per
   arm, not a point, and state the smallest difference the design could have detected. An arm that
   cannot be separated from doing nothing is reported as such.
2. **Sweep the two weighting levels TOGETHER** (column scaling x view weighting) rather than one
   after the other, so an interaction can appear.
3. **Score on the genes the weighting is supposed to help**, not only on the whole set: split the
   held-out score by how many kinds of information a gene carries, and report the sparse genes
   separately.
4. **Add the arms that are missing**: no study scaling at all; scaling by sqrt(genes measured) rather
   than sqrt(columns); per-view weights fitted on development genes against per-view weights set to 1.
5. **Check the comparable level against a contrast the data can settle**, since the four arms tie:
   the question is whether a heavy-tailed column (MS abundance, fitness) still dominates after
   z-scoring, which is measurable directly on the column distributions without any clustering.
6. Until 1-5 are done, the paper and the website say the weighting is the current setting and that the
   arms tie, and do NOT claim it was chosen because it won.

## Planted signal: the positive control that gives the sweeps their power

**Einar, 2026-12-31:** "For weighting also try planting signal at different strengths and in
differently sized studies with different numbers of features."

This is what the held-out label score cannot do. With planted signal the truth is known, so a
weighting can be scored on whether it RECOVERS a signal we put there, and the answer comes as a
dose-response curve instead of one number that ties with every other number.

**The grid.** Plant one group of genes that differs from the rest, and vary three things
independently:

| Varied | Values | What it tests |
|---|---|---|
| strength | the group separation in units of the within-group spread: 0 (negative control), 0.25, 0.5, 1, 2, 4 | the weakest signal each weighting can still recover — the smallest detectable effect, in the field term |
| size of the study the signal sits in | conditions per study: 2, 5, 20, 60 | whether a signal in a small study survives next to a large one |
| features of that study | columns: 1, 3, 10, 50, 200 | whether 1/sqrt(columns) is the right correction, over- or under-corrects |

Plant the same signal in a SMALL study and in a LARGE one in the same run, so the question "does the
big study outvote the small one" is answered directly rather than inferred.

**How to score it.** Recovery of the planted group (adjusted Rand, or precision and recall of its
members in one cluster) against strength, one curve per weighting arm. The useful readouts:

1. the strength at which recovery passes a fixed level — lower is better, and the gap between arms
   is interpretable in a way that 66.5 against 66.4 is not;
2. whether an arm recovers the signal planted in the 2-condition study as readily as the one planted
   in the 60-condition study (if not, the study scaling is not doing its job);
3. **the strength-0 arm is the negative control**: any arm that "recovers" a group that was never
   planted is finding structure in the weighting itself, and that is disqualifying however well it
   scores elsewhere.

**Where to plant.** Into the real weighted blocks, not a synthetic matrix: take the actual corpus,
add the planted columns as a study of the chosen size, and run the real pipeline. A fully synthetic
matrix would answer a question about Gaussians rather than about this corpus. The existing `planted`
fixture in `tests/test_cluster_all.py` is the shape of the idea but far too easy — three well
separated groups, almost no noise columns — so it is a starting point for the code, not for the
design.

**Note on the profile change.** With no PCA and no whitening (2026-12-31), noise columns no longer
each get a direction scaled up to the spread of the signal, so the weighting arms may separate
differently than they did when the staircase ran. That is another reason the empty winners of
`column_weight` and `block_weight` have to be re-measured rather than carried over.

## Where it is decided in the code

`parascape/cluster_all.py`: `block()` (per-column scaling), `weighted()` (the 1/sqrt(columns) study
scaling and the view weights), `default_weights()`; the arms live in `cluster_search` and the levels
in `scripts/infer_bench/f2_staircase.py` (`column_weight`, `block_weight`, `comparable`,
`preprocessing`).

## The readout was measured before anything else was changed (2026-12-31)

Einar: "first we need to make sure that our readout is sensitive enough and captures the correct
information ... prove to me at each step that the readout is sensitive enough, and make graphs."
Measured on the stored arm scores of the labels staircase, on the quantity every decision was taken
on: `(auprc - chance) / (1 - chance)`, in points. Figure, scripts, data and stats:
`parascape-paper/figures/readout_sensitivity/` (commit 4bbccc2).

Three results, none of them comfortable.

1. **Five of the eight levels that compare anything were decided by a difference smaller than the
   difference the test can detect** at 80 % power: entry (2.7 observed against 4.3 detectable),
   columns (9.6 / 22.0), comparable (2.3 / 8.3), block weight (1.7 / 4.0), whitening (4.1 / 10.1).
   Only preprocessing (2.3 / 2.0), components (27.9 / 26.0) and map method (46.1 / 20.0) were
   decided by a difference the design could see.
2. **`column_weight` is inert**, confirmed again on the normalised score: its four arms are
   bit-identical, because the rank-within-study transform chosen one level earlier removes the
   column weighting exactly. That level compared nothing.
3. **The paired test does not keep its nominal error rate.** Simulating the same cluster bootstrap
   over label types with a true difference of zero, it rejects 12-34 % of the time, not 5 %. So a
   "significant" difference anywhere in the staircase is not safe either.

**How many label types it would take.** Drawing larger datasets from the real per-label differences:
the false-positive rate only reaches 5 % at about 20 label types; power at a 1-point difference is
0.23 at 5 types, 0.45 at 100 and 0.55 at 200. 200 label types still do not give 80 % power at
1 point. So a 66.52-against-66.51 tie cannot be settled by adding label types at all: the label type
is the wrong unit for differences of that size.

**What this means for the order of work.** Normalisation and weighting cannot be decided on this
readout as it stands. Before any arm is re-run:
  a. score per gene and compare the arms paired over genes (thousands of units, no new compute
     beyond keeping the per-gene scores);
  b. report the detectable difference beside every arm difference, always;
  c. keep the label-type cluster bootstrap as the generalisation check, but with a bias-corrected
     interval or a t interval on the label means, not the percentile interval, which is what is
     rejecting too often at n = 5;
  d. add label types (the catalogue work of instruction on the Infer tab) to lift the honest floor;
  e. only then run the planted-signal sweeps designed above, and read them as a dose-response
     rather than as a winner.

## The fix: score every gene (2026-12-31, built)

Einar chose "per-gene paired scoring + fixed interval" when the measurement above was shown to him.
Built and pushed the same day (nightly 7278db3a):

- `scripts/infer_bench/f2_labels.py` now splits the one model fit into `out_of_fold` (the held-out
  class probabilities), `fold_scores` (the AUPRC per held-out fold, unchanged) and `gene_scores`
  (one row per gene: its family, fold, true class, the probability given to that class and its
  rank). `--per-gene` writes `genes_<tag>.csv` beside `labels_<tag>.csv`. No arm has to be re-run
  for a different readout: both come out of the same fit.
- `scripts/infer_bench/f2_readout_power.py` compares arms on either unit, with a **t interval over
  the clustering unit** in place of the percentile bootstrap that was rejecting 12-34 % of the time,
  and reports the difference that unit can detect at 80 % power.
- The per-gene quantity is the reciprocal of the rank the model gave the class the gene really has.
  It does not move when two arms are calibrated differently, and the gene family is the cluster
  unit, matching the family-grouped folds.

**Measured on the two extreme arms of `comparable`** (`rank:study` against `rank:normal`), from the
same fits: five label types give +2.27 points, 95 % CI -7.1 to +11.6, p = 0.54, detectable 9.4
points -- no result. 2,455 gene families give +2.02 points, CI +1.1 to +2.9, p < 0.001, detectable
**1.2 points**. The detectable difference falls below the observed one at about 1,000 families.

**And the tie was hiding a disagreement.** Per label type the same change gains 6.1 points on
enzymatic function (EC class) and loses 2.5 on cell-cycle phase, both with intervals clear of zero,
while the other three label types stay undecided. One averaged number called that a tie. Any arm
that wins on average has to be checked per label type before it is taken.

Figure, scripts, data and stats: `parascape-paper/figures/readout_sensitivity/`.

**Still to do before the weighting sweeps.** Re-run each staircase level with `--per-gene` and
score it with `f2_readout_power.py` (no new clustering, the same settings strings); then the planted
signal design below, read as a dose-response.

## Status

OPEN. The readout itself has now been measured (section above) and is not sensitive enough for
the weighting and normalisation levels on its old unit; the per-gene scoring and the t interval
are built (section above) and the levels have to be re-scored on them. The
figure 2 battery is stopped while the spaCR PERISCOPE plates run (agreed
2026-12-31, `/media/carruthers/mnt3/claude/disk_shares.md`); these sweeps queue through sched at P3
behind it.
