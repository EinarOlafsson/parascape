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

## Where it is decided in the code

`parascape/cluster_all.py`: `block()` (per-column scaling), `weighted()` (the 1/sqrt(columns) study
scaling and the view weights), `default_weights()`; the arms live in `cluster_search` and the levels
in `scripts/infer_bench/f2_staircase.py` (`column_weight`, `block_weight`, `comparable`,
`preprocessing`).

## Status

OPEN, not started. The figure 2 battery is stopped while the spaCR PERISCOPE plates run (agreed
2026-12-31, `/media/carruthers/mnt3/claude/disk_shares.md`); these sweeps queue through sched at P3
behind it.
