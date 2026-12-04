"""Genome-wide co-expression built CryptoCEN's way, and the benchmark that decides between methods.

CryptoCEN (O'Meara et al., PLoS Genetics 2024, e1011158) is the published sister of ToxoCEN, from
the same group and codebase. Reading its methods, one choice stands out as better than ours and is
implemented here so the two can be compared on our own data rather than argued about:

> "For each study, the co-expression rank was estimated by the Spearman rank correlation
>  coefficients of the FPKM values across all runs using in the study ... and then averaged across
>  all studies to give the final network."

**Why that is the interesting idea.** We measured that study identity explains 64.5 % of the variance
in our bulk transcript matrix, and spent effort trying to remove it -- which cannot fully work,
because only 31 of 133 studies carry a matched internal control, so for the rest the biological
contrast IS a between-study difference and removing one removes the other. A correlation computed
INSIDE a study never sees the between-study offset at all. The batch effect is not corrected; it is
never admitted.

**Per-sample normalisation matters HERE, unlike in the clustering.** Spearman between two genes ranks
each GENE'S PROFILE ACROSS RUNS, so scaling a run up or down moves every gene's value in that run and
changes those ranks. That is the opposite of the situation in `cluster_all.block`, which z-scores
each column across genes and therefore absorbs any per-column affine transform exactly. So the
conclusion that housekeeping, TMM, upper-quartile and median-of-ratios normalisation "cannot matter"
is specific to the clustering pipeline and does NOT carry over to a co-expression network -- which is
why CryptoCEN normalises with TMM and upper-quartile factors before correlating. Choosing that
normalisation is an open question for this route, not a settled one.

Two networks are built so the comparison is like for like:

  `per_study_spearman`  CryptoCEN's: Spearman per study, averaged over studies (studies weigh equally).
  `pooled_spearman`     the naive comparator: one Spearman over every run at once, which is what a
                        single matrix gives and what the study effect contaminates.

and judged by `neighbour_voting_auroc`, the guilt-by-association measure EGAD uses and CryptoCEN
reports (its network scored 0.74; BLAST 0.78; all three combined 0.91).

**The multifunctionality trap, which we do not currently control for.** Guilt-by-association rewards
hub genes: a gene wired to everything scores well for every term, so a network of hubs can post a
high AUROC while predicting nothing specific. CryptoCEN reports its 0.74 as evidence it is NOT doing
this. `neighbour_voting_auroc` therefore returns, beside the score, the AUROC obtainable from node
degree alone -- the honest null. A method only beats another if it beats it by more than its degree
null does.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

#: A study needs at least this many passing runs before a within-study correlation means anything.
#: With three runs a Spearman coefficient takes only a few values and is mostly noise.
MIN_RUNS_PER_STUDY = 4


def _rank_z(X: np.ndarray) -> np.ndarray:
    """Each GENE's profile ranked across runs, then standardised, so a dot product is Spearman.

    The axis matters and is easy to get wrong: ranking each RUN across genes is a within-sample
    quantile transform, a different operation, and feeding it to the same dot product yields values
    outside [-1, 1] -- which is how the error was caught here. Spearman between two genes is the
    Pearson correlation of each gene's RANKS ACROSS RUNS, so the ranking and the standardisation both
    run along axis 1. Ties take their average rank.
    """
    from scipy.stats import rankdata
    R = rankdata(X, axis=1).astype(np.float32)
    R -= R.mean(axis=1, keepdims=True)
    sd = R.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return R / sd


def _corr_from_rank_z(Z: np.ndarray) -> np.ndarray:
    """Gene x gene Spearman from per-gene rank-standardised rows: (Z @ Z.T) / n_runs.

    Asserts the result is a correlation. A silent out-of-range value here would propagate into every
    downstream comparison looking like unusually strong co-expression.
    """
    C = (Z @ Z.T) / Z.shape[1]
    hi = float(np.nanmax(np.abs(C)))
    if hi > 1.0 + 1e-3:
        raise ValueError(f"not a correlation: max |r| = {hi:.4f}; check the ranking axis")
    return np.clip(C, -1.0, 1.0)


def pooled_spearman(M: pd.DataFrame) -> np.ndarray:
    """One Spearman correlation over every run at once -- the single-matrix comparator."""
    return _corr_from_rank_z(_rank_z(M.to_numpy(np.float32)))


def per_study_spearman(M: pd.DataFrame, study: pd.Series,
                       min_runs: int = MIN_RUNS_PER_STUDY) -> tuple:
    """CryptoCEN's network: Spearman within each study, then the mean over studies.

    Returns (network, n_studies_used). Every study counts once regardless of how many runs it
    contributed, which is the point: a study with 200 runs must not outvote twenty studies with ten.
    Studies with fewer than `min_runs` passing runs are left out and counted in the return value.
    """
    cols = pd.Series(study).reindex(M.columns)
    total = None
    used = 0
    for _s, idx in cols.groupby(cols.astype(str)).groups.items():
        sub = M[list(idx)]
        if sub.shape[1] < min_runs:
            continue
        C = _corr_from_rank_z(_rank_z(sub.to_numpy(np.float32)))
        total = C if total is None else total + C
        used += 1
    if total is None:
        raise ValueError("no study had enough runs")
    return total / used, used


def rank_network(C: np.ndarray) -> np.ndarray:
    """Correlations replaced by their rank in [0, 1], as EGAD's build_weighted_network does.

    Rank-transforming the edges is what makes networks from different sources summable: a correlation
    of 0.9 and a bit-score of 400 are not on one scale, but their ranks are.
    """
    n = C.shape[0]
    iu = np.triu_indices(n, k=1)
    v = C[iu]
    order = np.argsort(np.argsort(v)).astype(np.float32)
    order /= max(len(v) - 1, 1)
    out = np.zeros_like(C, dtype=np.float32)
    out[iu] = order
    out += out.T
    return out


def neighbour_voting_auroc(net: np.ndarray, labels: dict, genes, folds: int = 3,
                           seed: int = 0) -> pd.DataFrame:
    """Guilt-by-association AUROC per label, with the node-degree null beside it (EGAD's measure).

    For each label the members are split into `folds`; members of the held-out fold are scored by the
    summed edge weight to the members still visible, divided by node degree so a hub cannot win by
    being wired to everything. The score separating held-out members from non-members gives the
    AUROC. `degree_auroc` is the same calculation using node degree ALONE as the score: the AUROC a
    network earns purely by its hubs, and the number a real result has to beat.
    """
    idx = {g: i for i, g in enumerate(map(str, genes))}
    deg = net.sum(axis=1)
    deg_safe = np.where(deg > 0, deg, 1.0)
    rng = np.random.default_rng(seed)
    rows = []
    for name, members in labels.items():
        m = np.array(sorted({idx[g] for g in map(str, members) if g in idx}))
        if len(m) < 2 * folds:
            continue
        y = np.zeros(net.shape[0], bool)
        y[m] = True
        order = rng.permutation(len(m))
        aucs = []
        for f in range(folds):
            hold = m[order[f::folds]]
            seen = np.setdiff1d(m, hold)
            if len(seen) == 0 or len(hold) == 0:
                continue
            score = net[:, seen].sum(axis=1) / deg_safe
            score[seen] = -np.inf                       # genes used as evidence cannot be scored
            mask = np.ones(net.shape[0], bool)
            mask[seen] = False
            aucs.append(_auc(score[mask], np.isin(np.flatnonzero(mask), hold)))
        if not aucs:
            continue
        rows.append({"label": name, "members": len(m), "auroc": float(np.mean(aucs)),
                     "degree_auroc": _auc(deg, y)})
    return pd.DataFrame(rows)


def _auc(score: np.ndarray, pos: np.ndarray) -> float:
    """AUROC by the rank formula; NaN when a class is absent, never a silent 0.5."""
    pos = np.asarray(pos, bool)
    n1 = int(pos.sum())
    n0 = int(len(pos) - n1)
    if n1 == 0 or n0 == 0:
        return float("nan")
    from scipy.stats import rankdata
    s = np.where(np.isfinite(score), score, np.nanmin(score[np.isfinite(score)]) - 1.0)
    r = rankdata(s)
    return float((r[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def summarise(per_label: pd.DataFrame) -> dict:
    """Mean AUROC and the degree null, with the margin between them -- the number that decides."""
    if per_label.empty:
        return {"labels": 0}
    return {"labels": int(len(per_label)),
            "mean_auroc": float(per_label["auroc"].mean()),
            "mean_degree_auroc": float(per_label["degree_auroc"].mean()),
            "margin_over_degree": float((per_label["auroc"] - per_label["degree_auroc"]).mean())}
