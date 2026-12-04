"""Co-expression built CryptoCEN's way, and the two mistakes made while building it.

Both mistakes produced plausible output rather than an error, which is why they are pinned here:

1. The ranking AXIS. Spearman between genes ranks each GENE across runs. Ranking each RUN across
   genes is a within-sample quantile transform, and feeding that to the same dot product gave
   "correlations" of 1.175 -- impossible, and only noticed because the number was out of range.
2. The SIMULATION. The first synthetic batch effect was an independent per-gene offset per study,
   which is noise and which both methods handled identically. A real study effect moves a whole
   PROGRAMME of genes together, and that is what pooling mistakes for co-expression.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from parascape import coexpression_network as CN


def make(n_genes=200, n_studies=6, runs=8, seed=1, programme=True):
    """A true module that co-varies within every study, and a programme shifted per study.

    The programme has NO within-study variation at all: its genes move together only because each
    study sits at a different level. Any method that calls those genes co-expressed is reading study
    identity as biology.
    """
    rng = np.random.default_rng(seed)
    real = np.arange(0, 20)
    spur = np.arange(20, 40)
    cols, study = [], []
    for s in range(n_studies):
        X = rng.normal(0, 1, (n_genes, runs))
        X[real] += rng.normal(0, 1, (1, runs)) * 2.0
        if programme:
            X[spur] += rng.normal(0, 4)
        cols.append(X)
        study += [f"S{s}"] * runs
    M = pd.DataFrame(np.hstack(cols), index=[f"g{i}" for i in range(n_genes)],
                     columns=[f"c{i}" for i in range(n_studies * runs)])
    return M, pd.Series(study, index=M.columns), real, spur


def block_mean(net, ix):
    s = net[np.ix_(ix, ix)]
    return float(s[np.triu_indices(len(ix), 1)].mean())


# ------------------------------------------------------------------ the axis mistake
def test_the_result_is_a_correlation():
    """The check that caught the ranking axis: |r| must never exceed 1."""
    M, st, _r, _s = make()
    for net in (CN.pooled_spearman(M), CN.per_study_spearman(M, st)[0]):
        assert np.nanmax(np.abs(net)) <= 1.0 + 1e-6


def test_a_gene_correlates_perfectly_with_itself():
    M, _st, _r, _s = make()
    net = CN.pooled_spearman(M)
    assert np.allclose(np.diag(net), 1.0, atol=1e-5)


def test_per_run_scaling_DOES_change_the_network():
    """The opposite of the clustering, and worth a test because the intuition goes the wrong way.

    `cluster_all.block` z-scores each column across genes, which absorbs any per-column affine
    transform exactly -- so housekeeping, TMM and upper-quartile normalisation cannot matter there.
    Spearman between genes ranks each gene's profile ACROSS RUNS, so scaling a run moves every gene
    in it and the ranks change. Normalisation is therefore a live choice on this route, which is why
    CryptoCEN applies TMM and upper-quartile factors before correlating.
    """
    M, _st, _r, _s = make()
    rng = np.random.default_rng(0)
    scaled = M * np.exp(rng.normal(0, 0.8, (1, M.shape[1])))
    assert not np.allclose(CN.pooled_spearman(M), CN.pooled_spearman(scaled), atol=1e-3)


def test_a_monotone_transform_of_every_gene_alike_does_not_change_it():
    """What IS invariant: a transform applied identically to all runs, e.g. log. Spearman sees ranks
    across runs, and a shared monotone map leaves those ranks alone."""
    M, _st, _r, _s = make()
    shifted = M - M.min().min() + 1.0
    assert np.allclose(CN.pooled_spearman(shifted), CN.pooled_spearman(np.log(shifted)), atol=1e-5)


def test_a_non_correlation_is_refused_not_clipped_silently():
    bad = np.ones((3, 4), dtype=np.float32) * 10.0
    with pytest.raises(ValueError, match="not a correlation"):
        CN._corr_from_rank_z(bad)


# ------------------------------------------------------------------ the headline behaviour
def test_pooling_reads_a_per_study_programme_as_co_expression():
    """The reason to prefer CryptoCEN's method, as a number: pooled calls the programme co-expressed
    nearly as strongly as the true module, and the per-study average does not."""
    M, st, real, spur = make()
    pooled = CN.pooled_spearman(M)
    per, _used = CN.per_study_spearman(M, st)
    assert block_mean(pooled, spur) > 0.4, "setup: pooling must be fooled for the test to mean anything"
    assert block_mean(per, spur) < 0.15
    assert block_mean(per, real) > 0.4, "the true module must survive"
    assert block_mean(pooled, spur) - block_mean(per, spur) > 0.3


def test_both_methods_agree_when_there_is_no_programme():
    """With no structured study effect the two must be close: the per-study average is not simply a
    different answer, it is the same answer without the contamination."""
    M, st, real, _s = make(programme=False)
    pooled = CN.pooled_spearman(M)
    per, _u = CN.per_study_spearman(M, st)
    assert abs(block_mean(pooled, real) - block_mean(per, real)) < 0.25


def test_studies_with_too_few_runs_are_left_out_and_counted():
    M, st, _r, _s = make(n_studies=4, runs=8)
    st = st.copy()
    st.iloc[:2] = "TINY"                       # 2 runs taken from S0, which keeps 6 and still counts
    _net, used = CN.per_study_spearman(M, st, min_runs=4)
    qualifying = int((st.value_counts() >= 4).sum())
    assert qualifying == 4 and used == qualifying, "only studies with enough runs may contribute"
    assert "TINY" in set(st) and st.value_counts()["TINY"] == 2


def test_every_study_weighs_the_same_regardless_of_run_count():
    """A study with many runs must not outvote several small ones."""
    M, st, _r, spur = make(n_studies=4, runs=8)
    big = M.copy()
    extra = M[[c for c in M.columns if st[c] == "S0"]]
    big = pd.concat([big, extra.rename(columns=lambda c: c + "_dup")], axis=1)
    st2 = pd.concat([st, pd.Series("S0", index=[c + "_dup" for c in extra.columns])])
    a, _ = CN.per_study_spearman(M, st)
    b, _ = CN.per_study_spearman(big, st2)
    assert np.abs(a - b).max() < 0.2, "duplicating one study's runs must barely move the network"


# ------------------------------------------------------------------ the benchmark
def test_rank_network_is_symmetric_and_in_unit_range():
    M, _st, _r, _s = make()
    R = CN.rank_network(CN.pooled_spearman(M))
    assert np.allclose(R, R.T)
    assert R.min() >= 0.0 and R.max() <= 1.0


def test_neighbour_voting_recovers_a_planted_module():
    M, st, real, _s = make()
    per, _u = CN.per_study_spearman(M, st)
    r = CN.neighbour_voting_auroc(CN.rank_network(per), {"real": [f"g{i}" for i in real]}, M.index)
    assert len(r) == 1
    assert r["auroc"].iloc[0] > 0.9


def test_the_degree_null_is_reported_beside_the_score():
    """Guilt-by-association rewards hubs, so the AUROC obtainable from degree alone must travel with
    the result; a method only wins if it beats another by more than its degree null does."""
    M, st, real, _s = make()
    per, _u = CN.per_study_spearman(M, st)
    r = CN.neighbour_voting_auroc(CN.rank_network(per), {"real": [f"g{i}" for i in real]}, M.index)
    assert "degree_auroc" in r.columns
    s = CN.summarise(r)
    assert s["margin_over_degree"] == pytest.approx(s["mean_auroc"] - s["mean_degree_auroc"])


def test_a_label_too_small_to_split_is_skipped_not_scored():
    M, st, _r, _s = make()
    per, _u = CN.per_study_spearman(M, st)
    r = CN.neighbour_voting_auroc(CN.rank_network(per), {"tiny": ["g0", "g1"]}, M.index, folds=3)
    assert r.empty


def test_auc_returns_nan_when_a_class_is_absent():
    assert np.isnan(CN._auc(np.array([1.0, 2.0, 3.0]), np.array([False, False, False])))
    assert np.isnan(CN._auc(np.array([1.0, 2.0, 3.0]), np.array([True, True, True])))


def test_auc_matches_a_known_value():
    assert CN._auc(np.array([1.0, 2.0, 3.0, 4.0]), np.array([False, False, True, True])) == 1.0
    assert CN._auc(np.array([4.0, 3.0, 2.0, 1.0]), np.array([False, False, True, True])) == 0.0
