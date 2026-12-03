"""The corpus-level questions: that each answer is the one the data support, and NaN when it is not."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from parascape import aggregate_corpus as ag


def _nodes():
    """A tiny node table with one column of each awkward kind."""
    return pd.DataFrame({
        "gene_id": ["g1", "g2", "g3", "g4"],
        # a genome-wide measurement: every gene has a real value
        "atac_promoter_ut": [1.0, 2.0, 3.0, 4.0],
        # a measurement with genuine gaps
        "lopit_prob_map": [0.9, np.nan, 0.5, np.nan],
        # the absence of a measurement, written down as a value
        "compartment_best": ["cytosol", "unassigned", "ER", "unassigned"],
        # a count: zero means never seen, not assayed and absent
        "n_ipms_studies": [2, 0, 0, 0],
        # a derived indicator: non-null for the whole genome whatever was measured
        "lopit_confident": [1, 0, 1, 0],
    })


def test_a_flag_is_not_evidence_that_a_gene_was_measured():
    cols = ag.countable(_nodes())
    assert cols.set_index("column").loc["lopit_confident", "excluded_because"] == "derived indicator"
    assert cols.set_index("column").loc["atac_promoter_ut", "counted"]


def test_unassigned_and_zero_are_not_measurements():
    M = ag.is_measured(_nodes())
    assert list(M["place"]) == [True, False, True, False]        # not the two "unassigned"
    assert list(M["interaction"]) == [True, False, False, False]  # not the three zero counts


def test_the_dark_genome_is_defined_on_gene_specific_evidence_only():
    n = _nodes()
    # chromatin measures every gene, so nothing is dark over all experiment
    assert len(ag.dark_genes(n, ag.EXPERIMENTAL)) == 0
    assert list(ag.dark_genes(n, ag.GENE_SPECIFIC)) == ["g2", "g4"]


def test_agreement_separates_within_and_between_study():
    rng = np.random.default_rng(0)
    truth = rng.normal(size=500)
    M = pd.DataFrame({f"s{i}": truth + rng.normal(0, 0.2, 500) for i in range(2)}
                     | {f"t{i}": truth + rng.normal(0, 1.5, 500) for i in range(2)})
    study = pd.Series({"s0": "A", "s1": "A", "t0": "B", "t1": "B"})
    within = ag.agreement(M, study, within=True)
    between = ag.agreement(M, study, within=False)
    assert set(zip(within.study_a, within.study_b)) == {("A", "A"), ("B", "B")}
    assert set(zip(between.study_a, between.study_b)) == {("A", "B")}
    assert within.spearman.median() > between.spearman.median()


def test_adj_r2_is_adjusted_so_noise_with_many_levels_is_not_perfect():
    rng = np.random.default_rng(1)
    A = rng.normal(size=(200, 12))
    # twelve samples, six levels of two: unadjusted this fits a large share of pure noise
    x = pd.Series([f"L{i // 2}" for i in range(12)])
    assert np.nanmedian(ag.adj_r2(A, x, "cat")) < 0.3
    # a variable the data really carry is found
    signal = A + np.where(np.arange(12) < 6, 5.0, -5.0)
    y = pd.Series(["lo"] * 6 + ["hi"] * 6)
    assert np.nanmedian(ag.adj_r2(signal, y, "cat")) > 0.9


def test_variance_refuses_to_report_zero_when_nothing_is_measured_in_common():
    M = pd.DataFrame(np.random.default_rng(2).normal(size=(300, 6)),
                     columns=[f"c{i}" for i in range(6)])
    M.iloc[:, 0] = np.nan                       # no gene is measured in every sample
    ann = pd.DataFrame({"study": ["A", "A", "A", "B", "B", "B"]}, index=M.columns)
    out = ag.variance_shares(M, ann, (("study", "Study", "cat"),))
    assert np.isnan(out.median_pct.iloc[0])
    assert "measured in every sample" in out.reason.iloc[0]


def test_variance_names_the_reason_a_variable_cannot_be_scored():
    M = pd.DataFrame(np.random.default_rng(3).normal(size=(300, 4)),
                     columns=[f"c{i}" for i in range(4)])
    ann = pd.DataFrame({"stage": ["tachy"] * 4}, index=M.columns)
    out = ag.variance_shares(M, ann, (("stage", "Stage", "cat"), ("absent", "Absent", "cat")))
    assert "two levels" in out.reason.iloc[0]
    assert out.reason.iloc[1] == "not recorded for this data type"


def test_effective_dimensionality_sees_co_regulation_and_the_null_does_not():
    rng = np.random.default_rng(4)
    loadings = rng.normal(size=(400, 3))
    scores = rng.normal(size=(3, 40))
    M = pd.DataFrame(loadings @ scores + rng.normal(0, 0.05, (400, 40)))
    d = ag.effective_dimensionality(M, n_shuffle=2)
    assert d["pc90"] <= 5 < d["null_pc90"]
    assert d["participation"] < d["null_participation"]


def test_spearman_brown_raises_the_reliability_of_an_average():
    assert ag.spearman_brown(0.5, 1) == pytest.approx(0.5)
    assert ag.spearman_brown(0.5, 4) == pytest.approx(0.8)
    assert np.isnan(ag.spearman_brown(np.nan, 4))


def _three_noisy_views(seed=5, sd=0.8, n=4000):
    """Three independent measurements of one underlying quantity. The reliability of each is
    var(truth) / (var(truth) + var(noise)), so the ceiling is known exactly."""
    rng = np.random.default_rng(seed)
    truth = pd.Series(rng.normal(size=n))
    views = [truth + rng.normal(0, sd, n) for _ in range(3)]
    rho = 1.0 / (1.0 + sd ** 2)
    return views, rho


def test_the_ceiling_bounds_a_cross_type_correlation():
    (a, b, p), rho = _three_noisy_views()
    rel = dict.fromkeys(("transcript", "translation", "protein_abundance"), rho)
    c = ag.cascade(a, b, p, rel, boot=200)
    assert (c.r2 <= c.ceiling_r2 + 0.03).all()
    # the three views carry nothing but the shared quantity, so each step uses nearly all of what
    # can be explained, and nothing is left for the partial step
    marginal = c[c.step != "Ribosome to protein, beyond transcript"]
    assert (marginal.explainable_pct > 85).all()
    partial = c[c.step.str.endswith("beyond transcript")].explainable_pct.iloc[0]
    assert partial < marginal.explainable_pct.min() / 2


def test_a_measured_correlation_above_the_ceiling_is_reported_not_clipped():
    """If the reliabilities are understated the share of explainable variance exceeds 100 %. That is
    a statement about the reliabilities and must be visible, not hidden by a clip."""
    (a, b, p), rho = _three_noisy_views()
    rel = dict.fromkeys(("transcript", "translation", "protein_abundance"), rho / 3)
    c = ag.cascade(a, b, p, rel, boot=200)
    assert (c[c.step == "Transcript to protein"].explainable_pct > 100).all()


def test_the_partial_step_is_smaller_than_the_marginal_one():
    rng = np.random.default_rng(6)
    t = pd.Series(rng.normal(size=1500))
    r = t + rng.normal(0, 0.3, 1500)
    p = r + rng.normal(0, 0.9, 1500)
    assert ag.partial_step(r, p, t)["r2"] < ag.step(r, p)["r2"]


def test_residual_extremes_are_named_and_signed():
    rng = np.random.default_rng(7)
    t = pd.Series(rng.normal(size=400), index=[f"g{i}" for i in range(400)])
    p = t + rng.normal(0, 0.2, 400)
    p.iloc[0] -= 6          # much less protein than its transcript rank predicts
    p.iloc[1] += 6
    names = pd.Series({f"g{i}": f"N{i}" for i in range(400)})
    ex = ag.residual_extremes(t, p, names, n=3)
    assert ex.iloc[0].gene_name == "N0" and ex.iloc[0].side.startswith("less")
    assert ex.iloc[-1 if ex.iloc[-1].side.startswith("more") else 3].side.startswith("more")
    assert "N1" in set(ex[ex.side.str.startswith("more")].gene_name)


def test_darkness_by_class_tests_against_the_reference_and_corrects():
    classes = pd.Series(["ref"] * 100 + ["other"] * 100,
                        index=[f"g{i}" for i in range(200)])
    dark = pd.Index([f"g{i}" for i in range(100, 150)])      # half of "other", none of "ref"
    out = ag.darkness_by_class(dark, classes, reference="ref")
    ref = out[out["class"] == "ref"].iloc[0]
    other = out[out["class"] == "other"].iloc[0]
    assert np.isnan(ref.p) and ref.dark_pct == 0
    assert other.dark_pct == pytest.approx(50.0)
    assert other.p < 1e-10 and other.q <= 1.0


def test_bh_is_monotone_and_never_below_the_raw_p():
    p = np.array([0.001, 0.01, 0.04, 0.2, 0.9])
    q = ag.bh(p)
    assert (q >= p).all()
    assert (np.diff(q) >= -1e-12).all()
