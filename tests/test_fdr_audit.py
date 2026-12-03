"""`parascape.fdr_audit`: false discovery rates, their honesty rule, and correction across families."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from parascape import fdr_audit as FA


# ------------------------------------------------------------------------------------ the honesty rule
def test_estimated_when_there_are_enough_errors_and_the_interval_is_tight():
    r = FA.fdr_from_errors(17, 125)
    assert r["status"] == "estimated"
    assert r["fdr"] == pytest.approx(0.136, abs=1e-3)
    assert 0.08 < r["lo"] < r["fdr"] < r["hi"] < 0.22


def test_no_errors_gives_an_upper_bound_not_a_rate_of_zero():
    r = FA.fdr_from_errors(0, 121)
    assert r["status"] == "upper bound only"
    assert r["fdr"] == 0.0 and 0.02 < r["hi"] < 0.04
    assert "at most" in r["reason"]


def test_too_few_cases_cannot_be_estimated():
    r = FA.fdr_from_errors(0, 2)
    assert r["status"] == "cannot be estimated"
    assert r["hi"] > 0.6                                        # the 3 %-to-66 % case the paper must not report
    assert "2 checkable calls" in r["reason"]


def test_a_wide_interval_is_not_a_finding_unless_it_excludes_chance():
    wide = FA.fdr_from_errors(11, 21)                           # 52 % (32-72): width 0.39
    assert wide["status"] == "cannot be estimated"
    assert FA.fdr_from_errors(11, 21, reference=0.95)["status"] == "estimated"
    assert FA.fdr_from_errors(11, 21, reference=0.60)["status"] == "cannot be estimated"


def test_zero_cases_gives_nan_and_no_claim():
    r = FA.fdr_from_errors(0, 0)
    assert np.isnan(r["fdr"]) and r["status"] == "cannot be estimated"


def test_precision_is_one_minus_the_fdr():
    r = FA.fdr_from_precision(46, 57)
    assert r["fdr"] == pytest.approx(1 - 46 / 57)
    assert r["errors"] == 11 and r["cases"] == 57


# ------------------------------------------------------------------------------------ a null that calls nothing
def test_a_null_calling_nothing_is_an_upper_bound_not_zero():
    r = FA.zero_null_bound(real_calls=977, draws=20, null_calls=0)
    assert r["fdr"] == 0.0
    assert r["fdr_hi"] == pytest.approx(0.15 / 977, rel=0.02)   # rule of three: 3 / 20 false calls per run
    assert r["status"] == "upper bound only"


def test_more_null_draws_tighten_the_bound():
    a = FA.zero_null_bound(100, 20)["fdr_hi"]
    b = FA.zero_null_bound(100, 200)["fdr_hi"]
    assert b < a / 5


def test_a_null_that_did_call_something_gives_a_point_estimate_too():
    r = FA.zero_null_bound(100, 20, null_calls=10)
    assert r["fdr"] == pytest.approx(0.5 / 100)
    assert r["fdr_hi"] > r["fdr"]


def test_no_draws_means_no_bound():
    assert FA.zero_null_bound(100, 0)["status"] == "cannot be estimated"


# ------------------------------------------------------------------------------------ the model's own FDR
def test_model_fdr_is_one_minus_the_mean_probability_of_being_right():
    p = np.full(500, 0.9)
    r = FA.model_fdr(p, boot=100)
    assert r["fdr"] == pytest.approx(0.1, abs=1e-9)
    assert r["calls"] == 500


def test_calibration_bounds_widen_the_interval():
    p = np.full(200, 0.9)
    tight = FA.model_fdr(p, boot=100)
    wide = FA.model_fdr(p, np.full(200, 0.7), np.full(200, 0.99), boot=100)
    assert wide["lo"] <= tight["lo"] and wide["hi"] >= tight["hi"]
    assert wide["hi"] == pytest.approx(0.3, abs=1e-9)


def test_model_fdr_of_nothing_is_not_a_number():
    assert FA.model_fdr([])["status"] == "cannot be estimated"


# ------------------------------------------------------------------------------------ cutoffs and inflation
def test_a_higher_cutoff_keeps_fewer_calls_with_a_lower_model_fdr():
    rng = np.random.default_rng(0)
    p = rng.uniform(0.5, 1.0, 1000)
    T = FA.fdr_by_cutoff(p, p, cutoffs=(0.0, 0.8, 0.9), boot=50)
    assert list(T["calls"]) == sorted(T["calls"], reverse=True)
    assert T["model_fdr"].is_monotonic_decreasing


def test_the_annotation_fdr_counts_only_checkable_calls():
    cert = np.array([0.9, 0.9, 0.9, 0.4])
    p = np.full(4, 0.95)
    wrong = np.array([True, False, False, True])
    check = np.array([True, True, True, True])
    T = FA.fdr_by_cutoff(cert, p, wrong, check, cutoffs=(0.9,), boot=10)
    assert int(T.iloc[0]["checkable"]) == 3 and int(T.iloc[0]["contradicted"]) == 1


def test_inflation_catches_an_optimistic_model():
    r = FA.inflation(0.054, 17, 125)
    assert r["ratio"] == pytest.approx(0.136 / 0.054, rel=0.01)
    assert r["lo"] > 1.0                                        # the optimism is significant
    assert r["status"] == "estimated"


def test_inflation_refuses_to_report_without_power():
    assert FA.inflation(0.05, 0, 2)["status"] == "cannot be estimated"
    assert np.isnan(FA.inflation(0.0, 17, 125)["ratio"])


def test_corrected_fdr_multiplies_the_model_by_the_measured_optimism():
    r = FA.corrected_fdr(0.054, 2.5, 1.6, 3.8)
    assert r["fdr"] == pytest.approx(0.135)
    assert r["lo"] < r["fdr"] < r["hi"] <= 1.0


# ------------------------------------------------------------------------------------ placement against margin
def _recovery():
    # 40 known members: the ones with a big margin are nearly all right, the ones with none are not
    margin = np.r_[np.full(20, 0.3), np.full(20, 0.001)]
    correct = np.r_[np.full(18, True), np.full(2, False), np.full(6, True), np.full(14, False)]
    part = np.r_[np.full(22, "a"), np.full(18, "b")]
    return pd.DataFrame({"margin": margin, "correct": correct, "true_part": part})


def test_the_placement_fdr_falls_with_the_margin():
    T = FA.fdr_vs_margin(_recovery(), margins=(0.0, 0.2))
    assert not np.isfinite(T.iloc[0]["margin"])                 # every placement comes first
    assert int(T.iloc[0]["placements"]) == 40
    assert T.iloc[-1]["fdr"] < T.iloc[0]["fdr"]
    assert T.iloc[0]["chance"] == pytest.approx(22 / 40)


def test_a_pooled_chance_can_be_given_instead_of_the_largest_part():
    T = FA.fdr_vs_margin(_recovery(), margins=(0.0,), chance=0.35)
    assert T["chance"].eq(0.35).all()
    assert T["fdr_chance"].iloc[0] == pytest.approx(0.65)


def test_placements_with_no_margin_are_not_quietly_dropped():
    R = _recovery()
    R.loc[R.index[:5], "margin"] = np.nan
    T = FA.fdr_vs_margin(R, margins=(0.0,))
    assert int(T.iloc[0]["placements"]) == 40                   # the "every placement" row keeps them
    assert int(T.iloc[1]["placements"]) == 35


# ------------------------------------------------------------------------------------ correction
def test_simes_p_is_the_familys_own_claim():
    assert FA.simes_p([0.01, 0.5, 0.9]) == pytest.approx(0.03)
    assert FA.simes_p([0.5, 0.5]) == pytest.approx(0.5)
    assert FA.simes_p([]) != FA.simes_p([])                      # NaN
    assert FA.simes_p([0.4, np.nan]) == pytest.approx(0.4)


def test_simes_p_never_exceeds_one():
    assert FA.simes_p([0.9, 0.95, 0.99]) <= 1.0


def _tests():
    return pd.DataFrame({
        "family": ["A"] * 4 + ["B"] * 3 + ["C"] * 2,
        "test": list("abcdefghi"),
        "p": [1e-8, 1e-7, 1e-6, 0.04, 0.001, 0.002, 0.3, 0.4, 0.6]})


def test_correcting_across_families_is_stricter_than_within_one():
    X = FA.family_correction(_tests())
    assert int(X["passes_family"].sum()) >= int(X["passes_paper"].sum())
    assert set(X.columns) >= {"q_family", "q_pooled", "q_paper", "passes_paper"}


def test_a_family_that_fails_at_the_family_level_keeps_nothing():
    L = FA.two_stage_bh(_tests())
    bad = L[L["family"] == "C"].iloc[0]
    assert not bad["selected"] and int(bad["discoveries"]) == 0
    good = L[L["family"] == "A"].iloc[0]
    assert good["selected"] and int(good["discoveries"]) >= 3


def test_the_selective_level_is_alpha_times_selected_over_families():
    L = FA.two_stage_bh(_tests(), alpha=0.05)
    sel = int(L["selected"].sum())
    for _i, r in L[L["selected"]].iterrows():
        assert r["alpha_within"] == pytest.approx(0.05 * sel / len(L))


def test_within_family_q_never_depends_on_the_other_families():
    T = _tests()
    alone = FA.bh(T[T["family"] == "A"]["p"].to_numpy())
    both = FA.family_correction(T)
    assert np.allclose(both[both["family"] == "A"]["q_family"].to_numpy(), alone)


def test_one_family_reduces_to_plain_bh():
    T = _tests().assign(family="only")
    X = FA.family_correction(T)
    assert np.allclose(X["q_family"], X["q_pooled"])


# ------------------------------------------------------------------------------------ the table
def test_the_audit_table_has_the_fixed_schema_in_order():
    T = FA.audit_table([{"result": "x", "fdr": 0.1}, {"result": "y", "module": "m"}])
    assert tuple(T.columns) == FA.AUDIT_COLUMNS
    assert len(T) == 2 and T.iloc[0]["result"] == "x"


def test_a_result_with_no_fdr_still_gets_a_row():
    T = FA.audit_table([{"result": "no null", "kind": "none", "status": "cannot be estimated"}])
    assert T.iloc[0]["kind"] == "none"
    assert T.iloc[0]["status"] == "cannot be estimated"
