"""How a clustering recovers known biology (parascape/cluster_evidence.py)."""
import numpy as np
import pandas as pd
import pytest

from parascape import cluster_evidence as CE


def _two_groups(n=40, seed=0):
    rng = np.random.default_rng(seed)
    E = np.vstack([rng.normal([5, 0, 0], 0.3, (n, 3)), rng.normal([0, 5, 0], 0.3, (n, 3))])
    part = np.r_[np.zeros(n, int), np.ones(n, int)]
    return E, part


def test_known_pairs_rank_near_and_random_pairs_far():
    E, part = _two_groups()
    known = np.array([[0, 1], [2, 3], [40, 41], [45, 46]])
    far = np.array([[0, 40], [1, 41], [2, 42]])
    rk, rf = CE.pair_ranks(E, known), CE.pair_ranks(E, far)
    assert rk.max() < 40 <= rf.min()
    assert CE.rank_curve(rk, [39])[0] == 1.0 and CE.rank_curve(rf, [39])[0] == 0.0


def test_random_pairs_are_distinct_genes():
    P = CE.random_pairs(10, 500, seed=1)
    assert (P[:, 0] != P[:, 1]).all() and P.min() >= 0 and P.max() < 10


def test_pair_enrichment_counts_pairs_inside_clusters():
    _E, part = _two_groups(10)
    P = np.array([[0, 1], [2, 3], [0, 15]])
    T = CE.pair_enrichment(part, P)
    assert T.loc[0, "pairs_inside"] == 2 and T.loc[1, "pairs_inside"] == 0
    assert T.loc[0, "enrichment"] > 1


def test_set_best_share_beats_shuffled_clusters():
    _E, part = _two_groups(30)
    T = CE.set_best_share(part, {"A": np.arange(10), "tiny": [0, 1]}, shuffles=20)
    assert list(T["set"]) == ["A"]
    assert T["observed"].iloc[0] == 1.0 and T["random_hi"].iloc[0] < 1.0


def test_heldout_partner_recall_uses_only_heldout_genes():
    _E, part = _two_groups(20)
    held = np.zeros(40, bool)
    held[[0, 25]] = True
    P = np.array([[0, 1], [25, 2]])
    r = CE.heldout_partner_recall(part, P, held, shuffles=10)
    assert r["genes"] == 2 and r["observed"] == 0.5


def test_cluster_majority_and_agreeing_calls():
    part = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    y = ["x", "x", None, None, "z", "z", "z", None]
    M = CE.cluster_majority(part, y, min_labelled=2)
    assert M.loc[0, "value"] == "x" and M.loc[1, "value"] == "z"
    pred = np.array(["x", "x", "x", "z", "z", "z", "z", "x"], object)
    conf = np.array([0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9])
    ok = CE.agreeing_calls(part, pred, conf, y, M["value"].to_dict(), 0.5)
    assert ok.tolist() == [False, False, True, False, False, False, False, False]


def test_partner_support_counts_partners_among_set_members():
    S = CE.partner_support([5], {5: [1, 2, 3]}, {"crosslinks": np.array([[5, 1], [5, 9]]), "IP-MS": np.zeros((0, 2))})
    assert S.loc[0, "crosslinks"] == 1 and S.loc[0, "IP-MS"] == 0


def test_cluster_theme_name_from_products_then_drivers():
    prods = ["MORN repeat-containing protein"] * 6 + ["DUSP domain-containing protein", "hypothetical protein"]
    unc = [False] * 7 + [True]
    assert CE.cluster_theme_name(prods, unc, ["secondary structure"]) == "MORN proteins"
    assert CE.cluster_theme_name(["hydrolase, alpha/beta fold family protein"] * 5 + ["kinase"] * 2, [False] * 7) \
        == "hydrolases"
    unc = [True] * 8 + [False, False]
    assert CE.cluster_theme_name(["hypothetical protein"] * 8 + ["kinase", "ligase"], unc,
                                 ["translation", "domains", "esm"]) == "uncharacterised (translation, domains)"
    assert CE.cluster_theme_name(["kinase", "ligase"], [False, False], ["protein amounts"]) == "protein amounts group"


def test_cluster_theme_name_ignores_a_few_annotated_genes_in_an_uncharacterised_cluster():
    prods = ["protein kinase"] * 5 + ["hypothetical protein"] * 195
    unc = [False] * 5 + [True] * 195
    assert CE.cluster_theme_name(prods, unc, ["translation", "domains"]) == "uncharacterised (translation, domains)"


# ------------------------------------------------- area under a cumulative rank curve (round 9)
# Einar, 2026-12-03: "in 2F we could also show area under the curve, that would probably show the
# difference better". The number has to be honest about what it is the area OVER, which is
# log10(neighbour rank), normalised to that axis so it reads as a fraction of the maximum.
def test_a_perfect_profile_scores_one():
    grid = np.array([1, 10, 100, 1000, 6000])
    assert CE.rank_curve_auc(grid, np.ones(5)) == pytest.approx(1.0)


def test_a_curve_that_only_arrives_at_the_last_rank_scores_near_zero():
    grid = np.array([1, 10, 100, 1000, 6000])
    assert CE.rank_curve_auc(grid, np.array([0.0, 0, 0, 0, 1.0])) < 0.15


def test_finding_pairs_earlier_always_scores_higher():
    grid = np.array([1, 10, 100, 1000, 6000])
    early = CE.rank_curve_auc(grid, np.array([0.2, 0.6, 0.8, 0.95, 1.0]))
    late = CE.rank_curve_auc(grid, np.array([0.02, 0.1, 0.3, 0.7, 1.0]))
    assert early > late


def test_the_area_is_taken_over_the_log_axis_the_curve_is_read_on():
    # a linear-axis area would weight the last decade far more heavily; on the log axis the
    # decades count equally, which is what the panel shows
    grid = np.array([1, 10, 100, 1000])
    assert CE.rank_curve_auc(grid, np.array([0.0, 1.0, 1.0, 1.0])) == pytest.approx(5 / 6, abs=1e-6)


def test_a_curve_with_too_few_points_is_unknown_rather_than_wrong():
    assert np.isnan(CE.rank_curve_auc([1], [1.0]))
