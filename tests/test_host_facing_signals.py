"""The other candidate host-facing signals: each feature means what it says, and nothing leaks the label."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from parascape import host_facing_label as HF  # noqa: E402
from parascape import host_facing_signals as HS  # noqa: E402


def _nodes(n=40):
    """A small gene table with every column the signals read, and gene ids the module expects."""
    rng = np.random.default_rng(0)
    ids = [f"TGME49_{i:06d}" for i in range(n)]
    for k, gid in enumerate(HS.EXPORT_GENES.values()):          # the named translocon genes must be present
        ids[k] = gid
    d = {"length": rng.integers(200, 2000, n).astype(float),
         "dtm_class": ["SP" if i % 3 == 0 else "GLOB" for i in range(n)],
         "fit_invitro_hff": rng.normal(0, 1, n), "fit_complete_medium_2025": rng.normal(0, 1, n),
         "fit_ifng": rng.normal(0, 1, n), "fit_naive_bmdm": rng.normal(0, 1, n),
         "fit_invivo_young2019": rng.normal(0, 1, n), "crispr_invivo_platform_lfc": rng.normal(0, 1, n),
         "fit_serum_differential_p8": rng.normal(0, 1, n), "fit_density_dependence": rng.normal(0, 1, n),
         "fit_glucose_dependence": rng.normal(0, 1, n),
         "snp_total_all_strains": rng.integers(0, 100, n).astype(float),
         "snp_nonsynonymous": rng.integers(0, 40, n).astype(float),
         "snp_synonymous": rng.integers(0, 40, n).astype(float),
         "snp_noncoding": rng.integers(0, 40, n).astype(float),
         "snp_stop_codon": rng.integers(0, 3, n).astype(float),
         "has_pf_ortholog": (rng.random(n) > 0.5).astype(float),
         "has_cp_ortholog": (rng.random(n) > 0.5).astype(float),
         "lineage_specific": (rng.random(n) > 0.5).astype(float),
         "paralog_number": rng.integers(0, 5, n).astype(float),
         "orthogroup": [f"OG{i % 7}" for i in range(n)],
         "secretome_soluble_over_vesicle_log2": rng.normal(0, 1, n), "has_signal_peptide": [1.0] * n,
         "n_tm": rng.integers(0, 3, n).astype(float), "is_tm": [0.0] * n,
         "tm_kd_mean": rng.normal(0, 1, n), "myristoylation_confidence": rng.random(n)}
    for c in HS.INVIVO:
        d[c] = rng.normal(0, 1, n)
    for j in range(8):
        d[f"cond_{j}"] = rng.normal(0, 1, n)
    return pd.DataFrame(d, index=pd.Index(ids, name="gene_id"))


def _ss(nodes, length=120):
    """A per-residue secondary structure and confidence table: the first gene disordered after its signal."""
    rows = []
    for k, gid in enumerate(nodes.index.astype(str)):
        p = np.full(length, 90.0)
        ss = "H" * length
        if k == 0:                                               # disordered mature chain
            p[HS.SP_OFFSET:] = 30.0
            ss = "H" * HS.SP_OFFSET + "C" * (length - HS.SP_OFFSET)
        rows.append({"gene_id": gid, "ss": ss, "plddt": p})
    return pd.DataFrame(rows)


def _labels(nodes, positives=12, negatives=10):
    """A `secretory`-shaped label: positives, negatives, and the rest unlabelled."""
    y = np.array([None] * len(nodes), object)
    y[:positives] = HF.POSITIVE
    y[positives:positives + negatives] = HF.NEGATIVE
    return y


def test_in_vivo_contrast_is_the_difference_not_the_level():
    """`invivo_minus_hff` is the in vivo mean minus the in-culture score, so a level alone cannot make it."""
    n = _nodes()
    F = HS.fitness_contrast(n)
    want = np.nanmean(n[list(HS.INVIVO)].to_numpy(float), axis=1) - n["fit_invitro_hff"].to_numpy(float)
    assert np.allclose(F["invivo_minus_hff"].to_numpy(float), want)
    shifted = n.copy()
    for c in list(HS.INVIVO) + ["fit_invitro_hff", "fit_complete_medium_2025"]:
        shifted[c] = shifted[c] + 5.0                            # every screen more essential by the same
    assert np.allclose(HS.fitness_contrast(shifted)["invivo_minus_hff"], F["invivo_minus_hff"])


def test_a_gene_with_no_in_vivo_measurement_gets_no_contrast():
    n = _nodes()
    for c in HS.INVIVO:
        n.loc[n.index[3], c] = np.nan
    assert not np.isfinite(HS.fitness_contrast(n)["invivo_minus_hff"].to_numpy(float)[3])


def test_polymorphism_divides_by_length_so_a_long_gene_is_not_polymorphic_by_being_long():
    n = _nodes()
    n.loc[n.index[0], ["length", "snp_total_all_strains"]] = [200.0, 20.0]
    n.loc[n.index[1], ["length", "snp_total_all_strains"]] = [2000.0, 20.0]
    F = HS.polymorphism(n)
    assert F["snp_per_kb"].iloc[0] > 5 * F["snp_per_kb"].iloc[1]


def test_pn_ps_is_defined_when_there_are_no_synonymous_snps():
    n = _nodes()
    n.loc[n.index[0], ["snp_nonsynonymous", "snp_synonymous"]] = [10.0, 0.0]
    assert np.isfinite(HS.polymorphism(n)["pn_ps"].iloc[0])


def test_disorder_is_measured_past_the_signal_peptide_only_for_a_gene_that_has_one():
    """A protein whose mature chain is disordered reads as disordered; the signal itself is not counted."""
    n = _nodes()
    F = HS.disorder_after_sp(n, _ss(n))
    assert n["dtm_class"].iloc[0] == "SP"
    assert F["mature_frac_plddt_below70"].iloc[0] == pytest.approx(1.0)
    assert F["mature_coil"].iloc[0] == pytest.approx(1.0)
    assert F["low_plddt_run"].iloc[0] == pytest.approx(1.0)
    assert F["mature_frac_plddt_below70"].iloc[1] == pytest.approx(0.0)


def test_a_gene_with_no_structure_has_no_disorder_feature():
    n = _nodes()
    ss = _ss(n)
    assert np.isnan(HS.disorder_after_sp(n, ss[ss["gene_id"] != n.index[2]])["mature_plddt_mean"].iloc[2])


def test_export_machinery_correlates_with_named_genes_and_a_named_gene_correlates_with_itself():
    n = _nodes()
    panels = {"cond": [f"cond_{j}" for j in range(8)]}
    F = HS.export_machinery(n, panels)
    assert "cond_r_MYR1" in F.columns
    myr1 = HS.EXPORT_GENES["MYR1"]
    assert F.loc[myr1, "cond_r_MYR1"] == pytest.approx(1.0, abs=0.05)
    assert F["cond_r_MYR1"].abs().max() == pytest.approx(F.loc[myr1, "cond_r_MYR1"], abs=0.05)


def test_export_machinery_never_names_a_label_so_it_cannot_leak():
    """Every feature is named after a gene, so the view is the same whichever genes are positive."""
    n = _nodes()
    panels = {"cond": [f"cond_{j}" for j in range(8)]}
    F = HS.export_machinery(n, panels)
    assert all(c.split("_r_")[-1] in HS.EXPORT_GENES for c in F.columns)


def test_no_signal_reaches_for_a_column_the_label_is_read_from():
    """`n_host_targets` and the PVM proximity columns decide the label, so no view may carry them."""
    n = _nodes()
    for c in HS.LABEL_DEFINING:
        n[c] = 1.0
    feats = HS.build(n, ss=_ss(n), panels={"cond": [f"cond_{j}" for j in range(8)]})
    used = {c for F in feats.values() for c in F.columns}
    assert not used & set(HS.LABEL_DEFINING)


def test_univariate_finds_a_planted_signal_and_refuses_a_shuffled_one():
    n = _nodes()
    y = _labels(n)
    pos = np.array([v == HF.POSITIVE for v in y])
    F = pd.DataFrame({"planted": np.where(pos, 3.0, 0.0) + np.random.default_rng(1).normal(0, 0.2, len(n)),
                      "noise": np.random.default_rng(2).normal(0, 1, len(n))}, index=n.index)
    U = HS.univariate({"test": F}, y, perms=200, boot=100).set_index("feature")
    assert U.loc["planted", "auc"] > 0.95 and U.loc["planted", "p_value"] < 0.01
    assert U.loc["noise", "p_value"] > 0.05


def test_univariate_pays_for_taking_the_better_direction():
    """An inverted planted signal scores the same, because the P value is on the oriented AUC."""
    n = _nodes()
    y = _labels(n)
    pos = np.array([v == HF.POSITIVE for v in y])
    noise = np.random.default_rng(1).normal(0, 0.2, len(n))
    F = pd.DataFrame({"up": np.where(pos, 3.0, 0.0) + noise, "down": np.where(pos, 0.0, 3.0) + noise},
                     index=n.index)
    U = HS.univariate({"test": F}, y, perms=200, boot=100).set_index("feature")
    assert U.loc["down", "auc"] < 0.5 < U.loc["up", "auc"]
    assert U.loc["down", "auc_oriented"] == pytest.approx(U.loc["up", "auc_oriented"], abs=0.02)
    assert U.loc["down", "direction"] == "lower in exported"


def test_niche_agreement_catches_a_feature_that_is_only_location():
    """A feature read straight off the hyperLOPIT niche reaches a high Cramer V; a random one does not."""
    n = _nodes()
    niche = np.array(["cytosol" if i % 2 else "dense granules" for i in range(len(n))], object)
    F = pd.DataFrame({"is_cytosol": (niche == "cytosol").astype(float),
                      "random": np.random.default_rng(3).normal(0, 1, len(n))}, index=n.index)
    C = HS.niche_agreement({"test": F}, niche).set_index("feature")
    assert C.loc["is_cytosol", "cramer_v_vs_hyperlopit_niche"] == pytest.approx(1.0, abs=1e-6)
    assert C.loc["random", "cramer_v_vs_hyperlopit_niche"] < 0.6


def test_coverage_reports_a_feature_measured_on_a_minority_of_the_labelled_genes():
    n = _nodes()
    y = _labels(n)
    F = pd.DataFrame({"thin": np.where(np.arange(len(n)) < 5, 1.0, np.nan)}, index=n.index)
    C = HS.coverage({"test": F}, y).set_index("feature")
    assert C.loc["thin", "genes"] == 5
    assert C.loc["thin", "labelled_total"] == 22 and C.loc["thin", "labelled_genes"] == 5


def test_host_side_evidence_is_named_as_deciding_the_label_not_predicting_it():
    prov = pd.DataFrame({"gene_id": ["a", "b", "c", "d"], "call": [HF.POSITIVE] * 3 + [HF.NEGATIVE],
                         "kind": ["PVM proximity labelling", "published host-protein interaction",
                                  "single-gene paper", "gold negative"]})
    T = HS.host_evidence_overlap(prov).set_index("kind")
    assert bool(T.loc["PVM proximity labelling", "is_host_side_evidence"])
    assert not bool(T.loc["single-gene paper", "is_host_side_evidence"])
    assert T.loc["PVM proximity labelling", "share_of_positives"] == pytest.approx(1 / 3)
    assert "gold negative" not in set(HS.host_evidence_overlap(prov)["kind"])     # negatives are not counted
    assert int(HS.host_evidence_overlap(prov)["genes"].sum()) == 3


def test_build_lists_the_signals_in_the_declared_order_and_leaves_out_what_it_cannot_make():
    n = _nodes()
    feats = HS.build(n, ss=None, panels=None)
    assert list(feats) == [k for k in HS.SIGNALS if k in feats]
    assert "disorder_after_sp" not in feats and "export_machinery" not in feats
    assert "fitness_contrast" in feats and "polymorphism" in feats


def test_auc_interval_reports_an_interval_wide_enough_to_be_honest_on_a_small_set():
    """With 22 labelled genes a bootstrap interval must span a good deal: a point estimate is not a result."""
    n = _nodes()
    y = _labels(n)
    pos = np.array([v == HF.POSITIVE for v in y])[: 22]
    v = np.random.default_rng(4).normal(0, 1, 22)
    st = HS.auc_interval(v, pos, boot=500)
    assert st["n"] == 22 and st["positives"] == 12
    assert st["auc_hi"] - st["auc_lo"] > 0.2


def test_the_nine_hypotheses_are_named_in_advance_and_each_exists_in_the_build():
    """Every pre-specified test names a real feature of a real signal, with a direction and a reason."""
    n = _nodes()
    feats = HS.build(n, ss=_ss(n), panels={"transcript": [f"cond_{j}" for j in range(8)]})
    assert len(HS.PRESPECIFIED) == 9
    for signal, feature, way, why in HS.PRESPECIFIED:
        assert way in ("higher", "lower")
        assert len(why) > 20                                     # the biology is written down, not implied
        assert signal in feats, signal
        assert feature in feats[signal].columns, (signal, feature)


def test_prespecified_is_one_sided_so_the_wrong_direction_does_not_score():
    """A planted signal pointing the predicted way passes; the same signal inverted gives P near 1."""
    n = _nodes()
    y = _labels(n)
    pos = np.array([v == HF.POSITIVE for v in y])
    noise = np.random.default_rng(5).normal(0, 0.2, len(n))
    F = pd.DataFrame({"f": np.where(pos, 3.0, 0.0) + noise}, index=n.index)
    up = HS.prespecified({"s": F}, y, tests=(("s", "f", "higher", "the planted direction, written down"),),
                         perms=200, boot=100).iloc[0]
    down = HS.prespecified({"s": F}, y, tests=(("s", "f", "lower", "the opposite, written down"),),
                           perms=200, boot=100).iloc[0]
    assert up["p_one_sided"] < 0.01 and up["note"] == "as predicted"
    assert down["p_one_sided"] > 0.9 and down["note"] == "the other way than predicted"
    assert down["auc_as_predicted"] < 0.5


def test_prespecified_corrects_over_nine_tests_not_over_every_feature():
    n = _nodes()
    y = _labels(n)
    F = pd.DataFrame({"f": np.random.default_rng(6).normal(0, 1, len(n))}, index=n.index)
    tests = tuple(("s", "f", "higher", f"hypothesis {i} written down in advance") for i in range(9))
    T = HS.prespecified({"s": F}, y, tests=tests, perms=200, boot=50)
    assert len(T) == 9
    assert T["q_nine"].max() <= 1.0 and (T["q_nine"] >= T["p_one_sided"]).all()


def test_a_missing_feature_is_recorded_rather_than_dropped():
    n = _nodes()
    T = HS.prespecified({}, _labels(n), tests=(("gone", "x", "higher", "a hypothesis with no data here"),),
                        perms=20, boot=20).iloc[0]
    assert T["n"] == 0 and "not in this build" in T["note"]


def test_prepare_drops_a_feature_too_thin_to_be_a_view_and_says_why():
    n = _nodes(60)
    F = pd.DataFrame({"thin": np.where(np.arange(60) < 10, 1.0, np.nan),
                      "flat": np.ones(60),
                      "good": np.random.default_rng(7).normal(0, 1, 60)}, index=n.index)
    blocks, dropped = HS.prepare({"s": F}, min_genes=50)
    reasons = dict(zip(dropped["feature"], dropped["reason"]))
    assert "fewer than 50 genes" in reasons["thin"]
    assert "one distinct value" in reasons["flat"]
    assert blocks["s"].shape == (60, 1)                           # only `good` survived


def test_prepare_leaves_no_covered_gene_with_a_hole():
    """A covered row has no NaN after preparation, which is what the label transfer's stacker needs."""
    n = _nodes(60)
    rng = np.random.default_rng(8)
    F = pd.DataFrame({f"c{j}": np.where(rng.random(60) > 0.2, rng.normal(0, 1, 60), np.nan)
                      for j in range(4)}, index=n.index)
    B = HS.prepare({"s": F}, min_genes=10)[0]["s"]
    rows = ~np.isnan(B).all(axis=1)
    assert rows.any() and not np.isnan(B[rows]).any()


def test_a_signal_whose_every_feature_is_dropped_gets_no_view():
    n = _nodes(60)
    F = pd.DataFrame({"flat": np.ones(60)}, index=n.index)
    blocks, dropped = HS.prepare({"s": F}, min_genes=10)
    assert "s" not in blocks
    assert "no feature of this signal survived" in " ".join(dropped["reason"])


def test_direction_agreement_counts_the_predictions_that_came_out_right():
    """Three planted signals in the predicted direction give three of three, and the mean AUC is extreme.

    The count alone stays unimpressive, and rightly: three copies of one planted signal agree under a
    permuted label as well, so the joint null reaches three of three often. The mean oriented AUC is the
    statistic that uses the sizes of the effects, and that is what moves."""
    n = _nodes(80)
    y = _labels(n, positives=30, negatives=30)
    pos = np.array([v == HF.POSITIVE for v in y])
    rng = np.random.default_rng(9)
    F = pd.DataFrame({f"f{j}": np.where(pos, 2.0, 0.0) + rng.normal(0, 0.5, len(n)) for j in range(3)},
                      index=n.index)
    tests = tuple(("s", f"f{j}", "higher", f"planted {j}, written down") for j in range(3))
    A = HS.direction_agreement({"s": F}, y, tests=tests, perms=500)
    assert A["as_predicted"] == 3 and A["of"] == 3
    assert A["p_mean_auc"] < 0.01
    assert A["mean_auc_as_predicted"] > 0.9 and A["null_median_mean_auc"] == pytest.approx(0.5, abs=0.05)


def test_direction_agreement_is_not_fooled_by_noise():
    n = _nodes(80)
    y = _labels(n, positives=30, negatives=30)
    rng = np.random.default_rng(10)
    F = pd.DataFrame({f"f{j}": rng.normal(0, 1, len(n)) for j in range(9)}, index=n.index)
    tests = tuple(("s", f"f{j}", "higher", f"noise {j}, written down") for j in range(9))
    A = HS.direction_agreement({"s": F}, y, tests=tests, perms=500)
    assert A["p_count"] > 0.05 and A["p_mean_auc"] > 0.05


def test_direction_agreement_null_carries_the_correlation_between_features():
    """Nine copies of one feature cannot give nine independent votes: the null reaches nine too."""
    n = _nodes(80)
    y = _labels(n, positives=30, negatives=30)
    v = np.random.default_rng(11).normal(0, 1, len(n))
    F = pd.DataFrame({f"f{j}": v for j in range(9)}, index=n.index)
    tests = tuple(("s", f"f{j}", "higher", f"the same feature nine times {j}") for j in range(9))
    A = HS.direction_agreement({"s": F}, y, tests=tests, perms=500)
    assert A["p_count"] > 0.2                                     # about half the permutations also give 9
