"""Checks of ParaScape's calls against evidence the model never read (`parascape.independent_checks`)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from parascape import cluster_validation as CV
from parascape import independent_checks as IC


# ------------------------------------------------------------------ calibration_summary

def test_calibration_summary_prefers_the_calibrated_score():
    rng = np.random.default_rng(0)
    p = rng.uniform(0, 1, 4000)
    right = rng.uniform(0, 1, 4000) < p               # p IS the probability of being right
    raw = p ** 2                                      # same ranking, promises too little
    T = IC.calibration_summary(right, p, raw).set_index("score")
    assert T.loc["calibrated", "ece"] < 0.02
    assert T.loc["raw model score", "ece"] > T.loc["calibrated", "ece"]
    # an increasing transform cannot change the ranking, so the AUC is unmoved and only the scale differs
    assert T.loc["calibrated", "auc"] == pytest.approx(T.loc["raw model score", "auc"], abs=1e-9)
    assert abs(T.loc["calibrated", "gap"]) < 0.02 < abs(T.loc["raw model score", "gap"])


def test_calibration_summary_without_a_competitor_has_one_row():
    T = IC.calibration_summary([True, False, True, True], [0.9, 0.1, 0.8, 0.7])
    assert list(T["score"]) == ["calibrated"]
    assert T.loc[0, "genes"] == 4


# ------------------------------------------------------------------ label_overlap

def test_evidence_route_reads_the_toxodb_codes():
    assert IC.evidence_route("IDA") == "measured in Toxoplasma"
    assert IC.evidence_route("iea") == "automatic transfer"
    assert IC.evidence_route("") == "unknown"


def test_label_overlap_names_the_classes_that_grade_themselves():
    known = pd.DataFrame({"label": ["hyperLOPIT niche"] * 2 + ["enzymatic function (EC class)"],
                          "gene_id": ["a", "b", "c"]})
    checks = pd.DataFrame({
        "label": ["hyperLOPIT niche", "hyperLOPIT niche", "enzymatic function (EC class)",
                  "KEGG pathway (copied by orthology)"],
        "gene_id": ["x", "y", "z", "w"],
        "evidence_code": ["IDA", "IEA", "IEA", "IEA"]})
    T = IC.label_overlap(known, checks).set_index("label")
    # the EC class is read out of the same ToxoDB field it is trained on: the overlap is total
    assert T.loc["enzymatic function (EC class)", "route_overlap"] == 1.0
    assert not T.loc["enzymatic function (EC class)", "independent_in_kind"]
    # an orthology-copied label checked by an automatically transferred annotation takes the same route
    assert T.loc["KEGG pathway (copied by orthology)", "route_overlap"] == 1.0
    # hyperLOPIT is measured in Toxoplasma, so no amount of transferred annotation shares its route
    assert T.loc["hyperLOPIT niche", "route_overlap"] == 0.0
    assert T.loc["hyperLOPIT niche", "independent_in_kind"]
    assert T.loc["hyperLOPIT niche", "checked_by_measurement"] == 1
    assert T.loc["hyperLOPIT niche", "checked_by_transfer"] == 1
    # calls are made on genes with no label of that class, so the gene overlap is zero
    assert (T["genes_in_both"] == 0).all()
    assert len(T) == len(IC.LABEL_SOURCES)


def test_label_overlap_also_reads_the_verdict_basis():
    known = pd.DataFrame({"label": ["hyperLOPIT niche"], "gene_id": ["a"]})
    checks = pd.DataFrame({"label": ["hyperLOPIT niche"] * 2,
                           "gene_id": ["x", "y"], "verdict_basis": ["experimental", "computational"]})
    T = IC.label_overlap(known, checks).set_index("label")
    assert T.loc["hyperLOPIT niche", "checked_by_measurement"] == 1
    assert T.loc["hyperLOPIT niche", "checked_by_transfer"] == 1


def test_label_overlap_refuses_checks_with_no_route_column():
    known = pd.DataFrame({"label": ["hyperLOPIT niche"], "gene_id": ["a"]})
    with pytest.raises(KeyError):
        IC.label_overlap(known, pd.DataFrame({"label": ["hyperLOPIT niche"], "gene_id": ["x"]}))


def test_every_label_class_declares_its_sources():
    for lab, spec in IC.LABEL_SOURCES.items():
        assert set(spec) == {"training_source", "training_route", "check_source", "check_route",
                             "independent", "why"}, lab
        assert spec["training_route"] in ("measured in Toxoplasma", "copied by orthology",
                                          "curated from papers", "automatic transfer"), lab
        assert spec["why"], lab


# ------------------------------------------------------------------ compartment_consistency

def test_the_adjacency_table_is_written_down_with_a_reason():
    assert len(IC.ADJACENT) >= 20
    for (a, b), why in IC.ADJACENT.items():
        assert a in IC.COMPARTMENT_OF.values(), a
        assert b in IC.COMPARTMENT_OF.values(), b
        assert a != b
        assert len(why.split()) >= 3, (a, b)                 # a reason, not a restatement
    assert len(IC.ADJACENCY) == len(IC.ADJACENT)             # no pair listed twice in both orders


def test_pair_verdict_follows_the_adjacency_table():
    # the survey's own example of an incompatible pair
    assert IC.pair_verdict("nucleus - chromatin", "apicoplast")[0] == "incompatible"
    # the survey's own example of a compatible one
    assert IC.pair_verdict("dense granules", "PVM")[0] == "adjacent and compatible"
    # hyperLOPIT sub-clusters of one compartment are the SAME compartment, not adjacent ones
    assert IC.pair_verdict("rhoptries 1", "rhoptries 2")[0] == "same compartment"
    assert IC.pair_verdict("ER 1", "ER 2")[0] == "same compartment"
    # cytosol is deliberately not adjacent to the organelle lumens it imports into
    assert IC.pair_verdict("cytosol", "apicoplast")[0] == "incompatible"
    assert IC.pair_verdict("cytosol", "60S ribosome")[0] == "adjacent and compatible"
    assert IC.pair_verdict("cytosol", None)[0] == "not scored"
    assert IC.pair_verdict("cytosol", "not a compartment")[0] == "not scored"


def test_compartment_consistency_and_its_split():
    pairs = pd.DataFrame({"bait": ["a", "a", "b", "c"], "prey": ["b", "c", "c", "d"],
                          "project": ["P1"] * 4})
    A = pd.Series({"a": "dense granules", "b": "dense granules", "c": "PVM"})
    S = IC.compartment_consistency(pairs, A, extra=("project",))
    assert list(S["verdict"]) == ["same compartment", "adjacent and compatible",
                                 "adjacent and compatible", "not scored"]
    assert list(S["project"]) == ["P1"] * 4
    T = IC.consistency_split(S).set_index("verdict")
    assert T.loc["same compartment", "pairs"] == 1
    assert T.loc["adjacent and compatible", "pairs"] == 2
    assert T.loc["consistent (same or adjacent)", "share"] == 1.0
    assert T.loc["consistent (same or adjacent)", "of"] == 3           # the unscored pair is not a failure
    assert T.loc["not scored", "pairs"] == 1
    assert T.loc["not scored", "of"] == 4


def test_consistency_null_keeps_the_compartment_sizes():
    pairs = pd.DataFrame({"bait": ["a", "b"], "prey": ["c", "d"]})
    A = pd.Series({"a": "nucleus - chromatin", "b": "nucleus - chromatin", "c": "apicoplast",
                   "d": "apicoplast"})
    S = IC.compartment_consistency(pairs, A)
    N = IC.consistency_null(S, A, shuffles=40, seed=0).set_index("verdict")
    # two nuclei and two apicoplasts shuffled over two pairs: a pair is either the same compartment or an
    # incompatible one, never adjacent, so the null for "adjacent" is exactly zero
    assert N.loc["adjacent and compatible", "null_mean"] == 0.0
    assert 0 < N.loc["same compartment", "null_mean"] < 1
    assert N.loc["consistent (same or adjacent)", "shuffles"] == 40


def test_pair_side_says_which_side_we_supplied():
    known = {"a", "b"}
    assert IC.pair_side("a", "b", known) == "both known"
    assert IC.pair_side("a", "x", known) == "one called"
    assert IC.pair_side("x", "y", known) == "both called"


def test_consistency_by_side_keeps_the_ceiling_beside_the_result():
    scored = pd.DataFrame({
        "gene_a": list("aaaa"), "gene_b": list("bcde"),
        "verdict": ["same compartment", "incompatible", "same compartment", "same compartment"],
        "side": ["both known", "both known", "one called", "both called"]})
    T = IC.consistency_by_side(scored)
    T = T[T["verdict"] == "consistent (same or adjacent)"].set_index("side")
    assert T.loc["both known", "share"] == 0.5                  # the pair set's ceiling
    assert T.loc["tests a call", "share"] == 1.0                # the pairs that say anything about us
    assert T.loc["tests a call", "of"] == 2
    assert set(T.index) == {"both known", "one called", "both called", "tests a call"}


def test_eligible_studies_applies_the_500_gene_rule():
    small = pd.DataFrame({"bait": ["a"] * 3, "prey": ["b", "c", "d"], "project": ["S"] * 3})
    big = pd.DataFrame({"bait": ["z"] * 600, "prey": [f"g{i}" for i in range(600)],
                        "project": ["B"] * 600})
    E = IC.eligible_studies(pd.concat([small, big]), "project").set_index("project")
    assert bool(E.loc["S", "eligible"]) and E.loc["S", "genes"] == 4
    assert not bool(E.loc["B", "eligible"]) and E.loc["B", "genes"] == 601


# ------------------------------------------------------------------ coverage_vs_reliability

def test_coverage_falls_and_precision_rises_with_the_cutoff():
    rng = np.random.default_rng(1)
    k = rng.uniform(0, 1, 3000)
    right = rng.uniform(0, 1, 3000) < k
    T = IC.coverage_vs_reliability(rng.uniform(0, 1, 500), k, right, cutoffs=(0.0, 0.5, 0.9))
    assert T["coverage"].iloc[0] == 1.0
    assert T["coverage"].is_monotonic_decreasing
    assert T["calls"].is_monotonic_decreasing
    assert T["precision"].iloc[2] > T["precision"].iloc[0]
    assert T["fdr"].iloc[2] < T["fdr"].iloc[0]
    assert (T["precision_lo"] <= T["precision"]).all()


def test_coverage_vs_reliability_reports_an_empty_cutoff_rather_than_failing():
    T = IC.coverage_vs_reliability([0.1, 0.2], [0.1], [True], cutoffs=(0.0, 0.99))
    assert T.loc[1, "calls"] == 0
    assert T.loc[1, "known_genes"] == 0
    assert np.isnan(T.loc[1, "precision"])


# ------------------------------------------------------------------ suspect_annotation

def test_a_published_correction_outranks_everything_else():
    c, why = IC.suspect_annotation("TGME49_304630", products=[("THO complex subunit 2", "IDA", "VEuPathDB")])
    assert c == "published correction"
    assert "ATG2" in why


def test_a_user_comment_with_a_reference_counts_as_a_dispute():
    c, why = IC.suspect_annotation("g", products=[("hypothetical protein", "IEA", "ARBA")],
                                   comments=[("localises to the ER", "12345678")])
    assert c == "disputed in a user comment"
    assert "12345678" in why


def test_a_comment_without_a_reference_does_not():
    c, _ = IC.suspect_annotation("g", products=[("kinase", "IDA", "VEuPathDB")],
                                 comments=[("I think this is nuclear", "")])
    assert c == "no reason to doubt it"


def test_an_annotation_with_no_measured_code_is_transfer_only():
    c, why = IC.suspect_annotation("g", products=[("major facilitator transporter", "IEA", "ARBA")],
                                   go=[("cellular_component", "membrane", "IEA")])
    assert c == "automatic transfer only"
    assert "IEA" in why


def test_a_hedged_product_name_is_suspect_but_ranks_below_transfer():
    c, why = IC.suspect_annotation("g", products=[("acyl-CoA synthetase, putative", "IDA", "VEuPathDB")])
    assert c == "hedged product name"
    assert "putative" in why


def test_a_measured_and_unhedged_annotation_is_not_doubted():
    c, why = IC.suspect_annotation("g", products=[("subtilisin SUB2", "IDA", "VEuPathDB")])
    assert (c, why) == ("no reason to doubt it", "")


def test_suspect_split_adds_the_independently_suspect_row():
    R = pd.DataFrame({"suspect_class": ["published correction", "automatic transfer only",
                                        "no reason to doubt it", "no reason to doubt it"]})
    T = IC.suspect_split(R).set_index("class")
    assert T.loc["published correction", "conflicts"] == 1
    assert T.loc["no reason to doubt it", "conflicts"] == 2
    # a paper corrected one of them; the transfer-only one is weaker and is NOT pooled with it
    assert T.loc["known to be wrong (paper or referenced comment)", "conflicts"] == 1
    assert T.loc["never measured on this gene (any class above)", "conflicts"] == 2
    assert T.loc["never measured on this gene (any class above)", "share"] == 0.5
    assert (T["of"] == 4).all()


# ------------------------------------------------------------------ withheld_structure (clustering side)

def test_pair_recall_same_genes_draws_its_null_from_the_same_genes():
    # four genes in cluster 0, four in cluster 1, and 200 genes of filler in cluster 2 that the pair set
    # never touches: the gene-shuffle null would be diluted by the filler, this null is not
    part = np.array([0] * 4 + [1] * 4 + [2] * 200)
    P = np.array([[0, 1], [2, 3], [4, 5], [6, 7]])            # every pair inside its own cluster
    r = CV.pair_recall_same_genes(part, P, np.random.default_rng(0), draws=200)
    assert r["n"] == 4
    assert r["kept_pct"] == 100.0
    # eight genes, two clusters of four: a random pair of distinct genes shares a cluster 3/7 of the time
    assert r["null_pct"] == pytest.approx(100 * 3 / 7, abs=6)
    assert r["null_lo_pct"] <= r["null_pct"] <= r["null_hi_pct"]


def test_withheld_structure_states_what_was_withheld_and_whether_it_beat_the_null():
    T = pd.DataFrame({"seed": [0, 1, 0, 1], "pairs": ["crosslinks"] * 2 + ["top 5"] * 2,
                      "n": [2291, 2291, 139, 139], "kept_pct": [29.7, 30.5, 5.0, 6.5],
                      "null_pct": [3.8, 4.1, 3.2, 3.4], "null_lo_pct": [3.1, 3.1, 0.5, 0.5],
                      "null_hi_pct": [4.5, 5.0, 7.8, 7.8]})
    G = CV.withheld_structure(T).set_index("pairs")
    assert G.loc["crosslinks", "seeds"] == 2
    assert G.loc["crosslinks", "kept_pct"] == pytest.approx(30.1)
    assert G.loc["crosslinks", "kept_pct_min"] == 29.7
    assert G.loc["crosslinks", "ratio"] == pytest.approx(30.1 / 3.95)
    assert bool(G.loc["crosslinks", "beats_null"])
    assert not bool(G.loc["top 5", "beats_null"])            # 5.75 % sits inside the null's interval
    assert "n_xlink_partners" in G.loc["crosslinks", "withheld"]
