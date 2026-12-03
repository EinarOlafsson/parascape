import numpy as np
import pandas as pd
import pytest

from parascape import pathway_atlas as PA


def test_seed_table_covers_every_pathway_without_absent_ones():
    S = PA.seed_members()
    assert list(pd.unique(S["pathway"])) == list(PA.PATHWAYS)
    assert not S["gene_id"].duplicated().any()
    assert S.groupby("pathway").size().min() >= 4
    # glycolysis isoform pairs needed for the bradyzoite switch are known members
    gly = set(S.loc[S["pathway"] == "glycolysis", "gene_id"])
    assert {"TGME49_232350", "TGME49_291040", "TGME49_268850", "TGME49_268860"} <= gly
    # absent from Toxoplasma: no Calvin cycle, TOR or caspase sets
    assert not any(k.lower().startswith(("calvin", "tor", "caspase")) for k in PA.PATHWAYS)


def test_other_function_and_training_labels():
    ids = np.array(["g1", "g2", "g3", "g4", "g5"], object)
    names = ["ATG8", "GRA1", np.nan, "LDH9", np.nan]
    prods = ["autophagy protein", "dense granule protein", "hypothetical", "lactate dehydrogenase", "kinase"]
    seeds = pd.DataFrame({"gene_id": ["g1", "g1", "g5"], "pathway": ["autophagy", "glycolysis", "MAPK-like kinases"]})
    other = PA.other_function(ids, names, prods, kegg_genes={"g3"}, seeds={"g1", "g5"})
    # g2 named, g3 in KEGG; g4 is named but sounds like a pathway enzyme; seeds never
    assert other.tolist() == [False, True, True, False, False]
    y = PA.training_labels(ids, seeds, other)
    # g1 is in two sets of size 1 and 1 -> a deterministic single label from the seed table
    assert y[0] in ("autophagy", "glycolysis")
    assert y[1] == PA.OTHER and y[3] is None and y[4] == "MAPK-like kinases"


def _transfer(scores, oof):
    classes = ["glycolysis", PA.OTHER]
    P = np.c_[scores, 1 - np.asarray(scores)]
    return {"classes": classes, "proba": P, "oof_mask": np.asarray(oof, bool)}


def test_pathway_confidence_is_per_pathway_and_monotone():
    y = np.array(["glycolysis"] * 4 + [PA.OTHER] * 8 + [None] * 3, object)
    s = np.r_[0.9, 0.8, 0.7, 0.2, 0.6, 0.1, 0.1, 0.1, 0.2, 0.1, 0.3, 0.1, 0.95, 0.5, 0.05]
    T = _transfer(s, y != None)  # noqa: E711
    C = PA.pathway_confidence(T["proba"], T["classes"], y, T["oof_mask"])
    j = list(PA.PATHWAYS).index("glycolysis")
    assert C.shape == (15, len(PA.PATHWAYS)) and np.isnan(C[:, 1]).all()
    assert C[12, j] > 0.9 and C[14, j] < 0.1 and C[12, j] > C[13, j] > C[14, j]
    X = PA.pathway_confidence(T["proba"], T["classes"], y, T["oof_mask"], halves_seed=0)
    assert np.allclose(X[12:, j], C[12:, j])                    # unlabelled genes: same in both modes


def test_expand_marks_added_members_and_cluster_support():
    ids = np.array([f"g{i}" for i in range(12)], object)
    y = np.array(["glycolysis"] * 3 + [None] * 3 + [PA.OTHER] * 6, object)
    s = np.r_[0.9, 0.85, 0.8, 0.95, 0.1, 0.5, 0.99, 0.1, 0.1, 0.2, 0.1, 0.1]
    part = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, -1])
    E = PA.expand(_transfer(s, y != None), ids, y, part, min_confidence=0.5)  # noqa: E711
    g = E[E["pathway"] == "glycolysis"]
    assert set(g.loc[g["status"] == "known", "gene_id"]) == {"g0", "g1", "g2"}
    # g3 (unlabelled, high score) and g6 (an "other function" gene with a high out-of-fold score) are added
    assert set(g.loc[g["status"] == "added", "gene_id"]) == {"g3", "g6"}
    assert g.set_index("gene_id").loc["g6", "training"] == PA.OTHER
    cs = PA.cluster_support(part, [0, 1, 2])
    assert cs.loc[0, "members"] == 3 and cs.loc[0, "enrichment"] > 1 and cs.loc[1, "members"] == 0


def test_held_out_precision_counts_other_genes_pulled_in():
    y = np.array(["glycolysis"] * 20 + [PA.OTHER] * 20, object)
    rng = np.random.default_rng(0)
    s = np.r_[rng.uniform(0.6, 1, 20), rng.uniform(0, 0.5, 20)]
    P = PA.held_out_precision(_transfer(s, np.ones(40, bool)), y, thresholds=(0.5,)).set_index("pathway")
    row = P.loc["glycolysis"]
    assert row["known"] == 20 and row["precision"] > 0.8 and row["recall"] > 0.5


def test_parse_letter_design_and_factorial_effects_recover_main_effects():
    conds = ["tgon.TPnnn.24.1", "tgon.nnnnn.24.1", "tgon.cntrl.24.2", "tgon.nPAnM.24.3", "junk"]
    D = PA.parse_letter_design(conds)
    assert list(D.columns) == list("TPAOM") and "junk" not in D.index
    assert D.loc["tgon.TPnnn.24.1"].tolist() == [1, 1, 0, 0, 0]
    assert D.loc["tgon.cntrl.24.2"].sum() == 0
    rng = np.random.default_rng(0)
    runs = [f"r{i}" for i in range(40)]
    F = pd.DataFrame(rng.integers(0, 2, (40, 5)), index=runs, columns=list("TPAOM"))
    beta = np.array([[2.0, 0, -1, 0, 0], [0, 0, 0, 0, 3.0]])
    X = pd.DataFrame(5 + beta @ F.to_numpy().T + rng.normal(0, 0.05, (2, 40)), index=["a", "b"], columns=runs)
    X.iloc[1, 3] = np.nan                                   # a missing value is fitted on the rest
    coef, se = PA.factorial_effects(X, F)
    assert np.allclose(coef.to_numpy(), beta, atol=0.1)
    assert (se.to_numpy() > 0).all() and (se.to_numpy() < 0.1).all()


def test_matched_null_draws_from_the_same_expression_bins():
    e = np.r_[np.zeros(50), np.ones(50) * 10, np.ones(50) * 20]
    members = [0, 1, 60]
    N = PA.matched_null(e, members, draws=200, bins=3, seed=0, exclude=[2])
    assert N.shape == (200, 3)
    assert (e[N[:, 0]] == 0).all() and (e[N[:, 2]] == 10).all()
    assert not np.isin(N, members + [2]).any()


def test_set_scores_and_tracking_detect_a_shifted_set():
    rng = np.random.default_rng(1)
    L = rng.normal(0, 1, (300, 30))
    shift = rng.normal(0, 2, 30)
    L[:10] += shift                                          # known members move together
    L[10:20] += shift                                        # added members track them
    null = PA.matched_null(np.zeros(300), list(range(10)), draws=200, seed=0, exclude=range(20))
    S = PA.set_scores(L, range(10), null)
    assert list(S.columns) == ["mean_lfc", "null_mean", "null_sd", "z", "P"]
    assert np.abs(S["z"]).max() > 3
    null_a = PA.matched_null(np.zeros(300), list(range(10, 20)), draws=200, seed=1, exclude=range(20))
    t = PA.tracking(L[:10].mean(0), L[10:20].mean(0), np.stack([L[d].mean(0) for d in null_a]))
    assert t["rho"] > 0.8 and t["P"] < 0.01 and t["null_q95"] < 0.5
    assert PA.same_direction(3, 2.5) == "agree" and PA.same_direction(3, -2.5) == "oppose"
    assert PA.same_direction(0.5, 2.5) == "added only"


def test_study_folds_spread_tests_and_drop_studies():
    studies = [f"S{i}" for i in range(20)]
    fm = PA.study_folds(studies, k=5, seed=0, spread=["S1", "S2", "S3", "S4", "S5"])
    assert set(fm) == set(studies)
    assert len({fm[s] for s in ["S1", "S2", "S3", "S4", "S5"]}) == 5
    F = pd.DataFrame(np.ones((2, 3)), columns=["S1|a", "S2|b", "S1|c"])
    f2, s2 = PA.drop_studies(F, np.array([1.0, 2.0, 3.0]), {"S1"})
    assert list(f2.columns) == ["S2|b"] and s2.tolist() == [2.0]


@pytest.mark.parametrize("study,cond,stage,flags,group", [
    ("PRJEB95133", "atovaquone", "tachyzoite", {}, "drug"),
    ("GSE1", "48h pH 8.2 alkaline stress", "bradyzoite", {}, "stage"),
    ("GSE1", "KO_stress_24h", "tachyzoite", {}, "stage"),
    ("GSE2", "KO_IAA_24h", "tachyzoite", {}, "gene"),
    ("GSE3", "T. gondii IF2K-B KO treated", "tachyzoite", {}, "gene"),
    ("GSE3", "5uM sodium arsenite", "tachyzoite", {}, "drug"),
    ("GSE4", "BDQ", "tachyzoite", {"drug or compound": True}, "drug"),
    ("GSE5", "RH.Tz.A", "tachyzoite", {}, "other"),
    ("GSE6", "The infection group of TgHB1 at 12h", "tachyzoite", {}, "other"),
    ("GSE7", "iALG11_ATc1", "tachyzoite", {}, "gene"),
])
def test_contrast_group(study, cond, stage, flags, group):
    assert PA.contrast_group(study, cond, stage, flags) == group


def test_expected_perturbations_match_contrasts():
    C = pd.DataFrame({"study": ["PRJEB95133", "PRJEB95133", "GSE132248", "GSE1"],
                      "condition": ["atovaquone", "monensin", "48h_bradyzoites_rep1", "x"]},
                     index=["PRJEB95133|atovaquone (main effect)", "PRJEB95133|monensin (main effect)",
                            "GSE132248|48h_bradyzoites_rep1", "GSE1|x"])
    E = PA.expected_perturbations(C)
    assert set(zip(E["contrast"], E["pathway"])) == {("PRJEB95133|atovaquone (main effect)", "ETC / OXPHOS"),
                                                     ("GSE132248|48h_bradyzoites_rep1", "glycolysis")}
    assert set(E["pathway"]) <= set(PA.PATHWAYS)
    P = pd.read_csv(PA.PERTURBATION_FILE, sep="\t")
    assert set(P["pathway"]) <= set(PA.PATHWAYS)


def test_knn_edges_and_bh():
    E = np.array([[1, 0], [0.9, 0.1], [0, 1], [0.1, 0.9]], float)
    ed = PA.knn_edges([0, 1, 2, 3], E, rows=[0, 1, 2, 3], k=1)
    assert {(a, b) for a, b in zip(ed["a"], ed["b"])} == {(0, 1), (2, 3)}
    q = PA.bh([0.01, 0.04, np.nan, 0.5])
    assert np.isnan(q[2]) and q[0] <= q[1] <= q[3] <= 1


def test_precision_recall_ranks_by_confidence_and_gives_a_random_reference():
    y = np.array(["glycolysis"] * 10 + [PA.OTHER] * 30, object)
    rng = np.random.default_rng(0)
    s = np.r_[rng.uniform(0.7, 1, 10), rng.uniform(0, 0.6, 30)]
    classes = ["glycolysis", PA.OTHER]
    T = {"classes": classes, "proba": np.c_[s, 1 - s], "oof_mask": np.ones(40, bool)}
    C = PA.precision_recall(T, y, pathways=["glycolysis"])
    assert set(C["set"]) == {"glycolysis", "pooled"}
    g = C[C["set"] == "glycolysis"]
    assert g["precision"].iloc[0] == 1.0 and g["recall"].iloc[-1] == 1.0
    assert np.allclose(g["random"], 0.25)                       # 10 of 40 ranked genes are members
    assert (g["precision"] > g["random"]).mean() > 0.9


def test_gene_responses_labels_classes_and_keeps_the_rest_as_reference():
    L = pd.DataFrame({"c1": [1.0, 3.0, 0.0, np.nan], "c2": [1.0, 1.0, 0.0, np.nan]},
                     index=["a", "b", "c", "d"])
    R = PA.gene_responses(L, ["c1", "c2"], {"known": ["a"], "added": ["b", "zz"]})
    assert set(R["set"]) == {"known", "added", "other genes"}
    assert R.set_index("gene_id").loc["b", "log2_fold_change"] == 2.0
    assert R.set_index("gene_id").loc["c", "set"] == "other genes"
    assert "d" not in set(R["gene_id"]) and "zz" not in set(R["gene_id"])


def test_expectation_order_puts_expected_hits_on_the_diagonal():
    cols = pd.DataFrame(index=["x", "atq", "tcs", "y"])
    exp = pd.DataFrame({"contrast": ["tcs", "atq"], "pathway": ["apicoplast FASII", "ETC / OXPHOS"]})
    order = PA.expectation_order(["ETC / OXPHOS", "apicoplast FASII", "glycolysis"], cols, exp)
    assert order == ["atq", "tcs", "x", "y"]


# ============================================================================================ cascade placement
def test_segments_cover_the_known_members_of_every_pathway_that_has_parts():
    S = PA.seed_members()
    for p, parts in PA.CASCADE_SEGMENTS.items():
        sub = S[S["pathway"] == p]
        seg = PA.segment_of(p, sub["product"])
        named = [n for n, _pat in parts]
        assert set(seg) - {""} <= set(named)
        # at most one known member of a pathway may name no part at all
        assert (seg == "").sum() <= 1
        # every part is anchored by a known member, or it could never be called
        assert set(named) == set(seg) - {""}
    # a pathway with no parts simply gives none
    assert set(PA.segment_of("purine salvage", ["adenosine kinase"])) == {""}


def _unit_map():
    """Four genes on a 2-D map: two beside each other at one end, two at the other."""
    E = np.array([[1.0, 0.0], [0.98, 0.2], [0.0, 1.0], [0.2, 0.98], [1.0, 1.0]])
    return E, np.arange(5)


def test_member_similarity_is_cosine_and_says_nothing_about_genes_off_the_map():
    E, rows = _unit_map()
    S = PA.member_similarity([0, 9], [0, 2], E, rows)
    assert S.shape == (2, 2)
    assert np.isclose(S[0, 0], 1.0) and np.isclose(S[0, 1], 0.0, atol=1e-9)
    assert np.isnan(S[1]).all()                                  # gene 9 is not on the map


def test_place_in_cascade_calls_the_nearest_part_and_reports_the_margin():
    E, rows = _unit_map()
    seg = np.array(["head", "head", "tail", "tail"], object)
    S = PA.member_similarity([4, 0], [0, 1, 2, 3], E, rows)
    T = PA.place_in_cascade(S, seg, genes=["mid", "clear"], order=["head", "tail"])
    assert list(T["gene_id"]) == ["mid", "clear"]
    assert T.loc[1, "part"] == "head" and T.loc[1, "runner_up"] == "tail"
    assert T.loc[1, "margin"] > T.loc[0, "margin"]               # the gene between the two parts is ambiguous
    assert "similarity: head" in T.columns and "similarity: tail" in T.columns
    # a part with no known member is NOT TESTED, not a weak similarity
    P = PA.segment_profile(S, seg, order=["head", "tail", "unanchored"])
    assert P["unanchored"].isna().all()


def test_segment_recovery_and_confidence_read_off_the_known_members():
    E = np.array([[1.0, 0.0], [0.99, 0.1], [0.98, 0.2], [0.0, 1.0], [0.1, 0.99], [0.2, 0.98]])
    rows = np.arange(6)
    seg = np.array(["head"] * 3 + ["tail"] * 3, object)
    S = PA.member_similarity(rows, rows, E, rows)
    R = PA.segment_recovery(S, seg, order=["head", "tail"])
    assert len(R) == 6 and R["correct"].all()                    # two tight groups are recovered
    conf = PA.placement_confidence(R, [0.0, 1.0])
    assert conf[0] == 1.0                                        # every member at margin >= 0
    assert np.isnan(conf[1])                                     # too few members that far apart to say
