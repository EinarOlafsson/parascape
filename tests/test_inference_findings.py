"""New calls checked against independent evidence (parascape/inference_findings.py)."""
import numpy as np
import pandas as pd

from parascape import inference_findings as IF


def test_specific_words_mark_members_not_generic_words():
    members = ["eukaryotic translation initiation factor 3 subunit A", "translation initiation factor eIF3 subunit B",
               "eukaryotic translation initiation factor 3 subunit C"]
    background = members + ["hypothetical protein"] * 200 + ["kinase domain protein"] * 50
    w = IF.specific_words(members, background, min_fold=5)
    assert "initiation" in w and "translation" in w
    assert "subunit" not in w and "protein" not in w
    assert IF.names_label("PCI domain-containing protein", w) == []
    assert IF.names_label("translation initiation factor 3 subunit K", w)


def test_partner_evidence_counts_members_and_tests_against_degree():
    pairs = np.array([[0, 1], [0, 2], [0, 3], [0, 4], [5, 6]])
    e = IF.partner_evidence(0, members=[1, 2, 3, 9], pairs=pairs, n_genes=1000)
    assert e["partners"] == 4 and e["observed"] == 3 and e["hit"] == [1, 2, 3]
    assert e["expected"] < 0.1 and e["P"] < 1e-6
    none = IF.partner_evidence(7, members=[1, 2], pairs=pairs, n_genes=1000)
    assert none["partners"] == 0 and np.isnan(none["P"])
    miss = IF.partner_evidence(5, members=[1, 2], pairs=pairs, n_genes=1000)
    assert miss["observed"] == 0 and miss["P"] == 1.0


def test_attribute_and_word_evidence():
    bg = ["nucleus"] * 80 + ["eIF3"] * 5 + ["cytosol"] * 15
    a = IF.attribute_evidence("eIF3", ["eIF3", "eIF3", "eIF3", "cytosol"], bg)
    assert a["share"] == 0.75 and a["background"] == 0.05 and a["P"] < 0.01
    assert np.isnan(IF.attribute_evidence(None, ["eIF3"], bg)["P"])
    words = {"initiation": 50.0}
    names = ["translation initiation factor"] * 2 + ["kinase"] * 98
    w = IF.word_evidence("eukaryotic initiation factor 3", words, names)
    assert w["words"] == ["initiation"] and w["P"] == 0.02
    assert IF.word_evidence("kinase", words, names)["P"] == 1.0
    assert np.isnan(IF.word_evidence(None, words, names)["P"])


def test_combine_p_and_rate():
    assert IF.combine_p([0.01, np.nan, 0.01]) < 0.01
    assert np.isnan(IF.combine_p([np.nan]))
    assert abs(IF.combine_p([1.0]) - 1.0) < 1e-12
    p, lo, hi = IF.rate_with_ci(5, 10)
    assert p == 0.5 and lo < 0.5 < hi
    assert np.isnan(IF.rate_with_ci(0, 0)[0])


def test_low_data_cluster_is_flagged():
    blocks = {"a": np.r_[np.ones((30, 2)), np.full((30, 2), np.nan)],
              "b": np.r_[np.ones((30, 2)), np.full((30, 2), np.nan)],
              "c": np.ones((60, 2))}
    meas = IF.views_measured(blocks)
    assert meas[0] == 3 and meas[-1] == 1
    part = np.r_[np.zeros(30, int), np.ones(30, int)]
    T = IF.low_data_clusters(part, meas, max_ratio=0.75)
    assert not T.loc[0, "low_data"] and T.loc[1, "low_data"]


def test_orthologue_index_ignores_missing_groups():
    oi = IF.orthologue_index(["OG1", "N/A (pseudogene)", None, "OG2"], ["OG2", "OG1", "OG1", "N/A (pseudogene)"])
    assert oi == {0: [1, 2], 3: [0]}


def test_rank_findings_keeps_new_confident_supported_calls():
    C = pd.DataFrame({"gene_id": list("abcdef"), "confidence": [0.95, 0.9, 0.95, 0.5, 0.95, 0.99],
                      "known": [None] * 6, "named_by_product": [False, False, True, False, False, False],
                      "low_data": [False, False, False, False, True, False],
                      "P crosslinks": [1e-5, 0.2, 1e-5, 1e-5, 1e-5, np.nan],
                      "P structure": [1e-3, 0.01, np.nan, np.nan, np.nan, np.nan]})
    F = IF.rank_findings(C, 0.8)
    assert list(F["gene_id"]) == ["a", "b"]
    assert F.iloc[0]["lines_supporting"] == 2 and F.iloc[1]["lines_supporting"] == 1


def test_shuffled_values_permute_within_class():
    pred = np.array(["x", "x", "y", "p", "q"], object)
    grp = np.array(["A", "A", "A", "B", "B"], object)
    s = IF.shuffled_values(pred, grp, seed=3)
    assert sorted(s[:3]) == ["x", "x", "y"] and sorted(s[3:]) == ["p", "q"]


def test_pr_curve_and_texel():
    P = IF.pr_curve([0.9, 0.8, 0.7, 0.1], [True, True, False, False])
    assert list(P["precision"][:2]) == [1.0, 1.0] and P["recall"].iloc[-1] == 1.0
    assert IF.texel_motif("M" * 30 + "RRLSE" + "A" * 50)
    assert not IF.texel_motif("RRLSE" + "A" * 200)
    assert not IF.texel_motif(None)


def test_protein_evidence_counts_signs():
    nodes = pd.DataFrame({"has_domain": [1, 0, 0, 1], "mean_plddt": [80, 30, 40, 70], "expr_max": [5, 0.1, 0.2, 4],
                          "ms1": [1.0, None, None, None]})
    E = IF.protein_evidence(nodes, ["ms1"])
    assert list(E["signs"]) == [4, 0, 1, 3]
    part = np.array([0, 1, 1, 0])
    T = IF.low_data_clusters(part, E["signs"].to_numpy(), min_genes=1)
    assert T.loc[1, "low_data"] and not T.loc[0, "low_data"]


def test_empirical_q_is_low_for_real_signal_and_monotone():
    real = np.r_[np.full(20, 1e-6), np.full(80, 0.5), np.nan]
    null = np.r_[np.full(2, 1e-6), np.full(398, 0.5)]
    q = IF.empirical_q(real, null)
    assert np.isnan(q[-1])
    assert q[0] < 0.05 and q[50] == 1.0
    assert (np.diff(np.sort(q[:-1])) >= 0).all()


def test_showcase_lead_then_uncharacterised_one_per_kind():
    F = pd.DataFrame({"gene_id": list("abcde"), "label": ["L1", "L1", "L2", "L3", "L2"],
                      "uncharacterised": [False, True, True, True, True],
                      "combined_P": [1e-9, 1e-5, 1e-6, 1e-12, 1e-3], "confidence": [1] * 5,
                      "P crosslinks": [1e-4, 1e-3, 0.01, np.nan, 0.02], "P name": [1e-3, np.nan, np.nan, np.nan, np.nan],
                      "P structure": [1e-6, np.nan, np.nan, 1e-12, np.nan]})
    S = IF.showcase(F, {"L1": "complex", "L2": "pathway", "L3": "module"}, n=3)
    # a: most strong lines; d has only a weak line; then one uncharacterised per new kind (c), then the next best
    assert list(S["gene_id"]) == ["a", "c", "b"]


def test_kegg_category_and_group_rates():
    assert IF.kegg_category("Pyruvate metabolism (tgo00620)") == "metabolism"
    assert IF.kegg_category("Ribosome (tgo03010)") == "genetic information processing"
    assert IF.kegg_category("SNARE interactions in vesicular transport (tgo04130)") == "genetic information processing"
    assert IF.kegg_category("Toxoplasmosis (tgo05145)") == "human diseases"
    assert IF.kegg_category("no number") == ""
    flags = pd.DataFrame({"sp": [True, False, True, True], "pvm": [1.0, np.nan, 0.0, np.nan]})
    R = IF.group_rates(flags, {"all": [True] * 4, "first": [True, True, False, False]}).set_index(["flag", "group"])
    assert R.loc[("sp", "all"), "share"] == 0.75 and R.loc[("pvm", "all"), "measured"] == 2
    assert R.loc[("pvm", "first"), "with_flag"] == 1


def test_bh_q():
    q = IF.bh_q([0.01, 0.04, np.nan, 0.03, 0.5])
    assert np.isnan(q[2])
    assert np.allclose(q[[0, 3, 1, 4]], [0.04, 0.16 / 3, 0.16 / 3, 0.5])
