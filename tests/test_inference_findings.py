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


def test_type_blocks_groups_and_skips_missing():
    B = {"translation": np.zeros((3, 2)), "esm": np.zeros((3, 4)), "3di": np.zeros((3, 2))}
    T = IF.type_blocks(B)
    assert set(T) == {"ribosome profiling", "sequence and structure"}
    assert set(T["sequence and structure"]) == {"esm", "3di"}


def test_type_measurements_counts_table_columns_and_extra_views():
    nodes = pd.DataFrame({"t1": [1.0, np.nan, 3.0], "t2": [np.nan, np.nan, 1.0], "c1": [1.0, 2.0, np.nan]},
                         index=["a", "b", "c"])
    views = {"translation": ["t1", "t2"], "conservation": ["c1"], "esm": []}
    blocks = {"esm": np.array([[0.0, 1.0, 2.0, 3.0], [np.nan] * 4, [1.0, 1.0, 1.0, 1.0]])}
    M = IF.type_measurements(nodes, views, blocks)
    assert list(M.columns) == ["ribosome profiling", "sequence and structure", "conservation", "all"]
    assert list(M["ribosome profiling"]) == [1, 0, 2]          # measured values of the view's own columns
    assert list(M["conservation"]) == [1, 1, 0]
    assert list(M["sequence and structure"]) == [4, 0, 4]      # an extra view is all or nothing per gene
    assert list(M["all"]) == [6, 1, 6]


def test_value_confidence_is_calibrated_for_any_value():
    rng = np.random.default_rng(0)
    n = 400
    y = np.array(["a", "b"] * (n // 2), object)
    good = np.where(y == "a", 0.9, 0.1) + rng.normal(0, 0.02, n)
    P = np.c_[good, 1 - good]
    c = IF.value_confidence(P, ["a", "b"], y, np.ones(n, bool), y)
    assert np.nanmean(c) > 0.9                      # the model is right: high confidence in the true value
    wrong = np.where(y == "a", "b", "a")
    assert np.nanmean(IF.value_confidence(P, ["a", "b"], y, np.ones(n, bool), wrong)) < 0.1
    assert np.isnan(IF.value_confidence(P, ["a", "b"], y, np.ones(n, bool), ["z"] * n)).all()


def test_integration_only_needs_every_single_type_below():
    allc = np.array([0.9, 0.9, 0.7, 0.95])
    single = pd.DataFrame({"rna": [0.3, 0.6, 0.1, np.nan], "seq": [0.4, 0.2, 0.1, 0.2]})
    assert list(IF.integration_only(allc, single)) == [True, False, False, True]


def test_proposal_groups_and_edges():
    part = np.array([0] * 6 + [1] * 4)
    y = ["x", "x", "x", None, None, "z", "z", "z", "z", None]
    prop = pd.DataFrame({"gene": [3, 4, 9], "value": ["x", "z", "z"]})
    G = IF.proposal_groups(part, y, prop, min_known=3)
    assert list(G["cluster"]) == [0, 1]
    assert G.iloc[0]["proposed_genes"] == [3] and G.iloc[0]["known"] == 3   # gene 4 called z in an x cluster
    assert G.iloc[1]["proposed_genes"] == [9]
    E = np.eye(10)[:, :4] + 0.01
    edges = IF.group_edges([0, 1, 2, 3], E, np.arange(10), k=1, pairs={"crosslinks": [[0, 3], [5, 6]]})
    assert set(edges["kind"]) == {"profile", "crosslinks"}
    assert ((edges["a"] == 0) & (edges["b"] == 3) & (edges["kind"] == "crosslinks")).sum() == 1


def test_pick_groups_one_per_label():
    G = pd.DataFrame({"label": ["L1", "L1", "L2", "L3"], "proposed": [5, 6, 2, 1], "enrichment": [3, 2, 9, 9]})
    S = IF.pick_groups(G, n=2)
    assert list(S.index) == [1, 2]
    assert list(IF.pick_groups(G, n=3, min_enrichment=5).index) == [2, 3]


def test_novelty_classes():
    eif = [("Cellular Component", "eukaryotic translation initiation factor 3 complex", "IEA")]
    words = {"initiation": 40.0, "translation": 20.0}
    cls, _ = IF.novelty_class("complex", "eIF3 complex (EIF3S6, EIF3S5)",
                              "eukaryotic translation initiation factor 3 subunit M, putative", "N/A", eif, None, 0, words)
    assert cls == "computationally predicted"                      # eIF3m: a putative name and IEA GO only
    cls, _ = IF.novelty_class("compartment", "dense granules", "dense granule protein GRA20", "GRA20", [], None, 1)
    assert cls == "experimentally known"
    go = [("Cellular Component", "rhoptry", "IDA")]
    assert IF.novelty_class("compartment", "rhoptries 1", "hypothetical protein", "N/A", go)[0] == "experimentally known"
    go = [("Cellular Component", "apicoplast", "IEA")]
    assert IF.novelty_class("compartment", "apicoplast", "hypothetical protein", "N/A", go)[0] == "computationally predicted"
    assert IF.novelty_class("compartment", "dense granules", "hypothetical protein", "N/A", [])[0] == "new"
    # a cytoplasm GO term does not imply a dense granule call; a biological-process term never implies a compartment
    go = [("Cellular Component", "cytoplasm", "IDA"), ("Biological Process", "dense granule exocytosis", "IDA")]
    assert IF.novelty_class("compartment", "dense granules", "hypothetical protein", "N/A", go)[0] == "new"
    assert IF.novelty_class("enzyme class", "2", "protein kinase, putative", "N/A", [])[0] == "computationally predicted"
    assert IF.novelty_class("enzyme class", "2", "hypothetical protein", "N/A", [], "2.7.11.1")[0] == \
        "computationally predicted"
    assert IF.novelty_class("host-facing", "host-facing", "hypothetical protein", "ROP54", [])[0] != "new"
    assert IF.novelty_class("host-facing", "host-facing", "hypothetical protein", "N/A", [])[0] == "new"


def test_label_terms_by_kind():
    assert "rhoptr" in IF.label_terms("compartment", "rhoptries 2")
    assert "endoplasmic reticulum" in IF.label_terms("compartment", "ER 2")
    assert any("nucle" in t for t in IF.label_terms("compartment", "nucleus - chromatin"))
    assert IF.novelty_class("compartment", "nucleus - chromatin", "nucleotide-binding protein", "N/A", [])[0] == "new"
    assert "spliceosome" in IF.label_terms("pathway", "Spliceosome (tgo03040)")
    assert "kinase" in IF.label_terms("enzyme class", "2")


def test_novelty_knows_proteins_named_without_the_compartment_word():
    assert IF.novelty_class("compartment", "dense granules", "MAG1", "MAG1", [])[0] != "new"
    assert IF.novelty_class("compartment", "mitochondrion - membranes", "cytochrome c oxidase subunit 8A", "N/A", [])[0] \
        != "new"
    assert IF.novelty_class("compartment", "mitochondrion - membranes", "MC family transporter, putative", "N/A", [])[0] \
        == "computationally predicted"


def test_poorly_annotated_and_imc_words():
    assert IF.poorly_annotated("hypothetical protein", "N/A")
    assert IF.poorly_annotated("EF hand domain-containing protein", None)
    assert not IF.poorly_annotated("basal complex component BCC3", "BCC3")
    assert not IF.poorly_annotated("cytochrome c oxidase subunit 8A", "N/A")
    assert IF.novelty_class("compartment", "IMC", "transverse sutures component TSC3", "TSC3", [])[0] != "new"


def test_annotation_verdicts():
    V = IF.annotation_verdict
    # eIF3m: a computational (ISM) product agrees
    eif = [("eukaryotic translation initiation factor 3 subunit M, putative", "ISM", "VEuPathDB"),
           ("PCI domain | domain-containing protein", "IEA", "ARBA")]
    assert V("complex", "eIF3 complex (EIF3S6)", eif, None, [], [], None, {"initiation": 9.0})[0] == "supported"
    # a user comment with a paper localising the protein to the ER contradicts a dense granule call
    hyp = [("hypothetical protein", "N/A", "GenBank")]
    v = V("compartment", "dense granules", hyp, None, [], [("YFP fusion localizes to ER", "23027733")])
    assert v[:2] == ("likely wrong", "experimental")
    # an IDA product agreeing
    assert V("compartment", "dense granules", [("dense granule protein GRA20", "IDA", "VEuPathDB")])[0] == "validated"
    # computational GO naming another compartment
    go = [("Cellular Component", "mitochondrion", "IEA")]
    assert V("compartment", "apicoplast", hyp, None, go)[0] == "questioned"
    # compatible groups do not contradict; generic cytoplasm never does
    assert V("compartment", "PVM", [], None, [("Cellular Component", "dense granule", "IDA")])[0] == "validated"
    assert V("compartment", "nucleus - chromatin", [], None, [("Cellular Component", "cytoplasm", "IDA")])[0] == "new"
    # host-facing called on an experimentally mitochondrial protein
    assert V("host-facing", "host-facing", [], None, [("Cellular Component", "mitochondrial matrix", "IDA")])[0] == \
        "likely wrong"
    # enzyme class against EC numbers
    assert V("enzyme class", "2", hyp, None, [], [], "3.1.3.16")[0] == "questioned"
    assert V("enzyme class", "2", hyp, None, [], [], "2.7.11.1")[0] == "supported"
    assert V("compartment", "dense granules", hyp)[0] == "new"
    # experimental outranks computational
    mixed = [("Cellular Component", "dense granule", "IEA"), ("Cellular Component", "endoplasmic reticulum", "IDA")]
    assert V("compartment", "dense granules", hyp, None, mixed)[0] == "likely wrong"


def test_verdict_ignores_host_and_generic_terms():
    V = IF.annotation_verdict
    go = [("Cellular Component", "host cell nucleus", "IDA")]
    assert V("compartment", "dense granules", [("secreted effector protein NSM", "N/A", "GenBank")], None, go)[0] != \
        "likely wrong"
    go = [("Cellular Component", "plasma membrane", "EXP"), ("Cellular Component", "apical part of cell", "EXP")]
    assert V("host-facing", "host-facing", [("toxofilin", "N/A", "GenBank")], None, go)[0] != "likely wrong"
    go = [("Cellular Component", "rhoptry", "IDA")]
    assert V("compartment", "micronemes", [("subtilisin SUB2", "N/A", "GenBank")], None, go)[0] == "likely wrong"


# ------------------------------------------------------------------------------ certainty of a call
def test_permuted_labels_keep_sizes_and_labelled_genes():
    y = np.array(["a"] * 30 + ["b"] * 10 + [None] * 20, object)
    z = IF.permuted_labels(y, seed=3)
    assert list(pd.isna(z)) == list(pd.isna(y))
    assert pd.Series(z[pd.notna(z)]).value_counts().to_dict() == {"a": 30, "b": 10}
    assert (z[:40] != y[:40]).any()


def test_size_matched_p_gives_a_big_value_no_credit_for_size():
    rng = np.random.default_rng(0)
    null = {"big": rng.uniform(0.5, 0.9, 5000), "small": rng.uniform(0.0, 0.2, 5000)}
    p = IF.size_matched_p([0.85, 0.85, 0.95, 0.1, 0.5], ["big", "small", "big", "small", "none"], null)
    assert p[0] > 0.05 and p[1] < 1e-3 and p[2] < 1e-3 and 0.3 < p[3] < 0.7 and np.isnan(p[4])
    # the null against itself is uniform
    q = IF.size_matched_p(rng.uniform(0.5, 0.9, 2000), ["big"] * 2000, null)
    assert IF.ks_uniform(q)["P"] > 0.01


def test_label_specificity_and_chance_correction():
    y = np.array(["a"] * 60 + ["b"] * 20 + [None] * 120, object)
    S = IF.label_specificity(y, ["a", "b"])
    assert S.loc["a", "members"] == 60 and abs(S.loc["a", "label_share_genome"] - 0.3) < 1e-12
    assert abs(S.loc["b", "label_information_bits"] - np.log2(10)) < 1e-12
    assert abs(S.loc["a", "label_share_labelled"] - 0.75) < 1e-12
    c = IF.chance_corrected([0.75, 0.9, 1.0, 0.5], [0.75, 0.75, 0.75, 0.75])
    assert np.allclose(c, [0.0, 0.6, 1.0, 0.0])


def _known(n=2000, seed=0, informative=True):
    rng = np.random.default_rng(seed)
    raw = rng.uniform(0.2, 1.0, n)
    value = np.where(rng.uniform(size=n) < 0.5, "x", "y")
    p = raw if informative else np.full(n, 0.4)
    p = np.where(value == "y", p * 0.6, p) if informative else p     # value y is right less often
    right = rng.uniform(size=n) < p
    return raw, right, value, p


def test_calibrated_correct_follows_held_out_precision_per_value():
    raw, right, value, truth = _known()
    calls = np.array([0.95, 0.95, 0.5])
    C = IF.calibrated_correct(raw, right, value, calls, ["x", "y", "x"], boot=30)
    assert abs(C["p_correct"][0] - 0.95) < 0.08 and abs(C["p_correct"][1] - 0.57) < 0.1
    assert C["p_correct"][2] < C["p_correct"][0]
    assert (C["p_correct_lo"] <= C["p_correct"] + 1e-9).all() and (C["p_correct"] <= C["p_correct_hi"] + 1e-9).all()
    cf = IF.crossfit_correct(raw, right, value)
    e = IF.calibration_error(cf, right)
    assert e["ece"] < 0.06 and e["auc"] > 0.65
    R = IF.reliability_curve(cf, right)
    assert ((R["observed"] - R["predicted"]).abs() < 0.12).all()


def test_calibrated_correct_on_shuffled_labels_sits_at_the_base_rate():
    raw, right, value, _ = _known(informative=False)
    cf = IF.crossfit_correct(raw, right, value)
    assert abs(np.mean(cf) - right.mean()) < 0.03
    assert IF.calibration_error(cf, right)["auc"] < 0.6


def test_headline_counts_recount_under_a_cutoff():
    C = pd.DataFrame({"label": ["A"] * 3 + ["B"] * 2,
                      "verdict": ["new", "new", "validated", "new", "supported"],
                      "novelty": ["new"] * 4 + ["experimentally known"],
                      "integration_only": [True, False, True, True, False],
                      "finding": [True, False, False, False, True],
                      "q_value": [0.01, 0.9, 0.01, 0.9, 0.01]})
    T = IF.headline_counts(C, {"q < 0.05": C["q_value"] < 0.05})
    get = lambda cut, lab, t, v="": int(T[(T["cutoff"] == cut) & (T["label"] == lab) & (T["tally"] == t)  # noqa: E731
                                          & (T["value"] == v)]["calls"].iloc[0])
    assert get("all calls", "all", "calls") == 5 and get("q < 0.05", "all", "calls") == 3
    assert get("all calls", "all", "verdict", "new") == 3 and get("q < 0.05", "all", "verdict", "new") == 1
    assert get("all calls", "all", "integration_only") == 3 and get("q < 0.05", "all", "integration_only") == 2
    assert get("q < 0.05", "all", "independent_support") == 1
    assert get("q < 0.05", "A", "calls") == 2
    assert get("all calls", "all", "integration_only_verdict", "validated") == 1


def test_types_reaching_counts_only_types_at_or_above_the_cutoff():
    S = pd.DataFrame({"a": [0.9, 0.4, np.nan], "b": [0.5, 0.49, 0.8], "c": [np.nan, np.nan, 0.2]})
    assert list(IF.types_reaching(S)) == [2, 0, 1]
    assert list(IF.types_reaching(S, min_conf=0.8)) == [1, 0, 1]


def test_average_precision_ci_beats_chance_and_brackets_the_estimate():
    rng = np.random.default_rng(0)
    y = rng.random(400) < 0.2
    x = rng.random(400) + 0.6 * y
    out = IF.average_precision_ci(x, y, n_boot=50, seed=1)
    assert out["positives"] == int(y.sum()) and out["genes"] == 400
    assert abs(out["chance"] - y.mean()) < 1e-9
    assert out["average_precision"] > out["chance"]
    assert out["lo"] <= out["average_precision"] <= out["hi"]


def test_novelty_layers():
    """The four checks beyond the gene's own ToxoDB annotation, and the layer they put a call in."""
    # orthology: a paralogue or orthologue of the same family already carries the value
    assert IF.orthology_support("complex", "respiratory chain complex IV",
                                [("orthogroup", "respiratory chain complex IV")]).startswith("orthogroup")
    assert IF.orthology_support("compartment", "mitochondrion - membranes",
                                [("ortholopit", "mitochondrion - soluble")])
    assert not IF.orthology_support("compartment", "dense granules", [("ortholopit", "apicoplast")])
    assert IF.orthology_support("compartment", "mitochondrion - membranes", (),
                                [("Plasmodium name", "cytochrome c oxidase subunit 3")])
    # domains: the description names the value, or the domain is shared with known members
    assert IF.domain_support("compartment", "mitochondrion - membranes",
                             [("InterPro", "Cytochrome c oxidase subunit 4")])
    assert IF.domain_support("complex", "26S proteasome", shared_members=3) == \
        "a domain shared with 3 known members"
    assert not IF.domain_support("complex", "26S proteasome", shared_members=1)
    # other databases, and the literature
    assert IF.database_support("pathway", "Oxidative phosphorylation (tgo00190)",
                               [("KEGG", "Oxidative phosphorylation (tgo00190)")])
    assert IF.literature_support("compartment", "dense granules", [("papers", "dense granule")])
    # the layers, in order
    assert IF.novelty_layer("supported")[0] == "annotated in ToxoDB"
    assert IF.novelty_layer("new", orthology="orthogroup: x", domains="d")[0] == "inferable by orthology"
    assert IF.novelty_layer("new", domains="InterPro: x")[0] == "implied by domains"
    assert IF.novelty_layer("new", database="KEGG: x")[0] == "in another database"
    assert IF.novelty_layer("new", literature="papers: x")[0] == "in the literature only"
    assert IF.novelty_layer("new") == ("not found anywhere", "")
    assert set(IF.NOVELTY_LAYERS) >= {"not found anywhere", "inferable by orthology"}
