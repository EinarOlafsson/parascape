"""Computational validation of the paper calls (ledger 137): places, scoring, floors, resources, orthology."""
from __future__ import annotations

import numpy as np
import pandas as pd

from parascape import computational_validation as CV


def test_places_share_one_vocabulary_across_sources_and_species():
    assert CV.same_place("rhoptries 1", "rhoptries")
    assert CV.same_place("nucleus - chromatin", "nucleus 1")              # Toxo niche vs Pf map niche
    assert CV.same_place("PVM", "dense granules")                          # destination counts as origin
    assert CV.same_place("dense granules", "host cell")                    # secreted beyond the parasite
    assert CV.same_place("PM / IMC", "IMC")
    assert CV.same_place("micronemes | apicoplast", "apicoplast")           # a tie offers both
    assert not CV.same_place("mitochondrion - soluble", "apicoplast")
    assert CV.same_place("ribosome_RNP", "ribosome / eIF3") and CV.same_place("apical_secretory", "rhoptries 2")
    assert not CV.same_place("unknown", "unknown") and CV.places(float("nan")) == frozenset()


def test_post_freeze_findings_keep_only_what_the_frozen_release_did_not_hold():
    frozen = pd.DataFrame({"pmid": ["1", "2"], "gene_id": ["a", "b"], "kind": ["localisation"] * 2,
                           "compartment": ["ER", "nucleus"]})
    cur = pd.concat([frozen, pd.DataFrame({"pmid": ["2", "3"], "gene_id": ["c", "d"], "kind": ["localisation"] * 2,
                                           "compartment": ["Golgi", "apicoplast"]})], ignore_index=True)
    new = CV.post_freeze_findings(frozen, cur)
    assert list(new["gene_id"]) == ["c", "d"] and list(new["new_paper"]) == [False, True]


def _calls():
    return pd.DataFrame({"gene_id": ["g1", "g2", "g3", "g4", "h1"],
                         "label": ["hyperLOPIT niche"] * 4 + [CV.HOST_LABEL],
                         "value": ["ER", "nucleus - chromatin", "apicoplast", "micronemes", "host-facing"],
                         "status": ["established", "proposed", "proposed", "proposed", "proposed"],
                         "certainty": [np.nan, 0.95, 0.85, 0.65, 0.9]})


def test_scoring_reads_places_and_host_facing_values():
    truth = pd.DataFrame({"gene_id": ["g1", "g2", "g3", "h1"], "place": ["ER", "nucleolus", "mitochondrion", None],
                          "host_facing": [False, False, False, True], "weight": [1.0, 1.0, 0.5, 1.0]})
    s = CV.score_against(_calls(), truth).set_index("gene_id")
    assert s.loc["g1", "right"] and s.loc["g2", "right"] and not s.loc["g3", "right"] and s.loc["h1", "right"]
    assert "g4" not in s.index                                             # untested genes are not scored
    assert "h1" not in CV.score_against(_calls(), truth, host=False)["gene_id"].tolist()


def test_binned_precision_reports_bins_and_a_shuffled_reference():
    rng = np.random.default_rng(1)
    places = np.array(["ER", "nucleus", "apicoplast", "mitochondrion", "Golgi"])
    truth = rng.choice(places, 300)
    s = pd.DataFrame({"gene_id": [f"g{i}" for i in range(300)], "label": "hyperLOPIT niche", "value": truth,
                      "status": "proposed", "certainty": rng.uniform(0.7, 1.0, 300), "truth": truth,
                      "right": True, "weight": 1.0})
    b = CV.binned_precision(s, shuffles=200).set_index("bin")
    assert b.loc["all proposed", "precision"] == 1.0
    assert 0.1 < b.loc["all proposed", "shuffled"] < 0.35 and b.loc["all proposed", "p_shuffled"] < 0.01


def test_compare_calls_sorts_genes_and_names_the_side_later_data_support():
    ours = pd.DataFrame({"gene_id": ["a", "b", "c"], "value": ["ER", "nucleus", "Golgi"], "status": "proposed",
                         "certainty": 0.9})
    theirs = pd.DataFrame({"gene_id": ["a", "b", "d"], "value": ["ER 2", "cytosol", "ER"]})
    later = pd.DataFrame({"gene_id": ["b"], "place": ["nucleolus"]})
    T, s = CV.compare_calls(ours, theirs, later)
    cat = T.set_index("gene_id")["category"]
    assert cat["a"] == "agree" and cat["b"] == "disagree" and cat["c"] == "ParaScape only" and cat["d"] == "resource only"
    assert T.set_index("gene_id").loc["b", "later_data_support"] == "ParaScape"
    assert s.set_index("status").loc["proposed", "agree"] == 1


def test_pair_concordance_and_neighbour_vote():
    assign = pd.DataFrame({"gene_id": list("abcdef"), "value": ["ER", "ER", "nucleus", "nucleus", "ER", "nucleus"],
                           "status": ["established"] * 4 + ["proposed"] * 2})
    pairs = pd.DataFrame({"a": ["a", "c", "e", "f"], "b": ["b", "d", "a", "c"]})
    c = CV.pair_concordance(pairs, assign, same=CV.same_place, shuffles=50).set_index("kind")
    assert c.loc["both established", "share"] == 1.0 and c.loc["one proposed", "pairs"] == 2
    v = CV.neighbour_vote(pairs, pd.Series({"a": "ER", "b": "ER", "c": "nucleus"})).set_index("gene_id")
    assert v.loc["e", "value"] == "ER" and v.loc["f", "value"] == "nucleus"


def test_orthology_transfer_weights_families_once():
    tg = pd.DataFrame({"gene_id": ["t1", "t2", "t3"], "orthogroup": ["O1", "O2", "O2"]})
    pf = pd.DataFrame({"gene_id": ["p1", "p2"], "orthogroup": ["O1", "O2"]})
    pr = CV.orthology_pairs(tg, pf).set_index("tg")
    assert pr.loc["t1", "one_to_one"] and not pr.loc["t2", "one_to_one"]
    assert pr.loc["t2", "weight"] == CV.CROSS_GENUS_WEIGHT / 2
    truth = pd.DataFrame({"gene_id": ["p1", "p2"], "place": ["apicoplast", "ER 1"], "weight": [1.0, 0.5]})
    t = CV.transfer_places(truth, pr.reset_index(), "pf", "tg").set_index("gene_id")
    assert t.loc["t3", "place"] == "ER 1" and np.isclose(t.loc["t3", "weight"], 0.05)
    assert list(CV.transfer_places(truth, pr.reset_index(), "pf", "tg", one_to_one=True)["gene_id"]) == ["t1"]


def test_saturation_units_draws_and_auprc():
    cols = {"rna_contrasts": ["GSE1|a", "GSE1|b", "GSE2|a"], "MS abundance:protein_abundance": ["x", "y"],
            "sequence / structure:sequence": ["len"]}
    u = CV.study_units(cols, {"x": "ds1", "y": "ds2"})
    assert set(u["study"]) == {"RNA-seq:GSE1", "RNA-seq:GSE2", "ds1", "ds2"}       # the fixed block is not a unit
    assert CV.draw_studies(u, 0.5, 0) == CV.draw_studies(u, 0.5, 0) and len(CV.draw_studies(u, 0.5, 0)) == 2
    assert CV.draw_studies(u, 0.0, 0) == set()
    blocks = {k: np.arange(10 * len(v), dtype=float).reshape(10, len(v)) for k, v in cols.items()}
    sub = CV.subsample_blocks(blocks, u, {"RNA-seq:GSE2"})
    assert sub["rna_contrasts"].shape[1] == 1 and "MS abundance:protein_abundance" not in sub
    assert sub["sequence / structure:sequence"].shape[1] == 1
    P = np.array([[0.9, 0.1], [0.8, 0.2], [0.2, 0.8], [0.1, 0.9], [0.3, 0.7], [0.7, 0.3]])
    y = np.array(["A", "A", "B", "B", "B", "A"])
    r = CV.heldout_auprc(P, y, ["A", "B"], "categorical")
    assert r["auprc"] == 1.0 and np.isclose(r["chance"], 0.5) and r["classes_scored"] == 2
