import json
import math
import os

import numpy as np
import pandas as pd
import pytest

from parascape import cofold_screen as CS


def _seqs(spec):
    """spec: {gene_id: (length, plddt)} -> the sequence table the module expects."""
    rows = [{"gene_id": g, "sequence": "A" * L, "length": L, "plddt": [float(p)] * L}
            for g, (L, p) in spec.items()]
    return CS.sequence_table(pd.DataFrame(rows))


ANCHORS = {"ATP synthase": ["anchorATP"], "complex IV": ["anchorIV"]}


def test_job_name_is_order_independent_so_a_pair_is_never_folded_twice():
    assert CS.job_name("b", "a") == CS.job_name("a", "b")
    assert CS.chain_name("TGME49_1") == "cf_TGME49_1"


def test_sequence_table_drops_genes_without_a_sequence_and_means_the_plddt():
    F = pd.DataFrame([{"gene_id": "g1", "sequence": "MKV", "length": 3, "plddt": [10.0, 20.0, 60.0]},
                      {"gene_id": "g2", "sequence": None, "length": np.nan, "plddt": None}])
    S = CS.sequence_table(F)
    assert list(S.index) == ["g1"]
    assert S.at["g1", "plddt"] == pytest.approx(30.0)
    assert np.isnan(CS.mean_plddt(None)) and np.isnan(CS.mean_plddt(float("nan")))


def test_predicted_pairs_skip_unplaced_genes_and_pair_with_the_assigned_anchor():
    S = _seqs({"added1": (100, 50), "added2": (120, 50), "anchorATP": (500, 60), "anchorIV": (300, 60)})
    P = pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.03, "verdict": "new"},
                      {"gene_id": "added2", "part": "", "confidence": np.nan, "margin": np.nan, "verdict": "new"},
                      {"gene_id": "added2", "part": "complex IV", "confidence": 0.5, "margin": 0.01, "verdict": "likely wrong"}])
    Q = CS.predicted_pairs(P, S, anchors=ANCHORS)
    assert len(Q) == 2
    assert set(Q["job"]) == {CS.job_name("added1", "anchorATP"), CS.job_name("added2", "anchorIV")}
    assert Q["tokens"].tolist() == [600, 420]
    # an unplaced row contributes nothing: there is nothing to fold it against
    assert not (Q["complex"] == "").any()


def test_predicted_pairs_ignore_a_complex_with_no_anchor():
    S = _seqs({"added1": (100, 50), "anchorATP": (500, 60)})
    P = pd.DataFrame([{"gene_id": "added1", "part": "complex I", "confidence": 0.9, "margin": 0.1, "verdict": "new"}])
    assert len(CS.predicted_pairs(P, S, anchors=ANCHORS)) == 0


def test_compartment_decoys_hold_the_added_gene_and_match_the_partner_on_length_and_disorder():
    S = _seqs({"added1": (100, 50), "anchorATP": (500, 60),
               "good": (520, 62), "wrong_length": (90, 60), "wrong_plddt": (500, 10)})
    P = CS.predicted_pairs(
        pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"}]),
        S, anchors=ANCHORS)
    pool = S.loc[["good", "wrong_length", "wrong_plddt"]]
    D = CS.compartment_decoys(P, pool, S, per_pair=1, seed=0)
    assert len(D) == 1
    r = D.iloc[0]
    assert {r["gene_a"], r["gene_b"]} == {"added1", "good"}      # only "good" matches both tolerances
    assert r["role"] == "decoy-compartment" and bool(r["matched_exactly"]) and r["matched_to"] == "anchorATP"


def test_compartment_decoys_fall_back_to_nearest_length_and_say_so():
    S = _seqs({"added1": (100, 50), "anchorATP": (500, 60), "only": (480, 10)})
    P = CS.predicted_pairs(
        pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"}]),
        S, anchors=ANCHORS)
    D = CS.compartment_decoys(P, S.loc[["only"]], S, per_pair=1, seed=0)
    assert len(D) == 1 and not bool(D.iloc[0]["matched_exactly"])
    assert "no exact match" in D.iloc[0]["note"]


def test_wrong_complex_decoys_use_an_anchor_of_another_complex():
    S = _seqs({"added1": (100, 50), "anchorATP": (500, 60), "anchorIV": (300, 60)})
    P = CS.predicted_pairs(
        pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"}]),
        S, anchors=ANCHORS)
    W = CS.wrong_complex_decoys(P, S, anchors=ANCHORS, per_pair=1, seed=0)
    assert len(W) == 1
    assert {W.iloc[0]["gene_a"], W.iloc[0]["gene_b"]} == {"added1", "anchorIV"}


def test_build_queue_has_every_role_once_per_pair_and_keeps_predicted_over_decoy():
    S = _seqs({"added1": (100, 50), "anchorATP": (500, 60), "anchorIV": (300, 60),
               "gly1": (505, 58), "gly2": (300, 61), "p1": (200, 70), "p2": (210, 70)})
    P = pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"}])
    members = pd.DataFrame([{"gene_id": "gly1", "pathway": "glycolysis", "status": "known"},
                            {"gene_id": "gly2", "pathway": "glycolysis", "status": "known"},
                            {"gene_id": "anchorATP", "pathway": "ETC / OXPHOS", "status": "known"}])
    controls = [("p1", "p2", "ATP synthase", "a solved contact")]
    pos = CS.positive_pairs(S, controls)
    pool = CS.decoy_pool(members, S)
    assert set(pool.index) == {"gly1", "gly2"}          # the ETC member is not a decoy partner
    Q = pd.concat([CS.predicted_pairs(P, S, anchors=ANCHORS), pos,
                   CS.compartment_decoys(CS.predicted_pairs(P, S, anchors=ANCHORS), pool, S, seed=0),
                   CS.wrong_complex_decoys(CS.predicted_pairs(P, S, anchors=ANCHORS), S, anchors=ANCHORS, seed=0)],
                  ignore_index=True)
    assert not Q["job"].duplicated().any()
    assert set(Q["role"]) == set(CS.ROLES)


def test_build_queue_end_to_end_deduplicates_and_covers_the_chain_list():
    S = _seqs({"a1": (100, 50), "a2": (140, 45), "TGME49_204400": (577, 33), "TGME49_226590": (299, 29),
               "gly1": (560, 35), "gly2": (300, 30)})
    P = pd.DataFrame([{"gene_id": "a1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"},
                      {"gene_id": "a2", "part": "complex IV", "confidence": 0.6, "margin": 0.0, "verdict": "likely wrong"}])
    members = pd.DataFrame([{"gene_id": "gly1", "pathway": "glycolysis", "status": "known"},
                            {"gene_id": "gly2", "pathway": "apicoplast MEP", "status": "known"}])
    Q = CS.build_queue(P, members, S)
    assert not Q["job"].duplicated().any()
    assert set(Q["role"]) >= {"predicted", "decoy-compartment", "decoy-wrong-complex"}
    chains = CS.chains_needed(Q)
    assert set(chains) <= set(S.index)
    assert chains == sorted(chains, key=lambda g: -S.at[g, "length"])   # longest first
    # every gene in the queue appears in the chain list exactly once
    inq = set(Q["gene_a"]) | set(Q["gene_b"])
    assert set(chains) == inq and len(chains) == len(inq)


def test_pair_input_refuses_a_chain_without_an_msa():
    rec = {"sequence": "AAA", "modifications": [], "unpairedMsa": ">q\nAAA\n", "pairedMsa": "", "templates": []}
    out = CS.pair_input("j", rec, rec, seeds=2)
    assert [s["protein"]["id"] for s in out["sequences"]] == ["A", "B"]
    assert out["modelSeeds"] == [1, 2] and out["dialect"] == "alphafold3"
    with pytest.raises(ValueError):
        CS.pair_input("j", rec, {"sequence": "AAA"})


def test_chain_input_is_a_plain_single_chain_job():
    j = CS.chain_input("g1", "MKV")
    assert j["name"] == "cf_g1" and j["sequences"][0]["protein"]["sequence"] == "MKV"
    assert "unpairedMsa" not in j["sequences"][0]["protein"]


def test_pending_and_chain_record_read_the_output_folder(tmp_path):
    Q = pd.DataFrame([{"job": "cf_a__b", "gene_a": "a", "gene_b": "b", "len_a": 1, "len_b": 1, "tokens": 2},
                      {"job": "cf_c__d", "gene_a": "c", "gene_b": "d", "len_a": 1, "len_b": 1, "tokens": 2}])
    root = str(tmp_path)
    assert len(CS.pending(Q, root)) == 2
    os.makedirs(f"{root}/cf_a__b")
    open(f"{root}/cf_a__b/cf_a__b_model.cif", "w").close()
    assert list(CS.pending(Q, root)["job"]) == ["cf_c__d"]
    assert CS.model_path("cf_a__b", root) is not None and CS.model_path("cf_c__d", root) is None
    # a chain's MSA record is what "its data pipeline has run" means
    assert CS.chain_record("g1", root) is None
    os.makedirs(f"{root}/cf_g1")
    with open(f"{root}/cf_g1/cf_g1_data.json", "w") as fh:
        json.dump({"sequences": [{"protein": {"sequence": "AA", "unpairedMsa": ">q\nAA\n"}}]}, fh)
    assert CS.chain_record("g1", root)["unpairedMsa"] == ">q\nAA\n"


def test_done_marker_and_digest_are_stable(tmp_path):
    p = CS.done_marker(str(tmp_path), "step", {"n": 1})
    assert json.load(open(p))["n"] == 1
    S = _seqs({"a": (3, 50), "b": (3, 50)})
    assert CS.sequence_digest(S, ["a", "b"]) == CS.sequence_digest(S, ["b", "a"])
    assert CS.sequence_digest(S, ["a"]) != CS.sequence_digest(S, ["a", "b"])


# ---------------------------------------------------------------------------- scoring maths
def test_published_score_formulas_match_their_papers_at_known_points():
    # pDockQ at its own inflection: x = 152.611 -> 0.724/2 + 0.018
    assert CS.pdockq(152.611 / math.log(10), 10) == pytest.approx(0.724 / 2 + 0.018, abs=1e-6)
    assert CS.pdockq(70.0, 0) == 0.0
    # pDockQ2 at its inflection: x = 84.733, reached with PAE 0 (norm = 1)
    assert CS.pdockq2(84.733, [0.0, 0.0]) == pytest.approx(1.31 / 2 + 0.005, abs=1e-6)
    assert CS.pdockq2(90.0, []) == 0.0
    # both rise with a better interface
    assert CS.pdockq(80, 100) > CS.pdockq(40, 100) and CS.pdockq2(80, [2.0]) > CS.pdockq2(80, [30.0])


def _scored(rows):
    return pd.DataFrame(rows)


def test_passes_uses_the_published_cutoff_and_the_pae_filter():
    S = _scored([{"role": "predicted", "pdockq2": 0.4, "interface_pae": 5.0, "iptm": 0.9},
                 {"role": "predicted", "pdockq2": 0.4, "interface_pae": 25.0, "iptm": 0.9},
                 {"role": "predicted", "pdockq2": 0.1, "interface_pae": 5.0, "iptm": 0.9}])
    assert CS.passes(S).tolist() == [True, False, False]
    assert CS.passes(S, require_pae=False).tolist() == [True, True, False]
    assert CS.THRESHOLDS["pdockq2_acceptable"][0] == 0.23
    assert all(isinstance(v[1], str) and v[1] for v in CS.THRESHOLDS.values())   # every cutoff cites a source


def test_empirical_fdr_is_zero_with_clean_decoys_and_one_when_decoys_match_the_calls():
    clean = _scored([{"role": "predicted", "pdockq2": 0.9, "interface_pae": 3.0, "iptm": 0.9} for _ in range(4)]
                    + [{"role": "decoy-compartment", "pdockq2": 0.01, "interface_pae": 30.0, "iptm": 0.1} for _ in range(8)])
    T = CS.empirical_fdr(clean, cutoffs=[0.23])
    assert T.loc[0, "calls"] == 4 and T.loc[0, "decoys_passing"] == 0 and T.loc[0, "fdr"] == 0.0
    same = _scored([{"role": "predicted", "pdockq2": 0.5, "interface_pae": 3.0, "iptm": 0.9} for _ in range(4)]
                   + [{"role": "decoy-compartment", "pdockq2": 0.5, "interface_pae": 3.0, "iptm": 0.9} for _ in range(4)])
    T2 = CS.empirical_fdr(same, cutoffs=[0.23])
    assert T2.loc[0, "fdr"] == pytest.approx(1.0)      # every call is explained by the null


def test_empirical_fdr_q_never_rises_as_the_cutoff_tightens():
    rng = np.random.default_rng(0)
    rows = [{"role": "predicted", "pdockq2": float(v), "interface_pae": 4.0, "iptm": 0.9}
            for v in rng.uniform(0, 1, 40)]
    rows += [{"role": "decoy-wrong-complex", "pdockq2": float(v), "interface_pae": 4.0, "iptm": 0.9}
             for v in rng.uniform(0, 0.6, 40)]
    T = CS.empirical_fdr(_scored(rows))
    q = T.sort_values("cutoff", ascending=False)["q"].to_numpy()
    assert np.all(np.diff(q) >= -1e-12) or np.all(np.diff(q[::-1]) <= 1e-12)
    assert T["decoy_rate"].between(0, 1).all()


def test_sensitivity_reports_the_positive_control_recovery():
    S = _scored([{"role": "positive", "pdockq2": 0.9, "interface_pae": 3.0, "iptm": 0.9},
                 {"role": "positive", "pdockq2": 0.05, "interface_pae": 3.0, "iptm": 0.3}])
    assert CS.sensitivity(S) == {"positives": 2, "recovered": 1, "recovery": 0.5}
    assert np.isnan(CS.sensitivity(_scored([{"role": "predicted", "pdockq2": 1.0,
                                             "interface_pae": 1.0, "iptm": 1.0}]))["recovery"])


def test_verdict_has_three_outcomes_and_never_rounds_a_bad_pae_up_to_docking():
    S = _scored([{"role": "predicted", "pdockq2": 0.6, "interface_pae": 3.0, "iptm": 0.9},
                 {"role": "predicted", "pdockq2": 0.6, "interface_pae": 40.0, "iptm": 0.9},
                 {"role": "predicted", "pdockq2": 0.02, "interface_pae": 40.0, "iptm": 0.2}])
    v = CS.verdict(S)["verdict_cofold"].tolist()
    assert v == ["docks", "ambiguous", "does not dock"]


def test_summary_reports_every_role_side_by_side():
    S = _scored([{"role": "predicted", "pdockq2": 0.6, "interface_pae": 3.0, "iptm": 0.9},
                 {"role": "decoy-compartment", "pdockq2": 0.02, "interface_pae": 40.0, "iptm": 0.2},
                 {"role": "positive", "pdockq2": 0.8, "interface_pae": 2.0, "iptm": 0.95}])
    T = CS.summary(S)
    assert set(T["role"]) == {"predicted", "decoy-compartment", "positive"}
    assert T.set_index("role").at["predicted", "docks"] == 1
    assert T.set_index("role").at["decoy-compartment", "passing"] == 0


def test_cost_estimate_counts_chains_once_and_folds_by_token_count():
    Q = pd.DataFrame([{"job": "j1", "gene_a": "a", "gene_b": "b", "len_a": 500, "len_b": 500, "tokens": 1000},
                      {"job": "j2", "gene_a": "a", "gene_b": "c", "len_a": 500, "len_b": 500, "tokens": 1000}])
    C = cost = CS.cost_estimate(Q, msa_minutes=60.0, fold_minutes_per_1000_tokens=6.0)
    assert C.set_index("stage").at["MSA (CPU)", "units"] == 3        # three chains, not four
    assert C.set_index("stage").at["fold (GPU)", "hours"] == pytest.approx(12 / 60)
    assert C.set_index("stage").at["total", "hours"] == pytest.approx(3.0 + 12 / 60)
    # work already finished is not charged again
    C2 = CS.cost_estimate(Q, 60.0, 6.0, chains_done=3, pairs_done=2)
    assert C2.set_index("stage").at["total", "hours"] == 0.0


def test_score_model_returns_none_when_the_output_is_incomplete(tmp_path):
    assert CS.score_model("missing", str(tmp_path)) is None


def test_score_model_reads_a_two_chain_model_and_scores_a_real_contact(tmp_path):
    job = "cf_x__y"
    d = tmp_path / job
    d.mkdir()
    # two residues per chain, chains 4 A apart: every cross pair is a contact
    lines = ["data_x", "loop_", "_atom_site.group_PDB", "_atom_site.type_symbol",
             "_atom_site.label_asym_id", "_atom_site.label_seq_id", "_atom_site.Cartn_x",
             "_atom_site.Cartn_y", "_atom_site.Cartn_z", "_atom_site.B_iso_or_equiv"]
    for i, (ch, x) in enumerate([("A", 0.0), ("A", 1.0), ("B", 4.0), ("B", 5.0)]):
        lines.append(f"ATOM C {ch} {i % 2 + 1} {x} 0.0 0.0 90.0")
    (d / f"{job}_model.cif").write_text("\n".join(lines) + "\n")
    pae = [[1.0] * 4 for _ in range(4)]
    (d / f"{job}_confidences.json").write_text(json.dumps(
        {"pae": pae, "token_chain_ids": ["A", "A", "B", "B"], "token_res_ids": [1, 2, 1, 2]}))
    (d / f"{job}_summary_confidences.json").write_text(json.dumps(
        {"iptm": 0.91, "ptm": 0.88, "ranking_score": 0.9, "has_clash": False,
         "chain_pair_pae_min": [[0.5, 1.0], [1.2, 0.5]]}))
    s = CS.score_model(job, str(tmp_path))
    assert s["n_contacts"] == 4 and s["interface_plddt"] == 90.0
    assert s["interface_pae"] == 1.0 and s["lia"] == 4 and s["lis"] > 0
    assert s["pdockq"] == pytest.approx(CS.pdockq(90.0, 4), abs=1e-3)
    assert s["pdockq2"] == pytest.approx(CS.pdockq2(90.0, [1.0] * 8), abs=1e-3)
    assert s["iptm"] == 0.91 and s["clash"] is False
    # and the queue join only returns pairs that finished
    Q = pd.DataFrame([{"job": job, "role": "predicted"}, {"job": "cf_absent", "role": "predicted"}])
    assert list(CS.score_queue(Q, str(tmp_path))["job"]) == [job]


def test_score_model_reports_zero_for_a_pair_that_does_not_touch(tmp_path):
    job = "cf_far"
    d = tmp_path / job
    d.mkdir()
    lines = ["data_x", "loop_", "_atom_site.group_PDB", "_atom_site.type_symbol",
             "_atom_site.label_asym_id", "_atom_site.label_seq_id", "_atom_site.Cartn_x",
             "_atom_site.Cartn_y", "_atom_site.Cartn_z", "_atom_site.B_iso_or_equiv"]
    for i, (ch, x) in enumerate([("A", 0.0), ("B", 200.0)]):
        lines.append(f"ATOM C {ch} 1 {x} 0.0 0.0 40.0")
    (d / f"{job}_model.cif").write_text("\n".join(lines) + "\n")
    (d / f"{job}_confidences.json").write_text(json.dumps(
        {"pae": [[1.0, 30.0], [30.0, 1.0]], "token_chain_ids": ["A", "B"], "token_res_ids": [1, 1]}))
    (d / f"{job}_summary_confidences.json").write_text(json.dumps(
        {"iptm": 0.1, "ptm": 0.4, "ranking_score": 0.2, "has_clash": False,
         "chain_pair_pae_min": [[0.5, 29.0], [29.0, 0.5]]}))
    s = CS.score_model(job, str(tmp_path))
    assert s["n_contacts"] == 0 and s["pdockq"] == 0.0 and s["pdockq2"] == 0.0
    assert s["interface_pae"] == 29.0 and s["lia"] == 0        # absence is visible, not missing


def test_real_anchors_and_controls_are_internally_consistent():
    anchor_ids = {a for aa in CS.COMPLEX_ANCHORS.values() for a in aa}
    for a, b, part, note in CS.POSITIVE_CONTROLS:
        assert part in CS.COMPLEX_ANCHORS and a != b and note
        assert a.startswith("TGME49_") and b.startswith("TGME49_")
    # each complex's anchor is one of its own positive controls, so the anchor is itself tested
    for part, aa in CS.COMPLEX_ANCHORS.items():
        pairs = [(a, b) for a, b, p, _ in CS.POSITIVE_CONTROLS if p == part]
        assert any(x in aa or y in aa for x, y in pairs), part
    assert "ETC / OXPHOS" not in CS.NON_MITOCHONDRIAL_PATHWAYS
    assert anchor_ids.isdisjoint(set(CS.NON_MITOCHONDRIAL_PATHWAYS))
