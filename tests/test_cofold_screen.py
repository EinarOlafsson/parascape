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


def _e(*names):
    """Entity names of whole-chain genes, which is how the entity table keys them."""
    return [f"cf_{n}" for n in names]


def _ents(spec, topology=None):
    """The entity table: what is actually folded. With no topology every gene folds whole."""
    return CS.entity_table(_seqs(spec), topology or {})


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
    S = _ents({"added1": (100, 50), "added2": (120, 50), "anchorATP": (500, 60), "anchorIV": (300, 60)})
    P = pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.03, "verdict": "new"},
                      {"gene_id": "added2", "part": "", "confidence": np.nan, "margin": np.nan, "verdict": "new"},
                      {"gene_id": "added2", "part": "complex IV", "confidence": 0.5, "margin": 0.01, "verdict": "likely wrong"}])
    Q = CS.predicted_pairs(P, S, anchors=ANCHORS)
    assert len(Q) == 2
    assert set(Q["job"]) == {CS.job_name("added1", "anchorATP"), CS.job_name("added2", "anchorIV")}
    assert set(Q["gene_a"]) == {"added1", "added2"} and set(Q["part_a"]) == {"whole chain"}
    assert Q["tokens"].tolist() == [600, 420]
    # an unplaced row contributes nothing: there is nothing to fold it against
    assert not (Q["complex"] == "").any()


def test_predicted_pairs_ignore_a_complex_with_no_anchor():
    S = _ents({"added1": (100, 50), "anchorATP": (500, 60)})
    P = pd.DataFrame([{"gene_id": "added1", "part": "complex I", "confidence": 0.9, "margin": 0.1, "verdict": "new"}])
    assert len(CS.predicted_pairs(P, S, anchors=ANCHORS)) == 0


def test_compartment_decoys_hold_the_added_gene_and_match_the_partner_on_length_and_disorder():
    S = _ents({"added1": (100, 50), "anchorATP": (500, 60),
               "good": (520, 62), "wrong_length": (90, 60), "wrong_plddt": (500, 10)})
    P = CS.predicted_pairs(
        pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"}]),
        S, anchors=ANCHORS)
    pool = S.loc[_e("good", "wrong_length", "wrong_plddt")]
    D = CS.compartment_decoys(P, pool, S, per_pair=1, seed=0)
    assert len(D) == 1
    r = D.iloc[0]
    assert {r["gene_a"], r["gene_b"]} == {"added1", "good"}      # only "good" matches both tolerances
    assert r["role"] == "decoy-compartment" and bool(r["matched_exactly"])
    assert r["matched_to"] == "cf_anchorATP"


def test_compartment_decoys_fall_back_to_nearest_length_and_say_so():
    S = _ents({"added1": (100, 50), "anchorATP": (500, 60), "only": (480, 10)})
    P = CS.predicted_pairs(
        pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"}]),
        S, anchors=ANCHORS)
    D = CS.compartment_decoys(P, S.loc[_e("only")], S, per_pair=1, seed=0)
    assert len(D) == 1 and not bool(D.iloc[0]["matched_exactly"])
    assert "no exact match" in D.iloc[0]["note"]


def test_wrong_complex_decoys_use_an_anchor_of_another_complex():
    S = _ents({"added1": (100, 50), "anchorATP": (500, 60), "anchorIV": (300, 60)})
    P = CS.predicted_pairs(
        pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"}]),
        S, anchors=ANCHORS)
    W = CS.wrong_complex_decoys(P, S, anchors=ANCHORS, per_pair=1, seed=0)
    assert len(W) == 1
    assert {W.iloc[0]["gene_a"], W.iloc[0]["gene_b"]} == {"added1", "anchorIV"}


def test_build_queue_has_every_role_once_per_pair_and_keeps_predicted_over_decoy():
    S = _ents({"added1": (100, 50), "anchorATP": (500, 60), "anchorIV": (300, 60),
               "gly1": (505, 58), "gly2": (300, 61), "p1": (200, 70), "p2": (210, 70)})
    P = pd.DataFrame([{"gene_id": "added1", "part": "ATP synthase", "confidence": 0.7, "margin": 0.0, "verdict": "new"}])
    members = pd.DataFrame([{"gene_id": "gly1", "pathway": "glycolysis", "status": "known"},
                            {"gene_id": "gly2", "pathway": "glycolysis", "status": "known"},
                            {"gene_id": "anchorATP", "pathway": "ETC / OXPHOS", "status": "known"}])
    controls = [("p1", "p2", "ATP synthase", "a solved contact")]
    pos = CS.positive_pairs(S, controls)
    pool = CS.decoy_pool(members, S)
    assert set(pool.index) == set(_e("gly1", "gly2"))   # the ETC member is not a decoy partner
    Q = pd.concat([CS.predicted_pairs(P, S, anchors=ANCHORS), pos,
                   CS.compartment_decoys(CS.predicted_pairs(P, S, anchors=ANCHORS), pool, S, seed=0),
                   CS.wrong_complex_decoys(CS.predicted_pairs(P, S, anchors=ANCHORS), S, anchors=ANCHORS, seed=0)],
                  ignore_index=True)
    assert not Q["job"].duplicated().any()
    assert set(Q["role"]) == set(CS.ROLES)


def test_build_queue_end_to_end_deduplicates_and_covers_the_chain_list():
    S = _ents({"a1": (100, 50), "a2": (140, 45), "TGME49_204400": (577, 33), "TGME49_226590": (299, 29),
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
    inq = set(Q["entity_a"]) | set(Q["entity_b"])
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
    S = _ents({"a": (3, 50), "b": (3, 50)})
    assert CS.sequence_digest(S, _e("a", "b")) == CS.sequence_digest(S, _e("b", "a"))
    assert CS.sequence_digest(S, _e("a")) != CS.sequence_digest(S, _e("a", "b"))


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


# ------------------------------------------------------------------- the paper's one FDR table
def test_audit_row_matches_the_fdr_table_columns_and_reports_one_row_per_decoy_arm():
    from parascape import fdr_audit as FA
    rows = ([{"role": "predicted", "pdockq2": 0.6, "interface_pae": 3.0, "iptm": 0.9}] * 8
            + [{"role": "decoy-compartment", "pdockq2": 0.02, "interface_pae": 30.0, "iptm": 0.1}] * 8
            + [{"role": "decoy-wrong-complex", "pdockq2": 0.02, "interface_pae": 30.0, "iptm": 0.1}] * 8)
    T = CS.audit_row(pd.DataFrame(rows))
    assert list(T.columns) == list(FA.AUDIT_COLUMNS)
    assert list(T["result"].str.contains("decoy")) == [True, True, True]
    assert set(T["kind"]) == {"decoy"} and set(T["family"]) == {"co-folded complex members"}
    # 8 decoys per arm is below the audit module's floor, so an arm is a bound, not a rate
    assert T.loc[0, "cases"] == 8 and T.loc[0, "status"] == "cannot be estimated"
    assert T.loc[2, "cases"] == 16            # both arms pooled, still below the floor
    assert (T["errors"] == 0).all() and (T["fdr"] == 0).all() and (T["fdr_hi"] > 0).all()
    assert "pi0 held at 1" in T.loc[0, "note"]


def test_audit_row_states_a_rate_once_there_are_enough_decoys_that_fail():
    """The status is the audit module's rule, not a number this screen talks itself into.

    A 25 % decoy pass rate needs about a hundred decoys before its Wilson interval is narrow
    enough to count as an estimate; at forty it is 14-40 % and the audit module calls it
    unestimable. That is the honest answer, and it is why the pilot's sixteen decoys give a bound.
    """
    from parascape import fdr_audit as FA
    rows = ([{"role": "predicted", "pdockq2": 0.6, "interface_pae": 3.0, "iptm": 0.9}] * 30
            + [{"role": "decoy-compartment", "pdockq2": 0.6, "interface_pae": 3.0, "iptm": 0.9}] * 25
            + [{"role": "decoy-compartment", "pdockq2": 0.01, "interface_pae": 30.0, "iptm": 0.1}] * 75)
    T = CS.audit_row(pd.DataFrame(rows), decoy_roles=("decoy-compartment",))
    r = T[T["result"].str.contains("decoy-compartment")].iloc[0]
    assert r["cases"] == 100 and r["errors"] == 25
    # forty decoys at the same rate would NOT clear the module's interval-width rule
    thin = ([{"role": "predicted", "pdockq2": 0.6, "interface_pae": 3.0, "iptm": 0.9}] * 30
            + [{"role": "decoy-compartment", "pdockq2": 0.6, "interface_pae": 3.0, "iptm": 0.9}] * 10
            + [{"role": "decoy-compartment", "pdockq2": 0.01, "interface_pae": 30.0, "iptm": 0.1}] * 30)
    assert CS.audit_row(pd.DataFrame(thin), decoy_roles=("decoy-compartment",)).loc[0, "status"] \
        == "cannot be estimated"
    assert r["fdr"] == pytest.approx(0.25, abs=1e-9)          # the decoy pass rate is the FDR
    assert r["fdr_lo"] < r["fdr"] < r["fdr_hi"] and r["status"] == "estimated"
    # and it agrees with the standalone estimator at the same cutoff
    F = CS.empirical_fdr(pd.DataFrame(rows), cutoffs=[CS.THRESHOLDS["pdockq2_acceptable"][0]],
                         decoy_roles=("decoy-compartment",))
    assert F.loc[0, "fdr"] == pytest.approx(r["fdr"], abs=1e-9)
    assert list(T.columns) == list(FA.AUDIT_COLUMNS)


# ---------------------------------------------- trimming: what of a protein is actually folded
def test_parse_deeptmhmm_reads_the_gff3_it_really_writes(tmp_path):
    """DeepTMHMM writes `id \\t region \\t start \\t end` with four trailing empty fields, '#'
    comments and '//' separators, 1-based inclusive, and names a barrel strand 'Beta sheet'."""
    p = tmp_path / "TMRs.gff3"
    p.write_text("##gff-version 3\n"
                 "# g1 Length: 100\n# g1 Number of predicted TMRs: 2\n"
                 "g1\tsignal\t1\t20\t\t\t\t\n"
                 "g1\toutside\t21\t40\t\t\t\t\n"
                 "g1\tTMhelix\t41\t60\t\t\t\t\n"
                 "g1\tinside\t61\t80\t\t\t\t\n"
                 "g1\tTMhelix\t81\t95\t\t\t\t\n"
                 "g1\toutside\t96\t100\t\t\t\t\n"
                 "//\n"
                 "# g2 Length: 50\n"
                 "g2\tBeta sheet\t10\t20\t\t\t\t\n"
                 "g2\tinside\t21\t50\t\t\t\t\n")
    t = CS.parse_deeptmhmm(str(p))
    assert t["g1"] == {"type": "SP+TM", "signal": (1, 20), "tm": [(41, 60), (81, 95)]}
    assert t["g2"]["tm"] == [(10, 20)] and t["g2"]["signal"] is None and t["g2"]["type"] == "TM"
    # the inside/outside regions are never taken as blocked, they ARE the soluble stretches
    assert all(r[0] >= 1 for r in t["g1"]["tm"])


def test_soluble_parts_splits_a_chain_at_a_middle_transmembrane_segment():
    # 300 residues, one TM in the middle: an N-terminal and a C-terminal entity, as Einar asked
    assert CS.soluble_parts(300, None, [(140, 160)]) == [(1, 139), (161, 300)]
    # the signal peptide goes with everything before its end, not only its own span
    assert CS.soluble_parts(300, (1, 25), [(140, 160)]) == [(26, 139), (161, 300)]
    # a short stub between two TM segments is dropped: too short for an interface, and sticky
    assert CS.soluble_parts(300, None, [(100, 120), (131, 150)]) == [(1, 99), (151, 300)]
    # a C-terminal anchor leaves only the N-terminal part
    assert CS.soluble_parts(400, None, [(370, 390)]) == [(1, 369)]
    # nothing survives a chain that is almost all membrane
    assert CS.soluble_parts(60, None, [(5, 25), (30, 55)]) == []
    # a soluble chain is one whole entity
    assert CS.soluble_parts(200, None, []) == [(1, 200)]


def test_entity_table_folds_whole_soluble_chains_and_splits_transmembrane_ones():
    S = _seqs({"sol": (200, 80), "split": (300, 70), "anchored": (400, 60)})
    topo = {"sol": {"type": "GLOB", "signal": None, "tm": []},
            "split": {"type": "TM", "signal": None, "tm": [(140, 160)]},
            "anchored": {"type": "TM", "signal": (1, 22), "tm": [(370, 390)]}}
    E = CS.entity_table(S, topo)
    assert list(E.index) == ["cf_sol", "cf_split_1_139", "cf_split_161_300", "cf_anchored_23_369"]
    assert E.at["cf_sol", "part"] == "whole chain"
    assert E.at["cf_split_1_139", "part"] == "N-terminal part"
    assert E.at["cf_split_161_300", "part"] == "C-terminal part"
    assert E.at["cf_split_1_139", "length"] == 139 and E.at["cf_split_161_300", "length"] == 140
    # the folded sequence really is the substring, so the coordinates are reversible
    assert E.at["cf_anchored_23_369", "sequence"] == "A" * 347
    assert E.at["cf_anchored_23_369", "signal_peptide"] == "1-22"
    assert E.at["cf_split_1_139", "tm_segments"] == "140-160"
    # one gene, two entities, and both know they came from it
    assert CS.entities_of(E, "split") == ["cf_split_1_139", "cf_split_161_300"]
    assert set(E["gene_id"]) == {"sol", "split", "anchored"}
    # and every entity records that no targeting peptide was removed, because none was predicted
    assert all(CS.TARGETING_PEPTIDE_STATUS == v for v in E["targeting_peptide"])


def test_entity_plddt_is_the_mean_over_the_residues_that_part_contains():
    rows = [{"gene_id": "g", "sequence": "A" * 100, "length": 100,
             "plddt": [10.0] * 40 + [50.0] * 20 + [90.0] * 40}]
    S = CS.sequence_table(pd.DataFrame(rows))
    E = CS.entity_table(S, {"g": {"type": "TM", "signal": None, "tm": [(41, 60)]}})
    assert E.at["cf_g_1_40", "plddt"] == pytest.approx(10.0)
    assert E.at["cf_g_61_100", "plddt"] == pytest.approx(90.0)
    # the precursor mean is 50, which describes neither part
    assert S.at["g", "plddt"] == pytest.approx(50.0)


def test_entity_table_flags_the_edge_cases_instead_of_guessing():
    S = _seqs({"mostly_tm": (60, 60), "many": (600, 60), "nosol": (50, 60), "untyped": (100, 60)})
    topo = {"mostly_tm": {"type": "TM", "signal": None, "tm": [(5, 25), (30, 55)]},
            "many": {"type": "TM", "signal": None,
                     "tm": [(80, 100), (190, 210), (300, 320), (420, 440)]},
            "nosol": {"type": "SP", "signal": (1, 45), "tm": []}}
    E = CS.entity_table(S, topo)
    T = CS.trimming_table(E)
    # a chain that is mostly membrane leaves nothing and says both things
    assert "mostly_tm" not in set(E["gene_id"])
    # four TM segments give five stretches; only the two largest are folded, and it is flagged
    many = T[T["gene_id"] == "many"]
    assert len(many) == 2 and many["parts_found"].iloc[0] == 5
    assert "only the 2 largest are folded" in many["flags"].iloc[0]
    assert many["split"].all()
    # a gene with no topology call is folded whole rather than dropped, and flagged
    un = T[T["gene_id"] == "untyped"]
    assert len(un) == 1 and un["length"].iloc[0] == 100
    assert "no topology call" in un["flags"].iloc[0]
    # nothing is silently invented for the genes that vanished
    assert "nosol" not in set(E["gene_id"])


def test_trimming_table_is_auditable_and_reversible():
    S = _seqs({"split": (300, 70)})
    E = CS.entity_table(S, {"split": {"type": "TM", "signal": None, "tm": [(140, 160)]}})
    T = CS.trimming_table(E)
    for col in ("gene_id", "full_length", "topology", "signal_peptide", "tm_segments", "n_tm",
                "part", "start", "end", "length", "parts_found", "parts_folded",
                "targeting_peptide", "topology_method", "flags", "split"):
        assert col in T.columns, col
    # start/end against full_length is all a reader needs to reconstruct what was folded
    assert (T["end"] <= T["full_length"]).all() and (T["start"] >= 1).all()
    assert T["split"].all() and len(T) == 2


def test_both_decoy_arms_are_trimmed_the_same_way_and_matched_on_trimmed_lengths():
    """The decoy must be matched to what was FOLDED. Matching on precursor lengths would compare a
    trimmed predicted pair against an untrimmed null, which breaks the comparison."""
    S = _seqs({"added": (120, 60), "anchorATP": (500, 60), "anchorIV": (300, 60),
               "gly_precursor_match": (505, 60), "gly_trimmed_match": (900, 60)})
    # the anchor is split by a TM, so its folded part is 250 long, not 500
    topo = {"anchorATP": {"type": "TM", "signal": None, "tm": [(251, 271)]},
            "gly_trimmed_match": {"type": "TM", "signal": None, "tm": [(241, 261)]}}
    E = CS.entity_table(S, topo)
    P = CS.predicted_pairs(
        pd.DataFrame([{"gene_id": "added", "part": "ATP synthase", "confidence": 0.7,
                       "margin": 0.0, "verdict": "new"}]), E, anchors=ANCHORS)
    anchor_ent = [e for e in P["entity_b"]][0]
    assert E.at[anchor_ent, "length"] == 250
    pool = E.loc[[e for e in E.index if E.at[e, "gene_id"].startswith("gly")]]
    D = CS.compartment_decoys(P, pool, E, per_pair=1, seed=0)
    # the 900-residue precursor whose folded part is 240 wins over the 505-residue whole chain
    assert set(D["gene_b"]) == {"gly_trimmed_match"}
    assert E.at[D.iloc[0]["entity_b"], "length"] == 240
    assert bool(D.iloc[0]["matched_exactly"])
    # and no arm carries an untrimmed chain
    W = CS.wrong_complex_decoys(P, E, anchors=ANCHORS, per_pair=1, seed=0)
    for F in (P, D, W):
        for col in ("entity_a", "entity_b"):
            assert all(e in E.index for e in F[col])


def test_a_split_gene_contributes_both_parts_to_the_predicted_arm():
    S = _seqs({"added": (300, 60), "anchorATP": (500, 60)})
    E = CS.entity_table(S, {"added": {"type": "TM", "signal": None, "tm": [(140, 160)]}})
    P = CS.predicted_pairs(
        pd.DataFrame([{"gene_id": "added", "part": "ATP synthase", "confidence": 0.7,
                       "margin": 0.0, "verdict": "likely wrong"}]), E, anchors=ANCHORS)
    assert len(P) == 2 and set(P["part_a"]) == {"N-terminal part", "C-terminal part"}
    assert set(P["gene_a"]) == {"added"} and not P["job"].duplicated().any()


# -------------------------------------- the targeting presequence (TargetP 2.0, non-plant mode)
def test_parse_targetp_reads_the_summary_the_package_itself_ships(tmp_path):
    """The three example rows are copied verbatim from TargetP 2.0's own
    test/example_short_summary.targetp2, so the parser is checked against the tool's real output."""
    p = tmp_path / "s.targetp2"
    p.write_text(
        "# TargetP-2.0\tOrganism: Non-Plant\tTimestamp: 20190904155552\n"
        "# ID\tPrediction\tOTHER\tSP\tMT\tCS Position\n"
        "sp|Q8N2Y8|RUSC2_HUMAN\tOTHER\t0.999377\t0.000622\t0.000001\t\n"
        "sp|Q86T13|CLC14_HUMAN\tSP\t0.001307\t0.998679\t0.000013\tCS pos: 21-22. GGG-EH. Pr: 0.8888\n"
        "sp|Q00972|BCKD_RAT\tMT\t0.049463\t0.035874\t0.914663\tCS pos: 30-31. RVR-ST. Pr: 0.4796\n")
    t = CS.parse_targetp(str(p))
    assert t["sp|Q00972|BCKD_RAT"]["prediction"] == "MT"
    # "CS pos: 30-31" means cleaved between 30 and 31, so the presequence ends at 30
    assert t["sp|Q00972|BCKD_RAT"]["cleavage"] == 30
    assert t["sp|Q00972|BCKD_RAT"]["cs_probability"] == pytest.approx(0.4796)
    assert t["sp|Q00972|BCKD_RAT"]["scores"]["MT"] == pytest.approx(0.914663)
    assert t["sp|Q86T13|CLC14_HUMAN"]["cleavage"] == 21
    # OTHER means no presequence, so nothing is removed for it
    assert t["sp|Q8N2Y8|RUSC2_HUMAN"]["cleavage"] is None
    assert t["sp|Q8N2Y8|RUSC2_HUMAN"]["prediction"] == "OTHER"


def test_parse_targetp_reads_plant_mode_columns_from_the_header_not_by_position(tmp_path):
    p = tmp_path / "pl.targetp2"
    p.write_text("# TargetP-2.0\tOrganism: Plant\tTimestamp: x\n"
                 "# ID\tPrediction\tOTHER\tSP\tMT\tCT\tLU\tCS Position\n"
                 "g1\tCT\t0.01\t0.02\t0.03\t0.90\t0.04\tCS pos: 55-56. AAA-BB. Pr: 0.7\n")
    t = CS.parse_targetp(str(p))
    assert t["g1"]["scores"]["CT"] == pytest.approx(0.90) and t["g1"]["cleavage"] == 55


def test_targeting_peptide_is_removed_and_recorded_per_entity():
    S = _seqs({"mito": (300, 70)})
    topo = {"mito": {"type": "GLOB", "signal": None, "tm": []}}
    tp = {"mito": {"prediction": "MT", "scores": {"MT": 0.91}, "cleavage": 30, "cs_probability": 0.48}}
    E = CS.entity_table(S, topo, targeting=tp)
    assert list(E.index) == ["cf_mito_31_300"]
    assert E.at["cf_mito_31_300", "length"] == 270
    assert E.at["cf_mito_31_300", "presequence_removed"] == "1-30"
    assert E.at["cf_mito_31_300", "targeting_class"] == "MT"
    assert E.at["cf_mito_31_300", "targeting_cleavage"] == 30
    assert E.at["cf_mito_31_300", "targeting_probability"] == pytest.approx(0.48)
    assert CS.TARGETING_METHOD in E.at["cf_mito_31_300", "targeting_peptide"]
    # with no prediction supplied nothing is removed and the gap is stated, not guessed
    E0 = CS.entity_table(S, topo)
    assert list(E0.index) == ["cf_mito"] and E0.at["cf_mito", "presequence_removed"] == ""
    assert E0.at["cf_mito", "targeting_peptide"] == CS.TARGETING_PEPTIDE_STATUS


def test_an_other_call_removes_nothing():
    S = _seqs({"sol": (300, 70)})
    tp = {"sol": {"prediction": "OTHER", "scores": {}, "cleavage": None, "cs_probability": float("nan")}}
    E = CS.entity_table(S, {"sol": {"type": "GLOB", "signal": None, "tm": []}}, targeting=tp)
    assert list(E.index) == ["cf_sol"] and E.at["cf_sol", "presequence_removed"] == ""
    assert E.at["cf_sol", "targeting_class"] == "OTHER"


def test_the_longer_of_two_disagreeing_presequence_calls_is_used_and_both_are_recorded():
    S = _seqs({"g": (300, 70)})
    topo = {"g": {"type": "SP", "signal": (1, 22), "tm": []}}
    # TargetP cleaves later than DeepTMHMM's signal peptide: take TargetP, say so
    E = CS.entity_table(S, topo, targeting={"g": {"prediction": "SP", "scores": {},
                                                  "cleavage": 35, "cs_probability": 0.9}})
    assert list(E.index) == ["cf_g_36_300"]
    assert E.at["cf_g_36_300", "presequence_removed"] == "1-35"
    assert E.at["cf_g_36_300", "signal_peptide"] == "1-22"      # the other call is still recorded
    assert "the longer removal is used" in E.at["cf_g_36_300", "flags"]
    # and the other way round: DeepTMHMM later than TargetP
    E2 = CS.entity_table(S, topo, targeting={"g": {"prediction": "SP", "scores": {},
                                                   "cleavage": 15, "cs_probability": 0.9}})
    assert list(E2.index) == ["cf_g_23_300"]
    assert E2.at["cf_g_23_300", "presequence_removed"] == "1-22"
    assert "past TargetP's cleavage at 15" in E2.at["cf_g_23_300", "flags"]


def test_presequence_and_a_middle_membrane_segment_combine():
    S = _seqs({"g": (400, 70)})
    topo = {"g": {"type": "TM", "signal": None, "tm": [(200, 220)]}}
    E = CS.entity_table(S, topo, targeting={"g": {"prediction": "MT", "scores": {},
                                                  "cleavage": 40, "cs_probability": 0.6}})
    # presequence off the front, then split at the membrane: two mature parts
    assert list(E.index) == ["cf_g_41_199", "cf_g_221_400"]
    assert set(E["presequence_removed"]) == {"1-40"}
    assert E.at["cf_g_41_199", "part"] == "internal part"   # no longer starts at residue 1


def test_an_apicoplast_signal_peptide_says_the_transit_half_is_not_called():
    """TargetP non-plant calls SP but no predictor here calls the apicomplexan transit peptide, so
    an apicoplast protein keeps part of its presequence and the row must say so."""
    S = _seqs({"fasii": (300, 70)})
    tp = {"fasii": {"prediction": "SP", "scores": {}, "cleavage": 25, "cs_probability": 0.9}}
    E = CS.entity_table(S, {"fasii": {"type": "SP", "signal": None, "tm": []}},
                        targeting=tp, apicoplast_genes=["fasii"])
    assert CS.APICOPLAST_BIPARTITE_NOTE in E.iloc[0]["flags"]
    # a mitochondrial call on the same gene is not given that caveat
    tp2 = {"fasii": {"prediction": "MT", "scores": {}, "cleavage": 25, "cs_probability": 0.9}}
    E2 = CS.entity_table(S, {"fasii": {"type": "GLOB", "signal": None, "tm": []}},
                         targeting=tp2, apicoplast_genes=["fasii"])
    assert CS.APICOPLAST_BIPARTITE_NOTE not in (E2.iloc[0]["flags"] or "")


def test_a_presequence_that_eats_the_chain_is_flagged():
    S = _seqs({"g": (100, 70)})
    E = CS.entity_table(S, {"g": {"type": "GLOB", "signal": None, "tm": []}},
                        targeting={"g": {"prediction": "MT", "scores": {}, "cleavage": 60,
                                         "cs_probability": 0.5}})
    assert "the predicted presequence removes 60% of the chain" in E.iloc[0]["flags"]


def test_trimming_table_carries_the_targeting_record():
    S = _seqs({"g": (300, 70)})
    E = CS.entity_table(S, {"g": {"type": "GLOB", "signal": None, "tm": []}},
                        targeting={"g": {"prediction": "MT", "scores": {}, "cleavage": 30,
                                         "cs_probability": 0.48}})
    T = CS.trimming_table(E)
    for col in ("targeting_class", "targeting_cleavage", "targeting_probability",
                "presequence_removed", "presequence_source"):
        assert col in T.columns, col
    assert T.iloc[0]["presequence_source"].startswith("TargetP 2.0")
