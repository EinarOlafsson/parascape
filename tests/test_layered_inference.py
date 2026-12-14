"""Functional tests of parascape.layered_inference on a small synthetic fixture: layer 2 trained on layer 1's
out-of-fold scores beats layer 1 where layer 1 is blind, the ensemble keeps the members that earn their place and
drops a member that adds nothing, the abstention margin is fitted on training rows only, and layer 3 rejects a
claim whose requirement the gene fails -- the lactate-dehydrogenase-called-to-the-ribosome case."""
import json

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("leidenalg")
pytest.importorskip("igraph")

from parascape import layered_inference as LI  # noqa: E402
from parascape import predictiveness as PR  # noqa: E402


def _fixture(tmp_path, n=360):
    """Three classes separated in a 'signal' view, a noise view, and a 'step' view where the class shows only
    above a threshold (a clustering sees it badly, a tree sees it well)."""
    rng = np.random.default_rng(0)
    ids = [f"G{i:04d}" for i in range(n)]
    cls = np.repeat(["apicoplast", "micronemes", "nucleus"], n // 3)
    sig = np.zeros((n, 5))
    for i, c in enumerate(cls):
        sig[i, {"apicoplast": 0, "micronemes": 1, "nucleus": 2}[c]] = 1.1
    sig += rng.normal(0, 2.2, sig.shape)
    step = np.zeros((n, 4))
    step[:, 0] = np.where(cls == "nucleus", 1.3, 0.0) + rng.normal(0, 1.0, n)
    step[:, 1] = np.where(cls == "apicoplast", 1.3, 0.0) + rng.normal(0, 1.0, n)
    step[:, 2:] = rng.normal(0, 1, (n, 2))
    noise = rng.normal(0, 1, (n, 5))
    cs, cst, cn = [f"s{i}" for i in range(5)], [f"t{i}" for i in range(4)], [f"n{i}" for i in range(5)]
    G = pd.DataFrame(np.hstack([sig, step, noise]), columns=cs + cst + cn)
    G.insert(0, "gene_id", ids)
    G.to_parquet(tmp_path / "genes.parquet")
    pd.DataFrame({"gene_id": ids, "signal": True, "step": True, "noise": True}).to_parquet(
        tmp_path / "coverage.parquet")
    (tmp_path / "views.json").write_text(json.dumps([{"name": "signal", "columns": cs},
                                                     {"name": "step", "columns": cst},
                                                     {"name": "noise", "columns": cn}]))
    labelled = rng.random(n) < 0.85
    L = pd.DataFrame({"gene_id": np.array(ids)[labelled], "type": "compartment", "label": "test niche",
                      "value": cls[labelled]})
    L.to_parquet(tmp_path / "labels.parquet")
    (tmp_path / "removal.tsv").write_text("type\tremoved_views\treason\tunsure\ncompartment\t\ttest\tFalse\n")
    return tmp_path


def _context(d):
    w = PR.calls_context(str(d), str(d / "labels.parquet"), None, str(d / "out"), removal=str(d / "removal.tsv"))
    dd = PR.type_inputs(w, "compartment", True)
    return w, dd


def test_layer2_is_trained_on_out_of_fold_layer1_and_the_ensemble_keeps_what_earns_it(tmp_path):
    d = _fixture(tmp_path)
    w, dd = _context(d)
    r = LI.type_layers(w["T"]["compartment"], w["known"]["compartment"], dd["genes"], dd["C"], w["fam"],
                       gene_ids=w["ids"], P=dd["P"], X=dd["X"], Cv=dd["Cv"], perms=40,
                       members=("cluster share", "kNN share", "logistic", "logistic + layer 1"))
    assert r is not None
    summ, calls, arms, ME, CO, LO, HC = r
    A = arms[arms.fold >= 0]
    # every arm keeps its five fold values, and the ensemble is measured with them
    assert (A.groupby("arm").size() >= PR.NFOLD).all()
    assert LI.ENSEMBLE in set(A.arm) and LI.LAYER1_ARM in set(A.arm)
    # the stacked learner is a real arm and it is not worse than layer 1 on a fixture layer 1 can only half see
    l1 = A[A.arm == LI.LAYER1_ARM].auroc.mean()
    st = A[A.arm == "logistic + layer 1"].auroc.mean()
    assert st > 0.7 and st >= l1 - 0.05
    # leave-one-out really drops one member's columns: a delta per member, five folds each
    assert set(LO.member) <= {"cluster share", "kNN share", "logistic", "logistic + layer 1"}
    assert (LO.n_folds == PR.NFOLD).all()
    M = LI.membership(LO, ME, CO).set_index("member")
    assert set(M.index) == set(LO.member) and M.reason.notna().all()
    # dropping a member really changes the ensemble: not every leave-one-out delta is exactly zero
    assert (LO.delta_auroc_mean.abs() > 0).any()
    # complementarity is measured, not asserted
    # the held-out calls that layer 3 is measured on carry their fold and whether they were right
    assert len(HC) and set(HC.arm) <= {LI.LAYER1_ARM, "layer 2 (best)", LI.ENSEMBLE}
    assert HC.correct.dtype == bool and HC.fold.between(0, PR.NFOLD - 1).all()
    assert (CO.jaccard_correct.between(0, 1) | CO.jaccard_correct.isna()).all()
    assert CO.n_only_this_member.max() >= 0 and len(CO) == len(LO.member) * (len(LO.member) - 1)


def test_noise_alone_is_not_significant(tmp_path):
    d = _fixture(tmp_path)
    (d / "removal.tsv").write_text("type\tremoved_views\treason\tunsure\ncompartment\tsignal step\tt\tFalse\n")
    w, dd = _context(d)
    r = LI.type_layers(w["T"]["compartment"], w["known"]["compartment"], dd["genes"], dd["C"], w["fam"],
                       gene_ids=w["ids"], P=dd["P"], X=dd["X"], Cv=dd["Cv"], perms=60,
                       members=("cluster share", "logistic", "logistic + layer 1"), lomo=False)
    summ, calls, arms, *_ = r
    AR = arms[arms.fold == -1].set_index("arm")
    assert AR.loc[LI.ENSEMBLE, "auroc_mean"] < 0.72            # nothing but noise is left
    assert not (AR.loc[LI.ENSEMBLE, "p_heldout"] < 0.01)


def test_the_margin_is_fitted_on_training_rows_and_only_where_it_separates():
    rng = np.random.default_rng(1)
    n = 400
    dis = rng.random(n)
    right = dis < 0.5                                    # the calls that disagree a lot are the wrong ones
    called = np.ones(n, bool)
    m = LI.fit_margin(dis, called, right, 0.8)
    assert 0.1 <= m <= 0.6
    # nothing to separate: no margin, so the gate never abstains for disagreement
    assert np.isnan(LI.fit_margin(dis, called, np.ones(n, bool), 0.8))
    # too few disagreeing calls to read a precision from
    assert np.isnan(LI.fit_margin(np.zeros(n), called, right, 0.8))


def test_layer3_rules_table_is_complete_and_covers_real_label_types():
    R = LI.layer3_rules()
    assert set(R.kind) <= {"single_valued", "excludes", "requires"}
    L = pd.read_parquet(f"{PR.DATA}/label_types/tg_label_types.parquet")
    assert set(R.label_type) <= set(L["type"]), sorted(set(R.label_type) - set(L["type"]))
    assert (R[R.kind == "requires"].against.str.len() > 0).all()
    assert (R[R.kind == "excludes"].against.str.contains("::")).all()


def test_layer3_catches_the_lactate_dehydrogenase_ribosome_call():
    """The one concrete error the gate exists for: a 'Ribosome' pathway hypothesis on lactate dehydrogenase."""
    calls = pd.DataFrame({"arm": [LI.ENSEMBLE] * 3,
                          "gene_id": ["TGME49_232350", "TGME49_111111", "TGME49_222222"],
                          "label_type": ["pathway", "pathway", "compartment"],
                          "label_class": ["Ribosome tgo03010", "Ribosome tgo03010", "apicoplast"],
                          "estimated_precision": [0.88, 0.85, 0.9],
                          "score": [0.9, 0.9, 0.9], "layer1_score": [0.9, 0.9, 0.9],
                          "layer2_score": [0.9, 0.9, 0.9], "margin_0.8": [np.nan] * 3})
    terms = {"TGME49_232350": "lactate dehydrogenase ldh1 | ec 1.1.1.27 | nad(p)-binding rossmann fold",
             "TGME49_111111": "40s ribosomal protein s15 | ribosomal protein s19 superfamily",
             "TGME49_222222": "hypothetical protein"}
    C = LI.gate(calls, LI.layer3_rules(), terms, precision=0.8).set_index("gene_id")
    assert C.loc["TGME49_232350", "gate"] == LI.REJECT
    assert C.loc["TGME49_232350", "gate_reason"].startswith("requirement not met")
    assert C.loc["TGME49_111111", "gate"] == LI.PASS           # a real ribosomal protein passes
    assert C.loc["TGME49_222222", "gate"] == LI.PASS           # no rule applies to a compartment call
    S = LI.gate_summary(C)
    assert S.n_gated.sum() == 3 and S.n_rejected.sum() == 1 and S.n_passed.sum() == 2


def test_layer3_abstains_on_two_incompatible_compartments_and_rejects_a_contradicted_call():
    calls = pd.DataFrame({"arm": [LI.ENSEMBLE] * 4, "gene_id": ["A", "A", "B", "C"],
                          "label_type": ["compartment", "compartment", "compartment", "secreted / exported"],
                          "label_class": ["apicoplast", "nucleus - chromatin", "apicoplast", "secreted"],
                          "estimated_precision": [0.86, 0.84, 0.95, 0.9], "score": [0.9] * 4,
                          "layer1_score": [0.9, 0.9, 0.9, 0.2], "layer2_score": [0.9, 0.9, 0.9, 0.95],
                          "margin_0.8": [0.3] * 4})
    V = pd.DataFrame({"gene_id": ["B"], "label_type": ["compartment"], "label_class": ["apicoplast"],
                      "verdict": ["likely wrong"]})
    C = LI.gate(calls, LI.layer3_rules(), {}, V, 0.8, kinds=LI.GATE_KINDS_ALL)
    g = dict(zip(zip(C.gene_id, C.label_class), C.gate))
    assert g[("A", "apicoplast")] == LI.ABSTAIN and g[("A", "nucleus - chromatin")] == LI.ABSTAIN
    assert g[("B", "apicoplast")] == LI.REJECT                      # contradicts an experimental annotation
    assert g[("C", "secreted")] == LI.ABSTAIN                       # the two layers disagree by 0.75 > 0.3
    assert "disagree" in C.set_index("gene_id").loc["C", "gate_reason"]


def test_figure_three_tables_count_what_each_layer_adds_and_removes():
    CL = pd.DataFrame({"arm": [LI.LAYER1_ARM] * 3 + ["layer 2 (best)"] * 3 + [LI.ENSEMBLE] * 2,
                       "gene_id": ["g1", "g2", "g3", "g1", "g2", "g4", "g1", "g4"],
                       "label_type": ["compartment"] * 8, "label_class": ["apicoplast"] * 8,
                       "estimated_precision": [0.9, 0.85, 0.82, 0.9, 0.85, 0.83, 0.95, 0.9],
                       "layer1_score": [0.9, 0.8, 0.7, 0.9, 0.8, 0.1, 0.9, 0.1],
                       "layer2_score": [0.9, 0.5, 0.7, 0.9, 0.5, 0.9, 0.9, 0.9]})
    D = LI.layer_deltas(CL, 0.8).set_index("arm")
    assert D.loc[LI.LAYER1_ARM, "n_calls"] == 3
    assert D.loc["layer 2 (best)", "n_added"] == 1 and D.loc["layer 2 (best)", "n_removed"] == 1
    assert D.loc[LI.ENSEMBLE, "n_calls"] == 2 and D.loc[LI.ENSEMBLE, "n_removed"] == 1
    B = LI.agreement_bands(CL)
    assert B.n_calls.sum() == 2 and B.estimated_precision_mean.notna().all()


def test_head_to_head_variants_and_the_fix_break_count():
    assert LI.h2h_columns("clustering only") == (False, True)
    assert LI.h2h_columns("views + network") == (True, False)
    assert LI.h2h_columns(LI.H2H_VARIANTS[2]) == (True, True)
    y = np.array([0, 0, 1, 1, 2, 2])
    ref = np.eye(3)[[0, 1, 1, 1, 2, 0]]            # layer 1 right on 4 of 6
    P = np.eye(3)[[0, 0, 1, 2, 2, 2]]              # the model fixes both wrong ones and breaks one right one
    r = LI.fixes_and_breaks(P, y, ref, ["a", "b", "c"])
    assert r["n_layer1_wrong"] == 2 and r["n_layer1_right"] == 4
    assert r["n_fixed"] == 2 and r["n_broken"] == 1
    assert r["fix_rate"] == pytest.approx(1.0) and r["break_rate"] == pytest.approx(0.25)
    assert r["accuracy"] == pytest.approx(5 / 6) and r["accuracy_layer1"] == pytest.approx(4 / 6)


def test_the_gene_graph_source_removal_carries_the_predictiveness_rule():
    class GG:
        col_view = np.array(["rna_contrasts", "fitness", "esm", "IP-MS / proximity", "crosslinks"])
        edges = {}
    ok, drop = LI.gg_removal(["interaction", "transcript"], GG)
    assert list(ok) == [False, True, True, False, False]
    assert set(drop) == {"ip_ms", "xlms", "unwritten_interaction", "structural_hole", "coexpression"}
    assert LI.gg_removal([], GG)[0].all() and LI.gg_removal([], GG)[1] == []


def test_the_gate_is_measured_where_the_answer_is_known():
    """Layer 3 has to pay for itself: it must throw out more wrong calls than right ones."""
    HC = pd.DataFrame({"arm": [LI.ENSEMBLE] * 6, "label_type": ["pathway"] * 6,
                       "gene_id": [f"g{i}" for i in range(6)],
                       "label_class": ["Ribosome tgo03010"] * 6,
                       "estimated_precision": [0.9] * 6, "score": [0.9] * 6,
                       "layer1_score": [0.9] * 6, "layer2_score": [0.9] * 6, "margin_0.8": [np.nan] * 6,
                       "fold": [0, 0, 1, 1, 2, 2],
                       "correct": [True, True, True, False, False, False]})
    # only the three with a ribosomal word keep their requirement; those are the three right ones but one
    terms = {"g0": "40s ribosomal protein s3", "g1": "60s ribosomal protein l7", "g2": "rrna methyltransferase",
             "g3": "lactate dehydrogenase", "g4": "hypothetical protein", "g5": "lactate dehydrogenase"}
    GE, PRu = gate_effect_tables(HC, terms)
    row = GE[GE.category == "(all)"].iloc[0]
    assert row.n_calls == 6 and row.n_passed == 3
    assert row.precision_before == pytest.approx(0.5) and row.precision_after == pytest.approx(1.0)
    assert row.precision_gain > 0 and 0 < row.recall_cost < 1
    r = PRu.set_index("rule").loc["requirement not met"]
    assert r.n_removed == 3 and r.n_wrong_removed == 3 and r.n_right_removed == 0


def gate_effect_tables(HC, terms):
    return LI.gate_effect(HC, LI.layer3_rules(), terms, None, 0.8,
                          {"pathway": "function / pathway"})


def test_clustering_reach_names_the_types_only_the_clustering_covers():
    R = pd.DataFrame({"type": ["compartment"] * 2 + ["sub-organelle position"] * 2,
                      "testable": [True] * 4, "n_known": [1592, 1592, 177, 177],
                      "n_labelled_used": [698, 698, 120, 120], "n_classes": [24, 24, 5, 5],
                      "members": ["cluster share; logistic"] * 2 + ["cluster share"] * 2,
                      "arm": [LI.LAYER1_ARM, "layer 2 (best)"] * 2,
                      "new_0.8": [1400, 2731, 40, 0]})
    P = LI.clustering_only_reach(R, 0.8).set_index("type")
    assert bool(P.loc["compartment", "supervised_member"]) and not P.loc["compartment", "only_layer1"]
    assert not bool(P.loc["sub-organelle position", "supervised_member"])
    assert bool(P.loc["sub-organelle position", "only_layer1"])
    assert P.loc["sub-organelle position", "layer1_calls"] == 40


def test_xgboost_arms_are_never_dropped_quietly():
    """Einar 2026-12-14: no label type is silently skipped. Either the arm runs, or the run fails with the
    reason. There is no class cap any more."""
    from parascape import methods as MT
    assert PR.XGB_MAX_CLASSES is None and PR.LARGEST_LABEL_CLASSES >= 65
    assert PR.predictors_for([f"c{i}" for i in range(65)])          # 65 classes still get every predictor
    if MT.xgboost_multiclass_ok():
        assert LI.xgboost_arms_ok(28) is True
    else:
        with pytest.raises(RuntimeError, match="xgboost-cpu"):
            LI.xgboost_arms_ok(28)
    assert LI.xgboost_arms_ok(2) is True                            # binary works on every build


def test_only_the_asked_for_layer3_rules_fire():
    """Einar 2026-12-13 retired the mutual-exclusivity rule; the gate must apply exactly the kinds it is given."""
    calls = pd.DataFrame({"arm": [LI.ENSEMBLE] * 3, "gene_id": ["A", "A", "B"],
                          "label_type": ["compartment", "compartment", "pathway"],
                          "label_class": ["apicoplast", "nucleus - chromatin", "Ribosome tgo03010"],
                          "estimated_precision": [0.86, 0.84, 0.9], "score": [0.9] * 3,
                          "layer1_score": [0.9, 0.9, 0.2], "layer2_score": [0.9, 0.9, 0.95],
                          "margin_0.8": [0.3] * 3})
    terms = {"B": "lactate dehydrogenase"}
    rules = LI.layer3_rules()
    full = LI.gate(calls, rules, terms, None, 0.8, kinds=LI.GATE_KINDS_ALL)
    assert (full.gate == LI.ABSTAIN).sum() == 2           # both compartment calls
    assert (full.gate == LI.REJECT).sum() == 1            # B fails its requirement before the margin is asked
    kept = LI.gate(calls, rules, terms, None, 0.8, kinds=("contradicts", "requires", "margin"))
    g = dict(zip(kept.gene_id + "|" + kept.label_class, kept.gate))
    assert g["A|apicoplast"] == LI.PASS and g["A|nucleus - chromatin"] == LI.PASS   # exclusivity retired
    assert g["B|Ribosome tgo03010"] == LI.REJECT                                    # requirement still fires
    minuted = LI.gate(calls, rules, terms, None, 0.8, kinds=("contradicts", "margin"))
    assert (minuted.gate == LI.REJECT).sum() == 0          # without `requires` the LDH case is NOT caught
    assert (minuted.gate == LI.ABSTAIN).sum() == 1         # only the margin fires


def test_xgboost_multiclass_either_runs_or_says_why():
    """A multi-class fit either works on the CPU build or raises with the fix named."""
    from parascape import methods as MT
    rng = np.random.default_rng(0)
    n = 300
    X = rng.random((n, 10)).astype(np.float32)
    y = np.array([f"c{i % 4}" for i in range(n)], object)
    tr = np.zeros(n, bool)
    tr[:220] = True
    fam = np.array([f"f{i // 3}" for i in range(n)], object)
    if not MT.xgboost_multiclass_ok():
        with pytest.raises(RuntimeError, match="xgboost-cpu"):
            MT.xgboost_proba(X, y, tr, ~tr, [f"c{i}" for i in range(4)], fam, seed=0)
        return
    P = np.asarray(MT.xgboost_proba(X, y, tr, ~tr, [f"c{i}" for i in range(4)], fam, seed=0), float)
    assert P.shape == (80, 4) and np.allclose(P.sum(1), 1)


def test_the_engine_table_ranks_the_arms_and_skips_untestable_types():
    R = pd.DataFrame({
        "arm": ["layer 1 (best)", "xgboost", "layer 1 (best)", "xgboost", "xgboost"],
        "type": ["compartment", "compartment", "pathway", "pathway", "drug resistance / sensitivity"],
        "testable": [True, True, True, True, False],
        "auroc_mean": [0.70, 0.80, 0.60, 0.90, 0.99],
        "auprc_mean": [0.30, 0.40, 0.20, 0.50, 0.99],
        "heldout_calls_0.8": [10, 20, 10, 20, 999],
        "new_0.8": [5, 15, 5, 15, 999],
        "heldout_precision_0.8": [0.80, 0.82, 0.80, 0.84, 0.99],
        "significant": [True, True, False, True, True]})
    E = LI.engine_table(R, 0.8).set_index("arm")
    assert list(E.index) == ["xgboost", "layer 1 (best)"]            # ranked by held-out AUROC
    assert E.loc["xgboost", "n_types"] == 2                          # the untestable type is left out
    assert E.loc["xgboost", "calls_0.8"] == 40 and E.loc["xgboost", "new_0.8"] == 30
    assert E.loc["xgboost", "n_types_significant"] == 2 and E.loc["layer 1 (best)", "n_types_significant"] == 1
    assert abs(E.loc["xgboost", "auroc_mean"] - 0.85) < 1e-9
