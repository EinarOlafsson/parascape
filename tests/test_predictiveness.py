"""Functional tests of parascape.predictiveness on a small synthetic fixture: a view that encodes the classes is
found predictive and significant, a noise view is not, the all-minus-source row really leaves the source view out,
every cell keeps its 15 fold values, the scorers agree with scikit-learn, the zoom choice finds the stable
labelled cluster, and the packaged source-removal table covers every T. gondii label type."""
import json
import os

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("leidenalg")
pytest.importorskip("igraph")

from parascape import predictiveness as PR  # noqa: E402


def _fixture(tmp_path, second_type=False):
    rng = np.random.default_rng(0)
    n = 360
    ids = [f"G{i:04d}" for i in range(n)]
    cls = np.repeat(["apicoplast", "micronemes", "nucleus"], n // 3)
    centres = {"apicoplast": 0, "micronemes": 1, "nucleus": 2}
    sig = np.zeros((n, 5))
    for i, c in enumerate(cls):
        sig[i, centres[c]] = 6.0
    sig += rng.normal(0, 1, sig.shape)
    noise = rng.normal(0, 1, (n, 5))
    cols_s, cols_n = [f"s{i}" for i in range(5)], [f"n{i}" for i in range(5)]
    G = pd.DataFrame(np.hstack([sig, noise]), columns=cols_s + cols_n); G.insert(0, "gene_id", ids)
    G.to_parquet(tmp_path / "genes.parquet")
    pd.DataFrame({"gene_id": ids, "signal": True, "noise": True}).to_parquet(tmp_path / "coverage.parquet")
    (tmp_path / "views.json").write_text(json.dumps([{"name": "signal", "columns": cols_s},
                                                     {"name": "noise", "columns": cols_n}]))
    labelled = rng.random(n) < 0.8                                    # 20 % unlabelled: zoom candidates
    L = pd.DataFrame({"gene_id": np.array(ids)[labelled], "type": "compartment", "label": "test niche",
                      "value": cls[labelled]})
    removal = "type\tremoved_views\treason\tunsure\ncompartment\tsignal\ttest\tFalse\n"
    if second_type:      # a type with no source view: ParaScape may use both views
        L = pd.concat([L, L.assign(type="abundance class")], ignore_index=True)
        removal += "abundance class\t\ttest\tFalse\n"
    L.to_parquet(tmp_path / "labels.parquet")
    (tmp_path / "removal.tsv").write_text(removal)
    return tmp_path


def test_integrations_are_nested_and_use_the_informative_view(tmp_path):
    d = _fixture(tmp_path, second_type=True)
    out = d / "out"
    PR.score(str(d), str(d / "labels.parquet"), None, str(out), perms=60, removal=str(d / "removal.tsv"))
    S2, P = PR.integrate(str(d), str(d / "labels.parquet"), None, str(out), perms=60, removal=str(d / "removal.tsv"))
    a = P[P.type == "abundance class"]
    assert set(a.integration) == set(PR.INTEGRATIONS)
    assert (a.groupby(["seed", "fold"]).size() == len(PR.INTEGRATIONS)).all()
    assert (a.groupby(["seed", "fold"]).chosen.sum() == 1).all()             # one ParaScape choice per seed and fold
    for var in PR.INTEGRATIONS:                                              # every way of joining finds the signal
        assert a[a.integration == var].auroc.mean() > 0.85, var
    row = S2[(S2.row == PR.ALL_MINUS_SOURCE) & (S2.type == "abundance class")].iloc[0]
    assert row.auroc_mean > 0.85 and row.q_auroc < 0.05
    c = S2[(S2.row == PR.ALL_MINUS_SOURCE) & (S2.type == "compartment")].iloc[0]
    assert c.auroc_mean < 0.7                                                # its source (signal) stays out
    F = PR.integration_fold_values(P)
    assert (F.groupby(["integration", "type"]).size() == PR.NFOLD).all()     # 5 fold values per type
    R = PR.compare_integrations(P)
    assert set(R.integration) == set(PR.INTEGRATIONS) and R.times_chosen.sum() == len(P[P.chosen])


def test_parts_are_not_scored_on_their_own_source(tmp_path):
    REM = pd.DataFrame({"removed_views": ["transcript", ""]}, index=pd.Index(["mRNA stability", "EC"], name="type"))
    rows = []
    for t, ps, rna in [("mRNA stability", 0.6, 0.95), ("EC", 0.7, 0.6)] + [(f"t{i}", 0.7 + 0.01 * i, 0.6) for i in range(10)]:
        rows += [dict(row=PR.ALL_MINUS_SOURCE, type=t, testable=True, auroc_mean=ps),
                 dict(row="transcript", type=t, testable=True, auroc_mean=rna)]
    REM = pd.concat([REM, pd.DataFrame({"removed_views": [""] * 10}, index=pd.Index([f"t{i}" for i in range(10)], name="type"))])
    S = pd.DataFrame(rows)
    assert "mRNA stability" not in PR.part_values(S, "transcript", removal=REM).index
    R = PR.compare_with_parts(S, parts={"RNA-seq": "transcript"}, removal=REM).iloc[0]
    assert R.n_label_types == 11 and R.n_circular_dropped == 1


def test_scores_find_the_signal_and_leave_the_source_out(tmp_path):
    d = _fixture(tmp_path)
    out = d / "out"
    S = PR.score(str(d), str(d / "labels.parquet"), None, str(out), perms=40, removal=str(d / "removal.tsv"))
    S = S.set_index("row")
    assert S.loc["signal", "auroc_mean"] > 0.9 and S.loc["signal", "q_auroc"] < 0.05
    assert S.loc["noise", "auroc_mean"] < 0.7
    ams = S.loc[PR.ALL_MINUS_SOURCE]
    assert ams["embedding"] == "noise" and ams["removed_views"] == "signal"
    assert ams["auroc_mean"] < 0.7
    P = pd.read_csv(out / "scores_tg_auroc_points.csv")
    assert (P.groupby(["row", "type"]).size() == PR.NFOLD * len(PR.SEEDS)).all()
    assert set(P.res) <= set(PR.RESOLUTIONS)
    assert (out / "resolution_sweep_tg_auroc.csv").exists()


def test_compare_with_parts_and_holm():
    rng = np.random.default_rng(2)
    types = [f"t{i}" for i in range(12)]
    rows = [dict(row=PR.ALL_MINUS_SOURCE, type=t, testable=True, auroc_mean=0.8 + 0.01 * rng.random()) for t in types]
    rows += [dict(row="transcript", type=t, testable=True, auroc_mean=0.6 + 0.01 * rng.random()) for t in types]
    rows += [dict(row="esm", type=t, testable=True, auroc_mean=0.8 + 0.02 * (rng.random() - 0.5)) for t in types]
    R = PR.compare_with_parts(pd.DataFrame(rows), parts={"RNA-seq": "transcript", "ESM": "esm"}).set_index("comparison")
    assert R.loc["ParaScape vs RNA-seq", "p_holm"] < 0.01 and R.loc["ParaScape vs RNA-seq", "n_label_types"] == 12
    assert R.loc["ParaScape vs ESM", "p_holm"] > 0.05
    assert list(PR.holm([0.01, 0.04, 0.03])) == pytest.approx([0.03, 0.06, 0.06])


def test_scorers_match_sklearn():
    from sklearn.metrics import average_precision_score, roc_auc_score
    rng = np.random.default_rng(1)
    S = rng.random((200, 3)); Y = np.zeros((200, 3), bool); Y[np.arange(200), rng.integers(0, 3, 200)] = True
    ref = np.mean([roc_auc_score(Y[:, c], S[:, c]) for c in range(3)])
    assert PR.auroc(S, Y) == pytest.approx(ref)
    ap, chance = PR.auprc(S, Y)
    assert ap == pytest.approx(np.mean([average_precision_score(Y[:, c], S[:, c]) for c in range(3)]))
    assert chance == pytest.approx(Y.mean(0).mean())


def test_zoom_choice_picks_a_stable_labelled_cluster(tmp_path):
    d = _fixture(tmp_path)
    G, cov, V = PR.load_inputs(str(d))
    ids = G.index.astype(str).to_numpy()
    T = PR.targets(pd.read_parquet(d / "labels.parquet"), ids)
    genes, _, C = PR.embed(["signal"], G, cov, V, None, resolutions=(0.5,))
    E = PR.zoom_choice(T, genes, C[0.5], ids)
    ch = E[E.chosen]
    assert len(ch) == 1 and ch.iloc[0].category == "location"
    r = ch.iloc[0]
    assert r.stability >= 0.8 and r.n_known >= 10 and r.n_unlabelled >= 3 and r.cluster_share >= 0.25
    assert len(r.candidate_ids.split()) == r.n_unlabelled


def test_source_removal_covers_every_tg_label_type():
    REM = PR.source_removal()
    tg = pd.read_parquet(os.path.join(PR.DATA, "label_types", "tg_label_types.parquet"))
    assert set(tg["type"]) <= set(REM.index)
    views = {"transcript", "translation", "chromatin", "protein_abundance", "fitness", "place", "interaction",
             "sequence", "structure_computed", "conservation", "esm", "secondary_structure", "3di"}
    for t in REM.index:
        assert set(PR.removed_views(REM, t)) <= views


def test_calibration_is_conservative_and_monotone():
    s = np.array([0.9] * 10 + [0.5] * 10 + [0.1] * 20)
    y = np.array([1] * 9 + [0] + [1] * 6 + [0] * 4 + [0] * 20, bool)
    th, cons = PR.calibration(s, y)
    assert list(th) == [0.9, 0.5, 0.1]
    assert cons == pytest.approx([0.9, 0.75, 15 / 40])
    assert (np.diff(cons) <= 0).all()
    est = PR.calibrated_precision([0.95, 0.9, 0.7, 0.5, 0.05], th, cons)
    assert est == pytest.approx([0.9, 0.9, 0.75, 0.75, 0.0])
    th2, _ = PR.calibration(s[:5], y[:5])                             # fewer than 10 held-out genes: no curve
    assert len(th2) == 0 and PR.calibrated_precision([0.9], th2, _)[0] == 0


def test_calls_label_unlabelled_genes_from_a_predictive_view(tmp_path):
    d = _fixture(tmp_path)
    out = d / "out"
    # source removal points at the noise view, so the all-minus-source embedding is the signal view
    (d / "removal.tsv").write_text("type\tremoved_views\treason\tunsure\ncompartment\tnoise\ttest\tFalse\n")
    R, GL, CP = PR.calls(str(d), str(d / "labels.parquet"), None, str(out), perms=200, removal=str(d / "removal.tsv"))
    r = R.set_index("type").loc["compartment"]
    L = pd.read_parquet(d / "labels.parquet")
    assert r.testable and r.significant and r.embedding == "signal"
    assert r.n_known == len(L) and r.n_candidates == 360 - len(L)
    assert r["new_0.95"] <= r["new_0.9"] <= r["new_0.85"] <= r["new_0.8"] <= r["new_0.75"] <= r["new_0.7"] <= r.n_candidates
    K = pd.read_csv(out / "calls_tg_classes.csv")
    assert set(K.label_class) == {"apicoplast", "micronemes", "nucleus"} and (K["new_0.7"] >= K["new_0.9"]).all()
    assert r["new_0.9"] >= 0.8 * r.n_candidates                       # the classes are well separated
    assert len(r["precision_folds_0.9"].split()) == PR.NFOLD and r["precision_mean_0.9"] >= 0.9
    # every call is an unlabelled gene, its precision passes the level it is listed at, and the class is right
    assert not set(GL.gene_id) & set(L.gene_id)
    assert (GL.estimated_precision >= GL.min_precision_passed).all()
    truth = dict(zip([f"G{i:04d}" for i in range(360)], np.repeat(["apicoplast", "micronemes", "nucleus"], 120)))
    top = GL[GL.min_precision_passed >= 0.9]
    assert (top.label_class == top.gene_id.map(truth)).mean() >= 0.9
    assert (out / "calls_tg_summary.csv").exists() and (out / "calls_tg_genes.csv").exists()
    # every predictor scored on the 5 outer folds, exactly one chosen per fold (on inner folds)
    assert set(CP.predictor) >= {"weighted views", "cluster share", "kNN share", "logistic"}
    assert (CP.groupby("predictor").size() == PR.NFOLD).all() and (CP.groupby("fold").chosen.sum() == 1).all()
    assert len(r.predictor_used.split("; ")) == PR.NFOLD
    C = PR.compare_predictors(CP)
    assert (C.auroc_mean > 0.9).all() and C.times_chosen.sum() == PR.NFOLD


def test_calls_on_a_noise_embedding_are_not_significant(tmp_path):
    d = _fixture(tmp_path)
    R, GL, CP = PR.calls(str(d), str(d / "labels.parquet"), None, str(d / "out"), perms=200,
                         removal=str(d / "removal.tsv"))
    r = R.set_index("type").loc["compartment"]
    assert r.embedding == "noise" and not r.significant
    assert r["new_0.9"] == 0 and r.max_precision < 0.9


def test_open_world_types_count_unlabelled_genes_as_wrong(tmp_path):
    """A membership type (only members listed): calls are calibrated over every gene, so a class whose members are
    scattered among many unlabelled genes cannot reach high precision, while a tight class can."""
    rng = np.random.default_rng(4)
    n = 300
    genes = np.arange(n)
    cl = np.repeat(np.arange(10), 30)                                  # 10 clusters of 30
    C = {1.0: np.vstack([cl, cl, cl])}
    sets = {i: frozenset(["tight"]) for i in range(0, 27)}            # 27 of the 30 in cluster 0
    sets |= {int(i): frozenset(["scattered"]) for i in rng.choice(np.arange(60, 300), 25, replace=False)}
    r = PR.type_calls(dict(kind="cls", sets=sets, note=""), set(sets), genes, C, genes.astype(str),
                      open_world=True)
    summ, calls, _, K = r
    assert set(K.label_class) == {"tight", "scattered"} and K.set_index("label_class").loc["tight", "n_known_class"] == 27
    assert summ["open_world"] and summ["n_candidates"] == n - len(sets)
    assert set(calls.label_class) <= {"tight"}
    assert set(calls.gene_id.astype(int)) <= {27, 28, 29}               # only the unlabelled genes of cluster 0
    S, Y, names = PR.setup_open(dict(kind="cls", sets=sets), genes)
    assert names[-1] == PR.NO_LABEL and Y[:, -1].sum() == n - len(sets) and len(Y) == n


def test_heldout_test_separates_signal_from_noise():
    rng = np.random.default_rng(3)
    Y = np.zeros((300, 2), bool); Y[np.arange(300), rng.integers(0, 2, 300)] = True
    fo = np.arange(300) % PR.NFOLD
    good = Y + rng.normal(0, 0.3, Y.shape)
    st, p, n = PR.heldout_test(good, Y, fo, perms=500)
    assert st > 0.9 and p < 0.01 and n == 500
    st, p, n = PR.heldout_test(rng.random(Y.shape), Y, fo, perms=500)
    assert p > 0.05 and n < 500                                        # stops early at 10 exceedances


def test_logistic_predictor_beats_clusters_on_a_linear_label(tmp_path):
    """A label that is a linear threshold of one feature: the learner is chosen on the inner folds."""
    rng = np.random.default_rng(6)
    n = 400
    X = rng.normal(0, 1, (n, 6)).astype(np.float32)
    lab = np.where(X[:, 0] > 0, "high", "low")
    genes = np.arange(n)
    C = {1.0: np.vstack([rng.integers(0, 8, n) for _ in range(3)])}  # clusters unrelated to the label
    sets = {i: frozenset([lab[i]]) for i in range(n) if rng.random() < 0.7}
    summ, calls, CP, _ = PR.type_calls(dict(kind="cls", sets=sets), set(sets), genes, C, genes.astype(str), P=X, X=X,
                                    predictors=("cluster share", "kNN share", "logistic"), perms=200)
    assert summ["predictor_used"].split("; ").count("logistic") >= 4
    c = PR.compare_predictors(CP).set_index("predictor")
    assert c.loc["logistic", "auroc_mean"] > 0.95 > 0.7 > c.loc["cluster share", "auroc_mean"]
    assert summ["new_0.9"] > 0.8 * summ["n_candidates"]


def test_label_categories_cover_both_organisms_and_count_unions():
    Cg = PR.label_categories()
    assert Cg["type"].is_unique and 6 <= Cg["category"].nunique() <= 10
    for org in ("tg", "pf"):
        types = set(pd.read_parquet(os.path.join(PR.DATA, "label_types", f"{org}_label_types.parquet"))["type"])
        assert types <= set(Cg["type"]), org
    cats = pd.DataFrame({"type": ["a", "b", "c"], "category": ["X", "X", "Y"]})
    R = pd.DataFrame({"type": ["a", "b", "c"], "testable": [True, True, True], "significant": [True, True, False]})
    GL = pd.DataFrame({"gene_id": ["g1", "g1", "g2", "g3", "g4"], "label_type": ["a", "b", "b", "a", "c"],
                       "estimated_precision": [0.95, 0.8, 0.75, 0.72, 0.99]})
    K = PR.category_counts(R, GL, {"a": {"k1"}, "b": {"k1", "k2"}, "c": set()}, (0.9, 0.8, 0.7), cats).set_index("category")
    assert K.loc["X", "new_0.9"] == 1 and K.loc["X", "new_0.8"] == 1 and K.loc["X", "new_0.7"] == 3   # g1 once
    assert K.loc["X", "n_known"] == 2 and K.loc["Y", "new_0.7"] == 0                                    # c is n.s.


# ------------------------------------------------------------------ organisms (P. falciparum Fig 1, item 137)
def test_pf_source_removal_rows_override_the_general_rows():
    REM_pf, REM_tg = PR.source_removal(organism="pf"), PR.source_removal(organism="tg")
    pf = pd.read_parquet(os.path.join(PR.DATA, "label_types", "pf_label_types.parquet"))
    assert set(pf["type"]) <= set(REM_pf.index)
    assert REM_pf.index.is_unique and REM_tg.index.is_unique
    # P. falciparum keeps the P. berghei knockout growth columns in its fitness view: PlasmoGEM loses fitness there
    assert "fitness" in PR.removed_views(REM_pf, "life-cycle requirement (PlasmoGEM)")
    assert "fitness" not in PR.removed_views(REM_tg, "life-cycle requirement (PlasmoGEM)")
    # thermal-profiling engagement counts are interaction-view columns in P. falciparum
    assert "interaction" in PR.removed_views(REM_pf, "drug-target engagement")
    # T. gondii is unchanged by the organism rows
    assert REM_tg.drop(columns="organism").equals(PR.source_removal().drop(columns="organism"))


def test_single_class_catalogue_types_become_member_vs_non_member():
    ids = np.array([f"G{i}" for i in range(50)])
    L = pd.DataFrame({"gene_id": list(ids[:12]) + list(ids[:30]) + list(ids[30:40]),
                      "type": ["palmitoylated"] * 12 + ["compartment"] * 30 + ["compartment"] * 10,
                      "label": ["palmitoylated (P. falciparum)"] * 12 + ["hyperLOPIT location (P. falciparum schizont)"] * 30
                      + ["compartment (papers)"] * 10,
                      "value": ["palmitoylated"] * 12 + ["nucleus"] * 15 + ["mitochondrion"] * 15 + ["PVM"] * 10})
    T = PR.targets(L, ids)
    assert T["palmitoylated"]["kind"] == "pos" and len(T["palmitoylated"]["sets"]) == 12
    rows, Y, names = PR.setup(T["palmitoylated"], np.arange(50))
    assert names == ["member", "non-member"] and Y[:, 0].sum() == 12 and len(rows) == 50
    # compartment: the measured hyperLOPIT rows only, the papers class is not a target
    assert set().union(*T["compartment"]["sets"].values()) == {"nucleus", "mitochondrion"}
    assert len(T["compartment"]["sets"]) == 30


def test_family_table_keeps_paralogues_in_one_fold(tmp_path):
    d = _fixture(tmp_path)
    G, _, _ = PR.load_inputs(str(d))
    ids = G.index.astype(str).to_numpy()
    fam = np.array([f"OG6_{i // 6}" for i in range(len(ids))], object); fam[::7] = ""
    pd.DataFrame({"gene_id": ids, "family": fam}).to_parquet(d / "families.parquet")
    F = PR.gene_families(None, str(d / "families.parquet"), ids)
    assert (F[::7] == ids[::7]).all()                                    # no family -> its own family
    from parascape.infer_benchmark import family_folds
    fo = family_folds(F, PR.NFOLD, 0)
    assert pd.DataFrame({"f": F, "fold": fo}).groupby("f").fold.nunique().max() == 1
    out = d / "out"
    S = PR.score(str(d), str(d / "labels.parquet"), None, str(out), organism="pf", perms=60,
                 removal=str(d / "removal.tsv"), families=str(d / "families.parquet"))
    sig = S[(S.row == "signal") & (S.type == "compartment")].iloc[0]
    assert sig.auroc_mean > 0.9 and sig.q_auroc < 0.05 and (S.organism == "pf").all()


def test_inputs_chromatin_view_subtracts_the_input(tmp_path):
    from parascape import predictiveness_inputs as PI
    st = tmp_path / "chromatin" / "PRJTEST"; st.mkdir(parents=True)
    ids = [f"PF3D7_{i:07d}" for i in range(6)]
    X = pd.DataFrame({"gene_id": ids, "S1_HP1_ChIP": [5, 6, 7, 8, 9, 10], "S2_HP1_Input": [4, 4, 4, 4, 4, 4],
                      "S3_F12_40_hpi": [1, 1, 1, 1, 1, 1], "S4_GFP_ChIP": [3, 3, 3, 3, 3, 3],
                      "S5_AP2_in_a_line_IP": [4, 4, 4, 4, 4, 4]})
    X.to_csv(st / "promoter_log2cpm.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": ["S1", "S2", "S3", "S4", "S5"], "role": ["signal", "signal", "signal", "control", "signal"],
                  "library_strategy": ["ChIP-Seq", "ChIP-Seq", "RNA-Seq", "ChIP-Seq", "ChIP-Seq"]}).to_csv(
        st / "runs.tsv", sep="\t", index=False)
    (st / "done.json").write_text("{}")
    no = tmp_path / "chromatin" / "PRJNOINPUT"; no.mkdir()
    X[["gene_id", "S1_HP1_ChIP"]].to_csv(no / "promoter_log2cpm.tsv", sep="\t", index=False)
    (no / "done.json").write_text("{}")
    V, prov = PI.chromatin_view(str(tmp_path / "chromatin"), ids)
    # input, control, an RNA-seq run stored as ChIP, and a study without input are all dropped
    assert list(V.columns) == ["chip__PRJTEST__S1_HP1_ChIP", "chip__PRJTEST__S5_AP2_in_a_line_IP"]
    assert V.iloc[:, 0].tolist() == pytest.approx([1.5, 2.5, 3.5, 4.5, 5.5, 6.5])   # minus mean(4, 3)
    assert prov[0]["n_input"] == 2


def test_no_results_of_both_catalogues_are_never_called():
    """Every class that reports a negative test result in the T. gondii or P. falciparum catalogue is in NO_CALL."""
    neg = {"not host-facing", "no defect", "not responsive", "not synthetic-lethal", "no effect", "no change",
           "not enriched", "tested, not engaged", "none predicted", "no stage bias", "no excess"}
    assert neg <= PR.NO_CALL
    for org in ("tg", "pf"):
        L = pd.read_parquet(os.path.join(PR.DATA, "label_types", f"{org}_label_types.parquet"))
        vals = set(L["value"].astype(str))
        flagged = {v for v in vals if v.lower().startswith(("not ", "no ", "tested, not"))}
        assert flagged <= PR.NO_CALL, (org, flagged - PR.NO_CALL)
