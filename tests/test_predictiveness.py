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
    R, GL = PR.calls(str(d), str(d / "labels.parquet"), None, str(out), perms=40, removal=str(d / "removal.tsv"))
    r = R.set_index("type").loc["compartment"]
    L = pd.read_parquet(d / "labels.parquet")
    assert r.testable and r.significant and r.embedding == "signal"
    assert r.n_known == len(L) and r.n_candidates == 360 - len(L)
    assert r["new_0.9"] <= r["new_0.8"] <= r["new_0.7"] <= r.n_candidates
    assert r["new_0.9"] >= 0.8 * r.n_candidates                       # the classes are well separated
    assert len(r["precision_folds_0.9"].split()) == PR.NFOLD and r["precision_mean_0.9"] >= 0.9
    # every call is an unlabelled gene, its precision passes the level it is listed at, and the class is right
    assert not set(GL.gene_id) & set(L.gene_id)
    assert (GL.estimated_precision >= GL.min_precision_passed).all()
    truth = dict(zip([f"G{i:04d}" for i in range(360)], np.repeat(["apicoplast", "micronemes", "nucleus"], 120)))
    top = GL[GL.min_precision_passed == 0.9]
    assert (top.label_class == top.gene_id.map(truth)).mean() >= 0.9
    assert (out / "calls_tg_summary.csv").exists() and (out / "calls_tg_genes.csv").exists()


def test_calls_on_a_noise_embedding_are_not_significant(tmp_path):
    d = _fixture(tmp_path)
    R, GL = PR.calls(str(d), str(d / "labels.parquet"), None, str(d / "out"), perms=40, removal=str(d / "removal.tsv"))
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
    summ, calls = r
    assert summ["open_world"] and summ["n_candidates"] == n - len(sets)
    assert set(calls.label_class) <= {"tight"}
    assert set(calls.gene_id.astype(int)) <= {27, 28, 29}               # only the unlabelled genes of cluster 0
    S, Y, names = PR.setup_open(dict(kind="cls", sets=sets), genes)
    assert names[-1] == PR.NO_LABEL and Y[:, -1].sum() == n - len(sets) and len(Y) == n
