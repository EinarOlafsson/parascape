"""Cluster all information (parascape/cluster_all.py): what is a feature, the views, the reading."""
import numpy as np
import pandas as pd
import pytest

from parascape import cluster_all as CA


def test_labels_counts_names_and_non_feature_slots_never_make_a_cluster():
    nodes = pd.DataFrame({"gene_id": ["a", "b"], "lit_n_papers": [1.0, 2.0], "n_publications": [3, 4],
                          "has_ec": [1.0, 0.0], "string_module_measured": ["x", None], "n_holes": [1, 2],
                          "fit_invitro_hff": [0.1, 0.2]})
    out = CA.excluded_columns(nodes)
    for c in ("gene_id", "lit_n_papers", "n_publications", "has_ec", "string_module_measured", "n_holes"):
        assert c in out, c
    assert "fit_invitro_hff" not in out


def test_views_group_columns_by_kind_and_drop_sparse_constant_and_excluded():
    rng = np.random.default_rng(0)
    n = 200
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(n)],
                          "fit_invitro_hff": rng.normal(size=n),
                          "lit_n_papers": rng.normal(size=n),
                          "fit_ifng": np.r_[rng.normal(size=20), [np.nan] * (n - 20)],
                          "fit_invivo_brain": np.ones(n)})
    views = CA.feature_views(nodes)
    assert views == {"fitness": ["fit_invitro_hff"]}
    assert CA.feature_views(nodes, exclude=["fit_invitro_hff"]) == {}


def test_default_weights_are_e15_where_tested_and_a_half_elsewhere():
    w = CA.default_weights(["transcript", "fitness", "place", "esm", "domain"])
    assert w == {"transcript": 2.0, "fitness": 0.0, "place": 0.5, "esm": 1.5, "domain": 0.5}


def test_view_choices():
    avail = ["transcript", "place", "fitness", "esm", "interaction"]
    assert CA.choose_views(avail, "all") == avail
    assert CA.choose_views(avail, "relevant") == ["transcript", "esm", "interaction"]
    assert CA.choose_views(avail, "cell-cycle phase") == ["transcript", "interaction"]
    assert CA.choose_views(avail, ["place", "esm"]) == ["place", "esm"]
    with pytest.raises(ValueError):
        CA.choose_views(avail, ["nonsense"])
    with pytest.raises(ValueError):
        CA.choose_views(avail, "nonsense")


@pytest.fixture()
def planted(monkeypatch):
    """300 genes in three groups that differ in the 'transcript' view only; 'translation' is noise.

    Noise columns are few here. Since 2026-12-31 the profile does no PCA and no whitening, so a noise
    column no longer gets a direction of its own scaled up to the spread of the signal; planting signal
    at several strengths against studies of different sizes is instruction 144, not this fixture."""
    monkeypatch.setattr(CA, "_view_of", lambda c: c.split("__")[0] if "__" in c else None)
    rng = np.random.default_rng(1)
    n, g = 300, np.repeat([0, 1, 2], 100)
    centres = rng.normal(scale=3.0, size=(3, 12))
    cols = {f"transcript__{j}": centres[g, j] + 0.1 * rng.normal(size=n) for j in range(12)}
    cols.update({f"translation__{j}": rng.normal(size=n) for j in range(2)})
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(n)], **cols})
    truth = np.array(["alpha", "beta", "gamma"], dtype=object)[g]
    truth[rng.choice(n, 60, replace=False)] = None       # some genes unlabelled
    return nodes, g, truth


def test_planted_groups_are_found_read_and_driven_by_the_right_view(planted):
    from sklearn.metrics import adjusted_rand_score
    nodes, g, truth = planted
    r = CA.cluster_all(nodes, extras={}, expression=(), labels={"planted": truth}, knn=10, resolution=0.3,
                       method="leiden",
                       weights={"translation": 1.0})
    on = r.partition >= 0
    assert on.all()
    assert adjusted_rand_score(g, r.partition) > 0.8
    assert np.nanmin(r.confidence) >= 0 and np.nanmax(r.confidence) <= 1
    top = r.enrichment.sort_values("q").drop_duplicates("cluster")
    assert set(top["class"]) == {"alpha", "beta", "gamma"}
    assert (top["fold_vs_shuffled"] > 1.5).all()
    big = r.table.sort_values("genes", ascending=False).head(3)["cluster"]
    for c in big:
        d = r.drivers[r.drivers["cluster"] == c].set_index("view")["vs_random"]
        assert d["transcript"] > 3 * d["translation"]
    assert list(r.table.columns) == ["cluster", "genes", "cohesion", "known for", "driven by"]
    assert r.genes(nodes["gene_id"]).shape == (300, 3)


def test_shuffled_labels_are_not_called_enriched(planted):
    nodes, g, truth = planted
    r = CA.cluster_all(nodes, extras={}, expression=(), labels={}, knn=10, resolution=0.3, method="leiden")
    rng = np.random.default_rng(3)
    y = truth.copy()
    ok = pd.notna(y)
    y[ok] = rng.permutation(y[ok])
    e = CA.enrichment(r.partition, {"shuffled": y})
    assert len(e) <= 1


def test_enrichment_is_measured_against_the_shuffled_choice_not_against_one():
    # A cluster of 2 labelled genes with a rare class reaches a large raw fold by shape alone.
    part = np.r_[[0, 0], np.ones(198, int)]
    y = np.array(["rare", "rare"] + ["common"] * 190 + ["rare"] * 8, dtype=object)
    e = CA.enrichment(part, {"lab": y}, q_max=1.0)
    row = e[(e["cluster"] == 0) & (e["class"] == "rare")].iloc[0]
    assert row["fold"] == pytest.approx(20.0)
    assert row["fold_vs_shuffled"] < row["fold"]


def test_nothing_left_to_cluster_is_refused(planted):
    nodes, _g, _t = planted
    with pytest.raises(ValueError, match="no information"):
        CA.cluster_all(nodes, extras={}, expression=(), weights={"transcript": 0.0, "translation": 0.0}, labels={})


def test_a_view_its_own_label_was_measured_in_is_flagged(monkeypatch):
    monkeypatch.setattr(CA, "_view_of", lambda c: c.split("__")[0] if "__" in c else None)
    rng = np.random.default_rng(2)
    n = 120
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(n)],
                          **{f"place__{j}": rng.normal(size=n) for j in range(4)}})
    r = CA.cluster_all(nodes, extras={}, expression=(), labels={}, knn=5, resolution=0.5, method="leiden")
    assert "hyperLOPIT niche" in r.settings["labels_among_inputs"]


def test_gene_evidence_points_members_toward_their_cluster_in_the_view_that_made_it(planted):
    nodes, g, truth = planted
    r = CA.cluster_all(nodes, extras={}, expression=(), labels={}, knn=10, resolution=0.3, method="leiden",
                       weights={"translation": 1.0})
    ev = CA.gene_evidence(r, [0, 150, 299])
    t = ev.pivot_table(index="gene", columns="view", values="toward_cluster")
    assert (t["transcript"] > 0.8).all()
    assert (t["transcript"] > t["translation"]).all()


def test_the_rna_seq_run_views_count_as_rna_levels_in_every_choice():
    avail = ["transcript", "place", "rna_contrasts", "esm"]
    assert "rna_contrasts" in CA.choose_views(avail, "relevant")
    assert "rna_contrasts" in CA.choose_views(avail, "cell-cycle phase")
    assert CA.choose_views(avail, ["transcript"]) == ["transcript", "rna_contrasts"]


def test_the_strategy_chosen_on_development_genes_is_the_default():
    assert CA.MIN_COVER == 0.2 and CA.NEW_VIEW_WEIGHT == 0.5 and CA.DEFAULT_EXPRESSION == ("c",)


def test_runs_replace_the_table_expression_and_take_its_weight(planted, monkeypatch):
    from parascape import expression_views as EV
    nodes, g, truth = planted
    X = nodes[[c for c in nodes.columns if c.startswith("transcript__")]].to_numpy(float)
    monkeypatch.setattr(EV, "build", lambda ids, which=(), log=None, **_k: {"rna_contrasts": CA.ExtraView(X, fill=True)})
    r = CA.cluster_all(nodes, extras={}, labels={}, knn=10, resolution=0.3, method="leiden", expression=("c",),
                       weights={"transcript": 1.5})
    assert r.weights["transcript"] == 0.0 and r.weights["rna_contrasts"] == 1.5
    assert "rna_contrasts" in r.views and "transcript" in r.weights


def test_label_transfer_predicts_held_out_families_and_shuffled_labels_do_not(planted):
    """E18: per-label supervised transfer on the clustering's own views, family-held-out, calibrated."""
    nodes, truth, _ = planted
    y = np.array([f"group {t}" for t in truth], dtype=object)
    y[::4] = None                                           # a quarter unknown: these get predictions too
    fam = np.array([f"f{i // 2}" for i in range(len(y))])   # pairs of genes share a family
    out = CA.predict_labels(nodes, {"group": y}, fam, extras={}, expression=())
    assert list(out.columns) == ["gene", "label", "predicted", "confidence", "known", "supported_by"]
    unknown = out["known"].isna().to_numpy()
    # the view that carries the groups backs the calls; the noise view does not
    assert out["supported_by"].str.startswith("RNA levels").mean() > 0.9
    assert out["supported_by"].str.contains("translation").mean() < 0.25
    assert (out.loc[unknown, "predicted"].to_numpy() == np.array([f"group {t}" for t in truth])[unknown]).mean() > 0.9
    known = ~unknown
    assert (out.loc[known, "predicted"] == out.loc[known, "known"]).mean() > 0.9   # out of fold
    assert out["confidence"].between(0, 1).all()
    ys = y.copy()
    ok = pd.notna(ys)
    ys[ok] = np.random.default_rng(3).permutation(ys[ok])
    sh = CA.predict_labels(nodes, {"group": ys}, fam, extras={}, expression=())
    k = sh["known"].notna()
    assert (sh.loc[k, "predicted"] == sh.loc[k, "known"]).mean() < 0.6


def test_leiden_cpm_is_the_default_and_finds_the_planted_groups(planted):
    """Infer benchmark E24: Leiden CPM, resolution 0.005, k 15 is the default."""
    from sklearn.metrics import adjusted_rand_score
    nodes, g, _truth = planted
    assert CA.DEFAULT_METHOD == "leiden_cpm" and CA.RESOLUTION["leiden_cpm"] == 0.005
    assert CA.default_knn() == 15 and CA.default_knn("leiden") == CA.E15_KNN == 10
    d = CA.cluster_all(nodes, extras={}, expression=(), labels={})
    assert d.settings["method"] == "leiden_cpm" and d.settings["knn"] == 15 and d.settings["resolution"] == 0.005
    assert adjusted_rand_score(g, d.partition) > 0.9
    r = CA.cluster_all(nodes, extras={}, expression=(), labels={}, knn=10, resolution=0.3, method="leiden")
    assert r.settings["method"] == "leiden"
    assert adjusted_rand_score(g, r.partition) > 0.9
    lv = CA.cluster_all(nodes, extras={}, expression=(), labels={}, knn=10, resolution=0.3, method="louvain")
    assert lv.settings["method"] == "louvain" and adjusted_rand_score(g, lv.partition) > 0.9
    with pytest.raises(ValueError):
        CA.consensus_partition(np.random.default_rng(0).normal(size=(30, 3)), method="nonsense")


def test_the_profile_is_every_column_no_pca_and_not_whitened():
    """Einar 2026-12-31: no PCA is as good as PCA, so the profile keeps every weighted column and does
    no PCA at all, and that is the default (every column 66.52 against 66.51 for the 99 % PCA, a tie).
    PCA survives as an option: components=0.99 gives the former profile, with whiten=True the first
    published build (`a_whitened424`); whitening scored 49.1 against 66.5."""
    rng = np.random.default_rng(0)
    # 12 columns carrying only 3 real directions, so a 99 % PCA keeps fewer columns than it is given
    X = rng.normal(size=(60, 3)) @ rng.normal(size=(3, 12)) + 0.01 * rng.normal(size=(60, 12))
    blocks = {"transcript": CA.block(X)}
    w = {"transcript": 1.0}
    assert CA.WHITEN is False and CA.COMPONENTS is None
    E, rows = CA.embed(blocks, w)                                   # the default: no PCA
    P, rows_p = CA.embed(blocks, w, components=0.99)                # PCA, unwhitened
    W, rows_w = CA.embed(blocks, w, components=0.99, whiten=True)   # the first published build
    assert len(rows) == len(rows_p) == len(rows_w) == len(X)
    # no PCA: as many columns as the weighted blocks have, and the values are those columns
    assert E.shape[1] == blocks["transcript"].shape[1]
    assert P.shape[1] < E.shape[1] and P.shape == W.shape
    # unwhitened: the components keep their own spreads; whitened: every one is scaled alike
    spread = lambda A: float(np.ptp(A.std(axis=0)) / A.std(axis=0).mean())
    assert spread(P) > 0.1 and spread(W) < 0.01
