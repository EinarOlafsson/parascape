"""parascape.cluster_search: the known-interaction search behind figure 2 and the hyperparameter supplement."""
from __future__ import annotations

import json
import os
import pickle

import numpy as np
import pandas as pd
import pytest

from parascape import cluster_all as CA
from parascape import cluster_search as CS


def _blobs(n_per=30, groups=4, dim=12, seed=0):
    rng = np.random.default_rng(seed)
    centres = rng.normal(0, 4, size=(groups, dim))
    X = np.vstack([c + rng.normal(0, 1, size=(n_per, dim)) for c in centres])
    return X, np.repeat(np.arange(groups), n_per)


def _old_consensus_partition(E, knn, resolution, consensus, seed, method):
    """cluster_all.consensus_partition as it was before the kNN graph and consensus became shared functions."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.sparse import csr_matrix
    from scipy.spatial.distance import squareform
    from sklearn.neighbors import NearestNeighbors
    n = len(E)
    k = min(knn, n - 1)
    _, ind = NearestNeighbors(n_neighbors=k + 1, metric="cosine").fit(E).kneighbors(E)
    r = np.repeat(np.arange(n), k)
    A = csr_matrix((np.ones(len(r)), (r, ind[:, 1:].ravel())), shape=(n, n))
    A = ((A + A.T) > 0).astype(float)
    runs = [CA.METHODS[method](A, resolution, seed + 97 * b) for b in range(max(consensus, 1))]
    C = np.zeros((n, n), np.float32)
    for lab in runs:
        C += lab[:, None] == lab[None, :]
    C /= len(runs)
    if len(runs) == 1:
        part = runs[0]
    else:
        kk = max(int(np.median([len(np.unique(lab)) for lab in runs])), 2)
        D = 1.0 - C
        np.fill_diagonal(D, 0.0)
        part = fcluster(linkage(squareform(D, checks=False), method="average"), t=kk, criterion="maxclust") - 1
    confidence = np.full(n, np.nan)
    for c in np.unique(part):
        m = np.flatnonzero(part == c)
        if len(m) >= 2:
            confidence[m] = (C[np.ix_(m, m)].sum(axis=1) - 1.0) / (len(m) - 1)
    order = np.argsort(-np.bincount(part), kind="stable")
    new = np.empty_like(order)
    new[order] = np.arange(len(order))
    return new[part], confidence


@pytest.mark.parametrize("method,res", [("louvain", 1.0), ("leiden", 1.0), ("leiden_cpm", 0.05)])
def test_consensus_partition_unchanged(method, res):
    X, _ = _blobs()
    old_p, old_c = _old_consensus_partition(X, 8, res, 3, 0, method)
    p, c, _coh = CA.consensus_partition(X, knn=8, resolution=res, consensus=3, seed=0, method=method)
    assert np.array_equal(p, old_p)
    assert np.allclose(c, old_c, equal_nan=True)


def test_consensus_of_runs_matches_partition_rule():
    X, _ = _blobs()
    A = CA.knn_graph(X, 8)
    runs = [CA._leiden(A, 1.0, 97 * b) for b in range(3)]
    p, _c, _coh = CA.consensus_partition(X, knn=8, resolution=1.0, consensus=3, seed=0, method="leiden")
    q = CS.CA.consensus_of_runs(runs)
    assert q.dtype == np.int32 and np.array_equal(q, p)
    assert np.bincount(q)[0] == np.bincount(q).max()            # largest cluster is 0


def _meta(X, truth, seed=0):
    n = len(X)
    rng = np.random.default_rng(seed)
    fin = rng.random(n) < 0.3
    dev = ~fin
    inner = rng.integers(0, 3, n)
    folds = [(dev & (inner != f), dev & (inner == f)) for f in range(3)]
    y = np.array([f"g{t}" for t in truth], object)
    y[rng.random(n) < 0.2] = None
    pairs = []
    for g in np.unique(truth):
        m = np.flatnonzero(truth == g)
        pairs += [(m[i], m[i + 1]) for i in range(0, len(m) - 1, 2)]
    P = np.unique(np.sort(np.array(pairs), axis=1), axis=0)
    return {"ids": np.array([f"G{i}" for i in range(n)], object), "rows": np.arange(n), "labels": {"group": (y, "categorical")},
            "dev": dev, "fin": fin, "folds": folds, "hyp": np.zeros(n, bool), "weights": {},
            "pairs": {CS.PAIR_SETS[0]: P}}


def test_scorer_rewards_the_true_partition():
    X, truth = _blobs()
    S = CS.Scorer(meta=_meta(X, truth))
    good = S.primary(truth.astype(int))
    bad = S.primary(np.random.default_rng(1).permutation(truth).astype(int))
    assert good["pairs_dev"] > bad["pairs_dev"] and good["pairs_dev"] > 0.5
    assert good["sets_dev"] > bad["sets_dev"]
    assert good["f1_heldout"] > bad["f1_heldout"]
    assert good["clusters"] == 4 and good["largest_share"] == pytest.approx(0.25)


def test_grid_search_on_a_tiny_profile(tmp_path):
    X, truth = _blobs()
    d = str(tmp_path)
    np.savez(os.path.join(d, "inputs.npz"), a_whitened424=X.astype(np.float32))
    pickle.dump(_meta(X, truth), open(os.path.join(d, "meta.pkl"), "wb"))
    old = (CS.KNNS, CS.RES_MOD, CS.RES_CPM, CS.RES_LOUV, CS.HDB_MCS, CS.SEEDS_EXTRA, CS.CONSENSUS)
    try:
        CS.KNNS, CS.RES_MOD, CS.RES_CPM, CS.RES_LOUV = (10,), (1.0, 4.0), (0.05,), (1.0,)
        CS.HDB_MCS, CS.SEEDS_EXTRA, CS.CONSENSUS = (10,), (1,), 2
        res = CS.run_grid_search(d, jobs=1, methods=CS.APP_METHODS, inputs=("a_whitened424",), log=lambda *_: None)
    finally:
        CS.KNNS, CS.RES_MOD, CS.RES_CPM, CS.RES_LOUV, CS.HDB_MCS, CS.SEEDS_EXTRA, CS.CONSENSUS = old
    G = pd.read_csv(os.path.join(d, "hyperparameter_grid.csv"))
    assert {"leiden", "leiden_cpm", "louvain", "hdbscan"} <= set(G["method"])
    assert G["chosen"].sum() == 1 and res["winner"] in set(G["set"])
    assert res["baseline"] == CS.BASELINE
    assert os.path.exists(os.path.join(d, "score.DONE"))
    assert json.load(open(os.path.join(d, "results.json")))["winner"] == res["winner"]
    # resumable: a second call reads the finished results
    assert CS.run_grid_search(d, jobs=1, methods=CS.APP_METHODS, inputs=("a_whitened424",))["winner"] == res["winner"]


def test_figure2_helpers():
    X, truth = _blobs()
    m = _meta(X, truth)
    P = CS.known_pairs(m)
    S = CS.cluster_pair_enrichment(truth, P)
    assert (S["pairs_inside"] == S["pairs_inside"].max()).all()       # every pair is inside its own group
    assert (S["enrichment"] > 3).all()
    assert CS.top_enriched_clusters(S, min_pairs=1, n=2) == list(S.sort_values("enrichment", ascending=False).index[:2])
    core = CS.core_members(X, truth, "cosine", k=10)
    assert core.mean() > 0.9
    names = CS.cluster_names(truth, m["labels"])
    assert names == {k: f"g{k}" for k in range(4)}
    C = CS.compact_clusters(truth, core, core, m["labels"], size=(15, 150), min_core=15)
    assert list(C["cluster"]) == [0, 1, 2, 3] and C["enriched"].all() and list(C["value"]) == ["g0", "g1", "g2", "g3"]
    assert CS.short_name("Spliceosome (tgo03040)") == "Spliceosome" and CS.short_name("ribosome_RNP") == "ribosome/RNP"
    assert CS.short_name("2") == "EC 2"
    assert CS.short_name("module 07 (hub TGME49_273520: eukaryotic translation initiation factor)") == \
        "eIF module"


def test_panel_hook_is_importable():
    pytest.importorskip("PySide6")
    from parascape import cluster_all_panel as P
    assert callable(getattr(P.ClusterAllPanel, "search_settings", None))


def test_choose_map_breaks_near_ties_by_trustworthiness():
    import pandas as pd
    from parascape import cluster_search as CS
    Mi = pd.DataFrame({"map": ["a__densMAP__x", "a__MDE__y", "a__UMAP__z", "a__MDE__w"],
                       "method": ["densMAP", "MDE", "UMAP", "MDE"],
                       "map_score_dev": [0.862, 0.858, 0.846, 0.80],
                       "pair_auc_heldout": [0.822, 0.831, 0.812, 0.70],
                       "trustworthiness_30": [0.932, 0.956, 0.966, 0.99]})
    assert CS.choose_map(Mi) == "a__UMAP__z"                # all three within 0.02: the most trustworthy
    Mi.loc[2, "pair_auc_heldout"] = 0.79                      # UMAP no longer a near-tie
    assert CS.choose_map(Mi) == "a__MDE__y"
    Mi.loc[1, "pair_auc_heldout"] = 0.86                      # MDE no longer a near-tie: the leader stays
    assert CS.choose_map(Mi) == "a__densMAP__x"
    Mi.loc[1, "pair_auc_heldout"] = 0.83
    Mi.loc[1, "trustworthiness_30"] = 0.90                    # near-tie, but the leader is more trustworthy
    assert CS.choose_map(Mi) == "a__densMAP__x"
