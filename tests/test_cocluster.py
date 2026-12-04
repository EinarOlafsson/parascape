import copy

import numpy as np
import pytest

from parascape import cocluster as cc

KW = dict(b0=200, b_max=2000, h=20, rounds=(200, 800), block=100)


def _synthetic(seed=0, n=300, k=40, plant=True):
    """Clusterings with a planted set S, a planted gene, a huge cluster and unclustered genes."""
    rng = np.random.default_rng(seed)
    S = np.arange(10, 30)
    planted, huge_gene, never = 0, 1, 2
    cl = np.empty((n, k), np.int32)
    for j in range(k):
        c = rng.integers(1, 11, n)  # ten small clusters 1..10
        c[rng.random(n) < 0.5] = 0  # one huge cluster 0 holding about half the genes
        c[huge_gene] = 0
        if plant and j < int(0.8 * k):  # S sits together, with the planted gene, in most clusterings
            c[S] = 11
            c[planted] = 11
        c[rng.random(n) < 0.05] = -1
        c[never] = -1
        cl[:, j] = c
    return cl, S, planted, huge_gene, never


def test_matrix_matches_brute_force():
    cl, *_ = _synthetic(n=60, k=7)
    C = cc.cocluster_matrix(cl, chunk=3)
    brute = sum(((c[:, None] == c[None, :]) & (c[:, None] >= 0)).astype(np.float32) for c in cl.T)
    np.testing.assert_array_equal(C, brute)
    np.testing.assert_array_equal(np.diag(C), (cl >= 0).sum(1))


def test_planted_gene_called_and_share_definition():
    cl, S, planted, huge_gene, never = _synthetic()
    C = cc.cocluster_matrix(cl)
    elig = np.flatnonzero(np.diag(C) > 0)
    r = cc.category_test(C, S, elig, seed=[1], **KW)
    # observed share by the definition, computed directly
    g = planted
    shares = [((cl[S, j] == cl[g, j]).sum()) / len(S) for j in range(cl.shape[1]) if cl[g, j] >= 0]
    assert r["observed"][g] == pytest.approx(np.mean(shares))
    m = S[0]  # a member: itself excluded from numerator and denominator
    sh_m = [((cl[S, j] == cl[m, j]).sum() - 1) / (len(S) - 1) for j in range(cl.shape[1]) if cl[m, j] >= 0]
    assert r["observed"][m] == pytest.approx(np.mean(sh_m))
    assert r["p"][g] <= 1.0 / (KW["b_max"] + 1) + 1e-12
    assert r["shuffles"][g] == KW["b_max"] and r["exceed"][g] == 0
    assert r["q"][g] < 0.05 and r["fold"][g] > 3
    assert np.isnan(r["p"][never]) and r["coverage"][never] == 0
    # Besag-Clifford: most genes stop at b0 once they have h exceedances
    assert np.median(r["shuffles"][elig]) == KW["b0"]
    assert r["shuffles"].max() <= KW["b_max"]


def test_random_gene_set_gives_uniformish_p_and_size_is_not_called():
    # no planted structure: a random set T is exchangeable with the null sets
    cl, S, planted, huge_gene, never = _synthetic(seed=3, plant=False)
    C = cc.cocluster_matrix(cl)
    elig = np.flatnonzero(np.diag(C) > 0)
    # p of a fixed gene over many random sets (one set makes all genes' p correlated)
    kw = dict(KW, b_max=KW["b0"], rounds=())
    genes = elig[[5, 50, 120, 200, 260]]
    ps = []
    for t in range(40):
        T = np.random.default_rng(100 + t).choice(elig, 25, replace=False)
        ps.append(cc.category_test(C, T, elig, seed=[t], **kw)["p"][genes])
    ps = np.concatenate(ps)
    assert 0.4 < ps.mean() < 0.6
    assert np.mean(ps <= 0.05) < 0.1
    rng = np.random.default_rng(9)
    T = rng.choice(np.setdiff1d(elig, [huge_gene]), 25, replace=False)
    r = cc.category_test(C, T, elig, seed=[2], **KW)
    # the gene that always sits in the huge cluster has a large share but an equally large null
    assert r["observed"][huge_gene] > 0.3
    assert r["null_mean"][huge_gene] > 0.3
    assert r["p"][huge_gene] > 0.05


def test_deterministic_with_seed_and_restart_safe():
    cl, S, *_ = _synthetic(seed=5)
    C = cc.cocluster_matrix(cl)
    elig = np.flatnonzero(np.diag(C) > 0)
    a = cc.category_test(C, S, elig, seed=[7], **KW)
    b = cc.category_test(C, S, elig, seed=[7], **KW)
    for k in ("p", "null_mean", "shuffles", "exceed"):
        np.testing.assert_array_equal(a[k], b[k])
    c = cc.category_test(C, S, elig, seed=[8], **KW)
    assert not np.array_equal(a["null_mean"], c["null_mean"])
    # resume from the checkpoint after the first round gives the same answer
    saved = []
    cc.category_test(C, S, elig, seed=[7], checkpoint=lambda st: saved.append(copy.deepcopy(st)), **KW)
    assert saved[0]["done"] == KW["b0"]
    d = cc.category_test(C, S, elig, seed=[7], state=copy.deepcopy(saved[0]), **KW)
    for k in ("p", "null_mean", "null_sd", "shuffles", "exceed"):
        np.testing.assert_array_equal(a[k], d[k])


def test_run_label_writes_file(tmp_path):
    import gzip
    import json
    cl, S, planted, *_ = _synthetic(seed=4)
    C = cc.cocluster_matrix(cl)
    elig = np.flatnonzero(np.diag(C) > 0)
    known = -np.ones(cl.shape[0], int)
    known[S] = 0
    known[200:205] = 1  # too small, skipped
    lab = {"name": "host-facing (papers)", "values": ["host-facing", "tiny"], "known": known.tolist()}
    out = cc.run_label(C, lab, tmp_path, elig, n_clusterings=cl.shape[1], log=lambda s: None, **KW)
    doc = json.load(gzip.open(out, "rt"))
    assert [c["value"] for c in doc["categories"]] == [0]
    assert str(planted) in doc["top"] and doc["top"][str(planted)][0][0] == 0
    assert len(doc["categories"][0]["shuffles"]) == cl.shape[0]
    assert not list((tmp_path / "_parts" / doc["key"]).glob("*.state.npz"))
    # second call skips
    assert cc.run_label(C, lab, tmp_path, elig, log=lambda s: None, **KW) == out


@pytest.mark.parametrize("m", [5, 40])
def test_random_sets_are_sets_of_eligible_genes(m):
    elig = np.arange(3, 400, 2)
    R = cc._random_sets(np.random.SeedSequence([1, 2]), 300, elig, m)
    assert R.shape == (300, m)
    assert all(len(set(r)) == m for r in R)
    assert np.isin(R, elig).all()
    np.testing.assert_array_equal(R, cc._random_sets(np.random.SeedSequence([1, 2]), 300, elig, m))
