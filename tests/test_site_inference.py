import numpy as np

from parascape import site_inference as SI


def _toy(seed=0, n_clu=10, per=30, known_share=0.5, purity=0.9):
    rng = np.random.default_rng(seed)
    cl = np.repeat(np.arange(n_clu), per)
    truth = np.array([f"v{c % 4}" for c in cl], dtype=object)
    flip = rng.random(len(cl)) > purity
    truth[flip] = rng.choice(["v0", "v1", "v2", "v3"], flip.sum())
    vals = truth.copy()
    vals[rng.random(len(cl)) > known_share] = None
    return cl, vals, truth


def test_unknown_genes_get_their_cluster_value():
    cl, vals, truth = _toy()
    r = SI.infer_label(cl, vals)
    names = r["values"]
    u = np.flatnonzero(r["inf"] >= 0)
    assert u.size > 0
    assert all(vals[i] is None for i in u)                      # only unknown genes are called
    called = np.array([names[i] for i in r["inf"][u]])
    expected = np.array([f"v{c % 4}" for c in cl[u]])
    assert (called == expected).mean() > 0.95


def test_known_genes_are_kept_and_never_inferred():
    cl, vals, _ = _toy()
    r = SI.infer_label(cl, vals)
    k = np.array([v is not None for v in vals])
    assert (r["known"][k] >= 0).all() and (r["known"][~k] == -1).all()
    assert (r["inf"][k] == -1).all()


def test_confidence_is_calibrated_and_bounded():
    cl, vals, truth = _toy(purity=0.7)
    r = SI.infer_label(cl, vals)
    c = r["conf"][r["inf"] >= 0]
    assert np.all((c >= 0) & (c <= 1))
    # calibration: mean confidence close to the accuracy of the calls against the truth
    u = np.flatnonzero(r["inf"] >= 0)
    acc = (np.array([r["values"][i] for i in r["inf"][u]]) == truth[u]).mean()
    assert abs(c.mean() - acc) < 0.12


def test_unclustered_and_thin_clusters_get_no_call():
    cl, vals, _ = _toy()
    cl = cl.copy()
    cl[:30] = -1
    r = SI.infer_label(cl, vals, min_known=3)
    assert (r["inf"][:30] == -1).all()
    cl2 = np.arange(len(vals))                                   # every gene its own cluster
    r2 = SI.infer_label(cl2, vals)
    assert (r2["inf"] == -1).all()


def test_too_few_hidden_calls_means_no_inference():
    cl = np.repeat([0, 1], 5)
    vals = np.array(["a", "a", "a", None, None, "b", "b", "b", None, None], dtype=object)
    r = SI.infer_label(cl, vals, min_calibration=20)
    assert (r["inf"] == -1).all()
    assert "fewer than" in r["calibration"]["status"]


def test_positive_only_label_calls_enriched_clusters_only():
    rng = np.random.default_rng(1)
    cl = np.repeat(np.arange(20), 40)
    vals = np.full(len(cl), None, dtype=object)
    hot = cl < 2                                                 # two host-facing clusters
    vals[hot & (rng.random(len(cl)) < 0.6)] = "host-facing"
    vals[~hot & (rng.random(len(cl)) < 0.01)] = "host-facing"
    r = SI.infer_label(cl, vals)
    called = np.flatnonzero(r["inf"] == 0)
    assert called.size > 0 and set(np.unique(cl[called])) <= {0, 1}
    assert np.all((r["conf"][called] > 0) & (r["conf"][called] <= 1))


def test_compact_form():
    cl, vals, _ = _toy()
    c = SI.compact(SI.infer_label(cl, vals))
    assert len(c["i"]) == len(cl) and len(c["c"]) == len(cl)
    assert all(-1 <= x <= 100 for x in c["c"])


def test_positive_only_with_no_cluster_above_the_bar_calls_nothing():
    """Every positive sits in clusters where every member is already positive: nothing to call, no error."""
    cl = np.repeat(np.arange(10), 10)
    v = np.array(["pos" if c < 3 else None for c in cl], dtype=object)
    r = SI.infer_label(cl, v, min_calibration=5)
    assert (r["inf"] == -1).all() and r["calibration"]["status"].startswith("calibrated")
