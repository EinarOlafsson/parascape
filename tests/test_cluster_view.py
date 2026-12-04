"""The Clusters view: layout, enrichment, layers -- and the browser port held equal to the Python."""
import json
import os
import shutil
import subprocess

import numpy as np
import pytest
from scipy.spatial.distance import pdist
from scipy.stats import hypergeom, spearmanr

from parascape import cluster_view as CV

JS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "parascape", "web", "cluster_view.js")
NODE = shutil.which("node") or next((p for p in (os.path.expanduser("~/anaconda3/envs/spacr-cloudflare/bin/node"),)
                                     if os.path.exists(p)), None)


def _synthetic(seed=0, sizes=(400, 180, 90, 60, 33, 12, 5, 2, 1), nv=5, n_none=40):
    r = np.random.default_rng(seed)
    cl = np.concatenate([np.full(s, i) for i, s in enumerate(sizes)] + [np.full(n_none, -1)])
    cl = np.where(cl >= 0, cl * 3 + 1, -1)            # ids not 0..C-1
    x = np.empty(len(cl))
    y = np.empty(len(cl))
    for c in np.unique(cl):
        i = cl == c
        x[i] = r.normal(c, 1.0, i.sum())
        y[i] = r.normal(-c, 0.6, i.sum())
    x[r.random(len(cl)) < 0.01] = np.nan               # unmapped genes
    known = r.integers(0, nv, len(cl))                 # value nv-1 random, value 0 planted below
    known[(cl == 4) & (r.random(len(cl)) < 0.7)] = 0
    known[r.random(len(cl)) < 0.4] = -1
    return cl, x, y, known, nv


# ---------------------------------------------------------------- enrichment

def test_planted_enrichment_found_random_not():
    cl, x, y, known, nv = _synthetic()
    e = CV.enrichment(cl, known, nv)
    c = int(np.flatnonzero(e["ids"] == 4)[0])
    assert e["fold"][c, 0] > 1.8 and e["conf"][c, 0] > 0.999
    big = e["k"] >= 10
    rand = nv - 1
    assert (e["conf"][big, rand] < 0.95).all()
    assert e["K"] == int(((cl >= 0) & (known >= 0)).sum())


def test_hypergeom_matches_scipy_and_js():
    cases = [(a, K, Kv, k) for K, Kv, k in ((50, 10, 8), (8140, 1262, 300), (3827, 31, 120), (2000, 900, 546),
                                             (20, 20, 5), (100, 1, 1), (5000, 2500, 2500))
             for a in sorted({0, 1, 2, k // 4, k // 2, min(k, Kv), min(k, Kv) + 1, max(0, k - (K - Kv))})]
    for a, K, Kv, k in cases:   # the Python uses scipy itself: hypergeom.sf(a-1, K, Kv, k)
        assert 0 <= hypergeom.sf(a - 1, K, Kv, k) <= 1
    if NODE is None:
        pytest.skip("node not available")
    script = ("const {cvHypergeomSf}=require(%r);console.log(JSON.stringify(%s.map(c=>cvHypergeomSf(...c))))"
              % (JS, json.dumps(cases)))
    js = json.loads(subprocess.run([NODE, "-e", script], capture_output=True, text=True, check=True).stdout)
    py = [float(hypergeom.sf(a - 1, K, Kv, k)) for a, K, Kv, k in cases]
    assert np.allclose(js, py, atol=1e-9, rtol=1e-7), max(abs(np.array(js) - py))


def test_bh_monotone_in_p_and_untested():
    cl, x, y, known, nv = _synthetic(3)
    e = CV.enrichment(cl, known, nv)
    t = (e["k"][:, None] > 0) & (e["Kv"][None, :] > 0)
    p, q = e["p"][t], e["q"][t]
    o = np.argsort(p, kind="stable")
    assert (np.diff(q[o]) >= -1e-15).all() and (q >= p - 1e-15).all() and (q <= 1).all()
    assert np.allclose(e["conf"], 1 - e["q"])
    cl2 = cl.copy()
    known2 = np.where(cl2 == 1, -1, known)              # cluster 1 has no known member
    e2 = CV.enrichment(cl2, known2, nv)
    c = int(np.flatnonzero(e2["ids"] == 1)[0])
    assert (e2["fold"][c] == 0).all() and (e2["p"][c] == 1).all() and e2["k"][c] == 0


def test_layers_combine_categories_histograms():
    cl, x, y, known, nv = _synthetic()
    e = CV.enrichment(cl, known, nv)
    L0 = CV.layer(cl, e, 0, 2.0, 0.95)
    assert set(np.unique(cl[L0])) == {4}
    assert (np.diff(L0) > 0).all()
    assert len(CV.layer(cl, e, 0, 2.0, 0.95, min_known=10 ** 6)) == 0
    a, b, m = np.array([1, 2, 3, 5, 8]), np.array([2, 3, 5, 7]), np.array([3])
    assert CV.combine([a, b], [m]).tolist() == [2, 5]
    assert CV.combine([a]).tolist() == a.tolist()
    assert CV.combine([], [m]).tolist() == []
    ec = CV.enriched_categories(e, 2.0, 0.95)
    assert ec["count"][0] == 1 and ec["best_fold"][0] == e["fold"][np.flatnonzero(e["ids"] == 4)[0], 0]
    h = CV.histograms(e, 0)
    assert h["fold"].sum() == (e["k"] > 0).sum() == h["conf"].sum()
    assert len(h["fold"]) == len(CV.FOLD_EDGES) - 1 and len(h["conf"]) == len(CV.CONF_EDGES) - 1


# ---------------------------------------------------------------- layout

def test_layout_geometry():
    cl, x, y, known, nv = _synthetic(1)
    L = CV.round_grid_layout(cl, x, y)
    ok = (cl >= 0) & np.isfinite(x)
    assert np.isnan(L["u"][~ok]).all() and np.isfinite(L["u"][ok]).all()
    P = np.c_[L["u"], L["v"]][ok]
    assert len(np.unique(P.round(9), axis=0)) == len(P)                        # one gene per anchor
    for c_i, c in enumerate(L["ids"]):
        i = ok & (cl == c)
        assert L["n"][c_i] == i.sum()
        d = np.hypot(L["u"][i] - L["cx"][c_i], L["v"][i] - L["cy"][c_i])
        assert (d <= L["r"][c_i] + 1e-9).all()                                 # inside its disc
        if L["n"][c_i] >= 30:                                                  # area proportional to size
            assert abs(np.pi * L["r"][c_i] ** 2 / (L["n"][c_i] * CV.SQ3H) - 1) < 0.15
    C = len(L["ids"])
    for s in range(C):
        for t in range(s + 1, C):
            assert np.hypot(L["cx"][s] - L["cx"][t], L["cy"][s] - L["cy"][t]) >= L["r"][s] + L["r"][t]
    big = int(np.argmax(L["n"]))
    assert L["cx"][big] == 0 and L["cy"][big] == 0
    dist = np.hypot(L["cx"], L["cy"])
    assert dist[big] == dist.min()
    # compact: all discs inside a circle not much larger than the total area needs
    extent = (dist + L["r"]).max()
    assert extent ** 2 < 3.0 * ((L["r"] + 0.5 + CV.GAP / 2) ** 2).sum()   # padded discs, density > 1/3


def test_layout_keeps_internal_structure():
    r = np.random.default_rng(5)
    n = 250
    t = r.random(n) * 2 * np.pi
    rad = np.sqrt(r.random(n))
    x, y = rad * np.cos(t), rad * np.sin(t)
    L = CV.round_grid_layout(np.zeros(n, int), x, y)
    rho = spearmanr(pdist(np.c_[x, y]), pdist(np.c_[L["u"], L["v"]])).statistic
    assert rho > 0.7, rho
    # deterministic, and independent of a shift and a scale of the map
    L2 = CV.round_grid_layout(np.zeros(n, int), 3 * x + 10, 3 * y - 4)
    assert np.array_equal(L["u"], L2["u"]) and np.array_equal(L["v"], L2["v"])


# ---------------------------------------------------------------- the browser port

def _py_all(cl, x, y, known, nv):
    L = CV.round_grid_layout(cl, x, y)
    e = CV.enrichment(cl, known, nv)
    layers = [CV.layer(cl, e, v, 1.5, 0.9).tolist() for v in range(nv)]
    ec = CV.enriched_categories(e, 1.5, 0.9)
    hs = [CV.histograms(e, v) for v in range(nv)]
    return L, e, layers, ec, hs


@pytest.mark.skipif(NODE is None, reason="node not available")
def test_js_equals_python(tmp_path):
    cases = [_synthetic(s) for s in (0, 1, 2)]
    r = np.random.default_rng(9)                          # many small clusters, ties in the map
    cl = r.integers(-1, 60, 3000)
    cases.append((cl, np.round(r.normal(size=3000), 1), np.round(r.normal(size=3000), 1),
                  np.where(r.random(3000) < .5, r.integers(0, 9, 3000), -1), 9))
    cases.append((np.zeros(1, int), np.zeros(1), np.zeros(1), np.zeros(1, int), 1))
    payload = [{"cl": c.tolist(), "x": [None if not np.isfinite(v) else v for v in x],
                "y": [None if not np.isfinite(v) else v for v in y], "known": k.tolist(), "nv": nv}
               for c, x, y, k, nv in cases]
    f = tmp_path / "cases.json"
    f.write_text(json.dumps(payload))
    script = ("const M=require(%r);const C=require(%r);const A=a=>Array.from(a,v=>Number.isFinite(v)?v:null);"
              "console.log(JSON.stringify(C.map(c=>{const x=c.x.map(v=>v===null?NaN:v),y=c.y.map(v=>v===null?NaN:v);"
              "const L=M.cvLayout(c.cl,x,y),e=M.cvEnrichment(c.cl,c.known,c.nv);const R=[...Array(c.nv).keys()];"
              "return {u:A(L.u),v:A(L.v),ids:A(L.ids),n:A(L.n),cx:A(L.cx),cy:A(L.cy),r:A(L.r),"
              "eids:A(e.ids),k:A(e.k),a:A(e.a),fold:A(e.fold),p:A(e.p),q:A(e.q),"
              "layers:R.map(v=>A(M.cvLayer(c.cl,e,v,1.5,0.9))),ec:M.cvEnrichedCategories(e,1.5,0.9),"
              "hf:R.map(v=>A(M.cvHistograms(e,v).fold)),hc:R.map(v=>A(M.cvHistograms(e,v).conf))}})))"
              % (JS, str(f)))
    res = json.loads(subprocess.run([NODE, "-e", script], capture_output=True, text=True, check=True).stdout)
    for (cl, x, y, known, nv), js in zip(cases, res):
        L, e, layers, ec, hs = _py_all(cl, x, y, known, nv)
        nan = lambda a: np.array([np.nan if v is None else v for v in a], float)
        for key in ("u", "v", "cx", "cy", "r"):
            assert np.array_equal(L[key], nan(js[key]), equal_nan=True), key       # bit for bit
        assert L["ids"].tolist() == js["ids"] and L["n"].tolist() == js["n"]
        assert e["ids"].tolist() == js["eids"] and e["k"].tolist() == js["k"]
        assert e["a"].ravel().tolist() == js["a"]
        assert np.array_equal(e["fold"].ravel(), np.array(js["fold"]))
        assert np.allclose(e["p"].ravel(), js["p"], atol=1e-9, rtol=0)
        assert np.allclose(e["q"].ravel(), js["q"], atol=1e-9, rtol=0)
        assert layers == js["layers"]
        assert ec["count"].tolist() == list(js["ec"]["count"].values())
        assert np.array_equal(ec["best_fold"], np.array(list(js["ec"]["best_fold"].values()), float))
        assert [h["fold"].tolist() for h in hs] == js["hf"] and [h["conf"].tolist() for h in hs] == js["hc"]


# ---------------------------------------------------------------- real data (skipped when absent)

REAL = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"


@pytest.mark.skipif(NODE is None or not (os.path.exists(REAL) and os.path.exists(NODES)), reason="no real data")
def test_real_data_parity_and_speed(tmp_path):
    import pandas as pd
    genes = pd.read_parquet(NODES, columns=["gene_id", "lopit_unified"])
    g = pd.read_csv(os.path.join(REAL, "genes.csv")).set_index("gene_id")
    m = pd.read_csv(os.path.join(REAL, "map.csv")).set_index("gene_id")
    cl = g["cluster"].reindex(genes["gene_id"]).fillna(-1).astype(int).to_numpy()
    x = m["x"].reindex(genes["gene_id"]).to_numpy(float)
    y = m["y"].reindex(genes["gene_id"]).to_numpy(float)
    vals = sorted(genes["lopit_unified"].dropna().unique())
    known = genes["lopit_unified"].map({v: i for i, v in enumerate(vals)}).fillna(-1).astype(int).to_numpy()
    f = tmp_path / "real.json"
    fin = lambda a: [v if np.isfinite(v) else None for v in a.tolist()]
    f.write_text(json.dumps({"cl": cl.tolist(), "x": fin(x), "y": fin(y), "known": known.tolist(),
                             "nv": len(vals)}))
    script = ("const M=require(%r);const c=require(%r);const t=process.hrtime.bigint();"
              "const x=c.x.map(v=>v===null?NaN:v),y=c.y.map(v=>v===null?NaN:v);"
              "const L=M.cvLayout(c.cl,x,y),e=M.cvEnrichment(c.cl,c.known,c.nv);"
              "const ms=Number(process.hrtime.bigint()-t)/1e6;"
              "console.log(JSON.stringify({ms,u:Array.from(L.u,v=>Number.isFinite(v)?v:null),v:Array.from(L.v,v=>Number.isFinite(v)?v:null),q:Array.from(e.q)}))" % (JS, str(f)))
    js = json.loads(subprocess.run([NODE, "-e", script], capture_output=True, text=True, check=True).stdout)
    L = CV.round_grid_layout(cl, x, y)
    e = CV.enrichment(cl, known, len(vals))
    nan = lambda a: np.array([np.nan if v is None else v for v in a], float)
    assert np.array_equal(L["u"], nan(js["u"]), equal_nan=True)
    assert np.array_equal(L["v"], nan(js["v"]), equal_nan=True)
    assert np.allclose(e["q"].ravel(), js["q"], atol=1e-9)
    assert js["ms"] < 1000, js["ms"]
