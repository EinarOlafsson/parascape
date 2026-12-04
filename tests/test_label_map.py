"""Labels on the map (`parascape.label_map`): the reading of the web page View panel, on synthetic page data,
and the app calls held equal, gene for gene, to the web page calls on the real ParaScape clustering."""
import gzip
import json
import os
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest

from parascape import label_map as LM
from parascape import site_inference as SI

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JS = os.path.join(ROOT, "parascape", "web", "site_inference.js")
NODE = shutil.which("node") or next((p for p in (os.path.expanduser("~/anaconda3/envs/spacr-cloudflare/bin/node"),)
                                     if os.path.exists(p)), None)


def write_page_data(root, n=300, seed=0):
    """A small page-data folder: 3 groups of genes, a 4-valued label known on a third of the genes, a
    positive-only label, the paper clustering (the groups) and one grid clustering, two maps, links."""
    rng = np.random.default_rng(seed)
    g = np.repeat([0, 1, 2], n // 3)
    ids = [f"TGME49_{100000 + i}" for i in range(n)]
    xy = np.c_[g * 10 + rng.normal(0, 1, n), rng.normal(0, 1, n)]
    os.makedirs(os.path.join(root, "inference_v2", "clusterings"))
    os.makedirs(os.path.join(root, "inference_v2", "maps"))
    names = [f"GENE{i}" if i % 10 == 0 else None for i in range(n)]
    json.dump({"cols": {"ids": ids, "n": names, "p": ["protein"] * n, "x": xy[:, 0].tolist(), "y": xy[:, 1].tolist(),
                        "x2": (xy[:, 0] * 2).tolist(), "y2": xy[:, 1].tolist()}, "meta": {"genes": n}},
              open(os.path.join(root, "nodes.json"), "w"))
    vals = np.array(["nucleus", "cytosol", "ER", "golgi"], dtype=object)
    true = vals[g]
    known_mask = rng.random(n) < 0.35
    raw = np.where(known_mask, true, None)
    host = np.where((g == 2) & (rng.random(n) < 0.4), "host-facing", None)
    labels = []
    for name, v in (("compartment", raw), ("host-facing", host)):
        r = SI.infer_label(np.full(n, -1), v)
        labels.append({"name": name, "short": name.title(), "evidence": "observed", "values": r["values"],
                       "display": [x.upper() for x in r["values"]], "known": r["known"].tolist(),
                       "sources": [{"name": "A study", "citation": "Doe J. 2020", "pmid": "123", "url": ""}]})
    json.dump({"genes": n, "labels": labels}, open(os.path.join(root, "inference_v2", "labels.json"), "w"))
    cl = g.copy()
    cl[:5] = -1
    for cid, part, meta in (("parascape", cl, {"id": "parascape", "name": "ParaScape clusters", "default": True,
                                               "input": "ParaScape", "algorithm": "ParaScape"}),
                            ("b_pca99__leiden__k15__r4__s0", rng.integers(0, 6, n), None)):
        with gzip.open(os.path.join(root, "inference_v2", "clusterings", cid + ".json.gz"), "wt") as fh:
            json.dump({"meta": meta or LM.meta_from_id(cid), "cl": part.tolist(), "names": {"0": "group zero"}}, fh)
    with gzip.open(os.path.join(root, "inference_v2", "maps", "d_top50__UMAP__n_neighbors30_min_dist0.1.json.gz"),
                   "wt") as fh:
        json.dump({"meta": LM.map_meta_from_id("d_top50__UMAP__n_neighbors30_min_dist0.1"),
                   "x": [None] + rng.normal(0, 1, n - 1).tolist(), "y": [None] + rng.normal(0, 1, n - 1).tolist()}, fh)
    adj = {ids[0]: [{"g": ids[1], "e": {"xlms": 2.0, "coexpression": 1.0}}, {"g": ids[2], "e": {"comention": 4.0}}]}
    json.dump({"adj": adj, "nodes": {}, "meta": {}}, open(os.path.join(root, "network.min.json"), "w"))
    return ids, g, raw


@pytest.fixture()
def page(tmp_path):
    ids, g, raw = write_page_data(str(tmp_path))
    return LM.WebData(str(tmp_path)).load(), g, raw


def test_catalogue_and_presets(page):
    d, g, _raw = page
    assert len(d.ids) == 300 and d.default_clustering_id() == "parascape"
    assert set(d.clusterings) == {"parascape", "b_pca99__leiden__k15__r4__s0"}
    assert d.clusterings["b_pca99__leiden__k15__r4__s0"]["setting"] == "15 neighbours, resolution 4"
    assert {"1a", "alt", "d_top50__UMAP__n_neighbors30_min_dist0.1"} <= set(d.maps)
    lay = d.layout("d_top50__UMAP__n_neighbors30_min_dist0.1")
    assert np.isnan(lay.x[0]) and np.isfinite(lay.x[1:]).all()
    assert (d.clustering("parascape").cl[:5] == -1).all()


def test_calls_are_site_inference_in_the_label_value_order(page):
    d, _g, raw = page
    lab = d.label("compartment")
    cl = d.clustering("parascape").cl
    f = LM.calls(cl, lab)
    r = SI.infer_label(cl, raw)
    assert [lab.values[i] if i >= 0 else None for i in f["inf"]] == [r["values"][i] if i >= 0 else None for i in r["inf"]]
    assert np.allclose(np.nan_to_num(f["conf"], nan=-1), np.nan_to_num(r["conf"], nan=-1))
    assert (f["inf"][:5] == -1).all(), "unclustered genes are never called"
    assert (f["inf"][lab.known >= 0] == -1).all(), "known genes are not inferred"
    # the thresholds reach infer_label: too few hidden-gene calls -> no inference at all
    assert (LM.calls(cl, lab, min_calibration=10 ** 6)["inf"] == -1).all()


def test_toggles_change_the_drawing_state(page):
    d, _g, _raw = page
    lab = d.label("compartment")
    cl = d.clustering("parascape").cl
    f = LM.calls(cl, lab)
    s = LM.ViewState(label=lab.name)
    a = LM.draw_state(s, cl, lab.known, f)
    assert ((a["fill"] >= 0) == (lab.known >= 0)).all()
    assert ((a["ring"] >= 0) == (f["inf"] >= 0)).all()
    assert np.allclose(a["arc"][a["ring"] >= 0], np.maximum(.02, f["c"][a["ring"] >= 0] / 100))
    s.show_confidence = False
    assert (LM.draw_state(s, cl, lab.known, f)["arc"][a["ring"] >= 0] == 1).all()
    s.show_inferred = False
    b = LM.draw_state(s, cl, lab.known, f)
    assert (b["ring"] == -1).all() and (b["cat"][lab.known < 0] == -1).all()
    s.show_inferred, s.show_known = True, False
    c = LM.draw_state(s, cl, lab.known, f)
    assert (c["fill"] == -1).all() and (c["cat"][lab.known >= 0] == -1).all()
    s.show_known, s.min_conf = True, 101
    assert (LM.draw_state(s, cl, lab.known, f)["ring"] == -1).all(), "the floor hides every call"
    s.min_conf, s.hidden, s.pick = 0, {0}, 1
    e = LM.draw_state(s, cl, lab.known, f)
    assert (e["hidden"] == (e["cat"] == 0)).all() and (e["picked"] == (e["cat"] == 1)).all()
    # colour by clusters: the cluster is the category, no rings
    cs = LM.draw_state(LM.ViewState(), cl)
    assert (cs["cat"] == cl).all() and (cs["ring"] == -1).all()


def test_legend_counts_known_plus_inferred(page):
    d, _g, _raw = page
    lab = d.label("compartment")
    c = d.clustering("parascape")
    f = LM.calls(c.cl, lab)
    s = LM.ViewState(label=lab.name)
    rows = LM.legend_rows(s, c.cl, lab, f)
    assert [r["k"] for r in rows] == list(range(len(lab.values))) + [-1]
    assert sum(r["known"] for r in rows[:-1]) == int((lab.known >= 0).sum())
    assert sum(r["inferred"] for r in rows[:-1]) == int((f["inf"] >= 0).sum())
    assert rows[-1]["known"] == len(lab.known) - int((lab.known >= 0).sum()) - int((f["inf"] >= 0).sum())
    cr = LM.legend_rows(LM.ViewState(), c.cl, names=c.names)
    assert cr[-1]["name"] == "not in a cluster" and cr[-1]["known"] == 5
    assert any(r["name"] == "group zero" for r in cr)


def test_card_and_export(page, tmp_path):
    d, _g, _raw = page
    c = d.clustering("parascape")
    cache = LM.CallCache()
    lab = d.label("compartment")
    f = cache.get(c, lab, LM.DEFAULT_CALLING)
    i_known = int(np.flatnonzero(lab.known >= 0)[0])
    i_inf = int(np.flatnonzero(f["inf"] >= 0)[0])
    rows = {r["label"]: r for r in LM.card_rows(i_known, d, c, cache, LM.DEFAULT_CALLING)}
    assert rows["compartment"]["status"] == "known"
    r = {r["label"]: r for r in LM.card_rows(i_inf, d, c, cache, LM.DEFAULT_CALLING, min_conf=100)}["compartment"]
    assert r["status"] == "inferred" and r["confidence"] == f["c"][i_inf] and r["below_floor"] == (f["c"][i_inf] < 100)
    assert LM.card_rows(0, d, c, cache, LM.DEFAULT_CALLING)[0]["status"] in ("known", "no call")
    out = LM.export_calls(d, c, cache, LM.DEFAULT_CALLING, "spec", labels=["compartment"])
    assert list(out.columns) == ["gene_id", "gene_name", "label", "value", "value_shown", "status", "confidence",
                                 "clustering"]
    assert (out["status"] == "known").sum() == int((lab.known >= 0).sum())
    assert (out["status"] == "inferred").sum() == int((f["inf"] >= 0).sum())
    assert out.loc[out["status"] == "known", "confidence"].isna().all()
    assert "min_known 3" in out["clustering"].iloc[0]
    hi = LM.export_calls(d, c, cache, LM.DEFAULT_CALLING, "spec", min_conf=90, labels=["compartment"])
    assert (hi.loc[hi["status"] == "inferred", "confidence"] >= 0.895).all()


def test_partners(page):
    d, _g, _raw = page
    c = d.clustering("parascape")
    lay = d.layout("1a")
    ev = LM.partners(0, "evidence", d, c, lay)
    assert [(j, t) for j, _s, t in ev] == [(2, "comention"), (1, "xlms")]
    assert [j for j, *_ in LM.partners(0, "evidence", d, c, lay, min_types=2)] == [1]
    assert [j for j, *_ in LM.partners(0, "evidence", d, c, lay, types={"coexpression"})] == [1]
    mates = LM.partners(10, "cluster", d, c, lay, max_n=5)
    assert len(mates) == 5 and all(c.cl[j] == c.cl[10] for j, *_ in mates)
    assert LM.partners(10, "profile", d, c, lay) == [], "no profile neighbours without a file or a computed result"
    c.knn = [[[1, 0.9], [2, 0.8]]] * 300
    assert LM.partners(10, "profile", d, c, lay, max_n=1) == [(1, 0.9, "profile")]


def test_gene_set_search(page):
    d, g, _raw = page
    hit, miss = LM.parse_genes("TGME49_100200, 100201;GENE210 nope", d)
    assert hit == [200, 201, 210] and miss == ["nope"]
    res = LM.rank_gene_set(hit, d)
    assert res["clusterings"][0][0] == "parascape", "the genes of one group are together in the paper clustering"
    assert res["maps"][0][0] in ("1a", "alt")


def test_computed_result_is_placed_by_gene_id(page):
    d, _g, _raw = page
    genes = list(reversed(d.ids))[:250] + ["TGME49_999999"]
    part = list(range(250)) + [7]
    res = {"partition": part, "map": {"x": [float(i) for i in range(251)], "y": [0.0] * 251},
           "knn": [[[1, 0.5]]] * 251, "meta": {"cache_key": "ab" * 32,
                                                "spec": {"algorithm": "leiden", "map_method": "UMAP"}}}
    cid, mid = d.add_computed(res, genes, "mine")
    c = d.clustering(cid)
    assert c.cl[d.index[genes[0]]] == 0 and c.cl[d.index[genes[3]]] == 3
    assert (c.cl[:50] == -1).all()
    assert d.layout(mid).x[d.index[genes[2]]] == 2.0
    assert c.knn[d.index[genes[0]]] == [[d.index[genes[1]], 0.5]]


def test_spec_name():
    s = {"algorithm": "leiden_cpm", "feature_step": "a_whitened424", "k": 15, "resolution": 0.005, "consensus": 5,
         "seed": 0, "views": "all", "weights": {}, "exclude_studies": []}
    assert LM.spec_name(s) == ("Leiden (CPM), PCA 99 %, whitened, 15 neighbours, resolution 0.005, 5 runs, seed 0; "
                               "all data")


# ------------------------------------------------------------------ the real web data
@pytest.mark.skipif(not LM.WebData.available(), reason="the web page data are not on this machine")
@pytest.mark.skipif(NODE is None, reason="node not available")
def test_app_calls_equal_the_web_calls_on_the_parascape_clustering(tmp_path):
    """The default view of the app (ParaScape clusters, the web thresholds) calls every label exactly as the
    web page does: the page script `site_inference.js` is run on the same files by node."""
    d = LM.WebData().load()
    c = d.clustering(d.default_clustering_id())
    cases = [{"cl": c.cl.tolist(), "known": lab.known.tolist(), "nv": len(lab.values)} for lab in d.labels]
    f = tmp_path / "cases.json"
    f.write_text(json.dumps(cases))
    script = ("const {siInfer}=require(%r);const C=require(%r);"
              "console.log(JSON.stringify(C.map(c=>{const r=siInfer(c.cl,c.known,c.nv);"
              "return {i:Array.from(r.inf),c:Array.from(r.conf).map(x=>Number.isNaN(x)?-1:Math.round(100*x))}})))"
              % (JS, str(f)))
    web = json.loads(subprocess.run([NODE, "-e", script], capture_output=True, text=True, check=True).stdout)
    cache = LM.CallCache()
    index = json.load(open(os.path.join(d.root, "inference_v2", "clusterings", "index.json")))
    counts = next(m for m in index if m["id"] == c.id).get("calls", {})
    for lab, w in zip(d.labels, web):
        app = cache.get(c, lab, LM.DEFAULT_CALLING)
        assert app["inf"].tolist() == w["i"], lab.name
        assert app["c"].tolist() == w["c"], lab.name
        if lab.name in counts:
            assert int((app["inf"] >= 0).sum()) == counts[lab.name], lab.name
