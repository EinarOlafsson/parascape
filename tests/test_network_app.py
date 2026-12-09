"""The app network page (instruction 130): page rendering and serving, request -> spec, result -> page order,
save / open, the bridge round trip with a small local compute on a synthetic export, and the real window."""
import gzip
import json
import os
import time
import urllib.request

import numpy as np
import pandas as pd
import pytest

from parascape import live_compute as LC
from parascape import network_page as NP
from parascape import saved_analyses as SA

from test_live_compute import synthetic


# ============================================================================ a synthetic page and export
def _page_root(tmp, n=240):
    """A page tree laid out as the website source: template, partials, org.json, gene table, one sealed file."""
    root = tmp / "site"
    (root / "src" / "_partials").mkdir(parents=True)
    (root / "src" / "assets" / "css").mkdir(parents=True)
    for name, text in (("head.html", '<meta charset="utf-8"><link rel="stylesheet" href="/assets/css/site.css?v={{ASSET_VERSION}}">{{LANG_HEAD}}'),
                       ("header.html", '<header class="site-header">{{LANG_MENU}}</header>'),
                       ("footer.html", '<footer class="site-footer">{{LANG_FOOT}}</footer>'), ("about.html", "")):
        (root / "src" / "_partials" / name).write_text(text)
    (root / "src" / "assets" / "css" / "site.css").write_text("body{}")
    for org, (name, _t, _s) in NP.ORGANISMS.items():
        d = root / "protected" / name
        (d / "assets" / "sealed" / "clusterings").mkdir(parents=True)
        page = {"vars": {"ORG_TITLE": f"net {org}"}, "page": {"id": org, "prefix": "G"}}
        if org != "tg":
            page["template"] = NP.ORGANISMS["tg"][0]
        (d / "org.json").write_text(json.dumps(page))
        ids = [f"G{i}" for i in range(n)][::-1] if org == "tg" else [f"P{i}" for i in range(5)]
        with gzip.open(d / "assets" / "sealed" / "nodes.json.gz", "wt") as fh:
            json.dump({"cols": {"ids": ids, "n": [None] * len(ids), "p": ["kinase"] * len(ids)}}, fh)
        (d / "assets" / "sealed" / "clusterings" / "index.json").write_text("[]")
    (root / "protected" / NP.ORGANISMS["tg"][0] / "index.html").write_text(
        "<!doctype html><html><head>{{HEAD}}<title>{{ORG_TITLE}}</title></head><body>{{HEADER}}"
        "<script>const ORG={{ORG_JSON}};const SD={{SEALED_DIR:assets/sealed}};"
        'const NODES_REF="{{SEALED_OPT:assets/nodes.json}}";const API=new Set({{PARASCAPE_API_MODULES}});</script>{{FOOTER}}</body></html>')
    return root


def _export(tmp, inp):
    """Write a LiveInputs as an export directory (the layout `live_compute.load_inputs` reads)."""
    d = tmp / "live"
    d.mkdir()
    pd.DataFrame({"gene_id": inp.genes}).to_parquet(d / "genes.parquet")
    inp.columns.to_parquet(d / "columns.parquet")
    np.savez(d / "blocks.npz", **inp.mats)
    views = [dict(v, columns=int((inp.columns["view"] == v["name"]).sum())) for v in inp.views]
    (d / "manifest.json").write_text(json.dumps({"views": views, "source_commit": "test", "created": "today"}))
    return d


@pytest.fixture(scope="module")
def site(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("netapp")
    root = _page_root(tmp)
    live = _export(tmp, synthetic())
    return root, live


# ============================================================================ rendering and serving
def test_render_fills_the_template_and_unseals_every_reference(site):
    root, _live = site
    html = NP.render(NP.page("tg", str(root)))
    assert "{{" not in html
    assert "window.PS_APP=" in html and '"organism": "tg"' in html
    assert '"nodes.json.gz": "/d/tg/assets/sealed/nodes.json.gz#plain"' in html
    assert 'NODES_REF=""' in html                     # optional file absent -> "" as on the website
    assert '<header class="site-header">' in html      # the page hides it itself in app mode (body.ps-app)


def test_a_page_built_from_another_page_template(site):
    root, _live = site
    p = NP.page("pf", str(root))
    assert p.template.endswith(os.path.join(NP.ORGANISMS["tg"][0], "index.html"))
    html = NP.render(p, panel="datasets")
    assert '"/d/pf/assets/sealed/nodes.json.gz#plain"' in html and '"panel": "datasets"' in html


def test_server_serves_pages_and_files_and_nothing_else(site):
    root, _live = site
    srv = NP.PageServer(str(root), b"// channel")
    try:
        get = lambda u: urllib.request.urlopen(f"http://127.0.0.1:{srv.port}{u}").read()  # noqa: E731
        assert b"window.PS_APP" in get("/tg")
        assert b'"panel": "datasets"' in get("/pf?panel=datasets")
        assert get("/qwebchannel.js") == b"// channel"
        assert json.loads(gzip.decompress(get("/d/tg/assets/sealed/nodes.json.gz")))["cols"]["ids"][0] == "G239"
        assert get("/assets/css/site.css") == b"body{}"
        assert get("/assets/js/visits.js") == b""
        for bad in ("/d/tg/../../src/_partials/head.html", "/d/tg/org.json/../../../x", "/etc/passwd", "/xx"):
            with pytest.raises(urllib.error.HTTPError):
                get(bad)
    finally:
        srv.close()


def test_live_inputs_are_found_by_environment(site, monkeypatch):
    root, live = site
    monkeypatch.setenv("PARASCAPE_LIVE_INPUTS_PF", str(live))
    assert NP.live_inputs_dir("pf", str(root)) == str(live)
    monkeypatch.delenv("PARASCAPE_LIVE_INPUTS_PF")
    assert NP.live_inputs_dir("pf", str(root)) is None


# ============================================================================ request -> spec -> page -> disk
def test_request_becomes_a_validated_spec():
    inp = synthetic()
    spec, notes = SA.build_spec({"spec": {"algorithm": "leiden", "k": 10, "resolution": 0.5, "map_method": "none"},
                                 "ticks": ["translation", "transcript"], "exclude_studies": ["S1", "nope"],
                                 "quality": {"studies": ["R0"]}}, inp)
    assert spec["views"] == ["translation", "rna_contrasts"] and spec["exclude_studies"] == ["R0", "S1"]
    assert any("ignored" in n for n in notes) and any("Data quality" in n for n in notes)
    with pytest.raises(LC.SpecError):
        SA.build_spec({"spec": {"algorithm": "kmeans"}}, inp)
    with pytest.raises(LC.SpecError):
        SA.build_spec({"spec": {}, "ticks": []}, inp)


def test_result_is_put_in_page_order_and_survives_save_and_open(tmp_path):
    inp = synthetic()
    spec, _ = SA.build_spec({"spec": {"algorithm": "leiden", "k": 10, "resolution": 0.5, "consensus": 1,
                                      "feature_step": "b_pca99", "map_method": "none", "knn": 3}}, inp)
    result = LC.compute(spec, inp)
    page_ids = list(inp.genes[::-1]) + ["EXTRA"]          # another order, and a gene the export lacks
    rec = SA.record("tg", "mine", spec, {"ticks": ["translation"]}, result, inp.genes, page_ids)
    cl = rec["clustering"]["cl"]
    assert cl[-1] == -1 and cl[0] == result["partition"][-1] and cl[len(inp.genes) - 1] == result["partition"][0]
    j, s = rec["knn"]["nn"][0][0]
    assert page_ids[j] == inp.genes[result["knn"][-1][0][0]] and s == result["knn"][-1][0][1]
    assert "Leiden" in rec["summary"] and rec["map"] is None
    path = SA.save(rec, folder=str(tmp_path))
    assert path.endswith(SA.SUFFIX) and SA.save(rec, folder=str(tmp_path)) == path       # same analysis, same file
    other = dict(rec, id="other")
    assert SA.save(other, folder=str(tmp_path)) != path                                    # never over another
    back = SA.load(path, page_ids, "tg")
    assert back["clustering"]["cl"] == cl and back["path"] == path
    moved = SA.load(path, page_ids[::-1], "tg")              # a later page with another gene order
    assert moved["clustering"]["cl"][::-1] == cl and "matched by gene id" in moved["notes"][-1]
    assert [r["name"] for r in SA.listing(str(tmp_path), "tg")] == ["mine", "mine"]
    assert SA.listing(str(tmp_path), "pf") == []
    with pytest.raises(ValueError):
        SA.load(path, page_ids, "pf")


# ============================================================================ the bridge, round trip
def test_bridge_computes_saves_and_opens(site, tmp_path, monkeypatch):
    from parascape import network_bridge as NB
    root, live = site
    monkeypatch.setattr(NB, "analyses_folder", lambda: str(tmp_path))
    b = NB.NetworkBridge(NP.page("tg", str(root)), str(live))
    info = json.loads(b.info())
    assert info["available"] and "leiden" in info["algorithms"]
    assert {s["study"] for s in info["studies"]} >= {"S1", "S2", "R0", "R1"}
    got = {}
    b.finished.connect(lambda job, js: got.setdefault("rec", json.loads(js)))
    b.failed.connect(lambda job, msg: got.setdefault("err", msg))
    bad = json.loads(b.compute(json.dumps({"spec": {"algorithm": "nope"}})))
    assert "error" in bad
    req = {"spec": {"algorithm": "leiden", "k": 10, "resolution": 0.5, "consensus": 1, "map_method": "none", "knn": 3},
           "ticks": ["translation", "sequence", "transcript"], "exclude_studies": ["S2"], "name": "round trip"}
    job = json.loads(b.compute(json.dumps(req)))["job"]
    assert b.wait(300), "the run did not finish"
    assert "err" not in got, got.get("err")
    rec = got["rec"]
    assert rec["name"] == "round trip" and rec["spec"]["exclude_studies"] == ["S2"] and job
    assert len(rec["clustering"]["cl"]) == 240 and max(rec["clustering"]["cl"]) >= 2
    saved = json.loads(b.save(rec["id"], "round trip"))
    assert os.path.isfile(saved["path"])
    listed = json.loads(b.list())
    assert [a["name"] for a in listed] == ["round trip"]
    opened = json.loads(b.openPath(saved["path"]))
    assert opened["clustering"]["cl"] == rec["clustering"]["cl"]
    assert "error" in json.loads(b.save("unknown", ""))


def test_bridge_without_inputs_says_why(site):
    from parascape import network_bridge as NB
    root, _live = site
    info = json.loads(NB.NetworkBridge(NP.page("pf", str(root)), None).info())
    assert not info["available"] and "not available" in info["why"]


def test_cancel_stops_a_run(site, monkeypatch):
    from parascape import network_bridge as NB
    root, live = site
    b = NB.NetworkBridge(NP.page("tg", str(root)), str(live))
    msgs = []
    b.failed.connect(lambda job, m: msgs.append(m))
    real = LC.compute

    def slow(spec, inputs, log=None, cancel=None):
        for _ in range(200):
            if cancel():
                raise LC.Cancelled("stopped")
            time.sleep(0.01)
        return real(spec, inputs, log=log, cancel=cancel)
    monkeypatch.setattr(LC, "compute", slow)
    job = json.loads(b.compute(json.dumps({"spec": {"algorithm": "hdbscan", "map_method": "none"}})))["job"]
    b.cancel(job)
    assert b.wait(60) and msgs == ["Stopped."]


# ============================================================================ the catalogue and the window
def test_navigator_finds_the_two_networks():
    from parascape import navigator as NAV
    for text, key in (("toxoplasma network", "tg_network"), ("plasmodium network", "pf_network")):
        cards = NAV.suggestions(text)
        assert cards and cards[0].kind == "module" and cards[0].key == key


def test_organism_of_a_gene():
    from parascape.network_app import organism_of
    assert organism_of("PF3D7_1133400") == "pf" and organism_of("TGME49_225160") == "tg"


def test_the_real_window_opens_the_navigator_dot_and_a_network(site, monkeypatch):
    """The REAL app window: the Navigator with the dataset dot; a module card opens the network view with its
    bridge; the dot opens the dataset panel; back returns to the Navigator."""
    pytest.importorskip("PySide6.QtWebEngineWidgets")
    from PySide6 import QtWidgets
    from parascape import network_app as A
    root, live = site
    monkeypatch.setenv("PARASCAPE_LIVE_INPUTS_TG", str(live))
    w = A.NetworkWindow(str(root), animate=False, port=0)
    try:
        w.show()
        QtWidgets.QApplication.processEvents()
        assert w.stack.currentWidget() is w.home_page and w.dot.isVisibleTo(w.navigator.field)
        assert w.dot.x() + w.dot.width() <= w.navigator.field.width()
        w.navigator.field.setText("toxoplasma network")
        w.navigator.refresh()
        assert w.navigator._cards[0].suggestion.key == "tg_network"
        w.navigator.chosen.emit("module", "tg_network")
        view = w.stack.currentWidget()
        assert isinstance(view, A.NetworkView) and view.organism == "tg"
        assert view.bridge.live_dir == str(live) and json.loads(view.bridge.info())["available"]
        assert view.web.view.url().toString().startswith(f"http://127.0.0.1:{w.server.port}/tg")
        assert w.open_network("tg") is view                      # built once
        view.back.click()
        assert w.stack.currentWidget() is w.home_page
        w.dot.click()
        assert w.panel is not None and w.panel.isVisible()
        assert "panel=datasets" in w.panel.web.view.url().toString()
        w.panel.show_organism("pf")
        assert w.panel.organism == "pf" and "/pf?" in w.panel.web.view.url().toString()
        assert w.genes("kinase") and w.open_network("pf", "PF3D7_1").organism == "pf"
    finally:
        w.close()
