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
    monkeypatch.setattr(NP, "WORKSTATION_LIVE", {})          # this machine may hold a real export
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


def test_the_bridge_client_script_is_served_without_any_web_view_first():
    """The page connects its bridge with Qt's qwebchannel.js; it must be there even when nothing imported
    QtWebEngine before the window (an empty script left every page saying "QWebChannel is not defined")."""
    pytest.importorskip("PySide6.QtWebChannel")
    from parascape import network_app as A
    assert b"QWebChannel" in A.qwebchannel_js()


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


# ============================================================================ save dialog, start settings, packaging
def test_a_typed_name_gets_the_analysis_suffix_once():
    from parascape.network_bridge import with_suffix
    for typed in ("a/mine", "a/mine.parascape", "a/mine.parascape.json", "a/mine" + SA.SUFFIX):
        assert with_suffix(typed) == "a/mine" + SA.SUFFIX


def _drive_dialog(name: str | None):
    """Answer the next analysis file dialog: type `name` and accept, or cancel when None."""
    from PySide6 import QtCore, QtWidgets

    def answer():
        # the modal dialog itself: walking topLevelWidgets() would wrap QtWebEngine's own widgets, which
        # crashes PySide (Shiboken findDerivedType) once a page view has existed in the process
        dlg = QtWidgets.QApplication.activeModalWidget()
        if dlg is None or dlg.objectName() != "ParaScapeAnalysisDialog":
            QtCore.QTimer.singleShot(50, answer)
            return
        if name is None:
            dlg.reject()
        else:
            dlg.setDirectory(os.path.dirname(name))
            edit = dlg.findChild(QtWidgets.QLineEdit, "fileNameEdit")
            edit.setText(os.path.basename(name))         # typed, as a user would
            dlg.accept()
    QtCore.QTimer.singleShot(50, answer)


def test_save_as_and_open_go_through_the_dialog(site, tmp_path, monkeypatch):
    """Save as... asks where (Qt's own dialog), completes the suffix, makes that folder the analyses folder;
    a cancelled dialog changes nothing; Open a file... reads what was chosen."""
    from PySide6 import QtWidgets
    from parascape import network_bridge as NB
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    root, live = site
    store = {}
    monkeypatch.setattr(NB, "_settings", lambda: type("S", (), {"value": lambda s, k, d="": store.get(k, d),
                                                                "setValue": lambda s, k, v: store.__setitem__(k, v)})())
    monkeypatch.setattr(NB.SA, "default_folder", lambda: str(tmp_path / "default"))
    b = NB.NetworkBridge(NP.page("tg", str(root)), str(live))
    got = {}
    b.finished.connect(lambda job, js: got.setdefault("rec", json.loads(js)))
    req = {"spec": {"algorithm": "leiden", "k": 10, "resolution": 0.5, "consensus": 1, "map_method": "none", "knn": 0},
           "name": "dialog"}
    json.loads(b.compute(json.dumps(req)))
    assert b.wait(300) and "rec" in got
    rid = got["rec"]["id"]
    _drive_dialog(None)
    assert json.loads(b.saveAs(rid, "dialog")) == {"cancelled": True}
    chosen = tmp_path / "elsewhere"
    chosen.mkdir()
    _drive_dialog(str(chosen / "mine.parascape"))
    saved = json.loads(b.saveAs(rid, "dialog"))
    assert saved["path"] == str(chosen / ("mine" + SA.SUFFIX)) and os.path.isfile(saved["path"])
    assert NB.analyses_folder() == str(chosen)
    assert [a["name"] for a in json.loads(b.list())] == ["dialog"]
    _drive_dialog(saved["path"])
    opened = json.loads(b.openFile())
    assert opened["clustering"]["cl"] == got["rec"]["clustering"]["cl"]


def test_the_page_starts_from_the_settings_of_its_own_export(site, tmp_path):
    from parascape import network_bridge as NB
    root, live = site
    d = tmp_path / "pf_live"
    import shutil
    shutil.copytree(live, d)
    man = json.loads((d / "manifest.json").read_text())
    man["paper_spec"] = {"consensus": 10, "map_feature_step": "a_whitened424", "unknown": 1}
    (d / "manifest.json").write_text(json.dumps(man))
    info = json.loads(NB.NetworkBridge(NP.page("pf", str(root)), str(d)).info())
    assert info["paper"]["consensus"] == 10 and info["paper"]["map_feature_step"] == "a_whitened424"
    assert "unknown" not in info["paper"] and info["paper"]["algorithm"] == LC.PAPER_SPEC["algorithm"]
    assert json.loads(NB.NetworkBridge(NP.page("tg", str(root)), str(live)).info())["paper"] == LC.PAPER_SPEC


def test_stage_packs_the_pages_and_both_exports_for_the_release(site, tmp_path):
    """The data release ships <data>/network_page; staged, it is a page root the app finds and serves, with
    each organism export where `live_inputs_dir` looks."""
    root, live = site
    (root / "protected" / NP.ORGANISMS["tg"][0] / "assets" / ".hidden").write_text("x")
    dest = tmp_path / "stage" / "network_page"
    out = NP.stage(str(dest), str(root), {"tg": str(live), "pf": str(live)})
    assert sorted(out["pages"]) == ["pf", "tg"] and set(out["live"]) == {"pf", "tg"}
    assert NP.is_root(str(dest)) and not (dest / "protected" / NP.ORGANISMS["tg"][0] / "assets" / ".hidden").exists()
    for org in ("tg", "pf"):
        assert NP.live_inputs_dir(org, str(dest)) == str(dest / "live_inputs" / org)
    assert "{{" not in NP.render(NP.page("pf", str(dest)))
    with pytest.raises(FileExistsError):
        NP.stage(str(dest), str(root), {})


# ============================================================================ sealed pages (the public data release)
TG_PW, PF_PW = "localtest-tg-password-0001", "localtest-pf-password-0002"     # dummies, as the site build tests


def test_a_sealed_file_uses_the_website_derivation():
    """Key, IV and file name exactly as site-src tools/build.mjs sealOne (AES-256-GCM, keys from the password
    and the file digest), and the sealed bytes open with them."""
    import hashlib
    import hmac
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    from parascape import sealed_pages as SP
    body = b"TGME49_000001 secret cluster"
    enc, fname, key, iv, digest = SP.seal_bytes(body, TG_PW, "parascape-network")
    sum_ = hashlib.sha256(body).digest()
    k = hmac.new(TG_PW.encode(), b"sealed-asset-key\\0parascape-network\\0" + sum_, hashlib.sha256).digest()
    i = hmac.new(TG_PW.encode(), b"sealed-asset-iv\\0parascape-network\\0" + sum_, hashlib.sha256).digest()[:12]
    assert (key, iv, digest) == (k.hex(), i.hex(), sum_.hex())
    assert fname == hashlib.sha256(k + i).hexdigest()[:16] + ".bin" and body not in enc
    assert AESGCM(k).decrypt(i, enc, None) == body


@pytest.fixture(scope="module")
def sealed(site, tmp_path_factory):
    """The page tree as the release ships it: code readable, data and exports sealed per organism."""
    root, live = site
    tmp = tmp_path_factory.mktemp("sealed")
    marker = "UNIQUEDATAMARKER-7f3a"
    (root / "protected" / NP.ORGANISMS["tg"][0] / "assets" / "sealed" / "secret.json").write_text(
        json.dumps({"cluster": marker}))
    dest = tmp / "network_page"
    out = NP.stage(str(dest), str(root), {"tg": str(live), "pf": str(live)}, {"tg": TG_PW, "pf": PF_PW})
    return root, live, dest, out, marker


def test_an_index_from_digests_alone_matches_sealing_with_the_password(sealed, tmp_path):
    """The site-src workflow builds the index from digests (it never sees the data); sealing locally with the
    entries it delivers gives exactly the tree sealing with the password gives."""
    import hashlib
    from parascape import sealed_pages as SP
    root, live, dest, _out, _m = sealed
    name = NP.ORGANISMS["pf"][0]
    files = {f"live_inputs/pf/{f}": str(live / f) for f in ("manifest.json", "genes.parquet")}
    digests = {r: (hashlib.sha256(open(f, "rb").read()).hexdigest(), os.path.getsize(f)) for r, f in files.items()}
    entries = SP.index_entries(name, digests, PF_PW)
    blob = SP.index_blob(SP.index_plain(name, entries), PF_PW, name)
    SP.seal_with_entries(files, str(tmp_path / "a"), name, entries, blob)
    SP.seal_page(files, str(tmp_path / "b"), PF_PW, name)
    for f in os.listdir(tmp_path / "b" / "sealed" / name):
        assert (tmp_path / "a" / "sealed" / name / f).read_bytes() == (tmp_path / "b" / "sealed" / name / f).read_bytes()
    assert SP.read_index(str(tmp_path / "a"), name, PF_PW)["files"] == entries
    bad = dict(entries)
    bad["live_inputs/pf/genes.parquet"] = dict(bad["live_inputs/pf/genes.parquet"], sha256="0" * 64)
    with pytest.raises(ValueError):
        SP.seal_with_entries(files, str(tmp_path / "c"), name, bad, blob)


def test_the_release_tree_holds_no_readable_page_data(sealed):
    from parascape import sealed_pages as SP
    root, live, dest, out, marker = sealed
    assert set(out["sealed"]) == {"tg", "pf"}
    shipped = [p for p in dest.rglob("*") if p.is_file()]
    for p in shipped:
        rel = p.relative_to(dest).as_posix()
        assert rel.startswith(("src/", "data/", "sealed/")) or rel.endswith("/index.html"), rel
        assert marker.encode() not in p.read_bytes()
    assert not (dest / "live_inputs").exists()
    for org in ("tg", "pf"):
        assert SP.is_sealed(str(dest), NP.ORGANISMS[org][0])
        assert NP.live_inputs_dir(org, str(dest)) is None or not str(NP.live_inputs_dir(org, str(dest))).startswith(str(dest))
    with pytest.raises(ValueError):                               # no password: refused, never shipped readable
        NP.stage(str(dest.parent / "again"), str(root), {"tg": str(live)}, {"tg": TG_PW})


def test_unsealing_needs_the_organism_password_and_restores_every_file(sealed, tmp_path):
    from parascape import sealed_pages as SP
    root, live, dest, _out, marker = sealed
    name = NP.ORGANISMS["tg"][0]
    cache = tmp_path / "cache"
    for wrong in ("", PF_PW, TG_PW + "x"):
        with pytest.raises(SP.WrongPassword):
            SP.unseal(str(dest), name, wrong, str(cache))
    assert not (cache / "protected" / name / "org.json").exists()
    SP.unseal(str(dest), name, TG_PW, str(cache))
    assert SP.is_unsealed(str(dest), name, str(cache))
    assert marker in (cache / "protected" / name / "assets" / "sealed" / "secret.json").read_text()
    assert (cache / "protected" / name / "org.json").read_bytes() == (root / "protected" / name / "org.json").read_bytes()
    assert (cache / "live_inputs" / "tg" / "blocks.npz").read_bytes() == (live / "blocks.npz").read_bytes()
    assert "{{" not in NP.render(NP.page("tg", str(cache)))


def test_the_server_serves_a_sealed_page_only_once_unlocked(sealed, tmp_path):
    from parascape import sealed_pages as SP
    _root, _live, dest, _out, _m = sealed
    srv = NP.PageServer(str(dest), b"", cache=str(tmp_path / "cache"))
    try:
        assert srv.pages == {} and srv.locked("tg") and srv.locked("pf")
        with pytest.raises(SP.WrongPassword):
            srv.unlock("pf", TG_PW)
        srv.unlock("pf", PF_PW)
        assert set(srv.pages) == {"pf"} and srv.locked("tg")
        body = urllib.request.urlopen(srv.url("pf"), timeout=10).read()
        assert b"window.PS_APP" in body
        assert NP.live_inputs_dir("pf", srv.root) == str(tmp_path / "cache" / "live_inputs" / "pf")
    finally:
        srv.close()
    again = NP.PageServer(str(dest), b"", cache=str(tmp_path / "cache"))      # next session: no password again
    try:
        assert set(again.pages) == {"pf"}
    finally:
        again.close()


def test_the_window_asks_for_the_password_refuses_a_wrong_one_and_opens(sealed, tmp_path, monkeypatch):
    """The REAL window on the sealed tree: opening a network asks for the organism password (a wrong one is
    refused with a plain message and asked again; cancel leaves it closed), the right one opens the page with
    local compute; the dataset dot asks for a sealed organism as well."""
    pytest.importorskip("PySide6.QtWebEngineWidgets")
    from PySide6 import QtCore, QtWidgets
    from parascape import network_app as A
    from parascape import sealed_pages as SP
    _root, _live, dest, _out, _m = sealed
    for env in SP.PASSWORD_ENV.values():
        monkeypatch.delenv(env, raising=False)
    monkeypatch.setattr(A, "_keyring", lambda: None)
    w = A.NetworkWindow(str(dest), animate=False, port=0, cache=str(tmp_path / "cache"))
    seen = []

    def answer(texts):
        def go():
            dlg = QtWidgets.QApplication.activeModalWidget()
            if dlg is None or dlg.objectName() != "NetworkPasswordDialog":
                QtCore.QTimer.singleShot(30, go)
                return
            msg = dlg.findChild(QtWidgets.QLabel, "NetworkPasswordMessage")
            seen.append(msg.text() if msg.isVisible() else "")
            t = texts.pop(0)
            if t is None:
                dlg.reject()
            else:
                dlg.field.setText(t)
                dlg.accept()
                if texts:
                    QtCore.QTimer.singleShot(30, go)
        QtCore.QTimer.singleShot(30, go)
    try:
        w.show()
        answer([None])
        assert w.open_network("tg") is None and w.server.locked("tg")
        answer(["wrong-password-but-long-enough", TG_PW])
        view = w.open_network("tg")
        assert view is not None and view.organism == "tg"
        assert seen == ["", "", "That password is not right. Try again."]
        assert json.loads(view.bridge.info())["available"]
        assert w.open_network("tg") is view                                  # asked once
        answer([PF_PW])
        panel = w.open_datasets("pf")
        assert panel.organism == "pf" and not w.server.locked("pf")
    finally:
        w.close()


def test_the_website_password_variable_opens_a_page_without_asking(sealed, tmp_path, monkeypatch):
    pytest.importorskip("PySide6.QtWebEngineWidgets")
    from parascape import network_app as A
    _root, _live, dest, _out, _m = sealed
    monkeypatch.setattr(A, "_keyring", lambda: None)
    monkeypatch.setenv("PARASCAPE_PF_PASSWORD", PF_PW)
    w = A.NetworkWindow(str(dest), animate=False, port=0, cache=str(tmp_path / "cache"))
    monkeypatch.setattr(w, "ask_password", lambda *a: pytest.fail("asked although the variable holds it"))
    try:
        assert w.open_network("pf").organism == "pf"
    finally:
        w.close()


# ============================================================================ quick and exact re-cluster (2026-12-10)
def test_bridge_offers_quick_and_exact_seed_runs(site):
    from parascape import network_bridge as NB
    root, live = site
    info = json.loads(NB.NetworkBridge(NP.page("tg", str(root)), str(live)).info())
    assert info["seeds"]["quick"] == 5 and info["seeds"]["exact"] == 500 and info["seeds"]["max"] == 10
    assert info["paper"]["consensus"] == info["seeds"]["quick"]          # quick is the start setting


def test_only_one_exact_run_at_a_time_and_it_stops(site, monkeypatch):
    from parascape import network_bridge as NB
    root, live = site
    b = NB.NetworkBridge(NP.page("tg", str(root)), str(live))
    msgs = []
    b.failed.connect(lambda job, m: msgs.append(m))
    real = LC.compute

    def slow(spec, inputs, log=None, cancel=None):
        for _ in range(500):
            if cancel():
                raise LC.Cancelled("stopped")
            time.sleep(0.01)
        return real(spec, inputs, log=log, cancel=cancel)
    monkeypatch.setattr(LC, "compute", slow)
    exact = {"spec": {"algorithm": "leiden_cpm", "consensus": LC.EXACT_CONSENSUS, "map_method": "none"}}
    first = json.loads(b.compute(json.dumps(exact)))
    second = json.loads(b.compute(json.dumps(exact)))
    assert "job" in first and second.get("busy") and "already running" in second["error"]
    b.cancel(first["job"])
    assert b.wait(60) and msgs == ["Stopped."]
    assert "job" in json.loads(b.compute(json.dumps({"spec": {"algorithm": "hdbscan", "map_method": "none"}})))
    b.wait(60)


def test_an_analysis_says_whether_it_is_a_quick_or_exact_re_cluster(site):
    from parascape import network_bridge as NB
    root, live = site
    b = NB.NetworkBridge(NP.page("tg", str(root)), str(live))
    done = []
    b.finished.connect(lambda job, js: done.append(json.loads(js)))
    b.compute(json.dumps({"spec": {"algorithm": "leiden_cpm", "map_method": "none"}}))
    assert b.wait(120) and done[0]["run_label"] == "quick re-cluster (5 seeds)"
    assert done[0]["summary"].startswith("Quick re-cluster (5 seeds), ")
