"""Labels on the map in the real window (Infer module): the web page View panel in the app.

Needs the web page data (`label_map.WebData.available`); the clustering computed here runs on a small
synthetic export of the first 240 genes, so no test clusters the real profile."""
import json
import os
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest
from PySide6 import QtWidgets

from parascape import label_map as LM
from parascape import live_compute as LC

pytestmark = pytest.mark.skipif(not LM.WebData.available(), reason="the web page data are not on this machine")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JS = os.path.join(ROOT, "parascape", "web", "site_inference.js")
NODE = shutil.which("node") or next((p for p in (os.path.expanduser("~/anaconda3/envs/spacr-cloudflare/bin/node"),)
                                     if os.path.exists(p)), None)


@pytest.fixture(scope="module")
def window(tmp_path_factory):
    os.environ.setdefault("XDG_CONFIG_HOME", str(tmp_path_factory.mktemp("config")))
    from parascape import app as A
    qapp = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    try:
        win = A.Window(species="Toxoplasma gondii")
    except Exception as error:                      # pragma: no cover - needs a GL context
        pytest.skip(f"cannot create the window offscreen: {error}")
    yield win
    from parascape.map_module import wait_for_projections
    wait_for_projections()
    win.close()
    qapp.processEvents()


@pytest.fixture(scope="module")
def lm(window):
    shell = getattr(window, "infer_module", None)
    if shell is None:
        pytest.skip("no Infer module in this window")
    panel = shell.module.label_map
    assert panel.ensure_loaded()
    return panel


def synthetic_inputs(ids, n=240, seed=0) -> LC.LiveInputs:
    """Three groups of genes over the first n genes of the page, in three views (as test_live_compute)."""
    rng = np.random.default_rng(seed)
    g = np.repeat([0, 1, 2], n // 3)
    centre = rng.normal(0, 3, (3, 30))

    def view(cols, lo):
        return (centre[g][:, lo:lo + cols] + rng.normal(0, 1, (n, cols))).astype(np.float32)
    mats = {"translation": view(8, 0), "sequence": view(6, 8), "rna_contrasts": view(10, 14)}
    rows = ([{"view": "translation", "column": f"t{j}", "study": "S1" if j < 4 else "S2", "scale": np.nan}
             for j in range(8)]
            + [{"view": "sequence", "column": f"s{j}", "study": "computed:sequence", "scale": np.nan} for j in range(6)]
            + [{"view": "rna_contrasts", "column": f"R{j // 5}|c{j}", "study": f"R{j // 5}", "scale": 1 / np.sqrt(5)}
               for j in range(10)])
    cols = pd.DataFrame(rows).assign(study_name=lambda d: d["study"], accession="")
    views = [{"name": "translation", "mode": "table", "fill": True, "weight": 2.0},
             {"name": "sequence", "mode": "table", "fill": True, "weight": 1.5},
             {"name": "rna_contrasts", "mode": "extra", "fill": True, "weight": 2.0}]
    return LC.LiveInputs(np.array(ids[:n]), views, mats, cols, {"source_commit": "test"}, version="synthetic")


def test_sections_in_order_and_folded(window, lm):
    shell = lm.shell
    names = list(shell.sections)
    assert names.index("Labels on the map") < names.index("The chosen gene: what is known and inferred") \
        < names.index("Actions")
    assert "Export the label calls…" in shell.actions
    for sec in (lm.own_section, lm.calling_section, lm.edges_section, lm.gs_section, lm.data_section):
        assert not sec.is_expanded(), "what the app adds starts folded"
    assert lm.clustering.id == lm.data.default_clustering_id() == "parascape"
    assert lm.layout.id == "1a"
    assert lm.calling == LM.DEFAULT_CALLING
    assert lm.colour_by.count() == len(lm.data.labels) + 1
    # the default data ticks are the web page ones: chromatin and CRISPR fitness off
    assert not lm.data_ticks["chromatin"].isChecked() and not lm.data_ticks["fitness"].isChecked()
    assert lm.data_ticks["transcript"].isChecked()


@pytest.mark.skipif(NODE is None, reason="node not available")
def test_default_view_calls_equal_the_web_page(lm, tmp_path):
    """The default view (ParaScape clusters, the web thresholds) gives the web page calls, gene for gene."""
    lm.set_calling(**LM.DEFAULT_CALLING)
    lm.set_clustering("parascape")
    labs = lm.data.labels
    f = tmp_path / "cases.json"
    f.write_text(json.dumps([{"cl": lm.clustering.cl.tolist(), "known": lab.known.tolist(), "nv": len(lab.values)}
                             for lab in labs]))
    script = ("const {siInfer}=require(%r);const C=require(%r);"
              "console.log(JSON.stringify(C.map(c=>{const r=siInfer(c.cl,c.known,c.nv);"
              "return {i:Array.from(r.inf),c:Array.from(r.conf).map(x=>Number.isNaN(x)?-1:Math.round(100*x))}})))"
              % (JS, str(f)))
    web = json.loads(subprocess.run([NODE, "-e", script], capture_output=True, text=True, check=True).stdout)
    for lab, w in zip(labs, web):
        lm.set_label(lab.name)
        app = lm.current_calls()
        assert app["inf"].tolist() == w["i"], lab.name
        assert app["c"].tolist() == w["c"], lab.name
    lm.set_label(LM.CLUSTERS)


def test_toggles_change_the_drawing(lm):
    lm.set_clustering("parascape")
    lm.set_label("hyperLOPIT niche")
    for k in ("show_known", "show_inferred", "show_confidence"):
        lm.set_toggle(k, True)
    lm.set_floor(0)
    base = dict(lm.view.counts)
    f = lm.current_calls()
    assert base["rings"] == int(((f["inf"] >= 0) & np.isfinite(lm.layout.x)).sum()) > 0
    assert base["partial_arcs"] > 0
    lm.toggles["show_confidence"].setChecked(False)
    assert lm.view.counts["partial_arcs"] == 0 and lm.view.counts["rings"] == base["rings"]
    lm.toggles["show_confidence"].setChecked(True)
    lm.toggles["show_inferred"].setChecked(False)
    assert lm.view.counts["rings"] == 0
    assert not lm.toggles["show_confidence"].isEnabled(), "confidence greys out without inferred calls"
    lm.toggles["show_inferred"].setChecked(True)
    c = f["c"][f["inf"] >= 0]
    floor = int(np.percentile(c, 50) // 5 * 5) + 5        # a floor some calls pass and some do not
    lm.floor.setValue(floor)
    assert 0 < lm.view.counts["rings"] < base["rings"]
    assert lm.view.counts["rings"] == int(((f["inf"] >= 0) & (f["c"] >= floor) & np.isfinite(lm.layout.x)).sum())
    assert lm.floor_note.text().startswith(f"Hide calls below {floor}")
    lm.set_floor(0)
    lm.set_hidden(0, True)
    assert lm.view.counts["hidden"] > 0
    lm.set_hidden(0, False)
    assert lm.view.counts["hidden"] == 0
    lm.pick_category(1)
    assert lm.view.counts["faded"] > 0
    lm.pick_category(1)
    assert lm.view.counts["faded"] == 0
    # the legend follows: known + inferred per value, the grey row last
    rows = lm._legend_rows
    assert lm.legend.rowCount() == len(rows) and rows[-1]["k"] == -1
    assert "PMID" in lm.source.toPlainText()


def test_thresholds_reach_the_calls(lm):
    lm.set_label("hyperLOPIT niche")
    before = int((lm.current_calls()["inf"] >= 0).sum())
    lm.set_calling(min_known=10, min_calibration=20, enrich=3.0)
    after = int((lm.current_calls()["inf"] >= 0).sum())
    assert after < before
    lm.set_calling(**LM.DEFAULT_CALLING)
    assert int((lm.current_calls()["inf"] >= 0).sum()) == before


def test_presets_and_gene_card(lm):
    grid = [k for k, m in lm.data.clusterings.items() if m.get("kind") == "grid" and not m.get("default")]
    if grid:
        lm.set_clustering(grid[0])
        assert lm.cl_st.currentData() == grid[0]
        lm.set_clustering("parascape")
    maps = [k for k in lm.data.maps if k not in ("1a", "alt")]
    if maps:
        lm.set_layout(maps[0])
        assert lm.map_st.currentData() == maps[0]
        lm.set_layout("1a")
    i = lm.data.index["TGME49_225160"] if "TGME49_225160" in lm.data.index else 0
    lm.select(i)
    text = lm.card.toPlainText()
    assert text.index("Inference") < text.index("hyperLOPIT niche") if "hyperLOPIT niche" in text else True
    assert "Inference" in text
    lm.edge_source.setCurrentIndex(lm.edge_source.findData("cluster"))
    assert len(lm.partners()) == min(int(lm.max_n.value()), len(LM.cluster_mates(i, lm.clustering.cl)))
    lm.edge_source.setCurrentIndex(lm.edge_source.findData("evidence"))
    ev = lm.partners()
    assert all(t in dict((k, n) for k, n, _c in LM.EVIDENCE_TYPES) for _j, _s, t in ev)


def test_export(lm, tmp_path):
    lm.set_clustering("parascape")
    lm.set_floor(50)
    path = lm.export(str(tmp_path / "calls.csv"))
    t = pd.read_csv(path)
    assert list(t.columns) == ["gene_id", "gene_name", "label", "value", "value_shown", "status", "confidence",
                               "clustering"]
    assert set(t["status"]) == {"known", "inferred"}
    assert (t.loc[t["status"] == "inferred", "confidence"] >= 0.495).all()
    assert t["clustering"].str.contains("ParaScape clusters").all()
    lm.set_floor(0)


def _wait_idle(qtbot, lm, timeout=120000):
    qtbot.waitUntil(lambda: not lm.busy, timeout=timeout)


def test_compute_then_cache_hit(lm, qtbot, tmp_path, monkeypatch):
    """A clustering computed here joins the choices and is selected; the same settings again load from the disk
    cache without computing."""
    inp = synthetic_inputs(lm.data.ids)
    lm._inputs = inp
    lm._set_input_catalogue(inp.views, inp.columns)
    lm.cache_dir = str(tmp_path / "cache")
    real = LC.compute
    runs = []

    def counted(*a, **k):
        runs.append(1)
        return real(*a, **k)
    monkeypatch.setattr(LC, "compute", counted)
    lm.c_algo.setCurrentIndex(lm.c_algo.findData("leiden"))
    lm.c_k.setValue(10)
    lm.c_res.setValue(0.5)
    lm.c_cons.setValue(1)
    lm.c_map.setCurrentIndex(lm.c_map.findData("none"))
    assert lm.spec()["views"] == "all"
    lm.compute()
    assert lm.busy and lm.cancel_button.isEnabled()
    _wait_idle(qtbot, lm)
    assert runs == [1] and lm._last_hit is False
    assert lm.clustering.id.startswith("computed-")
    assert int((lm.clustering.cl >= 0).sum()) == 240
    assert lm.cl_in.currentText() == "Computed here"
    first = lm.clustering.id
    lm.set_clustering("parascape")
    lm.compute()
    _wait_idle(qtbot, lm)
    assert runs == [1], "the second run loaded from the cache"
    assert lm._last_hit is True and lm.clustering.id == first
    assert "Loaded from the cache" in lm.compute_note.text()
    lm.set_clustering("parascape")


def test_cancel(lm, qtbot, tmp_path, monkeypatch):
    """Cancel frees the panel at once; the run stops at its next step; nothing is kept or cached."""
    import time
    inp = synthetic_inputs(lm.data.ids, seed=1)
    lm._inputs = inp
    lm._set_input_catalogue(inp.views, inp.columns)
    lm.cache_dir = str(tmp_path / "cache2")
    started, ended = [], []

    def slow(spec, inputs, log=None, cancel=None):
        started.append(1)
        try:
            for _ in range(600):
                if cancel is not None and cancel():
                    raise LC.Cancelled("stopped")
                time.sleep(0.05)
            raise AssertionError("never cancelled")
        finally:
            ended.append(1)
    monkeypatch.setattr(LC, "compute", slow)
    lm.c_seed.setValue(7)
    before = set(lm.data.clusterings)
    lm.compute()
    qtbot.waitUntil(lambda: bool(started), timeout=30000)
    lm.cancel()
    assert not lm.busy and lm.compute_button.isEnabled() and not lm.cancel_button.isEnabled()
    assert "Cancelled" in lm.compute_note.text()
    qtbot.waitUntil(lambda: bool(ended), timeout=30000)
    qtbot.wait(300)
    assert set(lm.data.clusterings) == before
    assert not os.listdir(os.path.join(lm.cache_dir, "results"))
    lm.c_seed.setValue(0)


def test_gene_threshold_controls(lm, tmp_path, monkeypatch):
    """Item 124: three gene thresholds in "Your own clustering", a live "Keeps N of M genes" count, and the
    values in the spec (live_compute drops those equal to the defaults)."""
    from parascape import expression_views as EV
    d = EV.thresholds()
    assert (lm.g_studies.value(), lm.g_runs.value(), lm.g_flat.value()) == \
        (d["min_studies"], d["min_runs"], pytest.approx(d["flat_quantile"]))
    for w in (lm.g_studies, lm.g_runs, lm.g_flat):
        assert w.toolTip()
    ids = [f"G{i}" for i in range(50)]
    st = pd.DataFrame({"n_studies_expressed": [1] * 10 + [5] * 40, "n_runs_expressed": 10,
                       "n_conditions_expressed": 3, "n_studies": 5, "n_conditions": 9, "measured_share": 1.0,
                       "sd": np.linspace(0.1, 1, 50), "tau": 0.2, "in_nodes": True}, index=pd.Index(ids))
    lm._gene_stats = st
    lm._gene_count()
    kept = LM.gene_threshold_count(st)[0]
    assert f"Keeps {kept:,} of 50 genes" in lm.gene_count_note.text()
    lm.g_studies.setValue(1)
    lm.g_flat.setValue(0.0)
    assert "Keeps 50 of 50 genes" in lm.gene_count_note.text()
    s = lm.spec()
    assert s["min_studies"] == 1 and s["flat_quantile"] == 0.0
    lm.g_studies.setValue(d["min_studies"])
    lm.g_flat.setValue(d["flat_quantile"])
    lm._gene_stats = None


def test_ms_and_chromatin_choice_controls(lm):
    """Item 125: the proteomics projects and chromatin columns taken, with a live count and the spec keys."""
    from parascape import column_choices as CC
    d = CC.DEFAULTS
    assert lm.ms_genes.value() == d["ms_min_genes"] and lm.ms_abundance.isChecked()
    assert [s for s, b in lm.chromatin_boxes.items() if b.isChecked()] == list(d["chromatin_statuses"])
    for w in (lm.ms_genes, lm.ms_rho, lm.ms_abundance, lm.chromatin_no_input, *lm.chromatin_boxes.values()):
        assert w.toolTip()
    assert CC.choose(lm.column_choices()) == {}                 # the screen defaults are the paper's
    n = CC.count()
    assert f"Takes {n['ms_projects']} of" in lm.choice_count_note.text()
    lm.chromatin_boxes["fail"].setChecked(True)
    assert f"{CC.count({'chromatin_statuses': list(CC.STATUSES)})['chromatin_columns']} of" in \
        lm.choice_count_note.text()
    assert "fail" in lm.spec()["chromatin_statuses"]
    lm.chromatin_boxes["fail"].setChecked(False)
