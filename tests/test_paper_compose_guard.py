"""A compose step that quietly does nothing is how a figure came to disagree with its panels.

Einar, 2026-12-03: `scripts/refresh_figure_12.py` imported PyMuPDF for its compose step, the import
failed, the panels were written and `figure_12.pdf` was left as it was -- so the composed figure
contradicted the panel PDFs beneath it while every provenance file in the folder looked right.
These tests hold the two halves of making that impossible:

  * a missing compose dependency is an error with a remedy in it, never a skip;
  * a composed figure older than one of its panels, or holding a different drawing from one of
    them, is caught by `scripts/paper_audit.py`.

The audit tests build a small two-panel figure in `tmp_path` and point `paper_refresh.PAPER` at
it, so nothing here reads or writes the real paper repository.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys

import pytest

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts")
sys.path.insert(0, SCRIPTS)

paper_refresh = pytest.importorskip("paper_refresh")
paper_audit = pytest.importorskip("paper_audit")
pytest.importorskip("pypdf")
pytestmark = pytest.mark.skipif(shutil.which("pdftoppm") is None,
                                reason="the composed PNG is rendered with pdftoppm")


# ------------------------------------------------------------------ a dependency may not be skipped
def test_a_missing_compose_dependency_is_an_error_with_a_remedy(monkeypatch):
    """`require_compose_dependencies` must raise, and must say where the module comes from."""
    monkeypatch.setattr(paper_refresh, "COMPOSE_REQUIREMENTS",
                        (("a_module_that_is_not_installed", "pip install the thing"),))
    with pytest.raises(ImportError) as err:
        paper_refresh.require_compose_dependencies()
    assert "a_module_that_is_not_installed" in str(err.value)
    assert "pip install the thing" in str(err.value)
    assert "not optional" in str(err.value)


def test_compose_refuses_to_run_without_its_dependencies(monkeypatch, tmp_path):
    """The guard sits inside `compose`, so no caller can compose by accident and write nothing."""
    monkeypatch.setattr(paper_refresh, "COMPOSE_REQUIREMENTS", (("not_a_module", "install it"),))
    with pytest.raises(ImportError):
        paper_refresh.compose(1, out_dir=str(tmp_path))


def test_the_png_rasteriser_missing_is_an_error_not_a_printed_return_code(tmp_path, monkeypatch):
    """`render_png` used to be an `os.system` whose failure was printed and ignored."""
    pdf = tmp_path / "x.pdf"
    pdf.write_bytes(b"not a pdf")
    monkeypatch.setenv("PATH", str(tmp_path))                 # no pdftoppm on it
    with pytest.raises(RuntimeError) as err:
        paper_refresh.render_png(str(pdf), str(tmp_path / "x.png"))
    assert "older composition" in str(err.value)


# -------------------------------------------------------------------------------- a tiny figure
def _panel_pdf(path: str, text: str, width_mm: float = 40.0, height_mm: float = 30.0) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(width_mm / 25.4, height_mm / 25.4))
    fig.text(0.5, 0.5, text, ha="center", va="center", fontsize=20)
    fig.savefig(path)
    plt.close(fig)


@pytest.fixture
def figure(tmp_path, monkeypatch):
    """A two-panel figure folder, with `paper_refresh` pointed at the tree that holds it."""
    root = tmp_path / "paper"
    folder = root / "main_figures" / "figure_1"
    panels = []
    for letter, text in (("a", "AAA"), ("b", "BBB")):
        d = folder / f"panel_{letter}"
        d.mkdir(parents=True)
        _panel_pdf(str(d / f"panel_{letter}.pdf"), text)
        panels.append({"letter": letter, "x_mm": 0.0 if letter == "a" else 44.0,
                       "top_mm": 4.0, "w_mm": 40.0, "h_mm": 30.0, "letter_top_mm": 0.0})
    (folder / "figure_1_layout.json").write_text(
        json.dumps({"width_mm": 84.0, "height_mm": 34.0, "panels": panels}))
    monkeypatch.setattr(paper_refresh, "PAPER", str(root))
    return folder


def test_a_figure_composed_from_its_panels_passes_both_tests(figure):
    paper_refresh.compose(1)
    assert (figure / "figure_1.pdf").exists() and (figure / "figure_1.png").exists()
    d = paper_audit.dates("figure_1")
    assert not d["stale_by_date"], d
    c = paper_audit.content("figure_1", dpi=150)
    assert c["verdict"] == "matches its panels", c
    assert c["mismatched"] == []
    assert c["png_differing"] == 0.0


def test_a_composed_figure_older_than_a_panel_is_caught_by_date(figure):
    """The cheap test: the composed file must not be older than anything the layout places."""
    paper_refresh.compose(1)
    assert not paper_audit.dates("figure_1")["stale_by_date"]
    panel = figure / "panel_a" / "panel_a.pdf"
    os.utime(panel, (os.path.getmtime(panel) + 600, os.path.getmtime(panel) + 600))
    d = paper_audit.dates("figure_1")
    assert d["stale_by_date"], d
    assert d["newest_input"].endswith("panel_a.pdf")


def test_a_panel_redrawn_after_the_compose_is_caught_on_content(figure):
    """The test that decides: the panel is changed and the composed figure is NOT rebuilt."""
    paper_refresh.compose(1)
    assert paper_audit.content("figure_1", dpi=150)["mismatched"] == []
    _panel_pdf(str(figure / "panel_a" / "panel_a.pdf"), "ZZZ")       # the figure 12 situation
    c = paper_audit.content("figure_1", dpi=150)
    assert c["mismatched"] == ["a"], c
    assert c["panels"]["b"] <= paper_audit.MATCH_FRACTION           # the untouched panel is fine
    assert c["verdict"].startswith("DISAGREES")


def test_recomposing_clears_the_disagreement(figure):
    paper_refresh.compose(1)
    _panel_pdf(str(figure / "panel_a" / "panel_a.pdf"), "ZZZ")
    assert paper_audit.content("figure_1", dpi=150)["mismatched"] == ["a"]
    paper_refresh.compose(1)
    assert paper_audit.content("figure_1", dpi=150)["verdict"] == "matches its panels"


def test_a_png_left_from_an_older_composition_is_caught(figure):
    """The PDF is current and the PNG is a picture of something else: the same lie, one level down."""
    paper_refresh.compose(1)
    stale = (figure / "figure_1.png").read_bytes()
    _panel_pdf(str(figure / "panel_a" / "panel_a.pdf"), "ZZZ")
    paper_refresh.compose(1)
    (figure / "figure_1.png").write_bytes(stale)                   # as if the render had been skipped
    c = paper_audit.content("figure_1", dpi=150)
    assert c["mismatched"] == [], c                                 # the PDF is right
    assert c["png_differing"], c                                    # the PNG is not
    assert "not a render of the PDF" in c["verdict"]


def test_the_audit_command_reports_a_failure_in_its_exit_code(figure):
    """A build step that fails must fail; `--rebuild` must then fix it."""
    paper_refresh.compose(1)
    _panel_pdf(str(figure / "panel_a" / "panel_a.pdf"), "ZZZ")
    env = dict(os.environ, PARASCAPE_PAPER=str(figure.parent.parent),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    cmd = [sys.executable, "-I", os.path.join(SCRIPTS, "paper_audit.py"), "1", "--dpi", "150"]
    assert subprocess.run(cmd, env=env, capture_output=True).returncode == 1
    assert subprocess.run(cmd + ["--rebuild"], env=env, capture_output=True).returncode == 0
    assert subprocess.run(cmd, env=env, capture_output=True).returncode == 0
