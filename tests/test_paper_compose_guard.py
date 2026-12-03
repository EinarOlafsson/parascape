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


# -------------------------------- the generated document must not revert what the figures say
def _build_repo():
    """The paper repository's generator, if PyMuPDF is reachable (it is vendored, see its header)."""
    import importlib.util
    path = os.path.join(paper_refresh.PAPER, "tools", "build_repo.py")
    if not os.path.exists(path):
        pytest.skip(f"the paper repository is not at {paper_refresh.PAPER}")
    vendored = "/media/carruthers/mnt3/claude/pylib_paper"
    if os.path.isdir(vendored) and vendored not in sys.path:
        sys.path.insert(0, vendored)
    pytest.importorskip("pymupdf")
    spec = importlib.util.spec_from_file_location("paper_build_repo", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _figure_folder(tmp_path, panels, readme_text):
    folder = tmp_path / "paper" / "main_figures" / "figure_1"
    folder.mkdir(parents=True)
    placed = []
    for i, letter in enumerate(panels):
        (folder / f"panel_{letter}").mkdir()
        _panel_pdf(str(folder / f"panel_{letter}" / f"panel_{letter}.pdf"), letter.upper() * 3)
        placed.append({"letter": letter, "x_mm": 44.0 * i, "top_mm": 4.0, "w_mm": 40.0,
                       "h_mm": 30.0, "letter_top_mm": 0.0})
    (folder / "figure_1_layout.json").write_text(json.dumps(
        {"width_mm": 44.0 * len(panels), "height_mm": 34.0, "panels": placed}))
    (folder / "README.md").write_text(readme_text)
    return folder


def test_the_panel_table_is_read_back_from_the_figures_own_readme(tmp_path, monkeypatch):
    """The repository is the single source: a panel's description comes from the figure itself.

    This is the regression that reverted figure 9's panel B to "calibration: vote share vs
    accuracy" -- the panel the 2026-12-03 correction replaced. The description used to be taken
    from a manifest in the scratch export, which no correction pass ever touches, and
    `readme()` then wrote the stale wording back over the corrected file.
    """
    BR = _build_repo()
    folder = _figure_folder(
        tmp_path, ["a"],
        "# Figure 1\n\nA title.\n\n| Panel | What it shows |\n|---|---|\n"
        "| A | reliability of the stated chance of being right |\n\nEach `panel_x/` holds x.\n")
    monkeypatch.setattr(BR, "REPO", str(tmp_path / "paper"))
    figs = BR.figures_in_place()
    assert [m["figure"] for _, m in figs] == ["figure_1"]
    assert figs[0][1]["panels"] == [
        {"letter": "a", "what": "reliability of the stated chance of being right"}]
    BR.readme(str(folder), figs[0][1])
    assert "reliability of the stated chance" in (folder / "README.md").read_text()


def test_a_panel_the_layout_adds_gets_an_empty_cell_not_a_borrowed_one(tmp_path, monkeypatch):
    """A new panel waits visibly for a line rather than inheriting one from somewhere else."""
    BR = _build_repo()
    folder = _figure_folder(
        tmp_path, ["a", "b"],
        "# Figure 1\n\nA title.\n\n| Panel | What it shows |\n|---|---|\n"
        "| A | the first thing |\n\nEach `panel_x/` holds x.\n")
    monkeypatch.setattr(BR, "REPO", str(tmp_path / "paper"))
    _, m = BR.figures_in_place()[0]
    assert m["panels"] == [{"letter": "a", "what": "the first thing"},
                           {"letter": "b", "what": ""}]
    BR.readme(str(folder), m)
    assert "| B |  |" in (folder / "README.md").read_text()


def test_hand_written_provenance_survives_the_generator(tmp_path, monkeypatch):
    """Figure 12 carried 39 lines of provenance and a rebuild silently deleted all of it."""
    BR = _build_repo()
    folder = _figure_folder(
        tmp_path, ["a"],
        "# Figure 1\n\nA title.\n\n| Panel | What it shows |\n|---|---|\n"
        "| A | the first thing |\n\n" + BR.BOILERPLATE +
        "\n\n## The map\n\nDrawn on the embedding deposited in the h5ad, which predates the "
        "rule.\n")
    monkeypatch.setattr(BR, "REPO", str(tmp_path / "paper"))
    _, m = BR.figures_in_place()[0]
    BR.readme(str(folder), m)
    text = (folder / "README.md").read_text()
    assert "## The map" in text
    assert "predates the rule" in text
    BR.readme(str(folder), m)                      # and again: it must not accumulate or drop
    assert (folder / "README.md").read_text().count("## The map") == 1


def test_the_documents_build_reads_nothing_from_the_scratch_export(tmp_path, monkeypatch):
    """`documents()` must not consult the export: it is scratch and may be absent or stale."""
    BR = _build_repo()
    _figure_folder(
        tmp_path, ["a"],
        "# Figure 1\n\nA title.\n\n| Panel | What it shows |\n|---|---|\n"
        "| A | the first thing |\n\nEach `panel_x/` holds x.\n")
    monkeypatch.setattr(BR, "REPO", str(tmp_path / "paper"))
    monkeypatch.setattr(BR, "EXPORT", str(tmp_path / "there-is-no-export"))
    figs = BR.figures_in_place()
    assert len(figs) == 1 and figs[0][1]["title"] == "A title."


def test_the_documents_build_refuses_an_incomplete_figure(tmp_path, monkeypatch):
    """A missing figure file would be embedded as whatever was there last time."""
    BR = _build_repo()
    _figure_folder(
        tmp_path, ["a"],
        "# Figure 1\n\nA title.\n\n| Panel | What it shows |\n|---|---|\n"
        "| A | the first thing |\n\nEach `panel_x/` holds x.\n")
    monkeypatch.setattr(BR, "REPO", str(tmp_path / "paper"))
    with pytest.raises(SystemExit) as err:
        BR.documents(readmes=False, manuscript_=False, slides=False, repo_readme=False)
    assert "figure_1.pdf" in str(err.value)


def test_the_documents_build_refuses_to_build_from_nothing(tmp_path, monkeypatch):
    BR = _build_repo()
    (tmp_path / "paper").mkdir()
    monkeypatch.setattr(BR, "REPO", str(tmp_path / "paper"))
    with pytest.raises(SystemExit) as err:
        BR.documents()
    assert "no figure folder" in str(err.value)

# ------------------------------------- the invariant that would have caught 26 of the 32 figures
def test_every_composed_png_in_the_paper_repository_is_a_render_of_its_pdf():
    """A figure's PNG and its PDF must be the same drawing.

    Three times on 2026-12-03 the same defect appeared: a PNG and a PDF of one figure, built by
    two paths with nothing keeping them in step. Nineteen main and supplementary figures, then all
    seven development figures, carried a raster assembly of the panel PNGs beside a vector
    composition of the panel PDFs -- twenty-six of thirty-two. The compose guards above stop a
    compose step from doing nothing; this is the cheap invariant that catches the two files
    drifting apart whatever wrote them, and it is the whole repository, not a sample.

    It runs against the real deposit when it is on this machine, and skips when it is not.
    """
    if not os.path.isdir(paper_refresh.PAPER):
        pytest.skip(f"the paper repository is not at {paper_refresh.PAPER}")
    names = paper_audit.figures()
    assert len(names) >= 25, f"only {len(names)} figures found; the sweep has lost coverage"
    wrong = []
    import tempfile
    for name in names:
        fig = paper_refresh.figure_dir(name)
        pdf, png = os.path.join(fig, f"{name}.pdf"), os.path.join(fig, f"{name}.png")
        if not (os.path.exists(pdf) and os.path.exists(png)):
            wrong.append(f"{name}: the composed pair is incomplete")
            continue
        with tempfile.TemporaryDirectory(prefix="png_invariant_") as tmp:
            differing = paper_audit._png_check(name, tmp)
        if differing:
            wrong.append(f"{name}: {differing:.4f} of pixels differ from a render of its PDF")
    assert not wrong, ("a composed PNG must be a render of the PDF beside it:\n"
                       + "\n".join(f"  - {w}" for w in wrong))

