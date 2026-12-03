"""Einar, 2026-12-03: every figure in the paper repository must be on its README page.

He had spent the morning on the inference figures of 2026-12-03 and, seeing a README that listed
only `main_figures/figure_1..12`, believed the morning's work lost. It was not lost -- it had never
been on the page. These tests hold the rule that makes that impossible to repeat:

  * `tools/build_readme.py` discovers figure images from the FILESYSTEM, not from its registry, so
    a new figure folder reaches the page on its own;
  * an image with no registry entry still reaches the page, in the "Not yet placed" section;
  * the committed README.md names every image the repository holds, and every figure folder;
  * the build refuses to write a README that leaves an image off.

The tests over a temporary tree need nothing but the module. The tests over the real paper
repository skip when it is not on this machine, which is the case on CI.
"""
from __future__ import annotations

import importlib.util
import os
import re

import pytest

PAPER = os.environ.get("PARASCAPE_PAPER", "/media/carruthers/mnt3/claude/parascape-paper")
BUILD = os.path.join(PAPER, "tools", "build_readme.py")


def _module():
    """`tools/build_readme.py` of the paper repository, imported by path."""
    spec = importlib.util.spec_from_file_location("parascape_build_readme", BUILD)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


pytestmark = pytest.mark.skipif(not os.path.exists(BUILD),
                                reason=f"the paper repository is not at {PAPER}")


@pytest.fixture
def mod():
    return _module()


# ------------------------------------------------------------------ the rule, on a temporary tree
def _png(path: str) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    # The smallest valid PNG; the tests only ever look at the path.
    with open(path, "wb") as fh:
        fh.write(bytes.fromhex("89504e470d0a1a0a0000000d49484452000000010000000108060000"
                               "001f15c4890000000a49444154789c6300010000050001"
                               "0d0a2db40000000049454e44ae426082"))


@pytest.fixture
def tree(tmp_path, mod, monkeypatch):
    """A tiny repository: one figure, one panel, one slide, one stray image."""
    monkeypatch.setattr(mod, "REPO", str(tmp_path))
    _png(str(tmp_path / "main_figures" / "figure_1" / "figure_1.png"))
    _png(str(tmp_path / "main_figures" / "figure_1" / "panel_a" / "panel_a.png"))
    _png(str(tmp_path / "slides" / "images" / "slide_01.jpg"))
    _png(str(tmp_path / "new_work" / "fig_brand_new.png"))
    return tmp_path


def test_a_panel_image_and_a_slide_are_not_counted_as_figures(tree, mod):
    found = mod.images()
    assert "main_figures/figure_1/figure_1.png" in found
    assert "new_work/fig_brand_new.png" in found
    assert not [f for f in found if "panel_a" in f], "a panel is part of a figure, not a figure"
    assert not [f for f in found if f.startswith("slides/")], "the deck is built from the figures"


def test_a_figure_with_no_registry_entry_is_reported_as_unplaced(tree, mod):
    """This is the guarantee: discovery is from the files, so a new folder cannot be invisible."""
    reg = {"releases": {}, "sections": [{"key": "main", "heading": "x", "blurb": "y"}],
           "entries": [{"id": "figure_1", "section": "main", "number": "Figure 1",
                        "title": "t", "line": "l",
                        "image": "main_figures/figure_1/figure_1.png"}]}
    cov = mod.coverage(reg)
    assert cov["unplaced"] == ["new_work/fig_brand_new.png"]
    assert cov["missing_files"] == []


def test_an_entry_naming_a_file_that_is_not_there_is_reported(tree, mod):
    reg = {"releases": {}, "sections": [], "entries": [
        {"id": "x", "section": "main", "number": "Figure 9", "title": "t", "line": "l",
         "image": "main_figures/figure_9/figure_9.png"}]}
    assert mod.coverage(reg)["missing_files"] == ["main_figures/figure_9/figure_9.png"]


def test_an_image_claimed_as_an_option_counts_as_accounted_for(tree, mod):
    """An option version is listed under its figure, not embedded; it is still on the page."""
    reg = {"releases": {}, "sections": [], "entries": [
        {"id": "figure_1", "section": "main", "number": "Figure 1", "title": "t", "line": "l",
         "image": "main_figures/figure_1/figure_1.png",
         "extras": [{"path": "new_work/fig_brand_new.png", "note": "an option not taken"}]}]}
    assert mod.coverage(reg)["unplaced"] == []
    assert mod.claimed(reg)["new_work/fig_brand_new.png"] == "listed"


def test_extra_globs_account_for_a_whole_round_of_options(tree, mod):
    for i in (1, 2, 3):
        _png(str(tree / "new_work" / f"fig_v0{i}.png"))
    reg = {"releases": {}, "sections": [], "entries": [
        {"id": "figure_1", "section": "main", "number": "Figure 1", "title": "t", "line": "l",
         "image": "main_figures/figure_1/figure_1.png",
         "extras": [{"path": "new_work/fig_brand_new.png", "note": "n"}],
         "extra_globs": [{"glob": "new_work/fig_v0?.png", "note": "one of the options"}]}]}
    assert mod.coverage(reg)["unplaced"] == []


# ------------------------------------------------------------- the rule, on the real README.md
@pytest.fixture
def readme():
    path = os.path.join(PAPER, "README.md")
    if not os.path.exists(path):
        pytest.skip("the paper repository holds no README.md")
    return open(path).read()


def test_every_image_in_the_repository_is_on_the_readme_page(mod, readme):
    """The test Einar asked for: no figure may be missing from the page."""
    missing = [i for i in mod.images() if i not in readme]
    assert missing == [], f"{len(missing)} images are not on the README page: {missing[:10]}"


def test_every_figure_folder_is_on_the_readme_page(mod, readme):
    missing = [d for d in mod.figure_dirs() if d not in readme]
    assert missing == [], f"figure folders missing from the README page: {missing}"


def test_every_registry_entry_reached_the_page_with_its_number_and_release(mod, readme):
    reg = mod.load_registry()
    for e in reg["entries"]:
        assert f"#### {e['number']}. {e['title']}" in readme, f"{e['id']} has no heading"
        rel = reg["releases"].get(e.get("release", ""), e.get("release", ""))
        if rel:
            assert rel in readme, f"{e['id']} is on the page without its data release"


def test_the_numbering_is_one_sequence_with_no_gap_and_no_repeat(mod):
    reg = mod.load_registry()
    numbers = [int(re.match(r"Figure (\d+)$", e["number"]).group(1))
               for e in reg["entries"] if re.match(r"Figure \d+$", e["number"])]
    assert sorted(numbers) == list(range(1, len(numbers) + 1)), \
        "the main figures must be one sequence 1..N: two sets of numbers is what confused Einar"


def test_an_unregistered_image_is_written_onto_the_page_by_the_build(mod, monkeypatch, tmp_path):
    """The guarantee, end to end: a figure nobody registered still reaches the page."""
    stray = "new_work/a_figure_nobody_registered.png"
    real = mod.images
    monkeypatch.setattr(mod, "images", lambda: real() + [stray])
    page = tmp_path / "README.md"
    mod.main(out=str(page))
    text = page.read_text()
    assert stray in text
    assert "Not yet placed" in text


def test_the_build_refuses_a_readme_that_would_leave_an_image_off(mod, monkeypatch, tmp_path):
    """The build itself is the guard, not only this test file.

    The situation simulated is a registry whose entry sits in a section the page does not print:
    the image counts as accounted for, so it is not added to "Not yet placed", and it reaches the
    page nowhere at all. The build must refuse rather than write a page short of a figure.
    """
    real = mod.coverage
    monkeypatch.setattr(mod, "coverage",
                        lambda reg: {**real(reg),
                                     "images": ["a_figure_that_is_nowhere_on_the_page.png"],
                                     "unplaced": []})
    with pytest.raises(SystemExit) as err:
        mod.main(out=str(tmp_path / "README.md"))
    assert "not on the page" in str(err.value)
    assert not (tmp_path / "README.md").exists(), "a refused build must write nothing"
