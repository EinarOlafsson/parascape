"""The search beside the Help menu: what it can find, where it sits, and where each result lands.

The index half is tested without a window, because it is meant to work without one; the field half is
tested on a real window, because "the exact place" is only meaningful there -- a strategy result that
reports success while the Strategies tab shows a different strategy is the failure this is for.
"""
import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("PYQTGRAPH_QT_LIB", "PySide6")

from PySide6 import QtCore, QtGui, QtTest, QtWidgets  # noqa: E402

from parascape import help_index as HI  # noqa: E402


# --------------------------------------------------------------------------- the index, headless
def test_every_strategy_is_in_the_index_with_its_key():
    from parascape import strategies as S
    rows = HI.strategy_entries()
    assert {e.data["key"] for e in rows} == {s.key for s in S.catalog()}
    one = next(e for e in rows if e.data["key"] == S.catalog()[0].key)
    s = S.catalog()[0]
    assert one.title == f"{s.number:02d} · {s.name}"
    assert s.family in one.subtitle
    assert s.method in one.description and s.key in one.description


def test_every_slot_and_every_dataset_is_in_the_index():
    from parascape import datasets as D
    from parascape import slots as SL
    slots = HI.slot_entries()
    assert len(slots) == len(SL.all_slots())
    assert {(e.data["organism"], e.data["name"]) for e in slots} == \
        {(s.organism, s.name) for s in SL.all_slots()}
    assert {e.data["key"] for e in HI.dataset_entries()} == {d.key for d in D.REGISTRY}


def test_the_guide_is_indexed_by_heading_and_code_blocks_are_not_headings():
    rows = HI.doc_entries()
    pages = {os.path.basename(e.data.get("path", "")) for e in rows}
    assert "guide.md" in pages and "strategies.md" in pages
    guide = [e for e in rows if e.data.get("path", "").endswith("guide.md")]
    first = open(os.path.join(HI.DOCS_DIR, "guide.md"), encoding="utf8").readline().lstrip("# ").strip()
    assert any(e.title == HI._heading_text(first) for e in guide)
    assert not any(e.title.startswith(("import ", "python ", "pip ")) for e in rows)


def test_without_a_docs_directory_the_published_pages_stand_in(tmp_path):
    rows = HI.doc_entries(str(tmp_path / "nowhere"))
    assert rows and all(e.data["url"].startswith(HI.SITE) for e in rows)
    assert any(e.title == "User guide" for e in rows)


def test_tutorials_are_indexed_with_their_sections():
    rows = HI.tutorial_entries()
    assert any(e.title == "The complete guide to ParaScape" for e in rows)
    assert any(e.data.get("anchor") for e in rows), "the complete guide's sections have anchors"


def test_a_name_typed_in_full_beats_a_word_in_a_description():
    rows = [HI.entry("action", "Spin", "View", "rotate"),
            HI.entry("setting", "spin speed", "Preferences", "how fast"),
            HI.entry("doc", "Rotation", "Guide", "press spin to rotate")]
    got = HI.search(rows, "spin")
    assert [e.title for e in got] == ["Spin", "spin speed", "Rotation"]


def test_a_second_word_narrows_the_list():
    rows = HI.static_entries()
    one, two = HI.search(rows, "hdbscan", per_kind=None, limit=999), \
        HI.search(rows, "hdbscan gene", per_kind=None, limit=999)
    assert two and len(two) < len(one)
    assert set(two) <= set(one)


def test_a_method_finds_every_strategy_that_uses_it():
    from parascape import strategies as S
    got = HI.search(HI.static_entries(), "hdbscan", per_kind=None, limit=999)
    found = {e.data["key"] for e in got if e.kind == "strategy"}
    assert found == {s.key for s in S.catalog() if "HDBSCAN" in s.method}


def test_one_kind_cannot_take_every_seat():
    got = HI.search(HI.static_entries(), "transcription", limit=24)
    kinds = [e.kind for e in got]
    assert max(kinds.count(k) for k in set(kinds)) <= HI.PER_KIND_LIMIT
    assert len(set(kinds)) > 1


def test_a_misspelled_name_is_still_found():
    rows = [HI.entry("setting", "cell_diameter", "Analysis"), HI.entry("setting", "save_map", "")]
    assert HI.search(rows, "clldiam")[0].title == "cell_diameter"


def test_tooltip_markup_is_not_what_gets_matched():
    assert HI.plain('<div style="white-space:pre">Spin&#160;it&#160;&#160;</div>') == "Spin it"
    assert HI.clean_label("&Export image…") == "Export image"


