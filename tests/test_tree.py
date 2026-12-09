"""The tree of what ParaScape can do, and the rail that draws it (instruction 98, WP7).

Einar: "there should be a tree of things that parascape can do, and this progression
should guide the user to the modual they want. just like in spacr."

Every test here pins something that has to stay true for the tree to be computed rather
than written down, because the failure spaCR records as bug #16i -- two tables of the same
fact, drifting apart silently -- is exactly what a hand-written tree would be.
"""
import pytest
from PySide6 import QtWidgets

from parascape import modules as MOD
from parascape import ports as PORTS
from parascape import tree as T


# ------------------------------------------------------------------ what it computes


def test_the_six_headings_are_einars_own_in_his_order():
    """His decision of 2026-11-12: ParaScape keeps its own headings rather than
    mirroring the sections of spaCR, which describe an imaging pipeline this has not."""
    assert T.SECTIONS == ("Start", "Look up", "Explore", "Ask", "Bring your own", "Data")


def test_the_five_bands_come_from_the_catalogue_rather_than_a_second_list():
    assert T.SECTIONS[1:] == tuple(MOD.SECTIONS)


def test_start_is_not_a_band_of_the_catalogue():
    """It holds no module -- Home is not one and a subject is not one -- and a declared
    band must have modules (`test_no_section_is_empty`). spaCR keeps SECTION_HELP out of
    its SECTION_ORDER for the same reason and records that putting it in was reverted."""
    assert T.START not in MOD.SECTIONS


def test_every_module_is_filed_exactly_once():
    filed = T.modules_in()
    assert sorted(filed) == sorted(m.key for m in MOD.MODULES)
    assert len(filed) == len(set(filed))


def test_a_module_is_filed_under_the_heading_its_catalogue_row_declares():
    for module in MOD.MODULES:
        assert T.section_of(module.key) == module.band, module.key


def test_a_module_leads_to_what_reads_what_it_hands_on():
    """The next steps are `modules.downstream`, which is computed from the declared
    subjects -- the same function the gene card and the module network read."""
    nodes = T.tree()
    for _depth, node in T.walk(nodes):
        if node.kind != "module":
            continue
        steps = [c.key for c in node.children if c.kind == "step"]
        assert steps == list(MOD.downstream(node.key)), node.key


def test_nothing_offers_a_compound_because_nothing_reads_one():
    """Declared in ports and consumed by no module, which is the inventory finding of
    WP1 rather than an oversight. A heading for it would be a dead row."""
    assert PORTS.COMPOUND not in T.subjects_you_can_bring()


def test_a_subject_offers_the_modules_that_read_it_ready_ones_first():
    node = next(n for _d, n in T.walk() if n.kind == "subject" and n.key == PORTS.GENE)
    assert [c.key for c in node.children] == list(MOD.downstream_of_subject(PORTS.GENE))
    blocked = [i for i, c in enumerate(node.children) if c.blocked]
    ready = [i for i, c in enumerate(node.children) if not c.blocked]
    assert not ready or not blocked or min(blocked) > max(ready)


def test_a_module_under_a_subject_is_a_reference_not_a_second_filing():
    """`test_module_catalogue.py::test_no_module_is_in_two_sections` is untouched and
    still passes, because the catalogue has not changed. The rows under Start point at
    the modules filed elsewhere and say so, which is what keeps both true at once."""
    for _depth, node in T.walk():
        if node.kind == "step":
            assert node.reference
            assert T.section_of(node.key) != T.START


def test_the_tree_is_four_levels_and_no_deeper():
    assert max(depth for depth, _n in T.walk()) == 2


# ------------------------------------------------------------------------ the rail


@pytest.fixture(scope="module")
def qapp():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def shown(rows) -> list:
    """The rows of the rail that are not folded away.

    `isVisible` is False for every child until the rail itself is on screen, and these
    tests build the rail alone, so the question asked is whether anything HID the row --
    which is `isHidden`, the same distinction `landing_install.fit_landing` records.
    """
    return [row for row in rows if not row.isHidden()]


