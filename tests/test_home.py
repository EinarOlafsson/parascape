"""The home screen: what it offers, and what it admits it cannot do.

This replaces the Gene/List/Label node model as the front door. The tests that
matter here are not about layout -- they are about honesty. A home screen that
hides what is missing teaches the user the feature never existed; one that greys
it out with the reason teaches them what to go and get.
"""
import pytest

from parascape import modules as MOD


# --------------------------------------------------------------------- catalogue


def test_every_module_belongs_to_a_declared_band():
    declared = {title for title, _ in MOD.BANDS}
    for m in MOD.MODULES:
        assert m.band in declared, f"{m.key} sits in an undeclared band {m.band!r}"


def test_the_bands_answer_what_the_person_came_to_do():
    """Bands are tasks, not data shapes. The node model named them after the
    matrix -- a row, a block of rows, a column -- which is correct about the data
    and useless as a front door: nobody arrives wanting a column."""
    assert [t for t, _ in MOD.BANDS] == [
        "Look up", "Explore", "Ask", "Bring your own", "Data"]
    for _, note in MOD.BANDS:
        assert note.endswith("."), "a band says what you have, in a sentence"


def test_every_module_says_what_you_get_not_what_it_is():
    for m in MOD.MODULES:
        assert m.note, f"{m.key} has no note; a one-word tile is unidentifiable"
        assert len(m.name.split()) <= 2, f"{m.name!r} is not a one or two word title"
        assert not m.note[0].isupper() or m.note.split()[0] in ("CSV", "ParaScape"), \
            f"{m.key}: the note is a continuation of the name, not a new sentence"


def test_module_keys_are_unique():
    keys = [m.key for m in MOD.MODULES]
    assert len(keys) == len(set(keys))


# ------------------------------------------------------------------ availability


# ------------------------------------------------------------------------ search


def test_search_is_empty_for_nothing():
    assert MOD.search("") == ()
    assert MOD.search("   ") == ()


# -------------------------------------------------------------------- the widget


