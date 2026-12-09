"""Every view the catalogue declares is real, named and reachable -- and the reverse.

Instruction 98, WP1 counted what WP10 had to fix: 29 tabs inside five docks and four
further windows that **the navigator could not name at all**. That is the whole of the
complaint from Einar that "everything behind the navigator seems to be unchanged": the
modules were in the right shell and the views inside them had no names anybody could type.

WP10 declares each of them on the module whose panel holds it
(:class:`parascape.modules.View`). These tests hold the two directions that matter:

1. a declared view exists in a real window -- the tab is there, or the window method is;
2. a tab that exists is declared, or is a module in its own right, or is a signpost left
   where a module took its controls.

The second is the direction the first version of the module catalogue got wrong: it was
written from memory and pointed six modules at views that did not exist. A table checked
only against itself is the bug spaCR records as #16i.
"""
import pytest
from PySide6 import QtWidgets

from parascape import modules as MOD


# ------------------------------------------------------- what can be checked with no Qt

def test_every_view_says_what_it_shows_and_where_it_is():
    for module, view in MOD.views():
        assert view.name.strip(), f"{module.key} has a view with no name"
        assert len(view.shows.split()) >= 6, \
            f"{module.key} ▸ {view.name}: {view.shows!r} says nothing about the data"
        assert view.opens.strip(), f"{module.key} ▸ {view.name} opens nothing"


def test_a_view_is_declared_on_exactly_one_module():
    """Two modules claiming one tab is two places to look for it, which is the thing the
    one catalogue exists to stop."""
    seen = {}
    for module, view in MOD.views():
        key = (view.opens, view.name.lower())
        assert key not in seen, f"{view.name} is on {seen.get(key)} and on {module.key}"
        seen[key] = module.key


def test_an_unknown_view_raises_rather_than_answering_none():
    with pytest.raises(KeyError):
        MOD.find_view("a view nobody declared")


# ------------------------------------------------------------------- in a real window


def _docks(win):
    return {d.windowTitle(): d for d in win.findChildren(QtWidgets.QDockWidget)}


def _tabs_widget(panel):
    """The tab widget of a panel, which may be the panel itself."""
    if isinstance(panel, QtWidgets.QTabWidget):
        return panel
    return panel.findChild(QtWidgets.QTabWidget) if panel is not None else None


