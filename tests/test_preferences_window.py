"""Preferences as a spaCR-style window, and the Navigator's resizable answer panel.

Einar, 2026-11-30: Preferences must pop up on top without moving ParaScape to another module
(it dropped him on the gene card), it must hold every setting -- the AI ones included -- and the
Navigator's text box at the bottom must be larger and adjustable in height, as in spaCR.

Every test drives the REAL Window offscreen; the settings file is the temporary one conftest set.
"""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

from parascape import paths  # noqa: E402

pytestmark = pytest.mark.skipif(
    not os.path.exists(os.path.join(paths.data_dir(), "graph.npz")),
    reason="no built cache; run python -m parascape.build_graph")


@pytest.fixture(scope="module")
def win(qapp):
    from parascape.app import Window
    before = QtGui.QFont(qapp.font())
    w = Window()
    w.resize(1280, 800)
    w.show()
    qapp.processEvents()
    yield w
    prefs = getattr(w, "_prefs", None)
    if prefs is not None:
        prefs.hide()
    w.close()
    qapp.setFont(before)


def _where(w):
    """What the main window is showing: the landing and its page, and the raised docks."""
    landing = getattr(w, "landing", None)
    return (landing is not None and landing.isVisible(),
            getattr(landing, "page", None),
            landing.stack.currentIndex() if landing is not None else None,
            sorted(d.windowTitle() for d in w.findChildren(QtWidgets.QDockWidget)
                   if d.isVisible()))


def test_opening_preferences_leaves_the_page_where_it_was(win, qapp):
    """The bug: the menu watcher took the landing away for every File command, Preferences
    included, which dropped the window onto the panel underneath (the gene card)."""
    from parascape import landing_install as LI
    LI.enter_landing(win)
    qapp.processEvents()
    before = _where(win)
    assert before[0], "the landing should be up to start with"
    win.preferences_action.trigger()
    for _ in range(5):
        qapp.processEvents()
    assert win._prefs.isVisible()
    assert _where(win) == before
    win._prefs.reject()
    qapp.processEvents()
    assert _where(win) == before


def test_preferences_is_spacr_shaped(win):
    from parascape.preferences_window import CATEGORIES
    d = win.preferences_dialog()
    assert d.page_names() == list(CATEGORIES)
    assert [d.sidebar.item(i).text() for i in range(d.sidebar.count())] == list(CATEGORIES)
    assert not d.tabs.tabBar().isVisible()
    for button in (d.ok_button, d.apply_button, d.cancel_button, d.restore_button):
        assert button is not None and button.isEnabled()
    assert d.search.placeholderText()
    assert not d.isModal()


@pytest.mark.parametrize("name", ["General", "Appearance", "Map", "Background", "Window",
                                  "Performance", "Data", "AI", "Privacy", "Logging"])
def test_every_page_builds_with_rows(win, name):
    d = win.preferences_dialog()
    assert d.show_page(name)
    assert d.sidebar.currentItem().text() == name
    form = d._forms[name]
    assert form.rowCount() >= 2, f"{name} is nearly empty"


def test_the_ai_page_has_spacrs_choices_and_reaches_the_assistants(win, qapp):
    from parascape import chat
    from parascape.navigator import NavigatorPage
    d = win.preferences_dialog()
    box = win.pref_ai_provider
    assert [box.itemData(i) for i in range(box.count())] == [""] + [p.name for p in chat.PROVIDERS]
    box.setCurrentIndex(box.findData("parascape"))
    s = QtCore.QSettings("parascape", "parascape")
    assert s.value("navigator/ai_provider") == "parascape"
    for page in win.findChildren(NavigatorPage):
        assert page._ai_provider == "parascape"
    assert win.chat.provider_box.currentData() == "parascape"
    assert "free ParaScape AI" in win.pref_ai_status.text()
    rows = [d._forms["AI"].itemAt(r, QtWidgets.QFormLayout.ItemRole.LabelRole)
            for r in range(d._forms["AI"].rowCount())]
    labels = {i.widget().text() for i in rows if i is not None and i.widget() is not None}
    assert {"assistant", "API keys", "free AI endpoint", "model"} <= labels
    box.setCurrentIndex(box.findData(""))
    assert not s.contains("navigator/ai_provider")


def test_settings_round_trip_and_cancel_reverts(win, qapp):
    from parascape.backdrops import _compat as AC
    d = win.open_preferences()
    s = AC._settings()                      # relay/* and ambient/* live in the shell's store
    d.take_snapshot()
    spin = win.spin_speed.value()
    win.spin_speed.setValue(1.25)
    win.pref_error_reports.setCurrentIndex(win.pref_error_reports.findData("never"))
    win.pref_reduce_motion.setChecked(True)                 # what a click does
    win.pref_reduce_motion.toggled.emit(True)
    assert s.value("relay/send_errors") == "never"
    assert str(s.value("ambient/reduce_motion")).lower() == "true"
    d.apply()                                               # kept
    win.pref_error_reports.setCurrentIndex(win.pref_error_reports.findData("always"))
    assert s.value("relay/send_errors") == "always"
    d.reject()                                              # back to the Apply
    assert s.value("relay/send_errors") == "never"
    assert win.spin_speed.value() == 1.25
    # A new Preferences built from the stored values reads them back.
    win._prefs = None
    d2 = win.preferences_dialog()
    assert win.pref_error_reports.currentData() == "never"
    assert win.pref_reduce_motion.isChecked()
    assert d2.restore_defaults() > 0
    assert win.pref_error_reports.currentData() == "ask"
    assert not win.pref_reduce_motion.isChecked()
    assert abs(win.spin_speed.value() - 0.35) < 1e-9
    d2.accept()
    assert s.value("relay/send_errors") == "ask"
    win.spin_speed.setValue(spin)


def test_search_narrows_the_categories(win):
    d = win.preferences_dialog()
    hits = d.filter("assistant")
    assert "AI" in hits
    assert d.tabs.tabText(d.tabs.currentIndex()) in hits
    assert d.filter("zzzz-no-such-setting") == []
    assert len(d.filter("")) == d.tabs.count()


def test_help_search_still_finds_a_preference(win):
    from parascape import help_index as HI
    entries = [e for e in HI.setting_entries(win) if e.data.get("preferences") == "AI"]
    assert any(e.title == "assistant" for e in entries)


# --------------------------------------------------------------------------- the Navigator panel
def _navigator(win):
    from parascape.navigator import NavigatorPage
    pages = win.findChildren(NavigatorPage)
    assert pages
    return pages[0]


def test_the_navigator_panel_is_larger_and_drags_and_is_remembered(win, qapp):
    from parascape import navigator as N
    page = _navigator(win)
    page.resize(1200, 800)
    page.reset_details_height()
    default = page.details.height()
    assert default > N.DETAILS_H, "the panel should open larger than the old 150 px"
    assert default == min(page.max_details_height(), page.default_details_height())
    bottom = page.details.geometry().bottom()
    grip = page.details_grip
    assert grip.parent() is page.details and grip.cursor().shape() == \
        QtCore.Qt.CursorShape.SizeVerCursor
    # Drag the grip up by 120 px: the panel grows, its lower edge stays.
    start = QtCore.QPointF(10, 4)
    gstart = QtCore.QPointF(grip.mapToGlobal(start.toPoint()))
    for kind, delta in ((QtCore.QEvent.Type.MouseButtonPress, 0),
                        (QtCore.QEvent.Type.MouseMove, -120),
                        (QtCore.QEvent.Type.MouseButtonRelease, -120)):
        g = gstart + QtCore.QPointF(0, delta)
        ev = QtGui.QMouseEvent(kind, start + QtCore.QPointF(0, delta), g,
                               QtCore.Qt.MouseButton.LeftButton,
                               QtCore.Qt.MouseButton.LeftButton
                               if kind != QtCore.QEvent.Type.MouseButtonRelease
                               else QtCore.Qt.MouseButton.NoButton,
                               QtCore.Qt.KeyboardModifier.NoModifier)
        QtWidgets.QApplication.sendEvent(grip, ev)
    grown = page.details.height()
    assert grown == min(page.max_details_height(), default + 120)
    assert page.details.geometry().bottom() == bottom
    s = QtCore.QSettings("parascape", "parascape")
    assert int(float(s.value(N.DETAILS_KEY))) == grown
    # Remembered: a new page opens at the dragged height.
    other = N.NavigatorPage()
    other.resize(1200, 800)
    other._arrange(animate=False)
    assert other.details.height() == grown
    other.deleteLater()
    # Never smaller than the floor, never past the page.
    page.set_details_height(10)
    assert page.details.height() == N.DETAILS_MIN_H
    page.set_details_height(10_000)
    assert page.details.height() == page.max_details_height()
    page.reset_details_height()
    assert page.details.height() == default
    assert not s.contains(N.DETAILS_KEY)


# --------------------------------------------------------------------------- Home
def _home_state(win):
    landing = win.landing
    nav = landing.navigator
    return landing.isVisible(), landing.page, nav.field.text(), bool(nav._path)


@pytest.mark.parametrize("start", ["module shell", "tiles", "dock module", "search results"])
def test_home_in_navigator_mode_goes_to_the_navigator_screen(win, qapp, start):
    """Einar, 2026-11-30: "if i press home in navigator mode i should go to the navigator
    screen" -- from a module, from the tiles, from a panel module, from old results; by the
    Home command and by Home in the tree."""
    from parascape import landing_install as LI
    landing = win.landing
    landing.set_navigator_enabled(True)
    LI.enter_landing(win)
    if start == "module shell":
        LI.open_module(win, "gene")
    elif start == "tiles":
        landing.show_page("Modules")
    elif start == "dock module":
        LI.leave_landing(win)
    else:
        landing.show_page("Navigator")
        landing.navigator.field.setText("GRA7")
        landing.navigator.submit()
    qapp.processEvents()
    for route in ("action", "tree"):
        if route == "action":
            win.landing_home_action.trigger()
        else:
            if start == "dock module":
                LI.leave_landing(win)
            landing._from_dock("home")
        qapp.processEvents()
        assert _home_state(win) == (True, "Navigator", "", False), (start, route)
