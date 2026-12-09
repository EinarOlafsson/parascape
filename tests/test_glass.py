"""Translucent black, rounded windows: the colours, what is dressed, and the opaque fallback.

Each claim the theme makes is checked on the object it is made about: a menu that is said to be
translucent carries the attribute that makes it so, a dialog said to be rounded has no square frame
and paints nothing in its corners, and a display without a compositor gets opaque near-black and a
rounded mask rather than a translucent window it cannot show.
"""
import os
import re

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("PYQTGRAPH_QT_LIB", "PySide6")

from PySide6 import QtCore, QtTest, QtWidgets  # noqa: E402

from parascape import glass  # noqa: E402
from parascape import theme as TH  # noqa: E402

W = QtCore.Qt.WidgetAttribute


# --------------------------------------------------------------------------- colours
@pytest.mark.parametrize("theme,ink", [("dark", 0), ("slate", 0), ("light", 255), ("paper", 255)])
def test_glass_is_black_on_a_dark_theme_and_white_on_a_light_one(theme, ink):
    for role in ("menu", "tooltip", "popup", "dialog"):
        colour = TH.glass(theme, role)
        assert colour.startswith(f"rgba({ink}, {ink}, {ink}, ")
        alpha = float(colour.rsplit(",", 1)[1].rstrip(")"))
        assert 0.8 <= alpha < 1.0, "translucent, but not so thin the text competes with the map"


def test_without_a_compositor_the_same_glass_is_opaque_and_near_the_theme_ground():
    dark = TH.glass("dark", "menu", translucent=False)
    assert re.fullmatch(r"#[0-9a-f]{6}", dark)
    assert max(int(dark[i:i + 2], 16) for i in (1, 3, 5)) < 0x10, "near-black, not grey"
    light = TH.glass("light", "menu", translucent=False)
    assert min(int(light[i:i + 2], 16) for i in (1, 3, 5)) > 0xf0


def _rule(sheet, selector):
    m = re.search(re.escape(selector) + r"\s*\{([^}]*)\}", sheet)
    assert m, f"no rule for {selector}"
    return m.group(1)


def test_menus_tooltips_and_lists_are_rounded_glass_in_the_stylesheet():
    sheet = TH.stylesheet("dark")
    # Menus and drop-down lists are SOLID near-black (Einar, 2026-11-06: "dropdowns and right click menus
    # should not be transparent"); tooltips keep the glass. All stay rounded.
    for selector in ("QMenu", "QComboBox QAbstractItemView"):
        rule = _rule(sheet, selector)
        assert "rgba(" not in rule.split("border")[0], f"{selector} must be solid"
        assert "border-radius" in rule, f"{selector} has square corners"
    for selector in ("QToolTip",):
        rule = _rule(sheet, selector)
        assert "rgba(0, 0, 0, " in rule, f"{selector} is not black glass"
        assert "border-radius" in rule, f"{selector} has square corners"
    item = _rule(sheet, "QMenu::item")
    assert "border-radius" in item, "menu items are rounded pills, as in spaCR"
    bar = _rule(sheet, "QMenuBar::item:selected, QMenuBar::item:pressed")
    assert TH.palette_for("dark")["accent"] in bar, "the pointed-at word lights, spaCR's convention"
    assert "transparent" not in bar


def test_an_opaque_display_gets_no_translucent_popups():
    sheet = TH.stylesheet("dark", translucent=False)
    for selector in ("QMenu", "QToolTip", "QComboBox QAbstractItemView"):
        assert "rgba(" not in _rule(sheet, selector)


def test_fields_stay_readable_on_every_theme():
    """The field grey is dark in every theme, so its text must be light in every theme."""
    def luminance(h):
        lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
               for c in TH.rgbf(h)[:3]]
        return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
    for theme in TH.THEMES:
        rule = _rule(TH.stylesheet(theme), "QComboBox, QSpinBox, QDoubleSpinBox, QLineEdit, "
                                           "QPlainTextEdit, QTextEdit, QAbstractSpinBox")
        text = re.search(r"color:\s*(#[0-9a-fA-F]{6})", rule).group(1)
        ratio = (luminance(text) + 0.05) / (luminance(TH.FIELD_GREY) + 0.05)
        assert ratio > 7, f"{theme}: field text contrast {ratio:.1f}:1"  # WCAG AAA


# --------------------------------------------------------------------------- the display
def test_the_override_decides_whether_windows_are_translucent(monkeypatch):
    monkeypatch.setenv(glass.ENV_OVERRIDE, "0")
    assert glass.compositing_available() is False
    monkeypatch.setenv(glass.ENV_OVERRIDE, "1")
    assert glass.compositing_available() is True


def test_an_x11_display_that_cannot_be_asked_is_not_assumed_to_composite(monkeypatch):
    monkeypatch.delenv("DISPLAY", raising=False)
    assert glass._x11_compositor() is None
    monkeypatch.setenv("DISPLAY", ":987654")          # nothing listens there
    assert glass._x11_compositor() is None


# --------------------------------------------------------------------------- dressed windows
def _dialog():
    d = QtWidgets.QDialog()
    d.setWindowTitle("A dressed window")
    lay = QtWidgets.QVBoxLayout(d)
    lay.addWidget(QtWidgets.QLabel("Some words, " * 6))
    box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Close)
    box.rejected.connect(d.reject)
    lay.addWidget(box)
    return d


    # The guided-workflow window was dressed here too. Instruction 98, WP10, retired it: its
    # three tabs are the Gene, Predict and Screen modules, which live in the module shell and
    # are not floating windows, so there is no glass to check on them.


