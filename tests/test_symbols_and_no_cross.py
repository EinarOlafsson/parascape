"""Symbols are spaCR's, from one provider; a small cross closes things; no search field has one.

Einar, 2026-11-12: "I don't like the little x cross (I don't want to see that anywhere)" and "the
symbols should be exactly the same as spaCR and the ai symbol should work in the same way".
Revised by Einar, 2026-11-24: "the evidence tab can have a cross to the top right not a close
button, use the x throughout and always opt for more discreet GUI elements". So a closable dock
or tab is now right, and what is defended is: a module with a symbol, no clear-button cross in a
search field (Escape empties it), and no worded "Close" button where a cross would do.
"""
import os
import re
from pathlib import Path

import pytest
from PySide6 import QtCore, QtGui, QtWidgets

from parascape import iconset, modules as MOD

ROOT = Path(__file__).resolve().parent.parent / "parascape"


# --------------------------------------------------------------- the symbols


def test_every_module_has_a_shipped_spacr_symbol():
    assert iconset.problems([m.key for m in MOD.MODULES]) == []


def test_every_symbol_is_a_copy_of_spacr_artwork_that_exists_in_spacr():
    """Same artwork as spaCR means the same file names as spaCR; a look-alike would have its own."""
    spacr = Path("/media/carruthers/mnt3/claude/spacr-756-nightly/spacr/resources/icons")
    if not spacr.is_dir():
        pytest.skip("no spaCR checkout beside this one")
    shipped = sorted(p.name for p in iconset.ICON_DIR.glob("*.png"))
    assert shipped
    for name in shipped:
        assert (spacr / name).is_file(), f"{name} is not a spaCR symbol"
        assert (spacr / name).read_bytes() == (iconset.ICON_DIR / name).read_bytes(), \
            f"{name} differs from the spaCR artwork"


def test_a_missing_symbol_is_loud_in_a_test_not_a_blank_square():
    assert iconset.strict(), "a test run is strict by default"
    with pytest.raises(iconset.MissingIcon):
        iconset.module_icon_name("no_such_module")
    with pytest.raises(iconset.MissingIcon):
        iconset.kind_icon_name("no_such_kind")
    with pytest.raises(iconset.MissingIcon):
        iconset.icon_file("no_such_artwork")


def test_outside_a_test_a_missing_symbol_falls_back_and_says_so(monkeypatch, caplog):
    monkeypatch.setenv(iconset.ENV_STRICT, "0")
    with caplog.at_level("WARNING", logger="parascape.iconset"):
        assert iconset.module_icon_name("no_such_module") == iconset.FALLBACK
    assert "no_such_module" in caplog.text


def test_every_symbol_renders_visible_pixels_in_the_ink_of_the_theme(qapp):
    from parascape import theme as TH
    for key in [m.key for m in MOD.MODULES] + ["home"]:
        for theme in ("dark", "light"):
            pm = iconset.pixmap(iconset.module_icon_file(key), 48, theme)
            assert not pm.isNull(), key
            img = pm.toImage()
            ink = QtGui.QColor(TH.palette_for(theme)["fg"])
            seen = [img.pixelColor(x, y) for x in range(0, img.width(), 2)
                    for y in range(0, img.height(), 2) if img.pixelColor(x, y).alpha() > 200]
            assert seen, f"{key} draws nothing on {theme}"
            assert all(abs(c.red() - ink.red()) < 3 and abs(c.green() - ink.green()) < 3 for c in seen)


def test_nothing_else_loads_a_spacr_symbol_by_path():
    """One provider: a symbol built some other way could drift from spaCR unnoticed."""
    offenders = []
    for path in ROOT.glob("*.py"):
        if path.name == "iconset.py":
            continue
        text = path.read_text(encoding="utf8")
        if re.search(r"icons[\"'],\s*[\"']spacr|icons/spacr", text):
            offenders.append(path.name)
    assert offenders == [], f"load symbols through parascape.iconset, not by path: {offenders}"


def test_the_ai_symbol_is_the_spacr_ring_and_dot(qapp):
    """Off: a ring. On: a ring and a dot in the colour of the provider. The same as spaCR."""
    from parascape.ai_button import AiButton, PROVIDER_COLORS
    button = AiButton()
    button.resize(36, 36)
    assert button.size() == QtCore.QSize(36, 36)
    off = button.grab().toImage()
    centre = QtCore.QPoint(18, 18)
    assert off.pixelColor(centre).alpha() == 0, "no dot while the assistant is off"
    button.setChecked(True)
    for name, colour in PROVIDER_COLORS.items():
        button.set_provider(name)
        on = button.grab().toImage()
        got = on.pixelColor(centre)
        want = QtGui.QColor(colour)
        assert (got.red(), got.green(), got.blue()) == (want.red(), want.green(), want.blue()), name
        assert got.alpha() == 255


# ------------------------------------------------------------- no small cross


def test_no_source_file_switches_a_clear_button_on_or_adds_a_worded_close():
    """Cheap guard at the source, beside the walk of the real window below."""
    bad = []
    for path in ROOT.glob("*.py"):
        if path.name == "no_cross.py":
            continue
        for number, line in enumerate(path.read_text(encoding="utf8").splitlines(), 1):
            code = line.split("#")[0]
            if re.search(r"setClearButtonEnabled\(\s*True|QPushButton\(\s*[\"']Close[\"']\s*\)", code):
                bad.append(f"{path.name}:{number}")
    assert bad == []


