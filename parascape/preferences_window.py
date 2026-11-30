"""The Preferences window, laid out as spaCR lays out its own.

Einar, 2026-11-30: "if i press preferences i want a spacr style preferences window. this window
should pop up, it should not make the parascape window go to some other parascape module ... and
there are no where near enough settings in the preferences popup ... i was trying to get to the AI
settings and they were not even there."

So: a window of its own, on top, that never moves the page underneath; the categories down the
left, one page each, a search field over them; and the four buttons spaCR has -- OK, Apply,
Cancel and Restore defaults.

Changes are previewed live, as they always were here: the map is under the window and a setting
is judged by looking at it. What the buttons add is a way BACK. Every control is registered with
:meth:`PreferencesWindow.bind`, which records its value when the window opens (and again at each
Apply). Cancel -- or closing the window -- puts every control back to that value, which runs the
same handler that applied it, so the program returns to exactly where it was. Restore defaults
sets every control to the value a fresh install has; nothing is kept until OK or Apply.

The pages are tabs of a :class:`QtWidgets.QTabWidget` whose own tab bar is hidden and driven by
the list on the left. Kept as a tab widget because the Help search and its index address a
Preferences setting by tab label and form-row label (`help_index`, `help_search`): one structure
for both, rather than a second list of pages to keep in step.

No window state lives here. The window builds the controls and owns what they do; this module is
the frame, the bindings, the search and the buttons.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Optional

from PySide6 import QtCore, QtGui, QtWidgets

#: The categories, in the order the list shows them. The tab labels ARE these strings, so the
#: Help search index reads them from here.
CATEGORIES = ("General", "Appearance", "Map", "Background", "Window", "Performance",
              "Data", "AI", "Privacy", "Logging")

#: One line under each category's title, saying what is on the page.
CATEGORY_BLURBS = {
    "General": "What ParaScape opens with.",
    "Appearance": "Theme, colours, points and text size.",
    "Map": "How the 3D map moves and is lit.",
    "Background": "The animated field behind the panels.",
    "Window": "How large the main window opens.",
    "Performance": "GPU use for searches and for the animation.",
    "Data": "Where the data lives and where it is downloaded from.",
    "AI": "Which assistant answers, and how it is reached.",
    "Privacy": "What ParaScape may send, and when.",
    "Logging": "What is written to the log file and shown in the console.",
}


@dataclass
class Binding:
    """One control, with the value it reverts to and the value a fresh install has."""
    widget: QtWidgets.QWidget
    default: Any
    page: str
    get: Callable[[], Any]
    set: Callable[[Any], None]
    snapshot: Any = None


def _accessors(w: QtWidgets.QWidget):
    """Read and write a control's value, whatever kind of control it is."""
    if isinstance(w, QtWidgets.QComboBox):
        def get():
            data = w.currentData()
            return data if data is not None else w.currentText()

        def put(v):
            i = w.findData(v)
            if i < 0:
                i = w.findText(str(v))
            if i >= 0:
                w.setCurrentIndex(i)
        return get, put
    if isinstance(w, QtWidgets.QAbstractButton):          # QCheckBox emits toggled itself
        return w.isChecked, lambda v: w.setChecked(bool(v))
    if hasattr(w, "isChecked") and hasattr(w, "setChecked") and hasattr(w, "toggled"):
        # The theme's Switch: setChecked slides the knob WITHOUT emitting, so a revert or a
        # restore would move the knob and leave the setting where it was. Emit it here.
        def put_switch(v):
            v = bool(v)
            if w.isChecked() != v:
                w.setChecked(v)
                w.toggled.emit(v)
        return w.isChecked, put_switch
    if isinstance(w, (QtWidgets.QAbstractSpinBox, QtWidgets.QAbstractSlider)):
        return w.value, w.setValue
    if isinstance(w, QtWidgets.QLineEdit):
        return w.text, lambda v: w.setText(str(v))
    raise TypeError(f"no accessor for {type(w).__name__}")


class PreferencesWindow(QtWidgets.QDialog):
    """Sidebar of categories, one page per category, search, and OK / Apply / Cancel / Restore."""

    def __init__(self, parent=None, title: str = "ParaScape — Preferences"):
        super().__init__(parent)
        self.setObjectName("PreferencesWindow")
        self.setWindowTitle(title)
        self.setModal(False)
        self.bindings: list[Binding] = []
        self._forms: dict[str, QtWidgets.QFormLayout] = {}

        outer = QtWidgets.QVBoxLayout(self)
        body = QtWidgets.QHBoxLayout()
        outer.addLayout(body, 1)

        side = QtWidgets.QVBoxLayout()
        self.search = QtWidgets.QLineEdit()
        self.search.setObjectName("PreferencesSearch")
        self.search.setPlaceholderText("Search settings")
        self.search.setToolTip("Type part of a setting's name or what it does. Categories with "
                               "no match are hidden, and the first match is shown.")
        self.search.textChanged.connect(self.filter)
        side.addWidget(self.search)
        self.sidebar = QtWidgets.QListWidget()
        self.sidebar.setObjectName("PreferencesCategories")
        from .theme import tip
        self.sidebar.setToolTip(tip("The categories of settings. Click one to show its page."))
        self.sidebar.setMinimumWidth(150)
        self.sidebar.setMaximumWidth(200)
        side.addWidget(self.sidebar, 1)
        body.addLayout(side)

        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setObjectName("PreferencesTabs")
        self.tabs.tabBar().hide()
        self.tabs.setDocumentMode(True)
        body.addWidget(self.tabs, 1)
        self.sidebar.currentRowChanged.connect(self._show_row)
        self.tabs.currentChanged.connect(self._follow_tab)

        self.buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.StandardButton.Ok
            | QtWidgets.QDialogButtonBox.StandardButton.Apply
            | QtWidgets.QDialogButtonBox.StandardButton.Cancel
            | QtWidgets.QDialogButtonBox.StandardButton.RestoreDefaults)
        B = QtWidgets.QDialogButtonBox.StandardButton
        self.ok_button = self.buttons.button(B.Ok)
        self.apply_button = self.buttons.button(B.Apply)
        self.cancel_button = self.buttons.button(B.Cancel)
        self.restore_button = self.buttons.button(B.RestoreDefaults)
        self.ok_button.setObjectName("PreferencesOk")
        self.apply_button.setObjectName("PreferencesApply")
        self.cancel_button.setObjectName("PreferencesCancel")
        self.restore_button.setObjectName("PreferencesRestore")
        self.ok_button.setToolTip("Keep every change and close the window.")
        self.apply_button.setToolTip("Keep every change and leave the window open.")
        self.cancel_button.setToolTip("Put every setting back to what it was when the window "
                                      "opened (or at the last Apply), and close it.")
        self.restore_button.setToolTip("Set every setting to the value a fresh install has. "
                                       "Nothing is kept until you press OK or Apply.")
        self.ok_button.clicked.connect(self.accept)
        self.apply_button.clicked.connect(self.apply)
        self.cancel_button.clicked.connect(self.reject)
        self.restore_button.clicked.connect(self.restore_defaults)
        outer.addWidget(self.buttons)
        self.resize(820, 600)

    # ------------------------------------------------------------------ pages
    def page(self, name: str) -> QtWidgets.QFormLayout:
        """The form of one category, made on first use. Each page scrolls on its own."""
        if name in self._forms:
            return self._forms[name]
        inner = QtWidgets.QWidget()
        inner.setObjectName(f"PreferencesTab{name.replace(' ', '')}")
        column = QtWidgets.QVBoxLayout(inner)
        heading = QtWidgets.QLabel(f"<b>{name}</b>")
        heading.setObjectName("PreferencesHeading")
        column.addWidget(heading)
        blurb = CATEGORY_BLURBS.get(name, "")
        if blurb:
            note = QtWidgets.QLabel(blurb)
            note.setWordWrap(True)
            note.setObjectName("PreferencesBlurb")
            column.addWidget(note)
        form = QtWidgets.QFormLayout()
        form.setFieldGrowthPolicy(QtWidgets.QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        column.addLayout(form)
        column.addStretch(1)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        scroll.setWidget(inner)
        self.tabs.addTab(scroll, name)
        item = QtWidgets.QListWidgetItem(name)
        item.setToolTip(blurb)
        self.sidebar.addItem(item)
        if self.sidebar.currentRow() < 0:
            self.sidebar.setCurrentRow(0)
        self._forms[name] = form
        return form

    def page_names(self) -> list:
        """The category labels, in the order the list shows them."""
        return [self.tabs.tabText(i) for i in range(self.tabs.count())]

    def show_page(self, name: str) -> bool:
        """Bring one category forward. False when there is no such page."""
        names = self.page_names()
        if name not in names:
            return False
        self.tabs.setCurrentIndex(names.index(name))
        return True

    def _show_row(self, row: int) -> None:
        if 0 <= row < self.tabs.count() and self.tabs.currentIndex() != row:
            self.tabs.setCurrentIndex(row)

    def _follow_tab(self, index: int) -> None:
        # The Help search selects a page through the tab widget; the list follows it.
        if self.sidebar.currentRow() != index:
            self.sidebar.blockSignals(True)
            self.sidebar.setCurrentRow(index)
            self.sidebar.blockSignals(False)

    # ------------------------------------------------------------------ bindings
    def bind(self, widget: QtWidgets.QWidget, default: Any, page: str = "",
             get: Optional[Callable] = None, put: Optional[Callable] = None) -> Binding:
        """Register a control so Cancel can revert it and Restore defaults can reset it."""
        g, p = _accessors(widget) if get is None or put is None else (get, put)
        b = Binding(widget, default, page, get or g, put or p)
        b.snapshot = b.get()
        self.bindings.append(b)
        return b

    def take_snapshot(self) -> None:
        """Remember every control's value now: what Cancel goes back to."""
        for b in self.bindings:
            b.snapshot = b.get()

    def changed(self) -> list:
        """The bindings whose value differs from the snapshot."""
        return [b for b in self.bindings if b.get() != b.snapshot]

    def revert(self) -> int:
        """Put every changed control back to its snapshot. Returns how many moved."""
        moved = self.changed()
        for b in moved:
            b.set(b.snapshot)
        return len(moved)

    def restore_defaults(self) -> int:
        """Set every control to its default. Returns how many moved."""
        moved = [b for b in self.bindings if b.get() != b.default]
        for b in moved:
            b.set(b.default)
        return len(moved)

    def apply(self) -> None:
        """Keep every change: the values now become what Cancel goes back to."""
        self.take_snapshot()

    def accept(self) -> None:                                          # noqa: D401
        """OK: keep every change and close."""
        self.take_snapshot()
        super().accept()

    def reject(self) -> None:
        """Cancel, Escape or closing the window: undo every change since the open or Apply."""
        self.revert()
        super().reject()

    def showEvent(self, event):                                        # noqa: N802
        # Opening (again) starts a new round: Cancel returns to what was there at the open.
        if not event.spontaneous():
            self.take_snapshot()
        super().showEvent(event)

    # ------------------------------------------------------------------ search
    def _row_texts(self, form: QtWidgets.QFormLayout):
        """(label, field, text to match) for each row of a form."""
        R = QtWidgets.QFormLayout.ItemRole
        for row in range(form.rowCount()):
            li, fi = form.itemAt(row, R.LabelRole), form.itemAt(row, R.FieldRole)
            span = form.itemAt(row, R.SpanningRole)
            lw = li.widget() if li is not None else None
            fw = fi.widget() if fi is not None else (span.widget() if span is not None else None)
            parts = []
            if isinstance(lw, QtWidgets.QLabel):
                parts.append(lw.text())
            for w in (fw,) + tuple(fw.findChildren(QtWidgets.QWidget) if fw else ()):
                if w is None:
                    continue
                parts.append(w.toolTip())
                if isinstance(w, (QtWidgets.QLabel, QtWidgets.QAbstractButton)):
                    parts.append(w.text())
                if isinstance(w, QtWidgets.QComboBox):
                    parts.extend(w.itemText(i) for i in range(w.count()))
            yield lw, fw, " ".join(p for p in parts if p)

    def filter(self, text: str) -> list:
        """Hide the rows and categories that do not mention `text`; show the first match.

        Returns the names of the categories that matched.
        """
        needle = text.strip().lower()
        hits = []
        for name, form in self._forms.items():
            any_row = False
            for lw, fw, hay in self._row_texts(form):
                show = not needle or needle in hay.lower()
                any_row = any_row or show
                for w in (lw, fw):
                    if w is not None:
                        w.setVisible(show)
            match = not needle or any_row or needle in name.lower()
            if needle and not any_row and needle in name.lower():
                for lw, fw, _hay in self._row_texts(form):       # the category name matched
                    for w in (lw, fw):
                        if w is not None:
                            w.setVisible(True)
            row = self.page_names().index(name)
            self.sidebar.item(row).setHidden(not match)
            if match:
                hits.append(name)
        if needle and hits and self.tabs.tabText(self.tabs.currentIndex()) not in hits:
            self.show_page(hits[0])
        return hits


def open_folder(path: str) -> bool:
    """Open a folder in the desktop's file manager."""
    return QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(path))
