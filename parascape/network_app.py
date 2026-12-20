"""The ParaScape app (instruction 130): the Navigator, and the website network page as software.

Einar, 2026-12-08: "the user opens the navigator (which should stay the same as it is but gain the dot with
dataset information tabs) and from here i want parascape to work exactly like the webpage except the user should
be able to do whatever type of dimensional reduction and so on with whatever data included in the dataset or
excluded ... the goal is to have a software version of the web network page but with the ability to change the
settings and data included in clustering and save your own clustering analysis on your computer."

So the window is two things over the animated field:

* the **Navigator** (`parascape.navigator.NavigatorPage`, unchanged) with the **dataset dot** at the end of its
  field. The dot opens the dataset panel of the website page -- Overview, QC summary, one tab per modality --
  served as the panel alone (:class:`DatasetPanel`), for either organism;
* one **network view** per organism (:class:`NetworkView`): the website page itself
  (`site-src/protected/parascape-network/index.html`, served by `parascape.network_page`) in a Qt web view,
  with the Python bridge (`parascape.network_bridge`) that computes any clustering and map locally and saves
  and opens the user's own analyses. Typing "toxoplasma network" or "plasmodium network" in the Navigator
  opens it (`parascape.modules` rows ``tg_network`` / ``pf_network``); a gene opens its network focused on it.

The page is ONE implementation: the app adds nothing to it but a hook the page itself tests (``window.PS_APP``).
"""
from __future__ import annotations

import os
import sys

from PySide6 import QtCore, QtGui, QtWidgets

from . import navigator as NAV
from . import network_page as NP
from . import theme as TH

#: the module keys of the network views -> organism (`parascape.modules`)
VIEW_KEYS = {"tg_network": "tg", "pf_network": "pf"}
#: the port the pages are served on when free, so the page settings it keeps in the browser storage (Data
#: quality exclusions, colours, the dataset tab) are found again in the next session; any free port otherwise
PREFERRED_PORT = 47130
#: gene-id prefixes -> organism, to open a gene in its own organism network
PREFIXES = {"TGME49_": "tg", "TGGT1_": "tg", "PF3D7_": "pf"}


def _webengine():
    """QtWebEngine, imported on first use (it starts a Chromium process)."""
    from PySide6 import QtWebChannel, QtWebEngineCore, QtWebEngineWidgets
    return QtWebEngineCore, QtWebEngineWidgets, QtWebChannel


def qwebchannel_js() -> bytes:
    """The QWebChannel client script Qt ships, for the page server. Its resource is registered by the
    QtWebChannel module, so that is imported first (without it the file reads empty and the page bridge
    never connects: "QWebChannel is not defined")."""
    _webengine()
    f = QtCore.QFile(":/qtwebchannel/qwebchannel.js")
    if not f.open(QtCore.QIODevice.OpenModeFlag.ReadOnly):
        return b""
    try:
        return bytes(f.readAll())
    finally:
        f.close()


_PROFILE = None


def profile():
    """One persistent web profile for the app pages (their browser storage survives a restart)."""
    global _PROFILE
    if _PROFILE is None:
        core, _w, _c = _webengine()
        _PROFILE = core.QWebEngineProfile("parascape-network", QtWidgets.QApplication.instance())
    return _PROFILE


def _page_class():
    core, _w, _c = _webengine()

    class LocalPage(core.QWebEnginePage):
        """A page that keeps the local page in the app and sends every other link to the system browser."""

        def acceptNavigationRequest(self, url, nav_type, is_main_frame):          # noqa: N802
            """Keep local pages here; open a clicked outside link in the system browser."""
            if url.scheme() in ("http", "https") and url.host() not in ("127.0.0.1", "localhost") \
                    and nav_type == core.QWebEnginePage.NavigationType.NavigationTypeLinkClicked:
                QtGui.QDesktopServices.openUrl(url)
                return False
            return super().acceptNavigationRequest(url, nav_type, is_main_frame)

        def createWindow(self, _kind):                                           # noqa: N802
            # target="_blank": a throwaway page whose first address goes to the system browser
            """A link opening a new window goes to the system browser."""
            tmp = core.QWebEnginePage(self.profile(), self)

            def go(url, page=tmp):
                if url.isValid() and not url.isEmpty():
                    QtGui.QDesktopServices.openUrl(url)
                    page.deleteLater()
            tmp.urlChanged.connect(go)
            return tmp

        def javaScriptConsoleMessage(self, level, message, line, source):        # noqa: N802
            """Keep the page console for checks and error reports."""
            self.console.append((int(level.value) if hasattr(level, "value") else int(level), message, line, source))

    return LocalPage


class WebView(QtWidgets.QWidget):
    """A web view of one local page, with an optional bridge object published as ``bridge``."""

    loaded = QtCore.Signal(bool)

    def __init__(self, url: str, bridge=None, parent=None):
        super().__init__(parent)
        _core, widgets, channel_mod = _webengine()
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.view = widgets.QWebEngineView(self)
        self.page = _page_class()(profile(), self.view)
        self.page.console = []
        self.page.setBackgroundColor(QtGui.QColor(TH.palette_for("dark")["bg"]))
        self.view.setPage(self.page)
        self.bridge = bridge
        if bridge is not None:
            self.channel = channel_mod.QWebChannel(self.page)
            self.channel.registerObject("bridge", bridge)
            self.page.setWebChannel(self.channel)
        lay.addWidget(self.view)
        self.view.loadFinished.connect(self.loaded)
        self.view.setUrl(QtCore.QUrl(url))

    def run_js(self, script: str, timeout_ms: int = 10000):
        """Run JavaScript in the page and return its result (waits, pumping events). For tests and checks."""
        box, loop = {}, QtCore.QEventLoop()

        def done(value):
            box["v"] = value
            loop.quit()
        self.page.runJavaScript(script, 0, done)
        QtCore.QTimer.singleShot(timeout_ms, loop.quit)
        if "v" not in box:
            loop.exec()
        return box.get("v")


class NetworkView(QtWidgets.QWidget):
    """The network page of one organism, with a thin bar to go back to the Navigator."""

    home = QtCore.Signal()

    def __init__(self, server: NP.PageServer, organism: str, gene: str = "", parent=None):
        super().__init__(parent)
        from .network_bridge import NetworkBridge
        self.organism = organism
        self.server = server
        p = server.pages[organism]
        self.setObjectName("NetworkView")
        self.setAttribute(QtCore.Qt.WidgetAttribute.WA_StyledBackground, True)
        pal = TH.palette_for("dark")
        self.setStyleSheet(f"QWidget#NetworkView {{ background-color: {pal['bg']}; }}"
                           f"QWidget#NetworkView QLabel {{ color: {pal['fg']}; }}"
                           f"QPushButton#NetworkBack {{ color: {pal['fg']}; background: transparent; border: 1px solid "
                           f"{pal['border']}; border-radius: 12px; padding: 3px 12px; }}"
                           f"QPushButton#NetworkBack:hover {{ border-color: {pal['accent']}; }}")
        self.bridge = NetworkBridge(p, NP.live_inputs_dir(organism, server.root), self, dialog_parent=self)
        col = QtWidgets.QVBoxLayout(self)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(0)
        bar = QtWidgets.QHBoxLayout()
        bar.setContentsMargins(10, 6, 10, 6)
        self.back = QtWidgets.QPushButton("← Navigator")
        self.back.setObjectName("NetworkBack")
        self.back.setCursor(QtCore.Qt.CursorShape.PointingHandCursor)
        self.back.setToolTip("Back to the Navigator (the network stays as you left it).")
        self.back.clicked.connect(self.home)
        bar.addWidget(self.back)
        self.title = QtWidgets.QLabel(f"<b>{p.title}</b> &nbsp;·&nbsp; {NP.ORGANISMS[organism][2]}")
        self.title.setToolTip("The ParaScape network page of the website, with local compute and your own "
                              "saved analyses under View ▸ Compute on this computer.")
        bar.addWidget(self.title)
        bar.addStretch(1)
        col.addLayout(bar)
        self.web = WebView(server.url(organism, gene=gene), self.bridge, self)
        col.addWidget(self.web, 1)

    def focus_gene(self, gene: str) -> None:
        """Put a gene in focus, as the page does for an address ending in #gene."""
        if gene:
            self.web.run_js(f"location.hash={gene!r}", 2000)


class DatasetPanel(QtWidgets.QDialog):
    """The dataset panel of the website page (the dot right of its search field), for either organism."""

    def __init__(self, server: NP.PageServer, organism: str = "tg", parent=None, unlock=None):
        super().__init__(parent)
        self.setObjectName("DatasetPanel")
        self._unlock = unlock
        pal = TH.palette_for("dark")
        self.setStyleSheet(f"QDialog#DatasetPanel {{ background-color: {pal['bg']}; }}"
                           f"QDialog#DatasetPanel QPushButton, QDialog#DatasetPanel QToolButton {{ color: {pal['fg']}; "
                           f"background: transparent; border: 1px solid {pal['border']}; border-radius: 12px; padding: 3px 12px; }}"
                           f"QDialog#DatasetPanel QPushButton:checked {{ border-color: {pal['accent']}; color: {pal['accent']}; }}"
                           "QDialog#DatasetPanel QToolButton { border: none; font-size: 18px; }")
        self.setWindowTitle("Datasets by modality")
        self.resize(1100, 720)
        self.server = server
        col = QtWidgets.QVBoxLayout(self)
        col.setContentsMargins(8, 8, 8, 8)
        top = QtWidgets.QHBoxLayout()
        self.switch = QtWidgets.QButtonGroup(self)
        for org in [o for o in NP.ORGANISMS if o in server.pages or server.locked(o)]:
            b = QtWidgets.QPushButton(NP.ORGANISMS[org][2])
            b.setCheckable(True)
            b.setToolTip(f"The datasets behind the {NP.ORGANISMS[org][1]}.")
            b.setProperty("organism", org)
            self.switch.addButton(b)
            top.addWidget(b)
        top.addStretch(1)
        close = QtWidgets.QToolButton()
        close.setText("×")
        close.setAutoRaise(True)
        close.setToolTip("Close (Escape)")
        close.clicked.connect(self.close)
        top.addWidget(close)
        col.addLayout(top)
        self.web = None
        self._col = col
        self.switch.buttonClicked.connect(lambda b: self.show_organism(b.property("organism")))
        self.show_organism(organism)

    def show_organism(self, organism: str) -> None:
        """Show the panel of one organism (asking for its password first when its page is sealed)."""
        if organism not in self.server.pages and not (self._unlock and self._unlock(organism)):
            organism = getattr(self, "organism", None) or next(iter(self.server.pages), None)
            if organism is None:
                return
        self.organism = organism
        for b in self.switch.buttons():
            b.setChecked(b.property("organism") == organism)
        if self.web is not None:
            self.web.setParent(None)
            self.web.deleteLater()
        self.web = WebView(self.server.url(organism, panel="datasets"), None, self)
        self._col.addWidget(self.web, 1)


class DatasetDot(QtWidgets.QToolButton):
    """The dot at the end of the Navigator field, as right of the search field on the website page."""

    SIDE = 34

    def __init__(self, field: QtWidgets.QLineEdit):
        super().__init__(field)
        self.setObjectName("NavigatorDatasetDot")
        self.setCursor(QtCore.Qt.CursorShape.PointingHandCursor)
        self.setToolTip("Datasets by modality: the studies and samples behind the networks, their read "
                        "checks (QC summary) and one tab per modality.")
        self.setAccessibleName("Datasets by modality")
        self.setFixedSize(self.SIDE, self.SIDE)
        self._field = field
        field.installEventFilter(self)
        left, top, right, bottom = (field.textMargins().left(), field.textMargins().top(),
                                    field.textMargins().right(), field.textMargins().bottom())
        field.setTextMargins(left, top, right + self.SIDE + 8, bottom)
        self.place()

    def place(self) -> None:
        """Sit at the end of the field, left of the assistant symbol."""
        f = self._field
        self.move(f.width() - NAV.AI_ROOM - self.SIDE - 2, (f.height() - self.SIDE) // 2)

    def eventFilter(self, obj, event):                                     # noqa: N802
        """Follow the field as it is resized or shown."""
        if obj is self._field and event.type() in (QtCore.QEvent.Type.Resize, QtCore.QEvent.Type.Show):
            self.place()
        return False

    def paintEvent(self, _event):                                          # noqa: N802
        """A ring with a dot in the accent colour, as on the website page."""
        pal = TH.palette_for("dark")
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        r = QtCore.QRectF(self.rect()).adjusted(1.5, 1.5, -1.5, -1.5)
        p.setPen(QtGui.QPen(QtGui.QColor(pal["accent"] if self.underMouse() else pal["border"]), 1.2))
        p.setBrush(QtCore.Qt.BrushStyle.NoBrush)
        p.drawEllipse(r)
        p.setPen(QtCore.Qt.PenStyle.NoPen)
        p.setBrush(QtGui.QColor(pal["accent"]))
        c = r.center()
        p.drawEllipse(c, 5.0, 5.0)


def _keyring():
    """The OS keyring when the `keyring` package is importable (it is optional; nothing is installed)."""
    try:
        import keyring
        return keyring
    except Exception:
        return None


#: keyring service the organism passwords are remembered under (username = organism)
KEYRING_SERVICE = "parascape-network"


class PasswordDialog(QtWidgets.QDialog):
    """Asks for the password of one organism network page (the same one as on the website)."""

    def __init__(self, organism: str, message: str = "", parent=None):
        super().__init__(parent)
        self.setObjectName("NetworkPasswordDialog")
        title = NP.ORGANISMS[organism][1]
        self.setWindowTitle(f"{title}: password")
        col = QtWidgets.QVBoxLayout(self)
        col.addWidget(QtWidgets.QLabel(f"The {title} is password protected, as on the website.\n"
                                       "Enter its password to open it on this computer."))
        self.field = QtWidgets.QLineEdit()
        self.field.setObjectName("NetworkPassword")
        self.field.setEchoMode(QtWidgets.QLineEdit.EchoMode.Password)
        self.field.setPlaceholderText("Password")
        col.addWidget(self.field)
        self.message = QtWidgets.QLabel(message)
        self.message.setObjectName("NetworkPasswordMessage")
        self.message.setWordWrap(True)
        self.message.setVisible(bool(message))
        col.addWidget(self.message)
        self.remember = QtWidgets.QCheckBox("Remember on this computer (system keyring)")
        self.remember.setVisible(_keyring() is not None)
        col.addWidget(self.remember)
        buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok
                                             | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        col.addWidget(buttons)


class NetworkWindow(QtWidgets.QMainWindow):
    """The app: the Navigator over the animated field, and the network views it opens."""

    #: The animated field is OFF here for now. Its watchers (`backdrops._compat._watch_application_events`) are
    #: Python event filters on the whole application, so they are handed every event of QtWebEngine's own
    #: objects too, and PySide crashes wrapping one of those (segfault in `Shiboken::BindingManager::
    #: findDerivedType`, seen 2026-12-08 the moment a page view loads beside the field). Back on once the
    #: watchers listen to the Navigator alone.
    ANIMATE = False

    def __init__(self, root: str | None = None, animate: bool | None = None, port: int | None = PREFERRED_PORT,
                 cache: str | None = None):
        super().__init__()
        self.setWindowTitle("ParaScape")
        self.resize(1500, 950)
        self.server = start_server(root, port, cache)
        self.views: dict = {}
        self.panel = None
        self.data_sources = None
        pal = TH.palette_for("dark")
        self.stack = QtWidgets.QStackedWidget()
        self.stack.setObjectName("NetworkAppStack")
        self.setCentralWidget(self.stack)
        self.home_page = QtWidgets.QWidget()
        self.home_page.setObjectName("NetworkHome")
        self.home_page.setStyleSheet(f"QWidget#NetworkHome {{ background-color: {pal['bg']}; }}"
                                     "QWidget#NetworkHome[ambient=\"on\"] { background: transparent; }")
        lay = QtWidgets.QVBoxLayout(self.home_page)
        lay.setContentsMargins(0, 0, 0, 0)
        self._genes = None
        self.navigator = NAV.NavigatorPage(genes=self.genes)
        lay.addWidget(self.navigator)
        self.dot = DatasetDot(self.navigator.field)
        self.dot.clicked.connect(lambda: self.open_datasets())
        self.navigator.chosen.connect(self._chosen)
        self.stack.addWidget(self.home_page)
        self._ambient = None
        if self.ANIMATE if animate is None else animate:
            self._install_ambient()
        self.statusBar().hide()

    def _install_ambient(self) -> None:
        try:
            from .backdrops import _compat as AC
            from .backdrops import engines as AE
            if not AC.get_ambient_enabled():
                return
            self._ambient = AE.install_ambient(self.home_page, theme=AC.get_ambient_theme(),
                                               palette=AC.get_ambient_palette(), background=AC.active_page_colour())
            self.home_page.setProperty("ambient", "on")
        except Exception:                                  # the window opens without its animation
            self._ambient = None

    # ------------------------------------------------------------------ genes for the Navigator
    def genes(self, text: str) -> list:
        """(gene id, name and product) of both pages matching `text`, for the Navigator search."""
        if self._genes is None:
            self._genes = []
            for org, p in self.server.pages.items():
                try:
                    import gzip
                    import json
                    for rel in ("assets/sealed/nodes.json.gz", "assets/nodes.json"):
                        f = os.path.join(p.folder, rel)
                        if os.path.isfile(f):
                            with (gzip.open if f.endswith(".gz") else open)(f, "rt", encoding="utf-8") as fh:
                                c = json.load(fh)["cols"]
                            names = c.get("n") or [""] * len(c["ids"])
                            prods = c.get("p") or c.get("product") or [""] * len(c["ids"])
                            self._genes += [(g, " ".join(x for x in (n or "", d or "") if x))
                                            for g, n, d in zip(c["ids"], names, prods)]
                            break
                except Exception:
                    continue
        t = text.lower()
        return [(g, d) for g, d in self._genes if t in g.lower() or t in d.lower()]

    # ------------------------------------------------------------------ opening
    def _chosen(self, kind: str, key: str) -> None:
        if kind == "module" and key in VIEW_KEYS:
            subject = self.navigator.subject
            gene = subject[1] if subject and subject[0] == "gene" else ""
            self.open_network(VIEW_KEYS[key], gene)
        elif kind == "gene":
            self.open_network(organism_of(key), key)

    # ------------------------------------------------------------------ sealed pages
    def ask_password(self, organism: str, message: str = ""):
        """(password, remember) typed in the password dialog, or None when cancelled."""
        dlg = PasswordDialog(organism, message, self)
        if dlg.exec() != QtWidgets.QDialog.DialogCode.Accepted:
            return None
        return dlg.field.text(), dlg.remember.isChecked()

    def unlock(self, organism: str) -> bool:
        """Open a sealed organism page: its password from the environment variable of the website build or
        the keyring when either holds the right one, else asked for (again, with a plain message, after a
        wrong one). The page is unsealed into the user cache once per release. True when it is open."""
        from . import sealed_pages as SP
        if organism in self.server.pages:
            return True
        if not self.server.locked(organism):
            return False
        name = NP.ORGANISMS[organism][0]
        ring = _keyring()
        quiet = [os.environ.get(SP.PASSWORD_ENV.get(name, ""), "")]
        if ring is not None:
            try:
                quiet.append(ring.get_password(KEYRING_SERVICE, organism) or "")
            except Exception:
                pass
        for pw in quiet:
            if pw:
                try:
                    self._unseal(organism, pw)
                    return True
                except SP.WrongPassword:
                    continue
        message = ""
        while True:
            answer = self.ask_password(organism, message)
            if answer is None:
                return False
            pw, remember = answer
            try:
                self._unseal(organism, pw)
            except SP.WrongPassword:
                message = "That password is not right. Try again."
                continue
            if remember and ring is not None:
                try:
                    ring.set_password(KEYRING_SERVICE, organism, pw)
                except Exception:
                    pass
            return True

    def _unseal(self, organism: str, password: str) -> None:
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            self.server.unlock(organism, password, lambda *_a: QtWidgets.QApplication.processEvents())
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._genes = None                                 # the Navigator search now finds its genes too

    def open_network(self, organism: str, gene: str = "") -> "NetworkView":
        """Show the network view of an organism (built on first use), focused on `gene` when given. A sealed
        page asks for its password first (:meth:`unlock`)."""
        if organism not in self.server.pages and self.server.locked(organism) and not self.unlock(organism):
            return None
        if organism not in self.server.pages:
            self.navigator.feedback.setText(f"The {NP.ORGANISMS[organism][1]} page is not installed.")
            return None
        if gene and organism_of(gene) != organism:
            gene = ""
        view = self.views.get(organism)
        if view is None:
            view = NetworkView(self.server, organism, gene, self)
            view.home.connect(self.go_home)
            self.views[organism] = view
            self.stack.addWidget(view)
        elif gene:
            view.focus_gene(gene)
        self.stack.setCurrentWidget(view)
        return view

    def open_network_tg(self) -> "NetworkView":
        """The Toxoplasma gondii network (`modules` ``tg_network`` opens ``action:open_network_tg``)."""
        return self.open_network("tg")

    def open_network_pf(self) -> "NetworkView":
        """The Plasmodium falciparum network (`modules` ``pf_network``)."""
        return self.open_network("pf")

    def open_data_sources(self):
        """The Add data module (`modules` ``add_data`` opens ``action:open_data_sources``).

        Searches the public repositories for datasets ParaScape does not hold and writes the ones
        it can prepare into the download queue. Nothing is downloaded from here.
        """
        from .data_sources_module import DataSourcesWindow
        if getattr(self, "data_sources", None) is None:
            self.data_sources = DataSourcesWindow(self)
        self.data_sources.show()
        self.data_sources.raise_()
        return self.data_sources

    def open_datasets(self, organism: str = "tg") -> DatasetPanel:
        """The dataset panel of the dot."""
        if organism not in self.server.pages and not self.server.locked(organism):
            organism = next(iter(self.server.pages), organism)
        if self.panel is None:
            self.panel = DatasetPanel(self.server, organism, self, unlock=self.unlock)
        else:
            self.panel.show_organism(organism)
        self.panel.show()
        self.panel.raise_()
        return self.panel

    def go_home(self) -> None:
        """Back to the Navigator."""
        self.stack.setCurrentWidget(self.home_page)
        self.navigator.field.setFocus()

    def closeEvent(self, event):                                            # noqa: N802
        """Stop any running computation and the page server."""
        for v in self.views.values():
            for st in list(v.bridge._jobs.values()):
                st["cancel"] = True
        try:
            self.server.close()
        except Exception:
            pass
        super().closeEvent(event)


def organism_of(gene: str) -> str:
    """The organism of a gene id by its prefix (T. gondii when unknown)."""
    for prefix, org in PREFIXES.items():
        if str(gene).upper().startswith(prefix):
            return org
    return "tg"


def start_server(root: str | None = None, port: int | None = PREFERRED_PORT, cache: str | None = None) -> NP.PageServer:
    """The page server, on `port` when it is free (else any free port)."""
    js = qwebchannel_js()
    if port:
        try:
            return NP.PageServer(root, js, port=port, cache=cache)
        except OSError:
            pass
    return NP.PageServer(root, js, cache=cache)


def main() -> None:
    """Entry point of the `parascape` command: the Navigator and the network pages."""
    QtCore.QCoreApplication.setAttribute(QtCore.Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
    _webengine()
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    app.setApplicationName("parascape")
    # First launch of an installed app: the page files and the live-compute inputs come with the versioned
    # data release (<data>/network_page, `scripts/stage_network_page.py`); offer the download before anything
    # else. A source checkout on the workstation finds the website source instead and needs no download.
    if NP.find_root() is None:
        from .data_download_dialog import ensure_data
        if not ensure_data():
            return
    if NP.find_root() is None:
        QtWidgets.QMessageBox.critical(None, "ParaScape", "The network page files were not found. Set "
                                       "PARASCAPE_NETWORK_PAGE to the folder that holds them.")
        return
    w = NetworkWindow()
    w.show()
    sys.exit(app.exec())
