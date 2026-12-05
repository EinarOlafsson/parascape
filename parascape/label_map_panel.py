"""Labels on the map, inside the Infer module: the web page View panel in the app, computing locally.

This lets you take every gene, or your own list, and see the labels the data give them -- the known value of
each gene filled, the value its cluster suggests drawn as a ring whose arc is how often such calls were right
-- on the map and clustering you choose, so that you can read an unlabelled gene by its calibrated call and
export the calls.

Einar, 2026-12-04 (instruction 105, steps 7-9): "if the user wants to generate their own clustering data based
on the parascape data they should be able to do it in the parascape application with basically the same
interface as the webpage". The right half of the section is the page View panel, in its order: Map, Clustering,
Data used in the clustering, Colour by, Known / Inferred / Confidence, the confidence floor, "Find where my
genes cluster", the legend, the source, Edges. What the app adds is folded under "Your own clustering,
computed here" (any kinds of data and weights, studies left out, feature step, algorithm and every setting,
map method and its settings) and "How labels are called" (the thresholds of `site_inference`).

The reading lives in `label_map` (no Qt); the calls are `site_inference.infer_label`, the computing is
`live_compute.cached_compute` through the window job runner (shown in Jobs, stoppable, never on the GUI
thread), cached on disk by the spec key so a repeat loads at once. The map is painted in software
(`LabelMapView`), never a GL view or a pyqtgraph plot (see the parascape-module skill).
"""
from __future__ import annotations

import os
from html import escape

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from . import label_map as LM
from . import theme as TH
from .shell import solid_dropdown

SECTION = "Labels on the map"
CARD = "The chosen gene: what is known and inferred"
SUBSET_RESOLUTIONS = ("0.0025", "0.005", "0.01")


def _muted(text: str = "") -> QtWidgets.QLabel:
    label = QtWidgets.QLabel(text)
    label.setObjectName("ShellMuted")
    label.setWordWrap(True)
    return label


def _heading(text: str) -> QtWidgets.QLabel:
    label = QtWidgets.QLabel(f"<b>{escape(text)}</b>")
    label.setTextFormat(QtCore.Qt.TextFormat.RichText)
    return label


def _combo(tip: str) -> QtWidgets.QComboBox:
    c = QtWidgets.QComboBox()
    c.setToolTip(TH.tip(tip))
    c.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
    c.setMinimumContentsLength(14)
    solid_dropdown(c)
    return c


def _qcolor(rgb, alpha: int = 255) -> QtGui.QColor:
    return QtGui.QColor(int(rgb[0]), int(rgb[1]), int(rgb[2]), alpha)


# ============================================================================================ the map
class LabelMapView(QtWidgets.QWidget):
    """Genes on a 2-D map, painted in software: wheel zooms about the pointer, drag pans, click picks.

    Known values are filled dots; inferred calls are rings whose arc, from the bottom and clockwise, is the
    confidence; hidden categories are not drawn; a picked category stays bright while the rest fade; your
    genes and the chosen gene carry a white rim; the chosen gene's partners are linked (optionally on a ring
    around it)."""

    picked = QtCore.Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.x = np.zeros(0)
        self.y = np.zeros(0)
        self.fill = []                 # QColor per gene
        self.ring = []                 # QColor or None per gene
        self.arc = np.zeros(0)
        self.visible = np.zeros(0, bool)
        self.faded = np.zeros(0, bool)
        self.marked: set = set()
        self.selected: int | None = None
        self.links: list = []          # [(j, QColor, width)]
        self.ring_layout = False
        self.zoom, self.pan = 1.0, QtCore.QPointF(0, 0)
        self._drag = None
        self._moved = False
        self.counts: dict = {}
        self.setMinimumSize(320, 260)
        self.setCursor(QtCore.Qt.CursorShape.OpenHandCursor)
        self.setToolTip(TH.tip("Every gene on the chosen map. Filled = known value; ring = inferred value, its "
                               "arc (from the bottom, clockwise) the confidence. Wheel to zoom, drag to move, "
                               "click a gene to read it."))

    def set_points(self, x, y) -> None:
        """New coordinates (NaN = not placed); the view is fitted again."""
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)
        self.zoom, self.pan = 1.0, QtCore.QPointF(0, 0)
        self.update()

    def set_style(self, fill, ring, arc, visible, faded) -> None:
        """Colours per gene (fill QColor, ring QColor or None), arc lengths 0-1, visible and faded masks."""
        self.fill, self.ring = fill, ring
        self.arc, self.visible, self.faded = np.asarray(arc, float), np.asarray(visible, bool), np.asarray(faded, bool)
        placed = np.isfinite(self.x) if len(self.x) == len(self.visible) else np.zeros(len(self.visible), bool)
        shown = placed & self.visible
        has_ring = np.array([r is not None for r in ring], bool) if len(ring) else np.zeros(0, bool)
        self.counts = {"drawn": int(shown.sum()), "rings": int((shown & has_ring).sum()),
                       "partial_arcs": int((shown & has_ring & (self.arc < 1)).sum()),
                       "hidden": int((placed & ~self.visible).sum()), "faded": int((shown & self.faded).sum())}
        self.update()

    def set_marked(self, ids) -> None:
        """Genes drawn with a white rim (your genes)."""
        self.marked = {int(i) for i in ids}
        self.update()

    def set_selected(self, i, links=(), ring_layout: bool = False) -> None:
        """The chosen gene and its partners [(j, QColor, width)]."""
        self.selected = None if i is None else int(i)
        self.links, self.ring_layout = list(links), bool(ring_layout)
        self.update()

    # ------------------------------------------------------------------ geometry
    def _frame(self):
        ok = np.isfinite(self.x) & np.isfinite(self.y)
        if not ok.any():
            return None
        # framed on the 0.5-99.5 percentile box: a few genes thrown far out by a map must not shrink the rest
        x0, x1 = (float(v) for v in np.percentile(self.x[ok], [0.5, 99.5]))
        y0, y1 = (float(v) for v in np.percentile(-self.y[ok], [0.5, 99.5]))
        span = max(x1 - x0, y1 - y0, 1e-9)
        side = min(self.width(), self.height()) - 24
        s = side / span * self.zoom
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        return s, cx, cy

    def screen(self):
        """Screen x, y of every gene (NaN where not placed)."""
        f = self._frame()
        if f is None:
            return np.full(len(self.x), np.nan), np.full(len(self.x), np.nan)
        s, cx, cy = f
        sx = self.width() / 2 + (self.x - cx) * s + self.pan.x()
        sy = self.height() / 2 + (-self.y - cy) * s + self.pan.y()
        return sx, sy

    def point_at(self, pos, radius: float = 8.0):
        """The gene nearest `pos` within `radius` px among the drawn ones, or None."""
        sx, sy = self.screen()
        ok = np.isfinite(sx) & (self.visible if len(self.visible) == len(sx) else True)
        if not np.any(ok):
            return None
        d = np.where(ok, (sx - pos.x()) ** 2 + (sy - pos.y()) ** 2, np.inf)
        i = int(np.argmin(d))
        return i if d[i] <= radius ** 2 else None

    def centre_on(self, i: int) -> None:
        """Move the view so gene i is in the middle."""
        if i is None or not np.isfinite(self.x[i]):
            return
        sx, sy = self.screen()
        self.pan += QtCore.QPointF(self.width() / 2 - sx[i], self.height() / 2 - sy[i])
        self.update()

    # ------------------------------------------------------------------ mouse
    def mousePressEvent(self, event):
        self._drag = event.position()
        self._moved = False
        self.setCursor(QtCore.Qt.CursorShape.ClosedHandCursor)

    def mouseMoveEvent(self, event):
        if self._drag is None:
            return
        d = event.position() - self._drag
        if abs(d.x()) + abs(d.y()) > 2:
            self._moved = True
        self._drag = event.position()
        self.pan += d
        self.update()

    def mouseReleaseEvent(self, event):
        if not self._moved:
            hit = self.point_at(event.position())
            if hit is not None:
                self.picked.emit(hit)
        self._drag = None
        self.setCursor(QtCore.Qt.CursorShape.OpenHandCursor)

    def wheelEvent(self, event):
        step = 1.2 ** (event.angleDelta().y() / 120.0)
        new = float(np.clip(self.zoom * step, 0.5, 60.0))
        p = event.position()
        c = QtCore.QPointF(self.width() / 2, self.height() / 2) + self.pan
        self.pan += (p - c) * (1 - new / self.zoom)
        self.zoom = new
        self.update()
        event.accept()

    # ------------------------------------------------------------------ paint
    def paintEvent(self, _event):
        n = len(self.x)
        if not n or len(self.fill) != n:
            return
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)
        sx, sy = self.screen()
        on = np.isfinite(sx) & self.visible
        r = float(np.clip(1.6 * self.zoom ** 0.5, 1.6, 6.0))
        p.setPen(QtCore.Qt.PenStyle.NoPen)
        order = np.flatnonzero(on & self.faded).tolist() + np.flatnonzero(on & ~self.faded).tolist()
        for i in order:
            c = QtGui.QColor(self.fill[i])
            if self.faded[i]:
                c.setAlpha(50)
            p.setBrush(c)
            p.drawEllipse(QtCore.QPointF(sx[i], sy[i]), r, r)
        rr = r + 1.8
        p.setBrush(QtCore.Qt.BrushStyle.NoBrush)
        for i in order:
            rc = self.ring[i]
            if rc is None:
                continue
            c = QtGui.QColor(rc)
            if self.faded[i]:
                c.setAlpha(60)
            p.setPen(QtGui.QPen(c, 1.3))
            rect = QtCore.QRectF(sx[i] - rr, sy[i] - rr, 2 * rr, 2 * rr)
            if self.arc[i] >= 1:
                p.drawEllipse(rect)
            else:     # from the bottom (-90 degrees), clockwise (negative span), length = confidence
                p.drawArc(rect, -90 * 16, -int(round(self.arc[i] * 5760)))
        rim = QtGui.QPen(QtGui.QColor(255, 255, 255, 230), 1.4)
        for i in self.marked:
            if 0 <= i < n and on[i]:
                p.setPen(rim)
                p.setBrush(QtGui.QColor(self.fill[i]))
                p.drawEllipse(QtCore.QPointF(sx[i], sy[i]), r + 2.5, r + 2.5)
        s = self.selected
        if s is not None and 0 <= s < n and np.isfinite(sx[s]):
            pos = {}
            if self.ring_layout and self.links:
                R = max(70.0, min(170.0, 30 + 9 * len(self.links)))
                bg = QtGui.QColor(self.palette().window().color())
                bg.setAlpha(210)
                p.setPen(QtCore.Qt.PenStyle.NoPen)
                p.setBrush(bg)
                p.drawEllipse(QtCore.QPointF(sx[s], sy[s]), R + 26, R + 26)
                for k, (j, _c, _w) in enumerate(self.links):
                    a = -np.pi / 2 + 2 * np.pi * k / len(self.links)
                    pos[j] = (sx[s] + R * np.cos(a), sy[s] + R * np.sin(a))
            for j, c, w in self.links:
                xy = pos.get(j) or ((sx[j], sy[j]) if np.isfinite(sx[j]) else None)
                if xy is None:
                    continue
                p.setPen(QtGui.QPen(QtGui.QColor(c), w))
                p.drawLine(QtCore.QPointF(sx[s], sy[s]), QtCore.QPointF(*xy))
            for j, _c, _w in self.links:
                xy = pos.get(j) or ((sx[j], sy[j]) if np.isfinite(sx[j]) else None)
                if xy is None:
                    continue
                p.setPen(QtGui.QPen(QtGui.QColor(255, 255, 255, 160), 1.0))
                p.setBrush(QtGui.QColor(self.fill[j]))
                p.drawEllipse(QtCore.QPointF(*xy), r + 2.0, r + 2.0)
            p.setPen(QtGui.QPen(QtGui.QColor(255, 255, 255), 2.0))
            p.setBrush(QtGui.QColor(self.fill[s]))
            p.drawEllipse(QtCore.QPointF(sx[s], sy[s]), r + 4.5, r + 4.5)
        p.end()


# ============================================================================================ the panel
class LabelMapPanel(QtCore.QObject):
    """Labels on the map for one Infer module: the web page View panel, the gene card, local compute."""

    progress = QtCore.Signal(str)

    def __init__(self, module):
        super().__init__(module)
        self.module = module
        self.window = module.window
        self.panel = module.panel
        self.shell = shell = module.shell
        self.data: LM.WebData | None = None
        self.cache = LM.CallCache()
        self.state = LM.ViewState()
        self.calling = dict(LM.DEFAULT_CALLING)
        self.clustering: LM.Clustering | None = None
        self.layout: LM.Layout | None = None
        self.selected: int | None = None
        self.gene_set: list = []
        self.edge_colours = {t: c for t, _n, c in LM.EVIDENCE_TYPES}
        self.cache_dir = LM.compute_cache_dir()
        self._inputs = None
        self._job = None
        self._busy = False
        self._cancelled = False
        self._run_id = 0
        self._last_hit = None
        self._draw = None
        self._syncing = False
        self.progress.connect(self._show_progress)

        # ---------------------------------------------------------------- the map (left of the section)
        page = QtWidgets.QWidget(shell)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal, page)
        outer = QtWidgets.QHBoxLayout(page)
        outer.setContentsMargins(6, 2, 6, 6)
        outer.addWidget(split)
        left = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        top = QtWidgets.QHBoxLayout()
        self.find = QtWidgets.QLineEdit()
        self.find.setPlaceholderText("Find a gene (id or name), then Return")
        self.find.setToolTip(TH.tip("A gene id, a number (read as TGME49_…) or a gene name: Return chooses it. "
                                    "Several genes are marked on the map instead."))
        self.find.returnPressed.connect(self._find)
        top.addWidget(self.find, 1)
        ll.addLayout(top)
        self.note = _muted("The map loads when this section is first shown.")
        ll.addWidget(self.note)
        self.view = LabelMapView()
        self.view.picked.connect(self.select)
        ll.addWidget(self.view, 1)
        self.source = QtWidgets.QTextBrowser()
        self.source.setOpenExternalLinks(True)
        self.source.setMaximumHeight(78)
        self.source.setToolTip(TH.tip("Where the label being shown comes from, with its citation."))
        shell.link_style(self.source)
        ll.addWidget(self.source)
        split.addWidget(left)

        # ---------------------------------------------------------------- the View panel (right)
        vp = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(vp)
        v.setContentsMargins(6, 0, 6, 6)
        v.setSpacing(4)
        v.addWidget(_heading("Map"))
        self.map_in = _combo("Map, step 1: the profile the map was drawn from (ParaScape = the paper map).")
        self.map_me = _combo("Map, step 2: the method that drew it.")
        self.map_st = _combo("Map, step 3: its settings.")
        for c in (self.map_in, self.map_me, self.map_st):
            v.addWidget(c)
        self.map_in.activated.connect(lambda *_: self._map_chosen(level=0))
        self.map_me.activated.connect(lambda *_: self._map_chosen(level=1))
        self.map_st.activated.connect(lambda *_: self._map_chosen(level=2))

        v.addWidget(_heading("Clustering"))
        self.cl_in = _combo("Clustering, step 1: the profile it was computed on (ParaScape = the paper "
                            "clustering; Computed here = the ones you made).")
        self.cl_al = _combo("Clustering, step 2: the algorithm.")
        self.cl_st = _combo("Clustering, step 3: its settings. The clustering decides every inferred call.")
        for c in (self.cl_in, self.cl_al, self.cl_st):
            v.addWidget(c)
        self.cl_in.activated.connect(lambda *_: self._clustering_chosen(level=0))
        self.cl_al.activated.connect(lambda *_: self._clustering_chosen(level=1))
        self.cl_st.activated.connect(lambda *_: self._clustering_chosen(level=2))

        v.addWidget(self._data_used())
        v.addWidget(self._own_clustering())

        v.addWidget(_heading("Colour by"))
        self.colour_by = _combo("Colour every gene by its cluster or by a label. With a label: known values "
                                "are filled, inferred calls are rings.")
        self.colour_by.currentIndexChanged.connect(lambda *_: self._colour_by_changed())
        v.addWidget(self.colour_by)
        row = QtWidgets.QHBoxLayout()
        self.toggles = {}
        for key, text, tip in (("show_known", "Known", "Fill the genes whose value is known."),
                               ("show_inferred", "Inferred", "Ring the genes whose value is inferred from "
                                                             "their cluster."),
                               ("show_confidence", "Confidence", "Draw each ring as an arc from the bottom, "
                                                                 "clockwise, as long as its confidence.")):
            b = QtWidgets.QCheckBox(text)
            b.setChecked(True)
            b.setToolTip(TH.tip(tip))
            b.toggled.connect(lambda on, k=key: self.set_toggle(k, on))
            row.addWidget(b)
            self.toggles[key] = b
        v.addLayout(row)
        self.floor_note = _muted("Hide calls below 0 % confidence")
        v.addWidget(self.floor_note)
        self.floor = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.floor.setRange(0, 95)
        self.floor.setSingleStep(5)
        self.floor.setPageStep(5)
        self.floor.setToolTip(TH.tip("Calls whose confidence is below this are not drawn, counted or exported."))
        self.floor.valueChanged.connect(self.set_floor)
        v.addWidget(self.floor)

        v.addWidget(self._calling())
        v.addWidget(self._gene_set_search())

        self.legend = QtWidgets.QTableWidget(0, 3)
        self.legend.setHorizontalHeaderLabels(["show", "", "known + inferred"])
        self.legend.verticalHeader().hide()
        self.legend.horizontalHeader().setStretchLastSection(False)
        self.legend.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.legend.horizontalHeader().setSectionResizeMode(1, QtWidgets.QHeaderView.ResizeMode.Fixed)
        self.legend.horizontalHeader().setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.legend.setColumnWidth(1, 26)
        self.legend.setMinimumHeight(260)
        self.legend.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.legend.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.NoSelection)
        self.legend.setToolTip(TH.tip("Untick to hide a category; click its name to pick its genes; click the "
                                      "swatch to change its colour."))
        self.legend.itemChanged.connect(self._legend_item_changed)
        self.legend.cellClicked.connect(self._legend_clicked)
        v.addWidget(self.legend)
        self.legend_note = _muted("")
        v.addWidget(self.legend_note)
        v.addWidget(self._edges())
        v.addStretch(1)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setWidget(vp)
        scroll.setMinimumWidth(300)
        self.view_panel = vp
        split.addWidget(scroll)
        split.setStretchFactor(0, 3)
        split.setStretchFactor(1, 1)
        split.setSizes([700, 330])
        self.page = page
        page.installEventFilter(self)
        self.section = shell.add_section(SECTION, page, extent=560, stretch=3)

        self.card = QtWidgets.QTextBrowser()
        self.card.setOpenLinks(False)
        self.card.anchorClicked.connect(self._card_link)
        self.card.setToolTip(TH.tip("The chosen gene: first every label, known or inferred from the chosen "
                                    "clustering with its calibrated confidence; then the genes of its cluster."))
        shell.link_style(self.card)
        self.card.setHtml("<p>Click a gene on the map, or find one by name.</p>")
        shell.add_section(CARD, self.card, extent=300, stretch=2)

    # ================================================================ building blocks
    def _data_used(self) -> QtWidgets.QWidget:
        from . import live_compute as LC
        box = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(box)
        lay.setContentsMargins(0, 0, 0, 0)
        grid = QtWidgets.QGridLayout()
        self.data_ticks = {}
        for n, (key, name) in enumerate(LC.SITE_VIEWS):
            t = QtWidgets.QCheckBox(name)
            t.setChecked(key not in ("chromatin", "fitness"))
            t.setToolTip(TH.tip(f"Use {name} in the clustering." + (
                " The paper strategy gives it weight 0; ticked, it enters at weight 1." if key in
                ("chromatin", "fitness") else "")))
            t.toggled.connect(lambda *_: self._data_ticked())
            grid.addWidget(t, n // 2, n % 2)
            self.data_ticks[key] = t
        lay.addLayout(grid)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(_muted("Resolution"))
        self.data_res = _combo("The resolution of a precomputed data subset (Leiden CPM, 15 neighbours).")
        for r in SUBSET_RESOLUTIONS:
            self.data_res.addItem(r, r)
        self.data_res.setCurrentIndex(1)
        self.data_res.activated.connect(lambda *_: self._data_ticked())
        row.addWidget(self.data_res, 1)
        lay.addLayout(row)
        self.data_note = _muted("")
        lay.addWidget(self.data_note)
        row = QtWidgets.QHBoxLayout()
        self.data_go = QtWidgets.QPushButton("Cluster on these data")
        self.data_go.setToolTip(TH.tip("Load the precomputed clustering of exactly these kinds of data when there "
                                       "is one; otherwise compute it here with the settings under \"Your own "
                                       "clustering\"."))
        self.data_go.clicked.connect(self.cluster_on_ticked)
        row.addWidget(self.data_go)
        self.data_map = QtWidgets.QPushButton("Show their map")
        self.data_map.setToolTip(TH.tip("The precomputed map of these kinds of data."))
        self.data_map.clicked.connect(self._subset_map)
        row.addWidget(self.data_map)
        lay.addLayout(row)
        self.data_section = self.shell.section("Data used in the clustering", box, expanded=False)
        return self.data_section

    def _own_clustering(self) -> QtWidgets.QWidget:
        from . import live_compute as LC
        box = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(box)
        form.setContentsMargins(0, 0, 0, 0)
        self.c_step = _combo("The profile the genes are clustered on: PCA keeping 99 % of the variance, whitened "
                             "(the paper), unwhitened, or the first 50 components.")
        for s in LC.FEATURE_STEPS:
            self.c_step.addItem(LM.INPUT_NAME.get(s, s), s)
        form.addRow("profile (feature step)", self.c_step)
        self.c_algo = _combo("How the groups are found. Leiden (CPM) is the paper method; Infomap needs its "
                             "library.")
        avail = LC.available_algorithms()
        for a in LC.ALGORITHMS:
            self.c_algo.addItem(LM.ALGO_NAME.get(a, a) + ("" if a in avail else " (not installed)"), a)
            if a not in avail:
                self.c_algo.model().item(self.c_algo.count() - 1).setEnabled(False)
        self.c_algo.setCurrentIndex(self.c_algo.findData("leiden_cpm"))
        self.c_algo.currentIndexChanged.connect(lambda *_: self._algo_changed())
        form.addRow("algorithm", self.c_algo)

        def spin(lo, hi, val, tip, dec=None, step=None):
            s = QtWidgets.QDoubleSpinBox() if dec is not None else QtWidgets.QSpinBox()
            if dec is not None:
                s.setDecimals(dec)
            s.setRange(lo, hi)
            s.setValue(val)
            if step:
                s.setSingleStep(step)
            s.setToolTip(TH.tip(tip))
            return s
        self.c_k = spin(2, 100, 15, "Neighbours each gene is linked to in the graph that is clustered (k).")
        self.c_res = spin(1e-6, 100.0, 0.005, "Resolution: larger gives more, smaller clusters (for Infomap: "
                                              "the Markov time).", dec=6, step=0.001)
        self.c_cons = spin(1, 10, 5, "Runs with different seeds joined into one consensus (consensus runs).")
        self.c_seed = spin(0, 2 ** 31 - 1, 0, "Seed of the first run.")
        self.c_mcs = spin(2, 1000, 20, "HDBSCAN: the smallest group it calls a cluster (min_cluster_size).")
        self.c_ms = spin(0, 200, 0, "HDBSCAN: how conservative it is; 0 = the same as the cluster size "
                                    "(min_samples).")
        self.graph_rows = [("neighbours (k)", self.c_k), ("resolution", self.c_res),
                           ("consensus runs", self.c_cons), ("seed", self.c_seed)]
        self.hdb_rows = [("min. cluster size", self.c_mcs), ("min. samples", self.c_ms)]
        for label, w in self.graph_rows + self.hdb_rows:
            form.addRow(label, w)
        self._form = form
        self.c_map = _combo("The map drawn with the clustering (none = keep the current map).")
        for m in LC.MAP_PARAMS:
            ok = m in LC.available_map_methods()
            self.c_map.addItem(m + ("" if ok else " (not installed)"), m)
            if not ok:
                self.c_map.model().item(self.c_map.count() - 1).setEnabled(False)
        self.c_map.setCurrentIndex(self.c_map.findData("none"))
        self.c_map.currentIndexChanged.connect(lambda *_: self._map_method_changed())
        form.addRow("map method", self.c_map)
        self.c_map_step = _combo("The profile the map is drawn from (the paper map: first 50 PCs).")
        for s in LC.FEATURE_STEPS:
            self.c_map_step.addItem(LM.INPUT_NAME.get(s, s), s)
        self.c_map_step.setCurrentIndex(self.c_map_step.findData("d_top50"))
        form.addRow("map profile", self.c_map_step)
        self.map_param_box = QtWidgets.QWidget()
        self.map_param_form = QtWidgets.QFormLayout(self.map_param_box)
        self.map_param_form.setContentsMargins(0, 0, 0, 0)
        self.map_params: dict = {}
        form.addRow(self.map_param_box)
        self.c_knn = spin(0, LC.MAX_KNN, 10, "Most similar profiles kept per gene (the 'most similar profiles' "
                                              "edges).")
        form.addRow("similar genes kept", self.c_knn)
        self.weights_box = QtWidgets.QWidget()
        self.weights_form = QtWidgets.QFormLayout(self.weights_box)
        self.weights_form.setContentsMargins(0, 0, 0, 0)
        self.weight_spins: dict = {}
        self.weights_section = self.shell.section("Weight of each kind of data", self.weights_box, expanded=False)
        form.addRow(self.weights_section)
        self.studies = QtWidgets.QListWidget()
        self.studies.setMinimumHeight(120)
        self.studies.setToolTip(TH.tip("Untick a study to leave its columns out of the clustering."))
        self.studies_section = self.shell.section("Studies used", self.studies, expanded=False)
        form.addRow(self.studies_section)
        form.addRow(self._gene_thresholds())
        form.addRow(self._column_choice_section())
        row = QtWidgets.QHBoxLayout()
        self.compute_button = QtWidgets.QPushButton("Compute this clustering")
        self.compute_button.setToolTip(TH.tip("Cluster the ticked data with these settings on this computer, "
                                              "in the background (see Jobs). The same settings again load "
                                              "from the cache at once."))
        self.compute_button.clicked.connect(self.compute)
        row.addWidget(self.compute_button)
        self.cancel_button = QtWidgets.QPushButton("Cancel")
        self.cancel_button.setToolTip(TH.tip("Stop the clustering being computed; nothing is kept."))
        self.cancel_button.setEnabled(False)
        self.cancel_button.clicked.connect(self.cancel)
        row.addWidget(self.cancel_button)
        form.addRow(row)
        self.progress_bar = QtWidgets.QProgressBar()
        self.progress_bar.setRange(0, 4)
        self.progress_bar.setValue(0)
        self.progress_bar.setTextVisible(False)
        self.progress_bar.setMaximumHeight(8)
        form.addRow(self.progress_bar)
        self.compute_note = _muted("Computed clusterings join the Clustering choices as \"Computed here\".")
        form.addRow(self.compute_note)
        self._algo_changed()
        self._map_method_changed()
        self.own_section = self.shell.section("Your own clustering, computed here", box, expanded=False)
        return self.own_section

    def _gene_thresholds(self) -> QtWidgets.QWidget:
        """Item 124 (Einar 2026-12-05): which genes the RNA-seq data take into the clustering. Every gene is
        kept with its n; these thresholds only decide the RNA-seq input, with the count they keep shown live."""
        from . import expression_views as EV
        d = EV.thresholds()
        box = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(box)
        form.setContentsMargins(0, 0, 0, 0)
        self.g_studies = QtWidgets.QSpinBox()
        self.g_studies.setRange(0, 10_000)
        self.g_studies.setValue(d["min_studies"])
        self.g_studies.setToolTip(TH.tip("A gene enters the RNA-seq data of the clustering only when it is "
                                         "expressed (TPM >= 1) in at least this many studies (min_studies; the "
                                         f"paper: {d['min_studies']}). 0 = no study rule."))
        form.addRow("expressed in at least … studies", self.g_studies)
        self.g_runs = QtWidgets.QSpinBox()
        self.g_runs.setRange(0, 1_000_000)
        self.g_runs.setValue(d["min_runs"])
        self.g_runs.setToolTip(TH.tip("…and in at least this many sequencing runs (min_runs; the paper: "
                                      f"{d['min_runs']}, no runs rule)."))
        form.addRow("…and in at least … runs", self.g_runs)
        self.g_flat = QtWidgets.QDoubleSpinBox()
        self.g_flat.setDecimals(3)
        self.g_flat.setRange(0.0, 0.5)
        self.g_flat.setSingleStep(0.01)
        self.g_flat.setValue(d["flat_quantile"])
        self.g_flat.setToolTip(TH.tip("Leave out this share of genes whose level changes least across all "
                                      "conditions (flatness cut, flat_quantile; the paper: "
                                      f"{d['flat_quantile']:g}). 0 = keep flat genes."))
        form.addRow("leave out the flattest share", self.g_flat)
        self.gene_count_note = _muted("")
        form.addRow(self.gene_count_note)
        self._gene_stats = None
        for w in (self.g_studies, self.g_runs, self.g_flat):
            w.valueChanged.connect(lambda *_: self._gene_count())
        self.gene_section = self.shell.section("Genes the RNA-seq data take", box, expanded=False)
        return self.gene_section

    def gene_thresholds(self) -> dict:
        """The gene thresholds on screen: min_studies, min_runs, flat_quantile (`live_compute` spec keys)."""
        return {"min_studies": int(self.g_studies.value()), "min_runs": int(self.g_runs.value()),
                "flat_quantile": round(float(self.g_flat.value()), 3)}

    def _gene_count(self) -> None:
        """Show how many genes the thresholds on screen keep for the RNA-seq data (every gene stays on the map)."""
        if self._gene_stats is None:
            self._gene_stats = LM.gene_stats()
            if self._gene_stats is None:
                self._gene_stats = False
        if self._gene_stats is False:
            self.gene_count_note.setText("The per-gene counts are not on this computer, so the thresholds "
                                         "cannot be applied here.")
            return
        try:
            kept, total = LM.gene_threshold_count(self._gene_stats, **self.gene_thresholds())
        except ValueError as error:
            self.gene_count_note.setText(escape(str(error)))
            return
        self.gene_count_note.setText(f"Keeps {kept:,} of {total:,} genes for the RNA-seq data. Every gene "
                                     f"stays, with its n on the card; a gene left out here is clustered on its "
                                     f"other data.")

    def _column_choice_section(self) -> QtWidgets.QWidget:
        """Item 125 (Einar 2026-12-05: keep everything, filter on use): which proteomics projects and chromatin
        columns the clustering takes. Every project and column is kept with its evidence; these only choose."""
        from . import column_choices as CC
        d = CC.DEFAULTS
        box = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(box)
        form.setContentsMargins(0, 0, 0, 0)
        self.ms_genes = QtWidgets.QSpinBox()
        self.ms_genes.setRange(0, 100_000)
        self.ms_genes.setValue(d["ms_min_genes"])
        self.ms_genes.setToolTip(TH.tip("A re-searched proteomics project is taken only when it measured at "
                                        "least this many parasite proteins (ms_min_genes; the paper: "
                                        f"{d['ms_min_genes']})."))
        form.addRow("proteins measured, at least", self.ms_genes)
        self.ms_rho = QtWidgets.QDoubleSpinBox()
        self.ms_rho.setDecimals(2)
        self.ms_rho.setRange(-1.0, 1.0)
        self.ms_rho.setSingleStep(0.05)
        self.ms_rho.setValue(d["ms_min_rho"])
        self.ms_rho.setToolTip(TH.tip("…and its protein amounts agree with the published proteome at least this "
                                      "much (rank correlation, ms_min_rho; the paper: "
                                      f"{d['ms_min_rho']:g}). Lower values let in pull-down-like projects."))
        form.addRow("agreement with proteome", self.ms_rho)
        self.ms_abundance = QtWidgets.QCheckBox("only projects that measure amounts")
        self.ms_abundance.setChecked(bool(d["ms_abundance_only"]))
        self.ms_abundance.setToolTip(TH.tip("Leave out projects curated as pull-downs, proximity labelling or "
                                            "modification enrichment, whose values say what was enriched, not how "
                                            "much protein there is (ms_abundance_only)."))
        form.addRow(self.ms_abundance)
        self.chromatin_boxes = {}
        words = {"pass": "chromatin columns that passed their check", "weak": "…that passed weakly",
                 "unsigned": "…with no expected direction", "fail": "…that failed their check"}
        for status in CC.STATUSES:
            b = QtWidgets.QCheckBox(words[status])
            b.setChecked(status in d["chromatin_statuses"])
            b.setToolTip(TH.tip("Each chromatin column is checked against tachyzoite expression: open or "
                                "active marks must go up with expression, repressive marks down "
                                f"(chromatin_statuses; the paper takes {', '.join(d['chromatin_statuses'])})."))
            self.chromatin_boxes[status] = b
            form.addRow(b)
        self.chromatin_no_input = QtWidgets.QCheckBox("histone columns without an input sample")
        self.chromatin_no_input.setChecked(bool(d["chromatin_no_input"]))
        self.chromatin_no_input.setToolTip(TH.tip("A histone study with no input sample is read as raw counts "
                                                  "rather than signal over input (chromatin_no_input)."))
        form.addRow(self.chromatin_no_input)
        self.choice_count_note = _muted("")
        form.addRow(self.choice_count_note)
        for w in (self.ms_genes, self.ms_rho):
            w.valueChanged.connect(lambda *_: self._choice_count())
        for w in (self.ms_abundance, self.chromatin_no_input, *self.chromatin_boxes.values()):
            w.toggled.connect(lambda *_: self._choice_count())
        self._choice_count()
        self.choice_section = self.shell.section("Proteomics projects and chromatin columns taken", box,
                                                 expanded=False)
        return self.choice_section

    def column_choices(self) -> dict:
        """The MS / chromatin choices on screen (`live_compute` spec keys; a value equal to its default is dropped
        when the spec is checked)."""
        return {"ms_min_genes": int(self.ms_genes.value()), "ms_min_rho": round(float(self.ms_rho.value()), 2),
                "ms_abundance_only": self.ms_abundance.isChecked(),
                "chromatin_statuses": [s for s, b in self.chromatin_boxes.items() if b.isChecked()],
                "chromatin_no_input": self.chromatin_no_input.isChecked()}

    def _choice_count(self) -> None:
        """Show how many proteomics projects and chromatin columns the choices on screen take."""
        from . import column_choices as CC
        try:
            n = CC.count(self.column_choices())
        except (OSError, ValueError, KeyError) as error:
            self.choice_count_note.setText(escape(f"Cannot count here: {error}"))
            return
        self.choice_count_note.setText(
            f"Takes {n['ms_projects']} of {n['ms_projects_kept']} proteomics projects and "
            f"{n['chromatin_columns']} of {n['chromatin_columns_kept']} chromatin columns. Every project and "
            f"column stays in the data, with its check; this only chooses what the clustering reads.")

    def _calling(self) -> QtWidgets.QWidget:
        box = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(box)
        form.setContentsMargins(0, 0, 0, 0)
        self.k_min_known = QtWidgets.QSpinBox()
        self.k_min_known.setRange(1, 100)
        self.k_min_known.setValue(self.calling["min_known"])
        self.k_min_known.setToolTip(TH.tip("A cluster calls a value only when at least this many of its members "
                                           "are known (min_known)."))
        self.k_min_cal = QtWidgets.QSpinBox()
        self.k_min_cal.setRange(1, 10000)
        self.k_min_cal.setValue(self.calling["min_calibration"])
        self.k_min_cal.setToolTip(TH.tip("A label is inferred only when at least this many known genes could be "
                                         "hidden and called to measure how often calls are right "
                                         "(min_calibration)."))
        self.k_enrich = QtWidgets.QDoubleSpinBox()
        self.k_enrich.setRange(1.0, 50.0)
        self.k_enrich.setSingleStep(0.5)
        self.k_enrich.setValue(self.calling["enrich"])
        self.k_enrich.setToolTip(TH.tip("Labels with one value (host-facing from papers): a cluster calls it only "
                                        "when its share of positives is at least this many times the base rate "
                                        "(enrich)."))
        for w in (self.k_min_known, self.k_min_cal, self.k_enrich):
            w.valueChanged.connect(lambda *_: self._calling_changed())
        form.addRow("known members needed", self.k_min_known)
        form.addRow("hidden-gene calls needed", self.k_min_cal)
        form.addRow("enrichment over base rate", self.k_enrich)
        self.calling_note = _muted("")
        form.addRow(self.calling_note)
        reset = QtWidgets.QPushButton("Web page settings")
        reset.setToolTip(TH.tip("Back to the thresholds the web page uses (3, 20, 3)."))
        reset.clicked.connect(lambda: self.set_calling(**LM.DEFAULT_CALLING))
        form.addRow(reset)
        self.calling_section = self.shell.section("How labels are called", box, expanded=False)
        return self.calling_section

    def _gene_set_search(self) -> QtWidgets.QWidget:
        box = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(box)
        lay.setContentsMargins(0, 0, 0, 0)
        self.gs_text = QtWidgets.QPlainTextEdit()
        self.gs_text.setPlaceholderText("Gene IDs or names, separated by spaces, commas or lines")
        self.gs_text.setMaximumHeight(70)
        self.gs_text.setToolTip(TH.tip("Your genes: they are marked on the map, and Search ranks every map by "
                                       "how close they sit and every clustering by how often they share a "
                                       "cluster."))
        lay.addWidget(self.gs_text)
        row = QtWidgets.QHBoxLayout()
        go = QtWidgets.QPushButton("Search")
        go.setToolTip(TH.tip("Rank the maps by spread (1 = like random genes) and the clusterings by pairs "
                             "together against chance."))
        go.clicked.connect(self.search_gene_set)
        mine = QtWidgets.QPushButton("Use my genes")
        mine.setToolTip(TH.tip("The genes entered under Your genes in this module."))
        mine.clicked.connect(self._use_my_genes)
        clear = QtWidgets.QPushButton("Clear")
        clear.setToolTip(TH.tip("Forget the gene set and its marks."))
        clear.clicked.connect(self.clear_gene_set)
        for b in (go, mine, clear):
            row.addWidget(b)
        lay.addLayout(row)
        self.gs_note = _muted("")
        lay.addWidget(self.gs_note)
        self.gs_results = QtWidgets.QListWidget()
        self.gs_results.setMinimumHeight(150)
        self.gs_results.setToolTip(TH.tip("Click a map or a clustering to show it."))
        self.gs_results.itemClicked.connect(self._gs_result_clicked)
        lay.addWidget(self.gs_results)
        self.gs_section = self.shell.section("Find where my genes cluster", box, expanded=False)
        return self.gs_section

    def _edges(self) -> QtWidgets.QWidget:
        box = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(box)
        lay.setContentsMargins(0, 0, 0, 0)
        self.edge_source = _combo("Which genes the chosen gene is linked to.")
        for key, name, _c in LM.EDGE_SOURCES:
            self.edge_source.addItem(name, key)
        self.edge_source.currentIndexChanged.connect(lambda *_: self._edges_changed())
        lay.addWidget(self.edge_source)
        self.ev_box = QtWidgets.QWidget()
        g = QtWidgets.QGridLayout(self.ev_box)
        g.setContentsMargins(0, 0, 0, 0)
        self.ev_ticks, self.ev_swatches = {}, {}
        for n, (key, name, col) in enumerate(LM.EVIDENCE_TYPES):
            t = QtWidgets.QCheckBox(name)
            t.setChecked(True)
            t.setToolTip(TH.tip(f"Count {name} as evidence that two genes interact."))
            t.toggled.connect(lambda *_: self._edges_changed())
            sw = QtWidgets.QPushButton("")
            sw.setFixedSize(22, 16)
            sw.setToolTip(TH.tip(f"Colour of {name} links."))
            sw.setStyleSheet(f"background:{col}; border:none;")
            sw.clicked.connect(lambda _=False, k=key: self._pick_edge_colour(k))
            g.addWidget(sw, n, 0)
            g.addWidget(t, n, 1)
            self.ev_ticks[key], self.ev_swatches[key] = t, sw
        lay.addWidget(self.ev_box)
        self.min_types_note = _muted("A link needs at least 1 evidence type")
        lay.addWidget(self.min_types_note)
        self.min_types = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.min_types.setRange(1, 5)
        self.min_types.setToolTip(TH.tip("How many of the ticked evidence types must support a link."))
        self.min_types.valueChanged.connect(lambda *_: self._edges_changed())
        lay.addWidget(self.min_types)
        self.max_n_note = _muted("Partners shown per gene: 10")
        lay.addWidget(self.max_n_note)
        self.max_n = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.max_n.setRange(1, 20)
        self.max_n.setValue(10)
        self.max_n.setToolTip(TH.tip("How many partners of the chosen gene are linked."))
        self.max_n.valueChanged.connect(lambda *_: self._edges_changed())
        lay.addWidget(self.max_n)
        self.ring_box = QtWidgets.QCheckBox("Arrange the chosen gene's partners in a ring")
        self.ring_box.setToolTip(TH.tip("Draw the partners on a circle around the chosen gene instead of where "
                                        "the map puts them."))
        self.ring_box.toggled.connect(lambda *_: self._edges_changed())
        lay.addWidget(self.ring_box)
        self.edge_note = _muted("")
        lay.addWidget(self.edge_note)
        self.edges_section = self.shell.section("Edges", box, expanded=False)
        return self.edges_section

    # ================================================================ loading
    def eventFilter(self, obj, event):
        """Load the page data the first time the section is shown."""
        if obj is self.page and event.type() == QtCore.QEvent.Type.Show and self.data is None:
            QtCore.QTimer.singleShot(0, self.ensure_loaded)
        return False

    def ensure_loaded(self) -> bool:
        """Read the page data (genes, labels, the catalogue and the ParaScape clustering) once."""
        if self.data is not None:
            return True
        if not LM.WebData.available():
            self.note.setText(f"The web page data are not on this computer ({escape(LM.data_dir())}); set "
                              f"{LM.DATA_ENV} to their folder. Computing your own clustering still needs the "
                              f"exported study blocks ({escape(LM.live_inputs_dir())}).")
            return False
        try:
            self.data = LM.WebData().load()
        except Exception as error:  # noqa: BLE001 - shown, not raised: a broken folder must not stop the app
            self.note.setText(f"The web page data could not be read: {escape(str(error))}")
            return False
        self._syncing = True
        self.colour_by.clear()
        self.colour_by.addItem("Clusters", LM.CLUSTERS)
        for lab in self.data.labels:
            self.colour_by.addItem(lab.short, lab.name)
        self._syncing = False
        if self.data.profile_knn() is None:      # as the web page: evidence links when no profile file ships
            self.edge_source.setCurrentIndex(self.edge_source.findData("evidence"))
        self.set_layout("1a" if "1a" in self.data.maps else next(iter(self.data.maps)))
        self.set_clustering(self.data.default_clustering_id())
        self._load_input_catalogue()
        self._gene_count()
        return True

    def _load_input_catalogue(self) -> None:
        """The kinds of data and studies of the exported study blocks, for the weights and the study list
        (reads the small manifest and column table only; the blocks load when a clustering is computed)."""
        import json

        import pandas as pd
        d = LM.live_inputs_dir()
        try:
            man = json.load(open(os.path.join(d, "manifest.json")))
            cols = pd.read_parquet(os.path.join(d, "columns.parquet"))
        except (OSError, ValueError, ImportError):
            self.compute_note.setText(f"The exported study blocks are not on this computer yet ({escape(d)}; "
                                      f"scripts/site/export_live_inputs.py writes them), so only the precomputed "
                                      f"clusterings can be shown.")
            return
        self._set_input_catalogue(man["views"], cols)

    def _set_input_catalogue(self, views: list, cols) -> None:
        from . import live_compute as LC
        self.input_views = views
        for s in self.weight_spins.values():
            s.setParent(None)
        self.weight_spins = {}
        while self.weights_form.rowCount():
            self.weights_form.removeRow(0)
        for vw in views:
            s = QtWidgets.QDoubleSpinBox()
            s.setRange(0.0, LC.MAX_WEIGHT)
            s.setSingleStep(0.5)
            s.setDecimals(1)
            s.setValue(float(vw.get("weight", 0)))
            s.setToolTip(TH.tip(f"Weight of {vw['name']} (paper: {float(vw.get('weight', 0)):g}); 0 leaves it out."))
            self.weights_form.addRow(f"{vw['name']} ({LC.site_group(vw['name']) or 'other'})", s)
            self.weight_spins[vw["name"]] = s
        self.studies.clear()
        g = cols.groupby("study", sort=True)
        for study, sub in g:
            it = QtWidgets.QListWidgetItem(f"{sub['study_name'].iloc[0]} ({len(sub)} columns)")
            it.setData(QtCore.Qt.ItemDataRole.UserRole, study)
            it.setFlags(it.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(QtCore.Qt.CheckState.Checked)
            self.studies.addItem(it)
        default = set(LC.default_site_views(views))
        for key, t in self.data_ticks.items():
            t.setChecked(key in default)

    # ================================================================ choosing map and clustering
    def _fill(self, combo, items, current) -> None:
        combo.blockSignals(True)
        combo.clear()
        for value, text in items:
            combo.addItem(text, value)
        i = combo.findData(current)
        combo.setCurrentIndex(max(i, 0))
        combo.blockSignals(False)

    def _sync_map_combos(self) -> None:
        maps = self.data.maps
        cur = maps[self.layout.id]
        ins = []
        for m in maps.values():
            if m.get("input") not in [k for k, _ in ins]:
                ins.append((m.get("input"), m.get("input_name") or m.get("input")))
        self._fill(self.map_in, ins, cur.get("input"))
        mths = []
        for m in maps.values():
            if m.get("input") == cur.get("input") and m.get("method") not in [k for k, _ in mths]:
                mths.append((m.get("method"), m.get("method")))
        self._fill(self.map_me, mths, cur.get("method"))
        sets = [(mid, m.get("setting") or mid) for mid, m in maps.items()
                if m.get("input") == cur.get("input") and m.get("method") == cur.get("method")]
        self._fill(self.map_st, sets, self.layout.id)

    def _map_chosen(self, level: int) -> None:
        maps = self.data.maps
        inp = self.map_in.currentData()
        mth = self.map_me.currentData() if level >= 1 else None
        if level == 2:
            self.set_layout(self.map_st.currentData())
            return
        mid = next((k for k, m in maps.items() if m.get("input") == inp and (mth is None or m.get("method") == mth)),
                   None)
        if mid:
            self.set_layout(mid)

    def set_layout(self, lid: str) -> None:
        """Show the map `lid` (a precomputed one, the ParaScape map "1a", or one computed here)."""
        self.layout = self.data.layout(lid)
        self.view.set_points(self.layout.x, self.layout.y)
        self._sync_map_combos()
        self.refresh()

    def _sync_clustering_combos(self) -> None:
        cs = self.data.clusterings
        cur = cs[self.clustering.id]
        ins = []
        for m in cs.values():
            key = "ParaScape" if m.get("default") else m.get("input")
            if key not in [k for k, _ in ins]:
                ins.append((key, "ParaScape" if m.get("default") else
                            ("Data subsets" if m.get("kind") == "subset" else m.get("input_name") or key)))
        inp = "ParaScape" if cur.get("default") else cur.get("input")
        self._fill(self.cl_in, ins, inp)
        same = [(k, m) for k, m in cs.items()
                if ("ParaScape" if m.get("default") else m.get("input")) == inp]
        als = []
        for _k, m in same:
            a = m.get("algorithm")
            if a not in [x for x, _ in als]:
                als.append((a, "ParaScape" if m.get("default") else m.get("algorithm_name") or a))
        self._fill(self.cl_al, als, cur.get("algorithm"))
        sets = [(k, "paper settings" if m.get("default") else
                 (m.get("subset", "") + ", resolution " + str(m.get("res", "")) if m.get("kind") == "subset"
                  else m.get("setting") or k))
                for k, m in same if m.get("algorithm") == cur.get("algorithm")]
        self._fill(self.cl_st, sets, self.clustering.id)

    def _clustering_chosen(self, level: int) -> None:
        cs = self.data.clusterings
        if level == 2:
            self.set_clustering(self.cl_st.currentData())
            return
        inp = self.cl_in.currentData()
        alg = self.cl_al.currentData() if level >= 1 else None
        cid = next((k for k, m in cs.items() if ("ParaScape" if m.get("default") else m.get("input")) == inp
                    and (alg is None or m.get("algorithm") == alg)), None)
        if cid:
            self.set_clustering(cid)

    def set_clustering(self, cid: str) -> None:
        """Infer from the clustering `cid`; every call and the legend follow."""
        self.clustering = self.data.clustering(cid)
        self.state.hidden.clear()
        self.state.pick = None
        self._sync_clustering_combos()
        self.refresh()

    # ================================================================ data used
    def ticked(self) -> list:
        """The ticked kinds of data (site view keys)."""
        return [k for k, t in self.data_ticks.items() if t.isChecked()]

    def _subset_for(self):
        if self.data is None:
            return None
        key = sorted(self.ticked())
        res = self.data_res.currentData()
        for cid, m in self.data.clusterings.items():
            if m.get("kind") == "subset" and sorted(m.get("views") or []) == key and str(m.get("res")) == str(res):
                return cid
        return None

    def _data_ticked(self) -> None:
        hit = self._subset_for()
        self.data_map.setEnabled(bool(hit and hit.split("__")[0] in (self.data.maps if self.data else {})))
        self.data_note.setText("Precomputed: loads at once." if hit else
                               "Not precomputed: computed here with the settings under \"Your own clustering\".")

    def cluster_on_ticked(self) -> None:
        """Load the precomputed clustering of the ticked data, or compute it here."""
        if not self.ensure_loaded():
            return
        hit = self._subset_for()
        if hit:
            self.set_clustering(hit)
        else:
            self.compute()

    def _subset_map(self) -> None:
        hit = self._subset_for()
        if hit and hit.split("__")[0] in self.data.maps:
            self.set_layout(hit.split("__")[0])

    # ================================================================ your own clustering
    def _algo_changed(self) -> None:
        from . import live_compute as LC
        a = self.c_algo.currentData()
        graph = a in LC.GRAPH_ALGORITHMS
        for label, w in self.graph_rows:
            self._form.setRowVisible(w, graph)
        for label, w in self.hdb_rows:
            self._form.setRowVisible(w, not graph)
        if graph:
            d = LC.GRAPH_DEFAULTS[a]
            self.c_k.setValue(d["k"])
            self.c_res.setValue(d["resolution"])

    def _map_method_changed(self) -> None:
        from . import live_compute as LC
        m = self.c_map.currentData()
        for w in self.map_params.values():
            w.setParent(None)
        self.map_params = {}
        while self.map_param_form.rowCount():
            self.map_param_form.removeRow(0)
        for p, (kind, lo, hi, dflt) in LC.MAP_PARAMS.get(m, {}).items():
            if kind == "auto_or_int":
                w = QtWidgets.QSpinBox()
                w.setRange(0, int(hi))
                w.setSpecialValueText("auto")
                w.setValue(0 if dflt == "auto" else int(dflt))
            elif kind is int:
                w = QtWidgets.QSpinBox()
                w.setRange(int(lo), int(hi))
                w.setValue(int(dflt))
            else:
                w = QtWidgets.QDoubleSpinBox()
                w.setDecimals(3)
                w.setRange(float(lo), float(hi))
                w.setSingleStep(0.05)
                w.setValue(float(dflt))
            w.setToolTip(TH.tip(f"{m} setting {p} (between {lo} and {hi})."))
            self.map_param_form.addRow(p, w)
            self.map_params[p] = w
        self.c_map_step.setEnabled(m != "none")

    def spec(self) -> dict:
        """The `live_compute` spec of the settings on screen (the data part needs the export's view list)."""
        from . import live_compute as LC
        a = self.c_algo.currentData()
        s = {"feature_step": self.c_step.currentData(), "algorithm": a, "knn": int(self.c_knn.value())}
        if a in LC.GRAPH_ALGORITHMS:
            s.update(k=int(self.c_k.value()), resolution=float(self.c_res.value()),
                     consensus=int(self.c_cons.value()), seed=int(self.c_seed.value()))
        else:
            s.update(min_cluster_size=int(self.c_mcs.value()), min_samples=int(self.c_ms.value()))
        m = self.c_map.currentData()
        s["map_method"] = m
        if m != "none":
            s["map_feature_step"] = self.c_map_step.currentData()
            params = {}
            for p, w in self.map_params.items():
                kind = LC.MAP_PARAMS[m][p][0]
                params[p] = ("auto" if w.value() == 0 else int(w.value())) if kind == "auto_or_int" else w.value()
            s["map_params"] = params
        s.update(self.gene_thresholds())       # live_compute drops a threshold equal to its default
        s.update(self.column_choices())        # item 125: likewise for the MS / chromatin choices
        views = getattr(self, "input_views", None)
        if views:
            weights = {v: float(w.value()) for v, w in self.weight_spins.items()}
            s.update(LC.site_view_spec(self.ticked(), views, weights))
            s["exclude_studies"] = [self.studies.item(i).data(QtCore.Qt.ItemDataRole.UserRole)
                                    for i in range(self.studies.count())
                                    if self.studies.item(i).checkState() != QtCore.Qt.CheckState.Checked]
        return s

    @property
    def busy(self) -> bool:
        """Whether a clustering is being computed."""
        return self._busy

    def compute(self) -> None:
        """Compute the clustering (and map) of the settings on screen in the background, or load it from the
        cache when the same settings were computed before."""
        from . import live_compute as LC
        if self._busy or not self.ensure_loaded():
            return
        try:
            spec = self.spec()
        except LC.SpecError as error:
            self.compute_note.setText(f"Cannot compute: {escape(str(error))}")
            return
        inputs_ready = self._inputs
        ticked = self.ticked()
        cache_dir = self.cache_dir
        live = LM.live_inputs_dir()
        progress = self.progress
        import threading
        stop = threading.Event()
        self._stop = stop

        def job(p):
            """Load the study blocks once, then compute (or load from the cache) the spec."""
            inputs = inputs_ready
            if inputs is None:
                progress.emit("loading the study blocks")
                inputs = LC.load_inputs(live)
            s = dict(spec)
            if "views" not in s:
                s.update(LC.site_view_spec(ticked, inputs.views))

            def log(m):
                progress.emit(str(m))
                p(m)
            stopped = getattr(p, "stopped", None)

            def cancel():
                return stop.is_set() or bool(stopped and stopped())
            result, hit = LM.compute_cached(s, inputs, cache_dir, log=log, cancel=cancel)
            return inputs, result, hit

        self._busy = True
        self._cancelled = False
        self._run_id += 1
        token = self._run_id
        self.compute_button.setEnabled(False)
        self.cancel_button.setEnabled(True)
        self.progress_bar.setValue(0)
        self.compute_note.setText("Computing… (shown in Jobs; Cancel stops it)")
        self._job = self.panel._run(job, lambda v: self._computed(v, token), name="labels on the map: clustering",
                                    on_error=lambda e: self._compute_failed(e, token))

    def cancel(self) -> None:
        """Stop the clustering being computed: the run is told to stop at its next step, its result (if it
        still arrives) is dropped, and the panel is free at once."""
        if not self._busy:
            return
        self._cancelled = True
        self._run_id += 1
        if getattr(self, "_stop", None) is not None:
            self._stop.set()
        if self._job is not None:
            self._job.cancel()
        self._idle("Cancelled: the run stops at its next step and nothing is kept.")

    def _idle(self, text: str) -> None:
        self._busy = False
        self._job = None
        self.compute_button.setEnabled(True)
        self.cancel_button.setEnabled(False)
        self.compute_note.setText(text)

    def _show_progress(self, text: str) -> None:
        import re
        m = re.match(r"step (\d) of 4", text)
        if m:
            self.progress_bar.setValue(int(m.group(1)) - 1)
        if self._busy and not self._cancelled:
            self.compute_note.setText(escape(text))

    def _compute_failed(self, error, token: int | None = None) -> bool:
        from . import live_compute as LC
        from .jobs import Stopped
        if token is not None and token != self._run_id:
            return True                                    # a run already cancelled: the panel moved on
        if isinstance(error, (LC.Cancelled, Stopped)) or self._cancelled:
            self._idle("Cancelled: nothing was computed or kept.")
            return True
        if isinstance(error, (LC.SpecError, FileNotFoundError)):
            self._idle(f"Cannot compute: {escape(str(error))}")
            return True
        self._idle(f"The clustering failed: {escape(str(error))}")
        return False

    def _computed(self, value, token: int | None = None) -> None:
        if token is not None and token != self._run_id:
            return                                         # a run already cancelled: drop what it returns
        if value is None:
            self._idle("Nothing was computed.")
            return
        inputs, result, hit = value
        self._inputs = inputs
        self._last_hit = hit
        spec = result["meta"]["spec"]
        name = LM.spec_name(spec)
        cid, mid = self.data.add_computed(result, inputs.genes, name)
        self.progress_bar.setValue(4)
        if mid:
            self.layout = self.data.layout(mid)
            self.view.set_points(self.layout.x, self.layout.y)
            self._sync_map_combos()
        self.set_clustering(cid)
        m = result["meta"]
        self._idle(("Loaded from the cache: " if hit else f"Computed in {m['runtime_s']['total']:.0f} s: ")
                   + f"{m['clusters']} clusters of {m['genes_placed']:,} genes. {escape(name)}")

    # ================================================================ calling
    def set_calling(self, min_known: int, min_calibration: int, enrich: float) -> None:
        """New calling thresholds (`site_inference.infer_label`); every call is redone."""
        self._syncing = True
        self.k_min_known.setValue(int(min_known))
        self.k_min_cal.setValue(int(min_calibration))
        self.k_enrich.setValue(float(enrich))
        self._syncing = False
        self._calling_changed()

    def _calling_changed(self) -> None:
        if self._syncing:
            return
        self.calling = {"min_known": int(self.k_min_known.value()),
                        "min_calibration": int(self.k_min_cal.value()), "enrich": float(self.k_enrich.value())}
        self.refresh()

    # ================================================================ the view
    def current_label(self) -> LM.Label | None:
        """The label the map is coloured by (None = clusters)."""
        if self.data is None or self.state.label == LM.CLUSTERS:
            return None
        return self.data.label(self.state.label)

    def current_calls(self):
        """The calls of the current label from the current clustering (None for clusters)."""
        lab = self.current_label()
        if lab is None or self.clustering is None:
            return None
        return self.cache.get(self.clustering, lab, self.calling)

    def _colour_by_changed(self) -> None:
        if self._syncing:
            return
        self.set_label(self.colour_by.currentData() or LM.CLUSTERS)

    def set_label(self, name: str) -> None:
        """Colour by a label (its name) or by clusters (`label_map.CLUSTERS`)."""
        self.state.label = name
        self.state.hidden.clear()
        self.state.pick = None
        i = self.colour_by.findData(name)
        if i >= 0 and self.colour_by.currentIndex() != i:
            self._syncing = True
            self.colour_by.setCurrentIndex(i)
            self._syncing = False
        self.refresh()

    def set_toggle(self, key: str, on: bool) -> None:
        """Known / Inferred / Confidence (`show_known`, `show_inferred`, `show_confidence`)."""
        setattr(self.state, key, bool(on))
        b = self.toggles[key]
        if b.isChecked() != bool(on):
            b.blockSignals(True)
            b.setChecked(bool(on))
            b.blockSignals(False)
        self.refresh()

    def set_floor(self, value: int) -> None:
        """Hide calls below `value` percent confidence."""
        value = int(round(value / 5) * 5)
        self.state.min_conf = value
        if self.floor.value() != value:
            self.floor.blockSignals(True)
            self.floor.setValue(value)
            self.floor.blockSignals(False)
        self.floor_note.setText(f"Hide calls below {value} % confidence")
        self.refresh()

    def set_hidden(self, k: int, hidden: bool) -> None:
        """Hide or show a legend category (-1 = the grey one)."""
        if hidden:
            self.state.hidden.add(int(k))
        else:
            self.state.hidden.discard(int(k))
        self.refresh(legend=False)

    def pick_category(self, k) -> None:
        """Pick a legend category (its genes stay bright, the rest fade); the same again unpicks."""
        self.state.pick = None if k is None or self.state.pick == int(k) else int(k)
        self.refresh(legend=False)

    def set_colour(self, k: int, colour: QtGui.QColor) -> None:
        """Colour of a legend category under the current label or clusters."""
        self.state.palette.setdefault(self.state.label, {})[int(k)] = (colour.red(), colour.green(), colour.blue())
        self.refresh()

    def _light(self) -> bool:
        bg = QtGui.QColor(self.shell._palette.get("bg", "#000000")) if hasattr(self.shell, "_palette") else None
        return bool(bg and bg.lightness() > 140)

    def colour_of(self, k: int) -> QtGui.QColor:
        """The colour of category k under the current label (-1 = grey)."""
        over = self.state.palette.get(self.state.label, {})
        if k in over:
            return _qcolor(over[k])
        return _qcolor(LM.unlabelled_colour(self._light()) if k < 0 else LM.colour(k, self._light()))

    def refresh(self, legend: bool = True) -> None:
        """Redraw the map, the legend, the source, the notes and the card from the current choices."""
        if self.data is None or self.clustering is None or self.layout is None:
            return
        lab = self.current_label()
        f = self.current_calls()
        cl = self.clustering.cl
        d = LM.draw_state(self.state, cl, lab.known if lab else None, f)
        self._draw = d
        cache = {}

        def col(k):
            if k not in cache:
                cache[k] = self.colour_of(int(k))
            return cache[k]
        fill = [col(k) for k in d["fill"]]
        ring = [col(k) if k >= 0 else None for k in d["ring"]]
        faded = ~d["picked"] if self.state.pick is not None else np.zeros(len(cl), bool)
        self.view.set_style(fill, ring, d["arc"], ~d["hidden"], faded)
        self.view.set_marked(self.gene_set)
        for b in (self.toggles["show_known"], self.toggles["show_inferred"], self.toggles["show_confidence"],
                  self.floor):
            b.setEnabled(lab is not None)
        self.toggles["show_confidence"].setEnabled(lab is not None and self.state.show_inferred)
        self.floor.setEnabled(lab is not None and self.state.show_inferred)
        placed = int(np.isfinite(self.layout.x).sum())
        what = "coloured by cluster" if lab is None else f"coloured by {lab.short.lower()}"
        self.note.setText(f"{escape(self.layout.name)} · {placed:,} genes placed · {escape(self.clustering.name)} · "
                          f"{what}")
        if legend:
            self._fill_legend(lab, f)
        else:
            self._legend_marks()
        self._source(lab)
        if lab is not None and f is not None:
            cal = f["calibration"]
            self.calling_note.setText(
                f"{lab.short}: {escape(cal.get('status', ''))}; {cal.get('hidden_calls', 0):,} hidden-gene calls, "
                f"{cal.get('hidden_right', 0):,} right; {int((f['inf'] >= 0).sum()):,} genes inferred.")
        else:
            self.calling_note.setText("Choose a label under Colour by to see how its calls were calibrated.")
        self._update_selected()

    def _fill_legend(self, lab, f) -> None:
        rows = LM.legend_rows(self.state, self.clustering.cl, lab, f, self.clustering.names)
        self._legend_rows = rows
        self.legend.blockSignals(True)
        self.legend.setRowCount(len(rows))
        for r, row in enumerate(rows):
            name = QtWidgets.QTableWidgetItem(row["name"])
            name.setFlags(QtCore.Qt.ItemFlag.ItemIsEnabled | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
            name.setCheckState(QtCore.Qt.CheckState.Unchecked if row["k"] in self.state.hidden
                               else QtCore.Qt.CheckState.Checked)
            name.setToolTip(row["full"])
            name.setData(QtCore.Qt.ItemDataRole.UserRole, row["k"])
            sw = QtWidgets.QTableWidgetItem("")
            sw.setBackground(self.colour_of(row["k"]))
            sw.setToolTip(f"Colour of {row['name']}: click to change")
            cnt = QtWidgets.QTableWidgetItem(f"{row['known']:,}" + (f" + {row['inferred']:,}"
                                                                    if row["inferred"] is not None else ""))
            cnt.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter)
            for c, it in enumerate((name, sw, cnt)):
                self.legend.setItem(r, c, it)
        self.legend.blockSignals(False)
        self._legend_marks()
        self.legend_note.setText(
            "Counts: genes in each cluster." if lab is None else
            "Counts: known + inferred. Filled = known; ring = inferred"
            + (", its arc the confidence (from the bottom, clockwise)" if self.state.show_confidence else "")
            + ". Click a name to pick those genes.")

    def _legend_marks(self) -> None:
        f = QtGui.QFont(self.legend.font())
        for r in range(self.legend.rowCount()):
            it = self.legend.item(r, 0)
            if it is None:
                continue
            ff = QtGui.QFont(f)
            ff.setBold(it.data(QtCore.Qt.ItemDataRole.UserRole) == self.state.pick)
            it.setFont(ff)

    def _legend_item_changed(self, item) -> None:
        if item.column() != 0:
            return
        k = int(item.data(QtCore.Qt.ItemDataRole.UserRole))
        self.set_hidden(k, item.checkState() != QtCore.Qt.CheckState.Checked)

    def _legend_clicked(self, row: int, col: int) -> None:
        it = self.legend.item(row, 0)
        if it is None:
            return
        k = int(it.data(QtCore.Qt.ItemDataRole.UserRole))
        if col == 1:
            c = QtWidgets.QColorDialog.getColor(self.colour_of(k), self.legend, f"Colour of {it.text()}")
            if c.isValid():
                self.set_colour(k, c)
        else:
            self.pick_category(k)

    def _source(self, lab) -> None:
        if lab is None:
            self.source.setHtml(f"<b>Source</b> ParaScape: genes grouped by everything measured about them "
                                f"({escape(self.clustering.name)}).")
            return
        ev = LM.EVIDENCE_WORDS.get(lab.evidence, lab.evidence)
        parts = [f"<b>Source</b> {escape(ev)}."]
        for s in lab.sources:
            line = escape(s.get("name") or "")
            if s.get("citation"):
                line += ". " + escape(s["citation"])
            if s.get("pmid"):
                line += f' <a href="https://pubmed.ncbi.nlm.nih.gov/{escape(str(s["pmid"]))}/">PMID {escape(str(s["pmid"]))}</a>'
            elif s.get("url"):
                line += f' <a href="{escape(s["url"])}">data</a>'
            parts.append(f"<div>{line}</div>")
        self.source.setHtml("".join(parts))

    # ================================================================ genes
    def _find(self) -> None:
        if not self.ensure_loaded():
            return
        hit, miss = LM.parse_genes(self.find.text(), self.data)
        if len(hit) == 1:
            self.select(hit[0])
            self.view.centre_on(hit[0])
        elif hit:
            self.gene_set = hit
            self.refresh(legend=False)
            self.shell.say(f"{len(hit)} genes marked on the map" + (f"; not found: {', '.join(miss[:5])}" if miss
                                                                     else "."))
        elif miss:
            self.shell.say(f"Not found: {', '.join(miss[:5])}")

    def select(self, i) -> None:
        """Choose gene i (a position in the page gene order): its card and its partners."""
        self.selected = None if i is None else int(i)
        self._update_selected()

    def partners(self) -> list:
        """The chosen gene's partners under the edge settings [(j, strength, type)]."""
        if self.selected is None or self.data is None:
            return []
        src = self.edge_source.currentData()
        types = {k for k, t in self.ev_ticks.items() if t.isChecked()}
        return LM.partners(self.selected, src, self.data, self.clustering, self.layout,
                           cat=self._draw["cat"] if self._draw is not None else None, types=types,
                           min_types=int(self.min_types.value()), max_n=int(self.max_n.value()))

    def _edge_colour(self, t: str) -> QtGui.QColor:
        if t in self.edge_colours:
            return QtGui.QColor(self.edge_colours[t])
        return QtGui.QColor(next((c for k, _n, c in LM.EDGE_SOURCES if k == t), "#8C8C8C"))

    def _update_selected(self) -> None:
        if self.selected is None or self.data is None:
            self.view.set_selected(None)
            return
        links = []
        ps = self.partners()
        top = max([s for _j, s, _t in ps] or [1.0])
        for j, s, t in ps:
            links.append((j, self._edge_colour(t), 0.8 + 2.2 * (s / top if top else 1)))
        self.view.set_selected(self.selected, links, self.ring_box.isChecked())
        self.card.setHtml(self.card_html(self.selected))

    def card_html(self, i: int) -> str:
        """The gene card: name, id, product, then the Inference section, then its cluster mates."""
        d = self.data
        g = d.ids[i]
        h = [f"<h3>{escape(d.names[i] or g.replace('TGME49_', ''))} <small>{escape(g)}</small></h3>",
             f"<p>{escape(d.products[i] or 'No product description.')}</p>"]
        k = int(self.clustering.cl[i])
        nm = self.clustering.names.get(str(k))
        h.append("<p><b>Inference</b> from " + escape(self.clustering.name) + (
            f": cluster {escape(nm) if nm else k}" if k >= 0 else
            ": this gene is not in a cluster, so nothing is inferred for it")
            + ". A call takes the value most common among the known members of its cluster; its confidence is how "
              "often such calls were right when known genes were hidden.</p>")
        h.append("<table cellspacing=3>")
        for r in LM.card_rows(i, d, self.clustering, self.cache, self.calling, self.state.min_conf):
            lab = d.label(r["label"])
            sw = ""
            if r["k"] >= 0:
                c = LM.colour(r["k"], self._light())
                over = self.state.palette.get(lab.name, {}).get(r["k"])
                c = over or c
                sw = f'<span style="color:rgb{tuple(c)}">{"●" if r["status"] == "known" else "○"}</span> '
            if r["status"] == "known":
                val = f"{sw}{escape(r['value'])} <i>known</i>"
            elif r["status"] == "inferred":
                low = " (below the floor)" if r["below_floor"] else ""
                val = f"{sw}{escape(r['value'])} <i>inferred, {r['confidence']} %{low}</i>"
            else:
                val = "<i>no call</i>"
            h.append(f'<tr><td><a href="label:{escape(lab.name)}">{escape(r["short"])}</a></td><td>{val}</td></tr>')
        h.append("</table>")
        mates = LM.cluster_mates(i, self.clustering.cl)
        if len(mates):
            named = sorted(mates.tolist(), key=lambda j: (not d.names[j], j))[:18]
            chips = ", ".join(f'<a href="gene:{escape(d.ids[j])}">{escape(d.names[j] or d.ids[j].replace("TGME49_", ""))}</a>'
                              for j in named)
            h.append(f"<p>{len(mates) + 1} genes in this cluster: {chips}"
                     + (f" and {len(mates) - 18} more." if len(mates) > 18 else ".") + "</p>")
        ps = self.partners()
        if ps:
            src = self.edge_source.currentText().lower()
            h.append(f"<p>Linked ({escape(src)}): " + ", ".join(
                f'<a href="gene:{escape(d.ids[j])}">{escape(d.names[j] or d.ids[j].replace("TGME49_", ""))}</a>'
                for j, _s, _t in ps) + "</p>")
        return "".join(h)

    def _card_link(self, url: QtCore.QUrl) -> None:
        s = url.toString()
        if s.startswith("gene:"):
            i = self.data.index.get(s[5:])
            if i is not None:
                self.select(i)
                self.view.centre_on(i)
        elif s.startswith("label:"):
            self.set_label(s[6:])

    # ================================================================ edges
    def _edges_changed(self) -> None:
        self.ev_box.setVisible(self.edge_source.currentData() == "evidence")
        self.min_types_note.setVisible(self.edge_source.currentData() == "evidence")
        self.min_types.setVisible(self.edge_source.currentData() == "evidence")
        self.min_types_note.setText(f"A link needs at least {self.min_types.value()} evidence type"
                                    + ("" if self.min_types.value() == 1 else "s"))
        self.max_n_note.setText(f"Partners shown per gene: {self.max_n.value()}")
        src = self.edge_source.currentData()
        self.edge_note.setText({
            "evidence": "A link is coloured by its strongest counted evidence type; width shows how strong.",
            "profile": "Each gene linked to the genes whose integrated profiles are most similar (cosine).",
            "cluster": "Each gene linked to its nearest cluster mates in the chosen clustering.",
            "label": "Each gene linked to the nearest genes sharing its label value."}.get(src, ""))
        self._update_selected()

    def _pick_edge_colour(self, key: str) -> None:
        c = QtWidgets.QColorDialog.getColor(QtGui.QColor(self.edge_colours[key]), self.ev_box, "Link colour")
        if c.isValid():
            self.edge_colours[key] = c.name()
            self.ev_swatches[key].setStyleSheet(f"background:{c.name()}; border:none;")
            self._update_selected()

    # ================================================================ gene-set search
    def _use_my_genes(self) -> None:
        mine = list(getattr(self.module, "mine", []) or [])
        if not mine:
            self.gs_note.setText("No genes under Your genes yet.")
            return
        self.gs_text.setPlainText(", ".join(str(g) for g in mine))

    def clear_gene_set(self) -> None:
        """Forget the gene set, its marks and its results."""
        self.gene_set = []
        self.gs_results.clear()
        self.gs_note.setText("")
        self.view.set_marked([])

    def search_gene_set(self) -> None:
        """Mark the genes typed and rank every map and clustering by how tightly they hold them (background)."""
        if not self.ensure_loaded():
            return
        hit, miss = LM.parse_genes(self.gs_text.toPlainText(), self.data)
        if len(hit) < 3:
            self.gs_note.setText("Need at least 3 recognised genes" + (f" ({len(miss)} not found: "
                                                                         f"{', '.join(miss[:4])})" if miss else "") + ".")
            return
        self.gene_set = hit
        self.view.set_marked(hit)
        self.gs_note.setText("Reading maps and clusterings…")
        data = self.data

        def job(p):
            """Rank every map and clustering for the set."""
            return LM.rank_gene_set(hit, data, log=p)

        def done(res):
            self.gs_results.clear()
            self.gs_results.addItem(_header_item("Maps where they sit closest (spread: 1 = like random genes)"))
            for k, name, r in res["maps"]:
                it = QtWidgets.QListWidgetItem(f"{name} · {r['spread']:.2f}"
                                               + (f" · {r['placed']}/{res['n']} placed" if r["placed"] < res["n"]
                                                  else ""))
                it.setData(QtCore.Qt.ItemDataRole.UserRole, ("map", k))
                self.gs_results.addItem(it)
            self.gs_results.addItem(_header_item("Clusterings that keep them together (pairs together · × chance)"))
            for k, name, r in res["clusterings"]:
                it = QtWidgets.QListWidgetItem(f"{name} · {round(100 * r['together'])} % · {r['fold']:.1f}×")
                it.setData(QtCore.Qt.ItemDataRole.UserRole, ("clustering", k))
                self.gs_results.addItem(it)
            self.gs_note.setText(f"{len(hit)} genes" + (f", {len(miss)} not found ({', '.join(miss[:4])})"
                                                        if miss else "") + ". Your genes are marked on the map.")
        self.panel._run(job, done, name="labels on the map: find where my genes cluster")

    def _gs_result_clicked(self, item) -> None:
        v = item.data(QtCore.Qt.ItemDataRole.UserRole)
        if not v:
            return
        kind, k = v
        if kind == "map":
            self.set_layout(k)
        else:
            self.set_clustering(k)

    # ================================================================ export
    def export_table(self):
        """The current calls as a table (`label_map.export_calls`)."""
        spec = self.clustering.meta.get("spec")
        spec_text = ("computed here: " + LM.spec_name(spec)) if spec else f"precomputed: {self.clustering.name}"
        return LM.export_calls(self.data, self.clustering, self.cache, self.calling, spec_text,
                               min_conf=self.state.min_conf)

    def export(self, path: str | None = None) -> str | None:
        """Save every known value and inferred call (gene, label, value, known/inferred, confidence, clustering)
        as CSV."""
        if not self.ensure_loaded():
            return None
        if path is None:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self.shell, "Save the label calls",
                                                            "label_calls.csv", "CSV (*.csv)")
            if not path:
                return None
        t = self.export_table()
        t.to_csv(path, index=False)
        self.shell.say(f"Saved {len(t):,} rows ({int((t['status'] == 'inferred').sum()):,} inferred) to {path}")
        return path

    def add_actions(self) -> None:
        """The buttons of this view in the Actions row."""
        self.shell.add_action("Export the label calls…", lambda: self.export(),
                              tip="Every known value and every inferred call at or above the confidence floor, "
                                  "from the chosen clustering, with the calling thresholds, as CSV.")


def _header_item(text: str) -> QtWidgets.QListWidgetItem:
    it = QtWidgets.QListWidgetItem(text)
    f = it.font()
    f.setBold(True)
    it.setFont(f)
    it.setFlags(QtCore.Qt.ItemFlag.NoItemFlags)
    return it


def install(module) -> LabelMapPanel:
    """Add Labels on the map to an Infer module (its two runtime sections)."""
    module.label_map = LabelMapPanel(module)
    return module.label_map
