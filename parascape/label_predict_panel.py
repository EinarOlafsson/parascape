"""Predict labels, inside the Infer module (Einar, 2026-12-01).

This lets you take your gene, your list or every gene and see, for each kind of label, the label the
data predict, how confident the model is, how often calls that confident were right on gene families it
never saw, and which kinds of data back the call -- so that you can keep the predictions worth testing.

The computing and every number are `parascape.label_predictions` (on `cluster_all.predict_labels`);
this file is only the controls, the table and the sentences. Installed into the Infer module in two
steps so the module keeps its order: `install` adds the settings group and the result sections, and
`add_actions` adds the buttons after the module's own.
"""
from __future__ import annotations

import os
from html import escape

import numpy as np
import pandas as pd
from PySide6 import QtCore, QtGui, QtWidgets

from . import label_predictions as LP
from . import theme as TH
from .shell import solid_dropdown

SCOPES = (("yours", "Your genes (every gene when you have chosen none)"), ("all", "Every gene"))
#: Shown at most this many rows; the export holds them all.
SHOW_AT_MOST = 5000
#: A confidence at or above this is drawn as firm; below LOW, greyed.
FIRM, LOW = 0.8, 0.4


def _muted(text: str) -> QtWidgets.QLabel:
    label = QtWidgets.QLabel(text)
    label.setObjectName("ShellMuted")
    label.setWordWrap(True)
    return label


class FrameModel(QtCore.QAbstractTableModel):
    """A read-only pandas table for a QTableView (a widget per cell is too slow for every gene)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.frame = pd.DataFrame(columns=LP.COLUMNS)

    def set_frame(self, frame: pd.DataFrame) -> None:
        """Show `frame`."""
        self.beginResetModel()
        self.frame = frame.reset_index(drop=True)
        self.endResetModel()

    def rowCount(self, parent=QtCore.QModelIndex()):  # noqa: N802 - Qt name
        """Rows shown."""
        return 0 if parent.isValid() else len(self.frame)

    def columnCount(self, parent=QtCore.QModelIndex()):  # noqa: N802 - Qt name
        """Columns shown."""
        return 0 if parent.isValid() else len(self.frame.columns)

    def data(self, index, role=QtCore.Qt.ItemDataRole.DisplayRole):
        """The cell text, its tooltip, and grey for weak calls."""
        if not index.isValid():
            return None
        value = self.frame.iat[index.row(), index.column()]
        column = self.frame.columns[index.column()]
        if role in (QtCore.Qt.ItemDataRole.DisplayRole, QtCore.Qt.ItemDataRole.ToolTipRole):
            if isinstance(value, (float, np.floating)):
                return "" if value != value else f"{value:.2f}"
            return str(value)
        if role == QtCore.Qt.ItemDataRole.ForegroundRole and "confidence" in self.frame:
            c = self.frame.iat[index.row(), self.frame.columns.get_loc("confidence")]
            if c == c and c < LOW:
                return QtGui.QBrush(QtGui.QColor("#8a8a8a"))
            if column == "predicted" and c == c and c >= FIRM:
                return QtGui.QBrush(QtGui.QColor("#c9a227"))
        return None

    def headerData(self, section, orientation, role=QtCore.Qt.ItemDataRole.DisplayRole):  # noqa: N802
        """Column names."""
        if role == QtCore.Qt.ItemDataRole.DisplayRole and orientation == QtCore.Qt.Orientation.Horizontal:
            return str(self.frame.columns[section])
        return None

    def sort(self, column, order=QtCore.Qt.SortOrder.AscendingOrder):
        """Sort by a column (a negative column, the cleared marker, keeps the reading order)."""
        if not len(self.frame) or column < 0:
            return
        self.beginResetModel()
        self.frame = self.frame.sort_values(self.frame.columns[column], kind="stable",
                                            ascending=order == QtCore.Qt.SortOrder.AscendingOrder,
                                            na_position="last").reset_index(drop=True)
        self.endResetModel()


class LabelPredictPanel(QtCore.QObject):
    """The controls and results of "Predict labels" for one Infer module."""

    def __init__(self, module):
        super().__init__(module)
        self.module = module
        self.window = module.window
        self.panel = module.panel
        self.shell = shell = module.shell
        #: every prediction for every gene (`label_predictions.load_or_compute`), once computed.
        self.predictions: pd.DataFrame | None = None
        #: the rows on screen (and exported), after the filters.
        self.shown = pd.DataFrame(columns=LP.COLUMNS)
        self._busy = False

        box = QtWidgets.QWidget(shell)
        lay = QtWidgets.QVBoxLayout(box)
        lay.setContentsMargins(6, 2, 6, 6)
        lay.addWidget(_muted("For each kind of label, the label the data predict for a gene, and how often "
                             "a call that confident was right on genes the model never saw."))
        self.scope = QtWidgets.QComboBox()
        for key, text in SCOPES:
            self.scope.addItem(text, key)
        self.scope.setToolTip(TH.tip("Whose predictions to list: the genes chosen under Your genes, or every "
                                     "gene."))
        solid_dropdown(self.scope)
        self.scope.currentIndexChanged.connect(lambda *_: self.refresh())
        lay.addWidget(self.scope)
        self.label_choice = QtWidgets.QComboBox()
        self.label_choice.addItem("Every kind of label", "")
        self.label_choice.setToolTip(TH.tip("Show one kind of label only (location, host-facing, cell-cycle "
                                            "phase, enzyme class, interaction module...), or every kind."))
        solid_dropdown(self.label_choice)
        self.label_choice.currentIndexChanged.connect(lambda *_: self.refresh())
        lay.addWidget(self.label_choice)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(_muted("Hide calls less confident than"))
        self.threshold = QtWidgets.QDoubleSpinBox()
        self.threshold.setRange(0.0, 1.0)
        self.threshold.setSingleStep(0.05)
        self.threshold.setDecimals(2)
        self.threshold.setValue(0.0)
        self.threshold.setToolTip(TH.tip(
            "Hide predictions whose confidence is below this. Confidence is the calibrated chance the "
            "predicted label is right; on held-out gene families, calls of 0.8 or more were right about 9 "
            "times in 10, calls of 0.4 to 0.6 about 4 times in 10."))
        self.threshold.valueChanged.connect(lambda *_: self.refresh())
        row.addWidget(self.threshold)
        lay.addLayout(row)
        self.setting = shell.add_setting("Predict labels", box)

        # ---------------------------------------------------------------- results
        page = QtWidgets.QWidget(shell)
        pl = QtWidgets.QVBoxLayout(page)
        pl.setContentsMargins(8, 4, 8, 8)
        self.note = _muted("Press Predict labels to read what the data predict for your genes.")
        self.note.setTextFormat(QtCore.Qt.TextFormat.RichText)
        pl.addWidget(self.note)
        self.model = FrameModel(self)
        self.view = QtWidgets.QTableView()
        self.view.setModel(self.model)
        self.view.setSortingEnabled(True)
        self.view.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.view.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.view.verticalHeader().hide()
        self.view.horizontalHeader().setStretchLastSection(True)
        self.view.setMinimumHeight(160)
        self.view.setToolTip(TH.tip(
            "One row per gene and kind of label. Predicted: the most likely label. Confidence: the calibrated "
            "chance it is right. Right on held-out genes: how often calls in the same confidence band were "
            "right on gene families held out of training. Supported by: the kinds of data whose nearest genes "
            "carry the predicted label most, in times chance. Already known: the label recorded for the gene "
            "(its prediction was made without it). Double-click a row to read the gene."))
        self.view.doubleClicked.connect(lambda index: self._read_row(index.row()))
        pl.addWidget(self.view, 1)
        shell.add_section("Predicted labels", page, extent=320, stretch=2)
        self.trust = QtWidgets.QTextBrowser()
        self.trust.setOpenLinks(False)
        self.trust.setHtml(self.trust_html())
        shell.link_style(self.trust)
        shell.add_section("How far to trust the predictions", self.trust, extent=200, stretch=1)

    # ------------------------------------------------------------------ actions
    def add_actions(self) -> None:
        """The buttons, after the module's own."""
        self.shell.add_action("Predict labels", self.run,
                              tip="Predict every kind of label for every gene (computed once, then kept), and "
                                  "list them for your genes with how far to trust each call.")
        self.shell.add_action("Save the predictions as a table…", lambda: self.export(),
                              tip="The predictions as shown (after the filters), as CSV: gene, kind of label, "
                                  "predicted label, confidence, how often right on held-out genes, the data "
                                  "that back it, and the label already known.")
        self.shell.add_action("Keep the chosen predictions", self.keep_selected,
                              tip="Add the selected predictions to your own layer of kept claims, with their "
                                  "confidence and how often such calls were right. Kept claims show in the "
                                  "Gene module as kept, never as facts, and are never training data.")

    # ------------------------------------------------------------------ running
    def run(self) -> None:
        """Compute (or read from the cache) the predictions off the GUI thread, then show them."""
        nodes = getattr(self.window, "nodes", None)
        if nodes is None:
            self.shell.say("No gene table loaded.")
            return
        if self.predictions is not None:
            self.refresh()
            return
        if self._busy:
            return
        self._busy = True
        self.note.setText("Predicting labels… (read from the cache when computed before; the first time "
                          "takes several minutes)")
        nodes = nodes.copy()

        def job(p):
            """Every label class for every gene, shipped, cached or computed."""
            return LP.load_or_compute(nodes, log=p)

        def failed(error):
            self._busy = False
            self.note.setText(f"Predicting labels failed: {escape(str(error))}")
            return True

        self.panel._run(job, self.done, name="predict labels", on_error=failed)

    def done(self, table: pd.DataFrame) -> None:
        """Keep the predictions, fill the label choice and show them."""
        self._busy = False
        self.predictions = table
        current = self.label_choice.currentData()
        self.label_choice.blockSignals(True)
        self.label_choice.clear()
        self.label_choice.addItem("Every kind of label", "")
        for name in pd.unique(table["label"]):
            self.label_choice.addItem(str(name), str(name))
        self.label_choice.setCurrentIndex(max(self.label_choice.findData(current or ""), 0))
        self.label_choice.blockSignals(False)
        self._make_room()
        self.refresh()

    def genes(self) -> list:
        """The genes the table is about: yours, or [] for every gene."""
        if self.scope.currentData() == "all":
            return []
        return list(getattr(self.module, "mine", []) or [])

    def _products(self, genes) -> dict:
        nodes = getattr(self.window, "nodes", None)
        if nodes is None or "product" not in nodes:
            return {}
        p = nodes.set_index(nodes["gene_id"].astype(str))["product"].astype(str)
        if genes:
            p = p.reindex([str(g) for g in genes]).dropna()
        return p.to_dict()

    def refresh(self) -> None:
        """Apply the filters and fill the table, the sentences and the trust reading."""
        if self.predictions is None:
            return
        genes = self.genes()
        self.shown = LP.reading(self.predictions, genes=genes, label=self.label_choice.currentData() or None,
                                min_confidence=self.threshold.value(), products=self._products(genes))
        self.model.set_frame(self.shown.head(SHOW_AT_MOST))
        # the rows come in reading order (your genes as given, then most confident first): no column
        # is marked as sorted until a heading is clicked
        self.view.horizontalHeader().setSortIndicator(-1, QtCore.Qt.SortOrder.AscendingOrder)
        self.view.resizeColumnsToContents()
        for name, most in (("label class", 230), ("predicted", 230), ("supported by", 300), ("product", 260)):
            c = LP.COLUMNS.index(name)
            self.view.setColumnWidth(c, min(self.view.columnWidth(c), most))
        self.note.setText(self.note_html(genes))
        self.trust.setHtml(self.trust_html())

    # ------------------------------------------------------------------ reading
    def note_html(self, genes) -> str:
        """The line above the table: what is shown, and for your genes, what the data suggest."""
        s = self.shown
        whose = (f"your {len(genes)} gene{'s' if len(genes) != 1 else ''}" if genes else
                 f"every gene ({self.predictions['gene'].nunique():,})")
        what = self.label_choice.currentData() or "every kind of label"
        text = (f"<b>{len(s):,}</b> predictions for {escape(whose)} · {escape(what)}"
                + (f" · confidence {self.threshold.value():.2f} or more" if self.threshold.value() > 0 else "")
                + ". Double-click a row to read the gene.")
        if len(s) > SHOW_AT_MOST:
            text += f" The first {SHOW_AT_MOST:,} are shown; the table you save holds them all."
        if genes:
            missing = sorted({str(g) for g in genes} - set(self.predictions["gene"].astype(str)))
            sentences = LP.gene_sentences(s)
            if sentences:
                text += "<br>" + "<br>".join(escape(x) for x in sentences)
            if missing:
                text += f"<br>No prediction for {escape(', '.join(missing[:8]))}."
            text += "<br><i>Predictions, not findings: test them before relying on them.</i>"
        return text

    def trust_html(self) -> str:
        """How far to trust a call: precision per confidence band, held out, and the same check here."""
        bench = LP.benchmark_precision()
        here = LP.held_out_precision(self.predictions) if self.predictions is not None else None
        rows = []
        for i, b in bench.iterrows():
            cell = ""
            if here is not None:
                h = here.iloc[i]
                cell = (f"{h['precision']:.0%} of {int(h['genes']):,}" if h["genes"] else "no genes")
            rows.append(f"<tr><td>{b['band']}</td><td align=right>{b['precision']:.0%}</td>"
                        f"<td>{escape(LP.in_words(b['precision']))}</td><td align=right>{int(b['genes'])}</td>"
                        f"<td align=right>{cell}</td></tr>")
        html = ("<p>A confidence of 0.85 means: on gene families the model never saw, calls that confident "
                "were right about 9 times in 10. Per confidence band "
                f"({escape(LP.BENCHMARK_NAME)}):</p>"
                "<table cellspacing=4><tr><th align=left>confidence</th><th>right</th><th align=left>in words"
                "</th><th>genes</th><th>same check on this data</th></tr>" + "".join(rows) + "</table>")
        if here is not None:
            per = LP.held_out_precision(self.predictions, by_label=True)
            base = LP.chance(self.predictions)
            top = per[per["band"] == LP.BAND_NAMES[-1]]
            items = "".join(
                f"<li>{escape(str(r['label']))}: {r['precision']:.0%} of {int(r['genes'])} right; always guessing "
                f"the commonest label: {base.get(r['label'], np.nan):.0%}</li>"
                for _i, r in top[top["genes"] > 0].iterrows())
            if items:
                html += ("<p><b>Calls of 0.8 or more, by kind of label, against chance</b> (genes that carry the "
                         "label, each predicted with its whole gene family left out):</p><ul>" + items + "</ul>")
        html += ("<p style='color:#888'>Left out of the data used, so no label is predicted from itself: the "
                 "hyperLOPIT and cell-cycle measurements. The kinds of data under Supported by are those whose "
                 "nearest genes carry the predicted label most, in times chance.</p>")
        return html

    def _make_room(self) -> None:
        """Fold the question and cluster sections so the predictions get the column."""
        for name, fold in (("The question", True), ("The answer", True), ("How far to trust it", True),
                           ("Clusters of all information", True), ("What drives this cluster", True),
                           ("Predicted labels", False), ("How far to trust the predictions", False)):
            section = self.shell.sections.get(name)
            if section is not None and hasattr(section, "set_folded"):
                section.set_folded(fold, by_user=False)

    # ------------------------------------------------------------------ next steps
    def _selected_rows(self) -> list:
        return sorted({i.row() for i in self.view.selectionModel().selectedRows()})

    def _read_row(self, row: int) -> None:
        if 0 <= row < len(self.model.frame):
            from .gene_module import open_in
            open_in(self.window, str(self.model.frame.iloc[row]["gene"]))

    def export(self, path: str = "") -> str:
        """Save the filtered predictions as CSV; returns the path ("" when nothing was saved)."""
        if self.predictions is None:
            self.shell.say("Predict labels first.")
            return ""
        if not path:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self.shell, "Save the predictions",
                                                            "predicted_labels.csv", "CSV (*.csv)")
            if not path:
                return ""
        self.shown.to_csv(path, index=False)
        self.shell.say(f"Saved {len(self.shown):,} predictions to {os.path.basename(path)}")
        return path

    def keep_selected(self) -> int:
        """Keep the selected predictions as claims in the user's own layer. Returns how many."""
        from . import kept_claims as KC
        rows = self._selected_rows()
        if not rows:
            self.shell.say("Select the predictions to keep in the table first.")
            return 0
        kept = 0
        for r in rows:
            x = self.model.frame.iloc[r]
            KC.keep(KC.KeptClaim(
                gene=str(x["gene"]), trait=str(x["label class"]), value=str(x["predicted"]),
                probability=float(x["confidence"]),
                uncertainty=f"{x['how far to trust it']} on held-out gene families at this confidence",
                method="infer:label transfer", method_version=LP.CACHE_VERSION,
                question=f"predicted {x['label class']}", accepted_score=float(x["right on held-out genes"])))
            kept += 1
        self.shell.say(f"Kept {kept} predictions in your own layer.")
        return kept


def install(module) -> LabelPredictPanel:
    """Add Predict labels to an Infer module (settings group and result sections)."""
    module.label_predict = LabelPredictPanel(module)
    return module.label_predict
