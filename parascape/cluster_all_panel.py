"""Cluster all information, inside the Infer module (Einar, 2026-11-30).

This lets you take every gene and see the groups that all the information ParaScape holds makes of
them -- what each group is known for and which kinds of information set it apart -- so that you
can read an unlabelled gene by the company it keeps. The computing is `parascape.cluster_all`;
this file is only its controls, its table and its "what sets this cluster apart" reading.

Installed into the Infer module in two steps so the module keeps its order: `install` adds the
settings group and the two result sections (after "How far to trust it"), `add_actions` adds the
buttons after the module's own.
"""
from __future__ import annotations

import os
from html import escape

import numpy as np
import pandas as pd
from PySide6 import QtCore, QtWidgets

from . import cluster_all as CA
from . import theme as TH
from .shell import solid_dropdown

CHOICES = (("all", "All information"),
           ("relevant", "Only the kinds the benchmark found useful"),
           ("custom", "The kinds ticked below"))
RNA_CHOICES = (("", "RNA-seq: as published in the gene table"),
               ("b", "RNA-seq runs: centred within each study"),
               ("c", "RNA-seq runs: against each study control"),
               ("b,c", "RNA-seq runs: centred, and against controls"))
COLUMNS = ["cluster", "genes", "holds together", "known for", "set apart by"]


def _muted(text: str) -> QtWidgets.QLabel:
    label = QtWidgets.QLabel(text)
    label.setObjectName("ShellMuted")
    label.setWordWrap(True)
    return label


class ClusterAllPanel(QtCore.QObject):
    """The controls and results of "Cluster all information" for one Infer module."""

    def __init__(self, module):
        super().__init__(module)
        self.module = module
        self.window = module.window
        self.panel = module.panel
        self.shell = shell = module.shell
        self.result = None

        box = QtWidgets.QWidget(shell)
        lay = QtWidgets.QVBoxLayout(box)
        lay.setContentsMargins(6, 2, 6, 6)
        lay.addWidget(_muted("Group every gene by everything that is measured or predicted about it, "
                             "then see what each group is known for."))
        self.choice = QtWidgets.QComboBox()
        for key, text in CHOICES:
            self.choice.addItem(text, key)
        for label in CA.USEFUL_FOR:
            self.choice.addItem(f"The kinds useful for: {label}", label)
        self.choice.setToolTip(TH.tip(
            "Which kinds of information make the groups. All: every measured and predicted kind. Useful: "
            "the kinds that, left out one at a time, cost the benchmark known biology on genes it had never "
            "seen. Useful for a label: the same, for that label only. Labels, publication counts and names "
            "are never used to make the groups; they are only read against them."))
        solid_dropdown(self.choice)
        self.choice.currentIndexChanged.connect(lambda *_: self._choice_changed())
        lay.addWidget(self.choice)
        self.rna = QtWidgets.QComboBox()
        for data, text in RNA_CHOICES:
            self.rna.addItem(text, data)
        self.rna.setCurrentIndex(max(self.rna.findData(",".join(CA.DEFAULT_EXPRESSION)), 0))
        self.rna.setToolTip(TH.tip(
            "How RNA-seq enters the groups. As published: the expression columns of the gene table. From the "
            "runs: every verified RNA-seq run of the data, quality-checked, replicates averaged, each study "
            "counted the same; centred within each study removes what differs between labs and protocols, "
            "against controls keeps only what changes from each study control (knockout against wild type, "
            "treated against untreated). Against controls is the default: on genes held out of every choice it "
            "recovered the most known biology."))
        solid_dropdown(self.rna)
        lay.addWidget(self.rna)

        kinds = QtWidgets.QWidget()
        grid = QtWidgets.QGridLayout(kinds)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.addWidget(_muted("kind of information"), 0, 0)
        grid.addWidget(_muted("weight"), 0, 1)
        self.boxes: dict = {}
        self.weights: dict = {}
        for i, view in enumerate(CA.VIEW_ORDER + CA.EXTRA_VIEWS, start=1):
            tick = QtWidgets.QCheckBox(CA.VIEW_NAMES.get(view, view))
            tick.setChecked(True)
            tick.setToolTip(TH.tip(f"Use {CA.VIEW_NAMES.get(view, view)} to make the groups."))
            tick.toggled.connect(lambda *_: self._ticked())
            spin = QtWidgets.QDoubleSpinBox()
            spin.setRange(0.0, 4.0)
            spin.setSingleStep(0.5)
            spin.setDecimals(1)
            spin.setValue(float(CA.E15_WEIGHTS.get(view, CA.NEW_VIEW_WEIGHT)))
            tested = view in CA.E15_WEIGHTS
            spin.setToolTip(TH.tip(
                f"How much {CA.VIEW_NAMES.get(view, view)} counts. "
                + ("The benchmark chose this weight on held-out genes. " if tested
                   else "The benchmark did not test this kind; it starts at 1. ")
                + "0 leaves it out; each kind counts the same however many columns it has, times this."))
            grid.addWidget(tick, i, 0)
            grid.addWidget(spin, i, 1)
            self.boxes[view] = tick
            self.weights[view] = spin
        self.kinds = shell.section("Kinds of information and their weights", kinds, expanded=False)
        lay.addWidget(self.kinds)
        self.setting = shell.add_setting("Cluster all information", box)

        # ---------------------------------------------------------------- results
        page = QtWidgets.QWidget(shell)
        pl = QtWidgets.QVBoxLayout(page)
        pl.setContentsMargins(8, 4, 8, 8)
        self.note = _muted("Press Cluster all information to group every gene.")
        pl.addWidget(self.note)
        self.table = QtWidgets.QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.setToolTip(TH.tip("One row per group. Holds together: how often the repeated runs put its "
                                     "genes together (1 = always). Known for: labels the group holds more of "
                                     "than chance, with how many times more than shuffled labels give. Set "
                                     "apart by: the kinds of information that separate it most. Click a row."))
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().hide()
        self.table.currentCellChanged.connect(lambda r, *_: self.show_cluster(self._row_cluster(r)))
        self.table.setMinimumHeight(140)
        pl.addWidget(self.table, 1)
        shell.add_section("Clusters of all information", page, extent=300, stretch=2)
        self.reading = QtWidgets.QTextBrowser()
        self.reading.setOpenLinks(False)
        self.reading.setHtml("<p>Click a cluster to see what sets it apart.</p>")
        shell.link_style(self.reading)
        shell.add_section("What drives this cluster", self.reading, extent=220, stretch=1)

    # ------------------------------------------------------------------ settings
    def add_actions(self) -> None:
        """The buttons, after the module's own."""
        self.shell.add_action("Cluster all information", self.run,
                              tip="Group every gene on the kinds of information chosen under Cluster all "
                                  "information, colour the map by the groups, and list what each group is "
                                  "known for and what sets it apart.")
        self.shell.add_action("Put this cluster on the map", self.cluster_to_map,
                              tip="Mark the genes of the cluster chosen in the table in the Map module.")
        self.shell.add_action("Search clustering settings", self.search_settings,
                              tip="Try every clustering method and setting on the groups' profile and score each by "
                                  "how often known interacting genes (crosslinks, STRING, CORUM) and known gene "
                                  "sets end up in one group, and by known labels on held-out genes. Writes "
                                  "hyperparameter_grid.csv; the paper's supplement is drawn from the same search.")

    def views(self):
        """The view choice as `cluster_all.cluster_all` takes it."""
        key = self.choice.currentData()
        if key == "custom":
            return [v for v, b in self.boxes.items() if b.isChecked()]
        return key

    def expression(self) -> tuple:
        """The RNA-seq representations chosen ("b", "c"), () for the published table columns."""
        return tuple(x for x in str(self.rna.currentData() or "").split(",") if x)

    def chosen_weights(self) -> dict:
        """{view: weight} as set in the spin boxes."""
        return {v: float(s.value()) for v, s in self.weights.items()}

    def _choice_changed(self) -> None:
        key = self.choice.currentData()
        if key == "custom":
            self.kinds.set_expanded(True)
            return
        keep = set(CA.choose_views(list(self.boxes), key))
        for v, b in self.boxes.items():
            b.blockSignals(True)
            b.setChecked(v in keep)
            b.blockSignals(False)

    def _ticked(self) -> None:
        index = self.choice.findData("custom")
        if self.choice.currentIndex() != index:
            self.choice.blockSignals(True)
            self.choice.setCurrentIndex(index)
            self.choice.blockSignals(False)

    # ------------------------------------------------------------------ running
    def run(self) -> None:
        """Cluster all information off the GUI thread."""
        nodes = getattr(self.window, "nodes", None)
        if nodes is None:
            self.shell.say("No gene table loaded.")
            return
        views, weights = self.views(), self.chosen_weights()
        expression = self.expression()
        if isinstance(views, list) and not views:
            self.shell.say("Tick at least one kind of information.")
            return
        self.note.setText("Clustering all information… (a minute or two)")

        def job(p):
            """The clustering and its reading."""
            return CA.cluster_all(nodes, views=views, weights=weights, expression=expression, log=p)

        self.panel._run(job, self.done, name="cluster all information")

    def done(self, result) -> None:
        """Show the clusters, colour the map by them, keep them as a run."""
        self.result = result
        t = result.table
        self.table.setSortingEnabled(False)
        self.table.setRowCount(len(t))
        for r, row in enumerate(t.itertuples(index=False)):
            for c, value in enumerate(row):
                item = QtWidgets.QTableWidgetItem()
                item.setData(QtCore.Qt.ItemDataRole.DisplayRole,
                             value if isinstance(value, (int, float, np.integer, np.floating)) and not
                             isinstance(value, bool) else str(value))
                if c in (3, 4):
                    item.setToolTip(str(value))
                self.table.setItem(r, c, item)
        self.table.setSortingEnabled(True)
        self.table.sortItems(0, QtCore.Qt.SortOrder.AscendingOrder)
        self.table.resizeColumnsToContents()
        self._make_room()
        s = result.settings
        used = [CA.VIEW_NAMES.get(v, v) for v, w in result.weights.items() if w > 0]
        self.note.setText(
            f"<b>{s['clusters']}</b> clusters of <b>{s['genes_clustered']:,}</b> genes, made from "
            f"{len(used)} kinds of information ({escape(', '.join(used))}). "
            f"{int((result.table['known for'] != 'nothing enriched').sum())} clusters are enriched for a known "
            "label. The map is coloured by them; click a row to see what sets it apart."
            + ("<br><b>Partly circular:</b> " + escape(", ".join(s["labels_among_inputs"]))
               + " are read against clusters that their own measurements helped make."
               if s.get("labels_among_inputs") else ""))
        self.note.setTextFormat(QtCore.Qt.TextFormat.RichText)
        keep = getattr(self.window, "keep_run", None)
        if callable(keep):
            try:
                keep(result.partition, recipe={"method": "cluster all information", "views": result.views and
                                               sorted(result.views), "weights": result.weights, **s},
                     name=f"all information, {s['clusters']} clusters")
                if hasattr(self.window, "set_color_mode"):
                    self.window.set_color_mode("clusters")
            except Exception as error:                  # the table stands without the map
                self.shell.say(f"clusters shown, but not drawn on the map: {error}")
        if len(t):
            self.table.selectRow(0)
            self.show_cluster(int(t.iloc[0]["cluster"]))

    def _make_room(self) -> None:
        """Fold the question sections so the clusters and their reading get the column; unfolding any
        heading brings it back."""
        for name, fold in (("The question", True), ("The answer", True), ("How far to trust it", True),
                           ("What you can do with this next", True), ("Clusters of all information", False),
                           ("What drives this cluster", False)):
            section = self.shell.sections.get(name)
            if section is not None and hasattr(section, "set_folded"):
                section.set_folded(fold, by_user=False)

    # ------------------------------------------------------------------ reading
    def _row_cluster(self, row: int):
        item = self.table.item(row, 0) if row >= 0 else None
        try:
            return int(item.data(QtCore.Qt.ItemDataRole.DisplayRole)) if item is not None else None
        except (TypeError, ValueError):
            return None

    def describe(self, cluster: int) -> str:
        """The reading of one cluster as HTML: how firm it is, what sets it apart, what it is known for."""
        r = self.result
        if r is None or cluster is None:
            return "<p>Click a cluster to see what sets it apart.</p>"
        row = r.table[r.table["cluster"] == cluster]
        if not len(row):
            return "<p>No such cluster.</p>"
        row = row.iloc[0]
        members = np.flatnonzero(r.partition == cluster)
        html = [f"<p><b>Cluster {cluster}</b> · {int(row['genes'])} genes · the repeated runs keep its genes "
                f"together {row['cohesion']:.0%} of the time.</p>",
                "<p><b>What sets it apart</b> (how far it stands from the other genes, in times what a "
                "random group of the same size gives; 1 is chance):</p><table cellspacing=2>"]
        d = r.drivers[r.drivers["cluster"] == cluster].sort_values("vs_random", ascending=False)
        top = max(float(d["vs_random"].max()) if len(d) else 1.0, 1.0)
        for _i, x in d.iterrows():
            width = int(160 * x["vs_random"] / top)
            html.append(f"<tr><td>{escape(CA.VIEW_NAMES.get(x['view'], x['view']))}</td>"
                        f"<td><table cellspacing=0 cellpadding=0><tr><td bgcolor='#c9a227' width={max(width, 1)}>"
                        f"&nbsp;</td></tr></table></td><td align=right>{x['vs_random']:.1f}×</td>"
                        f"<td style='color:#888'>{int(x['covered'])} genes measured</td></tr>")
        html.append("</table>")
        e = r.enrichment[(r.enrichment["cluster"] == cluster)
                         & (r.enrichment["fold_vs_shuffled"] >= CA.KNOWN_FOR_MIN)].head(8)
        if len(e):
            html.append("<p><b>Known for</b> (more than chance; times what shuffled labels give):</p><ul>")
            for _i, x in e.iterrows():
                circ = (" <i>(partly an input)</i>" if x["label"] in r.settings.get("labels_among_inputs", ())
                        else "")
                html.append(f"<li>{escape(str(x['class']))} — {escape(x['label'])}{circ}: {int(x['genes'])} of "
                            f"{int(x['labelled_in_cluster'])} labelled genes, {x['fold_vs_shuffled']:.1f}×</li>")
            html.append("</ul>")
        else:
            html.append("<p>Not enriched for any known label: a group no label describes yet.</p>")
        nodes = getattr(self.window, "nodes", None)
        if nodes is not None and len(members):
            conf = r.confidence[members]
            order = members[np.argsort(-np.nan_to_num(conf))][:25]
            names = nodes["gene_id"].astype(str).to_numpy()
            prod = nodes["product"].astype(str).to_numpy() if "product" in nodes else None
            html.append("<p><b>Its firmest genes:</b> " + "; ".join(
                f"{escape(names[i])}" + (f" ({escape(prod[i][:40])})" if prod is not None else "")
                for i in order) + ("…" if len(members) > 25 else "") + "</p>")
        return "".join(html)

    def show_cluster(self, cluster) -> None:
        """Fill "What drives this cluster" for one cluster."""
        self.reading.setHtml(self.describe(cluster))

    def search_settings(self) -> None:
        """The known-interaction search over clustering settings (`cluster_search.run_grid_search`), off the GUI
        thread, on the profile of the last clustering; the grid goes to hyperparameter_grid.csv."""
        nodes = getattr(self.window, "nodes", None)
        if self.result is None or nodes is None or self.result.embedding is None:
            self.shell.say("Cluster all information first: the search runs on its profile.")
            return
        import time
        from . import cluster_search as CS
        from . import paths
        out = os.path.join(paths.user_cache_dir(), "cluster_search", time.strftime("%Y%m%d_%H%M%S"))
        result = self.result
        self.note.setText("Searching clustering settings by known interactions… (several minutes)")

        def job(p):
            """Inputs from the clustering, then the grid and its scores."""
            CS.prepare_from_result(out, result, nodes, log=p)
            res = CS.run_grid_search(out, jobs=1, methods=CS.APP_METHODS, inputs=("a_whitened424",), log=p)
            return out, res

        self.panel._run(job, self.search_done, name="search clustering settings")

    def search_done(self, value) -> None:
        """Say which setting won and where the grid is."""
        out, res = value
        w = res.get("winner_row", {})
        self.note.setText(
            f"Best setting by known interactions: <b>{escape(str(res.get('winner')))}</b> "
            f"(combined score {float(w.get('combined_dev', float('nan'))):.2f} against "
            f"{escape(str(res.get('baseline')))} = 1 on development genes; "
            f"{float(w.get('combined_heldout_mean', float('nan'))):.2f} on held-out genes). "
            f"Every setting: {escape(os.path.join(out, 'hyperparameter_grid.csv'))}")
        self.note.setTextFormat(QtCore.Qt.TextFormat.RichText)

    def cluster_to_map(self) -> None:
        """Mark the chosen cluster in the Map module."""
        if self.result is None:
            self.shell.say("Cluster all information first.")
            return
        cluster = self._row_cluster(self.table.currentRow())
        if cluster is None or getattr(self.window, "map_module", None) is None:
            return
        from .map_module import open_in
        open_in(self.window)
        self.window.map_module.module.select([int(i) for i in np.flatnonzero(self.result.partition == cluster)],
                                             f"cluster {cluster} of all information")


def install(module) -> ClusterAllPanel:
    """Add Cluster all information to an Infer module (settings group and result sections)."""
    module.cluster_all = ClusterAllPanel(module)
    return module.cluster_all
