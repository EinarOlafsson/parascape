"""More genes like the ones you trust, inside the Infer module (Einar, 2026-12-02).

This lets you take a few genes you already believe belong together and see which other genes most
look like them -- across every ParaScape measurement, the recorded host partners, a sequence motif
you name and where the proteins sit -- each with how far to trust it, so that you can pick the few
worth testing.

Two things keep the list honest, and both are on screen before the list: the labels you require are
a filter on who may be a candidate, never a bonus to a score, and the ranking is read against seed
sets drawn to match yours. Every number is `parascape.seed_sets`; this file is only the controls,
the table and the sentences.
"""
from __future__ import annotations

import os
from html import escape

import numpy as np
import pandas as pd
from PySide6 import QtCore, QtWidgets

from . import seed_sets as SS
from . import theme as TH
from .shell import solid_dropdown

#: how many candidates the chooser offers; a few seeds cannot support a long list
HOW_MANY = (10, 20, 50)
#: the columns shown, in reading order
SHOW = ["rank", "gene_id", "product", "score", "P", "q", "behaviour", "host_edges", "motifs",
        "location", "why"]


def _muted(text: str) -> QtWidgets.QLabel:
    label = QtWidgets.QLabel(text)
    label.setObjectName("ShellMuted")
    label.setWordWrap(True)
    return label


class SeedSetsPanel(QtCore.QObject):
    """The controls and results of "More genes like these" for one Infer module."""

    def __init__(self, module):
        super().__init__(module)
        self.module = module
        self.window = module.window
        self.panel = module.panel
        self.shell = shell = module.shell
        #: the measurements, read once and kept (`seed_sets.load_inputs`).
        self.inputs: SS.Inputs | None = None
        #: the finished ranking.
        self.result: SS.Result | None = None
        self._busy = False

        box = QtWidgets.QWidget(shell)
        lay = QtWidgets.QVBoxLayout(box)
        lay.setContentsMargins(6, 2, 6, 6)
        lay.addWidget(_muted("Give a few genes you already trust under Your genes. This finds the genes "
                             "that most look like them and says how far to trust each one."))
        self.set_name = QtWidgets.QLineEdit()
        self.set_name.setPlaceholderText("What the set is called (host ESCRT binders…)")
        self.set_name.setToolTip(TH.tip("A name for the set you are describing. It goes in the table, in "
                                        "the sentences and in the file you save."))
        lay.addWidget(self.set_name)
        self.curated = QtWidgets.QComboBox()
        self.curated.addItem("Or start from a curated set…", "")
        try:
            for name in pd.unique(SS.queries()["set"]):
                self.curated.addItem(str(name), str(name))
        except Exception:                                        # a missing table is not a failure
            pass
        self.curated.setToolTip(TH.tip("Fill Your genes and the options from one of the seed sets shipped "
                                       "with the package, each gene with the experiment it comes from."))
        solid_dropdown(self.curated)
        self.curated.currentIndexChanged.connect(self._use_curated)
        lay.addWidget(self.curated)

        lay.addWidget(_muted("Labels a candidate must carry"))
        self.require = QtWidgets.QLineEdit()
        self.require.setPlaceholderText("host-facing, dense granules… (empty: no condition)")
        self.require.setToolTip(TH.tip(
            "Only genes carrying every label named here can be candidates at all -- recorded in the gene "
            "table, or predicted by the same label transfer the Predict labels list uses. This is a "
            "condition you impose, not evidence: it removes genes from the ranking and from what the "
            "ranking is compared against, and adds nothing to any score. Several labels, separated by "
            "commas."))
        lay.addWidget(self.require)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(_muted("A predicted label counts from"))
        self.label_confidence = QtWidgets.QDoubleSpinBox()
        self.label_confidence.setRange(0.0, 1.0)
        self.label_confidence.setSingleStep(0.05)
        self.label_confidence.setDecimals(2)
        self.label_confidence.setValue(SS.MIN_LABEL_CONFIDENCE)
        self.label_confidence.setToolTip(TH.tip(
            "How confident a predicted label must be to let a gene into the pool. A recorded label always "
            "counts. Lower lets more genes in and makes the condition weaker."))
        row.addWidget(self.label_confidence)
        lay.addLayout(row)

        lay.addWidget(_muted("Host proteins the set is about"))
        self.host = QtWidgets.QLineEdit()
        self.host.setPlaceholderText("TSG101, ALIX, CHMP, VPS4… (empty: none)")
        self.host.setToolTip(TH.tip(
            "Host proteins, by name. A gene scores for reaching one of them in the recorded "
            "parasite-to-host pull-downs, as well as for sharing host partners with your genes. A family "
            "name such as CHMP takes every member recorded. " + ", ".join(SS.HOST_PROTEINS)))
        lay.addWidget(self.host)
        lay.addWidget(_muted("Sequence motifs the set may use"))
        self.motifs = QtWidgets.QLineEdit()
        self.motifs.setPlaceholderText("P[TS]AP; YP[A-Z]{1,3}L… (empty: none)")
        self.motifs.setToolTip(TH.tip(
            "Short sequence patterns, separated by semicolons (a comma can be part of a pattern, as in "
            "YP[A-Z]{1,3}L), written as regular expressions. A motif is "
            "scored as agreement with how often YOUR genes carry it, so a motif none of them carries "
            "weighs nothing and cannot invent a ranking."))
        lay.addWidget(self.motifs)
        self.setting = shell.add_setting("More genes like these", box)

        more = QtWidgets.QWidget(shell)
        ml = QtWidgets.QVBoxLayout(more)
        ml.setContentsMargins(6, 2, 6, 6)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(_muted("Candidates to list"))
        self.how_many = QtWidgets.QComboBox()
        for k in HOW_MANY:
            self.how_many.addItem(str(k), k)
        self.how_many.setCurrentIndex(1)
        self.how_many.setToolTip(TH.tip("How many candidates to list. From one to four genes a short list "
                                        "is all the data can carry; a long one would read as confidence "
                                        "the checks below do not support."))
        solid_dropdown(self.how_many)
        row.addWidget(self.how_many)
        ml.addLayout(row)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(_muted("Matched seed sets for the comparison (draws)"))
        self.draws = QtWidgets.QSpinBox()
        self.draws.setRange(20, 5000)
        self.draws.setSingleStep(50)
        self.draws.setValue(SS.NULL_DRAWS)
        self.draws.setToolTip(TH.tip(
            "How many stand-in seed sets each candidate is read against. They are drawn to match your "
            "genes on how many partners they have and on how alike they are to everything, so a "
            "well-measured gene gets no free credit. More draws give a finer P; the smallest P you can "
            "see is 1 divided by draws plus one."))
        row.addWidget(self.draws)
        ml.addLayout(row)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(_muted("Random seed sets for the control (draws)"))
        self.control_draws = QtWidgets.QSpinBox()
        self.control_draws.setRange(0, 1000)
        self.control_draws.setSingleStep(25)
        self.control_draws.setValue(SS.CONTROL_DRAWS)
        self.control_draws.setToolTip(TH.tip("How many matched random seed sets are put through the same "
                                             "hide-a-seed check, to show what the check looks like when "
                                             "the genes mean nothing. Zero skips the control."))
        row.addWidget(self.control_draws)
        ml.addLayout(row)
        shell.add_setting("More genes like these: method", more, expanded=False)

        # ---------------------------------------------------------------- results
        page = QtWidgets.QWidget(shell)
        pl = QtWidgets.QVBoxLayout(page)
        pl.setContentsMargins(8, 4, 8, 8)
        self.note = _muted("Choose your genes, then press Find more genes like these.")
        self.note.setTextFormat(QtCore.Qt.TextFormat.RichText)
        pl.addWidget(self.note)
        self.table = QtWidgets.QTableWidget(0, len(SHOW))
        self.table.setHorizontalHeaderLabels([c.replace("_", " ") for c in SHOW])
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.verticalHeader().hide()
        self.table.setMinimumHeight(160)
        self.table.setToolTip(TH.tip(
            "One row per candidate. Score: the weighted mean of the evidence, each as a percentile inside "
            "the pool. P: the share of matched stand-in seed sets scoring the gene at least this high. q: "
            "the same after correcting for how many genes were ranked. The four evidence columns are how "
            "alike the measurements are, host partners shared with your genes, motif agreement and shared "
            "location. Double-click a row to read the gene."))
        self.table.doubleClicked.connect(lambda index: self._read_row(index.row()))
        pl.addWidget(self.table, 1)
        shell.add_section("Genes like yours", page, extent=320, stretch=2)
        self.trust = QtWidgets.QTextBrowser()
        self.trust.setOpenLinks(False)
        self.trust.setHtml(self.trust_html())
        shell.link_style(self.trust)
        self.trust.setToolTip(TH.tip("The two checks: each of your genes hidden and looked for again, and "
                                     "the same check on random seed sets matched to yours."))
        shell.add_section("How far to trust the list", self.trust, extent=220, stretch=1)

    # ------------------------------------------------------------------ actions
    def add_actions(self) -> None:
        """The buttons, after the module's own."""
        self.shell.add_action("Find more genes like these", self.run,
                              tip="Rank every gene by how much it looks like the genes under Your genes, "
                                  "hide each of your genes and look for it again, and compare the whole "
                                  "ranking with matched random seed sets.")
        self.shell.add_action("Save the list…", lambda: self.export(),
                              tip="The candidates, every scored gene, the hide-a-seed check and a short "
                                  "note, written into a folder you choose.")

    # ------------------------------------------------------------------ settings read back
    def _use_curated(self) -> None:
        """Fill Your genes and the options from a curated seed set."""
        name = self.curated.currentData()
        if not name:
            return
        Q = SS.queries()
        rows = Q[(Q["set"] == name) & (Q["role"] == "seed")]
        self.module._set_mine(list(rows["gene_id"]), f"{len(rows)} seed genes of {name}")
        self.module.field.setText(", ".join(rows["gene_id"]))
        self.set_name.setText(str(name))
        if name == "host-escrt":
            self.require.setText("host-facing")
            self.host.setText("TSG101, ALIX, ALG-2, CHMP, VPS4")
            self.motifs.setText("; ".join(SS.MOTIFS.values()))
        else:
            self.require.setText("")
            self.host.setText("")
            self.motifs.setText("")
        self.shell.say(f"{len(rows)} seed genes of {name}, each with the experiment it comes from")

    def _split(self, field: QtWidgets.QLineEdit, sep: str = ",") -> list:
        """What the user typed, split and trimmed. Motifs use a semicolon: a regular expression can
        hold a comma (YP[A-Z]{1,3}L), and splitting that on commas made two broken patterns."""
        return [x.strip() for x in field.text().split(sep) if x.strip()]

    def motif_spec(self) -> dict:
        """{what the motif is called: the pattern} from the field; the named ones keep their names."""
        out = {}
        for pattern in self._split(self.motifs, ";"):
            name = next((k for k, v in SS.MOTIFS.items() if v == pattern), pattern)
            out[name] = pattern
        return out

    # ------------------------------------------------------------------ running
    def run(self) -> None:
        """Rank the candidates off the GUI thread, then show them."""
        seeds = list(getattr(self.module, "mine", []) or [])
        if not seeds:
            self.shell.say("Choose the genes you already trust under Your genes first.")
            return
        if self._busy:
            return
        self._busy = True
        name = self.set_name.text().strip() or "your genes"
        self.note.setText("Ranking the genes that look like yours… (the first run reads the "
                          "measurements, which takes a moment)")
        options = dict(require_labels=tuple(self._split(self.require)),
                       host_targets=self._host_targets(), motifs=self.motif_spec(),
                       n=int(self.how_many.currentData()), draws=int(self.draws.value()),
                       control_draws=int(self.control_draws.value()),
                       min_label_confidence=float(self.label_confidence.value()))

        def job(p):
            """Read the measurements once, then rank."""
            if self.inputs is None:
                self.inputs = SS.load_inputs(self._cluster_result(), log=p)
            return SS.rank_candidates(seeds, name, self.inputs, log=p, **options)

        def failed(error):
            self._busy = False
            self.note.setText(f"Ranking failed: {escape(str(error))}")
            return True

        self.panel._run(job, self.done, name="more genes like these", on_error=failed)

    def _host_targets(self) -> tuple:
        """The accessions of the host proteins named, with the unknown ones said out loud."""
        wanted, unknown = [], []
        for s in self._split(self.host):
            try:
                wanted.extend(SS.host_accessions([s]))
            except KeyError:
                unknown.append(s)
        if unknown:
            self.shell.say("No accession recorded for " + ", ".join(unknown) + "; left out.")
        return tuple(dict.fromkeys(wanted))

    def _cluster_result(self) -> str:
        """Where the all-information clustering was saved (the environment names it)."""
        path = os.environ.get("PARASCAPE_CLUSTER_RESULT", "")
        if path and os.path.exists(path):
            return path
        raise FileNotFoundError("the all-information clustering is not built here: set "
                                "PARASCAPE_CLUSTER_RESULT to its saved result, or build it under "
                                "Clusters of all information first")

    def done(self, result: SS.Result) -> None:
        """Keep the ranking and show it."""
        self._busy = False
        self.result = result
        self.fill()

    def fill(self) -> None:
        """Fill the table, the line above it and the trust reading."""
        r = self.result
        if r is None:
            return
        T = r.candidates
        cols = [c for c in SHOW if c in T.columns]
        self.table.setColumnCount(len(cols))
        self.table.setHorizontalHeaderLabels([c.replace("_", " ") for c in cols])
        self.table.setRowCount(len(T))
        for i in range(len(T)):
            for j, c in enumerate(cols):
                v = T.iloc[i][c]
                text = "" if v is None or (isinstance(v, float) and v != v) else (
                    f"{v:.3f}" if isinstance(v, (float, np.floating)) else str(v))
                self.table.setItem(i, j, QtWidgets.QTableWidgetItem(text))
        self.table.resizeColumnsToContents()
        # "why" is a sentence and "product" a phrase: unbounded they push the scores off the edge
        for name, most in (("product", 240), ("why", 320), ("gene_id", 130)):
            if name in cols:
                c = cols.index(name)
                self.table.setColumnWidth(c, min(self.table.columnWidth(c), most))
        self.note.setText(self.note_html())
        self.trust.setHtml(self.trust_html())
        self._make_room()

    # ------------------------------------------------------------------ reading
    def note_html(self) -> str:
        """The line above the table: whose list it is, what could be a candidate, and the warning."""
        r = self.result
        if r is None:
            return "Choose your genes, then press Find more genes like these."
        text = (f"<b>{len(r.candidates)}</b> candidates for <b>{escape(r.name)}</b> from "
                f"{len(r.seeds)} gene{'s' if len(r.seeds) != 1 else ''} you gave · "
                f"{r.pool_size:,} of {r.universe:,} genes could be candidates. "
                "Double-click a row to read the gene.")
        if len(r.seeds) < 3:
            text += (f"<br><b>With {len(r.seeds)} gene"
                     f"{'s' if len(r.seeds) != 1 else ''} this is a shortlist to test, not a finding.</b>")
        text += "<br><i>Candidates, not findings: test them before relying on them.</i>"
        return text

    def trust_html(self) -> str:
        """The two checks, and what the required labels did, in plain sentences."""
        r = self.result
        if r is None:
            return ("<p>Two checks come with every list. Each of your genes is hidden in turn and must be "
                    "found again from the others, which says whether the data know your set at all. Then "
                    "the same check is run on random gene sets drawn to match yours on how many partners "
                    "they have and on how alike they are to everything, which says what the first check "
                    "looks like when the genes mean nothing.</p>")
        html = [f"<p>{escape(r.summary())}</p>"]
        L = r.leave_one_out
        if len(L):
            rows = "".join(f"<tr><td>{escape(str(x['gene_id']))}</td><td align=right>{int(x['rank'])}</td>"
                           f"<td align=right>{int(x['of']):,}</td>"
                           f"<td align=right>{x['beats_pool']:.0%}</td></tr>" for _i, x in L.iterrows())
            html.append("<p><b>Each of your genes, hidden and looked for again</b></p>"
                        "<table cellspacing=4><tr><th align=left>gene</th><th>rank</th>"
                        "<th>of</th><th>beats</th></tr>" + rows + "</table>")
        if r.label_counts:
            html.append("<p><b>What the required labels left</b>: " + "; ".join(
                f"{escape(k)} -- {v['known']:,} recorded, {v['predicted']:,} predicted, "
                f"{v['either']:,} either" for k, v in r.label_counts.items()) +
                ". A required label removes genes from the ranking; it never raises a score.</p>")
        html.append("<p style='color:#888'>Evidence used: " + escape(", ".join(r.channels_used)) +
                    ". A kind of evidence that cannot measure a gene is left out of that gene mean "
                    "rather than counted as nothing.</p>")
        return "".join(html)

    def _make_room(self) -> None:
        """Fold the other result sections so this list gets the column."""
        for name, fold in (("The question", True), ("The answer", True), ("How far to trust it", True),
                           ("Clusters of all information", True), ("What drives this cluster", True),
                           ("Predicted labels", True), ("How far to trust the predictions", True),
                           ("Genes like yours", False), ("How far to trust the list", False)):
            section = self.shell.sections.get(name)
            if section is not None and hasattr(section, "set_folded"):
                section.set_folded(fold, by_user=False)

    def _read_row(self, row: int) -> None:
        if self.result is None or not (0 <= row < len(self.result.candidates)):
            return
        from .gene_module import open_in
        open_in(self.window, str(self.result.candidates.iloc[row]["gene_id"]))

    def export(self, folder: str = "") -> str:
        """Write the candidates, every scored gene, the check and the note; returns the folder."""
        if self.result is None:
            self.shell.say("Find more genes like these first.")
            return ""
        if not folder:
            folder = QtWidgets.QFileDialog.getExistingDirectory(self.shell, "Save the list into…")
            if not folder:
                return ""
        files = SS.write(self.result, folder)
        self.shell.say(f"Saved {len(files)} files to {os.path.basename(folder)}")
        return folder


def install(module) -> SeedSetsPanel:
    """Add More genes like these to an Infer module (settings groups and result sections)."""
    module.seed_sets = SeedSetsPanel(module)
    return module.seed_sets
