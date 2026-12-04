"""The Infer module: ask a question of the data, and get genes named with how far to trust them.

Built with the parascape-module mould (instruction 96). It lets you take a question -- "which
unlabelled genes are host-facing?" -- and see the genes the data names for it, each with the
purity of the group it came from and whether an independent control agrees, so that you can
decide what to believe and carry the candidates on to the Gene module.

The controls are the analysis panel's own "8 · Questions" tab, MOVED here (not copied): the
question list, its description, the answer table and the report, so `check_question`,
`run_question` and `save_question_pdf` run exactly as before. New here: your own genes, read
against the answer -- which of them were named, and for what.
"""
from __future__ import annotations

import os
from html import escape

import numpy as np
import pandas as pd
from PySide6 import QtCore, QtWidgets

from . import ports as PORTS
from . import theme as TH
from .recipes_panel import Setting, widget_setting
from .shell import ModuleShell, solid_dropdown

QUESTIONS_TAB = "8 · Questions"


def _muted(text: str) -> QtWidgets.QLabel:
    label = QtWidgets.QLabel(text)
    label.setObjectName("ShellMuted")
    label.setWordWrap(True)
    return label


class InferModule(QtCore.QObject):
    """The Infer module for one window."""

    def __init__(self, window):
        super().__init__(window)
        self.window = window
        self.panel = panel = window.panel
        self.mine: list = []                           # gene ids the user brought
        self.shell = shell = ModuleShell.for_module("infer")
        shell.module = self

        # ---------------------------------------------------------------- left
        q = QtWidgets.QWidget(shell)
        ql = QtWidgets.QVBoxLayout(q)
        ql.setContentsMargins(6, 2, 6, 6)
        solid_dropdown(panel.question_choice)
        # The questions are whole sentences; the box shows the start and the full question is on
        # the right. Sized by its contents it pushed the column past the window and hid buttons.
        panel.question_choice.setMinimumWidth(0)
        panel.question_choice.setSizeAdjustPolicy(
            QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        panel.question_choice.setMinimumContentsLength(28)
        panel.question_choice.view().setTextElideMode(QtCore.Qt.TextElideMode.ElideNone)
        panel.question_choice.view().setMinimumWidth(640)
        ql.addWidget(panel.question_choice)
        ql.addWidget(_muted("Each question is a question template: it names what it may use, the label "
                            "it must recover and an independent control. One is shipped because it "
                            "is refused."))
        shell.add_setting("Your question", q, subject=PORTS.QUESTION)

        uses = QtWidgets.QWidget(shell)
        self.uses_layout = QtWidgets.QVBoxLayout(uses)
        self.uses_layout.setContentsMargins(6, 2, 6, 6)
        self.uses_note = _muted("")
        #: column -> why it is held out for circularity, for the tooltip and for the tests.
        self._circular: dict = {}
        self.uses_layout.addWidget(self.uses_note)
        self.uses_boxes: dict = {}
        shell.add_setting("What the answer may use", uses)
        panel.question_choice.currentIndexChanged.connect(lambda *_: self.refresh_uses())

        how = QtWidgets.QWidget(shell)
        hl = QtWidgets.QVBoxLayout(how)
        hl.setContentsMargins(6, 2, 6, 6)
        from . import harness_answer as HA
        self.method_choice = QtWidgets.QComboBox()
        self.method_choice.addItem("Map groups (name genes in groups mostly one label)", "map")
        self.method_choice.addItem("Tested groups (the benchmark's clustering; each group says how firmly it holds)",
                                   "benchmarked")
        for key, name in HA.METHODS.items():
            self.method_choice.addItem(f"{name}, graded on held-out genes", key)
        self.method_choice.setToolTip(TH.tip(
            "How the question is answered. Map groups build the map from what the question may use and name "
            "genes in groups that are mostly one label. Tested groups do the same with the clustering the "
            "Infer benchmark chose (whitened profile, a consensus of several runs; the number of groups is "
            "chosen for each question), and every named gene carries how often the runs agree on its group. "
            "Tested groups match how a label is organised far better; Map groups name held-out genes more "
            "often and more precisely, so use Map groups to name genes. Every other method answers each "
            "yes/no form of the label, is graded on genes it never saw (a frozen test, touched once), then "
            "ranks the genes with no label; a ranking whose grade does not reach the fill bar is never "
            "written as fact."))
        solid_dropdown(self.method_choice)
        hl.addWidget(self.method_choice)
        hl.addWidget(_muted("Same question, same evidence; only the method changes."))
        shell.add_setting("How to answer", how)

        mine = QtWidgets.QWidget(shell)
        ml = QtWidgets.QVBoxLayout(mine)
        ml.setContentsMargins(6, 2, 6, 6)
        self.field = QtWidgets.QLineEdit()
        self.field.setPlaceholderText("Gene ids, separated by commas (optional), then Return")
        self.field.setToolTip(TH.tip("Genes you care about: after the answer, you are told which "
                                     "of them were named and for what."))
        self.field.returnPressed.connect(self._typed)
        ml.addWidget(self.field)
        row = QtWidgets.QHBoxLayout()
        choose = QtWidgets.QPushButton("Choose a list…")
        choose.setToolTip("A table of gene ids to read against the answer.")
        choose.clicked.connect(self._choose_list)
        use = QtWidgets.QPushButton("Use the gene list")
        use.setToolTip("The list last dropped on ParaScape (the gene list panel).")
        use.clicked.connect(self._use_gene_list)
        row.addWidget(choose)
        row.addWidget(use)
        ml.addLayout(row)
        self.mine_note = _muted("No genes of yours: the whole answer is shown.")
        ml.addWidget(self.mine_note)
        shell.add_setting("Your genes", mine, subject=PORTS.GENE_LIST)

        save = QtWidgets.QWidget(shell)
        sl = QtWidgets.QVBoxLayout(save)
        sl.setContentsMargins(6, 2, 6, 6)
        sl.addWidget(panel.question_pdf)
        export = QtWidgets.QPushButton("Save the named genes as a table…")
        export.setToolTip("The answer table as CSV: every named gene with its purity and the "
                          "control's verdict.")
        export.clicked.connect(self._export)
        sl.addWidget(export)
        methods = QtWidgets.QPushButton("Copy the methods text")
        methods.setToolTip("A methods paragraph, the numbered references and BibTeX for this "
                           "question, from the sources of the columns it may use. A source whose "
                           "publication is not recorded is flagged, never cited.")
        methods.clicked.connect(panel.copy_methods_text)
        sl.addWidget(methods)
        reopen = QtWidgets.QPushButton("Open a saved bundle…")
        reopen.setToolTip("Read a bundle saved here back: its files are checked against their hashes, "
                          "its question is selected again and its named genes shown, with the left-out "
                          "evidence restored.")
        reopen.clicked.connect(lambda: self.open_bundle())
        sl.addWidget(reopen)
        bundle = QtWidgets.QPushButton("Save everything as a bundle…")
        bundle.setToolTip("One folder for this answer: the named genes (marked inferred), the "
                          "recovery scores, the map as a vector figure, the methods text with its "
                          "references, and a manifest whose hashes show if anything was edited later.")
        bundle.clicked.connect(self.save_bundle)
        sl.addWidget(bundle)
        kept = QtWidgets.QPushButton("Export your kept claims…")
        kept.setToolTip("Every claim you kept, with its provenance, as CSV.")
        kept.clicked.connect(self._export_kept)
        sl.addWidget(kept)
        shell.add_setting("Save the answer", save, expanded=False)
        shell.add_recipes(self.recipe_settings())

        # ---------------------------------------------------------------- right
        shell.link_style(panel.question_detail)
        shell.add_section("The question", panel.question_detail, extent=200, stretch=1)
        answer = QtWidgets.QWidget(shell)
        al = QtWidgets.QVBoxLayout(answer)
        al.setContentsMargins(8, 4, 8, 8)
        self.answer_note = _muted("Answer the question to see the genes it names.")
        al.addWidget(self.answer_note)
        panel.question_table.setMinimumHeight(140)
        panel.question_table.cellDoubleClicked.connect(lambda r, _c: self._read_row(r))
        al.addWidget(panel.question_table, 1)
        shell.add_section("The answer", answer, extent=360, stretch=3)
        shell.link_style(panel.question_report)
        shell.add_section("How far to trust it", panel.question_report, extent=180, stretch=1)
        # Cluster all information (Einar 2026-11-30): its settings group and result sections.
        from .cluster_all_panel import install as install_cluster_all
        install_cluster_all(self)
        # Predict labels (Einar 2026-12-01): every kind of label for your genes, with how far to trust it.
        from .label_predict_panel import install as install_label_predict
        install_label_predict(self)
        # More genes like these (Einar 2026-12-02): a few genes you trust -> the genes that look
        # like them, with the labels you require as a filter on who may be a candidate.
        from .seed_sets_panel import install as install_seed_sets
        install_seed_sets(self)
        # Labels on the map (Einar 2026-12-04, instruction 105): the web page View panel -- map, clustering,
        # colour by any label, known / inferred / confidence, legend, edges, gene card -- computing locally.
        from .label_map_panel import install as install_label_map
        install_label_map(self)

        # What follows an answer (instruction 98, WP11, found by rendering the two side by
        # side). Infer and Predict are the two halves of one thing -- a question whose holdout
        # is already chosen, and a free-hand run -- and both hand on a claim, but only Predict
        # offered what to do with it. The offers are the same function the gene card uses, so
        # the two modules cannot come to differ about what follows a claim.
        from .next_steps import NextSteps
        self.next_steps = NextSteps(PORTS.CLAIM, shell,
                                    lead="Next, with what this answer says:")
        self.next_steps.chosen.connect(lambda key, _kind, _value: self._open(key))
        shell.add_section("What you can do with this next", self.next_steps,
                          extent=110, stretch=0)
        self.next_steps.set_subject("", available=self._reasons(), without="infer")

        shell.add_action("Answer this question", self.answer_question, primary=True,
                         tip="Answer with the chosen method: map groups name the unlabelled genes in "
                             "groups that are mostly one label (the control scored on the same groups); "
                             "any other method is graded on held-out genes, then ranks the unlabelled ones.")
        shell.add_action("Check what it may use", panel.check_question,
                         tip="Without building anything: which inputs the question may use, and "
                             "what was removed because it would restate the answer.")
        shell.add_action_widget(panel.stop_button())
        shell.add_action("Read the chosen gene", lambda: self._read_row(panel.question_table.currentRow()),
                         tip="Open the selected named gene in the Gene module.")
        shell.add_action("Put the answer on the map", self._to_map,
                         tip="Mark every named gene in the Map module.")
        shell.add_action("Keep the chosen answers", self.keep_selected,
                         tip="Add the selected named genes to your own layer of kept claims, with "
                             "the question, the purity and the control's verdict. Kept claims show "
                             "in the Gene module as kept, never as facts, and are never training "
                             "data.")
        self.cluster_all.add_actions()
        self.label_predict.add_actions()
        self.seed_sets.add_actions()
        self.label_map.add_actions()
        shell.borrow("Console and AI chat", [("Console", getattr(window, "console_dock", None)),
                                             ("AI chat", getattr(window, "chat_dock", None))],
                     folded=True)
        shell.home_requested.connect(lambda: _go_home(window))
        panel.status.connect(shell.say)
        panel.status.connect(lambda *_: self._after_answer())
        _replace_tab(panel, window)
        panel.show_question()
        self.refresh_uses()

    # ------------------------------------------------------------------ how to answer
    def method(self) -> str:
        """The chosen method key: "map" or a harness model (`harness_answer.METHODS`)."""
        return str(self.method_choice.currentData() or "map")

    def answer_question(self) -> None:
        """Answer the selected question with the chosen method (instruction 74, Infer step 3)."""
        if self.method() in ("map", "benchmarked"):
            self.panel.run_question(method=None if self.method() == "map" else self.method())
            return
        panel = self.panel
        q = panel.current_question()
        if q is None or panel.nodes is None:
            return
        template = panel._question_template(q)
        model = self.method()
        panel._start_table(panel.question_table, [])
        panel.question_report.setPlainText("")
        self._harness_result = None

        def job(p):
            """Grade the method on the question, then rank the unlabelled genes."""
            from . import harness_answer as HA
            return HA.answer(panel.nodes, template, model, log=p)

        panel._run(job, self._harness_done, name=f"answer ({model}: {template.holdout})")

    def _harness_done(self, result) -> None:
        """Show the ranked genes and, above everything, how the method was graded."""
        from . import harness_answer as HA
        self._harness_result = result
        panel = self.panel
        if result.get("refusal"):
            panel.question_report.setHtml(f"<b>no answer</b><br>{escape(result['refusal'])}")
            return
        grades, calls = result["grades"], result["calls"]
        from . import niche_rates as NR
        two_rates = None
        if len(calls):
            best = calls.sort_values("probability", ascending=False).drop_duplicates("gene_id")
            best, two_rates = NR.add_two_rates(best, panel.nodes, "answer", "probability")
            panel._fill(panel.question_table, best.head(500).round(3))
        rows = "".join(
            f"<tr><td>{escape(str(g.label))}</td><td align=right>{g.labelled:,}</td>"
            f"<td align=right>{g.frozen_auc:.2f}</td><td align=right>{g.average_precision:.2f}</td>"
            f"<td align=right>{g.share_of_yes:.0%}</td><td>{'yes' if g.may_fill else 'no'}</td></tr>"
            for g in grades.itertuples(index=False))
        fills = int(grades["may_fill"].sum()) if len(grades) else 0
        panel.question_report.setHtml(
            f"<b>{escape(HA.METHODS.get(self.method(), self.method()))}</b>, graded on genes it never saw "
            f"(0.5 is chance). {fills} of {len(grades)} answers may fill the map; the others rank genes only."
            "<table cellspacing=4><tr><th align=left>answer</th><th>labelled</th><th>held-out AUC</th>"
            "<th>average precision</th><th>share of yes</th><th>may fill</th></tr>" + rows + "</table>"
            + NR.report(two_rates))
        self.answer_note.setText(f"{calls['gene_id'].nunique() if len(calls) else 0:,} unlabelled genes ranked; "
                                 "each shows its most likely answer. Double-click a gene to read it.")

    # ------------------------------------------------------------------ recipes
    def recipe_settings(self) -> list:
        """The settings of the Infer module that a recipe keeps (instruction 98, WP11).

        THE QUESTION IS NOT ONE. Einar settled that a question is the SUBJECT of this module,
        and a question also carries its own holdout and its own control -- it is a question
        template (`parascape.question_templates`), which is a different thing from a recipe and
        was renamed so that the two words could not be confused on this screen. A recipe here
        is how the question is ANSWERED: which method, and which kinds of evidence are left out
        of what the question would otherwise allow.

        The tick boxes are rebuilt for each question, so they are read live rather than held
        from build time, and what is kept is WHAT WAS LEFT OUT rather than what was ticked:
        a recipe applied to another question then leaves out the same kinds of evidence where
        that question offers them, and says so by name where it does not.
        """
        def get_left_out():
            return sorted(name for name, box in self.uses_boxes.items() if not box.isChecked())

        def put_left_out(value):
            if not isinstance(value, list):
                raise ValueError("what to leave out of the answer is not a list")
            leave = {str(v) for v in value}
            for name, box in self.uses_boxes.items():
                if box.isEnabled():
                    box.setChecked(name not in leave)
            gone = sorted(leave - set(self.uses_boxes))
            if gone:
                return (f"this question does not offer {', '.join(gone)}, so that part of the "
                        f"recipe was left out.")
            return None

        return [widget_setting("method", self.method_choice, "how to answer"),
                Setting("evidence_left_out", get_left_out, put_left_out,
                        "evidence left out of the answer")]

    # ------------------------------------------------------------------ what the answer may use
    def refresh_uses(self) -> None:
        """One tick box per kind of evidence the question's inputs hold; the label's own kind is
        shown held out, with the reason, and cannot be ticked (instruction 74, the data step)."""
        from .question_templates import _categories, input_categories
        for box in self.uses_boxes.values():
            box.setParent(None)
            box.deleteLater()
        self.uses_boxes = {}
        self.panel.question_leave_out = ()
        q = self.panel.current_question()
        nodes = getattr(self.window, "nodes", None)
        if q is None or nodes is None:
            self.uses_note.setText("Choose a question to see what its answer may use.")
            return
        from .questions import as_template
        template = as_template(q)
        try:
            counts = input_categories(nodes, template)
            held = set(_categories(template.organism)(template.holdout)) - {"identity"}
            from .question_templates import same_category
            circular = same_category(nodes, template.holdout, template.organism)
        except Exception as error:
            self.uses_note.setText(f"Could not read the inputs: {error}")
            return
        own = ", ".join(sorted(c.replace("_", " ") for c in held)) or "none recorded"
        # The COUNT of held-out columns, not only the kinds: "place is held out" does not tell a reader
        # whether that cost them two columns or two hundred, and the answer changes how much to trust what
        # is left (instruction 73).
        self.uses_note.setText("Kinds of evidence the question's inputs hold. Untick one to leave it "
                               f"out. Held out always: the label's own kind ({own}), so the answer "
                               f"is not circular -- {len(circular)} column"
                               f"{'s' if len(circular) != 1 else ''} left out for that reason.")
        self._circular = circular
        if circular:
            listing = "\n".join(f"{column}: {reason}" for column, reason in sorted(circular.items())[:40])
            if len(circular) > 40:
                listing += f"\n... and {len(circular) - 40} more"
            self.uses_note.setToolTip("Held out because each shares the label's kind of knowledge:\n\n"
                                      + listing)
        else:
            self.uses_note.setToolTip("No column shares the label's kind of knowledge.")
        for category, n in counts.items():
            if category == "identity":
                continue
            box = QtWidgets.QCheckBox(f"{category.replace('_', ' ')} ({n} column{'s' if n != 1 else ''})")
            if category in held:
                box.setChecked(False)
                box.setEnabled(False)
                box.setToolTip(f"Held out: {category.replace('_', ' ')} is the kind of knowledge the "
                               "label itself is, so using it would predict the label from itself.")
            else:
                box.setChecked(True)
                box.setToolTip(f"Untick to build the answer without any {category.replace('_', ' ')} "
                               "column.")
                box.toggled.connect(lambda *_: self._uses_changed())
            self.uses_layout.addWidget(box)
            self.uses_boxes[category] = box

    def _uses_changed(self) -> None:
        left = tuple(c for c, b in self.uses_boxes.items() if b.isEnabled() and not b.isChecked())
        self.panel.question_leave_out = left
        self.shell.say("leaving out: " + (", ".join(c.replace("_", " ") for c in left) or "nothing"))

    # ------------------------------------------------------------------ your genes
    def _ids(self) -> np.ndarray:
        return self.window.nodes["gene_id"].astype(str).to_numpy()

    def _set_mine(self, genes: list, note: str) -> None:
        known = set(self._ids())
        self.mine = [g for g in genes if g in known]
        self.mine_note.setText(f"{len(self.mine)} genes of yours" + (f" ({note})" if note else "")
                               if self.mine else "No genes of yours: the whole answer is shown.")
        self._after_answer()
        if getattr(self, "label_predict", None) is not None:
            self.label_predict.refresh()

    def _typed(self) -> None:
        tokens = [t for t in self.field.text().replace(",", " ").split() if t]
        lower = {g.lower(): g for g in self._ids()}
        self._set_mine([lower[t.lower()] for t in tokens if t.lower() in lower], "typed")

    def load_list(self, path: str) -> None:
        """Read a file of genes to read against the answer."""
        from . import gene_drop as GD
        try:
            drop = GD.read_drop(path, known_ids=list(self._ids()))
        except Exception as error:
            self.shell.say(f"{os.path.basename(path)} could not be read: {error}")
            return
        self._set_mine(list(drop.genes), os.path.basename(path))

    def _choose_list(self) -> None:
        from . import gene_drop as GD
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self.shell, "Choose a list of genes", "",
            "Tables (" + " ".join(f"*{e}" for e in GD.READABLE) + ")")
        if path:
            self.load_list(path)

    def _use_gene_list(self) -> None:
        panel = getattr(self.window, "home", None)
        genes = panel.genes() if panel is not None else []
        if not genes:
            self.shell.say("No gene list loaded: drop a file on ParaScape or choose one.")
            return
        self._set_mine(list(genes), "the gene list")

    # ------------------------------------------------------------------ the answer
    def answer(self):
        """The named-gene table of the last answer, or None."""
        result = getattr(self.panel, "_question_result", None)
        frame = getattr(result, "inference", None)
        return frame if frame is not None and len(frame) else None

    @staticmethod
    def _gene_column(frame) -> str:
        for name in ("gene_id", "gene", "id"):
            if name in frame.columns:
                return name
        return frame.columns[0]

    def _after_answer(self) -> None:
        """Say how many genes were named, and which of yours, for what."""
        frame = self.answer()
        if frame is None:
            self.answer_note.setText("Answer the question to see the genes it names.")
            return
        column = self._gene_column(frame)
        named = frame[column].astype(str)
        agrees = int(frame["control_agrees"].fillna(False).sum()) if "control_agrees" in frame else 0
        text = (f"<b>{len(frame):,}</b> genes named; the control agrees for <b>{agrees:,}</b>. "
                "Double-click a gene to read it.")
        if self.mine:
            hits = frame[named.isin(set(self.mine))]
            label = next((c for c in ("label", "predicted", "call", "holdout_label") if c in frame), None)
            if len(hits):
                what = ", ".join(f"{escape(str(r[column]))}" + (f" ({escape(str(r[label]))})" if label else "")
                                 for _i, r in hits.head(8).iterrows())
                text += f"<br>Of your {len(self.mine)} genes, <b>{len(hits)}</b> are named: {what}."
            else:
                text += f"<br>None of your {len(self.mine)} genes is named."
        text += self._artefact_warning(frame[column].astype(str).tolist())
        self.answer_note.setTextFormat(QtCore.Qt.TextFormat.RichText)
        self.answer_note.setText(text)

    def _artefact_warning(self, genes: list) -> str:
        """A warning when the named genes rest on filled-in values more than on measurements."""
        result = getattr(self.panel, "_question_result", None)
        columns = getattr(getattr(result, "closure", None), "columns", ())
        if not columns:
            return ""
        from .diagnostics import missingness
        check = missingness(self.window.nodes, columns, genes)
        return f"<br><b>Caution:</b> {escape(check['sentence'])}" if check.get("warn") else ""

    def _row_gene(self, row: int) -> str:
        frame = self.answer()
        if frame is None or not (0 <= row < len(frame)):
            item = self.panel.question_table.item(row, 0) if row >= 0 else None
            return item.text() if item is not None else ""
        return str(frame.iloc[row][self._gene_column(frame)])

    def _read_row(self, row: int) -> None:
        gene = self._row_gene(row)
        if gene:
            from .gene_module import open_in
            open_in(self.window, gene)

    def _open(self, key: str) -> str:
        """Open another module, which is how an answer becomes the next step."""
        from .landing_install import open_module
        return open_module(self.window, key)

    def _reasons(self) -> dict:
        """Which modules this window cannot open, so a blocked offer says why."""
        from .landing_install import _reasons
        try:
            return _reasons(self.window)
        except Exception:
            return {}

    def _to_map(self) -> None:
        frame = self.answer()
        if frame is None or getattr(self.window, "map_module", None) is None:
            return
        ids = self._ids()
        wanted = set(frame[self._gene_column(frame)].astype(str))
        from .map_module import open_in
        open_in(self.window)
        self.window.map_module.module.select([int(i) for i in np.flatnonzero(np.isin(ids, list(wanted)))],
                                             "the answer")

    def keep_selected(self) -> int:
        """Keep the selected named genes as claims in the user's own layer. Returns how many."""
        from . import kept_claims as KC
        frame = self.answer()
        if frame is None:
            self.shell.say("Answer the question first.")
            return 0
        rows = sorted({i.row() for i in self.panel.question_table.selectedIndexes()})
        if not rows:
            self.shell.say("Select the answers to keep in the table first.")
            return 0
        q = self.panel.current_question() or {}
        try:
            from .questions import as_template
            trait = as_template(q).holdout
        except Exception:
            trait = str(q.get("question", "answer"))
        column = self._gene_column(frame)
        label = next((c for c in ("label", "predicted", "call", "holdout_label") if c in frame), None)
        purity = next((c for c in ("purity", "precision", "cluster_purity") if c in frame), None)
        kept = 0
        for r in rows:
            if r >= len(frame):
                continue
            row = frame.iloc[r]
            p = float(row[purity]) if purity and row[purity] == row[purity] else float("nan")
            KC.keep(KC.KeptClaim(
                gene=str(row[column]), trait=str(trait), value=str(row[label]) if label else "named",
                probability=p, uncertainty=("the control agrees" if bool(row.get("control_agrees"))
                                            else "the control does not corroborate"),
                method=f"infer:{trait}", method_version=str(q.get("id", q.get("question", ""))[:60]),
                question=str(q.get("question", "")), accepted_score=p))
            kept += 1
        self.shell.say(f"Kept {kept} claims in your own layer.")
        return kept

    def _export_kept(self) -> None:
        from . import kept_claims as KC
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self.shell, "Export your kept claims",
                                                        "kept_claims.csv", "CSV (*.csv)")
        if path:
            self.shell.say(f"Exported {KC.export(path)} kept claims")

    def open_bundle(self, folder: str = "") -> dict:
        """Read an Infer bundle back (64.39): verify it, select its question, show its named genes."""
        from . import export_bundle
        if not folder:
            folder = export_bundle.ask_folder(self.shell)
            if not folder:
                return {}
        try:
            manifest = export_bundle.load(folder)
        except (OSError, ValueError) as error:
            self.shell.say(f"bundle refused: {error}")
            return {}
        query = manifest.get("query", {})
        texts = [str(q.get("question", "")) for q in getattr(self.panel, "_questions", [])]
        if query.get("question") in texts:
            self.panel.question_choice.setCurrentIndex(texts.index(query["question"]))
        left = tuple(query.get("leave_out_categories") or ())
        for category, box in self.uses_boxes.items():
            if box.isEnabled():
                box.setChecked(category not in left)
        self.panel.question_leave_out = left
        named = os.path.join(folder, "named_genes.csv")
        if os.path.exists(named):
            frame = pd.read_csv(named)
            self.answer_note.setText(f"From the bundle of {escape(str(manifest.get('written_at', '')))}: "
                                     f"<b>{len(frame):,}</b> genes named (the saved answer, not a re-run).")
            self.loaded_bundle = frame
        self.shell.say(f"bundle opened: {folder}")
        return manifest

    def save_bundle(self, folder: str = "") -> str:
        """Write the current answer as an export bundle (`export_bundle`); returns the folder."""
        result = getattr(self.panel, "_question_result", None)
        if result is None or getattr(result, "inference", None) is None:
            self.shell.say("answer a question first; the bundle holds its answer")
            return ""
        if not folder:
            folder = QtWidgets.QFileDialog.getExistingDirectory(self.shell, "Folder for the bundle")
            if not folder:
                return ""
        from . import export_bundle
        template = result.template
        tables, kinds = {"named genes": result.inference}, {"named genes": "inferred"}
        if len(getattr(result, "per_cluster", [])):
            tables["clusters"], kinds["clusters"] = result.per_cluster, "inferred"
        if len(getattr(result, "recovery", [])):
            tables["recovery of the held-out label"], kinds["recovery of the held-out label"] = \
                result.recovery, "measured"
        figures = {}
        view = getattr(getattr(getattr(self.window, "map_module", None), "module", None), "view", None)
        if view is not None and view.width() > 10:
            figures["map"] = view
        export_bundle.write(folder, organism=self.panel.organism,
                            query={"question": template.question, "holdout": template.holdout,
                                   "control": template.validation_holdout,
                                   "confidence": template.min_precision,
                                   "leave_out_categories": list(self.panel.question_leave_out)},
                            tables=tables, kinds=kinds, columns=result.closure.columns,
                            figures=figures, nodes=self.window.nodes,
                            strategy="map neighbourhoods and clusters",
                            settings={"confidence": template.min_precision},
                            n_genes=len(self.window.nodes), held_out=template.holdout)
        self.shell.say(f"bundle written: {folder}")
        return folder

    def _export(self) -> None:
        frame = self.answer()
        if frame is None:
            self.shell.say("Answer the question first.")
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self.shell, "Save the named genes",
                                                        "named_genes.csv", "CSV (*.csv)")
        if path:
            frame.to_csv(path, index=False)
            self.shell.say(f"Saved {len(frame)} genes to {os.path.basename(path)}")


def _replace_tab(panel, window) -> None:
    tabs = panel.findChild(QtWidgets.QTabWidget)
    if tabs is None:
        return
    for i in range(tabs.count()):
        if tabs.tabText(i) == QUESTIONS_TAB:
            page = QtWidgets.QWidget()
            v = QtWidgets.QVBoxLayout(page)
            note = QtWidgets.QLabel("Asking a question and reading its answer is now the Infer "
                                    "module.")
            note.setWordWrap(True)
            go = QtWidgets.QPushButton("Open the Infer module")
            go.setProperty("primary", True)
            go.setToolTip("Open the Infer module: choose a question, check what it may use, answer "
                          "it, and read the genes it names.")
            go.clicked.connect(lambda: open_in(window))
            v.addWidget(note)
            v.addWidget(go, 0, QtCore.Qt.AlignmentFlag.AlignLeft)
            v.addStretch(1)
            scroll = tabs.widget(i)
            if isinstance(scroll, QtWidgets.QScrollArea):
                scroll.setWidget(page)
            return


def build(window) -> ModuleShell | None:
    """The Infer module for `window`; None without the analysis panel."""
    panel = getattr(window, "panel", None)
    if panel is None or not hasattr(panel, "question_choice"):
        return None
    return InferModule(window).shell


def open_in(window, genes: str = "") -> str:
    """Show the Infer module over the window, with `genes` filled in as your genes.

    :param window: the main window.
    :param genes: one gene or several separated by commas -- the genes selected where the
        module was opened from (Einar 2026-11-24: "if I have a gene selected then press
        predict from links, the selected gene should auto be filled in"). Empty keeps
        whatever the module already held.
    """
    from .landing_install import enter_landing
    landing = getattr(window, "landing", None)
    shell = getattr(window, "infer_module", None)
    if landing is None or shell is None:
        return "the Infer module is not available in this window"
    landing.show_module(shell)
    enter_landing(window)
    if genes:
        module = shell.module
        module.field.setText(", ".join(g.strip() for g in str(genes).split(",") if g.strip()))
        module._typed()
    return "Infer"


def _go_home(window) -> None:
    from .landing_install import go_home
    go_home(window)
