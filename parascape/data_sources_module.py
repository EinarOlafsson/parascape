"""The Add data module: search the public repositories, see what is missing, queue it.

The subject of this module is a dataset, not a gene. Einar agreed that on 2026-12-20, when he
asked for the search mechanism to live in ParaScape rather than in a script: "that should all be
done by a module in ParaScape, so that we do not just have some random script doing it that we
might lose."

So the sentence the mould asks for reads, for this one module, about datasets:

    This module lets you take an organism and see which public datasets ParaScape does not hold
    and which of them it can turn into per-gene columns, so that you can put them in the download
    queue and let the corpus grow.

Everything that decides anything is in :mod:`parascape.data_sources`, which has no Qt in it and is
tested on its own. This file draws it and nothing more.
"""
from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets

from . import data_sources as DS
from . import download_queue as DQ
from . import theme as TH

#: Running searches, held until they finish. An unparented QThread that nothing holds is collected
#: while it runs, which takes the interpreter with it.
_RUNNING = set()


class SearchWorker(QtCore.QObject):
    """Asks the repositories on a thread, so that the window keeps drawing.

    :param org: the organism to search for.
    :param repositories: repository keys to ask.
    """

    progress = QtCore.Signal(str, int, str)
    done = QtCore.Signal(object, object)
    failed = QtCore.Signal(str)

    def __init__(self, org, repositories):
        super().__init__()
        self._org = org
        self._repositories = repositories

    @QtCore.Slot()
    def run(self) -> None:
        """Search, then hand back the candidates and the ones ParaScape does not hold."""
        try:
            found = DS.search(self._org, self._repositories,
                              on_progress=lambda n, c, e: self.progress.emit(n, c, e))
            missing = DS.not_held(found, DS.known_accessions())
            self.done.emit(found, missing)
        except Exception as e:                                        # noqa: BLE001
            self.failed.emit(str(e)[:300])


class PlanWorker(QtCore.QObject):
    """Asks every queued study which runs it has, and hands them to the download service.

    This is the step between the queue and the downloader: the queue holds studies, the downloader
    works from runs. It runs on a thread because every study is one question to a public endpoint.

    :param queue_path: the queue file, or empty for the real one.
    :param automation: the download service folder, or empty for the real one.
    :param apply: False to say what would be planned without writing anything.
    """

    progress = QtCore.Signal(str, int)
    done = QtCore.Signal(object)
    failed = QtCore.Signal(str)

    def __init__(self, queue_path: str = "", automation: str = "", apply: bool = True):
        super().__init__()
        self._queue_path = queue_path
        self._automation = automation
        self._automation = automation
        self._apply = apply

    @QtCore.Slot()
    def run(self) -> None:
        """Expand the queue into runs, then hand back what happened."""
        try:
            self.done.emit(DQ.run(self._queue_path, self._automation, apply=self._apply,
                                  on_progress=lambda a, n: self.progress.emit(a, n)))
        except Exception as e:                                        # noqa: BLE001
            self.failed.emit(str(e)[:300])


class DataSourcesWindow(QtWidgets.QDialog):
    """Search the public repositories for data ParaScape does not hold, and queue what it can take.

    :param parent: the window this opens from.
    :param queue_path: where the download queue is written. Empty means the real queue; the tests
        pass a scratch file so that running them never touches real work.
    :param automation: the download service folder the queued studies are handed to. Empty means
        the real one; the tests pass a scratch folder for the same reason.
    """

    def __init__(self, parent=None, queue_path: str = "", automation: str = ""):
        super().__init__(parent)
        self.setObjectName("DataSourcesWindow")
        self.setWindowTitle("Add data")
        self.resize(1180, 760)
        self._queue_path = queue_path
        self._found: list = []
        self._missing: list = []
        pal = TH.palette_for("dark")
        self.setStyleSheet(
            f"QDialog#DataSourcesWindow {{ background-color: {pal['bg']}; color: {pal['fg']}; }}"
            f"QDialog#DataSourcesWindow QPushButton {{ color: {pal['fg']}; background: transparent;"
            f" border: 1px solid {pal['border']}; border-radius: 12px; padding: 4px 14px; }}"
            f"QDialog#DataSourcesWindow QPushButton:default {{ border-color: {pal['accent']};"
            f" color: {pal['accent']}; }}"
            f"QDialog#DataSourcesWindow QGroupBox {{ border: none; color: {pal['accent']};"
            " font-weight: 600; margin-top: 10px; }"
            f"QDialog#DataSourcesWindow QTableWidget {{ background: transparent; color: {pal['fg']};"
            f" gridline-color: {pal['border']}; }}"
            f"QDialog#DataSourcesWindow QHeaderView::section {{ background: transparent;"
            f" color: {pal['fg']}; border: none; border-bottom: 1px solid {pal['border']}; }}")

        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(14, 12, 14, 12)
        outer.addLayout(self._masthead())
        body = QtWidgets.QHBoxLayout()
        body.setSpacing(16)
        body.addWidget(self._settings(), 0)
        body.addWidget(self._results(), 1)
        outer.addLayout(body, 1)
        self._show_queue()

    # ------------------------------------------------------------------------------- the parts
    def _masthead(self) -> QtWidgets.QHBoxLayout:
        """The name of the module, what it is, and what to do with it."""
        row = QtWidgets.QHBoxLayout()
        col = QtWidgets.QVBoxLayout()
        title = QtWidgets.QLabel("Add data")
        f = title.font()
        f.setPointSizeF(f.pointSizeF() + 5)
        f.setBold(True)
        title.setFont(f)
        what = QtWidgets.QLabel("every public dataset for an organism, and which of them "
                                "ParaScape does not hold")
        what.setStyleSheet("color: rgba(255,255,255,0.65);")
        do = QtWidgets.QLabel("Search, read what is missing, and put what can be prepared into "
                              "the download queue.")
        do.setStyleSheet("color: rgba(255,255,255,0.65);")
        for w in (title, what, do):
            col.addWidget(w)
        row.addLayout(col)
        row.addStretch(1)
        close = QtWidgets.QToolButton()
        close.setText("×")
        close.setAutoRaise(True)
        close.setToolTip("Close (Escape)")
        close.clicked.connect(self.close)
        row.addWidget(close, 0, QtCore.Qt.AlignmentFlag.AlignTop)
        return row

    def _settings(self) -> QtWidgets.QWidget:
        """The left column: which organism, which repositories, and the button that searches."""
        box = QtWidgets.QWidget()
        box.setFixedWidth(330)
        col = QtWidgets.QVBoxLayout(box)
        col.setContentsMargins(0, 8, 0, 0)

        col.addWidget(self._heading("Which organism"))
        self.organisms = QtWidgets.QButtonGroup(self)
        for i, o in enumerate(DS.ORGANISMS):
            b = QtWidgets.QRadioButton(o.name)
            b.setToolTip(f"Search every chosen repository for {o.name}.")
            b.setProperty("organism", o.key)
            b.setChecked(i == 0)
            self.organisms.addButton(b)
            col.addWidget(b)

        col.addWidget(self._heading("Where to look"))
        self.repositories = {}
        self.sign_in_buttons = {}
        self._repository_column = QtWidgets.QVBoxLayout()
        self._repository_column.setContentsMargins(0, 0, 0, 0)
        col.addLayout(self._repository_column)
        self.add_repository_button = QtWidgets.QPushButton("Add a repository of your own…")
        self.add_repository_button.setToolTip(
            "Search a repository ParaScape does not know, by giving its search address and which "
            "fields of the answer hold the identifier and the title.")
        self.add_repository_button.clicked.connect(self.add_repository)
        col.addWidget(self.add_repository_button)
        self.fill_repositories()

        self.search_button = QtWidgets.QPushButton("Search the repositories")
        self.search_button.setDefault(True)
        self.search_button.setToolTip("Ask every ticked repository what it holds for this "
                                      "organism. Nothing is downloaded.")
        self.search_button.clicked.connect(self.start_search)
        col.addSpacing(10)
        col.addWidget(self.search_button)

        self.progress = QtWidgets.QLabel("")
        self.progress.setWordWrap(True)
        self.progress.setStyleSheet("color: rgba(255,255,255,0.65);")
        col.addWidget(self.progress)
        col.addStretch(1)

        self.queue_line = QtWidgets.QLabel("")
        self.queue_line.setWordWrap(True)
        self.queue_line.setToolTip("What is waiting in the download queue now.")
        col.addWidget(self.queue_line)
        self.plan_button = QtWidgets.QPushButton("Start the downloads for what is queued")
        self.plan_button.setToolTip("Ask each queued study which sequencing runs it has and hand "
                                    "them to the download service, which fetches them. A study "
                                    "whose data are files rather than reads waits for the "
                                    "preparation that fetches files.")
        self.plan_button.clicked.connect(self.plan_downloads)
        col.addWidget(self.plan_button)
        return box

    def _results(self) -> QtWidgets.QWidget:
        """The right column: what is missing by kind of measurement, then every dataset."""
        box = QtWidgets.QWidget()
        col = QtWidgets.QVBoxLayout(box)
        col.setContentsMargins(0, 8, 0, 0)

        col.addWidget(self._heading("What is missing, by kind of measurement"))
        self.summary = QtWidgets.QTableWidget(0, 3)
        self.summary.setHorizontalHeaderLabels(["Kind", "Datasets", "Can ParaScape take it"])
        self.summary.horizontalHeader().setStretchLastSection(True)
        self.summary.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.summary.setToolTip("Every kind of measurement the search found that ParaScape does "
                                "not hold, and whether a preparation exists for it.")
        self._dress_table(self.summary)
        self.summary.setMaximumHeight(210)
        col.addWidget(self.summary)

        col.addWidget(self._heading("The datasets"))
        self.table = QtWidgets.QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(
            ["", "Accession", "Repository", "Kind", "Date", "Title"])
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self._dress_table(self.table)
        self.table.setToolTip("Every dataset ParaScape does not hold. Tick the ones to download.")
        col.addWidget(self.table, 1)

        row = QtWidgets.QHBoxLayout()
        self.add_button = QtWidgets.QPushButton("Add the ticked datasets to the download queue")
        self.add_button.setToolTip("Write a line into the download queue for each ticked dataset. "
                                   "The download services pick them up; nothing downloads here.")
        self.add_button.clicked.connect(self.add_to_queue)
        self.add_button.setEnabled(False)
        row.addWidget(self.add_button)
        self.tick_all = QtWidgets.QPushButton("Tick every dataset that can be prepared")
        self.tick_all.setToolTip("Tick every dataset a preparation exists for, and untick the "
                                 "rest.")
        self.tick_all.clicked.connect(self.tick_preparable)
        self.tick_all.setEnabled(False)
        row.addWidget(self.tick_all)
        row.addStretch(1)
        col.addLayout(row)

        self.said = QtWidgets.QLabel("")
        self.said.setWordWrap(True)
        col.addWidget(self.said)
        return box

    def _dress_table(self, table: QtWidgets.QTableWidget) -> None:
        """Make a table read on the dark background: no row numbers, a legible header.

        The stylesheet alone leaves the header text in the style own colour, which is near black
        on this background, so the header palette is set as well.
        """
        pal = TH.palette_for("dark")
        table.verticalHeader().setVisible(False)
        table.setShowGrid(False)
        table.setAlternatingRowColors(False)
        head = table.horizontalHeader()
        head.setHighlightSections(False)
        head.setStyleSheet(
            f"QHeaderView::section {{ background-color: {pal['surface']}; color: {pal['fg']};"
            f" border: none; border-bottom: 1px solid {pal['border']}; padding: 3px 6px;"
            " font-weight: 600; }")
        p = head.palette()
        for group in (QtGui.QPalette.ColorGroup.Active, QtGui.QPalette.ColorGroup.Inactive,
                      QtGui.QPalette.ColorGroup.Disabled):
            p.setColor(group, QtGui.QPalette.ColorRole.ButtonText, QtGui.QColor(pal["fg"]))
            p.setColor(group, QtGui.QPalette.ColorRole.WindowText, QtGui.QColor(pal["fg"]))
            p.setColor(group, QtGui.QPalette.ColorRole.Text, QtGui.QColor(pal["fg"]))
        head.setPalette(p)

    def fill_repositories(self) -> None:
        """Draw one row per repository: a tick box, and a sign-in button where one is needed."""
        while self._repository_column.count():
            item = self._repository_column.takeAt(0)
            w = item.widget()
            if w is not None:
                w.setParent(None)
            elif item.layout() is not None:
                while item.layout().count():
                    sub = item.layout().takeAt(0).widget()
                    if sub is not None:
                        sub.setParent(None)
        was = {k: b.isChecked() for k, b in self.repositories.items()}
        self.repositories, self.sign_in_buttons = {}, {}
        for r in DS.all_repositories():
            row = QtWidgets.QHBoxLayout()
            b = QtWidgets.QCheckBox(r.name)
            b.setChecked(was.get(r.key, not r.needs_sign_in))
            b.setToolTip(r.note[0].upper() + r.note[1:] + ".")
            self.repositories[r.key] = b
            row.addWidget(b)
            row.addStretch(1)
            if r.needs_sign_in:
                s_in = QtWidgets.QPushButton("")
                s_in.setToolTip(r.sign_in_hint
                                or "This repository answers only when you are signed in.")
                s_in.clicked.connect(lambda _=False, key=r.key: self.sign_in(key))
                self.sign_in_buttons[r.key] = s_in
                row.addWidget(s_in)
            self._repository_column.addLayout(row)
        self._show_sign_ins()

    def _show_sign_ins(self) -> None:
        """Say, on each sign-in button, whether a sign-in is held. Never shows the value."""
        for key, b in self.sign_in_buttons.items():
            b.setText("Signed in" if DS.signed_in(key) else "Sign in…")

    @QtCore.Slot()
    def sign_in(self, key: str) -> None:
        """Ask for the sign-in of one repository and keep it in the system keyring."""
        r = DS.repository(key)
        box = SignInDialog(r, self)
        if box.exec() != QtWidgets.QDialog.DialogCode.Accepted:
            return
        if box.forget_it:
            DS.forget_sign_in(key)
            self.said.setText(f"The sign-in for {r.name} was removed.")
        else:
            kept = DS.sign_in(key, box.secret(), remember=box.remember.isChecked())
            self.said.setText(f"Signed in to {r.name}." if kept else
                              f"Signed in to {r.name} for this session only: this computer has "
                              "no keyring, and a sign-in belongs in the keyring or nowhere.")
            self.repositories[key].setChecked(True)
        self._show_sign_ins()

    @QtCore.Slot()
    def add_repository(self) -> None:
        """Add a repository of your own, by its search address."""
        box = CustomRepositoryDialog(self)
        if box.exec() != QtWidgets.QDialog.DialogCode.Accepted:
            return
        try:
            r = DS.add_custom_repository(**box.values())
        except ValueError as e:
            self.said.setText(str(e))
            return
        self.fill_repositories()
        self.repositories[r.key].setChecked(True)
        self.said.setText(f"{r.name} was added. Tick it and search.")

    def _heading(self, text: str) -> QtWidgets.QLabel:
        """A section heading in the theme colour, as the shell draws them."""
        lab = QtWidgets.QLabel(text)
        f = lab.font()
        f.setBold(True)
        lab.setFont(f)
        lab.setStyleSheet(f"color: {TH.palette_for('dark')['accent']}; margin-top: 10px;")
        return lab

    # ------------------------------------------------------------------------------ the actions
    def chosen_organism(self):
        """The organism the radio buttons have selected."""
        for b in self.organisms.buttons():
            if b.isChecked():
                return DS.organism(b.property("organism"))
        return DS.ORGANISMS[0]

    def chosen_repositories(self) -> tuple:
        """The repository keys that are ticked."""
        return tuple(k for k, b in self.repositories.items() if b.isChecked())

    @QtCore.Slot()
    def start_search(self) -> None:
        """Ask the ticked repositories, on a thread, and fill the tables when they answer."""
        if not self.chosen_repositories():
            self.progress.setText("Tick at least one repository.")
            return
        self.search_button.setEnabled(False)
        self.progress.setText("Asking the repositories…")
        thread = QtCore.QThread()
        worker = SearchWorker(self.chosen_organism(), self.chosen_repositories())
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.progress.connect(self._searched_one)
        worker.done.connect(self._searched)
        worker.failed.connect(lambda m: self.progress.setText(f"The search failed: {m}"))
        for signal in (worker.done, worker.failed):
            signal.connect(thread.quit)
        thread.finished.connect(lambda: _RUNNING.discard((thread, worker)))
        thread.finished.connect(lambda: self.search_button.setEnabled(True))
        _RUNNING.add((thread, worker))
        thread.start()

    @QtCore.Slot(str, int, str)
    def _searched_one(self, name: str, count: int, error: str) -> None:
        """Say what one repository answered, as the search goes."""
        said = f"{name}: {count}" if not error else f"{name}: no answer ({error})"
        self.progress.setText((self.progress.text() + "\n" + said).strip())

    @QtCore.Slot(object, object)
    def _searched(self, found, missing) -> None:
        """Fill the tables from a finished search."""
        self._found, self._missing = list(found), list(missing)
        self.progress.setText(self.progress.text()
                              + f"\n{len(self._found)} found, {len(self._missing)} not held.")
        self.fill(self._missing)

    def fill(self, missing) -> None:
        """Draw the summary and the dataset table for a set of candidates.

        :param missing: the candidates ParaScape does not hold.
        """
        rows = DS.summarise(missing)
        self.summary.setRowCount(len(rows))
        for i, (kind, n, pipeline, reason) in enumerate(rows):
            self.summary.setItem(i, 0, QtWidgets.QTableWidgetItem(kind))
            self.summary.setItem(i, 1, QtWidgets.QTableWidgetItem(str(n)))
            said = f"yes, by the {pipeline} preparation" if pipeline else f"not yet: {reason}"
            self.summary.setItem(i, 2, QtWidgets.QTableWidgetItem(said))
        self.summary.resizeColumnsToContents()

        self.table.setRowCount(len(missing))
        for i, c in enumerate(missing):
            pipeline, reason = DS.integrable(c)
            tick = QtWidgets.QTableWidgetItem()
            tick.setFlags(QtCore.Qt.ItemFlag.ItemIsUserCheckable
                          | QtCore.Qt.ItemFlag.ItemIsEnabled)
            tick.setCheckState(QtCore.Qt.CheckState.Unchecked)
            tick.setData(QtCore.Qt.ItemDataRole.UserRole, i)
            tick.setToolTip(reason or f"Prepared by the {pipeline} pipeline.")
            self.table.setItem(i, 0, tick)
            for col, text in enumerate([c.accession, c.repository, DS.measurement(c) or "unknown",
                                        c.date, c.title], start=1):
                item = QtWidgets.QTableWidgetItem(str(text))
                if not pipeline:
                    item.setForeground(QtGui.QBrush(QtGui.QColor(255, 255, 255, 110)))
                self.table.setItem(i, col, item)
        self.table.resizeColumnsToContents()
        self.add_button.setEnabled(bool(missing))
        self.tick_all.setEnabled(bool(missing))

    @QtCore.Slot()
    def tick_preparable(self) -> None:
        """Tick every dataset a preparation exists for, and untick the rest."""
        for i, c in enumerate(self._missing):
            pipeline, _ = DS.integrable(c)
            item = self.table.item(i, 0)
            if item is not None:
                item.setCheckState(QtCore.Qt.CheckState.Checked if pipeline
                                   else QtCore.Qt.CheckState.Unchecked)

    def ticked(self) -> list:
        """The candidates whose box is ticked."""
        out = []
        for i, c in enumerate(self._missing):
            item = self.table.item(i, 0)
            if item is not None and item.checkState() == QtCore.Qt.CheckState.Checked:
                out.append(c)
        return out

    @QtCore.Slot()
    def add_to_queue(self) -> None:
        """Write the ticked datasets into the download queue."""
        picked = self.ticked()
        if not picked:
            self.said.setText("Nothing is ticked.")
            return
        out = DS.queue_add(picked, self.chosen_organism(), path=self._queue_path)
        self.said.setText(out.line)
        self._show_queue()

    @QtCore.Slot()
    def plan_downloads(self) -> None:
        """Hand the queued studies to the download service, on a thread."""
        waiting = DQ.pending(self._queue_path)
        if not waiting:
            self.said.setText("Nothing in the queue is waiting to be handed over.")
            return
        self.plan_button.setEnabled(False)
        self.said.setText(f"Asking {len(waiting)} studies which runs they have…")
        thread = QtCore.QThread()
        worker = PlanWorker(self._queue_path, self._automation)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.progress.connect(self._planned_one)
        worker.done.connect(self._planned)
        worker.failed.connect(self._plan_failed)
        worker.done.connect(thread.quit)
        worker.failed.connect(thread.quit)
        thread.finished.connect(lambda: _RUNNING.discard((thread, worker)))
        _RUNNING.add((thread, worker))
        thread.start()

    @QtCore.Slot(str, int)
    def _planned_one(self, accession: str, runs: int) -> None:
        """Say where the hand-over has got to."""
        self.said.setText(f"{accession}: {runs} runs")

    @QtCore.Slot(object)
    def _planned(self, out) -> None:
        """Say what was handed to the download service."""
        self.plan_button.setEnabled(True)
        added = (out.get("appended") or {}).get("added", 0)
        self.said.setText(f"{out['expansion'].line} {added} runs handed to the download service.")
        self._show_queue()

    @QtCore.Slot(str)
    def _plan_failed(self, message: str) -> None:
        """Say that the hand-over could not be done, and why."""
        self.plan_button.setEnabled(True)
        self.said.setText("The download service could not be given the runs: " + message)
        self._show_queue()

    def _show_queue(self) -> None:
        """Say what is waiting in the download queue."""
        counts = DS.queue_counts(self._queue_path)
        waiting = len(DQ.pending(self._queue_path))
        self.plan_button.setEnabled(bool(waiting))
        if not counts["total"]:
            self.queue_line.setText("The download queue is empty.")
            return
        by = ", ".join(f"{n} {k}" for k, n in sorted(counts["pipeline"].items(),
                                                     key=lambda x: -x[1]))
        self.queue_line.setText(f"In the download queue: {counts['total']} datasets ({by}); "
                                f"{waiting} waiting to be handed to the download service.")


class SignInDialog(QtWidgets.QDialog):
    """Asks for the sign-in of one repository.

    What is typed here goes to the system keyring and nowhere else: it is never written to a file
    of ours, never put in a message, and never shown again once it is kept. The field is a
    password field for the same reason.

    :param repo: the repository to sign in to.
    :param parent: the window this opens from.
    """

    def __init__(self, repo, parent=None):
        super().__init__(parent)
        self.setObjectName("DataSourceSignIn")
        self.setWindowTitle(f"{repo.name}: sign in")
        self.forget_it = False
        col = QtWidgets.QVBoxLayout(self)
        hint = QtWidgets.QLabel(repo.sign_in_hint
                                or f"{repo.name} answers only when you are signed in.")
        hint.setWordWrap(True)
        hint.setMaximumWidth(460)
        col.addWidget(hint)
        self.field = QtWidgets.QLineEdit()
        self.field.setObjectName("DataSourceSecret")
        self.field.setEchoMode(QtWidgets.QLineEdit.EchoMode.Password)
        self.field.setPlaceholderText("Paste it here")
        self.field.setToolTip("Kept in the system keyring. It is never written to a file or "
                              "shown again.")
        col.addWidget(self.field)
        self.remember = QtWidgets.QCheckBox("Remember on this computer (system keyring)")
        self.remember.setChecked(True)
        self.remember.setToolTip("Without this it lasts until ParaScape closes.")
        col.addWidget(self.remember)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.StandardButton.Ok
            | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        if DS.signed_in(repo.key):
            drop = buttons.addButton("Remove the sign-in",
                                     QtWidgets.QDialogButtonBox.ButtonRole.DestructiveRole)
            drop.setToolTip("Forget it, here and in the keyring.")
            drop.clicked.connect(self._forget)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        col.addWidget(buttons)

    def _forget(self) -> None:
        """Leave with the sign-in marked for removal."""
        self.forget_it = True
        self.accept()

    def secret(self) -> str:
        """What was typed. Read once, by the window, and handed straight to the keyring."""
        return self.field.text().strip()


class CustomRepositoryDialog(QtWidgets.QDialog):
    """Describes a repository ParaScape does not know, so that it can be searched like the rest.

    What it needs is the search address with ``{term}`` where the organism name goes, and the names
    of the fields in the answer. That is enough for any service that answers JSON, which is what
    the archives do.
    """

    #: The fields, as ``(attribute, label, placeholder, tooltip)``.
    FIELDS = (
        ("key", "Short name", "my_archive", "A short name, unique on this computer."),
        ("name", "What it is called", "My archive", "Shown beside its tick box."),
        ("url", "Search address", "https://example.org/api/search?q={term}",
         "The address that searches it. Put {term} where the organism name goes."),
        ("rows", "Where the records are", "records",
         "The path to the list of records inside the answer, with a dot between the steps. "
         "Leave empty when the answer is the list itself."),
        ("accession_field", "Identifier field", "accession",
         "Which field of a record holds the identifier to download by."),
        ("title_field", "Title field", "title", "Which field holds the title."),
        ("type_field", "Kind field", "type",
         "Which field says what kind of measurement it is. ParaScape reads the title instead "
         "when this is empty."),
        ("date_field", "Date field", "date", "Which field holds the release date."),
        ("note", "What it adds", "", "One line saying what asking it adds that the others do not."),
    )

    #: How a sign-in can be carried, in plain words.
    AUTHS = (("", "it is open, no sign-in"),
             ("cookie:Authorization", "a cookie named Authorization"),
             ("bearer", "a token"),
             ("basic", "a user name and password"))

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("DataSourceCustomRepository")
        self.setWindowTitle("Add a repository")
        form = QtWidgets.QFormLayout(self)
        self.fields = {}
        for attr, label, placeholder, tip in self.FIELDS:
            edit = QtWidgets.QLineEdit()
            edit.setPlaceholderText(placeholder)
            edit.setToolTip(tip)
            edit.setMinimumWidth(360)
            self.fields[attr] = edit
            form.addRow(label, edit)
        self.auth = QtWidgets.QComboBox()
        self.auth.setToolTip("How this repository knows who you are, when it needs to.")
        for value, said in self.AUTHS:
            self.auth.addItem(said, value)
        form.addRow("Signing in", self.auth)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.StandardButton.Ok
            | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addRow(buttons)

    def values(self) -> dict:
        """What was typed, ready for :func:`parascape.data_sources.add_custom_repository`."""
        out = {attr: self.fields[attr].text().strip() for attr, _, _, _ in self.FIELDS}
        out["auth"] = self.auth.currentData()
        return out
