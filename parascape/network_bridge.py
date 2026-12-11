"""The Python side of the app network page: local compute and saved analyses over QWebChannel (instruction 130).

The page (the website template, `parascape.network_page`) finds this object as ``bridge`` when it runs inside
the app and calls it from its View panel ("Compute on this computer"). Every value crosses as a JSON string.

  info()                      what can be computed here: methods, settings and their defaults, the studies of
                              the local inputs, the analyses folder; ``available`` False with the reason when
                              this organism has no local inputs
  compute(request) -> {job}   starts `live_compute.compute` in a worker thread on the request
                              (`saved_analyses.build_spec`); ``progress(job, text)`` as it goes, then
                              ``finished(job, analysis)`` or ``failed(job, message)``
  cancel(job)                 stops a run between its steps
  save(id, name), saveAs(id, name)   write a computed or opened analysis (saveAs asks where, :meth:`ask_path`)
  list(), openPath(path), openFile()  the saved analyses of this organism; open one
  showFolder()                opens the analyses folder in the file manager

Nothing here computes or converts anything itself: compute is `live_compute`, the translation and the files
are `saved_analyses`.
"""
from __future__ import annotations

import json
import os
import threading
import time
import uuid

from PySide6 import QtCore, QtGui, QtWidgets

from . import live_compute as LC
from . import saved_analyses as SA

#: QSettings key of the folder analyses are saved in
FOLDER_KEY = "network_app/analyses_folder"


def _settings() -> QtCore.QSettings:
    return QtCore.QSettings("parascape", "parascape")


def analyses_folder() -> str:
    """The folder analyses are saved in: the one last chosen, else `saved_analyses.default_folder`."""
    value = _settings().value(FOLDER_KEY, "") or ""
    return str(value) or SA.default_folder()


def with_suffix(path: str) -> str:
    """`path` ending in the analysis suffix, with a partly typed suffix ("x.parascape", "x.parascape.json")
    completed rather than doubled."""
    for part in (".parascape.json", ".parascape"):
        if path.endswith(part):
            return path[: -len(part)] + SA.SUFFIX
    return path if path.endswith(SA.SUFFIX) else path + SA.SUFFIX


class _Relay(QtCore.QObject):
    """Carries messages from the worker thread to the bridge in the GUI thread (queued)."""
    message = QtCore.Signal(str, str, str)               # kind, job, payload


class NetworkBridge(QtCore.QObject):
    """The object the page calls as ``bridge``. One per organism view."""

    progress = QtCore.Signal(str, str)
    finished = QtCore.Signal(str, str)
    failed = QtCore.Signal(str, str)

    def __init__(self, page, live_dir: str | None, parent=None, dialog_parent=None):
        """`page`: the `network_page.Page` shown; `live_dir`: its live-compute inputs, or None."""
        super().__init__(parent)
        self.page = page
        self.live_dir = live_dir
        self._dialog_parent = dialog_parent
        self._inputs = None
        self._page_ids = None
        self._lock = threading.Lock()
        self._jobs: dict = {}                            # job -> {"cancel": bool, "thread"}
        self._results: dict = {}                         # analysis id -> record (computed or opened)
        self._relay = _Relay()
        self._relay.message.connect(self._relayed, QtCore.Qt.ConnectionType.QueuedConnection)

    # ------------------------------------------------------------------ data
    def inputs(self):
        """The local inputs, read once."""
        with self._lock:
            if self._inputs is None:
                if not self.live_dir:
                    raise LC.SpecError(self.why_not())
                self._inputs = LC.load_inputs(self.live_dir)
            return self._inputs

    def page_ids(self) -> list:
        """The page gene ids, read once."""
        if self._page_ids is None:
            from . import network_page as NP
            self._page_ids = NP.page_gene_ids(self.page)
        return self._page_ids

    def why_not(self) -> str:
        """Why this organism cannot be computed here (no local inputs)."""
        return (f"Computing on this computer is not available for the {self.page.title} yet: its local inputs "
                "(the study-level export of the profile, scripts/site/export_live_inputs.py) are not installed. "
                "The precomputed clusterings and maps above work as on the website.")

    # ------------------------------------------------------------------ slots
    @staticmethod
    def paper_spec(inp) -> dict:
        """The settings the page starts from: the export's own (the P. falciparum page clustering differs from
        the T. gondii paper one), else `live_compute.PAPER_SPEC`."""
        spec = dict(LC.PAPER_SPEC)
        spec.update({k: v for k, v in (inp.manifest.get("paper_spec") or {}).items() if k in spec})
        return spec

    # ------------------------------------------------------------------ file dialogs
    def ask_path(self, save: bool, start: str) -> str:
        """A file chosen in Qt's own file dialog ("" when cancelled).

        Qt's dialog, not the platform one: it behaves the same on every system, it runs inside the page's call
        (a platform dialog can hang a QtWebEngine call on Linux portals) and checks can drive it. Saving: the
        name gets the analysis suffix, and a file that exists under the FULL name is confirmed before it is
        replaced (the dialog only checked the name as typed)."""
        dlg = QtWidgets.QFileDialog(self._dialog_parent, "Save the analysis" if save else "Open an analysis",
                                    os.path.dirname(start) if save else start, f"ParaScape analyses (*{SA.SUFFIX})")
        dlg.setObjectName("ParaScapeAnalysisDialog")
        dlg.setOption(QtWidgets.QFileDialog.Option.DontUseNativeDialog, True)
        if save:
            dlg.setAcceptMode(QtWidgets.QFileDialog.AcceptMode.AcceptSave)
            dlg.selectFile(os.path.basename(start))
        else:
            dlg.setFileMode(QtWidgets.QFileDialog.FileMode.ExistingFile)
        if dlg.exec() != QtWidgets.QDialog.DialogCode.Accepted or not dlg.selectedFiles():
            return ""
        path = dlg.selectedFiles()[0]
        if not save:
            return path
        full = with_suffix(path)
        if full != path and os.path.exists(full):
            ok = QtWidgets.QMessageBox.question(
                self._dialog_parent, "Replace the file?", f"{os.path.basename(full)} already exists. Replace it?")
            if ok != QtWidgets.QMessageBox.StandardButton.Yes:
                return ""
        return full

    @QtCore.Slot(result=str)
    def info(self) -> str:
        """What can be computed here, as JSON (see the module docstring)."""
        out = {"organism": self.page.organism, "available": False, "why": "", "folder": analyses_folder(),
               "algorithm_names": SA.ALGORITHM_NAMES, "feature_names": SA.FEATURE_NAMES}
        try:
            inp = self.inputs()
        except Exception as error:
            out["why"] = self.why_not() if not self.live_dir else f"The local inputs could not be read: {error}"
            return json.dumps(out)
        st = inp.studies()
        out.update({
            "available": True,
            "algorithms": LC.available_algorithms(),
            "map_methods": LC.available_map_methods(),
            "feature_steps": list(LC.FEATURE_STEPS),
            "default_ticks": LC.default_site_views(inp.views),
            "map_params": {m: {k: [t if isinstance(t, str) else t.__name__, lo, hi, d] for k, (t, lo, hi, d) in p.items()}
                           for m, p in LC.MAP_PARAMS.items()},
            "graph_defaults": LC.GRAPH_DEFAULTS, "hdbscan_defaults": LC.HDBSCAN_DEFAULTS, "paper": self.paper_spec(inp),
            # quick (default) and exact re-cluster (Einar 2026-12-10): exact = the seed count of the page default
            "seeds": {"quick": LC.QUICK_CONSENSUS, "exact": LC.EXACT_CONSENSUS, "max": LC.MAX_CONSENSUS,
                      "default": (inp.manifest.get("paper_settings") or {}).get("consensus")},
            "thresholds": ({k: v for k, v in inp.gene_thresholds().items() if k in LC.GENE_THRESHOLD_KEYS}
                           if inp.gene_stats is not None else None),
            "studies": [{"study": r.study, "name": r.study_name, "accession": r.accession or "",
                         "views": list(r.views), "columns": int(r.columns)} for r in st.itertuples()],
            "inputs": {"created": inp.manifest.get("created", ""), "release": inp.manifest.get("release", "")},
        })
        return json.dumps(out, default=str)

    @QtCore.Slot(str, result=str)
    def compute(self, request_json: str) -> str:
        """Start a run; returns {"job"} or {"error"} (an invalid request is refused here, before any work)."""
        try:
            request = json.loads(request_json)
            inp = self.inputs()
            spec, notes = SA.build_spec(request, inp)
        except Exception as error:
            return json.dumps({"error": str(error)})
        exact = spec.get("consensus") == LC.EXACT_CONSENSUS
        if exact and any(j.get("exact") for j in self._jobs.values()):
            return json.dumps({"error": "An exact re-cluster is already running here; wait for it or stop it first.",
                               "busy": True})
        job = uuid.uuid4().hex[:10]
        state = {"cancel": False, "exact": exact}
        self._jobs[job] = state

        def run():
            t0 = time.time()
            try:
                def log(text):
                    self._relay.message.emit("progress", job, f"{text} ({time.time() - t0:.0f} s)")
                result = LC.compute(spec, inp, log=log, cancel=lambda: state["cancel"])
                rec = SA.record(self.page.organism, request.get("name") or "", spec, request, result,
                                inp.genes, self.page_ids(), notes)
                self._relay.message.emit("finished", job, json.dumps(rec))
            except LC.Cancelled:
                self._relay.message.emit("failed", job, "Stopped.")
            except Exception as error:
                self._relay.message.emit("failed", job, f"The computation failed: {error}")
        thread = threading.Thread(target=run, name=f"parascape-compute-{job}", daemon=True)
        state["thread"] = thread
        thread.start()
        return json.dumps({"job": job})

    @QtCore.Slot(str)
    def cancel(self, job: str) -> None:
        """Stop a run between its steps."""
        if job in self._jobs:
            self._jobs[job]["cancel"] = True

    def _relayed(self, kind: str, job: str, payload: str) -> None:
        if kind == "progress":
            self.progress.emit(job, payload)
            return
        self._jobs.pop(job, None)
        if kind == "finished":
            rec = json.loads(payload)
            self._results[rec["id"]] = rec
            self.finished.emit(job, payload)
        else:
            self.failed.emit(job, payload)

    def wait(self, timeout: float = 600.0) -> bool:
        """Block until no run is going (tests and shutdown). True when none is left."""
        end = time.time() + timeout
        while self._jobs and time.time() < end:
            QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ProcessEventsFlag.AllEvents, 50)
            for st in list(self._jobs.values()):
                st["thread"].join(0.05)
        QtCore.QCoreApplication.processEvents()
        return not self._jobs

    def _rec(self, analysis_id: str, name: str) -> dict:
        rec = self._results.get(analysis_id)
        if rec is None:
            raise KeyError("that analysis is no longer in memory; compute or open it again")
        if name:
            rec["name"] = str(name)[:120]
        return rec

    @QtCore.Slot(str, str, result=str)
    def save(self, analysis_id: str, name: str) -> str:
        """Save into the analyses folder (again into its own file once saved); returns {"path", "name"}."""
        try:
            rec = self._rec(analysis_id, name)
            path = SA.save(rec, path=rec.get("path"), folder=analyses_folder())
            rec["path"] = path
            return json.dumps({"path": path, "name": rec["name"]})
        except Exception as error:
            return json.dumps({"error": str(error)})

    @QtCore.Slot(str, str, result=str)
    def saveAs(self, analysis_id: str, name: str) -> str:                 # noqa: N802
        """Save where the user chooses; that folder becomes the analyses folder."""
        try:
            rec = self._rec(analysis_id, name)
            start = rec.get("path") or os.path.join(analyses_folder(), SA._slug(rec["name"]) + SA.SUFFIX)
            path = self.ask_path(True, start)
            if not path:
                return json.dumps({"cancelled": True})
            path = SA.save(rec, path=path)
            rec["path"] = path
            _settings().setValue(FOLDER_KEY, os.path.dirname(path))
            return json.dumps({"path": path, "name": rec["name"]})
        except Exception as error:
            return json.dumps({"error": str(error)})

    @QtCore.Slot(result=str)
    def list(self) -> str:                                                  # noqa: A003
        """The saved analyses of this organism, newest first."""
        return json.dumps(SA.listing(analyses_folder(), self.page.organism))

    @QtCore.Slot(str, result=str)
    def openPath(self, path: str) -> str:                                   # noqa: N802
        """Open a saved analysis; returns it as the page loads it, or {"error"}."""
        try:
            rec = SA.load(path, self.page_ids(), self.page.organism)
        except Exception as error:
            return json.dumps({"error": str(error)})
        self._results[rec["id"]] = rec
        return json.dumps(rec)

    @QtCore.Slot(result=str)
    def openFile(self) -> str:                                              # noqa: N802
        """Ask for a saved analysis and open it."""
        path = self.ask_path(False, analyses_folder())
        if not path:
            return json.dumps({"cancelled": True})
        return self.openPath(path)

    @QtCore.Slot()
    def showFolder(self) -> None:                                           # noqa: N802
        """Open the analyses folder in the file manager."""
        folder = analyses_folder()
        os.makedirs(folder, exist_ok=True)
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(folder))
