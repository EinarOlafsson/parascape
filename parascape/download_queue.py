"""Turn the studies in the download queue into the runs the downloader actually fetches.

The Add data module (:mod:`parascape.data_sources`) writes one row per **study** into
``discovered.jsonl``. The download service works from ``plan.jsonl``, which holds one row per
sequencing **run**, with its FASTQ addresses, sizes and checksums. This module is the step between
the two: for every queued study it asks which runs the study has, keeps the runs of the right
organism whose library strategy the preparation can take, and appends them to the plan.

Nothing here downloads anything. Appending to the plan is what starts a download, so it happens
once, under the lock the download supervisor holds, and only after the plan matches the checksum
pinned in its own configuration — a plan that has drifted is a sign that something else is writing
to it, and the right answer then is to stop rather than to append.

A study whose measurement is not read based (an expression array, a mass-spectrometry submission)
has no runs at all. It stays in the queue, marked so that it is not asked about again, and waits
for the preparation that fetches files instead of runs.
"""
import fcntl
import hashlib
import json
import os
import shutil
import time
import urllib.parse
from dataclasses import dataclass, field

from . import data_sources as DS

#: Where the download service keeps its plan, its configuration and its lock.
AUTOMATION = "~/.cache/parascape-downloads/automation"

#: The ENA file report: every run of a study, with its FASTQ addresses, sizes and checksums.
ENA_REPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"
#: The fields the plan rows are built from. The same list the existing plan was built with, so a
#: row added here is indistinguishable from a row added before.
ENA_FIELDS = ("run_accession,study_accession,secondary_study_accession,sample_accession,"
              "sample_alias,sample_title,library_layout,library_strategy,scientific_name,"
              "fastq_ftp,fastq_md5,fastq_bytes,read_count,instrument_model")
#: NCBI E-utilities, which is how a GEO series is turned into the sequencing project behind it.
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

#: The scientific name a run must carry to be the parasite rather than its host, per organism.
SCIENTIFIC_NAME = {"toxoplasma": "Toxoplasma", "plasmodium": "Plasmodium",
                   "cryptosporidium": "Cryptosporidium"}
#: The references each organism is quantified against.
REFERENCES = {"toxoplasma": ("ME49", "ME49_host"), "plasmodium": ("Pf3D7", "Pf3D7_host"),
              "cryptosporidium": ("CpIOWA",)}
#: Library strategies each preparation can take, matched without regard to case: the repositories
#: write the same strategy as ``ATAC-Seq`` and as ``ATAC-seq``. ``ssRNA-seq`` is
#: strand-specific messenger RNA sequencing, so it is quantified in the same columns as
#: ``RNA-Seq``; ``ncRNA-Seq`` measures non-coding transcripts and is quantified against the
#: same transcriptome, so the abundance it reports is of the non-coding fraction and is read
#: as its own measurement (Einar 2026-12-26: both admitted, after ERP165485 and SRP087723
#: were recorded as having no runs because neither strategy was listed).
#: A blank strategy is kept, because they leave it empty often enough that dropping it would
#: lose real runs, and the preparation
#: itself reports a run whose reads do not map.
STRATEGIES = {"rnaseq": ("RNA-Seq", "ssRNA-seq", "ncRNA-Seq", "OTHER", "Ribo-Seq", ""),
              "chromatin": ("ChIP-Seq", "ATAC-Seq", "Hi-C", "MNase-Seq", "DNase-Hypersensitivity",
                            "FAIRE-seq", "Bisulfite-Seq", "OTHER", "")}
#: Preparations whose input is sequencing runs. Everything else is fetched as files, not runs.
RUN_BASED = tuple(STRATEGIES)
#: Preparations whose runs may go into the download plan. The service that reads the plan
#: quantifies reads against the transcriptome, so a chromatin run put in front of it would be
#: measured as if it were mRNA. Chromatin studies are therefore expanded and left waiting until a
#: preparation of their own exists, rather than handed over to the wrong one.
PLANNED_PIPELINES = ("rnaseq",)
#: Accession prefixes that are already a sequencing project and need no lookup.
PROJECT_PREFIXES = ("PRJ", "SRP", "ERP", "DRP", "SRA", "ERA", "DRA")


@dataclass
class Expansion:
    """What :func:`expand` found.

    :param rows: plan rows, one per run, ready to append to ``plan.jsonl``.
    :param studies: ``(accession, runs, note)`` for every study that was asked about.
    :param skipped: ``(accession, reason)`` for a study that was not asked about, in plain words.
    """

    rows: list = field(default_factory=list)
    studies: list = field(default_factory=list)
    skipped: list = field(default_factory=list)

    @property
    def line(self) -> str:
        """One sentence saying what happened, for the module to show."""
        bits = [f"{len(self.rows)} runs from {len([s for s in self.studies if s[1]])} studies"]
        if self.skipped:
            bits.append(f"{len(self.skipped)} studies have no runs to fetch")
        return ", ".join(bits) + "."


def automation_dir(path: str = "") -> str:
    """The download service folder, with ``~`` resolved.

    :param path: an override, for a test or a second queue. Empty means :data:`AUTOMATION`.
    :returns: the absolute path. It is not created here: the service owns it.
    """
    return os.path.expanduser(path or AUTOMATION)


def project_for(accession: str, get=None) -> str:
    """The sequencing project an accession belongs to.

    A GEO series is not a sequencing accession, so its project is looked up through E-utilities.

    :param accession: the study accession, as the repository gave it.
    :param get: the fetcher, for tests. Default :func:`parascape.data_sources.fetch`.
    :returns: the project accession, or an empty string when the study has none, which is normal
        for a GEO series holding only processed tables.
    """
    acc = (accession or "").strip()
    if acc.upper().startswith(PROJECT_PREFIXES):
        return acc
    if not acc.upper().startswith("GSE"):
        return ""
    found = DS._json(f"{EUTILS}/esearch.fcgi",                              # noqa: SLF001
                     {"db": "gds", "term": f"{acc}[ACCN] AND gse[ETYP]", "retmode": "json"}, get)
    ids = (found or {}).get("esearchresult", {}).get("idlist", [])
    if not ids:
        return ""
    doc = DS._json(f"{EUTILS}/esummary.fcgi",                               # noqa: SLF001
                   {"db": "gds", "id": ids[0], "retmode": "json"}, get)
    doc = (doc or {}).get("result", {}).get(ids[0], {})
    for rel in doc.get("extrelations") or []:
        if str(rel.get("relationtype", "")).upper() == "SRA" and rel.get("targetobject"):
            return str(rel["targetobject"])
    bioproject = doc.get("bioproject")
    if bioproject and str(bioproject).isdigit():
        return f"PRJNA{bioproject}"
    return str(bioproject or "")


def runs_for(project: str, get=None) -> list:
    """Every run of a sequencing project, from the ENA file report.

    :param project: the project accession.
    :param get: the fetcher, for tests. Default :func:`parascape.data_sources.fetch`.
    :returns: one dictionary per run, with the file report fields. An empty report is an empty
        list, not an error.
    """
    url = ENA_REPORT + "?" + urllib.parse.urlencode(
        {"accession": project, "result": "read_run", "fields": ENA_FIELDS, "format": "tsv"},
        quote_via=urllib.parse.quote)
    body = (get or DS.fetch)(url).decode("utf-8", "replace").strip()
    lines = [ln for ln in body.split("\n") if ln.strip()]
    if len(lines) < 2:
        return []
    head = lines[0].split("\t")
    return [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]


def wanted(run: dict, organism: str, pipeline: str) -> str:
    """Whether a run belongs in the plan, and why not when it does not.

    :param run: one row of the ENA file report.
    :param organism: the organism key the study was queued under.
    :param pipeline: the preparation the study is queued for.
    :returns: an empty string when the run is wanted, otherwise the reason it is not.
    """
    name = run.get("scientific_name", "")
    expect = SCIENTIFIC_NAME.get(organism, "")
    if expect and name and expect not in name:
        return f"{name} is not {expect}"
    strategy = run.get("library_strategy", "")
    allowed = tuple(a.lower() for a in STRATEGIES.get(pipeline, ()))
    if allowed and strategy.lower() not in allowed:
        return f"{strategy or 'no strategy'} is not prepared by {pipeline}"
    if not run.get("fastq_ftp"):
        return "no FASTQ files published"
    return ""


def planned_runs(path: str = "") -> set:
    """Run accessions the plan already holds, so a run is never queued twice.

    :param path: the download service folder. Empty means :data:`AUTOMATION`.
    :returns: the set of run accessions. A missing plan is an empty set.
    """
    out = set()
    try:
        with open(os.path.join(automation_dir(path), "plan.jsonl"), encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                try:
                    out.add(json.loads(line)["run_accession"])
                except (ValueError, KeyError):
                    continue
    except OSError:
        pass
    return out


def expand(entries, known_runs=(), get=None, on_progress=None) -> Expansion:
    """Ask every queued study which runs it has, and build the plan rows.

    :param entries: queue rows, as :func:`parascape.data_sources.queue_read` returns them.
    :param known_runs: run accessions already planned, which are left alone.
    :param get: the fetcher, for tests. Default :func:`parascape.data_sources.fetch`.
    :param on_progress: called with ``(accession, runs)`` after each study, for the module to show
        where it has got to.
    :returns: an :class:`Expansion`.
    """
    out = Expansion()
    seen = set(known_runs)
    for entry in entries:
        acc = entry.get("accession", "")
        pipeline = entry.get("pipeline", "")
        organism = entry.get("organism", "")
        if pipeline not in RUN_BASED:
            out.skipped.append((acc, f"{pipeline or 'this measurement'} is prepared from files, "
                                     "not from sequencing runs"))
            continue
        if pipeline not in PLANNED_PIPELINES:
            out.skipped.append((acc, f"the download service quantifies transcripts, so {pipeline}"
                                     " runs wait for a preparation of their own"))
            continue
        try:
            project = project_for(acc, get)
        except Exception as e:                                               # noqa: BLE001
            out.skipped.append((acc, f"the project could not be looked up ({e.__class__.__name__})"))
            continue
        if not project:
            out.skipped.append((acc, "no sequencing project, so there are no reads to fetch"))
            continue
        try:
            runs = runs_for(project, get)
        except Exception as e:                                               # noqa: BLE001
            out.skipped.append((acc, f"the runs could not be read ({e.__class__.__name__})"))
            continue
        refs = list(REFERENCES.get(organism, ()))
        kept, already, why = 0, 0, ""
        for run in runs:
            reason = wanted(run, organism, pipeline)
            if reason:
                why = why or reason
                continue
            if run.get("run_accession") in seen:
                already += 1
                continue
            seen.add(run["run_accession"])
            row = dict(run)
            row.update(study=acc, project=project, references=refs, pipeline=pipeline,
                       organism=organism, queued=time.strftime("%Y-%m-%d"))
            out.rows.append(row)
            kept += 1
        note = ""
        if not kept:
            note = ("every usable run is planned already" if already
                    else (why or "no runs in the ENA report; the reads may be at NCBI only"))
        out.studies.append((acc, kept, note))
        if on_progress:
            on_progress(acc, kept)
    return out


def append_to_plan(rows, path: str = "", reason: str = "") -> dict:
    """Append run rows to the plan the download service reads.

    The service reads these files while they are written, so they are only ever appended to and
    the old ones are copied aside first. The plan is checked against the checksum pinned in
    ``config.json`` before anything is written: if it does not match, something else is writing to
    the plan and appending would lose that work.

    :param rows: plan rows from :func:`expand`.
    :param path: the download service folder. Empty means :data:`AUTOMATION`.
    :param reason: what to record in the configuration about why these rows were added.
    :returns: ``{"added": n, "planned_runs": n, "backup": path}``; ``added`` is 0 for no rows.
    :raises FileNotFoundError: when the folder holds no plan, so there is no service to feed.
    :raises ValueError: when the plan does not match its pinned checksum.
    """
    base = automation_dir(path)
    plan = os.path.join(base, "plan.jsonl")
    config_path = os.path.join(base, "config.json")
    if not os.path.exists(plan) or not os.path.exists(config_path):
        raise FileNotFoundError(f"no download plan in {base}")
    if not rows:
        return dict(added=0, planned_runs=len(planned_runs(path)), backup="")
    body = "".join(json.dumps(r) + "\n" for r in rows).encode()
    stamp = time.strftime("%Y%m%dT%H%M%S")
    with open(os.path.join(base, ".lock"), "a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        config = json.loads(open(config_path, encoding="utf-8").read())
        raw = open(plan, "rb").read()
        pinned = config.get("plan_sha256")
        if pinned and hashlib.sha256(raw).hexdigest() != pinned:
            raise ValueError("the download plan does not match its pinned checksum")
        backup = os.path.join(base, "before-discovered-" + stamp)
        os.makedirs(backup, exist_ok=True)
        for name in ("config.json", "plan.jsonl", "priority-plan.jsonl"):
            if os.path.exists(os.path.join(base, name)):
                shutil.copy2(os.path.join(base, name), os.path.join(backup, name))
        for name in ("plan.jsonl", "priority-plan.jsonl"):
            target = os.path.join(base, name)
            if not os.path.exists(target):
                continue
            old = open(target, "rb").read()
            old = old if (old.endswith(b"\n") or not old) else old + b"\n"
            tmp = target + ".tmp"
            with open(tmp, "wb") as f:
                f.write(old + body)
            os.replace(tmp, target)
        new = open(plan, "rb").read()
        total = len([ln for ln in new.splitlines() if ln.strip()])
        before = hashlib.sha256(raw).hexdigest()
        after = hashlib.sha256(new).hexdigest()
        config.update(plan_sha256=after, planned_runs=total)
        note = reason or ("Add data module: runs of studies found in the public repositories that "
                          "ParaScape did not hold")
        config["extended"] = list(config.get("extended", [])) + [
            dict(epoch=time.time(), added_rows=len(rows), backup=backup, reason=note)]
        # The same addition in the record the operators read, in the form the earlier ones take.
        config["plan_reviews"] = list(config.get("plan_reviews", [])) + [
            dict(epoch=time.time(), **{"from": before, "to": after},
                 review=f"purely additive: {len(rows)} runs; {note}. Backup {backup}")]
        tmp = config_path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            f.write(json.dumps(config, indent=2) + "\n")
        os.replace(tmp, config_path)
    return dict(added=len(rows), planned_runs=total, backup=backup)


def mark(accessions, state: str, path: str = "", runs: dict | None = None,
         reasons: dict | None = None) -> int:
    """Record a new state for queued studies.

    The queue file is append-only, so a state is written as another row for the same accession;
    :func:`parascape.data_sources.queue_read` keeps the last row per accession, which makes the
    newest state the one that counts.

    :param accessions: the study accessions to mark.
    :param state: the new state, for example ``planned`` or ``no_runs``.
    :param path: the queue file. Empty means :data:`parascape.data_sources.QUEUE_PATH`.
    :param runs: optional accession to number of runs planned, recorded on the row.
    :param reasons: optional accession to why it is in this state, recorded on the row so that the
        module can say what each study is waiting for.
    :returns: how many rows were written.
    """
    p = os.path.expanduser(path or DS.QUEUE_PATH)
    have = DS.queue_read(p)
    rows = []
    for acc in accessions:
        row = dict(have.get(acc) or {"accession": acc})
        row.update(state=state, changed=time.strftime("%Y-%m-%d"))
        if runs and acc in runs:
            row["runs"] = runs[acc]
        if reasons and acc in reasons:
            row["reason"] = reasons[acc]
        rows.append(row)
    if rows:
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "a", encoding="utf-8") as f:
            for row in rows:
                f.write(json.dumps(row) + "\n")
    return len(rows)


def pending(path: str = "", organism: str = "") -> list:
    """Queued studies that have not been expanded into runs yet.

    :param path: the queue file. Empty means :data:`parascape.data_sources.QUEUE_PATH`.
    :param organism: only this organism, or every organism when empty.
    :returns: the queue rows, oldest first.
    """
    rows = [r for r in DS.queue_read(path).values() if r.get("state", "queued") == "queued"]
    if organism:
        rows = [r for r in rows if r.get("organism") == organism]
    return rows


def run(path: str = "", automation: str = "", organism: str = "", limit: int = 0,
        get=None, on_progress=None, apply: bool = True, reason: str = "") -> dict:
    """Expand the queued studies into runs and hand them to the download service.

    :param path: the queue file. Empty means :data:`parascape.data_sources.QUEUE_PATH`.
    :param automation: the download service folder. Empty means :data:`AUTOMATION`.
    :param organism: only this organism, or every organism when empty.
    :param limit: at most this many studies, or all of them when 0.
    :param get: the fetcher, for tests. Default :func:`parascape.data_sources.fetch`.
    :param on_progress: called with ``(accession, runs)`` after each study.
    :param apply: when False nothing is written, which is how the module previews the work.
    :param reason: what to record in the service configuration about why these runs were added.
    :returns: ``{"expansion": Expansion, "appended": {...}, "marked": n}``. ``appended`` is empty
        when ``apply`` is False.
    """
    rows = pending(path, organism)
    if limit:
        rows = rows[:limit]
    found = expand(rows, planned_runs(automation), get, on_progress)
    if not apply:
        return dict(expansion=found, appended={}, marked=0)
    appended = append_to_plan(found.rows, automation, reason)
    with_runs = {acc: n for acc, n, _ in found.studies if n}
    marked = mark(list(with_runs), "planned", path, with_runs)
    marked += mark([acc for acc, n, _ in found.studies if not n], "no_runs", path)
    marked += mark([acc for acc, _ in found.skipped], "waiting", path,
                   reasons=dict(found.skipped))
    return dict(expansion=found, appended=appended, marked=marked)
