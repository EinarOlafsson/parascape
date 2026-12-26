"""The step that turns queued studies into the runs the download service fetches."""
import hashlib
import json
import os

import pytest

from parascape import data_sources as DS
from parascape import download_queue as DQ

REPORT = ("run_accession\tstudy_accession\tlibrary_strategy\tscientific_name\tfastq_ftp\tfastq_bytes\n"
          "SRR1\tSRP1\tRNA-Seq\tToxoplasma gondii\tftp/a_1.fq.gz;ftp/a_2.fq.gz\t10;10\n"
          "SRR2\tSRP1\tRNA-Seq\tHomo sapiens\tftp/b.fq.gz\t20\n"
          "SRR3\tSRP1\tWGS\tToxoplasma gondii\tftp/c.fq.gz\t30\n"
          "SRR4\tSRP1\tRNA-Seq\tToxoplasma gondii\t\t\n")


def fetcher(report=REPORT, project="SRP1"):
    """A fetcher that answers the two endpoints expansion uses, and records what it was asked."""
    asked = []

    def get(url, params=None, **kw):
        asked.append(url)
        if "esearch" in url:
            return json.dumps({"esearchresult": {"idlist": ["42"]}}).encode()
        if "esummary" in url:
            return json.dumps({"result": {"42": {"extrelations": [
                {"relationtype": "SRA", "targetobject": project}]}}}).encode()
        return report.encode()

    get.asked = asked
    return get


def automation(tmp_path, plan_rows=()):
    """A download service folder with a plan and a configuration pinning its checksum."""
    d = tmp_path / "automation"
    d.mkdir()
    body = "".join(json.dumps(r) + "\n" for r in plan_rows).encode()
    (d / "plan.jsonl").write_bytes(body)
    (d / "priority-plan.jsonl").write_bytes(body)
    (d / "config.json").write_text(json.dumps(
        {"plan_sha256": hashlib.sha256(body).hexdigest(), "planned_runs": len(plan_rows)}))
    return str(d)


def queue(tmp_path, rows):
    """A queue file holding the given rows."""
    p = tmp_path / "discovered.jsonl"
    p.write_text("".join(json.dumps(r) + "\n" for r in rows))
    return str(p)


RNA = dict(accession="GSE1", organism="toxoplasma", pipeline="rnaseq", state="queued")
MS = dict(accession="PXD1", organism="toxoplasma", pipeline="ms", state="queued")


# ------------------------------------------------------------------- what a study expands into
def test_a_geo_series_is_resolved_to_its_sequencing_project():
    assert DQ.project_for("GSE1", fetcher()) == "SRP1"


def test_a_project_accession_needs_no_lookup():
    get = fetcher()
    assert DQ.project_for("SRP9", get) == "SRP9"
    assert get.asked == []


def test_a_series_with_no_sequencing_project_returns_nothing():
    def get(url, params=None, **kw):
        return json.dumps({"esearchresult": {"idlist": []}}).encode()
    assert DQ.project_for("GSE1", get) == ""


def test_runs_are_read_from_the_file_report():
    runs = DQ.runs_for("SRP1", fetcher())
    assert [r["run_accession"] for r in runs] == ["SRR1", "SRR2", "SRR3", "SRR4"]


def test_an_empty_report_is_no_runs_not_an_error():
    assert DQ.runs_for("SRP1", fetcher(report="run_accession\n")) == []


# ------------------------------------------------------------------------ which runs are wanted
def test_a_run_of_another_species_is_not_wanted():
    reason = DQ.wanted({"scientific_name": "Homo sapiens", "library_strategy": "RNA-Seq",
                        "fastq_ftp": "x"}, "toxoplasma", "rnaseq")
    assert "not Toxoplasma" in reason


def test_a_strategy_the_preparation_cannot_take_is_not_wanted():
    reason = DQ.wanted({"scientific_name": "Toxoplasma gondii", "library_strategy": "WGS",
                        "fastq_ftp": "x"}, "toxoplasma", "rnaseq")
    assert "rnaseq" in reason


def test_strand_specific_and_non_coding_rna_runs_are_wanted():
    """ERP165485 (ssRNA-seq) and SRP087723 (ncRNA-Seq) were recorded as having no runs."""
    for strategy in ("ssRNA-seq", "ncRNA-Seq"):
        run = {"scientific_name": "Toxoplasma gondii", "library_strategy": strategy,
               "fastq_ftp": "x"}
        assert DQ.wanted(run, "toxoplasma", "rnaseq") == "", strategy


def test_a_strategy_is_matched_whatever_its_capitals():
    run = {"scientific_name": "Toxoplasma gondii", "library_strategy": "ATAC-seq",
           "fastq_ftp": "x"}
    assert DQ.wanted(run, "toxoplasma", "chromatin") == ""


def test_a_blank_strategy_is_kept():
    assert DQ.wanted({"scientific_name": "Toxoplasma gondii", "library_strategy": "",
                      "fastq_ftp": "x"}, "toxoplasma", "rnaseq") == ""


def test_a_run_with_no_published_files_is_not_wanted():
    reason = DQ.wanted({"scientific_name": "Toxoplasma gondii", "library_strategy": "RNA-Seq",
                        "fastq_ftp": ""}, "toxoplasma", "rnaseq")
    assert "no FASTQ" in reason


def test_chromatin_takes_chip_but_rnaseq_does_not():
    run = {"scientific_name": "Toxoplasma gondii", "library_strategy": "ChIP-Seq", "fastq_ftp": "x"}
    assert DQ.wanted(run, "toxoplasma", "chromatin") == ""
    assert DQ.wanted(run, "toxoplasma", "rnaseq") != ""


# ------------------------------------------------------------------------------ the expansion
def test_expansion_keeps_only_the_wanted_runs_and_records_the_study():
    found = DQ.expand([RNA], get=fetcher())
    assert [r["run_accession"] for r in found.rows] == ["SRR1"]
    assert found.studies == [("GSE1", 1, "")]


def test_expansion_stamps_the_study_project_and_references_on_every_row():
    row = DQ.expand([RNA], get=fetcher()).rows[0]
    assert row["study"] == "GSE1" and row["project"] == "SRP1"
    assert row["references"] == list(DQ.REFERENCES["toxoplasma"])
    assert row["pipeline"] == "rnaseq" and row["organism"] == "toxoplasma"


def test_a_run_already_planned_is_not_planned_again():
    found = DQ.expand([RNA], known_runs={"SRR1"}, get=fetcher())
    assert found.rows == []
    assert found.studies == [("GSE1", 0, "every usable run is planned already")]


def test_a_file_based_measurement_is_skipped_with_a_plain_reason():
    found = DQ.expand([MS], get=fetcher())
    assert found.rows == []
    assert found.skipped[0][0] == "PXD1"
    assert "not from sequencing runs" in found.skipped[0][1]


def test_a_chromatin_study_waits_for_its_own_preparation():
    found = DQ.expand([dict(RNA, accession="SRP5", pipeline="chromatin")], get=fetcher())
    assert found.rows == []
    assert "preparation of their own" in found.skipped[0][1]


def test_a_study_whose_lookup_fails_is_skipped_not_raised():
    def get(url, params=None, **kw):
        raise RuntimeError("endpoint down")
    found = DQ.expand([RNA], get=get)
    assert found.rows == [] and found.skipped[0][0] == "GSE1"


def test_a_study_with_no_usable_run_says_why():
    report = ("run_accession\tlibrary_strategy\tscientific_name\tfastq_ftp\n"
              "SRR9\tWGS\tToxoplasma gondii\tftp/x.fq.gz\n")
    found = DQ.expand([RNA], get=fetcher(report=report))
    assert found.studies[0][1] == 0 and "rnaseq" in found.studies[0][2]


def test_a_study_with_no_runs_at_all_says_the_report_was_empty():
    found = DQ.expand([RNA], get=fetcher(report="run_accession\n"))
    assert "ENA report" in found.studies[0][2]


def test_progress_is_reported_per_study():
    seen = []
    DQ.expand([RNA], get=fetcher(), on_progress=lambda a, n: seen.append((a, n)))
    assert seen == [("GSE1", 1)]


# ------------------------------------------------------------------------- appending to the plan
def test_runs_are_appended_to_both_plans_and_the_checksum_is_repinned(tmp_path):
    base = automation(tmp_path, [{"run_accession": "SRR0"}])
    out = DQ.append_to_plan([{"run_accession": "SRR1"}], base)
    rows = [json.loads(ln) for ln in open(os.path.join(base, "plan.jsonl")) if ln.strip()]
    assert [r["run_accession"] for r in rows] == ["SRR0", "SRR1"]
    priority = open(os.path.join(base, "priority-plan.jsonl")).read()
    assert "SRR1" in priority
    config = json.loads(open(os.path.join(base, "config.json")).read())
    assert config["plan_sha256"] == hashlib.sha256(
        open(os.path.join(base, "plan.jsonl"), "rb").read()).hexdigest()
    assert config["planned_runs"] == 2 and out["added"] == 1


def test_the_addition_is_recorded_where_the_operators_read_it(tmp_path):
    base = automation(tmp_path, [{"run_accession": "SRR0"}])
    DQ.append_to_plan([{"run_accession": "SRR1"}], base, reason="because Einar asked")
    config = json.loads(open(os.path.join(base, "config.json")).read())
    review = config["plan_reviews"][-1]
    assert review["to"] == config["plan_sha256"] and "because Einar asked" in review["review"]
    assert config["extended"][-1]["added_rows"] == 1


def test_the_old_plan_is_copied_aside_before_it_is_touched(tmp_path):
    base = automation(tmp_path, [{"run_accession": "SRR0"}])
    out = DQ.append_to_plan([{"run_accession": "SRR1"}], base)
    kept = [json.loads(ln) for ln in open(os.path.join(out["backup"], "plan.jsonl")) if ln.strip()]
    assert [r["run_accession"] for r in kept] == ["SRR0"]


def test_a_plan_that_drifted_from_its_checksum_is_refused(tmp_path):
    base = automation(tmp_path, [{"run_accession": "SRR0"}])
    with open(os.path.join(base, "plan.jsonl"), "a") as f:
        f.write(json.dumps({"run_accession": "SRRX"}) + "\n")
    with pytest.raises(ValueError):
        DQ.append_to_plan([{"run_accession": "SRR1"}], base)
    assert "SRR1" not in open(os.path.join(base, "plan.jsonl")).read()


def test_no_rows_writes_nothing(tmp_path):
    base = automation(tmp_path, [{"run_accession": "SRR0"}])
    before = open(os.path.join(base, "plan.jsonl")).read()
    assert DQ.append_to_plan([], base)["added"] == 0
    assert open(os.path.join(base, "plan.jsonl")).read() == before


def test_a_folder_with_no_plan_is_an_error(tmp_path):
    with pytest.raises(FileNotFoundError):
        DQ.append_to_plan([{"run_accession": "SRR1"}], str(tmp_path))


def test_planned_runs_reads_the_plan(tmp_path):
    base = automation(tmp_path, [{"run_accession": "SRR0"}, {"run_accession": "SRR7"}])
    assert DQ.planned_runs(base) == {"SRR0", "SRR7"}


def test_planned_runs_of_a_missing_plan_is_empty(tmp_path):
    assert DQ.planned_runs(str(tmp_path)) == set()


# ------------------------------------------------------------------------------- the queue state
def test_marking_appends_a_row_and_the_newest_state_counts(tmp_path):
    p = queue(tmp_path, [RNA])
    DQ.mark(["GSE1"], "planned", p, {"GSE1": 3})
    lines = [ln for ln in open(p) if ln.strip()]
    assert len(lines) == 2
    row = DS.queue_read(p)["GSE1"]
    assert row["state"] == "planned" and row["runs"] == 3
    assert row["pipeline"] == "rnaseq"


def test_pending_is_only_what_is_still_queued(tmp_path):
    p = queue(tmp_path, [RNA, MS])
    DQ.mark(["PXD1"], "waiting", p)
    assert [r["accession"] for r in DQ.pending(p)] == ["GSE1"]


def test_pending_can_be_asked_for_one_organism(tmp_path):
    p = queue(tmp_path, [RNA, dict(MS, accession="GSE2", organism="plasmodium",
                                   pipeline="rnaseq")])
    assert [r["accession"] for r in DQ.pending(p, "plasmodium")] == ["GSE2"]


# -------------------------------------------------------------------------------- the whole step
def test_run_plans_the_runs_and_marks_the_studies(tmp_path):
    p = queue(tmp_path, [RNA, MS])
    base = automation(tmp_path)
    out = DQ.run(p, base, get=fetcher())
    assert out["appended"]["added"] == 1
    assert DS.queue_read(p)["GSE1"]["state"] == "planned"
    assert DS.queue_read(p)["PXD1"]["state"] == "waiting"
    assert "not from sequencing runs" in DS.queue_read(p)["PXD1"]["reason"]
    assert DQ.planned_runs(base) == {"SRR1"}


def test_a_preview_writes_nothing(tmp_path):
    p = queue(tmp_path, [RNA])
    base = automation(tmp_path)
    out = DQ.run(p, base, get=fetcher(), apply=False)
    assert out["expansion"].rows and out["appended"] == {}
    assert DQ.planned_runs(base) == set()
    assert DS.queue_read(p)["GSE1"]["state"] == "queued"


def test_run_can_be_limited_to_a_few_studies(tmp_path):
    p = queue(tmp_path, [RNA, dict(RNA, accession="GSE2")])
    base = automation(tmp_path)
    out = DQ.run(p, base, limit=1, get=fetcher(), apply=False)
    assert len(out["expansion"].studies) == 1


def test_running_twice_plans_each_run_once(tmp_path):
    p = queue(tmp_path, [RNA])
    base = automation(tmp_path)
    DQ.run(p, base, get=fetcher())
    DQ.mark(["GSE1"], "queued", p)
    out = DQ.run(p, base, get=fetcher())
    assert out["appended"]["added"] == 0
    assert DQ.planned_runs(base) == {"SRR1"}


def test_the_line_says_what_happened():
    found = DQ.expand([RNA, MS], get=fetcher())
    assert found.line.startswith("1 runs from 1 studies")
    assert "no runs to fetch" in found.line
