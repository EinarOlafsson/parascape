"""The quantifier and colour-space reads (instruction 89).

GSE60305 was sequenced on an AB SOLiD 4, whose reads are colour space ("T1330222..."). kallisto
failed on every run, 49 times in a day, and salmon "succeeded" with 0 of 47 million reads
mapped -- so the study was absent and the cause invisible. A quantifier that maps nothing is a failure.

Since 2026-12-10 colour-space runs are routed to scripts/colour_space_quant.py (bowtie 1.1.2 -C +
featureCounts) when its tools are installed; only without them, or after repeated failures, is a run
recorded 'not quantified' and left alone.
"""
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import omics_quant as Q  # noqa: E402


def test_solid_runs_are_colour_space_and_illumina_runs_are_not():
    assert Q.colour_space({"instrument_model": "AB SOLiD 4 System"})
    assert Q.colour_space({"instrument_model": "AB 5500xl Genetic Analyzer SOLiD"})
    assert not Q.colour_space({"instrument_model": "Illumina HiSeq 2500"})
    assert not Q.colour_space({})


def test_salmon_mapped_reads_are_read_from_its_meta_info(tmp_path):
    (tmp_path / "aux_info").mkdir()
    (tmp_path / "aux_info" / "meta_info.json").write_text(json.dumps({"num_mapped": 1234}))
    assert Q.salmon_mapped(str(tmp_path)) == 1234
    assert Q.salmon_mapped(str(tmp_path / "missing")) is None


def test_a_colour_space_run_is_recorded_without_downloading(tmp_path, monkeypatch):
    """Without the colour-space tools (envs/parascape-solid.yml) the run is recorded and not retried."""
    monkeypatch.setattr(Q, "NAS", str(tmp_path))
    monkeypatch.setattr(Q, "_colour_module", lambda: None)
    monkeypatch.setattr(Q, "_reads", lambda r: (_ for _ in ()).throw(AssertionError("downloaded")))
    monkeypatch.setattr(Q, "_still_planned", lambda acc: True)
    monkeypatch.setattr(Q, "_claim", lambda acc: True)
    monkeypatch.setattr(Q, "log", lambda msg: None)
    run = {"run_accession": "SRR1542920", "study": "GSE60305", "references": ["ME49"],
           "instrument_model": "AB SOLiD 4 System"}
    Q._quantify_pass([run], None, 0)
    record = json.loads((tmp_path / "rnaseq" / "GSE60305" / "SRR1542920" /
                         Q.COLOUR_SPACE_FILE).read_text())
    assert "colour-space" in record["reason"]
    assert not (tmp_path / "rnaseq" / "GSE60305" / "SRR1542920" / "done.json").exists()
    Q._quantify_pass([run], None, 0)                  # recorded runs are skipped, not retried


class FakeColour:
    """Stands in for scripts/colour_space_quant.py."""
    class RunBusy(RuntimeError):
        pass

    def __init__(self, fail=None):
        self.calls, self.fail = [], fail

    def available(self):
        return True

    def quantify_run(self, r, out_dir, threads, nas, scratch):
        self.calls.append((r["run_accession"], str(out_dir)))
        if self.fail:
            raise RuntimeError(self.fail)
        Path(out_dir, "done.json").write_text(json.dumps({**r, "quantifier": "colour-space"}))


def _setup(tmp_path, monkeypatch, fake):
    monkeypatch.setattr(Q, "NAS", str(tmp_path))
    monkeypatch.setattr(Q, "SCRATCH", str(tmp_path / "scratch"))
    monkeypatch.setattr(Q, "DOWNLOAD_CACHE", "")
    monkeypatch.setattr(Q, "_colour_module", lambda: fake)
    monkeypatch.setattr(Q, "_reads", lambda r: (_ for _ in ()).throw(AssertionError("salmon route taken")))
    monkeypatch.setattr(Q, "_still_planned", lambda acc: True)
    monkeypatch.setattr(Q, "_claim", lambda acc: True)
    monkeypatch.setattr(Q, "log", lambda msg: None)
    return {"run_accession": "SRR1542919", "study": "PRJNA257998", "references": ["ME49"],
            "instrument_model": "AB SOLiD 4 System"}


def test_a_colour_space_run_is_routed_to_the_colour_space_pipeline(tmp_path, monkeypatch):
    fake = FakeColour()
    run = _setup(tmp_path, monkeypatch, fake)
    folder = tmp_path / "rnaseq" / "PRJNA257998" / "SRR1542919"
    folder.mkdir(parents=True)                       # an old 'not quantified' receipt does not hold it back
    (folder / Q.COLOUR_SPACE_FILE).write_text(json.dumps({**run, "status": "not quantified", "reason": "x"}))
    Q._quantify_pass([run], None, 0)
    assert fake.calls == [("SRR1542919", str(folder))]
    assert (folder / "done.json").exists()
    Q._quantify_pass([run], None, 0)                  # finished runs are not quantified again
    assert len(fake.calls) == 1


def test_a_failing_colour_space_run_is_held_after_the_attempt_cap(tmp_path, monkeypatch):
    fake = FakeColour(fail="ENA refused")
    run = _setup(tmp_path, monkeypatch, fake)
    monkeypatch.setattr(Q, "COLOUR_SPACE_MAX_ATTEMPTS", 2)
    folder = tmp_path / "rnaseq" / "PRJNA257998" / "SRR1542919"
    Q._quantify_pass([run], None, 0)
    assert not (folder / Q.COLOUR_SPACE_FILE).exists()  # one failure: still pending, retried
    Q._quantify_pass([run], None, 0)
    record = json.loads((folder / Q.COLOUR_SPACE_FILE).read_text())
    assert record["status"] == "not quantified" and "failed 2 times" in record["reason"]
    Q._quantify_pass([run], None, 0)                  # held: not tried a third time
    assert len(fake.calls) == 2


def test_colour_space_runs_are_not_requantified_with_salmon(tmp_path, monkeypatch):
    fake = FakeColour()
    run = _setup(tmp_path, monkeypatch, fake)
    monkeypatch.setitem(Q.REQUANT, "subdir", Q.REQUANT_DIR)
    Q._quantify_pass([run], None, 0)
    assert fake.calls == []
    plan = tmp_path / "plan.jsonl"
    plan.write_text(json.dumps(run) + "\n")
    monkeypatch.setattr(Q, "PLAN", str(plan))
    folder = tmp_path / "rnaseq" / "PRJNA257998" / "SRR1542919"
    folder.mkdir(parents=True)
    (folder / "done.json").write_text(json.dumps({**run, "quantifier": "colour-space", "library_layout": "SINGLE"}))
    assert Q.requant_todo() == []
