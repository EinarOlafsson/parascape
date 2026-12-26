"""The resolver for mass-spectrometry projects held outside PRIDE."""

import importlib.util
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location(
    "resolve_partner_files", HERE.parent / "scripts/ms/resolve_partner_files.py")
RPF = importlib.util.module_from_spec(SPEC)
sys.modules["resolve_partner_files"] = RPF
SPEC.loader.exec_module(RPF)

#: A ProteomeXchange answer of the shape iProX gives: the file list is in the dataset itself.
IPROX_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<ProteomeXchangeDataset id="PXD060237">
  <DatasetSummary announceDate="2025-01-26" hostingRepository="iProX" title="SWI/SNF of Toxoplasma">
    <Description>x</Description>
  </DatasetSummary>
  <FullDatasetLinkList>
    <FullDatasetLink><cvParam value="http://www.iprox.org/page/project.html?id=IPX0010936000"/></FullDatasetLink>
    <FullDatasetLink><cvParam value="http://download.iprox.org/IPX0010936000/IPX0010936001/one.raw"/></FullDatasetLink>
    <FullDatasetLink><cvParam value="http://download.iprox.org/IPX0010936000/IPX0010936001/two.raw"/></FullDatasetLink>
    <FullDatasetLink><cvParam value="http://download.iprox.org/IPX0010936000/IPX0010936001/report.pg_matrix.tsv"/></FullDatasetLink>
  </FullDatasetLinkList>
</ProteomeXchangeDataset>
"""

#: A jPOST answer: only the folder is given, and the project has a repository accession of its own.
JPOST_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<ProteomeXchangeDataset id="PXD034041">
  <DatasetSummary announceDate="2023-05-24" hostingRepository="jPOST" title="Lem1 complex">
    <Description>x</Description>
  </DatasetSummary>
  <FullDatasetLinkList>
    <FullDatasetLink><cvParam value="https://repository.jpostdb.org/entry/JPST001600"/></FullDatasetLink>
    <FullDatasetLink><cvParam value="ftp://ftp.jpostdb.org/JPST001600/"/></FullDatasetLink>
  </FullDatasetLinkList>
</ProteomeXchangeDataset>
"""


def test_instrument_files_are_told_from_the_rest():
    assert RPF.is_raw("one.raw") and RPF.is_raw("a.d.zip") and RPF.is_raw("b.mzML.gz")
    assert not RPF.is_raw("report.pg_matrix.tsv")
    assert not RPF.is_raw("design.sdrf.tsv")


def test_a_dataset_held_at_iprox_lists_its_instrument_files(monkeypatch):
    monkeypatch.setattr(RPF, "http", lambda url, **k: IPROX_XML.encode())
    found = RPF.dataset("PXD060237")
    assert found["repository"] == "iProX"
    assert sorted(found["files"]) == ["one.raw", "two.raw"]
    assert found["native"] == ""


def test_a_dataset_held_at_jpost_gives_its_repository_accession(monkeypatch):
    monkeypatch.setattr(RPF, "http", lambda url, **k: JPOST_XML.encode())
    found = RPF.dataset("PXD034041")
    assert found["repository"] == "jPOST"
    assert found["files"] == {}
    assert found["native"] == "JPST001600"


def test_a_project_already_searched_under_its_own_accession_is_not_resolved_again(monkeypatch, tmp_path):
    monkeypatch.setattr(RPF, "http", lambda url, **k: JPOST_XML.encode())
    monkeypatch.setattr(RPF, "already_searched", lambda native: native == "JPST001600")
    out = RPF.resolve("PXD034041", tmp_path)
    assert out["records"] == []
    assert out["covered_as"] == "JPST001600"


def test_an_answer_is_kept_so_a_second_run_asks_nothing(monkeypatch, tmp_path):
    monkeypatch.setattr(RPF, "http", lambda url, **k: IPROX_XML.encode())
    monkeypatch.setattr(RPF, "declared_bytes", lambda url, **k: "11")
    first = RPF.resolve("PXD060237", tmp_path)
    assert [r["filename"] for r in first["records"]] == ["one.raw", "two.raw"]
    assert first["raw_bytes"] == 22

    def refuse(*a, **k):
        raise AssertionError("the cached answer should have been used")

    monkeypatch.setattr(RPF, "http", refuse)
    assert RPF.resolve("PXD060237", tmp_path) == first


def test_only_the_waiting_mass_spectrometry_studies_are_taken(tmp_path):
    queue = tmp_path / "discovered.jsonl"
    queue.write_text("".join(json.dumps(r) + "\n" for r in [
        dict(accession="PXD1", pipeline="ms", state="queued"),
        dict(accession="PXD1", pipeline="ms", state="waiting"),
        dict(accession="PXD2", pipeline="ms", state="planned"),
        dict(accession="SRP1", pipeline="rnaseq", state="waiting"),
    ]))
    assert RPF.waiting_accessions(queue) == ["PXD1"]


def test_a_project_already_in_the_tables_is_not_added_twice(tmp_path):
    extra = tmp_path / "extra.json"
    extra.write_text(json.dumps(dict(note="", files=[dict(studies="PXD1", url="u", filename="f")])))
    resolved = [dict(accession="PXD1", repository="iProX", title="t", raw_bytes=1,
                     records=[dict(studies="PXD1", url="u2", filename="f2")]),
                dict(accession="PXD2", repository="iProX", title="t", raw_bytes=2,
                     records=[dict(studies="PXD2", url="u3", filename="f3")])]
    out = RPF.write_extra(resolved, extra)
    assert out["projects"] == ["PXD2"]
    assert len(json.loads(extra.read_text())["files"]) == 2


def test_an_unknown_argument_is_refused():
    try:
        RPF.main(["--cache", "x", "--accessions", "PXD1", "--nonsense"])
    except SystemExit as e:
        assert e.code == 2
    else:
        raise AssertionError("an unknown argument should have been refused")
