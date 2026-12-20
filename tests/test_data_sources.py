"""The repository search, the decision about what can be taken in, and the download queue.

Nothing here touches the network: every repository is answered by a stub, so the parsing is tested
against the shapes the real endpoints return and the suite stays runnable with no connection.
"""
from __future__ import annotations

import json

import pytest

from parascape import data_sources as DS


def _c(repo, acc, data_type="", note=""):
    return DS.Candidate(repo, acc, "a title", data_type, "2026-01-01", "", note)


# ------------------------------------------------------------------------------- what a thing is
def test_measurement_reads_the_words_each_repository_uses():
    assert DS.measurement(_c("geo", "GSE1", "Expression profiling by high throughput sequencing")) \
        == "RNA-seq"
    assert DS.measurement(_c("geo", "GSE2", "Expression profiling by array")) == "expression array"
    assert DS.measurement(_c("sra", "SRP1", "ChIP-Seq")) == "chromatin"
    assert DS.measurement(_c("sra", "SRP2", "WGS")) == "genome sequencing"
    assert DS.measurement(_c("sra", "SRP3", "Hi-C")) == "genome organisation"


def test_a_mass_spectrometry_repository_needs_no_words():
    """A proteomics repository holds nothing else, so an empty type is still proteomics."""
    assert DS.measurement(_c("px:iProX", "IPX1")) == "proteomics"
    assert DS.measurement(_c("px:PRIDE", "PXD1")) == "proteomics"


def test_an_unknown_type_is_empty_rather_than_a_guess():
    assert DS.measurement(_c("geo", "GSE9", "Something nobody has seen")) == ""


# -------------------------------------------------------------------- what can be taken in today
def test_integrable_names_the_preparation():
    pipeline, reason = DS.integrable(_c("geo", "GSE1", "Expression profiling by array"))
    assert pipeline == "array" and reason == ""


def test_what_cannot_be_taken_says_why_in_plain_words():
    pipeline, reason = DS.integrable(_c("sra", "SRP2", "WGS"))
    assert pipeline == ""
    assert "variant pipeline" in reason


def test_an_unknown_type_is_kept_with_its_reason_not_dropped():
    pipeline, reason = DS.integrable(_c("geo", "GSE9", ""))
    assert pipeline == "" and reason


# ------------------------------------------------------------------------------ already held
def test_accessions_are_found_inside_a_free_text_source_line():
    """The Plasmodium corpus names its sources in prose, so the accession has to be read out."""
    assert DS.accessions_in("GSE66669 / Nat Commun Supplementary Data 2") == {"GSE66669"}
    assert DS.accessions_in("PlasmoDB Sir2 KO Marray") == set()


def test_not_held_drops_what_is_known_by_accession_or_by_project():
    cands = [_c("geo", "GSE1"), _c("geo", "GSE2", note="PRJNA999"), _c("sra", "SRP3")]
    out = DS.not_held(cands, {"GSE1", "PRJNA999"})
    assert [c.accession for c in out] == ["SRP3"]


def test_known_accessions_survives_a_path_that_is_not_there(tmp_path):
    out = DS.known_accessions(paths=(str(tmp_path / "nothing"),), include_registry=False)
    assert isinstance(out, set)


def test_known_accessions_reads_a_folder_named_by_accession(tmp_path):
    (tmp_path / "GSE12345").mkdir()
    (tmp_path / "not-an-accession").mkdir()
    out = DS.known_accessions(paths=(str(tmp_path),), include_registry=False)
    assert out == {"GSE12345"}


# ------------------------------------------------------------------------------------- the queue
def test_queue_add_writes_only_what_can_be_prepared(tmp_path):
    q = tmp_path / "queue.jsonl"
    org = DS.organism("toxoplasma")
    out = DS.queue_add([_c("geo", "GSE1", "Expression profiling by array"),
                        _c("sra", "SRP2", "WGS")], org, path=str(q))
    assert out.added == ("GSE1",)
    assert out.skipped and out.skipped[0][0] == "SRP2"
    rows = [json.loads(x) for x in q.read_text().splitlines()]
    assert rows[0]["pipeline"] == "array" and rows[0]["organism"] == "toxoplasma"
    assert rows[0]["state"] == "queued"


def test_queue_add_can_be_told_to_take_what_has_no_pipeline(tmp_path):
    """How a preparation that does not exist yet gets its first work."""
    q = tmp_path / "queue.jsonl"
    out = DS.queue_add([_c("sra", "SRP2", "WGS")], DS.organism("toxoplasma"), path=str(q),
                       only_integrable=False)
    assert out.added == ("SRP2",) and not out.skipped


def test_queue_add_appends_and_never_rewrites(tmp_path):
    """The download services read this file while it is being written."""
    q = tmp_path / "queue.jsonl"
    org = DS.organism("toxoplasma")
    DS.queue_add([_c("geo", "GSE1", "RNA-Seq")], org, path=str(q))
    out = DS.queue_add([_c("geo", "GSE1", "RNA-Seq"), _c("geo", "GSE2", "RNA-Seq")], org,
                       path=str(q))
    assert out.added == ("GSE2",) and out.already == ("GSE1",)
    assert len(q.read_text().splitlines()) == 2


def test_queue_counts_an_absent_file_is_empty_not_an_error(tmp_path):
    assert DS.queue_counts(str(tmp_path / "nothing.jsonl"))["total"] == 0


def test_queue_counts_by_state_and_preparation(tmp_path):
    q = tmp_path / "queue.jsonl"
    DS.queue_add([_c("geo", "GSE1", "RNA-Seq"), _c("px:iProX", "IPX1")],
                 DS.organism("toxoplasma"), path=str(q))
    counts = DS.queue_counts(str(q))
    assert counts["total"] == 2
    assert counts["state"]["queued"] == 2
    assert counts["pipeline"] == {"rnaseq": 1, "ms": 1}


# ------------------------------------------------------------------------------------- summaries
def test_summarise_puts_what_can_be_taken_first():
    rows = DS.summarise([_c("sra", "S1", "WGS"), _c("sra", "S2", "WGS"), _c("sra", "S3", "WGS"),
                         _c("geo", "G1", "RNA-Seq")])
    assert rows[0][0] == "RNA-seq"
    assert rows[1] == ("genome sequencing", 3, "", DS.NOT_YET["genome sequencing"])


# ---------------------------------------------------------------------------------- the searches
def test_geo_is_parsed_from_the_shape_the_endpoint_returns():
    def get(url, params=None, **kw):
        if "esearch" in url:
            return json.dumps({"esearchresult": {"idlist": ["1"]}}).encode()
        return json.dumps({"result": {"uids": ["1"], "1": {
            "accession": "GSE123", "title": "A series", "pdat": "2026-01-01",
            "gdstype": "Expression profiling by array", "n_samples": 12}}}).encode()
    got = DS.search(DS.organism("toxoplasma"), ("geo",), get=get)
    assert got and got[0].accession == "GSE123" and got[0].samples == "12"


def test_proteomexchange_rows_are_lists_not_objects():
    pages = {1: {"datasets": [["IPX0001", "A study", "iProX", "Toxoplasma gondii", None, "1/1",
                               "Orbitrap", "doi", "submitter", "2026-02-02", "keywords"]]}}

    def get(url, params=None, **kw):
        return json.dumps(pages.get(params.get("pageNumber"), {"datasets": []})).encode()
    got = DS.search(DS.organism("toxoplasma"), ("px",), get=get)
    assert got[0].repository == "px:iProX" and got[0].accession == "IPX0001"
    assert DS.measurement(got[0]) == "proteomics"


def test_biostudies_drops_literature_records():
    def get(url, params=None, **kw):
        if params.get("page") != 1:
            return json.dumps({"hits": []}).encode()
        return json.dumps({"hits": [{"accession": "S-EPMC1", "title": "a paper"},
                                    {"accession": "E-MTAB-1", "title": "an array study"}]}).encode()
    got = DS.search(DS.organism("toxoplasma"), ("biostudies",), get=get)
    assert [c.accession for c in got] == ["E-MTAB-1"]


def test_a_repository_that_fails_does_not_stop_the_others():
    seen = []

    def get(url, params=None, **kw):
        if "biostudies" in url:
            raise RuntimeError("down")
        if "esearch" in url:
            return json.dumps({"esearchresult": {"idlist": []}}).encode()
        return json.dumps({"result": {"uids": []}}).encode()
    got = DS.search(DS.organism("toxoplasma"), ("biostudies", "geo"), get=get,
                    on_progress=lambda name, n, err: seen.append((name, n, err)))
    assert got == []
    assert seen[0][2] and seen[1][2] == ""


def test_every_repository_says_what_it_adds():
    for r in DS.REPOSITORIES:
        assert r.note and r.name and r.ask


def test_the_organisms_parascape_builds_for_are_declared():
    assert {o.key for o in DS.ORGANISMS} == {"toxoplasma", "plasmodium", "cryptosporidium"}
    with pytest.raises(KeyError):
        DS.organism("nothing")


def test_a_candidate_knows_where_to_read_about_it():
    assert "geo/query" in DS.Candidate("geo", "GSE1").url
    assert "proteomecentral" in DS.Candidate("px:iProX", "IPX1").url
    assert DS.Candidate("other", "whatever").url == ""


def test_a_title_is_read_only_when_the_repository_declared_nothing():
    """ArrayExpress records the type as the bare word "study", so the kind is in the title."""
    c = DS.Candidate("biostudies", "E-MTAB-550", "Toxoplasma gondii RNAseq", "study")
    assert DS.measurement(c) == "RNA-seq"
    declared = DS.Candidate("geo", "GSE1", "a transcriptome study", "Expression profiling by array")
    assert DS.measurement(declared) == "expression array"


def test_a_title_that_says_nothing_stays_unknown():
    c = DS.Candidate("biostudies", "EMPIAR-10460", "TEM images of a Zebrafish hindbrain", "study")
    assert DS.measurement(c) == ""
    assert DS.integrable(c)[0] == ""


# ------------------------------------------------------------------------------- signing in
@pytest.fixture(autouse=True)
def _no_keyring(monkeypatch):
    """Never touch the real keyring from a test; sign-ins last for the test only."""
    monkeypatch.setattr(DS, "_keyring", lambda: None)
    DS._SESSION_SIGN_INS.clear()
    yield
    DS._SESSION_SIGN_INS.clear()


def test_a_sign_in_without_a_keyring_is_held_for_the_session_only():
    assert DS.sign_in("veupathdb", "a-cookie-value") is False
    assert DS.signed_in("veupathdb")
    DS.forget_sign_in("veupathdb")
    assert not DS.signed_in("veupathdb")


def test_the_sign_in_is_carried_as_the_repository_asks():
    DS.sign_in("veupathdb", "abc")
    r = DS.repository("veupathdb")
    assert DS.auth_headers(r) == {"Cookie": "Authorization=abc"}
    assert DS.auth_headers(DS.Repository("x", "X", "n", None, auth="bearer")) == {}
    DS.sign_in("x", "tok")
    assert DS.auth_headers(DS.Repository("x", "X", "n", None, auth="bearer")) == {
        "Authorization": "Bearer tok"}


def test_an_open_repository_carries_nothing():
    assert DS.auth_headers(DS.repository("geo")) == {}


def test_a_repository_that_needs_a_sign_in_reports_it_rather_than_failing_the_search():
    said = []
    got = DS.search(DS.organism("toxoplasma"), ("veupathdb",),
                    on_progress=lambda n, c, e: said.append((n, c, e)))
    assert got == []
    assert "signed in" in said[0][2]


# -------------------------------------------------------------------- a repository of your own
def test_a_repository_of_your_own_is_saved_and_searched(tmp_path):
    path = str(tmp_path / "mine.json")
    DS.add_custom_repository("mine", "My archive",
                             "https://example.org/api?q={term}", rows="records",
                             accession_field="id", title_field="name", type_field="kind",
                             date_field="when", path=path)
    mine = DS.custom_repositories(path)
    assert [r.key for r in mine] == ["mine"]

    def get(url, params=None, **kw):
        assert "Toxoplasma" in url
        return json.dumps({"records": [{"id": "X1", "name": "A study", "kind": "RNA-Seq",
                                        "when": "2026-01-01"}]}).encode()
    got = mine[0].ask(DS.organism("toxoplasma"), get)
    assert got[0].accession == "X1" and DS.measurement(got[0]) == "RNA-seq"


def test_a_repository_of_your_own_needs_a_term_in_its_address(tmp_path):
    with pytest.raises(ValueError):
        DS.add_custom_repository("mine", "My archive", "https://example.org/api?q=toxo",
                                 path=str(tmp_path / "mine.json"))


def test_a_repository_of_your_own_cannot_take_a_built_in_name(tmp_path):
    with pytest.raises(ValueError):
        DS.add_custom_repository("geo", "Not GEO", "https://example.org?q={term}",
                                 path=str(tmp_path / "mine.json"))


def test_a_broken_file_of_your_own_does_not_stop_the_built_in_repositories(tmp_path):
    p = tmp_path / "mine.json"
    p.write_text("{ not json")
    assert DS.custom_repositories(str(p)) == []
    assert len(DS.all_repositories(str(p))) == len(DS.REPOSITORIES)


def test_forgetting_a_repository_of_your_own_removes_it(tmp_path):
    path = str(tmp_path / "mine.json")
    DS.add_custom_repository("mine", "My archive", "https://example.org?q={term}", path=path)
    DS.forget_custom_repository("mine", path)
    assert DS.custom_repositories(path) == []


def test_veupathdb_is_offered_with_the_sign_in_it_needs():
    r = DS.repository("veupathdb")
    assert r.needs_sign_in and r.auth.startswith("cookie:")
    assert "keyring" in r.sign_in_hint
    assert set(DS.VEUPATHDB_SITES) == {o.key for o in DS.ORGANISMS}
