"""The Add data window: what it shows, what it ticks, and what it writes.

The search itself is never run here. The window is filled from candidates made in the test, which
is the only way a window test stays offline and fast; the searching is covered by
``tests/test_data_sources.py``.
"""
from __future__ import annotations

import json

import pytest

from parascape import data_sources as DS

pytest.importorskip("PySide6")


def _candidates():
    return [DS.Candidate("geo", "GSE1", "An RNA-seq series", "RNA-Seq", "2026-01-01"),
            DS.Candidate("px:iProX", "IPX1", "A proteome", "", "2026-02-02"),
            DS.Candidate("sra", "SRP1", "Fifty isolates", "WGS", "2026-03-03")]


@pytest.fixture()
def window(qtbot, tmp_path):
    from parascape.data_sources_module import DataSourcesWindow
    w = DataSourcesWindow(queue_path=str(tmp_path / "queue.jsonl"))
    qtbot.addWidget(w)
    return w


def test_it_offers_every_organism_and_every_repository(window):
    assert {b.text() for b in window.organisms.buttons()} == {o.name for o in DS.ORGANISMS}
    assert set(window.repositories) == {r.key for r in DS.REPOSITORIES}
    assert window.chosen_organism().key == "toxoplasma"


def test_every_control_carries_a_tooltip(window):
    for b in list(window.organisms.buttons()) + list(window.repositories.values()):
        assert b.toolTip()
    for b in (window.search_button, window.add_button, window.tick_all, window.table,
              window.summary):
        assert b.toolTip()


def test_the_summary_says_what_can_be_taken_and_what_cannot(window):
    window._missing = _candidates()
    window.fill(window._missing)
    rows = [[window.summary.item(r, c).text() for c in range(3)]
            for r in range(window.summary.rowCount())]
    kinds = {r[0]: r[2] for r in rows}
    assert kinds["RNA-seq"].startswith("yes")
    assert kinds["proteomics"].startswith("yes")
    assert kinds["genome sequencing"].startswith("not yet")
    # what cannot be taken is listed last, so the first row is work that can start now
    assert rows[-1][0] == "genome sequencing"


def test_the_table_names_every_missing_dataset(window):
    window._missing = _candidates()
    window.fill(window._missing)
    assert window.table.rowCount() == 3
    assert [window.table.item(r, 1).text() for r in range(3)] == ["GSE1", "IPX1", "SRP1"]
    assert window.table.item(2, 3).text() == "genome sequencing"


def test_ticking_takes_only_what_a_preparation_exists_for(window):
    window._missing = _candidates()
    window.fill(window._missing)
    window.tick_preparable()
    assert [c.accession for c in window.ticked()] == ["GSE1", "IPX1"]


def test_adding_to_the_queue_writes_the_ticked_rows(window, tmp_path):
    window._missing = _candidates()
    window.fill(window._missing)
    window.tick_preparable()
    window.add_to_queue()
    rows = [json.loads(x) for x in (tmp_path / "queue.jsonl").read_text().splitlines()]
    assert [r["accession"] for r in rows] == ["GSE1", "IPX1"]
    assert {r["pipeline"] for r in rows} == {"rnaseq", "ms"}
    assert "2 added to the queue" in window.said.text()


def test_the_queue_line_says_what_is_waiting(window):
    assert "empty" in window.queue_line.text()
    window._missing = _candidates()
    window.fill(window._missing)
    window.tick_preparable()
    window.add_to_queue()
    assert "2 datasets" in window.queue_line.text()


def test_adding_nothing_says_so_rather_than_writing_an_empty_queue(window, tmp_path):
    window._missing = _candidates()
    window.fill(window._missing)
    window.add_to_queue()
    assert "Nothing is ticked" in window.said.text()
    assert not (tmp_path / "queue.jsonl").exists()


def test_a_search_with_no_repository_ticked_says_so(window):
    for b in window.repositories.values():
        b.setChecked(False)
    window.start_search()
    assert "at least one repository" in window.progress.text()


def test_the_module_is_in_the_catalogue_and_opens_an_action():
    from parascape import modules as MOD
    row = [m for m in MOD.MODULES if m.key == "add_data"]
    assert row and row[0].opens == "action:open_data_sources"
    assert row[0].band == "Data" and row[0].icon and row[0].note and row[0].instruction


def test_the_module_declares_what_it_hands_on():
    from parascape import ports as P
    produced = P.module_ports("add_data").produces
    assert {p.kind for p in produced} == {P.DATASET, P.JOB}


def test_the_window_has_the_action_the_catalogue_names():
    from parascape import network_app
    assert hasattr(network_app.NetworkWindow, "open_data_sources")


# ------------------------------------------------------- signing in, and repositories of your own
@pytest.fixture(autouse=True)
def _no_keyring(monkeypatch):
    """A test never touches the real keyring."""
    monkeypatch.setattr(DS, "_keyring", lambda: None)
    DS._SESSION_SIGN_INS.clear()
    yield
    DS._SESSION_SIGN_INS.clear()


def test_a_repository_that_needs_a_sign_in_starts_unticked_and_offers_the_button(window):
    assert "veupathdb" in window.repositories
    assert not window.repositories["veupathdb"].isChecked()
    assert window.sign_in_buttons["veupathdb"].text() == "Sign in…"
    assert window.sign_in_buttons["veupathdb"].toolTip()


def test_signing_in_is_shown_without_the_value_ever_being_drawn(window, monkeypatch):
    from parascape import data_sources_module as M

    class Box:
        forget_it = False

        def __init__(self, repo, parent=None):
            self.remember = type("C", (), {"isChecked": lambda self: True})()

        def exec(self):
            from PySide6 import QtWidgets
            return QtWidgets.QDialog.DialogCode.Accepted

        def secret(self):
            return "a-secret-cookie"

    monkeypatch.setattr(M, "SignInDialog", Box)
    window.sign_in("veupathdb")
    assert window.sign_in_buttons["veupathdb"].text() == "Signed in"
    assert window.repositories["veupathdb"].isChecked()
    for text in (window.said.text(), window.queue_line.text(), window.progress.text()):
        assert "a-secret-cookie" not in text


def test_the_sign_in_box_hides_what_is_typed(qtbot):
    from PySide6 import QtWidgets
    from parascape.data_sources_module import SignInDialog
    box = SignInDialog(DS.repository("veupathdb"))
    qtbot.addWidget(box)
    assert box.field.echoMode() == QtWidgets.QLineEdit.EchoMode.Password
    assert box.field.toolTip() and box.remember.toolTip()


def test_a_repository_of_your_own_appears_in_the_list(window, monkeypatch, tmp_path):
    from parascape import data_sources_module as M
    path = str(tmp_path / "mine.json")
    monkeypatch.setattr(DS, "CUSTOM_PATH", path)

    class Box:
        def __init__(self, parent=None):
            pass

        def exec(self):
            from PySide6 import QtWidgets
            return QtWidgets.QDialog.DialogCode.Accepted

        def values(self):
            return dict(key="mine", name="My archive", url="https://example.org?q={term}",
                        rows="records", accession_field="id", title_field="name",
                        type_field="kind", date_field="when", note="", auth="")

    monkeypatch.setattr(M, "CustomRepositoryDialog", Box)
    window.add_repository()
    assert "mine" in window.repositories and window.repositories["mine"].isChecked()
    assert "My archive" in window.said.text()


def test_an_address_without_a_term_is_refused_in_words(window, monkeypatch, tmp_path):
    from parascape import data_sources_module as M
    monkeypatch.setattr(DS, "CUSTOM_PATH", str(tmp_path / "mine.json"))

    class Box:
        def __init__(self, parent=None):
            pass

        def exec(self):
            from PySide6 import QtWidgets
            return QtWidgets.QDialog.DialogCode.Accepted

        def values(self):
            return dict(key="mine", name="My archive", url="https://example.org?q=toxo")

    monkeypatch.setattr(M, "CustomRepositoryDialog", Box)
    window.add_repository()
    assert "{term}" in window.said.text()


def test_the_add_repository_box_asks_for_what_the_search_needs(qtbot):
    from parascape.data_sources_module import CustomRepositoryDialog
    box = CustomRepositoryDialog()
    qtbot.addWidget(box)
    assert set(box.fields) >= {"key", "name", "url", "rows", "accession_field"}
    for edit in box.fields.values():
        assert edit.toolTip()
    assert box.auth.count() == len(CustomRepositoryDialog.AUTHS)


# ----------------------------------------------- handing the queue to the download service
@pytest.fixture()
def service(tmp_path):
    """A download service folder with an empty plan and a configuration pinning its checksum."""
    import hashlib
    d = tmp_path / "automation"
    d.mkdir()
    (d / "plan.jsonl").write_bytes(b"")
    (d / "priority-plan.jsonl").write_bytes(b"")
    (d / "config.json").write_text(json.dumps(
        {"plan_sha256": hashlib.sha256(b"").hexdigest(), "planned_runs": 0}))
    return str(d)


@pytest.fixture()
def fed(qtbot, tmp_path, service):
    """A window whose queue holds one RNA-seq study and whose service folder is a scratch one."""
    from parascape.data_sources_module import DataSourcesWindow
    queue = tmp_path / "queue.jsonl"
    queue.write_text(json.dumps(dict(accession="GSE1", organism="toxoplasma", pipeline="rnaseq",
                                     state="queued")) + "\n")
    w = DataSourcesWindow(queue_path=str(queue), automation=service)
    qtbot.addWidget(w)
    return w


def test_the_queue_line_says_how_many_wait_for_the_download_service(fed):
    assert "1 waiting" in fed.queue_line.text()
    assert fed.plan_button.isEnabled()
    assert fed.plan_button.toolTip()


def test_an_empty_queue_leaves_the_hand_over_button_off(window):
    assert not window.plan_button.isEnabled()
    assert window.queue_line.text() == "The download queue is empty."


def test_handing_over_plans_the_runs_and_marks_the_study(fed, service, monkeypatch):
    from parascape import download_queue as DQ
    report = ("run_accession\tlibrary_strategy\tscientific_name\tfastq_ftp\n"
              "SRR1\tRNA-Seq\tToxoplasma gondii\tftp/a.fq.gz\n")
    monkeypatch.setattr(DQ, "project_for", lambda acc, get=None: "SRP1")
    monkeypatch.setattr(DQ, "runs_for", lambda project, get=None: [
        dict(zip(report.split("\n")[0].split("\t"), report.split("\n")[1].split("\t")))])
    out = DQ.run(fed._queue_path, service, get=None)
    fed._planned(out)
    assert DQ.planned_runs(service) == {"SRR1"}
    assert DS.queue_read(fed._queue_path)["GSE1"]["state"] == "planned"
    assert "handed to the download service" in fed.said.text()
    assert not fed.plan_button.isEnabled()          # nothing is waiting any more


def test_a_failed_hand_over_is_said_not_raised(fed):
    fed._plan_failed("the plan does not match its pinned checksum")
    assert "could not be given the runs" in fed.said.text()
    assert fed.plan_button.isEnabled()
