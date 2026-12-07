"""PRIDE downloads (instruction 88): the faster transport per project, files in parallel, stalls restarted."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
ms = pytest.importorskip("ms_uniform_search")


def test_the_faster_transport_is_kept(monkeypatch):
    speeds = {"ftp": 0.14, "https": 0.71}
    monkeypatch.setattr(ms, "_probe", lambda url: speeds["ftp" if url.startswith("ftp") else "https"])
    assert ms.fastest_transport("https://ftp.pride.ebi.ac.uk/pride/data/x.raw") == "https"
    speeds.update(ftp=9.2, https=1.0)
    assert ms.fastest_transport("https://ftp.pride.ebi.ac.uk/pride/data/x.raw") == "ftp"


def test_when_both_probes_fail_ftp_is_kept(monkeypatch):
    monkeypatch.setattr(ms, "_probe", lambda url: 0.0)
    assert ms.fastest_transport("https://ftp.pride.ebi.ac.uk/pride/data/x.raw") == "ftp"


def test_parallel_files_stay_within_what_pride_tolerates():
    assert ms.FILES_AT_ONCE * 6 <= 12


def test_download_deadline_scales_with_size():
    assert ms.download_deadline(0) == 1800
    assert ms.download_deadline(2_000_000_000) == 1800 + 10000


def test_a_transfer_that_never_returns_times_out_and_is_given_up(monkeypatch, tmp_path):
    import subprocess
    calls = []

    def hang(cmd, **kw):
        calls.append(kw.get("timeout"))
        raise subprocess.TimeoutExpired(cmd, kw["timeout"])

    monkeypatch.setattr(ms.subprocess, "run", hang)
    monkeypatch.setattr(ms.time, "sleep", lambda s: None)
    monkeypatch.setattr(ms, "BIN", tmp_path)
    (tmp_path / "aria2c").write_text("")
    with pytest.raises(ms.DownloadTimeout):
        ms.fetch("https://ftp.pride.ebi.ac.uk/x.raw", tmp_path / "x.raw", 1000)
    assert len(calls) == ms.MAX_DOWNLOAD_TIMEOUTS and all(c == ms.download_deadline(1000) for c in calls)
