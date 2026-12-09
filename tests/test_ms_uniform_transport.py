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
    assert len(calls) == ms.MAX_FILE_ATTEMPTS and all(c == ms.download_deadline(1000) for c in calls)


def _serve(slow):
    import socket, threading, time
    srv = socket.socket(); srv.bind(("127.0.0.1", 0)); srv.listen(5)

    def run():
        while True:
            try:
                c, _ = srv.accept()
            except OSError:
                return
            c.recv(4096)
            if slow:
                c.sendall(b"HTTP/1.0 200 OK\r\nContent-Length: 100000\r\n\r\n")
                for _ in range(100):
                    time.sleep(1)
                    try:
                        c.sendall(b"x")
                    except OSError:
                        return
            else:
                time.sleep(100)
    threading.Thread(target=run, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.getsockname()[1]}/x.raw"


@pytest.mark.parametrize("slow", [False, True])
def test_urllib_copy_is_killed_at_the_deadline_even_when_the_server_stalls(tmp_path, slow):
    import subprocess, time
    srv, url = _serve(slow)
    t0 = time.time()
    with pytest.raises(subprocess.TimeoutExpired):
        ms._urllib_copy(url, tmp_path / "x.part", 3)
    assert time.time() - t0 < 10
    srv.close()


def test_every_kind_of_failure_counts_toward_the_cap(monkeypatch, tmp_path):
    calls = []

    def die(cmd, **kw):
        calls.append(1)
        raise OSError("The read operation timed out")

    monkeypatch.setattr(ms.subprocess, "run", die)
    monkeypatch.setattr(ms.time, "sleep", lambda s: None)
    monkeypatch.setattr(ms, "BIN", tmp_path)
    with pytest.raises(ms.DownloadTimeout):
        ms.fetch("https://ftp.pride.ebi.ac.uk/x.raw", tmp_path / "x.raw", 1000)
    assert len(calls) == ms.MAX_FILE_ATTEMPTS
