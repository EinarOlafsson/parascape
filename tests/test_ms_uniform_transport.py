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


# --- 2026-12-10: no more silent "hangs" (stall watchdog, URL encoding, waits below the stall limit) -------------

def test_urls_with_spaces_are_encoded_once():
    url = "ftp://massive-ftp.ucsd.edu/v11/MSV000100157/raw/MMV dataset/run 1.mzML"
    assert ms.safe_url(url) == "ftp://massive-ftp.ucsd.edu/v11/MSV000100157/raw/MMV%20dataset/run%201.mzML"
    assert ms.safe_url(ms.safe_url(url)) == ms.safe_url(url)
    plain = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/01/PXD016845/QEx2_004032.raw"
    assert ms.safe_url(plain) == plain


def test_a_malformed_url_is_given_up_at_once(monkeypatch, tmp_path):
    import subprocess
    calls = []

    def bad(cmd, **kw):
        calls.append(cmd)
        raise subprocess.CalledProcessError(3, cmd)

    monkeypatch.setattr(ms.subprocess, "run", bad)
    monkeypatch.setattr(ms.time, "sleep", lambda s: None)
    with pytest.raises(ms.DownloadTimeout):
        ms.fetch("ftp://massive-ftp.ucsd.edu/v11/MSV1/x.mzML", tmp_path / "x.mzML", 10)
    assert len(calls) == 1 and "%20" not in calls[0][-1]


def test_no_retry_wait_is_as_long_as_the_stall_limit():
    assert max(ms.RETRY_WAITS) < ms.STALL_LIMIT_S


def test_stall_exits_are_counted_and_the_project_holds_itself(monkeypatch, tmp_path):
    import json
    monkeypatch.setattr(ms, "STATE", tmp_path)
    rows = [dict(project="PXD1", code=75), dict(project="PXD1", code=-15), dict(project="PXD2", code=75),
            dict(project="PXD1", code=75)]
    (tmp_path / "failures.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
    assert ms.stall_exits("PXD1") == 2 and ms.stall_exits("PXD3") == 0
    (tmp_path / "held.json").write_text(json.dumps({"PXD000297": "out of memory"}))
    ms.hold("PXD1", "stalled")
    assert json.loads((tmp_path / "held.json").read_text()) == {"PXD000297": "out of memory", "PXD1": "stalled"}


_DRIVER = """
import sys, time, subprocess
sys.path.insert(0, sys.argv[1])
import ms_uniform_search as ms
ms.start_watchdog('TEST')
if sys.argv[2] == 'stuck':
    ms.fetch(sys.argv[3], ms.Path(sys.argv[4]) / 'x.raw', 1000)
else:   # a child that keeps working (CPU) for longer than the stall limit
    subprocess.run([sys.executable, '-c', 'import time\\nt=time.time()\\nwhile time.time()-t<8: pass'], check=True)
print('finished')
"""


def _drive(tmp_path, mode, url=""):
    import os, subprocess
    env = dict(os.environ, PARASCAPE_MS_STALL_S="5", PARASCAPE_MS_HEARTBEAT_S="1",
               PARASCAPE_MS_STATE=str(tmp_path), PARASCAPE_MS_ROOT=str(tmp_path), PARASCAPE_MS_SCRATCH=str(tmp_path))
    (tmp_path / "status.json").write_text("{}")
    return subprocess.run([sys.executable, "-c", _DRIVER, str(Path(ms.__file__).parent), mode, url, str(tmp_path)],
                          env=env, capture_output=True, text=True, timeout=120)


def test_a_download_stuck_on_a_silent_socket_is_killed_by_the_watchdog(tmp_path):
    """A server that accepts and never answers: the worker must log the stage, kill its child, exit 75."""
    import socket, subprocess, time
    srv, url = _serve(slow=False)
    port = str(srv.getsockname()[1])
    t0 = time.time()
    result = _drive(tmp_path, "stuck", url)
    srv.close()
    assert result.returncode == ms.STALL_EXIT, result.stdout + result.stderr
    assert time.time() - t0 < 60
    assert "WATCHDOG: TEST: no progress" in result.stdout and 'stage "download x.raw attempt 1"' in result.stdout
    assert "finished" not in result.stdout
    left = subprocess.run(["ps", "-eo", "args="], capture_output=True, text=True).stdout
    assert not [line for line in left.splitlines() if f"127.0.0.1:{port}" in line], "child left running"


def test_a_child_that_keeps_working_is_not_stopped(tmp_path):
    result = _drive(tmp_path, "busy")
    assert result.returncode == 0 and "finished" in result.stdout, result.stdout + result.stderr
