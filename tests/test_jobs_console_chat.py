"""Background jobs, the console tee, and the assistant panel.

The three exist because a browser that goes unresponsive with no output is indistinguishable from one
that has crashed. What they must not do is introduce a new way to lose information: a job that
vanishes with its traceback, a tee that swallows stderr, or a chat panel that renders a reply as
markup and eats half of it.
"""
import os
import sys

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("PYQTGRAPH_QT_LIB", "PySide6")

from PySide6 import QtCore, QtWidgets  # noqa: E402

from parascape import chat as C  # noqa: E402
from parascape import jobs as J  # noqa: E402


def _drain(runner, ms=4000):
    """Run the event loop until the pool empties, so queued signals are actually delivered."""
    assert runner.wait(ms)
    QtWidgets.QApplication.processEvents()


# --------------------------------------------------------------------------- chat
def test_the_grounding_forbids_inferring_function_from_position():
    """The assistant is the easiest place in the application to produce the overclaim the rest of the
    project exists to prevent."""
    g = C.GROUNDING.lower()
    assert "do not infer" in g
    assert "negative control" in g
    assert "grey" in g and "unknown" in g


def test_each_provider_builds_a_command_carrying_the_system_prompt():
    for p in C.PROVIDERS:
        if p.hosted:
            continue
        argv = p.argv("QUESTION", "SYSTEM")
        assert p.cli == argv[0]
        joined = " ".join(argv)
        assert "QUESTION" in joined and "SYSTEM" in joined


def test_with_no_cli_installed_only_the_free_parascape_ai_is_available(monkeypatch):
    monkeypatch.setattr(C.shutil, "which", lambda name: None)
    assert [p.name for p in C.available_providers()] == ["parascape"]


def test_the_free_ai_streams_the_relay_answer(monkeypatch):
    from parascape import relay
    seen = {}

    def fake_ask(question, context=""):
        seen["q"], seen["c"] = question, context
        return "an answer"
    monkeypatch.setattr(relay, "ask", fake_ask)
    hosted = next(p for p in C.PROVIDERS if p.hosted)
    out = "".join(C.stream(hosted, "Q?", "GROUND\n\nCurrent state of the viewer:\nGRA16 selected"))
    assert out == "an answer" and seen["q"] == "Q?" and "GRA16" in seen["c"]


