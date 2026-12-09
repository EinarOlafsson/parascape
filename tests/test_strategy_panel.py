"""The Strategies tab: the list, the guide, the settings, the jobs and the results.

Built on the planted organism, so every strategy can actually run here and the tests check that
what a person presses reaches the strategy and what it returns reaches the screen -- not the
science, which `test_strategies` checks.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.setdefault("PYQTGRAPH_QT_LIB", "PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from parascape import strategies as S  # noqa: E402


@pytest.fixture(scope="module")
def app():
    from PySide6 import QtWidgets
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


@pytest.fixture(scope="module")
def planted():
    return S.planted_context()


def test_the_shipped_verdicts_cover_every_strategy():
    from parascape.strategy_panel import MEASURED
    with open(MEASURED) as fh:
        data = json.load(fh)
    for org in ("Tg", "Pf"):
        assert set(data[org]) == {s.key for s in S.catalog()}, org
        for r in data[org].values():
            assert r["verdict"] in ("PASS", "FAIL", "INCONCLUSIVE", "NOT RUN")


