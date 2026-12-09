#!/usr/bin/env python3
"""The analysis tab: data -> map -> clusters -> meaning -> search.

The threading contract is the part worth pinning. Every long job runs off the GUI thread, and its
completion is relayed through a BOUND METHOD rather than connected straight to the handler — a
directly-connected handler executes on the worker thread, and touching widgets from there crashes on a
slow machine and works on a fast one, which is the worst way for a bug to behave.

Everything here runs headless. The jobs themselves are exercised synchronously where possible, because
what matters is that the wiring passes the right arguments and puts the result in the right table, not
that Qt's thread pool works.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.setdefault("PYQTGRAPH_QT_LIB", "PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


@pytest.fixture(scope="module")
def app():
    from PySide6 import QtWidgets
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


@pytest.fixture(scope="module")
def nodes():
    from parascape import paths
    return pd.read_parquet(paths.cache_file("nodes.parquet"))


def test_scoring_several_labels_aggregates_by_the_objective():
    """mean objectives average over the chosen labels; best objectives take the best among them."""
    import numpy as np
    from parascape import objectives as O
    t = pd.Series(["a"] * 60 + ["b"] * 60 + ["c"] * 60)
    lab = np.array([0] * 60 + [1] * 30 + [2] * 30 + [3] * 60)   # "b" split, "a" and "c" clean
    both = O.score(lab, t, objective="mean_recall", category=["a", "b"], min_cluster=1, min_label=5)
    best = O.score(lab, t, objective="best_f1", category=["a", "b"], min_cluster=1, min_label=5)
    only_a = O.score(lab, t, objective="mean_recall", category="a", min_cluster=1, min_label=5)
    assert both["score"] < only_a["score"], "the split label should drag the mean down"
    assert best["score"] >= both["score"], "best takes the better of the two"
    assert both["categories"] == ["a", "b"]


# --------------------------------------------------------------------------- every results table
RESULTS_TABLES = ["walk_table", "cluster_table", "battery_table", "category_table",
                  "search_table", "val_table", "cand_table"]


# --------------------------------------------------------------------------- the file dialogs
def _rows():
    import pandas as pd
    return pd.DataFrame({"blocks": ["fitness_screens"], "na_policy": ["median"],
                         "scaling": ["rank"], "n_neighbors": [15], "min_dist": [0.1],
                         "min_cluster_size": [25], "seed": [42], "sample_size": [0],
                         "excluded": [""], "mean_f1": [0.3]})


