"""Item 136: the benchmark learners and metrics on a toy gene graph."""
from __future__ import annotations

import numpy as np
import pandas as pd

from parascape import gene_graph_benchmark as B
from parascape import gene_graph_dataset as G
from test_gene_graph_dataset import _toy


def test_ece_and_auprc():
    assert B.ece([0.9, 0.9, 0.1, 0.1], [1, 1, 0, 0]) < 0.11
    assert B.ece([0.9, 0.9], [0, 0]) > 0.8
    P = np.array([[0.1, 0.9], [0.8, 0.2], [0.3, 0.7]])
    y = np.array(["host-facing", "other", "host-facing"], object)
    assert B.auprc(P, y, ["other", "host-facing"], "binary") == 1.0
    assert abs(B.chance_auprc(y, ["other", "host-facing"], "binary") - 2 / 3) < 1e-9


def test_learners_return_aligned_probabilities():
    gg = _toy(n=150)
    for name in ("hyperLOPIT niche", "effect on host"):
        t = G.splits(gg, [name], include=("held-out",))[0]
        for m in ("logreg", "lp:union", "lp:struct"):
            r = B.run_method(gg, t, m)
            assert r["P"].shape == (len(r["test_idx"]), len(r["classes"]))
            assert r["oof"].shape[0] == len(r["train_idx"])
            s = B.score_one([{**r, "kind": t.kind}], t.y, t.kind)
            assert 0 <= s["auprc"] <= 1 and s["n_test"] == len(r["test_idx"])


def test_circular_layer_is_never_used():
    gg = _toy(n=60)
    t = G.splits(gg, ["hyperLOPIT niche"], include=("held-out",))[0]
    assert B.run_method(gg, t, "lp:compartment") == {}


def test_keep_rule_needs_worst_seed_above_infer_and_floor():
    rows = []
    for s in range(5):
        for sp in ("family", "held-out"):
            rows.append({"method": "gt", "split": sp, "label": "a", "seed": s, "auprc": 0.80 + 0.01 * s})
            rows.append({"method": "gt", "split": sp, "label": "b", "seed": s, "auprc": 0.50 + 0.10 * s})
    rows += [{"method": "gt", "split": "shuffled", "label": lab, "seed": 0, "auprc": 0.1} for lab in "ab"]
    rows += [{"method": "infer", "split": sp, "label": lab, "seed": 0, "auprc": 0.7}
             for sp in ("family", "held-out") for lab in "ab"]
    k = B.kept(pd.DataFrame(rows), "gt").set_index("label")["kept"]
    assert bool(k["a"]) and not bool(k["b"])        # b's mean beats Infer, its worst seed does not
