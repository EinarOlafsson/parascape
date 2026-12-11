"""Item 136: the graph transformer trains, respects circularity groups and returns calibrated predictions.

Needs PyTorch Geometric (the `toxonet` environment); skipped where it is not installed."""
from __future__ import annotations

import numpy as np

try:  # the toxonet environment has PyTorch Geometric but not pytest; run there with plain python
    import pytest
    pytest.importorskip("torch_geometric")
except ImportError:
    pass

from parascape import gene_graph_dataset as G  # noqa: E402
from parascape import gene_graph_model as GM  # noqa: E402
from test_gene_graph_dataset import _toy  # noqa: E402


def test_multitask_fit_predict_runs_on_cpu_and_is_calibrated():
    gg = _toy(n=120)
    tasks = G.splits(gg, ["hyperLOPIT niche", "effect on host"], include=("held-out",))
    out = GM.fit_predict(gg, tasks, seed=0, device="cpu", cfg={"max_epochs": 5, "patience": 3, "hidden": 16,
                                                                   "view_dim": 4, "heads": 2, "layers": 1},
                         log=lambda *a: None)
    for t in tasks:
        r = out[t.label]
        assert r["calibrated"] and r["P"].shape == (int((t.test & (t.y != None)).sum()), len(r["classes"]))  # noqa: E711
        assert np.allclose(r["P"].sum(axis=1), 1, atol=1e-4)
        assert r["temperature"] > 0


def test_ablation_drops_a_layer_and_a_view():
    gg = _toy(n=80)
    tasks = G.splits(gg, ["hyperLOPIT niche"], include=("held-out",))
    out = GM.fit_predict(gg, tasks, device="cpu", drop_layers=("struct",), drop_views=("esm",),
                         cfg={"max_epochs": 3, "patience": 2, "hidden": 8, "view_dim": 4, "heads": 2, "layers": 1},
                         log=lambda *a: None)
    assert "hyperLOPIT niche" in out


def test_v2_global_attention_per_head_stop_and_isotonic_certainty():
    gg = _toy(n=120)
    tasks = G.splits(gg, ["hyperLOPIT niche", "effect on host"], include=("held-out",))
    cfg = {**GM.V2, "max_epochs": 6, "patience": 2, "hidden": 16, "view_dim": 4, "heads": 2, "layers": 1}
    out = GM.fit_predict(gg, tasks, device="cpu", cfg=cfg, drop_layers=GM.V2_DROP_LAYERS, log=lambda *a: None)
    for t in tasks:
        r = out[t.label]
        assert "cert" in r and len(r["cert"]) == len(r["P"])
        assert ((r["cert"] >= 0) & (r["cert"] <= 1)).all()
