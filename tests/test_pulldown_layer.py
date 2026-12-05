"""The re-processed pull-down layer: undirected, de-duplicated, best z kept, unknown genes dropped."""
import numpy as np
import pandas as pd

from parascape import interactions as I


def test_pulldowns_become_one_undirected_edge_per_pair(tmp_path):
    p = tmp_path / "pairs.parquet"
    pd.DataFrame({"bait": ["g1", "g1", "g2", "g1", "gX"], "prey": ["g2", "g3", "g1", "g1", "g2"],
                  "project": ["A", "A", "B", "A", "A"], "condition": "c",
                  "z": [2.5, 3.0, 4.0, 9.0, 5.0]}).to_parquet(p)
    out = I.load_pulldowns(["g1", "g2", "g3"], path=str(p), log=lambda *a: None)
    a, b, w, _ = out["pulldown_reprocessed"]
    got = {(int(x), int(y)): float(v) for x, y, v in zip(a, b, w)}
    assert got == {(0, 1): 4.0, (0, 2): 3.0}          # g1-g2 seen twice (best z), self-pair and unknown gene gone


def test_missing_table_gives_no_layer(tmp_path):
    assert I.load_pulldowns(["g1"], path=str(tmp_path / "absent.parquet"), log=lambda *a: None) == {}


def test_shipped_table_is_graded_and_nonempty():
    t = pd.read_parquet(I.PULLDOWNS)
    assert {"bait", "prey", "project", "condition", "z"} <= set(t.columns)
    assert len(t) > 1000 and (t["z"] >= 2).all()
    assert not t["condition"].str.contains("control|untagged|parental|mock", case=False).any()


# ---------------------------------------------------------------- item 125: every prey z kept, cut-off at use
def test_every_prey_z_is_kept_and_the_default_cut_reproduces_the_shipped_pairs():
    import os
    import pandas as pd
    import pytest
    from parascape import interactions as I
    if not (os.path.exists(I.PULLDOWNS) and os.path.exists(I.PULLDOWNS_ALL)):
        pytest.skip("pull-down tables not shipped")
    shipped = pd.read_parquet(I.PULLDOWNS)
    every = pd.read_parquet(I.PULLDOWNS_ALL)
    assert len(every) > len(shipped)
    cut = every[every["z"] >= I.PULLDOWN_Z_MIN].reset_index(drop=True)
    pd.testing.assert_frame_equal(cut, shipped.reset_index(drop=True))
    assert len(I.pulldown_pairs(z_min=3.0)) < len(shipped) < len(I.pulldown_pairs(z_min=1.5))
    genes = sorted(set(shipped.bait) | set(shipped.prey))
    d = I.load_pulldowns(genes, log=lambda *a: None)["pulldown_reprocessed"]
    x = I.load_pulldowns(genes, log=lambda *a: None, z_min=1.5)["pulldown_reprocessed"]
    assert len(x[0]) > len(d[0])
