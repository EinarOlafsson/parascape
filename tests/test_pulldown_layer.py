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
