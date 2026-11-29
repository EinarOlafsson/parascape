"""Without the full texts on disk, the build keeps the committed literature layer instead of degrading it."""
import numpy as np
import pandas as pd

from parascape import build_graph as BG


def test_literature_layer_is_carried_over_by_gene_id(tmp_path, monkeypatch):
    monkeypatch.setattr(BG, "OUT", str(tmp_path))
    pd.DataFrame({"gene_id": ["g1", "g2", "g3"], "n_publications": [3, 0, 1], "n_fulltext": [5, 0, 2],
                  "lit_tier": ["accession", "", "symbol"], "attention_depth": ["focal", "", "incidental"],
                  "n_papers_focal": [1, 0, 0]}).to_parquet(tmp_path / "nodes.parquet")
    np.savez_compressed(tmp_path / "graph.npz", gene_ids=np.array(["g1", "g2", "g3"]),
                        comention_ft__a=np.array([0]), comention_ft__b=np.array([2]),
                        comention_ft__w=np.array([4.0]), comention_ft__r=np.array([1.5]))
    nodes = pd.DataFrame({"gene_id": ["g3", "g1", "g4"]})        # reordered, one gene new, one gone
    edges = BG._carry_literature(nodes)
    assert nodes["n_fulltext"].tolist() == [2, 5, 0]
    assert nodes["lit_tier"].tolist() == ["symbol", "accession", ""]
    a, b, w, r = edges["comention_ft"]
    assert (a.tolist(), b.tolist(), w.tolist(), r.tolist()) == ([1], [0], [4.0], [1.5])


def test_nothing_to_carry_means_scan_as_before(tmp_path, monkeypatch):
    monkeypatch.setattr(BG, "OUT", str(tmp_path))
    assert BG._carry_literature(pd.DataFrame({"gene_id": ["g1"]})) is None
