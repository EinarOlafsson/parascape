"""Host gene map edge layers (instruction 53.d; Einar 2026-11-30 "Measured PPI + coexpression")."""
import numpy as np
import pandas as pd

from parascape import host_edges as E


def test_edges_map_to_rows_and_genes_outside_the_map_are_counted(tmp_path, monkeypatch):
    table = pd.DataFrame({"gene_a": ["G1", "G1", "G2", "G9"], "gene_b": ["G2", "G3", "G3", "G1"],
                          "layer": ["host_ppi", "host_coexpression", "host_coexpression", "host_ppi"],
                          "weight": [0.9, 0.7, 0.65, 0.5]})
    folder = tmp_path / "host_edges"
    folder.mkdir()
    table.to_parquet(folder / "mm_gene_edges.parquet")
    monkeypatch.setattr(E, "HERE", str(folder))
    monkeypatch.setattr(E.paths, "data_dir", lambda: str(tmp_path / "no_release"))
    nodes = pd.DataFrame({"gene_id": ["G3", "G1", "G2"]})
    edges = E.load("Mm", nodes)
    assert set(edges) == {"host_ppi", "host_coexpression"}
    assert edges["host_ppi"]["a"].tolist() == [1] and edges["host_ppi"]["b"].tolist() == [2]
    assert edges["host_ppi"]["dropped"] == 1                 # G9 is not in this map
    assert sorted(zip(edges["host_coexpression"]["a"], edges["host_coexpression"]["b"])) == [(1, 0), (2, 0)]
    assert np.allclose(edges["host_coexpression"]["w"], [0.7, 0.65])
    assert E.load("Hs", nodes) == {} and E.load("Tg", nodes) == {}


def test_the_layers_carry_no_text_mining_and_name_their_evidence():
    from parascape.app import EDGE_TYPES
    labels = dict(EDGE_TYPES)
    assert "STRING experiments + curated databases" in labels["host_ppi"]
    assert "our host RNA-seq" in labels["host_coexpression"]
    assert not any("text" in labels[k] for k in E.LAYERS)
