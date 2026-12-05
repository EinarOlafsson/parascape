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


# ---------------------------------------------------------------- item 125: every pair kept, cut-offs at use
def _every_pair_tables(tmp_path):
    import numpy as np
    import pandas as pd
    ppi = pd.DataFrame({"gene_a": ["A", "A", "B"], "gene_b": ["B", "C", "C"],
                        "experimental": np.array([900, 100, 0], np.uint16),
                        "database": np.array([0, 300, 450], np.uint16)})
    ppi.to_parquet(tmp_path / "hs_ppi_all.parquet", index=False)
    top = pd.DataFrame({"gene": ["A", "A", "B", "B", "C"], "partner": ["B", "C", "A", "C", "A"],
                        "r": np.array([0.9, 0.5, 0.9, 0.7, 0.5], np.float32),
                        "rank": np.array([1, 2, 1, 2, 1], np.uint16)})
    top.to_parquet(tmp_path / "hs_coexpression_top.parquet", index=False)
    return str(tmp_path / "hs_gene_edges.parquet")


def test_other_cut_offs_come_from_the_every_pair_tables(tmp_path):
    from parascape import host_edges as HE
    where = _every_pair_tables(tmp_path)
    t = HE.table_at(where)                                  # the shipped cut-offs
    ppi = t[t.layer == "host_ppi"]
    assert set(zip(ppi.gene_a, ppi.gene_b)) == {("A", "B"), ("B", "C")}
    co = t[t.layer == "host_coexpression"]
    assert set(zip(co.gene_a, co.gene_b)) == {("A", "B"), ("B", "C")}
    t = HE.table_at(where, min_string=200, min_r=0.4, top_k=1)
    assert set(zip(t[t.layer == "host_ppi"].gene_a, t[t.layer == "host_ppi"].gene_b)) == {("A", "B"), ("A", "C"), ("B", "C")}
    co = t[t.layer == "host_coexpression"]
    assert set(zip(co.gene_a, co.gene_b)) == {("A", "B"), ("A", "C")}


def test_load_with_cut_offs_uses_the_every_pair_tables(tmp_path, monkeypatch):
    import pandas as pd
    from parascape import host_edges as HE
    where = _every_pair_tables(tmp_path)
    HE.table_at(where).to_parquet(where, index=False)
    monkeypatch.setattr(HE, "path", lambda code: where)
    nodes = pd.DataFrame({"gene_id": ["A", "B", "C"]})
    d = HE.load("Hs", nodes)
    x = HE.load("Hs", nodes, min_string=200)
    assert len(x["host_ppi"]["a"]) == len(d["host_ppi"]["a"]) + 1
