"""RIP/MeRIP enrichment columns (instruction 104): shipped table, registry entry, release join, specificity."""
import numpy as np
import pandas as pd

from parascape import build_graph, datasets, rip_merip


def test_the_shipped_table_matches_the_column_list_and_the_rule():
    t = rip_merip.labels(log=lambda *a: None)
    assert list(t.columns) == list(rip_merip.columns()) and t.shape == (8157, 12)
    assert str(t.dtypes.iloc[0]) == "float32" and t.index.is_unique
    assert all(c.startswith("rip_") for c in t.columns)
    meta = pd.read_csv(rip_merip.os.path.join(rip_merip._root(), rip_merip.COLUMNS_TSV), sep="\t")
    assert meta.replicate_pairs.min() >= 1 and meta.replicate_spearman.dropna().between(0.3, 0.9).all()


def test_the_registry_entry_declares_exactly_the_shipped_columns_and_joins_at_the_next_release():
    d = next(x for x in datasets.REGISTRY if x.key == "rip_merip_enrichment")
    assert d.columns == rip_merip.columns() and datasets.JOINED_AT_NEXT_RELEASE["rip_merip_enrichment"] == "0.0.17.0"
    import inspect
    assert "rip_merip.labels" in inspect.getsource(build_graph.load_nodes)
    assert "rip_merip.labels" in inspect.getsource(build_graph.release_tables)


def test_column_names_are_stable_identifiers():
    assert rip_merip.column_name("PRJNA693180", "m6A", "bradyzoite") == "rip_PRJNA693180_m6A_bradyzoite"
    assert rip_merip.column_name("PRJNA926983", "HA-BFD2", "stress") == "rip_PRJNA926983_HA_BFD2_stress"


def test_specificity_ranks_planted_targets_above_the_shuffled_null_and_not_random_genes():
    rng = np.random.default_rng(1)
    ids = [f"TGME49_{i}" for i in range(2000)]
    nodes = pd.DataFrame({"n_m6a_peaks": [1.0 if i < 100 else np.nan for i in range(2000)], "product": ""}, index=ids)
    nodes.index.name = "gene_id"
    x = rng.normal(size=2000); x[:100] += 1.5
    t = pd.DataFrame({"rip_PRJNA693180_m6A_x": x, "rip_PRJNA693180_m6A_flat": rng.normal(size=2000)}, index=ids)
    r = rip_merip.specificity(t, nodes, n_shuffle=500).set_index("column")
    assert r.loc["rip_PRJNA693180_m6A_x", "z"] > 8 and r.loc["rip_PRJNA693180_m6A_x", "p"] < 0.01
    assert abs(r.loc["rip_PRJNA693180_m6A_flat", "z"]) < 3 and 0.4 < r.loc["rip_PRJNA693180_m6A_flat", "auc"] < 0.6
    assert r.loc["rip_PRJNA693180_m6A_x", "fold_top10"] > 3 and 0.8 < r.loc["rip_PRJNA693180_m6A_flat", "fold_top10"] < 1.25
    assert abs(r.loc["rip_PRJNA693180_m6A_flat", "top10_null"] - 0.1) < 0.01


def test_the_shipped_columns_separate_known_targets_from_shuffled_genes():
    nodes = pd.read_parquet(rip_merip.os.path.join(build_graph.OUT, "nodes.parquet")).set_index("gene_id")
    r = rip_merip.specificity(rip_merip.labels(log=lambda *a: None), nodes).set_index("column")
    for c in ("rip_PRJNA693180_m6A_bradyzoite", "rip_PRJNA693180_m6A_tachyzoite", "rip_PRJNA1017398_eIF4E1_eIF4E1",
              "rip_PRJNA1017398_eIF4E2_eIF4E2"):
        assert r.loc[c, "z"] > 5 and r.loc[c, "p"] < 0.01, c
    assert r.loc["rip_PRJNA926983_HA_BFD2_stress", "auc"] > 0.95
