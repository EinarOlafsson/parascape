"""Per-gene combinations and the pairwise test of figure 1 B and C (parascape/evidence_combinations.py)."""
import numpy as np
import pandas as pd

from parascape import evidence_combinations as EC
from parascape import label_benchmark as LB


def _inputs():
    members = {"MS abundance": ["MS abundance:protein_abundance"], "chromatin": ["chromatin:chromatin"],
               "conservation": ["conservation:conservation"], "PTM": [], "crosslinks": ["crosslinks"]}
    return {"members": members, "labels": {"a": (None, "binary"), "b": (None, "categorical")}}


def test_names_round_trip_and_single_types_use_benchmark_names():
    assert EC.config_name(("MS abundance",)) == "MS abundance only"
    assert EC.config_name(("RNA-seq",)) == f"RNA-seq only | {LB.RNA_NAMES[EC.RNA_KEY]}"
    for c in [("RNA-seq", "chromatin"), ("chromatin",), ("RNA-seq",)]:
        assert set(EC.combination_types(EC.config_name(c))) == set(c)
    assert EC.config_name(EC.PER_GENE) == EC.ALL_PER_GENE


def test_combinations_singles_pairs_leave_one_out_and_all():
    C = EC.per_gene_combinations(("a", "b", "c", "d"))
    sizes = pd.Series([len(c) for c in C]).value_counts().to_dict()
    assert sizes == {1: 4, 2: 6, 3: 4, 4: 1}
    assert len({frozenset(c) for c in C}) == len(C)


def test_configs_skip_types_without_blocks_and_never_use_pairwise_only_types():
    # Einar, 2026-12-03: crosslinks ARE a per-gene type (the number of crosslink partners is one
    # value per gene), so they are expected among the blocks. The types that only ever describe a
    # PAIR -- IP-MS / proximity, co-mention, co-expression -- must still never leak in here.
    cfg = EC.per_gene_configs(_inputs())
    blocks = {b for v in cfg.values() for b in v}
    assert "crosslinks" in blocks
    assert not {b for b in blocks if b in ("ip_ms", "comention", "coexpression", "bait_prey")}
    assert not any(k.startswith("PTM") for k in cfg)          # a type with no block is skipped
    assert cfg[EC.ALL_PER_GENE] == list(LB.RNA[EC.RNA_KEY]) + ["MS abundance:protein_abundance", "chromatin:chromatin",
                                                                "conservation:conservation", "crosslinks"]


def test_crosslinks_are_a_per_gene_type_as_well_as_a_pairwise_one():
    assert "crosslinks" in EC.PER_GENE and "crosslinks" in EC.PAIRWISE
    # appended, not inserted, so every configuration name built from the first eight is unchanged
    assert EC.PER_GENE[-1] == "crosslinks"
    assert EC.config_name(("RNA-seq", "chromatin")) == "combination | RNA-seq + chromatin"


def test_average_precision_ranks_right_calls_above_wrong_ones():
    assert EC.average_precision([True, True, False, False], [0.9, 0.8, 0.2, 0.1]) == 1.0
    assert np.isnan(EC.average_precision([False, False], [0.9, 0.1]))
    mixed = EC.average_precision([True, False, True, False], [0.9, 0.8, 0.2, 0.1])
    assert 0.0 < mixed < 1.0
    tasks = EC.per_gene_tasks(_inputs(), shuffle_seeds=(0,))
    assert (LB.PARA_CFG, "a", "real", 0) in tasks and (EC.ALL_PER_GENE, "b", "shuffled labels", 0) in tasks


def test_top_combinations_keeps_singles_and_puts_shuffled_last():
    rows = []
    for cfg, f in [("MS abundance only", 0.2), ("chromatin only", 0.1), ("combination | MS abundance + chromatin", 0.3),
                   (EC.PARASCAPE, 0.5), ("shuffled labels", 0.05)]:
        rows.append({"configuration": cfg, "label": "x", "arm": "shuffled labels" if cfg == "shuffled labels" else "real",
                     "f1": f})
    keep = EC.top_combinations(pd.DataFrame(rows), n_pairs=1)
    assert keep[0] == EC.PARASCAPE and keep[-1] == "shuffled labels" and "chromatin only" in keep


def test_decoys_avoid_known_pairs_and_keep_the_first_gene():
    P = np.array([[0, 1], [2, 3]])
    known = {(0, 1), (2, 3), (0, 5)}
    D = EC.degree_matched_decoys(P, known, 40, np.random.default_rng(0), per_positive=3)
    assert len(D) == 6 and set(D[:3, 0]) == {0} and set(D[3:, 0]) == {2}
    assert not any((min(a, b), max(a, b)) in known for a, b in D)


def test_pairwise_benchmark_finds_pairs_carried_by_one_layer():
    rng = np.random.default_rng(1)
    n = 400
    P = np.unique(np.sort(rng.integers(0, n, (300, 2)), axis=1), axis=0)
    P = P[P[:, 0] != P[:, 1]]
    known = set(map(tuple, P))
    layers = {"xlms": {tuple(p): 1.0 for p in P[::2]}, "coexpression": {}, "ip_ms": {}}
    heldout = rng.random(n) < 0.3
    R, kept = EC.pairwise_benchmark(P, known, heldout, layers, profile=rng.normal(size=(n, 4)), bootstrap=20)
    R = R.set_index("combination")
    assert R.loc["crosslinks", "auroc"] > 0.7 > R.loc["co-expression", "auroc"]
    assert R.loc["shuffled labels", "auroc"] < R.loc[EC.PARASCAPE, "auroc"]
    assert set(kept["known"]) == {0.0, 1.0}


def test_layer_weights_maps_graph_rows_to_ids():
    g = {"gene_ids": np.array(["g1", "g2", "g3"]), "xlms__a": np.array([0, 2]), "xlms__b": np.array([1, 1]),
         "xlms__w": np.array([0.5, 2.0])}
    L = EC.layer_weights(g, ["g3", "g2", "g1"])
    assert L["xlms"] == {(1, 2): 0.5, (0, 1): 2.0}


def test_study_comembership_weights_small_studies_more_and_bait_prey_is_symmetric():
    m = pd.DataFrame({"pmid": [1, 1, 2, 2, 2, 2], "gene_id": ["g0", "g1", "g0", "g1", "g2", "g3"]})
    f = EC.study_comembership(m, ["g0", "g1", "g2", "g3"])
    w = f(np.array([[0, 1], [0, 2], [2, 3], [0, 0]]))
    assert np.isclose(w[0], 0.5 + 0.25) and np.isclose(w[1], 0.25) and np.isclose(w[2], 0.25)
    L = EC.bait_prey_layer(pd.DataFrame({"bait": ["g1", "g0"], "prey": ["g0", "g2"], "z": [2.0, 3.0]}), ["g0", "g1", "g2"])
    assert L == {(0, 1): 2.0, (0, 2): 3.0}
    X = EC.pair_features(np.array([[0, 1]]), {"study_comembership": f, "bait_prey": L},
                         {"IP-MS / proximity": ("study_comembership", "bait_prey")})
    assert X.iloc[0].tolist() == [0.75, 2.0]


def test_study_comembership_leaves_out_proteome_sized_tables():
    m = pd.DataFrame({"pmid": [1, 1] + [2] * 6, "gene_id": ["g0", "g1"] + [f"g{i}" for i in range(6)]})
    f = EC.study_comembership(m, [f"g{i}" for i in range(6)], max_genes=5)
    assert np.allclose(f(np.array([[0, 1], [2, 3]])), [0.5, 0.0])
