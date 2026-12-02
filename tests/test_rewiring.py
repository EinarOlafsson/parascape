"""Module rewiring between conditions (parascape.rewiring) on small synthetic data."""
import numpy as np
import pandas as pd

from parascape import rewiring as RW


def _conditions(rng, genes=60, studies=8, cols=5, broken=False):
    """Condition means for `studies` studies: genes 0-9 share a factor; genes 10-19 share one unless `broken`."""
    C, rows = {}, []
    for s in range(studies):
        f1 = rng.normal(size=cols)
        f2 = rng.normal(size=cols)
        X = rng.normal(scale=0.3, size=(genes, cols))
        X[:10] += f1
        if broken:
            X[10:20] += rng.normal(size=(10, cols))
        else:
            X[10:20] += f2
        for j in range(cols):
            c = f"{'B' if broken else 'A'}{s}|c{j}"
            C[c] = X[:, j] + 5
            rows.append({"column": c, "study": f"{'B' if broken else 'A'}{s}"})
    return pd.DataFrame(C, index=[f"g{i}" for i in range(genes)]), pd.DataFrame(rows).set_index("column")


def test_centred_profile_removes_study_means_and_weights_studies():
    rng = np.random.default_rng(0)
    C, cond = _conditions(rng, studies=2, cols=4)
    groups = RW.condition_groups(cond, np.ones(len(cond), bool))
    Z = RW.centred_profile(C, groups, C.index)
    assert Z.shape == (60, 8)
    assert np.allclose(Z[:, :4].sum(axis=1), 0, atol=1e-5)
    # z-scored then scaled by 1/sqrt(4): the sample SD of a block row is 1/2
    assert np.allclose(Z[:, :4].std(axis=1, ddof=1), 0.5, atol=1e-4)


def test_condition_groups_drops_single_column_studies():
    cond = pd.DataFrame({"study": ["a", "a", "b"]}, index=["a|1", "a|2", "b|1"])
    assert RW.condition_groups(cond, [True, True, True]) == {"a": ["a|1", "a|2"]}


def test_coexpression_is_pearson_and_conservation_matches_loop():
    rng = np.random.default_rng(1)
    Z = rng.normal(size=(30, 12)).astype(np.float32)
    R = RW.coexpression(Z)
    assert np.allclose(R, np.corrcoef(Z), atol=1e-5)
    R2 = RW.coexpression(Z + rng.normal(scale=2, size=Z.shape).astype(np.float32))
    c = RW.conservation(R, R2, chunk=7)
    for i in (0, 13, 29):
        m = np.arange(30) != i
        assert abs(c[i] - np.corrcoef(R[i, m], R2[i, m])[0, 1]) < 1e-5
    assert np.allclose(RW.conservation(R, R), 1.0)


def test_density_and_affinity():
    R = np.eye(4, dtype=np.float32)
    R[0, 1] = R[1, 0] = 0.8
    R[2, 3] = R[3, 2] = -0.2
    d = RW.set_density(R, [np.array([0, 1]), np.array([2, 3]), np.array([0])])
    assert np.allclose(d[:2], [0.8, -0.2]) and np.isnan(d[2])
    A = RW.module_affinity(R, np.array([0, 0, 1, -1]))
    assert np.isclose(A[0, 0], 0.8) and np.isclose(A[2, 1], np.nan, equal_nan=True)   # gene 2 alone in module 1
    assert np.isclose(A[3, 1], -0.2)


def test_draw_observed_and_permuted():
    ga = {f"a{i}": [f"a{i}|x"] for i in range(5)}
    gb = {f"b{i}": [f"b{i}|x"] for i in range(3)}
    rng = np.random.default_rng(2)
    a, b = RW.draw(ga, gb, 3, rng, permute=False)
    assert all(k.startswith("A:") for k in a) and all(k.startswith("B:") for k in b)
    assert len(a) == len(b) == 3
    mixed = 0
    for i in range(20):
        a, b = RW.draw(ga, gb, 3, np.random.default_rng(i), permute=True)
        assert len(a) == len(b) == 3
        mixed += any(k.startswith("B:") for k in a)
    assert mixed > 0


def test_orthologue_pairs_one_to_one_only():
    tg = pd.DataFrame({"gene_id": ["t1", "t2", "t3", "t4"], "orthogroup": ["o1", "o2", "o2", "o3"]})
    pf = pd.DataFrame({"gene_id": ["p1", "p2", "p3"], "orthogroup": ["o1", "o2", "o3"]})
    P = RW.orthologue_pairs(tg, pf)
    assert sorted(zip(P["tg"], P["pf"])) == [("t1", "p1"), ("t4", "p3")]


def test_bh_monotone():
    q = RW.bh([0.01, 0.04, 0.03, np.nan, 0.5])
    assert np.isnan(q[3]) and np.all(q[[0, 1, 2, 4]] <= 1) and q[0] <= q[2] <= q[1] + 1e-12


def test_planted_rewiring_is_found_and_stable_module_is_not(tmp_path):
    rng = np.random.default_rng(3)
    CA_, ca = _conditions(rng, broken=False)
    CB_, cb = _conditions(rng, broken=True)
    C = pd.concat([CA_, CB_], axis=1)
    cond = pd.concat([ca, cb])
    ga = RW.condition_groups(cond, cond["study"].str.startswith("A").to_numpy())
    gb = RW.condition_groups(cond, cond["study"].str.startswith("B").to_numpy())
    modules = pd.Series([0] * 10 + [1] * 10 + [2] * 40, index=C.index)
    controls = {"stable": [f"g{i}" for i in range(10)], "planted": [f"g{i}" for i in range(10, 20)]}
    RW.run_comparison(str(tmp_path), C, ga, gb, C.index, controls, modules, n=6, subsamples=4, permutations=30,
                      cluster=False)
    s = RW.summarise(str(tmp_path))
    S = s["sets"].set_index("set")
    assert S.loc["planted", "z_conservation"] > 3 and S.loc["planted", "z_density"] > 3
    assert abs(S.loc["stable", "z_conservation"]) < 3
    assert S.loc["planted", "density_a"] > 0.5 > S.loc["planted", "density_b"]
    G = s["genes"].set_index("gene_id")
    assert G.loc[[f"g{i}" for i in range(10, 20)], "z_rewiring"].median() > G.loc[[f"g{i}" for i in range(10)],
                                                                                   "z_rewiring"].median()
    # resumable: a second call reuses the replicate files
    before = sorted(p.name for p in tmp_path.iterdir())
    RW.run_comparison(str(tmp_path), C, ga, gb, C.index, controls, modules, n=6, subsamples=4, permutations=30,
                      cluster=False)
    assert sorted(p.name for p in tmp_path.iterdir()) == before
    mv = RW.moving_genes(s, {0: "first", 1: "second", 2: "rest"}, ("module", 1), top=5)
    assert len(mv) == 5 and set(mv["module_a"]) <= {"first", "second", "rest"}


def test_clustered_replicate_reports_agreement(tmp_path):
    rng = np.random.default_rng(4)
    CA_, ca = _conditions(rng, genes=80, studies=4, cols=6)
    groups = RW.condition_groups(ca, np.ones(len(ca), bool))
    cols = list(CA_.columns)
    X = CA_.to_numpy(float)
    ga = {k: v for k, v in list(groups.items())[:2]}
    gb = {k: v for k, v in list(groups.items())[2:]}
    res = RW.replicate(X, {c: i for i, c in enumerate(cols)}, ga, gb, [np.arange(10)], np.zeros(80, int),
                       cluster=True, consensus=1)
    assert -0.1 <= res["ami"][0] <= 1.0
    assert 0 <= res["kept_a"][0] <= 1 and res["part_a"].shape == (80,)


def test_control_sets_contains_markers():
    nodes = pd.DataFrame({"gene_id": list(RW.BRADYZOITE_MARKERS) + ["x1", "x2", "x3"],
                          "product": ["p"] * len(RW.BRADYZOITE_MARKERS) + ["SAG-related sequence SRS1"] * 3,
                          "lopit_unified": "cytosol"})
    S = RW.control_sets(nodes, nodes["gene_id"])
    assert len(S["bradyzoite markers"]) == len(RW.BRADYZOITE_MARKERS)
    assert sorted(S["SRS family"]) == ["x1", "x2", "x3"]
