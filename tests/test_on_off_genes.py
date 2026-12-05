"""Item 122: genes present in only one condition (on/off) -- presence views, MS censored fill, RNA specific genes."""
import numpy as np
import pandas as pd
import pytest

from parascape import cluster_all as CA
from parascape import expression_views as EV
from parascape import infer_benchmark as IB
from parascape import ms_genes as MG


def _cond(columns):
    return pd.DataFrame({"study": [c.split("|")[0] for c in columns], "condition": [c.split("|")[1] for c in columns]},
                        index=columns)


def test_tau_is_zero_for_flat_one_for_a_single_condition_and_zero_for_never_expressed():
    C = pd.DataFrame({"A|x": [5.0, 5.0, 0.0], "A|y": [5.0, 0.0, 0.0], "B|z": [5.0, 0.0, 0.0]}, index=["flat", "one", "off"])
    t = EV.tau(C)
    assert t["flat"] == 0.0 and t["one"] == pytest.approx(1.0) and t["off"] == 0.0


def test_specific_filter_keeps_a_one_study_gene_only_when_asked_and_only_when_specific():
    cols = [f"{s}|c{j}" for s in "ABCD" for j in range(3)]
    rng = np.random.default_rng(0)
    C = pd.DataFrame(rng.normal(5, 1, (50, 12)).clip(1), index=[f"g{i}" for i in range(50)], columns=cols)
    C.loc["on_once"] = 0.0
    C.loc["on_once", "A|c0"] = 6.0                     # switched on in one condition of one study
    C.loc["low_once"] = 0.0
    C.loc["low_once", ["A|c0", "A|c1", "A|c2"]] = [1.5, 1.4, 1.6]   # one study, not specific within the data
    cond = _cond(cols)
    off = EV.gene_filter(C, cond, specific_tau=None)
    assert not off.loc["on_once", "keep"] and not off.loc["low_once", "keep"]
    assert off["keep"].sum() >= 45                       # the 5 % flattest are dropped as before
    on = EV.gene_filter(C, cond, specific_tau=0.9)
    assert on.loc["on_once", "keep"] and on.loc["on_once", "specific"]
    assert on.loc["low_once", "tau"] < 0.9 and not on.loc["low_once", "keep"]
    assert (on.loc[off.index[off["keep"]], "keep"]).all()   # the broad genes stay


def test_specific_filter_rescues_a_gene_the_flatness_rule_drops():
    """Many conditions: a gene on in one of them has a small spread overall and the flatness rule drops it."""
    cols = [f"S{s}|c{j}" for s in range(10) for j in range(30)]
    rng = np.random.default_rng(1)
    C = pd.DataFrame(rng.normal(6, 1, (100, 300)), index=[f"g{i}" for i in range(100)], columns=cols)
    C.iloc[:5] = rng.normal(6, 0.01, (5, 300))          # truly flat, expressed everywhere
    C.loc["blip"] = 0.0
    C.loc["blip", ["S0|c0", "S3|c4", "S7|c9"]] = 4.0     # three studies, one condition each
    cond = _cond(cols)
    off = EV.gene_filter(C, cond, specific_tau=None)
    assert off.loc["blip", "studies_expressed"] == 3 and not off.loc["blip", "keep"]
    on = EV.gene_filter(C, cond, specific_tau=0.9)
    assert on.loc["blip", "keep"] and on.loc["blip", "specific"]
    assert not on.loc[["g0", "g1", "g2"], "keep"].any()  # flat everywhere is still dropped (tau ~ 0)
    assert EV.SPECIFIC_TAU is None or isinstance(EV.SPECIFIC_TAU, float)


def test_presence_view_carries_switches_only_and_weighs_studies_equally():
    cols = ["A|x", "A|y", "B|u", "B|v", "B|w", "C|solo"]
    thr = np.log2(EV.EXPRESSED_TPM + 1)
    C = pd.DataFrame(0.0, index=["always", "never", "switch_A", "switch_B"], columns=cols)
    C.loc["always"] = 5.0
    C.loc["switch_A", "A|x"] = 5.0
    C.loc["switch_B", ["B|u", "B|v"]] = 5.0
    assert thr < 5
    P, scale = EV.presence(C, _cond(cols))
    assert "C|solo" not in P.columns                    # a one-condition study says nothing about switching
    assert (P.loc[["always", "never"]] == 0).all().all()
    assert P.loc["switch_A", "A|x"] == 0.5 and P.loc["switch_A", "A|y"] == -0.5
    assert P.loc["switch_B", "B|w"] < 0 < P.loc["switch_B", "B|u"]
    st = pd.Series([c.split("|")[0] for c in P.columns])
    assert np.allclose(scale, 1 / np.sqrt(st.map(st.value_counts())))


def test_ms_presence_from_the_condition_table():
    t = pd.DataFrame({"gene_id": ["g1", "g1", "g2", "g3", "g3"], "project": ["P", "P", "P", "Q", "P"],
                      "condition": ["a", "b", "a", "solo", "b"], "mean_log2": [1.0, 0.5, -1.0, 2.0, 0.1]})
    D, study = MG.presence_table(t)
    assert D.loc["g2", "P|b"] == 0 and D.loc["g2", "P|a"] == 1 and set(study) == {"P", "Q"}
    P, _s = EV.switch_view(D.reindex(["g1", "g2", "g3", "g4"]).fillna(0.0), study)
    assert list(P.columns) == ["P|a", "P|b"]
    assert (P.loc["g1"] == 0).all() and (P.loc["g4"] == 0).all() and P.loc["g2", "P|a"] > 0


def test_censored_fill_sits_below_the_lowest_detected_value_and_is_seeded():
    rng = np.random.default_rng(1)
    X = rng.normal(0, 1, (200, 3))
    X[:60, 1] = np.nan
    X[:10, 2] = np.nan
    F = CA.censored_fill(X, [False, True, False], seed=3)
    assert np.isfinite(F[:, 1]).all() and np.isnan(F[:10, 2]).all()
    assert F[:60, 1].max() <= np.nanmin(X[:, 1]) and np.array_equal(F[60:], X[60:])
    assert np.array_equal(F, CA.censored_fill(X, [False, True, False], seed=3), equal_nan=True)
    # in the block, not detected ends up low (median fill would put it in the middle)
    B = CA.block(X, censored=np.array([False, True, False]))
    Bm = CA.block(X)
    assert np.nanmean(B[10:60, 1]) < -1.0 and abs(np.nanmean(Bm[10:60, 1])) < 0.5


def test_censored_columns_are_admitted_by_gene_count_and_only_msu_columns_are_censored(monkeypatch):
    monkeypatch.setattr(CA, "_view_of", lambda c: "protein_abundance")
    n = 1000
    rng = np.random.default_rng(2)
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(n)], "pub": rng.normal(size=n),
                          "msu_P1": np.where(np.arange(n) < 120, rng.normal(size=n), np.nan)})
    assert CA.feature_views(nodes, min_cover=0.2) == {"protein_abundance": ["pub"]}
    assert CA.feature_views(nodes, min_cover=0.2, censored=CA.CENSORED_PREFIXES) == {"protein_abundance": ["pub", "msu_P1"]}
    nodes.loc[:5, "pub"] = np.nan
    b = CA.view_blocks(nodes, {"protein_abundance": ["pub", "msu_P1"]}, {}, missing={"protein_abundance": "censored"})
    assert np.isfinite(b["protein_abundance"][:, 1]).all()            # msu filled for every gene
    assert np.nanmean(b["protein_abundance"][200:, 1]) < np.nanmean(b["protein_abundance"][:100, 1])
    med = CA.view_blocks(nodes, {"protein_abundance": ["pub", "msu_P1"]}, {})
    assert np.nanstd(med["protein_abundance"][200:, 1]) < 1e-6       # default: one median value, as before
    assert CA.DEFAULT_MISSING == {} or CA.DEFAULT_MISSING.get("protein_abundance") in ("median", "censored")


def test_addon_views_never_change_which_genes_are_clustered():
    rng = np.random.default_rng(3)
    core = rng.normal(size=(100, 4))
    core[:30] = np.nan                                    # 30 genes the core does not measure
    addon = rng.normal(size=(100, 6))                      # measures everyone, with many columns
    blocks = {"sequence": CA.block(core), "rna_presence": CA.block(addon, extra=True)}
    _X, rows_core = CA.weighted({"sequence": blocks["sequence"]}, {"sequence": 1.0})
    _X, rows = CA.weighted(blocks, {"sequence": 1.0, "rna_presence": 1.0})
    assert np.array_equal(rows, rows_core) and len(rows) == 70
    uni = np.zeros(100, bool)
    uni[:50] = True
    E, rows_u = CA.embed(blocks, {"sequence": 1.0, "rna_presence": 1.0}, universe=uni)
    assert np.array_equal(rows_u, np.arange(50)) and np.isfinite(E).all()


def test_presence_views_join_with_their_weight_and_keep_the_universe(monkeypatch):
    rng = np.random.default_rng(4)
    n = 300
    g = np.repeat([0, 1, 2], 100)
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(n)],
                          **{f"seq__{j}": rng.normal(size=(3, 8))[g, j] * 3 + rng.normal(size=n) * 0.1 for j in range(8)}})
    monkeypatch.setattr(CA, "_view_of", lambda c: "sequence" if c.startswith("seq__") else None)
    pres = CA.ExtraView(rng.choice([-0.5, 0.5], (n, 4)), fill=True)
    monkeypatch.setattr(CA, "presence_views", lambda ids, log=None: {"rna_presence": pres})
    base = CA.cluster_all(nodes, extras={}, expression=(), labels={}, knn=10, method="leiden", resolution=0.3)
    on = CA.cluster_all(nodes, extras={}, expression=(), labels={}, knn=10, method="leiden", resolution=0.3,
                        presence=True)
    assert on.weights["rna_presence"] == CA.PRESENCE_WEIGHT and "rna_presence" not in base.weights
    assert np.array_equal(on.rows, base.rows)


def test_score_prf_reports_precision_beside_f1_and_matches_recovery_f1():
    rng = np.random.default_rng(5)
    n = 400
    y = np.array(rng.choice(["a", "b"], n), dtype=object)
    part = np.where(y == "a", 0, 1)
    part[rng.choice(n, 40, replace=False)] = 2
    train = np.arange(n) % 2 == 0
    val = ~train
    labels = {"lab": (y, "multi")}
    s = IB.score_prf(part, labels, train, val)
    f1, _per, largest = IB.score_partition(part, labels, train, val)
    assert s["f1"] == pytest.approx(f1) and s["largest"] == pytest.approx(largest)
    assert 0.8 < s["precision"] <= 1.0
    giant = np.zeros(n, int)                               # one giant cluster: nothing enriched, precision 0
    assert IB.score_prf(giant, labels, train, val)["precision"] == 0.0
