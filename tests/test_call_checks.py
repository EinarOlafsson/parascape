"""Functional tests of parascape.call_checks: coverage leaves out full types and "no" results, the calibration of a
fold does not see that fold, annotated calls are dropped from the examples, and the view that carries the class is
named as its support."""
import numpy as np
import pandas as pd
import pytest

pytest.importorskip("leidenalg")

from parascape import call_checks as CC  # noqa: E402
from parascape import predictiveness as PR  # noqa: E402


def _setup(noise=0.3, n=400, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.normal(0, 1, (n, 6)).astype(np.float32)                      # view a = columns 0-2 (signal), b = 3-5
    lab = np.where(X[:, 0] + rng.normal(0, noise, n) > 0, "high", "low")
    C = {1.0: np.vstack([rng.integers(0, 8, n) for _ in range(3)])}
    Cv = {"a": {1.0: np.vstack([np.digitize(X[:, 0], [-1, -.5, 0, .5, 1])] * 3)}, "b": C}
    T = dict(kind="cls", sets={i: frozenset([lab[i]]) for i in range(n - 80)})
    ts = PR.type_setup(T, np.arange(n), C, np.arange(n).astype(str), 0, False, X, X, Cv)
    return ts, np.array(["a"] * 3 + ["b"] * 3), lab


def test_nested_calibration_is_honest_and_ignores_the_checked_fold():
    ts, _, _ = _setup()
    N = CC.nested_calls(ts, ["logistic"] * 5)
    t = CC.calibration_table(N.assign(type="t"), "type")
    d = t[t.level == 0.9]
    assert len(d) == 5 and d.observed.mean() > 0.85 and (t.n_calls >= t.band_n).all()
    # flipping the labels of fold 2 must not change what is estimated for fold 2
    ts2 = dict(ts, Y=ts["Y"].copy()); ts2["Y"][ts["fo"] == 2] = ts["Y"][ts["fo"] == 2][:, ::-1]
    y = np.full(len(ts["ctx"]["y"]), None, object); y[ts["rws"]] = PR.label_strings(ts2["Y"], ts["names"])
    ts2["ctx"] = dict(ts["ctx"], y=y)
    a, b = (x[x.fold == 2].reset_index(drop=True) for x in (N, CC.nested_calls(ts2, ["logistic"] * 5)))
    assert np.allclose(a.estimated, b.estimated) and (a.correct != b.correct).all()


def test_noise_is_rarely_called_at_high_precision():
    ts, _, _ = _setup(noise=50)
    N = CC.nested_calls(ts, ["logistic"] * 5)
    assert (N.estimated >= 0.9).mean() < 0.1


@pytest.mark.parametrize("name", ["logistic", "weighted views"])
def test_view_support_names_the_view_with_the_signal(name):
    ts, cv, lab = _setup()
    q = np.arange(320, 400); j = ts["names"].index("high"); tr = np.ones(len(ts["Y"]), bool)
    V = CC.view_support(ts, name, tr, q, j, cv)
    hi = lab[q] == "high"
    assert V["a"][hi].mean() > 0.2 and V["a"][hi].mean() > 5 * abs(V["b"][hi].mean() if "b" in V else 0)


def test_coverage_leaves_out_full_types_and_no_results():
    ids = [f"g{i}" for i in range(10)]
    T = {"lineage-specific": dict(sets={i: frozenset(["x"]) for i in range(10)}),
         "compartment": dict(sets={0: frozenset(["IMC"]), 1: frozenset(["IMC"])}),
         "calcium-responsive": dict(sets={2: frozenset(["not responsive"]), 3: frozenset(["calcium-responsive"])})}
    known = {t: set(d["sets"]) for t, d in T.items()}
    R = pd.DataFrame(dict(type=list(T), testable=True, significant=[True, True, False], n_candidates=[0, 8, 6]))
    GL = pd.DataFrame(dict(gene_id=["g4", "g5", "g6"], label_type=["compartment", "compartment", "calcium-responsive"],
                           estimated_precision=[0.9, 0.75, 0.9]))
    C, left = CC.coverage(T, known, ids, R, GL, {"odd": np.arange(10) % 2 == 1})
    C = C.set_index(["genes", "category"]); a = C.loc["all genes"]
    assert left == ["lineage-specific"]
    assert a.loc["location", "n_before"] == 2 and a.loc["location", "n_after"] == 3      # g5 is below 0.8
    assert a.loc["any category", "n_before"] == 3 and a.loc["any category", "n_after"] == 4   # g2 "no", g6 n.s.
    assert C.loc[("odd", "any category"), "n_genes"] == 5


def test_examples_drop_calls_the_annotation_already_states():
    class E:
        product = {"g1": "apicoplast protein", "g2": "hypothetical protein", "m": "thing"}; gene_name = {}
        def verdict(self, k, v, g, mw=()):
            from parascape.inference_findings import annotation_verdict
            return annotation_verdict(k, v, [(self.product[g], "IEA", "x")])
        def orthology(self, *a, **k): return ""
        domains_check = database = literature = orthology
    GL = pd.DataFrame(dict(gene_id=["g1", "g2"], label_type="compartment", label_class="apicoplast",
                           score=[0.99, 0.9], estimated_precision=[0.95, 0.9]))
    N = CC.novelty(GL, {"compartment": dict(sets={0: frozenset(["apicoplast"])})}, ["m"], E())
    assert dict(zip(N.gene_id, N.verdict)) == {"g1": "supported", "g2": "new"}
    assert list(CC.pick_examples(N).gene_id) == ["g2"]
