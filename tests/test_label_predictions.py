"""Predicted labels and how far to trust them (parascape/label_predictions.py): pure functions."""
import numpy as np
import pandas as pd
import pytest

from parascape import cluster_all as CA
from parascape import label_predictions as LP


def _table():
    """Two genes x two label classes; gene a carries a known location the model got right."""
    return pd.DataFrame({
        "gene": ["a", "a", "b", "b", "c", "c"],
        "label": ["location", "host-facing", "location", "host-facing", "location", "host-facing"],
        "predicted": ["nucleus", "host-facing", "apicoplast", "not host-facing", "nucleus", "host-facing"],
        "confidence": [0.91, 0.30, 0.55, 0.05, 0.85, np.nan],
        "known": ["nucleus", None, "nucleus", None, None, "host-facing"],
        "supported_by": ["RNA levels 3.1x", "", "partners 2.0x", "", "", ""]})


def test_bands_and_words():
    assert list(LP.band_of([0.0, 0.19, 0.2, 0.85, 1.0, np.nan])) == [
        "0.0-0.2", "0.0-0.2", "0.2-0.4", "0.8-1.0", "0.8-1.0", ""]
    assert LP.in_words(0.908) == "about 9 in 10 right"
    assert LP.in_words(0.45) in ("about 4 in 10 right", "about 5 in 10 right")
    assert LP.in_words(0.02) == "fewer than 1 in 10 right"
    assert LP.in_words(0.99) == "nearly always right"
    assert LP.in_words(np.nan) == "unknown"


def test_benchmark_bands_are_the_e22_held_out_precision():
    b = LP.benchmark_precision()
    assert list(b["band"]) == list(LP.BAND_NAMES)
    assert list(b["precision"].round(2)) == [0.20, 0.28, 0.45, 0.65, 0.91]
    assert int(b.iloc[-1]["genes"]) == 337
    assert b["precision"].is_monotonic_increasing, "more confident calls are right more often"
    # 0.85 reads as about 9 in 10 right on held-out genes
    assert LP.in_words(LP.band_precision([0.85])[0]) == "about 9 in 10 right"


def test_held_out_precision_counts_only_labelled_genes_per_band():
    t = LP.held_out_precision(_table())
    top = t[t["band"] == "0.8-1.0"].iloc[0]
    mid = t[t["band"] == "0.4-0.6"].iloc[0]
    assert (top["genes"], top["right"], top["precision"]) == (1, 1, 1.0)
    assert (mid["genes"], mid["right"], mid["precision"]) == (1, 0, 0.0)
    empty = t[t["band"] == "0.6-0.8"].iloc[0]
    assert empty["genes"] == 0 and np.isnan(empty["precision"]), "an empty band is unknown, not 0"
    by = LP.held_out_precision(_table(), by_label=True)
    assert set(by["label"]) == {"location", "host-facing"} and len(by) == 10


def test_reading_filters_by_genes_label_and_confidence_and_keeps_your_order():
    r = LP.reading(_table(), genes=["b", "a"], products={"a": "kinase"})
    assert list(r.columns) == LP.COLUMNS
    assert list(r["gene"]) == ["b", "b", "a", "a"], "your genes in the order you gave them"
    assert r.loc[r["gene"] == "a", "product"].iloc[0] == "kinase"
    r = LP.reading(_table(), label="location", min_confidence=0.6)
    assert list(r["gene"]) == ["a", "c"] and (r["confidence"] >= 0.6).all()
    assert r.iloc[0]["how far to trust it"] == "about 9 in 10 right"
    assert r.iloc[0]["right on held-out genes"] == 0.91
    assert len(LP.reading(_table(), min_confidence=0.0)) == 6, "an unknown confidence counts as 0"
    assert len(LP.reading(_table(), min_confidence=0.01)) == 5


def test_sentences_call_predictions_probable_and_check_known_labels():
    s = LP.gene_sentences(LP.reading(_table(), genes=["a"]))
    assert len(s) == 1 and "probably host-facing" in s[0]
    assert "1 known label," in s[0] and "gets 1 right" in s[0]
    assert " is host-facing" not in s[0], "never phrased as a fact"


def test_labels_read_host_facing_against_observed_negatives_and_drop_unlearnable():
    n = 40
    nodes = pd.DataFrame({
        "gene_id": [f"g{i}" for i in range(n)],
        "orthogroup": ["OG1", "OG1"] + [""] * (n - 2),
        "lit_host_facing": ["True"] * 5 + ["False"] * (n - 5),
        "lit_n_papers": [1] * 10 + [0] * (n - 10),
        "cellcycle_phase": ["G1"] * n,                   # one value only: cannot be learned
        "lopit_unified": ["nucleus", "cytosol"] * 20,
        "lopit_prob_map": np.linspace(0, 1, n)})
    L = LP.prediction_labels(nodes)
    hf = pd.Series(L["host-facing (papers)"], dtype=object)
    assert hf.value_counts().to_dict() == {"host-facing": 5, "not host-facing": 5}
    assert hf.isna().sum() == n - 10, "unstudied genes are unknown, not negatives"
    assert "cell-cycle phase" not in L and "hyperLOPIT niche" in L
    assert "lopit_prob_map" in LP.circular_columns(nodes) and "lopit_unified" in LP.circular_columns(nodes)
    fam = LP.families(nodes)
    assert fam[0] == fam[1] == "OG1" and fam[2] == "self:g2"


def test_cache_is_used_once_computed_and_ignores_added_columns(tmp_path):
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(24)], "lopit_unified": ["x", "y", "z"] * 8})
    calls = []

    def fake(n, log=None):
        calls.append(1)
        return _table()

    a = LP.load_or_compute(nodes, folder=str(tmp_path), data_folder=str(tmp_path / "none"), compute_fn=fake)
    b = LP.load_or_compute(nodes.assign(kept_run_1=range(24)), folder=str(tmp_path),
                           data_folder=str(tmp_path / "none"), compute_fn=fake)
    assert len(calls) == 1 and len(a) == len(b) == 6
    LP.load_or_compute(nodes.assign(lopit_unified=["x", "x", "y"] * 8), folder=str(tmp_path),
                       data_folder=str(tmp_path / "none"), compute_fn=fake)
    assert len(calls) == 2, "a changed label is recomputed"


def test_a_shipped_table_is_used_only_when_it_covers_the_genes(tmp_path):
    nodes = pd.DataFrame({"gene_id": ["a", "b", "c"]})
    _table().to_parquet(tmp_path / LP.SHIPPED_NAME, index=False)
    t = LP.load_or_compute(nodes, folder=str(tmp_path / "c"), data_folder=str(tmp_path),
                           compute_fn=lambda n, log=None: pytest.fail("should read the shipped table"))
    assert len(t) == 6
    other = pd.DataFrame({"gene_id": ["a", "z"]})
    t = LP.load_or_compute(other, folder=str(tmp_path / "c"), data_folder=str(tmp_path),
                           compute_fn=lambda n, log=None: _table().head(2))
    assert len(t) == 2


def test_supporting_views_rank_by_times_chance_and_skip_unmeasured():
    s = CA.supporting_views({"transcript": np.array([3.0, 1.0, np.nan]),
                             "interaction": np.array([2.0, 1.2, np.nan]),
                             "esm": np.array([np.nan, 4.0, np.nan])})
    assert s[0] == "RNA levels 3.0x, partners 2.0x"
    assert s[1] == "protein language model 4.0x"
    assert s[2] == ""
    assert list(CA.supporting_views({}, n=2)) == ["", ""]


def test_chance_is_the_share_of_the_commonest_known_label():
    c = LP.chance(_table())
    assert c["location"] == 1.0 and c["host-facing"] == 1.0
    t = _table().assign(known=["nucleus", None, "cytosol", None, "nucleus", "host-facing"])
    assert abs(LP.chance(t)["location"] - 2 / 3) < 1e-9
