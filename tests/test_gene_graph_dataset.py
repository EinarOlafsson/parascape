"""Item 136: the gene-graph dataset -- circularity, splits, dated-forward labels and the bundle round trip."""
from __future__ import annotations

import numpy as np
import pandas as pd

from parascape import gene_graph_dataset as G
from parascape import label_catalogue as LC


def _toy(n=60, seed=0):
    rng = np.random.default_rng(seed)
    ids = np.array([f"TGME49_{i:06d}" for i in range(n)], object)
    fam = np.array([f"OG{i // 2}" for i in range(n)], object)          # pairs of paralogs
    fin = np.isin(fam, [f"OG{i}" for i in range(0, n // 2, 5)])
    X = rng.normal(size=(n, 5)).astype(np.float32)
    X[0, 0] = np.nan
    cv = np.array(["esm", "esm", "fitness", "IP-MS / proximity", "IP-MS / proximity"], object)
    cn = np.array(["esm_0", "esm_1", "fit_invitro_hff", "n_proximity_partners", "n_ipms_partners"], object)
    cy = np.array([0.0, 0.0, 2016.0, np.nan, 2024.0])
    edges = {k: (np.arange(n - 1), np.arange(1, n), np.ones(n - 1, np.float32))
             for k in ("compartment", "comention", "coexpression", "ip_ms", "struct")}
    ly = {"compartment": np.nan, "comention": np.nan, "coexpression": 2019.0, "ip_ms": 2024.0, "struct": 0.0}
    gg = G.GeneGraph(ids, fam, fin, X, cv, cn, cy, edges, ly)
    y = np.array([["cytosol", "nucleus", "ER"][i % 3] for i in range(n)], object)
    y[::7] = None
    gg.labels["hyperLOPIT niche"] = G.Label(y, "categorical", LC.OBSERVED, "location")
    hf = np.where(np.arange(n) % 4 == 0, "host-facing", "other").astype(object)
    gg.labels["effect on host"] = G.Label(hf, "binary", LC.OBSERVED, "host-facing", True, "host-facing")
    gg.labels["KEGG pathway (copied by orthology)"] = G.Label(y.copy(), "categorical", LC.COPIED, "function")
    gg.lit_findings = pd.DataFrame({
        "gene_id": [ids[1], ids[1], ids[2], ids[3], ids[4], ids[4]],
        "kind": ["localisation", "localisation", "localisation", "host_facing", "phenotype", "host_facing"],
        "compartment": ["cytosol", "ER", "micronemes", None, None, None],
        "year": [2015.0, 2022.0, 2021.0, 2016.0, 2010.0, 2023.0]})
    return gg


def test_place_and_literature_layers_never_feed_their_labels():
    assert "compartment" in G.circular_layers("hyperLOPIT niche")
    assert "comention" in G.circular_layers("compartment (papers)")
    assert "compartment" not in G.circular_layers("enzymatic function (EC class)")
    assert "ip_ms" in G.circular_layers("interaction module (STRING, measured in Toxoplasma)")
    for layer in ("comention", "comention_ft", "structural_hole", "unwritten_interaction"):
        assert layer in G.circular_layers("dated: host-facing")


def test_allowed_drops_host_assay_counts_only_for_host_labels():
    gg = _toy()
    cols, layers = G.allowed(gg, "effect on host")
    assert not cols[list(gg.col_name).index("n_proximity_partners")]
    assert cols[list(gg.col_name).index("n_ipms_partners")]
    cols2, layers2 = G.allowed(gg, "hyperLOPIT niche")
    assert cols2.all() and "compartment" not in layers2 and "compartment" in layers


def test_leakage_audit_has_a_row_per_label_with_reasons():
    gg = _toy()
    a = G.leakage_audit(gg)
    assert set(a["label"]) == set(gg.labels)
    row = a.set_index("label").loc["hyperLOPIT niche"]
    assert "compartment:" in row["layers_left_out"] and row["group"] == "direct"
    assert a.set_index("label").loc["KEGG pathway (copied by orthology)", "group"] == "orthology"


def test_family_split_keeps_families_whole_and_heldout_is_disjoint():
    gg = _toy()
    f = G.family_folds(gg, n=3)
    assert (f[gg.fin] == -1).all()
    for fam in pd.unique(gg.fam[gg.dev]):
        assert len(set(f[gg.fam == fam])) == 1
    tasks = G.splits(gg, ["hyperLOPIT niche"], include=("held-out", "shuffled"))
    ho = tasks[0]
    assert not (ho.train & ho.test).any() and not (ho.test & gg.dev).any()
    sh = tasks[1]
    assert (sh.y[sh.test] == ho.y[ho.test]).all()            # test truth untouched
    assert sorted(map(str, sh.y[sh.train])) == sorted(map(str, ho.y[ho.train]))


def test_dated_forward_trains_before_and_tests_after_the_window():
    gg = _toy()
    d = G.dated_forward(gg, 2020)
    y, tr, te = d["dated: localisation (9 coarse)"]
    assert tr[1] and not te[1] and y[1] == "cytosol"          # first finding 2015 decides the label
    assert te[2] and y[2] == "apical secretory"
    yh, trh, teh = d["dated: host-facing"]
    assert trh[3] and yh[3] == "host-facing"
    assert teh[4] and yh[4] == "host-facing" and not trh[4]   # first host-facing finding after the window
    assert G.dated_layers(gg, 2020) == ["coexpression", "struct"]
    assert list(G.dated_columns(gg, 2020)) == [True, True, True, False, False]


def test_bundle_round_trip(tmp_path):
    gg = _toy()
    p = G.save(gg, str(tmp_path / "gg.npz"))
    back = G.load(p)
    assert (back.ids == gg.ids).all() and np.allclose(back.X, gg.X, equal_nan=True)
    assert set(back.edges) == set(gg.edges)
    for n, lab in gg.labels.items():
        assert list(back.labels[n].y) == list(lab.y)
        assert back.labels[n].pu == lab.pu and back.labels[n].group == lab.group
    assert np.isnan(back.layer_year["comention"]) and back.layer_year["struct"] == 0.0
    assert len(back.lit_findings) == len(gg.lit_findings)


def test_go_by_orthology_drops_domains_not_literature():
    c = G.circular_layers("GO: translation (copied by orthology)")
    assert "domain" in c and "comention" not in c
    assert "comention" in G.circular_layers("GO: host-cell invasion")
