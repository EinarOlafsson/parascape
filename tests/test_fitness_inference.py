"""Item 135: function from the fitness screens. Synthetic checks of every step the paper numbers rest on."""
import gzip

import numpy as np
import pandas as pd
import pytest

from parascape import edge_layers as EL
from parascape import fitness_inference as FI


def planted(n=600, m=20, seed=0):
    """Profiles with a strong shared essentiality axis and one planted 10-gene module."""
    rng = np.random.default_rng(seed)
    ess = rng.normal(size=(n, 1))
    # conditions differ in how much essentiality costs: a constant offset would vanish in Pearson
    Z = ess * rng.uniform(0.5, 4, size=(1, m)) * 2 + rng.normal(size=(n, m))
    Z[:10] += rng.normal(size=(1, m)) * 2
    return Z


def test_robust_scale_centres_on_median_and_mad():
    X = pd.DataFrame({"a": [1.0, 2, 3, 4, 100, np.nan], "b": [0.0, 0, 0, 1, 1, 1]})
    S = FI.robust_scale(X)
    assert np.nanmedian(S["a"]) == pytest.approx(0)
    assert np.isnan(S["a"].iloc[-1]), "missing stays missing"
    assert np.isfinite(S["b"]).all(), "a 0/1 column (MAD 0) falls back to its SD"


def test_removing_the_essentiality_axis_separates_the_module_from_the_rest():
    Z = planted()
    for method in ("pc1", "whiten"):
        C = FI.correlation(FI.normalise(Z, method))
        inside = C[:10, :10][np.triu_indices(10, 1)].mean()
        outside = np.abs(C[10:, 10:][np.triu_indices(len(C) - 10, 1)]).mean()
        assert inside > 0.3 and outside < 0.3, method
    raw = FI.correlation(FI.normalise(Z, "raw"))
    assert np.abs(raw[10:, 10:][np.triu_indices(len(raw) - 10, 1)]).mean() > 0.5, \
        "the shared axis dominates raw profiles: unrelated genes correlate (or anti-correlate) strongly"


def test_methods_for_leaves_conditions_to_correlate():
    assert FI.methods_for(7) == ["raw", "pc1", "pc2", "pc3", "pc4", "whiten"]
    assert FI.methods_for(3) == ["raw", "whiten"]


def test_pair_benchmark_finds_planted_pairs_and_not_random_ones():
    Z = planted()
    C = FI.correlation(FI.normalise(Z, "pc1"))
    a, b = np.triu_indices(10, 1)
    rng = np.random.default_rng(1)
    rand = np.unique(np.sort(rng.integers(10, 600, (200, 2)), axis=1), axis=0)
    rand = rand[rand[:, 0] != rand[:, 1]]
    # a sparse set: the module's pairs among many other genes' pairs, as curated sets are
    T = FI.pair_benchmark(C, {"module": np.r_[np.c_[a, b], rand], "random": rand}, n_shuffle=5,
                          n_background=100_000).set_index("pair_set")
    assert T.loc["module", "fold_above_0.01"] > 2
    assert 0.5 < T.loc["random", "fold_auroc"] < 1.5


def test_the_null_shuffles_only_the_sets_own_genes():
    """Pairs among a set of genes that all share a strong profile must not look enriched just for that."""
    Z = planted()
    C = FI.correlation(FI.normalise(Z, "raw"))
    a, b = np.triu_indices(10, 1)
    T = FI.pair_benchmark(C, {"module": np.c_[a, b]}, n_shuffle=5, n_background=50_000).set_index("pair_set")
    assert T.loc["module", "fold_auroc"] == pytest.approx(1.0, abs=1e-9), \
        "a complete set shuffled among its own genes is the same set"


def test_berghei_mapping_keeps_one_to_one_groups_only(tmp_path):
    p = tmp_path / "g.txt.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("OG1: pber|PBANKA_1 pfal|PF3D7_1 tgon|TGME49_1\n")
        fh.write("OG2: pber|PBANKA_2 pber|PBANKA_3 pfal|PF3D7_2\n")
        fh.write("OG3: pfal|PF3D7_3\n")
    assert FI.berghei_to_falciparum(str(p)) == {"PBANKA_1": "PF3D7_1"}


def test_pf_matrix_marks_berghei_conditions_as_orthology():
    pfn = pd.DataFrame({"gene_id": ["PF3D7_1", "PF3D7_2"], "piggybac_mis": [0.1, 0.9], "piggybac_mfs": [-2, 0]})
    pg = pd.DataFrame({"gene_id": ["PBANKA_1"], "pgem_blood_value": [0.2]})
    Y, meta = FI.pf_matrix(pfn, pg, {"PBANKA_1": "PF3D7_1"})
    assert Y.loc["PF3D7_1", "pgem_blood_value"] == 0.2 and np.isnan(Y.loc["PF3D7_2", "pgem_blood_value"])
    row = meta.set_index("condition").loc["pgem_blood_value"]
    assert row["evidence"] == "orthology" and row["weight"] == 0.4
    assert meta.set_index("condition").loc["piggybac_mis", "evidence"] == "direct"


def test_tg_matrix_flips_the_macrophage_sign_and_skips_statistics():
    nodes = pd.DataFrame({"gene_id": ["g1", "g2"], "fit_ifng": [1.0, -1.0], "fit_glucose_dependence_fdr": [0.1, 0.2],
                          "fit_invitro_hff": [-3.0, 0.5]})
    X, meta = FI.tg_matrix(nodes)
    assert list(X["fit_ifng"]) == [-1.0, 1.0]
    assert "fit_glucose_dependence_fdr" not in X
    assert (meta.set_index("condition").loc["fit_glucose_dependence_fdr", "role"]).startswith("statistic")


def test_cofitness_edges_are_canonical_and_thresholded():
    C = np.array([[0, .95, .1], [.95, 0, .92], [.1, .92, 0]], dtype=np.float32)
    a, b, w = FI.cofitness_edges(C, np.array([5, 7, 9]), thr=0.9, kmax=2)
    assert set(zip(a, b)) == {(5, 7), (7, 9)} and (w >= 0.9).all()


def test_macro_auprc_binary_scores_the_positive_class():
    P = np.array([[0.9, 0.1], [0.2, 0.8], [0.7, 0.3], [0.1, 0.9]])
    y = np.array(["other", "host-facing", "other", "host-facing"], object)
    au, prev, per = FI.macro_auprc(P, y, ["other", "host-facing"], "binary", min_pos=1)
    assert au == pytest.approx(1.0) and prev == 0.5 and list(per) == ["host-facing"]


def test_above_floor_needs_every_shuffled_seed_beaten():
    assert FI.above_floor(0.5, [0.1, 0.2], 0.3)
    assert not FI.above_floor(0.5, [0.1, 0.6])
    assert not FI.above_floor(0.5, [0.1, 0.2], 0.12)


def test_recover_lift_is_accuracy_over_the_commonest_label():
    labels = np.array(["x", "x", "y", "y", "y"], object)
    known = np.ones(5, bool)
    r = EL.recover_lift(np.array([0, 2]), np.array([1, 3]), labels, known, 5)
    assert r["answered"] == 4 and r["accuracy"] == 1.0 and r["lift"] == pytest.approx(1 - 0.6)


def test_cofitness_layer_builds_v2_edges_from_the_genome_wide_conditions():
    """The shipped layer (Einar chose v2, 2026-12-11): a planted module of co-fit genes is joined."""
    rng = np.random.default_rng(3)
    cols = ["fit_invitro_hff", "fit_invivo_PE", "fit_invivo_lung", "fit_invivo_liver", "fit_invivo_spleen",
            "fit_lipid_rich_p8", "fit_no_glucose", "fit_density_low"]
    n = 300
    Z = rng.normal(size=(n, len(cols)))
    Z[:8] += rng.normal(size=(1, len(cols))) * 4
    nodes = pd.DataFrame(Z, columns=cols).assign(gene_id=[f"g{i}" for i in range(n)])
    a, b, w, thr, core = FI.cofitness_layer(nodes, quantile=0.002, kmax=5)
    assert set(core) == set(cols) and (a < b).all() and (w >= thr).all()
    inside = ((a < 8) & (b < 8)).sum()
    # 28 of 44,850 pairs are in the module (chance share 0.06 %); among the strongest edges they are common
    assert inside >= 10 and inside / len(a) > 100 * 28 / 44850, "the planted module is joined"


def test_build_graph_keeps_the_seven_screen_layer_reproducible():
    from parascape import build_graph as BG
    assert BG.edge_settings()["cofitness_profile"] == "v2"
    assert BG.edge_settings({"cofitness_profile": "v1_7screens"})["cofitness_profile"] == "v1_7screens"
    assert len(BG.FIT) == 7
