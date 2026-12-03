"""The cluster-against-axis engine: the three rules it exists to enforce."""
import numpy as np
import pandas as pd
import pytest

from parascape import cluster_axis as CA


@pytest.fixture
def world():
    """600 genes, a moved cluster, an untouched cluster, and a cluster nobody measured."""
    rng = np.random.default_rng(0)
    genes = [f"G{i:04d}" for i in range(600)]
    expression = pd.Series(rng.lognormal(size=600), index=genes)
    axis = pd.Series(rng.normal(scale=1.0, size=600), index=genes)
    moved = genes[:40]
    axis.loc[moved] = axis.loc[moved] + 6.0          # a real, large effect
    markers = {
        "moved": moved,
        "quiet": genes[100:140],
        "barely_measured": [f"UNSEEN{i}" for i in range(38)] + genes[200:202],
    }
    return markers, axis, expression


def test_a_moved_cluster_is_found(world):
    markers, axis, expression = world
    res = CA.test_clusters_against_axis(markers, axis, expression, n_null=300, axis_name="drug")
    assert "moved" in res.reached
    assert res.table.loc["moved", "q"] < 0.05


def test_an_untouched_cluster_is_not_reported_as_reached(world):
    markers, axis, expression = world
    res = CA.test_clusters_against_axis(markers, axis, expression, n_null=300)
    assert "quiet" not in res.reached
    assert bool(res.table.loc["quiet", "testable"]) is True


def test_a_cluster_the_axis_did_not_measure_is_unknown_not_zero(world):
    """The rule that matters most: an empty cell must not mean two different things."""
    markers, axis, expression = world
    res = CA.test_clusters_against_axis(markers, axis, expression, n_null=200)
    row = res.table.loc["barely_measured"]
    assert bool(row["testable"]) is False
    assert bool(row["reaches"]) is False
    assert np.isnan(row["observed"]) and np.isnan(row["q"])
    assert "barely_measured" in res.unknown
    assert "markers are in the axis" in row["reason"]


def test_every_tested_cluster_carries_a_detection_limit(world):
    markers, axis, expression = world
    res = CA.test_clusters_against_axis(markers, axis, expression, n_null=300)
    tested = res.table[res.table["testable"].to_numpy(dtype=bool)]
    assert len(tested) >= 2
    assert (tested["detection_limit"] > 0).all()
    assert tested["over_detection_limit"].notna().all()


def test_the_null_is_matched_on_size_and_expression_not_on_category_size():
    """A small set of highly expressed genes must not win by being small and bright."""
    rng = np.random.default_rng(1)
    genes = [f"G{i:04d}" for i in range(500)]
    expression = pd.Series(np.linspace(0.01, 100.0, 500), index=genes)
    # the axis is a pure function of expression: brighter genes move more, for everyone
    axis = pd.Series(np.log1p(expression.to_numpy()), index=genes)
    bright = genes[-20:]                       # small AND the brightest
    res = CA.test_clusters_against_axis({"bright": bright}, axis, expression, n_null=400)
    # matched on expression, the brightest genes are compared with other bright genes, so this
    # is NOT an effect. An unmatched null would call it one.
    assert "bright" not in res.reached


def test_a_cluster_with_no_shared_genes_raises_rather_than_scoring_nothing():
    axis = pd.Series([1.0, 2.0], index=["A", "B"])
    expression = pd.Series([1.0, 2.0], index=["X", "Y"])
    with pytest.raises(ValueError, match="share no genes"):
        CA.test_clusters_against_axis({"c": ["A"]}, axis, expression)


def test_direction_can_be_asked_for_instead_of_size(world):
    markers, axis, expression = world
    signed = CA.test_clusters_against_axis(markers, axis, expression, n_null=300, absolute=False)
    assert signed.table.loc["moved", "observed"] > signed.table.loc["moved", "null_mean"]


def test_the_summary_names_all_three_outcomes(world):
    markers, axis, expression = world
    res = CA.test_clusters_against_axis(markers, axis, expression, n_null=200, axis_name="BKI-1708")
    text = res.summary()
    assert "BKI-1708" in text
    assert "not measured well enough" in text


def test_correction_is_applied_across_clusters(world):
    markers, axis, expression = world
    res = CA.test_clusters_against_axis(markers, axis, expression, n_null=300)
    tested = res.table[res.table["testable"].to_numpy(dtype=bool)]
    assert (tested["q"] >= tested["p"] - 1e-9).all(), "a corrected value is never below its raw one"


def test_an_unmatchable_set_says_why_rather_than_claiming_an_effect():
    """A set at the edge of the expression range cannot be matched, and must say so."""
    rng = np.random.default_rng(2)
    genes = [f"G{i:04d}" for i in range(500)]
    expression = pd.Series(np.linspace(0.01, 100.0, 500), index=genes)
    axis = pd.Series(np.log1p(expression.to_numpy()), index=genes)
    res = CA.test_clusters_against_axis({"bright": genes[-20:]}, axis, expression, n_null=300)
    row = res.table.loc["bright"]
    assert bool(row["testable"]) is True, "it WAS measured; the problem is the matching"
    assert bool(row["expression_matched"]) is False
    assert bool(row["reaches"]) is False
    assert "expression" in row["reason"]
    assert any("could not be centred" in n for n in res.notes)


def test_a_set_in_the_middle_of_the_range_is_matched_fine():
    rng = np.random.default_rng(3)
    genes = [f"G{i:04d}" for i in range(500)]
    expression = pd.Series(np.linspace(0.01, 100.0, 500), index=genes)
    axis = pd.Series(rng.normal(size=500), index=genes)
    res = CA.test_clusters_against_axis({"middle": genes[240:280]}, axis, expression, n_null=300)
    assert bool(res.table.loc["middle", "expression_matched"]) is True


# ----------------------------------------------- markers out of a block of cluster averages

@pytest.fixture
def block():
    """Four genes: one specific to each of two clusters, one flat, one measured in neither."""
    return pd.DataFrame({
        "gene_id": ["SPEC_A", "SPEC_B", "FLAT", "ABSENT"],
        "c_A": [10.0, 1.0, 4.0, np.nan],
        "c_B": [1.0, 12.0, 4.1, 3.0],
    })


def test_a_gene_marks_the_cluster_it_is_highest_in(block):
    out = CA.markers_from_blocks(block, {"A": "c_A", "B": "c_B"})
    assert out["A"] == ["SPEC_A"]
    assert out["B"] == ["SPEC_B"]


def test_a_gene_expressed_evenly_marks_nothing(block):
    """The rule that stops every gene becoming a marker of whichever cluster is highest."""
    out = CA.markers_from_blocks(block, {"A": "c_A", "B": "c_B"})
    assert "FLAT" not in out["A"] + out["B"]


def test_a_cluster_with_no_gene_of_its_own_is_present_and_empty():
    frame = pd.DataFrame({"gene_id": ["x", "y"], "c_A": [1.0, 1.0], "c_B": [5.0, 6.0]})
    out = CA.markers_from_blocks(frame, {"A": "c_A", "B": "c_B"})
    assert out["A"] == [], "nothing marks it is a result, not a missing key"
    assert set(out["B"]) == {"x", "y"}


def test_markers_are_ordered_by_how_specific_they_are():
    frame = pd.DataFrame({"gene_id": ["weak", "strong"], "c_A": [2.0, 50.0], "c_B": [1.0, 1.0]})
    out = CA.markers_from_blocks(frame, {"A": "c_A", "B": "c_B"}, top=2)
    assert out["A"] == ["strong", "weak"]


def test_one_cluster_column_is_refused_because_there_is_no_runner_up(block):
    with pytest.raises(ValueError, match="runner-up"):
        CA.markers_from_blocks(block, {"A": "c_A"})


def test_a_column_that_is_not_there_is_named(block):
    with pytest.raises(ValueError, match="c_Z"):
        CA.markers_from_blocks(block, {"A": "c_A", "Z": "c_Z"})


def test_the_block_and_the_axis_meet_end_to_end(block):
    """The whole mechanism in five lines: a published cluster block, a contrast, an answer."""
    rng = np.random.default_rng(4)
    genes = [f"G{i:04d}" for i in range(400)]
    frame = pd.DataFrame({"gene_id": genes,
                          "c_A": rng.lognormal(size=400) + 1.0,
                          "c_B": rng.lognormal(size=400) + 1.0})
    frame.loc[:59, "c_A"] = frame.loc[:59, "c_A"] + 30.0        # 60 genes mark cluster A
    markers = CA.markers_from_blocks(frame, {"A": "c_A", "B": "c_B"})
    assert len(markers["A"]) >= 30
    expression = pd.Series(frame[["c_A", "c_B"]].mean(axis=1).to_numpy(), index=genes)
    axis = pd.Series(rng.normal(size=400), index=genes)
    axis.loc[markers["A"]] = axis.loc[markers["A"]] + 5.0       # the treatment hits cluster A
    res = CA.test_clusters_against_axis(markers, axis, expression, n_null=300, axis_name="a drug")
    assert "A" in res.reached


# ------------------------------------------------------- markers from the cells (Einar, 2026-12-03)
def _two_cluster_cells(seed: int = 7, n_genes: int = 120):
    """A tiny log-normalised matrix where 20 genes are genuinely higher in cluster a."""
    rng = np.random.default_rng(seed)
    X = rng.lognormal(mean=0.0, sigma=0.4, size=(200, n_genes)).astype("float32")
    y = np.array(["a"] * 100 + ["b"] * 100, dtype=object)
    X[:100, :20] += 4.0
    return X, [f"G{i:03d}" for i in range(n_genes)], y


def test_markers_one_vs_rest_finds_the_planted_genes_and_nothing_else():
    X, genes, y = _two_cluster_cells()
    sets, table = CA.markers_one_vs_rest(X, genes, y)
    assert set(sets["a"]) >= set(genes[:20])
    assert not set(sets["b"]) & set(genes[:20])
    assert len(table) == 2 * len(genes)
    assert table.loc[table["gene_id"].isin(genes[:20]) & (table["cluster"] == "a"),
                     "log2_fold_change"].min() > 0


def test_the_gene_block_size_changes_nothing_but_the_memory():
    """The blocks exist to keep the peak memory down; two block sizes must give one answer."""
    X, genes, y = _two_cluster_cells()
    whole, _ = CA.markers_one_vs_rest(X, genes, y, block=len(genes))
    pieces, _ = CA.markers_one_vs_rest(X, genes, y, block=17)
    assert whole == pieces


def test_a_cluster_too_small_to_test_comes_back_empty_not_absent():
    X, genes, y = _two_cluster_cells()
    y = y.copy()
    y[:5] = "tiny"                       # five cells: no marker list, but the cluster is still named
    sets, _ = CA.markers_one_vs_rest(X, genes, y, min_cells=20)
    assert sets["tiny"] == [] and "tiny" in sets


def test_markers_refuse_mismatched_input():
    X, genes, y = _two_cluster_cells()
    with pytest.raises(ValueError, match="labels for"):
        CA.markers_one_vs_rest(X, genes, y[:10])
    with pytest.raises(ValueError, match="gene names for"):
        CA.markers_one_vs_rest(X, genes[:5], y)
    with pytest.raises(ValueError, match="two or more clusters"):
        CA.markers_one_vs_rest(X, genes, np.array(["a"] * len(y), dtype=object))


def test_the_cells_and_the_axis_meet_end_to_end():
    """Markers straight from the cells, then a treatment that hits one cluster.

    The plant is balanced -- the twenty genes go UP in cluster a and DOWN in cluster b by the same
    amount -- so the marker set sits in the middle of the expression range and can be matched. A
    marker set made of the brightest genes in the matrix cannot be, and the axis test says so
    instead of scoring it, which is the behaviour the next test pins down.
    """
    rng = np.random.default_rng(11)
    scale = np.linspace(0.5, 20.0, 600).astype("float32")      # a real expression range
    X = (rng.lognormal(mean=0.0, sigma=0.3, size=(200, 600)) * scale).astype("float32")
    y = np.array(["a"] * 100 + ["b"] * 100, dtype=object)
    X[:100, 250:270] *= 1.6                                    # the plant sits mid-range
    genes = [f"G{i:03d}" for i in range(600)]
    sets, _ = CA.markers_one_vs_rest(X, genes, y)
    expression = pd.Series(X.mean(0), index=genes)
    axis = pd.Series(rng.normal(size=len(genes)), index=genes)
    axis.loc[sets["a"]] += 6.0
    res = CA.test_clusters_against_axis(sets, axis, expression, n_null=300, axis_name="a drug",
                                        min_measured=10)
    assert "a" in res.reached


def test_a_marker_set_of_the_brightest_genes_is_refused_rather_than_scored():
    """The markers of a cluster are often the brightest genes in the matrix, and then no matched
    set can be drawn above them. The axis test must say that, not hand the cluster an effect."""
    X, genes, y = _two_cluster_cells()
    sets, _ = CA.markers_one_vs_rest(X, genes, y)
    expression = pd.Series(X.mean(0), index=genes)
    axis = pd.Series(np.random.default_rng(3).normal(size=len(genes)), index=genes)
    res = CA.test_clusters_against_axis(sets, axis, expression, n_null=200, min_measured=10)
    assert res.table.loc["a", "testable"]
    assert not res.table.loc["a", "expression_matched"]
    assert "a" not in res.reached
    assert any("told from expression" in n for n in res.notes)
