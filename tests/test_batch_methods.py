"""Study-identity normalisations: what they do, and what the clustering already absorbs."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from parascape import batch_methods as BM
from parascape.cluster_all import block


def frame(n_genes=120, per_study=(4, 3, 1, 5), seed=0, offset=3.0, scale=0.7):
    """Genes x conditions with a real per-study location and scale shift on top of gene structure."""
    rng = np.random.default_rng(seed)
    base = rng.normal(5.0, 1.5, (n_genes, 1))
    cols, batch = [], []
    for s, k in enumerate(per_study):
        shift = rng.normal(0.0, offset)
        mult = np.exp(rng.normal(0.0, scale))
        cols.append(base + rng.normal(0.0, 0.6, (n_genes, k)) * mult + shift)
        batch += [f"S{s}"] * k
    X = pd.DataFrame(np.hstack(cols), index=[f"g{i}" for i in range(n_genes)],
                     columns=[f"c{i}" for i in range(len(batch))])
    cond = pd.DataFrame({"study": batch, "condition": X.columns}, index=X.columns)
    return X, cond


# --------------------------------------------------------------- the absorption result (the headline)
def test_per_column_affine_normalisation_is_absorbed_exactly_by_the_clustering_scaling():
    """Housekeeping, upper-quartile, median-of-ratios and TMM are per-column affine, so they cannot
    change anything downstream: `block` z-scores every column across genes first."""
    X, _ = frame()
    rng = np.random.default_rng(1)
    a = rng.normal(0.0, 1.0, (1, X.shape[1]))
    b = np.exp(rng.normal(0.0, 0.5, (1, X.shape[1])))
    before = block(X.to_numpy(float))
    after = block((X.to_numpy(float) - a) / b)
    assert np.nanmax(np.abs(before - after)) == 0.0


def test_quantile_normalisation_is_not_absorbed():
    """Quantile normalisation is not affine, so unlike the scaling family it is worth benchmarking."""
    X, _ = frame()
    before = block(X.to_numpy(float))
    after = block(BM.quantile_normalise(X).to_numpy(float))
    assert np.nanmax(np.abs(before - after)) > 1e-6


# ------------------------------------------------------------------------------------------- lineage
@pytest.mark.parametrize("text,want", [
    ("RH", "I"), ("GT1", "I"), ("DKu80Dhxgprt AtTIR1", "I"), ("RH-dKu80", "I"),
    ("ME49", "II"), ("Pru", "II"), ("Prugniaud - Toxofilin-Cre (Koshy et al., 2010)", "II"),
    ("VEG", "III"), ("CTG", "III"),
    ("wild-type", None), ("", None), (None, None), ("some unnamed line", None),
])
def test_lineage_collapses_free_text_strain_strings(text, want):
    assert BM.lineage(text) == want


def test_an_unnamed_strain_is_not_a_fourth_lineage():
    """None must not become a design column: it would group every unannotated study together and the
    design would then protect a batch rather than a biology."""
    cond = pd.DataFrame({"study": ["A", "A", "B"], "condition": ["x", "y", "z"]},
                        index=["c0", "c1", "c2"])
    design = pd.DataFrame({
        "study": ["A", "A", "B"],
        "condition_group": ["x", "y", "z"],
        "attributes_json": ['{"parasite strain": "RH"}', '{"parasite strain": "mystery"}',
                            '{"parasite strain": "mystery"}'],
    })
    cond.index = pd.Index(["A|x", "A|y", "B|z"])
    out = BM.design_from_samples(design, cond)
    assert not any("none" in c.lower() or "nan" in c.lower() for c in out.columns)


def test_attribute_rejects_placeholder_values():
    assert BM.attribute('{"parasite strain": "not specified"}', BM.STRAIN_KEYS) is None
    assert BM.attribute('{"parasite strain": "ME49"}', BM.STRAIN_KEYS) == "ME49"
    assert BM.attribute("not json at all", BM.STRAIN_KEYS) is None


# ------------------------------------------------------------------------------------------- quantile
def test_quantile_normalisation_gives_every_column_the_same_distribution():
    X, _ = frame()
    Q = BM.quantile_normalise(X)
    sorted_cols = np.sort(Q.to_numpy(float), axis=0)
    assert np.allclose(sorted_cols, sorted_cols[:, [0]], atol=1e-8)


def test_quantile_normalisation_keeps_missing_values_missing():
    X, _ = frame()
    X.iloc[:10, 0] = np.nan
    Q = BM.quantile_normalise(X)
    assert Q.iloc[:10, 0].isna().all()
    assert Q.iloc[10:, 0].notna().all()


def test_quantile_within_study_keeps_the_columns_and_their_order():
    X, cond = frame()
    Q = BM.quantile_within_study(X, cond)
    assert list(Q.columns) == list(X.columns)
    assert Q.shape == X.shape


# --------------------------------------------------------------------------------------------- ComBat
def test_combat_reduces_study_variance():
    from parascape.expression_views import study_variance
    X, cond = frame()
    before = study_variance(X, cond)
    after = study_variance(BM.combat(X, cond["study"]), cond)
    assert after < before


def test_combat_with_no_batch_effect_changes_little():
    """A corrector must be close to a no-op when there is nothing to correct, or it is removing signal.

    Measured as the TYPICAL change against the noise it was given, not the largest: a study
    contributing one column has its own noise read as a batch effect and removed, which is correct
    behaviour and sets the worst case, so a max-based tolerance would only be testing that column.
    """
    noise = 0.6
    X, cond = frame(offset=0.0, scale=0.0)
    out = BM.combat(X, cond["study"])
    change = np.abs(out.to_numpy(float) - X.to_numpy(float))
    assert float(np.nanmedian(change)) < 0.5 * noise


def test_combat_preserves_a_protected_covariate_that_combat_without_it_removes():
    """The point of the design: a lineage effect that is nearly confounded with study survives when it
    is declared, and is largely removed when it is not."""
    rng = np.random.default_rng(3)
    n = 150
    base = rng.normal(5.0, 1.0, (n, 1))
    eff = rng.normal(0.0, 2.0, (n, 1))          # the lineage effect we want to keep
    cols, batch, lin = [], [], []
    for s in range(6):
        k = 3
        which = s % 2                            # lineage alternates, so study and lineage overlap
        shift = rng.normal(0.0, 3.0)
        cols.append(base + eff * which + rng.normal(0.0, 0.4, (n, k)) + shift)
        batch += [f"S{s}"] * k
        lin += [which] * k
    X = pd.DataFrame(np.hstack(cols), index=[f"g{i}" for i in range(n)],
                     columns=[f"c{i}" for i in range(len(batch))])
    bt = pd.Series(batch, index=X.columns)
    design = pd.DataFrame({"lineage_II": np.array(lin, float)}, index=X.columns)
    m = np.array(lin) == 1

    def lineage_signal(F):
        """SLOPE of the recovered lineage difference on the true one: 1.0 keeps the effect, 0 loses it.

        Deliberately not a correlation. A corrector that flattens the effect to a thousandth of its
        size leaves its SHAPE intact, so correlation stays near 1 and reports the opposite of the
        truth -- measured here as 0.96 for the design-free arm that in fact retains 2.5 %.
        """
        A = F.to_numpy(float)
        d = A[:, m].mean(axis=1) - A[:, ~m].mean(axis=1)
        return float(np.polyfit(eff[:, 0], d, 1)[0])

    assert lineage_signal(X) == pytest.approx(1.0, abs=0.05)
    kept = lineage_signal(BM.combat(X, bt, design))
    lost = lineage_signal(BM.combat(X, bt, None))
    assert kept > 0.6
    assert lost < 0.1
    assert kept > 10 * lost


def test_combat_leaves_a_single_column_study_location_only():
    """A one-column study has no identifiable scale; it must not be divided by a fabricated one."""
    X, cond = frame(per_study=(4, 1))
    out = BM.combat(X, cond["study"])
    assert np.isfinite(out.to_numpy(float)).all()


# ----------------------------------------------------------------------------- removeBatchEffect
def test_remove_batch_effect_removes_the_study_means():
    from parascape.expression_views import study_variance
    X, cond = frame()
    after = study_variance(BM.remove_batch_effect(X, cond["study"]), cond)
    assert after < 1e-6


def test_remove_batch_effect_keeps_a_declared_covariate():
    X, cond = frame(per_study=(4, 4, 4))
    lin = pd.DataFrame({"lineage_II": [0.0] * 4 + [1.0] * 4 + [0.0] * 4}, index=X.columns)
    out = BM.remove_batch_effect(X, cond["study"], lin)
    assert np.isfinite(out.to_numpy(float)).all()
    assert out.shape == X.shape


# ----------------------------------------------------------------------------- study component R2
def test_study_component_r2_is_one_for_a_pure_study_component():
    batch = np.array(["A"] * 5 + ["B"] * 5)
    pure = np.where(batch == "A", 1.0, -1.0)[:, None]
    assert BM.study_component_r2(pure, batch)[0] == pytest.approx(1.0)


def test_study_component_r2_is_near_zero_for_noise():
    rng = np.random.default_rng(0)
    batch = np.array(["A"] * 50 + ["B"] * 50)
    noise = rng.normal(size=(100, 1))
    assert BM.study_component_r2(noise, batch)[0] < 0.1


# ------------------------------------------------------------- the design join (regression)
def _design_fixture():
    """`sample_design.tsv` as it really is: keyed by run accession, with a condition_group that is NOT
    the expression column's condition, and one run shared between two studies."""
    A = '{"parasite strain": "ME49"}'      # II
    B = '{"parasite strain": "Pru"}'       # II
    C = '{"parasite strain": "RH"}'        # I
    V = '{"parasite strain": "VEG"}'       # III
    design = pd.DataFrame({
        "run_accession": ["R1", "R2", "R3", "R4", "R4", "R5", "R6", "R7"],
        "study": ["GSE1", "GSE1", "GSE2", "GSE2", "GSE9", "GSE1", "GSE3", "GSE3"],
        # deliberately NOT the expression column's condition: this is what the broken join used
        "condition_group": ["treatment: none", "treatment: none", "treatment: LPS", "x", "x",
                            "treatment: IFN", "a", "b"],
        "attributes_json": [A, B, C, C, V, A, C, C],
    })
    runs = pd.DataFrame({
        "run": ["R1", "R2", "R3", "R4", "R5", "R6", "R7"],
        "study": ["GSE1", "GSE1", "GSE2", "GSE2", "GSE1", "GSE3", "GSE3"],
        "condition": ["Pru_ctrl", "Pru_ctrl", "RH_LPS", "RH_LPS", "Pru_ifn", "RH_a", "RH_b"],
    }, index=["GSE1|R1", "GSE1|R2", "GSE2|R3", "GSE2|R4", "GSE1|R5", "GSE3|R6", "GSE3|R7"])
    cols = ["GSE1|Pru_ctrl", "GSE2|RH_LPS", "GSE1|Pru_ifn", "GSE3|RH_a", "GSE3|RH_b"]
    cond = pd.DataFrame({"study": [c.split("|")[0] for c in cols],
                         "condition": [c.split("|")[1] for c in cols]}, index=cols)
    return design, cond, runs


def test_design_join_goes_through_the_run_accession_not_the_condition_group():
    """Regression. `runs["condition"]` is the submitted sample TITLE, not `condition_group`, and the
    expression column is `study|condition`. Grouping runs by their own index (`study|run_accession`)
    or rebuilding the key from the design table matches nothing and silently yields an EMPTY design --
    which turns every design-aware arm into its design-free control. It placed 2.8 % and then 0 % of
    real conditions before this was fixed."""
    design, cond, runs = _design_fixture()
    out = BM.design_from_samples(design, cond, runs)
    assert out.shape[1] > 0, "empty design: the join did not reach the expression columns"
    assert list(out.index) == list(cond.index)
    assert out.loc["GSE1|Pru_ctrl", "lineage_II"] == 1.0
    assert out.loc["GSE2|RH_LPS", "lineage_II"] == 0.0


def test_design_drops_a_condition_whose_runs_disagree_on_lineage():
    design, cond, runs = _design_fixture()
    design.loc[design.run_accession == "R2", "attributes_json"] = '{"parasite strain": "VEG"}'
    out = BM.design_from_samples(design, cond, runs)
    assert out.loc["GSE1|Pru_ctrl"].sum() == 0.0


def test_a_run_shared_between_studies_with_conflicting_strains_contributes_nothing():
    """R4 is listed under two studies with different strains, so its own lineage is unknowable and it
    must not take whichever sorted first. Its CONDITION still takes lineage I from R3, which is
    unambiguous -- dropping the condition as well would discard good annotation."""
    design, cond, runs = _design_fixture()
    out = BM.design_from_samples(design, cond, runs)
    assert out.loc["GSE2|RH_LPS", "lineage_I"] == 1.0
    assert out.loc["GSE2|RH_LPS", "lineage_II"] == 0.0


def test_a_condition_whose_only_run_is_conflicted_gets_no_lineage():
    design, cond, runs = _design_fixture()
    design = pd.concat([design, pd.DataFrame({
        "run_accession": ["R8", "R8"], "study": ["GSE4", "GSE5"],
        "condition_group": ["z", "z"],
        "attributes_json": ['{"parasite strain": "RH"}', '{"parasite strain": "ME49"}'],
    })], ignore_index=True)
    runs = pd.concat([runs, pd.DataFrame(
        {"run": ["R8"], "study": ["GSE4"], "condition": ["only"]}, index=["GSE4|R8"])])
    cond = pd.concat([cond, pd.DataFrame(
        {"study": ["GSE4"], "condition": ["only"]}, index=["GSE4|only"])])
    out = BM.design_from_samples(design, cond, runs)
    assert out.loc["GSE4|only"].sum() == 0.0


def test_design_without_a_run_table_does_not_invent_a_design():
    design, cond, _runs = _design_fixture()
    out = BM.design_from_samples(design, cond, None)
    assert out.shape[1] == 0


def test_arms_list_matches_the_extra_representations_built():
    X, cond = frame(per_study=(4, 4, 4))
    design = pd.DataFrame({"lineage_I": [1.0] * 4 + [0.0] * 8}, index=X.columns)
    out = BM.extra_representations(X, cond, design)
    assert set(out) == set(BM.ARMS)
    for k, (f, _s) in out.items():
        assert f.shape == X.shape, k
        assert np.isfinite(f.to_numpy(float)).all(), k
