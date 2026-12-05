"""Expression views for clustering (parascape/expression_views.py): QC, collapsing, representations."""
import numpy as np
import pandas as pd
import pytest

from parascape import expression_views as EV


@pytest.fixture()
def toy():
    rng = np.random.default_rng(0)
    genes = [f"g{i}" for i in range(200)]
    base = rng.normal(5, 2, 200)
    cols, rows = {}, []
    # study A: WT and KO, 3 replicates each, deep; study B: control and treated, offset by +3 (a batch)
    for study, offset, conds in (("A", 0.0, ("WT", "KO")), ("B", 3.0, ("untreated", "treated"))):
        for c in conds:
            effect = np.where(np.arange(200) < 20, 2.0, 0.0) if c in ("KO", "treated") else 0.0
            for r in range(3):
                col = f"{study}|{c}_rep{r + 1}"
                cols[col] = base + offset + effect + rng.normal(0, 0.1, 200)
                rows.append({"column": col, "run": col, "study": study, "condition": EV.condition_key(f"{c}_rep{r + 1}"),
                             "read_count": 2e7, "parasite_reads": 5e6, "parasite_rate": 0.25, "host_share": 0.7})
    # a shallow run and a study of two runs, both to be dropped
    cols["A|WT_rep9"] = base + rng.normal(0, 0.1, 200)
    rows.append({"column": "A|WT_rep9", "run": "x", "study": "A", "condition": "WT", "read_count": 2e7,
                 "parasite_reads": 1e4, "parasite_rate": 0.0005, "host_share": 0.99})
    for r in range(2):
        cols[f"C|x_rep{r}"] = base + rng.normal(0, 0.1, 200)
        rows.append({"column": f"C|x_rep{r}", "run": "y", "study": "C", "condition": "x", "read_count": 2e7,
                     "parasite_reads": 5e6, "parasite_rate": 0.25, "host_share": 0.7})
    M = pd.DataFrame(cols, index=genes)
    R = pd.DataFrame(rows).set_index("column")
    return M, R


def test_condition_key_removes_replicate_numbers_only():
    assert EV.condition_key("KO_unstress_24h_array1") == "KO_unstress_24h"
    assert EV.condition_key("WT rep2") == "WT"
    assert EV.condition_key("day 3") == "day 3"


def test_qc_drops_shallow_runs_and_small_studies(toy):
    M, R = toy
    q = EV.qc(M, R)
    assert not q.loc["A|WT_rep9", "pass_depth"]
    assert not q.loc["C|x_rep0", "pass"]
    assert q.loc["A|KO_rep1", "pass"] and q.loc["A|KO_rep1", "replicate_r"] > 0.9


def test_qc_thresholds_are_parameters_and_keep_every_run(toy):
    """Item 125: every run stays in the table with its numbers; the thresholds only set the flags."""
    M, R = toy
    d = EV.qc(M, R)
    same = EV.qc(M, R, min_parasite_reads=EV.MIN_PARASITE_READS, min_replicate_r=EV.MIN_REPLICATE_R,
                 min_study_runs=EV.MIN_STUDY_RUNS)
    pd.testing.assert_frame_equal(d, same)
    assert len(d) == len(R)
    loose = EV.qc(M, R, min_parasite_reads=0, min_study_runs=1)
    assert loose.loc["A|WT_rep9", "pass_depth"] and loose.loc["C|x_rep0", "pass_study"]
    strict = EV.qc(M, R, min_replicate_r=1.01)
    assert not strict["pass_replicate"][strict["replicate_r"].notna()].any()


def test_replicates_collapse_and_representations(toy):
    M, R = toy
    q = EV.qc(M, R)
    C, cond = EV.condition_means(M, q)
    assert set(cond.index) == {"A|WT", "A|KO", "B|untreated", "B|treated"}
    assert (cond["runs"] == 3).all()
    ctl = EV.control_columns(cond)
    assert ctl == {"A": ["A|WT"], "B": ["B|untreated"]}
    gf = EV.gene_filter(C, cond)
    reps = EV.representations(M, q, C, cond, C.index, ctl)
    a2, b, c = reps["a2"][0], reps["b"][0], reps["c"][0]
    assert EV.study_variance(a2, cond) > 0.2            # the +3 batch of study B shows
    assert EV.study_variance(b, cond) < 1e-6            # centred within study: none left
    assert list(c.columns) == ["A|KO", "B|treated"]
    assert c.loc["g0"].round(1).tolist() == [2.0, 2.0] and abs(c.loc["g100"]).max() < 0.3
    assert np.allclose(reps["c"][1], 1.0)               # one contrast per study: weight 1 each
    assert len(gf) == 200


def test_matched_control_prefers_the_condition_that_shares_its_other_factors():
    cond = pd.DataFrame({"study": ["S"] * 4, "condition": ["KO_stress_24h", "KO_unstress_24h", "WT_unstress_24h",
                                                          "KO_unstress_48h"]},
                        index=["s1", "s2", "s3", "s4"])
    assert EV.matched_control("s1", ["s2", "s3", "s4"], cond) == ["s2"]


def test_an_exact_reference_wins_over_a_prefix_of_the_treated_conditions():
    cond = pd.DataFrame({"study": ["S"] * 3, "condition": ["cKd", "cKd_IAA", "cKd_IAA_24h"]},
                        index=["S|cKd", "S|cKd_IAA", "S|cKd_IAA_24h"])
    decisions = pd.DataFrame({"study": ["S"], "reference": ["ckd"]})
    assert EV.control_columns(cond, decisions) == {"S": ["S|cKd"]}


def test_median_mad_scores_each_condition_against_its_control_runs_with_a_floor(toy):
    M, R = toy
    q = EV.qc(M, R)
    C, cond = EV.condition_means(M, q)
    ctl = EV.control_columns(cond)
    m, scale = EV.representations(M, q, C, cond, C.index, ctl)["m"]
    assert list(m.columns) == ["A|KO", "B|treated"]       # control conditions are the reference, not features
    assert (m.loc[["g0", "g1"]] > 5).all().all()           # +2 log2 against a replicate spread of ~0.1
    assert m.loc["g100"].abs().max() < 3                    # no effect: within a few MADs
    assert abs(m.loc["g100", "B|treated"] - m.loc["g100", "A|KO"]) < 3   # the +3 batch of study B is gone
    assert np.abs(m.to_numpy()).max() <= EV.MAD_CLIP
    assert np.allclose(scale, 1.0)
    M2 = M.copy()
    M2.loc["g150"] = 4.0                                    # a constant gene: the floor keeps it finite and 0
    q2 = EV.qc(M2, R)
    C2, cond2 = EV.condition_means(M2, q2)
    m2 = EV.representations(M2, q2, C2, cond2, C2.index, ctl)["m"][0]
    assert np.isfinite(m2.loc["g150"]).all() and (m2.loc["g150"] == 0).all()
