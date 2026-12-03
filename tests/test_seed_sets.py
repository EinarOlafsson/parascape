"""The seed-set ranking: every rule on small made-up data, including the ones that must NOT happen."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from parascape import seed_sets as SS


def toy(n=120, seed=0):
    """A universe where genes 0-4 share one corner of two views, and genes 5-9 another.

    Genes 0-4 also share a host partner and the motif; genes 100+ are measured by one view only, so
    the "a channel that cannot measure a gene is left out" rule is exercised.
    """
    rng = np.random.default_rng(seed)
    ids = [f"G{i:03}" for i in range(n)]
    A = rng.normal(size=(n, 6))
    A[:5] += 8.0
    A[5:10] -= 8.0
    B = rng.normal(size=(n, 4))
    B[:5] += 6.0
    B[100:] = np.nan                                   # view B does not measure the tail
    nodes = pd.DataFrame({
        "gene_id": ids,
        "product": [f"product {i}" for i in range(n)],
        "compartment": ["dense granules"] * 10 + ["cytosol"] * (n - 10),
        "lopit_unified": ["apical_secretory"] * 10 + ["nucleus"] * (n - 10),
        "compartment_best": ["dense granules"] * 10 + ["cytosol"] * (n - 10),
        "dtm_class": ["SP"] * 10 + ["GLOB"] * (n - 10),
        "has_signal_peptide": [1] * 10 + [0] * (n - 10),
        "pvm_proximity_positive": [1.0] * 6 + [0.0] * (n - 6),
        "lit_host_facing": [True] * 8 + [None] * (n - 8),
        "n_ipms_partners": rng.integers(0, 5, n).astype(float),
        "n_crosslink_partners": rng.integers(0, 5, n).astype(float),
    }).set_index(pd.Index(ids))
    edges = pd.DataFrame({"gene_id": ["G000", "G001", "G002", "G003", "G050"],
                          "host_id": ["Q1", "Q1", "Q1", "Q2", "Q9"],
                          "host_name": ["TSG101", "TSG101", "TSG101", "ALIX", "OTHER"]})
    seqs = {g: ("M" * 30 + ("PTAP" if i < 6 else "AAAA") + "A" * 60) for i, g in enumerate(ids)}
    calls = pd.DataFrame({"gene": ids, "label": "host-facing (papers)",
                          "predicted": ["host-facing"] * 20 + ["not host-facing"] * (n - 20),
                          "confidence": [0.9] * 20 + [0.9] * (n - 20)})
    return SS.Inputs(ids=ids, views={"A": A, "B": B}, nodes=nodes, host_edges=edges,
                     sequences=seqs, label_calls=calls)


# ------------------------------------------------------------------------------- the pool filter
def test_no_required_label_keeps_everyone():
    inp = toy()
    keep, note, counts = SS.label_pool(inp)
    assert keep.all() and counts == {} and "every gene" in note


def test_required_label_restricts_the_pool_and_is_counted():
    inp = toy()
    keep, note, counts = SS.label_pool(inp, ("host-facing",))
    assert int(keep.sum()) == 20                       # 8 recorded, the rest predicted at 0.9
    assert counts["host-facing"]["known"] == 8
    assert counts["host-facing"]["either"] == 20
    assert "20" in note and "add nothing" in note


def test_required_label_is_a_filter_not_a_bonus():
    """A gene carrying the label must not score higher for carrying it: inside the pool the ranking
    is the same as the ranking of those genes without the filter."""
    inp = toy()
    free = SS.rank_candidates(["G000", "G001", "G002"], "set", inp, draws=20, control_draws=0)
    kept = SS.rank_candidates(["G000", "G001", "G002"], "set", inp, require_labels=("host-facing",),
                              draws=20, control_draws=0)
    pool = set(kept.all_scores["gene_id"])
    a = [g for g in free.all_scores["gene_id"] if g in pool]
    b = list(kept.all_scores["gene_id"])
    assert a[:5] == b[:5]


def test_a_label_nothing_carries_empties_the_pool():
    inp = toy()
    keep, _note, _c = SS.label_pool(inp, ("a label no gene has",))
    assert not keep.any()


# ------------------------------------------------------------------------------- the channels
def test_behaviour_finds_the_corner_and_leaves_unmeasured_genes_out_of_their_own_mean():
    inp = toy()
    score, per = SS.behaviour(inp, inp.rows(["G000", "G001"]))
    assert set(per) == {"A", "B"}
    assert np.isnan(per["B"][110])                     # view B does not measure the tail
    assert np.isfinite(score[110])                     # but view A does, so the gene is still scored
    assert score[2] > score[60] and score[3] > score[60]
    assert score[7] < score[2]                         # the other corner is not this corner


def test_behaviour_needs_a_view_that_measures_a_seed():
    inp = toy()
    inp.views = {"B": inp.views["B"]}
    score, per = SS.behaviour(inp, inp.rows(["G110"]))  # the seed is in the tail B cannot measure
    assert not per and np.isnan(score).all()


def test_host_edges_score_shared_partners_and_named_targets():
    inp = toy()
    score, why = SS.host_edge_score(inp, inp.rows(["G000"]), host_targets=("Q2",))
    assert score[1] == 1 and "shared with the seeds" in why[1]
    assert score[3] == 1                               # Q2 is shared with no seed but is named
    assert "reaches ALIX" in why[3]
    assert score[50] == 0 and score[60] == 0


def test_a_motif_no_seed_carries_weighs_nothing():
    inp = toy()
    with_motif, table = SS.motif_score(inp, inp.rows(["G000", "G001"]), SS.MOTIFS)
    assert table.loc[table["motif"].str.startswith("PTAP"), "seed_share"].iloc[0] == 1.0
    assert table.loc[table["motif"].str.startswith("YPXnL"), "seeds"].iloc[0] == 0
    assert with_motif[2] > with_motif[60]
    # seeds that carry neither motif: every motif weighs nothing, so no gene is separated
    flat, _t = SS.motif_score(inp, inp.rows(["G060", "G061"]), SS.MOTIFS)
    assert np.allclose(flat, 0.0)


def test_motifs_need_sequences():
    inp = toy()
    inp.sequences = None
    score, table = SS.motif_score(inp, inp.rows(["G000"]), SS.MOTIFS)
    assert np.isnan(score).all() and not len(table)


def test_location_shares_the_seed_consensus():
    inp = toy()
    score, why = SS.location_score(inp, inp.rows(["G000", "G001", "G002"]))
    assert score[5] > score[60]
    assert "compartment dense granules" in why[5]


# ------------------------------------------------------------------------------- combining
def test_combine_ignores_channels_that_cannot_measure_a_gene():
    pool = np.ones(4, bool)
    full = {"behaviour": np.array([1.0, 2.0, 3.0, 4.0]), "location": np.array([1.0, 2.0, 3.0, 4.0])}
    half = {"behaviour": np.array([1.0, 2.0, 3.0, 4.0]),
            "location": np.array([np.nan, np.nan, np.nan, np.nan])}
    a, _ = SS.combine(full, pool)
    b, _ = SS.combine(half, pool)
    assert np.allclose(a, b)                           # one channel missing is not a zero


def test_combine_scores_nothing_outside_the_pool():
    pool = np.array([True, True, False, False])
    out, _per = SS.combine({"behaviour": np.arange(4.0)}, pool)
    assert np.isfinite(out[:2]).all() and np.isnan(out[2:]).all()


def test_a_flat_channel_gives_no_order():
    pool = np.ones(5, bool)
    out, per = SS.combine({"behaviour": np.ones(5)}, pool)
    assert np.allclose(per["behaviour"], 0.5)


# ------------------------------------------------------------------------------- the null
def test_matched_draws_match_the_covariate_and_never_draw_a_member():
    v = np.arange(200.0)                               # five bins of forty
    pool = np.ones(200, bool)
    members = np.array([0, 1, 2])
    D = SS.matched_draws({"v": v}, members, pool, draws=50, seed=0, min_cell=5)
    assert D.shape == (50, 3)
    assert not np.isin(D, members).any()
    assert (v[D] < 40).all()                           # drawn from the members' own bin only


def test_matched_draws_relax_rather_than_return_nothing():
    v = np.arange(40.0)
    pool = np.ones(40, bool)
    D = SS.matched_draws({"v": v, "w": v[::-1]}, np.array([0]), pool, draws=5, seed=0, min_cell=30)
    assert D.shape == (5, 1) and (D != 0).all()


def test_matched_draws_stay_inside_the_pool():
    pool = np.zeros(50, bool)
    pool[:10] = True
    D = SS.matched_draws({"v": np.arange(50.0)}, np.array([0, 1]), pool, draws=10, seed=0)
    assert (D < 10).all()


def test_bh_is_monotone_and_keeps_nan():
    q = SS.bh([0.001, 0.01, 0.5, np.nan])
    assert np.isnan(q[3]) and q[0] <= q[1] <= q[2] <= 1.0


# ------------------------------------------------------------------------------- the ranking
def test_rank_candidates_finds_the_rest_of_the_corner():
    inp = toy()
    r = SS.rank_candidates(["G000", "G001", "G002"], "corner", inp, n=10, draws=60, control_draws=10)
    assert r.seeds == ["G000", "G001", "G002"] and not r.seeds_missing
    top = list(r.candidates["gene_id"])[:3]
    assert "G003" in top and "G004" in top
    assert not r.candidates["is_seed"].any()           # a seed is never its own candidate
    assert r.candidates["P"].iloc[0] < 0.2
    assert (r.candidates["q"] >= r.candidates["P"]).all()
    assert r.pool_size == r.universe == 120


def test_rank_candidates_names_seeds_it_does_not_hold():
    inp = toy()
    r = SS.rank_candidates(["G000", "G001", "NOT_A_GENE"], "corner", inp, draws=10, control_draws=0)
    assert r.seeds_missing == ["NOT_A_GENE"]
    assert any("NOT_A_GENE" in n for n in r.notes)


def test_rank_candidates_refuses_a_seed_set_it_cannot_read():
    inp = toy()
    with pytest.raises(ValueError, match="none of the seeds"):
        SS.rank_candidates(["nope"], "corner", inp, draws=5, control_draws=0)


def test_a_seed_kept_in_the_pool_even_against_the_filter():
    """A seed that fails a required label must still be readable, or leave-one-out cannot run."""
    inp = toy()
    r = SS.rank_candidates(["G000", "G110"], "mixed", inp, require_labels=("host-facing",),
                           draws=10, control_draws=0)
    assert set(r.leave_one_out["gene_id"]) == {"G000", "G110"}


def test_leave_one_out_recovers_a_real_set_and_not_a_made_up_one():
    inp = toy()
    real = SS.leave_one_out(inp, inp.rows(["G000", "G001", "G002", "G003", "G004"]))
    fake = SS.leave_one_out(inp, inp.rows(["G050", "G061", "G072", "G083", "G094"]))
    assert len(real) == 5 and real["beats_pool"].mean() > 0.9
    assert real["beats_pool"].mean() > fake["beats_pool"].mean()


def test_leave_one_out_never_ranks_a_seed_against_its_own_set():
    inp = toy()
    L = SS.leave_one_out(inp, inp.rows(["G000", "G001", "G002"]))
    assert (L["of"] == 118).all()                      # 120 genes less the two seeds left in


def test_leave_one_out_is_empty_with_one_seed():
    inp = toy()
    assert not len(SS.leave_one_out(inp, inp.rows(["G000"])))


def test_shuffled_seed_control_is_worse_than_a_real_set():
    inp = toy()
    r = SS.rank_candidates(["G000", "G001", "G002", "G003"], "corner", inp, draws=40,
                           control_draws=25)
    s = r.shuffled_seeds
    assert s["draws"] >= 15
    assert s["observed"] > s["q95"]
    assert s["P"] < 0.1


def test_summary_says_a_single_seed_is_a_shortlist():
    inp = toy()
    r = SS.rank_candidates(["G000"], "one", inp, draws=10, control_draws=0)
    assert "shortlist to test, not a finding" in r.summary()
    assert not len(r.leave_one_out)


def test_write_puts_every_table_and_the_note_in_the_folder(tmp_path):
    inp = toy()
    r = SS.rank_candidates(["G000", "G001", "G002"], "ESCRT like", inp, motifs=SS.MOTIFS, n=5,
                           draws=20, control_draws=5)
    out = SS.write(r, str(tmp_path))
    assert set(out) >= {"candidates", "all_scores", "leave_one_out", "summary", "motifs"}
    for path in out.values():
        assert path.startswith(str(tmp_path)) and "escrt_like" in path
    text = open(out["summary"]).read()
    assert "# ESCRT like" in text and "G003" in text and "Motifs" in text


# ------------------------------------------------------------------------------- how well it matched
def test_matched_cells_say_when_nothing_in_the_pool_is_alike():
    # v and w run together for every gene but gene 0, which is top of one and bottom of the other:
    # its joint cell is empty, so the match must relax rather than pretend
    v = np.arange(200.0)
    w = np.arange(200.0)
    v[0], w[0] = 199.0, 0.0
    pool = np.ones(200, bool)
    C = SS.matched_cells({"v": v, "w": w}, np.array([0, 50]), pool, min_cell=10)
    assert list(C["member"]) == [0, 50]
    assert C.loc[0, "level"] == "first covariate"      # the joint cell is empty, so it relaxed
    assert C.loc[1, "level"] == "every covariate"
    # ask for more stand-ins than one covariate can give and it relaxes all the way, and says so
    wide = SS.matched_cells({"v": v, "w": w}, np.array([0]), pool, min_cell=60)
    assert wide.loc[0, "level"] == "the whole pool"
    note = SS.match_note(wide)
    assert "nothing in the pool is alike enough" in note and "weaker" in note


def test_match_note_says_so_even_when_everything_matched():
    v = np.arange(200.0)
    C = SS.matched_cells({"v": v}, np.array([5, 6]), np.ones(200, bool), min_cell=5)
    assert (C["level"] == "every covariate").all()
    note = SS.match_note(C)
    assert "2 on every covariate" in note and "weaker" not in note


def test_the_ranking_reports_how_well_it_matched():
    inp = toy()
    r = SS.rank_candidates(["G000", "G001", "G002"], "corner", inp, draws=20, control_draws=0)
    assert any("Stand-in genes were matched" in n for n in r.notes)


def test_the_table_carries_what_a_matched_random_seed_set_would_give():
    inp = toy()
    r = SS.rank_candidates(["G000", "G001", "G002"], "corner", inp, n=5, draws=60, control_draws=0)
    T = r.candidates
    assert {"score of a matched random seed set", "spread of that reference"} <= set(T.columns)
    assert (T["score of a matched random seed set"] >= 0).all()
    # the genes that belong beat their own reference; that is what the small P says
    assert (T["score"].iloc[0] > T["score of a matched random seed set"].iloc[0])


def test_a_calibrated_label_table_is_read_by_its_calibrated_number():
    """When the label calls carry p_correct (inference_findings.calibrated_correct), the pool is
    read by that rather than by the model own confidence, which is not comparable across classes."""
    inp = toy()
    calls = inp.label_calls.copy()
    calls["p_correct"] = [0.95] * 10 + [0.1] * (len(calls) - 10)   # only ten calls are trustworthy
    inp.label_calls = calls
    assert SS.confidence_column(calls) == "p_correct"
    keep, note, counts = SS.label_pool(inp, ("host-facing",))
    assert counts["host-facing"]["predicted"] == 2       # ten calibrated, eight already recorded
    assert int(keep.sum()) == 10
    assert "calibrated chance a call is right" in note


def test_a_table_with_neither_number_is_refused_rather_than_guessed():
    inp = toy()
    inp.label_calls = inp.label_calls.drop(columns=["confidence"])
    with pytest.raises(KeyError, match="needs one of"):
        SS.label_pool(inp, ("host-facing",))


def test_the_control_keeps_every_hidden_gene_not_only_the_draw_means():
    """A cumulative distribution of the control is drawn over genes, so the genes must survive."""
    inp = toy()
    r = SS.rank_candidates(["G000", "G001", "G002"], "corner", inp, draws=20, control_draws=12)
    s = r.shuffled_seeds
    g = s["gene_values"]
    assert len(g) == 3 * s["draws"]                     # three hidden genes per draw
    assert ((g >= 0) & (g <= 1)).all()
    assert abs(float(g.mean()) - s["mean"]) < 1e-9      # the means are the means of these


def test_write_puts_the_control_genes_in_their_own_file(tmp_path):
    inp = toy()
    r = SS.rank_candidates(["G000", "G001", "G002"], "corner", inp, draws=10, control_draws=8)
    out = SS.write(r, str(tmp_path))
    assert "shuffled_seeds" in out
    assert len(pd.read_csv(out["shuffled_seeds"])) == len(r.shuffled_seeds["gene_values"])
