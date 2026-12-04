"""The ToxoCEN comparison, and the threshold trap that made it come out perfect.

First run of this comparison reported 0 of 101 proposals reachable by co-expression and 0 missed
candidates -- a flawless result for us. It was an artefact: ToxoCEN's documented 0.85 "significant"
cut sits ABOVE the 99th percentile of the top-hits table it publishes, so only 3,467 of 446,803
pairs and 600 of 8,920 genes survive it, and almost nothing can be linked at all. Swept properly,
43 of 101 proposals are already linked at the most generous reading. The lesson is the one that has
now cost twice: a threshold taken from a document must be checked against the distribution of the
data it will be applied to before any conclusion rests on it.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from parascape import toxocen_overlap as TO


@pytest.fixture
def hits():
    return pd.DataFrame({
        "gene_id_1": ["A", "A", "B", "X", "C"],
        "gene_id_2": ["K1", "K2", "K1", "Y", "K1"],
        "coexp_score": [0.90, 0.60, 0.80, 0.95, 0.72],
    })


@pytest.fixture
def groups():
    return pd.DataFrame([{
        "group": "g1", "scope": "new|integration_only", "label": "hyperLOPIT niche",
        "known_genes": "K1;K2;K3", "proposed_genes": "A;B;C;D",
    }, {
        "group": "g2", "scope": "all|confident", "label": "other",
        "known_genes": "K9", "proposed_genes": "Z",
    }])


# ------------------------------------------------------------------ the threshold trap
def test_a_threshold_above_the_data_makes_everything_look_novel(hits, groups):
    """The defect, pinned as a test: raise the cut past the data and nothing is ever 'also found'."""
    P = TO.partner_map(TO.load_hits_frame(hits, threshold=0.99))
    per = TO.compare_groups(groups, P)
    assert per["reached_by_coexpression"].sum() == 0, "setup: nothing should clear 0.99"
    P_open = TO.partner_map(TO.load_hits_frame(hits, threshold=0.0))
    per_open = TO.compare_groups(groups, P_open)
    assert per_open["reached_by_coexpression"].sum() > 0
    assert per_open["reached_by_coexpression"].sum() > per["reached_by_coexpression"].sum()


def test_the_documented_threshold_is_recorded_not_invented():
    assert TO.TOXOCEN_SIGNIFICANT == 0.85
    assert TO.TOXOCEN_TOP_N == 50


# ------------------------------------------------------------------ the comparison itself
def test_only_the_requested_scope_is_compared(hits, groups):
    P = TO.partner_map(TO.load_hits_frame(hits, threshold=0.0))
    per = TO.compare_groups(groups, P, scope="integration_only")
    assert set(per["gene_id"]) == {"A", "B", "C", "D"}
    assert "Z" not in set(per["gene_id"])


def test_a_gene_linked_to_a_known_member_is_marked_reached(hits, groups):
    P = TO.partner_map(TO.load_hits_frame(hits, threshold=0.0))
    per = TO.compare_groups(groups, P).set_index("gene_id")
    assert per.loc["A", "reached_by_coexpression"]           # A-K1 at 0.90, A-K2 at 0.60
    assert per.loc["A", "coexpressed_with_known"] == 2
    assert per.loc["B", "reached_by_coexpression"]           # B-K1 at 0.80
    assert not per.loc["D", "reached_by_coexpression"]       # D has no hits at all


def test_a_link_to_a_gene_outside_the_module_does_not_count(hits, groups):
    """X-Y at 0.95 is the strongest pair in the fixture and is irrelevant: neither is in the module."""
    P = TO.partner_map(TO.load_hits_frame(hits, threshold=0.0))
    per = TO.compare_groups(groups, P)
    assert "X" not in set(per["gene_id"])


def test_the_partner_map_is_symmetric(hits):
    P = TO.partner_map(TO.load_hits_frame(hits, threshold=0.0))
    assert "K1" in P["A"] and "A" in P["K1"]


def test_raising_the_threshold_can_only_remove_links(hits, groups):
    prev = None
    for th in (0.0, 0.7, 0.85, 0.95):
        P = TO.partner_map(TO.load_hits_frame(hits, threshold=th))
        n = int(TO.compare_groups(groups, P)["reached_by_coexpression"].sum())
        if prev is not None:
            assert n <= prev
        prev = n


# ------------------------------------------------------------------ the unflattering direction
def test_missed_candidates_are_computed_and_exclude_what_we_already_have(hits, groups):
    """A gene co-expressed with enough established members that we did not propose."""
    extra = pd.concat([hits, pd.DataFrame({
        "gene_id_1": ["M", "M", "M"], "gene_id_2": ["K1", "K2", "K3"],
        "coexp_score": [0.9, 0.9, 0.9]})], ignore_index=True)
    P = TO.partner_map(TO.load_hits_frame(extra, threshold=0.0))
    missed = TO.missed_candidates(groups, P, min_links=3)
    assert "M" in set(missed["gene_id"])
    assert not set(missed["gene_id"]) & {"A", "B", "C", "D"}, "our own proposals are not 'missed'"
    assert not set(missed["gene_id"]) & {"K1", "K2", "K3"}, "established members are not 'missed'"


def test_min_links_is_respected(hits, groups):
    P = TO.partner_map(TO.load_hits_frame(hits, threshold=0.0))
    assert len(TO.missed_candidates(groups, P, min_links=99)) == 0


# ------------------------------------------------------------------ the summary carries its limits
def test_the_summary_states_the_top_50_limit(hits, groups):
    P = TO.partner_map(TO.load_hits_frame(hits, threshold=0.0))
    per = TO.compare_groups(groups, P)
    s = TO.summarise(per, TO.missed_candidates(groups, P))
    assert s["proposed_genes_tested"] == len(per)
    assert s["also_reached_by_coexpression"] + s["only_parascape"] == s["proposed_genes_tested"]
    assert "top 50" in s["caveat"]
    assert "lower bound" in s["caveat"].lower()


def test_summary_on_an_empty_comparison_does_not_divide_by_zero():
    empty = pd.DataFrame(columns=["reached_by_coexpression"])
    s = TO.summarise(empty, pd.DataFrame())
    assert s["proposed_genes_tested"] == 0
    assert np.isnan(s["share_only_parascape"])
