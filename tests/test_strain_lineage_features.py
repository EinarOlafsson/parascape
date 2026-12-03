"""The two gene-level features added on 2026-12-03: between-strain sequence variance and lineage breadth.

What these tests are for, in order of how much they matter:

1. **The registration lists stay in step.** Crosslinks were in one list of data types and missing
   from another, and that hid them from the benchmark for months. Every list a per-gene data type
   has to appear in is checked here against the others, so the next feature cannot do the same.
2. **Missing is not zero.** A gene with no GT1 or VEG counterpart must carry no divergence rather
   than a divergence of zero, or a gap in one assembly reads as conservation across three lineages.
3. **The arithmetic is right.** The banded alignment is checked against a full Needleman-Wunsch, and
   the Nei-Gojobori counting against codon pairs worked out by hand.
4. **The biology comes out.** The surface antigens are more polymorphic between lineages than the
   ribosomal core. That is the check that the right strain and the right column were joined.
"""
from __future__ import annotations

import os
import random
import sys

import numpy as np
import pandas as pd
import pytest

from parascape import (cluster_all, evidence_combinations, gene_reading, infer_benchmark,
                       inference_findings, information_categories, label_benchmark,
                       lineage_breadth, methods, slots, strain_divergence)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

NEW_VIEWS = ("strain_variation", "lineage")
NEW_TYPES = ("between-strain variation", "lineage breadth")


# ------------------------------------------------------------------ 1. the registration lists
def test_new_views_are_information_categories():
    for view in NEW_VIEWS:
        assert view in information_categories.CATEGORIES, view
        assert information_categories.CATEGORIES[view].strip()


def test_new_views_are_in_every_view_list():
    for view in NEW_VIEWS:
        assert view in cluster_all.VIEW_ORDER, view
        assert view in cluster_all.VIEW_NAMES, view
        assert view in infer_benchmark.VIEW_CATS, view
        assert view in methods._VIEW_ORDER, view
        assert view in dict(gene_reading.ORDER), view


def test_new_types_are_in_every_data_type_list():
    for name in NEW_TYPES:
        assert name in inference_findings.DATA_TYPES, name
        assert name in label_benchmark.TYPES, name
        assert name in infer_benchmark.DATA_TYPES, name
        assert name in evidence_combinations.PER_GENE, name


def test_label_benchmark_and_infer_benchmark_types_agree():
    """The two type dictionaries are the same operation declared twice; they must not drift."""
    shared = set(label_benchmark.TYPES) & set(infer_benchmark.DATA_TYPES)
    for name in shared:
        assert label_benchmark.TYPES[name] == infer_benchmark.DATA_TYPES[name], name
    for name in NEW_TYPES:
        assert name in shared, name


def test_every_benchmark_view_is_a_real_category():
    for view in infer_benchmark.VIEW_CATS:
        assert view in information_categories.CATEGORIES, view


def test_new_columns_carry_the_new_categories():
    for column in strain_divergence.COLUMNS:
        if column == "strain_me49_length":            # a length is a sequence property
            continue
        assert information_categories.categories_of(column) == ("strain_variation",), column
    for column in lineage_breadth.COLUMNS:
        assert information_categories.categories_of(column) == ("lineage",), column
    # the records of what was compared are identity: never a feature
    for column in strain_divergence.TEXT_COLUMNS + lineage_breadth.TEXT_COLUMNS:
        assert information_categories.categories_of(column) == ("identity",), column


def test_the_existing_conservation_columns_did_not_move():
    """They are the inputs of figures already drawn: a new feature must not change their view."""
    for column in ("snp_total_all_strains", "snp_nonsynonymous", "has_pf_ortholog",
                   "has_cp_ortholog", "lineage_specific"):
        assert information_categories.categories_of(column) == ("conservation",), column


def test_both_features_have_a_feature_slot():
    names = {s.name: s for s in slots.all_slots("Tg")}
    for name in ("between-strain sequence variance", "lineage breadth"):
        assert name in names, name
        assert names[name].role == "feature", name


# --------------------------------------------------------------- 2. the shipped tables and gaps
@pytest.fixture(scope="module")
def divergence():
    d = strain_divergence.strain_divergence(ROOT, log=lambda *a: None)
    if d.empty:
        pytest.skip("the divergence table is not in this checkout")
    return d


@pytest.fixture(scope="module")
def breadth():
    d = lineage_breadth.lineage_breadth(ROOT, log=lambda *a: None)
    if d.empty:
        pytest.skip("the lineage table is not in this checkout")
    return d


def test_divergence_has_the_documented_columns(divergence):
    for column in strain_divergence.COLUMNS:
        assert column in divergence.columns, column


def test_a_gene_missing_from_a_strain_has_no_divergence(divergence):
    """The whole point of `strain_n_strains`: one lineage is not three identical ones."""
    alone = divergence[divergence["strain_n_strains"] <= 1]
    assert len(alone), "no gene is present in only one strain, which would be surprising"
    assert alone["strain_aa_identity_mean"].isna().all()
    assert alone["strain_aa_diff_per_kaa"].isna().all()
    assert alone["strain_pn"].isna().all()
    assert (alone["strain_pairs_compared"] == 0).all()


def test_which_strains_were_present_is_recorded(divergence):
    counted = divergence["strain_strains"].fillna("").map(lambda s: len([x for x in s.split(",") if x]))
    assert (counted == divergence["strain_n_strains"]).all()


def test_identities_and_rates_are_in_range(divergence):
    got = divergence["strain_aa_identity_mean"].dropna()
    assert got.between(0, 1).all()
    assert (divergence["strain_aa_identity_min"].dropna()
            <= divergence["strain_aa_identity_mean"].reindex(
                divergence["strain_aa_identity_min"].dropna().index) + 1e-9).all()
    for column in ("strain_pn", "strain_ps", "strain_aa_polymorphic_per_kaa"):
        assert (divergence[column].dropna() >= 0).all(), column


def test_lineage_depth_matches_its_own_presence_profile(breadth):
    expected = np.zeros(len(breadth), dtype=int)
    for column, depth in (("lineage_in_sarcocystidae", 1), ("lineage_in_eimeriidae", 2),
                          ("lineage_in_apicomplexa_other", 3), ("lineage_in_eukaryote_outgroup", 4)):
        expected = np.where(breadth[column].to_numpy() > 0, np.maximum(expected, depth), expected)
    assert (breadth["lineage_depth"].to_numpy() == expected).all()
    assert breadth["lineage_depth"].between(0, 4).all()


def test_lineage_depth_name_says_the_same_thing(breadth):
    named = [lineage_breadth.DEPTHS[int(d)] for d in breadth["lineage_depth"]]
    assert list(breadth["lineage_depth_name"]) == named


def test_the_release_the_sequences_came_from_is_recorded():
    prov = strain_divergence.provenance(ROOT)
    if not prov:
        pytest.skip("provenance not in this checkout")
    assert prov.get("release"), "the ToxoDB release must be recorded"
    assert prov.get("retrieved")
    assert "release" in strain_divergence.release_note(ROOT)


def test_the_lineage_feature_carries_its_caveat():
    assert "characterised" in lineage_breadth.CAVEAT


# ------------------------------------------------------------------------- 3. the arithmetic
def _full_needleman_wunsch(a: str, b: str):
    """(identical columns, alignment columns) of a plain O(nm) global alignment, same scoring."""
    n, m = len(a), len(b)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    move = [[0] * (m + 1) for _ in range(n + 1)]
    for j in range(1, m + 1):
        score[0][j], move[0][j] = -2 * j, 2
    for i in range(1, n + 1):
        score[i][0], move[i][0] = -2 * i, 1
        for j in range(1, m + 1):
            diag = score[i - 1][j - 1] + (1 if a[i - 1] == b[j - 1] else -1)
            up, left = score[i - 1][j] - 2, score[i][j - 1] - 2
            best = max(diag, up, left)
            score[i][j] = best
            move[i][j] = 0 if best == diag else (1 if best == up else 2)
    i, j, same, cols = n, m, 0, 0
    while i > 0 or j > 0:
        mv = move[i][j]
        if mv == 0:
            same += a[i - 1] == b[j - 1]
            i, j = i - 1, j - 1
        elif mv == 1:
            i -= 1
        else:
            j -= 1
        cols += 1
    return same, cols


def test_the_banded_alignment_is_exact():
    build = __import__("build_strain_lineage_features")
    rng = random.Random(2026)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    checked = 0
    for _ in range(120):
        a = "".join(rng.choice(alphabet) for _ in range(rng.randint(8, 70)))
        b = list(a)
        for _ in range(rng.randint(1, 6)):
            what = rng.choice("sid")
            where = rng.randrange(len(b)) if b else 0
            if what == "s" and b:
                b[where] = rng.choice(alphabet)
            elif what == "i":
                b.insert(where, rng.choice(alphabet))
            elif what == "d" and b:
                b.pop(where)
        b = "".join(b)
        if not b or a == b:
            continue
        got = build._banded_align(a, b)
        assert got is not None
        ia, ib, cols = got
        A = np.frombuffer(a.encode(), dtype=np.uint8)
        B = np.frombuffer(b.encode(), dtype=np.uint8)
        assert (int((A[ia] == B[ib]).sum()), cols) == _full_needleman_wunsch(a, b)
        checked += 1
    assert checked > 80


def test_equal_length_proteins_are_compared_without_an_alignment():
    build = __import__("build_strain_lineage_features")
    got = build.align_proteins("MKTAY", "MKTGY")
    assert got is not None
    assert list(got[0]) == list(got[1]) == [0, 1, 2, 3, 4]
    assert build.protein_identity("MKTAY", "MKTGY", got)[0] == pytest.approx(4 / 5)


def test_a_pair_too_different_in_length_is_not_compared():
    build = __import__("build_strain_lineage_features")
    assert build.align_proteins("M" * 100, "M" * 50) is None
    assert build.protein_identity("M" * 100, "M" * 50) is None


def test_nei_gojobori_counts_a_synonymous_and_a_nonsynonymous_change():
    build = __import__("build_strain_lineage_features")
    # TTA and TTG are both leucine: one synonymous difference, no nonsynonymous one.
    syn, non = build._pathway_diffs("TTA", "TTG")
    assert (syn, non) == (1.0, 0.0)
    # AAA (lysine) to AAC (asparagine): one nonsynonymous difference.
    syn, non = build._pathway_diffs("AAA", "AAC")
    assert (syn, non) == (0.0, 1.0)
    # identical codons: nothing
    assert build._pathway_diffs("ATG", "ATG") == (0.0, 0.0)


def test_codon_site_counts_are_the_textbook_ones():
    build = __import__("build_strain_lineage_features")
    # ATG (methionine) has no synonymous site at all. TTA (leucine) has two thirds of one: one of
    # the three first-position changes keeps leucine (CTA) and one of the three third-position
    # changes does (TTG). CTA has four thirds: its whole third position is synonymous.
    assert build.SITES["ATG"][0] == pytest.approx(0.0)
    assert build.SITES["ATG"][1] == pytest.approx(3.0)
    assert build.SITES["TTA"][0] == pytest.approx(2 / 3)
    assert build.SITES["CTA"][0] == pytest.approx(4 / 3)
    for codon, (syn, non) in build.SITES.items():
        assert syn + non == pytest.approx(3.0), codon


def test_a_codon_pair_over_an_alignment_counts_only_paired_columns():
    build = __import__("build_strain_lineage_features")
    pa, pb = "ML", "ML"
    cds_a, cds_b = "ATGTTATAA", "ATGTTGTAA"          # one synonymous difference, in codon 2
    idx = np.array([0, 1], dtype=np.int64)
    got = build.codon_pair(cds_a, cds_b, idx, idx, pa, pb)
    assert got is not None
    syn_diffs, non_diffs, syn_sites, non_sites, used = got
    assert used == 2
    assert syn_diffs == pytest.approx(1.0)
    assert non_diffs == pytest.approx(0.0)
    assert syn_sites > 0 and non_sites > 0


# --------------------------------------------------------------------------- 4. the biology
def test_the_surface_antigens_are_more_polymorphic_than_the_ribosomal_core(divergence):
    release = os.environ.get("PARASCAPE_BENCH_RELEASE", infer_benchmark.DEFAULT_RELEASE)
    path = os.path.join(release, "nodes.parquet")
    if not os.path.exists(path):
        pytest.skip("no release node table to read gene products from")
    nodes = pd.read_parquet(path, columns=["gene_id", "product"])
    product = nodes.set_index(nodes["gene_id"].astype(str))["product"].astype(str)
    surface = [g for g, p in product.items() if "SRS" in p or "SAG" in p]
    ribosomal = [g for g, p in product.items() if "ribosomal protein" in p.lower()]
    column = "strain_aa_polymorphic_per_kaa"
    a = divergence.reindex(surface)[column].dropna()
    b = divergence.reindex(ribosomal)[column].dropna()
    assert len(a) > 20 and len(b) > 20
    assert a.median() > 2 * b.median(), (a.median(), b.median())
