"""The rebuilt host-facing label: a negative means evidence against, never a silent paper."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from parascape import host_facing_label as HF  # noqa: E402

MARKER = "Barylyuk 2020 hyperLOPIT marker of {} (a compartment inside the parasite; inference from residence)"
REVIEW = "Einar review 2026-11-04 of {} (PVM, proximity; strongest evidence); https://claude.ai/artifact/X"


def _evidence(rows, tmp_path):
    """Write evidence rows in the information-map shape and return the directory holding them."""
    frame = pd.DataFrame(rows, columns=["gene_id", "value", "probability", "source_tier", "reference", "dataset"])
    frame.insert(1, "trait", "host_facing")
    frame.to_parquet(tmp_path / "evidence.parquet", index=False)
    return str(tmp_path)


def _basic(tmp_path):
    """One positive of each kind, a hard negative, a marker negative, and a marker that delivers."""
    return _evidence([
        ("TGME49_001", "yes", 0.95, "observed-direct", "PMID:1", REVIEW.format("ROP16")),
        ("TGME49_002", "yes", 0.90, "observed-curated", "PMID:2", "host_interactions.parquet (GRA24 -> p38)"),
        ("TGME49_003", "no", 0.90, "observed-curated", "PMID:3", REVIEW.format("GRA2")),
        ("TGME49_004", "no", 0.90, "observed-curated", "PMID:4", "hostfacing_goldsets.json gold_negative (ASP5)"),
        ("TGME49_005", "no", 0.80, "observed-curated", "PMID:5", MARKER.format("cytosol")),
        ("TGME49_006", "no", 0.80, "observed-curated", "PMID:6", MARKER.format("dense granules")),
    ], tmp_path)


def _lit(positive=(), studied=()):
    ids = sorted(set(positive) | set(studied))
    return pd.DataFrame({"lit_host_facing": [g in set(positive) for g in ids],
                         "lit_n_papers": [1] * len(ids)}, index=pd.Index(ids, name="gene_id"))


def test_a_dataset_string_is_read_back_into_its_kind_and_niche():
    assert HF.source_kind(MARKER.format("cytosol")) == "hyperLOPIT marker"
    assert HF.source_niche(MARKER.format("nucleus - chromatin")) == "nucleus - chromatin"
    assert HF.source_kind(REVIEW.format("GRA2")) == "curated review"
    assert HF.source_kind("hostfacing_goldsets.json gold_negative (ASP5)") == "gold negative"
    assert HF.source_kind("pvm_proximity (mBio); pvm_proximity_positive") == "PVM proximity labelling"
    assert HF.source_niche(REVIEW.format("GRA2")) == "" and HF.source_kind("something else") == ""


def test_a_marker_of_an_organelle_that_delivers_past_the_surface_is_not_a_negative(tmp_path):
    prov = HF.provenance(_basic(tmp_path))
    assert "TGME49_006" not in set(prov.gene_id)                      # dense granules deliver
    assert set(prov.gene_id[prov.call == HF.NEGATIVE]) == {"TGME49_003", "TGME49_004", "TGME49_005"}
    assert set(prov.gene_id[prov.call == HF.POSITIVE]) == {"TGME49_001", "TGME49_002"}
    for niche, (verdict, _reason) in HF.NICHE_VERDICT.items():
        assert (verdict in HF.NEGATIVE_VERDICTS) == HF.niche_table().set_index("niche").negative[niche]


def test_only_the_curated_and_gold_negatives_count_as_hard_negatives(tmp_path):
    prov = HF.provenance(_basic(tmp_path))
    assert set(prov.gene_id[prov.hard_negative]) == {"TGME49_003", "TGME49_004"}


def test_the_strongest_evidence_decides_a_gene_with_claims_both_ways(tmp_path):
    root = _evidence([
        ("TGME49_001", "yes", 0.70, "observed-proximity", "PMID:1", "pvm_proximity (mBio); positive"),
        ("TGME49_001", "no", 0.80, "observed-curated", "PMID:2", MARKER.format("cytosol")),
        ("TGME49_002", "no", 0.80, "observed-curated", "PMID:3", MARKER.format("cytosol")),
        ("TGME49_002", "yes", 0.95, "observed-direct", "PMID:4", REVIEW.format("ROP16")),
    ], tmp_path)
    prov = HF.provenance(root).set_index("gene_id")
    assert prov.loc["TGME49_001", "call"] == HF.NEGATIVE          # the marker outranks the proximity hit
    assert prov.loc["TGME49_002", "call"] == HF.POSITIVE          # a direct claim outranks the marker
    assert prov.index.is_unique


def test_an_unjudged_hyperlopit_niche_stops_the_build(tmp_path):
    root = _evidence([("TGME49_001", "no", 0.80, "observed-curated", "PMID:1", MARKER.format("hydrogenosome"))],
                     tmp_path)
    with pytest.raises(KeyError, match="hydrogenosome"):
        HF.provenance(root)


def test_the_papers_variant_calls_a_silent_studied_gene_negative_and_the_others_do_not(tmp_path):
    ids = [f"TGME49_00{i}" for i in range(1, 8)]
    lit = _lit(positive=["TGME49_007"], studied=["TGME49_001", "TGME49_005", "TGME49_007"])
    prov = HF.provenance(_basic(tmp_path), lit)
    papers = pd.Series(HF.label(ids, prov, "papers", lit), index=ids, dtype=object)
    assert papers["TGME49_007"] == HF.POSITIVE
    assert papers["TGME49_001"] == HF.NEGATIVE                    # studied, silent: the broken negative
    assert papers["TGME49_002"] is None                           # no paper at all
    evidence = pd.Series(HF.label(ids, prov, "evidence", lit), index=ids, dtype=object)
    assert evidence["TGME49_001"] == HF.POSITIVE                  # the map says positive, not negative
    assert evidence["TGME49_007"] is None                         # the map says nothing about it
    union = pd.Series(HF.label(ids, prov, "union", lit), index=ids, dtype=object)
    assert union["TGME49_007"] == HF.POSITIVE                     # the literature positive joins
    assert union["TGME49_005"] == HF.NEGATIVE                     # a marker negative is not overruled


def test_the_secretory_variant_keeps_only_the_hard_negatives(tmp_path):
    ids = [f"TGME49_00{i}" for i in range(1, 7)]
    prov = HF.provenance(_basic(tmp_path))
    y = pd.Series(HF.label(ids, prov, "secretory"), index=ids, dtype=object)
    assert set(y.dropna().index) == {"TGME49_001", "TGME49_002", "TGME49_003", "TGME49_004"}
    assert y["TGME49_005"] is None                                # the cytosolic marker is dropped


def test_composition_reports_the_chance_rate_of_the_positive_class(tmp_path):
    ids = [f"TGME49_00{i}" for i in range(1, 7)]
    prov = HF.provenance(_basic(tmp_path))
    c = HF.composition(ids, prov, _lit(studied=ids), variants=("evidence", "secretory")).set_index("variant")
    assert c.loc["evidence", "genes_labelled"] == 5 and c.loc["evidence", "positives"] == 2
    assert c.loc["evidence", "chance_rate_positive"] == pytest.approx(2 / 5)
    assert c.loc["evidence", "chance_rate_majority"] == pytest.approx(3 / 5)
    assert c.loc["secretory", "genes_labelled"] == 4
    assert c.loc["secretory", "chance_rate_positive"] == pytest.approx(0.5)


def test_an_unknown_variant_is_refused(tmp_path):
    prov = HF.provenance(_basic(tmp_path))
    with pytest.raises(KeyError, match="unknown host-facing label variant"):
        HF.label(["TGME49_001"], prov, "whatever")


def test_the_variants_that_borrow_a_niche_leave_the_place_view_out(tmp_path):
    prov = HF.provenance(_basic(tmp_path))
    L = HF.all_labels([f"TGME49_00{i}" for i in range(1, 7)], prov, _lit(studied=["TGME49_001"]))
    assert set(L) == set(HF.VARIANTS)
    for v, (_y, kind, cols) in L.items():
        assert kind == "binary"
        assert "pvm_proximity" in cols and "hosttx_effectors" in cols
        assert ("__place__" in cols) == (v in ("evidence", "union"))


def test_cramer_v_is_one_for_a_restatement_and_small_for_independent_labels():
    a = np.array(["x", "x", "y", "y"] * 10, object)
    assert HF.cramer_v(a, a) == pytest.approx(1.0)
    rng = np.random.default_rng(0)
    b = rng.choice(["p", "q"], size=len(a)).astype(object)
    assert HF.cramer_v(a, b) < 0.5
    assert np.isnan(HF.cramer_v(np.array(["x"] * 5, object), np.array(["p"] * 5, object)))


def test_circularity_is_measured_against_the_niche_for_every_variant(tmp_path):
    ids = [f"TGME49_00{i}" for i in range(1, 7)]
    prov = HF.provenance(_basic(tmp_path))
    niche = np.array(["rhoptries 1", None, "dense granules", None, "cytosol", "dense granules"], object)
    c = HF.label_circularity(ids, prov, niche, _lit(studied=ids)).set_index("variant")
    assert set(c.index) == set(HF.VARIANTS)
    assert c.loc["evidence", "genes_with_both"] == 3
    assert (c["share_of_labelled_with_a_niche"] <= 1).all()


def test_the_definition_names_what_is_not_host_facing():
    for word in ("dense granule", "rhoptry", "microneme", "PV lumen", "parasite plasma membrane"):
        assert word in HF.DEFINITION
    assert "results/host_facing_truth_2026_11_04" in HF.DEFINITION_SOURCE


@pytest.mark.skipif(not os.path.isdir(os.environ.get(
    "PARASCAPE_CACHE", "/media/carruthers/mnt1/parascape_data/data-0.0.13.1-hostslots")),
    reason="no information map on this machine")
def test_the_shipped_information_map_has_both_classes_and_every_niche_is_judged():
    from parascape.infer_benchmark import cache_dir
    root = os.path.join(cache_dir(), "information_map")
    ev = HF.evidence(root)
    assert not HF.unknown_niches(ev), HF.unknown_niches(ev)
    prov = HF.provenance(root)
    counts = prov.call.value_counts()
    assert counts[HF.POSITIVE] >= 50 and counts[HF.NEGATIVE] >= 300
    assert prov.hard_negative.sum() >= 30
    assert (prov.kind != "").all() and prov.gene_id.is_unique
