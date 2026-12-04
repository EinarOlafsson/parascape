"""The strain labels on synthetic data, where the right answer is known by construction."""

import numpy as np
import pandas as pd
import pytest

from parascape import strain_labels as sl


# ------------------------------------------------------------------ strain and lineage naming

def test_strain_from_text_reads_the_background_not_the_edit():
    assert sl.strain_from_text("strain=RHdeltaku80 TATi") == "RH"
    assert sl.strain_from_text("parasite strain=Prugniaud") == "PRU"
    assert sl.strain_from_text("T. gondii TgCATBr44 strain") == "TgCATBr44"
    assert sl.strain_from_text("organism=Toxoplasma gondii p89") == "p89"


def test_host_strain_names_are_not_parasite_strains():
    for text in ("mouse strain=C57BL/6", "strain=BALB/c", "strain=Lewis", "cell line=HFF"):
        assert sl.strain_from_text(text) is None


def test_two_strains_in_one_record_is_not_a_call():
    assert sl.strain_from_text("infected with ME49 or VEG") is None


def test_rh_88_does_not_shadow_rh():
    assert sl.strain_from_text("Toxoplasma gondii RH-88") == "RH-88"
    assert sl.strain_from_text("RH-88 derived from RH") == "RH"


def test_lineages_of_the_reference_strains():
    assert sl.lineage_of("GT1") == "I"
    assert sl.lineage_of("ME49") == "II"
    assert sl.lineage_of("VEG") == "III"
    assert sl.lineage_of("FOU") == "atypical"


def test_unplaced_strains_have_no_lineage():
    for strain in sl.UNPLACED_STRAINS:
        assert sl.lineage_of(strain) is None


def test_lineage_from_text_falls_back_to_the_written_type():
    assert sl.lineage_from_text("organism=Toxoplasma gondii type III") == "III"
    assert sl.lineage_from_text("type II (Pru A7)") == "II"


# ------------------------------------------------------------------ (a) expression bias

def _expr(values):
    """genes x runs from {run: [per-gene values]}."""
    return pd.DataFrame(values, index=[f"TGME49_{i:06d}" for i in range(len(next(iter(values.values()))))])


def _runs(spec, study="S1"):
    return pd.DataFrame([{"run": r, "study": study, "lineage": lin} for r, lin in spec])


def test_a_clear_margin_with_two_runs_is_called():
    expr = _expr({"r1": [5.0], "r2": [5.0], "r3": [1.0], "r4": [1.0]})
    runs = _runs([("r1", "I"), ("r2", "I"), ("r3", "II"), ("r4", "II")])
    out = sl.expression_bias(expr, runs, margin=1.0, min_runs=2)
    assert out.loc[0, "value"] == "I"


def test_a_margin_under_the_threshold_is_no_bias():
    expr = _expr({"r1": [2.5], "r2": [2.5], "r3": [2.0], "r4": [2.0]})
    runs = _runs([("r1", "I"), ("r2", "I"), ("r3", "II"), ("r4", "II")])
    out = sl.expression_bias(expr, runs, margin=1.0, min_runs=2)
    assert out.loc[0, "value"] == "no bias"


def test_one_loud_run_does_not_carry_a_lineage():
    # the lineage mean clears the margin, but only one of its runs is actually high
    expr = _expr({"r1": [9.0], "r2": [1.0], "r3": [1.0], "r4": [1.0]})
    runs = _runs([("r1", "I"), ("r2", "I"), ("r3", "II"), ("r4", "II")])
    out = sl.expression_bias(expr, runs, margin=1.0, min_runs=2)
    assert out.loc[0, "value"] == "no bias"


def test_a_single_lineage_study_calls_nothing():
    expr = _expr({"r1": [5.0], "r2": [5.0]})
    runs = _runs([("r1", "I"), ("r2", "I")])
    out = sl.expression_bias(expr, runs)
    assert out.loc[0, "value"] == "no bias"
    assert out.loc[0, "reason"] == "no study resolves it"


def test_studies_that_disagree_cancel_out():
    expr = _expr({"a1": [5.0], "a2": [5.0], "a3": [1.0], "a4": [1.0],
                  "b1": [1.0], "b2": [1.0], "b3": [5.0], "b4": [5.0]})
    runs = pd.concat([
        _runs([("a1", "I"), ("a2", "I"), ("a3", "II"), ("a4", "II")], study="A"),
        _runs([("b1", "I"), ("b2", "I"), ("b3", "II"), ("b4", "II")], study="B"),
    ], ignore_index=True)
    out = sl.expression_bias(expr, runs, margin=1.0, min_runs=2)
    assert out.loc[0, "value"] == "no bias"
    assert out.loc[0, "reason"] == "studies disagree"


def test_agreeing_studies_keep_the_call():
    expr = _expr({"a1": [5.0], "a2": [5.0], "a3": [1.0], "a4": [1.0],
                  "b1": [6.0], "b2": [6.0], "b3": [2.0], "b4": [2.0]})
    runs = pd.concat([
        _runs([("a1", "I"), ("a2", "I"), ("a3", "II"), ("a4", "II")], study="A"),
        _runs([("b1", "I"), ("b2", "I"), ("b3", "II"), ("b4", "II")], study="B"),
    ], ignore_index=True)
    out = sl.expression_bias(expr, runs, margin=1.0, min_runs=2)
    assert out.loc[0, "value"] == "I"


def test_per_study_detail_is_kept_beside_the_call():
    expr = _expr({"r1": [5.0], "r2": [5.0], "r3": [1.0], "r4": [1.0]})
    runs = _runs([("r1", "I"), ("r2", "I"), ("r3", "II"), ("r4", "II")])
    out = sl.expression_bias(expr, runs)
    detail = out.attrs["per_study"]
    assert float(detail.loc[0, "gap_log2"]) == pytest.approx(4.0)
    assert int(detail.loc[0, "support_runs"]) == 2


def test_runs_outside_the_matrix_are_ignored():
    expr = _expr({"r1": [5.0], "r2": [5.0], "r3": [1.0], "r4": [1.0]})
    runs = _runs([("r1", "I"), ("r2", "I"), ("r3", "II"), ("r4", "II"), ("missing", "III")])
    out = sl.expression_bias(expr, runs)
    assert out.loc[0, "value"] == "I"


def test_pooled_fallback_removes_the_study_level():
    # study B sits 10 log2 above study A; only type I is in B, so an uncorrected comparison would
    # hand type I the gene on study level alone
    expr = _expr({"a1": [1.0], "a2": [1.0], "a3": [1.0], "a4": [1.0],
                  "b1": [11.0], "b2": [11.0]})
    runs = pd.concat([
        _runs([("a1", "I"), ("a2", "I"), ("a3", "II"), ("a4", "II")], study="A"),
        _runs([("b1", "I"), ("b2", "I")], study="B"),
    ], ignore_index=True)
    out = sl.expression_bias_pooled(expr, runs, margin=1.0, min_runs=2)
    assert out.loc[0, "value"] == "no bias"


# ------------------------------------------------------------------ (b) divergent alleles

def _divergence(values):
    return pd.DataFrame([{"gene_id": g, "strain": s, "aa_diff_per_kaa": v}
                         for (g, s), v in values.items()])


def test_only_the_top_fraction_of_a_lineage_is_divergent():
    rows = []
    for i in range(100):
        rows.append({"gene_id": f"g{i:03d}", "strain": "GT1", "aa_diff_per_kaa": float(i)})
    out = sl.divergence_labels(pd.DataFrame(rows), top_fraction=0.05)
    called = out[(out["lineage"] == "I") & (out["evidence"] == "divergence")]
    assert set(called["gene_id"]) == {f"g{i:03d}" for i in range(95, 100)}
    assert out.attrs["thresholds"]["I"] == pytest.approx(94.05, abs=0.5)


def test_the_most_divergent_strain_speaks_for_its_lineage():
    d = _divergence({("g1", "FOU"): 0.0, ("g1", "MAS"): 100.0,
                     ("g2", "FOU"): 0.0, ("g2", "MAS"): 0.0})
    out = sl.divergence_labels(d, top_fraction=0.5)
    atypical = out[(out["lineage"] == "atypical") & (out["evidence"] == "divergence")]
    assert set(atypical["gene_id"]) == {"g1"}


def test_type_ii_is_never_divergent_from_itself():
    d = _divergence({("g1", "ME49"): 50.0, ("g1", "GT1"): 50.0})
    out = sl.divergence_labels(d, top_fraction=0.5)
    assert "II" not in set(out.loc[out["evidence"] == "divergence", "lineage"])


def test_genes_not_compared_are_not_called_divergent():
    d = pd.DataFrame([{"gene_id": "g1", "strain": "GT1", "aa_diff_per_kaa": None},
                      {"gene_id": "g2", "strain": "GT1", "aa_diff_per_kaa": 10.0}])
    out = sl.divergence_labels(d, top_fraction=0.5)
    assert "g1" not in set(out["gene_id"])


def test_published_virulence_alleles_come_with_their_pmid():
    out = sl.divergence_labels(_divergence({("g1", "GT1"): 1.0}), top_fraction=0.5)
    rop18 = out[(out["gene_id"] == "TGME49_205250") & (out["evidence"] == "published allele")]
    assert set(rop18["lineage"]) == {"I", "II"}
    assert all(p and p.isdigit() for p in rop18["pmid"])
    for allele in sl.VIRULENCE_ALLELES:
        assert allele.pmid and allele.pmid.isdigit()
        assert set(allele.lineages) <= set(sl.LINEAGES)


def test_allele_summary_prefers_the_published_allele():
    labels = sl.divergence_labels(_divergence({("TGME49_205250", "GT1"): 1.0}), top_fraction=0.5)
    out = sl.allele_summary(labels, ["TGME49_205250", "nothing"])
    assert out.set_index("gene_id").loc["TGME49_205250", "value"].startswith("published virulence")
    assert out.set_index("gene_id").loc["nothing", "value"] == "no divergent lineage"


# ------------------------------------------------------------------ (c) presence / absence

def test_presence_needs_one_genome_per_lineage():
    syn = pd.DataFrame([{"gene_id": "g1", "strain": "GT1"}, {"gene_id": "g1", "strain": "VEG"},
                        {"gene_id": "g1", "strain": "FOU"}])
    out = sl.presence_labels(syn, ["g1"], strains=("GT1", "ME49", "VEG", "FOU", "MAS"))
    got = out.set_index("lineage")["present"].to_dict()
    assert got == {"I": True, "II": True, "III": True, "atypical": True}


def test_a_missing_lineage_shows_in_the_summary():
    syn = pd.DataFrame([{"gene_id": "g1", "strain": "GT1"}])
    out = sl.presence_labels(syn, ["g1"], strains=("GT1", "ME49", "VEG", "FOU"))
    summary = sl.presence_summary(out)
    assert summary.loc[0, "value"] == "absent in III, atypical"


def test_me49_only_when_no_other_genome_has_it():
    syn = pd.DataFrame(columns=["gene_id", "strain"])
    out = sl.presence_labels(syn, ["g1"], strains=("GT1", "ME49", "VEG", "FOU"))
    assert sl.presence_summary(out).loc[0, "value"] == "ME49 only"


def test_present_in_all_is_said_plainly():
    syn = pd.DataFrame([{"gene_id": "g1", "strain": s} for s in ("GT1", "VEG", "FOU")])
    out = sl.presence_labels(syn, ["g1"], strains=("GT1", "ME49", "VEG", "FOU"))
    assert sl.presence_summary(out).loc[0, "value"] == "present in all"


def test_a_gene_with_no_ortholog_group_is_not_assessed():
    syn = pd.DataFrame(columns=["gene_id", "strain"])
    out = sl.presence_labels(syn, ["g1"], strains=("GT1", "ME49", "VEG"), assessed=set())
    assert sl.presence_summary(out).loc[0, "value"] == "not assessed"
    assert not bool(out["assessed"].any())


def test_an_assessed_gene_absent_everywhere_is_still_me49_only():
    syn = pd.DataFrame(columns=["gene_id", "strain"])
    out = sl.presence_labels(syn, ["g1"], strains=("GT1", "ME49", "VEG", "FOU"),
                             assessed={"g1"})
    assert sl.presence_summary(out).loc[0, "value"] == "ME49 only"


def test_type_ii_presence_is_declared_not_measured():
    syn = pd.DataFrame(columns=["gene_id", "strain"])
    out = sl.presence_labels(syn, ["g1"], strains=("ME49",))
    assert bool(out.set_index("lineage").loc["II", "present"]) is True


# ------------------------------------------------------------------ sidecars

def test_sidecar_carries_evidence_sources_and_counts():
    meta = sl.sidecar("Strain-biased expression", "expression", "within-study comparison",
                      {"margin_log2": 1.0}, {"I": 10, "no bias": 90})
    assert meta["evidence"] == "observed"
    assert meta["thresholds"]["margin_log2"] == 1.0
    assert meta["counts"]["no bias"] == 90
    assert all("citation" in s for s in meta["sources"])


def test_every_source_entry_has_a_name_and_a_link():
    for kind, entries in sl.SOURCES.items():
        for entry in entries:
            assert entry["name"] and entry["url"]
            assert "pmid" in entry
