"""The three-species essentiality comparison: pairing, thresholds, the null and what it refuses to claim."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from parascape import essentiality_across_species as E, fdr_audit


def _links(rows):
    return pd.DataFrame([{"source_organism": "Tg", "source_id": tg, "target_organism": "Pf",
                          "target_id": pf, "relation": "orthology (shared OrthoMCL group)",
                          "context": group, "support": np.nan, "reference": "test"}
                         for group, tg, pf in rows])


def test_an_expanded_family_contributes_no_pairs():
    """A group with a paralog on either side is dropped whole: it has no single ortholog to compare."""
    pairs = E.one_to_one_orthologs(_links([
        ("OG6_1", "TGME49_000010", "PF3D7_0000100"),          # one each side: kept
        ("OG6_2", "TGME49_000020", "PF3D7_0000200"),          # a family: two Tg, one Pf
        ("OG6_2", "TGME49_000030", "PF3D7_0000200"),
        ("OG6_3", "TGME49_000040", "PF3D7_0000300"),          # a family the other way round
        ("OG6_3", "TGME49_000040", "PF3D7_0000400"),
    ]))
    assert list(pairs.orthogroup) == ["OG6_1"]
    assert list(pairs.Tg) == ["TGME49_000010"] and list(pairs.Pf) == ["PF3D7_0000100"]


def test_the_berghei_pairing_reports_whether_it_is_one_to_one():
    pb = pd.DataFrame({"gene_id": ["PBANKA_0100011", "PBANKA_0100021", "PBANKA_0100031", "PBANKA_0100041"],
                       "pf_ortholog": ["PF3D7_0000100", "PF3D7_0000100", None, "not an id"]})
    pairs = E.berghei_falciparum_pairs(pb)
    assert set(pairs.Pb) == {"PBANKA_0100011", "PBANKA_0100021"}
    assert pairs.attrs["falciparum_genes_named_twice"] == 1
    assert pairs.attrs["several_names_dropped"] == 1


def test_a_cut_is_taken_between_two_modes_and_refused_without_them():
    rng = np.random.default_rng(0)
    bimodal = np.concatenate([rng.normal(0.15, 0.03, 500), rng.normal(0.95, 0.03, 500)])
    cut = E.mis_split(bimodal)
    assert 0.2 < cut < 0.9, cut
    with pytest.raises(ValueError):
        E.mis_split(rng.normal(0.5, 0.05, 500))
    with pytest.raises(ValueError):
        E.mis_split([0.1, 0.9])


def test_a_screen_that_could_not_answer_is_not_a_dispensable_gene():
    rows = pd.DataFrame({"Tg_value": [-3.0, 0.0, np.nan], "Pf_value": [0.1, 0.9, np.nan],
                         "Pb_class": ["Essential", "Slow", "Insufficient data"]})
    out = E.calls(rows, mis_cut=0.5)
    assert list(out.Tg_call) == ["essential", "dispensable", ""]
    assert list(out.Pf_call) == ["essential", "dispensable", ""]
    # 'Slow' and 'Insufficient data' are neither side
    assert list(out.Pb_call) == ["essential", "", ""]


def _ranked(n=400, agreement=0.9, seed=0):
    rng = np.random.default_rng(seed)
    a = rng.uniform(0, 100, n)
    b = np.where(rng.random(n) < agreement, a + rng.normal(0, 3, n), rng.uniform(0, 100, n))
    return pd.DataFrame({"Tg_rank": a, "Pf_rank": np.clip(b, 0, 100),
                         "Tg_call": np.where(a > 50, "essential", "dispensable"),
                         "Pf_call": np.where(b > 50, "essential", "dispensable")})


def test_agreement_is_measured_against_random_pairing_not_in_the_abstract():
    real = E.agreement(_ranked(agreement=0.9), "Tg", "Pf", repeats=50)
    assert real["status"] == "estimated"
    assert real["share_within_delta"] > real["null_share_within_delta"]
    assert real["enrichment_over_random_pairing"] > 1
    assert real["p_empirical"] == pytest.approx(1 / 51, rel=1e-6)
    # the same function on orthologs that agree no better than chance must not call it agreement
    noise = E.agreement(_ranked(agreement=0.0, seed=7), "Tg", "Pf", repeats=50)
    assert noise["p_empirical"] > 0.05
    assert noise["enrichment_over_random_pairing"] == pytest.approx(1.0, abs=0.2)


def test_too_few_orthologs_is_said_rather_than_estimated():
    out = E.agreement(_ranked(n=20), "Tg", "Pf", repeats=10)
    assert out["status"].startswith("too few") and "share_within_delta" not in out


def test_concordance_counts_only_genes_both_screens_placed():
    rows = pd.DataFrame({"Tg_call": ["essential", "essential", "dispensable", "", "dispensable"],
                         "Pf_call": ["essential", "dispensable", "dispensable", "essential", ""]})
    c = E.concordance(rows, "Tg", "Pf")
    assert c["pairs"] == 3 and c["essential_in_both"] == 1 and c["dispensable_in_both"] == 1
    assert c["essential_in_a_only"] == 1 and c["essential_in_b_only"] == 0


def test_the_lineage_specific_row_refuses_to_carry_a_rate():
    """The structural point: random pairing makes MORE disagreement, so it cannot bound a disagreement."""
    comparisons = [E.agreement(_ranked(agreement=0.9), "Tg", "Pf", repeats=50)]
    concordances = [E.concordance(_ranked(agreement=0.9), "Tg", "Pf")]
    rows = E.rates(comparisons, concordances)
    table = fdr_audit.audit_table(rows)
    assert list(table.columns) == list(fdr_audit.AUDIT_COLUMNS)
    agreement_row = table[table.kind == "null bound"].iloc[0]
    assert 0 < float(agreement_row.fdr) < 1 and agreement_row.family == "cross-species essentiality"
    assert "random pairing" in agreement_row.null
    lineage = table[table.kind == "none"].iloc[0]
    assert lineage.status == "cannot be estimated" and lineage.fdr == ""
    assert "cannot bound" in lineage.null
    # every row must name the confounders somewhere a reader will see them
    assert "assay" in agreement_row.note and "setting" in lineage.note


def test_every_species_declares_its_assay_setting_and_direction():
    for code, meta in E.SPECIES.items():
        assert meta["assay"] and meta["setting"] and meta["citation"] and meta["column"]
        assert meta["sign"] in (-1.0, 1.0)
    assert set(E.SPECIES) == {"Tg", "Pf", "Pb"}


def test_the_declared_term_groups_include_controls_and_stack_into_one_frame():
    rows = pd.DataFrame({
        "Tg_call": ["essential"] * 6 + ["dispensable"] * 6,
        "Pf_call": ["dispensable"] * 3 + ["essential"] * 3 + ["dispensable"] * 3 + ["essential"] * 3,
        "product": ["cytochrome c oxidase subunit", "mitochondrial carrier", "ATP synthase subunit",
                    "ribosomal protein S5", "proteasome subunit alpha", "conserved protein",
                    "ribosomal protein L3", "ribosomal protein S7", "apicoplast ribosomal protein",
                    "fatty acid synthase", "malonyl CoA transacylase", "unknown function"]})
    T = E.direction_terms(rows, "Tg", "Pf")
    assert set(T.terms) == set(E.DISAGREEMENT_TERMS)
    assert any("control" in t for t in T.terms), "the controls must be in the declared groups"
    assert list(T.a.unique()) == ["Tg"] and list(T.b.unique()) == ["Pf"]
    mito = T[T.terms == "mitochondrion and respiration"].iloc[0]
    assert mito.essential_in_a_only == 3 and mito.essential_in_b_only == 0
    assert {"essential_in_a_only_q", "essential_in_b_only_q"} <= set(T.columns)


def test_the_cut_sensitivity_says_whether_a_derived_threshold_carried_the_result():
    rows = _ranked(agreement=0.9)
    rows["Pf_value"] = np.linspace(0.1, 1.0, len(rows))
    rows["Tg_value"] = np.where(rows.Tg_rank > 50, -3.0, 0.0)
    rows["Pb_class"] = ""
    K = E.cut_sensitivity(rows, (0.3, 0.6), pairs=(("Tg", "Pf"),))
    assert list(K.falciparum_cut) == [0.3, 0.6] and (K.pairs > 0).all()
    assert K.essential_share_Pf.is_monotonic_increasing
