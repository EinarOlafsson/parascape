"""Summaries of every stored quality control, for the paper supplement (item 137)."""
import json

import numpy as np
import pandas as pd

from parascape import qc_census as q


def sc_row(**kw):
    base = {"run": "R1", "study": "S1", "organism": "toxoplasma", "source": "reads",
            "mycoplasma_status": "clean", "mycoplasma_confidence": 1.0, "strain_status": "match",
            "strain_confidence": 0.95, "species_status": "match", "species_confidence": 0.97,
            "host_species": "Homo sapiens", "host_confidence": 1.0, "mouse_strain": np.nan,
            "host_sex": "male", "sex_confidence": 0.9, "library_status": "match", "mixed_infection": "single",
            "viruses_detected": np.nan, "virus_confidence": np.nan, "constructs_detected": np.nan,
            "pf_drug_mutant": np.nan, "label_type": "I", "called_type": "I"}
    base.update(kw)
    return base


def test_read_check_outcomes_and_counts():
    t = pd.DataFrame([sc_row(),
                      sc_row(run="R2", mycoplasma_status="contaminated", strain_status="mismatch",
                             constructs_detected="GFP"),
                      sc_row(run="R3", source="mapping_rate"),                       # weak check: not a read check
                      sc_row(run="R4", organism="pf", pf_drug_mutant="crt K76T")])
    L = q.read_check_outcomes(t)
    assert "R3" not in set(L.run)
    c = q.outcome_counts(L, total_runs=4).set_index("check")
    assert c.loc["mycoplasma", "flagged"] == 1 and c.loc["mycoplasma", "agrees"] == 2
    assert c.loc["strain", "flagged"] == 1
    assert c.loc["constructs", "flagged"] == 1 and c.loc["constructs", "not_checked"] == 3
    assert c.loc["Pf drug alleles", "checked"] == 1
    sub = q.read_check_outcomes(t, runs={"R1"})
    assert set(sub.run) == {"R1"}


def test_fact_outcomes():
    f = pd.DataFrame({"run": ["A", "B", "C"], "study": ["S"] * 3,
                      "stage": ["tachyzoite", "undetermined", "not applicable"], "stage_confidence": [1, 0.2, np.nan],
                      "host_cell_type": ["fibroblast", "undetermined", "not applicable"],
                      "host_cell_type_confidence": [1, 0.5, np.nan],
                      "host_sex": ["male", "female", "not applicable"], "host_sex_confidence": [1, 1, np.nan],
                      "knockout": ["not applicable", "still expressed", "absent as claimed"],
                      "knockout_confidence": [np.nan, 0.3, 0.9],
                      "identity": ["consistent", "duplicate", "possible label swap"],
                      "identity_confidence": [np.nan, 0.8, 0.6]})
    c = q.outcome_counts(q.fact_outcomes(f)).set_index("check")
    assert c.loc["stage", "called"] == 1 and c.loc["stage", "undetermined"] == 1
    assert c.loc["knockout", "flagged"] == 1 and c.loc["knockout", "agrees"] == 1
    assert c.loc["duplicates and swaps", "flagged"] == 2


def test_strain_calls_matrix():
    t = pd.DataFrame([sc_row(), sc_row(run="R2", label_type="II", called_type="III", strain_status="mismatch"),
                      sc_row(run="R3", label_type=np.nan, called_type=np.nan, strain_status="undetermined")])
    m = q.strain_calls(t)
    assert m.loc["I", "I"] == 1 and m.loc["II", "III"] == 1 and m.loc["other / no label", "undetermined"] == 1


def test_runs_per_reference(tmp_path):
    s = {"studies": [{"study": "A", "completed_runs": 4}, {"study": "B", "completed_runs": 2}],
         "study_host_reference": {"A": "ME49_host", "B": "ME49_pig"},
         "own_strain": {"studies": [{"study": "A", "references": ["GT1_host"], "own_strain_runs": 3}]}}
    p = tmp_path / "snapshot.json"
    p.write_text(json.dumps(s))
    r = q.runs_per_reference(str(p)).set_index("reference")
    assert r.loc["ME49_host", "runs"] == 4 and r.loc["ME49_pig", "studies"] == 1
    assert r.loc["GT1_host (own strain)", "runs"] == 3


def test_ms_reason_classes(tmp_path):
    p = tmp_path / "p.tsv"
    pd.DataFrame({"project": ["a", "b", "c", "d"], "files": [1, 1, 1, 1], "genes": [2000, 10, 500, 900],
                  "admitted": [True, False, False, False],
                  "why_not": ["", "10 genes (< 100)", "curated as enrichment_ip: x",
                              "Spearman -0.06 with the existing proteome (< 0.15): enrichment-like"]}
                 ).to_csv(p, sep="\t", index=False)
    r = q.ms_projects(str(p)).set_index("project").reason
    assert list(r) == ["admitted", "fewer than 100 genes identified", "measures enrichment, not abundance",
                       "disagrees with the existing proteome"]


def test_refused_candidates(tmp_path):
    md = tmp_path / "x.md"
    md.write_text("| PXD1 | secretome | refused — the deposit is ***Cryptosporidium*** |\n"
                  "| PXD2 | slot | kept |\n")
    r = q.refused_candidates(str(md))
    assert list(r.candidate) == ["PXD1"] and r.reason.iloc[0] == "the deposit is Cryptosporidium"


def test_exclusion_grid_and_stability(tmp_path):
    idx = {"consensus": 500, "sets": {"": {"samples_excluded": 0, "ari_vs_all_samples": 1.0},
                                      "lib+myco": {"samples_excluded": 45, "ari_vs_all_samples": 0.7}}}
    p = tmp_path / "index.json"
    p.write_text(json.dumps(idx))
    g = q.exclusion_grid(str(p)).set_index("key")
    assert g.loc["none", "n_exclusions"] == 0 and g.loc["lib+myco", "n_exclusions"] == 2
    assert g.attrs["consensus"] == 500
    n = tmp_path / "numbers.json"
    n.write_text(json.dumps({"5": {"ari": [0.7, 0.8]}, "500": {"ari": [0.9]}}))
    s = q.stability(str(n))
    assert list(s.consensus_seeds) == [5, 5, 500]
