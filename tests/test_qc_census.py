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


def test_check_rules_carries_the_thresholds_the_checks_use():
    from parascape import strain_check as sc
    r = q.check_rules().set_index("check")
    assert list(r.columns) == ["panel", "counted", "positive", "undetermined", "not_positive", "reported"]
    for name in ("mycoplasma", "virus", "host species", "parasite species", "strain"):
        assert name in r.index
    assert f"{sc.MYCO_CONTAMINATED:.0f}" in r.loc["mycoplasma", "positive"]
    assert f"{sc.MYCO_TRACE:.0f}" in r.loc["mycoplasma", "positive"]
    assert str(sc.VIRUS_MIN_READS) in r.loc["virus", "positive"]
    assert f"{sc.VIRUS_MIN_COVERAGE:.0%}" in r.loc["virus", "positive"]
    assert str(sc.MIN_HOST_READS) in r.loc["host species", "undetermined"]
    assert str(sc.MIN_SPECIES_READS) in r.loc["parasite species", "positive"]
    assert f"{sc.FIT:.0%}" in r.loc["strain", "positive"]
    assert str(sc.MIN_SITES) in r.loc["strain", "undetermined"]
    assert q.check_rules().attrs["k"] == sc.K


def test_check_panels_and_sequences_read_a_panel_folder(tmp_path):
    (tmp_path / "mycoplasma.json").write_text(json.dumps(
        {"kind": "containment", "k": 31, "sampling": "1/1", "n_kmers": 12, "groups": ["A", "B"],
         "kmers_per_group": {"A": 7, "B": 5}, "built": "2026-12-05T00:00:00", "version": "1",
         "what": "mollicutes",
         "sources": {"A": {"file": "/x/a.fna.gz", "assembly": "GCF_1", "sha256": "aa", "bytes": 10,
                           "url": "https://example/a"},
                     "B": {"file": "/x/b.fna.gz", "assembly": "GCF_2", "sha256": "bb", "bytes": 20,
                           "url": "https://example/b"}}}))
    (tmp_path / "calibration.json").write_text(json.dumps({"no": "kind key"}))
    (tmp_path / "sources.json").write_text(json.dumps(
        {"mycoplasma:A": {"file": "/x/a.fna.gz", "assembly": "GCF_1", "sha256": "aa"},
         "virus:V": {"file": "/x/v.fa", "accessions": ["OZ1", "OZ2"], "sha256": "cc"}}))
    p = q.check_panels(str(tmp_path))
    assert list(p.panel) == ["mycoplasma.npz"] and p.kmers.iloc[0] == 12
    assert p.kmers_smallest_group.iloc[0] == 5 and p.kmers_largest_group.iloc[0] == 7
    s = q.panel_sequences(str(tmp_path))
    assert list(s.group) == ["A", "B", "V"]
    assert list(s.loc[s.group == "A", "kmers_in_panel"]) == [7]          # from the panel it went into
    assert s.loc[s.group == "V", "accession"].iloc[0] == "OZ1, OZ2"      # not in a panel, still listed
    assert len(s[s.file == "a.fna.gz"]) == 1                             # listed once, not twice


def test_positive_calls_counts_the_reads_behind_each_call():
    t = pd.DataFrame({
        "run": ["r1", "r2", "r3"], "study": ["s", "s", "s"], "organism": ["toxoplasma"] * 3,
        "source": ["reads", "reads", "mapping_rate"],
        "reads_sampled": [2_000_000, 2_000_000, 2_000_000],
        "mycoplasma_status": ["contaminated", "clean", "contaminated"],
        "mycoplasma_rpm": [500.0, 1.0, 900.0], "mycoplasma_top": ["M. hyorhinis", None, "M. orale"],
        "mycoplasma_confidence": [1.0, 1.0, 1.0], "mycoplasma_strain": ["MHR404", None, None],
        "viruses_detected": [None, "Squirrel monkey retrovirus", None],
        "virus_rpm": [None, "Squirrel monkey retrovirus=46.5", None], "virus_confidence": [None, 0.7, None],
        "species_status": ["match", "mismatch", "match"], "species_called": [None, "Plasmodium falciparum", None],
        "species_share": [None, 0.9, None], "species_confidence": [None, 0.8, None],
        "strain_status": ["mismatch", "match", "match"], "label": ["II", None, None], "called": ["I", None, None],
        "strain_confidence": [0.9, None, None], "informative_sites": [120, None, None],
        "differs": [0.12, None, None]})
    p = q.positive_calls(t)
    assert set(p.run) == {"r1", "r2"}                      # the mapping-rate row is not a read check
    myco = p[(p.run == "r1") & (p.check == "mycoplasma")].iloc[0]
    assert myco.supported_reads == 1000                    # 500 per million of 2,000,000 reads
    vir = p[p.check == "virus"].iloc[0]
    assert vir.call.endswith("Squirrel monkey retrovirus") and vir.supported_reads == 93
    assert list(p[p.check == "strain"].call) == ["labelled II, called I"]
    assert q.positive_calls(t, runs=["r2"]).run.unique().tolist() == ["r2"]
