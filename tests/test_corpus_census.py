"""Corpus census of a release: studies, samples, years and gene coverage per data type (item 137)."""
import json

import numpy as np
import pandas as pd

from parascape import corpus_census as cc


def test_rna_studies_from_snapshot_and_ena(tmp_path):
    snap = tmp_path / "snapshot.json"
    snap.write_text(json.dumps({"studies": [{"study": "GSE1", "completed_runs": 3},
                                            {"study": "GSE2", "completed_runs": 2}]}))
    pd.DataFrame({"run_accession": ["R1", "R2"], "study_accession": ["PRJNA1", "PRJNA2"],
                  "study": ["GSE1", "GSE2"]}).to_csv(tmp_path / "sample_design.tsv", sep="\t", index=False)
    ena = tmp_path / "ena"
    ena.mkdir()
    pd.DataFrame({"first_public": ["2019-03-01", "2018-07-02"]}).to_csv(ena / "PRJNA1.tsv", sep="\t", index=False)
    t = cc.rna_studies(str(snap), str(ena))
    assert list(t.samples) == [3, 2]
    assert t.loc[t.accession == "GSE1", "deposit_year"].item() == 2018      # earliest first_public
    assert np.isnan(t.loc[t.accession == "GSE2", "deposit_year"].item())    # no report: unknown, not guessed
    assert set(t.category) == {"transcript"}


def test_ms_category_from_project_type(tmp_path):
    p = tmp_path / "p.tsv"
    pd.DataFrame({"project": ["PXD1", "PXD1", "PXD2", "PXD3"], "files": [2, 3, 4, 1]}).to_csv(p, sep="\t", index=False)
    c = tmp_path / "c.tsv"
    pd.DataFrame({"project": ["PXD1", "PXD2"], "experiment_type": ["enrichment_ip", "ptm_enrichment"]}
                 ).to_csv(c, sep="\t", index=False)
    t = cc.ms_studies(str(p), str(c)).set_index("accession")
    assert t.loc["PXD1", "samples"] == 5                     # both instruments of one project
    assert t.loc["PXD1", "category"] == "interaction"
    assert t.loc["PXD2", "category"] == "modification"
    assert t.loc["PXD3", "category"] == "protein_abundance"  # searched, not curated


def test_combine_counts_a_study_once_per_category():
    a = pd.DataFrame([{"accession": "GSE1", "category": "transcript", "origin": cc.ORIGIN_READS,
                       "detail": "", "samples": 4, "pmids": "", "deposit_year": 2019}])
    b = pd.DataFrame([{"accession": "GSE1", "category": "transcript", "origin": cc.ORIGIN_TABLE,
                       "detail": "", "samples": 2, "pmids": "", "deposit_year": 2019},
                      {"accession": "GSE1", "category": "chromatin", "origin": cc.ORIGIN_TABLE,
                       "detail": "", "samples": 1, "pmids": "", "deposit_year": 2019}])
    t = cc.combine(b, a)
    assert len(t) == 2
    assert t.set_index("category").loc["transcript", "origin"] == cc.ORIGIN_READS


def test_years_prefer_publication_and_say_which():
    t = pd.DataFrame({"accession": ["a", "b", "c"], "pmids": ["11;12", "", "99"],
                      "deposit_year": [2020, 2017, np.nan]})
    y = cc.assign_years(t, {"11": 2016, "12": 2014})
    assert list(y.year_source) == ["publication", "deposit", "none"]
    assert y.year.iloc[0] == 2014 and y.year.iloc[1] == 2017 and np.isnan(y.year.iloc[2])


def test_parse_esummary():
    payload = {"result": {"uids": ["1", "2"], "1": {"pubdate": "2019 Mar 4"}, "2": {"pubdate": ""}}}
    assert cc.parse_esummary(payload) == {"1": 2019}


def test_gene_matrix_orders_genes_and_columns():
    nodes = pd.DataFrame({"gene_id": ["g1", "g2", "g3"]})
    M = pd.DataFrame({"transcript": [True, True, True], "place": [False, True, False],
                      "fitness": [True, True, False]}, index=nodes.gene_id)
    import parascape.aggregate_corpus as ag
    orig = ag.is_measured
    ag.is_measured = lambda n, organism=None: M
    try:
        G = cc.gene_matrix(nodes, categories=("transcript", "fitness", "place"))
    finally:
        ag.is_measured = orig
    assert list(G.columns) == ["transcript", "fitness", "place"]
    assert list(G.index) == ["g2", "g1", "g3"]
    assert list(cc.types_per_gene(G)) == [0, 1, 1, 1]


def test_per_year_fills_gaps():
    t = pd.DataFrame({"accession": ["a", "b", "c"], "category": ["transcript", "chromatin", "transcript"],
                      "year": [2010, 2013, np.nan]})
    m = cc.per_year(t)
    assert list(m.index) == [2010, 2011, 2012, 2013]
    assert m.loc[2010, "transcript"] == 1 and m.values.sum() == 2
