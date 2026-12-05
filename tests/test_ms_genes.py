"""Gene-level protein abundance from Sage label-free tables (Einar 2026-11-26)."""
import numpy as np
import pandas as pd

from parascape import ms_genes as M


def _lfq():
    rows = []
    for i in range(5):            # gene A: 5 unique peptides
        rows.append(("PEPA%d" % i, 2, "TGME49_000001-t26_1-p1", 0.001, 2 ** (20 - i), 2 ** (21 - i)))
    rows.append(("SHARED", 2, "TGME49_000002-t26_1-p1;HOST_ENSP00000000001.1", 0.001, 2 ** 25, 2 ** 25))
    rows.append(("TWOGENES", 2, "TGME49_000001-t26_1-p1;TGME49_000003-t26_1-p1", 0.001, 2 ** 25, 2 ** 25))
    rows.append(("BADQ", 2, "TGME49_000004-t26_1-p1", 0.2, 2 ** 25, 2 ** 25))
    rows.append(("PEPB", 2, "TGME49_000005-t26_1-p1", 0.001, 2 ** 10, 0.0))
    t = pd.DataFrame(rows, columns=["peptide", "charge", "proteins", "q_value", "f1.mzML.gz", "f2.mzML.gz"])
    t["score"] = 1.0
    t["spectral_angle"] = 0.9
    return t


def test_only_confident_peptides_unique_to_one_parasite_gene_count():
    G, peptides = M.gene_table(_lfq())
    assert set(G.index) == {"TGME49_000001", "TGME49_000005"}
    assert peptides["TGME49_000001"] == 5


def test_top3_and_an_unmeasured_file_is_missing_not_zero():
    lfq = _lfq()
    G, _ = M.gene_table(lfq)
    raw = np.log2(np.mean([2 ** 20, 2 ** 19, 2 ** 18]))       # top 3 of gene A in file 1
    # median-centred: compare differences between genes within a file
    assert np.isnan(G.loc["TGME49_000005", "f2.mzML.gz"])
    assert np.isclose(G.loc["TGME49_000001", "f1.mzML.gz"] - G.loc["TGME49_000005", "f1.mzML.gz"], raw - 10)


def test_the_summary_counts_what_a_project_contributes():
    lfq = _lfq()
    G, _ = M.gene_table(lfq)
    s = M.summary("PXDTEST", lfq, G, labelled=False)
    assert s["genes_quantified"] == 2 and s["files"] == 2 and s["genes_in_every_file"] == 1


# ---------------------------------------------------------------- item 125: admission at use, not at build
def _project_tables(tmp_path):
    projects = pd.DataFrame({
        "column": ["msu_A", "msu_B", "msu_C", "msu_D"], "project": list("ABCD"), "instrument": "sage_FTMS",
        "files": 3, "experiment_type": ["whole_proteome", "whole_proteome", "enrichment_ip", "not curated"],
        "abundance_meaningful": [True, True, False, None], "genes": [500, 50, 800, 400],
        "rho_existing_proteome": [0.5, 0.6, 0.4, 0.05]})
    projects["why_not"] = [M.why_not(g, r, None if t == "not curated" else t, a) for g, r, t, a in
                           zip(projects.genes, projects.rho_existing_proteome, projects.experiment_type,
                               projects.abundance_meaningful)]
    projects["admitted"] = projects["why_not"] == ""
    projects.to_csv(tmp_path / M.PROJECTS_TSV, sep="\t", index=False)
    genes = [f"TGME49_{i:06d}" for i in range(6)]
    full = pd.DataFrame({"gene_id": genes, **{c: np.arange(6, dtype="float32") + k
                                              for k, c in enumerate(projects.column)}})
    full.to_parquet(tmp_path / M.TABLE_ALL, index=False)
    full[["gene_id"] + list(projects.column[projects.admitted])].to_parquet(tmp_path / M.TABLE, index=False)
    return projects


def test_every_project_is_kept_and_admission_is_a_parameter_of_use(tmp_path):
    _project_tables(tmp_path)
    quiet = dict(root=str(tmp_path), log=lambda *a: None)
    assert list(M.labels(**quiet).columns) == ["msu_A"]                        # the default: as before
    assert list(M.labels(min_genes=10, **quiet).columns) == ["msu_A", "msu_B"]
    assert list(M.labels(min_rho=None, **quiet).columns) == ["msu_A", "msu_D"]
    assert set(M.labels(min_genes=None, min_rho=None, abundance_only=False, **quiet).columns) == \
        {"msu_A", "msu_B", "msu_C", "msu_D"}


def test_default_thresholds_through_the_full_table_match_the_shipped_table(tmp_path):
    _project_tables(tmp_path)
    quiet = dict(root=str(tmp_path), log=lambda *a: None)
    d = M.labels(**quiet)
    x = M.labels(min_rho=M.MIN_RHO_PROTEOME + 1e-12, **quiet)               # forces the full-table path
    pd.testing.assert_frame_equal(d, x.reindex(index=d.index, columns=d.columns))


def test_peptide_thresholds_are_parameters():
    G, _ = M.gene_table(_lfq(), q_max=0.5)
    assert "TGME49_000004" in G.index                                         # BADQ (q 0.2) now counts
