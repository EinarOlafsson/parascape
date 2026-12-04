"""Parsing and classification rules of scripts/plasmodium/discover_datasets.py (no network)."""
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def m():
    path = ROOT / "scripts" / "plasmodium" / "discover_datasets.py"
    spec = importlib.util.spec_from_file_location("plasmodium_discover_datasets", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_species_name_strips_strain_and_subspecies(m):
    assert m.species_name("Plasmodium falciparum 3D7") == "P. falciparum"
    assert m.species_name("Plasmodium chabaudi chabaudi") == "P. chabaudi"
    assert m.species_name("Plasmodium sp.") == "Plasmodium sp."
    assert m.species_name("Homo sapiens") == "Homo sapiens"


def test_species_groups(m):
    assert m.species_group("P. falciparum") == "P. falciparum"
    assert m.species_group("P. vivax") == "P. vivax"
    assert {m.species_group(f"P. {s}") for s in ("berghei", "yoelii", "chabaudi", "vinckei")} == {"rodent"}
    assert m.species_group("P. knowlesi") == "other"


def run(strategy, source="TRANSCRIPTOMIC", title="Stage transcriptomes"):
    return {"library_strategy": strategy, "library_source": source, "study_title": title}


def test_ena_modality_assays(m):
    assert m.ena_modality(run("RNA-Seq"))[0] == "bulk RNA-seq"
    assert m.ena_modality(run("RNA-Seq", "TRANSCRIPTOMIC SINGLE CELL"))[0] == "single-cell RNA-seq"
    assert m.ena_modality(run("RNA-Seq", title="Ribosome profiling of schizonts"))[0] == "ribosome profiling"
    assert m.ena_modality(run("ChIP-Seq", "GENOMIC")) == ("chromatin", "ChIP-seq")
    assert m.ena_modality(run("Hi-C", "GENOMIC"))[0] == "chromatin"
    assert m.ena_modality(run("Bisulfite-Seq", "GENOMIC"))[0] == "DNA methylation"
    assert m.ena_modality(run("RIP-Seq"))[0] == "RIP/CLIP-seq"


def test_ena_modality_separates_screens_from_population_genomics(m):
    assert m.ena_modality(run("WGS", "GENOMIC", "Pf3k field isolates"))[0] == "population genomics (DNA)"
    assert m.ena_modality(run("AMPLICON", "GENOMIC", "MalariaGEN amplicon panel"))[0] == "population genomics (DNA)"
    assert m.ena_modality(run("AMPLICON", "GENOMIC", "PlasmoGEM barcode sequencing"))[0] == "genetic screen"
    assert m.ena_modality(run("Tn-Seq", "GENOMIC", "anything"))[0] == "genetic screen"
    assert m.ena_modality(run("WGS", "GENOMIC", "piggyBac saturation mutagenesis"))[0] == "genetic screen"


def test_ms_modality(m):
    assert m.ms_modality("hyperLOPIT spatial proteome of schizonts") == "proteomics: spatial/LOPIT"
    assert m.ms_modality("DSSO cross-linking mass spectrometry") == "proteomics: crosslinking MS"
    assert m.ms_modality("TurboID proximity labelling of the IMC") == "proteomics: IP/pull-down/proximity"
    assert m.ms_modality("phosphoproteome of gametocytes") == "proteomics: PTM"
    assert m.ms_modality("proteome of extracellular vesicles secreted protein") == "proteomics: secretome/EV"
    assert m.ms_modality("whole-cell proteome of blood stages") == "proteomics: whole proteome"
    assert m.ms_modality("untargeted metabolomics of infected red cells") == "metabolomics/lipidomics"


def test_geo_modalities(m):
    assert m.geo_modalities("Expression profiling by array") == [("microarray", "expression array", True)]
    got = m.geo_modalities("Expression profiling by array; Genome binding/occupancy profiling by high throughput sequencing")
    assert got == [("microarray", "expression array", True), ("chromatin", "ChIP-seq", False)]
    assert m.geo_modalities("Genome variation profiling by array")[0][0] == "population genomics (DNA)"


def test_probe_verdict(m):
    assert m.probe_verdict("206", 65536, b"\x1f\x8b\x08", "https://x/a.fastq.gz")[0] == "ok"
    assert m.probe_verdict("200", 900, b"<!DOCTYPE html><title>Log in</title>", "https://x/a.raw")[0] == "needs login"
    assert m.probe_verdict("403", 0, b"", "https://x/a.raw")[0] == "needs login"
    assert m.probe_verdict("404", 120, b"<html>missing", "https://x/a.raw")[0] == "not downloadable"
    assert m.probe_verdict("206", 65536, b"PK\x03\x04", "https://x/a.txt.gz")[0] == "not downloadable"
    assert m.probe_verdict("", 65536, b"\x00\x01", "ftp://x/a.raw")[0] == "ok"


def test_summarize_counts_only_downloadable_samples(m):
    recs = [m.rec(modality="bulk RNA-seq", species="P. falciparum", species_group="P. falciparum", status="ok", n_samples=4, total_bytes=2e9),
            m.rec(modality="bulk RNA-seq", species="P. falciparum", species_group="P. falciparum", status="not downloadable", n_samples=9, total_bytes=5e9)]
    assert m.summarize(recs) == [("bulk RNA-seq", "P. falciparum", "P. falciparum", 2, 1, 4, 2.0)]


def test_download_tiers_and_order(m):
    small = m.rec(modality="proteomics: PTM", status="ok", total_bytes=2e9, accession="PXD1")
    tiny = m.rec(modality="chromatin", status="ok", total_bytes=1e8, accession="PRJ1")
    big = m.rec(modality="bulk RNA-seq", status="ok", total_bytes=50e9, accession="PRJ2")
    sc = m.rec(modality="single-cell RNA-seq", status="ok", total_bytes=1e9, accession="PRJ3")
    dead = m.rec(modality="bulk RNA-seq", status="not downloadable", total_bytes=1e9, accession="PRJ4")
    reseq = m.rec(modality="population genomics (DNA)", excluded="population genomics (DNA resequencing)", total_bytes=1e6, accession="PRJ5")
    host = m.rec(modality="bulk RNA-seq", excluded="host/vector only (no Plasmodium reads)", total_bytes=1e6, accession="PRJ6")
    q = m.assign_order([small, tiny, big, sc, dead], [reseq, host])
    assert [r["accession"] for r in q] == ["PRJ1", "PXD1", "PRJ3", "PRJ2", "PRJ5"]
    assert [r["tier"] for r in q] == [1, 1, 2, 2, 3]
    assert q[-1]["cumulative_bytes"] == int(1e8 + 2e9 + 1e9 + 50e9 + 1e6)
    assert dead["download_order"] == "" and host["tier"] == ""


def test_url_variants_only_for_ebi_file_hosts(m):
    v = m.url_variants("https://ftp.sra.ebi.ac.uk/vol1/fastq/x.fastq.gz")
    assert v == ["https://ftp.sra.ebi.ac.uk/vol1/fastq/x.fastq.gz", "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/x.fastq.gz", "http://ftp.sra.ebi.ac.uk/vol1/fastq/x.fastq.gz"]
    assert m.url_variants("https://ftp.ncbi.nlm.nih.gov/geo/a.gz") == ["https://ftp.ncbi.nlm.nih.gov/geo/a.gz"]


def test_probe_verdict_rejects_error_bodies(m):
    body = b'<?xml version="1.0"?><ns4:errorBean><errMsg>Article is not open access one</errMsg></ns4:errorBean>'
    assert m.probe_verdict("200", len(body), body, "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC1/supplementaryFiles")[0] == "not downloadable"
