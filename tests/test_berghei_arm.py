"""The native P. berghei arm: the PlasmoGEM snapshot, the space declaration and its provenance.

The pack itself is built by `scripts/build_berghei_space_notebook.py` against the gene build on disk, so
these tests check what travels in the repository: the acquisition script's flattening, the deposit table it
produced, the space declaration that reads it, and the dataset records that say where every column came from.
"""
from __future__ import annotations

import importlib.util
import json
import os

import pandas as pd
import pytest

from parascape import datasets, organisms as O, space_catalogue
from parascape.spaces.berghei import BERGHEI_SPACE

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEPOSIT = os.path.join(REPO, "parascape", "data", "deposit_plasmogem_phenotypes.tsv")
#: the eight tracks of the four genome-scale screens, and the seven whose columns come from the API
TRACKS = ("blood", "male_gametocyte", "female_gametocyte", "male_fertility", "female_fertility",
          "oocyst", "sporozoite", "liver")
API_TRACKS = tuple(t for t in TRACKS if t != "blood")


def _fetcher():
    path = os.path.join(REPO, "scripts", "fetch_plasmogem_phenotypes.py")
    spec = importlib.util.spec_from_file_location("fetch_plasmogem_phenotypes", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _cache(tmp_path, gene, stages, product="dynein light chain, putative"):
    record = {"gene_id": gene,
              "gene": {"data": {"id": gene[:-1], "name": None, "product": product,
                                "resource_availability": {"knockout_vector": "available"},
                                "species": {"id": 1, "name": "Plasmodium berghei"}}},
              "phenotypes": {"data": {"gene_id": gene, "stages": stages}}}
    (tmp_path / f"{gene}.json").write_text(json.dumps(record))


def test_the_space_is_keyed_by_pbanka_genes_and_names_every_screen():
    assert BERGHEI_SPACE.code == O.BERGHEI and BERGHEI_SPACE.kind == O.PARASITE
    assert BERGHEI_SPACE.matches("PBANKA_0100021") and not BERGHEI_SPACE.matches("PF3D7_0100100")
    # the organelle genomes are named apart and must not be refused by a digits-only pattern
    assert BERGHEI_SPACE.matches("PBANKA_API00120") and BERGHEI_SPACE.matches("PBANKA_MIT01900")
    assert not BERGHEI_SPACE.matches("PBANKA_ABC00120")
    assert BERGHEI_SPACE.graph and BERGHEI_SPACE.distribution == "pack"
    # one target per screen readout, and the blood stage keeps the published class rather than a second column
    assert "plasmogem_phenotype" in BERGHEI_SPACE.targets
    assert not any(t.startswith("pgem_blood") for t in BERGHEI_SPACE.targets + BERGHEI_SPACE.numbers)
    for track in API_TRACKS:
        assert f"pgem_{track}_call" in BERGHEI_SPACE.targets, track


def test_the_space_is_listed_with_its_state_instead_of_being_hidden():
    assert "Pb" in space_catalogue.PACK_SPACES
    assert space_catalogue._host_space("Pb") is BERGHEI_SPACE
    entry = [e for e in space_catalogue.catalogue() if e.code == "Pb"]
    assert len(entry) == 1 and entry[0].species == "Plasmodium berghei"
    assert entry[0].state in ("unavailable", "installable", "installed")


def test_a_dataset_may_name_a_space_that_is_distributed_as_a_pack():
    assert "Pb" in datasets.declared_organisms()
    with pytest.raises(ValueError):
        datasets.Dataset("x", "x", "DNA", "screen", "x", organism="Zz")


def test_every_berghei_dataset_names_its_screen_and_the_columns_it_produces():
    native = [d for d in datasets.registry() if d.organism == "Pb"]
    assert len(native) >= 4, "the four genome-scale PlasmoGEM screens each need a record"
    columns = set(BERGHEI_SPACE.targets) | set(BERGHEI_SPACE.numbers)
    produced = set()
    for d in native:
        assert d.columns, d.key
        if d.level == "reference" and d.kind == "literature":
            # The rodent-malaria literature arm (item 138) is read from hundreds of papers, so it
            # names its corpus and the service it was fetched from instead of one pmid.
            assert d.accession and d.url, d.key
            continue
        assert d.pmid and d.citation, d.key
        produced |= set(d.columns)
    assert columns <= produced, sorted(columns - produced)


@pytest.mark.skipif(not os.path.exists(DEPOSIT), reason="the PlasmoGEM snapshot is not in this checkout")
def test_the_deposit_snapshot_holds_canonical_genes_and_every_track():
    table = pd.read_csv(DEPOSIT, sep="\t", dtype={"gene_id": str})
    assert table.gene_id.is_unique and table.gene_id.map(BERGHEI_SPACE.matches).all()
    for track in TRACKS:
        for suffix in ("value", "sd", "call"):
            assert f"pgem_{track}_{suffix}" in table.columns, track
        assert table[f"pgem_{track}_value"].notna().sum() > 100, track
    # a call that means the screen could not answer must survive as itself, not become a negative result
    calls = set(table.pgem_liver_call.dropna()) | set(table.pgem_male_fertility_call.dropna())
    assert {"No power", "No data"} & calls


def test_flattening_keeps_one_row_per_gene_and_refuses_two_measures_in_one_track(tmp_path):
    module = _fetcher()
    _cache(tmp_path, "PBANKA_0100011",
           {"blood": {"measure": "relative growth rate", "value": 0.99, "standard_deviation": 0.01,
                      "phenotype_call": "Dispensable"},
            "liver": {"measure": "conversion rate", "value": -0.5, "standard_deviation": 0.08,
                      "phenotype_call": "No power"}})
    _cache(tmp_path, "PBANKA_0100021", {})
    destination = tmp_path / "deposit.tsv"
    summary = module.flatten(str(tmp_path), ["PBANKA_0100011", "PBANKA_0100021"], str(destination))
    table = pd.read_csv(destination, sep="\t", dtype={"gene_id": str})
    assert list(table.gene_id) == ["PBANKA_0100011", "PBANKA_0100021"]
    assert summary["per_track"]["blood"] == 1 and summary["per_track"]["liver"] == 1
    assert summary["per_track"]["oocyst"] == 0
    assert table.loc[0, "pgem_liver_call"] == "No power" and pd.isna(table.loc[1, "pgem_liver_call"])
    assert table.loc[0, "knockout_vector"] == "available"

    _cache(tmp_path, "PBANKA_0100031",
           {"blood": {"measure": "log2 fold change", "value": 1.0, "standard_deviation": 0.1,
                      "phenotype_call": "Reduced"}})
    with pytest.raises(SystemExit):
        module.flatten(str(tmp_path), ["PBANKA_0100011", "PBANKA_0100031"], str(destination))


def test_an_incomplete_cache_is_refused_rather_than_silently_short(tmp_path):
    module = _fetcher()
    _cache(tmp_path, "PBANKA_0100011", {})
    with pytest.raises(SystemExit):
        module.flatten(str(tmp_path), ["PBANKA_0100011", "PBANKA_0100021"], str(tmp_path / "out.tsv"))


def test_the_gene_list_comes_from_the_annotation_and_drops_nothing(tmp_path):
    module = _fetcher()
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(
        ">PBANKA_0100021.1 | gene=PBANKA_0100021 | gene_product=one | protein_length=10\nMA\n"
        ">PBANKA_0100021.2 | gene=PBANKA_0100021 | gene_product=one | protein_length=10\nMA\n"
        ">PBANKA_0100011.1 | gene=PBANKA_0100011 | gene_product=two | protein_length=20\nMA\n")
    assert module.gene_ids(str(fasta)) == ["PBANKA_0100011", "PBANKA_0100021"]
