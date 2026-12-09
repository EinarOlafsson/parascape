"""Linked maps (instruction 53, Phase 2; Einar 2026-11-30 "Keep source open")."""
import numpy as np
import pandas as pd
import pytest

from parascape import linked_maps as L


def _tg():
    return pd.DataFrame({"gene_id": ["T1", "T2", "T3", "T4"], "orthogroup": ["OG1", "OG1", "OG2", None]})


def _pf():
    return pd.DataFrame({"gene_id": ["P1", "P2", "P3"], "orthogroup": ["OG1", "OG3", "OG1"]})


def test_parasite_maps_link_through_shared_orthogroups_as_a_union():
    carried = L.counterparts("Tg", _tg(), ["T1", "T3", "T4"], "Pf", _pf())
    assert carried.ids == ["P1", "P3"]                   # both members of OG1, never one chosen partner
    assert carried.unresolved == ["T3", "T4"]            # OG2 is not in Plasmodium; T4 has no orthogroup
    assert "from Toxoplasma to Plasmodium" in carried.summary()
    back = L.counterparts("Pf", _pf(), ["P1"], "Tg", _tg())
    assert back.ids == ["T1", "T2"] and back.grew


def test_the_same_space_through_another_lens_is_the_same_genes():
    carried = L.counterparts("Mm", _tg(), ["T2", "absent"], "Mm", _tg())
    assert carried.ids == ["T2"] and carried.unresolved == ["absent"]


def test_mouse_and_human_genes_link_through_the_ortholog_symbol():
    mm = pd.DataFrame({"gene_id": ["M1", "M2", "M3"], "human_ortholog": ["GNAI3", "CDC45", None]})
    hs = pd.DataFrame({"gene_id": ["H1", "H2", "H3"], "gene_name": ["GNAI3", "GNAI3", "APOH"]})
    carried = L.counterparts("Mm", mm, ["M1", "M2", "M3"], "Hs", hs)
    assert carried.ids == ["H1", "H2"]                   # a symbol on two Ensembl genes reaches both
    assert carried.unresolved == ["M2", "M3"]
    assert L.counterparts("Hs", hs, ["H2"], "Mm", mm).ids == ["M1"]


def test_maps_with_no_link_say_so_rather_than_highlight_nothing():
    assert L.rule("Tg", "Hs") == ""
    with pytest.raises(KeyError, match="no link"):
        L.counterparts("Tg", _tg(), ["T1"], "Hs", pd.DataFrame({"gene_id": ["H1"]}))
    assert "orthogroup" in L.rule("Tg", "Pf") and "pack" in L.rule("HsP", "Hs")


