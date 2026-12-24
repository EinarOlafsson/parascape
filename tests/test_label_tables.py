"""The label tables are found through ParaScape, not through a path a caller wrote out."""
from __future__ import annotations

import os

import pytest

from parascape import label_tables as LT


@pytest.mark.parametrize("space", ["tg", "pf", "TG"])
def test_path_exists(space):
    assert os.path.exists(LT.path(space))


def test_unknown_space_is_refused():
    with pytest.raises(ValueError):
        LT.path("mouse")
    with pytest.raises(ValueError):
        LT.catalogue("mouse")


def test_load_has_the_columns_the_paper_reads():
    d = LT.load("tg")
    assert {"gene_id", "type", "label", "evidence", "provenance", "value"} <= set(d.columns)
    assert len(d) > 1000
    assert d["evidence"].isin(["experimental", "orthology", "computational"]).all()


def test_columns_are_honoured():
    d = LT.load("pf", columns=["gene_id", "type", "value"])
    assert list(d.columns) == ["gene_id", "type", "value"]


def test_catalogue_lists_the_types_of_the_table():
    c = LT.catalogue("tg")
    assert len(c) > 10
    assert "type" in c.columns
