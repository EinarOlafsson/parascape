"""Where the built label tables live, and how to read them.

`label_types.build(space)` makes the labels; the result is kept beside the program as
`data/label_types/<space>_label_types.parquet` so a reader does not have to rebuild them. Three
places were reading that file with their own copy of the path, and the paper figures were reading
a copy of it from a scratch directory that a cleanup could remove (Einar 2026-12-24: the paper
must be reproducible from ParaScape). One function now answers "where are the labels".

    from parascape import label_tables as LT

    labels = LT.load("tg")              # gene_id, type, label, evidence, provenance, value, ...
    labels = LT.load("pf", columns=["gene_id", "type", "value"])
"""
from __future__ import annotations

import os

import pandas as pd

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "label_types")
SPACES = ("tg", "pf")


def path(space: str) -> str:
    """The file holding the built labels of one gene space."""
    space = space.lower()
    if space not in SPACES:
        raise ValueError("unknown gene space %r; one of %s" % (space, ", ".join(SPACES)))
    return os.path.join(DATA, "%s_label_types.parquet" % space)


def load(space: str, columns=None) -> pd.DataFrame:
    """The long label table of one gene space: one row per gene and label it carries."""
    return pd.read_parquet(path(space), columns=list(columns) if columns else None)


def catalogue(space: str) -> pd.DataFrame:
    """One row per label type: what it is, its evidence category and what it rests on."""
    space = space.lower()
    if space not in SPACES:
        raise ValueError("unknown gene space %r; one of %s" % (space, ", ".join(SPACES)))
    return pd.read_csv(os.path.join(DATA, "%s_label_catalogue.tsv" % space), sep="\t")
