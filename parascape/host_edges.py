"""Edge layers of the human and mouse gene maps (instruction 53.d; Einar 2026-11-30: "Measured PPI + coexpression").

Two layers, each named for its evidence, built by `scripts/host_edges/build_host_edges.py` into
`<data>/host_edges/<hs|mm>_gene_edges.parquet` (gene_a, gene_b, layer, weight; one row per undirected pair):

* `host_ppi`: STRING v12.0 pairs measured in that species, `experiments` or `database` channel >= 400; no text
  mining, no transferred evidence. Weight = the larger channel / 1000.
* `host_coexpression`: correlation across our own processed host RNA-seq (verified runs of the app snapshot,
  each study centred on itself), each gene's 10 strongest partners with r >= 0.6. Weight = r.

A release ships the tables in its data folder; a source checkout reads them from `parascape/data/host_edges`.
Pairs whose genes are not both in the map being drawn are left out, and how many is reported.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from . import paths

LAYERS = ("host_ppi", "host_coexpression")
FILES = {"Hs": "hs_gene_edges.parquet", "Mm": "mm_gene_edges.parquet"}
HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "host_edges")


def path(code: str) -> str | None:
    """Where the edge table of a host gene map is: the data release first, the source checkout second."""
    if code not in FILES:
        return None
    for root in (os.path.join(paths.data_dir(), "host_edges"), HERE):
        candidate = os.path.join(root, FILES[code])
        if os.path.exists(candidate):
            return candidate
    return None


def load(code: str, nodes: pd.DataFrame) -> dict:
    """The edge layers of one host gene map, as {layer: {"a", "b", "w", "r"}} over the rows of `nodes`.

    Empty when no table is installed: a map with no edges, as before, rather than an error.
    """
    where = path(code)
    if where is None:
        return {}
    table = pd.read_parquet(where)
    row = pd.Series(np.arange(len(nodes)), index=nodes["gene_id"].astype(str))
    row = row[~row.index.duplicated()]
    out = {}
    for layer in LAYERS:
        t = table[table["layer"] == layer]
        a = t["gene_a"].astype(str).map(row)
        b = t["gene_b"].astype(str).map(row)
        ok = a.notna() & b.notna()
        if not ok.any():
            continue
        w = t["weight"].to_numpy(dtype=np.float32)[ok.to_numpy()]
        out[layer] = {"a": a[ok].to_numpy(dtype=np.int64), "b": b[ok].to_numpy(dtype=np.int64), "w": w, "r": w,
                      "dropped": int((~ok).sum())}
    return out
