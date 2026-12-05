"""Edge layers of the human and mouse gene maps (instruction 53.d; Einar 2026-11-30: "Measured PPI + coexpression").

Two layers, each named for its evidence, built by `scripts/host_edges/build_host_edges.py` into
`<data>/host_edges/<hs|mm>_gene_edges.parquet` (gene_a, gene_b, layer, weight; one row per undirected pair):

* `host_ppi`: STRING v12.0 pairs measured in that species, `experiments` or `database` channel >= 400; no text
  mining, no transferred evidence. Weight = the larger channel / 1000.
* `host_coexpression`: correlation across our own processed host RNA-seq (verified runs of the app snapshot,
  each study centred on itself), each gene's 10 strongest partners with r >= 0.6. Weight = r.

Item 125 (retain everything, filter on use): the build also keeps every STRING pair with an `experiments` or
`database` score (`<sp>_ppi_all.parquet`) and each gene's 50 strongest co-expression partners with r and rank
(`<sp>_coexpression_top.parquet`); `load(..., min_string=, min_r=, top_k=)` applies other cut-offs to those.

A release ships the tables in its data folder; a source checkout reads them from `parascape/data/host_edges`.
Pairs whose genes are not both in the map being drawn are left out, and how many is reported.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from . import paths

LAYERS = ("host_ppi", "host_coexpression")
MIN_STRING, MIN_R, TOP_K = 400, 0.6, 10          # the shipped table's cut-offs (scripts/host_edges/build_host_edges.py)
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


def _undirected(a, b) -> pd.DataFrame:
    a, b = np.asarray(a, dtype=object), np.asarray(b, dtype=object)
    return pd.DataFrame({"gene_a": np.where(a < b, a, b), "gene_b": np.where(a < b, b, a)})


def table_at(where: str, min_string=None, min_r=None, top_k=None) -> pd.DataFrame:
    """The edge table at other cut-offs, from the every-pair tables beside the shipped one at `where`
    (None = the shipped cut-off for that rule). Raises FileNotFoundError when they are not installed."""
    folder, sp = os.path.dirname(where), os.path.basename(where).split("_", 1)[0]
    ms = MIN_STRING if min_string is None else min_string
    p = pd.read_parquet(os.path.join(folder, f"{sp}_ppi_all.parquet"))
    p = p[np.maximum(p["experimental"], p["database"]) >= ms]
    ppi = pd.DataFrame({"gene_a": p["gene_a"], "gene_b": p["gene_b"], "layer": "host_ppi",
                        "weight": np.maximum(p["experimental"], p["database"]).to_numpy() / 1000.0})
    t = pd.read_parquet(os.path.join(folder, f"{sp}_coexpression_top.parquet"))
    t = t[(t["rank"] <= (TOP_K if top_k is None else top_k)) & (t["r"] >= (MIN_R if min_r is None else min_r))]
    co = _undirected(t["gene"], t["partner"])
    co["weight"] = t["r"].to_numpy(dtype=float)
    co = co.groupby(["gene_a", "gene_b"], as_index=False).weight.max()
    co["layer"] = "host_coexpression"
    return pd.concat([ppi, co], ignore_index=True)[["gene_a", "gene_b", "layer", "weight"]]


def load(code: str, nodes: pd.DataFrame, min_string=None, min_r=None, top_k=None) -> dict:
    """The edge layers of one host gene map, as {layer: {"a", "b", "w", "r"}} over the rows of `nodes`.

    Empty when no table is installed: a map with no edges, as before, rather than an error. `min_string`
    (STRING channel, 0-1000), `min_r` and `top_k` (co-expression): other cut-offs, applied to the every-pair
    tables (item 125); None keeps the shipped table's.
    """
    where = path(code)
    if where is None:
        return {}
    if min_string is None and min_r is None and top_k is None:
        table = pd.read_parquet(where)
    else:
        table = table_at(where, min_string, min_r, top_k)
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
