"""Which uniform MS re-search projects and which chromatin columns a clustering takes (item 125).

Einar 2026-12-05: "retain as much information as possible in the base dataset and filter upon use". The MS
re-search keeps every project folder (`ms_genes.TABLE_ALL`, evidence in `ms_genes.PROJECTS_TSV`) and the
chromatin pipeline every built column (`chromatin_genes.TABLE_ALL`, controls in `chromatin_genes.COLUMNS_TSV`).
The node table carries the default choice; this module makes the choice a setting of use:

  ms_min_genes        Toxoplasma genes a project must quantify (default ms_genes.MIN_GENES)
  ms_min_rho          Spearman with the existing proteome (default ms_genes.MIN_RHO_PROTEOME)
  ms_abundance_only   leave out projects curated as enrichment / identification (default True)
  chromatin_statuses  control statuses taken (default chromatin_genes.KEPT: pass, weak, unsigned)
  chromatin_no_input  take histone columns that had no input to divide by (default True)

`choose` normalises a choice (a key equal to its default is dropped, so the default spec and its cache keys do
not change), `columns` lists the chosen columns, `count` says what a choice takes (the app's live line) and
`apply` swaps the default columns of a node table for the chosen ones (`cluster_all.cluster_all(column_choices=)`).
"""
from __future__ import annotations

import os

import pandas as pd

from . import chromatin_genes as CG
from . import ms_genes as MG

STATUSES = ("pass", "weak", "unsigned", "fail")
DEFAULTS = {"ms_min_genes": MG.MIN_GENES, "ms_min_rho": MG.MIN_RHO_PROTEOME, "ms_abundance_only": True,
            "chromatin_statuses": tuple(CG.KEPT), "chromatin_no_input": True}
KEYS = tuple(DEFAULTS)


def ms_root() -> str:
    """The folder of bundled measurement tables inside the package."""
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", MG.TABLE_DIR)


def choose(choice: dict | None) -> dict:
    """The non-default part of a choice, validated (ValueError on an unknown key or a bad value)."""
    choice = dict(choice or {})
    bad = set(choice) - set(KEYS)
    if bad:
        raise ValueError(f"unknown column choices: {', '.join(sorted(bad))}")
    out = {}
    for k, x in choice.items():
        if k == "chromatin_statuses":
            x = tuple(s for s in STATUSES if s in set(x))
            if set(choice[k]) - set(STATUSES):
                raise ValueError(f"chromatin_statuses must be among {', '.join(STATUSES)}")
        elif k in ("ms_abundance_only", "chromatin_no_input"):
            if not isinstance(x, bool):
                raise ValueError(f"{k} must be true or false")
        elif k == "ms_min_genes":
            if isinstance(x, bool) or int(x) != x or not 0 <= x <= 100_000:
                raise ValueError("ms_min_genes must be a whole number 0-100000")
            x = int(x)
        elif k == "ms_min_rho":
            if isinstance(x, bool) or not -1.0 <= float(x) <= 1.0:
                raise ValueError("ms_min_rho must be between -1 and 1")
            x = float(x)
        if x != DEFAULTS[k]:
            out[k] = list(x) if isinstance(x, tuple) else x
    return out


def _full(choice: dict) -> dict:
    d = dict(DEFAULTS)
    d.update(choice or {})
    return d


def columns(choice: dict | None = None, ms_dir: str | None = None, chromatin_dir: str = CG.HERE) -> tuple:
    """(chosen msu_ columns, chosen chromatin columns) under `choice` (defaults filled in)."""
    c = _full(choose(choice))
    ms, ch = [], []
    projects_path = os.path.join(ms_dir or ms_root(), MG.PROJECTS_TSV)
    if os.path.exists(projects_path):
        ok = MG.admitted(pd.read_csv(projects_path, sep="\t"), c["ms_min_genes"], c["ms_min_rho"],
                         c["ms_abundance_only"])
        projects = pd.read_csv(projects_path, sep="\t").set_index("column")
        ms = [col for col, yes in ok.items() if yes and projects.loc[col, "genes"] > 0]
    ctl = CG.control_table(chromatin_dir)
    if len(ctl):
        keep = ctl["status"].isin(tuple(c["chromatin_statuses"]))
        if not c["chromatin_no_input"]:
            keep &= ~ctl["no_input"].astype(bool)
        ch = list(ctl.loc[keep, "column"])
    return ms, ch


def count(choice: dict | None = None, ms_dir: str | None = None, chromatin_dir: str = CG.HERE) -> dict:
    """What a choice takes: projects and chromatin columns chosen, of how many kept."""
    ms, ch = columns(choice, ms_dir, chromatin_dir)
    projects_path = os.path.join(ms_dir or ms_root(), MG.PROJECTS_TSV)
    p = pd.read_csv(projects_path, sep="\t") if os.path.exists(projects_path) else pd.DataFrame()
    n_ms = int((p["genes"] > 0).sum()) if len(p) else 0
    genes = int(p.set_index("column").loc[ms, "genes"].sum()) if ms else 0
    return {"ms_projects": len(ms), "ms_projects_kept": n_ms, "ms_gene_values": genes,
            "chromatin_columns": len(ch), "chromatin_columns_kept": int(len(CG.control_table(chromatin_dir)))}


def apply(nodes: pd.DataFrame, choice: dict | None, ms_dir: str | None = None,
          chromatin_dir: str = CG.HERE, log=None) -> pd.DataFrame:
    """`nodes` with its msu_ and chromatin columns replaced by the chosen ones from the full tables; the
    same frame when the choice is the default."""
    log = log or (lambda *_a: None)
    c = choose(choice)
    if not c:
        return nodes
    ms, ch = columns(c, ms_dir, chromatin_dir)
    out = nodes.copy()
    ids = out["gene_id"].astype(str)
    if any(k.startswith("ms_") for k in c):
        full = pd.read_parquet(os.path.join(ms_dir or ms_root(), MG.TABLE_ALL)).set_index("gene_id")
        out = out.drop(columns=[x for x in out.columns if str(x).startswith("msu_")])
        for col in ms:
            out[col] = full[col].reindex(ids).to_numpy() if col in full else float("nan")
    if any(k.startswith("chromatin_") for k in c):
        full = pd.read_parquet(os.path.join(chromatin_dir, CG.TABLE_ALL)).set_index("gene_id")
        built = set(CG.control_table(chromatin_dir)["column"])
        out = out.drop(columns=[x for x in out.columns if x in built])
        for col in ch:
            out[col] = full[col].reindex(ids).to_numpy() if col in full else float("nan")
    log(f"column choices {c}: {len(ms)} MS projects, {len(ch)} chromatin columns")
    return out
