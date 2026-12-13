"""Genes x features inputs of `parascape.predictiveness` for one organism (paper Fig 1, item 137).

The T. gondii inputs (`/media/carruthers/mnt2/parascape/maxproj_inputs`) were written by
`scripts/build_maxproj_inputs.py` from the node table, `infer_benchmark.build_views` and the extra views. This
module writes the same layout for any organism, so the P. falciparum figure is computed the same way:

  genes.parquet     gene_id + every view's columns (extra views as <view>__<i>)
  coverage.parquet  gene_id + one bool column per view (True where the gene has a value in it)
  views.json        [{"name", "block", "columns", "views_ix"}]
  families.parquet  gene_id, family (OrthoMCL group; a gene without one is its own family) -- the CV folds
  manifest.json     genes, views with columns and covered genes, the views with no data, sources

* **Genes.** `label_types.nodes(organism)`: the universe the label types are built on (P. falciparum: the 5,318
  protein-coding genes), so the inputs and the labels can never disagree on the gene set.
* **Views.** The 13 views of the T. gondii figure (`FIG1_VIEWS`) where the organism has data: the node-table
  views of `infer_benchmark.build_views` (>= 2 numeric columns measured in >= 20 % of genes), the chromatin view
  from the omics store when the node table has none (`chromatin_view`), and ESM-2 / secondary structure / 3Di
  (`cluster_all.extra_views` on an organism's structure directory; ESM from a gene-keyed parquet). A view
  without data is left out and named in the manifest (`missing_views`).
* **Chromatin from the store** (P. falciparum): per Pf3D7 study of the chromatin store, the promoter log2 CPM of
  every immunoprecipitation sample minus the mean of the control samples of that study (role "control" in runs.tsv,
  or input / mock / no-epitope in the sample title). One column per sample. Samples whose archive library strategy
  is RNA-Seq are dropped: the store processed the RNA-seq runs of mixed studies as ChIP, and as "chromatin" they
  would carry RNA levels into label types whose transcript view is removed. Studies without a control are dropped
  (their samples do not say what was precipitated, and raw promoter coverage is mostly mappability and copy number).

CLI: ``parascape-predictiveness inputs --organism pf --out DIR [--esm FILE] [--structure-dir DIR]
[--chromatin-store DIR]``.
"""
from __future__ import annotations

import glob
import json
import os
import re

import numpy as np
import pandas as pd

#: the views of the T. gondii Fig 1 (maxproj_inputs), in figure order
FIG1_VIEWS = ("transcript", "translation", "chromatin", "protein_abundance", "fitness", "place", "interaction",
              "sequence", "structure_computed", "conservation", "esm", "secondary_structure", "3di")
EXTRA = ("esm", "secondary_structure", "3di")
PF_CHROMATIN_STORE = "/nas_mnt/carruthers/Einar/parascape_omics_plasmodium/chromatin"
CONTROL_RE = re.compile(r"(input|_in$|(^|_)mock(_|$)|(^|_)igg(_|$)|(^|_)control$|no_epitope)", re.I)
RNA_RE = re.compile(r"(^|_)RNA(_|$)", re.I)


def chromatin_view(store: str, ids, reference_prefix: str = "PF3D7_") -> tuple[pd.DataFrame, list]:
    """(genes x columns promoter enrichment, per-column provenance) from a chromatin store (see module doc)."""
    ids = pd.Index(pd.Series(ids).astype(str))
    cols, prov = {}, []
    for d in sorted(glob.glob(os.path.join(store, "*", "done.json"))):
        study = os.path.basename(os.path.dirname(d))
        f = os.path.join(os.path.dirname(d), "promoter_log2cpm.tsv")
        if not os.path.exists(f):
            continue
        X = pd.read_csv(f, sep="\t", index_col=0)
        if not X.index.astype(str).str.startswith(reference_prefix).any():
            continue                                   # another species' reference
        roles, rna = {}, set()
        rp = os.path.join(os.path.dirname(d), "runs.tsv")
        if os.path.exists(rp):
            r = pd.read_csv(rp, sep="\t", dtype=str).fillna("")
            roles = dict(zip(r["sample"], r["role"]))
            if "library_strategy" in r:
                only = r["library_strategy"].str.lower().eq("rna-seq").groupby(r["sample"]).all()
                rna = set(only.index[only])
        sample = {c: c.split("_")[0] for c in X.columns}
        title = {c: c[len(sample[c]) + 1:] for c in X.columns}
        X = X[[c for c in X.columns if sample[c] not in rna and not RNA_RE.search(title[c])]]
        ctrl = [c for c in X.columns if roles.get(sample[c]) == "control" or CONTROL_RE.search(title[c])]
        sig = [c for c in X.columns if c not in ctrl]
        if not ctrl:
            continue
        base = X[ctrl].mean(axis=1)
        for c in sig:
            cols[f"chip__{study}__{c}"] = (X[c] - base).reindex(ids)
            prov.append(dict(column=f"chip__{study}__{c}", study=study, sample=sample[c], title=title[c],
                             n_input=len(ctrl)))
    return pd.DataFrame(cols, index=ids), prov


def build_inputs(organism: str, out: str, esm: str | None = None, structure_dir: str | None = None,
                 chromatin_store: str | None = None) -> dict:
    """Write the inputs of one organism (see module doc); returns the manifest."""
    from . import cluster_all as CA
    from . import infer_benchmark as IB
    from . import label_types as LT
    space = {"tg": LT.TG, "pf": LT.PF}[organism]
    nodes = LT.nodes(space).reset_index()
    ids = nodes["gene_id"].astype(str).to_numpy()
    node_views = IB.build_views(nodes)
    blocks, sources, missing = {}, {}, []
    for v in FIG1_VIEWS:
        if v in EXTRA:
            continue
        if v in node_views:
            blocks[v] = nodes[node_views[v]].astype(float).set_axis(ids)
            sources[v] = "node table"
        elif v == "chromatin" and chromatin_store and os.path.isdir(chromatin_store):
            X, prov = chromatin_view(chromatin_store, ids)
            X = X.loc[:, X.notna().mean() >= IB.MIN_COVER]
            if X.shape[1] >= 2:
                blocks[v] = X; sources[v] = f"chromatin store {chromatin_store} ({len(prov)} samples)"
    if esm and os.path.exists(esm):
        e = pd.read_parquet(esm).set_index("gene_id").reindex(ids)
        blocks["esm"] = e.set_axis([f"esm__{i}" for i in range(e.shape[1])], axis=1); sources["esm"] = esm
    if structure_dir:
        ex = CA.extra_views(ids, which=("secondary_structure", "3di"), structure_dir=structure_dir)
        for v, A in ex.items():
            blocks[v] = pd.DataFrame(A, index=ids, columns=[f"{v}__{i}" for i in range(A.shape[1])])
            sources[v] = structure_dir
    table, views, coverage = {"gene_id": ids}, [], {}
    for v in FIG1_VIEWS:
        if v not in blocks:
            missing.append(v); continue
        B = blocks[v]
        cov = B.notna().any(axis=1).to_numpy()
        if cov.sum() < 50:
            missing.append(v); continue
        for c in B.columns:
            table[c] = B[c].to_numpy(float)
        views.append({"name": v, "block": v, "columns": list(map(str, B.columns))})
        coverage[v] = cov
    genes = pd.DataFrame(table)
    pos = {c: i - 1 for i, c in enumerate(genes.columns)}
    for view in views:
        view["views_ix"] = [pos[c] for c in view["columns"]]
    os.makedirs(out, exist_ok=True)
    genes.to_parquet(os.path.join(out, "genes.parquet"), index=False)
    with open(os.path.join(out, "views.json"), "w", encoding="utf-8") as fh:
        json.dump(views, fh, indent=1)
    C = pd.DataFrame(coverage); C.insert(0, "gene_id", ids)
    C.to_parquet(os.path.join(out, "coverage.parquet"), index=False)
    fam = IB.families(nodes)
    pd.DataFrame({"gene_id": ids, "family": fam}).to_parquet(os.path.join(out, "families.parquet"), index=False)
    man = dict(organism=organism, genes=int(len(ids)),
               views={v["name"]: dict(columns=len(v["columns"]), covered_genes=int(coverage[v["name"]].sum()),
                                      source=sources[v["name"]]) for v in views},
               missing_views=missing, families=int(pd.Series(fam).nunique()),
               note="views of the T. gondii Fig 1 (FIG1_VIEWS); a missing view has no data for this organism")
    with open(os.path.join(out, "manifest.json"), "w", encoding="utf-8") as fh:
        json.dump(man, fh, indent=1)
    return man
