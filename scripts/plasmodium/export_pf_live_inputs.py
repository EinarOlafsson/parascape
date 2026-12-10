"""Export the P. falciparum inputs of the network page clustering for local compute in the app (instruction 130).

The T. gondii export is `scripts/site/export_live_inputs.py`. This is the same export for the P. falciparum page,
so the app can compute any clustering and map for both organisms: the page clustering
(`scripts/plasmodium/build_pf_site_data.py`) is `cluster_all.cluster_all` on pf_nodes.parquet plus the tier-1
store views (`build_pf_site_data.tier1_views`: RNA-seq runs, microarrays, published gene tables, MS amounts at
weight 0), with the label source columns left out. This script calls the same `cluster_all._prepare` and writes,
for every view it prepared, the RAW genes x columns values, how the view is prepared (table / extra, fill,
per-column scale), its weight, and for every column the study it comes from:

  table columns  -> the `parascape.datasets` entry that produced the column (organism Pf)
  tier-1 columns -> the accession before the bar ("PRJNA...|condition", "E-MTAB-...|sample", "GSE...|column")
  MS columns     -> the project after "msu_"

Output (default /media/carruthers/mnt2/parascape/live_inputs_pf/), the layout `live_compute.load_inputs` reads:
manifest.json, genes.parquet (pf_graph order = the page order), columns.parquet, blocks.npz.

Check: the whitened profile `live_compute.profile` rebuilds from the export with every view equals the one
`cluster_all._prepare` made (manifest "checks").

Run (reads the 195 MB microarray table; about 6 GB peak):
    sched run --prio P2 --ram 10 --threads 2 -- ~/anaconda3/envs/starplast/bin/python \
        scripts/plasmodium/export_pf_live_inputs.py --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

DEFAULT_OUT = "/media/carruthers/mnt2/parascape/live_inputs_pf"
#: the page clustering and map (build_pf_site_data: Leiden CPM, k 15, resolution 0.005, on the whitened profile;
#: map: 2-D UMAP of that profile). The page uses a 100-seed consensus; local compute allows at most 10.
PAPER_SPEC = {"views": "all", "exclude_studies": [], "feature_step": "a_whitened424", "algorithm": "leiden_cpm",
              "k": 15, "resolution": 0.005, "consensus": 10, "seed": 0, "map_method": "UMAP",
              "map_params": {"n_neighbors": 30, "min_dist": 0.1}, "map_feature_step": "a_whitened424", "knn": 10}


def tier1_names(views_dir: str) -> dict:
    """{extra view: column names}, in the order `build_pf_site_data.tier1_views` builds the matrices."""
    def cols(name):
        return [str(c) for c in pd.read_parquet(os.path.join(views_dir, f"{name}.parquet")).columns]
    out = {}
    c, b = cols("rna_c"), cols("rna_b")
    with_c = {x.split("|", 1)[0] for x in c}
    if c:
        out["rna_contrasts"] = c
    kept_b = [x for x in b if x.split("|", 1)[0] not in with_c]
    if kept_b:
        out["rna_centred"] = kept_b
    for name in ("arrays", "tables"):
        if os.path.exists(os.path.join(views_dir, f"{name}.parquet")):
            out[name] = cols(name)
    out["ms_abundance"] = cols("ms")
    return out


def study_of(view: str, column: str) -> tuple:
    """(study, study name, accession) of a tier-1 column."""
    if view == "ms_abundance":
        acc = column[4:] if column.startswith("msu_") else column
        return acc, f"MS {acc}", acc
    acc = column.split("|", 1)[0]
    kind = {"rna_contrasts": "RNA-seq", "rna_centred": "RNA-seq", "arrays": "microarray",
            "tables": "published gene table"}.get(view, view)
    return acc, f"{kind} {acc}", acc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--views", default=None, help="build_pf_tier1_views.py output (default: build_pf_site_data.VIEWS)")
    args = ap.parse_args(argv)
    log = lambda m: print(m, flush=True)  # noqa: E731
    t0 = time.time()
    from parascape import cluster_all as CA
    from parascape import datasets as DS
    from parascape import live_compute as LC
    from parascape import organisms
    from scripts.plasmodium import build_pf_site_data as PF
    views_dir = args.views or PF.VIEWS
    nodes = pd.read_parquet(PF.NODES)
    g = np.load(PF.GRAPH, allow_pickle=True)
    ids = np.asarray(g["gene_ids"]).astype(str)
    if not (ids == nodes["gene_id"].astype(str).to_numpy()).all():
        raise SystemExit("pf_graph gene order differs from pf_nodes")
    extras, weights, _ncols, man, _card = PF.tier1_views(ids, views_dir)
    names = tier1_names(views_dir)
    # the views and weights exactly as the page clustering settles them (cluster_all defaults, expression=())
    used, used_extra, w, _blocks, E, rows = CA._prepare(nodes, "all", weights, extras, PF.LABEL_SOURCES, (), None, log)
    mats, colrows, views = {}, [], []
    for v, cols in used.items():
        mats[v] = nodes[cols].to_numpy(np.float32)
        for c in cols:
            d = DS.provenance(c, organisms.FALCIPARUM) or DS.provenance(c)
            colrows.append({"view": v, "column": c, "study": d.key if d else f"column:{c}",
                            "study_name": d.name if d else c, "accession": (d.accession or "") if d else "",
                            "scale": np.nan})
        views.append({"name": v, "mode": "table", "fill": True, "weight": float(w.get(v, 0.0)), "columns": len(cols)})
    for v, X in used_extra.items():
        A, scale, fill = CA._unpack(X)
        mats[v] = np.asarray(A, np.float32)
        cnames = names.get(v)
        if cnames is None or len(cnames) != A.shape[1]:
            raise AssertionError(f"{v}: {0 if cnames is None else len(cnames)} names for {A.shape[1]} columns")
        sc = np.full(A.shape[1], np.nan) if scale is None else np.asarray(scale, float)
        for n, x in zip(cnames, sc):
            s, sn, acc = study_of(v, n)
            colrows.append({"view": v, "column": n, "study": s, "study_name": sn, "accession": acc, "scale": float(x)})
        views.append({"name": v, "mode": "extra", "fill": bool(fill), "weight": float(w.get(v, 0.0)),
                      "columns": int(A.shape[1]), "scaled": scale is not None})
    cols = pd.DataFrame(colrows)
    os.makedirs(args.out, exist_ok=True)
    np.savez_compressed(os.path.join(args.out, "blocks.npz"), **mats)
    pd.DataFrame({"gene_id": ids}).to_parquet(os.path.join(args.out, "genes.parquet"), index=False)
    cols.to_parquet(os.path.join(args.out, "columns.parquet"), index=False)
    try:
        commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:
        commit = ""
    manifest = {"format": 1, "organism": "pf", "created": time.strftime("%Y-%m-%d %H:%M"), "release": PF.NODES,
                "tier1": {"views": views_dir, "store_read": man.get("store_read", ""),
                          "store_progress": man.get("store_progress", {})},
                "source_commit": commit, "min_genes": CA.MIN_GENES, "genes": int(len(ids)), "views": views,
                "studies": int(cols["study"].nunique()), "paper_spec": PAPER_SPEC, "exclude": list(PF.LABEL_SOURCES)}
    json.dump(manifest, open(os.path.join(args.out, "manifest.json"), "w"), indent=1, default=str)
    # check: the export rebuilds the page profile
    inp = LC.load_inputs(args.out)
    spec = LC.validate(dict(PAPER_SPEC, weights={}), inp)
    _b, _w, rows_l, steps, _n = LC.profile(spec, inp)
    E_l = steps["a_whitened424"]
    checks = {"rows": bool(np.array_equal(np.asarray(rows_l), np.asarray(rows))),
              "embedding": bool(E_l.shape == E.shape and np.allclose(np.abs(E_l), np.abs(E), atol=1e-3))}
    manifest["checks"] = checks
    json.dump(manifest, open(os.path.join(args.out, "manifest.json"), "w"), indent=1, default=str)
    log(f"checks: {checks}")
    size = sum(os.path.getsize(os.path.join(args.out, f)) for f in LC.INPUT_FILES)
    log(f"wrote {args.out}: {len(views)} views, {len(cols)} columns, {cols['study'].nunique()} studies, "
        f"{size / 1e6:.1f} MB, {time.time() - t0:.0f} s")
    if not all(checks.values()):
        raise SystemExit("the export does not rebuild the page profile")
    open(os.path.join(args.out, "DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
