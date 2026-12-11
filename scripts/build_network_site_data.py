"""Gene table for the ParaScape network site: map position, default cluster and the gene card basics.

Einar, 2026-12-04: the network page opens on a search field; choosing a gene turns the page into a
whole-genome map that flies to that gene, with a gene card beside it. This writes the per-gene part
of that as one columnar JSON (`nodes.json`), next to the link table already published as
`network.json`. Columnar because 8,140 records with the same keys would repeat every key 8,140 times.

**The maps.** The default is figure 1A's: `cluster_fig_v14/data/map.csv`, 7,687 genes, the UMAP
(30 neighbours, top-50 feature set) that `cluster_search.choose_map` selected among near-ties -- so a
reader moving around the site sees the paper's geography. An earlier version used the 2D layout from
the Infer benchmark E22 run instead, on the mistaken belief that it was the paper's map; it is a UMAP
fitted with fixed default settings inside a benchmark and was never selected. It is kept as a second,
labelled layout (8,117 genes), because it places 430 genes figure 1A leaves out and because switching
between two layouts is how the page's morphing transition is exercised.

The cluster each gene carries is the paper's clustering strategy (E22 `best_clusters`, seed 0); it
does not depend on which layout is drawn. A gene a layout does not place keeps its card and simply
has no position on that layout -- never a position at the origin, where it would look like a cluster.

**The card basics** are only measured or computed facts, each from one named column, never an
inference: length, signal peptide, the DeepTMHMM topology class, the hyperLOPIT niche where one was
assigned, InterPro domains, RNA in tachyzoites, tissue cysts and sporulated oocysts, and tachyzoite
protein abundance (iBAQ), and (item 124) the n of the gene in the RNA-seq runs of the release: studies,
runs and conditions expressing it (TPM >= 1; `rnaseq/gene_expression_n.tsv`, written by
scripts/build_gene_expression_n.py; keys ns, nr, nc, and nsm = studies measuring it). A missing value stays missing (null), so the page can show "not measured"
-- an empty field must never read as zero.

    python scripts/build_network_site_data.py --umap UMAP.csv --out DIR
    python scripts/build_network_site_data.py --add-gene-n DIR/nodes.json    (item 124 counts only)
    python scripts/build_network_site_data.py --set-default-cluster CLUSTERING.json.gz DIR/nodes.json
        (2026-12-10: the per-gene cluster `k` = the page default clustering, the 500-seed consensus; `k` is
        what the page colours by before the default clustering file is loaded, and was the E22 partition)
"""
from __future__ import annotations

import argparse
import json
import os

import numpy as np
import pandas as pd

NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
IDENTITY = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "parascape", "data", "toxodb_identity.tsv")

#: column -> (short key in the JSON, kind). Kind decides rounding and null handling.
FIELDS = {
    "length": ("len", "int"),
    "has_signal_peptide": ("sp", "int"),
    "dtm_class": ("tm", "str"),
    "lopit_unified": ("lopit", "str"),
    "compartment_best": ("c", "str"),
    "expr_tachy": ("et", "f2"),
    "expr_cyst": ("eb", "f2"),
    "expr_sporulated": ("es", "f2"),
    "protein_ibaq_log2": ("pi", "f2"),
    "interpro_desc": ("dom", "str"),
    "mean_plddt": ("pl", "f1"),
    # stages of the cat intestine, each a log2 change against tachyzoites measured in the same study
    "ees_vs_tachyzoite_log2": ("ees", "f2"),
    "sexual_stage_8dpi_log2fc": ("sx8", "f2"),
    "mero_vs_tachy_log2": ("mero", "f2"),
    # in vivo bradyzoites from mouse brain (its own study, no tachyzoite reference): the study's centred
    # log2 level, mean of the replicates at each time point -- a level relative to the other genes
    "bz28": ("bz28", "f2"),
    "bz90": ("bz90", "f2"),
    "bz120": ("bz120", "f2"),
}


def _clean(v, kind):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return None
    if kind == "int":
        try:
            return int(v)
        except (TypeError, ValueError):
            return None
    if kind == "f2":
        return round(float(v), 2)
    if kind == "f1":
        return round(float(v), 1)
    s = str(v).strip()
    return s if s and s.lower() not in ("nan", "none") else None


MAP_1A = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/map.csv"
#: item 124: per-gene n of the RNA-seq snapshot -> short key
GENE_N = os.path.join(os.path.dirname(NODES), "rnaseq", "gene_expression_n.tsv")
GENE_N_FIELDS = {"n_studies_expressed": "ns", "n_runs_expressed": "nr", "n_conditions_expressed": "nc",
                 "n_studies": "nsm"}


def gene_n(path: str | None = None):
    """The n of every gene (item 124), indexed by gene_id; None when the release has none yet."""
    try:
        return pd.read_csv(path or GENE_N, sep="\t", dtype={"gene_id": str}).set_index("gene_id")
    except (OSError, ValueError):
        return None


def build(umap_path: str, map_path: str = MAP_1A) -> dict:
    derived = {"mero_vs_tachy_log2", "bz28", "bz90", "bz120"}
    bz = {"bz28": ["invivo_BZ_28DPI_1", "invivo_BZ_28DPI_3"], "bz90": ["invivo_BZ_90DPI_1", "invivo_BZ_90DPI_2"],
          "bz120": ["invivo_BZ_120DPI_2", "invivo_BZ_120DPI_3"]}
    mero_cols = [f"rna51780_mero_r{r}" for r in (3, 4, 5, 6)]
    tachy_cols = [f"rna51780_tachy_r{r}" for r in (1, 2)]
    n = pd.read_parquet(NODES, columns=["gene_id", "product"] + [c for c in FIELDS if c not in derived]
                        + mero_cols + tachy_cols + [c for cols in bz.values() for c in cols])
    for k, cols in bz.items():
        n[k] = n[cols].mean(axis=1)
    # merozoites (feline, GSE51780) against the tachyzoites on the same arrays: mean log2 difference
    n["mero_vs_tachy_log2"] = n[mero_cols].mean(axis=1) - n[tachy_cols].mean(axis=1)
    n["gene_id"] = n["gene_id"].astype(str)
    ident = pd.read_csv(IDENTITY, sep="\t").set_index("gene_id")
    u = pd.read_csv(umap_path).set_index("gene_id")          # E22: cluster + alternative layout
    m = pd.read_csv(map_path).set_index("gene_id")           # figure 1A: default layout
    # Einar's ESCRT recruitment screen (a feature): permutation-regression effects and BH q per model
    esc_path = "/media/carruthers/mnt2/parascape/site_features/escrt_screen.parquet"
    esc = pd.read_parquet(esc_path).set_index("gene_id") if os.path.exists(esc_path) else None

    out = {"ids": [], "n": [], "p": [], "x": [], "y": [], "x2": [], "y2": [], "k": []}
    for k in ("xe", "xq", "xh", "me", "mq", "mh"):
        out[k] = []
    for key, _kind in FIELDS.values():
        out[key] = []
    gn = gene_n()
    for _, r in n.iterrows():
        g = r["gene_id"]
        out["ids"].append(g)
        name = ident["gene_name"].get(g)
        out["n"].append(name if isinstance(name, str) and name.strip() else None)
        prod = ident["product"].get(g)
        prod = prod if isinstance(prod, str) else r["product"]
        out["p"].append(prod if isinstance(prod, str) else None)
        if g in m.index:
            out["x"].append(round(float(m.at[g, "x"]), 3))
            out["y"].append(round(float(m.at[g, "y"]), 3))
        else:
            out["x"].append(None)
            out["y"].append(None)
        if g in u.index:
            out["x2"].append(round(float(u.at[g, "x"]), 3))
            out["y2"].append(round(float(u.at[g, "y"]), 3))
            out["k"].append(int(u.at[g, "cluster"]))
        else:
            out["x2"].append(None)
            out["y2"].append(None)
            out["k"].append(None)
        for k, col, kind in (("xe", "escrt_xgb_effect", "f3"), ("xq", "escrt_xgb_q", "q"), ("xh", "escrt_xgb_hit", "b"),
                             ("me", "escrt_maxvit_effect", "f3"), ("mq", "escrt_maxvit_q", "q"), ("mh", "escrt_maxvit_hit", "b")):
            val = esc[col].get(g) if esc is not None and g in esc.index else None
            if val is None or (isinstance(val, float) and not np.isfinite(val)):
                out[k].append(None)
            elif kind == "f3":
                out[k].append(round(float(val), 3))
            elif kind == "q":
                out[k].append(float(f"{float(val):.3g}"))
            else:
                out[k].append(1 if bool(val) else 0)
        for col, (key, kind) in FIELDS.items():
            v = _clean(r[col], kind)
            if key == "dom" and v:
                v = "; ".join(dict.fromkeys(x.strip() for x in v.split(";") if x.strip()))[:160]
            out[key].append(v)

    out.update(gene_n_columns(out["ids"], gn))
    on_map = sum(1 for x in out["x"] if x is not None)
    on_map2 = sum(1 for x in out["x2"] if x is not None)
    clusters = sorted({k for k in out["k"] if k is not None})
    return {"cols": out,
            "meta": {"genes": len(out["ids"]), "on_map": on_map, "on_map2": on_map2, "clusters": len(clusters),
                     "map": "figure 1A: UMAP, 30 neighbours, top-50 features, selected by cluster_search.choose_map",
                     "map2": "alternative: UMAP with default settings (Infer benchmark E22), not selected",
                     "fields": {**{k: c for c, (k, _kind) in FIELDS.items()}, **{k: c for c, k in GENE_N_FIELDS.items()}},
                     "gene_n": None if gn is None else _gene_n_meta()}}


def gene_n_columns(ids, gn) -> dict:
    """{short key: per gene of `ids`, the n (int) or None} for GENE_N_FIELDS."""
    out = {}
    for col, key in GENE_N_FIELDS.items():
        s = gn[col].reindex(pd.Index(ids).astype(str)) if gn is not None and col in gn else pd.Series(index=ids)
        out[key] = [None if pd.isna(x) else int(x) for x in s]
    return out


def add_gene_n(path: str) -> dict:
    """Add the n of every gene (item 124) to an existing nodes.json in place, leaving every other column as it
    is; returns the meta written."""
    d = json.load(open(path))
    gn = gene_n()
    if gn is None:
        raise SystemExit(f"no {GENE_N}: run scripts/build_gene_expression_n.py first")
    d["cols"].update(gene_n_columns(d["cols"]["ids"], gn))
    d["meta"]["fields"].update({k: c for c, k in GENE_N_FIELDS.items()})
    d["meta"]["gene_n"] = _gene_n_meta()
    with open(path, "w") as fh:
        json.dump(d, fh, separators=(",", ":"))
    return d["meta"]


def set_default_cluster(clustering: str, path: str) -> dict:
    """Set `k` of an existing nodes.json (in place) to the partition of a page clustering file (same gene order)."""
    import gzip
    d = json.load(open(path))
    c = json.load(gzip.open(clustering, "rt"))
    if len(c["cl"]) != len(d["cols"]["ids"]):
        raise SystemExit(f"{clustering}: {len(c['cl'])} genes, nodes.json has {len(d['cols']['ids'])}")
    d["cols"]["k"] = [int(x) for x in c["cl"]]
    d["meta"]["clusters"] = len({int(x) for x in c["cl"] if x >= 0})
    d["meta"]["cluster_source"] = (f"the page default clustering ({c['meta'].get('setting', '')}; "
                                   f"{os.path.basename(os.path.dirname(clustering)) or clustering})")
    with open(path, "w") as fh:
        json.dump(d, fh, separators=(",", ":"))
    return d["meta"]


def _gene_n_meta() -> dict | None:
    """The snapshot the n were counted on and the thresholds of the precomputed clusterings (gene_expression_n.json)."""
    try:
        m = json.load(open(GENE_N[:-4] + ".json"))
    except (OSError, ValueError):
        return None
    d = m["settings"][0]
    return {"runs": m.get("runs_passing_qc"), "studies": m.get("studies_passing_qc"),
            "conditions": m.get("conditions"), "thresholds": d["thresholds"], "kept": d.get("kept_in_nodes"),
            "genes": m.get("genes_in_nodes")}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--umap")
    ap.add_argument("--out")
    ap.add_argument("--add-gene-n", metavar="NODES_JSON",
                    help="only add the per-gene RNA-seq n (item 124) to an existing nodes.json")
    ap.add_argument("--set-default-cluster", nargs=2, metavar=("CLUSTERING_JSON_GZ", "NODES_JSON"),
                    help="only set the per-gene cluster k of an existing nodes.json to a page clustering file")
    a = ap.parse_args(argv)
    if a.set_default_cluster:
        clustering, path = a.set_default_cluster
        meta = set_default_cluster(clustering, path)
        print(json.dumps({k: meta[k] for k in ("clusters", "cluster_source")}, indent=1))
        return 0
    if a.add_gene_n:
        print(json.dumps(add_gene_n(a.add_gene_n)["gene_n"], indent=1))
        return 0
    if not (a.umap and a.out):
        ap.error("--umap and --out are required (or --add-gene-n)")
    os.makedirs(a.out, exist_ok=True)
    d = build(a.umap)
    p = os.path.join(a.out, "nodes.json")
    with open(p, "w") as fh:
        json.dump(d, fh, separators=(",", ":"))
    print(json.dumps(d["meta"], indent=1))
    print(f"wrote {p} ({os.path.getsize(p) / 2**20:.2f} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
