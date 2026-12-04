"""Labels, clusterings and their inferred labels for the ParaScape network page (instruction 105).

Writes, in the gene order of `nodes.json` (the release's nodes table):

  labels.json                  every categorical catalogue label: display names of its values, the
                               known value per gene, evidence type and sources (`label_catalogue`)
  clusterings/index.json       the clusterings on offer: id, feature step, algorithm, settings, name
  clusterings/<id>.json        cluster per gene (-1 = none), cluster names, and per label the inferred
                               value and confidence (0-100) per gene (`site_inference`)

`--default-only` writes the ParaScape clustering alone (the one the paper uses); `--grid DIR` adds
every partition of a `cluster_search` run directory (parts/*.npy, meta.pkl for its gene rows).

    python scripts/site/build_site_inference.py --out DIR [--grid SEARCH_DIR]
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import pickle
import re
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from parascape import cluster_all as CA  # noqa: E402
from parascape import label_catalogue as LC  # noqa: E402
from parascape import site_inference as SI  # noqa: E402

NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14"

LABEL_SHORT = {
    "hyperLOPIT niche": "hyperLOPIT niche",
    "hyperLOPIT niche (copied by orthology)": "hyperLOPIT niche, copied by orthology",
    "compartment (papers)": "Compartment from papers",
    "host-facing (papers)": "Host-facing, from papers",
    "cell-cycle phase": "Cell-cycle phase",
    "enzymatic function (EC class)": "Enzyme class",
    "interaction module (STRING, measured in Toxoplasma)": "Interaction module, measured in Toxoplasma",
    "interaction module (STRING, copied by orthology)": "Interaction module, copied by orthology",
    "complex (CORUM human, copied by orthology)": "Protein complex, copied by orthology",
    "KEGG pathway (copied by orthology)": "KEGG pathway, copied by orthology",
}
NICHE = {"apical_secretory": "apical secretory", "pellicle_PM_IMC": "pellicle / plasma membrane / IMC",
         "golgi_secretory_vesicular": "Golgi / secretory vesicles", "ribosome_RNP": "ribosome / RNP"}
EC = {"EC 1": "EC 1 oxidoreductases", "EC 2": "EC 2 transferases", "EC 3": "EC 3 hydrolases",
      "EC 4": "EC 4 lyases", "EC 5": "EC 5 isomerases", "EC 6": "EC 6 ligases"}
PHASE = {"C": "C (cytokinesis)"}


def display(label: str, value: str) -> str:
    """Tidy legend name of one value; the raw value stays in the data."""
    if label.startswith("hyperLOPIT"):
        return NICHE.get(value, value)
    if label.startswith("enzymatic"):
        return EC.get(value, value)
    if label == "cell-cycle phase":
        return PHASE.get(value, value)
    if label.startswith("interaction module"):
        m = re.match(r"module (\d+) \(hub (\S+): (.*?)\)?$", value)
        if m:
            prod = re.sub(r",? ?putativ.*$|,? ?putat$", "", m.group(3)).strip()
            return f"module {int(m.group(1))}: {prod}"
    if label.startswith("KEGG"):
        return re.sub(r"\s*\(tgo\d+\)$", "", value)
    if label.startswith("complex"):
        return re.sub(r"\s*\(.*\)$", "", value) if len(value) > 45 else value
    return value


def sources(label: str) -> list:
    e = LC.ENTRIES.get(label, {})
    out = []
    for k in e.get("sources", ()):
        s = LC.source_record(k)
        out.append({"name": s["name"], "citation": s["citation"], "pmid": s["pmid"], "url": s["url"]})
    return out


def label_table(nodes: pd.DataFrame) -> tuple:
    L = CA.known_labels(nodes)
    rows, values = [], {}
    for name, v in L.items():
        r = SI.infer_label(np.zeros(len(v), int) - 1, v)          # only for the value order and known index
        values[name] = v
        rows.append({"name": name, "short": LABEL_SHORT.get(name, name),
                     "evidence": LC.ENTRIES.get(name, {}).get("evidence", ""),
                     "values": r["values"], "display": [display(name, x) for x in r["values"]],
                     "known": r["known"].tolist(), "sources": sources(name)})
    return rows, values


def default_clustering(ids: list) -> tuple:
    g = pd.read_csv(f"{V14}/data/genes.csv").set_index("gene_id")["cluster"]
    cl = g.reindex(ids).fillna(-1).astype(int).to_numpy()
    nm = pd.read_csv(f"{V14}/supp_table_S1_cluster_names.csv").set_index("cluster")["unique_name"].to_dict()
    meta = {"id": "parascape", "name": "ParaScape clusters", "input": "ParaScape", "algorithm": "ParaScape",
            "input_name": "ParaScape", "algorithm_name": "ParaScape", "setting": "paper settings",
            "settings": "the clustering used in the paper (cluster figure v14)", "default": True}
    return cl, {str(k): v for k, v in nm.items()}, meta


INPUT_NAME = {"a_whitened424": "PCA 99 %, whitened", "b_pca99": "PCA 99 %", "c_tvn": "TVN (Brieflow)",
              "d_top50": "first 50 PCs", "d_top50w": "first 50 PCs, whitened"}
ALGO_NAME = {"leiden": "Leiden (modularity)", "leiden_cpm": "Leiden (CPM)", "louvain": "Louvain",
             "infomap": "Infomap", "nsbm": "nested SBM", "leiden_phate": "Leiden on PHATE graph (Brieflow)",
             "hdbscan": "HDBSCAN"}


def setting_name(algo: str, k: str, r: str) -> str:
    """Readable settings of one partition key, e.g. k10 r4 -> '10 neighbours, resolution 4'."""
    kk, rr = k.lstrip("k"), r.lstrip("r")
    if algo == "hdbscan":
        return f"min cluster size {rr}" + (f", min samples {kk}" if kk not in ("0", "") else "")
    if algo == "infomap":
        return f"{kk} neighbours, Markov time {rr}"
    if algo == "nsbm":
        return f"{kk} neighbours, level {rr}"
    return f"{kk} neighbours, resolution {rr}"


def grid_clusterings(search_dir: str, ids: list):
    """Every partition of a cluster_search run, placed into the full gene order (-1 outside its rows)."""
    meta = pickle.load(open(os.path.join(search_dir, "meta.pkl"), "rb"))
    genes = [str(g) for g in meta["genes"]]
    pos = {g: i for i, g in enumerate(ids)}
    at = np.array([pos.get(g, -1) for g in genes])
    for p in sorted(glob.glob(os.path.join(search_dir, "parts", "*.npy"))):
        name = os.path.basename(p)[:-4]
        inp, algo, k, r, s = name.split("__")
        if s != "s0":
            continue
        part = np.load(p)
        cl = np.full(len(ids), -1, int)
        ok = at >= 0
        cl[at[ok]] = part[ok]
        yield cl, {}, {"id": name, "name": f"{ALGO_NAME.get(algo, algo)}, {INPUT_NAME.get(inp, inp)}, {k}, {r}",
                       "input": inp, "algorithm": algo, "input_name": INPUT_NAME.get(inp, inp),
                       "algorithm_name": ALGO_NAME.get(algo, algo), "setting": setting_name(algo, k, r),
                       "k": k, "res": r, "default": False}


def write_clustering(out: str, cl, names, meta, values: dict, labels: list):
    inf = {}
    for row in labels:
        inf[row["name"]] = SI.compact(SI.infer_label(cl, values[row["name"]]))
    sizes = pd.Series(cl[cl >= 0]).value_counts()
    doc = {"meta": meta, "cl": cl.tolist(), "names": names, "inf": inf,
           "clusters": int(sizes.size), "clustered": int((cl >= 0).sum())}
    with open(os.path.join(out, "clusterings", meta["id"] + ".json"), "w") as fh:
        json.dump(doc, fh, separators=(",", ":"))
    calls = {k: sum(1 for x in v["i"] if x >= 0) for k, v in inf.items()}
    return {**meta, "clusters": doc["clusters"], "clustered": doc["clustered"], "calls": calls,
            "calibration": {k: v["cal"]["status"] for k, v in inf.items()}}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--grid", default=None, help="a cluster_search run directory to add every partition of")
    a = ap.parse_args(argv)
    os.makedirs(os.path.join(a.out, "clusterings"), exist_ok=True)
    nodes = pd.read_parquet(NODES)
    ids = nodes["gene_id"].astype(str).tolist()
    labels, values = label_table(nodes)
    json.dump({"genes": len(ids), "labels": labels}, open(os.path.join(a.out, "labels.json"), "w"),
              separators=(",", ":"))
    index = []
    cl, names, meta = default_clustering(ids)
    index.append(write_clustering(a.out, cl, names, meta, values, labels))
    print(json.dumps(index[-1], indent=1), flush=True)
    if a.grid:
        for cl, names, meta in grid_clusterings(a.grid, ids):
            index.append(write_clustering(a.out, cl, names, meta, values, labels))
            print(meta["id"], index[-1]["clusters"], flush=True)
    json.dump(index, open(os.path.join(a.out, "clusterings", "index.json"), "w"), indent=0)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
