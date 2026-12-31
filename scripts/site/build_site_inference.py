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
    python scripts/site/build_site_inference.py --out SEALED_DIR --update-default   (default clustering only, in place)

Default clustering (Einar, 2026-12-10): the paper clustering recipe on the page's own inputs as a 500-SEED
consensus (`DEFAULT_CLUSTERING`, the all-samples set of scripts/site/build_qc_sets.py; the paper's seed count
since p1208c500), so the page default, the Data quality sets and the paper agree. Until then it was the 5-seed
cluster figure v14 partition (7,687 genes, 48 clusters; between re-runs at 5 seeds ARI only 0.74).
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
    "hyperLOPIT niche": "hyperLOPIT niche · measured",
    "hyperLOPIT niche (copied by orthology)": "hyperLOPIT niche · copied via protein sequence (OrthoMCL)",
    "compartment (papers)": "Compartment · from papers",
    "host-facing (papers)": "Host-facing · from papers",
    "cell-cycle phase": "Cell-cycle phase · measured",
    "enzymatic function (EC class)": "Enzyme class · protein sequence (ToxoDB EC)",
    "interaction module (STRING, measured in Toxoplasma)": "Interaction module · measured in Toxoplasma (STRING)",
    "interaction module (STRING, copied by orthology)": "Interaction module · copied via protein sequence (STRING)",
    "complex (CORUM human, copied by orthology)": "Protein complex · copied via protein sequence (CORUM, OrthoMCL)",
    "KEGG pathway (copied by orthology)": "KEGG pathway · copied via protein sequence (KEGG)",
}
#: how each label reached a Toxoplasma gene (Einar 2026-12-04: mark 3Di vs protein sequence vs DNA level)
ROUTE = {
    "hyperLOPIT niche": "measured", "cell-cycle phase": "measured", "interaction module (STRING, measured in Toxoplasma)": "measured",
    "compartment (papers)": "papers", "host-facing (papers)": "papers",
    "hyperLOPIT niche (copied by orthology)": "protein sequence", "interaction module (STRING, copied by orthology)": "protein sequence",
    "complex (CORUM human, copied by orthology)": "protein sequence", "KEGG pathway (copied by orthology)": "protein sequence",
    "enzymatic function (EC class)": "protein sequence",
    "stage": "measured", "function_class": "protein sequence", "seq_domain": "protein sequence",
    "struct_domain": "3D structure (Foldseek 3Di)", "strain_expression": "measured",
    "strain_presence_summary": "DNA level (synteny)", "strain_allele_summary": "DNA level (genome alignment)",
    "go_process_evidence": "measured", "go_process_orthology": "protein sequence",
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
        rows.append({"name": name, "short": LABEL_SHORT.get(name, name), "route": ROUTE.get(name, ""),
                     "evidence": LC.ENTRIES.get(name, {}).get("evidence", ""),
                     "values": r["values"], "display": [display(name, x) for x in r["values"]],
                     "known": r["known"].tolist(), "sources": sources(name)})
    return rows, values


SITE_LABELS = "/media/carruthers/mnt2/parascape/site_labels"
#: further single-valued labels written by their own modules (gene_class_labels, strain_labels, process_labels), each a
#: parquet (gene_id, value) with a JSON sidecar giving its name, evidence and sources; read when present
EXTRA_LABELS = [("stage", "Life-cycle stage · measured"), ("function_class", "Function class · protein sequence"),
                ("seq_domain", "Sequence domain · protein sequence (InterPro)"),
                ("struct_domain", "Structural domain · 3D structure (Foldseek 3Di)"),
                ("strain_expression", "Strain-biased expression · measured"),
                ("strain_presence_summary", "Presence across strains · DNA level (synteny)"),
                ("strain_allele_summary", "Divergent allele · DNA level (genome alignment)"),
                ("go_process_evidence", "Biological process (GO) · by experimental evidence"),
                ("go_process_orthology", "Biological process (GO) · copied via protein sequence or predicted")]


def extra_labels(ids: list) -> list:
    rows = []
    for key, short in EXTRA_LABELS:
        p = os.path.join(SITE_LABELS, key + ".parquet")
        if not os.path.exists(p):
            continue
        t = pd.read_parquet(p)
        col = "value" if "value" in t.columns else [c for c in t.columns if c != "gene_id"][0]
        v = t.drop_duplicates("gene_id").set_index("gene_id")[col].reindex(ids).astype(object)
        v = v.where(v.notna() & ~v.astype(str).isin(["", "None", "nan", "unknown", "not assessed"]), None).to_numpy(object)
        side = {}
        sp = os.path.join(SITE_LABELS, key + ".json")
        if os.path.exists(sp):
            side = json.load(open(sp))
        rows.append((key, short, v, side))
    return rows


#: the page default: build_qc_sets.py '' set at 500 seeds (same inputs, gene order and names as cluster figure v14)
DEFAULT_CLUSTERING = "/media/carruthers/mnt2/parascape/qc_sets/tg500/none/clustering.json.gz"
DEFAULT_CONSENSUS = 500


def default_clustering(ids: list) -> tuple:
    import gzip
    d = json.load(gzip.open(DEFAULT_CLUSTERING, "rt"))
    if len(d["cl"]) != len(ids) or d["meta"].get("qc_key") not in ("", None):
        raise SystemExit(f"{DEFAULT_CLUSTERING} is not an all-samples clustering in the page gene order")
    cl = np.asarray(d["cl"], int)
    meta = {"id": "parascape", "name": "ParaScape clusters", "input": "ParaScape", "algorithm": "ParaScape",
            "input_name": "ParaScape", "algorithm_name": "ParaScape",
            "setting": f"paper settings, {DEFAULT_CONSENSUS}-seed consensus",
            "settings": f"the paper clustering recipe (Leiden-CPM 0.005, 15 neighbours, on the components "
                        f"holding 99 % of the variance, not whitened) as a {DEFAULT_CONSENSUS}-seed consensus, "
                        f"the seed count the paper uses",
            "consensus": DEFAULT_CONSENSUS, "default": True}
    return cl, {str(k): v for k, v in d["names"].items()}, meta


INPUT_NAME = {"e_features": "every column (no PCA)",
              "a_whitened424": "PCA 99 %, whitened", "b_pca99": "PCA 99 %", "c_tvn": "typical-variation normalisation",
              "d_top50": "first 50 PCs", "d_top50w": "first 50 PCs, whitened"}
ALGO_NAME = {"leiden": "Leiden (modularity)", "leiden_cpm": "Leiden (CPM)", "louvain": "Louvain",
             "infomap": "Infomap", "nsbm": "nested SBM", "leiden_phate": "Leiden on the PHATE graph",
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
    genes = [str(g) for g in np.asarray(meta["ids"])[np.asarray(meta["rows"])]]
    pos = {g: i for i, g in enumerate(ids)}
    at = np.array([pos.get(g, -1) for g in genes])
    for p in sorted(glob.glob(os.path.join(search_dir, "parts", "*.npy"))):
        name = os.path.basename(p)[:-4]
        inp, algo, k, r, s = name.split("__")
        if s != "s0":
            continue
        if inp.startswith("MAP-"):          # HDBSCAN on a 2-D map: the input is that map
            src, mth, prm = inp[4:].split("--")
            inp, algo = src, f"HDBSCAN on {mth} map ({prm.replace('_', ' ')})"
        part = np.load(p)
        cl = np.full(len(ids), -1, int)
        ok = at >= 0
        cl[at[ok]] = part[ok]
        yield cl, {}, {"id": name, "name": f"{ALGO_NAME.get(algo, algo)}, {INPUT_NAME.get(inp, inp)}, {k}, {r}",
                       "input": inp, "algorithm": algo, "input_name": INPUT_NAME.get(inp, inp),
                       "algorithm_name": ALGO_NAME.get(algo, algo), "setting": setting_name(algo, k, r),
                       "k": k, "res": r, "default": False}


def cluster_names_from_labels(cl, values: dict) -> dict:
    """Name a cluster by the known value at least half of its known members share (>= 3 of them)."""
    out = {}
    pref = ("hyperLOPIT niche", "complex (CORUM human, copied by orthology)", "KEGG pathway (copied by orthology)",
            "interaction module (STRING, measured in Toxoplasma)", "compartment (papers)")
    for c in np.unique(cl[cl >= 0]):
        m = cl == c
        for lab in pref:
            v = pd.Series(values[lab][m]).dropna()
            if len(v) >= 3:
                top = v.value_counts()
                if top.iloc[0] / len(v) >= 0.5:
                    out[str(int(c))] = display(lab, str(top.index[0]))
                    break
    return out


def write_clustering(out: str, cl, names, meta, values: dict, labels: list, check: bool = False):
    """The partition and cluster names only, gzipped. The page infers from it with
    parascape/web/site_inference.js, which tests/test_site_inference_js.py holds equal to site_inference.py."""
    import gzip
    if not names:
        names = cluster_names_from_labels(cl, values)
    sizes = pd.Series(cl[cl >= 0]).value_counts()
    with gzip.open(os.path.join(out, "clusterings", meta["id"] + ".json.gz"), "wt") as fh:
        json.dump({"meta": meta, "cl": cl.tolist(), "names": names}, fh, separators=(",", ":"))
    row = {**meta, "clusters": int(sizes.size), "clustered": int((cl >= 0).sum()),
           "largest": round(float(sizes.max() / max(1, (cl >= 0).sum())), 3) if sizes.size else 0.0}
    if check:
        row["calls"] = {r["name"]: int((SI.infer_label(cl, values[r["name"]])["inf"] >= 0).sum()) for r in labels}
    return row


def grid_maps(search_dir: str, ids: list):
    """Every 2-D map of a cluster_search run, in the full gene order (null outside its rows)."""
    meta = pickle.load(open(os.path.join(search_dir, "meta.pkl"), "rb"))
    genes = [str(g) for g in np.asarray(meta["ids"])[np.asarray(meta["rows"])]]
    pos = {g: i for i, g in enumerate(ids)}
    at = np.array([pos.get(g, -1) for g in genes])
    for p in sorted(glob.glob(os.path.join(search_dir, "maps", "*.npy"))):
        name = os.path.basename(p)[:-4]
        inp, mth, prm = name.split("__")
        Y = np.load(p).astype(float)
        # rescale to 0-1000 before rounding: PHATE coordinates span ~0.01, and rounding them to 3
        # decimals put every gene on a lattice
        ok = np.isfinite(Y).all(axis=1)
        lo, span = Y[ok].min(axis=0), max(float(np.ptp(Y[ok], axis=0).max()), 1e-12)
        Y = (Y - lo) / span * 1000.0
        x, y = [None] * len(ids), [None] * len(ids)
        for j, i in enumerate(at):
            if i >= 0 and np.isfinite(Y[j]).all():
                x[i], y[i] = round(float(Y[j, 0]), 3), round(float(Y[j, 1]), 3)
        setting = (prm.replace("n_neighbors", "neighbours ").replace("_min_dist", ", min. distance ")
                   .replace("knn", "k ").replace("_t", ", t ").replace("_gamma", ", gamma ")
                   .replace("_decay", ", decay ").replace("n_inliers", "inliers "))
        yield {"id": name, "input": inp, "input_name": INPUT_NAME.get(inp, inp), "method": mth,
               "setting": setting}, x, y


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--grid", default=None, help="a cluster_search run directory to add every partition of")
    ap.add_argument("--update-default", action="store_true",
                    help="rewrite only clusterings/parascape.json.gz and its row of clusterings/index.json in --out")
    a = ap.parse_args(argv)
    import gzip
    for d in ("clusterings", "maps"):
        os.makedirs(os.path.join(a.out, d), exist_ok=True)
    nodes = pd.read_parquet(NODES)
    ids = nodes["gene_id"].astype(str).tolist()
    labels, values = label_table(nodes)
    for key, short, v, side in extra_labels(ids):
        r = SI.infer_label(np.zeros(len(v), int) - 1, v)
        values[key] = v
        labels.append({"name": key, "short": short, "route": ROUTE.get(key, ""), "evidence": side.get("evidence", ""),
                       "values": r["values"], "display": r["values"], "known": r["known"].tolist(),
                       "sources": [{k: s.get(k) for k in ("name", "citation", "pmid", "url")}
                                   for s in side.get("sources", []) if isinstance(s, dict)]})
        print("label", key, len(r["values"]), "values", int((r["known"] >= 0).sum()), "genes", flush=True)
    if a.update_default:
        cl, names, meta = default_clustering(ids)
        row = write_clustering(a.out, cl, names, meta, values, labels, check=True)
        ip = os.path.join(a.out, "clusterings", "index.json")
        index = json.load(open(ip))
        at = [i for i, r in enumerate(index) if r.get("id") == "parascape"]
        if len(at) != 1:
            raise SystemExit("clusterings/index.json has no single 'parascape' row")
        index[at[0]] = row
        json.dump(index, open(ip, "w"), separators=(",", ":"))
        print(json.dumps(row, indent=1), flush=True)
        return 0
    json.dump({"genes": len(ids), "labels": labels}, open(os.path.join(a.out, "labels.json"), "w"),
              separators=(",", ":"))
    index = []
    cl, names, meta = default_clustering(ids)
    index.append(write_clustering(a.out, cl, names, meta, values, labels, check=True))
    print(json.dumps(index[-1], indent=1), flush=True)
    maps = []
    if a.grid:
        for cl, names, meta in grid_clusterings(a.grid, ids):
            index.append(write_clustering(a.out, cl, names, meta, values, labels))
        for meta, x, y in grid_maps(a.grid, ids):
            with gzip.open(os.path.join(a.out, "maps", meta["id"] + ".json.gz"), "wt") as fh:
                json.dump({"meta": meta, "x": x, "y": y}, fh, separators=(",", ":"))
            maps.append(meta)
        print(f"{len(index)} clusterings, {len(maps)} maps", flush=True)
    json.dump(index, open(os.path.join(a.out, "clusterings", "index.json"), "w"), separators=(",", ":"))
    json.dump(maps, open(os.path.join(a.out, "maps", "index.json"), "w"), separators=(",", ":"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
