"""Edge layers for the human and mouse gene maps (instruction 53.d; Einar 2026-11-30: "Measured PPI + coexpression").

Two layers per species, each named for its evidence, written to `parascape/data/host_edges/<hs|mm>_gene_edges.parquet`
as (gene_a, gene_b, layer, weight) with gene_a < gene_b (undirected, one row per pair):

* `host_ppi` -- STRING v12.0 `experiments` or `database` channel >= MIN_STRING (400, "medium confidence"),
  measured in that species (the detailed file holds no transferred channel for human or mouse; text mining,
  neighbourhood, fusion, co-occurrence and STRING's own co-expression are not used). Proteins reach genes
  through the STRING `Ensembl_gene` alias. Weight = the larger of the two channels / 1000.
* `host_coexpression` -- from OUR processed host RNA-seq: host-transcript NumReads of the verified runs of the
  current app snapshot (salmon against ME49 plus host), summed to genes, CPM within the run's species, log2,
  genes with mean CPM >= 1, runs with >= MIN_HOST_READS host reads. Each study is centred on its own gene means
  before correlating, so a gene pair is not called co-expressed because two studies differ in depth or cell
  type. Kept: each gene's TOP_K strongest partners with Pearson r >= MIN_R, symmetrised. Weight = r.

The positive control is reported, not assumed: the share of co-expression edges that are also STRING-measured
pairs, against the same share after shuffling gene labels over the same degree sequence (the shuffled null).

Run through sched; it reads about 2,500 quant files from the NAS:
    sched run --threads 4 --ram 12 --prio P2 --label parascape-host-edges --owner parascape -- \\
        python scripts/host_edges/build_host_edges.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
RAW = Path("/media/carruthers/mnt2/parascape/labels/raw")
OMICS = Path("/nas_mnt/carruthers/Einar/parascape_omics")
OUT = REPO / "parascape" / "data" / "host_edges"
REPORT = REPO / "results" / "host_edges_2026_11_30"

STRING = {"hs": "9606", "mm": "10090"}
MIN_STRING = 400
MIN_HOST_READS = 100_000
MIN_RUNS = 30
MIN_R = 0.6
TOP_K = 10
URLS = {f"{t}.{k}.v12.0.txt.gz": f"https://stringdb-downloads.org/download/{k}.v12.0/{t}.{k}.v12.0.txt.gz"
        for t in STRING.values() for k in ("protein.links.detailed", "protein.aliases")}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def undirected(a, b) -> pd.DataFrame:
    a, b = np.asarray(a, dtype=object), np.asarray(b, dtype=object)
    lo, hi = np.where(a < b, a, b), np.where(a < b, b, a)
    return pd.DataFrame({"gene_a": lo, "gene_b": hi})


def string_edges(sp: str) -> pd.DataFrame:
    taxon = STRING[sp]
    alias = pd.read_csv(RAW / f"{taxon}.protein.aliases.v12.0.txt.gz", sep="\t", comment=None,
                        names=["protein", "alias", "source"], skiprows=1)
    alias = alias[alias.source == "Ensembl_gene"].drop_duplicates("protein")
    gene = dict(zip(alias.protein, alias.alias))
    links = pd.read_csv(RAW / f"{taxon}.protein.links.detailed.v12.0.txt.gz", sep=" ",
                        usecols=["protein1", "protein2", "experimental", "database"])
    links = links[(links.experimental >= MIN_STRING) | (links.database >= MIN_STRING)]
    g1, g2 = links.protein1.map(gene), links.protein2.map(gene)
    ok = g1.notna() & g2.notna() & (g1 != g2)
    e = undirected(g1[ok], g2[ok])
    e["weight"] = np.maximum(links.experimental[ok].to_numpy(), links.database[ok].to_numpy()) / 1000.0
    e = e.groupby(["gene_a", "gene_b"], as_index=False).weight.max()
    e["layer"] = "host_ppi"
    return e


def host_counts(limit_runs: int | None = None) -> tuple[pd.DataFrame, pd.Series]:
    """(host genes x runs NumReads, run -> study) for the verified runs of the current snapshot."""
    snap = OMICS / "app_snapshots" / "current"
    design = pd.read_csv(snap / "sample_design.tsv", sep="\t", dtype=str)
    design = design[design.processing_status == "verified"].drop_duplicates("run_accession")
    tx2gene = pd.read_csv(OMICS / "references" / "ME49_host" / "tx2gene.tsv", sep="\t", header=None,
                          names=["tx", "gene"])
    host_tx = tx2gene[tx2gene.gene.str.startswith("HOST:")].set_index("tx").gene
    # One preallocated float32 matrix (genes x runs) filled by integer gene codes: a per-run Series with
    # its own string index cost ~5 MB/run and OOM-killed the full build at 1,600 runs (10 GB cap).
    gene_names, tx_code = np.unique(host_tx.to_numpy(), return_inverse=True)
    code_of_tx = pd.Series(tx_code, index=host_tx.index)
    rows = list(design.itertuples())[:limit_runs] if limit_runs else list(design.itertuples())
    M = np.zeros((len(gene_names), len(rows)), dtype=np.float32)
    kept, study_of = [], {}
    for i, r in enumerate(rows):
        path = OMICS / "rnaseq" / r.study / r.run_accession / "salmon_ME49_host" / "quant.sf.gz"
        if not path.exists():
            continue
        q = pd.read_csv(path, sep="\t", usecols=["Name", "NumReads"])
        c = q.Name.map(code_of_tx)
        ok = c.notna().to_numpy()
        np.add.at(M[:, len(kept)], c[ok].to_numpy(dtype=np.int64), q.NumReads.to_numpy(dtype=np.float32)[ok])
        kept.append(r.run_accession)
        study_of[r.run_accession] = r.study
        if i % 200 == 0:
            print(f"read {i:,} of {len(rows):,} runs", flush=True)
    H = pd.DataFrame(M[:, :len(kept)], index=pd.Index(gene_names), columns=kept)
    del M
    # Ensembl ids without their version (ENSG00000000003.18 -> ENSG00000000003), as STRING and the gene
    # maps write them; versions of one gene are summed.
    H.index = H.index.str.replace("HOST:", "", regex=False).str.replace(r"\.\d+$", "", regex=True)
    H = H.groupby(level=0).sum()
    return H, pd.Series(study_of)


def coexpression_edges(H: pd.DataFrame, study: pd.Series, sp: str) -> tuple[pd.DataFrame, dict]:
    own_genes = r"ENSG\d" if sp == "hs" else r"ENSMUSG\d"
    other_genes = r"ENSMUSG\d" if sp == "hs" else r"ENSG\d"
    X = H.loc[H.index.str.match(own_genes)]
    other = H.loc[H.index.str.match(other_genes)]
    own = X.sum() >= other.sum()                       # the run's own host species
    keep = own & (X.sum() >= MIN_HOST_READS)
    X = X.loc[:, keep]
    info = {"runs": int(X.shape[1]), "studies": int(study[X.columns].nunique())}
    if X.shape[1] < MIN_RUNS:
        info["skipped"] = f"fewer than {MIN_RUNS} runs"
        return pd.DataFrame(columns=["gene_a", "gene_b", "weight", "layer"]), info
    cpm = X / X.sum() * 1e6
    cpm = cpm[cpm.mean(axis=1) >= 1]
    L = np.log2(cpm + 1).astype(np.float32)
    # Centre each study on its own gene means (a study with one run carries no within-study variation).
    s = study[L.columns]
    multi = s.map(s.value_counts()) >= 2
    L = L.loc[:, multi.to_numpy()]
    s = s[L.columns]
    Z = L.to_numpy(dtype=np.float32, copy=True)
    for st in s.unique():
        cols = np.flatnonzero((s == st).to_numpy())
        Z[:, cols] -= Z[:, cols].mean(axis=1, keepdims=True)
    sd = Z.std(axis=1)
    ok = sd > 1e-6
    Z, genes = Z[ok], L.index[ok]
    Z = (Z - Z.mean(axis=1, keepdims=True)) / Z.std(axis=1, keepdims=True)
    n = Z.shape[1]
    info.update(genes=int(len(genes)), runs_used=int(n), studies_used=int(s.nunique()))
    a_idx, b_idx, w = [], [], []
    for start in range(0, len(genes), 1024):
        block = Z[start:start + 1024] @ Z.T / n
        for i in range(block.shape[0]):
            block[i, start + i] = -np.inf
        top = np.argpartition(-block, TOP_K, axis=1)[:, :TOP_K]
        vals = np.take_along_axis(block, top, axis=1)
        for i in range(block.shape[0]):
            good = vals[i] >= MIN_R
            a_idx.extend([start + i] * int(good.sum()))
            b_idx.extend(top[i][good].tolist())
            w.extend(vals[i][good].tolist())
    e = undirected(genes[np.array(a_idx, dtype=int)], genes[np.array(b_idx, dtype=int)])
    e["weight"] = np.round(np.array(w, dtype=float), 4)
    e = e.groupby(["gene_a", "gene_b"], as_index=False).weight.max()
    e["layer"] = "host_coexpression"
    return e, info


def control(coex: pd.DataFrame, ppi: pd.DataFrame, seed: int = 0, rounds: int = 20) -> dict:
    """Share of co-expression edges that are STRING-measured pairs, against degree-preserving shuffles."""
    if not len(coex):
        return {}
    known = set(zip(ppi.gene_a, ppi.gene_b))
    observed = float(np.mean([(a, b) in known for a, b in zip(coex.gene_a, coex.gene_b)]))
    rng = np.random.default_rng(seed)
    genes = np.unique(np.r_[coex.gene_a.to_numpy(), coex.gene_b.to_numpy()])
    null = []
    for _ in range(rounds):
        perm = dict(zip(genes, rng.permutation(genes)))
        sh = undirected(coex.gene_a.map(perm), coex.gene_b.map(perm))
        null.append(float(np.mean([(a, b) in known for a, b in zip(sh.gene_a, sh.gene_b)])))
    base = float(np.mean(null))
    return {"share_in_string": observed, "shuffled_share": base,
            "fold_over_shuffled": (observed / base) if base > 0 else None, "rounds": rounds}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--limit-runs", type=int, default=None, help="read only this many runs (a pilot)")
    a = p.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    H, study = host_counts(a.limit_runs)
    print("host counts", H.shape, flush=True)
    summary = {}
    for sp in ("hs", "mm"):
        ppi = string_edges(sp)
        coex, info = coexpression_edges(H, study, sp)
        ctrl = control(coex, ppi)
        edges = pd.concat([ppi, coex], ignore_index=True)[["gene_a", "gene_b", "layer", "weight"]]
        edges.to_parquet(OUT / f"{sp}_gene_edges.parquet", index=False, compression="zstd")
        summary[sp] = {"host_ppi_pairs": int(len(ppi)), "host_coexpression_pairs": int(len(coex)),
                       "coexpression_input": info, "positive_control": ctrl}
        print(sp, json.dumps(summary[sp]), flush=True)
    sources = {"built": pd.Timestamp.now(tz="UTC").isoformat(), "script": "scripts/host_edges/build_host_edges.py",
               "parameters": {"MIN_STRING": MIN_STRING, "MIN_HOST_READS": MIN_HOST_READS, "MIN_R": MIN_R,
                              "TOP_K": TOP_K, "MIN_RUNS": MIN_RUNS},
               "string": {name: {"url": url, "sha256": sha256(RAW / name)} for name, url in URLS.items()},
               "rna_snapshot": os.path.realpath(OMICS / "app_snapshots" / "current"),
               "summary": summary}
    (OUT / "sources.json").write_text(json.dumps(sources, indent=2) + "\n")
    (REPORT / "summary.json").write_text(json.dumps(sources, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
