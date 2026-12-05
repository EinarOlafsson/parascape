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

Item 125 (retain everything, filter on use, 2026-12-05): beside the default table the build writes
`<sp>_ppi_all.parquet` (every pair with an `experiments` or `database` score > 0, both channels kept) and
`<sp>_coexpression_top.parquet` (each gene's TOP_K_KEEP strongest partners, directed, with r and rank, no r
floor), so `parascape.host_edges.load(min_string=, min_r=, top_k=)` can take other cut-offs without a rebuild.
`--check` re-derives the default layers from those tables and refuses to write when they differ.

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
TOP_K_KEEP = 50          # item 125: partners kept per gene in the every-pair co-expression table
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


def string_all(sp: str) -> pd.DataFrame:
    """Every STRING pair of the species with an `experiments` or `database` score > 0, both channels kept
    (item 125); `string_edges` is this table at max(channel) >= MIN_STRING."""
    taxon = STRING[sp]
    alias = pd.read_csv(RAW / f"{taxon}.protein.aliases.v12.0.txt.gz", sep="\t", comment=None,
                        names=["protein", "alias", "source"], skiprows=1)
    alias = alias[alias.source == "Ensembl_gene"].drop_duplicates("protein")
    gene = dict(zip(alias.protein, alias.alias))
    links = pd.read_csv(RAW / f"{taxon}.protein.links.detailed.v12.0.txt.gz", sep=" ",
                        usecols=["protein1", "protein2", "experimental", "database"])
    links = links[(links.experimental > 0) | (links.database > 0)]
    g1, g2 = links.protein1.map(gene), links.protein2.map(gene)
    ok = g1.notna() & g2.notna() & (g1 != g2)
    e = undirected(g1[ok], g2[ok])
    e["experimental"] = links.experimental[ok].to_numpy().astype(np.uint16)
    e["database"] = links.database[ok].to_numpy().astype(np.uint16)
    # several proteins of one gene pair: the best of each channel, as the default's max-of-max weight
    return e.groupby(["gene_a", "gene_b"], as_index=False)[["experimental", "database"]].max()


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


def host_counts(limit_runs: int | None = None, snapshot: Path | None = None) -> tuple[pd.DataFrame, pd.Series]:
    """(host genes x runs NumReads, run -> study) for the verified runs of the snapshot (default: current)."""
    snap = snapshot or OMICS / "app_snapshots" / "current"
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


def coexpression_edges(H: pd.DataFrame, study: pd.Series, sp: str, keep: int = 0):
    """(default edges, info) or, with `keep` > 0, (default edges, info, every gene's `keep` strongest partners)."""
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
        empty = pd.DataFrame(columns=["gene_a", "gene_b", "weight", "layer"])
        return (empty, info, pd.DataFrame(columns=["gene", "partner", "r", "rank"])) if keep else (empty, info)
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
    kg, kp, kr, kk = [], [], [], []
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
        if keep:
            many = np.argpartition(-block, keep, axis=1)[:, :keep]
            mv = np.take_along_axis(block, many, axis=1)
            order = np.argsort(-mv, axis=1, kind="stable")
            many, mv = np.take_along_axis(many, order, axis=1), np.take_along_axis(mv, order, axis=1)
            kg.append(np.repeat(np.arange(start, start + block.shape[0]), keep))
            kp.append(many.ravel())
            kr.append(mv.ravel().astype(np.float32))
            kk.append(np.tile(np.arange(1, keep + 1, dtype=np.uint16), block.shape[0]))
    e = undirected(genes[np.array(a_idx, dtype=int)], genes[np.array(b_idx, dtype=int)])
    e["weight"] = np.round(np.array(w, dtype=float), 4)
    e = e.groupby(["gene_a", "gene_b"], as_index=False).weight.max()
    e["layer"] = "host_coexpression"
    if not keep:
        return e, info
    top = pd.DataFrame({"gene": genes[np.concatenate(kg)], "partner": genes[np.concatenate(kp)],
                        "r": np.round(np.concatenate(kr), 4), "rank": np.concatenate(kk)})
    return e, info, top


def coexpression_from_top(top: pd.DataFrame, min_r: float = MIN_R, top_k: int = TOP_K) -> pd.DataFrame:
    """The co-expression layer from the every-partner table: each gene's `top_k` strongest partners with
    r >= `min_r`, symmetrised, weight = r (the default build's rule; item 125)."""
    t = top[(top["rank"] <= top_k) & (top["r"] >= min_r)]
    e = undirected(t["gene"], t["partner"])
    e["weight"] = t["r"].to_numpy(dtype=float)
    e = e.groupby(["gene_a", "gene_b"], as_index=False).weight.max()
    e["layer"] = "host_coexpression"
    return e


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
    p.add_argument("--snapshot", type=Path, default=None, help="RNA snapshot rna folder (default: current)")
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--check", action="store_true",
                   help="re-derive the default layers from the every-pair tables; refuse to write on a difference")
    a = p.parse_args(argv)
    out = a.out
    out.mkdir(parents=True, exist_ok=True)
    H, study = host_counts(a.limit_runs, a.snapshot)
    print("host counts", H.shape, flush=True)
    summary = {}
    for sp in ("hs", "mm"):
        ppi = string_edges(sp)
        coex, info, top = coexpression_edges(H, study, sp, keep=TOP_K_KEEP)
        ppi_all = string_all(sp)
        if a.check:
            again = ppi_all[np.maximum(ppi_all.experimental, ppi_all.database) >= MIN_STRING]
            pd.testing.assert_frame_equal(
                again[["gene_a", "gene_b"]].reset_index(drop=True),
                ppi.sort_values(["gene_a", "gene_b"])[["gene_a", "gene_b"]].reset_index(drop=True))
            c2 = coexpression_from_top(top).sort_values(["gene_a", "gene_b"]).reset_index(drop=True)
            c1 = coex.sort_values(["gene_a", "gene_b"]).reset_index(drop=True)
            pd.testing.assert_frame_equal(c1[["gene_a", "gene_b", "layer"]], c2[["gene_a", "gene_b", "layer"]])
            assert np.allclose(c1.weight, c2.weight, atol=1e-4)
            print(sp, "check: the default layers re-derive from the every-pair tables", flush=True)
        ctrl = control(coex, ppi)
        edges = pd.concat([ppi, coex], ignore_index=True)[["gene_a", "gene_b", "layer", "weight"]]
        edges.to_parquet(out / f"{sp}_gene_edges.parquet", index=False, compression="zstd")
        ppi_all.to_parquet(out / f"{sp}_ppi_all.parquet", index=False, compression="zstd")
        top.to_parquet(out / f"{sp}_coexpression_top.parquet", index=False, compression="zstd")
        summary[sp] = {"host_ppi_pairs": int(len(ppi)), "host_coexpression_pairs": int(len(coex)),
                       "coexpression_input": info, "positive_control": ctrl}
        print(sp, json.dumps(summary[sp]), flush=True)
    sources = {"built": pd.Timestamp.now(tz="UTC").isoformat(), "script": "scripts/host_edges/build_host_edges.py",
               "parameters": {"MIN_STRING": MIN_STRING, "MIN_HOST_READS": MIN_HOST_READS, "MIN_R": MIN_R,
                              "TOP_K": TOP_K, "MIN_RUNS": MIN_RUNS},
               "string": {name: {"url": url, "sha256": sha256(RAW / name)} for name, url in URLS.items()},
               "rna_snapshot": os.path.realpath(OMICS / "app_snapshots" / "current"),
               "summary": summary}
    sources["parameters"]["TOP_K_KEEP"] = TOP_K_KEEP
    sources["rna_snapshot"] = os.path.realpath(a.snapshot or OMICS / "app_snapshots" / "current")
    (out / "sources.json").write_text(json.dumps(sources, indent=2) + "\n")
    if out == OUT:                                   # a pilot into another folder leaves the report alone
        REPORT.mkdir(parents=True, exist_ok=True)
        (REPORT / "summary.json").write_text(json.dumps(sources, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
