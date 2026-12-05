"""The n of every gene in the RNA-seq snapshot, saved with it (item 124, Einar 2026-12-05).

"cant we keep as much data as possible and record the n and have a user set threshold for n". Every gene
is kept; this writes, per gene of the release nodes table, how many studies, runs and conditions express it
(TPM >= 1), how many measure it, its spread and its tau (`expression_views.gene_stats`), next to the runs:

  <release>/rnaseq/gene_expression_n.tsv    one row per gene, quantified or in the nodes table (read by `expression_views.load_gene_stats`:
                                             the app thresholds panel and the site gene card)
  <release>/rnaseq/gene_expression_n.json   the snapshot it was computed on, and how many genes each
                                             threshold setting keeps for the clustering input
                                             (`expression_views.filter_report`)

Run (loads the runs; about 2,600): sched run --prio P2 --ram 12 --threads 2 -- \
    ~/anaconda3/envs/starplast/bin/python scripts/build_gene_expression_n.py
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import pandas as pd

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")))

#: threshold settings reported: (min_studies, min_runs, flat_quantile); the first is the default.
GRID = ((None, None, None), (1, None, None), (3, 3, None), (1, 1, None), (3, None, 0.0), (1, 1, 0.0), (0, 0, 0.0))


def main(argv=None) -> int:
    from parascape import expression_views as EV
    from parascape.infer_benchmark import release_dir
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--release", default=release_dir())
    ap.add_argument("--out", default=None, help="folder to write to (default: the release rnaseq folder)")
    a = ap.parse_args(argv)
    root = os.path.join(a.release, "rnaseq")
    out = a.out or root
    os.makedirs(out, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    t0 = time.time()
    ids = pd.read_parquet(os.path.join(a.release, "nodes.parquet"), columns=["gene_id"])["gene_id"].astype(str)
    st_all, (C, cond, M, R) = EV.snapshot_gene_stats(None, root, log)
    # every quantified gene (the flatness quantile is taken over them, as `gene_filter` does) and every gene
    # of the nodes table (a node gene the runs never quantified: n = 0)
    st = st_all.reindex(st_all.index.union(pd.Index(ids)))
    st.index.name = "gene_id"
    for c in EV.GENE_STATS_COLUMNS:
        if c.startswith("n_") or c == "measured_share":
            st[c] = st[c].fillna(0)
    ints = [c for c in EV.GENE_STATS_COLUMNS if c.startswith("n_")]
    st[ints] = st[ints].astype(int)
    st = st[list(EV.GENE_STATS_COLUMNS)].round({"measured_share": 4, "tau": 4})   # sd unrounded: the flatness cut
    st["in_nodes"] = st.index.isin(ids)
    st.to_csv(os.path.join(out, EV.GENE_STATS_FILE), sep="\t")
    settings = []
    for ms, mr, fq in GRID:
        gf = EV.apply_thresholds(st_all, ms, mr, fq)
        rep = EV.filter_report(gf, min_studies=ms, min_runs=mr, flat_quantile=fq)
        rep["kept_in_nodes"] = int(gf["keep"].reindex(ids).fillna(False).astype(bool).sum())
        settings.append(rep)
        log(f"{rep['thresholds']}: keeps {rep['kept']:,} of {rep['genes']:,} "
            f"({rep['kept_in_nodes']:,} of {len(ids):,} node genes); fails {rep['fail']}")
    snap = {}
    try:
        snap = json.load(open(os.path.join(root, "snapshot.json")))
    except (OSError, ValueError):
        pass
    meta = {"created": time.strftime("%Y-%m-%d %H:%M"), "release": a.release,
            "snapshot_created_utc": snap.get("created_utc"), "reference": EV.REFERENCE,
            "quantifier": EV.QUANTIFIER, "expressed_tpm": EV.EXPRESSED_TPM,
            "runs_passing_qc": int(R["pass"].sum()), "runs": int(len(R)),
            "studies_passing_qc": int(R.loc[R["pass"], "study"].nunique()), "conditions": int(C.shape[1]),
            "genes_quantified": int(len(st_all)), "genes_in_nodes": int(len(ids)),
            "node_genes_never_quantified": int((~ids.isin(st_all.index)).sum()),
            "node_genes_expressed_nowhere": int((st["n_studies_expressed"] == 0).sum()),
            "columns": list(EV.GENE_STATS_COLUMNS), "settings": settings}
    json.dump(meta, open(os.path.join(out, "gene_expression_n.json"), "w"), indent=1)
    log(f"wrote {out}/{EV.GENE_STATS_FILE} ({len(st):,} genes) in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
