"""IP-MS pairs stratified by prey rank, against a map built without interaction data (Einar, 2026-12-01).

Thin caller of `parascape.cluster_validation.ipms_strata` (one implementation, Einar 2026-12-01): IP-MS
bait-prey pairs (mnt2/parascape/ms_enrichment/pairs.parquet; prey z >= 2 over the condition controls), ranked
by z within each bait (top 5, 10, 20, all), and StarPath crosslinks, scored as the share of pairs in one module
of the chosen strategy rebuilt WITHOUT any interaction column (3 clustering seeds), against 30 gene shuffles.

    PARASCAPE_CACHE=... PARASCAPE_DECISIONS=... PARASCAPE_SELECT=... python ipms_strata.py --out DIR
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)


def main(argv=None) -> int:
    from parascape import cluster_validation as CV
    from parascape.infer_benchmark import BenchmarkContext
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, default=3)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    ctx = BenchmarkContext(log)
    T, P, parts = CV.ipms_strata(ctx, seeds=args.seeds, log=log)
    P.to_csv(os.path.join(args.out, "ipms_ranked_pairs.csv"), index=False)
    T.to_csv(os.path.join(args.out, "ipms_strata.csv"), index=False)
    np.savez_compressed(os.path.join(args.out, "partitions_without_interaction.npz"), **parts)
    print(CV.strata_trend(T)[["n", "kept_pct", "null_pct"]].round(2).to_string())
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
