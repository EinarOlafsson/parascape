"""IP-MS pairs stratified by prey rank, against a map built without interaction data (Einar, 2026-12-01).

Pairs: mnt2/parascape/ms_enrichment/pairs.parquet (build_ms_enrichment_pairs.py; bait named by its condition,
prey z >= 2 over the condition controls). A prey seen for one bait in several conditions keeps its highest z.
Preys are ranked by z within each bait; strata = top 5, top 10, top 20 and all preys per bait. For each stratum,
and for StarPath crosslinks as the positive reference, the share of pairs in the same module is measured on the
chosen strategy rebuilt WITHOUT any interaction column (3 clustering seeds), against 30 gene shuffles per seed.

    PARASCAPE_CACHE=... PARASCAPE_DECISIONS=... PARASCAPE_SELECT=... python ipms_strata.py --out DIR
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

WT = "/media/carruthers/mnt2/parascape/wt-ui"
sys.path.insert(0, WT)
sys.path.insert(0, os.path.join(WT, "scripts", "infer_bench"))
import cluster_fig_v2 as CF  # noqa: E402

PAIRS = "/media/carruthers/mnt2/parascape/ms_enrichment/pairs.parquet"
INTER = ["n_ipms_partners", "n_proximity_partners", "n_host_targets", "n_xlink_partners", "n_pulldown_partners",
         "n_crosslink_partners"]
STRATA = [("top 5", 5), ("top 10", 10), ("top 20", 20), ("all", None)]


def strata_pairs(ids):
    P = pd.read_parquet(PAIRS)
    P = P[P["bait"] != P["prey"]]
    P = P.sort_values("z", ascending=False).drop_duplicates(["bait", "prey"])
    P["rank"] = P.groupby("bait")["z"].rank(ascending=False, method="first")
    out = {}
    for name, k in STRATA:
        sub = P if k is None else P[P["rank"] <= k]
        out[name] = CF.pair_index(ids, sub, a="bait", b="prey")
    return out, P


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, default=3)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    ctx = CF.Ctx(log)
    sets, P = strata_pairs(ctx.ids)
    sets["crosslinks"] = CF.pair_index(ctx.ids, pd.read_parquet(f"{CF.REL}/crosslink_models.parquet"))
    P.to_csv(os.path.join(args.out, "ipms_ranked_pairs.csv"), index=False)
    rows, parts = [], {}
    rng = np.random.default_rng(3)
    for seed in range(args.seeds):
        part = ctx.run(seed, drop_cols=INTER).partition
        parts[f"seed{seed}"] = part
        for name, Pi in sets.items():
            r, n = CF.pair_recall(part, Pi)
            nulls = [CF.pair_recall(CF.permute(part, rng), Pi)[0] for _ in range(30)]
            rows.append({"seed": seed, "pairs": name, "n": n, "kept_pct": 100 * r, "null_pct": 100 * float(np.mean(nulls)),
                         "null_lo_pct": 100 * float(np.percentile(nulls, 2.5)),
                         "null_hi_pct": 100 * float(np.percentile(nulls, 97.5))})
        log(f"seed {seed} done")
        pd.DataFrame(rows).to_csv(os.path.join(args.out, "ipms_strata.csv"), index=False)
    np.savez_compressed(os.path.join(args.out, "partitions_without_interaction.npz"), **parts)
    print(pd.DataFrame(rows).groupby("pairs")[["n", "kept_pct", "null_pct"]].mean().round(2).to_string())
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
