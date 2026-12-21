"""Step 5 of ANALYSIS_PLAN.md: which clustering settings actually capture the information.

Every setting is judged on the two numbers the control gives, never on a clustering metric:

  sensitivity      how much more often a known pair lands in one cluster than any pair does
  false discovery  how often a pair that disagrees on three or four label axes lands together

A setting that raises sensitivity by shrinking the cluster count is not better, it is coarser, so
both numbers are always reported with the cluster count and the largest-cluster share beside them.

Knobs are swept ONE AT A TIME from the agreed baseline, the way the figure reads: each panel takes
the winner of the panel before it. A knob is DECIDED only if the winner beats the runner-up by more
than one fold standard deviation AND wins at least four folds of five. Otherwise it is undecided
and the simpler value is kept. That rule is fixed here, in advance, so it cannot be chosen to suit
a result.

Appends one row per setting and fold, and skips settings already in the file, so the sweep is
resumable and can be chained without an agent watching it.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import pickle
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
CONTROLS = "/media/carruthers/mnt2/parascape/controls"
BATTERY = "/media/carruthers/mnt2/parascape/infer_bench/F2_battery_2026_12_19"
BASE_CFG = "cols:dedup95 && all combined | RNA centred"
FOLDS = 5

#: the knobs, each swept from the baseline. The first value of each is the baseline value.
GRID = {
    # The shipped resolution sits far below every optimum found on planted modules, so the grid
    # runs up three orders of magnitude from it rather than around it (synthetic validation,
    # 2026-12-21).
    "resolution": [0.005, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8],
    "knn": [15, 5, 10, 30, 50],
    "components": ["all", 258, 105, 500],
    "consensus": [5, 1, 10],
    "method": ["leiden_cpm", "leiden", "louvain"],
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=BATTERY)
    ap.add_argument("--inputs", default="baseline")
    ap.add_argument("--out", default=os.path.join(CONTROLS, "clustering_sweep.csv"))
    ap.add_argument("--knobs", nargs="*", default=list(GRID))
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    import run_baseline_control as RB
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "infer_bench"))
    import f2_pairs as P
    import f2_pairs_readout as PR
    from parascape import cluster_all as CA
    P.BATTERY_DIR = a.battery

    D = pickle.load(open(os.path.join(a.battery, "settings", a.inputs, "inputs.pkl"), "rb"))
    gfold = PR.gene_folds(np.asarray(D["fam"]))
    pos = np.array(sorted(P.known_pairs_packed(D, np.ones(len(D["ids"]), bool))), np.int64)
    neg = RB.load_negatives(D["ids"])
    print("%d positive pairs; negatives %s" % (len(pos), {k: len(v) for k, v in neg.items()}),
          flush=True)

    done = set()
    if os.path.exists(a.out):
        done = set(pd.read_csv(a.out)["setting"].unique())
        print("%d settings already done, skipping them" % len(done), flush=True)

    # the baseline value of every knob; a sweep changes exactly one of them
    cur = {k: v[0] for k, v in GRID.items()}
    cache = {}

    def embed(components):
        """The embedding at a component count, built once and reused across the other knobs."""
        if components not in cache:
            cfg = "%s && pcs:%s" % (BASE_CFG, components)
            E, _ = P.embedding(D, cfg)
            cache[components] = np.nan_to_num(np.asarray(E, np.float64))
        return cache[components]

    for knob in a.knobs:
        for value in GRID[knob]:
            setting = "%s=%s" % (knob, value)
            if setting in done:
                continue
            opt = dict(cur)
            opt[knob] = value
            t0 = time.time()
            E = embed(opt["components"])
            part = np.asarray(CA.consensus_partition(
                E, knn=opt["knn"], resolution=opt["resolution"],
                consensus=opt["consensus"], method=opt["method"], seed=a.seed)[0])
            sizes = np.bincount(part)
            rows = []
            for k in range(FOLDS):
                got = RB.score(part, np.where(gfold == k)[0], pos, neg)
                if got is None:
                    continue
                rows.append(dict(knob=knob, setting=setting, value=str(value), fold=k,
                                 components=E.shape[1], clusters=int(len(sizes)),
                                 largest_share=100.0 * sizes.max() / sizes.sum(), **got))
            df = pd.DataFrame(rows)
            df.to_csv(a.out, mode="a", header=not os.path.exists(a.out), index=False)
            # Enrichment divides by a chance rate that moves with granularity, so it rewards
            # many tiny clusters. Recovery and precision are reported instead, and F1 balances
            # them (spike dose series, 2026-12-21).
            rec = df["sensitivity"] * df["baseline"]
            prec = 100.0 * df["sensitivity"] * df["known"] / df["pairs"]
            f1 = 2 * prec * rec / (prec + rec)
            print("%-22s %4d clusters, largest %5.1f %%  recovered %5.1f %%  prec %5.2f %%  "
                  "F1 %5.2f  fdr3 %4.2f  %3.0f s"
                  % (setting, len(sizes), 100.0 * sizes.max() / sizes.sum(),
                     rec.mean(), prec.mean(), f1.mean(), df["neg3_fdr"].mean(),
                     time.time() - t0), flush=True)
    print("done -> %s" % a.out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
