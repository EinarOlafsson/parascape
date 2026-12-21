"""Spike the REAL corpus by known amounts and check the readout answers in proportion.

Einar, 2026-12-21: "spike the real data to different degrees and see if you pick it up in a linear
relationship to how you've spiked it."

The known-pair structure is added back to the real embedding at a series of strengths, from
nothing to strong. The readout must rise with the strength it was given, and it must rise in a
straight line, because the thing being added rises in a straight line. A readout that saturates,
or that jumps, is not measuring the amount of signal, only its presence.
"""
from __future__ import annotations
import os, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_baseline_control as RB

DOSES = [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15]
OUT = "/media/carruthers/mnt2/parascape/controls/spike_dose_fine.csv"


def main() -> int:
    import pickle
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "infer_bench"))
    import f2_pairs as P, f2_pairs_readout as PR
    from parascape import cluster_all as CA
    P.BATTERY_DIR = RB.BATTERY
    D = pickle.load(open(os.path.join(RB.BATTERY, "settings", "baseline", "inputs.pkl"), "rb"))
    gfold = PR.gene_folds(np.asarray(D["fam"]))
    E0, _ = P.embedding(D, RB.BASELINE)
    E0 = np.nan_to_num(np.asarray(E0, np.float64))
    pos = np.array(sorted(P.known_pairs_packed(D, np.ones(len(E0), bool))), np.int64)
    neg = RB.load_negatives(D["ids"])
    A = PR.adjacency(set(pos.tolist()), len(E0))
    print("%d genes, %d components, %d positive pairs" % (*E0.shape, len(pos)), flush=True)
    for dose in DOSES:
        t0 = time.time()
        E = E0 if dose == 0 else np.hstack([E0, PR.spiked_pairs(A, dose)])
        part = np.asarray(CA.consensus_partition(E, seed=0)[0])
        sizes = np.bincount(part)
        rows = []
        for k in range(RB.FOLDS):
            got = RB.score(part, np.where(gfold == k)[0], pos, neg)
            if got:
                rows.append(dict(dose=dose, fold=k, clusters=int(len(sizes)),
                                 largest_share=100.0*sizes.max()/sizes.sum(), **got))
        df = pd.DataFrame(rows)
        df.to_csv(OUT, mode="a", header=not os.path.exists(OUT), index=False)
        print("dose %.2f  %3d clusters  sens %6.2f  fdr3 %.2f  fdr4 %.2f  %3.0f s"
              % (dose, len(sizes), df["sensitivity"].mean(), df["neg3_fdr"].mean(),
                 df["neg4_fdr"].mean(), time.time()-t0), flush=True)
    print("done -> %s" % OUT, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
