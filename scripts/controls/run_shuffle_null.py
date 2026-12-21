"""The shuffled null for the real corpus: twenty-five permutations, for an empirical p.

Shuffling is the significance test and nothing else. It is never a condition on a graph: it is
how a point on a graph earns the right to be drawn solid.

The gene identities of the finished embedding are permuted, so every column keeps its numbers and
every pair of columns keeps its correlation; the only thing destroyed is which gene each row
belongs to. The whole chain is then rebuilt and scored exactly as the real arm is, giving the
distribution of F1 that this corpus produces when nothing about the genes is true.
"""
from __future__ import annotations
import os, pickle, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_baseline_control as RB

N_SHUFFLES = 25
OUT = "/media/carruthers/mnt2/parascape/controls/shuffle_null.csv"


def main() -> int:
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
    rows = []
    for i in range(N_SHUFFLES):
        t0 = time.time()
        rng = np.random.default_rng(1000 + i)
        E = E0[rng.permutation(len(E0))]
        part = np.asarray(CA.consensus_partition(E, seed=0)[0])
        for k in range(RB.FOLDS):
            got = RB.score(part, np.where(gfold == k)[0], pos, neg)
            if got:
                rows.append(dict(shuffle=i, fold=k, **got))
        d = pd.DataFrame(rows)
        d = d[d["shuffle"] == i]
        rec = d["sensitivity"] * d["baseline"]
        prec = 100.0 * d["sensitivity"] * d["known"] / d["pairs"]
        print("shuffle %2d  F1 %.3f  %3.0f s"
              % (i, (2 * prec * rec / (prec + rec)).mean(), time.time() - t0), flush=True)
        pd.DataFrame(rows).to_csv(OUT, index=False)
    print("done -> %s" % OUT, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
