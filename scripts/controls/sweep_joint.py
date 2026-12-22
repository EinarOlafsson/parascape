"""The joint sweep: resolution, neighbours and components together, around the new optimum.

The one-at-a-time sweep moved every knob while resolution sat at the shipped 0.005, which turned
out to be eighty times below its optimum. Any knob judged there was judged in a regime nothing
will ever be run in, so the comparisons are void and the grid has to be run jointly.

Scored on F1 over pairs, with recall, precision, cluster count and the largest-cluster share
beside it, and the false discovery rate of the disagreeing pairs as a constraint rather than a
target: a setting that wins on F1 while letting disagreeing pairs cluster together has not won.
"""
from __future__ import annotations
import itertools, os, pickle, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_baseline_control as RB

RES = [0.02, 0.05, 0.1, 0.15, 0.2, 0.3]
KNN = [20, 30, 50]
COMP = ["all"]
OUT = "/media/carruthers/mnt2/parascape/controls/clustering_joint_ext.csv"


def main() -> int:
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "infer_bench"))
    import f2_pairs as P, f2_pairs_readout as PR
    from parascape import cluster_all as CA
    P.BATTERY_DIR = RB.BATTERY
    D = pickle.load(open(os.path.join(RB.BATTERY, "settings", "baseline", "inputs.pkl"), "rb"))
    gfold = PR.gene_folds(np.asarray(D["fam"]))
    pos = np.array(sorted(P.known_pairs_packed(D, np.ones(len(D["ids"]), bool))), np.int64)
    neg = RB.load_negatives(D["ids"])
    done = set(pd.read_csv(OUT)["setting"]) if os.path.exists(OUT) else set()

    cache = {}
    for comp in COMP:
        if comp not in cache:
            E, _ = P.embedding(D, "cols:dedup95 && all combined | RNA centred && pcs:%s" % comp)
            cache[comp] = np.nan_to_num(np.asarray(E, np.float64))
        E = cache[comp]
        for res, knn in itertools.product(RES, KNN):
            setting = "res=%s knn=%s comp=%s" % (res, knn, comp)
            if setting in done:
                continue
            t0 = time.time()
            part = np.asarray(CA.consensus_partition(E, knn=knn, resolution=res, seed=0)[0])
            sizes = np.bincount(part)
            rows = []
            for k in range(RB.FOLDS):
                got = RB.score(part, np.where(gfold == k)[0], pos, neg)
                if got:
                    rows.append(dict(setting=setting, resolution=res, knn=knn,
                                     components=str(comp), fold=k, clusters=int(len(sizes)),
                                     largest_share=100.0*sizes.max()/sizes.sum(), **got))
            df = pd.DataFrame(rows)
            df.to_csv(OUT, mode="a", header=not os.path.exists(OUT), index=False)
            rec = df["sensitivity"]*df["baseline"]
            prec = 100.0*df["sensitivity"]*df["known"]/df["pairs"]
            f1 = 2*prec*rec/(prec+rec)
            print("%-28s %5d clust  rec %5.1f  prec %5.2f  F1 %5.2f  fdr3 %4.2f  %3.0f s"
                  % (setting, len(sizes), rec.mean(), prec.mean(), f1.mean(),
                     df["neg3_fdr"].mean(), time.time()-t0), flush=True)
    print("done -> %s" % OUT, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
