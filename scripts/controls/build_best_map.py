"""The map the figure draws: the method and settings that kept the most structure.

The ten-by-ten sweep (`sweep_map_settings.py`) scores every setting of every method by the pair
score of the two-dimensional map itself. This rebuilds the winner, cuts it into communities and
writes the coordinates the main figure reads, so the picture in the paper is the best picture
there was rather than the first one tried.

    python scripts/controls/build_best_map.py [--knn 30] [--resolution 0.05]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_auprc as A              # noqa: E402
import run_auprc_sweeps as R        # noqa: E402
import sweep_map_settings as S      # noqa: E402

SWEEP = S.OUT
OUT = os.path.join(A.CONTROLS, "map_best.csv")
BEST = os.path.join(A.CONTROLS, "map_best_setting.json")
#: the map each method draws at its OWN best setting, for the supplement
PER_METHOD = os.path.join(A.CONTROLS, "map_methods_best.csv")


def per_method_best(path):
    """The best setting of every method, so the supplement shows each one at its own best."""
    rows = [json.loads(l) for l in open(path) if l.strip()]
    d = pd.DataFrame([r for r in rows if r.get("fold", -1) >= 0])
    g = d.groupby(["method", "a", "b"])["normalised_auprc"].agg(["mean", "count"]).reset_index()
    g = g[g["count"] >= 3]
    out = {}
    for m, t in g.groupby("method"):
        r = t.loc[t["mean"].idxmax()]
        out[m] = (r["a"], r["b"], float(r["mean"]))
    return out


def winner(path, methods=None):
    """The (method, a, b) with the highest mean score over its folds."""
    rows = [json.loads(l) for l in open(path) if l.strip()]
    d = pd.DataFrame([r for r in rows if r.get("fold", -1) >= 0])
    if methods:
        d = d[d["method"].isin(methods)]
    if not len(d):
        raise SystemExit("no scored settings in %s" % path)
    g = d.groupby(["method", "a", "b"])["normalised_auprc"].agg(["mean", "std", "count"])
    g = g[g["count"] >= 3].sort_values("mean", ascending=False)
    (method, a, b) = g.index[0]
    return method, a, b, float(g.iloc[0]["mean"]), float(g.iloc[0]["std"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=R.BATTERY)
    ap.add_argument("--sweep", default=SWEEP)
    ap.add_argument("--methods", nargs="*", default=None,
                    help="only consider these methods when picking the winner")
    ap.add_argument("--knn", type=int, default=30)
    ap.add_argument("--resolution", type=float, default=0.05)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()

    method, av, bv, mean, sd = winner(a.sweep, a.methods)
    aname, _x, bname, _y = S.GRID[method]
    print("best: %s, %s %s, %s %s -> %.2f (SD %.2f)"
          % (method, aname, av, bname, bv, mean, sd), flush=True)

    from parascape import cluster_all as CA
    D, gfold, pos, neg, P = A.load_corpus(a.battery)
    E, _n = P.embedding(D, S.VIEW)
    X = np.nan_to_num(np.asarray(E, np.float64))
    part, *_ = CA.consensus_partition(X, knn=a.knn, resolution=a.resolution,
                                      consensus=5, seed=0, method="leiden_cpm")
    part = np.asarray(part)
    sizes = pd.Series(part).value_counts()
    Y = np.asarray(S.build(method, X, av, bv), float)
    pd.DataFrame(dict(gene=np.asarray(D["ids"], str), x=Y[:, 0], y=Y[:, 1], community=part,
                      community_size=pd.Series(part).map(sizes).to_numpy())).to_csv(a.out,
                                                                                    index=False)
    rows = []
    for m, (ma, mb, mscore) in sorted(per_method_best(a.sweep).items()):
        Ym = Y if (m == method and ma == av and mb == bv) else np.asarray(
            S.build(m, X, ma, mb), float)
        rows.append(pd.DataFrame(dict(method=m, gene=np.asarray(D["ids"], str),
                                      x=Ym[:, 0], y=Ym[:, 1], community=part,
                                      setting_a=ma, setting_b=mb,
                                      normalised_auprc=mscore)))
        print("%-9s best %s %s -> %.2f" % (m, ma, mb, mscore), flush=True)
    pd.concat(rows, ignore_index=True).to_csv(PER_METHOD, index=False)
    print("-> %s" % PER_METHOD, flush=True)

    json.dump(dict(method=method, a=av, b=bv, a_name=aname, b_name=bname,
                   normalised_auprc=mean, sd=sd, knn=a.knn, resolution=a.resolution,
                   communities=int(len(sizes))), open(BEST, "w"), indent=1)
    print("-> %s" % a.out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
