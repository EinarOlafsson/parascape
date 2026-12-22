"""Two-dimensional maps of the SAME final embedding, one per method, with its communities.

Einar 2026-12-22 settled the staircase: columns scored against their control and z-scored, 99 % of
the variance without whitening, and a never-made measurement filled with a value drawn from its own
column. This builds the picture of that embedding - the main figure draws the UMAP, the supplement
draws every method beside it, so the reader sees what each one does to the same data.

    python scripts/controls/build_maps_v2.py [--knn 30] [--resolution 0.5]
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_auprc as A          # noqa: E402
import run_auprc_sweeps as R    # noqa: E402

OUT = os.path.join(A.CONTROLS, "map_methods_v2.csv")
#: the picture is drawn from the components, not the raw columns: UMAP on 1,133 columns puts
#: almost every gene in one sliver. 200 components is the width every method is given.
VIEW = R.FINAL.replace("pcs:nw", "pcs:200nw")
METHODS = ["umap", "phate", "tsne", "spectral", "isomap", "pca"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=R.BATTERY)
    ap.add_argument("--knn", type=int, default=30)
    ap.add_argument("--resolution", type=float, default=0.5)
    ap.add_argument("--methods", nargs="*", default=METHODS)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    for m in a.methods:
        if m not in METHODS:
            raise SystemExit("unknown method %r; known: %s" % (m, ", ".join(METHODS)))

    from parascape import cluster_all as CA
    D, gfold, pos, neg, P = A.load_corpus(a.battery)
    E, _n = P.embedding(D, VIEW)
    E = np.nan_to_num(np.asarray(E, np.float64))
    print("embedding %s from %s" % (E.shape, VIEW), flush=True)

    part, *_ = CA.consensus_partition(E, knn=a.knn, resolution=a.resolution,
                                      consensus=5, seed=0, method="leiden_cpm")
    part = np.asarray(part)
    sizes = pd.Series(part).value_counts()
    print("%d communities, largest %d genes" % (len(sizes), sizes.iloc[0]), flush=True)

    rows = []
    for m in a.methods:
        Y = E[:, :2] if m == "pca" else P.remap(E, m, k=2)
        Y = np.asarray(Y, float)[:, :2]
        rows.append(pd.DataFrame(dict(method=m, gene=np.asarray(D["ids"], str),
                                      x=Y[:, 0], y=Y[:, 1], community=part,
                                      community_size=pd.Series(part).map(sizes).to_numpy())))
        print("%-9s done" % m, flush=True)
    pd.concat(rows, ignore_index=True).to_csv(a.out, index=False)
    print("-> %s" % a.out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
