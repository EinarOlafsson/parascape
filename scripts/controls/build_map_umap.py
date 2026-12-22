"""The map itself, as a UMAP of the kept embedding, with the communities it is cut into.

Panel G of Figure 2 shows what the map looks like, so the coordinates are computed once and
written beside the other control tables; the figure only reads them.

    python scripts/controls/build_map_umap.py [--knn 30] [--resolution 0.2]
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_auprc as A          # noqa: E402

BATTERY = "/media/carruthers/mnt2/parascape/infer_bench/F2_battery_2026_12_19"
BASE = "cols:dedup95 && all combined | RNA centred && pcs:all"
#: the SCORE is best with no reduction (panel F), but a picture of the map is drawn from the
#: components: UMAP on 1,133 raw columns puts almost every gene in one sliver.
VIEW = ("cols:dedup95 && all combined | RNA vs control && prep:unit && pcs:200nw")
#: the chain the staircase settled on, with the columns reduced for the picture only.
#: Euclidean distance on the raw columns puts almost every gene in one smear; the map is
#: drawn with cosine distance, which is what the score itself uses (2026-12-21).
OUT = os.path.join(A.CONTROLS, "map_umap.csv")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=BATTERY)
    ap.add_argument("--knn", type=int, default=30)
    ap.add_argument("--resolution", type=float, default=0.2)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()

    import umap
    from parascape import cluster_all as CA
    D, gfold, pos, neg, P = A.load_corpus(a.battery)
    E, _n = P.embedding(D, VIEW)
    E = np.nan_to_num(np.asarray(E, np.float64))
    print("embedding %s" % (E.shape,), flush=True)

    part, *_ = CA.consensus_partition(E, knn=a.knn, resolution=a.resolution,
                                      consensus=5, seed=0, method="leiden_cpm")
    part = np.asarray(part)
    sizes = pd.Series(part).value_counts()
    print("%d communities, largest %d genes" % (len(sizes), sizes.iloc[0]), flush=True)

    Y = umap.UMAP(n_components=2, n_neighbors=a.knn, min_dist=0.25, spread=1.2,
                  metric="cosine", random_state=0).fit_transform(E)
    pd.DataFrame(dict(gene=np.asarray(D["ids"], str), x=Y[:, 0], y=Y[:, 1],
                      community=part,
                      community_size=pd.Series(part).map(sizes).to_numpy())).to_csv(a.out,
                                                                                   index=False)
    print("-> %s" % a.out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
