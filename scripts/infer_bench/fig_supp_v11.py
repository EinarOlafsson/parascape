"""Supplementary figure, version 11: the v8 supplement (data types left out; held-out crosslinked pairs) redrawn on the
new clustering default (Leiden CPM, resolution 0.005, k 15; starplast 1e81bc3e).

Data, recomputed with the new default: cluster_fig_v11/sup/data (cluster_fig_v2.py --stages leaveout) and
cluster_fig_v11/data/ipms_strata.csv (ipms_strata.py). Figure 1 does not depend on the clustering and is unchanged.

    python -I fig_supp_v11.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

for p in ("/media/carruthers/mnt2/parascape/cluster_fig_v4", "/media/carruthers/mnt2/parascape/cluster_fig_v5",
          "/media/carruthers/mnt2/parascape/cluster_fig_v6", "/media/carruthers/mnt2/parascape/cluster_fig_v7",
          "/media/carruthers/mnt2/parascape/cluster_fig_v8"):
    if p not in sys.path:
        sys.path.insert(0, p)
import fig_cluster_v4 as V4  # noqa: E402
import fig_label_transfer_v8 as V8  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

OUT = "/media/carruthers/mnt2/parascape/cluster_fig_v11"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    V4.CURATED = os.path.join(OUT, "sup", "data")      # leave-one-out on the new default
    V4.FALLBACK = os.path.join(OUT, "sup", "data")
    V4.V4DATA = os.path.join(OUT, "data")              # held-out crosslinks on the new default
    V4.style()
    nums = {}
    fig = V8.supplement(nums)
    probs = V4.sfs.check_figure(fig)
    print("figS check_figure:", probs if probs else "clean")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(args.out, f"figS.{ext}"), dpi=300)
    plt.close(fig)
    json.dump(nums, open(os.path.join(args.out, "numbers_supp_v11.json"), "w"), indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
