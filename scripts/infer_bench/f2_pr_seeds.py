"""Precision and recall over several splits, so every setting gets an error bar and a paired test.

    python scripts/infer_bench/f2_pr_seeds.py --out DIR [--seeds 5] [--settings ...]
"""
import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

DEFAULT = ["", "pcs:150", "pcs:200", "pcs:250", "pcs:350", "pcs:400", "pcs:500", "pcs:600"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--target-genes", type=int, default=3000)
    ap.add_argument("--settings", nargs="*", default=None)
    ap.add_argument("--tag", default="components")
    ap.add_argument("--inputs", default="baseline",
                    help="which built corpus to read: settings/<name>/inputs.pkl. The entry\n                         level is a decision about which runs are admitted, so it is a\n                         different corpus, not a different embedding of the same one.")
    a = ap.parse_args()
    import f2_pairs as P
    from parascape import label_benchmark as LB
    P.BATTERY_DIR = a.out
    D = pickle.load(open(os.path.join(a.out, "settings", a.inputs, "inputs.pkl"), "rb"))
    rows = []
    for cfg in (a.settings or DEFAULT):
        name = (f"{a.inputs}: " if a.inputs != "baseline" else "") + (cfg or "current")
        E, _n = P.embedding(D, cfg or LB.CURRENT)
        covered = np.isfinite(E).all(axis=1)
        known = P.known_pairs_packed(D, covered)
        full, n_used, n_genes = P.pairs_for_coverage(E, covered, a.target_genes)
        recall = len(full & known) / len(known)
        for seed in range(a.seeds):
            halves = [P.embedding(H, cfg or LB.CURRENT)[0] for H in P._halve(D, seed)]
            shared = covered.copy()
            for A in halves:
                shared &= np.isfinite(A).all(axis=1)
            sa, total = P._top_pairs(halves[0], shared, n_used)
            sb, _ = P._top_pairs(halves[1], shared, n_used)
            chance = n_used * n_used / max(total, 1)
            repro = max(0.0, (len(sa & sb) - chance) / max(n_used - chance, 1))
            rows.append(dict(setting=name, seed=seed, pairs=n_used, genes=n_genes,
                             recall=recall, precision=repro))
            print(f"{name:10s} seed {seed}  pairs {n_used:6d} genes {n_genes:5d} "
                  f"recall {recall * 100:5.2f} %  precision {repro * 100:5.1f} %", flush=True)
    out = os.path.join(a.out, f"pr_seeds_{a.tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print("->", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
