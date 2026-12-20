"""Genome-wide false discovery for every setting the figure compares.

The pair levels score known pairs against degree-matched decoys, so a setting that leaves those alone
but invents similarities between unlabelled genes is invisible to them. This ranks EVERY pair of genes
with a measured hyperLOPIT compartment and counts a cross-compartment pair as a false discovery.

    python scripts/infer_bench/f2_network_fdr.py --out BATTERY_DIR [--settings cfg ...]
"""
import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

SETTINGS = ["", "map:tsne", "map:umap", "map:phate", "map:isomap", "map:spectral",
            "pcs:10", "pcs:50", "pcs:100", "pcs:200", "pcs:400", "pcs:800", "pcs:1200",
            "pcs:all", "pcs:40nw", "weights:equal", "cols:cover8000",
            "cw:study", "cw:sqrt", "cw:cap10",
            "anchor:prps", "anchor:untreated", "anchor:hk-stable", "anchor:random", "anchor:pcrm"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--settings", nargs="*", default=None)
    ap.add_argument("--levels", nargs="*", default=None,
                    help="battery levels to score instead of --settings")
    ap.add_argument("--tag", default="", help="suffix for the output file name")
    ap.add_argument("--built", default=None,
                    help="score --settings against the corpus built in this directory")
    a = ap.parse_args()
    import f2_pairs as P
    from parascape import label_benchmark as LB
    P.BATTERY_DIR = a.out
    D = pickle.load(open(os.path.join(a.out, "settings", "baseline", "inputs.pkl"), "rb"))
    jobs = [(c or "current", c or LB.CURRENT, a.built) for c in (a.settings or [])]
    if a.levels:
        import f2_battery as B
        jobs = [("current", LB.CURRENT, None)]
        for level in a.levels:
            for name, build, cfg in B.settings_of(level, a.out, print):
                built = None
                if build is not None:
                    cand = os.path.join(a.out, "settings", B.slug(name))
                    if os.path.exists(os.path.join(cand, "inputs.pkl")):
                        built = cand
                    else:
                        print(f"{name}: skipped (no built corpus)", flush=True)
                        continue
                jobs.append((name, cfg if cfg is not None else LB.CURRENT, built))
    if not jobs:
        jobs = [(c or "current", c or LB.CURRENT, None) for c in SETTINGS]
    rows = []
    seen = set()
    for name, cfg, built in jobs:
        if name in seen:
            continue
        seen.add(name)
        D_here = D
        if built is not None:
            path = os.path.join(built, "inputs.pkl")
            if not os.path.exists(path):
                print(f"{name}: skipped (no inputs.pkl)", flush=True)
                continue
            D_here = pickle.load(open(path, "rb"))
        try:
            E, _names = P.embedding(D_here, cfg)
            r = P.network_discovery(E, D_here, np.isfinite(E).all(axis=1))
        except SystemExit as e:
            print(f"{name}: skipped ({e})", flush=True)
            continue
        except Exception as e:
            import traceback
            print(f"{name}: FAILED ({type(e).__name__}: {e})", flush=True)
            traceback.print_exc()
            continue
        if not r:
            r = {}
        try:
            r.update(P.precision_recall(D_here, cfg, seed=0))
            r.update(P.precision_recall_matched(D_here, cfg, seed=0))
        except Exception as e:
            print(f"{name}: FAILED in precision-recall ({type(e).__name__}: {e})", flush=True)
            continue
        r["setting"] = name
        rows.append(r)
        print(f"{name:22s} p@1k {r.get('precision_at_1000', float('nan')):.3f}  "
              f"p@10k {r.get('precision_at_10000', float('nan')):.3f}  "
              f"calls at 50 % FDR {r.get('calls_at_fdr50')}  "
              f"| recall at 10k {r.get('recall_at_10000', float('nan')):.3f} "
              f"reproducible {r.get('repro_at_10000', float('nan')):.3f} "
              f"|| matched {r.get('m_genes_covered')} genes in {r.get('m_pairs_used')} pairs: "
              f"recall {r.get('m_recall', float('nan')):.3f} repro {r.get('m_repro', float('nan')):.3f}",
              flush=True)
    out = os.path.join(a.out, f"network_fdr{a.tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print("->", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
