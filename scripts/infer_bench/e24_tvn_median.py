"""E24: full typical variation normalisation (Brieflow) and mean against median replicates, on held-out genes.

Einar 2026-12-14. Same model, labels and held-out gene families as E22 / E23; only the RNA-seq representation
changes. Arms: b, c, d (current default), m (median/MAD), tb, tc, td (TVN), xd (median of replicates).
Labels are the unit of the paired test against the default (Wilcoxon, Holm).

    python scripts/infer_bench/e24_tvn_median.py --out DIR [--jobs N]
"""
import argparse
import os
import pickle
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import pandas as pd  # noqa: E402

ARMS = ("b", "c", "d", "m", "tb", "tc", "td", "xd")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    def log(m):
        print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)

    from parascape import infer_benchmark as IB
    from parascape import label_benchmark as LB
    inp = os.path.join(a.out, "inputs.pkl")
    if not os.path.exists(inp):
        D = LB.build_inputs(IB.BenchmarkContext(log, tvn=True), log)
        with open(inp + ".tmp", "wb") as fh:
            pickle.dump(D, fh, protocol=4)
        os.replace(inp + ".tmp", inp)
    D = pickle.load(open(inp, "rb"))
    cfgs = [f"{p} | {q}{LB.RNA_NAMES[k]}" for k in ARMS for p, q in (("all combined", "RNA "), ("RNA-seq only", ""))]
    missing = set(cfgs) - set(LB.configs(D))
    if missing:
        raise ValueError(f"arms not built: {sorted(missing)}")
    LB.run_tasks(a.out, a.jobs, log, [(c, lab, "real", 0) for c in cfgs for lab in D["labels"]])
    LB.score_all(a.out, log)

    from scipy.stats import wilcoxon
    T = pd.read_csv(os.path.join(a.out, "f1_per_label_long.csv"))
    W = T[T["method"].isin(cfgs)].pivot(index="label", columns="method", values="f1")
    rows = []
    for p, q in (("all combined", "RNA "), ("RNA-seq only", "")):
        ref = f"{p} | {q}{LB.RNA_NAMES['d']}"
        part = []
        for k in ARMS:
            m = f"{p} | {q}{LB.RNA_NAMES[k]}"
            d = W[m] - W[ref]
            part.append({"features": p, "arm": k, "name": LB.RNA_NAMES[k], "f1": W[m].mean(), "labels": len(d),
                         "difference": d.mean(), "better": int((d > 0).sum()), "worse": int((d < 0).sum()),
                         "p": wilcoxon(d).pvalue if (d != 0).any() else float("nan")})
        part = pd.DataFrame(part)
        order = part["p"].dropna().sort_values()
        n = len(order)
        part.loc[order.index, "p_holm"] = [min(1.0, v * (n - i)) for i, v in enumerate(order)]
        part["p_holm"] = part.loc[order.index, "p_holm"].cummax().reindex(part.index)
        rows.append(part)
    S = pd.concat(rows)
    S.round(4).to_csv(os.path.join(a.out, "comparison.csv"), index=False)
    print(S.round(4).to_string(index=False), flush=True)
    open(os.path.join(a.out, "ALL.DONE"), "w").close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
