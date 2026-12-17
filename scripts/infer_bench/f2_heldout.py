"""Figure 2: the held-out label benchmark with its significance test.

The claim of figure 2 is that one part of the corpus predicts another: a label type is hidden for the
held-out gene families and read back from everything else. This script scores that one configuration
(`label_benchmark.CURRENT`) for every label type and, beside it, the same procedure on shuffled labels
(Einar 2026-11-25 and 2026-12-17: the shuffled run is the SIGNIFICANCE TEST, never a drawn condition).

    python scripts/infer_bench/f2_heldout.py --out DIR --inputs-from DIR [--shuffles 20] [--jobs 4]

Writes per_task.csv (one row per arm and seed), per_fold.csv (the five family folds of the held-out
genes, the dispersion the figure draws) and significance.csv (empirical p, Benjamini-Hochberg q).
"""
import argparse
import os
import pickle
import shutil
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))


def bh(p):
    """Benjamini-Hochberg q values for a vector of p values."""
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.empty_like(p)
    m = len(p)
    run = 1.0
    for rank, i in enumerate(o[::-1]):
        run = min(run, p[i] * m / (m - rank))
        q[i] = run
    return q


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs-from", help="a run whose inputs.pkl to reuse")
    ap.add_argument("--shuffles", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--rna", default=None)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    def log(m):
        print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)

    from parascape import infer_benchmark as IB
    from parascape import label_benchmark as LB
    if a.rna:
        if a.rna not in LB.RNA:
            raise SystemExit(f"unknown RNA arm {a.rna}; known: {sorted(LB.RNA)}")
        LB.CURRENT_RNA = a.rna

    inp = os.path.join(a.out, "inputs.pkl")
    if not os.path.exists(inp):
        src = a.inputs_from and os.path.join(a.inputs_from, "inputs.pkl")
        if not (src and os.path.exists(src)):
            raise SystemExit("no inputs.pkl: pass --inputs-from a finished run")
        log(f"reusing {src}")
        shutil.copyfile(src, inp + ".tmp")
        os.replace(inp + ".tmp", inp)
    D = pickle.load(open(inp, "rb"))
    labels = list(D["labels"])
    tasks = [(LB.CURRENT, lab, "real", 0) for lab in labels]
    tasks += [(LB.CURRENT, lab, "shuffled labels", s) for lab in labels for s in range(a.shuffles)]
    log(f"{len(labels)} labels, {a.shuffles} shuffles each, {len(tasks)} tasks")
    LB.run_tasks(a.out, a.jobs, log, tasks)

    folds = IB.family_folds(D["fam"], 5, 0)
    rows, fold_rows = [], []
    for t in tasks:
        p = LB.task_file(a.out, t)
        if not os.path.exists(p):
            log(f"missing {t}")
            continue
        d = pickle.load(open(p, "rb"))
        _, lab, arm, seed = t
        y = np.asarray(D["labels"][lab][0], object)
        s = LB.score_split(d, y)["stack_all"]
        rows.append({"label": lab, "kind": d["kind"], "arm": arm, "seed": seed, "f1": s["f1"],
                     "precision": s["precision"], "recall": s["recall"], "test_genes": len(d["test_idx"])})
        if arm != "real" or "pred" not in s:
            continue
        te = d["test_idx"]
        for f in np.unique(folds[te]):
            m = folds[te] == f
            if m.sum() < 5:
                continue
            pr, rc, f1 = LB.prf(s["pred"][m], s["truth"][m], d["classes"], d["kind"])
            fold_rows.append({"label": lab, "fold": int(f), "genes": int(m.sum()),
                              "f1": f1, "precision": pr, "recall": rc})
    T = pd.DataFrame(rows)
    T.round(4).to_csv(os.path.join(a.out, "per_task.csv"), index=False)
    F = pd.DataFrame(fold_rows)
    F.round(4).to_csv(os.path.join(a.out, "per_fold.csv"), index=False)

    sig = []
    for lab, g in T.groupby("label"):
        real = g.loc[g["arm"] == "real", "f1"].mean()
        sh = g.loc[g["arm"] != "real", "f1"].values
        pv = (1 + int((sh >= real).sum())) / (1 + len(sh))
        sig.append({"label": lab, "kind": g["kind"].iloc[0], "f1": real, "shuffles": len(sh),
                    "shuffled_mean": float(sh.mean()) if len(sh) else np.nan,
                    "shuffled_max": float(sh.max()) if len(sh) else np.nan, "p": pv})
    S = pd.DataFrame(sig)
    S["q"] = bh(S["p"].values)
    S.round(4).to_csv(os.path.join(a.out, "significance.csv"), index=False)
    print(S.round(4).to_string(index=False), flush=True)
    open(os.path.join(a.out, "ALL.DONE"), "w").close()
    log("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
