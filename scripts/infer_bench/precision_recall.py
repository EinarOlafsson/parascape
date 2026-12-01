"""Precision, recall and F1 per label on held-out gene families (figure 1D, Einar 2026-12-01).

Same scoring as E11.recovery_f1 (clusters enriched for a class on training genes, BH q < 0.05, predict that
class for held-out genes in those clusters; macro mean over classes), but keeping precision and recall.
Arms: ParaScape (chosen strategy, 3 seeds), shuffled labels (2 draws per seed, as in f1_validation_data.csv)
and shuffled genes (module assignments permuted, 2 draws per seed).

    PARASCAPE_CACHE=... PARASCAPE_DECISIONS=... PARASCAPE_SELECT=... python precision_recall.py --out DIR
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

WT = "/media/carruthers/mnt2/parascape/wt-ui"
sys.path.insert(0, WT)
sys.path.insert(0, os.path.join(WT, "scripts", "infer_bench"))
import cluster_fig_v2 as CF  # noqa: E402
import e1_information as E1  # noqa: E402


def recovery_pr(c_full, y, kind, train, val):
    """(precision, recall, F1), macro means over classes; identical rules to E11.recovery_f1."""
    tr = train & pd.notna(y) & (c_full >= 0)
    counts = pd.Series(y[tr]).value_counts()
    if len(counts) < 2:
        return np.nan, np.nan, np.nan
    classes = [counts.index[-1]] if kind == "binary" else list(counts.index)
    N = int(tr.sum())
    keys, ps = [], []
    for k in np.unique(c_full[tr]):
        m = tr & (c_full == k)
        n = int(m.sum())
        for cls in classes:
            x = int((y[m] == cls).sum())
            if x:
                keys.append((k, cls))
                ps.append(hypergeom.sf(x - 1, N, int(counts[cls]), n))
    q = E1.bh(np.array(ps)) if ps else np.array([])
    enr: dict = {}
    for (k, cls), qq in zip(keys, q):
        if qq < 0.05:
            enr.setdefault(cls, set()).add(k)
    va = val & pd.notna(y)
    P, R, F = [], [], []
    for cls in classes:
        truth = va & (y == cls)
        pred = va & np.isin(c_full, list(enr.get(cls, set())))
        tp = int((truth & pred).sum())
        p = tp / pred.sum() if pred.sum() else 0.0
        r = tp / truth.sum() if truth.sum() else np.nan
        if not np.isfinite(r):
            continue
        P.append(p)
        R.append(r)
        F.append(2 * p * r / (p + r) if (p + r) else 0.0)
    return (float(np.mean(P)), float(np.mean(R)), float(np.mean(F))) if F else (np.nan,) * 3


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    ctx = CF.Ctx(print)
    rows = []

    def score(arm, seed, part, labels):
        for name, (y, kind) in labels.items():
            p, r, f = recovery_pr(part, y, kind, ctx.dev, ctx.fin)
            rows.append({"arm": arm, "seed": seed, "label": name, "precision": p, "recall": r, "f1": f})
    for seed, part in ctx.final_parts().items():
        score("ParaScape", seed, part, ctx.labels)
        for b in range(2):
            sh = {}
            for i, (name, (y, kind)) in enumerate(ctx.labels.items()):
                yy = y.copy()
                ok = pd.notna(yy)
                yy[ok] = np.random.default_rng(9000 + 31 * b + i + 101 * seed).permutation(yy[ok])
                sh[name] = (yy, kind)
            score("shuffled labels", 10 * seed + b, part, sh)
            score("shuffled genes", 10 * seed + b, CF.permute(part, np.random.default_rng(700 + 10 * seed + b)),
                  ctx.labels)
        print(f"seed {seed} done", flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(args.out, "precision_recall.csv"), index=False)
    T = pd.DataFrame(rows)
    print(T.groupby(["arm", "label"])[["precision", "recall", "f1"]].mean().round(3).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
