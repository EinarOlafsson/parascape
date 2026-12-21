"""Synthetic titration: plant signal at known strengths and score it with F1.

Einar, 2026-12-22: establish first on synthetic data that signal can be picked up, as a titration,
and then do the same with the positive and negative controls defined on the real corpus.

Genes are built with nine planted modules whose members share a factor; the rest are noise. A
within-module pair is a true positive by construction. The planted negatives are pairs that sit at
opposite extremes of several made-up label axes, built the way the real negative set is built.

Both are scored with F1 over pairs, which is the score the analysis uses. For the positives F1
must rise with the planted strength. For the negatives it must not: those pairs are not supposed
to be retrieved, so their F1 is the false-discovery side of the same measure, on the same axis.

The clustering resolution is chosen once for this gene count and held fixed across the titration,
so the only thing changing is the planted signal.
"""
from __future__ import annotations
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_baseline_control as RB
import test_control_readout as T

STRENGTHS = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 0.9]
SEEDS = [11, 23, 37, 51, 67]
OUT = "/media/carruthers/mnt2/parascape/controls/synthetic_titration.csv"


def f1_of(part, pos, fold_ids, folds=5):
    """Recall, precision and F1 over pairs, per fold, for one pair set."""
    rows = []
    for k in range(folds):
        idx = np.where(fold_ids == k)[0]
        got = RB.score(part, idx, pos, {})
        if got is None or not np.isfinite(got["sensitivity"]):
            continue
        rec = got["sensitivity"] * got["baseline"]
        prec = 100.0 * got["sensitivity"] * got["known"] / got["pairs"]
        rows.append(dict(fold=k, recall=rec, precision=prec,
                         F1=(2 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0))
    return rows


def main() -> int:
    from parascape import cluster_all as CA
    fold_ids = np.arange(T.N_GENES) % 5

    X9, m9, _ = T.synthetic(0.9, seed=SEEDS[0])
    res = T.pick_resolution(X9)
    print("resolution held at %.3f for every point of the titration" % res, flush=True)

    rows = []
    for s in STRENGTHS:
        for seed in SEEDS:
            X, mem, pos = T.synthetic(s, seed=seed)
            neg = T.planted_negatives(mem, seed=seed)
            part = np.asarray(CA.consensus_partition(X, resolution=res, seed=0)[0])
            for tag, pairs in (("positives", pos), ("negatives", neg[3])):
                for r in f1_of(part, pairs, fold_ids):
                    rows.append(dict(strength=s, seed=seed, pairs=tag,
                                     clusters=len(np.unique(part)), **r))
        d = pd.DataFrame(rows)
        d = d[d["strength"] == s]
        print("strength %.2f  positives F1 %5.2f   negatives F1 %5.2f"
              % (s, d.loc[d["pairs"] == "positives", "F1"].mean(),
                 d.loc[d["pairs"] == "negatives", "F1"].mean()), flush=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print("done -> %s" % OUT, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
