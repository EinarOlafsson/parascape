"""How well one setting predicts held-out labels: area under the precision-recall curve.

The pair benchmark (f2_pr_seeds) scores a setting by how often two halves of the studies agree,
which measures stability and not correctness: a setting can agree with itself about the wrong
pairs. This script scores the same settings against labels that were measured, with the labelled
genes of the other classes acting as real negatives, so precision and recall mean what they
normally mean. (Einar 2026-12-20: decide the figure on held-out label prediction.)

Folds are grouped by gene family, so a paralogue never sits on both sides of a split, and five
folds give five values per setting, as the house rule asks.

A categorical label is scored one class against the rest and averaged over the classes present,
weighted by class size; the chance level of that average is reported alongside, because average
precision has no fixed chance level the way AUROC has 0.5.

Only labels that were MEASURED in Toxoplasma are used by default. The sets copied by orthology
are excluded from the selection score: they are predictable from sequence similarity alone, and
the corpus carries sequence and conservation views, so a setting could win by reading the
orthology back out.

    python scripts/infer_bench/f2_labels.py --out DIR [--settings ...] [--folds 5]
"""
import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

#: measured in Toxoplasma, so a win here is not orthology read back out
MEASURED_LABELS = [
    "hyperLOPIT niche",
    "interaction module (STRING, measured in Toxoplasma)",
    "cell-cycle phase",
    "enzymatic function (EC class)",
    "host-facing (papers)",
]
MIN_PER_CLASS = 8          # a class needs enough genes to appear in every fold
MIN_CLASSES = 2


def one_label(E, y, fam, folds, seed):
    """Weighted mean average precision over the classes of one label, and its chance level."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import average_precision_score
    from sklearn.preprocessing import StandardScaler
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from parascape import infer_benchmark as IB

    have = np.array([v is not None and v == v for v in y]) & np.isfinite(E).all(axis=1)
    y = np.asarray(y, object)
    classes = [c for c, n in zip(*np.unique(y[have].astype(str), return_counts=True)) if n >= MIN_PER_CLASS]
    if len(classes) < MIN_CLASSES:
        return None
    keep = have & np.isin(y.astype(str), classes)
    X = np.nan_to_num(E[keep]).astype(np.float64)
    yk = y[keep].astype(str)
    fold = IB.family_folds(np.asarray(fam)[keep], folds, seed)
    proba = {c: np.full(len(yk), np.nan) for c in classes}
    for f in range(folds):
        test = fold == f
        if test.all() or not test.any():
            continue
        sc = StandardScaler().fit(X[~test])
        model = LogisticRegression(max_iter=2000, C=1.0)
        try:
            model.fit(sc.transform(X[~test]), yk[~test])
        except Exception:
            continue
        p = model.predict_proba(sc.transform(X[test]))
        for i, c in enumerate(model.classes_):
            if c in proba:
                proba[c][test] = p[:, i]
    out, chance, weight = [], [], []
    for c in classes:
        p = proba[c]
        ok = np.isfinite(p)
        truth = (yk == c)[ok]
        if truth.sum() < MIN_PER_CLASS or truth.all():
            continue
        out.append(average_precision_score(truth, p[ok]))
        chance.append(truth.mean())
        weight.append(truth.sum())
    if not out:
        return None
    w = np.asarray(weight, float)
    return (float(np.average(out, weights=w)), float(np.average(chance, weights=w)),
            int(w.sum()), len(out))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", default="baseline")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--settings", nargs="*", default=[""])
    ap.add_argument("--tag", default="labels")
    ap.add_argument("--labels", nargs="*", default=MEASURED_LABELS)
    a = ap.parse_args()
    import f2_pairs as P
    from parascape import label_benchmark as LB
    P.BATTERY_DIR = a.out
    D = pickle.load(open(os.path.join(a.out, "settings", a.inputs, "inputs.pkl"), "rb"))
    rows = []
    for cfg in a.settings:
        name = (f"{a.inputs}: " if a.inputs != "baseline" else "") + (cfg or "current")
        E, _n = P.embedding(D, cfg or LB.CURRENT)
        for lab in a.labels:
            if lab not in D["labels"]:
                print(f"   (no label {lab!r} in this corpus)", flush=True)
                continue
            y = D["labels"][lab][0]
            # one value per fold: the fold is held out, so each is an independent estimate
            for f in range(a.folds):
                got = one_label(E, y, D["fam"], a.folds, a.seed * 100 + f)
                if got is None:
                    continue
                auprc, chance, n, k = got
                rows.append(dict(setting=name, label=lab, fold=f, auprc=auprc, chance=chance,
                                 genes=n, classes=k, lift=auprc / max(chance, 1e-9)))
            if rows and rows[-1]["setting"] == name:
                last = [r for r in rows if r["setting"] == name and r["label"] == lab]
                print(f"{name[:46]:46s} {lab[:34]:34s} AUPRC {np.mean([r['auprc'] for r in last]):.3f} "
                      f"(chance {last[0]['chance']:.3f}, {last[0]['genes']} genes)", flush=True)
    out = os.path.join(a.out, f"labels_{a.tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print("->", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
