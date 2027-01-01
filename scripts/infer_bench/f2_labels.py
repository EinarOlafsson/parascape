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
MIN_PER_FOLD = 4           # positives a class needs INSIDE a fold to be scored there
MIN_CLASSES = 2


#: Einar 2026-12-20: the learner and the cluster count are panels of figure 2, so they have to be
#: measurable the same way every other level is, on the same folds and the same labels.
LEARNERS = ("centroid", "knn", "logistic", "forest", "boosting")


class _NearestCentroid:
    """The class whose mean a gene is closest to. sklearn NearestCentroid gives no probabilities
    and average precision needs an ORDER, so the softmax of the negative distance stands in for
    one. It is a monotone function of the distance, so it changes no ranking."""

    def fit(self, X, y):
        self.classes_ = np.unique(y)
        self.C_ = np.vstack([np.asarray(X)[y == c].mean(axis=0) for c in self.classes_])
        return self

    def predict_proba(self, X):
        d = ((np.asarray(X)[:, None, :] - self.C_[None, :, :]) ** 2).sum(axis=2) ** 0.5
        z = -d / (np.median(d) + 1e-9)
        z -= z.max(axis=1, keepdims=True)
        e = np.exp(z)
        return e / e.sum(axis=1, keepdims=True)


def _model(kind):
    """One classifier, named the way the figure names it."""
    if kind == "logistic":
        from sklearn.linear_model import LogisticRegression
        return LogisticRegression(max_iter=2000, C=1.0)
    if kind == "knn":
        from sklearn.neighbors import KNeighborsClassifier
        return KNeighborsClassifier(n_neighbors=15, weights="distance")
    if kind == "centroid":
        return _NearestCentroid()
    if kind == "forest":
        from sklearn.ensemble import RandomForestClassifier
        return RandomForestClassifier(n_estimators=300, n_jobs=1, random_state=0)
    if kind == "boosting":
        from sklearn.ensemble import HistGradientBoostingClassifier
        return HistGradientBoostingClassifier(max_iter=200, random_state=0)
    if str(kind).startswith("clusters:"):
        return kind
    raise SystemExit("unknown learner %r; choose one of %s or clusters:<k>"
                     % (kind, ", ".join(LEARNERS)))


def _cluster_proba(X_train, y_train, X_test, classes, k, seed):
    """Predict a gene label from the genes that share its cluster.

    The clustering is unsupervised and fitted on the TRAINING genes only, so a test gene is placed
    in a cluster without its label ever being seen. The probability of a class is the share of the
    training genes of that cluster carrying it, with the overall share as the fallback for a
    cluster that holds no training gene."""
    from sklearn.cluster import KMeans
    km = KMeans(n_clusters=int(k), n_init=4, random_state=seed).fit(X_train)
    lab = km.labels_
    base = {c: float((y_train == c).mean()) for c in classes}
    share = {}
    for cl in range(int(k)):
        m = lab == cl
        share[cl] = {c: (float((y_train[m] == c).mean()) if m.any() else base[c]) for c in classes}
    hit = km.predict(X_test)
    return np.array([[share[int(h)][c] for c in classes] for h in hit])


def out_of_fold(E, y, fam, folds, seed, learner="logistic"):
    """Held-out class probabilities for one label: every gene scored by a model that never saw it.

    Returns a dict with the kept genes (`keep`, a mask over the rows of `E`), their true class
    (`yk`), their fold, the classes scored, and `proba`, one out-of-fold probability per class per
    gene. Both readouts are built from this one fit: `fold_scores` (the AUPRC of each held-out
    fold) and `gene_scores` (one number per gene, which is the unit that makes small differences
    measurable -- instruction 144, 2026-12-31).
    """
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
        if str(learner).startswith("clusters:"):
            try:
                p = _cluster_proba(sc.transform(X[~test]), yk[~test], sc.transform(X[test]),
                                   classes, learner.split(":", 1)[1], seed)
            except Exception:
                continue
            for i, c in enumerate(classes):
                proba[c][test] = p[:, i]
            continue
        model = _model(learner)
        try:
            model.fit(sc.transform(X[~test]), yk[~test])
        except Exception:
            continue
        p = model.predict_proba(sc.transform(X[test]))
        for i, c in enumerate(model.classes_):
            if c in proba:
                proba[c][test] = p[:, i]
    return dict(proba=proba, yk=yk, keep=keep, fold=fold, classes=classes)


def fold_scores(r, folds):
    """Weighted mean average precision over the classes of one label, per held-out fold.

    One value per HELD-OUT FOLD. Until 2026-12-21 this pooled the out-of-fold predictions of
    every fold into a single number and the caller repeated the whole cross-validation five
    times, so the five values behind a bar were five repeats of one estimate: the spread showed
    how stable the random split was, not how much the estimate itself varies. Einar read the
    panels as "all basically the same" on error bars that could not have shown a difference.
    """
    from sklearn.metrics import average_precision_score
    proba, yk, classes, fold = r["proba"], r["yk"], r["classes"], r["fold"]

    def score(mask):
        out, chance, weight = [], [], []
        for c in classes:
            p = proba[c]
            ok = np.isfinite(p) & mask
            truth = (yk == c)[ok]
            if truth.sum() < MIN_PER_FOLD or truth.all():
                continue
            out.append(average_precision_score(truth, p[ok]))
            chance.append(truth.mean())
            weight.append(truth.sum())
        if not out:
            return None
        w = np.asarray(weight, float)
        return (float(np.average(out, weights=w)), float(np.average(chance, weights=w)),
                int(w.sum()), len(out))

    got = [score(fold == f) for f in range(folds)]
    return [g for g in got if g is not None] or None


def gene_scores(r, ids, fam):
    """One number per gene: how well the held-out model ranked the class the gene really has.

    `p_true` is the probability the model gave that class, and `rank_true` its position among the
    classes, 1 being the class the model thought most likely. The reciprocal of the rank is the
    paired quantity to compare arms on: it does not move when two arms are calibrated differently,
    and it gives one value per gene instead of one per label type, which is the whole point --
    five label types cannot resolve a difference under about four points (instruction 144).
    """
    proba, yk, keep, fold, classes = (r["proba"], r["yk"], r["keep"], r["fold"], r["classes"])
    P = np.column_stack([proba[c] for c in classes])
    idx = {c: i for i, c in enumerate(classes)}
    gid = np.asarray(ids)[keep]
    gfam = np.asarray(fam)[keep]
    rows = []
    for i in range(len(yk)):
        j = idx[yk[i]]
        p = P[i]
        if not np.isfinite(p).all():
            continue
        rows.append(dict(gene=str(gid[i]), family=str(gfam[i]), fold=int(fold[i]),
                         true_class=str(yk[i]), p_true=float(p[j]),
                         rank_true=int(1 + (p > p[j]).sum()), classes=len(classes)))
    return rows


def one_label(E, y, fam, folds, seed, learner="logistic"):
    """Weighted mean average precision over the classes of one label, per held-out fold."""
    r = out_of_fold(E, y, fam, folds, seed, learner=learner)
    return None if r is None else fold_scores(r, folds)


def spiked_label(y, frac, seed=0):
    """The label itself as one-hot axes, mixed with noise: the ceiling arm of panel B.

    The shuffled arm says what the metric reads when nothing about the gene survives; this says
    what it reads when the answer is handed over. Every other arm is read between the two, which
    is what makes the dynamic range of a metric visible rather than assumed (Einar 2026-12-21).
    A gene with no label gets noise, so the spike never invents a class."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y, object)
    classes = [c for c in pd.unique(y) if c is not None and c == c]
    Z = np.zeros((len(y), max(1, len(classes))), float)
    for j, c in enumerate(classes):
        Z[:, j] = (y == c).astype(float)
    Z = (Z - Z.mean(0)) / np.where(Z.std(0) > 0, Z.std(0), 1.0)
    f = float(np.clip(frac, 0.0, 1.0))
    return np.sqrt(f) * Z + np.sqrt(1.0 - f) * rng.standard_normal(Z.shape)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", default="baseline")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--settings", nargs="*", default=[""])
    ap.add_argument("--tag", default="labels")
    ap.add_argument("--labels", nargs="*", default=MEASURED_LABELS)
    ap.add_argument("--spike", type=float, default=None,
                    help="POSITIVE CONTROL: put the label itself back into the embedding as "
                         "one-hot axes, mixed with noise. 1.0 is pure leakage and marks the "
                         "ceiling of the metric on this data (Einar 2026-12-21).")
    ap.add_argument("--per-gene", action="store_true",
                    help="also write one row per gene per fold (gene, family, true class, the "
                         "probability given to it and its rank), so arms can be compared paired "
                         "over genes instead of over five label types (instruction 144).")
    ap.add_argument("--learner", default="logistic",
                    help="centroid, knn, logistic, forest, boosting, or clusters:<k>")
    a = ap.parse_args()
    import f2_pairs as P
    from parascape import label_benchmark as LB
    P.BATTERY_DIR = a.out
    D = pickle.load(open(os.path.join(a.out, "settings", a.inputs, "inputs.pkl"), "rb"))
    rows, gene_rows = [], []
    for cfg in a.settings:
        name = (f"{a.inputs}: " if a.inputs != "baseline" else "") + (cfg or "current")
        E, _n = P.embedding(D, cfg or LB.CURRENT)
        for lab in a.labels:
            if lab not in D["labels"]:
                print(f"   (no label {lab!r} in this corpus)", flush=True)
                continue
            y = D["labels"][lab][0]
            Ek = E if a.spike is None else np.hstack([E, spiked_label(y, a.spike)])
            # one value per fold: the fold is held out, so each is an independent estimate
            # one cross-validation, five values: one per held-out fold
            r = out_of_fold(Ek, y, D["fam"], a.folds, a.seed, learner=a.learner)
            got = None if r is None else fold_scores(r, a.folds)
            if a.per_gene and r is not None:
                for g in gene_scores(r, D["ids"], D["fam"]):
                    g.update(setting=name, label=lab)
                    gene_rows.append(g)
            for f, one in enumerate(got or []):
                auprc, chance, n, k = one
                rows.append(dict(setting=name, label=lab, fold=f, auprc=auprc, chance=chance,
                                 genes=n, classes=k, lift=auprc / max(chance, 1e-9)))
            if rows and rows[-1]["setting"] == name:
                last = [r for r in rows if r["setting"] == name and r["label"] == lab]
                print(f"{name[:46]:46s} {lab[:34]:34s} AUPRC {np.mean([r['auprc'] for r in last]):.3f} "
                      f"(chance {last[0]['chance']:.3f}, {last[0]['genes']} genes)", flush=True)
    out = os.path.join(a.out, f"labels_{a.tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print("->", out)
    if a.per_gene:
        gout = os.path.join(a.out, f"genes_{a.tag}.csv")
        pd.DataFrame(gene_rows).to_csv(gout, index=False)
        print("->", gout)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
