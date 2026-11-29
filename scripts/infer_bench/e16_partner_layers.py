"""Infer E16: which evidence predicts binding partners? Edge layers and profile similarity, alone and combined.

Inference goal 2026-11-04 (binding partners). For two kinds of known partner pairs -- STRING pairs measured in
Toxoplasma (experiments or curated database) and StarPath XL-MS crosslinks -- each positive pair gets five
DEGREE-MATCHED decoys (E12 `decoys`: same partner, a gene of the same degree bin, no recorded pair). Features of a
pair: its weight in each graph layer (0 when absent) and the cosine of the two genes' profiles (E10 default
embedding, interaction view left out). Scored:
  - each feature alone (AUROC over all positives and decoys);
  - all layers together, and all layers + profile, with a gradient-boosted classifier, 5-fold cross-validation with
    folds made over gene families (a pair goes to the fold of its first gene's family; pairs whose two genes fall
    in different folds are dropped from testing so no gene family is seen on both sides).
Left out per target: the `xlms` and `unwritten_interaction` layers for crosslinks (built from them), and the
`compartment` layer is kept (it is a label edge, not a partner edge, and is reported as such). Literature layers
(`comention`, `comention_ft`) are reported but flagged: STRING's curated databases come from papers.
Negative control: the same models with labels permuted within each fold's training set.

    python scripts/infer_bench/e16_partner_layers.py OUT_DIR
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score, roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import e0_harness as H  # noqa: E402
import e10_ops_ledger as E10  # noqa: E402
import e12_pair_recovery as E12  # noqa: E402

LITERATURE = ("comention", "comention_ft")
CIRCULAR = {"crosslink (XL-MS, measured)": ("xlms", "unwritten_interaction")}
TARGETS = ("STRING, measured in Toxoplasma", "crosslink (XL-MS, measured)")


def layer_weights(graph, n):
    out = {}
    for name in sorted({k.split("__")[0] for k in graph.files if "__" in k}):
        a, b, w = graph[f"{name}__a"], graph[f"{name}__b"], graph[f"{name}__w"]
        d = {}
        for x, y, v in zip(a, b, w):
            k = (min(int(x), int(y)), max(int(x), int(y)))
            d[k] = max(d.get(k, 0.0), float(v))
        out[name] = d
    return out


def main(argv=None) -> int:
    out = (argv if argv is not None else sys.argv[1:])[0]
    os.makedirs(out, exist_ok=True)
    nodes, views, extra, _ = H.load()
    views = {v: c for v, c in views.items() if v != "interaction"}
    n = len(nodes)
    idx = {g: i for i, g in enumerate(nodes["gene_id"].astype(str))}
    graph = np.load(os.path.join(ROOT, "parascape", "data", "graph.npz"), allow_pickle=False)
    assert list(graph["gene_ids"].astype(str)) == list(nodes["gene_id"].astype(str)), "graph and nodes disagree"
    L = layer_weights(graph, n)
    raw = E10.views_for(nodes, views, extra, "no per-view PCA + whitened")
    E, rows = E10.join(E10.blocks_for(raw, "no per-view PCA + whitened"), "whitened")
    emb = np.zeros((n, E.shape[1])); emb[rows] = E
    sets = E12.pair_sets(idx)
    known = set()
    for P in sets.values():
        known |= set(map(tuple, P))
    degree = np.zeros(n, int)
    for a, b in known:
        degree[a] += 1; degree[b] += 1
    fam = H.families(nodes)
    fold = H.family_folds(fam, 5, 16)
    eligible = np.arange(n)
    results, single = [], []
    for target in TARGETS:
        P = sets[target]
        D = E12.decoys(P, known, degree, eligible, np.random.default_rng(16))
        pairs = np.r_[P, D]
        y = np.r_[np.ones(len(P)), np.zeros(len(D))]
        drop = set(CIRCULAR.get(target, ()))
        names = [k for k in L if k not in drop]
        X = np.zeros((len(pairs), len(names) + 1))
        for j, name in enumerate(names):
            d = L[name]
            X[:, j] = [d.get((min(a, b), max(a, b)), 0.0) for a, b in pairs]
        X[:, -1] = E12.cosine_pairs(emb, pairs)
        cols = names + ["profile cosine"]
        for j, c in enumerate(cols):
            v = X[:, j]
            single.append({"target": target, "feature": c, "pairs_with_edge": int((v != 0).sum()) if c != "profile cosine" else len(v),
                           "auroc": roc_auc_score(y, v), "literature": c in LITERATURE})
        fa, fb = fold[pairs[:, 0]], fold[pairs[:, 1]]
        for model, use in (("all layers", list(range(len(names)))),
                           ("all layers, no literature", [j for j, c in enumerate(names) if c not in LITERATURE]),
                           ("all layers + profile", list(range(len(cols)))),
                           ("all layers + profile, no literature", [j for j, c in enumerate(cols) if c not in LITERATURE])):
            for shuffled in (False, True):
                pred = np.full(len(y), np.nan)
                rng = np.random.default_rng(7)
                for f in range(5):
                    test = (fa == f) & (fb == f)
                    train = (fa != f) & (fb != f)
                    yt = y[train].copy()
                    if shuffled:
                        yt = rng.permutation(yt)
                    clf = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, random_state=0)
                    clf.fit(X[train][:, use], yt)
                    pred[test] = clf.predict_proba(X[test][:, use])[:, 1]
                ok = ~np.isnan(pred)
                results.append({"target": target, "model": model, "shuffled_labels": shuffled,
                                "test_pairs": int(ok.sum()), "test_positives": int(y[ok].sum()),
                                "auroc": roc_auc_score(y[ok], pred[ok]),
                                "auprc": average_precision_score(y[ok], pred[ok]),
                                "auprc_chance": float(y[ok].mean())})
                print(results[-1], flush=True)
    pd.DataFrame(single).to_csv(os.path.join(out, "single_features.csv"), index=False)
    R = pd.DataFrame(results)
    R.to_csv(os.path.join(out, "models.csv"), index=False)
    print(pd.DataFrame(single).sort_values(["target", "auroc"], ascending=[True, False]).round(3).to_string(index=False))
    print(R.round(3).to_string(index=False))
    json.dump({"targets": list(TARGETS), "circular": {k: list(v) for k, v in CIRCULAR.items()}},
              open(os.path.join(out, "design.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
