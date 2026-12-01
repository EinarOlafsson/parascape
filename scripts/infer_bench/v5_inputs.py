"""Inputs for the label-transfer paper figures that the benchmark runs did not store (Einar, 2026-12-01).

1. curves: precision against the share of held-out genes labelled, per label and method, from the stored
   held-out-family task files of the label-transfer benchmark (same decision rule as its scoring: binary
   labels call the minority class, categorical labels use the argmax or prior rule chosen on training
   out-of-fold predictions). Genes are ranked by the confidence of their call; x = top q of held-out genes.
2. predictions: the stacked model (stack_all, no orthology input) trained on ALL labelled genes of
   hyperLOPIT niche, KEGG pathway and CORUM complex; every gene gets a class probability (training genes
   from family-fold out-of-fold predictions, the rest from the full fit), with an isotonic calibration of
   P(correct) fitted on the out-of-fold calls.

    python v5_inputs.py --e18 E18_RUN_DIR --out DIR [--stages curves,predictions]
"""
from __future__ import annotations

import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

WT = "/media/carruthers/mnt2/parascape/wt-e18"
sys.path.insert(0, WT)
sys.path.insert(0, os.path.join(WT, "scripts", "infer_bench"))
import e18_label_transfer as E18  # noqa: E402

METHODS = ["stack_all", "ortho", "esm_1nn", "gbm:rna_centred"]
GRID = np.arange(5, 101, 5)


def curve(oof, Pte, ytr, yte, classes, kind):
    ok = ~np.isnan(oof).any(axis=1) & pd.notna(ytr)
    if kind == "binary":
        pos = classes[-1]
        conf = Pte[:, -1]
        correct = yte == pos
    else:
        prior = np.array([(ytr == c).mean() for c in classes])
        fa = E18.prf(E18.decide(oof[ok], classes, kind, "argmax")[0], ytr[ok], classes, kind)[2]
        fp = E18.prf(E18.decide(oof[ok], classes, kind, "prior", prior=prior)[0], ytr[ok], classes, kind)[2]
        rule = "prior" if fp > fa else "argmax"
        pred, conf = E18.decide(Pte, classes, kind, rule, prior=prior)
        correct = np.array(classes, object)[pred] == yte
    order = np.argsort(-conf, kind="stable")
    return [float(correct[order[:max(1, int(round(q / 100 * len(conf))))]].mean()) for q in GRID]


def stage_curves(e18, out):
    F = pickle.load(open(os.path.join(e18, "features.pkl"), "rb"))
    rows = []
    for name, (y0, kind) in F["labels"].items():
        for arm, seeds in (("real", [0]), ("shuffled labels", [0, 1, 2])):
            for seed in seeds:
                p = E18.task_file(e18, ("label", name, arm, seed))
                if not os.path.exists(p):
                    continue
                d = pickle.load(open(p, "rb"))
                y = np.asarray(y0, object).copy()
                if arm == "shuffled labels":
                    trm = np.zeros(len(y), bool)
                    trm[d["train_idx"]] = True
                    m = trm & pd.notna(y)
                    y[m] = np.random.default_rng(4242 + seed).permutation(y[m])
                ytr, yte = y[d["train_idx"]], np.asarray(y0, object)[d["test_idx"]]
                for meth in METHODS:
                    if meth not in d["res"] or (arm != "real" and meth != "stack_all"):
                        continue
                    oof, Pte = d["res"][meth]
                    for q, v in zip(GRID, curve(oof, Pte, ytr, yte, d["classes"], d["kind"])):
                        rows.append({"label": name, "arm": arm, "seed": seed, "method": meth, "labelled_pct": int(q),
                                     "precision": v, "test_genes": len(yte)})
        print("curves", name, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "precision_coverage.csv"), index=False)


def stage_predictions(e18, out):
    import threadpoolctl
    from sklearn.isotonic import IsotonicRegression
    threadpoolctl.threadpool_limits(4)
    F = E18.load_features(e18)
    folds = __import__("e0_harness").family_folds(F["fam"], 5, 0)
    rows = []
    for name in ("hyperLOPIT niche", "KEGG pathway (copied by orthology)", "complex (CORUM human, copied by orthology)"):
        y, kind = F["labels"][name]
        y = np.asarray(y, object)
        train = pd.notna(y).to_numpy() if hasattr(pd.notna(y), "to_numpy") else pd.notna(y)
        test = ~train
        res, classes = E18.run_split(F, name, y, train, test, folds, "real", per_view_gbm=False)
        oof, Pte = res["stack_all"]
        tri, tei = np.flatnonzero(train), np.flatnonzero(test)
        P = np.full((len(y), len(classes)), np.nan)
        P[tri], P[tei] = oof, Pte
        ok = ~np.isnan(oof).any(axis=1)
        top = np.nanargmax(np.nan_to_num(P, nan=-1), axis=1)
        conf = np.nanmax(P, axis=1)
        cl = np.array(classes, object)
        iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(
            conf[tri][ok], (cl[top[tri][ok]] == y[tri][ok]).astype(float))
        cal = np.where(np.isfinite(conf), iso.predict(np.nan_to_num(conf)), np.nan)
        for i, g in enumerate(F["ids"]):
            rows.append({"gene_id": g, "label": name, "known": y[i] if pd.notna(y[i]) else "", "training": bool(train[i]),
                         "top": cl[top[i]] if np.isfinite(conf[i]) else "", "confidence": conf[i], "calibrated": cal[i],
                         **({"p_" + c: P[i, j] for j, c in enumerate(classes)} if name == "hyperLOPIT niche" else {})})
        print("predictions", name, flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(out, "predictions_all_genes.csv"), index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--e18", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="curves,predictions")
    args = ap.parse_args(argv)
    stages = [s for s in args.stages.split(",") if s]
    bad = set(stages) - {"curves", "predictions"}
    if bad:
        raise SystemExit(f"unknown stages: {bad}")
    os.makedirs(args.out, exist_ok=True)
    for s in stages:
        globals()[f"stage_{s}"](args.e18, args.out)
    print("done", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
