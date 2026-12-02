"""Inputs for the v7 paper figures (Einar, 2026-12-01), from the held-out-genes benchmark run.

curves      precision-recall curves on held-out genes from the stored task predictions, micro-averaged
            over (gene, class) pairs pooled across labels (categorical labels: one-vs-rest for every
            class; binary labels: the positive class), for all labels and per label class, per method;
            average precision per curve; the compartment confusion matrix (hyperLOPIT niche mapped to
            coarse compartments, ParaScape, held-out genes).
predict     ParaScape (all data combined, RNA-seq vs control) trained on ALL labelled genes of each label;
            unlabelled genes from the full fit, labelled genes from family-fold out-of-fold predictions;
            the probability of the best cluster's label value for every member of that cluster.

    PARASCAPE_CACHE=... python v7_inputs.py --e22 RUN --out DIR [--stages curves,predict]
"""
from __future__ import annotations

import argparse
import os
import pickle
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))     # this checkout, never another worktree
sys.path.insert(0, HERE)
import e18_label_transfer as E18  # noqa: E402
import e22_holdout_norm_types as E22  # noqa: E402

# One implementation (Einar 2026-12-01): curves, average precision and the confusion table come from
# parascape.label_benchmark.precision_recall.
from parascape import label_benchmark as LB  # noqa: E402
from parascape.label_benchmark import CURRENT, PARA_CFG  # noqa: E402,F401
from parascape.label_benchmark import CURVE_METHODS as METHODS  # noqa: E402,F401
from parascape.label_benchmark import LABEL_CLASS as CLASS  # noqa: E402,F401


def stage_curves(e22, out):
    LB.precision_recall(e22, out)


def stage_predict(e22, out):
    import threadpoolctl
    import e0_harness as H
    threadpoolctl.threadpool_limits(4)
    D = pickle.load(open(os.path.join(e22, "inputs.pkl"), "rb"))
    F = E22.make_F(D, E22.configs(D)[PARA_CFG])
    folds = H.family_folds(D["fam"], 5, 0)
    best = pd.read_csv(os.path.join(e22, "best_cluster_per_label.csv"))
    U = pd.read_csv(os.path.join(e22, "umap.csv")).set_index("gene_id")["cluster"]
    hyp = pd.Series(D["product"]).astype(str).str.contains("hypothetical", case=False).to_numpy()
    rows = []
    need = ("host-facing (papers)", "hyperLOPIT niche", "hyperLOPIT niche (copied by orthology)",
            "complex (CORUM human, copied by orthology)")
    for _i, b in best.drop_duplicates("label").iterrows():
        lab, v, k = b["label"], b["value"], int(b["cluster"])
        npz = os.path.join(out, "probabilities_" + "".join(ch if ch.isalnum() else "_" for ch in lab) + ".npz")
        if lab not in need or os.path.exists(npz):
            continue
        y, kind = D["labels"][lab]
        y = np.asarray(y, object)
        train = pd.notna(y)
        res, classes = E18.run_split(F, lab, y, train, ~train, folds, "real", per_view_gbm=False)
        oof, Pte = res["stack_all"]
        P = np.full((len(y), len(classes)), np.nan)
        P[np.flatnonzero(train)], P[np.flatnonzero(~train)] = oof, Pte
        j = classes.index(v) if v in classes else (classes.index(str(v)) if str(v) in classes else None)
        if j is None:
            print("value not among classes", lab, v, flush=True)
            continue
        members = [i for i, g in enumerate(D["ids"]) if U.get(g, -9) == k]
        for i in members:
            rows.append({"label": lab, "value": v, "cluster": k, "gene_id": D["ids"][i], "probability": P[i, j],
                         "carries": bool(y[i] == v), "labelled": bool(train[i]), "uncharacterised": bool(hyp[i])})
        np.savez_compressed(os.path.join(out, "probabilities_" + "".join(ch if ch.isalnum() else "_" for ch in lab) + ".npz"),
                            P=P.astype(np.float32), classes=np.array([str(c) for c in classes]), ids=D["ids"],
                            labelled=train)
        print("predict", lab, len(members), flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(out, "cluster_member_probabilities.csv"), index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--e22", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="curves,predict")
    args = ap.parse_args(argv)
    st = [s for s in args.stages.split(",") if s]
    if set(st) - {"curves", "predict"}:
        raise SystemExit(f"unknown stages: {set(st) - {'curves', 'predict'}}")
    os.makedirs(args.out, exist_ok=True)
    for s in st:
        globals()[f"stage_{s}"](args.e22, args.out)
    print("done", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
