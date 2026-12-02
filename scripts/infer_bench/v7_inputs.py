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

WT = "/media/carruthers/mnt2/parascape/wt-e18"
sys.path.insert(0, WT)
sys.path.insert(0, os.path.join(WT, "scripts", "infer_bench"))
import e18_label_transfer as E18  # noqa: E402
import e22_holdout_norm_types as E22  # noqa: E402

PARA_CFG = "all combined | RNA vs control"
CURRENT = "all combined | RNA centred + vs control (current)"
METHODS = {"ParaScape": [(PARA_CFG, "real", 0, "stack_all")],
           "orthology": [(CURRENT, "real", 0, "ortho")],
           "sequence/structure": [("sequence / structure only", "real", 0, "stack_all")],
           "RNA-seq alone": [("RNA-seq only | vs control", "real", 0, "stack_all")],
           "shuffled labels": [(CURRENT, "shuffled labels", 0, "stack_all"), (CURRENT, "shuffled labels", 1, "stack_all")]}
CLASS = {"hyperLOPIT niche": "location", "compartment (papers)": "location",
         "hyperLOPIT niche (copied by orthology)": "location", "complex (CORUM human, copied by orthology)": "complexes",
         "enzymatic function (EC class)": "function", "KEGG pathway (copied by orthology)": "function",
         "host-facing (papers)": "host-facing", "effect on host": "host-facing",
         "interaction module (STRING, measured in Toxoplasma)": "interaction modules",
         "interaction module (STRING, copied by orthology)": "interaction modules", "cell-cycle phase": "cell-cycle phase"}
COARSE = {"nucleus - chromatin": "nucleus", "nucleus - non-chromatin": "nucleus", "nucleolus": "nucleus",
          "cytosol": "cytosol", "60S ribosome": "cytosol", "40S ribosome": "cytosol", "19S proteasome": "cytosol",
          "20S proteasome": "cytosol", "mitochondrion - membranes": "mitochondrion",
          "mitochondrion - soluble": "mitochondrion", "rhoptries": "apical secretory", "micronemes": "apical secretory",
          "dense granules": "apical secretory", "apical": "apical secretory", "IMC": "pellicle / PM / IMC",
          "PM - integral": "pellicle / PM / IMC", "PM - peripheral": "pellicle / PM / IMC",
          "tubulin cytoskeleton": "pellicle / PM / IMC", "ER": "ER", "Golgi": "Golgi / vesicles",
          "endomembrane vesicles": "Golgi / vesicles", "apicoplast": "apicoplast"}


def coarse(v):
    return COARSE.get(re.sub(r"\s+\d+$", "", str(v)), str(v))


def pairs(d, y, key):
    """Pooled (score, truth) over held-out genes x classes of one task."""
    oof, P = d["res"][key]
    yte = y[d["test_idx"]]
    cl = d["classes"]
    if d["kind"] == "binary":
        return P[:, -1], (yte == cl[-1])
    T = np.stack([yte == c for c in cl], axis=1)
    return P.ravel(), T.ravel()


def pr(s, t):
    from sklearn.metrics import average_precision_score, precision_recall_curve
    p, r, _ = precision_recall_curve(t, s)
    grid = np.linspace(0, 1, 201)
    # interpolated precision: the best precision at this recall or higher (standard PR display)
    pi = np.array([p[r >= g].max() if (r >= g).any() else np.nan for g in grid])
    return pi, grid, float(average_precision_score(t, s))


def stage_curves(e22, out):
    D = pickle.load(open(os.path.join(e22, "inputs.pkl"), "rb"))
    pooled = {}
    for m, specs in METHODS.items():
        for cfg, arm, seed, key in specs:
            for lab, (y, kind) in D["labels"].items():
                d = pickle.load(open(E22.tfile(e22, (cfg, lab, arm, seed)), "rb"))
                if key not in d["res"]:
                    continue
                s, t = pairs(d, np.asarray(y, object), key)
                pooled.setdefault((m, "all labels"), []).append((s, t))
                pooled.setdefault((m, CLASS[lab]), []).append((s, t))
                if m == "ParaScape" and lab == "hyperLOPIT niche":
                    P = d["res"][key][1]
                    cl = [coarse(c) for c in d["classes"]]
                    names = sorted(set(cl))
                    Q = np.stack([P[:, [i for i, c in enumerate(cl) if c == n]].sum(axis=1) for n in names], axis=1)
                    pred = np.array(names)[Q.argmax(axis=1)]
                    known = np.array([coarse(v) for v in np.asarray(y, object)[d["test_idx"]]])
                    pd.DataFrame({"gene_id": D["ids"][d["test_idx"]], "known": known, "predicted": pred}).to_csv(
                        os.path.join(out, "compartment_confusion_genes.csv"), index=False)
        print("curves", m, flush=True)
    rows, ap = [], []
    for (m, grp), parts in pooled.items():
        s = np.concatenate([a for a, _b in parts])
        t = np.concatenate([b for _a, b in parts]).astype(bool)
        p, r, a = pr(s, t)
        rows += [{"method": m, "group": grp, "recall": rr, "precision": pp} for rr, pp in zip(r, p)]
        ap.append({"method": m, "group": grp, "average_precision": a, "pairs": int(len(t)), "positives": int(t.sum())})
    pd.DataFrame(rows).to_csv(os.path.join(out, "pr_curves.csv"), index=False)
    pd.DataFrame(ap).to_csv(os.path.join(out, "average_precision.csv"), index=False)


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
