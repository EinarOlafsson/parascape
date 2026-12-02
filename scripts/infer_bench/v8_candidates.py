"""Candidate genes for the compact clusters (Einar, 2026-12-01, round 5): ParaScape label-model probability and
the support of each data type, for every member of the chosen clusters.

The label model (all data combined, RNA-seq vs control; stack_all) is trained on ALL labelled genes of the
label; labelled genes get family-fold out-of-fold predictions, the rest the full fit. Each data type's
support is the probability its own kNN learner (one input of the stack) gives to the cluster's value; views
are grouped into data types and the best view of each type is kept.

    PARASCAPE_CACHE=... python v8_candidates.py --e22 RUN --members best_value_members.csv --out DIR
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
import e22_holdout_norm_types as E22  # noqa: E402

PARA_CFG = "all combined | RNA vs control"
TYPE = {"transcript": "RNA-seq", "rna_contrasts": "RNA-seq", "rna_centred": "RNA-seq", "rna_median_mad": "RNA-seq",
        "translation": "ribosome profiling", "protein_abundance": "MS abundance", "modification": "PTM",
        "interaction": "IP-MS/proximity", "chromatin": "chromatin", "fitness": "CRISPR fitness",
        "phenotype": "CRISPR fitness", "conservation": "conservation"}


def data_type(view):
    return TYPE.get(view, "sequence/structure")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--e22", required=True)
    ap.add_argument("--members", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    import threadpoolctl
    import e0_harness as H
    threadpoolctl.threadpool_limits(4)
    D = pickle.load(open(os.path.join(args.e22, "inputs.pkl"), "rb"))
    F = E22.make_F(D, E22.configs(D)[PARA_CFG])
    folds = H.family_folds(D["fam"], 5, 0)
    M = pd.read_csv(args.members)
    pos = {g: i for i, g in enumerate(D["ids"])}
    rows = []
    for lab, g in M.groupby("label"):
        y, kind = D["labels"][lab]
        y = np.asarray(y, object)
        train = pd.notna(y)
        res, classes = E18.run_split(F, lab, y, train, ~train, folds, "real", per_view_gbm=False)
        tri, tei = np.flatnonzero(train), np.flatnonzero(~train)

        def full(key):
            oof, Pte = res[key]
            P = np.full((len(y), len(classes)), np.nan)
            P[tri], P[tei] = oof, Pte
            return P
        Ps = full("stack_all")
        views = {k[4:]: full(k) for k in res if k.startswith("knn:")}
        for _i, r in g.iterrows():
            i = pos[r["gene_id"]]
            j = classes.index(r["value"])
            sup = {}
            for v, P in views.items():
                t = data_type(v)
                if np.isfinite(P[i, j]):
                    sup[t] = max(sup.get(t, 0.0), float(P[i, j]))
            top = sorted(sup.items(), key=lambda kv: -kv[1])
            rows.append({**r.to_dict(), "probability": float(Ps[i, j]), "top_class": classes[int(np.nanargmax(Ps[i]))],
                         "support_1": top[0][0] if top else "", "support_1_p": top[0][1] if top else np.nan,
                         "support_2": top[1][0] if len(top) > 1 else "", "support_2_p": top[1][1] if len(top) > 1 else np.nan})
        print("done", lab, len(g), flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(args.out, "candidates_all_members.csv"), index=False)
    print("done", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
