"""Best COMPACT cluster per label on the held-out-genes map (Einar, 2026-12-01, round 5).

A cluster is compact when it has 15-150 genes, cohesion >= 0.8 (mean co-clustering over the consensus runs)
and a map spread <= 0.20 (80th percentile of the distance of its members to their median position on the
UMAP, as a share of the map width: 80 % of members lie within a fifth of the map). For each label, among compact clusters and the label's values (>= 5 development genes;
binary labels: the positive class), the (cluster, value) pair with the best F1 on development genes is
chosen (the e22 rule), and scored on held-out genes. Labels without a compact cluster that carries any
development gene of the label are reported as such.

    python v8_select.py --e22 RUN --cohesion CLUSTER_TABLE --out DIR
"""
from __future__ import annotations

import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

SIZE = (15, 150)
COHESION = 0.8
SPREAD = 0.20
MIN_DEV_CARRIERS = 3


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--e22", required=True)
    ap.add_argument("--cohesion", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    D = pickle.load(open(os.path.join(args.e22, "inputs.pkl"), "rb"))
    U = pd.read_csv(os.path.join(args.e22, "umap.csv"))
    coh = pd.read_csv(args.cohesion).set_index("cluster")["cohesion"]
    ids = D["ids"]
    pos = {g: i for i, g in enumerate(ids)}
    part = np.full(len(ids), -1)
    xy = np.full((len(ids), 2), np.nan)
    for g, c, x, y in zip(U.gene_id, U.cluster, U.x, U.y):
        part[pos[g]] = c
        xy[pos[g]] = (x, y)
    span = np.nanpercentile(xy[:, 0], 99) - np.nanpercentile(xy[:, 0], 1)
    comp = []
    for k in np.unique(part[part >= 0]):
        m = part == k
        P = xy[m]
        spread = float(np.percentile(np.linalg.norm(P - np.median(P, axis=0), axis=1), 80) / span)
        comp.append({"cluster": int(k), "size": int(m.sum()), "cohesion": float(coh.get(k, np.nan)), "spread": spread})
    C = pd.DataFrame(comp)
    C["compact"] = C["size"].between(*SIZE) & (C["cohesion"] >= COHESION) & (C["spread"] <= SPREAD)
    C.to_csv(os.path.join(args.out, "cluster_compactness.csv"), index=False)
    compact = set(C.loc[C["compact"], "cluster"])
    hyp = pd.Series(D["product"]).astype(str).str.contains("hypothetical", case=False).to_numpy()
    fin, dev = D["fin"], ~D["fin"]
    rows, mem = [], []
    for lab, (y, kind) in D["labels"].items():
        y = np.asarray(y, object)
        ok = pd.notna(y)
        vc = pd.Series(y[dev & ok]).value_counts()
        values = [vc.index[-1]] if kind == "binary" else list(vc.index[vc >= 5])

        def stats(sel, inK, v):
            lk = sel & inK & ok
            hit = int((lk & (y == v)).sum())
            allv = int((sel & (y == v)).sum())
            prec = hit / lk.sum() if lk.sum() else np.nan
            rec = hit / allv if allv else np.nan
            base = (sel & ok & (y == v)).sum() / max((sel & ok).sum(), 1)
            f1 = 2 * prec * rec / (prec + rec) if np.isfinite(prec) and np.isfinite(rec) and prec + rec else 0.0
            return {"labelled_members": int(lk.sum()), "carrying": hit, "value_genes": allv, "precision": prec,
                    "recall": rec, "f1": f1, "base_rate": float(base)}
        best = None
        for v in values:
            for k in compact:
                inK = part == k
                s = stats(dev, inK, v)
                if s["carrying"] < MIN_DEV_CARRIERS:
                    continue
                if best is None or s["f1"] > best[2]["f1"]:
                    best = (k, v, s)
        if best is None:
            rows.append({"label": lab, "value": None, "cluster": None})
            continue
        k, v, s = best
        inK = part == k
        h = stats(fin, inK, v)
        cr = C.set_index("cluster").loc[k]
        rows.append({"label": lab, "value": v, "cluster": int(k), "size": int(inK.sum()), "cohesion": float(cr["cohesion"]),
                     "spread": float(cr["spread"]), "uncharacterised_members": int((inK & hyp).sum()),
                     **{f"dev_{a}": b for a, b in s.items()}, **{f"heldout_{a}": b for a, b in h.items()}})
        for i in np.flatnonzero(inK):
            mem.append({"label": lab, "value": v, "cluster": int(k), "gene_id": ids[i], "product": D["product"][i],
                        "carries": bool(y[i] == v), "labelled": bool(ok[i]), "held_out": bool(fin[i]),
                        "uncharacterised": bool(hyp[i])})
    pd.DataFrame(rows).to_csv(os.path.join(args.out, "best_compact_clusters.csv"), index=False)
    pd.DataFrame(mem).to_csv(os.path.join(args.out, "best_compact_members.csv"), index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
