"""Best cluster for chosen label values on the held-out-genes map (figure 2 of the paper, Einar 2026-12-01).

Reproduces the clustering of e22_holdout_norm_types.best_clusters (chosen strategy, the winning RNA-seq
representation, seed 0), checks it against the stored umap.csv partition, and writes:
  cluster_table.csv   every cluster: size, cohesion (mean co-clustering over the consensus runs);
  best_clusters.csv   for each (label, value) in TARGETS, the cluster with the best F1 on development
                      genes (the e22 rule), with development and held-out precision, recall, enrichment,
                      the random-gene references (precision = base rate, recall = cluster size / genes
                      clustered, enrichment 1) and members.

    PARASCAPE_CACHE=... PARASCAPE_DECISIONS=... PARASCAPE_SELECT=... python v6_clusters.py --e22 RUN --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys

import numpy as np
import pandas as pd

WT = "/media/carruthers/mnt2/parascape/wt-e18"
sys.path.insert(0, WT)
sys.path.insert(0, os.path.join(WT, "scripts", "infer_bench"))

TARGETS = [("hyperLOPIT niche (copied by orthology)", "ribosome_RNP"),
           ("complex (CORUM human, copied by orthology)", "PA28-20S proteasome"),
           ("host-facing (papers)", "host-facing"),
           ("hyperLOPIT niche (copied by orthology)", "mitochondrion"),
           ("hyperLOPIT niche", "apicoplast"),
           ("hyperLOPIT niche", "IMC"),
           ("hyperLOPIT niche (copied by orthology)", "pellicle_PM_IMC"),
           ("hyperLOPIT niche", "PM - peripheral 1")]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--e22", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    import cluster_fig_v2 as CF
    import e22_holdout_norm_types as E22
    from parascape import expression_views as EV
    ctx = CF.Ctx(print)
    CA = ctx.CA
    D = pickle.load(open(os.path.join(args.e22, "inputs.pkl"), "rb"))
    best = json.load(open(os.path.join(args.e22, "results.json")))["best_normalisation"]
    rep = {"rna_centred": "b", "rna_contrasts": "c", "rna_median_mad": "m"}
    ev = {nm: EV.as_view(*ctx.reps[rep[nm]], ctx.ids) for nm in E22.RNA[best]}
    w = {k: v for k, v in ctx.weights().items() if not k.startswith("rna_")}
    w.update({nm: 2.0 for nm in ev})
    r = CA.cluster_all(ctx.nodes, weights=w, extras={**ctx.extra, **ev}, exclude=ctx.drop,
                       min_cover=ctx.cfg["min_cover"], labels={}, seed=0, expression=())
    part = r.partition
    U = pd.read_csv(os.path.join(args.e22, "umap.csv"))
    same = (pd.Series(part[r.rows], index=D["ids"][r.rows]).reindex(U["gene_id"]).to_numpy() == U["cluster"].to_numpy())
    print(f"partition matches umap.csv for {same.mean():.4f} of genes", flush=True)
    r.table.to_csv(os.path.join(args.out, "cluster_table.csv"), index=False)
    coh = r.table.set_index("cluster")["cohesion"]
    hyp = pd.Series(D["product"]).astype(str).str.contains("hypothetical", case=False).to_numpy()
    fin, dev = D["fin"], ~D["fin"]
    clustered = part >= 0
    rows, mem = [], []
    for lab, v in TARGETS:
        y, kind = D["labels"][lab]
        y = np.asarray(y, object)
        ok = pd.notna(y)

        def stats(sel, inK):
            lk = sel & inK & ok
            hit = int((lk & (y == v)).sum())
            allv = int((sel & (y == v)).sum())
            prec = hit / lk.sum() if lk.sum() else np.nan
            rec = hit / allv if allv else np.nan
            base = (sel & ok & (y == v)).sum() / max((sel & ok).sum(), 1)
            f1 = 2 * prec * rec / (prec + rec) if np.isfinite(prec) and np.isfinite(rec) and prec + rec else 0.0
            return {"labelled_members": int(lk.sum()), "carrying": hit, "value_genes": allv, "precision": prec,
                    "recall": rec, "f1": f1, "enrichment": prec / base if base and np.isfinite(prec) else np.nan,
                    "base_rate": base}
        bestk, bests = None, None
        for k in np.unique(part[clustered]):
            inK = part == k
            if inK.sum() < 5:
                continue
            s = stats(dev, inK)
            if bests is None or s["f1"] > bests["f1"]:
                bestk, bests = int(k), s
        inK = part == bestk
        h = stats(fin, inK)
        row = {"label": lab, "value": v, "cluster": bestk, "size": int(inK.sum()), "cohesion": float(coh.get(bestk, np.nan)),
               "uncharacterised_members": int((inK & hyp).sum()),
               "random_recall": float(inK.sum() / clustered.sum()),
               **{f"dev_{a}": b for a, b in bests.items()}, **{f"heldout_{a}": b for a, b in h.items()}}
        rows.append(row)
        for i in np.flatnonzero(inK):
            mem.append({"label": lab, "value": v, "cluster": bestk, "gene_id": D["ids"][i], "product": D["product"][i],
                        "carries": bool(y[i] == v), "labelled": bool(ok[i]), "held_out": bool(fin[i]),
                        "uncharacterised": bool(hyp[i])})
        print(lab, v, bestk, round(bests["f1"], 3), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(args.out, "best_clusters.csv"), index=False)
    pd.DataFrame(mem).to_csv(os.path.join(args.out, "best_cluster_members.csv"), index=False)
    print("done", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
