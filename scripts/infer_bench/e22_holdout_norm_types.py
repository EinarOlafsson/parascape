"""E22 of the Infer benchmark: held-out genes only; median/MAD normalisation; every data type alone;
precision by confidence; the best cluster per label.

Einar 2026-12-01: no time-based holdout any more. One held-out set mixing all years: the untouched
20 % of gene families (E7 final split; whole families, `H.family_folds` inside development for the
out-of-fold predictions) -- "held-out genes". Nothing derived from labels is a feature (lit_*,
claims, label columns, and every column circular for any benchmark label: E15 union).

1. RNA-seq normalisation, compared inside the E18 label-transfer model (stack_all) with everything
   else fixed: b centred within study; c against the matched control; d = b + c (current default);
   m = median/MAD, Brieflow-style per feature column within each study (`expression_views.median_mad`:
   against the median and MAD of the control runs, else of all the study's runs; MAD floor; clip).
   Scored with all data types combined and with RNA-seq alone.
2. Every data type alone, same model: RNA-seq (each representation), ribosome profiling, MS abundance,
   PTM, IP-MS / proximity, crosslinks, chromatin, CRISPR fitness screens (fitness + phenotype views;
   weight 0 in the clustering, included here), conservation, sequence / structure (sequence,
   structure_computed, structure_measured, domain, ESM, secondary structure, 3Di); ParaScape all
   combined (every data type); orthology transfer (orthology-copied annotations, the target left
   out); shuffled labels (training labels permuted, 2 seeds).
3. Precision by calibrated confidence bin (0-0.2, ..., 0.8-1; isotonic map fitted on development
   out-of-fold predictions), per method and label, pooled over categorical labels.
4. Best cluster per label: the chosen cluster_all strategy with the RNA-seq representation that wins
   (1), seed 0; for each label, the (cluster, value) pair with the best F1 on development genes,
   then reported on development AND held-out genes: size, precision (share of labelled members
   carrying the value), recall (share of the value's genes captured), enrichment over the base
   rate, cohesion, uncharacterised members (product "hypothetical"). Member lists and UMAP coordinates
   are written for the figures.

Macro F1 / precision / recall as E18 (recovery_f1 conventions; binary labels score the minority class).
Stages (resumable: one pickle per task; DONE markers): inputs -> tasks -> score -> clusters.

    python scripts/infer_bench/e22_holdout_norm_types.py --out DIR [--jobs N]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import e18_label_transfer as E18  # noqa: E402

STAGES = ("inputs", "tasks", "score", "clusters")
# One implementation (Einar 2026-12-01): inputs, learners, tasks and scores live in parascape.label_benchmark;
# this script is a thin caller (the clusters stage below is not used by the current paper figures).
from parascape import label_benchmark as LB  # noqa: E402
from parascape.label_benchmark import (BINS, RNA, RNA_NAMES, SHUFFLE_SEEDS, TYPES, configs,  # noqa: E402,F401
                                       run_task, run_tasks, score_all, task_list)
from parascape.label_benchmark import make_features as make_F  # noqa: E402,F401
from parascape.label_benchmark import score_split as score_one  # noqa: E402,F401
from parascape.label_benchmark import task_file as tfile  # noqa: E402,F401


def build_inputs(out, log):
    from parascape import infer_benchmark as IB
    D = LB.build_inputs(IB.BenchmarkContext(log), log)
    pickle.dump(D, open(os.path.join(out, "inputs.pkl"), "wb"), protocol=4)


# ============================================================================================ inputs

# ============================================================================================ configs

# ============================================================================================ scoring

# ============================================================================================ clusters
def best_clusters(out, log):
    import cluster_fig_v2 as CF
    ctx = CF.Ctx(log)
    CA = ctx.CA
    D = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    best = json.load(open(os.path.join(out, "results.json")))["best_normalisation"]
    from parascape import expression_views as EV
    rep = {"rna_centred": "b", "rna_contrasts": "c", "rna_median_mad": "m"}
    ev = {nm: EV.as_view(*ctx.reps[rep[nm]], ctx.ids) for nm in RNA[best]}
    w = {k: v for k, v in ctx.weights().items() if not k.startswith("rna_")}
    w.update({nm: 2.0 for nm in ev})
    r = CA.cluster_all(ctx.nodes, weights=w, extras={**ctx.extra, **ev}, exclude=ctx.drop,
                       min_cover=ctx.cfg["min_cover"], labels={}, seed=0, expression=())
    part = r.partition
    coh = r.table.set_index("cluster")["cohesion"] if "cohesion" in r.table else pd.Series(dtype=float)
    import umap
    xy = umap.UMAP(n_neighbors=15, min_dist=0.1, random_state=0).fit_transform(r.embedding)
    U = pd.DataFrame({"gene_id": D["ids"][r.rows], "x": xy[:, 0], "y": xy[:, 1], "cluster": part[r.rows]})
    U.to_csv(os.path.join(out, "umap.csv"), index=False)
    hyp = pd.Series(D["product"] if D["product"] is not None else [""] * len(part)).str.contains(
        "hypothetical", case=False).to_numpy()
    fin, dev = D["fin"], ~D["fin"]
    rows, mem = [], []
    for lab, (y, kind) in D["labels"].items():
        y = np.asarray(y, object)
        lab_ok = pd.notna(y)
        vc = pd.Series(y[dev & lab_ok]).value_counts()
        values = [vc.index[-1]] if kind == "binary" else list(vc.index[vc >= 5])
        best_row = None
        for v in values:
            for k in np.unique(part[part >= 0]):
                inK = part == k
                if inK.sum() < 5:
                    continue
                def stats(sel):
                    lk = sel & inK & lab_ok
                    hit = int((lk & (y == v)).sum())
                    allv = int((sel & (y == v)).sum())
                    prec = hit / lk.sum() if lk.sum() else 0.0
                    rec = hit / allv if allv else 0.0
                    base = (sel & lab_ok & (y == v)).sum() / max((sel & lab_ok).sum(), 1)
                    f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
                    return {"labelled_members": int(lk.sum()), "carrying": hit, "precision": prec, "recall": rec,
                            "f1": f1, "enrichment": prec / base if base else np.nan, "base_rate": base}
                s = stats(dev)
                if best_row is None or s["f1"] > best_row["dev"]["f1"]:
                    best_row = {"value": v, "cluster": int(k), "dev": s}
        if best_row is None:
            continue
        k, v = best_row["cluster"], best_row["value"]
        inK = part == k
        h = {}
        lk = fin & inK & lab_ok
        hit = int((lk & (y == v)).sum())
        allv = int((fin & (y == v)).sum())
        base = (fin & lab_ok & (y == v)).sum() / max((fin & lab_ok).sum(), 1)
        h = {"precision": hit / lk.sum() if lk.sum() else np.nan, "recall": hit / allv if allv else np.nan,
             "labelled_members": int(lk.sum()), "carrying": hit}
        h["enrichment"] = h["precision"] / base if base and np.isfinite(h["precision"]) else np.nan
        row = {"label": lab, "value": v, "cluster": k, "size": int(inK.sum()),
               "cohesion": float(coh.get(k, np.nan)), "uncharacterised_members": int((inK & hyp).sum()),
               **{f"dev_{a}": b for a, b in best_row["dev"].items()}, **{f"heldout_{a}": b for a, b in h.items()}}
        rows.append(row)
        for i in np.flatnonzero(inK):
            mem.append({"label": lab, "value": v, "cluster": k, "gene_id": D["ids"][i],
                        "product": D["product"][i] if D["product"] is not None else "",
                        "known_label": y[i], "held_out": bool(fin[i]), "uncharacterised": bool(hyp[i])})
    C = pd.DataFrame(rows)
    C.round(4).to_csv(os.path.join(out, "best_cluster_per_label.csv"), index=False)
    pd.DataFrame(mem).to_csv(os.path.join(out, "best_cluster_members.csv"), index=False)
    res = json.load(open(os.path.join(out, "results.json")))
    res["best_cluster_per_label"] = C.round(3).to_dict("records")
    res["clustering"] = {"normalisation": best, "clusters": int(len(np.unique(part[part >= 0]))),
                         "genes_clustered": int((part >= 0).sum())}
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1, default=str)
    log(f"best clusters written ({len(C)} labels)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--stages", default=",".join(STAGES))
    args = ap.parse_args(argv)
    stages = [s for s in args.stages.split(",") if s]
    if set(stages) - set(STAGES):
        raise SystemExit(f"unknown stages; choose from {STAGES}")
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)  # noqa: E731
    for s in stages:
        done = os.path.join(args.out, f"{s}.DONE")
        if os.path.exists(done):
            log(f"{s}: done already")
            continue
        {"inputs": lambda: build_inputs(args.out, log), "tasks": lambda: run_tasks(args.out, args.jobs, log),
         "score": lambda: score_all(args.out, log), "clusters": lambda: best_clusters(args.out, log)}[s]()
        open(done, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    open(os.path.join(args.out, "ALL.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
