"""Data for paper figure 1 B and C, version 16 (Einar, 2026-12-02): which evidence carries the information.

Thin caller of `parascape.evidence_combinations` (one implementation):
  pergene   every per-gene combination on every label (`label_benchmark.run_task` on the E22 inputs; tasks E22
            already ran - single types and ParaScape - are linked, not re-run), scored as held-out F1
  pairwise  prediction of known interacting pairs (CORUM copied by orthology; STRING measured in Toxoplasma)
            from every combination of pairwise types and ParaScape (+ integrated-profile cosine)

    python -I fig1_v16_compute.py --run RUN --out DATA [--stages pergene,pairwise] [--jobs N]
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
from parascape import evidence_combinations as EC  # noqa: E402
from parascape import infer_benchmark as IB  # noqa: E402
from parascape import label_benchmark as LB  # noqa: E402

E22 = "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run"
GRAPH = os.path.join(ROOT, "parascape", "data", "graph.npz")
IPMS = "/media/carruthers/mnt2/parascape/ms_enrichment/pairs.parquet"     # reprocessed bait-prey enrichment
TARGETS = ("CORUM, copied by orthology", "STRING, measured in Toxoplasma")


def link_e22(run, log):
    """inputs.pkl and the E22 task predictions the combinations share (same inputs, same task keys)."""
    os.makedirs(os.path.join(run, "tasks"), exist_ok=True)
    if not os.path.exists(os.path.join(run, "inputs.pkl")):
        os.symlink(os.path.join(E22, "inputs.pkl"), os.path.join(run, "inputs.pkl"))
    n = 0
    for f in os.listdir(os.path.join(E22, "tasks")):
        dst = os.path.join(run, "tasks", f)
        if not os.path.exists(dst):
            os.symlink(os.path.join(E22, "tasks", f), dst)
            n += 1
    log(f"linked {n} E22 task predictions")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="pergene,pairwise")
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args(argv)
    st = set(s for s in a.stages.split(",") if s)
    if st - {"pergene", "pairwise"}:
        raise SystemExit(f"unknown stages {st}")
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)  # noqa: E731
    os.makedirs(a.run, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    link_e22(a.run, log)
    D = pickle.load(open(os.path.join(a.run, "inputs.pkl"), "rb"))
    if "pergene" in st:
        tasks = EC.per_gene_tasks(D)
        log(f"per-gene: {len(EC.per_gene_configs(D))} combinations, {len(tasks)} tasks")
        LB.run_tasks(a.run, a.jobs, log, tasks=tasks)
        F = EC.score_per_gene(a.run, tasks)
        F.to_csv(os.path.join(a.out, "per_gene_f1.csv"), index=False)
        m = F.groupby("configuration")["f1"].agg(["mean", "median", "count"]).sort_values("mean", ascending=False)
        m.round(4).to_csv(os.path.join(a.out, "per_gene_summary.csv"))
        json.dump({"shown": EC.top_combinations(F)}, open(os.path.join(a.out, "per_gene_shown.json"), "w"), indent=1)
        log("per-gene top:\n" + m.head(12).round(3).to_string())
    if "pairwise" in st:
        ids = np.asarray(D["ids"]).astype(str)
        layers = EC.layer_weights(dict(np.load(GRAPH, allow_pickle=False)), ids)
        layers["study_comembership"] = EC.study_comembership(
            pd.read_parquet(os.path.join(ROOT, "parascape", "data", "interaction_study_members.parquet")), ids)
        layers["bait_prey"] = EC.bait_prey_layer(pd.read_parquet(IPMS), ids)
        sets = IB.pair_sets({g: i for i, g in enumerate(ids)})
        known = set()
        for P in sets.values():
            known |= set(map(tuple, P))
        prof = LB.make_features(D, LB.configs(D)[LB.PARA_CFG])["Efull"]
        rows = []
        for target in TARGETS:
            R, kept = EC.pairwise_benchmark(sets[target], known, np.asarray(D["fin"], bool), layers, profile=prof)
            R.insert(0, "target", target)
            rows.append(R)
            kept.assign(target=target).to_parquet(os.path.join(a.out, f"pairwise_test_pairs_{target.split(',')[0]}.parquet"))
            log(f"pairwise {target}:\n" + R[["combination", "average_precision", "auroc", "chance"]].round(3).to_string())
        pd.concat(rows).to_csv(os.path.join(a.out, "pairwise_scores.csv"), index=False)
        json.dump({"targets": list(TARGETS), "layers": {k: list(v) for k, v in EC.PAIRWISE.items()},
                   "layer_edges": {k: len(v) for k, v in layers.items() if not callable(v)}},
                  open(os.path.join(a.out, "pairwise_design.json"), "w"), indent=1)
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
