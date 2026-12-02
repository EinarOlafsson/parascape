"""Paper figure 5 data: genes that distinguish strain types, life stages and organisms consistently across
studies (thin caller of `parascape.distinguishing`). Resumable stages with DONE markers:

  compare   per comparison: units, between-study permutation test, within-study random-effects meta-analysis,
            calls (distinguishing.compare)
  read      controls, housekeeping sets, enrichment of the called sets, gene networks

Inputs are the condition tables written by fig5_rewiring.py (stage "inputs": expression_views +
confounders.condition_annotation).

    python scripts/infer_bench/fig5_distinguishing.py --inputs DIR --out DIR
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
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
from parascape import cluster_all as CA  # noqa: E402
from parascape import distinguishing as DG  # noqa: E402
from parascape import rewiring as RW  # noqa: E402
import fig5_rewiring as F5  # noqa: E402

CLUSTER = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/cluster_result.pkl"
GRAPH = os.path.join(F5.STAGE, "graph.npz")

#: comparison -> (level, condition A, condition B); effects are B - A
COMPARISONS = {
    "strain_I_vs_II": ("strain", {"strain_type": "type I", "life_stage": "tachyzoite"},
                       {"strain_type": "type II", "life_stage": "tachyzoite"}),
    "strain_I_vs_III": ("strain", {"strain_type": "type I", "life_stage": "tachyzoite"},
                        {"strain_type": "type III", "life_stage": "tachyzoite"}),
    "strain_II_vs_III": ("strain", {"strain_type": "type II", "life_stage": "tachyzoite"},
                         {"strain_type": "type III", "life_stage": "tachyzoite"}),
    "stage_tachy_vs_brady": ("stage", {"strain_type": "type II", "life_stage": "tachyzoite"},
                             {"strain_type": "type II", "life_stage": "bradyzoite"}),
    "stage_tachy_vs_brady_all": ("stage", {"life_stage": "tachyzoite"}, {"life_stage": "bradyzoite"}),
    "stage_tachy_vs_mero": ("stage", {"life_stage": "tachyzoite"}, {"life_stage": "merozoite"}),
    "stage_brady_vs_mero": ("stage", {"life_stage": "bradyzoite"}, {"life_stage": "merozoite"}),
    "organism_tg_vs_pf": ("organism", {"organism": "Toxoplasma", "life_stage": "tachyzoite"},
                          {"organism": "Plasmodium"}),
}


def log(m):
    print(f"{time.strftime('%H:%M:%S')} {m}", flush=True)


def stage_compare(inputs, out, permutations):
    C, cond, gf, Cp, condp, gfp = F5.load_inputs(inputs)
    genes_tg = pd.Index(gf.index[gf["keep"]].astype(str))
    counts = {}
    for name, (level, fa, fb) in COMPARISONS.items():
        path = os.path.join(out, "compare", f"{name}.csv")
        if level == "organism":
            Cx, condx, genes, _P = F5.organism_inputs(C, cond, gf, Cp, condp, gfp)
        else:
            Cx, condx, genes = C, cond, genes_tg
        ma, mb = F5.mask(condx, fa), F5.mask(condx, fb)
        sa, sb = condx[ma]["study"].nunique(), condx[mb]["study"].nunique()
        paired = len(set(condx[ma]["study"]) & set(condx[mb]["study"]))
        counts[name] = {"level": level, "studies_a": int(sa), "studies_b": int(sb), "paired_studies": int(paired),
                        "columns_a": int(ma.sum()), "columns_b": int(mb.sum()), "genes": int(len(genes))}
        if min(sa, sb) < DG.MIN_STUDIES:
            counts[name]["skipped"] = f"fewer than {DG.MIN_STUDIES} studies"
            log(f"{name}: skipped ({sa} vs {sb} studies)")
            continue
        if os.path.exists(path):
            continue
        T, U = DG.compare(Cx, condx, ma, mb, genes, permutations=permutations)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        T.to_csv(path)
        U.to_csv(path.replace(".csv", "_units.csv"))
        log(f"{name}: {sa} vs {sb} studies ({paired} with both); called A higher "
            f"{(T['call'] == 'A higher').sum()}, B higher {(T['call'] == 'B higher').sum()}")
    json.dump(counts, open(os.path.join(out, "study_counts.json"), "w"), indent=1)
    open(os.path.join(out, "compare.DONE"), "w").write("done\n")


def stage_read(out):
    nodes = pd.read_parquet(os.path.join(F5.STAGE, "nodes.parquet"))
    ids = nodes["gene_id"].astype(str)
    labels = CA.known_labels(nodes)
    keep = ("hyperLOPIT niche", "KEGG pathway (copied by orthology)", "host-facing (papers)",
            "complex (CORUM human, copied by orthology)", "compartment (papers)")
    labels = {k: v for k, v in labels.items() if k in keep}
    sets = RW.control_sets(nodes, ids)
    house = {k: v for k, v in sets.items() if k in RW.STABLE}
    R = pickle.load(open(CLUSTER, "rb"))
    res, cids = R["res"], np.asarray(R["ids"]).astype(str)
    emb_ids = cids[res.rows] if res.rows is not None else cids
    graph = dict(np.load(GRAPH, allow_pickle=True))
    rd = os.path.join(out, "read")
    os.makedirs(rd, exist_ok=True)
    ctrl, hk, enr, edges = [], [], [], []
    for name, (level, _fa, _fb) in COMPARISONS.items():
        path = os.path.join(out, "compare", f"{name}.csv")
        if not os.path.exists(path):
            continue
        T = DG.read_table(path)
        ctrl.append(DG.control_rows(T, {**DG.BRADYZOITE_CONTROLS, **DG.TACHYZOITE_CONTROLS}).assign(comparison=name))
        hk.append(DG.set_summary(T, house).assign(comparison=name))
        E = DG.enrichment(T, labels, ids)
        enr.append(E.assign(comparison=name))
        called = T[T["call"] != ""].sort_values("confidence", ascending=False)
        top = list(called.index[:60])
        N = DG.network(top, res.embedding, emb_ids, graph)
        edges.append(N.assign(comparison=name))
        log(f"{name}: {len(called)} called, network {len(top)} genes / {len(N)} edges")
    pd.concat(ctrl).to_csv(os.path.join(rd, "controls.csv"))
    pd.concat(hk).to_csv(os.path.join(rd, "housekeeping.csv"), index=False)
    pd.concat(enr).to_csv(os.path.join(rd, "enrichment.csv"), index=False)
    pd.concat(edges).to_csv(os.path.join(rd, "network_edges.csv"), index=False)
    open(os.path.join(out, "read.DONE"), "w").write("done\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--inputs", required=True, help="folder holding inputs/ (fig5_rewiring.py stage inputs)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="compare,read")
    ap.add_argument("--permutations", type=int, default=DG.PERMUTATIONS)
    a = ap.parse_args(argv)
    st = [s for s in a.stages.split(",") if s]
    if set(st) - {"compare", "read"}:
        raise SystemExit(f"unknown stages {st}")
    os.makedirs(a.out, exist_ok=True)
    if "compare" in st:
        stage_compare(a.inputs, a.out, a.permutations)
    if "read" in st:
        stage_read(a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
