"""Choose the all-information clustering strategy on development genes, grade it once on untouched genes.

Einar 2026-11-30: develop the strategy properly. The first all-information default (every column measured
in >= 50 genes, E15 weights, new kinds at weight 1, published expression columns) recovered less known
biology on untouched genes than E15 (mean F1 0.269 against 0.292; cluster_all_2026_11_30). This search,
E15-style, picks among the choices that strategy left open, scored ONLY on the three development folds:

  * which columns: minimum share of genes measured (>= 50 genes, 10 %, 20 %);
  * the kinds E15 did not test (modification, domain, measured structure, host response, phenotype):
    weight 0, 0.5 or 1 as a group; protein amounts (now with the new msu_* columns): 0 or 1;
  * RNA-seq: the published table columns, or the runs centred within study (b), against controls (c),
    or both (d) (parascape/expression_views.py).

Stage 2: one seed separates the leaders by less than seed noise, so the best ten are re-scored with
three seeds on the development folds. The three best by that mean are run with seeds 0-2 and graded on the untouched families (E7 final
split) beside E15 chosen; the choice is the best by DEVELOPMENT score, whatever the untouched grade says.
Writes select.parquet (every candidate), final.json, partitions.npz and the chosen run (pickle, seed 0)
for the figure.

    PARASCAPE_CACHE=.../data-0.0.13.1-hostslots python scripts/infer_bench/cluster_all_select.py --out DIR
"""
from __future__ import annotations

import argparse
import itertools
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

NODES15 = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
RNA = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/rnaseq"
DECISIONS = os.environ.get("PARASCAPE_DECISIONS", "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/contrast_reference_decisions.tsv")
NEW_KINDS = ("modification", "domain", "structure_measured", "host_response", "phenotype", "place")
RNA_VIEWS = {"current": [], "b": ["rna_centred"], "c": ["rna_contrasts"], "d": ["rna_centred", "rna_contrasts"]}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    import e15_global_search as E15
    import e0_harness as H
    import e1_information as E1
    from parascape import cluster_all as CA
    from parascape import expression_views as EV
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    nodes13, _v, extra, labels, D, dev, fin, folds, vn = E15.setup(False)
    _n, _v2, _e, L = H.load()
    L.update(E1.added_labels(_n))
    nodes = pd.read_parquet(NODES15)
    ids = nodes["gene_id"].astype(str).to_numpy()
    drop = set()
    allviews = CA.feature_views(nodes, min_cover=0.0)
    for name in E15.LABELS:
        drop |= set(H.IM.exclusions(L[name][2], allviews))
    M, R = EV.load_runs(RNA, log=log)
    R = EV.qc(M, R)
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond)
    ctl = EV.control_columns(cond, EV._read(DECISIONS), EV._read(os.path.join(RNA, "sample_design.tsv")))
    reps = EV.representations(M, R, C, cond, gf.index[gf["keep"]], ctl)
    del M
    ev = {"rna_centred": EV.as_view(*reps["b"], ids), "rna_contrasts": EV.as_view(*reps["c"], ids)}

    def run(cfg, seed=0, read=False):
        extras = dict(extra)
        extras.update({v: ev[v] for v in RNA_VIEWS[cfg["rna"]]})
        w = {k: cfg["new_kinds"] for k in NEW_KINDS}
        w["protein_abundance"] = cfg["protein"]
        w["transcript"] = 2.0 if cfg["rna"] == "current" else 0.0
        w.update({v: 2.0 for v in RNA_VIEWS[cfg["rna"]]})
        return CA.cluster_all(nodes, weights=w, extras=extras, exclude=drop, min_cover=cfg["min_cover"],
                              labels=None if read else {}, seed=seed,
                              expression=())

    grid = [dict(min_cover=mc, new_kinds=nk, protein=pr, rna=rn) for mc, nk, pr, rn in itertools.product(
        (0.0, 0.1, 0.2), (0.0, 0.5, 1.0), (0.0, 1.0), ("current", "b", "c", "d"))]
    path = os.path.join(args.out, "select.parquet")
    rows = pd.read_parquet(path).to_dict("records") if os.path.exists(path) else []
    seen = {r["cfg"] for r in rows}
    for cfg in grid:
        key = json.dumps(cfg, sort_keys=True)
        if key in seen:
            continue
        part = run(cfg).partition
        per = [E15.score(part, labels, *folds[f]) for f in range(3)]
        on = part[part >= 0]
        rows.append({"cfg": key, **cfg, "dev_f1": float(np.mean([p[0] for p in per])),
                     "largest": float(np.bincount(on).max() / len(on)), "clusters": int(len(np.unique(on)))})
        pd.DataFrame(rows).to_parquet(path, index=False)
        log(f"{key}: dev F1 {rows[-1]['dev_f1']:.4f} largest {rows[-1]['largest']:.3f}")
    T = pd.DataFrame(rows)
    T = T[T["largest"] <= 0.10].sort_values("dev_f1", ascending=False)
    # E15 itself on the same development folds, for reference
    cfg15 = max(json.load(open("/media/carruthers/mnt2/parascape/infer_bench/e15_2026_11_28/real/final.json"))["finalists"],
                key=lambda d: d["score"])["cfg"]
    out = {"grid": len(grid), "top": []}
    full15 = E15.partition(D, nodes13, _v, extra, cfg15, 0)
    out["e15_dev_f1"] = float(np.mean([E15.score(full15, labels, *folds[f])[0] for f in range(3)]))
    # Stage 2: one seed separates the leaders by less than seed noise (about 0.01), so the best ten are
    # re-scored with three seeds on the development folds and the choice is made on that mean.
    s2path = os.path.join(args.out, "stage2.parquet")
    S2 = pd.read_parquet(s2path).to_dict("records") if os.path.exists(s2path) else []
    seen2 = {r["cfg"] for r in S2}
    for key in T["cfg"].head(10):
        if key in seen2:
            continue
        cfg = json.loads(key)
        devs = []
        for seed in range(3):
            part = run(cfg, seed).partition
            devs.append(float(np.mean([E15.score(part, labels, *folds[f])[0] for f in range(3)])))
        S2.append({"cfg": key, **cfg, "dev_f1_3seeds": float(np.mean(devs)), "dev_sd": float(np.std(devs, ddof=1))})
        pd.DataFrame(S2).to_parquet(s2path, index=False)
        log(f"stage 2 {key}: dev F1 {np.mean(devs):.4f} +- {np.std(devs, ddof=1):.4f}")
    S2 = pd.DataFrame(S2).sort_values("dev_f1_3seeds", ascending=False)
    T = T.set_index("cfg").loc[S2["cfg"]].reset_index()
    T["dev_f1"] = S2["dev_f1_3seeds"].to_numpy()
    devs15 = [float(np.mean([E15.score(E15.partition(D, nodes13, _v, extra, cfg15, sd), labels, *folds[f])[0]
                             for f in range(3)])) for sd in range(3)]
    out["e15_dev_f1_3seeds"] = float(np.mean(devs15))
    parts = {}
    for key in T["cfg"].head(3):
        cfg = json.loads(key)
        grades = []
        for seed in range(3):
            part = run(cfg, seed).partition
            parts[f"{key}|{seed}"] = part
            m, per, largest = E15.score(part, labels, dev, fin)
            grades.append({"seed": seed, "mean_f1": m, "per_label": per, "largest": largest})
        out["top"].append({"cfg": cfg, "dev_f1": float(T.loc[T["cfg"] == key, "dev_f1"].iloc[0]),
                           "untouched_mean_f1": float(np.mean([g["mean_f1"] for g in grades])),
                           "untouched_sd": float(np.std([g["mean_f1"] for g in grades], ddof=1)), "seeds": grades})
        log(f"top {key}: dev {out['top'][-1]['dev_f1']:.4f} untouched {out['top'][-1]['untouched_mean_f1']:.4f}")
    chosen = out["top"][0]["cfg"]
    out["chosen"] = chosen
    res = run(chosen, 0, read=True)
    pickle.dump(res, open(os.path.join(args.out, "chosen_seed0.pkl"), "wb"))
    np.savez_compressed(os.path.join(args.out, "partitions.npz"), gene_id=ids, **parts)
    json.dump(out, open(os.path.join(args.out, "final.json"), "w"), indent=1, default=float)
    log(f"chosen {chosen}; E15 dev F1 {out['e15_dev_f1']:.4f}")
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
