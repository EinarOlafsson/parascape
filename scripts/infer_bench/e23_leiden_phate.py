"""E23 of the Infer benchmark: Leiden against Louvain, and a PHATE map (Einar 2026-12-01, "cluster like Brieflow").

The integrated profile is the chosen cluster_all strategy's (curated controls, RNA-seq centred + vs control,
circular columns of every benchmark label left out): `cluster_all._prepare`, whitened. Both methods run on the
same cosine kNN graph (k = E15_KNN) with the same 5-seed consensus (`cluster_all.consensus_partition`).

1. Resolution chosen on development genes only: mean recovery F1 of the 11 benchmark labels over the 3 inner
   family folds of the development families (E15 protocol, `e15_global_search.score`), grid RESOLUTIONS, seed 0,
   for Leiden and for Louvain (Louvain also at its current E15 resolution).
2. Held-out genes (the untouched 20 % of gene families, all years), seeds 0-2: held-out F1 of the cluster-based
   labelling (clusters enriched among development genes name held-out genes; `e11_optimize.recovery_f1`); number
   of clusters and size distribution; compact islands = clusters of 15-150 genes in which most members are
   kNN-core (most of their 15 nearest neighbours in the profile are in the same cluster), also counted with
   cohesion >= 0.8; best cluster per label (the (cluster, value) pair with the best development F1, then its
   held-out precision, recall and enrichment over the held-out base rate).
3. PHATE (phate.PHATE, 2 components, knn = E15_KNN, seed 0) on the same profile -> phate_final.csv beside the
   figures' umap_final.csv, with each gene's Louvain and Leiden cluster; cluster_coords.csv gives every
   cluster's median position under both maps.

    python scripts/infer_bench/e23_leiden_phate.py --out DIR [--jobs N]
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

RESOLUTIONS = (0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0)
SEEDS = (0, 1, 2)
FIGDATA = "/media/carruthers/mnt2/parascape/cluster_fig_v2/curated/data"
ISLAND = (15, 150)
CORE_K = 15


# ============================================================================================ prep
def prep(out, log):
    import cluster_fig_v2 as CF
    ctx = CF.Ctx(log)
    CA = ctx.CA
    _u, _x, w, blocks, E, rows = CA._prepare(ctx.nodes, "all", ctx.weights(), {**ctx.extra, **ctx.ev}, ctx.drop, (),
                                             ctx.cfg["min_cover"], log)
    hyp = ctx.nodes["product"].astype(str).str.contains("hypothetical", case=False).to_numpy()
    P = {"E": E, "rows": rows, "ids": ctx.ids, "labels": ctx.labels, "dev": ctx.dev, "fin": ctx.fin,
         "folds": ctx.folds, "hyp": hyp, "weights": w}
    pickle.dump(P, open(os.path.join(out, "prep.pkl"), "wb"), protocol=4)
    log(f"profile: {E.shape[0]} genes x {E.shape[1]} whitened components")


def partition(out, method, res, seed):
    path = os.path.join(out, "parts", f"{method}_{res:g}_{seed}.npz")
    if os.path.exists(path):
        return path
    import threadpoolctl
    threadpoolctl.threadpool_limits(1)
    from parascape import cluster_all as CA
    P = pickle.load(open(os.path.join(out, "prep.pkl"), "rb"))
    t0 = time.time()
    p, conf, coh = CA.consensus_partition(P["E"], resolution=res, seed=seed, method=method)
    full = np.full(len(P["ids"]), -1)
    full[P["rows"]] = p
    np.savez(path, part=full, conf=conf, coh_k=np.array(list(coh.keys())), coh_v=np.array(list(coh.values())),
             seconds=time.time() - t0)
    return path


def run_parts(out, jobs, log, todo):
    os.makedirs(os.path.join(out, "parts"), exist_ok=True)
    from joblib import Parallel, delayed
    todo = [t for t in todo if not os.path.exists(os.path.join(out, "parts", f"{t[0]}_{t[1]:g}_{t[2]}.npz"))]
    log(f"partitions to compute: {len(todo)}")
    for p in Parallel(n_jobs=jobs, backend="loky", return_as="generator_unordered")(
            delayed(partition)(out, *t) for t in todo):
        log(f"  {os.path.basename(p)}")


def load_part(out, method, res, seed):
    z = np.load(os.path.join(out, "parts", f"{method}_{res:g}_{seed}.npz"))
    return z["part"], dict(zip(z["coh_k"].tolist(), z["coh_v"].tolist()))


# ============================================================================================ scoring
def dev_score(P, part):
    import e15_global_search as E15
    labels = {n: (np.asarray(y, object), k) for n, (y, k) in P["labels"].items()}
    return float(np.mean([E15.score(part, labels, tr, va)[0] for tr, va in P["folds"]]))


def heldout(P, part, coh):
    import e11_optimize as E11
    per = {n: E11.recovery_f1(part, np.asarray(y, object), k, P["dev"], P["fin"])[0] for n, (y, k) in P["labels"].items()}
    on = part[part >= 0]
    sizes = np.bincount(on)
    # kNN core in the profile: most of a gene's 15 nearest neighbours share its cluster
    from sklearn.neighbors import NearestNeighbors
    E, rows = P["E"], P["rows"]
    _d, ind = NearestNeighbors(n_neighbors=CORE_K + 1, metric="cosine").fit(E).kneighbors(E)
    cl = part[rows]
    core = (cl[ind[:, 1:]] == cl[:, None]).mean(axis=1) > 0.5
    core_share = pd.Series(core).groupby(cl).mean()
    isl = [c for c in range(len(sizes)) if ISLAND[0] <= sizes[c] <= ISLAND[1] and core_share.get(c, 0) > 0.5]
    isl_coh = [c for c in isl if coh.get(c, 0) >= 0.8]
    return {"heldout_f1": float(np.nanmean(list(per.values()))), "per_label": per, "clusters": int(len(sizes)),
            "size_median": float(np.median(sizes)), "size_p10": float(np.percentile(sizes, 10)),
            "size_p90": float(np.percentile(sizes, 90)), "largest_share": float(sizes.max() / len(on)),
            "singletons_lt5": int((sizes < 5).sum()), "in_15_150": int(((sizes >= 15) & (sizes <= 150)).sum()),
            "islands": len(isl), "islands_cohesion_0.8": len(isl_coh), "genes_in_islands": int(sizes[isl].sum())}


def best_clusters(P, part, coh):
    fin, dev, hyp = P["fin"], P["dev"], P["hyp"]
    rows = []
    for lab, (y, kind) in P["labels"].items():
        y = np.asarray(y, object)
        ok = pd.notna(y)
        vc = pd.Series(y[dev & ok]).value_counts()
        values = [vc.index[-1]] if kind == "binary" else list(vc.index[vc >= 5])
        ks = [k for k in np.unique(part[part >= 0]) if (part == k).sum() >= 5]

        def st(sel, inK, v):
            lk = sel & inK & ok
            hit = int((lk & (y == v)).sum())
            allv = int((sel & (y == v)).sum())
            p = hit / lk.sum() if lk.sum() else np.nan
            r = hit / allv if allv else np.nan
            base = (sel & ok & (y == v)).sum() / max((sel & ok).sum(), 1)
            return p, r, (p / base if base and np.isfinite(p) else np.nan), int(lk.sum())
        best = None
        for v in values:
            for k in ks:
                inK = part == k
                p, r, _e, _n = st(dev, inK, v)
                f = 2 * p * r / (p + r) if np.isfinite(p) and np.isfinite(r) and p + r else 0.0
                if best is None or f > best[0]:
                    best = (f, v, k)
        if best is None:
            continue
        f, v, k = best
        inK = part == k
        p, r, e, n = st(fin, inK, v)
        rows.append({"label": lab, "value": v, "cluster": int(k), "size": int(inK.sum()), "cohesion": coh.get(int(k)),
                     "uncharacterised": int((inK & hyp).sum()), "dev_f1": f, "heldout_precision": p,
                     "heldout_recall": r, "heldout_enrichment": e, "heldout_labelled_members": n})
    return pd.DataFrame(rows)


# ============================================================================================ main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=6)
    args = ap.parse_args(argv)
    out = args.out
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)  # noqa: E731
    if not os.path.exists(os.path.join(out, "prep.DONE")):
        prep(out, log)
        open(os.path.join(out, "prep.DONE"), "w").write("done\n")
    P = pickle.load(open(os.path.join(out, "prep.pkl"), "rb"))
    from parascape import cluster_all as CA
    louv0 = float(CA.E15_RESOLUTION)
    # 1. tuning on development genes
    grid = [(m, r, 0) for m in ("leiden", "louvain") for r in RESOLUTIONS] + [("louvain", louv0, 0)]
    run_parts(out, args.jobs, log, grid)
    tune = []
    for m, r, s in grid:
        part, _coh = load_part(out, m, r, s)
        on = part[part >= 0]
        tune.append({"method": m, "resolution": r, "dev_f1": dev_score(P, part), "clusters": int(on.max() + 1),
                     "largest_share": float(np.bincount(on).max() / len(on))})
    T = pd.DataFrame(tune).drop_duplicates(["method", "resolution"])
    T.to_csv(os.path.join(out, "tuning_dev.csv"), index=False)
    best_leiden = float(T[T["method"] == "leiden"].sort_values("dev_f1").iloc[-1]["resolution"])
    best_louvain = float(T[T["method"] == "louvain"].sort_values("dev_f1").iloc[-1]["resolution"])
    log(f"chosen on development genes: leiden {best_leiden:g}, louvain {best_louvain:g} (current {louv0:.3g})")
    arms = {"Louvain (current, E15 resolution)": ("louvain", louv0), "Louvain (tuned)": ("louvain", best_louvain),
            "Leiden (tuned)": ("leiden", best_leiden)}
    run_parts(out, args.jobs, log, [(m, r, s) for m, r in arms.values() for s in SEEDS])
    # 2. held-out genes
    H, B = [], []
    for name, (m, r) in arms.items():
        for s in SEEDS:
            part, coh = load_part(out, m, r, s)
            h = heldout(P, part, coh)
            per = h.pop("per_label")
            H.append({"arm": name, "method": m, "resolution": r, "seed": s, **h,
                      **{f"f1 | {k}": v for k, v in per.items()}})
            if s == 0:
                b = best_clusters(P, part, coh)
                b.insert(0, "arm", name)
                B.append(b)
        log(f"held-out: {name}")
    Hd = pd.DataFrame(H)
    Hd.round(4).to_csv(os.path.join(out, "heldout_by_seed.csv"), index=False)
    S = Hd.groupby("arm").agg(heldout_f1=("heldout_f1", "mean"), heldout_f1_sd=("heldout_f1", "std"),
                              clusters=("clusters", "mean"), size_median=("size_median", "mean"),
                              largest_share=("largest_share", "mean"), in_15_150=("in_15_150", "mean"),
                              islands=("islands", "mean"), islands_coh=("islands_cohesion_0.8", "mean"),
                              genes_in_islands=("genes_in_islands", "mean"))
    S.round(4).to_csv(os.path.join(out, "heldout_summary.csv"))
    Bd = pd.concat(B, ignore_index=True)
    Bd.round(4).to_csv(os.path.join(out, "best_cluster_per_label.csv"), index=False)
    lv, ld = S.loc["Louvain (current, E15 resolution)"], S.loc["Leiden (tuned)"]
    noise = float(Hd.groupby("arm")["heldout_f1"].std().max())
    not_worse = bool(ld["heldout_f1"] >= lv["heldout_f1"] - noise and ld["islands"] >= lv["islands"] * 0.9)
    # 3. PHATE
    import phate
    xy = phate.PHATE(n_components=2, knn=CA.E15_KNN, random_state=0, n_jobs=args.jobs, verbose=0).fit_transform(P["E"])
    lou, _ = load_part(out, "louvain", louv0, 0)
    lei, _ = load_part(out, "leiden", best_leiden, 0)
    ids = P["ids"]
    Ph = pd.DataFrame({"gene_id": ids[P["rows"]], "p1": xy[:, 0], "p2": xy[:, 1],
                       "cluster_louvain": lou[P["rows"]], "cluster_leiden": lei[P["rows"]]})
    Ph.to_csv(os.path.join(out, "phate_final.csv"), index=False)
    Ph.to_csv(os.path.join(FIGDATA, "phate_final.csv"), index=False)
    U = pd.read_csv(os.path.join(FIGDATA, "umap_final.csv"))[["gene_id", "u1", "u2"]]
    M = Ph.merge(U, on="gene_id", how="left")
    cc = []
    for col, name in (("cluster_louvain", "louvain"), ("cluster_leiden", "leiden")):
        g = M.groupby(col)
        c = pd.DataFrame({"size": g.size(), "phate_p1": g["p1"].median(), "phate_p2": g["p2"].median(),
                          "umap_u1": g["u1"].median(), "umap_u2": g["u2"].median()}).reset_index(names="cluster")
        c.insert(0, "method", name)
        cc.append(c)
    C = pd.concat(cc, ignore_index=True)
    C.round(4).to_csv(os.path.join(out, "cluster_coords.csv"), index=False)
    C.round(4).to_csv(os.path.join(FIGDATA, "cluster_coords.csv"), index=False)
    res = {"protocol": __doc__.split("    python")[0].strip(), "resolution_leiden": best_leiden,
           "resolution_louvain_tuned": best_louvain, "resolution_louvain_current": louv0,
           "heldout_summary": S.round(4).reset_index().to_dict("records"), "seed_noise_sd": noise,
           "leiden_not_worse": not_worse, "phate_file": os.path.join(FIGDATA, "phate_final.csv"),
           "umap_file": os.path.join(FIGDATA, "umap_final.csv"),
           "best_cluster_per_label": Bd.round(3).to_dict("records")}
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1, default=str)
    open(os.path.join(out, "ALL.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log(f"done; leiden not worse: {not_worse}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
