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

RNA = {"b": ["rna_centred"], "c": ["rna_contrasts"], "d": ["rna_centred", "rna_contrasts"], "m": ["rna_median_mad"]}
RNA_NAMES = {"b": "centred", "c": "vs control", "d": "centred + vs control (current)", "m": "median/MAD"}
#: data type -> (table views, table columns, extra views)
TYPES = {
    "ribosome profiling": (("translation",), (), ()),
    "MS abundance": (("protein_abundance",), (), ()),
    "PTM": (("modification",), (), ()),
    "IP-MS / proximity": ((), ("n_ipms_partners", "n_proximity_partners", "n_host_targets"), ()),
    "crosslinks": ((), ("n_xlink_partners",), ()),
    "chromatin": (("chromatin",), (), ()),
    "CRISPR fitness screens": (("fitness", "phenotype"), (), ()),
    "conservation": (("conservation",), (), ()),
    "sequence / structure": (("sequence", "structure_computed", "structure_measured", "domain"), (),
                             ("esm", "secondary_structure", "3di")),
}
BINS = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0001)
SHUFFLE_SEEDS = (0, 1)
STAGES = ("inputs", "tasks", "score", "clusters")


# ============================================================================================ inputs
def build_inputs(out, log):
    import cluster_fig_v2 as CF
    import e0_harness as H
    import e7_inference as E7
    import e1_information as E1
    from parascape import expression_views as EV
    ctx = CF.Ctx(log)
    CA = ctx.CA
    views = CA.feature_views(ctx.nodes, ctx.drop, min_cover=ctx.cfg["min_cover"])
    bad = [c for cc in views.values() for c in cc if any(c.lower().startswith(p) or p in c.lower() for p in E18.FORBIDDEN)]
    if bad:
        raise SystemExit(f"label-derived columns among the features: {bad}")
    blocks, members = {}, {}
    for t, (vs, cols, xs) in TYPES.items():
        names = []
        for v in vs:
            if v in views:
                blocks[f"{t}:{v}"] = CA.block(ctx.nodes[views[v]].to_numpy(float))
                names.append(f"{t}:{v}")
        if cols:
            have = [c for c in cols if c in ctx.nodes and c not in ctx.drop]
            if have:
                blocks[t] = CA.block(ctx.nodes[have].to_numpy(float))
                names.append(t)
        for x in xs:
            if x in ctx.extra:
                blocks[f"{t}:{x}"] = CA.block(np.asarray(ctx.extra[x], float), extra=True)
                names.append(f"{t}:{x}")
        members[t] = [n for n in names if (~np.isnan(blocks[n]).any(axis=1)).sum() >= CA.MIN_GENES]
    rep_name = {"b": "rna_centred", "c": "rna_contrasts", "m": "rna_median_mad"}
    for k, nm in rep_name.items():
        frame, scale = ctx.reps[k]
        X = EV.as_view(frame, scale, ctx.ids)
        blocks[nm] = CA.view_blocks(ctx.nodes, {}, {nm: X})[nm]
    fam = H.families(ctx.nodes13)
    _n, _v, _e, L = H.load()
    L.update(E1.added_labels(_n))
    ortho = {n: np.asarray(L[n][0], object) for n in E18.ORTHO_LABELS if n in L}
    labels = {n: (np.asarray(y, object), kind) for n, (y, kind) in ctx.labels.items()}
    w = ctx.weights()
    D = {"ids": ctx.ids, "fam": fam, "fin": E7.final_split(fam), "blocks": {k: b.astype(np.float32) for k, b in blocks.items()},
         "members": members, "labels": labels, "ortho": ortho,
         "product": ctx.nodes["product"].astype(str).to_numpy() if "product" in ctx.nodes else None,
         "curated_weights": w, "rna_columns": {k: list(ctx.reps[k][0].columns) for k in rep_name}}
    pickle.dump(D, open(os.path.join(out, "inputs.pkl"), "wb"), protocol=4)
    audit = {"data_types": {t: m for t, m in members.items()}, "missing_types": [t for t, m in members.items() if not m],
             "rna_columns": {k: len(v) for k, v in D["rna_columns"].items()},
             "left_out_circular": sorted(ctx.drop), "genes": len(ctx.ids), "held_out_genes": int(D["fin"].sum()),
             "mad_floor": [EV.MAD_FLOOR, EV.MAD_FLOOR_QUANTILE, EV.MAD_CLIP]}
    json.dump(audit, open(os.path.join(out, "inputs.json"), "w"), indent=1, default=str)
    log(f"inputs: {len(blocks)} blocks; RNA columns {audit['rna_columns']}; missing {audit['missing_types']}")


# ============================================================================================ configs
def configs(D):
    allt = [n for t in TYPES for n in D["members"][t]]
    out = {}
    for k in ("b", "c", "d", "m"):
        out[f"all combined | RNA {RNA_NAMES[k]}"] = allt + RNA[k]
        out[f"RNA-seq only | {RNA_NAMES[k]}"] = RNA[k]
    for t in TYPES:
        if D["members"][t]:
            out[f"{t} only"] = D["members"][t]
    return out


def make_F(D, names, permute_seed=None):
    from parascape import cluster_all as CA
    blocks = {n: D["blocks"][n] for n in names}
    w = {n: float(D["curated_weights"].get(n.split(":")[-1], 0.0)) or 1.0 for n in names}
    E, rows = CA.embed(blocks, w)
    n = len(D["ids"])
    Ef = np.full((n, E.shape[1]), np.nan, np.float32)
    Ef[rows] = E
    vp = E18.view_pca(blocks)
    for k, Z in vp.items():
        if Z.shape[1] == 1:                       # cosine on one column needs a second axis
            vp[k] = np.c_[Z, np.where(np.isnan(Z[:, 0]), np.nan, 1.0)]
    esm = [x for x in names if x.endswith(":esm")]
    F = {"ids": D["ids"], "blocks": {"esm": blocks[esm[0]]} if esm else {}, "E": E.astype(np.float32), "rows": rows,
         "Efull": Ef, "vpca": vp, "place_pca": None, "ortho_oh": {}}
    return F


def task_list(D):
    t = [(c, lab, "real", 0) for c in configs(D) for lab in D["labels"]]
    base = "all combined | RNA " + RNA_NAMES["d"]
    t += [(base, lab, "shuffled labels", s) for lab in D["labels"] for s in SHUFFLE_SEEDS]
    return t


def tfile(out, t):
    return os.path.join(out, "tasks", "".join(ch if ch.isalnum() else "_" for ch in "_".join(map(str, t))) + ".pkl")


_CACHE = {}


def run_task(out, t):
    path = tfile(out, t)
    if os.path.exists(path):
        return path
    import threadpoolctl
    threadpoolctl.threadpool_limits(1)
    import e0_harness as H
    if "D" not in _CACHE:
        _CACHE["D"] = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    D = _CACHE["D"]
    cfg, lab, arm, seed = t
    key = ("F", cfg)
    if key not in _CACHE:
        _CACHE[key] = make_F(D, configs(D)[cfg])
    F = dict(_CACHE[key])
    y, kind = D["labels"][lab]
    y = np.asarray(y, object).copy()
    train, test = ~D["fin"], D["fin"] & pd.notna(y)
    if arm == "shuffled labels":
        m = train & pd.notna(y)
        y[m] = np.random.default_rng(4242 + seed).permutation(y[m])
    if cfg.startswith("all combined") and cfg.endswith("(current)") and arm == "real":
        F["ortho_oh"] = {lab: E18.onehot(D["ortho"], lab)}
    folds = H.family_folds(D["fam"], 5, 0)
    res, classes = E18.run_split(F, lab, y, train, test, folds, arm, per_view_gbm=False)
    keep = {"stack_all": res["stack_all"]}
    if "ortho" in res:
        keep["ortho"] = res["ortho"]
    pickle.dump({"task": t, "kind": kind, "classes": classes, "res": keep, "train_idx": np.flatnonzero(train),
                 "test_idx": np.flatnonzero(test)}, open(path + ".tmp", "wb"))
    os.replace(path + ".tmp", path)
    return path


def run_tasks(out, jobs, log):
    os.makedirs(os.path.join(out, "tasks"), exist_ok=True)
    D = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    todo = [t for t in task_list(D) if not os.path.exists(tfile(out, t))]
    todo.sort(key=lambda t: t[0])                 # one config per worker stretch keeps its features cached
    log(f"tasks: {len(todo)} on {jobs} workers")
    from joblib import Parallel, delayed
    for i, p in enumerate(Parallel(n_jobs=jobs, backend="loky", batch_size=4, return_as="generator_unordered")(
            delayed(run_task)(out, t) for t in todo)):
        if (i + 1) % 20 == 0 or i + 1 == len(todo):
            log(f"task {i + 1}/{len(todo)}")


# ============================================================================================ scoring
def score_one(d, y):
    """Macro F1/precision/recall on held-out genes, and per-gene calibrated confidence and correctness."""
    from sklearn.isotonic import IsotonicRegression
    classes, kind = d["classes"], d["kind"]
    tr, te = d["train_idx"], d["test_idx"]
    out = {}
    for m, (oof, P) in d["res"].items():
        ytr, yte = y[tr], y[te]
        ok = ~np.isnan(oof).any(axis=1) & pd.notna(ytr)
        if kind == "binary":
            thr = E18.best_threshold(oof[ok][:, -1], ytr[ok] == classes[-1])
            pidx, _ = E18.decide(P, classes, kind, None, thr)
            c_tr, r_tr = oof[ok][:, -1], ytr[ok] == classes[-1]
            c_te, r_te = P[:, -1], yte == classes[-1]
        else:
            prior = np.array([(ytr == c).mean() for c in classes])
            fa = E18.prf(E18.decide(oof[ok], classes, kind, "argmax")[0], ytr[ok], classes, kind)[2]
            fp = E18.prf(E18.decide(oof[ok], classes, kind, "prior", prior=prior)[0], ytr[ok], classes, kind)[2]
            rule = "prior" if fp > fa else "argmax"
            p_tr, c_tr = E18.decide(oof[ok], classes, kind, rule, prior=prior)
            pidx, c_te = E18.decide(P, classes, kind, rule, prior=prior)
            cl = np.array(classes, object)
            r_tr, r_te = cl[p_tr] == ytr[ok], cl[pidx] == yte
        p, r, f = E18.prf(pidx, yte, classes, kind)
        cal = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(c_tr, r_tr.astype(float)).predict(c_te)
        out[m] = {"f1": f, "precision": p, "recall": r, "cal": cal, "right": r_te}
    return out


def score_all(out, log):
    D = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    rows, bins = [], []
    for t in task_list(D):
        p = tfile(out, t)
        if not os.path.exists(p):
            continue
        d = pickle.load(open(p, "rb"))
        cfg, lab, arm, seed = t
        y = np.asarray(D["labels"][lab][0], object)
        for m, s in score_one(d, y).items():
            method = "orthology transfer" if m == "ortho" else (cfg if arm == "real" else f"shuffled labels ({cfg})")
            rows.append({"method": method, "label": lab, "kind": d["kind"], "seed": seed, "f1": s["f1"],
                         "precision": s["precision"], "recall": s["recall"], "test_genes": len(d["test_idx"])})
            b = np.digitize(s["cal"], BINS) - 1
            for k in range(len(BINS) - 1):
                sel = b == k
                bins.append({"method": method, "label": lab, "kind": d["kind"], "seed": seed,
                             "bin": f"{BINS[k]:.1f}-{min(BINS[k + 1], 1):.1f}", "genes": int(sel.sum()),
                             "right": int(s["right"][sel].sum()),
                             "mean_confidence": float(s["cal"][sel].mean()) if sel.any() else np.nan})
    T = pd.DataFrame(rows)
    B = pd.DataFrame(bins)
    T.to_csv(os.path.join(out, "f1_per_label_long.csv"), index=False)
    W = T.groupby(["method", "label"])["f1"].mean().unstack("label")
    W["mean over labels"] = W.mean(axis=1)
    W.sort_values("mean over labels", ascending=False).round(4).to_csv(os.path.join(out, "f1_per_label.csv"))
    S = T.groupby("method")[["f1", "precision", "recall"]].mean().sort_values("f1", ascending=False)
    S.round(4).to_csv(os.path.join(out, "summary.csv"))
    B.to_csv(os.path.join(out, "confidence_bins_long.csv"), index=False)
    P = (B[B["kind"] == "categorical"].groupby(["method", "bin"])[["genes", "right"]].sum().reset_index())
    P["precision"] = P["right"] / P["genes"].where(P["genes"] > 0)
    P.round(4).to_csv(os.path.join(out, "confidence_bins_pooled.csv"), index=False)
    norms = {k: S.loc[f"all combined | RNA {v}", "f1"] for k, v in RNA_NAMES.items() if f"all combined | RNA {v}" in S.index}
    rna_alone = {k: S.loc[f"RNA-seq only | {v}", "f1"] for k, v in RNA_NAMES.items() if f"RNA-seq only | {v}" in S.index}
    best = max(norms, key=norms.get)
    res = {"protocol": __doc__.split("Stages")[0].strip(), "normalisation_all_combined": norms,
           "normalisation_rna_alone": rna_alone, "best_normalisation": best,
           "median_mad_wins": bool(best == "m" and rna_alone.get("m", -1) >= max(rna_alone.values())),
           "summary": S.round(4).reset_index().to_dict("records")}
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1, default=str)
    log(f"normalisation (all combined): {norms}; RNA alone: {rna_alone}; best {best}")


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
