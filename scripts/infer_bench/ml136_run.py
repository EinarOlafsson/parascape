"""Ledger item 136: run the gene-network benchmark (baselines, graph transformer, ablations, scores).

Orchestration only; every learner and every number is in the package (`parascape.gene_graph_dataset`,
`gene_graph_benchmark`, `gene_graph_model`). Resumable: one prediction pickle per (method, split, label,
fold, seed) under OUT/preds, skipped when present; each stage writes OUT/<stage>.DONE.

    # baselines (starplast env, CPU)
    python scripts/infer_bench/ml136_run.py baselines --out OUT --jobs 6
    # graph transformer + ablations (toxonet env: PyTorch Geometric, GPU)
    python scripts/infer_bench/ml136_run.py gt --out OUT --seeds 5
    # scores, kept table, leakage audit (starplast env)
    python scripts/infer_bench/ml136_run.py score --out OUT
"""
from __future__ import annotations

import argparse
import os
import pickle
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

import numpy as np  # noqa: E402

from parascape import gene_graph_dataset as G  # noqa: E402

BUNDLE = os.path.join(G.DEFAULT_OUT, "gene_graph.npz")
BUNDLE_V2 = os.path.join(G.DEFAULT_OUT, "gene_graph_cofitv2.npz")   # co-fitness v2 (item 135)
ORTHO_MAIN = ("interaction module (STRING, copied by orthology)", "complex (CORUM human, copied by orthology)",
              "KEGG pathway (copied by orthology)", "hyperLOPIT niche (copied by orthology)")


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def all_tasks(gg, seed=0):
    direct = G.splits(gg, G.training_labels(gg), seed=seed)
    ortho = G.splits(gg, [n for n in ORTHO_MAIN if n in gg.labels], include=("family", "held-out", "shuffled"),
                     seed=seed)
    return direct, ortho


# ============================================================================================ baselines
_W: dict = {}


def _unit(args):
    out, seed, ti, method = args
    from parascape import gene_graph_benchmark as B
    if "gg" not in _W:
        _W["gg"] = G.load(BUNDLE)
    gg = _W["gg"]
    if seed not in _W:
        _W[seed] = all_tasks(gg, seed)
    direct, ortho = _W[seed]
    task = (direct + ortho)[ti]
    if seed and task.split == "dated-forward" and method not in ("infer", "hgb", "logreg"):
        return f"skip {method} dated seed {seed}"
    t0 = time.time()
    B.run_all(gg, out, [task], [method], log=lambda *a: None, seed=seed)
    return f"{method} | {task.split} | {task.label} | seed {seed}: {time.time() - t0:.0f} s"


def baselines(out, jobs, seeds=(0,)):
    """Seed 0: every method; seeds > 0 (fold repeats, PU bags, boosted-tree seeds): Infer, boosted trees,
    logistic regression, ESM-only logistic and the weighted-union label propagation. Cheap units first."""
    from multiprocessing import get_context

    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    direct, ortho = all_tasks(gg)
    n_direct, n_all = len(direct), len(direct) + len(ortho)
    units = []
    for seed in seeds:
        if seed == 0:
            methods = [m for m in B.METHODS_BASE if m != "esm_hgb"] + [f"lp:{k}" for k in sorted(gg.edges)]
        else:
            methods = ["logreg", "esm_logreg", "lp:union", "infer", "hgb"]
        units += [(out, seed, i, m) for i in range(n_all) for m in methods]
    # Infer's seeds matter first where the logistic arm could pass the keep rule (seed-0 logistic AUPRC
    # above Infer's on some split); then boosted trees on the direct labels; orthology labels last.
    cand = set()
    sc = os.path.join(out, "scores.csv")
    if os.path.exists(sc):
        import pandas as pd
        T = pd.read_csv(sc)
        T = T[T["seed"] == 0].pivot_table(index=["label", "split"], columns="method", values="auprc")
        if {"logreg", "infer"} <= set(T.columns):
            cand = set(T.index[T["logreg"] > T["infer"]].get_level_values(0))
    tasks = direct + ortho
    # ML136_FIRST: labels whose Infer seeds are needed first (the ones the logistic arm would be shown for)
    first = [x for x in os.environ.get("ML136_FIRST", "").split("|") if x]

    def cost(u):
        _o, seed, i, m = u
        if m in ("logreg", "esm_logreg", "lp:union") or not seed:
            return (0, seed)
        ortho_ = i >= n_direct
        if m == "infer" and tasks[i].label in first:
            return (0.5, first.index(tasks[i].label), seed)
        if m == "infer" and tasks[i].label in cand:
            return (1 + 2 * ortho_, seed)
        if m == "hgb":
            return (2 + 2 * ortho_, seed)
        return (3 + 2 * ortho_, seed)
    units.sort(key=cost)
    log(f"{len(units)} units over seeds {list(seeds)}, {jobs} workers")
    with get_context("spawn").Pool(jobs) as pool:
        for msg in pool.imap_unordered(_unit, units):
            log(msg)
    open(os.path.join(out, f"baselines_seeds{max(seeds)}.DONE" if len(seeds) > 1 else "baselines.DONE"),
         "w").write(time.ctime() + "\n")


# ============================================================================================ graph transformer
def _have(out, method, tasks, fold, seed):
    from parascape import gene_graph_benchmark as B
    return all(os.path.exists(os.path.join(out, "preds", B.task_key(method, t, fold, seed) + ".pkl")) for t in tasks)


def _save(out, method, res, tasks, fold, seed):
    from parascape import gene_graph_benchmark as B
    os.makedirs(os.path.join(out, "preds"), exist_ok=True)
    for t in tasks:
        r = dict(res[t.label])
        r.pop("P_all", None)
        r.pop("cert_all", None)
        r.update({"method": method, "split": t.split, "label": t.label, "fold": fold, "seed": seed, "kind": t.kind,
                  "type": t.type})
        p = os.path.join(out, "preds", B.task_key(method, t, fold, seed) + ".pkl")
        with open(p + ".tmp", "wb") as fh:
            pickle.dump(r, fh, protocol=4)
        os.replace(p + ".tmp", p)


def _fit(out, gg, method, tasks, fold, seed, **kw):
    from parascape import gene_graph_model as GM
    if _have(out, method, tasks, fold, seed):
        return None
    t0 = time.time()
    res = GM.fit_predict(gg, tasks, seed=seed, log=log, **kw)
    _save(out, method, res, tasks, fold, seed)
    log(f"{method} | {tasks[0].split} | fold {fold} | seed {seed}: {len(tasks)} labels, {time.time() - t0:.0f} s")
    return res


def gt(out, seeds, ablation_seeds, only=None):
    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    direct, ortho = all_tasks(gg)
    groups = {"direct": direct, "orthology": ortho}
    for seed in range(seeds):
        for gname, tasks in groups.items():
            if gname == "orthology" and seed >= ablation_seeds:
                continue
            by_split = {}
            for t in tasks:
                by_split.setdefault(t.split, []).append(t)
            for split, ts in by_split.items():
                if only and split not in only:
                    continue
                if split == "family":
                    folds = {}
                    for t in ts:
                        for f, ft in B.family_tasks(t):
                            folds.setdefault(f, []).append(ft)
                    for f, fts in sorted(folds.items()):
                        _fit(out, gg, "gt", fts, f, seed)
                else:
                    _fit(out, gg, "gt", ts, None, seed)
    open(os.path.join(out, "gt_main.DONE"), "w").write(time.ctime() + "\n")
    held = [t for t in direct if t.split == "held-out"]
    for seed in range(ablation_seeds):
        for layer in sorted(gg.edges):
            _fit(out, gg, f"gt-no-layer:{layer}", held, None, seed, drop_layers=(layer,))
        for view in gg.views:
            _fit(out, gg, f"gt-no-view:{view}", held, None, seed, drop_views=(view,))
        _fit(out, gg, "gt-no-edges", held, None, seed, drop_layers=tuple(gg.edges))
    open(os.path.join(out, "gt.DONE"), "w").write(time.ctime() + "\n")


def gt2(out, seeds, ablation_seeds):
    """Graph transformer v2 (`gene_graph_model.V2`) on the bundle with the v2 co-fitness layer, without the
    compartment layer; seeds redraw the family folds and shuffled labels like the baselines' seeds."""
    from parascape import gene_graph_benchmark as B
    from parascape import gene_graph_model as GM
    gg = G.load(BUNDLE_V2)
    drop = GM.V2_DROP_LAYERS
    for seed in range(seeds):
        direct, ortho = all_tasks(gg, seed)
        for gname, tasks in (("direct", direct), ("orthology", ortho)):
            if gname == "orthology" and seed >= ablation_seeds:
                continue
            by_split = {}
            for t in tasks:
                by_split.setdefault(t.split, []).append(t)
            for split, ts in by_split.items():
                if split == "family":
                    folds = {}
                    for t in ts:
                        for f, ft in B.family_tasks(t):
                            folds.setdefault(f, []).append(ft)
                    for f, fts in sorted(folds.items()):
                        _fit(out, gg, "gt2", fts, f, seed, cfg=GM.V2, drop_layers=drop)
                else:
                    _fit(out, gg, "gt2", ts, None, seed, cfg=GM.V2, drop_layers=drop)
    open(os.path.join(out, "gt2_main.DONE"), "w").write(time.ctime() + "\n")
    held = [t for t in all_tasks(gg, 0)[0] if t.split == "held-out"]
    for seed in range(ablation_seeds):
        _fit(out, gg, "gt2-no-edges", held, None, seed, cfg=GM.V2, drop_layers=tuple(gg.edges))
        _fit(out, gg, "gt2-no-global", held, None, seed, cfg={**GM.V2, "global_attention": False},
             drop_layers=drop)
        _fit(out, gg, "gt2-no-cofitness", held, None, seed, cfg=GM.V2, drop_layers=drop + ("cofitness",))
    open(os.path.join(out, "gt2.DONE"), "w").write(time.ctime() + "\n")


def gt2s(out, seeds):
    """The graph-transformer base of the combined model ("gt2s"): v2 without the global-attention block (its
    ablation lowered AUPRC), with OUT-OF-FOLD predictions over each outer training set (3 inner folds of whole
    gene families, the benchmark's `folds_within`), plus the outer test predictions. Direct labels only."""
    import numpy as np
    from parascape import gene_graph_benchmark as B
    from parascape import gene_graph_model as GM
    gg = G.load(BUNDLE_V2)
    cfg = {**GM.V2, "global_attention": False}
    drop = GM.V2_DROP_LAYERS
    for seed in range(seeds):
        direct, _o = all_tasks(gg, seed)
        groups = {}
        for t in direct:
            for f, ft in (B.family_tasks(t) if t.split == "family" else [(None, t)]):
                groups.setdefault((t.split, f), []).append(ft)
        for (split, f), ts in groups.items():
            keys = [os.path.join(out, "preds", B.task_key("gt2s", t, f, seed) + ".pkl") for t in ts]
            if all(os.path.exists(k) for k in keys):
                continue
            t0 = time.time()
            full = GM.fit_predict(gg, ts, seed=seed, cfg=cfg, drop_layers=drop, log=lambda *a: None)
            oof = {t.label: np.full((int((t.train & (t.y != None)).sum()), len(full[t.label]["classes"])), np.nan)  # noqa: E711
                   for t in ts}
            for k in range(3):
                inner = []
                for t in ts:
                    fo = B.folds_within(gg, t.train, seed=7 + seed)
                    inner.append(G.Task(t.split, t.label, t.y, t.kind, t.train & (fo != k), t.train & (fo == k),
                                        t.cols, t.layers, t.pu, t.positive, None, t.type))
                res = GM.fit_predict(gg, inner, seed=seed, cfg=cfg, drop_layers=drop, log=lambda *a: None)
                for t, it in zip(ts, inner):
                    tr_idx = full[t.label]["train_idx"]
                    pos = {g: i for i, g in enumerate(tr_idx)}
                    r = res[t.label]
                    P = B._align(r["P"], r["classes"], full[t.label]["classes"])
                    for i, g in enumerate(r["test_idx"]):
                        if g in pos:
                            oof[t.label][pos[g]] = P[i]
            for t, key in zip(ts, keys):
                r = dict(full[t.label])
                r.pop("P_all", None)
                r.pop("cert_all", None)
                r["oof"] = oof[t.label]
                r.update({"method": "gt2s", "split": t.split, "label": t.label, "fold": f, "seed": seed,
                          "kind": t.kind, "type": t.type})
                with open(key + ".tmp", "wb") as fh:
                    pickle.dump(r, fh, protocol=4)
                os.replace(key + ".tmp", key)
            log(f"gt2s | {split} | fold {f} | seed {seed}: {len(ts)} labels, {time.time() - t0:.0f} s")
    open(os.path.join(out, "gt2s.DONE"), "w").write(time.ctime() + "\n")


def xgb_units(out, seeds):
    """The XGBoost arm on every task and seed (device from ML136_XGB_DEVICE)."""
    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    for seed in range(seeds):
        d, o = all_tasks(gg, seed)
        for t in d + o:
            t0 = time.time()
            B.run_all(gg, out, [t], ["xgb"], log=lambda *a: None, seed=seed)
            log(f"xgb | {t.split} | {t.label} | seed {seed}: {time.time() - t0:.0f} s")
    open(os.path.join(out, "xgb.DONE"), "w").write(time.ctime() + "\n")


def stack(out):
    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    B.run_stacks(gg, out, log=log)
    open(os.path.join(out, "stack.DONE"), "w").write(time.ctime() + "\n")


def _review_unit(args):
    out, seed, label, split, method = args
    from parascape import gene_graph_benchmark as B
    if "gg" not in _W:
        _W["gg"] = G.load(BUNDLE)
    gg = _W["gg"]
    key = ("review", seed)
    if key not in _W:
        names = G.training_labels(gg) + [n for n in ORTHO_MAIN if n in gg.labels]
        _W[key] = G.splits(gg, names, include=("family", "held-out", "shuffled", "dated-forward", "study-holdout"),
                           seed=seed)
    task = next(t for t in _W[key] if t.label == label and t.split == split)
    t0 = time.time()
    B.run_all(gg, out, [task], [method], log=lambda *a: None, seed=seed)
    return f"{method} | {split} | {label} | seed {seed}: {time.time() - t0:.0f} s"


def review(out, jobs, seeds):
    """Literature-review arms 1-5 on every task and seed, plus the study-bias holdout for the main learners
    (logistic, ESM-logistic, label propagation every seed; Infer and boosted trees seed 0)."""
    from multiprocessing import get_context

    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    names = G.training_labels(gg) + [n for n in ORTHO_MAIN if n in gg.labels]
    tasks = G.splits(gg, names, include=("family", "held-out", "shuffled", "dated-forward", "study-holdout"))
    units = []
    for seed in range(seeds):
        for t in tasks:
            for m in B.REVIEW_METHODS:
                units.append((out, seed, t.label, t.split, m))
            if t.split == "study-holdout":
                for m in ("logreg", "esm_logreg", "lp:union") + (("infer", "hgb") if seed == 0 else ()):
                    units.append((out, seed, t.label, t.split, m))
    heavy = {"infer": 2, "hgb": 2, "lr_adj_feat": 1}
    units.sort(key=lambda u: (heavy.get(u[4], 0), u[1]))
    log(f"review: {len(units)} units, {jobs} workers")
    # a process pool that FAILS when a worker dies (an out-of-memory kill), so the chain's retry resumes from
    # the stored predictions -- multiprocessing.Pool would wait for the lost unit forever (2026-12-12)
    from concurrent.futures import ProcessPoolExecutor, as_completed
    with ProcessPoolExecutor(jobs, mp_context=get_context("spawn")) as ex:
        for fut in as_completed([ex.submit(_review_unit, u) for u in units]):
            log(fut.result())
    open(os.path.join(out, "review.DONE"), "w").write(time.ctime() + "\n")


def cofit(out, seeds):
    """Literature-review item 8: the co-fitness preprocessing variants as their own edge layers, scored by
    label propagation and by edges-as-logistic-features (one layer at a time) on the direct labels."""
    import pandas as pd
    from dataclasses import replace

    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    var = os.path.join(G.DEFAULT_OUT, "gene_graph_cofitvar.npz")
    if not os.path.exists(var):
        nodes = pd.read_parquet(os.path.join(os.environ.get("PARASCAPE_CACHE", ""), "nodes.parquet"))
        layers = G.cofitness_variants(gg, nodes, log=log)
        ly = dict(gg.layer_year)
        ly.update({k: np.nan for k in layers})
        G.save(replace(gg, edges={**gg.edges, **layers}, layer_year=ly), var)
    gv = G.load(var)
    names = [k for k in gv.edges if k.startswith("cofit_")] + ["cofitness"]
    for seed in range(seeds):
        tasks = G.splits(gv, G.training_labels(gv), include=("family", "held-out", "shuffled"), seed=seed)
        B.run_all(gv, out, tasks, [f"lp:{n}" for n in names], log=lambda *a: None, seed=seed)
        log(f"cofit seed {seed} done")
    open(os.path.join(out, "cofit.DONE"), "w").write(time.ctime() + "\n")


def mofa(out):
    """Item 11, step 1 (env ml136-tabpfn, which has mofapy2): MOFA+ factors -> OUT/mofa_factors.npy."""
    import numpy as np
    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    np.save(os.path.join(out, "mofa_factors.npy"), B.mofa_factors(gg))
    log("MOFA+ factors written")


def gene_map(out):
    """Item 11, step 2 (starplast): both maps clustered and scored -> OUT/gene_map_compare.csv."""
    import numpy as np
    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    T = B.map_partitions(gg, np.load(os.path.join(out, "mofa_factors.npy")))
    T.to_csv(os.path.join(out, "gene_map_compare.csv"), index=False)
    open(os.path.join(out, "gene_map.DONE"), "w").write(time.ctime() + "\n")
    log(T.groupby("map")[["mean recovery F1", "largest cluster share", "clusters"]].mean().to_string())


def tabpfn_units(out, seeds):
    """Item 7 (env ml136-tabpfn, GPU): TabPFN on every task and seed it supports."""
    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    for seed in range(seeds):
        d, o = all_tasks(gg, seed)
        for t in d + o:
            t0 = time.time()
            B.run_all(gg, out, [t], ["tabpfn"], log=lambda *a: None, seed=seed)
            log(f"tabpfn | {t.split} | {t.label} | seed {seed}: {time.time() - t0:.0f} s")
    open(os.path.join(out, "tabpfn.DONE"), "w").write(time.ctime() + "\n")


# ============================================================================================ score
def score(out):
    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    T = B.score_table(gg, out)
    T.to_csv(os.path.join(out, "scores.csv"), index=False)
    K = B.kept(T, "gt")
    K.to_csv(os.path.join(out, "kept_gt.csv"), index=False)
    import pandas as pd
    methods = [m for m in ("logreg", "xgb", "gt2", "gt2s", "gt", "hgb", "lp:union", "esm_logreg")
               if m in set(T["method"])]
    pd.concat([B.kept(T, m).assign(method=m) for m in methods]).to_csv(
        os.path.join(out, "kept_all_methods.csv"), index=False)
    stacks = [m for m in B.STACK_METHODS if m in set(T["method"])]
    if stacks:
        pd.concat([B.kept_vs_best(T, m).assign(method=m) for m in stacks]).to_csv(
            os.path.join(out, "kept_stack.csv"), index=False)
        for m in stacks:                       # which base methods each combiner leans on, per label
            B.stack_weights(out, m, "held-out").to_csv(os.path.join(out, f"weights_{m}.csv"))
        B.method_summary(T, G.training_labels(gg)).to_csv(os.path.join(out, "review_method_summary.csv"),
                                                          index=False)
    G.leakage_audit(gg, G.training_labels(gg) + list(ORTHO_MAIN)).to_csv(
        os.path.join(out, "leakage_audit.tsv"), sep="\t", index=False)
    open(os.path.join(out, "score.DONE"), "w").write(time.ctime() + "\n")
    log(f"scores: {len(T)} rows; graph model kept for {int(K['kept'].sum())} of {len(K)} labels")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("baselines", "gt", "gt2", "gt2s", "xgb", "stack", "review", "cofit", "mofa", "gene_map", "tabpfn", "score"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--ablation-seeds", type=int, default=3)
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    if a.stage == "baselines":
        baselines(a.out, a.jobs, tuple(range(a.seeds)) if a.seeds > 1 else (0,))
    elif a.stage == "gt":
        gt(a.out, a.seeds, a.ablation_seeds, a.only)
    elif a.stage == "gt2":
        gt2(a.out, a.seeds, a.ablation_seeds)
    elif a.stage == "gt2s":
        gt2s(a.out, a.seeds)
    elif a.stage == "xgb":
        xgb_units(a.out, a.seeds)
    elif a.stage == "stack":
        stack(a.out)
    elif a.stage == "review":
        review(a.out, a.jobs, a.seeds)
    elif a.stage == "cofit":
        cofit(a.out, a.seeds)
    elif a.stage == "mofa":
        mofa(a.out)
    elif a.stage == "gene_map":
        gene_map(a.out)
    elif a.stage == "tabpfn":
        tabpfn_units(a.out, a.seeds)
    else:
        score(a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
