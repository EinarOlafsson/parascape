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

from parascape import gene_graph_dataset as G  # noqa: E402

BUNDLE = os.path.join(G.DEFAULT_OUT, "gene_graph.npz")
ORTHO_MAIN = ("interaction module (STRING, copied by orthology)", "complex (CORUM human, copied by orthology)",
              "KEGG pathway (copied by orthology)", "hyperLOPIT niche (copied by orthology)")


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def all_tasks(gg):
    direct = G.splits(gg, G.training_labels(gg))
    ortho = G.splits(gg, [n for n in ORTHO_MAIN if n in gg.labels], include=("family", "held-out", "shuffled"))
    return direct, ortho


# ============================================================================================ baselines
_W: dict = {}


def _unit(args):
    out, ti, method = args
    from parascape import gene_graph_benchmark as B
    if "gg" not in _W:
        _W["gg"] = G.load(BUNDLE)
        _W["tasks"] = all_tasks(_W["gg"])
    gg = _W["gg"]
    direct, ortho = _W["tasks"]
    task = (direct + ortho)[ti]
    t0 = time.time()
    B.run_all(gg, out, [task], [method], log=lambda *a: None)
    return f"{method} | {task.split} | {task.label}: {time.time() - t0:.0f} s"


def baselines(out, jobs):
    from multiprocessing import get_context

    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    direct, ortho = all_tasks(gg)
    tasks = direct + ortho
    # esm_hgb left out: on the shared box a boosted-tree unit took ~18 worker-minutes, and the
    # ESM-2 / structure arm is answered by esm_logreg (2026-12-11)
    methods = [m for m in B.METHODS_BASE if m != "esm_hgb"] + [f"lp:{k}" for k in sorted(gg.edges)]
    heavy = {"hgb": 0, "infer": 1, "esm_hgb": 2}
    units = sorted([(out, i, m) for i in range(len(tasks)) for m in methods],
                   key=lambda u: heavy.get(u[2], 9))
    log(f"{len(tasks)} tasks x {len(methods)} methods = {len(units)} units, {jobs} workers")
    with get_context("spawn").Pool(jobs) as pool:
        for msg in pool.imap_unordered(_unit, units):
            log(msg)
    open(os.path.join(out, "baselines.DONE"), "w").write(time.ctime() + "\n")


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


# ============================================================================================ score
def score(out):
    from parascape import gene_graph_benchmark as B
    gg = G.load(BUNDLE)
    T = B.score_table(gg, out)
    T.to_csv(os.path.join(out, "scores.csv"), index=False)
    K = B.kept(T, "gt")
    K.to_csv(os.path.join(out, "kept_gt.csv"), index=False)
    G.leakage_audit(gg, G.training_labels(gg) + list(ORTHO_MAIN)).to_csv(
        os.path.join(out, "leakage_audit.tsv"), sep="\t", index=False)
    open(os.path.join(out, "score.DONE"), "w").write(time.ctime() + "\n")
    log(f"scores: {len(T)} rows; graph model kept for {int(K['kept'].sum())} of {len(K)} labels")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("baselines", "gt", "score"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--ablation-seeds", type=int, default=3)
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    if a.stage == "baselines":
        baselines(a.out, a.jobs)
    elif a.stage == "gt":
        gt(a.out, a.seeds, a.ablation_seeds, a.only)
    else:
        score(a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
