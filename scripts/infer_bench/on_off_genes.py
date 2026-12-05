"""Item 122: genes present in only one condition (on/off). Three fixes, chosen on development genes, graded on
untouched gene families against the current default and the shuffled-label control.

Einar 2026-12-05: "Log 2 doesn't capture that which is only in one condition, how is that handled?" -> "All three,
tested". The fixes (one implementation each, in the modules):

  presence   per study and condition, detected yes / no, centred within the study, as add-on views
             (`expression_views.presence` for the RNA-seq runs, TPM >= 1 in the condition mean;
             `ms_genes.presence_view` for the MS re-search conditions); they never decide which genes are placed;
  censored   the MS re-search columns (msu_*) filled below the lowest detected value of the column
             (`cluster_all.censored_fill`, Perseus-style) instead of with the median; protein amounts are at weight
             0 in the default, so this arm puts them at 1 and is compared with protein amounts at 1, median fill;
  specific   the RNA gene filter also keeps genes that its study rule or its flatness rule drops when their tau over
             the condition means is high (`expression_views.gene_filter(specific_tau=...)`); with 133 studies the
             flatness rule is the one that drops genes switched on in a few of the ~750 conditions.

Every arm clusters the SAME genes (the genes the current default places; `cluster_all(universe=...)`), so the
universe never moves with a downstream choice; the number each arm would place by itself is reported.

Stage 1 (development genes only: the three inner family folds of the development split, seeds 0-1): presence
weight, tau threshold; largest cluster <= 10 % of genes. Stage 2 (untouched families, E7 final split, seeds 0-4):
current; + presence; protein amounts at 1 (median fill, the reference for the next); + MS censored fill;
+ RNA specific genes; all three. Read-outs: mean recovery F1, precision and recall over the 11 labels
(`infer_benchmark.score_prf`), largest-cluster share, clusters; the same partitions scored on labels permuted among
their labelled genes. Positive control: known stage-restricted genes (bradyzoite, sexual / oocyst) -- placed,
RNA view present, cluster, and how often members of one group share a cluster against chance; and the genes the
chosen tau filter rescues (rescued_genes.csv), the same way.

    python scripts/infer_bench/on_off_genes.py --out DIR [--pilot]
"""
from __future__ import annotations

import argparse
import json
import os
import resource
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

PRESENCE_WEIGHTS = (0.25, 0.5, 1.0, 2.0)
TAUS = (0.8, 0.9, 0.95, 0.98)
DEV_SEEDS = (0, 1)
STAGE_GENES = {
    "bradyzoite": {"TGME49_259020": "BAG1", "TGME49_291040": "LDH2", "TGME49_268860": "ENO1",
                   "TGME49_253330": "BPK1", "TGME49_320190": "SRS9", "TGME49_270240": "MAG1",
                   "TGME49_264660": "CST1", "TGME49_200385": "BFD1"},
    "sexual / oocyst": {"TGME49_285940": "HAP2", "TGME49_204420": "OWP1", "TGME49_209610": "OWP2",
                        "TGME49_268310": "OWP3", "TGME49_237800": "GRA11B"},
}


def peak_gb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


def cfg_key(cfg: dict) -> str:
    return json.dumps(cfg, sort_keys=True)


CURRENT = {"presence": 0.0, "protein": 0.0, "censored": False, "tau": None}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    from parascape import cluster_all as CA
    from parascape import expression_views as EV
    from parascape import infer_benchmark as IB
    from parascape import ms_genes as MG
    t0 = time.time()

    def log(m):
        print(f"[{time.time() - t0:6.0f}s {peak_gb():5.1f} GB] {m}", flush=True)

    ctx = IB.BenchmarkContext(log)
    ids = ctx.ids
    rna = os.path.join(IB.release_dir(), "rnaseq")
    ctl = EV.control_columns(ctx.cond, EV._read(IB.decisions_file()), EV._read(os.path.join(rna, "sample_design.tsv")))
    pres = {"rna_presence": EV.as_view(*EV.presence(ctx.C, ctx.cond), ids)}
    msp = MG.presence_view(ids)
    if msp is not None:
        pres["ms_presence"] = msp
    stats = {"presence_columns": {v: int(CA._unpack(x)[0].shape[1]) for v, x in pres.items()},
             "genes_kept_current": int(ctx.gf["keep"].sum())}
    ev_tau, gfs = {}, {}
    for tau in (TAUS[:1] if args.pilot else TAUS):
        gf = EV.gene_filter(ctx.C, ctx.cond, specific_tau=tau)
        gfs[tau] = gf
        reps = EV.representations(ctx.M, ctx.R, ctx.C, ctx.cond, gf.index[gf["keep"]], ctl)
        ev_tau[tau] = {"rna_contrasts": EV.as_view(*reps["c"], ids)}
        stats[f"genes_kept_tau_{tau}"] = int(gf["keep"].sum())
        stats[f"genes_added_tau_{tau}"] = int(gf["specific"].sum())
        del reps
        log(f"tau {tau}: {int(gf['specific'].sum())} specific genes added to {int(ctx.gf['keep'].sum())}")
    del ctx.M
    pd.concat({str(k): v for k, v in gfs.items()}, axis=1).to_parquet(os.path.join(args.out, "gene_filter_tau.parquet"))

    def arm(cfg: dict, seed: int, universe=None, read=False):
        extras = {**ctx.extra, **(ev_tau[cfg["tau"]] if cfg["tau"] is not None else ctx.ev)}
        w = ctx.weights()
        if cfg["protein"]:
            w["protein_abundance"] = cfg["protein"]
        if cfg["presence"]:
            extras.update(pres)
            w.update({v: cfg["presence"] for v in pres})
        missing = {"protein_abundance": "censored"} if cfg["censored"] else {}
        if read:                                           # the genes this arm would place by itself
            _u, _x, _w, _b, _E, rows = CA._prepare(ctx.nodes, "all", w, extras, ctx.drop, (), ctx.cfg["min_cover"],
                                                   lambda *_a: None, missing, False, None, seed)
            return len(rows), {v: len(c) for v, c in _u.items()}
        return CA.cluster_all(ctx.nodes, weights=w, extras=extras, exclude=ctx.drop, min_cover=ctx.cfg["min_cover"],
                              labels={}, seed=seed, expression=(), missing=missing, universe=universe)

    t = time.time()
    base = arm(CURRENT, 0)
    universe = base.partition >= 0
    stats["universe_genes"] = int(universe.sum())
    log(f"current seed 0: {int(universe.sum())} genes placed, {time.time() - t:.0f}s")
    if args.pilot:
        t = time.time()
        r = arm({"presence": 0.5, "protein": 1.0, "censored": True, "tau": TAUS[0]}, 0, universe)
        log(f"all-three pilot run {time.time() - t:.0f}s; {IB.score_prf(r.partition, ctx.labels, ctx.dev, ctx.fin)}")
        json.dump({**stats, "peak_gb": peak_gb()}, open(os.path.join(args.out, "pilot.json"), "w"), indent=1)
        return 0

    path = os.path.join(args.out, "runs.parquet")
    rows = pd.read_parquet(path).to_dict("records") if os.path.exists(path) else []
    done = {(r["stage"], r["cfg"], r["seed"]) for r in rows}
    parts = {}
    ppath = os.path.join(args.out, "partitions.npz")
    if os.path.exists(ppath):
        z = np.load(ppath, allow_pickle=True)
        parts = {k: z[k] for k in z.files if k != "gene_id"}

    def shuffled(seed):
        out = {}
        for i, (name, (y, kind)) in enumerate(ctx.labels.items()):
            y = y.copy()
            ok = pd.notna(y)
            y[ok] = np.random.default_rng(7000 + 31 * seed + i).permutation(y[ok])
            out[name] = (y, kind)
        return out

    def record(stage, name, cfg, seed):
        key = cfg_key(cfg)
        if (stage, key, seed) in done:
            return
        t = time.time()
        part = arm(cfg, seed, universe).partition
        on = part[part >= 0]
        row = {"stage": stage, "arm": name, "cfg": key, "seed": seed, "clustered": int(len(on)),
               "clusters": int(len(np.unique(on))), "seconds": round(time.time() - t)}
        if stage == "dev":
            sc = [IB.score_prf(part, ctx.labels, *ctx.folds[f]) for f in range(3)]
            row.update({k: float(np.mean([s[k] for s in sc])) for k in ("f1", "precision", "recall", "largest")})
        else:
            s = IB.score_prf(part, ctx.labels, ctx.dev, ctx.fin)
            sh = IB.score_prf(part, shuffled(seed), ctx.dev, ctx.fin)
            row.update({k: s[k] for k in ("f1", "precision", "recall", "largest")})
            row.update({f"{k}_shuffled": sh[k] for k in ("f1", "precision", "recall")})
            row.update({f"f1:{k}": v for k, v in s["per_label"].items()})
            parts[f"{name}|{seed}"] = part.astype(np.int32)
            np.savez_compressed(ppath, gene_id=ids, **parts)
        rows.append(row)
        done.add((stage, key, seed))
        pd.DataFrame(rows).to_parquet(path, index=False)
        log(f"{stage} {name} seed {seed}: F1 {row['f1']:.4f} precision {row['precision']:.4f} "
            f"largest {row['largest']:.3f} ({row['seconds']}s)")

    # ---- stage 1: development genes only
    dev_cfgs = [("current", CURRENT)]
    dev_cfgs += [(f"presence w{w}", {**CURRENT, "presence": w}) for w in PRESENCE_WEIGHTS]
    dev_cfgs += [(f"specific tau {t}", {**CURRENT, "tau": t}) for t in TAUS]
    dev_cfgs += [("protein 1 median", {**CURRENT, "protein": 1.0}),
                 ("protein 1 censored", {**CURRENT, "protein": 1.0, "censored": True})]
    for seed in DEV_SEEDS:
        for name, cfg in dev_cfgs:
            record("dev", name, cfg, seed)
    D = pd.DataFrame([r for r in rows if r["stage"] == "dev"]).groupby("arm")[["f1", "precision", "largest"]].mean()
    D.to_csv(os.path.join(args.out, "dev_summary.csv"))
    ok = D[D["largest"] <= 0.10]

    def best(prefix):
        c = ok[ok.index.str.startswith(prefix)]
        return c["f1"].idxmax()
    w_best = float(best("presence w").split("w")[-1])
    tau_best = float(best("specific tau").split()[-1])
    chosen = {"presence_weight": w_best, "tau": tau_best}
    log(f"chosen on development genes: {chosen}\n{D.round(4).to_string()}")

    # ---- stage 2: untouched gene families
    final = [("current", CURRENT),
             ("+ presence", {**CURRENT, "presence": w_best}),
             ("protein amounts at 1, median fill", {**CURRENT, "protein": 1.0}),
             ("+ MS censored fill (protein amounts at 1)", {**CURRENT, "protein": 1.0, "censored": True}),
             ("+ RNA specific genes", {**CURRENT, "tau": tau_best}),
             ("all three", {"presence": w_best, "protein": 1.0, "censored": True, "tau": tau_best})]
    for seed in range(args.seeds):
        for name, cfg in final:
            record("final", name, cfg, seed)
    T = pd.DataFrame([r for r in rows if r["stage"] == "final"])
    cur = T[T["arm"] == "current"].set_index("seed")["f1"]
    summ = []
    for name, cfg in final:
        a = T[T["arm"] == name].set_index("seed")
        diff = (a["f1"] - cur.reindex(a.index)).to_numpy()
        n_native, views = arm(cfg, 0, read=True)
        summ.append({"arm": name, "seeds": len(a), "f1": a["f1"].mean(), "f1_sd": a["f1"].std(ddof=1),
                     "precision": a["precision"].mean(), "precision_sd": a["precision"].std(ddof=1),
                     "recall": a["recall"].mean(), "largest": a["largest"].mean(), "clusters": a["clusters"].mean(),
                     "f1_shuffled": a["f1_shuffled"].mean(), "precision_shuffled": a["precision_shuffled"].mean(),
                     "f1_minus_current": float(np.mean(diff)),
                     "f1_minus_current_sd": float(np.std(diff, ddof=1)) if len(diff) > 1 else np.nan,
                     "genes_clustered": int(a["clustered"].iloc[0]), "genes_placed_by_itself": int(n_native),
                     "protein_columns": int(views.get("protein_abundance", 0))})
    S = pd.DataFrame(summ)
    S.to_csv(os.path.join(args.out, "summary.csv"), index=False)
    log("\n" + S.round(4).to_string(index=False))

    # ---- positive control: stage-restricted genes
    idx = {g: i for i, g in enumerate(ids)}
    sd_cols = ["studies_expressed", "tau", "keep"]
    gf = gfs[tau_best]
    rescued = [g for g in gf.index[gf["specific"]] if g in idx]
    groups = {**STAGE_GENES, "rescued by the tau filter": {g: g for g in rescued}}
    prod = ctx.nodes.set_index("gene_id")["product"] if "product" in ctx.nodes else pd.Series(dtype=str)
    resc = gf.loc[rescued, ["studies_expressed", "tau", "sd"]].assign(product=prod.reindex(rescued).to_numpy())
    for name, _cfg in final:
        part = parts[f"{name}|0"]
        resc[f"{name}: cluster"] = part[[idx[g] for g in rescued]]
    resc.to_csv(os.path.join(args.out, "rescued_genes.csv"))
    ctrl = []
    for name, _cfg in final:
        for seed in range(args.seeds):
            part = parts[f"{name}|{seed}"]
            on = part[part >= 0]
            chance = float((np.bincount(on) ** 2).sum() / len(on) ** 2)
            for group, genes in groups.items():
                gi = [idx[g] for g in genes if g in idx]
                pg = part[gi]
                placed = pg[pg >= 0]
                pairs = len(placed) * (len(placed) - 1) / 2
                same = sum(int(c * (c - 1) / 2) for c in np.bincount(placed)) if len(placed) else 0
                ctrl.append({"arm": name, "seed": seed, "group": group, "genes": len(gi), "placed": int(len(placed)),
                             "pairs_together": same / pairs if pairs else np.nan, "chance": chance})
    C = pd.DataFrame(ctrl)
    C.to_csv(os.path.join(args.out, "stage_controls.csv"), index=False)
    per_gene = []
    for group, genes in STAGE_GENES.items():
        for g, sym in genes.items():
            if g not in idx:
                continue
            i = idx[g]
            row = {"group": group, "gene": g, "symbol": sym,
                   **{f"filter:{c}": (gf.loc[g, c] if g in gf.index else np.nan) for c in sd_cols},
                   "kept_now": bool(ctx.gf.loc[g, "keep"]) if g in ctx.gf.index else False,
                   "rna_presence_switches": float(np.nansum(np.abs(CA._unpack(pres["rna_presence"])[0][i])) > 0)}
            for name, _cfg in final:
                part = parts[f"{name}|0"]
                c = part[i]
                mates = [STAGE_GENES[group][h] for h in genes if h != g and h in idx and part[idx[h]] == c and c >= 0]
                row[f"{name}: cluster size"] = int((part == c).sum()) if c >= 0 else 0
                row[f"{name}: same-group mates"] = ", ".join(mates)
            per_gene.append(row)
    pd.DataFrame(per_gene).to_csv(os.path.join(args.out, "stage_genes.csv"), index=False)
    json.dump({**stats, "chosen": chosen, "peak_gb": peak_gb(), "seconds": round(time.time() - t0)},
              open(os.path.join(args.out, "results.json"), "w"), indent=1, default=float)
    log("\n" + C.groupby(["group", "arm"])[["placed", "pairs_together", "chance"]].mean().round(3).to_string())
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
