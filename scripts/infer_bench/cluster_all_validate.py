"""Validate "cluster all information" (parascape/cluster_all.py) against E15 on untouched gene families.

Einar 2026-11-30: cluster on all the information. Required before it ships: on the untouched gene
families of the E7 final split, the all-information clustering recovers the known labels at least
as well as E15's chosen strategy (mean F1 0.30); with and without the columns new in data
0.0.14/0.0.15 (msu_*, n_pulldown_partners; the lit_* and STRING/CORUM columns are labels and never
features); and a shuffled-label control.

Protocol, the E15 readout unchanged (`e15_global_search.score`, `e11_optimize.recovery_f1`): clusters
enriched (hypergeometric, BH q < 0.05) for a class among development genes call it; macro F1 on the
untouched genes; mean over the 11 E15 labels. Every column circular for ANY label is kept out of every
arm (the union E15 applies, recomputed over the all-information views: the place view and lopit
columns, the cell-cycle columns, each label's own dataset). Arms:

  E8 reference, E10 default       the earlier map clustering and the benchmark default before E15, seeds 0-2;
  E15 chosen                       the E15 strategy on its own views (data 0.0.13.1), seeds 0-2;
  all information, without new     cluster_all on data 0.0.13.1, seeds 0-2;
  all information, with new        cluster_all on data 0.0.15.0, seeds 0-2;
  ... protein amounts at weight 1  both data versions again with protein_abundance weighted 1 (E15 gave
                                   it 0, which also zeroes the new msu_* columns), seed 0;
  relevant views, with new         cluster_all(views="relevant"), seed 0;
  shuffled labels                  each label permuted among its labelled genes (5 seeds), scored on the
                                   seed-0 partitions of E15 and of all information with new data.

Run with PARASCAPE_CACHE at data 0.0.13.1 (E15's data, so its labels and views are E15's own):

    PARASCAPE_CACHE=.../data-0.0.13.1-hostslots python scripts/infer_bench/cluster_all_validate.py --out DIR
    python scripts/infer_bench/cluster_all_validate.py --out DIR --figure   # the figure only

Writes results.json, summary.csv, per_label.csv, partitions.npz (every arm and seed), embeddings_seed0.npz
(E8/E10/E15 profiles) and the all-information run of seed 0 (pickle) that fig_cluster_all.py draws from.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import textwrap
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

NEW_NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
FIG_OUT = "/media/carruthers/mnt2/parascape/cluster_all_fig"
E15_FINAL = "/media/carruthers/mnt2/parascape/infer_bench/e15_2026_11_28/real/final.json"


def circular(nodes, IM, L, names):
    from parascape import cluster_all as CA
    views = CA.feature_views(nodes)
    drop = set()
    for name in names:
        drop |= set(IM.exclusions(L[name][2], views))
    return drop


def run(args):
    import e15_global_search as E15
    from parascape import cluster_all as CA
    H = E15.H
    nodes13, views, extra, labels, D, dev, fin, folds, vn = ctx = E15.setup(False)
    _n, _v, _e, L = H.load()
    import e1_information as E1
    L.update(E1.added_labels(_n))
    nodes15 = pd.read_parquet(NEW_NODES)
    assert (nodes15["gene_id"].to_numpy() == nodes13["gene_id"].to_numpy()).all(), "gene order differs"
    new_cols = [c for c in nodes15.columns if c not in nodes13.columns]
    cfg = max(json.load(open(E15_FINAL))["finalists"], key=lambda d: d["score"])["cfg"]
    drop13 = circular(nodes13, H.IM, L, E15.LABELS)
    drop15 = circular(nodes15, H.IM, L, E15.LABELS)
    out_path = os.path.join(args.out, "results.json")
    res = json.load(open(out_path)) if os.path.exists(out_path) else {"arms": {}}
    res.update({"new_columns": new_cols, "e15_cfg": cfg, "circular_left_out": sorted(drop15),
                "new_columns_used": sorted(set(new_cols) & {c for cols in CA.feature_views(nodes15, drop15).values()
                                                             for c in cols})})
    parts = {}

    def record(arm, seed, full, extra_info=None):
        m, per, largest = E15.score(full, labels, dev, fin)
        res["arms"].setdefault(arm, {})[str(seed)] = {"mean_f1": m, "per_label": per, "largest": largest,
                                                      "groups": int(len(np.unique(full[full >= 0]))),
                                                      "clustered": int((full >= 0).sum()), **(extra_info or {})}
        json.dump(res, open(out_path, "w"), indent=1, default=float)
        print(f"{arm} seed {seed}: mean F1 {m:.4f} largest {largest:.3f}", flush=True)

    def all_info(nodes, drop, seed, keep=False, **kw):
        t = time.time()
        # The first all-information default (before cluster_all_select.py): every column measured in
        # >= 50 genes, untested kinds at weight 1, the published expression columns.
        w = {**{k: 1.0 for k in ("modification", "domain", "structure_measured", "host_response", "phenotype",
                                 "place")}, **kw.pop("weights", {})}
        r = CA.cluster_all(nodes, extras=extra, exclude=drop, labels=None if keep else {}, seed=seed,
                           min_cover=0.0, expression=(), weights=w, **kw)
        if keep:                                   # the figure reads this run (J, K and the candidates)
            import pickle
            pickle.dump(r, open(os.path.join(args.out, "all_information_with_new_seed0.pkl"), "wb"))
        return r.partition, {"seconds": round(time.time() - t), "views": {v: len(c) for v, c in r.views.items()},
                             "weights": r.weights}

    # E8 reference: the previous map clustering (uniform weights, PCA 30, 15 neighbours, Louvain 0.5);
    # E10 default: the benchmark default before E15 (uniform weights, whitened, 15 neighbours, resolution 4).
    refs = {"E8 reference": {**cfg, "weights": {v: 1.0 for v in vn}, "pca": 30, "whiten": False, "metric": "cosine",
                             "knn": 15, "method": "louvain", "resolution": 0.5, "consensus": 1},
            "E10 default": {**cfg, "weights": {v: 1.0 for v in vn}, "pca": 0, "whiten": True, "metric": "cosine",
                            "knn": 15, "method": "louvain", "resolution": 4.0, "consensus": 5},
            "E15 chosen": cfg}
    emb = {}
    for name, c in refs.items():
        E, rows = E15.embed(D, nodes13, views, extra, c)
        emb[f"{name}|E"], emb[f"{name}|rows"] = E.astype(np.float32), rows
    for seed in range(args.seeds):
        for name, c in refs.items():
            full = E15.partition(D, nodes13, views, extra, c, seed)
            parts[(name, seed)] = full
            record(name, seed, full)
        for arm, nodes, drop in (("all information, without new data", nodes13, drop13),
                                 ("all information, with new data", nodes15, drop15)):
            full, info = all_info(nodes, drop, seed, keep=(seed == 0 and "with new" in arm))
            parts[(arm, seed)] = full
            record(arm, seed, full, info)
    np.savez_compressed(os.path.join(args.out, "partitions.npz"),
                        gene_id=nodes13["gene_id"].astype(str).to_numpy(),
                        **{f"{k[0]}|{k[1]}": v for k, v in parts.items()})
    np.savez_compressed(os.path.join(args.out, "embeddings_seed0.npz"), **emb)
    for arm, nodes, drop in (("all information, without new data, protein amounts at weight 1", nodes13, drop13),
                             ("all information, with new data, protein amounts at weight 1", nodes15, drop15)):
        full, info = all_info(nodes, drop, 0, weights={"protein_abundance": 1.0})
        record(arm, 0, full, info)
    full, info = all_info(nodes15, drop15, 0, views="relevant")
    record("relevant views, with new data", 0, full, info)

    # shuffled-label control: the same partitions, every label permuted among its labelled genes
    for arm in ("E15 chosen", "all information, with new data"):
        full = parts[(arm, 0)]
        rows = []
        for b in range(5):
            sh = {}
            for i, (name, (y, kind)) in enumerate(labels.items()):
                y = y.copy()
                ok = pd.notna(y)
                y[ok] = np.random.default_rng(7000 + 31 * b + i).permutation(y[ok])
                sh[name] = (y, kind)
            m, per, _l = E15.score(full, sh, dev, fin)
            rows.append(per)
        per = {k: float(np.nanmean([r[k] for r in rows])) for k in rows[0]}
        res["arms"].setdefault(f"shuffled labels ({arm})", {})["0"] = {
            "mean_f1": float(np.nanmean(list(per.values()))), "per_label": per, "shuffles": 5}
        print(f"shuffled ({arm}): {res['arms'][f'shuffled labels ({arm})']['0']['mean_f1']:.4f}", flush=True)
    json.dump(res, open(out_path, "w"), indent=1, default=float)
    summary(res, args.out)


def summary(res, out):
    rows = []
    for arm, seeds in res["arms"].items():
        m = [s["mean_f1"] for s in seeds.values()]
        rows.append({"arm": arm, "seeds": len(m), "mean_f1": np.mean(m), "sd": np.std(m, ddof=1) if len(m) > 1 else np.nan,
                     "largest_cluster": np.mean([s.get("largest", np.nan) for s in seeds.values()]),
                     "clusters": np.mean([s.get("groups", np.nan) for s in seeds.values()])})
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(out, "summary.csv"), index=False)
    print(t.round(4).to_string(index=False))
    per = []
    for arm, seeds in res["arms"].items():
        for lab in next(iter(seeds.values()))["per_label"]:
            per.append({"arm": arm, "label": lab, "f1": np.nanmean([s["per_label"][lab] for s in seeds.values()]),
                        "sd": np.nanstd([s["per_label"][lab] for s in seeds.values()], ddof=1)
                        if len(seeds) > 1 else np.nan})
    pd.DataFrame(per).to_csv(os.path.join(out, "per_label.csv"), index=False)


def figure(out, fig_out=FIG_OUT):
    """Class recovery F1 per label on untouched gene families: E15 against all information, and the control."""
    sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")
    import spacr_figstyle as sfs
    sfs.apply_style()
    os.makedirs(fig_out, exist_ok=True)
    per = pd.read_csv(os.path.join(out, "per_label.csv"))
    summ = pd.read_csv(os.path.join(out, "summary.csv")).set_index("arm")
    arms = [("shuffled labels (all information, with new data)", "shuffled labels (control)", sfs.CONTROL),
            ("E15 chosen", "E15 strategy", sfs.MAGENTA),
            ("all information, without new data", "all information, data 0.0.13", "#8CCFBF"),
            ("all information, with new data", "all information, data 0.0.15", sfs.TEAL)]
    labels = list(per[per["arm"] == "E15 chosen"]["label"]) + ["mean of the 11 labels"]
    fig = sfs.figure(6.2, 6.4)
    ax = sfs.free_axes(fig, 2.9, 0.55, 3.0, 5.6, kind="other")
    h = 0.2
    y0 = np.arange(len(labels))[::-1]
    for i, (arm, name, colour) in enumerate(arms):
        t = per[per["arm"] == arm].set_index("label")
        vals = [t.loc[lb, "f1"] if lb in t.index else np.nan for lb in labels[:-1]] + [summ.loc[arm, "mean_f1"]]
        err = [t.loc[lb, "sd"] if lb in t.index else np.nan for lb in labels[:-1]] + [summ.loc[arm, "sd"]]
        ax.barh(y0 + (1.5 - i) * h, vals, height=h * 0.85, color=colour, alpha=sfs.ALPHA, label=name, lw=0)
        e = np.asarray(err, float)
        ok = np.isfinite(e)
        ax.errorbar(np.asarray(vals)[ok], (y0 + (1.5 - i) * h)[ok], xerr=e[ok], fmt="none", ecolor="black",
                    elinewidth=0.6)
    ax.set_yticks(y0)
    ax.set_yticklabels(["\n".join(textwrap.wrap(lb, 34)) for lb in labels])
    ax.set_ylim(-0.6, len(labels) - 0.4)
    ax.set_xlabel("F1, untouched gene families")
    ax.legend(frameon=False, loc="lower right", reverse=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(fig_out, f"f1_all_information_vs_e15.{ext}"), dpi=300)
    per.to_csv(os.path.join(fig_out, "f1_per_label.csv"), index=False)
    summ.to_csv(os.path.join(fig_out, "f1_summary.csv"))
    print("check_figure:", sfs.check_figure(fig))
    print("wrote", fig_out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--figure", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    if not args.figure:
        run(args)
    figure(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
