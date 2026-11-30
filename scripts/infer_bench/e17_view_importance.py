"""Infer E17: which data views does each label's clustering depend on? Leave-one-view-out importance with controls.

From the E15 shared strategy (real/final.json chosen config), each view in turn is set to weight 0; the drop in class
recovery F1 per label is the view's importance. Scored on the 3 development folds x 2 seeds (stability = share of
the 6 with a positive drop). Negative control: the same with each label shuffled among its genes (E15 setup
shuffled=True); a view counts for a label only where its real drop exceeds the shuffled drop on held-out folds.
Advice adopted from spaCR OPS (2026-11-30): positive + negative controls, stability not one run, fixed universe.

    python scripts/infer_bench/e17_view_importance.py E15_DIR OUT_DIR
"""
import json, os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(os.path.dirname(HERE))); sys.path.insert(0, HERE)
import e15_global_search as E


def drops(ctx, cfg, seeds=(0, 1)):
    base = {s: E.evaluate(ctx, cfg, [0, 1, 2], seed=s)[0] for s in seeds}
    out = []
    for v, w in cfg["weights"].items():
        if w <= 0: continue
        c = {**cfg, "weights": {**cfg["weights"], v: 0.0}}
        for s in seeds:
            res = E.evaluate(ctx, c, [0, 1, 2], seed=s)[0]
            for f in range(3):
                for lab in E.LABELS:
                    out.append({"view": v, "seed": s, "fold": f, "label": lab,
                                "drop": base[s][f][1][lab] - res[f][1][lab]})
    return pd.DataFrame(out)


def main(e15, out):
    os.makedirs(out, exist_ok=True)
    cfg = max(json.load(open(os.path.join(e15, "real", "final.json")))["finalists"], key=lambda d: d["score"])["cfg"]
    R = drops(E.setup(False), cfg).assign(kind="real")
    S = drops(E.setup(True), cfg).assign(kind="shuffled")
    D = pd.concat([R, S]); D.to_parquet(os.path.join(out, "drops.parquet"), index=False)
    g = D.groupby(["kind", "label", "view"])["drop"].agg(["mean", lambda x: (x > 0).mean()]).reset_index()
    g.columns = ["kind", "label", "view", "mean_drop", "stability"]
    T = g[g.kind == "real"].merge(g[g.kind == "shuffled"][["label", "view", "mean_drop"]], on=["label", "view"], suffixes=("", "_shuffled"))
    T["excess"] = T.mean_drop - T.mean_drop_shuffled
    T["counts"] = (T.excess > 0) & (T.stability >= 5 / 6)
    T.to_csv(os.path.join(out, "view_importance.csv"), index=False)
    print(T.sort_values(["label", "excess"], ascending=[True, False]).round(3).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])
