"""Ledger 137, analysis 3: does held-out accuracy still rise with more public data? (saturation curve)

The paper benchmark (E22 of release p1208c500: held-out gene families, the ParaScape configuration "all
combined | RNA vs control", learner stack_all) is rerun with a share of the studies kept: 0, 10, 25, 50, 75
and 100 % of the study-borne data (RNA-seq studies by accession, every other column by the dataset it was
loaded from; sequence, structure prediction and conservation are always kept), five draws per share. Each
arm scores held-out average precision per paper label (`computational_validation.heldout_auprc`).

Resumable: one pickle per arm in OUT/arms, DONE marker and summary CSVs at the end.

    python saturation.py --e22 E22_RUN --release RELEASE_DIR --out OUT [--jobs N] [--pilot]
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

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import computational_validation as CV  # noqa: E402

FRACTIONS = (0.0, 0.1, 0.25, 0.5, 0.75, 1.0)
DRAWS = 5
PAPER_LABELS = ("hyperLOPIT niche", "compartment (papers)", "host-facing (papers)", "enzymatic function (EC class)",
                "interaction module (STRING, measured in Toxoplasma)", "interaction module (STRING, copied by orthology)",
                "complex (CORUM human, copied by orthology)", "KEGG pathway (copied by orthology)")


def context(e22: str, release: str):
    """(benchmark inputs, release node table, block -> column names, study units)."""
    from parascape import cluster_all as CA, datasets as DS, label_benchmark as LB
    D = pickle.load(open(os.path.join(e22, "inputs.pkl"), "rb"))
    # the paper's type list (prun --paper-types): types added after the paper runs are not in its inputs
    LB.TYPES = {k: v for k, v in LB.TYPES.items() if k in D["members"]}
    nodes = pd.read_parquet(os.path.join(release, "nodes.parquet"))
    assert (nodes["gene_id"].astype(str).to_numpy() == D["ids"]).all(), "node table and benchmark genes differ"
    views = CA.feature_views(nodes, set(D["left_out_circular"]), min_cover=0.2)
    cols = {}
    for t, (vs, tcols, xs) in LB.TYPES.items():
        for v in vs:
            if f"{t}:{v}" in D["blocks"]:
                cols[f"{t}:{v}"] = list(views[v])
        if tcols and t in D["blocks"]:
            cols[t] = [c for c in tcols if c in nodes and c not in set(D["left_out_circular"])]
        for x in xs:
            if f"{t}:{x}" in D["blocks"]:
                cols[f"{t}:{x}"] = [f"{x}_{i}" for i in range(D["blocks"][f"{t}:{x}"].shape[1])]
    cols["rna_contrasts"] = list(D["rna_columns"]["c"])
    for k, c in cols.items():
        if k in D["blocks"] and D["blocks"][k].shape[1] != len(c):
            raise ValueError(f"{k}: {D['blocks'][k].shape[1]} columns stored, {len(c)} named")
    col2ds = {}
    for d in DS.REGISTRY:
        for c in (getattr(d, "columns", ()) or ()):
            col2ds.setdefault(c, d.key)
    units = CV.study_units({k: v for k, v in cols.items() if k in configs_blocks(D)}, col2ds)
    return D, nodes, cols, units


def configs_blocks(D) -> list:
    from parascape import label_benchmark as LB
    return LB.configs(D)[LB.PARA_CFG]


def rebuilder(D, nodes, cols):
    from parascape import cluster_all as CA

    def rebuild(name, pos):
        if name == "rna_contrasts" or name not in cols or not set(cols[name]) <= set(nodes.columns):
            return D["blocks"][name][:, np.sort(pos)]
        c = [cols[name][i] for i in np.sort(pos)]
        return CA.block(nodes[c].to_numpy(float)).astype(np.float32)
    return rebuild


def arm_list(pilot: bool) -> list:
    if pilot:
        return [(0.5, 0)]
    arms = [(0.0, 0), (1.0, 0)]
    arms += [(f, d) for f in FRACTIONS if 0 < f < 1 for d in range(DRAWS)]
    return arms


def run_arm(out, e22, release, arm) -> str:
    import threadpoolctl
    threadpoolctl.threadpool_limits(1)
    from parascape import infer_benchmark as IB, label_benchmark as LB
    frac, draw = arm
    path = os.path.join(out, "arms", f"f{int(round(frac * 100)):03d}_d{draw}.pkl")
    if os.path.exists(path):
        return path
    t0 = time.time()
    D, nodes, cols, units = context(e22, release)
    keep = CV.draw_studies(units, frac, draw)
    names = configs_blocks(D)
    blocks = CV.subsample_blocks({n: D["blocks"][n] for n in names}, units, keep, rebuilder(D, nodes, cols))
    D2 = dict(D)
    D2["blocks"] = blocks
    F = LB.make_features(D2, list(blocks))
    folds = IB.family_folds(D["fam"], 5, 0)
    rows = []
    for lab in PAPER_LABELS:
        if lab not in D["labels"]:
            continue
        y, kind = D["labels"][lab]
        y = np.asarray(y, object)
        train, test = ~D["fin"], D["fin"] & pd.notna(y)
        res, classes = LB.run_split(F, lab, y, train, test, folds, per_view_gbm=False)
        sc = CV.heldout_auprc(res["stack_all"][1], y[test], classes, kind)
        rows.append({"fraction": frac, "draw": draw, "label": lab, "label_class": LB.LABEL_CLASS.get(lab, lab),
                     "studies_kept": len(keep), "studies_total": int(units["study"].nunique()),
                     "columns_kept": int(sum(b.shape[1] for b in blocks.values())), **sc})
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pickle.dump({"arm": arm, "rows": rows, "kept": sorted(keep), "seconds": time.time() - t0}, open(path + ".tmp", "wb"))
    os.replace(path + ".tmp", path)
    return path


def summarise(out):
    import glob
    rows = [r for f in sorted(glob.glob(os.path.join(out, "arms", "*.pkl"))) for r in pickle.load(open(f, "rb"))["rows"]]
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "saturation_per_label.csv"), index=False)
    C = (T.groupby(["label_class", "fraction", "draw"], as_index=False)
         .agg(auprc=("auprc", "mean"), chance=("chance", "mean"), studies_kept=("studies_kept", "first")))
    S = (C.groupby(["label_class", "fraction"], as_index=False)
         .agg(auprc_mean=("auprc", "mean"), auprc_sd=("auprc", "std"), auprc_min=("auprc", "min"),
              auprc_max=("auprc", "max"), chance=("chance", "mean"), draws=("draw", "nunique"),
              studies_kept=("studies_kept", "mean")))
    C.to_csv(os.path.join(out, "saturation_per_class_draw.csv"), index=False)
    S.to_csv(os.path.join(out, "saturation_per_class.csv"), index=False)
    return S


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--e22", required=True)
    ap.add_argument("--release", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(os.path.join(args.out, "arms"), exist_ok=True)
    D, nodes, cols, units = context(args.e22, args.release)
    units.to_csv(os.path.join(args.out, "study_units.csv"), index=False)
    rb = rebuilder(D, nodes, cols)
    for name in units["block"].unique():                     # the rebuild must give back the stored block
        pos = units.loc[units["block"].eq(name), "position"].to_numpy(int)
        if len(pos) == D["blocks"][name].shape[1]:
            same = np.allclose(np.nan_to_num(rb(name, pos)), np.nan_to_num(D["blocks"][name]), atol=1e-4)
            if not same:
                raise SystemExit(f"rebuild of {name} does not reproduce the stored block")
    print(f"units: {units['study'].nunique()} studies over {len(units)} columns", flush=True)
    arms = arm_list(args.pilot)
    if args.jobs <= 1:
        for a in arms:
            run_arm(args.out, args.e22, args.release, a)
    else:
        from joblib import Parallel, delayed
        Parallel(n_jobs=args.jobs, backend="loky")(delayed(run_arm)(args.out, args.e22, args.release, a) for a in arms)
    S = summarise(args.out)
    print(S.to_string(), flush=True)
    if not args.pilot:
        json.dump({"arms": len(arms), "finished": time.strftime("%Y-%m-%d %H:%M:%S")},
                  open(os.path.join(args.out, "summary.json"), "w"))
        open(os.path.join(args.out, "DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
