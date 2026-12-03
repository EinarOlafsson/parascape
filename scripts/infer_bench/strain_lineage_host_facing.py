"""Are the two new gene-level features worth anything on `secretory`, the hard host-facing label?

A brief check, not a study. The deep evaluation of candidate host-facing signals is
`host_facing_signals_run.py` and `hostfacing_ideas_2026_12_03`; this script exists so the two
features added on 2026-12-03 -- between-strain sequence variance and lineage breadth -- arrive with
a number measured the same way as everything else, which that evaluation can read.

The question is the one `host_facing_label` left open. Holding secretion constant (`secretory`: the
curated positives against the hard negatives, "among proteins of the secretory route, which ones
reach the host?"), nothing in the package separates exported proteins from merely secreted ones:
AUC 0.677 through the published pipeline against a chance rate of 0.653.

What is new here, and why it was not testable before: the earlier run had ToxoDB's SNP counts and
nothing else, so it could proxy polymorphism but not measure divergence between named lineages, and
it had no substitution rate at all -- it says so. These features are the three reference lineages'
own sequences, with pN and pS, and a lineage depth that resolves what `lineage_specific` lumped into
one bucket of 4,888 genes.

Same machinery as every other arm: `methods.label_transfer`, gene families held out, the same
clustering and the same label. Arms:

    between-strain variation      the new divergence block alone
    lineage breadth               the new lineage block alone
    new features combined         both
    all data (views only)         the baseline this is judged against
    all data + new features       the baseline with both blocks added
    ...and the published pipeline (embedding and label spreading) for the last two

Scored as AUC and average precision of the positive class over the out-of-fold labelled genes, each
with a bootstrap interval, because with 124 labelled genes an AUC interval is about 0.2 wide and no
number here should be read without it.

Resumable: every transfer is written to its own .npz and skipped when it is already there.

    python -I strain_lineage_host_facing.py --out DIR [--boot 2000]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import host_facing_label as HF            # noqa: E402
from parascape import lineage_breadth as LB              # noqa: E402
from parascape import literature_findings as LF          # noqa: E402
from parascape import methods as ME                      # noqa: E402
from parascape import strain_divergence as SD            # noqa: E402
from parascape.infer_benchmark import cache_dir, release_dir  # noqa: E402

V14 = os.environ.get("PARASCAPE_V14", "/media/carruthers/mnt2/parascape/cluster_fig_v14/data")
E22 = os.environ.get("PARASCAPE_E22", "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run")
VARIANT = "secretory"
#: the published number for all data on this label, through the published pipeline
PUBLISHED = 0.6770736253494873


def _features(ids) -> dict:
    """{block name: frame of features} for the two new features, on the clustering's gene order."""
    div = SD.strain_divergence(ROOT, log=lambda *_a: None)
    lin = LB.lineage_breadth(ROOT, log=lambda *_a: None)
    if div.empty or lin.empty:
        raise SystemExit("the feature tables are not in this checkout; build them first")
    keep_div = [c for c in SD.COLUMNS if c in div.columns and c != "strain_me49_length"]
    keep_lin = [c for c in LB.COLUMNS if c in lin.columns]
    return {"strain_variation": div.reindex(ids)[keep_div].astype(float),
            "lineage": lin.reindex(ids)[keep_lin].astype(float)}


def _inputs(log):
    with open(os.path.join(V14, "cluster_result.pkl"), "rb") as fh:
        d = pickle.load(fh)
    res, ids = d["res"], np.asarray(d["ids"], object)
    lit = LF.labels(log=lambda *_a: None)
    prov = HF.provenance(os.path.join(cache_dir(), "information_map"), lit)
    y = HF.label(ids, prov, VARIANT, lit)
    with open(os.path.join(E22, "inputs.pkl"), "rb") as fh:
        D22 = pickle.load(fh)
    fmap = dict(zip(D22["ids"], D22["fam"]))
    del D22
    fam = np.array([fmap.get(g, g) for g in ids], object)
    feats = _features(ids)
    labelled = pd.Series(y, dtype=object).notna().to_numpy()
    log(f"{len(ids):,} genes; {VARIANT}: {int(labelled.sum())} labelled, "
        f"{int((pd.Series(y, dtype=object) == HF.POSITIVE).sum())} positive")
    for name, F in feats.items():
        covered = int(F.loc[labelled].notna().any(axis=1).sum())
        log(f"  {name}: {F.shape[1]} features, {covered}/{int(labelled.sum())} labelled genes covered")
    return res, ids, y, fam, feats


def _prepare(F: pd.DataFrame) -> np.ndarray:
    """One block, the way `cluster_all` prepares one: median fill inside the covered genes, z-scored.

    A gene the block does not cover at all stays NaN, so `label_transfer` sees it as uncovered rather
    than as the median of everyone else -- which for `strain_n_strains` would invent a comparison.
    """
    X = F.to_numpy(float).copy()
    covered = np.isfinite(X).sum(axis=1) >= max(1, X.shape[1] // 2)
    med = np.nanmedian(X[covered], axis=0) if covered.any() else np.zeros(X.shape[1])
    for j in range(X.shape[1]):
        col = X[:, j]
        col[covered & ~np.isfinite(col)] = med[j] if np.isfinite(med[j]) else 0.0
    sd = np.nanstd(X[covered], axis=0)
    sd[~np.isfinite(sd) | (sd == 0)] = 1.0
    X = (X - np.where(np.isfinite(med), med, 0.0)) / sd
    X[~covered] = np.nan
    return X / np.sqrt(X.shape[1])


def _score(path: str, boot: int, rng) -> dict:
    from sklearn.metrics import average_precision_score, roc_auc_score
    z = np.load(path, allow_pickle=False)
    y = np.array([v if v else None for v in z["y"]], object)
    classes = [str(c) for c in z["classes"]]
    if HF.POSITIVE not in classes:
        return {}
    p = np.asarray(z["proba"], float)[:, classes.index(HF.POSITIVE)]
    k = np.array([v is not None for v in y]) & np.asarray(z["oof"], bool) & np.isfinite(p)
    t = np.array([v == HF.POSITIVE for v in y])[k]
    s = p[k]
    if t.all() or not t.any():
        return {}
    out = {"n": int(k.sum()), "positives": int(t.sum()), "chance_ap": float(t.mean()),
           "auc": float(roc_auc_score(t, s)), "ap": float(average_precision_score(t, s))}
    aucs, aps = [], []
    idx = np.arange(len(t))
    for _ in range(boot):
        take = rng.choice(idx, len(idx), replace=True)
        if t[take].all() or not t[take].any():
            continue
        aucs.append(roc_auc_score(t[take], s[take]))
        aps.append(average_precision_score(t[take], s[take]))
    if aucs:
        out["auc_lo"], out["auc_hi"] = [float(v) for v in np.percentile(aucs, [2.5, 97.5])]
        out["ap_lo"], out["ap_hi"] = [float(v) for v in np.percentile(aps, [2.5, 97.5])]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--boot", type=int, default=2000)
    args = ap.parse_args(argv)
    os.makedirs(os.path.join(args.out, "transfers"), exist_ok=True)

    def log(*a):
        print(*a, flush=True)

    res, ids, y, fam, feats = _inputs(log)
    new = {name: _prepare(F) for name, F in feats.items()}
    arms = {
        "between-strain variation": ({"strain_variation": new["strain_variation"]}, False),
        "lineage breadth": ({"lineage": new["lineage"]}, False),
        "new features combined": (dict(new), False),
        "all data (views only)": (dict(res.blocks), False),
        "all data + new features (views only)": ({**dict(res.blocks), **new}, False),
        "all data (published pipeline)": (dict(res.blocks), True),
        "all data + new features (published pipeline)": ({**dict(res.blocks), **new}, True),
    }
    rows = []
    rng = np.random.default_rng(2026)
    for arm, (blocks, embed) in arms.items():
        path = os.path.join(args.out, "transfers", arm.replace(" ", "_").replace("(", "").replace(")", "") + ".npz")
        if not os.path.exists(path):
            extra = {}
            if embed:
                extra = {"embedding": res.embedding, "rows": res.rows} if hasattr(res, "embedding") else {}
            T = ME.label_transfer(blocks, y, fam, seed=0, **extra)
            tmp = path + ".tmp.npz"
            np.savez_compressed(
                tmp, proba=np.asarray(T["proba"], np.float32),
                classes=np.array([str(x) for x in T["classes"]]),
                oof=np.asarray(T["oof_mask"], bool),
                y=np.array(["" if v is None or (isinstance(v, float) and v != v) else str(v) for v in y]))
            os.replace(tmp, path)
            log(f"  {arm}: transfer written")
        got = _score(path, args.boot, rng)
        if got:
            got["arm"] = arm
            got["embedding"] = embed
            rows.append(got)
            log(f"  {arm:48s} AUC {got['auc']:.3f} "
                f"[{got.get('auc_lo', float('nan')):.3f}, {got.get('auc_hi', float('nan')):.3f}]  "
                f"AP {got['ap']:.3f} (chance {got['chance_ap']:.3f})  n={got['n']}")
    frame = pd.DataFrame(rows)
    order = ["arm", "embedding", "n", "positives", "auc", "auc_lo", "auc_hi", "ap", "ap_lo", "ap_hi",
             "chance_ap"]
    frame = frame[[c for c in order if c in frame.columns]]
    frame.to_csv(os.path.join(args.out, "host_facing_arms.csv"), index=False)
    json.dump({"published_all_data_secretory": PUBLISHED, "variant": VARIANT,
               "provenance": SD.release_note(ROOT)},
              open(os.path.join(args.out, "host_facing_context.json"), "w"), indent=1)
    open(os.path.join(args.out, "host_facing.DONE"), "w").write("done\n")
    print(frame.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
