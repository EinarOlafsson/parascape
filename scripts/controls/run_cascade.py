"""Figure 2 as the staircase it claims to be: each level decided on the winner of the level before.

Panel A of the figure says the work runs entry -> preprocessing -> representation -> clustering ->
learner. Until now every panel was scored against the SAME starting setting, so a panel could
declare a winner and the panel after it would still be measuring the map that winner replaced
(found 2026-12-22, when the normalisation level moved the score by nine points and nothing
downstream moved with it). Here the chain is explicit: a level sweeps its own alternatives on top
of everything already decided, the winner is taken under a rule fixed in advance, and the next
level starts from it.

The rule: a level is DECIDED when the best arm beats the runner-up in at least four of the five
folds AND the PAIRED difference over folds is more than two standard errors from zero. The first
version of this rule compared the gap to the standard deviation of the score ACROSS folds, and
called every level undecided, including one where the winner won all five folds by 4.7 points
(2026-12-22). Folds differ because gene families differ, and every arm is scored on the same five
folds, so that spread is shared and the comparison has to be paired. Undecided levels keep the
setting already in force.

    python scripts/controls/run_cascade.py [--levels preprocessing representation clustering learner]

Writes cascade.jsonl (every arm and fold) and cascade_choice.json (what each level decided).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_auprc as A          # noqa: E402
import run_auprc_sweeps as R    # noqa: E402

BATTERY = R.BATTERY
OUT = os.path.join(A.CONTROLS, "cascade.jsonl")
CHOICE = os.path.join(A.CONTROLS, "cascade_choice.json")

#: the setting in force when the staircase starts
START = {"entry": "cols:dedup95", "view": "all combined | RNA centred",
         "pcs": "pcs:all", "prep": "prep:straight", "knn": 30, "resolution": 0.2}


def cfg_of(chain):
    """The configuration string for a chain of decisions."""
    return " && ".join([chain["entry"], chain["view"], chain["pcs"], chain["prep"]])


def control_cfg(chain, nm):
    """The control arms are run on the CHAIN as it stands, not on the starting setting.

    Until 2026-12-21 both controls were embedded with `cfg_of(chain)` and the control config
    `cf` was dropped, so "permuted genes" was the unshuffled map under the control name and the
    floor of every cascade level read 48-69 instead of 0.5.
    """
    cfg = cfg_of(chain)
    if nm == R.CONTROLS_ARMS[0][0]:
        cfg += " && shuffle:genes"
    return cfg


#: level -> list of (arm name, the slots it changes). The first arm of every level is the setting
#: already in force, so every panel carries its own reference.
LEVELS = {
    "entry": [
        ("deduplicated 95 % (kept)", {}),
        ("all columns", {"entry": "cols:all"}),
        ("measured in 3,000 genes", {"entry": "cols:cover3000"}),
        ("measured in 5,000 genes", {"entry": "cols:cover5000"}),
        ("measured in 7,000 genes", {"entry": "cols:cover7000"}),
        ("measured in 8,000 genes", {"entry": "cols:cover8000"}),
    ],
    "preprocessing": [
        ("median centred (kept)", {}),
        ("median centred, z-scored", {"prep": "prep:unit"}),
        ("against control", {"view": "all combined | RNA vs control"}),
        ("against control, z-scored", {"view": "all combined | RNA vs control",
                                       "prep": "prep:unit"}),
        ("centred and against control",
         {"view": "all combined | RNA centred + vs control (current)"}),
        ("median / MAD", {"view": "all combined | RNA median/MAD"}),
        ("quantile, all conditions",
         {"view": "all combined | RNA quantile normalised across all conditions"}),
        ("quantile, within study",
         {"view": "all combined | RNA quantile normalised within each study"}),
        ("ComBat, no covariates",
         {"view": "all combined | RNA ComBat, no covariates (control arm)"}),
        ("ComBat, lineage kept",
         {"view": "all combined | RNA ComBat protecting parasite lineage"}),
        ("batch effect removed",
         {"view": "all combined | RNA removeBatchEffect, lineage design kept"}),
        ("typical variation", {"view": "all combined | RNA TVN, centred"}),
        ("median of replicates",
         {"view": "all combined | RNA median of replicates, centred + vs control"}),
        ("whitened columns", {"prep": "prep:whitened"}),
        ("centred, against control, z-scored",
         {"view": "all combined | RNA centred + vs control (current)", "prep": "prep:unit"}),
    ],
    "representation": [
        ("no reduction (kept)", {}),
        ("99 %, not whitened", {"pcs": "pcs:313nw"}),
        ("99 %, whitened", {"pcs": "pcs:313"}),
        ("100, not whitened", {"pcs": "pcs:100nw"}),
        ("20, not whitened", {"pcs": "pcs:20nw"}),
    ],
}

#: the clustering level is a grid, not a list of settings
KNN = (10, 15, 30, 50)
RES = (0.005, 0.05, 0.2, 0.5)


def decide(frame, kept):
    """Which arm the level takes, under the rule fixed in advance."""
    wide = frame.pivot_table(index="arm", columns="fold", values="normalised_auprc")
    mean = wide.mean(axis=1).sort_values(ascending=False)
    best, second = mean.index[0], mean.index[1]
    d = (wide.loc[best] - wide.loc[second]).to_numpy(float)
    gap = float(np.mean(d))
    se = float(np.std(d, ddof=1) / np.sqrt(len(d))) if len(d) > 1 else np.inf
    wins = int((d > 0).sum())
    decided = bool(wins >= 4 and se > 0 and gap / se > 2.0)
    return dict(best=best, runner_up=second, gap=round(gap, 2),
                paired_se=round(se, 3), folds_won=wins, decided=decided,
                taken=best if decided else kept, mean=round(float(mean.iloc[0]), 2),
                kept_mean=round(float(mean.get(kept, np.nan)), 2))


def append(rows):
    with open(OUT, "a") as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=BATTERY)
    ap.add_argument("--levels", nargs="*",
                    default=["entry", "preprocessing", "representation", "clustering", "learner"])
    a = ap.parse_args()

    D, gfold, pos, neg, P = A.load_corpus(a.battery)
    scored = A.labelled_set(pos, neg, gfold)
    chain = dict(START)
    choice = {}
    if os.path.exists(CHOICE):
        choice = json.load(open(CHOICE))
        chain.update(choice.get("chain", {}))

    for level in ("preprocessing", "representation"):
        if level not in a.levels:
            continue
        rows, kept = [], LEVELS[level][0][0]
        for name, change in LEVELS[level]:
            c = dict(chain)
            c.update(change)
            t0 = time.time()
            try:
                E = R.embed(P, D, cfg_of(c))
            except Exception as exc:
                print("%-14s %-28s FAILED: %s" % (level, name, exc), flush=True)
                rows.append(dict(level=level, arm=name, cfg=cfg_of(c), fold=-1,
                                 failed=str(exc)[:160]))
                continue
            got = A.score_arm(scored, lambda p, E=E: A.cosine_scores(E, p))
            rows.extend(dict(level=level, arm=name, cfg=cfg_of(c), **r) for r in got)
            print("%-14s %-28s %6.2f  %d axes  %.0f s"
                  % (level, name, np.mean([r["normalised_auprc"] for r in got]),
                     E.shape[1], time.time() - t0), flush=True)
        for nm, cf, extra in R.CONTROLS_ARMS:
            E = R.embed(P, D, control_cfg(chain, nm), extra, pos)
            rows.extend(dict(level=level, arm=nm, cfg=cf, **r)
                        for r in A.score_arm(scored, lambda p, E=E: A.cosine_scores(E, p)))
        append(rows)
        f = pd.DataFrame([r for r in rows if r.get("fold", -1) >= 0
                          and r["arm"] not in (R.CONTROLS_ARMS[0][0], R.CONTROLS_ARMS[1][0])])
        got = decide(f, kept)
        choice[level] = got
        print("  -> %s: %s (%s)" % (level, got["taken"],
                                    "decided" if got["decided"] else "undecided, keeping"),
              flush=True)
        for name, change in LEVELS[level]:
            if name == got["taken"]:
                chain.update(change)
        choice["chain"] = {k: v for k, v in chain.items()}
        json.dump(choice, open(CHOICE, "w"), indent=1)

    if "clustering" in a.levels:
        E = R.embed(P, D, cfg_of(chain))
        rows = []
        for knn in KNN:
            for res in RES:
                t0 = time.time()
                got = R.cluster_scores(E, scored, knn, res)
                rows.extend(dict(level="clustering", arm="k %d, res %g" % (knn, res),
                                 knn=knn, resolution=res, **r) for r in got)
                print("clustering     k %-3d res %-6g %6.2f  %.0f s"
                      % (knn, res, np.mean([r["normalised_auprc"] for r in got]),
                         time.time() - t0), flush=True)
        append(rows)
        f = pd.DataFrame(rows)
        got = decide(f, "k %d, res %g" % (chain["knn"], chain["resolution"]))
        choice["clustering"] = got
        k, r = got["taken"].replace("k ", "").split(", res ")
        chain["knn"], chain["resolution"] = int(k), float(r)
        choice["chain"] = dict(chain)
        json.dump(choice, open(CHOICE, "w"), indent=1)
        print("  -> clustering: %s" % got["taken"], flush=True)

    if "learner" in a.levels:
        E = R.embed(P, D, cfg_of(chain))
        rows = []
        rows.extend(dict(level="learner", arm="closeness alone", **r)
                    for r in A.score_arm(scored, lambda p: A.cosine_scores(E, p)))
        rows.extend(dict(level="learner", arm="co-clustering alone", **r)
                    for r in R.cluster_scores(E, scored, chain["knn"], chain["resolution"]))
        rows.extend(dict(level="learner", arm="learner on both", **r)
                    for r in R.learner_scores(E, scored, chain["knn"], chain["resolution"]))
        for nm, cf, extra in R.CONTROLS_ARMS:
            Ec = R.embed(P, D, control_cfg(chain, nm), extra, pos)
            rows.extend(dict(level="learner", arm=nm, **r)
                        for r in A.score_arm(scored, lambda p, Ec=Ec: A.cosine_scores(Ec, p)))
        append(rows)
        f = pd.DataFrame([r for r in rows if r["arm"] in
                          ("closeness alone", "co-clustering alone", "learner on both")])
        choice["learner"] = decide(f, "closeness alone")
        choice["chain"] = dict(chain)
        json.dump(choice, open(CHOICE, "w"), indent=1)
        print("  -> learner: %s" % choice["learner"]["taken"], flush=True)

    print(json.dumps(choice.get("chain", {}), indent=1), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
