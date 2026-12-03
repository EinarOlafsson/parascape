"""Stage 3: does a candidate share a SHORT REGION with the seeds? (Einar, 2026-12-03)

Stage 1 (`seed_sets`) ranks who else belongs to a question; stage 2 (`seed_set_features.explain`)
reads what the members share over their WHOLE length -- composition, domains, motifs, fold. Two
proteins can be unalike over their whole length and still share one short region that they use in
their capacity as a chaperone or an ESCRT binder, and no whole-chain reading can see that.

This runs `parascape.seed_set_features.local_similarity`: the best LOCAL alignment of each candidate
against each seed, in Foldseek's 3Di structural alphabet and in the H/E/C secondary-structure
string, each against proteins matched to that candidate for length, disorder, residue make-up and
helix/strand content.

Controls
    positive    each seed against the other seeds of the same question, run exactly like a candidate.
                Seeds are known members, so a reading that finds nothing there has no power here.
    negative    the matched decoys themselves -- they are the null the P value is read against.

Every number comes from the package; this script names the questions, wires the inputs and writes
files. One stage per question, resumable: a question whose `<stem>_local.DONE` exists is skipped.

    python seed_sets_local.py --out DIR --sets DIR [--only host-escrt]
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import seed_set_features as SF  # noqa: E402
from parascape import seed_sets as SS  # noqa: E402

from seed_sets_run import OPTIONS  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, help="where the local readings are written")
    p.add_argument("--sets", required=True, help="the stage-1 folder with <stem>_candidates.csv")
    p.add_argument("--only", default="")
    p.add_argument("--top", type=int, default=15, help="ranked candidates read per question")
    p.add_argument("--decoys", type=int, default=SF.LOCAL_DECOYS)
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    logfile = open(os.path.join(args.out, "local.log"), "a")

    def log(*a):
        line = " ".join(str(x) for x in a)
        print(line, flush=True)
        logfile.write(f"{time.strftime('%H:%M:%S')} {line}\n")
        logfile.flush()

    data = SF.load_features(log=log)
    pool = [g for g in map(str, data.ids) if (data.three_di or {}).get(g)]
    log(f"pool for the matched decoys: {len(pool)} genes with a 3Di string")
    Q = SS.queries()
    names = [args.only] if args.only else list(OPTIONS)
    summaries = []
    for name in names:
        stem = name.replace("-", "_")
        done = os.path.join(args.out, f"{stem}_local.DONE")
        if os.path.exists(done):
            log(f"{name}: done already")
            summaries.append(pd.read_csv(os.path.join(args.out, f"{stem}_local_summary.csv")))
            continue
        rows = Q[Q["set"] == name]
        seeds = [str(g) for g in rows.loc[rows["role"] == "seed", "gene_id"]]
        cpath = os.path.join(args.sets, f"{stem}_candidates.csv")
        if not os.path.exists(cpath):
            log(f"{name}: no stage-1 candidates at {cpath}, skipped")
            continue
        cand = [str(g) for g in pd.read_csv(cpath)["gene_id"].head(args.top)]
        t0 = time.time()
        cache: dict = {}
        pairs = SF.local_similarity(data, cand, seeds, pool=pool, n_decoys=args.decoys,
                                    log=log, cache=cache)
        pairs.insert(0, "set", name)
        pairs.insert(1, "role", "candidate")
        control = []
        for s in seeds:
            others = [x for x in seeds if x != s]
            if not others:
                continue
            c = SF.local_similarity(data, [s], others, pool=pool, n_decoys=args.decoys,
                                    log=log, cache=cache)
            control.append(c)
        control = (pd.concat(control, ignore_index=True) if control else pd.DataFrame())
        if len(control):
            control.insert(0, "set", name)
            control.insert(1, "role", "seed (positive control)")
            control.to_csv(os.path.join(args.out, f"{stem}_local_seed_control.csv"), index=False)
        pairs.to_csv(os.path.join(args.out, f"{stem}_local_pairs.csv"), index=False)
        s1 = SF.local_summary(pairs).assign(set=name, role="candidate")
        s2 = (SF.local_summary(control).assign(set=name, role="seed (positive control)")
              if len(control) else pd.DataFrame())
        summary = pd.concat([s1, s2], ignore_index=True)
        summary.to_csv(os.path.join(args.out, f"{stem}_local_summary.csv"), index=False)
        summaries.append(summary)
        log(f"{name}: {len(cand)} candidates x {len(seeds)} seeds in {time.time() - t0:.0f}s")
        for _i, r in summary.iterrows():
            log(f"  {r['role']}, {r['reading']}: "
                f"{int(r['pairs above the matched decoys (q < 0.05)'])} of {int(r['pairs tested'])} "
                f"pairs beat their matched decoys, {int(r['local-only pairs'])} of them local-only")
        open(done, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    if summaries:
        allsum = pd.concat(summaries, ignore_index=True)
        allsum.to_csv(os.path.join(args.out, "local_all_questions.csv"), index=False)
        log("written: " + os.path.join(args.out, "local_all_questions.csv"))
    open(os.path.join(args.out, "local.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))


if __name__ == "__main__":
    main()
