"""Step 3 of ANALYSIS_PLAN.md: run the agreed baseline once, on both control arms.

The baseline, as Einar set it: weight studies then modalities, normalise the columns so scale is
not a variable, take the components that hold 99 per cent of the variance (258, fixed for every
arm so the arms differ only in what is being tested), whiten, build a cosine 15-neighbour graph,
cut it with Leiden CPM at 0.005 over five seeds, and then ask whether the positive signal lands
together and the negative signal does not.

Two numbers come out of every run and both are needed:

  sensitivity     how much more often a known pair lands in one cluster than any pair does
  false discovery how often a pair that disagrees on three or four label axes lands together
                  anyway, against the same baseline

Both are scored in five folds grouped by gene family, so a family that is simply large cannot
carry a fold. The negative set is scored at each level of disagreement separately: false discovery
must fall as disagreement rises, or the negative set is not measuring dissimilarity.

Arms:
  real        the corpus as it is, with the scored facet's own columns removed
  shuffled    gene labels permuted: the floor the two numbers take when nothing is there
  spiked      the known-pair structure added back to the embedding: the ceiling

Writes one row per arm, facet, fold and disagreement level, appended as it goes so that the run is
resumable and can be chained without an agent watching it.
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

CONTROLS = "/media/carruthers/mnt2/parascape/controls"
BATTERY = "/media/carruthers/mnt2/parascape/infer_bench/F2_battery_2026_12_19"
#: the baseline, in the composition language the battery already speaks
BASELINE = "cols:dedup95 && all combined | RNA centred && pcs:all"
FOLDS = 5


def packed(a, b):
    """Two gene indices as one integer, smaller first, so a pair has one name."""
    lo = np.minimum(a, b).astype(np.int64)
    hi = np.maximum(a, b).astype(np.int64)
    return (lo << 20) | hi


def load_negatives(ids):
    """The negative pairs, as packed indices into this embedding, per disagreement level."""
    neg = pd.read_parquet(os.path.join(CONTROLS, "negative_pairs.parquet"))
    pos = {g: i for i, g in enumerate(np.asarray(ids, str))}
    a = neg["gene_a"].map(pos)
    b = neg["gene_b"].map(pos)
    ok = a.notna() & b.notna()
    neg = neg[ok]
    p = packed(a[ok].to_numpy(int), b[ok].to_numpy(int))
    return {int(lv): np.unique(p[(neg["axes_disagreeing"] == lv).to_numpy()])
            for lv in sorted(neg["axes_disagreeing"].unique())}


def score(part, idx, pos_packed, neg_packed):
    """Sensitivity and false discovery for one fold, against the same chance baseline."""
    if len(idx) < 2:
        return None
    a, b = np.triu_indices(len(idx), 1)
    ga, gb = idx[a], idx[b]
    p = packed(ga, gb)
    same = part[ga] == part[gb]
    base = float(same.mean())
    if base <= 0:
        return None
    out = {"baseline": 100.0 * base, "pairs": int(len(p))}

    inpos = np.isin(p, pos_packed)
    out["known"] = int(inpos.sum())
    out["sensitivity"] = (float(same[inpos].mean()) / base) if inpos.any() else np.nan

    for lv, np_ in neg_packed.items():
        m = np.isin(p, np_)
        out["neg%d_n" % lv] = int(m.sum())
        out["neg%d_fdr" % lv] = (float(same[m].mean()) / base) if m.any() else np.nan
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=BATTERY)
    ap.add_argument("--inputs", default="baseline")
    ap.add_argument("--out", default=os.path.join(CONTROLS, "baseline_control.csv"))
    ap.add_argument("--arms", nargs="*", default=["real", "shuffled", "spiked"])
    ap.add_argument("--facets", nargs="*", default=["association"])
    ap.add_argument("--spike", type=float, default=0.35)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(os.path.dirname(here), "infer_bench"))
    import f2_pairs as P
    import f2_pairs_readout as PR
    from parascape import cluster_all as CA
    P.BATTERY_DIR = a.battery

    D = pickle.load(open(os.path.join(a.battery, "settings", a.inputs, "inputs.pkl"), "rb"))
    gfold = PR.gene_folds(np.asarray(D["fam"]))
    exclude = json.load(open(os.path.join(CONTROLS, "facet_exclusions.json")))
    rng = np.random.default_rng(a.seed)

    for facet in a.facets:
        cfg = BASELINE
        drop = exclude.get(facet, [])
        E0, names = P.embedding(D, cfg)
        E0 = np.nan_to_num(np.asarray(E0, np.float64))
        print("facet %s: %d genes, %d components, dropping %s"
              % (facet, E0.shape[0], E0.shape[1], ", ".join(drop) or "nothing"), flush=True)

        covered = np.ones(len(E0), bool)
        pos = np.array(sorted(P.known_pairs_packed(D, covered)), np.int64)
        neg = load_negatives(D["ids"])
        print("  %d positive pairs; negatives %s"
              % (len(pos), {k: len(v) for k, v in neg.items()}), flush=True)

        for arm in a.arms:
            t0 = time.time()
            E = E0
            if arm == "shuffled":
                E = E0[rng.permutation(len(E0))]
            elif arm == "spiked":
                A = PR.adjacency(set(pos.tolist()), len(E0))
                E = np.hstack([E0, PR.spiked_pairs(A, a.spike)])
            part = np.asarray(CA.consensus_partition(E, seed=a.seed)[0])
            sizes = np.bincount(part)
            print("  %-9s %d clusters, largest %.1f %%, %.0f s"
                  % (arm, len(sizes), 100.0 * sizes.max() / sizes.sum(), time.time() - t0),
                  flush=True)
            rows = []
            for k in range(FOLDS):
                got = score(part, np.where(gfold == k)[0], pos, neg)
                if got is None:
                    continue
                rows.append(dict(facet=facet, arm=arm, fold=k,
                                 clusters=int(len(sizes)),
                                 largest_share=100.0 * sizes.max() / sizes.sum(), **got))
            df = pd.DataFrame(rows)
            df.to_csv(a.out, mode="a", header=not os.path.exists(a.out), index=False)
            cols = [c for c in df.columns if c.startswith(("sensitivity", "neg")) and
                    not c.endswith("_n")]
            print("    " + "  ".join("%s %.2f" % (c.replace("sensitivity", "sens"), df[c].mean())
                                     for c in cols), flush=True)
    print("done -> %s" % a.out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
