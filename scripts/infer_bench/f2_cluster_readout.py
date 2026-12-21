"""Figure 2 panel B, fourth readout: does the CLUSTERING that ParaScape ships keep related genes together?

Einar 2026-12-21: "for your tests is the readout signal in clustering? KNN with leiden?" It was not.
The other three readouts all score the EMBEDDING - a ridge regression on it (held-out measurements),
a cosine between two gene vectors (known relations), or a kNN vote on it (curated labels). The
product is none of those: it is `cluster_all.consensus_partition`, a cosine 15-neighbour graph cut
into communities by Leiden CPM at resolution 0.005, consensus over seeds. A setting that makes the
embedding easier to regress is not guaranteed to make that graph easier to cut.

This readout runs the real clustering on each arm and asks whether genes known to be related land
in the same community. Same embeddings, same gene-family folds, same known pairs and the same two
anchors as `f2_pairs_readout.py`, so the four readouts are comparable arm for arm.

The score is an ENRICHMENT with its own internal baseline: how much more often a known pair shares
a community than an arbitrary pair of the same fold does, under the same partition. A partition
that swallows everything into one giant community therefore scores 1.0, not 100.

    python scripts/infer_bench/f2_cluster_readout.py --out DIR [--settings ...] [--spike 1.0]

Writes <tag>.csv: one row per setting and fold.
"""
import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

FOLDS = 5
MIN_PAIRS = 50          # a fold needs this many known pairs to be scored


def score_fold(part, idx, known):
    """How much more often a known pair shares a community than an arbitrary pair of this fold.

    `part` is the partition of ALL genes, because that is what the tool produces; the fold only
    selects which pairs are scored, so that the five values differ in genes and nothing else."""
    a, b = np.triu_indices(len(idx), 1)
    ga, gb = idx[a], idx[b]
    lo = np.minimum(ga, gb).astype(np.int64)
    hi = np.maximum(ga, gb).astype(np.int64)
    y = np.fromiter(((int(x) << 20 | int(z)) in known for x, z in zip(lo, hi)), bool, len(lo))
    if y.sum() < MIN_PAIRS:
        return None
    same = part[ga] == part[gb]
    base = float(same.mean())                       # an arbitrary pair of this fold
    if base <= 0:
        return None
    hit = float(same[y].mean())                     # a known pair of this fold
    prec = float(y[same].mean()) if same.any() else 0.0
    sizes = np.bincount(part)
    return dict(enrichment=hit / base, together=100.0 * hit, baseline=100.0 * base,
                precision=100.0 * prec,
                f1=(2 * prec * hit / (prec + hit)) if (prec + hit) > 0 else 0.0,
                clusters=int((sizes > 0).sum()),
                largest_share=100.0 * float(sizes.max()) / float(sizes.sum()),
                pairs=int(len(y)), known=int(y.sum()))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", default="baseline")
    ap.add_argument("--settings", nargs="*", default=[""])
    ap.add_argument("--tag", default="cluster")
    ap.add_argument("--spike", type=float, default=None,
                    help="POSITIVE CONTROL: put the known-pair structure back into the embedding.")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import f2_pairs as P
    import f2_pairs_readout as PR
    from parascape import cluster_all as CA
    from parascape import label_benchmark as LB
    P.BATTERY_DIR = a.out

    D = pickle.load(open(os.path.join(a.out, "settings", a.inputs, "inputs.pkl"), "rb"))
    gfold = PR.gene_folds(np.asarray(D["fam"]))
    rows = []
    for cfg in a.settings:
        name = cfg or LB.CURRENT
        E, _n = P.embedding(D, cfg or LB.CURRENT)
        E = np.nan_to_num(np.asarray(E, np.float64))
        covered = np.ones(len(E), bool)
        known = P.known_pairs_packed(D, covered)
        if a.spike is not None:
            E = np.hstack([E, PR.spiked_pairs(PR.adjacency(known, len(E)), a.spike)])
        print("%d known pairs, %d genes" % (len(known), len(E)), flush=True)
        # the shipped clustering, not a new one (one operation, one implementation)
        part, _conf, _coh = CA.consensus_partition(E, seed=a.seed)
        part = np.asarray(part)
        print("partition: %d clusters, largest %.1f %%"
              % (len(np.unique(part)), 100.0 * np.bincount(part).max() / len(part)), flush=True)
        for k in range(FOLDS):
            idx = np.where(gfold == k)[0]
            got = score_fold(part, idx, known)
            if got is None:
                print("fold %d: too few known pairs" % k, flush=True)
                continue
            rows.append(dict(setting=name, fold=k, **got))
            print("fold %d  enrichment %.2fx  together %.2f %%  baseline %.2f %%  F1 %.3f"
                  % (k, got["enrichment"], got["together"], got["baseline"], got["f1"]), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(a.out, "%s.csv" % a.tag), index=False)
    if len(df):
        print(df.groupby("setting")[["enrichment", "together", "precision", "f1",
                                     "largest_share"]].mean().round(3))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
