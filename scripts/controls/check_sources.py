"""Is the control carried by one kind of evidence, or by several that agree?

The positives come from five sources and they are not equally independent of the negatives. One
of them, "same hyperLOPIT niche", is pairs in the same compartment, while compartment is also one
of the four axes that build the negative set. No pair sits in both sets, but if the clustering is
largely detecting compartment then the positive result and the negative result are one
measurement counted twice.

So every source is scored on its own, against the same partition, and the negative set is rebuilt
with the compartment axis dropped. The control survives only if sensitivity holds on the sources
that have nothing to do with compartment, above all the crosslinks, which are measured
interactions in Toxoplasma; and if false discovery stays below chance without compartment.
"""
from __future__ import annotations
import os, pickle, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_baseline_control as RB

OUT = "/media/carruthers/mnt2/parascape/controls/source_breakdown.csv"
RESOLUTIONS = [0.005, 0.2]


def main() -> int:
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "infer_bench"))
    import f2_pairs as P, f2_pairs_readout as PR
    from parascape import cluster_all as CA, infer_benchmark as IB
    P.BATTERY_DIR = RB.BATTERY
    D = pickle.load(open(os.path.join(RB.BATTERY, "settings", "baseline", "inputs.pkl"), "rb"))
    gfold = PR.gene_folds(np.asarray(D["fam"]))
    ids = np.asarray(D["ids"], str)
    idx = {g: i for i, g in enumerate(ids)}
    covered = np.ones(len(ids), bool)

    # every positive source on its own
    sets = P.measured_pair_sets(D, idx, IB.pair_sets(idx))
    sources = {}
    for name, pairs in sets.items():
        p = np.unique(RB.packed(np.asarray(pairs)[:, 0], np.asarray(pairs)[:, 1]))
        sources[name] = p
    sources["ALL POOLED"] = np.unique(np.concatenate(list(sources.values())))

    # negatives, with and without the compartment axis
    import build_control_sets as BC
    lab = pd.read_parquet(BC.LABELS)
    nodes = pd.read_parquet(BC.NODES)
    nodes = nodes.set_index(nodes["gene_id"].astype(str).values).reindex(lab.index)
    axes = BC.axis_disagreement(lab, nodes, lab.index.to_numpy())
    pos_of = {g: i for i, g in enumerate(lab.index.to_numpy())}
    remap = np.array([idx.get(g, -1) for g in lab.index.to_numpy()])

    def to_embedding(packed_pairs):
        lo = (packed_pairs >> 20).astype(np.int64)
        hi = (packed_pairs & ((1 << 20) - 1)).astype(np.int64)
        a, b = remap[lo], remap[hi]
        ok = (a >= 0) & (b >= 0)
        return np.unique(RB.packed(a[ok], b[ok]))

    negsets = {}
    for tag, keep in (("all four axes", list(axes)),
                      ("without compartment", [k for k in axes if k != "compartment"])):
        allp = np.concatenate([axes[k] for k in keep])
        uniq, counts = np.unique(allp, return_counts=True)
        level = 3 if len(keep) == 4 else 2     # same share of the axes available
        negsets[tag] = to_embedding(uniq[counts >= level])
        print("negatives %-20s %d pairs (>= %d of %d axes)"
              % (tag, len(negsets[tag]), level, len(keep)), flush=True)

    E, _ = P.embedding(D, RB.BASELINE)
    E = np.nan_to_num(np.asarray(E, np.float64))
    rows = []
    for res in RESOLUTIONS:
        part = np.asarray(CA.consensus_partition(E, resolution=res, seed=0)[0])
        print("\nresolution %.3f: %d clusters" % (res, len(np.unique(part))), flush=True)
        for name, pos in sources.items():
            for k in range(RB.FOLDS):
                got = RB.score(part, np.where(gfold == k)[0], pos, negsets)
                if got:
                    rows.append(dict(resolution=res, source=name, fold=k, n_pairs=len(pos),
                                     **got))
            sub = pd.DataFrame(rows)
            sub = sub[(sub["resolution"] == res) & (sub["source"] == name)]
            rec = sub["sensitivity"] * sub["baseline"]
            print("  %-42s n=%6d  sens %6.2f  recall %5.1f %%"
                  % (name, len(pos), sub["sensitivity"].mean(), rec.mean()), flush=True)
        s = pd.DataFrame(rows)
        s = s[s["resolution"] == res]
        for tag in negsets:
            col = "neg%s_fdr" % tag if ("neg%s_fdr" % tag) in s.columns else None
        print("  negatives: " + "  ".join(
            "%s %.2f" % (t, s["neg%s_fdr" % t].mean()) for t in negsets), flush=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print("\ndone -> %s" % OUT, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
