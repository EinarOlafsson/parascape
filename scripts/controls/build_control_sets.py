"""Step 2 of ANALYSIS_PLAN.md: the positive and negative sets the whole plan is scored on.

Einar, on what makes a pair a false discovery: "take our labels and then make a list of the things
that are most unsimilar according to those labels. So like tachyzoite genes in the Golgi that are
very important for fitness versus bradyzoite genes in the PV lumen that are completely
dispensable." One label difference is not dissimilarity, so a pair enters the negative set only on
EXTREME disagreement across several axes at once.

Four axes carry enough genes to use:

  stage        one gene enriched in a stage, the other depleted in the same stage
  cycle        peak hours more than a third of a division cycle apart, both confident
  fitness      one in the bottom tenth of fitness cost, the other in the top tenth
  compartment  both assigned, and to different niches

The sets are written at each level of disagreement (three axes, four axes) separately, because
that is the test of the negative set itself: false discovery must FALL as disagreement rises. If
it does not, the negative set is not measuring what it claims to.

Positives come from four sources and are kept apart, since they are different kinds of truth:
crosslinks and STRING-in-Toxoplasma are measured in this organism, CORUM and STRING-by-orthology
are carried over from other species.

Every facet also records which columns must be removed from the features before it is scored. A
facet scored on features that contain its own measurement is not a test of anything.

Writes one parquet of pairs and one JSON of the exclusions, to
/media/carruthers/mnt2/parascape/controls/.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os

import numpy as np
import pandas as pd

NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.16.0/nodes.parquet"
LABELS = "/media/carruthers/mnt2/parascape/controls/stage_cellcycle_labels.parquet"
OUTDIR = "/media/carruthers/mnt2/parascape/controls"

STAGES = ("bradyzoite", "merozoite", "enteroepithelial", "sporulated")
DECILE = 0.10
#: more than this much of a cycle apart counts as peaking at a different time
CYCLE_APART = 1.0 / 3.0
#: the most pairs to keep per disagreement level, sampled without replacement for a fixed seed
CAP = 400_000

#: columns a facet must not see when it is being scored, as prefixes
EXCLUDE = {
    "stage": ["expr_tachy", "expr_cyst", "expr_sporulated", "rna22258_", "rna51780_",
              "rna206344_", "ees_vs_tachyzoite"],
    "cycle": ["cellcycle19092_"],
    "fitness": ["fit_", "crispr_", "screen_"],
    "compartment": ["hyperlopit", "lopit", "compartment"],
    "association": [],
    "host_facing": ["hostfacing_", "surface_"],
}


def axis_disagreement(lab, nodes, genes):
    """For each axis, the pairs that disagree about as strongly as that axis allows.

    Returns one boolean matrix per axis over the gene index, as a set of packed pairs, so that
    the axes can be intersected without building a dense n-by-n array per axis."""
    n = len(genes)
    out = {}

    def pack(a, b):
        lo = np.minimum(a, b).astype(np.int64)
        hi = np.maximum(a, b).astype(np.int64)
        return (lo << 20) | hi

    # --- stage: enriched in a stage against depleted in the same stage ------------
    pairs = []
    for s in STAGES:
        up = np.flatnonzero(lab[f"up_{s}"].fillna(False).astype(bool).to_numpy())
        dn = np.flatnonzero(lab[f"down_{s}"].fillna(False).astype(bool).to_numpy())
        if len(up) and len(dn):
            a, b = np.meshgrid(up, dn, indexing="ij")
            p = pack(a.ravel(), b.ravel())
            pairs.append(p[(a.ravel() != b.ravel())])
    out["stage"] = np.unique(np.concatenate(pairs)) if pairs else np.array([], np.int64)

    # --- cycle: peaks more than a third of a cycle apart --------------------------
    conf = lab["cc_confident"].fillna(False).astype(bool).to_numpy()
    peak = lab["cc_peak_hour"].to_numpy(float)
    period = float(np.nanmax(lab["cc_period_hours"].to_numpy(float)))
    idx = np.flatnonzero(conf & np.isfinite(peak))
    ph = peak[idx] / period
    d = np.abs(ph[:, None] - ph[None, :])
    d = np.minimum(d, 1.0 - d)
    a, b = np.where(np.triu(d > CYCLE_APART, 1))
    out["cycle"] = pack(idx[a], idx[b])

    # --- fitness: bottom tenth of cost against top tenth --------------------------
    fit = [c for c in nodes.columns
           if c.startswith("fit_") and "hyperlopit" not in c
           and pd.api.types.is_numeric_dtype(nodes[c])]
    M = nodes[fit].astype(float)
    z = ((M - M.mean()) / M.std()).mean(axis=1).to_numpy()
    ok = np.flatnonzero(np.isfinite(z))
    loq, hiq = np.nanquantile(z[ok], DECILE), np.nanquantile(z[ok], 1 - DECILE)
    lo_i, hi_i = np.flatnonzero(z <= loq), np.flatnonzero(z >= hiq)
    a, b = np.meshgrid(lo_i, hi_i, indexing="ij")
    out["fitness"] = np.unique(pack(a.ravel(), b.ravel()))

    # --- compartment: both assigned, different niches ------------------------------
    comp = nodes["compartment_best"].astype(str).to_numpy()
    assigned = np.flatnonzero((comp != "unassigned") & (comp != "nan"))
    c = comp[assigned]
    a, b = np.where(np.triu(c[:, None] != c[None, :], 1))
    out["compartment"] = pack(assigned[a], assigned[b])

    for k, v in out.items():
        print("  %-12s %10d disagreeing pairs" % (k, len(v)))
    return out


def negatives(axes, rng):
    """Pairs that disagree on at least three axes, and on all four, kept apart."""
    allp = np.concatenate([v for v in axes.values()])
    uniq, counts = np.unique(allp, return_counts=True)
    out = {}
    for level in (3, 4):
        sel = uniq[counts >= level]
        print("  disagree on >= %d axes: %d pairs" % (level, len(sel)))
        if len(sel) > CAP:
            sel = rng.choice(sel, CAP, replace=False)
        out[level] = np.sort(sel)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUTDIR)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    lab = pd.read_parquet(LABELS)
    nodes = pd.read_parquet(NODES)
    nodes = nodes.set_index(nodes["gene_id"].astype(str).values).reindex(lab.index)
    genes = lab.index.to_numpy()
    print("== disagreement per axis (%d genes) ==" % len(genes))
    axes = axis_disagreement(lab, nodes, genes)

    print("\n== the negative set ==")
    neg = negatives(axes, rng)

    rows = []
    for level, packed in neg.items():
        lo = (packed >> 20).astype(np.int64)
        hi = (packed & ((1 << 20) - 1)).astype(np.int64)
        rows.append(pd.DataFrame({"gene_a": genes[lo], "gene_b": genes[hi],
                                  "axes_disagreeing": level}))
    out = pd.concat(rows, ignore_index=True)
    os.makedirs(a.out, exist_ok=True)
    out.to_parquet(os.path.join(a.out, "negative_pairs.parquet"))
    json.dump(EXCLUDE, open(os.path.join(a.out, "facet_exclusions.json"), "w"), indent=2)
    print("\nwrote %s (%d pairs) and facet_exclusions.json"
          % (os.path.join(a.out, "negative_pairs.parquet"), len(out)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
