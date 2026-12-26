"""The positive and negative pair sets figure 2 is scored on, for P. falciparum.

The T. gondii figure-2 battery is scored on two control sets (`scripts/controls/build_control_sets.py`):
positives MEASURED in the organism, and negatives that disagree with each other on at least three
label axes at once. Neither exists for P. falciparum, which is why figure 2 could be wired for it
(`parascape.pf_blocks`) but not drawn. This builds the P. falciparum counterpart of both, by the
same rule, from `parascape/data/pf_nodes.parquet`.

NEGATIVES -- extreme disagreement, four axes, exactly as in T. gondii:

  stage        both assigned a life-cycle stage, and to different stages
  cycle        peak hours more than a third of the 48-h blood cycle apart (> 16 h, circular)
  fitness      one in the bottom tenth of the P. berghei growth rate and the other in the top tenth
  compartment  both assigned a hyperLOPIT niche, and to different niches

Written at each level of disagreement (two, three and four axes) separately, because that is the
test of the negative set itself: false discovery must FALL as disagreement rises. Two axes is
written as well as the three and four of T. gondii because the P. falciparum axes cover far fewer
genes (1,646 with a hyperLOPIT niche, 2,435 with a transferred growth rate, 310 with a life-cycle
stage), so requiring three disagreements at once leaves only about 1,400 pairs; which level the
figure is scored on is recorded with it.

POSITIVES are not written here. They are label-group pairs over two axes that `pf_blocks.label_axes`
already carries and that are measured in P. falciparum -- the crosslinking-MS complexes and the
hyperLOPIT niches -- so `f2_pairs.measured_pair_sets` builds them from the inputs, and nothing is
duplicated. What this writes instead is the facet exclusion list, so an axis is never scored on
features it is itself cut from.

    python scripts/plasmodium/build_pf_control_sets.py [--out DIR] [--seed 0]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

NODES = os.path.join(os.path.dirname(os.path.dirname(HERE)), "parascape", "data", "pf_nodes.parquet")
OUTDIR = "/media/carruthers/mnt2/parascape/controls_pf"

DECILE = 0.10
#: the intraerythrocytic development cycle, hours
PERIOD = 48.0
#: more than this much of a cycle apart counts as peaking at a different time
CYCLE_APART = 1.0 / 3.0
#: the most pairs to keep per disagreement level, sampled without replacement for a fixed seed
CAP = 400_000

#: columns a facet must not see when it is being scored, as prefixes
EXCLUDE = {
    "stage": ["stage_enriched", "stage_margin", "expr_ring", "expr_troph", "expr_schizont",
              "expr_gameto", "expr_sporozoite", "expr_liver"],
    "cycle": ["idc_"],
    "fitness": ["pb_transferred", "pb_transfer", "fit_", "screen_", "piggybac"],
    "compartment": ["lopit", "hyperlopit", "compartment"],
    "association": ["complex_"],
    "host_facing": ["is_exported", "export_pred", "exportome", "pexel"],
}


def pack(a, b):
    """Two gene indices as one integer, smaller first, so a pair has one name."""
    lo = np.minimum(a, b).astype(np.int64)
    hi = np.maximum(a, b).astype(np.int64)
    return (lo << 20) | hi


def _cross(lo_i, hi_i):
    """Packed pairs of every gene of `lo_i` with every gene of `hi_i`, self-pairs dropped."""
    if not len(lo_i) or not len(hi_i):
        return np.array([], np.int64)
    a, b = np.meshgrid(lo_i, hi_i, indexing="ij")
    a, b = a.ravel(), b.ravel()
    return np.unique(pack(a[a != b], b[a != b]))


def _different_class(values):
    """Packed pairs of genes that both carry a value and carry different values."""
    v = pd.Series(values).astype(object)
    assigned = np.flatnonzero(v.notna().to_numpy() & (v.fillna("").astype(str).str.strip() != "").to_numpy())
    if len(assigned) < 2:
        return np.array([], np.int64)
    c = v.to_numpy(object)[assigned].astype(str)
    a, b = np.where(np.triu(c[:, None] != c[None, :], 1))
    return pack(assigned[a], assigned[b])


def axis_disagreement(nodes):
    """{axis: packed pairs disagreeing as strongly as that axis allows}."""
    out = {}
    out["stage"] = _different_class(nodes["stage_enriched_derived"] if "stage_enriched_derived" in nodes
                                    else pd.Series(np.nan, index=nodes.index))

    hr = pd.to_numeric(nodes.get("idc_peak_hour", pd.Series(np.nan, index=nodes.index)), errors="coerce")
    idx = np.flatnonzero(np.isfinite(hr.to_numpy(float)))
    ph = hr.to_numpy(float)[idx] / PERIOD
    d = np.abs(ph[:, None] - ph[None, :])
    d = np.minimum(d, 1.0 - d)
    a, b = np.where(np.triu(d > CYCLE_APART, 1))
    out["cycle"] = pack(idx[a], idx[b])

    z = pd.to_numeric(nodes.get("pb_transferred_growth_rate", pd.Series(np.nan, index=nodes.index)),
                      errors="coerce").to_numpy(float)
    ok = np.flatnonzero(np.isfinite(z))
    if len(ok) > 20:
        loq, hiq = np.nanquantile(z[ok], DECILE), np.nanquantile(z[ok], 1 - DECILE)
        out["fitness"] = _cross(np.flatnonzero(z <= loq), np.flatnonzero(z >= hiq))
    else:
        out["fitness"] = np.array([], np.int64)

    out["compartment"] = _different_class(nodes.get("lopit_pf_location",
                                                    pd.Series(np.nan, index=nodes.index)))

    for k, v in out.items():
        print("  %-12s %10d disagreeing pairs" % (k, len(v)))
    return out


def negatives(axes, rng):
    """Pairs that disagree on at least three axes, and on all four, kept apart."""
    allp = np.concatenate([v for v in axes.values() if len(v)])
    uniq, counts = np.unique(allp, return_counts=True)
    out = {}
    for level in (2, 3, 4):
        sel = uniq[counts >= level]
        print("  disagree on >= %d axes: %d pairs" % (level, len(sel)))
        if len(sel) > CAP:
            sel = rng.choice(sel, CAP, replace=False)
        out[level] = np.sort(sel)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUTDIR)
    ap.add_argument("--nodes", default=NODES)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    rng = np.random.default_rng(a.seed)

    nodes = pd.read_parquet(a.nodes)
    genes = nodes["gene_id"].astype(str).to_numpy() if "gene_id" in nodes else nodes.index.astype(str).to_numpy()
    nodes = nodes.reset_index(drop=True)
    print("== disagreement per axis (%d genes) ==" % len(genes))
    axes = axis_disagreement(nodes)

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
