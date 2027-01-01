"""How small a difference a figure-2 comparison can actually see, on either unit.

Instruction 144 (2026-12-31): the staircase compared arms on five label types, which cannot
resolve a difference under about four points and whose percentile bootstrap rejects 12-34 % of the
time when the true difference is zero. This reads both readouts of the same arms and reports, for
each pair, the observed difference, a t interval over the clustering unit, and the difference that
unit could detect at 80 % power.

  --labels  labels_*.csv  one row per setting x label type x fold (unit: the label type)
  --genes   genes_*.csv   one row per setting x label type x gene (unit: the gene family)

    python -I f2_readout_power.py --genes genes_x.csv [--labels labels_x.csv] [--out DIR]
"""
from __future__ import annotations

import argparse
import itertools
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

POWER_T = 2.802          # (z(0.975) + z(0.80)) : the multiple of the standard error for 80 % power


def paired(values: pd.DataFrame, unit: str, a: str, b: str) -> dict:
    """Difference between two arms, averaged within each unit first, then over the units.

    `values` holds one score per unit per arm. Averaging inside the unit first is what makes the
    units independent: two genes of one family, or two folds of one label type, are not two
    pieces of evidence.
    """
    t = values.pivot_table(index=unit, columns="setting", values="score")
    t = t[[a, b]].dropna()
    d = (t[a] - t[b]).to_numpy(float)
    n = len(d)
    if n < 3:
        return dict(unit=unit, n=n, observed=np.nan, ci_lo=np.nan, ci_hi=np.nan,
                    se=np.nan, detectable=np.nan, p=np.nan)
    se = float(d.std(ddof=1) / np.sqrt(n))
    half = float(stats.t.ppf(0.975, n - 1)) * se
    return dict(unit=unit, n=n, observed=float(d.mean()) * 100,
                ci_lo=(float(d.mean()) - half) * 100, ci_hi=(float(d.mean()) + half) * 100,
                se=se * 100, detectable=POWER_T * se * 100,
                p=float(stats.ttest_1samp(d, 0.0).pvalue))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--genes", nargs="*", default=[])
    ap.add_argument("--labels", nargs="*", default=[])
    ap.add_argument("--out", default=None, help="write the table here as a CSV")
    a = ap.parse_args(argv)
    if not a.genes and not a.labels:
        ap.error("give at least one --genes or --labels file")
    rows = []
    if a.genes:
        g = pd.concat([pd.read_csv(f) for f in a.genes], ignore_index=True)
        # the reciprocal of the rank of the true class: one number per gene, and it does not move
        # when two arms are calibrated differently
        g["score"] = 1.0 / g.rank_true
        for x, y in itertools.combinations(sorted(g.setting.unique()), 2):
            r = paired(g, "family", x, y)
            r.update(readout="per gene (reciprocal rank)", a=x, b=y)
            rows.append(r)
    if a.labels:
        l = pd.concat([pd.read_csv(f) for f in a.labels], ignore_index=True)
        l["score"] = (l.auprc - l.chance) / (1 - l.chance)
        l["arm"] = l.setting
        for x, y in itertools.combinations(sorted(l.setting.unique()), 2):
            r = paired(l, "label", x, y)
            r.update(readout="per label type (normalised AUPRC)", a=x, b=y)
            rows.append(r)
    cols = ["readout", "a", "b", "unit", "n", "observed", "ci_lo", "ci_hi", "se", "detectable", "p"]
    if not rows:
        print("nothing to compare: the files hold a single setting, so there is no pair")
        return 1
    out = pd.DataFrame(rows)[cols]
    if a.out:
        path = a.out if a.out.endswith(".csv") else os.path.join(a.out, "readout_power.csv")
        out.to_csv(path, index=False)
        print("->", path)
    with pd.option_context("display.width", 200, "display.max_colwidth", 30):
        print(out.to_string(index=False, float_format=lambda v: f"{v:8.3f}"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
