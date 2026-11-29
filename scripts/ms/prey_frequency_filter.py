"""Does removing promiscuous prey make the re-processed pull-down pairs informative? (CRAPome-style filter)

The `pulldown_reprocessed` layer recovered compartment BELOW the commonest-compartment baseline (network layers
2026-11-29: -3.4 %) although its pairs are 10x enriched for STRING-measured partners. The usual cause in
affinity-purification data is sticky, abundant proteins that come down with every bait. For each cut-off, prey
seen in more than that share of bait conditions are dropped; the remaining layer is scored two ways:
  - compartment lift: neighbour vote for `compartment_best` minus the baseline (scripts/build_network_layers.py);
  - STRING enrichment: share of pairs among STRING-measured pairs over 200 same-bait random-prey draws.
Writes prey_filter.csv.

    PARASCAPE_CACHE=... python scripts/ms/prey_frequency_filter.py OUT_DIR
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(HERE))
import build_network_layers as NL  # noqa: E402
from parascape import interactions as I  # noqa: E402

LABELS = "/media/carruthers/mnt2/parascape/labels/interaction_2026_11_25"
CUTS = (1.0, 0.20, 0.10, 0.05, 0.02)


def main(argv=None) -> int:
    out = (argv if argv is not None else sys.argv[1:])[0]
    os.makedirs(out, exist_ok=True)
    cache = os.environ["PARASCAPE_CACHE"]
    nodes = pd.read_parquet(os.path.join(cache, "nodes.parquet"), columns=["gene_id", NL.TARGET])
    labels = nodes[NL.TARGET].astype(str).str.strip().str.lower().to_numpy()
    known = ~np.isin(labels, NL.NOT_A_LABEL)
    baseline = float(pd.Series(labels[known]).value_counts(normalize=True).max())
    idx = {g: i for i, g in enumerate(nodes.gene_id.astype(str))}
    p = pd.read_parquet(I.PULLDOWNS)
    n_cond = p.groupby(["project", "condition"]).ngroups
    freq = p.groupby("prey")[["project", "condition"]].apply(lambda t: len(t.drop_duplicates())) / n_cond
    s = pd.read_parquet(os.path.join(LABELS, "pairs_string_measured_in_toxoplasma.parquet"))
    key = lambda a, b: (a, b) if a < b else (b, a)
    ref = {key(a, b) for a, b in zip(s.gene_a, s.gene_b)}
    genes = np.array(sorted(set(p.bait) | set(p.prey)))
    rng = np.random.default_rng(0)
    rows = []
    for cut in CUTS:
        q = p[p.prey.map(freq) <= cut]
        a = q.bait.map(idx); b = q.prey.map(idx); ok = a.notna() & b.notna() & (a != b)
        A, B = a[ok].astype(int).to_numpy(), b[ok].astype(int).to_numpy()
        adj = NL.neighbours(np.minimum(A, B), np.maximum(A, B), len(nodes))
        sc = NL.recover(adj, labels, known)
        hit = np.mean([key(x, y) in ref for x, y in zip(q.bait, q.prey)]) if len(q) else np.nan
        null = np.mean([np.mean([key(x, y) in ref for x, y in zip(q.bait, rng.choice(genes, len(q)))])
                        for _ in range(200)]) if len(q) else np.nan
        rows.append({"max_prey_frequency": cut, "pairs": len(q), "baits": q.bait.nunique(),
                     "genes_answered": sc["answered"], "accuracy": sc["accuracy"],
                     "compartment_lift": sc["accuracy"] - baseline if sc["answered"] else np.nan,
                     "string_share": hit, "string_null": null, "string_fold": hit / null if null else np.nan})
        print(rows[-1], flush=True)
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "prey_filter.csv"), index=False)
    print(f"baseline {baseline:.3f}; {n_cond} bait conditions")
    print(T.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
