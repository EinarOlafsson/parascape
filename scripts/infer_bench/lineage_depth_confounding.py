"""Does "lineage-restricted" partly mean "poorly characterised"? The check behind `lineage_breadth.CAVEAT`.

A gene with no orthologue outside Toxoplasma may simply be harder to annotate, harder to assemble and
less studied, and then lineage depth is partly a statement about the state of knowledge rather than
about evolution. A feature that confounds the two has to say so, so this measures it:

* gene length -- a short open reading frame is both harder to call an orthologue for and more likely
  to be a mis-annotation;
* low-complexity content, as the share of the protein taken by its commonest residue -- a crude but
  dependency-free measure, and repeats are what break an orthology call;
* how much is measured about the gene at all -- the number of numeric columns of the node table that
  carry a value, and whether the gene has a hyperLOPIT niche, which is the best-measured label;
* study effort, as publication counts.

Reported as Spearman correlation with `lineage_depth` and as the medians at depth 0 and depth 4, since
a weak monotone correlation can still hide a large difference at the ends -- which is what happens to
length here.

    python -I lineage_depth_confounding.py --out DIR
"""
from __future__ import annotations

import argparse
import collections
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import lineage_breadth as LB              # noqa: E402
from parascape import strain_divergence as SD            # noqa: E402
from parascape.infer_benchmark import release_dir        # noqa: E402

#: what lineage depth is tested against, and why each one is a way of being poorly characterised
AGAINST = {
    "length": "protein length: a short reading frame is harder to call an orthologue for",
    "max_aa_share": "share of the protein taken by its commonest residue: low complexity and repeats",
    "n_measured": "how many numeric columns of the node table carry a value for this gene",
    "has_lopit_niche": "whether the gene has a hyperLOPIT niche, the best-measured label",
    "n_publications": "publications about the gene",
    "strain_aa_polymorphic_per_kaa": "the other new feature, for comparison: polymorphism per 1000 residues",
    "strain_pn": "nonsynonymous differences per site, for comparison",
}


def main(argv=None) -> int:
    from scipy.stats import spearmanr
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--nodes", default=os.path.join(release_dir(), "nodes.parquet"))
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)

    nodes = pd.read_parquet(args.nodes)
    nodes["gene_id"] = nodes["gene_id"].astype(str)
    nodes = nodes.set_index("gene_id")
    frame = nodes.join(SD.strain_divergence(ROOT, log=lambda *_a: None)) \
                 .join(LB.lineage_breadth(ROOT, log=lambda *_a: None))

    def commonest(seq) -> float:
        s = "" if seq is None else str(seq)
        if not s or s == "nan":
            return float("nan")
        return max(collections.Counter(s).values()) / len(s)

    frame["max_aa_share"] = [commonest(s) for s in frame.get("sequence", pd.Series(dtype=object))]
    numeric = [c for c in nodes.columns if pd.api.types.is_numeric_dtype(nodes[c])]
    frame["n_measured"] = nodes[numeric].notna().sum(axis=1)
    niche = next((c for c in ("lopit_map", "lopit_unified", "compartment") if c in nodes.columns), None)
    frame["has_lopit_niche"] = nodes[niche].notna().astype(float) if niche else np.nan

    depth = pd.to_numeric(frame["lineage_depth"], errors="coerce")
    rows = []
    for column, why in AGAINST.items():
        if column not in frame.columns:
            continue
        v = pd.to_numeric(frame[column], errors="coerce")
        k = v.notna() & depth.notna()
        if k.sum() < 100:
            continue
        rows.append({"against": column, "why": why, "n": int(k.sum()),
                     "spearman": float(spearmanr(depth[k], v[k]).statistic),
                     "p": float(spearmanr(depth[k], v[k]).pvalue),
                     "median_depth_0": float(v[depth == 0].median()),
                     "median_depth_4": float(v[depth == 4].median())})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(args.out, "lineage_depth_confounding.csv"), index=False)

    by_depth = pd.DataFrame({
        "genes": depth.value_counts().sort_index(),
        "median_length": frame.groupby(depth)["length"].median() if "length" in frame else np.nan,
        "median_columns_measured": frame.groupby(depth)["n_measured"].median(),
        "share_with_a_niche": frame.groupby(depth)["has_lopit_niche"].mean(),
        "median_polymorphic_per_kaa": frame.groupby(depth)["strain_aa_polymorphic_per_kaa"].median(),
    })
    by_depth.to_csv(os.path.join(args.out, "lineage_depth_by_level.csv"))
    open(os.path.join(args.out, "confounding.DONE"), "w").write("done\n")
    print(out.drop(columns=["why"]).to_string(index=False))
    print()
    print(by_depth.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
