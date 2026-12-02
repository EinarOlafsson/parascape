"""E24 of the Infer benchmark (thin caller of `parascape.cluster_search`, the one implementation): hyperparameter search for gene clustering and maps, scored by known genes.

Einar 2026-12-01: "try everything and see what gets the best score"; the positive control is how well KNOWN
INTERACTING PROTEINS and known gene sets cluster together. Inputs come from `e24_inputs.py` (inputs.npz,
meta.pkl): the E23 profile whitened (a, cluster_all now), the same 99 % PCA unwhitened (b, Brieflow align.py),
Brieflow TVN (c; with every gene as the reference it is a rotation of (a), checked, not re-run), and the first
50 components unwhitened (d) and whitened (d_w).

Clustering grid (every partition a 5-seed consensus, `cluster_all.consensus_partition` rule: co-association,
average linkage cut at the median seed count):
  cosine kNN graph, k in KNNS: Leiden modularity (RBConfiguration) x RES_MOD, Leiden CPM x RES_CPM,
  Louvain x RES_LOUV, Infomap (two-level) x Markov time MARKOV, nested SBM (graph-tool, levels 0-2);
  Brieflow: Leiden (RBConfiguration) on PHATE's diffusion operator (cosine, decay 40, knn PH_GRAPH_KNN) x RES_PH;
  HDBSCAN on the L2-normalised profile (min cluster size x min samples) and on every 2-D map.
Maps: PHATE (knn x t x gamma, decay 40), UMAP and densMAP (n_neighbors x min_dist), PaCMAP, TriMap, MDE.

PRIMARY score (chosen on development genes, reported on held-out genes):
  pairs  - co-clustering excess of known interacting pairs: share of pairs in one cluster minus the share for
           random gene pairs (sum n_k(n_k-1) / N(N-1)), mean over StarPath crosslinks, STRING measured in
           Toxoplasma and CORUM complexes (copied by orthology); development pairs = both genes development,
           held-out pairs = at least one held-out gene. Enrichment (share / random) is reported beside it.
  sets   - the same excess for pairs inside known multi-member sets (every value of the 11 benchmark labels with
           >= 5 development members: complexes, STRING modules, hyperLOPIT niches, compartments, KEGG, EC, cell
           cycle, host-facing), mean over sets within a label then over labels.
  f1     - development: mean recovery F1 over the 3 inner family folds (E15 protocol); held-out: F1 of the
           cluster-based labelling of held-out families (E23).
  combined = mean of the three, each divided by the current default (a, k 10, Leiden modularity 4).
  Chosen = best combined (development) among sets whose largest cluster is <= 10 % of genes and whose
  development F1 is >= 97 % of the default's (the excess scores alone reward a few giant clusters).
SECONDARY (maps): trustworthiness / continuity at k 10 and 30, kNN-10 preservation, Spearman correlation of
  inter-cluster centroid distances (profile vs map), island separation (silhouette of clusters >= 15 genes) and
  the share of stray members (most of a gene's 15 map neighbours outside its cluster), against the winning
  partition; and the map's own primary score: AUROC of known-pair map distance against random pairs.

    python e24_search.py --dir RUN parts [--jobs N]      # every partition (resumable, one file each)
    python e24_search.py --dir RUN embed [--jobs N]      # every map (resumable)
    python e24_search.py --dir RUN score [--jobs N]      # scores, extra seeds for the leaders, outputs
"""
from __future__ import annotations

import argparse
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from parascape import cluster_search as CS  # noqa: E402
from parascape.cluster_search import *  # noqa: E402,F401,F403  (names kept for older callers)
from parascape.cluster_search import _scorer  # noqa: E402,F401


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("stage", choices=("parts", "embed", "score"))
    a = ap.parse_args(argv)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)  # noqa: E731
    {"parts": CS.stage_parts, "embed": CS.stage_embed, "score": CS.stage_score}[a.stage](a.dir, a.jobs, log)
    open(os.path.join(a.dir, f"{a.stage}.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
