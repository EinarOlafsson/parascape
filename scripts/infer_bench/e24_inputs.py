"""E24 stage 1 (thin caller of `parascape.cluster_search.prepare_benchmark`): the inputs of the hyperparameter search, and the known pairs used to score it.

The integrated profile is E23's (`cluster_fig_v2.Ctx`, the chosen cluster_all strategy, circular columns of
every benchmark label left out). `cluster_all.embed` is wrapped so that the weighted blocks BEFORE the PCA are
kept; from them:

  a_whitened424   PCA keeping 99 % of the variance, whitened (cluster_all now; = E23 prep.pkl, checked)
  b_pca99         the same components, NOT whitened (Brieflow align.py: PCA(n_components=0.99), whiten off)
  c_tvn           Brieflow's typical-variation normalisation after the PCA (lib/aggregate/align.py
                  tvn_on_controls: centre-scale on controls, rotate by a PCA of the controls, centre-scale on
                  controls again). A gene profile has no control perturbations, so every gene is the reference;
                  each kept component is then scaled to unit variance, i.e. whitening. Kept as its own input
                  so the identity with (a) is shown, not assumed.
  d_top50         the first 50 components, not whitened
  d_top50w        the first 50 components, whitened

Also writes the scoring material: ids, rows, labels, dev/held-out masks, inner folds, and the known pair sets
(StarPath crosslinks, STRING measured in Toxoplasma, STRING copied by orthology >= 700, CORUM copied by
orthology) as row-index pairs into the clustered genes.

    python scripts/infer_bench/e24_inputs.py OUT_DIR
"""
from __future__ import annotations

import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

E23_PREP = "/media/carruthers/mnt2/parascape/infer_bench/E23_2026_12_01/run/prep.pkl"


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        raise SystemExit("usage: e24_inputs.py OUT_DIR")
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    from parascape import cluster_search as CS
    CS.prepare_benchmark(argv[0], log, reference_prep=E23_PREP)
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
