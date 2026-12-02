"""E24 stage 1: the inputs of the hyperparameter search, and the known pairs used to score it.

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
import pickle
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

E23_PREP = "/media/carruthers/mnt2/parascape/infer_bench/E23_2026_12_01/run/prep.pkl"


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        raise SystemExit("usage: e24_inputs.py OUT_DIR")
    out = argv[0]
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    import cluster_fig_v2 as CF
    import e12_pair_recovery as E12
    from sklearn.decomposition import PCA
    from parascape import cluster_all as CA
    kept = {}
    orig = CA.embed

    def embed(blocks, weights):
        parts = [b * weights.get(v, 0.0) / np.sqrt(max(b.shape[1], 1))
                 for v, b in blocks.items() if weights.get(v, 0.0) > 0 and b.shape[1]]
        X = np.hstack(parts)
        rows = np.flatnonzero((~np.isnan(X)).mean(axis=1) >= 0.5)
        kept["X"], kept["rows"] = np.nan_to_num(X[rows]).astype(np.float64), rows
        return orig(blocks, weights)
    CA.embed = embed
    ctx = CF.Ctx(log)
    _u, _x, w, _b, E, rows = CA._prepare(ctx.nodes, "all", ctx.weights(), {**ctx.extra, **ctx.ev}, ctx.drop, (),
                                         ctx.cfg["min_cover"], log)
    X = kept["X"]
    assert np.array_equal(rows, kept["rows"])
    log(f"weighted blocks: {X.shape}")
    pca = PCA(n_components=0.99, random_state=0).fit(X)
    S = pca.transform(X)
    W = PCA(n_components=0.99, whiten=True, random_state=0).fit_transform(X)
    assert np.allclose(np.abs(W), np.abs(E), atol=1e-6), "whitened PCA differs from cluster_all.embed"
    old = pickle.load(open(E23_PREP, "rb"))
    same = old["E"].shape == E.shape and np.allclose(np.abs(old["E"]), np.abs(E), atol=1e-5) \
        and np.array_equal(old["rows"], rows)
    log(f"components kept at 99 %: {S.shape[1]}; identical to E23 prep.pkl: {same}")
    # Brieflow TVN with every gene as the reference
    Z = (S - S.mean(0)) / S.std(0)
    Z = PCA(random_state=0).fit(Z).transform(Z)
    tvn = (Z - Z.mean(0)) / Z.std(0)
    inputs = {"a_whitened424": E.astype(np.float32), "b_pca99": S.astype(np.float32),
              "c_tvn": tvn.astype(np.float32), "d_top50": S[:, :50].astype(np.float32),
              "d_top50w": W[:, :50].astype(np.float32)}
    np.savez(os.path.join(out, "inputs.npz"), **inputs, explained_variance_ratio=pca.explained_variance_ratio_)
    # known pairs, as row indices into the clustered genes
    ids = ctx.ids
    pos = {g: i for i, g in enumerate(ids[rows])}
    pairs = E12.pair_sets(pos)
    for k, P in pairs.items():
        log(f"pairs {k}: {len(P)}")
    hyp = ctx.nodes["product"].astype(str).str.contains("hypothetical", case=False).to_numpy()
    M = {"ids": ids, "rows": rows, "labels": ctx.labels, "dev": ctx.dev, "fin": ctx.fin, "folds": ctx.folds,
         "hyp": hyp, "weights": w, "pairs": pairs, "same_as_e23": same,
         "evr_cumsum_at_k": {k: float(pca.explained_variance_ratio_[:k].sum()) for k in (50, 100, 200, S.shape[1])}}
    pickle.dump(M, open(os.path.join(out, "meta.pkl"), "wb"), protocol=4)
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
