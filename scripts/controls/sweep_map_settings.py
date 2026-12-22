"""Ten settings by ten settings for every way of drawing the map, scored on the same folds.

Einar 2026-12-22: "do the UMAP and PHATE and the others with 10 by 10 settings and pick the one
with the best structure for the main, and show the rest in the supplement". Structure is read the
way everything else in Figure 2 is read: the pair score of the two-dimensional map itself, five
folds, so a picture that looks tidy but has lost the relations cannot win.

Every method is given the SAME final embedding (the staircase winner) and asked for two axes. The
two settings swept are the two that change what the picture is:

  UMAP      neighbours x minimum distance
  PHATE     neighbours x decay
  t-SNE     perplexity x early exaggeration
  Isomap    neighbours x the width of the space it is given
  spectral  neighbours x the width of the space it is given

One row of JSON per setting per fold, appended as it is measured, so the run is resumable and
costs nothing to stop.

    python scripts/controls/sweep_map_settings.py [--methods umap phate ...] [--pilot]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_auprc as A          # noqa: E402
import run_auprc_sweeps as R    # noqa: E402

OUT = os.path.join(A.CONTROLS, "map_settings_sweep.jsonl")
#: the picture is drawn from the components, not the raw columns
VIEW = R.FINAL.replace("pcs:nw", "pcs:200nw")
TEN = (5, 10, 15, 25, 40, 60, 90, 130, 180, 250)
WIDTHS = (5, 10, 20, 30, 50, 75, 100, 130, 160, 200)
GRID = {
    "umap": ("neighbours", TEN,
             "minimum distance", (0.0, 0.01, 0.025, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9)),
    "phate": ("neighbours", TEN,
              "decay", (1, 2, 3, 5, 8, 12, 20, 30, 50, 100)),
    "tsne": ("perplexity", TEN,
             "early exaggeration", (2, 4, 6, 8, 12, 16, 24, 32, 48, 64)),
    "isomap": ("neighbours", TEN, "width", WIDTHS),
    "spectral": ("neighbours", TEN, "width", WIDTHS),
}


def build(method, X, a_value, b_value, seed=0):
    """One two-dimensional map, at one pair of settings."""
    if method == "umap":
        import umap
        return umap.UMAP(n_components=2, n_neighbors=int(a_value), min_dist=float(b_value),
                         metric="cosine", random_state=seed).fit_transform(X)
    if method == "phate":
        import phate
        return phate.PHATE(n_components=2, knn=int(a_value), decay=float(b_value),
                           random_state=seed, verbose=0, n_jobs=1).fit_transform(X)
    if method == "tsne":
        from sklearn.manifold import TSNE
        return TSNE(n_components=2, perplexity=float(a_value), init="pca",
                    early_exaggeration=float(b_value),
                    random_state=seed).fit_transform(X)
    if method == "isomap":
        from sklearn.manifold import Isomap
        return Isomap(n_components=2, n_neighbors=int(a_value)).fit_transform(X[:, :int(b_value)])
    if method == "spectral":
        from sklearn.manifold import SpectralEmbedding
        return SpectralEmbedding(n_components=2, n_neighbors=int(a_value),
                                 random_state=seed).fit_transform(X[:, :int(b_value)])
    raise SystemExit("unknown method %r" % method)


def done(path):
    """Which (method, a, b) already carry folds, so a restart costs nothing."""
    out = set()
    if os.path.exists(path):
        for line in open(path):
            if line.strip():
                r = json.loads(line)
                out.add((r["method"], r["a"], r["b"]))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=R.BATTERY)
    ap.add_argument("--methods", nargs="*", default=list(GRID))
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--pilot", action="store_true",
                    help="one setting per method, to time the grid before it is run")
    a = ap.parse_args()
    for m in a.methods:
        if m not in GRID:
            raise SystemExit("unknown method %r; known: %s" % (m, ", ".join(GRID)))

    D, gfold, pos, neg, P = A.load_corpus(a.battery)
    scored = A.labelled_set(pos, neg, gfold)
    E, _n = P.embedding(D, VIEW)
    X = np.nan_to_num(np.asarray(E, np.float64))
    print("embedding %s from %s" % (X.shape, VIEW), flush=True)

    have = done(a.out)
    for method in a.methods:
        aname, avals, bname, bvals = GRID[method]
        if a.pilot:
            avals, bvals = avals[4:5], bvals[4:5]
        for av in avals:
            for bv in bvals:
                if (method, av, bv) in have:
                    continue
                t0 = time.time()
                try:
                    Y = np.asarray(build(method, X, av, bv), float)
                except Exception as exc:
                    print("%-9s %-6s %-6s FAILED %s" % (method, av, bv, str(exc)[:80]),
                          flush=True)
                    with open(a.out, "a") as fh:
                        fh.write(json.dumps(dict(method=method, a=av, b=bv, fold=-1,
                                                 failed=str(exc)[:200])) + "\n")
                    continue
                rows = A.score_arm(scored, lambda p, Y=Y: A.cosine_scores(Y, p))
                with open(a.out, "a") as fh:
                    for r in rows:
                        fh.write(json.dumps(dict(method=method, a=av, b=bv, a_name=aname,
                                                 b_name=bname, **r)) + "\n")
                got = float(np.mean([r["normalised_auprc"] for r in rows]))
                print("%-9s %-5s %-6s normalised AUPRC %6.2f   %.0f s"
                      % (method, av, bv, got, time.time() - t0), flush=True)
    print("done -> %s" % a.out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
