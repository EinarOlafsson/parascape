"""Figure 2 panels C to I: every design decision scored by the same AUPRC over the same controls.

The readout is `pair_auprc`: positives are the pairs measured to be related in Toxoplasma,
negatives are the pairs that disagree on at least three label axes, a fixed ten negatives are drawn
per positive so the no-information level is the same number in every panel, and five folds are
grouped by gene family. The readout was checked on synthetic planted modules and on the real corpus
spiked in a gradient before any of these arms were run (scripts/controls/test_pair_auprc.py).

    C  the curve itself at the kept setting: precision against recall
    D  weighting: what counts as one unit of evidence
    E  normalisation: what is done to a column before anything sees it
    F  how much of the variance is kept
    G  the embedding method
    H  the clustering: neighbours considered, then the Leiden resolution
    I  a learner on top of the clustering

Every arm appends its five folds to the output CSV as it finishes, so the run is resumable and
chainable and needs no agent watching it.

    python scripts/controls/run_auprc_sweeps.py [--panels C D E F G H I] [--out CSV]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_auprc as A          # noqa: E402

BATTERY = "/media/carruthers/mnt2/parascape/infer_bench/F2_battery_2026_12_19"
BASE = "cols:dedup95 && all combined | RNA centred && pcs:all"
OUT = os.path.join(A.CONTROLS, "auprc_sweeps.csv")
CURVE = os.path.join(A.CONTROLS, "auprc_curve_C.csv")

#: panel -> (arm name, configuration). The first arm of every panel is the kept setting, so a panel
#: reads as "this is what we do, and this is what the alternatives would have given".
ARMS = {
    "D": [("per sample (kept)", BASE + " && cw:sample"),
          ("per study", BASE + " && cw:study"),
          ("halfway", BASE + " && cw:sqrt"),
          ("capped at ten", BASE + " && cw:cap10"),
          ("blocks equal", BASE + " && weights:equal")],
    "E": [("centred (kept)", BASE + " && prep:centred"),
          ("none", BASE + " && prep:straight"),
          ("z-score", BASE + " && prep:unit"),
          ("whitened", BASE + " && prep:whitened")],
    "F": [("all components (kept)", BASE),
          ("99 % of variance", "cols:dedup95 && all combined | RNA centred && pcs:313"),
          ("100 components", "cols:dedup95 && all combined | RNA centred && pcs:100"),
          ("20 components", "cols:dedup95 && all combined | RNA centred && pcs:20")],
    "G": [("PCA (kept)", BASE),
          ("UMAP", BASE + " && map:umap"),
          ("spectral", BASE + " && map:spectral"),
          ("PHATE", BASE + " && map:phate"),
          ("Isomap", BASE + " && map:isomap"),
          ("t-SNE", BASE + " && map:tsne"),
          ("random axes", BASE + " && map:rand20")],
}

#: panel H: neighbours considered, then the Leiden resolution, scored by co-clustering frequency
KNN = (10, 15, 30, 50)
RES = (0.005, 0.05, 0.2, 0.5)
CONSENSUS = 5


def load_sweeps(path):
    """Every row written so far, from the JSONL beside `path`."""
    j = os.path.splitext(path)[0] + ".jsonl"
    if not os.path.exists(j):
        return pd.DataFrame()
    return pd.DataFrame([json.loads(l) for l in open(j) if l.strip()])


def done_arms(path):
    """Arms already in the output, so a restart does not repeat work."""
    t = load_sweeps(path)
    if not len(t):
        return set()
    return set(zip(t["panel"].astype(str), t["arm"].astype(str)))


def append(path, rows):
    """One JSON object per line, because the panels do not all carry the same columns.

    The first version appended to a CSV, whose header was written by whichever panel ran first; a
    later panel with more columns then wrote rows the header could not describe and the file no
    longer parsed (2026-12-22). A line of JSON carries its own field names, so a panel may add a
    column without breaking what is already written."""
    df = pd.DataFrame(rows)
    with open(os.path.splitext(path)[0] + ".jsonl", "a") as fh:
        for r in rows:
            fh.write(json.dumps({k: (None if isinstance(v, float) and not np.isfinite(v) else v)
                                 for k, v in r.items()}) + "\n")
    return df


def embed(P, D, cfg):
    E, _n = P.embedding(D, cfg)
    return np.nan_to_num(np.asarray(E, np.float64))


def panel_curve(E, scored, path):
    """Panel C: precision on a fixed recall grid, one row per fold, plus the area."""
    grid = np.linspace(0.0, 1.0, 101)
    rows = []
    for k, p, y in scored:
        s = A.cosine_scores(E, p)
        pr = A.pr_curve(y, s, grid)
        got = A.auprc(y, s)
        rows.extend(dict(fold=k, recall=float(r), precision=float(v),
                         auprc=got["auprc"], no_information=got["no_information"])
                    for r, v in zip(grid, pr))
    pd.DataFrame(rows).to_csv(path, index=False)
    print("  panel C curve -> %s" % path, flush=True)


def cluster_scores(E, scored, knn, res, seed=0):
    """Co-clustering frequency over the consensus seeds, ties broken by the cosine."""
    from parascape import cluster_all as CA
    parts = []
    for s in range(CONSENSUS):
        part, *_ = CA.consensus_partition(E, knn=knn, resolution=res, consensus=1,
                                          seed=seed + s, method="leiden_cpm")
        parts.append(np.asarray(part))
    sizes = np.bincount(parts[0])
    rows = []
    for k, p, y in scored:
        s = A.cocluster_scores(parts, p, tie=A.cosine_scores(E, p))
        got = A.auprc(y, s)
        if got is not None:
            rows.append(dict(fold=k, clusters=int(len(sizes)),
                             largest_share=100.0 * sizes.max() / sizes.sum(), **got))
    return rows


def learner_scores(E, scored, knn, res, seed=0):
    """Panel I: a learner over pair features, trained on four folds and tested on the fifth.

    The features are what the map already knows about a pair -- how close the two genes are, how
    often they land in one community, how much of their neighbourhood they share, and how high each
    one ranks in the list of the other. Nothing about the pair label enters a feature, and the genes
    of the test fold are in no training pair, so the number is honest in the same way the other
    panels are."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.neighbors import NearestNeighbors
    from parascape import cluster_all as CA

    parts = [np.asarray(CA.consensus_partition(E, knn=knn, resolution=res, consensus=1,
                                               seed=seed + s, method="leiden_cpm")[0])
             for s in range(CONSENSUS)]
    X = E - E.mean(0)
    nrm = np.linalg.norm(X, axis=1, keepdims=True)
    X = X / np.where(nrm > 0, nrm, 1.0)
    nn = NearestNeighbors(n_neighbors=51, metric="cosine").fit(X)
    _d, ind = nn.kneighbors(X)
    nbr = [set(r[1:]) for r in ind]
    rank = [{g: i for i, g in enumerate(r[1:])} for r in ind]

    def feats(p):
        a, b = A.unpack(p)
        cos = np.einsum("ij,ij->i", X[a], X[b])
        co = A.cocluster_scores(parts, p)
        shared = np.array([len(nbr[i] & nbr[j]) for i, j in zip(a, b)], float)
        ra = np.array([rank[i].get(j, 99) for i, j in zip(a, b)], float)
        rb = np.array([rank[j].get(i, 99) for i, j in zip(a, b)], float)
        return np.column_stack([cos, co, shared, np.minimum(ra, rb), np.maximum(ra, rb)])

    rows = []
    for k, p, y in scored:
        tr = [(pp, yy) for kk, pp, yy in scored if kk != k]
        Xtr = np.vstack([feats(pp) for pp, _ in tr])
        ytr = np.concatenate([yy for _, yy in tr])
        m = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.08,
                                           random_state=seed).fit(Xtr, ytr)
        got = A.auprc(y, m.predict_proba(feats(p))[:, 1])
        if got is not None:
            rows.append(dict(fold=k, **got))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=BATTERY)
    ap.add_argument("--panels", nargs="*", default=["C", "D", "E", "F", "G", "H", "I"])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    D, gfold, pos, neg, P = A.load_corpus(a.battery)
    scored = A.labelled_set(pos, neg, gfold)
    n_pos = sum(int(y.sum()) for _k, _p, y in scored)
    n_neg = sum(int((~y).sum()) for _k, _p, y in scored)
    print("%d positives, %d negatives, no-information level %.4f"
          % (n_pos, n_neg, n_pos / (n_pos + n_neg)), flush=True)
    json.dump(dict(positives=n_pos, negatives=n_neg,
                   no_information=n_pos / (n_pos + n_neg), ratio=A.RATIO,
                   negative_level=A.NEG_LEVEL, folds=A.FOLDS),
              open(os.path.join(A.CONTROLS, "auprc_set.json"), "w"), indent=1)

    have = done_arms(a.out)
    Ebase = None

    if "C" in a.panels:
        Ebase = embed(P, D, BASE)
        panel_curve(Ebase, scored, CURVE)

    for panel in ("D", "E", "F", "G"):
        if panel not in a.panels:
            continue
        for name, cfg in ARMS[panel]:
            if (panel, name) in have:
                print("%s %-22s already done" % (panel, name), flush=True)
                continue
            t0 = time.time()
            try:
                E = embed(P, D, cfg)
            except Exception as exc:                      # an arm that cannot run is recorded
                print("%s %-22s FAILED: %s" % (panel, name, exc), flush=True)
                append(a.out, [dict(panel=panel, arm=name, cfg=cfg, fold=-1,
                                    failed=str(exc)[:200])])
                continue
            rows = A.score_arm(scored, lambda p, E=E: A.cosine_scores(E, p))
            df = append(a.out, [dict(panel=panel, arm=name, cfg=cfg,
                                     components=int(E.shape[1]), **r) for r in rows])
            print("%s %-22s normalised AUPRC %6.2f (SD %.2f)  %d axes  %.0f s"
                  % (panel, name, df["normalised_auprc"].mean(),
                     df["normalised_auprc"].std(), E.shape[1], time.time() - t0), flush=True)

    if "H" in a.panels:
        Ebase = embed(P, D, BASE) if Ebase is None else Ebase
        for knn in KNN:
            for res in RES:
                name = "k %d, res %g" % (knn, res)
                if ("H", name) in have:
                    continue
                t0 = time.time()
                rows = cluster_scores(Ebase, scored, knn, res, a.seed)
                df = append(a.out, [dict(panel="H", arm=name, cfg="knn=%d res=%g" % (knn, res),
                                         knn=knn, resolution=res, **r) for r in rows])
                print("H %-22s normalised AUPRC %6.2f (SD %.2f)  %d clusters  %.0f s"
                      % (name, df["normalised_auprc"].mean(), df["normalised_auprc"].std(),
                         df["clusters"].iloc[0], time.time() - t0), flush=True)

    if "I" in a.panels:
        Ebase = embed(P, D, BASE) if Ebase is None else Ebase
        prev = load_sweeps(a.out)
        best = (15, 0.2)
        if len(prev) and (prev["panel"] == "H").any():
            h = prev[prev["panel"] == "H"].groupby(["knn", "resolution"])["normalised_auprc"].mean()
            best = tuple(h.idxmax())
        knn, res = int(best[0]), float(best[1])
        print("I: the learner sits on k %d, resolution %g" % (knn, res), flush=True)
        if ("I", "closeness alone") not in have:
            rows = A.score_arm(scored, lambda p: A.cosine_scores(Ebase, p))
            append(a.out, [dict(panel="I", arm="closeness alone", cfg=BASE, **r) for r in rows])
        if ("I", "co-clustering alone") not in have:
            rows = cluster_scores(Ebase, scored, knn, res, a.seed)
            append(a.out, [dict(panel="I", arm="co-clustering alone",
                                cfg="knn=%d res=%g" % (knn, res), **r) for r in rows])
        if ("I", "learner on both") not in have:
            t0 = time.time()
            rows = learner_scores(Ebase, scored, knn, res, a.seed)
            df = append(a.out, [dict(panel="I", arm="learner on both",
                                     cfg="knn=%d res=%g" % (knn, res), **r) for r in rows])
            print("I learner             normalised AUPRC %6.2f (SD %.2f)  %.0f s"
                  % (df["normalised_auprc"].mean(), df["normalised_auprc"].std(),
                     time.time() - t0), flush=True)

    print("done -> %s" % a.out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
