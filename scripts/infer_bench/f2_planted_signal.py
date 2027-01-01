"""A positive control with a known right answer: plant a module in the corpus and try to find it.

Einar 2026-12-21: "we need to be able to find the signal in the data. Or find planted signal in
the data so we have a positive control readout". The shuffled arm marks the bottom of a scale, but
it cannot rank two reasonable choices against each other, and the spiked arm of panel B hands the
answer to the learner as extra axes, so it measures almost nothing about the pipeline. This plants
the signal INSIDE the measurements, where normalisation, weighting and clustering all have to cope
with it, and where the right answer is known exactly.

What is planted
---------------
A set of genes that share a hidden factor, in a chosen SCOPE of columns. For every column of the
scope a loading is drawn, for every planted gene a weight, and their product, scaled by the
column own spread, is added to what was measured. The genes are otherwise unrelated, so any
closeness between them in the final embedding came from the planting and nothing else.

What it answers
---------------
Plant the SAME module at the SAME strength in different scopes and compare what comes back:

    --scope rna          750 columns of transcript abundance
    --scope chromatin    3 columns
    --scope spread       a few columns of every data type
    --scope rna:50       50 transcript columns, i.e. a study of that width

If the corpus treated its data types fairly, a module planted in chromatin would be found about as
well as one planted in RNA. If RNA drowns everything, the chromatin planting is invisible. That is
the measurement Einar asked for before any weighting is chosen, and the same readout then ranks
the weighting and the normalisation that fix it.

    python scripts/infer_bench/f2_planted_signal.py --out DIR --scope rna --strength 0.5

Writes <tag>.csv: one row per scope, strength and seed, with how well the module was recovered.
"""
import argparse
import json
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MODULE_SIZE = 60
SEED = 0


def block_scope(D, scope):
    """The blocks a planting goes into, as {block name: column indices}.

    A scope is named by what it covers rather than by block names, so the same word means the same
    thing whatever the corpus happens to hold on the day.
    """
    blocks = list(D["blocks"])
    rna = [b for b in blocks if b.startswith("rna")]
    out = {}
    if scope == "rna":
        for b in rna:
            out[b] = np.arange(np.asarray(D["blocks"][b]).shape[1])
    elif scope == "spread":
        # a few columns of EVERY data type, so no type carries more of the planting than another
        for b in blocks:
            n = np.asarray(D["blocks"][b]).shape[1]
            out[b] = np.arange(min(3, n))
    elif scope.startswith("rna:"):
        # A study of a chosen WIDTH: `rna:50` plants into 50 transcript columns drawn at random
        # from the RNA blocks. Einar 2026-12-31 asked for plantings in differently sized studies
        # with different numbers of features, which is this sweep with k varied.
        k = int(scope.split(":", 1)[1])
        pick = np.random.default_rng(abs(hash(scope)) % 2 ** 31)
        sizes = {b: np.asarray(D["blocks"][b]).shape[1] for b in rna}
        total = sum(sizes.values())
        if k > total:
            raise SystemExit(f"scope {scope!r} asks for {k} columns; the RNA blocks hold {total}")
        flat = pick.choice(total, k, replace=False)
        edge, start = {}, 0
        for b in rna:
            edge[b] = (start, start + sizes[b])
            start += sizes[b]
        for b, (lo, hi) in edge.items():
            take = flat[(flat >= lo) & (flat < hi)] - lo
            if len(take):
                out[b] = np.sort(take)
    else:
        for b in blocks:
            if scope.lower() in b.lower() and not b.startswith("rna"):
                out[b] = np.arange(np.asarray(D["blocks"][b]).shape[1])
    if not out:
        raise SystemExit(f"no block matches scope {scope!r}; blocks are {blocks}")
    return out


def plant(D, scope, strength, seed=SEED, size=MODULE_SIZE):
    """Add a shared hidden factor to `size` genes across the columns of `scope`.

    Returns the corpus with the planting and the indices of the planted genes. The amount added is
    `strength` times the spread of the column it goes into, so one strength means the same thing in
    a block of read counts and a block of mass-spectrometry intensities.
    """
    rng = np.random.default_rng((seed, abs(hash(scope)) % 2 ** 31))
    n_genes = np.asarray(D["blocks"][list(D["blocks"])[0]]).shape[0]
    genes = rng.choice(n_genes, size=size, replace=False)
    weight = rng.normal(size=size)
    weight /= np.linalg.norm(weight) / np.sqrt(size)      # unit mean square, so size is separable

    out = dict(D)
    out["blocks"] = dict(D["blocks"])
    planted_columns = 0
    for name, cols in block_scope(D, scope).items():
        X = np.array(D["blocks"][name], dtype=float, copy=True)
        if not len(cols):
            continue
        spread = np.nanstd(X[:, cols], axis=0)
        spread = np.where(np.isfinite(spread) & (spread > 0), spread, np.nanstd(X) or 1.0)
        loading = rng.normal(size=len(cols))
        loading /= np.linalg.norm(loading) / np.sqrt(len(cols))
        X[np.ix_(genes, cols)] += strength * np.outer(weight, loading * spread)
        out["blocks"][name] = X
        planted_columns += len(cols)
    return out, genes, planted_columns


def neighbour_recovery(E, genes):
    """The fraction of each planted gene nearest neighbours that are also planted, against chance.

    This is what the pipeline is actually for: putting genes that belong together next to each
    other. Mean cosine over the whole embedding is a far weaker question - a module occupies ONE
    direction of many, so the other directions dilute it until a 30-standard-deviation planting is
    invisible (measured 2026-12-21). Neighbourhood precision asks only whether the module found
    itself, which is the thing a clustering step would use.

    Returned as precision at k over the chance rate, so 1.0 means the planting left no trace and
    the ceiling is (genes - 1) / (module size - 1) when the module is perfectly gathered.
    """
    E = np.asarray(E, dtype=float)
    usable = np.isfinite(E).all(axis=1)
    planted = np.asarray(genes)
    planted = planted[usable[planted]]
    if len(planted) < 5:
        return float("nan")
    V = E[usable]
    V = V - V.mean(axis=0, keepdims=True)
    norm = np.linalg.norm(V, axis=1, keepdims=True)
    V = V / np.where(norm > 0, norm, 1.0)

    index = -np.ones(len(E), int)
    index[usable] = np.arange(usable.sum())
    rows = index[planted]
    inside = np.zeros(len(V), bool)
    inside[rows] = True

    k = len(planted) - 1
    S = V[rows] @ V.T
    S[np.arange(len(rows)), rows] = -np.inf           # never count a gene as its own neighbour
    near = np.argpartition(-S, k, axis=1)[:, :k]
    hit = inside[near].mean()
    chance = (len(rows) - 1) / (len(V) - 1)
    return float(hit / chance)


def recovery(E, genes):
    """How well the planted module stands out in the embedding, against every other gene.

    Scored as the area under the ROC of within-module closeness: for each planted gene, how its
    similarity to the rest of the module compares with its similarity to everyone else. 0.5 is a
    corpus where the planting left no trace; 1.0 is one where the module is perfectly separated.
    Kept beside `neighbour_recovery` because the two disagree in a way worth reporting: this one
    is almost blind to a module that the neighbourhood measure recovers completely.
    """
    from sklearn.metrics import roc_auc_score
    E = np.asarray(E, dtype=float)
    # A gene the corpus never placed has no position to score, and sklearn refuses NaN anyway.
    # Dropping those rows is honest as long as the planted genes are dropped from the truth too.
    usable = np.isfinite(E).all(axis=1)
    E = np.where(usable[:, None], E, 0.0)
    E = E - E[usable].mean(axis=0, keepdims=True)
    norm = np.linalg.norm(E, axis=1, keepdims=True)
    E = E / np.where(norm > 0, norm, 1.0)

    planted = np.asarray(genes)
    planted = planted[usable[planted]]
    if len(planted) < 5:
        return float("nan")
    S = E @ E[planted].T                     # every gene against every planted gene
    # S[planted] is a COPY under fancy indexing, so blanking its diagonal in place does nothing.
    # Mask the self-comparisons by their real positions instead: a gene is not evidence for itself.
    S[planted, np.arange(len(planted))] = np.nan
    score = np.nanmean(S, axis=1)

    inside = np.zeros(len(E), bool)
    inside[planted] = True
    keep = usable & np.isfinite(score)
    return float(roc_auc_score(inside[keep], score[keep]))


def main(a):
    import f2_pairs as FP
    # Settings that read a file of their own -- the column weights read column_facts.tsv -- look
    # for it in the battery directory, which only the caller knows. Without this a cw: or cw2:
    # arm dies in os.path.join on None (2027-01-01).
    FP.BATTERY_DIR = a.out
    path = os.path.join(a.out, "settings", a.inputs, "inputs.pkl")
    D = pickle.load(open(path, "rb"))
    rows = []
    for scope in a.scopes:
        for strength in a.strengths:
            for seed in range(a.seeds):
                if strength == 0:
                    P, genes, ncol = D, plant(D, scope, 0.0, seed)[1], 0
                else:
                    P, genes, ncol = plant(D, scope, strength, seed, a.size)
                E, _names = FP.embedding(P, a.settings)
                near, auc = neighbour_recovery(E, genes), recovery(E, genes)
                rows.append(dict(scope=scope, strength=strength, seed=seed,
                                 planted_columns=ncol, genes=len(genes),
                                 neighbour_recovery=near, recovery_auroc=auc))
                print(f"{scope:10s} strength {strength:4.2f} seed {seed}  "
                      f"{ncol:5d} columns  neighbour {near:6.1f}x  cosine {auc:.3f}", flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(a.out, f"{a.tag}.csv"), index=False)
    print()
    print(t.groupby(["scope", "strength"])[["neighbour_recovery", "recovery_auroc"]]
           .agg(["mean", "std"]).round(2).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", default="baseline")
    ap.add_argument("--tag", default="planted")
    ap.add_argument("--settings", default="cols:dedup95 && all combined | RNA centred && pcs:all")
    ap.add_argument("--scopes", nargs="*", default=["rna", "spread", "chromatin"])
    ap.add_argument("--strengths", nargs="*", type=float, default=[0.0, 0.25, 0.5, 1.0])
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--size", type=int, default=MODULE_SIZE)
    main(ap.parse_args())
