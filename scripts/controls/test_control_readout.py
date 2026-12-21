"""Does the control readout do what I think it does? Tested on data whose answer is known.

Einar, 2026-12-21, on the order the work has to go in: write the plan, write the code to the plan,
then "create synthetic data and test the code ... you might have spiked that synthetic data in
different ways, and so you need to test whether the code does what you think that it does". Only
then the real data, then known biology, then the hyperparameters. Before that "we have absolutely
nothing".

The first version of this file could not tell a broken readout from a collapsed clustering: it
fed synthetic genes to the shipped clustering, got exactly 1.00 every time, and only the
degenerate-partition test revealed that exactly 1.00 is what ONE CLUSTER gives. So the two things
are now tested apart, which is the only way either answer means anything.

  Part 1  the readout, on partitions built by hand, where the right answer is arithmetic and not
          a matter of opinion. If these fail, every number the analysis has ever produced is void.
  Part 2  the clustering, on genes with planted modules, asking whether it finds structure that is
          certainly there and nothing when there is certainly none.

Every test states its outcome BEFORE the run and fails on that stated outcome.

Run on the spacr env. Exits non-zero on the first stated outcome that does not happen.
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_baseline_control as RB  # noqa: E402

N_GENES = 900
N_MODULES = 9
MODULE_SIZE = 40
N_FEATURES = 60
FOLDS = 5
TOL = 0.25          # how far from 1.0 still counts as chance, for a set this size


# --------------------------------------------------------------------------------------
# the world: genes, planted modules, and the pairs that are true by construction
# --------------------------------------------------------------------------------------

def synthetic(strength, seed=0):
    """Genes, their features, and the pairs that are true because they were built that way.

    `strength` is how much of each module gene comes from its shared factor, from 0 (pure noise,
    no structure at all) to 1 (the factor alone). The modules are the only structure present, so
    a within-module pair is a true positive and nothing else is."""
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(N_GENES, N_FEATURES))
    member = np.full(N_GENES, -1)
    for m in range(N_MODULES):
        idx = np.arange(m * MODULE_SIZE, (m + 1) * MODULE_SIZE)
        member[idx] = m
        factor = rng.normal(size=N_FEATURES)
        X[idx] = strength * factor + (1.0 - strength) * X[idx]
    pos = []
    for m in range(N_MODULES):
        idx = np.flatnonzero(member == m)
        a, b = np.triu_indices(len(idx), 1)
        pos.append(RB.packed(idx[a], idx[b]))
    return X, member, np.unique(np.concatenate(pos))


def planted_negatives(member, seed=0):
    """Pairs that disagree on three or four planted axes, built the way the real ones are.

    The four axes are given a shared component so that disagreeing on one makes disagreeing on
    another more likely, as real biological axes do. Without that the four extremes are
    independent, a level-4 pair needs four one-in-ten coincidences at once, and the level never
    fills: the first version of this test produced zero level-4 pairs and the subset check passed
    vacuously."""
    rng = np.random.default_rng(seed + 1)
    shared = rng.normal(size=(len(member), 1))
    lab = 0.7 * shared + 0.3 * rng.normal(size=(len(member), 4))
    hi = lab > np.quantile(lab, 0.75, axis=0)
    lo = lab < np.quantile(lab, 0.25, axis=0)
    a, b = np.triu_indices(len(member), 1)
    disagree = np.zeros(len(a), int)
    for ax in range(4):
        disagree += ((hi[a, ax] & lo[b, ax]) | (lo[a, ax] & hi[b, ax])).astype(int)
    return {level: RB.packed(a[disagree >= level], b[disagree >= level]) for level in (3, 4)}


def run(part, pos, neg):
    """The readout under test, averaged over the same five folds the real run uses."""
    fold = np.arange(N_GENES) % FOLDS
    got = [RB.score(part, np.where(fold == k)[0], pos, neg) for k in range(FOLDS)]
    got = [g for g in got if g is not None]
    if not got:
        return {"sensitivity": np.nan, "neg3_fdr": np.nan, "neg4_fdr": np.nan, "folds": 0}
    out = {k: float(np.nanmean([g[k] for g in got]))
           for k in ("sensitivity", "neg3_fdr", "neg4_fdr")}
    out["folds"] = len(got)
    return out


def check(name, ok, detail):
    print("  %-24s %s   %s" % (name, "PASS" if ok else "FAIL", detail), flush=True)
    return bool(ok)


# --------------------------------------------------------------------------------------
# Part 1: the readout, on partitions built by hand
# --------------------------------------------------------------------------------------

def perfect(member):
    """The partition that is right by construction: one cluster per module, the rest alone.

    The unstructured genes must be singletons, not a shared cluster. Giving them all the same
    label (-1) makes a single cluster of 540 genes, which puts the chance rate at 38 per cent and
    caps the best possible score at 2.65 - which is what the first run of this test reported as a
    failure of the readout when it was a failure of the fixture."""
    out = member.copy()
    loose = np.flatnonzero(member < 0)
    out[loose] = member.max() + 1 + np.arange(len(loose))
    return out


def part1():
    """Partitions whose score can be worked out on paper, so the readout has nowhere to hide."""
    good = True
    X, member, pos = synthetic(0.9)
    neg = planted_negatives(member)
    print("== PART 1: the readout, on partitions built by hand ==")

    # The perfect partition: the clusters ARE the modules. Every positive pair is together, so
    # sensitivity is 1 / (share of all pairs that are together), which is large and finite.
    r = run(perfect(member), pos, neg)
    good &= check("perfect: sens >> 1", r["sensitivity"] > 5, "got %.2f" % r["sensitivity"])

    # One cluster: everything is together, so a positive pair is no more together than any pair.
    r = run(np.zeros(N_GENES, int), pos, neg)
    good &= check("one cluster: sens == 1", abs(r["sensitivity"] - 1) < 1e-9,
                  "got %.6f" % r["sensitivity"])

    # Every gene alone: nothing is together at all, so there is no baseline and no score to give.
    # The honest answer is no answer; awarding anything here would be inventing a result.
    r = run(np.arange(N_GENES), pos, neg)
    good &= check("singletons: no score", r["folds"] == 0 or np.isnan(r["sensitivity"]),
                  "scored %d folds" % r["folds"])

    # A partition with the right shape but the wrong membership: chance, by construction.
    rng = np.random.default_rng(3)
    r = run(rng.permutation(perfect(member)), pos, neg)
    good &= check("shuffled labels: ~ 1", abs(r["sensitivity"] - 1) < TOL,
                  "got %.2f" % r["sensitivity"])

    # Real modules, but a "known" set drawn at random: the readout must score the SET, not the
    # data, so a random set reads chance however strong the structure is.
    a = rng.integers(0, N_GENES, 20000)
    b = rng.integers(0, N_GENES, 20000)
    fake = np.unique(RB.packed(a[a != b], b[a != b]))
    r = run(perfect(member), fake, neg)
    good &= check("random positives: ~ 1", abs(r["sensitivity"] - 1) < TOL,
                  "got %.2f" % r["sensitivity"])

    # The level logic: a level-4 pair disagrees on four axes, so it disagrees on three as well.
    good &= check("level 4 subset of 3", bool(np.isin(neg[4], neg[3]).all()),
                  "%d pairs at 4, %d at 3" % (len(neg[4]), len(neg[3])))
    good &= check("both levels fill", len(neg[4]) > 50 and len(neg[3]) > len(neg[4]),
                  "%d at 4, %d at 3" % (len(neg[4]), len(neg[3])))
    return good


# --------------------------------------------------------------------------------------
# Part 2: the clustering, on genes with planted modules
# --------------------------------------------------------------------------------------

def cluster(X, resolution, seed=0):
    """The shipped clustering, so the test exercises what the analysis actually runs."""
    from parascape import cluster_all as CA
    return np.asarray(CA.consensus_partition(X, resolution=resolution, seed=seed)[0])


def pick_resolution(X):
    """The CPM resolution that gives a workable number of clusters AT THIS SIZE.

    The shipped 0.005 is tuned to 8,140 genes. CPM resolution is a density, so it does not carry
    across to 900: at 0.005 this set collapses into one cluster, and a single cluster scores
    exactly 1.00 whatever the data holds, which is how the first version of this test was fooled.
    The resolution is therefore chosen for the size before the clustering is judged, and the
    choice is printed so it is never silent."""
    for res in (0.02, 0.05, 0.1, 0.2, 0.4, 0.8):
        k = len(np.unique(cluster(X, res)))
        if N_MODULES <= k <= 120:
            print("  resolution %.3f gives %d clusters at %d genes" % (res, k, len(X)), flush=True)
            return res
    return None


def part2():
    """Does the clustering find structure that is certainly there, and none when there is none?"""
    good = True
    print("\n== PART 2: the clustering, on genes with planted modules ==")
    X_strong, member, pos = synthetic(0.9)
    neg = planted_negatives(member)
    res = pick_resolution(X_strong)
    if res is None:
        return check("a workable resolution exists", False, "none in the range tried")

    # Strong planted modules must be found. They are the only structure in the data.
    ceiling = run(perfect(member), pos, neg)["sensitivity"]
    part = cluster(X_strong, res)
    k = len(np.unique(part))
    r = run(part, pos, neg)
    good &= check("strong signal found", k > 1 and r["sensitivity"] > 0.3 * ceiling,
                  "%d clusters, sens %.2f of a possible %.2f" % (k, r["sensitivity"], ceiling))

    # Pure noise must give nothing, at the same resolution. If this reads above chance the
    # readout is manufacturing signal.
    X0, member0, pos0 = synthetic(0.0, seed=5)
    part0 = cluster(X0, res)
    r0 = run(part0, pos0, planted_negatives(member0, seed=5))
    good &= check("noise gives chance", abs(r0["sensitivity"] - 1) < TOL,
                  "%d clusters, sens %.2f" % (len(np.unique(part0)), r0["sensitivity"]))

    # Dose response: more planted signal must give more recovered signal, every step of the way.
    vals, ks = [], []
    for s in (0.0, 0.3, 0.6, 0.9):
        Xs, ms, ps = synthetic(s, seed=11)
        p = cluster(Xs, res)
        ks.append(len(np.unique(p)))
        vals.append(run(p, ps, planted_negatives(ms, seed=11))["sensitivity"])
    good &= check("rises every step", bool(np.all(np.diff(vals) > 0)),
                  "  ".join("%.1f:%.2f(%dk)" % (s, v, k)
                            for s, v, k in zip((0, .3, .6, .9), vals, ks)))
    return good


def main() -> int:
    good = part1()
    good &= part2()
    print("\n%s" % ("ALL STATED OUTCOMES HAPPENED" if good
                    else "A STATED OUTCOME DID NOT HAPPEN"))
    return 0 if good else 1


if __name__ == "__main__":
    raise SystemExit(main())
