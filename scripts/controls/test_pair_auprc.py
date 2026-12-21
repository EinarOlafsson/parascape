"""Does the AUPRC readout measure what it is supposed to measure?

Step three and four of the agreed order: synthetic data spiked in known ways, then the real corpus
spiked in known ways. Nothing is asked of the biology until both pass.

Part 1, synthetic. Genes are placed in planted modules; a pair inside a module is a positive and a
pair across modules is a negative. The checks:
    perfect      the planted structure itself scores at the top of the scale
    nothing      an embedding with no structure scores the no-information level, normalised zero
    shuffled     permuting the rows of a good embedding destroys the score
    titration    planted strength 0 to 1 gives a monotone rise

Part 2, the real corpus. The embedding is the kept baseline; positives and negatives are the two
control sets.
    shuffled     permuting the rows gives normalised AUPRC near zero
    spiked       putting the measured relation back in as axes gives a high score
    titration    a gradient of spike gives a monotone rise

    python scripts/controls/test_pair_auprc.py [--part 1|2|both] [--battery DIR]
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_auprc as A          # noqa: E402

BATTERY = "/media/carruthers/mnt2/parascape/infer_bench/F2_battery_2026_12_19"
GENES, MODULES, DIMS = 900, 30, 40


def planted(strength, seed=0, genes=GENES, modules=MODULES, dims=DIMS):
    """An embedding whose modules are visible in proportion to `strength`."""
    rng = np.random.default_rng(seed)
    member = np.repeat(np.arange(modules), genes // modules)
    centre = rng.standard_normal((modules, dims))
    E = np.sqrt(strength) * centre[member] + np.sqrt(1.0 - strength) * rng.standard_normal((genes, dims))
    return E, member


def synthetic_set(member, folds=A.FOLDS, ratio=A.RATIO, seed=0):
    """The labelled pair set for the planted modules, built the same way as the real one."""
    rng = np.random.default_rng(seed)
    gfold = np.arange(len(member)) % folds          # modules are spread over the folds
    out = []
    for k in range(folds):
        idx = np.where(gfold == k)[0]
        a, b = np.triu_indices(len(idx), 1)
        p = A.packed(idx[a], idx[b])
        y = member[idx[a]] == member[idx[b]]
        P, N = p[y], p[~y]
        want = min(len(N), ratio * len(P))
        N = rng.choice(N, want, replace=False)
        out.append((k, np.concatenate([P, N]),
                    np.concatenate([np.ones(len(P), bool), np.zeros(len(N), bool)])))
    return out


def mean_of(rows, col="normalised_auprc"):
    return float(np.mean([r[col] for r in rows])) if rows else float("nan")


def part1() -> bool:
    print("Part 1: synthetic planted modules", flush=True)
    ok = True
    E, member = planted(1.0)
    scored = synthetic_set(member)
    n_pos = sum(int(y.sum()) for _k, _p, y in scored)
    n_neg = sum(int((~y).sum()) for _k, _p, y in scored)
    print("  %d positives, %d negatives, no-information level %.3f"
          % (n_pos, n_neg, n_pos / (n_pos + n_neg)), flush=True)

    v = mean_of(A.score_arm(scored, lambda p: A.cosine_scores(E, p)))
    print("  perfect planted structure   normalised AUPRC %6.2f  (expect near 100)" % v, flush=True)
    ok &= v > 95

    rng = np.random.default_rng(1)
    Z = rng.standard_normal(E.shape)
    v = mean_of(A.score_arm(scored, lambda p: A.cosine_scores(Z, p)))
    print("  no structure at all         normalised AUPRC %6.2f  (expect near 0)" % v, flush=True)
    ok &= abs(v) < 3

    Esh = E[rng.permutation(len(E))]
    v = mean_of(A.score_arm(scored, lambda p: A.cosine_scores(Esh, p)))
    print("  rows permuted               normalised AUPRC %6.2f  (expect near 0)" % v, flush=True)
    ok &= abs(v) < 3

    vals = []
    for s in (0.0, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0):
        Es, mem = planted(s, seed=2)
        sc = synthetic_set(mem, seed=2)
        vals.append(mean_of(A.score_arm(sc, lambda p, Es=Es: A.cosine_scores(Es, p))))
    print("  titration 0 to 1            " + "  ".join("%.1f" % v for v in vals), flush=True)
    rising = all(vals[i + 1] >= vals[i] - 1.0 for i in range(len(vals) - 1))
    print("  monotone: %s" % rising, flush=True)
    ok &= rising
    print("  PART 1 %s" % ("PASS" if ok else "FAIL"), flush=True)
    return bool(ok)


def part2(battery) -> bool:
    print("Part 2: the real corpus, spiked", flush=True)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                    "infer_bench"))
    D, gfold, pos, neg, P = A.load_corpus(battery)
    E0, _n = P.embedding(D, "cols:dedup95 && all combined | RNA centred && pcs:all")
    E0 = np.nan_to_num(np.asarray(E0, np.float64))
    scored = A.labelled_set(pos, neg, gfold)
    n_pos = sum(int(y.sum()) for _k, _p, y in scored)
    n_neg = sum(int((~y).sum()) for _k, _p, y in scored)
    print("  %d genes, %d components; %d positives, %d negatives, no-information %.4f"
          % (E0.shape[0], E0.shape[1], n_pos, n_neg, n_pos / (n_pos + n_neg)), flush=True)

    real = mean_of(A.score_arm(scored, lambda p: A.cosine_scores(E0, p)))
    print("  the corpus as it is         normalised AUPRC %6.2f" % real, flush=True)

    rng = np.random.default_rng(0)
    Esh = E0[rng.permutation(len(E0))]
    v = mean_of(A.score_arm(scored, lambda p: A.cosine_scores(Esh, p)))
    print("  rows permuted               normalised AUPRC %6.2f  (expect near 0)" % v, flush=True)
    ok = abs(v) < 2 and real > v + 2

    vals = []
    for s in (0.0, 0.05, 0.1, 0.2, 0.4, 0.8):
        E = np.hstack([E0, A.spike_axes(pos, len(E0), s)]) if s > 0 else E0
        vals.append(mean_of(A.score_arm(scored, lambda p, E=E: A.cosine_scores(E, p))))
        print("    spike %.2f                normalised AUPRC %6.2f" % (s, vals[-1]), flush=True)
    rising = all(vals[i + 1] >= vals[i] - 1.0 for i in range(len(vals) - 1))
    print("  monotone in the spike: %s" % rising, flush=True)
    ok = bool(ok and rising)
    print("  PART 2 %s" % ("PASS" if ok else "FAIL"), flush=True)
    return ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--part", default="both", choices=["1", "2", "both"])
    ap.add_argument("--battery", default=BATTERY)
    a = ap.parse_args()
    ok = True
    if a.part in ("1", "both"):
        ok &= part1()
    if a.part in ("2", "both"):
        ok &= part2(a.battery)
    print("ALL %s" % ("PASS" if ok else "FAIL"), flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
