"""The readout of the figure-2 battery: how much known information the network can call back, in bits.

Einar 2026-12-19: every choice -- preprocessing, weighting, inclusion, clustering, learner -- is judged by the
ability to call KNOWN information, the readout is a generalized accuracy (average precision, not only AUROC),
and it is measured at several LEVELS and for several FACETS of the information, not pairs alone.

LEVELS
  pair       Do two genes that are known to go together sit together? Each positive pair is scored against
             five decoy partners from the same degree bin, so a hub cannot win by being a hub.
  complex    Given part of a complex, does the network find the rest? Each covered member is held out in turn
             and every gene is ranked by its mean similarity to the remaining members; the other members are
             the positives. This asks about a SET, which is a level a pair test cannot reach.
  gene       Label recovery per label type: supervised, reported by the battery itself, not here.

FACETS (the gold standards, independent of each other and of the features)
  StarPath crosslinks (direct physical evidence), STRING measured in Toxoplasma, STRING copied by orthology,
  CORUM complexes copied by orthology, and the CORUM complex membership table for the complex level.

WHAT IS REPORTED, and what "information gain" means here
  ap           average precision, the area under the precision-recall curve.
  ap_baseline  the base rate: what average precision a random ranking of the same pairs would reach. For the
               pair level with five decoys that is 1/6; for the complex level it is the share of positives.
  lift         ap / ap_baseline. How many times better than knowing nothing.
  bits         the mutual information between the similarity score and the truth, I(score; truth), in bits
               per pair, from twenty quantile bins of the score. This is the information gain proper: how
               much of the uncertainty about "do these two belong together" the embedding removes.
  bits_share   bits / H(truth), the FRACTION of that uncertainty removed, which is comparable between levels,
               between gold standards and between settings whatever their positive rates.
  auroc        kept because the network papers report it, and it is insensitive to the positive rate.

Each is reported per gene-family fold (the dispersion the figure draws) and over all folds together, with a
null that permutes which gene each profile belongs to among the covered genes, so real and null are scored on
identical pairs. The null lands at ap = the base rate and bits = 0, which is what makes bits readable as gain.

CIRCULARITY GUARDS
  The interaction-count views (IP-MS / proximity partner counts, crosslink partner counts) are left out of the
  profiles for every gold standard: they measure how often a gene was pulled down, not who its partner is, and
  one of them IS the crosslink gold standard. STRING, CORUM and KEGG columns are forbidden as features
  everywhere in the benchmark (`label_benchmark.FORBIDDEN`).

    python scripts/infer_bench/f2_pairs.py --setting DIR [--cfg CONFIGURATION] [--decoys 5] [--seed 12]
"""
from __future__ import annotations

import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

#: views that are interaction evidence themselves; left out of the profiles for every gold standard
INTERACTION_BLOCKS = ("IP-MS / proximity", "crosslinks")
#: Einar 2026-12-19: the ground truth must be experimental, and measured in Toxoplasma. The sets copied
#: from other species by orthology are recoverable from sequence alone, so they flatter every setting
#: equally and hide what a choice about Toxoplasma data does. `GT` tags the cached scores of a run, so a
#: change of ground truth never reads scores computed against the old one.
GT = "tgexp"
MEASURED_SETS = ("crosslink (XL-MS, measured)", "STRING, measured in Toxoplasma")
#: A label type of the corpus that is measured in Toxoplasma and groups genes: pairs sharing a group are
#: positives. hyperLOPIT is mass-spectrometry fractionation, not in any feature block, so it is not circular.
MEASURED_LABELS = {"same hyperLOPIT niche (measured)": "hyperLOPIT niche"}
#: The grouping the complex level completes: interaction modules measured in Toxoplasma, not CORUM copied
#: from human.
MEASURED_COMPLEX_LABEL = "interaction module (STRING, measured in Toxoplasma)"
MAX_LABEL_PAIRS = 40000


def label_groups(D, label):
    """{group: [row]} of one categorical label of the corpus, rows that carry a value."""
    if label not in D.get("labels", {}):
        return {}
    y = np.asarray(D["labels"][label][0], object)
    out = {}
    for i, v in enumerate(y):
        if v is None or v != v or v == "":
            continue
        out.setdefault(str(v), []).append(i)
    return out


def measured_pair_sets(D, idx, sets, rng=None):
    """The gold standards kept: the measured pair sets, plus pairs sharing a measured group label."""
    rng = np.random.default_rng(SEED) if rng is None else rng
    out = {k: v for k, v in sets.items() if k in MEASURED_SETS}
    for name, label in MEASURED_LABELS.items():
        groups = label_groups(D, label)
        P = []
        for rows in groups.values():
            if len(rows) < 2:
                continue
            r = np.asarray(sorted(rows))
            P.append(np.array([(a, b) for ai, a in enumerate(r) for b in r[ai + 1:]]))
        if not P:
            continue
        P = np.concatenate(P)
        if len(P) > MAX_LABEL_PAIRS:          # a big compartment would otherwise swamp the set
            P = P[rng.choice(len(P), MAX_LABEL_PAIRS, replace=False)]
        out[name] = np.unique(np.sort(P, axis=1), axis=0)
    return out
COMPLEXES = "/media/carruthers/mnt2/parascape/labels/interaction_2026_11_25/corum_complexes_mapped.parquet"
DECOYS = 5
SEED = 12
BINS = 20
#: a complex needs this many covered members before holding one out says anything
MIN_MEMBERS = 4


def degree_matched_decoys(P, known, degree, eligible, rng, per_positive=DECOYS):
    """For each positive (a, b): decoy pairs (a, c) with c in b's degree bin and no known pair with a."""
    bins = np.digitize(degree, [1, 2, 4, 8, 16, 32, 64])
    by_bin = {k: eligible[bins[eligible] == k] for k in np.unique(bins[eligible])}
    out = []
    for a, b in P:
        pool = by_bin.get(bins[b], eligible)
        if not len(pool):
            continue
        for _ in range(per_positive):
            for _try in range(20):
                c = int(pool[rng.integers(len(pool))])
                if c != a and (min(a, c), max(a, c)) not in known:
                    out.append((a, c))
                    break
    return np.array(out, int) if out else np.zeros((0, 2), int)


def cosine_pairs(E, P):
    """Cosine similarity of each pair of rows of E; a row with no finite value gives NaN."""
    if not len(P):
        return np.zeros(0)
    A, B = E[P[:, 0]], E[P[:, 1]]
    num = np.nansum(A * B, axis=1)
    den = np.sqrt(np.nansum(A * A, axis=1) * np.nansum(B * B, axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def mutual_information_bits(score, truth, bins=BINS):
    """I(score; truth) in bits, from quantile bins of the score, and the share of H(truth) it removes.

    The information the similarity carries about whether two genes belong together: 0 when the score says
    nothing (the null), H(truth) if it said everything. Quantile bins so the measure does not depend on
    the scale or the shape of the similarity, only on its ordering of the pairs.
    """
    ok = np.isfinite(score)
    score, truth = score[ok], truth[ok].astype(int)
    if len(score) < 50 or truth.sum() == 0 or truth.sum() == len(truth):
        return np.nan, np.nan
    edges = np.unique(np.quantile(score, np.linspace(0, 1, bins + 1)))
    if len(edges) < 3:
        return np.nan, np.nan
    b = np.clip(np.digitize(score, edges[1:-1]), 0, len(edges) - 2)
    n = len(score)
    info = 0.0
    py = np.array([(truth == y).mean() for y in (0, 1)])
    for k in np.unique(b):
        m = b == k
        pb = m.mean()
        for y in (0, 1):
            pby = (m & (truth == y)).sum() / n
            if pby > 0:
                info += pby * np.log2(pby / (pb * py[y]))
    entropy = float(-(py[py > 0] * np.log2(py[py > 0])).sum())
    return float(info), float(info / entropy) if entropy > 0 else np.nan


def accuracy(score, truth):
    """The generalized readout of one set of scored pairs: average precision, its baseline, lift, bits."""
    from sklearn.metrics import average_precision_score, roc_auc_score
    ok = np.isfinite(score)
    score, truth = score[ok], np.asarray(truth)[ok]
    out = dict(scored=len(score), positives=int(truth.sum()))
    if truth.sum() < 5 or (truth == 0).sum() < 5:
        return {**out, "ap": np.nan, "ap_baseline": np.nan, "lift": np.nan, "bits": np.nan,
                "bits_share": np.nan, "auroc": np.nan}
    base = float(truth.mean())
    ap = float(average_precision_score(truth, score))
    bits, share = mutual_information_bits(score, truth)
    return {**out, "ap": ap, "ap_baseline": base, "lift": ap / base, "bits": bits,
            "bits_share": share, "auroc": float(roc_auc_score(truth, score))}


#: How many axes a non-linear map is asked for. t-SNE cannot go above three, and is given three.
MAP_COMPONENTS = 20


def remap(E, method, seed=SEED):
    """One embedding method applied to the integrated space, rows that are covered only.

    PCA (the setting in force) is the space `make_features` already returns, so it is the identity."""
    covered = np.isfinite(E).any(axis=1)
    X = np.nan_to_num(E[covered]).astype(np.float64)
    if method in ("pca", "", None):
        return E
    if method == "umap":
        import umap
        Y = umap.UMAP(n_components=MAP_COMPONENTS, n_neighbors=25, min_dist=0.0,
                      random_state=seed).fit_transform(X)
    elif method == "phate":
        import phate
        Y = phate.PHATE(n_components=MAP_COMPONENTS, knn=25, random_state=seed,
                        verbose=0).fit_transform(X)
    elif method == "tsne":
        from sklearn.manifold import TSNE
        Y = TSNE(n_components=3, init="pca", random_state=seed).fit_transform(X)
    elif method == "spectral":
        from sklearn.manifold import SpectralEmbedding
        Y = SpectralEmbedding(n_components=MAP_COMPONENTS, n_neighbors=25,
                              random_state=seed).fit_transform(X)
    elif method == "isomap":
        from sklearn.manifold import Isomap
        Y = Isomap(n_components=MAP_COMPONENTS, n_neighbors=25).fit_transform(X)
    else:
        raise SystemExit(f"embedding method {method} is not known")
    out = np.full((E.shape[0], Y.shape[1]), np.nan, np.float32)
    out[covered] = Y
    return out


def select_columns(D, names, rule):
    """A copy of D whose blocks keep only the columns one admission rule allows.

    `coverN`: a column must measure at least N genes. `dedupR`: a column is dropped when another
    column of the same block already carries it (absolute correlation above R/100), which is a
    criterion for not REPEATING information rather than one for coverage."""
    blocks = dict(D["blocks"])
    for n in names:
        B = np.asarray(blocks[n], float)
        if B.ndim == 1:
            B = B[:, None]
        keep = np.ones(B.shape[1], bool)
        if rule.startswith("cover"):
            keep = np.isfinite(B).sum(axis=0) >= int(rule[5:])
        elif rule.startswith("dedup"):
            r = int(rule[5:]) / 100.0
            Z = np.nan_to_num(B - np.nanmean(B, axis=0, keepdims=True))
            sd = Z.std(axis=0) + 1e-12
            Z = Z / sd
            kept_idx = []
            for j in range(B.shape[1]):
                if kept_idx:
                    c = np.abs(Z[:, kept_idx].T @ Z[:, j]) / len(Z)
                    if c.max() > r:
                        keep[j] = False
                        continue
                kept_idx.append(j)
        if keep.sum() == 0:                       # never empty a block: keep its widest column
            keep[int(np.argmax(np.isfinite(B).sum(axis=0)))] = True
        blocks[n] = B[:, keep]
    return {**D, "blocks": blocks}


def embedding(D, cfg):
    """The integrated embedding of one configuration, with the interaction-count views left out.

    A configuration named `map:<method>` keeps the current blocks and replaces the linear space with
    that method, so the only thing the comparison changes is how the genes are laid out."""
    from parascape import label_benchmark as LB
    method = rule = None
    if isinstance(cfg, str) and cfg.startswith("map:"):
        method, cfg = cfg[4:], LB.CURRENT
    if isinstance(cfg, str) and cfg.startswith("cols:"):
        rule, cfg = cfg[5:], LB.CURRENT
    space = weights = None
    if isinstance(cfg, str) and cfg.startswith("pcs:"):
        space, cfg = cfg[4:], LB.CURRENT
    if isinstance(cfg, str) and cfg.startswith("weights:"):
        weights, cfg = cfg[8:], LB.CURRENT
    names = [n for n in LB.config_blocks(D, cfg) if n not in INTERACTION_BLOCKS]
    if rule and rule != "all":
        D = select_columns(D, names, rule)
    if space is not None or weights is not None:
        E = reduced(D, names, space, weights)
    else:
        E = LB.make_features(D, names)["Efull"]
    return (remap(E, method) if method else E), names


def reduced(D, names, space=None, weights=None):
    """The integrated embedding with the number of axes, the whitening or the block weights changed.

    `space` is the number of components to keep, "all" for no reduction at all, or a count followed
    by "nw" for that many components without whitening. `weights` is "equal" (every block counts the
    same) or "curated" (the weights the context carries). Everything else matches
    `cluster_all.embed`, so only the thing named here differs from the kept setting."""
    from sklearn.decomposition import PCA
    from parascape import cluster_all as CA
    blocks = {n: D["blocks"][n] for n in names}
    if weights == "equal":
        w = {n: 1.0 for n in names}
    else:
        w = {n: float(D["curated_weights"].get(n.split(":")[-1], 0.0)) or 1.0 for n in names}
    E, rows = CA.weighted(blocks, w, None)
    E = np.nan_to_num(E[rows]).astype(np.float64)
    whiten, want = True, space
    if isinstance(want, str) and want.endswith("nw"):
        whiten, want = False, want[:-2]
    if want not in (None, "all", "") and E.shape[1] > 2:
        k = min(int(want), E.shape[1], len(E))
        E = PCA(n_components=k, whiten=whiten, random_state=0).fit_transform(E)
    elif want in (None, "") and E.shape[1] > 2:
        E = PCA(n_components=0.99, whiten=whiten, random_state=0).fit_transform(E)
    out = np.full((len(D["ids"]), E.shape[1]), np.nan, np.float32)
    out[rows] = E
    return out


def complex_completion(E, idx, covered, folds, rng=None, splits=3, log=print, groups=None):
    """Half of a complex is the seed, the other half is what has to be found.

    Returns (score, truth, fold) over every (split, candidate gene) ranking, pooled: the seed members build
    one mean profile, every covered gene except the seed is a candidate, and the positives are the members
    held back. This is retrieval of a SET from a part of it, so it reads whether whole complexes are coherent
    and not merely whether their pairs are close.

    The seed and the positives are DISJOINT on purpose. Ranking every member against a profile built from all
    the others lets each positive contribute to the mean it is scored against, and that leak survives
    shuffling the profiles: it put the null at AUROC 0.86 instead of chance when it was tried that way.
    """
    if groups is not None:
        members_of = [sorted(set(rows)) for rows in groups.values()]
    elif not os.path.exists(COMPLEXES):
        log("complex table missing; the complex level is skipped")
        return None
    else:
        table = pd.read_parquet(COMPLEXES)
        members_of = [[idx[g] for g in ms if g in idx] for ms in table["toxo_genes"]]
    En = E.copy()
    norm = np.sqrt(np.nansum(En * En, axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        En = np.where(norm[:, None] > 0, En / norm[:, None], np.nan)
    rng = np.random.default_rng(SEED) if rng is None else rng
    rows_score, rows_truth, rows_fold = [], [], []
    used = 0
    pool = np.flatnonzero(covered)
    for members in members_of:
        m = sorted({i for i in members if covered[i]})
        if len(m) < MIN_MEMBERS:
            continue
        used += 1
        for _ in range(splits):
            order = rng.permutation(m)
            seed = order[: len(m) // 2]
            held = order[len(m) // 2:]
            profile = np.nanmean(En[seed], axis=0)
            cand = pool[~np.isin(pool, seed)]
            s = np.nansum(En[cand] * profile[None, :], axis=1)
            truth = np.isin(cand, held).astype(int)
            rows_score.append(s)
            rows_truth.append(truth)
            # The fold of a ranking is the fold of its seed, so a family never seeds and is sought at once.
            rows_fold.append(np.full(len(cand), folds[seed[0]]))
    if not rows_score:
        return None
    log(f"complex level: {used} complexes with >= {MIN_MEMBERS} covered members")
    return (np.concatenate(rows_score), np.concatenate(rows_truth), np.concatenate(rows_fold))


def score_setting(D, cfg, decoys=DECOYS, seed=SEED, log=print, with_complexes=True):
    """One row per level, gold standard, family fold and arm (real / profile identity shuffled)."""
    from parascape import infer_benchmark as IB
    E, names = embedding(D, cfg)
    log(f"embedding {E.shape} from {len(names)} blocks")
    ids = np.asarray(D["ids"], str)
    idx = {g: i for i, g in enumerate(ids)}
    sets = measured_pair_sets(D, idx, IB.pair_sets(idx))
    folds = IB.family_folds(np.asarray(D["fam"]), 5, 0)
    covered = np.isfinite(E).any(axis=1)
    known, degree = set(), np.zeros(len(ids), int)
    for P in sets.values():
        for a, b in P:
            known.add((min(a, b), max(a, b)))
            degree[a] += 1
            degree[b] += 1
    eligible = np.flatnonzero(covered)
    rng = np.random.default_rng(seed)
    # The null destroys WHICH gene a profile belongs to and nothing else: only covered rows are permuted
    # among themselves, so every pair scorable in the real arm is scorable in the null.
    shuffled = E.copy()
    shuffled[eligible] = E[rng.permutation(eligible)]
    rows = []

    def add(level, facet, arm, fold, score, truth, extra=None):
        rows.append(dict(level=level, pair_set=facet, arm=arm, fold=fold,
                         **accuracy(score, truth), **(extra or {})))

    for name, P in sets.items():
        P = P[covered[P[:, 0]] & covered[P[:, 1]]] if len(P) else P
        if len(P) < 20:
            log(f"{name}: {len(P)} covered pairs, too few to score")
            continue
        Dc = degree_matched_decoys(P, known, degree, eligible, rng, decoys)
        allp = np.vstack([P, Dc])
        truth = np.r_[np.ones(len(P), int), np.zeros(len(Dc), int)]
        arms = {"real": cosine_pairs(E, allp), "rows shuffled": cosine_pairs(shuffled, allp)}
        for fold in range(5):
            m = (folds[allp[:, 0]] == fold) & (folds[allp[:, 1]] == fold)
            if m.sum() < 20:
                continue
            for arm, s in arms.items():
                add("pair", name, arm, fold, s[m], truth[m])
        for arm, s in arms.items():
            add("pair", name, arm, -1, s, truth)
        log(f"{name}: {len(P)} positives, {len(Dc)} decoys")

    if with_complexes:
        for arm, mat in (("real", E), ("rows shuffled", shuffled)):
            done = complex_completion(mat, idx, covered, folds,
                                      rng=np.random.default_rng(seed), log=log,
                                      groups=label_groups(D, MEASURED_COMPLEX_LABEL) or None)
            if done is None:
                break
            s, truth, fold = done
            for f in range(5):
                m = fold == f
                if m.sum() > 500 and truth[m].sum() >= 5:
                    add("complex", "module completion (measured)", arm, f, s[m], truth[m])
            add("complex", "module completion (measured)", arm, -1, s, truth)
    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--setting", required=True, help="a setting directory holding inputs.pkl")
    ap.add_argument("--cfg", default=None)
    ap.add_argument("--decoys", type=int, default=DECOYS)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--no-complexes", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    from parascape import label_benchmark as LB
    D = pickle.load(open(os.path.join(a.setting, "inputs.pkl"), "rb"))
    frame = score_setting(D, a.cfg or LB.CURRENT, a.decoys, a.seed, with_complexes=not a.no_complexes)
    out = a.out or os.path.join(a.setting, "pairs.csv")
    frame.round(4).to_csv(out, index=False)
    cols = ["level", "pair_set", "arm", "ap", "ap_baseline", "lift", "bits", "bits_share", "auroc"]
    print(frame[frame.fold < 0][cols].round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
