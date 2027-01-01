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

import re
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

#: views that are interaction evidence themselves; left out of the profiles for every gold standard
INTERACTION_BLOCKS = ("IP-MS / proximity", "crosslinks")
BATTERY_DIR = None   # the battery output directory, set in main(); the anchor arms read column_facts.tsv there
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
                "bits_share": np.nan, "auroc": np.nan, "p_at_100": np.nan, "r_at_p50": np.nan}
    base = float(truth.mean())
    ap = float(average_precision_score(truth, score))
    bits, share = mutual_information_bits(score, truth)
    # Two measures of the head of the ranking, which is the part inference actually uses: how many of
    # the hundred best-scoring pairs are real, and how much of the truth is reached before precision
    # falls under a half. Average precision averages over the whole curve and can hide both.
    order = np.argsort(-score)
    top = truth[order]
    k = min(100, len(top))
    p_at_100 = float(top[:k].mean())
    hits = np.cumsum(top)
    prec = hits / np.arange(1, len(top) + 1)
    reach = np.flatnonzero(prec >= 0.5)
    r_at_p50 = float(hits[reach[-1]] / truth.sum()) if len(reach) else 0.0
    return {**out, "ap": ap, "ap_baseline": base, "lift": ap / base, "bits": bits,
            "bits_share": share, "auroc": float(roc_auc_score(truth, score)),
            "p_at_100": p_at_100, "r_at_p50": r_at_p50}


#: The narrow width a map is asked for in the supplementary arms (`map20:`). The main arms take
#: FIXED_K, the same number of axes the kept PCA keeps. t-SNE cannot go above three either way.
MAP_COMPONENTS = 20

#: The width EVERY arm is built at, so that no comparison in the figure confounds the method with
#: the number of axes. The kept setting takes 99 % of the variance, which on this corpus is 313
#: components, so fixing 313 leaves the reference itself unchanged and brings every other arm onto
#: the same foundation. Only the component sweep overrides it, because the width is its subject.
#: (Einar 2026-12-19: "obviously the comparisons need to have the same foundation".)
FIXED_K = 313


def remap(E, method, seed=SEED, k=None):
    """One embedding method applied to the integrated space, rows that are covered only.

    PCA (the setting in force) is the space `make_features` already returns, so it is the identity."""
    covered = np.isfinite(E).any(axis=1)
    X = np.nan_to_num(E[covered]).astype(np.float64)
    if method in ("pca", "", None):
        return E
    # Einar 2026-12-19: a map is asked for the SAME number of axes the kept PCA keeps, so the only
    # thing that differs between the arms is the method. t-SNE is the exception below: Barnes-Hut
    # cannot go above three, and the panel says so rather than pretending otherwise.
    k = int(k if k is not None else MAP_COMPONENTS)
    k = max(2, min(k, X.shape[1], len(X) - 2))
    if method == "umap":
        import umap
        Y = umap.UMAP(n_components=k, n_neighbors=25, min_dist=0.0,
                      random_state=seed).fit_transform(X)
    elif method == "phate":
        import phate
        Y = phate.PHATE(n_components=k, knn=25, random_state=seed,
                        verbose=0).fit_transform(X)
    elif method == "tsne":
        from sklearn.manifold import TSNE
        Y = TSNE(n_components=3, init="pca", random_state=seed).fit_transform(X)
    elif method == "spectral":
        from sklearn.manifold import SpectralEmbedding
        Y = SpectralEmbedding(n_components=k, n_neighbors=25,
                              random_state=seed).fit_transform(X)
    elif method == "isomap":
        from sklearn.manifold import Isomap
        Y = Isomap(n_components=k, n_neighbors=25).fit_transform(X)
    elif method == "rand20":
        # the control for the compression itself: 20 axes of the SAME foundation, chosen at random
        rng = np.random.default_rng(seed)
        Y = X[:, rng.choice(X.shape[1], min(k, X.shape[1]), replace=False)]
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
    # the column lists travel with the blocks: dropping a column from an RNA block without
    # dropping its name left every split-half and per-study method unable to tell which study a
    # column came from, and they stopped with "_halve: no column list matches block ..."
    cols = {k: list(v) for k, v in D.get("rna_columns", {}).items()}
    keymap = {n: k for n, k in RNA_BLOCK_KEY.items()}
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
        key = keymap.get(n, n if n in cols else None)
        if key is not None and len(cols.get(key, ())) == len(keep):
            cols[key] = [c for c, k in zip(cols[key], keep) if k]
    out = {**D, "blocks": blocks}
    if cols:
        out["rna_columns"] = cols
    return out


def embedding(D, cfg):
    """The integrated embedding of one configuration, with the interaction-count views left out.

    A setting may be a COMPOSITION, written `a && b && c`: each part names one decision, and the
    parts are applied together. That is what lets a panel take the winner of the panel before it as
    its input instead of starting again from the setting in force, which is how the figure reads
    (Einar 2026-12-19: "the previous panel dictates the input"). The separator is `&&` and not `+`
    because several configuration names contain a plus sign.

    `map:<method>` replaces the linear space with that method, applied to the components the
    composition already decided on, so the only thing that differs between the map arms is the
    method itself.
    """
    from parascape import label_benchmark as LB
    method = rule = None
    mapk = space = weights = anchor = colw = factor = ranking = prep = scram = colw2 = conc = None
    fill = None
    base = None
    parts = [t.strip() for t in cfg.split("&&")] if isinstance(cfg, str) else [cfg]
    for t in parts:
        if not isinstance(t, str):
            base = t
        elif re.match(r"^map\d+:", t):
            # `map20:umap` asks that method for 20 axes. The width a map is asked for is a free
            # parameter of the method, so the panel sweeps it and reports each method at its best
            # rather than fixing one width that happens to suit one of them (Einar 2026-12-19).
            method, mapk = t.split(":", 1)[1], int(t[3:t.index(":")])
        elif t.startswith("map:"):
            method = t[4:]
        elif t.startswith("cols:"):
            rule = t[5:]
        elif t.startswith("cw2:"):
            # The SAME column weighting, applied AFTER the rank transform. Applied before it (cw:)
            # it does nothing at all: the rank of x * w is the rank of x, so every cw: arm of the
            # staircase scored bit-identically and that level compared nothing (instruction 144,
            # 2026-12-31). This is the order in which a weight can still be felt.
            colw2 = t[4:]
        elif t.startswith("cw:"):
            colw = t[3:]
        elif t.startswith("anchor:"):
            anchor = t[7:]
        elif t.startswith("rawanchor:"):
            # The same arms on the UNCORRECTED RNA view, so each one replaces the working correction
            # instead of subtracting from it. Needs the corpus built for level 3.2, which is the only
            # one that carries the raw view. Einar 2026-12-19.
            anchor, base = t[10:], "all combined | RNA no correction"
        elif t.startswith("pcs:"):
            space = t[4:]
        elif t.startswith("shuffle:"):
            # `shuffle:genes` is the one genuine random arm: the rows of the FINISHED embedding are
            # permuted, so every column keeps its numbers and every pair of columns keeps its
            # correlation, and the only thing destroyed is WHICH GENE each row belongs to. Nothing
            # about the gene can be read from it, so its expected normalised AUPRC is zero and it
            # is the bottom of the scale the other arms are read against (Einar 2026-12-21).
            scram = t[8:]
        elif t.startswith("conc:"):
            # concentrate the signal of each study into fewer, stronger columns (Einar 2027-01-01)
            conc = t[5:]
        elif t.startswith("rank:"):
            ranking = t[5:]
        elif t.startswith("prep:"):
            prep = t[5:]
        elif t.startswith("impute:"):
            # What stands in for a measurement that was never made. The kept pipeline puts a zero
            # there (Einar 2026-12-22 asked what that costs), so the arms are: zeros, the column
            # median, and a value drawn at random from the column itself.
            fill = t[7:]
        elif t.startswith("space:"):
            factor = t[6:]
        elif t.startswith("weights:"):
            weights = t[8:]
        elif t:
            base = t
    cfg = LB.CURRENT if base is None else base
    if anchor is not None:
        # the raw arms correct the uncorrected block, which is a different block with its own columns
        raw = cfg == "all combined | RNA no correction"
        D = anchor_blocks(D, anchor, BATTERY_DIR,
                          block="rna_raw" if raw else "rna_centred", colkey="raw" if raw else "b")
    if colw is not None:
        D = weighted_columns(D, colw, BATTERY_DIR)
    names = [n for n in LB.config_blocks(D, cfg) if n not in INTERACTION_BLOCKS]
    if rule and rule != "all":
        D = select_columns(D, names, rule)
    if conc is not None:
        D = concentrate(D, conc)
    if ranking is not None:
        D = within_study(D, ranking)
    if colw2 is not None:
        D = weighted_columns(D, colw2, BATTERY_DIR)
    if prep is not None:
        D = prepare(D, names, prep)
    if fill is not None:
        D = impute(D, names, fill)
    if factor is not None:
        # Einar 2026-12-20: every method must be judged at the SAME width as the component count
        # the level before it chose. Until now a space: arm ignored that count and ran at the
        # 313-component default, so the PCA bar carried 600 axes and every alternative 313, and
        # the difference between them was partly a difference in width.
        want = space[:-2] if isinstance(space, str) and space.endswith("nw") else space
        E = factorised(D, names, factor,
                       k=FACTOR_K if want in (None, "", "all") else int(want))
    elif space is not None or weights is not None:
        E = reduced(D, names, space, weights)
    else:
        # NOT make_features: its PCA keeps 99 % of the variance, so a normalisation or a filter that
        # changes the variance structure silently changes the number of axes as well, and the arm is
        # then measured on a different foundation from the reference.
        E = reduced(D, names, str(FIXED_K))
    E = remap(E, method, k=mapk) if method else E
    if scram is not None:
        rng = np.random.default_rng(0 if scram in ("genes", "", "all") else abs(hash(scram)) % 2**31)
        E = np.asarray(E)[rng.permutation(len(E))]
    return E, names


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



def network_discovery(E, D, covered, top=(1000, 10000, 100000)):
    """What a setting would actually call, scored against an experimental NEGATIVE set.

    The pair levels score a balanced sample: known pairs against degree-matched decoys. A step that
    leaves those alone but invents new similarities between unlabelled genes is invisible there,
    because those pairs are never scored. Here every pair of genes with a measured hyperLOPIT
    compartment is ranked, and a pair whose two genes sit in DIFFERENT compartments counts as a false
    discovery: proteins in separate organelles are not in one complex.

    The negative set is experimental but not perfect - proteins in different compartments can still be
    functionally related through trafficking or a transient contact - so the same-compartment share is
    an upper bound on precision rather than truth. It is the same bound for every setting, which is
    what makes the comparison fair.
    """
    niche = np.asarray(D["labels"]["hyperLOPIT niche"][0], object)
    have = np.flatnonzero(np.array([isinstance(x, str) and x not in ("", "nan") for x in niche])
                          & np.asarray(covered, bool))
    if len(have) < 50:
        return {}
    V = E[have]
    V = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    Sm = V @ V.T
    iu = np.triu_indices(len(have), k=1)
    sim = Sm[iu]
    same = (niche[have][iu[0]] == niche[have][iu[1]])
    order = np.argsort(-sim)
    same = same[order]
    out = {"network_pairs": int(len(sim)), "network_chance": float(same.mean())}
    for k in top:
        if k < len(same):
            out[f"precision_at_{k}"] = float(same[:k].mean())
    hits = np.cumsum(same)
    prec = hits / np.arange(1, len(same) + 1)
    for level in (0.5, 0.3):
        reach = np.flatnonzero(prec >= level)
        out[f"calls_at_fdr{int((1 - level) * 100)}"] = int(reach[-1] + 1) if len(reach) else 0
    return out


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
    net = network_discovery(E, D, covered)
    if net:
        rows.append(dict(level="network", pair_set="all pairs, measured compartments", arm="real",
                         fold=-1, scored=net.pop("network_pairs"), positives=0, **net))
        log(f"network: precision at 10k {net.get('precision_at_10000', float('nan')):.3f} "
            f"(chance {net['network_chance']:.3f}), calls at 50 % FDR {net.get('calls_at_fdr50')}")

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
    global BATTERY_DIR
    # settings live at <battery>/settings/<slug>, and the anchor arms read <battery>/column_facts.tsv
    BATTERY_DIR = os.path.dirname(os.path.dirname(os.path.abspath(a.setting)))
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


# ==================================================================================== anchor arms (3.3)
COLUMN_FACTS = "column_facts.tsv"
ANCHOR_K = 4            # factors removed; 4-5 is the usual choice in co-expression work (Parsana 2019)
# The housekeeping set is taken from the product annotation, which comes from outside this corpus, and
# not from low variance inside it: a set chosen for being invariant here cannot then be used to judge
# whether removing its variation helps. The `hk-cv` arm is that circular version, kept on purpose so the
# panel shows what the circularity is worth.
STABLE_PRODUCTS = (r"ribosomal protein|proteasome|T-complex protein|chaperonin|tubulin|actin\b|"
                   r"glyceraldehyde-3-phosphate|ubiquitin\b|elongation factor")


def _project_out(X, basis, axis):
    """X with the span of `basis` removed along `axis` (0 = gene space, 1 = column space)."""
    B = np.asarray(basis, np.float64)
    B = B[np.isfinite(B).all(axis=1)]
    if not len(B):
        return X
    Q, _ = np.linalg.qr(B.T)                     # orthonormal columns spanning the factor space
    if axis == 1:                                 # factors over columns: X (genes x n), Q (n x k)
        return X - (X @ Q) @ Q.T
    return X - Q @ (Q.T @ X)                      # factors over genes: X (genes x n), Q (genes x k)


def _top_factors(R, k):
    """The k leading right singular vectors of R (rows x cols) -> (k x cols)."""
    R = np.nan_to_num(np.asarray(R, np.float64))
    R = R[:, np.isfinite(R).all(axis=0)] if False else R
    k = int(min(k, min(R.shape) - 1)) or 1
    _, _, Vt = np.linalg.svd(R - R.mean(axis=0, keepdims=True), full_matrices=False)
    return Vt[:k]


def _column_facts(out_dir, labels):
    path = os.path.join(out_dir, COLUMN_FACTS)
    if not os.path.exists(path):
        raise SystemExit(f"the anchor arms need {path}; run scripts/infer_bench/f2_column_facts.py first")
    f = pd.read_csv(path, sep="\t", index_col=0)
    f = f.reindex(labels)
    f["study"] = f["study"].astype(str)
    f["stage"] = f["stage"].fillna("").astype(str)
    return f


def _stable_genes(D):
    """Genes whose product annotation puts them in a canonical housekeeping class."""
    import re
    names = [str(x) for x in D["product"]]
    return [i for i, x in enumerate(names) if re.search(STABLE_PRODUCTS, x, re.I)]


def anchor_blocks(D, kind, out_dir, k=ANCHOR_K, seed=0, block="rna_centred", colkey="b"):
    """A copy of D with the centred RNA block corrected by one anchor.

    Every arm estimates a k-dimensional space of unwanted variation and projects it out; what differs is
    only where the estimate comes from, which is the thing the panel compares.

      dup        replicate columns of the same sample              (RUVs)
      prps       pseudo-samples per study and stage, matched
                 across studies by stage                            (RUV-III / PRPS, Molania 2023)
      untreated  the untreated arm of each study, centred by stage
      hk-stable  ribosome / proteasome / chaperonin genes           (RUVg, set defined outside the corpus)
      hk-cv      the lowest-variance genes across studies           (RUVg, set defined FROM this corpus)
      random     100 genes drawn at random                          (negative control for the three above)
      pcrm       the leading components of the block itself         (no anchor at all, Parsana 2019)
      none       nothing removed                                    (the kept setting)
    """
    if kind in (None, "none"):
        return D
    if block not in D["blocks"]:
        raise SystemExit(f"anchor {kind}: this corpus has no block {block}")
    X = np.asarray(D["blocks"][block], np.float64).copy()
    labels = list(D["rna_columns"][colkey])
    good = np.isfinite(X).all(axis=1)                     # genes measured in every column of the block
    Xg = X[good]
    if kind == "pcrm":
        basis, axis = _top_factors(Xg, k), 1              # leading components over the columns
    elif kind in ("hk-stable", "hk-cv", "random"):
        if kind == "hk-stable":
            rows = [i for i in _stable_genes(D) if good[i]]
        elif kind == "random":
            rows = list(np.random.default_rng(seed).choice(np.flatnonzero(good), 100, replace=False))
        else:
            v = Xg.std(axis=1)
            rows = list(np.flatnonzero(good)[np.argsort(v)[:200]])
        if len(rows) < k + 1:
            raise SystemExit(f"anchor {kind}: only {len(rows)} control genes")
        basis, axis = _top_factors(X[rows], k), 1         # factors over columns from control genes
    else:
        f = _column_facts(out_dir, labels)
        if kind == "dup":
            key = f["duplicate_of"].fillna("").astype(str)
            groups = [np.flatnonzero((key == v).to_numpy()) for v in sorted(set(key) - {""})]
            groups = [g for g in groups if len(g) > 1]
            rows = []
            for g in groups:                               # replicate columns differ only technically
                blk = Xg[:, g]
                rows.append(blk - blk.mean(axis=1, keepdims=True))
            if not rows:
                raise SystemExit("anchor dup: no replicate groups")
            basis, axis = _top_factors(np.concatenate(rows, axis=1).T, k), None
        elif kind in ("prps", "untreated"):
            if kind == "prps":
                keys = list(zip(f["study"], f["stage"]))
                want = [i for i, s in enumerate(f["stage"]) if s]
            else:
                keys = list(zip(f["study"], f["stage"]))
                want = [i for i, (u, s) in enumerate(zip(f["untreated"], f["stage"])) if bool(u) and s]
            bag = {}
            for i in want:
                bag.setdefault(keys[i], []).append(i)
            ps = {g: Xg[:, cols].mean(axis=1) for g, cols in bag.items() if len(cols) >= (2 if kind == "prps" else 1)}
            if len(ps) < 3:
                raise SystemExit(f"anchor {kind}: only {len(ps)} pseudo-samples")
            res = []
            for stage in sorted({g[1] for g in ps}):       # same biology, different study = unwanted
                P = np.stack([v for g, v in ps.items() if g[1] == stage])
                if len(P) > 1:
                    res.append(P - P.mean(axis=0, keepdims=True))
            if not res:
                raise SystemExit(f"anchor {kind}: no matched pseudo-replicates")
            basis, axis = _top_factors(np.concatenate(res, axis=0), k), None
        else:
            raise SystemExit(f"unknown anchor {kind}")
    if axis is None:                                       # the factors live in gene space
        full = np.zeros((basis.shape[0], len(X)), np.float64)
        full[:, np.flatnonzero(good)] = basis
        Xc = _project_out(X[good], full[:, np.flatnonzero(good)], 0)
    else:
        Xc = _project_out(Xg, basis, 1)
    X[good] = Xc
    E = dict(D)
    E["blocks"] = dict(D["blocks"])
    E["blocks"][block] = X.astype(np.float32)
    return E


# ============================================================== how much each study counts (level 2.5)
def column_weights(D, out_dir, scheme):
    """Per-column weights for the RNA blocks under one weighting scheme.

    `cluster_all.weighted` divides each block by the square root of its column count, so blocks are
    equalised, but inside a block every column counts the same: a study contributing 100 conditions
    carries 50 times the weight of one contributing 2. That is the kept setting ("sample"), and the
    alternatives below say what happens if a study, rather than a sample, is the unit.

      sample  every column the same                                     (kept)
      study   every study the same: 1/sqrt(n) on a study of n columns
      sqrt    halfway between the two: 1/n**0.25
      cap10   a study counts fully up to ten columns, less beyond
    """
    labels = {"rna_centred": "b", "rna_contrasts": "c"}
    path = os.path.join(out_dir, COLUMN_FACTS)
    if not os.path.exists(path):
        raise SystemExit(f"the weighting arms need {path}; run scripts/infer_bench/f2_column_facts.py")
    table = pd.read_csv(path, sep="\t", index_col=0)
    of_column = table["study"].astype(str).to_dict()
    out = {}
    for block, key in labels.items():
        cols = list(D["rna_columns"][key])
        # a contrast column names the study it came from, so the fallback reads it off the label
        study = np.array([of_column.get(c, str(c).split("|")[0]) for c in cols])
        n = pd.Series(study).map(pd.Series(study).value_counts()).to_numpy().astype(float)
        if scheme == "sample":
            w = np.ones_like(n)
        elif scheme == "study":
            w = 1.0 / np.sqrt(n)
        elif scheme == "sqrt":
            w = n ** -0.25
        elif scheme == "cap10":
            w = np.minimum(1.0, np.sqrt(10.0 / n))
        else:
            raise SystemExit(f"unknown column weighting {scheme}")
        out[block] = w / w.mean()         # the block keeps its total weight; only the share moves
    return out


def weighted_columns(D, scheme, out_dir):
    """A copy of D whose RNA blocks carry the column weights of `scheme`."""
    if scheme in (None, "sample"):
        return D
    w = column_weights(D, out_dir, scheme)
    E = dict(D)
    E["blocks"] = dict(D["blocks"])
    for block, v in w.items():
        if block in E["blocks"]:
            E["blocks"][block] = (np.asarray(E["blocks"][block], np.float64) * v).astype(np.float32)
    return E


# ================================================== reproducibility as a false-discovery rate (IDR idea)
# Every RNA view has its own column list, and a view split by column index instead of by study puts
# the same study in both halves, which makes the halves agree for free and inflates precision. Only
# rna_centred and rna_contrasts were mapped here at first, so every other normalisation arm was
# scored on a leaking split (found 2026-12-19). A block named rna_* with no column list now raises.
RNA_BLOCK_KEY = {"rna_centred": "b", "rna_contrasts": "c", "rna_median_mad": "m", "rna_raw": "raw",
                 "rna_quantile": "q", "rna_quantile_study": "qs", "rna_combat_nodesign": "cb0",
                 "rna_combat_lineage": "cbL", "rna_rbe_lineage": "rbeL"}


def rna_block_keys(D):
    """Block name -> its key in D["rna_columns"], for every RNA view this corpus carries."""
    out = {}
    for name in D["blocks"]:
        if not name.startswith("rna"):
            continue
        key = RNA_BLOCK_KEY.get(name, name if name in D["rna_columns"] else None)
        if key is None or len(D["rna_columns"][key]) != np.asarray(D["blocks"][name]).shape[1]:
            raise SystemExit(f"_halve: no column list matches block {name}; splitting it by column "
                             f"index would put one study in both halves")
        out[name] = key
    return out


def _halve(D, seed=0):
    """Two copies of D whose evidence columns are disjoint: RNA split by STUDY, every other block split
    at random. A block with one column is dropped from both, since sharing it would make the halves
    agree for free."""
    rng = np.random.default_rng(seed)
    label_of = rna_block_keys(D)
    # Balance the two halves by COLUMN COUNT, not by study count: the largest study carries 99 columns
    # against a median of 4, so alternating studies in a shuffled order can hand one half most of the
    # evidence and the split-to-split spread then measures the draw rather than the setting.
    size = {}
    for c in D["rna_columns"]["b"]:
        size[c.split("|")[0]] = size.get(c.split("|")[0], 0) + 1
    studies = sorted(size)
    rng.shuffle(studies)
    studies.sort(key=lambda s: -size[s])
    # one permutation per block, drawn once, so both halves see the same draw and a new seed redraws it
    orders = {n: rng.permutation(np.asarray(B).shape[1])
              for n, B in D["blocks"].items() if n not in label_of}
    load = [0, 0]
    side = {}
    for s in studies:
        half = 0 if load[0] <= load[1] else 1
        side[s] = half
        load[half] += size[s]
    out = []
    for half in (0, 1):
        E = dict(D)
        E["blocks"] = {}
        E["rna_columns"] = dict(D["rna_columns"])
        for name, B in D["blocks"].items():
            B = np.asarray(B)
            if B.shape[1] < 2:
                # a one-column block cannot be split; both halves keep it, which is one column of
                # 1,308 and leaves the gene universe identical in the two halves
                E["blocks"][name] = B
                continue
            if name in label_of:
                cols = list(D["rna_columns"][label_of[name]])
                keep = np.array([side.get(c.split("|")[0], 0) == half for c in cols])
                E["rna_columns"][label_of[name]] = [c for c, k in zip(cols, keep) if k]
            else:
                # every seed must redraw this too, or the non-RNA blocks are split identically in
                # every repeat and the error bar only reflects the RNA draw
                order = orders[name]
                keep = np.zeros(B.shape[1], bool)
                keep[order[np.arange(B.shape[1]) % 2 == half]] = True
            # a half that would be left with nothing keeps the whole block: every configured block
            # must still exist, and a two-column block splits one and one
            E["blocks"][name] = B[:, keep] if keep.sum() else B
        out.append(E)
    return out



def _top_pairs(E, covered, n_top):
    """The n_top most similar gene pairs of an embedding, as a set of packed indices."""
    idx = np.flatnonzero(covered)
    V = E[idx]
    V = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    S = (V @ V.T).astype(np.float32)
    iu = np.triu_indices(len(idx), k=1)
    sim = S[iu]
    n_top = int(min(n_top, len(sim)))
    cut = np.argpartition(-sim, n_top - 1)[:n_top]
    a, b = idx[iu[0][cut]], idx[iu[1][cut]]
    return set((np.minimum(a, b).astype(np.int64) << 20 | np.maximum(a, b)).tolist()), len(sim)


def reproducibility(D, cfg, seed=0, tops=(1000, 10000, 100000)):
    """How much of what a setting calls survives when the evidence is split in two.

    A pair driven by something real is found from either half of the studies; a pair driven by one
    study's artefact is not. So the share of the top calls that both halves agree on is a false
    discovery rate that needs no annotation at all, which is what the compartment measure cannot give
    (it is bounded by how incomplete hyperLOPIT is). This is the irreproducible-discovery idea of
    Li, Brown, Huang and Bickel (2011) applied to the two halves of the corpus.

    Reported against the overlap expected by chance, so a setting cannot win by calling everything.
    """
    out = {}
    halves = _halve(D, seed)
    tops_sets = []
    for H in halves:
        E, _names = embedding(H, cfg)
        cov = np.isfinite(E).all(axis=1)
        tops_sets.append((E, cov))
    shared = tops_sets[0][1] & tops_sets[1][1]
    if shared.sum() < 200:
        return {}
    for n in tops:
        sa, total = _top_pairs(tops_sets[0][0], shared, n)
        sb, _ = _top_pairs(tops_sets[1][0], shared, n)
        hit = len(sa & sb)
        chance = n * n / max(total, 1)
        out[f"repro_at_{n}"] = float(hit / n)
        out[f"idr_at_{n}"] = float(max(0.0, 1.0 - (hit - chance) / max(n - chance, 1)))
    out["genes_shared"] = int(shared.sum())
    return out


# ============================================ the readout: recall from labels, precision from splitting
PR_GRID = (1000, 2500, 5000, 10000, 25000, 50000, 100000, 250000)


def known_pairs_packed(D, covered):
    """Every measured experimental pair, packed, restricted to genes the embedding covers."""
    from parascape import infer_benchmark as IB
    ids = np.asarray(D["ids"], str)
    idx = {g: i for i, g in enumerate(ids)}
    out = set()
    for P in measured_pair_sets(D, idx, IB.pair_sets(idx)).values():
        for a, b in P:
            if covered[a] and covered[b]:
                out.add(int(min(a, b)) << 20 | int(max(a, b)))
    return out


def precision_recall(D, cfg, seed=0, grid=PR_GRID):
    """One curve per setting: how much known biology is called, and how much of it holds up.

    Recall comes from the gold standards, which is the half incompleteness does not bias - a known
    pair stays known however many untested pairs exist. Precision comes from splitting the evidence
    in two, which is the half annotation cannot give honestly: a true pair nobody has tested yet is
    counted as a false positive by any annotation-based precision, and that bias is unknown and
    differs between settings. Reproducibility has no such bias.

    Returns recall and reproducible share at each cut-off, and the recall reached while the calls are
    still more than half reproducible.
    """
    E, _names = embedding(D, cfg)
    covered = np.isfinite(E).all(axis=1)
    known = known_pairs_packed(D, covered)
    if not known:
        return {}
    halves = [embedding(H, cfg)[0] for H in _halve(D, seed)]
    shared = covered.copy()
    for A in halves:
        shared &= np.isfinite(A).all(axis=1)
    out = {"known_pairs": len(known), "genes": int(shared.sum())}
    best = 0.0
    for n in grid:
        full, total = _top_pairs(E, covered, n)
        recall = len(full & known) / len(known)
        sa, _ = _top_pairs(halves[0], shared, n)
        sb, _ = _top_pairs(halves[1], shared, n)
        chance = n * n / max(total, 1)
        repro = max(0.0, (len(sa & sb) - chance) / max(n - chance, 1))
        out[f"recall_at_{n}"] = float(recall)
        out[f"repro_at_{n}"] = float(repro)
        if repro >= 0.5:
            best = max(best, recall)
    out["recall_at_repro50"] = float(best)
    return out


def pairs_for_coverage(E, covered, target_genes, cap=2_000_000):
    """The best pairs, taken until they touch `target_genes` distinct genes.

    A fixed cut-off of N pairs rewards a map that collapses the genes into a few dense clusters: its
    top pairs all fall inside them, so recall and reproducibility both look good over a small corner
    of the genome. PHATE touches 1,019 genes in its top 10,000 pairs where the linear space touches
    3,653. Matching the genes covered instead of the pairs called removes that advantage, and the
    number of pairs it took is reported, since a setting needing more of them is the concentrated one.
    """
    n = 1000
    while n <= cap:
        s, total = _top_pairs(E, covered, n)
        a = np.fromiter(s, dtype=np.int64, count=len(s))
        genes = np.unique(np.concatenate([a >> 20, a & ((1 << 20) - 1)]))
        if len(genes) >= target_genes or n >= min(cap, total):
            return s, n, len(genes)
        n *= 2
    return s, n, len(genes)


def precision_recall_matched(D, cfg, seed=0, target_genes=3000):
    """Recall and reproducibility compared at the SAME number of genes covered, not the same number
    of pairs called."""
    E, _names = embedding(D, cfg)
    covered = np.isfinite(E).all(axis=1)
    known = known_pairs_packed(D, covered)
    if not known:
        return {}
    full, n_used, n_genes = pairs_for_coverage(E, covered, target_genes)
    halves = [embedding(H, cfg)[0] for H in _halve(D, seed)]
    shared = covered.copy()
    for A in halves:
        shared &= np.isfinite(A).all(axis=1)
    sa, total = _top_pairs(halves[0], shared, n_used)
    sb, _ = _top_pairs(halves[1], shared, n_used)
    chance = n_used * n_used / max(total, 1)
    return {"m_pairs_used": int(n_used), "m_genes_covered": int(n_genes),
            "m_recall": float(len(full & known) / len(known)),
            "m_repro": float(max(0.0, (len(sa & sb) - chance) / max(n_used - chance, 1)))}

# ============================================ alternatives to PCA as the factorisation (level 2.6)
FACTOR_K = 313          # the kept setting keeps 313 components (99 % of the variance), so every arm
                        # that can take a component count takes the same one and only the method differs


def _block_matrix(D, names):
    """The weighted block matrix the kept setting factorises, and the rows it covers."""
    from parascape import cluster_all as CA
    blocks = {n: D["blocks"][n] for n in names}
    w = {n: float(D["curated_weights"].get(n.split(":")[-1], 0.0)) or 1.0 for n in names}
    E, rows = CA.weighted(blocks, w, None)
    return np.nan_to_num(np.asarray(E)[rows]).astype(np.float64), rows


def _embed_similarity(S, k):
    """An embedding whose inner products reproduce a similarity matrix (classical scaling).

    Network fusion and rank averaging produce a similarity, not a space, and everything downstream
    scores the cosine of a space. Taking the leading eigenvectors of the centred similarity is the
    standard way across: the ordering of the strongest pairs is preserved, the weakest is not, which
    is the right trade here because only the top calls are ever scored.
    """
    S = np.asarray(S, np.float64)
    S = 0.5 * (S + S.T)
    n = len(S)
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ S @ J
    k = int(min(k, n - 1))
    vals, vecs = np.linalg.eigh(B)
    take = np.argsort(-vals)[:k]
    return vecs[:, take] * np.sqrt(np.maximum(vals[take], 0.0))[None, :]


#: Einar 2026-12-20: "a part of the tests is testing BIONIC on whitened and united and straight and
#: centred data, and the same for the others". A `space:` arm never saw the component count or the
#: whitening of the levels before it, because that branch replaces the PCA branch entirely, so
#: every method was judged on one preparation and only PCA on the whitened components. `prep:`
#: makes the preparation an explicit, equal part of the setting.
PREPS = ("straight", "centred", "unit", "whitened")



def impute(D, names, how, seed=0):
    """What stands in for a measurement that was never made.

    The pipeline keeps `zeros`: a missing value becomes zero once the embedding is assembled, which
    on a centred column is the column mean and on any other column is a value the measurement never
    took. The alternatives are `median`, the median of the column over the genes it DID measure,
    and `random`, a value drawn at random from those same measured values, which keeps the
    distribution of the column and destroys only which gene carries which value. `random` is
    therefore the control: whatever a panel gains over it is information, not shape.
    """
    rng = np.random.default_rng(seed)
    blocks = dict(D["blocks"])
    for n in names:
        B = np.asarray(blocks[n], np.float64)
        if B.ndim == 1:
            B = B[:, None]
        if not np.isnan(B).any():
            continue
        B = B.copy()
        for j in range(B.shape[1]):
            miss = np.isnan(B[:, j])
            if not miss.any():
                continue
            seen = B[~miss, j]
            if len(seen) == 0:
                B[miss, j] = 0.0
            elif how == "median":
                B[miss, j] = float(np.median(seen))
            elif how == "random":
                B[miss, j] = rng.choice(seen, size=int(miss.sum()), replace=True)
            else:                                   # "zeros": what the pipeline does today
                B[miss, j] = 0.0
        blocks[n] = B
    return {**D, "blocks": blocks}


def prepare(D, names, how):
    """Each block transformed the same way before any method sees it.

    straight   the values as the blocks carry them, nothing done
    centred    every column on its own mean
    unit       every column on its own mean and standard deviation (a z-score)
    whitened   the block rotated onto uncorrelated axes of equal variance (PCA, whiten=True)

    Missing values stay missing: a method that fills them does its own filling, as before."""
    if how in (None, "", "straight"):
        return D
    if how not in PREPS:
        raise SystemExit("unknown prep %r; choose one of %s" % (how, ", ".join(PREPS)))
    E = dict(D)
    E["blocks"] = dict(D["blocks"])
    for name in names:
        B = np.asarray(D["blocks"][name], np.float64).copy()
        ok = np.isfinite(B)
        mu = np.where(ok.any(0), np.nanmean(np.where(ok, B, np.nan), axis=0), 0.0)
        B = B - mu
        if how in ("unit", "whitened"):
            sd = np.nanstd(np.where(ok, B, np.nan), axis=0)
            sd[~np.isfinite(sd) | (sd <= 0)] = 1.0
            B = B / sd
        if how == "whitened" and B.shape[1] > 2:
            from sklearn.decomposition import PCA
            X = np.nan_to_num(B)
            k = min(B.shape[1], max(2, len(X) - 1))
            W = PCA(n_components=k, whiten=True, random_state=0).fit_transform(X)
            B = W
            ok = np.ones(B.shape, bool)
        B[~ok] = np.nan
        E["blocks"][name] = B.astype(np.float32)
    return E


def concentrate(D, mode):
    """Put the signal of a study into fewer, stronger columns, WITHOUT losing which column it was.

    Einar 2027-01-01: "is there any way we could concentrate signal like this?", after noting that
    a maximum projection over the conditions of a study would collapse two genes that peak in
    different conditions into the same description. That is the property every mode here keeps: a
    gene is still described by WHERE in the study it stands out, not only by how much.

      pca<k>    the top k principal components of the study, fitted on its own genes. A module
                shared by many genes loads on one or two of them while independent noise spreads
                over all of them, so the signal concentrates by itself; the component keeps the
                conditions it came from in its loadings. It also makes every study contribute k
                columns instead of 3 or 750, which is the study-size imbalance as well.
      top<m>    each gene keeps its m most extreme conditions in that study and zero elsewhere:
                "strongly up in conditions 7 and 12", not "strongly up somewhere".
      soft<t>   soft thresholding at t spreads: everything nearer the centre than t is pulled to
                zero, so thousands of near-zero columns stop each adding a little noise.

    A study of one column has no ordering of its own and is left alone. `pca` changes the width of
    a block, so the column names are rebuilt as `<study>|PC<i>`; it cannot be combined with the
    column weights, which are keyed by the original column names.
    """
    keys = rna_block_keys(D)
    E = dict(D)
    E["blocks"] = dict(D["blocks"])
    E["rna_columns"] = dict(D["rna_columns"])
    kind = "".join(ch for ch in mode if ch.isalpha())
    arg = "".join(ch for ch in mode if ch.isdigit() or ch == ".")
    if kind not in ("pca", "top", "soft") or not arg:
        raise SystemExit(f"concentrate: unknown mode {mode!r}; use pca<k>, top<m> or soft<t>")
    val = float(arg)
    for name, key in keys.items():
        B = np.asarray(D["blocks"][name], np.float64).copy()
        cols = list(D["rna_columns"][key])
        by = {}
        for j, c in enumerate(cols):
            by.setdefault(str(c).split("|")[0], []).append(j)
        if kind == "pca":
            pieces, names = [], []
            for study, idx in by.items():
                X = B[:, idx]
                if len(idx) < 2:
                    pieces.append(X)
                    names.extend(cols[j] for j in idx)
                    continue
                ok = np.isfinite(X)
                Xc = np.where(ok, X, np.nan)
                mu = np.nanmean(Xc, axis=0)
                Xc = np.where(ok, Xc - mu, 0.0)
                k = int(min(val, len(idx) - 1, Xc.shape[0] - 1))
                if k < 1:
                    pieces.append(X)
                    names.extend(cols[j] for j in idx)
                    continue
                U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
                pieces.append(U[:, :k] * S[:k])
                names.extend(f"{study}|PC{i + 1}" for i in range(k))
            B = np.hstack(pieces)
            E["rna_columns"][key] = names
        else:
            for _study, idx in by.items():
                if len(idx) < 2:
                    continue
                X = B[:, idx]
                ok = np.isfinite(X)
                mu = np.nanmean(np.where(ok, X, np.nan), axis=0)
                sd = np.nanstd(np.where(ok, X, np.nan), axis=0)
                sd = np.where(sd > 0, sd, 1.0)
                Z = np.where(ok, (X - mu) / sd, 0.0)
                if kind == "top":
                    m = int(min(val, Z.shape[1]))
                    keep = np.zeros(Z.shape, bool)
                    order = np.argsort(-np.abs(Z), axis=1)[:, :m]
                    np.put_along_axis(keep, order, True, axis=1)
                    Z = np.where(keep, Z, 0.0)
                else:
                    Z = np.sign(Z) * np.maximum(np.abs(Z) - val, 0.0)
                B[:, idx] = np.where(ok, Z, np.nan)
        E["blocks"][name] = B.astype(np.float32)
    return E


def within_study(D, mode):
    """Make every study comparable with every other one WITHOUT assuming they share a scale.

    Einar 2026-12-20: the studies are run on different platforms with different outputs, so a
    z-score across a study conditions still assumes the two platforms share a transfer function
    between concentration and number. These arms do not.

      study     the rank of a gene across the conditions of its own study, centred on zero
      normal    the normal score of that rank, so the axis is still roughly gaussian
      quantile  quantile normalisation of the columns inside a study, then the ranks of `study`
      scramble  NEGATIVE CONTROL: the numbers and the distributions are kept and the GENES are
                permuted within each study, so nothing is comparable across studies any more

    A study with one column says nothing about its own ordering and is left alone."""
    import scipy.stats as st
    keys = rna_block_keys(D)
    E = dict(D)
    E["blocks"] = dict(D["blocks"])
    for name, key in keys.items():
        B = np.asarray(D["blocks"][name], np.float64).copy()
        cols = list(D["rna_columns"][key])
        by = {}
        for j, c in enumerate(cols):
            by.setdefault(str(c).split("|")[0], []).append(j)
        for _study, idx in by.items():
            if len(idx) < 2:
                continue
            X = B[:, idx]
            if mode == "quantile":
                # every column of the study gets the same distribution over genes before the ranks
                order = np.argsort(np.where(np.isfinite(X), X, np.inf), axis=0)
                ref = np.nanmean(np.sort(np.where(np.isfinite(X), X, np.nan), axis=0), axis=1)
                Q = np.empty_like(X)
                for j in range(X.shape[1]):
                    Q[order[:, j], j] = ref
                X = np.where(np.isfinite(X), Q, np.nan)
            if mode == "scramble":
                # The negative control of the comparability level (Einar 2026-12-21: "I want there
                # to be at least one that does very badly"). Every column keeps its numbers and its
                # distribution exactly; only WHICH GENE carries which number is permuted, and
                # independently in each study. Making studies comparable is pointless if the genes
                # they are compared on are not the same genes, so this arm is what the level looks
                # like when its whole purpose is removed, while every other property is untouched.
                rng = np.random.default_rng(abs(hash(_study)) % (2 ** 31))
                for j in range(X.shape[1]):
                    col = X[:, j]
                    ok = np.isfinite(col)
                    col[ok] = rng.permutation(col[ok])
                    X[:, j] = col
                B[:, idx] = X
                continue
            n = X.shape[1]
            R = st.rankdata(np.where(np.isfinite(X), X, np.nan), axis=1, nan_policy="omit")
            if mode == "normal":
                V = st.norm.ppf(R / (n + 1.0))
            else:
                V = (R - (n + 1.0) / 2.0) / n
            V[~np.isfinite(X)] = np.nan
            B[:, idx] = V
        E["blocks"][name] = B.astype(np.float32)
    return E


def _study_similarities(D, names, rows):
    """Cosine similarity over the genes, one matrix per STUDY for the RNA views and one per block
    for everything else. A study is where a measurement is self-consistent, so it is the unit the
    similarities are aggregated over (Einar 2026-12-20)."""
    keys = rna_block_keys(D)
    out = []
    for n in names:
        B = np.asarray(D["blocks"][n], np.float64)[rows]
        groups = []
        if n in keys:
            cols = list(D["rna_columns"][keys[n]])
            by = {}
            for j, c in enumerate(cols):
                by.setdefault(str(c).split("|")[0], []).append(j)
            groups = [B[:, idx] for idx in by.values() if len(idx) >= 2]
        else:
            groups = [B]
        for G in groups:
            if G.shape[1] < 2:
                continue
            G = np.nan_to_num(G)
            V = G / np.maximum(np.linalg.norm(G, axis=1, keepdims=True), 1e-12)
            out.append((V @ V.T).astype(np.float32))
    return out


def _rank_average(sims):
    """One similarity matrix from many: each is replaced by the RANKS of its pairs, and the ranks
    are averaged. Nothing is ever compared on a shared scale, which is the point."""
    import scipy.stats as st
    acc = np.zeros(sims[0].shape, np.float64)
    iu = np.triu_indices(len(sims[0]), k=1)
    for S in sims:
        r = st.rankdata(S[iu]) / len(iu[0])
        M = np.zeros(S.shape)
        M[iu] = r
        acc += M + M.T
    return acc / len(sims)


#: The reference the likelihood arms calibrate against. It must be DISJOINT from the labels the
#: benchmark scores on, or a setting is tuned on its own examination paper. STRING calibrates its
#: channels on KEGG for the same reason (Einar 2026-12-20).
CALIBRATION_LABEL = "KEGG pathway (copied by orthology)"
#: how fast the weight of secondary evidence decays in the weighted sum; YeastNet fits this to the
#: recall-precision curve, here it is fixed and the arms are compared at the same value
WS_DECAY = 2.0
#: how many pieces of evidence a gene pair keeps. The weight of the fourth is 1/(2*3) of the first,
#: so the tail changes no ordering and holding every study in memory is not worth 265 MB a study.
WS_KEEP = 3


def _reference_pairs(D, rows):
    """(annotated row index, membership sets) for the calibration label, on the covered rows."""
    y = D.get("labels", {}).get(CALIBRATION_LABEL)
    if y is None:
        raise SystemExit(f"no calibration label {CALIBRATION_LABEL!r} in this corpus")
    v = np.asarray(y[0], object)[rows]
    sets, idx = [], []
    for i, x in enumerate(v):
        if not isinstance(x, str) or x in ("", "nan"):
            continue
        terms = {t.strip() for t in x.replace("|", ";").split(";") if t.strip()}
        if terms:
            idx.append(i)
            sets.append(terms)
    return np.asarray(idx, int), sets


def _lls_curve(S, idx, sets, bins=20):
    """Map the raw similarity of one study onto a log-likelihood of functional linkage.

    YeastNet (Lee, Date, Adai & Marcotte, Science 2004; v2 PLoS ONE 2007): rank the gene pairs of
    THIS data set by its own score, bin them, and ask how much more often a bin holds pairs that
    share a reference annotation than pairs in general. LLS = ln[(P(I|D)/P(not I|D)) / (P(I)/P(not I))],
    so zero means the data set is no better than chance. The curve is fitted per data set, which is
    what makes a correlation of 0.6 in a noisy study worth less than 0.6 in a clean one, with no
    assumption that the two were measured the same way.

    Returns (x, y) for np.interp, or None when this data set carries no usable signal."""
    if len(idx) < 50:
        return None
    A = S[np.ix_(idx, idx)]
    iu = np.triu_indices(len(idx), k=1)
    v = A[iu].astype(np.float64)
    same = np.fromiter((len(sets[i] & sets[j]) > 0 for i, j in zip(*iu)), bool, len(iu[0]))
    pos, neg = int(same.sum()), int((~same).sum())
    if pos < 20 or neg < 20:
        return None
    prior = pos / neg
    order = np.argsort(v)
    edges = np.linspace(0, len(order), bins + 1).astype(int)
    xs, ys = [], []
    for b in range(bins):
        take = order[edges[b]:edges[b + 1]]
        if len(take) < 10:
            continue
        p = int(same[take].sum())
        n = len(take) - p
        # 0.5 keeps an empty cell from sending the score to infinity
        xs.append(float(np.median(v[take])))
        ys.append(float(np.log(((p + 0.5) / (n + 0.5)) / prior)))
    if len(xs) < 3:
        return None
    x = np.asarray(xs)
    y = np.asarray(ys)
    # the likelihood has to rise with the score of the data set, so the curve is made monotone
    # rather than left to wobble on the bins with least data
    from sklearn.isotonic import IsotonicRegression
    y = IsotonicRegression(increasing=True, out_of_bounds="clip").fit(x, y).predict(x)
    if float(y.max()) <= 0:
        return None                      # this study says nothing: YeastNet drops 4 of 18 this way
    return x, y


def likelihood_space(D, names, rows, k=None):
    """The YeastNet scheme: every study calibrated into a likelihood, then combined with weights
    that decay down the rank order so that correlated studies do not count twice.

      WS = LLS_0 + sum_i LLS_i / (D * i)

    Nothing is ever put on a shared scale, and a study that carries no signal is dropped by the
    calibration itself rather than by a threshold someone chose."""
    idx, sets = _reference_pairs(D, rows)
    sims = _study_similarities(D, names, rows)
    n = len(rows) if np.ndim(rows) else int(rows)
    top = None
    used = 0
    for S in sims:
        curve = _lls_curve(S, idx, sets)
        if curve is None:
            continue
        x, y = curve
        L = np.interp(S, x, y).astype(np.float32)
        np.maximum(L, 0.0, out=L)        # evidence below chance is not evidence against
        if top is None:
            top = np.zeros((WS_KEEP,) + L.shape, np.float32)
        # keep the strongest WS_KEEP pieces of evidence for every pair
        for s in range(WS_KEEP):
            swap = L > top[s]
            L[swap], top[s][swap] = top[s][swap], L[swap]
        used += 1
    if top is None or used < 2:
        raise SystemExit(f"likelihood space: {used} data sets passed calibration")
    W = top[0].astype(np.float64)
    for i in range(1, WS_KEEP):
        W += top[i] / (WS_DECAY * i)
    return W, used


def mashup_space(D, names, rows, k, restart=0.5):
    """Diffusion component analysis (Cho, Berger & Peng 2016): every network is replaced by the
    random-walk-with-restart profile of each gene, and one low-dimensional space is fitted to all
    the profiles at once. A gene is then described by where a walk starting at it tends to go,
    which is comparable between networks that share no scale.

    The profiles are never concatenated in memory: the randomized range finder only needs
    Q_i (Q_i^T W), so each network is touched once."""
    rng = np.random.default_rng(0)
    sims = _block_similarities(D, names, rows)
    if len(sims) < 2:
        raise SystemExit(f"mashup: only {len(sims)} usable networks")
    n = sims[0].shape[0]
    Q = []
    for S in sims:
        A = np.asarray(S, np.float64).copy()
        np.fill_diagonal(A, 0.0)
        A[A < 0] = 0.0
        d = A.sum(1)
        d[d <= 0] = 1.0
        P = A / d[:, None]
        # the stationary profile of a walk that restarts with probability (1 - restart)
        M = np.linalg.inv(np.eye(n) - restart * P) * (1.0 - restart)
        M = np.log(np.maximum(M, 1e-9))
        Q.append((M - M.mean(1, keepdims=True)).astype(np.float32))
    kk = int(min(k or 128, n - 1))
    W = rng.standard_normal((n, kk + 10))
    for _ in range(2):                                   # two power iterations
        Y = np.zeros_like(W)
        for M in Q:
            Y += M @ (M.T @ W)
        W, _ = np.linalg.qr(Y)
    Y = np.zeros_like(W)
    for M in Q:
        Y += M @ (M.T @ W)
    U, s, _ = np.linalg.svd(Y, full_matrices=False)
    return (U[:, :kk] * np.sqrt(np.maximum(s[:kk], 0))).astype(np.float64)


def _block_similarities(D, names, rows):
    """Cosine similarity over the genes, one matrix per block, on the covered rows."""
    out = []
    for n in names:
        B = np.asarray(D["blocks"][n], np.float64)[rows]
        if B.shape[1] < 2:
            continue
        B = np.nan_to_num(B)
        V = B / np.maximum(np.linalg.norm(B, axis=1, keepdims=True), 1e-12)
        out.append((V @ V.T).astype(np.float32))
    return out


def factorised(D, names, kind, k=FACTOR_K):
    """The integrated space built by something other than PCA.

      nmf        non-negative parts-based factors        (needs a shifted, non-negative matrix)
      ica        independent rather than uncorrelated factors
      sparsepca  sparse loadings, so a factor names few columns
      kpca       cosine kernel PCA: the same idea in a non-linear feature space
      mofa       group factor analysis over the blocks as views, which models a missing block
                 instead of filling it with zeros           (Argelaguet 2018, mofapy2)
      snf        a similarity per block, fused as graphs    (Wang 2014, snfpy)
      rankavg    a similarity per block, rank-averaged      (no shared space at all)
      lls        every study calibrated into a likelihood of functional linkage against a
                 reference disjoint from the benchmark labels, combined with rank-decaying
                 weights                                   (YeastNet, Lee et al. 2004 / 2007)
      bionic     one graph convolution per network, fused and trained to reconstruct them all
                                                           (BIONIC-style, Forster et al. 2022)
      mashup     diffusion profiles of every network, one shared low-dimensional space
                                                           (Cho, Berger & Peng 2016)
      studyrank  a similarity per STUDY, rank-averaged      (no shared space, and no assumption
                 that two studies measured on different platforms share a scale)

    `mofa` is the one arm that cannot take the same component count: group factor analysis is built for
    tens of factors, not hundreds, so it runs at 50 and the panel says so.
    """
    X, rows = _block_matrix(D, names)
    if kind == "nmf":
        from sklearn.decomposition import NMF
        Z = NMF(n_components=min(k, min(X.shape) - 1), init="nndsvd", max_iter=120,
                random_state=0).fit_transform(X - X.min())
    elif kind == "ica":
        from sklearn.decomposition import FastICA
        Z = FastICA(n_components=min(k, min(X.shape) - 1), whiten="unit-variance",
                    max_iter=300, random_state=0).fit_transform(X)
    elif kind == "sparsepca":
        from sklearn.decomposition import MiniBatchSparsePCA
        Z = MiniBatchSparsePCA(n_components=min(k, min(X.shape) - 1), random_state=0,
                               max_iter=50).fit_transform(X)
    elif kind == "kpca":
        from sklearn.decomposition import KernelPCA
        Z = KernelPCA(n_components=min(k, len(X) - 1), kernel="cosine",
                      random_state=0).fit_transform(X)
    elif kind == "mofa":
        Z = _mofa_factors(D, names, rows, n_factors=50)
    elif kind == "lls":
        W, used = likelihood_space(D, names, rows)
        Z = _embed_similarity(W, k)
    elif kind == "bionic":
        try:
            import f2_bionic as BI
        except ImportError as exc:
            # torch is in the spacr environment and not in starplast. One arm that cannot run must
            # not take the level with it (2026-12-20: a missing torch killed the whole evidence
            # level, and with it the likelihood, Mashup and factorisation arms).
            raise RuntimeError("space:bionic needs torch (run this level on the spacr "
                               "environment): %s" % exc) from exc
        Z = BI.integrate(_block_similarities(D, names, rows), dim=k)
    elif kind == "mashup":
        Z = mashup_space(D, names, rows, k)
    elif kind == "studyrank":
        sims = _study_similarities(D, names, rows)
        if len(sims) < 2:
            raise SystemExit(f"space {kind}: only {len(sims)} usable studies")
        Z = _embed_similarity(_rank_average(sims), k)
    elif kind in ("snf", "rankavg"):
        import scipy.stats as st
        sims = _block_similarities(D, names, rows)
        if len(sims) < 2:
            raise SystemExit(f"space {kind}: only {len(sims)} usable blocks")
        if kind == "rankavg":
            S = _rank_average(sims)
        else:
            S = _fuse_networks(sims, k=20, t=10)
        Z = _embed_similarity(S, k)
    else:
        raise SystemExit(f"unknown space {kind}")
    # Every axis to unit variance, which is what whitening does to the kept PCA. Without it the
    # arms that do not whiten (kernel PCA, NMF, sparse PCA) are judged against a reference that
    # does, and panel G says whitening alone is worth 27 points. ICA already whitens; this leaves
    # it unchanged. (Einar 2026-12-19: every comparison on the same foundation.)
    Z = np.asarray(Z, np.float64)
    sd = Z.std(axis=0)
    Z = Z / np.where(sd > 0, sd, 1.0)
    out = np.full((len(D["ids"]), Z.shape[1]), np.nan, np.float32)
    out[rows] = Z
    return out


def _mofa_factors(D, names, rows, n_factors=50):
    """Group factor analysis over the blocks as views.

    Every other arm here factorises one matrix in which a gene not measured by a block carries a zero.
    MOFA takes the blocks as separate views and models what is missing as missing, which is the thing
    the kept setting cannot do and the reason this arm is worth the compute.
    """
    from mofapy2.run.entry_point import entry_point
    views, view_names = [], []
    for n in names:
        B = np.asarray(D["blocks"][n], np.float64)[rows]
        if B.shape[1] < 2:
            continue
        B[~np.isfinite(B)] = np.nan
        views.append([B])                         # one group, so each view is a list of one matrix
        view_names.append(n)
    ep = entry_point()
    ep.set_data_options(scale_views=True)
    ep.set_data_matrix(views, views_names=view_names, groups_names=["all"])
    ep.set_model_options(factors=n_factors, spikeslab_weights=True, ard_weights=True)
    ep.set_train_options(iter=200, convergence_mode="fast", gpu_mode=False, verbose=False, seed=0)
    ep.build()
    ep.run()
    # getExpectation() returns the factor matrix itself for a single group, not a list of groups;
    # indexing [0] took its first ROW and left a 1-D array (the IndexError of 2026-12-19).
    Z = ep.model.nodes["Z"].getExpectation()
    Z = Z[0] if isinstance(Z, (list, tuple)) else Z
    return np.asarray(Z, np.float64)


def _fuse_networks(sims, k=20, t=10):
    """Similarity network fusion (Wang 2014), written out rather than taken from snfpy.

    snfpy 0.2.2 calls sklearn check_array with force_all_finite, which scikit-learn 1.9 renamed, so the
    package cannot run here. The algorithm is short: each view is normalised to a transition matrix, a
    sparse version keeps only each gene k nearest neighbours, and every view is then diffused through
    the average of the others until they agree.
    """
    P, Sk = [], []
    for M in sims:
        W = np.asarray(M, np.float32).copy()
        np.fill_diagonal(W, 0.0)
        W = np.maximum(W, 0.0)
        row = W.sum(axis=1, keepdims=True)
        Q = W / np.maximum(row, 1e-12) * 0.5
        np.fill_diagonal(Q, 0.5)
        P.append(Q)
        kk = min(k, W.shape[0] - 1)
        cut = np.partition(W, -kk, axis=1)[:, -kk][:, None]
        K = np.where(W >= cut, W, 0.0).astype(np.float32)
        Sk.append(K / np.maximum(K.sum(axis=1, keepdims=True), 1e-12))
    for _ in range(t):
        new = []
        for v in range(len(P)):
            others = sum(P[u] for u in range(len(P)) if u != v) / max(len(P) - 1, 1)
            new.append((Sk[v] @ others @ Sk[v].T).astype(np.float32))
        total = sum(n.sum() for n in new)
        P = [n / max(n.sum(), 1e-12) * (total / len(new)) for n in new]
    return sum(P) / len(P)
