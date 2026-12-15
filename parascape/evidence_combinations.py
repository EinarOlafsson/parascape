"""Which evidence carries the information: combinations of data types, each scored the way it can be used.

Figure 1 B and C (Einar 2026-12-02). Two kinds of evidence are scored separately, because a test made for one
kind misleads for the other:

* PER-GENE evidence (one value per gene and column: RNA-seq, MS abundance, ribosome profiling, chromatin, CRISPR
  fitness, conservation, sequence/structure, PTM) predicts a gene's labels. Scored as in the held-out label
  benchmark (`label_benchmark`): learners fitted on development gene families, macro F1 on held-out families,
  one value per label. Combinations: every type alone, every pair, every set with one type left out, all
  per-gene types, and ParaScape (all combined); shuffled labels are the reference.
* PAIRWISE evidence (a value per gene PAIR: IP-MS/proximity, crosslinks, co-mention, co-expression) says who
  binds whom, not what a gene is; counted per gene it only tracks how often a gene was pulled down. Scored as
  prediction of known interacting pairs: positives are known pairs, negatives degree-matched decoy pairs (same
  first gene, a second gene with as many known partners, no known pair); a gradient-boosted classifier on the
  pair weights is fitted on pairs of development genes and scored (average precision, AUROC) on pairs with a
  held-out gene. Every combination of the pairwise types, and ParaScape (all pairwise types plus the cosine
  similarity of the two genes' integrated profiles); labels shuffled in training are the reference.
"""
from __future__ import annotations

import itertools
import os
import pickle

import numpy as np
import pandas as pd

from . import label_benchmark as LB

#: per-gene data types (label_benchmark.TYPES names; RNA-seq is added through the ParaScape representation)
#: Per-gene data types. "crosslinks" is here as a PER-GENE type (Einar, 2026-12-03): the number of
#: crosslink partners a protein has is one value per gene, so it belongs in this benchmark as well
#: as in the pairwise one below, where crosslinks say who binds whom. It is appended rather than
#: inserted so that every configuration name built from the first eight types is unchanged.
PER_GENE = ("RNA-seq", "MS abundance", "ribosome profiling", "chromatin", "CRISPR fitness screens", "conservation",
            "sequence / structure", "PTM", "between-strain variation", "lineage breadth",
            "crosslinks")
#: the RNA-seq representation ParaScape uses (label_benchmark.PARA_CFG)
RNA_KEY = "c"
ALL_PER_GENE = "all per-gene types"
#: pairwise data types -> layers: graph.npz layers, plus (built by the caller, `study_comembership`,
#: `bait_prey_layer`) co-membership of published IP-MS/proximity study tables and reprocessed bait-prey pairs
PAIRWISE = {"IP-MS / proximity": ("ip_ms", "pulldown_reprocessed", "study_comembership", "bait_prey"),
            "crosslinks": ("xlms", "unwritten_interaction"),
            "co-mention": ("comention", "comention_ft"),
            "co-expression": ("coexpression",)}
PARASCAPE = "ParaScape"
DECOYS = 5


# ============================================================================================ per gene
def type_blocks(D: dict, t: str) -> list:
    """Block names of one per-gene data type in the label-benchmark inputs."""
    return list(LB.RNA[RNA_KEY]) if t == "RNA-seq" else list(D["members"].get(t, []))


def config_name(types) -> str:
    """The configuration name of a set of per-gene types; single types use the label-benchmark names."""
    types = tuple(types)
    if len(types) == 1:
        return f"RNA-seq only | {LB.RNA_NAMES[RNA_KEY]}" if types[0] == "RNA-seq" else f"{types[0]} only"
    if set(types) == set(PER_GENE):
        return ALL_PER_GENE
    return "combination | " + " + ".join(t for t in PER_GENE if t in types)


def combination_types(name: str, types=PER_GENE) -> tuple:
    """The per-gene types of a configuration name (inverse of `config_name`; ParaScape -> all types)."""
    if name in (ALL_PER_GENE, PARASCAPE, LB.PARA_CFG):
        return tuple(types)
    if name.startswith("RNA-seq only"):
        return ("RNA-seq",)
    if name.endswith(" only"):
        return (name[:-5],)
    if name.startswith("combination | "):
        return tuple(name[len("combination | "):].split(" + "))
    # category configurations (E25, the figure-1 UpSet) name their members the same way behind a different
    # prefix. 2026-12-14: this inverse was written for the per-gene names alone, so the E25 run raised
    # ValueError("not a combination name: 'categories: RNA'") after 12 h 43 min of CPU.
    if name.startswith(CATEGORY_PREFIX):
        return tuple(name[len(CATEGORY_PREFIX):].split(" + "))
    raise ValueError(f"not a combination name: {name!r}")


def per_gene_combinations(types=PER_GENE) -> list:
    """Type sets scored: each alone, every pair, every set with one type left out, all of them."""
    types = tuple(types)
    out = [(t,) for t in types] + list(itertools.combinations(types, 2))
    if len(types) > 3:
        out += [tuple(t for t in types if t != left) for left in types]
    out.append(types)
    seen, keep = set(), []
    for c in out:
        if frozenset(c) not in seen:
            seen.add(frozenset(c))
            keep.append(c)
    return keep


def per_gene_configs(D: dict, types=PER_GENE) -> dict:
    """{configuration: block names} for every scored per-gene combination (types without blocks skipped)."""
    have = [t for t in types if type_blocks(D, t)]
    return {(ALL_PER_GENE if set(c) == set(have) else config_name(c)): [b for t in c for b in type_blocks(D, t)]
            for c in per_gene_combinations(have)}


def per_gene_tasks(D: dict, shuffle_seeds=LB.SHUFFLE_SEEDS) -> list:
    """(configuration, label, arm, seed) tasks: every combination on every label, ParaScape, shuffled labels
    (all per-gene types)."""
    cfgs = list(per_gene_configs(D)) + [LB.PARA_CFG]
    t = [(c, lab, "real", 0) for c in cfgs for lab in D["labels"]]
    t += [(ALL_PER_GENE, lab, "shuffled labels", s) for lab in D["labels"] for s in shuffle_seeds]
    return t


def average_precision(right, confidence) -> float:
    """Area under the precision-recall curve of held-out calls ranked by calibrated confidence.

    The same quantity as the precision-recall panels of figure 1, per (configuration, label), so a
    combination can be read as AUPRC rather than only as F1 at one operating point (Einar,
    2026-12-03). Undefined, and returned as NaN, when no held-out call is right.
    """
    right = np.asarray(right, bool)
    confidence = np.asarray(confidence, float)
    ok = np.isfinite(confidence)
    if not right[ok].any():
        return float("nan")
    from sklearn.metrics import average_precision_score
    return float(average_precision_score(right[ok], confidence[ok]))


def score_per_gene(out: str, tasks=None) -> pd.DataFrame:
    """F1 and AUPRC per (configuration, label, arm, seed) from the stored task predictions."""
    D = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    rows = []
    for t in tasks if tasks is not None else per_gene_tasks(D):
        p = LB.task_file(out, t)
        if not os.path.exists(p):
            continue
        d = pickle.load(open(p, "rb"))
        cfg, lab, arm, seed = t
        s = LB.score_split(d, np.asarray(D["labels"][lab][0], object))["stack_all"]
        name = PARASCAPE if cfg == LB.PARA_CFG else cfg
        rows.append({"configuration": name if arm == "real" else "shuffled labels", "label": lab, "arm": arm,
                     "seed": seed, "f1": s["f1"], "precision": s["precision"], "recall": s["recall"],
                     "auprc": average_precision(s["right"], s["cal"]),
                     "types": " + ".join(combination_types(cfg)) if arm == "real" else ""})
    return pd.DataFrame(rows)


def top_combinations(F: pd.DataFrame, n_pairs: int = 5, n_leave_one_out: int = 3) -> list:
    """Configurations to show: every single type, the best pairs and leave-one-out sets (mean F1 over labels),
    all per-gene types, ParaScape and shuffled labels; ordered by mean F1, shuffled labels last."""
    m = F[F["arm"] == "real"].groupby("configuration")["f1"].mean()
    size = {c: len(combination_types(c)) for c in m.index}
    full = max(size.values()) if size else 0
    single = [c for c in m.index if size[c] == 1]
    pairs = list(m[[c for c in m.index if size[c] == 2]].sort_values(ascending=False).index[:n_pairs])
    loo = list(m[[c for c in m.index if size[c] == full - 1 and full > 3]].sort_values(ascending=False)
               .index[:n_leave_one_out])
    keep = single + pairs + loo + [c for c in (ALL_PER_GENE, PARASCAPE) if c in m.index]
    keep = list(m[keep].sort_values(ascending=False).index)
    return keep + (["shuffled labels"] if (F["configuration"] == "shuffled labels").any() else [])


# ============================================================================================ pairwise
def layer_weights(graph, ids) -> dict:
    """{layer: {(i, j) with i < j: weight}} from a graph.npz-style mapping, rows mapped to `ids` order."""
    gid = np.asarray(graph["gene_ids"]).astype(str)
    pos = {g: i for i, g in enumerate(np.asarray(ids).astype(str))}
    m = np.array([pos.get(g, -1) for g in gid])
    out = {}
    for name in sorted({k.split("__")[0] for k in graph if "__" in k}):
        a, b, w = m[np.asarray(graph[f"{name}__a"], int)], m[np.asarray(graph[f"{name}__b"], int)], graph[f"{name}__w"]
        d: dict = {}
        for x, y, v in zip(a, b, w):
            if x < 0 or y < 0 or x == y:
                continue
            k = (min(int(x), int(y)), max(int(x), int(y)))
            d[k] = max(d.get(k, 0.0), float(v))
        out[name] = d
    return out


def study_comembership(members: pd.DataFrame, ids, study="pmid", gene="gene_id", max_genes: int = 500):
    """A pair layer as a function of pairs: the sum over studies listing both genes of 1 / (genes the study
    lists), so a small pulldown counts more. Studies listing more than `max_genes` genes are left out: a
    table of most of the proteome says how abundant a protein is, not whom it binds."""
    pos = {g: i for i, g in enumerate(np.asarray(ids).astype(str))}
    m = members[[study, gene]].drop_duplicates()
    m = m[m[gene].astype(str).isin(pos)]
    m = m[m.groupby(study)[gene].transform("size") <= max_genes]
    size = m.groupby(study)[gene].transform("size").to_numpy(float)
    by_gene: dict = {}
    for st, g, n in zip(m[study], m[gene].astype(str), size):
        by_gene.setdefault(pos[g], {})[st] = 1.0 / n

    def weights(pairs):
        out = np.zeros(len(pairs))
        for k, (a, b) in enumerate(np.asarray(pairs, int)):
            sa, sb = by_gene.get(int(a)), by_gene.get(int(b))
            if sa and sb:
                out[k] = sum(w for st, w in sa.items() if st in sb)
        return out
    return weights


def bait_prey_layer(pairs_table: pd.DataFrame, ids, a="bait", b="prey", w="z") -> dict:
    """{(i, j): best enrichment} of bait-prey pairs (either order)."""
    pos = {g: i for i, g in enumerate(np.asarray(ids).astype(str))}
    d: dict = {}
    for x, y, v in zip(pairs_table[a].astype(str), pairs_table[b].astype(str), pairs_table[w].astype(float)):
        if x in pos and y in pos and x != y:
            k = (min(pos[x], pos[y]), max(pos[x], pos[y]))
            d[k] = max(d.get(k, 0.0), float(v))
    return d


def degree_matched_decoys(P: np.ndarray, known: set, n_genes: int, rng, per_positive: int = DECOYS) -> np.ndarray:
    """For each positive (a, b): pairs (a, c) with c in b's degree bin (known partners) and no known pair with a."""
    degree = np.zeros(n_genes, int)
    for a, b in known:
        degree[a] += 1
        degree[b] += 1
    bins = np.digitize(degree, [1, 2, 4, 8, 16, 32, 64])
    allg = np.arange(n_genes)
    by_bin = {k: allg[bins == k] for k in np.unique(bins)}
    out = []
    for a, b in np.asarray(P, int):
        pool = by_bin.get(bins[b], allg)
        for _ in range(per_positive):
            for _try in range(20):
                c = int(pool[rng.integers(len(pool))])
                if c != a and (min(a, c), max(a, c)) not in known:
                    out.append((a, c))
                    break
    return np.array(out, int).reshape(-1, 2)


def cosine_pairs(E: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Cosine similarity of the two genes of each pair (0 when either gene has no profile)."""
    E = np.nan_to_num(np.asarray(E, float))
    En = E / np.maximum(np.linalg.norm(E, axis=1, keepdims=True), 1e-12)
    return np.einsum("ij,ij->i", En[P[:, 0]], En[P[:, 1]])


def pair_features(pairs: np.ndarray, layers: dict, groups=PAIRWISE) -> pd.DataFrame:
    """One column per graph layer of the pairwise types (0 when the pair has no edge in that layer)."""
    cols = {}
    for t, names in groups.items():
        for nm in names:
            d = layers.get(nm, {})
            cols[f"{t}|{nm}"] = d(pairs) if callable(d) else [d.get((min(a, b), max(a, b)), 0.0) for a, b in pairs]
    return pd.DataFrame(cols)


def _bootstrap(y, s, metric, n=200, seed=0):
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue
        vals.append(metric(y[i], s[i]))
    return (float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))) if vals else (np.nan, np.nan)


def pairwise_benchmark(target: np.ndarray, known: set, heldout: np.ndarray, layers: dict, profile=None,
                       groups=PAIRWISE, seed: int = 0, bootstrap: int = 200) -> tuple:
    """Prediction of known interacting pairs from every combination of pairwise data types.

    `target` (k, 2) known pairs to predict; `known` every known pair (decoys avoid them); `heldout` boolean per
    gene; `layers` from `layer_weights`; `profile` (genes x dims) adds ParaScape (all types + profile cosine).
    Returns (scores per combination, the test pairs with their truth and ParaScape score)."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.metrics import average_precision_score, roc_auc_score
    rng = np.random.default_rng(seed)
    n = len(heldout)
    P = np.asarray(target, int)
    N = degree_matched_decoys(P, known, n, rng)
    pairs = np.r_[P, N]
    y = np.r_[np.ones(len(P)), np.zeros(len(N))]
    X = pair_features(pairs, layers, groups)
    if profile is not None:
        X[f"{PARASCAPE}|profile cosine"] = cosine_pairs(profile, pairs)
    ho = np.asarray(heldout, bool)
    train = ~ho[pairs[:, 0]] & ~ho[pairs[:, 1]]
    test = ho[pairs[:, 0]] | ho[pairs[:, 1]]
    types = list(groups)
    combos = [c for r in range(1, len(types) + 1) for c in itertools.combinations(types, r)]
    runs = [(" + ".join(c), [x for x in X.columns if x.split("|")[0] in c], False) for c in combos]
    if profile is not None:
        runs.append((PARASCAPE, list(X.columns), False))
        runs.append(("shuffled labels", list(X.columns), True))
    rows, kept = [], None
    for name, cols, shuffled in runs:
        yt = y[train].copy()
        if shuffled:
            yt = np.random.default_rng(seed + 7).permutation(yt)
        clf = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, random_state=0)
        clf.fit(X.loc[train, cols].to_numpy(float), yt)
        s = clf.predict_proba(X.loc[test, cols].to_numpy(float))[:, 1]
        yy = y[test]
        ap_lo, ap_hi = _bootstrap(yy, s, average_precision_score, bootstrap, seed)
        au_lo, au_hi = _bootstrap(yy, s, roc_auc_score, bootstrap, seed)
        rows.append({"combination": name, "types": "" if name == "shuffled labels" else
                     (" + ".join(types) if name == PARASCAPE else name),
                     "average_precision": float(average_precision_score(yy, s)), "ap_lo": ap_lo, "ap_hi": ap_hi,
                     "auroc": float(roc_auc_score(yy, s)), "auroc_lo": au_lo, "auroc_hi": au_hi,
                     "chance": float(yy.mean()), "test_pairs": int(test.sum()), "test_positives": int(yy.sum()),
                     "train_pairs": int(train.sum()),
                     "pairs_with_evidence": int((X.loc[test, [c for c in cols if not c.endswith("profile cosine")]]
                                                 .to_numpy() != 0).any(axis=1).sum())})
        if name == PARASCAPE:
            kept = pd.DataFrame({"a": pairs[test, 0], "b": pairs[test, 1], "known": yy, "score": s})
    return pd.DataFrame(rows), kept


# ============================================================ categories (supplementary UpSet, E25)
#: Einar 2026-12-14: the views grouped into seven categories, the protein language model its own, for an
#: UpSet of EVERY combination (2^7 - 1 = 127). Each entry is matched against the per-gene block names of
#: `label_benchmark`; "esm" is pulled out of the sequence / structure type, which holds it as an extra view.
CATEGORIES = {
    "RNA": ("RNA-seq", "ribosome profiling"),
    "protein": ("MS abundance", "PTM"),
    "chromatin": ("chromatin",),
    "fitness": ("CRISPR fitness screens",),
    "interaction": ("IP-MS / proximity", "crosslinks"),
    "sequence / structure": ("sequence / structure", "conservation"),
    "ESM": (),
}
#: blocks of the ESM category: the extra view of that name, wherever it is grouped
ESM_SUFFIX = ":esm"
#: how a category configuration names its members (`category_name` / `combination_types`)
CATEGORY_PREFIX = "categories: "


def category_blocks(D: dict, categories=CATEGORIES) -> dict:
    """{category: [block names]}: the per-gene blocks of each category, ESM taken out of its type.

    A category with no block in these inputs is left out, so a run on an organism lacking a data type
    simply has fewer categories (and fewer combinations) instead of empty ones.
    """
    out = {}
    for name, types in categories.items():
        blocks = [b for t in types for b in type_blocks(D, t) if not b.endswith(ESM_SUFFIX)]
        if name == "ESM":
            blocks = [b for t in PER_GENE for b in type_blocks(D, t) if b.endswith(ESM_SUFFIX)]
        if blocks:
            out[name] = blocks
    return out


def category_name(names) -> str:
    """The configuration name of a set of categories, in `CATEGORIES` order."""
    order = {c: i for i, c in enumerate(CATEGORIES)}
    return CATEGORY_PREFIX + " + ".join(sorted(names, key=lambda c: order.get(c, len(order))))


def category_combinations(names) -> list:
    """Every non-empty combination of the categories, smallest first (2^n - 1)."""
    names = list(names)
    return [c for k in range(1, len(names) + 1) for c in itertools.combinations(names, k)]


def category_configs(D: dict, categories=CATEGORIES) -> dict:
    """{configuration: block names} for every combination of the categories present in these inputs."""
    have = category_blocks(D, categories)
    return {category_name(c): [b for n in c for b in have[n]] for c in category_combinations(have)}


def category_tasks(D: dict) -> list:
    """(configuration, label, arm, seed) tasks of the UpSet: every combination on every label."""
    return [(c, lab, "real", 0) for c in category_configs(D) for lab in D["labels"]]


def score_categories(out: str, D: dict | None = None) -> pd.DataFrame:
    """Per (combination, label) F1 and AUPRC, with the categories as boolean columns for the UpSet."""
    if D is None:
        D = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    names = list(category_blocks(D))
    F = score_per_gene(out, category_tasks(D))
    if F.empty:
        return F
    # regex=False on BOTH: pandas reads a pat longer than one character as a regular expression, so " + "
    # means "two or more spaces" and never matched. 2026-12-14: every membership column came out False and
    # n_categories 1, which would have drawn an empty UpSet from a table that looked populated.
    members = (F["configuration"].str.replace(CATEGORY_PREFIX, "", regex=False)
               .str.split(" + ", regex=False))
    for c in names:
        F[c] = [c in m for m in members]
    F["n_categories"] = [len(m) for m in members]
    return F
