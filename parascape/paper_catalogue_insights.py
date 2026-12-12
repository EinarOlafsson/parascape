#!/usr/bin/env python3
"""The label catalogue as ground truth, its held-out recovery and the new calls, for paper Figures 1-3, v5.

Einar 2026-12-12, on the v4 figures: "There is a heavy focus on lopit ... This is not a program for labeling
location. We have many more labels in the catalog. The panels should reflect that." and "I don't like seeing
so many bar graphs with no standard deviation." So every number here is computed over the WHOLE label
catalogue (the labels of `parascape.gene_graph_dataset`, item 136), and every summary comes with its spread:
a bootstrap over genes where a quantity has no replicate, the seed spread where it has.

* :data:`DISPLAY_TYPE` / :func:`catalogue_table` -- each label, the kind of biology it describes, its evidence
  group (experimental, papers included / copied by orthology) and how many genes carry a known value.
* :func:`known_matrix` -- genes x label types: does the gene carry a known value of that type?
* :func:`type_overlap` -- of the genes known for one type, the share also known for another.
* :func:`share_ci` / :func:`mean_ci` -- a share or a mean per group with a 95 % bootstrap interval over genes.
* :func:`bootstrap_auprc` -- AUPRC of stored held-out predictions with a 95 % interval over the test genes
  (half-samples without replacement; for splits where seeds do not change the test genes).
* :func:`examples_by_class` -- named examples chosen before scoring: the most-published named gene of each
  of the largest classes.
* :func:`true_class_probability` -- for named genes, the probability the model gave their real (hidden) value,
  one value per seed.
* :func:`wilson` -- Wilson 95 % interval of a proportion.
* :func:`band_table` -- calls per label and certainty band.
"""
from __future__ import annotations

import pickle

import numpy as np
import pandas as pd

#: label -> the kind of biology it describes (the label types of the figures). GO process labels are matched
#: by their "GO: " prefix (see :func:`display_type`).
DISPLAY_TYPE = {
    "hyperLOPIT niche": "location", "compartment (papers)": "location",
    "hyperLOPIT niche (copied by orthology)": "location",
    "complex (CORUM human, copied by orthology)": "complex",
    "interaction module (STRING, measured in Toxoplasma)": "interaction module",
    "interaction module (STRING, copied by orthology)": "interaction module",
    "KEGG pathway (copied by orthology)": "pathway",
    "enzymatic function (EC class)": "enzyme class",
    "cell-cycle phase": "cell cycle",
    "host-facing (papers)": "host-facing", "effect on host": "host-facing",
    "host-facing (evidence-backed negatives)": "host-facing",
    "imaging phenotype": "phenotype",
}
TYPE_ORDER = ["complex", "pathway", "interaction module", "enzyme class", "GO process", "cell cycle",
              "phenotype", "fitness", "host-facing", "location"]
#: `label_catalogue` evidence -> evidence group of the figures. Einar 2026-12-12 (item 139): "direct" is shown as
#: "experimental", and papers are merged into it -- one experimental category whatever the source. Where a label
#: came from papers stays in `label_catalogue` (evidence `read from papers`) and in `label_types` (provenance).
EVIDENCE_GROUP = {"observed": "experimental", "read from papers": "experimental", "copied by orthology": "orthology",
                  "read from papers, another species": "orthology"}
GROUP_ORDER = ["experimental", "orthology"]
#: Old group names, so tables written before item 139 still resolve.
GROUP_ALIASES = {"direct": "experimental", "literature": "experimental"}


def display_type(label: str) -> str | None:
    """The figure label type of a catalogue label (None when it has none)."""
    if label.startswith("GO: "):
        return "GO process"
    return DISPLAY_TYPE.get(label)


def known_values(lab) -> np.ndarray:
    """Boolean per gene: the gene carries a KNOWN value of this label. Categorical labels and binary labels
    with real negatives: any value. Positive-unlabelled labels (`lab.pu`): only the positive class, because
    their negative class is the absence of a report, not knowledge."""
    y = lab.y
    has = pd.notna(y)
    if lab.kind == "binary" and lab.pu:
        return has & (y == lab.positive)
    return has


def catalogue_table(labels: dict, extra: dict | None = None) -> pd.DataFrame:
    """One row per label: label, type, evidence group, kind, classes, genes with a known value.
    `labels`: name -> `gene_graph_dataset.Label`. `extra`: name -> (type, group, boolean known array) for
    labels that are not in the gene graph (e.g. a continuous fitness score)."""
    rows = []
    for name, lab in labels.items():
        t = display_type(name)
        if t is None:
            continue
        k = known_values(lab)
        rows.append({"label": name, "type": t, "group": EVIDENCE_GROUP[lab.evidence], "kind": lab.kind,
                     "classes": len(lab.classes()), "genes": int(k.sum())})
    for name, (t, g, k) in (extra or {}).items():
        rows.append({"label": name, "type": t, "group": GROUP_ALIASES.get(g, g), "kind": "continuous", "classes": np.nan,
                     "genes": int(np.asarray(k, bool).sum())})
    out = pd.DataFrame(rows)
    out["type"] = pd.Categorical(out["type"], [t for t in TYPE_ORDER if t in set(out["type"])], ordered=True)
    return out.sort_values(["type", "genes"], ascending=[True, False]).reset_index(drop=True)


def known_matrix(ids, labels: dict, extra: dict | None = None) -> pd.DataFrame:
    """Genes x label types, True where the gene carries a known value of any label of that type."""
    cols = {}
    for name, lab in labels.items():
        t = display_type(name)
        if t is None:
            continue
        k = known_values(lab)
        cols[t] = cols.get(t, np.zeros(len(ids), bool)) | k
    for name, (t, _g, k) in (extra or {}).items():
        cols[t] = cols.get(t, np.zeros(len(ids), bool)) | np.asarray(k, bool)
    order = [t for t in TYPE_ORDER if t in cols]
    return pd.DataFrame({t: cols[t] for t in order}, index=pd.Index(ids, name="gene_id"))


def known_by_group(ids, labels: dict) -> pd.DataFrame:
    """Genes x evidence groups: True where the gene carries a known value of any label of that group."""
    cols = {g: np.zeros(len(ids), bool) for g in GROUP_ORDER}
    for name, lab in labels.items():
        if display_type(name) is None:
            continue
        cols[EVIDENCE_GROUP[lab.evidence]] |= known_values(lab)
    return pd.DataFrame(cols, index=pd.Index(ids, name="gene_id"))


def type_overlap(K: pd.DataFrame) -> pd.DataFrame:
    """Rows: label type A; columns: type B; value: share of genes known for A that are also known for B
    (diagonal 1). Also returns nothing else: the row sizes are `K.sum()`."""
    M = K.to_numpy(float)
    n = M.sum(axis=0)
    both = M.T @ M
    with np.errstate(invalid="ignore", divide="ignore"):
        share = both / n[:, None]
    return pd.DataFrame(share, index=K.columns, columns=K.columns)


def _boot_idx(n: int, n_boot: int, rng) -> np.ndarray:
    return rng.integers(0, n, (n_boot, n))


def share_ci(flag, group=None, n_boot: int = 1000, seed: int = 0, order=None) -> pd.DataFrame:
    """Share of True in `flag` per `group` (all genes when None) with a 95 % bootstrap interval over genes.
    Columns: group, genes, hits, share, lo, hi."""
    return mean_ci(np.asarray(flag, float), group, n_boot=n_boot, seed=seed, order=order).rename(
        columns={"mean": "share", "total": "hits"})


def mean_ci(values, group=None, n_boot: int = 1000, seed: int = 0, order=None) -> pd.DataFrame:
    """Mean of `values` per `group` with a 95 % bootstrap interval over genes (NaN values dropped).
    Columns: group, genes, total, mean, lo, hi."""
    v = np.asarray(values, float)
    g = np.full(len(v), "all", object) if group is None else np.asarray(group, object)
    rng = np.random.default_rng(seed)
    keys = order if order is not None else [k for k in pd.unique(g) if pd.notna(k)]
    rows = []
    for k in keys:
        x = v[(g == k) & ~np.isnan(v)]
        if not len(x):
            rows.append({"group": k, "genes": 0, "total": 0.0, "mean": np.nan, "lo": np.nan, "hi": np.nan})
            continue
        bs = x[_boot_idx(len(x), n_boot, rng)].mean(axis=1)
        rows.append({"group": k, "genes": int(len(x)), "total": float(x.sum()), "mean": float(x.mean()),
                     "lo": float(np.quantile(bs, 0.025)), "hi": float(np.quantile(bs, 0.975))})
    return pd.DataFrame(rows)


def wilson(k, n, z: float = 1.96):
    """Wilson score interval (lo, hi) of k successes in n trials (arrays allowed; NaN where n == 0)."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = k / n
        d = 1 + z ** 2 / n
        c = (p + z ** 2 / (2 * n)) / d
        h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / d
    return c - h, c + h


# ============================================================================================ held-out recovery
def _auprc(P, y, classes, kind) -> float:
    from sklearn.metrics import average_precision_score
    if kind == "binary":
        t = y == classes[-1]
        return float(average_precision_score(t, P[:, -1])) if t.any() and (~t).any() else np.nan
    aps = [average_precision_score(y == c, P[:, j]) for j, c in enumerate(classes) if (y == c).any()]
    return float(np.mean(aps)) if aps else np.nan


def _align(P, have, classes) -> np.ndarray:
    out = np.zeros((len(P), len(classes)))
    for j, c in enumerate(have):
        if c in classes:
            out[:, classes.index(c)] = P[:, j]
    return out


def stacked_predictions(paths) -> tuple:
    """(gene indices, P averaged over the given prediction pickles, classes, kind) -- the pickles of one
    method / split / label written by `gene_graph_benchmark.run_all` (seeds and folds pooled per gene)."""
    acc, classes, kind = {}, None, None
    for p in paths:
        with open(p, "rb") as fh:
            r = pickle.load(fh)
        classes = classes or list(r["classes"])
        kind = kind or r["kind"]
        P = _align(r["P"], r["classes"], classes)
        for i, gi in enumerate(r["test_idx"]):
            acc.setdefault(int(gi), []).append(P[i])
    genes = np.array(sorted(acc))
    return genes, np.stack([np.mean(acc[i], axis=0) for i in genes]), classes, kind


def bootstrap_auprc(P, y, classes, kind, n_boot: int = 300, seed: int = 0) -> dict:
    """AUPRC of predictions `P` (genes x classes) against `y` with a 95 % interval over genes.

    A plain bootstrap (resampling WITH replacement) inflates AUPRC: duplicated genes create ties and rare
    classes drop out, so the percentile interval can miss the estimate. The interval is therefore taken from
    half-samples drawn WITHOUT replacement (delete-half jackknife): the spread of the AUPRC of n/2 genes
    approximates the standard error of the AUPRC of all n genes (finite-population factor 1 - m/n = 1/2), and
    the interval is the estimate +- 1.96 x that spread, clipped to 0-1. Half-samples where a binary label has
    no positive are skipped."""
    y = np.asarray(y, object)
    est = _auprc(P, y, classes, kind)
    rng = np.random.default_rng(seed)
    n = len(y)
    m = n // 2
    hs = []
    for _ in range(n_boot):
        idx = rng.choice(n, m, replace=False)
        v = _auprc(P[idx], y[idx], classes, kind)
        if not np.isnan(v):
            hs.append(v)
    hs = np.asarray(hs)
    se = float(hs.std(ddof=1)) if len(hs) > 1 else np.nan
    return {"auprc": est, "se": se, "lo": float(max(0.0, est - 1.96 * se)) if len(hs) > 1 else np.nan,
            "hi": float(min(1.0, est + 1.96 * se)) if len(hs) > 1 else np.nan, "genes": int(n),
            "boot": int(len(hs))}


def examples_by_class(y, names, weight, classes_per_label: int = 3) -> list:
    """Gene indices for a named-example panel, chosen BEFORE any prediction is looked at: the largest
    classes of the label, and in each the named gene with the highest `weight` (e.g. publications).
    `names`: gene name per gene (NaN / None when unnamed)."""
    y = np.asarray(y, object)
    has = pd.notna(y)
    sizes = pd.Series(y[has]).value_counts()
    out = []
    for c in sizes.index:
        cand = [i for i in np.flatnonzero(y == c) if isinstance(names[i], str) and names[i] and i not in out]
        if not cand:
            continue
        out.append(max(cand, key=lambda i: weight[i]))
        if len(out) == classes_per_label:
            break
    return out


def true_class_probability(paths, y, genes) -> pd.DataFrame:
    """For gene indices `genes`: the probability each prediction pickle gave the gene's real value while it
    was held out. One row per (gene, pickle seed). Columns: gene, seed, known, p_true, p_max, predicted,
    classes. Binary labels: the real value is the positive class for positives."""
    rows = []
    want = set(int(g) for g in genes)
    for p in paths:
        with open(p, "rb") as fh:
            r = pickle.load(fh)
        cls = list(r["classes"])
        for i, gi in enumerate(r["test_idx"]):
            gi = int(gi)
            if gi not in want or y[gi] is None or y[gi] not in cls:
                continue
            P = np.asarray(r["P"][i], float)
            s = P.sum()
            P = P / s if s > 0 else P
            rows.append({"gene": gi, "seed": r.get("seed"), "known": y[gi], "p_true": float(P[cls.index(y[gi])]),
                         "p_max": float(P.max()), "predicted": cls[int(P.argmax())], "classes": len(cls)})
    return pd.DataFrame(rows)


# ============================================================================================ new calls
def band_table(calls: pd.DataFrame, edges=(0.4, 0.6, 0.8, 0.9, 1.0001), col: str = "certainty",
               labels=None) -> pd.DataFrame:
    """Calls per label (rows) and certainty band (columns, named "lo-hi")."""
    names = labels or [f"{a:g}-{min(b, 1):g}" for a, b in zip(edges[:-1], edges[1:])]
    b = pd.cut(calls[col], list(edges), right=False, labels=names)
    t = pd.crosstab(calls["label"], b).reindex(columns=names, fill_value=0)
    return t
