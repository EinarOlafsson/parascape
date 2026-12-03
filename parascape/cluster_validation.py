"""Validating a clustering against what is known: what each data type contributes, and whether known
interacting pairs land in one cluster.

Einar 2026-12-01: "Make sure that the data shown in all figures is naturally generated as the output of a
parascape module." The supplementary clustering figure (data types left out; held-out crosslinked pairs)
is computed here, so the app, the benchmark scripts and the figure scripts share one implementation.

* `leave_one_data_type_out`: the chosen strategy rebuilt without each data type's columns (2 clustering
  seeds), and without the same number of random weighted columns (5 draws, the size-matched null); F1 per
  label on held-out gene families (`infer_benchmark.score_partition`). `leaveout_matrix` turns the rows into
  F1 lost per label class, beyond what losing random columns costs.
* `pair_index`, `pair_recall`, `permute`: the share of known pairs whose two genes share a cluster, against
  the same partition with genes shuffled (cluster sizes kept).
* `ipms_strata_pairs`, `heldout_pair_recall`, `strata_trend`: IP-MS bait-prey pairs by prey rank and StarPath
  crosslinks, scored on the strategy rebuilt WITHOUT any interaction column, so the pairs are held out of
  the clustering that has to recover them.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from .known_sets import permute  # noqa: E402,F401  (one implementation)

#: label -> label class (cell-cycle phase only enters "all")
LABEL_CLASS = {"hyperLOPIT niche": "location", "compartment (papers)": "location",
               "hyperLOPIT niche (copied by orthology)": "location",
               "complex (CORUM human, copied by orthology)": "complexes",
               "enzymatic function (EC class)": "function", "KEGG pathway (copied by orthology)": "function",
               "host-facing (papers)": "host-facing", "effect on host": "host-facing",
               "interaction module (STRING, measured in Toxoplasma)": "interaction modules",
               "interaction module (STRING, copied by orthology)": "interaction modules",
               "cell-cycle phase": None}
CLASSES = ["location", "complexes", "function", "host-facing", "interaction modules", "all"]
#: interaction columns left out to hold known pairs out of the clustering
INTERACTION_COLUMNS = ["n_ipms_partners", "n_proximity_partners", "n_host_targets", "n_xlink_partners",
                       "n_pulldown_partners", "n_crosslink_partners"]
#: IP-MS strata: preys ranked by z within each bait
STRATA = [("top 5", 5), ("top 10", 10), ("top 20", 20), ("all", None)]
IPMS_PAIRS = os.environ.get("PARASCAPE_IPMS_PAIRS", "/media/carruthers/mnt2/parascape/ms_enrichment/pairs.parquet")
LEAVEOUT_SEEDS = (0, 1)
NULL_DRAWS = 5
PAIR_SHUFFLES = 30


# ============================================================================================ classes
def class_f1(get) -> dict:
    """{label class: mean of `get(label)` over its labels; "all": over every label}."""
    out = {cl: float(np.mean([get(k) for k, v in LABEL_CLASS.items() if v == cl])) for cl in CLASSES[:-1]}
    out["all"] = float(np.mean([get(k) for k in LABEL_CLASS]))
    return out


# ============================================================================================ leave one out
def data_type_columns(ctx, data_types=None) -> dict:
    """{data type: [(view, column or extra-view feature index)]} of the columns the chosen strategy uses."""
    from .infer_benchmark import DATA_TYPES
    data_types = DATA_TYPES if data_types is None else data_types
    used = ctx.used_columns()
    views = ctx.CA.feature_views(ctx.nodes, ctx.drop, min_cover=ctx.cfg["min_cover"])
    w = ctx.weights()
    out = {}
    for name, (tv, tc, xv) in data_types.items():
        cols = [(v, c) for v in tv for c in views.get(v, []) if w.get(v, ctx.CA.default_weights([v])[v]) > 0]
        cols += [(v, c) for v, cs in views.items() for c in cs if c in tc]
        cols += [(v, j) for v, j in used if v in xv]
        out[name] = cols
    return out


def data_type_table(ctx, data_types=None) -> pd.DataFrame:
    """One row per data type: columns used, and whether any of them carries weight."""
    from .infer_benchmark import DATA_TYPES
    data_types = DATA_TYPES if data_types is None else data_types
    cols = data_type_columns(ctx, data_types)
    w = ctx.weights()
    return pd.DataFrame([{"data type": n, "columns": len(cols[n]),
                          "weighted": int(any(w.get(v, 1) > 0 for v in s[0]) or bool(s[1]) or bool(s[2]))}
                         for n, s in data_types.items()])


def partition_without(ctx, seed: int, removed) -> np.ndarray:
    """The chosen strategy rebuilt without `removed` [(view, column or extra feature index)]."""
    drop_cols = {c for _v, c in removed if not isinstance(c, (int, np.integer))}
    keep = {}
    for v, j in removed:
        if isinstance(j, (int, np.integer)):
            A, _s, _f = ctx.CA._unpack({**ctx.extra, **ctx.ev}[v])
            keep.setdefault(v, np.ones(A.shape[1], bool))[j] = False
    return ctx.run(seed, drop_cols=drop_cols, extra_keep=keep).partition


def leave_one_data_type_out(ctx, rows=None, save=None, data_types=None, seeds=LEAVEOUT_SEEDS,
                            draws: int = NULL_DRAWS, log=None) -> pd.DataFrame:
    """F1 per label on held-out families of the full strategy, without each data type, and without as many
    random weighted columns (`draws` size-matched null draws, seed 0).

    :param rows: earlier rows (resume); arms already present are not rerun.
    :param save: callable(rows) after every arm (checkpoint).
    :returns: one row per arm x draw x seed: arm ("full", data type, "null:<data type>"), draw, seed,
        columns removed, mean_f1 and f1:<label>."""
    from .infer_benchmark import score_partition
    log = log or (lambda *_a: None)
    rows = list(rows or [])
    done = {(r["arm"], r["draw"], r["seed"]) for r in rows}
    used = ctx.used_columns()
    cols_of = data_type_columns(ctx, data_types)

    def score(arm, draw, seed, removed):
        part = partition_without(ctx, seed, removed)
        m, per, _largest = score_partition(part, ctx.labels, ctx.dev, ctx.fin)
        rows.append({"arm": arm, "draw": draw, "seed": seed, "columns": len(removed), "mean_f1": m,
                     **{f"f1:{k}": v for k, v in per.items()}})
        if save:
            save(rows)
        log(f"leaveout {arm} draw {draw} seed {seed}: {len(removed)} columns, F1 {m:.4f}")

    for seed in seeds:
        if ("full", -1, seed) not in done:
            score("full", -1, seed, [])
    for name, cols in cols_of.items():
        for seed in seeds:
            if (name, -1, seed) not in done:
                score(name, -1, seed, cols)
        for d in range(draws):
            if (f"null:{name}", d, 0) in done or not cols:
                continue
            rng = np.random.default_rng(1000 + 17 * d + len(cols))
            pick = [used[i] for i in rng.choice(len(used), min(len(cols), len(used) - 1), replace=False)]
            score(f"null:{name}", d, 0, pick)
    return pd.DataFrame(rows)


def leaveout_matrix(L: pd.DataFrame, cols: pd.DataFrame):
    """F1 lost per label class without each data type, in points, raw and beyond the random-column null.

    :param L: `leave_one_data_type_out` rows; :param cols: `data_type_table` (index or column "data type").
    :returns: kept data types (weighted, with columns; most columns first), dropped ones, the column table,
        loss, loss beyond the null mean, whether the loss lies within the null range, null [min, max], and
        the label columns."""
    cols = cols.set_index("data type") if "data type" in cols.columns else cols
    lab = [c for c in L.columns if c.startswith("f1:")]

    def cls(row):
        return class_f1(lambda k: row[f"f1:{k}"])
    full = {s: cls(r) for s, r in L[L["arm"] == "full"].set_index("seed").iterrows()}
    kept = [t for t in cols.index if cols.loc[t, "columns"] > 0 and cols.loc[t, "weighted"] > 0]
    dropped = [t for t in cols.index if t not in kept]
    kept = sorted(kept, key=lambda t: -cols.loc[t, "columns"])
    val, beyond, within, nulls = {}, {}, {}, {}
    for t in kept:
        arm = L[L["arm"] == t]
        loss = {c: 100 * np.mean([full[s][c] - cls(r)[c] for s, r in arm.set_index("seed").iterrows()])
                for c in CLASSES}
        nl = L[L["arm"] == f"null:{t}"]
        nloss = {c: np.array([100 * (full[int(r["seed"])][c] - cls(r)[c]) for _i, r in nl.iterrows()])
                 for c in CLASSES}
        val[t] = loss
        beyond[t] = {c: loss[c] - nloss[c].mean() for c in CLASSES}
        within[t] = {c: bool(nloss[c].min() <= loss[c] <= nloss[c].max()) for c in CLASSES}
        nulls[t] = {c: [float(nloss[c].min()), float(nloss[c].max())] for c in CLASSES}
    return kept, dropped, cols, pd.DataFrame(val).T, pd.DataFrame(beyond).T, pd.DataFrame(within).T, nulls, lab


# ============================================================================================ known pairs

def pair_index(ids, frame: pd.DataFrame, a: str = "gene_a", b: str = "gene_b") -> np.ndarray:
    """Unique sorted (i, j) rows of the gene pairs in `frame`, both genes in `ids`, no self pairs."""
    pos = {g: i for i, g in enumerate(ids)}
    P = np.array([(pos[x], pos[y]) for x, y in zip(frame[a], frame[b]) if x in pos and y in pos and x != y])
    if not len(P):
        return np.zeros((0, 2), int)
    return np.unique(np.sort(P, axis=1), axis=0)


def pair_recall(part, P) -> tuple:
    """(share of pairs with both genes clustered that share a cluster, pairs counted)."""
    ok = (part[P[:, 0]] >= 0) & (part[P[:, 1]] >= 0)
    P = P[ok]
    if not len(P):
        return np.nan, 0
    return float(np.mean(part[P[:, 0]] == part[P[:, 1]])), len(P)


def pair_recall_vs_null(part, P, rng, shuffles: int = PAIR_SHUFFLES) -> dict:
    """Pair recall against `shuffles` gene shuffles: n, kept_pct, null_pct, null 2.5 / 97.5 percentiles."""
    r, n = pair_recall(part, P)
    nulls = [pair_recall(permute(part, rng), P)[0] for _ in range(shuffles)]
    return {"n": n, "kept_pct": 100 * r, "null_pct": 100 * float(np.mean(nulls)),
            "null_lo_pct": 100 * float(np.percentile(nulls, 2.5)),
            "null_hi_pct": 100 * float(np.percentile(nulls, 97.5))}


def pair_recall_same_genes(part, P, rng, draws: int = PAIR_SHUFFLES) -> dict:
    """Pair recall against random pairs drawn between THE SAME GENES, the partition untouched.

    Einar, 2026-12-03 (the meta-study survey's unfed-structure check): shuffling the partition keeps the
    cluster sizes but not the gene set, and the genes a crosslinking or an IP-MS experiment reaches are not a
    random sample -- they are abundant, well measured and more likely to sit in the big, well-populated
    clusters. So this draws `draws` sets of the same number of pairs uniformly from the genes that appear in
    `P` and scores them on the real partition. It is the stricter of the two nulls, and the one to report
    where the two disagree.

    :returns: n, kept_pct, null_pct and the null's 2.5 / 97.5 percentiles, as `pair_recall_vs_null` does.
    """
    ok = (part[P[:, 0]] >= 0) & (part[P[:, 1]] >= 0)
    Q = P[ok]
    genes = np.unique(Q)
    r, n = pair_recall(part, Q)
    nulls = []
    for _ in range(int(draws)):
        a = rng.choice(genes, len(Q))
        b = rng.choice(genes, len(Q))
        keep = a != b
        nulls.append(pair_recall(part, np.c_[a[keep], b[keep]])[0])
    return {"n": n, "kept_pct": 100 * r, "null_pct": 100 * float(np.mean(nulls)),
            "null_lo_pct": 100 * float(np.percentile(nulls, 2.5)),
            "null_hi_pct": 100 * float(np.percentile(nulls, 97.5))}


def ipms_strata_pairs(ids, pairs: pd.DataFrame | None = None) -> tuple:
    """({stratum: pair rows}, ranked pairs). A prey seen for one bait in several conditions keeps its highest
    z; preys ranked by z within each bait; strata top 5, 10, 20 and all."""
    P = pd.read_parquet(IPMS_PAIRS) if pairs is None else pairs.copy()
    P = P[P["bait"] != P["prey"]]
    P = P.sort_values("z", ascending=False).drop_duplicates(["bait", "prey"])
    P["rank"] = P.groupby("bait")["z"].rank(ascending=False, method="first")
    out = {}
    for name, k in STRATA:
        sub = P if k is None else P[P["rank"] <= k]
        out[name] = pair_index(ids, sub, a="bait", b="prey")
    return out, P


def heldout_pair_recall(ctx, sets: dict, seeds: int = 3, drop_cols=INTERACTION_COLUMNS, log=None) -> tuple:
    """Each pair set scored on the chosen strategy rebuilt without `drop_cols` (seeds 0..seeds-1), against
    30 gene shuffles per seed (one generator, seed 3). Returns (rows, {"seed<i>": partition})."""
    log = log or (lambda *_a: None)
    rows, parts = [], {}
    rng = np.random.default_rng(3)
    for seed in range(seeds):
        part = ctx.run(seed, drop_cols=list(drop_cols)).partition
        parts[f"seed{seed}"] = part
        for name, Pi in sets.items():
            rows.append({"seed": seed, "pairs": name, **pair_recall_vs_null(part, Pi, rng)})
        log(f"seed {seed} done")
    return pd.DataFrame(rows), parts


def strata_trend(T: pd.DataFrame) -> pd.DataFrame:
    """Mean pairs, share kept and null share per pair set over seeds, and their ratio."""
    g = T.groupby("pairs")[["n", "kept_pct", "null_pct"]].mean()
    g["ratio"] = g["kept_pct"] / g["null_pct"]
    return g


def withheld_structure(T: pd.DataFrame, withheld=INTERACTION_COLUMNS) -> pd.DataFrame:
    """The unfed-structure result: structure the clustering was never given, recovered or not, with what was
    withheld written beside the number.

    Einar, 2026-12-03, from the survey of comparable meta-studies: ADAGE's most persuasive number is that
    92.9 % of co-operonic genes land in a common node when operons were never given to the model. The same
    claim for ParaScape only holds if the withholding is stated, so this function prints it: the measured
    share of pairs in one module, the matched null (the same partition with genes shuffled, cluster sizes
    kept), the ratio, the seed-to-seed spread, and the columns that were removed before the map was built.

    :param T: the rows of `heldout_pair_recall` (one per clustering seed and pair set).
    :param withheld: the columns removed from the gene table before clustering.
    :returns: one row per pair set with pairs, kept_pct and null_pct (mean over seeds), their spread over
        seeds, the ratio, and `withheld` as a semicolon-joined string.
    """
    g = T.groupby("pairs").agg(seeds=("seed", "nunique"), n=("n", "mean"), kept_pct=("kept_pct", "mean"),
                               kept_pct_min=("kept_pct", "min"), kept_pct_max=("kept_pct", "max"),
                               null_pct=("null_pct", "mean"), null_lo_pct=("null_lo_pct", "mean"),
                               null_hi_pct=("null_hi_pct", "mean"))
    g["ratio"] = g["kept_pct"] / g["null_pct"]
    g["beats_null"] = g["kept_pct"] > g["null_hi_pct"]
    g["withheld"] = "; ".join(withheld)
    return g.reset_index()


def ipms_strata(ctx, seeds: int = 3, crosslinks: str | None = None, log=None) -> tuple:
    """IP-MS strata and StarPath crosslinks on the strategy without interaction columns.
    Returns (rows, ranked pairs, partitions)."""
    from .infer_benchmark import release_dir
    sets, P = ipms_strata_pairs(ctx.ids)
    path = crosslinks or os.path.join(release_dir(), "crosslink_models.parquet")
    sets["crosslinks"] = pair_index(ctx.ids, pd.read_parquet(path))
    T, parts = heldout_pair_recall(ctx, sets, seeds=seeds, log=log)
    return T, P, parts


# ============================== a partition against a reference labelling (Einar, 2026-12-03)
#: A cluster with fewer members than this is counted as a tiny cluster and reported beside every
#: recall-style score. A recall score rises when a method makes one giant cluster and a handful of
#: specks, so the giant and the specks are reported with it rather than left for a reader to ask for.
TINY_CLUSTER = 30


def _macro_by_majority(part: np.ndarray, y: np.ndarray, classes) -> tuple:
    """Macro precision, recall and F1 of 'this cluster stands for the class most of it carries'.

    The same rule the bradyzoite paper scored its regions by: each cluster is assigned the reference
    class most of its labelled members carry, and every member of that cluster is then a call of
    that class. Macro, not pooled, so a class with few cells counts as much as a big one.
    """
    call = {}
    for k in np.unique(part):
        members = y[part == k]
        members = members[pd.notna(members)]
        if len(members):
            call[k] = pd.Series(members).value_counts().index[0]
    predicted = np.array([call.get(k, None) for k in part], dtype=object)
    per = {}
    for c in classes:
        truth, pred = (y == c), (predicted == c)
        tp = int((truth & pred).sum())
        p = tp / int(pred.sum()) if pred.sum() else 0.0
        r = tp / int(truth.sum()) if truth.sum() else np.nan
        f = 2 * p * r / (p + r) if (p + r) and np.isfinite(r) else 0.0
        per[c] = (p, r, f)
    keep = [v for v in per.values() if np.isfinite(v[1])]
    if not keep:
        return np.nan, np.nan, np.nan, per
    return (float(np.mean([v[0] for v in keep])), float(np.mean([v[1] for v in keep])),
            float(np.mean([v[2] for v in keep])), per)


def _pair_scores(part: np.ndarray, y: np.ndarray) -> tuple:
    """Pair precision and recall against a reference labelling, counted without listing the pairs.

    Both come from the cluster-by-class contingency table: with :math:`n_{kc}` labelled members of
    class *c* in cluster *k*, the pairs that agree are :math:`\\sum \\binom{n_{kc}}{2}`, the pairs a
    cluster puts together are :math:`\\sum \\binom{n_k}{2}` and the pairs a class asks for are
    :math:`\\sum \\binom{n_c}{2}`. Fifteen thousand cells is a hundred million pairs, so the table
    is the only way to do this that finishes.
    """
    ok = pd.notna(y) & (part >= 0)
    if ok.sum() < 2:
        return np.nan, np.nan
    T = pd.crosstab(pd.Series(part[ok]), pd.Series(np.asarray(y, object)[ok])).to_numpy(float)
    pairs = lambda n: (n * (n - 1) / 2.0).sum()          # noqa: E731
    agree, together, wanted = pairs(T), pairs(T.sum(1)), pairs(T.sum(0))
    return (float(agree / together) if together else np.nan,
            float(agree / wanted) if wanted else np.nan)


def partition_label_agreement(partition, labels, *, shuffles: int = PAIR_SHUFFLES, seed: int = 0,
                              tiny: int = TINY_CLUSTER) -> dict:
    """How far a clustering reproduces a reference labelling, with the numbers recall alone hides.

    Two clusterings of the same cells are compared here -- a published one and a new one -- so every
    score is computed by one function and neither side can be scored by a kinder rule.

    Four scores, all on the labelled items only:

    * **pair recall**, the share of same-label pairs the clustering keeps in one cluster. This is the
      recall-style number, and on its own it is won by making one enormous cluster.
    * **pair precision**, the share of pairs the clustering puts together that do share a label. A
      giant cluster loses this as fast as it wins recall, which is why the two are always reported
      together, with their F1.
    * **class precision, recall and F1 by majority label**, macro over the reference classes.
    * **largest cluster share** and the **count of tiny clusters**, because those are the two ways a
      recall-style score is won without finding anything.

    :param partition: one integer cluster per item, -1 for an item left out.
    :param labels: the reference class of each item, the same length; NaN or None where unknown.
    :param shuffles: permutations of the cluster labels over the items, cluster sizes kept, which is
        the control every score is quoted against.
    :returns: a flat dict of the scores, the same keys with a ``_shuffled`` suffix for the control,
        and the counts behind them.
    :raises ValueError: when the two arrays are of different lengths.
    """
    part = np.asarray(partition)
    y = np.asarray(labels, dtype=object)
    if len(part) != len(y):
        raise ValueError(f"{len(part)} cluster labels for {len(y)} items")
    known = pd.notna(y) & (part >= 0)
    classes = list(pd.Series(y[known]).value_counts().index)
    sizes = np.bincount(part[part >= 0]) if (part >= 0).any() else np.array([0])
    sizes = sizes[sizes > 0]
    out = {"n_items": int(len(part)), "n_labelled": int(known.sum()), "n_classes": len(classes),
           "clusters": int(len(sizes)),
           "largest_share": float(sizes.max() / sizes.sum()) if len(sizes) else np.nan,
           "smallest_cluster": int(sizes.min()) if len(sizes) else 0,
           "tiny_clusters": int((sizes < tiny).sum()), "tiny_cluster_below": int(tiny)}
    pp, pr = _pair_scores(part, y)
    cp, cr, cf, per = _macro_by_majority(part, y, classes)
    out.update(pair_precision=pp, pair_recall=pr,
               pair_f1=float(2 * pp * pr / (pp + pr)) if (pp and pr) else np.nan,
               class_precision=cp, class_recall=cr, class_f1=cf)
    rng = np.random.default_rng(seed)
    draws = {k: [] for k in ("pair_precision", "pair_recall", "pair_f1",
                             "class_precision", "class_recall", "class_f1")}
    for _ in range(shuffles):
        q = permute(part, rng)
        a, b = _pair_scores(q, y)
        c, d, e, _ = _macro_by_majority(q, y, classes)
        draws["pair_precision"].append(a)
        draws["pair_recall"].append(b)
        draws["pair_f1"].append(2 * a * b / (a + b) if (a and b) else np.nan)
        draws["class_precision"].append(c)
        draws["class_recall"].append(d)
        draws["class_f1"].append(e)
    for k, v in draws.items():
        out[k + "_shuffled"] = float(np.nanmean(v)) if len(v) else np.nan
        out[k + "_shuffled_sd"] = float(np.nanstd(v, ddof=1)) if len(v) > 1 else np.nan
    out["per_class_f1"] = {str(c): per[c][2] for c in classes}
    out["shuffles"] = int(shuffles)
    return out


def adjusted_rand(a, b) -> float:
    """The adjusted Rand index between two clusterings of the same items.

    `partition_label_agreement` scores a clustering against a REFERENCE LABELLING, which is the
    question "does this clustering reproduce what is known". Two clusterings of the same cells ask
    a different question -- "how far do these two partitions say the same thing" -- and neither is
    a reference for the other, so the measure has to be symmetric. The adjusted Rand index is: it
    counts the pairs the two agree about, and subtracts what two partitions of those sizes would
    agree about by chance, so 0 is chance and 1 is identity.

    It is computed from the contingency table, as the pair scores are: fifteen thousand cells is a
    hundred million pairs, and listing them does not finish.

    :param a: one cluster per item.
    :param b: one cluster per item, the same length; items where either is NaN or None are left
        out of the comparison.
    :returns: the adjusted Rand index, 0 at chance.
    :raises ValueError: when the two arrays are of different lengths.
    """
    a, b = np.asarray(a, dtype=object), np.asarray(b, dtype=object)
    if len(a) != len(b):
        raise ValueError(f"{len(a)} cluster labels against {len(b)}")
    ok = pd.notna(a) & pd.notna(b)
    T = pd.crosstab(pd.Series(a[ok]), pd.Series(b[ok])).to_numpy(float)
    n = T.sum()
    if n < 2:
        return float("nan")
    pairs = lambda x: (x * (x - 1) / 2.0).sum()          # noqa: E731
    index = pairs(T)
    ra, rb = pairs(T.sum(1)), pairs(T.sum(0))
    total = n * (n - 1) / 2.0
    expected = ra * rb / total
    maximum = (ra + rb) / 2.0
    return float((index - expected) / (maximum - expected)) if maximum != expected else float("nan")
