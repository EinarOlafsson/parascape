"""Candidates for a set of genes you already trust (Einar, 2026-12-02).

"the user should be able to set some labels ... for the ESCRT interacting proteins the candidates
should be host-facing ... like a regularisation of sorts"

You give a few genes you believe belong together and a name for the set. This returns the genes
that most look like them, each with how far to trust it, and two checks of whether the ranking
means anything at all.

## What is scored, and against what

Four kinds of evidence, each scored on its own and then combined. Every one is scored RELATIVE TO
THE SEEDS, never as a property of the gene alone, so that the matched null below can take it away
again:

``behaviour``  how alike the gene and the seeds are across every ParaScape measurement, read off
    the prepared views and the integrated embedding of the all-information clustering
    (`cluster_all`, `methods.view_components` -- the same inputs `methods.label_transfer` is given;
    nothing here re-does the clustering). One percentile per view, then their weighted mean.
``host_edges`` host proteins the gene shares with the seeds in the recorded parasite-to-host
    pull-downs (`host_bridges.parquet`), and edges to the host proteins the query names.
``motifs``     short sequence motifs supplied with the query (for ESCRT: PTAP / P(T/S)AP and the
    YPXnL late domains), scored as agreement with how often the SEEDS carry each motif. A motif no
    seed carries earns nothing, so a motif guess cannot invent a ranking.
``location``   how much of the location and surface evidence the gene shares with the seeds:
    compartment, signal peptide, membrane class, proximity to the vacuole membrane, host-facing.

A channel that cannot measure a gene is left out of that gene's mean rather than counted as zero.

## The required labels are a filter, not a bonus

`require_labels=("host-facing",)` removes every gene that does not carry that label -- known from
the gene table, or predicted by the package's own label transfer (`label_predictions`) at or above
`min_label_confidence` -- from the candidate pool AND from the null. It never adds to a score.
Einar asked for the restriction; scoring it as a bonus would make "host-facing" look like a
discovery of the ranking instead of a condition the user imposed. `Result.pool_size` says how many
genes the filter left, and `Result.notes` says so in words.

## The null, and the two checks

Nothing here is believable from a similarity alone: a gene measured everywhere, or one with many
recorded partners, looks like any seed set. So every candidate is read against seed sets of the
SAME SIZE drawn to match the seeds on how many partners they have and on how alike they are to
everything (`matched_draws`); p is the share of those draws scoring the candidate at least as high,
and q is Benjamini-Hochberg over the pool.

``leave_one_out``  each seed is hidden and must be found again from the others: its rank in the
    pool, and the share of the pool it beats (an AUROC over the pool).
``shuffled_seeds`` the same leave-one-out run on random matched seed sets, which is what the check
    looks like when the seeds mean nothing.

No window here; every rule is a function on arrays.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

#: the evidence channels, in reading order, and the weight each carries in the combined score
CHANNELS = ("behaviour", "host_edges", "motifs", "location")
WEIGHTS = {"behaviour": 1.0, "host_edges": 1.0, "motifs": 0.5, "location": 0.5}
#: draws of matched seed sets for the null, and for the shuffled-seed control. The P floor 1/(draws + 1) must sit
#: below the smallest threshold a call can need (tests/test_null_resolution.py): at 500 draws every gene a question
#: kept sat at the floor and the paper-wide call flipped with the random seed (item 101, 2026-12-06). The control
#: (one full leave-one-out per draw, ~1.2 s each) is set to the smallest count that passes, not 10,000.
NULL_DRAWS = 10_000
CONTROL_DRAWS = 1_000
#: quantile bins per matching covariate, and the smallest cell a match will accept
MATCH_BINS = 5
MATCH_MIN = 10
#: a predicted label counts towards a required label from this confidence up
MIN_LABEL_CONFIDENCE = 0.5
#: the gene-table columns the location channel reads, and how each is compared
LOCATION_CATEGORICAL = ("compartment", "lopit_unified", "compartment_best", "dtm_class")
LOCATION_FLAGS = ("has_signal_peptide", "pvm_proximity_positive", "lit_host_facing")
#: the partner counts that make up a gene's degree (summed; a missing count is 0)
DEGREE_COLUMNS = ("n_ipms_partners", "n_crosslink_partners", "n_pulldown_partners",
                  "n_proximity_partners", "n_xlink_partners")
#: motifs worth naming once, so two queries about ESCRT cannot write the regex differently
MOTIFS = {"PTAP / P(T/S)AP late domain": r"P[TS]AP", "YPXnL late domain": r"YP[A-Z]{1,3}L"}


# ================================================================================ inputs
@dataclass
class Inputs:
    """Everything a ranking reads, in one place, so a test can build a small one by hand.

    `views` is {view name: genes x components}, rows the view does not measure NaN -- the prepared
    views of the all-information clustering, reduced exactly as `methods.label_transfer` reduces
    them. `weights` is how much each view counts (equal when None).
    """

    ids: np.ndarray                                   # the gene universe, in row order
    views: dict = field(default_factory=dict)         # {view: genes x components}
    weights: dict | None = None                       # {view: weight}
    nodes: pd.DataFrame | None = None                 # the gene table, indexed by gene id
    host_edges: pd.DataFrame | None = None            # gene_id, host_id, host_name, evidence
    sequences: dict | None = None                     # gene id -> protein sequence
    label_calls: pd.DataFrame | None = None           # gene, label, predicted, confidence, known

    def __post_init__(self):
        self.ids = np.asarray([str(i) for i in self.ids], object)
        self.where = {g: i for i, g in enumerate(self.ids)}

    def rows(self, genes) -> np.ndarray:
        """The row of each of `genes` that this universe holds, in the order given."""
        return np.array([self.where[str(g)] for g in genes if str(g) in self.where], int)

    def missing(self, genes) -> list:
        """The genes this universe does not hold (named, never dropped in silence)."""
        return [str(g) for g in genes if str(g) not in self.where]

    def degree(self) -> np.ndarray:
        """Recorded partners per gene: the sum of the partner counts the gene table carries."""
        if self.nodes is None:
            return np.zeros(len(self.ids))
        have = [c for c in DEGREE_COLUMNS if c in self.nodes.columns]
        if not have:
            return np.zeros(len(self.ids))
        return self.nodes.reindex(self.ids)[have].fillna(0).to_numpy(float).sum(axis=1)

    def hubness(self) -> np.ndarray:
        """How alike a gene is to everything: its mean similarity over the views that measure it.

        A gene with no view is NaN. This is the covariate that stops a gene sitting in the middle
        of every view from being a candidate for every seed set.
        """
        rows = []
        for X in self.views.values():
            X = np.asarray(X, float)
            ok = ~np.isnan(X).any(axis=1)
            if ok.sum() < 3:
                continue
            Z = _unit(X[ok])
            m = np.full(len(X), np.nan)
            m[ok] = (Z @ Z.mean(axis=0))
            rows.append(m)
        if not rows:
            return np.zeros(len(self.ids))
        return np.nanmean(np.vstack(rows), axis=0)


def load_inputs(cluster_result: str, nodes_path: str | None = None, data_folder: str | None = None,
                label_calls: pd.DataFrame | None = None, log=None) -> Inputs:
    """Read the shipped inputs: the all-information clustering, the gene table and the host edges.

    :param cluster_result: a pickle holding {"res": a `cluster_all` result, "ids": its genes}. Its
        prepared views and integrated embedding are what the ranking reads; nothing is re-clustered.
    :param nodes_path: the gene table (`nodes.parquet`); the data release by default.
    :param data_folder: where `host_bridges.parquet` lives; the data release by default.
    :param label_calls: predicted labels (gene, label, predicted, confidence); read from the
        package cache (`label_predictions.load_or_compute`) when None and the gene table is read.
    """
    import pickle
    from . import methods as ME
    log = log or (lambda *_a: None)
    d = pickle.load(open(cluster_result, "rb"))
    res, ids = d["res"], np.asarray(d["ids"], object)
    views = {v: X for v, X in ME.view_components(res.blocks).items()}
    if getattr(res, "embedding", None) is not None:
        E = np.full((len(ids), res.embedding.shape[1]), np.nan)
        E[np.asarray(res.rows, int)] = np.asarray(res.embedding, float)
        views["all information together"] = E
    weights = dict(getattr(res, "weights", None) or {})
    log(f"views: {', '.join(f'{v} ({X.shape[1]})' for v, X in views.items())}")
    if data_folder is None:
        from .paths import data_dir
        data_folder = data_dir()
    nodes = None
    if nodes_path is None:
        nodes_path = os.path.join(data_folder, "nodes.parquet")
    if os.path.exists(nodes_path):
        want = ["gene_id", "sequence", "product"] + list(LOCATION_CATEGORICAL) + list(LOCATION_FLAGS) \
            + list(DEGREE_COLUMNS)
        import pyarrow.parquet as pq
        have = set(pq.read_schema(nodes_path).names)
        nodes = pd.read_parquet(nodes_path, columns=[c for c in dict.fromkeys(want) if c in have])
        nodes = nodes.drop_duplicates("gene_id").set_index(nodes["gene_id"].astype(str).drop_duplicates())
        log(f"gene table: {len(nodes):,} genes, {nodes.shape[1]} columns")
    edges = None
    bridges = os.path.join(data_folder, "host_bridges.parquet")
    if os.path.exists(bridges):
        edges = pd.read_parquet(bridges)
        log(f"host edges: {len(edges):,} rows, {edges['gene_id'].nunique()} parasite genes, "
            f"{edges['host_id'].nunique()} host proteins")
    seqs = None
    if nodes is not None and "sequence" in nodes.columns:
        seqs = {g: s for g, s in nodes["sequence"].items() if isinstance(s, str) and s}
    if label_calls is None and nodes is not None:
        label_calls = _cached_calls(nodes, log)
    return Inputs(ids=ids, views=views, weights=weights or None, nodes=nodes, host_edges=edges,
                  sequences=seqs, label_calls=label_calls)


def _cached_calls(nodes: pd.DataFrame, log) -> pd.DataFrame | None:
    """The package predicted labels, only if they are already shipped or cached (never computed here:
    a ranking must not silently start a several-minute label transfer)."""
    from . import label_predictions as LP
    try:
        path = LP.shipped()
        if path:
            return pd.read_parquet(path)
        folder = LP.cache_folder()
        if not os.path.isdir(folder):
            return None
        files = sorted((os.path.getmtime(os.path.join(folder, f)), f) for f in os.listdir(folder)
                       if f.endswith(".parquet"))
        if not files:
            return None
        t = pd.read_parquet(os.path.join(folder, files[-1][1]))
        log(f"predicted labels: {len(t):,} calls, {t['label'].nunique()} kinds")
        return t
    except Exception as error:                                  # a missing cache is not a failure
        log(f"predicted labels unavailable: {error}")
        return None


# ================================================================================ the label filter
def label_pool(inputs: Inputs, require=(), min_confidence: float = MIN_LABEL_CONFIDENCE) -> tuple:
    """Which genes carry every required label, as a mask over `inputs.ids`, and a sentence saying so.

    A gene carries a label when the gene table records it (a known value equal to the label, or a
    True flag whose column names it) or when the package label transfer predicts it at or above
    `min_confidence`. With no required label every gene is in the pool.

    :returns: (mask, note, per-label counts)
    """
    n = len(inputs.ids)
    keep = np.ones(n, bool)
    counts = {}
    for label in require:
        known = _known_label(inputs, label)
        pred = _predicted_label(inputs, label, min_confidence)
        have = known | pred
        counts[label] = {"known": int(known.sum()), "predicted": int((pred & ~known).sum()),
                         "either": int(have.sum())}
        keep &= have
    if not require:
        note = f"every gene is a candidate ({n:,})."
    else:
        parts = [f"{label}: {c['known']:,} recorded, {c['predicted']:,} predicted" for label, c in counts.items()]
        which = ("the calibrated chance a call is right" if inputs.label_calls is not None
                 and confidence_column(inputs.label_calls) == "p_correct"
                 else "the model own confidence, which is not comparable across label classes")
        note = (f"required labels left {int(keep.sum()):,} of {n:,} genes as candidates "
                f"({'; '.join(parts)}; a predicted label counted from {min_confidence:g} of {which}). "
                f"The labels restrict who may be a candidate; they add nothing to any score.")
    return keep, note, counts


def _known_label(inputs: Inputs, label: str) -> np.ndarray:
    """True where the gene table records `label`: a value equal to it, or a True flag named after it."""
    n = len(inputs.ids)
    out = np.zeros(n, bool)
    if inputs.nodes is None:
        return out
    frame = inputs.nodes.reindex(inputs.ids)
    want = str(label).strip().lower()
    for column in LOCATION_CATEGORICAL + ("lit_compartment",):
        if column in frame.columns:
            out |= frame[column].astype(str).str.strip().str.lower().eq(want).to_numpy()
    for column in LOCATION_FLAGS:
        if column in frame.columns and want.replace("-", "_") in column.replace("-", "_"):
            out |= frame[column].fillna(False).astype(bool).to_numpy()
    return out


#: the column a label-call table is read by, best first. `p_correct` is the calibrated chance the
#: call is right (`inference_findings.calibrated_correct`); `confidence` is the model's own number,
#: whose median sits near 0.9 in every label class and so cannot be compared across classes.
CONFIDENCE_COLUMNS = ("p_correct", "confidence")


def confidence_column(calls: pd.DataFrame) -> str:
    """Which number a label-call table is read by: the calibrated one when it carries one."""
    for column in CONFIDENCE_COLUMNS:
        if column in calls.columns:
            return column
    raise KeyError(f"a label-call table needs one of {CONFIDENCE_COLUMNS}; it has "
                   f"{sorted(calls.columns)}")


def _predicted_label(inputs: Inputs, label: str, min_confidence: float) -> np.ndarray:
    """True where the package label transfer predicts `label` at or above `min_confidence`."""
    out = np.zeros(len(inputs.ids), bool)
    calls = inputs.label_calls
    if calls is None or not len(calls):
        return out
    gene = "gene" if "gene" in calls.columns else "gene_id"
    hit = calls[calls["predicted"].astype(str).str.strip().str.lower() == str(label).strip().lower()]
    hit = hit[hit[confidence_column(calls)].astype(float) >= min_confidence]
    out[inputs.rows(hit[gene].astype(str))] = True
    return out


# ================================================================================ the channels
def _unit(X) -> np.ndarray:
    """Rows of X scaled to length 1 (a zero row stays zero), so a dot product is a cosine."""
    X = np.asarray(X, float)
    return X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-12)


def _percentile(values, pool: np.ndarray) -> np.ndarray:
    """Each value as the share of the pool it is at least as large as; outside the pool, or missing,
    NaN. A flat channel gives every pool gene 0.5 rather than an arbitrary order."""
    v = np.asarray(values, float)
    out = np.full(len(v), np.nan)
    inside = pool & np.isfinite(v)
    if not inside.any():
        return out
    sub = v[inside]
    if np.ptp(sub) == 0:
        out[inside] = 0.5
        return out
    order = np.argsort(sub, kind="stable")
    ranks = np.empty(len(sub), float)
    ranks[order] = np.arange(1, len(sub) + 1)
    # ties share their mean rank, as a percentile rank must
    uniq, inverse, counts = np.unique(sub, return_inverse=True, return_counts=True)
    sums = np.zeros(len(uniq))
    np.add.at(sums, inverse, ranks)
    out[inside] = (sums / counts)[inverse] / len(sub)
    return out


def behaviour(inputs: Inputs, seed_idx, views=None) -> tuple:
    """How alike each gene and the seeds are, per view and combined.

    Per view: the mean cosine between the gene and the seeds the view measures, turned into a
    percentile over the genes the view measures. Combined: the weighted mean of the views that
    measure the gene (`inputs.weights`), so a gene measured by one view is not punished for the
    others and a gene measured by none is NaN.

    :returns: (combined per gene, {view: percentile per gene})
    """
    seed_idx = np.asarray(seed_idx, int)
    views = inputs.views if views is None else views
    per, used = {}, []
    for name, X in views.items():
        X = np.asarray(X, float)
        ok = ~np.isnan(X).any(axis=1)
        mine = seed_idx[ok[seed_idx]]
        if len(mine) == 0 or ok.sum() < 3:
            continue
        Z = _unit(X[ok])
        sim = np.full(len(X), np.nan)
        sim[ok] = Z @ _unit(X[mine]).mean(axis=0)
        p = _percentile(sim, ok)
        per[name] = p
        used.append(((inputs.weights or {}).get(name, 1.0), p))
    if not used:
        return np.full(len(inputs.ids), np.nan), per
    W = np.array([w for w, _ in used], float)[:, None]
    P = np.vstack([p for _, p in used])
    have = np.isfinite(P)
    total = (W * have).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        combined = np.where(total > 0, np.nansum(W * np.where(have, P, 0.0), axis=0) / np.where(total > 0, total, 1), np.nan)
    return combined, per


def host_edge_score(inputs: Inputs, seed_idx, host_targets=(), with_reasons: bool = True) -> tuple:
    """Host proteins a gene shares with the seeds, and edges to the host proteins the query names.

    The score is `shared with the seeds` + `edges to the named host targets`; both are counts of
    distinct host proteins, so a bait measured once and a bait measured deeply are compared on who
    they reach, not on how many rows they have. Genes in no pull-down are 0, not NaN: "looked for
    and not found" and "never looked for" cannot be told apart in these tables, and calling the
    difference unknown would hand every unmeasured gene the pool median.

    :returns: (score per gene, the per-gene reason as text)
    """
    n = len(inputs.ids)
    score = np.zeros(n)
    why = np.array([""] * n, object)
    E = inputs.host_edges
    if E is None or not len(E):
        return np.full(n, np.nan), why
    seeds = set(inputs.ids[np.asarray(seed_idx, int)])
    partners = E.groupby(E["gene_id"].astype(str))["host_id"].apply(lambda v: set(map(str, v)))
    seed_partners = set().union(*[partners.get(g, set()) for g in seeds]) if seeds else set()
    named = {str(h) for h in host_targets}
    names = {}
    if "host_name" in E.columns:
        names = dict(zip(E["host_id"].astype(str), E["host_name"].astype(str)))
    where = inputs.where
    for g, mine in partners.items():
        i = where.get(str(g))
        if i is None or not mine:
            continue
        shared = mine & seed_partners
        hit = mine & named
        score[i] = len(shared) + len(hit)
        if not with_reasons:
            continue
        parts = []
        if shared:
            parts.append(f"{len(shared)} host partner(s) shared with the seeds")
        if hit:
            parts.append("reaches " + ", ".join(sorted(names.get(h, h) for h in hit)[:6]))
        why[i] = "; ".join(parts)
    return score, why


def motif_score(inputs: Inputs, seed_idx, motifs: dict | None = None) -> tuple:
    """Agreement between a gene and the seeds on the motifs the query names.

    Per motif, the share of seeds carrying it is its weight; a gene scores the weighted share of
    motifs it carries. A motif no seed carries weighs nothing, so naming a motif the set does not
    use cannot move the ranking. A gene with no sequence is NaN.

    :returns: (score per gene, per-motif table: motif, pattern, seeds carrying, genes carrying)
    """
    n = len(inputs.ids)
    motifs = motifs or {}
    if not motifs or not inputs.sequences:
        return np.full(n, np.nan), pd.DataFrame(columns=["motif", "pattern", "seeds", "seed_share", "genes"])
    seed_rows = np.asarray(seed_idx, int)
    hits = motif_hits(inputs, motifs)
    has, rows = {}, []
    for label, pattern in motifs.items():
        h = hits[label]
        share = float(h[seed_rows].mean()) if len(seed_rows) else 0.0
        has[label] = (h, share)
        rows.append({"motif": label, "pattern": pattern, "seeds": int(h[seed_rows].sum()),
                     "seed_share": share, "genes": int(h.sum())})
    total = sum(s for _h, s in has.values())
    score = np.full(n, np.nan)
    measured = np.array([g in inputs.sequences for g in inputs.ids])
    if total > 0:
        score[measured] = sum(h[measured] * s for h, s in has.values()) / total
    else:
        score[measured] = 0.0
    return score, pd.DataFrame(rows)


def motif_hits(inputs: Inputs, motifs: dict) -> dict:
    """{motif: True where the gene carries it}, computed once per set of patterns and kept.

    Which genes carry a motif does not depend on the seeds -- only the weight the motif earns does.
    Scanning every sequence again for every null draw was the slowest thing in a ranking.
    """
    key = tuple(sorted(motifs.items()))
    cache = getattr(inputs, "_motif_cache", None)
    if cache is None:
        cache = inputs._motif_cache = {}
    if key not in cache:
        cache[key] = {label: np.array([bool(re.compile(pattern).search(inputs.sequences.get(g, "")))
                                       for g in inputs.ids]) for label, pattern in motifs.items()}
    return cache[key]


def location_columns(inputs: Inputs) -> tuple:
    """The location evidence as plain arrays, read once and kept: (categorical, flags).

    The gene table does not change between null draws; only which genes are the seeds does.
    """
    cached = getattr(inputs, "_location_cache", None)
    if cached is not None:
        return cached
    frame = inputs.nodes.reindex(inputs.ids)
    cat = {}
    for column in LOCATION_CATEGORICAL:
        if column in frame.columns:
            v = frame[column].astype("string")
            v = v.where(~v.isin(["unassigned", "nan", "None", "", "unknown"]))
            cat[column] = v.to_numpy(object)
    flags = {column: frame[column].fillna(False).astype(bool).to_numpy()
             for column in LOCATION_FLAGS if column in frame.columns}
    inputs._location_cache = (cat, flags)
    return inputs._location_cache


def location_score(inputs: Inputs, seed_idx, with_reasons: bool = True) -> tuple:
    """How much of the location and surface evidence a gene shares with the seeds.

    Categorical columns (compartment, hyperLOPIT niche, membrane class) score the share of seeds
    sitting where the gene sits; flags (signal peptide, proximity to the vacuole membrane,
    host-facing in the papers) score agreement with the share of seeds carrying the flag. The score
    is the mean over the columns that measure the gene; a gene with none is NaN.

    :returns: (score per gene, the per-gene reason as text)
    """
    n = len(inputs.ids)
    if inputs.nodes is None:
        return np.full(n, np.nan), np.array([""] * n, object)
    cat, flags = location_columns(inputs)
    seeds = np.asarray(seed_idx, int)
    pieces, reasons = [], [[] for _ in range(n)]
    for column, values in cat.items():
        known = np.array([isinstance(v, str) for v in values])
        seen = pd.Series([values[i] for i in seeds if known[i]])
        if not len(seen):
            continue
        share = seen.value_counts(normalize=True)
        s = np.array([float(share.get(v, 0.0)) if isinstance(v, str) else np.nan for v in values])
        pieces.append(s)
        if with_reasons:
            for i in np.flatnonzero(np.nan_to_num(s) > 0):
                reasons[i].append(f"{column.replace('_', ' ')} {values[i]}")
    for column, f in flags.items():
        share = float(f[seeds].mean()) if len(seeds) else 0.0
        pieces.append(np.where(f, share, 1.0 - share))
        if with_reasons and share > 0.5:
            for i in np.flatnonzero(f):
                reasons[i].append(column.replace("_", " ").replace("lit ", ""))
    if not pieces:
        return np.full(n, np.nan), np.array([""] * n, object)
    P = np.vstack(pieces)
    with np.errstate(invalid="ignore"):
        score = np.nanmean(P, axis=0)
    if not with_reasons:
        return score, np.array([""] * n, object)
    return score, np.array([", ".join(r[:4]) for r in reasons], object)


def combine(channels: dict, pool: np.ndarray, weights: dict | None = None) -> tuple:
    """One score from the channels: the weighted mean of each channel as a percentile over the pool.

    A channel that does not measure a gene is left out of that gene mean; a gene no channel measures
    is NaN. The percentiles are taken inside the pool, so the required labels change what a score is
    read against as well as who may be a candidate.

    :returns: (combined score, {channel: percentile per gene})
    """
    weights = weights or WEIGHTS
    per = {name: _percentile(values, pool) for name, values in channels.items()}
    order = [c for c in CHANNELS if c in per] + [c for c in per if c not in CHANNELS]
    W = np.array([weights.get(c, 1.0) for c in order], float)[:, None]
    P = np.vstack([per[c] for c in order]) if order else np.zeros((0, len(pool)))
    if not len(P):
        return np.full(len(pool), np.nan), per
    have = np.isfinite(P)
    total = (W * have).sum(axis=0)
    combined = np.where(total > 0, (W * np.where(have, P, 0.0)).sum(axis=0) / np.where(total > 0, total, 1),
                        np.nan)
    combined[~pool] = np.nan
    return combined, per


# ================================================================================ the matched null
def matched_cells(covariates: dict, members, pool: np.ndarray, bins: int = MATCH_BINS,
                  min_cell: int = MATCH_MIN) -> pd.DataFrame:
    """Which genes may stand in for each member, and how closely they match.

    Each covariate is cut into `bins` quantiles over the pool. A member is first matched on the cell
    of EVERY covariate; a cell holding fewer than `min_cell` eligible genes is relaxed to the first
    covariate alone, then to the whole pool. The relaxation is returned rather than hidden, because
    "nothing in the pool looks like this gene" changes what the comparison means.

    :returns: one row per member -- member (row), level ("every covariate" | "first covariate" |
        "the whole pool"), eligible (how many genes may stand in), and the eligible rows as `pool_of`.
    """
    members = np.asarray(members, int)
    pool = np.asarray(pool, bool)
    n = len(pool)
    eligible = pool.copy()
    eligible[members] = False
    rows = []
    if not eligible.any() or not len(members):
        for m in members:
            rows.append({"member": int(m), "level": "nothing to match", "eligible": 0,
                         "pool_of": np.array([], int)})
        return pd.DataFrame(rows)
    codes = []
    for values in covariates.values():
        v = np.asarray(values, float)
        ok = np.isfinite(v)
        if ok.sum() < bins * 2:
            codes.append(np.zeros(n, int))
            continue
        edges = np.unique(np.quantile(v[ok & pool] if (ok & pool).any() else v[ok],
                                      np.linspace(0, 1, bins + 1)))
        c = np.clip(np.searchsorted(edges, v, side="right") - 1, 0, max(len(edges) - 2, 0))
        c[~ok] = -1
        codes.append(c)
    joint = np.array(["|".join(str(c[i]) for c in codes) for i in range(n)], object) if codes \
        else np.zeros(n, object)
    first = codes[0] if codes else np.zeros(n, int)
    for m in members:
        cell = np.flatnonzero(eligible & (joint == joint[m]))
        level = "every covariate"
        if len(cell) < min_cell:
            cell = np.flatnonzero(eligible & (first == first[m]))
            level = "first covariate"
        if len(cell) < min_cell:
            cell = np.flatnonzero(eligible)
            level = "the whole pool"
        rows.append({"member": int(m), "level": level, "eligible": int(len(cell)), "pool_of": cell})
    return pd.DataFrame(rows)


def match_note(cells: pd.DataFrame) -> str:
    """One sentence about how well the stand-ins match, said even when they match perfectly."""
    if not len(cells):
        return "Nothing was matched."
    counts = cells["level"].value_counts()
    parts = [f"{int(v)} on {k}" for k, v in counts.items()]
    note = f"Stand-in genes were matched to the seeds {', '.join(parts)}."
    if int(counts.get("the whole pool", 0)):
        note += (f" For {int(counts['the whole pool'])} of them nothing in the pool is alike enough, "
                 f"so their comparison is against the pool at large and is weaker than the rest.")
    return note


def matched_draws(covariates: dict, members, pool: np.ndarray, draws: int = NULL_DRAWS,
                  bins: int = MATCH_BINS, seed: int = 0, min_cell: int = MATCH_MIN) -> np.ndarray:
    """draws x len(members) stand-in seed sets, matched to the seeds on every covariate.

    The matching, and its relaxation when a member sits somewhere unusual, are `matched_cells`;
    this draws from what that allows. Members are never drawn.
    """
    members = np.asarray(members, int)
    cells = matched_cells(covariates, members, pool, bins=bins, min_cell=min_cell)
    if not len(cells) or (cells["eligible"] == 0).all():
        return np.tile(members, (draws, 1))
    rng = np.random.default_rng(seed)
    out = np.empty((draws, len(members)), int)
    for j, (_i, r) in enumerate(cells.iterrows()):
        cell = r["pool_of"]
        out[:, j] = rng.choice(cell if len(cell) else members, size=draws)
    return out


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg q values (NaN kept).

    One implementation: `inference_findings.bh_q`. Kept here as a name so a reader of this module
    does not have to know which other module owns it.
    """
    from .inference_findings import bh_q
    return bh_q(np.asarray(p, float))


# ================================================================================ the ranking
@dataclass
class Result:
    """A finished ranking: the candidates, the two checks, and what the filter left."""

    name: str
    seeds: list                                       # the seeds found in the universe
    seeds_missing: list                               # seeds the universe does not hold
    candidates: pd.DataFrame                          # the ranked table (top `n`)
    all_scores: pd.DataFrame                          # every pool gene, for a figure or an export
    leave_one_out: pd.DataFrame                       # one row per seed
    shuffled_seeds: dict                              # the same check on matched random seed sets
    pool_size: int                                    # genes the required labels left
    universe: int                                     # genes before the filter
    channels_used: list
    notes: list = field(default_factory=list)
    motif_table: pd.DataFrame | None = None
    label_counts: dict = field(default_factory=dict)

    def summary(self) -> str:
        """The result in plain sentences, uncertainty first when the seeds are few."""
        lines = [f"{self.name}: {len(self.seeds)} seed gene(s), "
                 f"{self.pool_size:,} of {self.universe:,} genes could be candidates."]
        if len(self.seeds) < 3:
            lines.append(f"With {len(self.seeds)} seed(s) this is a shortlist to test, not a finding: "
                         "the leave-one-out check below is the only evidence that the ranking means "
                         "anything, and it rests on as many trials as there are seeds.")
        L = self.leave_one_out
        if len(L):
            lines.append(f"Hiding each seed and looking for it again: it beat "
                         f"{L['beats_pool'].mean():.0%} of the pool on average "
                         f"(median rank {int(L['rank'].median())} of {self.pool_size:,}); "
                         f"{int((L['rank'] <= 20).sum())} of {len(L)} came back in the top 20.")
        s = self.shuffled_seeds
        if s.get("draws"):
            lines.append(f"Random seed sets matched to these on partners and on how alike they are to "
                         f"everything reached {s['mean']:.0%} on the same check "
                         f"(95th percentile {s['q95']:.0%}), so the observed "
                         f"{s['observed']:.0%} has P = {s['P']:.3f} over {s['draws']} draws.")
        lines.extend(self.notes)
        return " ".join(lines)


def rank_candidates(seeds, name: str, inputs: Inputs, require_labels=(), evidence=CHANNELS,
                    host_targets=(), motifs: dict | None = None, n: int = 20,
                    draws: int = NULL_DRAWS, control_draws: int = CONTROL_DRAWS, seed: int = 0,
                    weights: dict | None = None,
                    min_label_confidence: float = MIN_LABEL_CONFIDENCE, log=None) -> Result:
    """Rank the genes that most look like `seeds`, with how far to trust each one.

    :param seeds: the genes you already believe belong to the set.
    :param name: what the set is called (it goes in the table and the sentences).
    :param inputs: the measurements to read (`load_inputs`).
    :param require_labels: labels a gene MUST carry to be a candidate at all. A hard filter on the
        pool and on the null, never a bonus.
    :param evidence: which channels to use, from `CHANNELS`.
    :param host_targets: host protein accessions the set is about (the `host_edges` channel scores
        reaching them as well as sharing partners with the seeds).
    :param motifs: {what the motif is called: a regular expression} for the `motifs` channel.
    :param n: how many candidates to return. Few seeds cannot support a long list.
    :param draws: matched seed sets for the per-candidate p values.
    :param control_draws: matched seed sets for the shuffled-seed control.
    """
    log = log or (lambda *_a: None)
    rows = inputs.rows(seeds)
    gone = inputs.missing(seeds)
    if not len(rows):
        raise ValueError(f"none of the seeds {list(seeds)} is in this gene universe")
    pool, note, counts = label_pool(inputs, require_labels, min_label_confidence)
    pool[rows] = True                                  # a seed stays readable even if it fails a label
    notes = [note]
    if gone:
        notes.append(f"Not measured here, so left out: {', '.join(gone)}.")
    log(f"{name}: {len(rows)} seeds, pool {int(pool.sum()):,} of {len(inputs.ids):,}")

    scored = _score(inputs, rows, evidence, host_targets, motifs, pool, weights)
    covariates = {"recorded partners": inputs.degree(), "alike everything": inputs.hubness()}
    cells = matched_cells(covariates, rows, pool)
    notes.append(match_note(cells))
    null = matched_draws(covariates, rows, pool, draws=draws, seed=seed)
    log(f"{name}: {len(null)} matched draws; {match_note(cells)}")
    at_least = np.zeros(len(inputs.ids))
    total = np.zeros(len(inputs.ids))
    square = np.zeros(len(inputs.ids))
    for d in null:
        other = np.nan_to_num(_score(inputs, d, evidence, host_targets, motifs, pool, weights,
                                     with_reasons=False)["combined"], nan=np.nan)
        at_least += (np.nan_to_num(other, nan=-1.0) >= np.nan_to_num(scored["combined"], nan=1e9))
        total += np.nan_to_num(other)
        square += np.nan_to_num(other) ** 2
    p = (at_least + 1) / (len(null) + 1)
    p[~np.isfinite(scored["combined"])] = np.nan
    # what a matched random seed set gives this gene: the reference a reader needs beside the score
    null_mean = total / max(len(null), 1)
    null_sd = np.sqrt(np.maximum(square / max(len(null), 1) - null_mean ** 2, 0))

    table = pd.DataFrame({"gene_id": inputs.ids, "set": name, "score": scored["combined"], "P": p,
                          "score of a matched random seed set": null_mean,
                          "spread of that reference": null_sd})
    for channel, values in scored["per_channel"].items():
        table[channel] = values
    for channel, values in scored["raw"].items():
        table[f"{channel} (raw)"] = values
    table["why"] = scored["why"]
    if inputs.nodes is not None and "product" in inputs.nodes.columns:
        table["product"] = inputs.nodes.reindex(inputs.ids)["product"].to_numpy(object)
    table["is_seed"] = np.isin(np.arange(len(inputs.ids)), rows)
    table = table[pool].copy()
    table["q"] = bh(table["P"].to_numpy())
    table = table.sort_values(["score", "P"], ascending=[False, True], na_position="last")
    table.insert(2, "rank", np.arange(1, len(table) + 1))
    top = table[~table["is_seed"]].head(int(n)).reset_index(drop=True)

    loo = leave_one_out(inputs, rows, evidence, host_targets, motifs, pool, weights)
    control = shuffled_seeds(inputs, rows, evidence, host_targets, motifs, pool, weights, covariates,
                             draws=control_draws, seed=seed + 1,
                             observed=float(loo["beats_pool"].mean()) if len(loo) else np.nan, log=log)
    return Result(name=name, seeds=list(inputs.ids[rows]), seeds_missing=gone, candidates=top,
                  all_scores=table.reset_index(drop=True), leave_one_out=loo, shuffled_seeds=control,
                  pool_size=int(pool.sum()), universe=len(inputs.ids),
                  channels_used=sorted(scored["per_channel"]), notes=notes,
                  motif_table=scored.get("motif_table"), label_counts=counts)


def _score(inputs: Inputs, seed_idx, evidence, host_targets, motifs, pool, weights,
           with_reasons: bool = True) -> dict:
    """Every channel for one seed set, and the combined score. The null calls this per draw.

    `with_reasons` builds the per-gene sentence; a null draw never reads it, and building it for
    8,140 genes several hundred times was most of the cost of a ranking.
    """
    channels, raw, why, motif_table = {}, {}, None, None
    reasons = [[] for _ in range(len(inputs.ids))]
    if "behaviour" in evidence:
        b, _per_view = behaviour(inputs, seed_idx)
        channels["behaviour"] = raw["behaviour"] = b
    if "host_edges" in evidence:
        h, text = host_edge_score(inputs, seed_idx, host_targets, with_reasons)
        channels["host_edges"] = raw["host_edges"] = h
        for i, t in enumerate(text):
            if t:
                reasons[i].append(t)
    if "motifs" in evidence:
        m, motif_table = motif_score(inputs, seed_idx, motifs)
        if np.isfinite(m).any():
            channels["motifs"] = raw["motifs"] = m
    if "location" in evidence:
        loc, text = location_score(inputs, seed_idx, with_reasons)
        channels["location"] = raw["location"] = loc
        for i, t in enumerate(text):
            if t:
                reasons[i].append(t)
    combined, per = combine(channels, pool, weights)
    return {"combined": combined, "per_channel": per, "raw": raw, "motif_table": motif_table,
            "why": np.array(["; ".join(r) for r in reasons], object) if with_reasons
            else np.array([""] * len(inputs.ids), object)}


def leave_one_out(inputs: Inputs, seed_idx, evidence=CHANNELS, host_targets=(), motifs=None,
                  pool=None, weights=None) -> pd.DataFrame:
    """Hide each seed and look for it again from the others.

    One row per seed: its rank among the candidates (the other seeds removed from the ranking, so a
    seed is never ranked against its own set), and the share of the pool it beats -- an AUROC over
    the pool for that one trial. With one seed there is nothing to hide it from, so the table is
    empty and says so by being empty.
    """
    seed_idx = np.asarray(seed_idx, int)
    pool = np.ones(len(inputs.ids), bool) if pool is None else np.asarray(pool, bool)
    rows = []
    if len(seed_idx) < 2:
        return pd.DataFrame(columns=["gene_id", "rank", "of", "beats_pool", "score"])
    for held in seed_idx:
        rest = seed_idx[seed_idx != held]
        sub = pool.copy()
        sub[rest] = False                              # the other seeds are not candidates
        sub[held] = True
        s = _score(inputs, rest, evidence, host_targets, motifs, sub, weights,
                   with_reasons=False)["combined"]
        v = np.where(sub, np.nan_to_num(s, nan=-np.inf), -np.inf)
        rank = int((v > v[held]).sum() + 1)
        size = int(np.isfinite(np.where(sub, s, np.nan)).sum())
        rows.append({"gene_id": inputs.ids[held], "rank": rank, "of": size,
                     "beats_pool": (size - rank) / max(size - 1, 1), "score": float(s[held])})
    return pd.DataFrame(rows)


def shuffled_seeds(inputs: Inputs, seed_idx, evidence, host_targets, motifs, pool, weights,
                   covariates, draws: int = CONTROL_DRAWS, seed: int = 1, observed: float = np.nan,
                   log=None) -> dict:
    """The leave-one-out check on matched random seed sets: what it looks like when seeds mean nothing.

    :returns: {"draws", "mean", "sd", "q95", "observed", "P", "values", "gene_values"}. P is the
        share of random seed sets reaching the observed mean or better (empirical, one-sided);
        "values" is the mean per draw and "gene_values" every single hidden gene behind them, which
        is what a cumulative distribution of the control is drawn from.
    """
    log = log or (lambda *_a: None)
    seed_idx = np.asarray(seed_idx, int)
    if len(seed_idx) < 2 or draws < 1:
        return {"draws": 0, "mean": np.nan, "sd": np.nan, "q95": np.nan, "observed": observed,
                "P": np.nan, "values": np.array([])}
    sets = matched_draws(covariates, seed_idx, pool, draws=draws, seed=seed)
    values, per_gene = [], []
    for k, d in enumerate(sets):
        d = np.unique(d)
        if len(d) < 2:
            continue
        L = leave_one_out(inputs, d, evidence, host_targets, motifs, pool, weights)
        if len(L):
            values.append(float(L["beats_pool"].mean()))
            per_gene.extend(L["beats_pool"].astype(float).tolist())
        if log and (k + 1) % 25 == 0:
            log(f"shuffled-seed control {k + 1}/{len(sets)}")
    v = np.asarray(values, float)
    if not len(v):
        return {"draws": 0, "mean": np.nan, "sd": np.nan, "q95": np.nan, "observed": observed,
                "P": np.nan, "values": v, "gene_values": np.array([])}
    return {"draws": int(len(v)), "mean": float(v.mean()), "sd": float(v.std(ddof=1)) if len(v) > 1 else 0.0,
            "q95": float(np.quantile(v, 0.95)), "observed": observed,
            "P": float(((v >= observed).sum() + 1) / (len(v) + 1)) if np.isfinite(observed) else np.nan,
            "values": v, "gene_values": np.asarray(per_gene, float)}


# ================================================================================ writing it out
def write(result: Result, folder: str, stem: str | None = None) -> dict:
    """Write the ranking, the two checks and the summary into `folder`. Returns {what: path}."""
    os.makedirs(folder, exist_ok=True)
    stem = stem or re.sub(r"[^a-z0-9]+", "_", result.name.lower()).strip("_")
    out = {}
    control = pd.DataFrame({"beats_pool": result.shuffled_seeds.get("gene_values", [])})
    for what, frame in (("candidates", result.candidates), ("all_scores", result.all_scores),
                        ("leave_one_out", result.leave_one_out), ("motifs", result.motif_table),
                        ("shuffled_seeds", control)):
        if frame is None or not len(frame):
            continue
        path = os.path.join(folder, f"{stem}_{what}.csv")
        frame.to_csv(path, index=False)
        out[what] = path
    path = os.path.join(folder, f"{stem}_summary.md")
    open(path, "w").write(markdown(result))
    out["summary"] = path
    return out


def table_markdown(frame: pd.DataFrame, decimals: int = 3) -> str:
    """A pipe table, written here so a note needs no extra package (pandas needs `tabulate`)."""
    def cell(v):
        if v is None or (isinstance(v, float) and v != v):
            return ""
        if isinstance(v, (float, np.floating)):
            # a whole number in a float column (a rank beside a NaN) reads as a rank, not a measurement
            return str(int(v)) if float(v).is_integer() and abs(v) >= 1 else f"{float(v):.{decimals}f}"
        return str(v).replace("|", "\\|")
    cols = [str(c) for c in frame.columns]
    rows = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _i, r in frame.iterrows():
        rows.append("| " + " | ".join(cell(r[c]) for c in frame.columns) + " |")
    return "\n".join(rows)


def markdown(result: Result) -> str:
    """The result as a short note: what was asked, what came back, and how far to trust it."""
    r = result
    lines = [f"# {r.name}", "", "## What was asked", "",
             f"Seeds ({len(r.seeds)}): {', '.join(r.seeds)}."]
    if r.seeds_missing:
        lines.append(f"Not in this gene universe, so left out: {', '.join(r.seeds_missing)}.")
    lines += ["", f"Evidence used: {', '.join(r.channels_used)}.", "",
              "## How far to trust it", "", r.summary(), "", "## Candidates", ""]
    show = [c for c in ["rank", "gene_id", "product", "score",
                        "score of a matched random seed set", "P", "q"] + list(CHANNELS)
            if c in r.candidates.columns]
    if len(r.candidates):
        lines.append(table_markdown(r.candidates[show]))
    else:
        lines.append("No candidate passed the required labels.")
    if r.motif_table is not None and len(r.motif_table):
        lines += ["", "## Motifs", "", table_markdown(r.motif_table)]
    return "\n".join(lines) + "\n"


# ================================================================================ curated queries
QUERY_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "seed_set_queries.tsv")
#: host proteins a query may name, by symbol, so two queries cannot spell an accession differently.
#: UniProt accessions as the parasite-to-host pull-down tables key them (`host_bridges.parquet`).
HOST_PROTEINS = {
    "TSG101": ("Q99816", "F5H442"), "PDCD6IP / ALIX": ("Q8WUM4",), "PDCD6 / ALG-2": ("O75340",),
    "PEF1": ("Q9UBV8",), "VPS4A": ("Q9UN37",), "VPS4B": ("O75351",), "VPS28": ("Q9UK41",),
    "VTA1": ("Q9NP79",),
    "VPS37A": ("Q8NEZ2", "E5RG91"), "VPS37B": ("Q9H9H4", "F5H1F6"), "VPS37C": ("A5D8V6",),
    "VPS37D": ("Q86XT2",),
    "CHMP1A": ("Q9HD42", "F8VUA2"), "CHMP1B": ("Q7LBR1",), "CHMP2A": ("O43633", "M0R1T5"),
    "CHMP2B": ("Q9UQN3", "A0A087WW88"), "CHMP3": ("Q9Y3E7",), "CHMP4A": ("Q9BY43",),
    "CHMP4B": ("Q9H444",), "CHMP4C": ("Q96CF2",), "CHMP5": ("Q9NZZ3",), "CHMP6": ("Q96FZ7", "I3L4A1"),
    "CHMP7": ("Q8WUX9",),
}


def queries(path: str = QUERY_FILE) -> pd.DataFrame:
    """The curated seed sets: set, gene_id, name, role, evidence, source.

    `role` is "seed" (given to the ranking), "second tier" (the same job, weaker claim -- kept out
    of the seeds on purpose), "held-out positive" (never a seed; what a working ranking should find)
    or "not a positive" (named so a reader cannot mistake it for one).
    """
    Q = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    bad = set(Q["role"]) - {"seed", "second tier", "held-out positive", "held-out positive (export)",
                            "not a positive", "negative control"}
    if bad:
        raise ValueError(f"unknown roles in {path}: {sorted(bad)}")
    return Q


def host_accessions(symbols) -> tuple:
    """The UniProt accessions of host proteins named by symbol (`HOST_PROTEINS`); a family name such
    as "CHMP" takes every member of that family."""
    out = []
    for s in symbols:
        s = str(s).strip()
        hit = [a for key, acc in HOST_PROTEINS.items() if s.upper() in key.upper() for a in acc]
        if not hit:
            raise KeyError(f"no accession recorded for host protein {s!r}; add it to HOST_PROTEINS")
        out.extend(hit)
    return tuple(dict.fromkeys(out))


#: Motifs of the dense-granule export route: the TEXEL/RRL site aspartyl protease 5 cuts, and the
#: arginine-rich stretch that often precedes it. Named once so two questions cannot write them apart.
EXPORT_MOTIFS = {"TEXEL export site (RRLxx)": r"RRL..",
                 "arginine-rich stretch (RRxRR)": r"RR.RR"}
#: FFAT-like motifs, which bind host VAP proteins at membrane contact sites (Mehra et al. 2025).
FFAT_MOTIFS = {"canonical FFAT (ExFxDAxE)": r"E.[FYWHK].D[AGSTE].E",
               "relaxed FFAT acidic tract": r"[DE]{3}[^P]{0,3}[FYWHKM][^P][DE]"}


#: the views made from the protein sequence alone (what a sequence-based predictor could see)
SEQUENCE_VIEWS = ("sequence", "esm", "domain", "secondary_structure", "3di", "conservation")


def with_views(inputs: Inputs, names) -> Inputs:
    """The same inputs with only the named views, so a ranking can be repeated on part of the data.

    Used to answer "how would this candidate score from the sequence alone", which is the question
    behind a set whose members sequence-based predictors miss.
    """
    keep = {k: v for k, v in inputs.views.items() if k in set(names)}
    if not keep:
        raise KeyError(f"none of {sorted(set(names))} is a view here; there are "
                       f"{sorted(inputs.views)}")
    return Inputs(ids=inputs.ids, views=keep,
                  weights={k: v for k, v in (inputs.weights or {}).items() if k in keep} or None,
                  nodes=inputs.nodes, host_edges=inputs.host_edges, sequences=inputs.sequences,
                  label_calls=inputs.label_calls)


def compare_sets(a: Result, b: Result, n: int = 20) -> pd.DataFrame:
    """Two seed sets scored against each other: which genes the two rankings disagree about.

    For every gene both rankings scored, the difference between the two scores and which set it
    leans to. A gene high in both is not evidence about either; the genes worth reading are the ones
    the two sets separate, so they are what this returns, `n` leaning each way.
    """
    A = a.all_scores.set_index(a.all_scores["gene_id"].astype(str))
    B = b.all_scores.set_index(b.all_scores["gene_id"].astype(str))
    both = [g for g in A.index if g in B.index]
    T = pd.DataFrame({"gene_id": both,
                      a.name: A.loc[both, "score"].to_numpy(float),
                      b.name: B.loc[both, "score"].to_numpy(float)})
    if "product" in A.columns:
        T["product"] = A.loc[both, "product"].to_numpy(object)
    T["difference"] = T[a.name] - T[b.name]
    T["leans to"] = np.where(T["difference"] > 0, a.name, b.name)
    T["is a seed of"] = ["" if g not in set(a.seeds) | set(b.seeds) else
                         (a.name if g in set(a.seeds) else b.name) for g in both]
    T = T.sort_values("difference", ascending=False).reset_index(drop=True)
    free = T[T["is a seed of"] == ""]
    return pd.concat([free.head(n), free.tail(n)]).drop_duplicates("gene_id").reset_index(drop=True)
