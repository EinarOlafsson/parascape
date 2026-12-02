"""Predicted labels for every gene, with how far to trust each one (the reading behind Infer's "Predict labels").

This lets you take a gene, a list or every gene and see, for each kind of label (location, host-facing,
cell-cycle phase, enzyme class, interaction module...), the label the data predict, the calibrated chance
it is right, how often calls that confident were right on gene families the model never saw, and which
kinds of data back the call -- so that you can decide which predictions to carry on as hypotheses.

The computing is `cluster_all.predict_labels` (stacked label transfer, `methods.label_transfer`; Infer
benchmarks E18-E22). Everything here is a pure function on its table, so the app, the export and any
figure read the same numbers.
"""
from __future__ import annotations

import hashlib
import os

import numpy as np
import pandas as pd

#: Bump when the recipe or the table layout changes: cached tables of another version are recomputed.
CACHE_VERSION = "lt1"
#: The file a data release may ship with the predictions precomputed (looked for in the data folder).
SHIPPED_NAME = "label_predictions.parquet"

#: Confidence bands, as the benchmark binned them.
BANDS = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
BAND_NAMES = ("0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0")
#: How often the predicted label was right, per confidence band, on gene families held out of training
#: and calibration (Infer benchmark E22, every data type combined with RNA-seq centred and against
#: controls, categorical labels pooled; infer_bench/E22_2026_12_01/run/confidence_bins_pooled.csv).
#: {band: (right, genes)}.
BENCHMARK = {"0.0-0.2": (32, 164), "0.2-0.4": (85, 308), "0.4-0.6": (160, 359),
             "0.6-0.8": (242, 370), "0.8-1.0": (306, 337)}
BENCHMARK_NAME = "Infer benchmark E22 (held-out gene families)"

#: Columns whose measurements ARE a label (hyperLOPIT, the cell-cycle series): left out of the features so
#: no label is predicted from its own measurements (the benchmark left out the same, for every label).
CIRCULAR_PREFIXES = ("lopit", "ortholopit", "cellcycle")

#: The columns of the table shown on screen and exported, in order.
COLUMNS = ["gene", "label class", "predicted", "confidence", "how far to trust it", "right on held-out genes",
           "supported by", "already known", "product"]


# ------------------------------------------------------------------------------------------ inputs
def families(nodes: pd.DataFrame) -> np.ndarray:
    """Each gene's orthogroup; a gene without one is its own family (so held-out folds keep paralogs together)."""
    ids = nodes["gene_id"].astype(str) if "gene_id" in nodes else pd.Series(nodes.index.astype(str))
    og = nodes["orthogroup"].astype(str) if "orthogroup" in nodes else pd.Series("", index=nodes.index)
    bad = og.isin(["", "nan", "None", "<NA>"]).to_numpy()
    return np.where(bad, "self:" + ids.to_numpy(), og.to_numpy()).astype(object)


def prediction_labels(nodes: pd.DataFrame) -> dict:
    """{label class: per-gene labels, None where unknown} -- the labels to predict.

    The known labels of the gene table (`cluster_all.known_labels`), except that host-facing is read
    against OBSERVED negatives -- genes with paper findings that are not host-facing -- as the benchmark
    did, and classes the model cannot learn (fewer than two values with two genes each) are left out.
    """
    from . import cluster_all as CA
    out = CA.known_labels(nodes)
    if "lit_host_facing" in nodes and "lit_n_papers" in nodes:
        hf = nodes["lit_host_facing"].astype(str).eq("True").to_numpy()
        studied = pd.to_numeric(nodes["lit_n_papers"], errors="coerce").fillna(0).to_numpy() > 0
        out["host-facing (papers)"] = np.where(hf, "host-facing",
                                               np.where(studied, "not host-facing", None)).astype(object)
    keep = {}
    for name, y in out.items():
        counts = pd.Series(y, dtype=object).dropna().value_counts()
        if (counts >= 2).sum() >= 2:
            keep[name] = y
    return keep


def circular_columns(nodes: pd.DataFrame) -> list:
    """Columns left out of the features because they are the measurements a label is made from."""
    return [c for c in nodes.columns if str(c).startswith(CIRCULAR_PREFIXES)]


def compute(nodes: pd.DataFrame, log=None, **kwargs) -> pd.DataFrame:
    """Predict every label class for every gene (`cluster_all.predict_labels`), leaving circular columns out.

    :returns: one row per gene and label class: gene, label, predicted, confidence, known, supported_by.
    """
    from . import cluster_all as CA
    labels = prediction_labels(nodes)
    return CA.predict_labels(nodes, labels, families(nodes), exclude=circular_columns(nodes), log=log, **kwargs)


# ------------------------------------------------------------------------------------------ cache
def release_id(data_folder: str | None = None) -> str:
    """The data release the features come from ("" when unknown)."""
    try:
        if data_folder is None:
            from .paths import data_dir
            data_folder = data_dir()
        with open(os.path.join(data_folder, "data_release.json")) as fh:
            return fh.read()
    except (OSError, TypeError):
        return ""


def cache_key(nodes: pd.DataFrame, release: str | None = None) -> str:
    """A key that changes when the genes, their labels, the data release or the recipe change.

    Not a hash of the whole gene table: the window adds columns as it is used (kept runs, imports), and
    those must not throw away minutes of computing.
    """
    h = hashlib.sha1(CACHE_VERSION.encode())
    h.update("\n".join(nodes["gene_id"].astype(str)).encode())
    for name, y in sorted(prediction_labels(nodes).items()):
        h.update(name.encode())
        h.update("\x1f".join("" if v is None else str(v) for v in y).encode())
    h.update((release_id() if release is None else release).encode())
    return h.hexdigest()[:16]


def cache_folder() -> str:
    """Where computed predictions are kept between sessions (the per-user cache, never the data release)."""
    from .paths import user_cache_dir
    return os.path.join(user_cache_dir(), "label_predictions")


def shipped(data_folder: str | None = None) -> str | None:
    """The predictions a data release ships, if it does."""
    if data_folder is None:
        from .paths import data_dir
        data_folder = data_dir()
    path = os.path.join(data_folder, SHIPPED_NAME) if data_folder else ""
    return path if path and os.path.exists(path) else None


def load_or_compute(nodes: pd.DataFrame, folder: str | None = None, log=None, data_folder: str | None = None,
                    compute_fn=None) -> pd.DataFrame:
    """The prediction table for `nodes`: shipped with the data, else cached, else computed and cached.

    A shipped or cached table is used only when it covers exactly the genes of `nodes`.
    """
    log = log or (lambda *_a: None)
    ids = set(nodes["gene_id"].astype(str))
    path = shipped(data_folder)
    if path:
        t = pd.read_parquet(path)
        if set(t["gene"].astype(str)) == ids:
            log("Predictions shipped with the data release")
            return t
    folder = folder or cache_folder()
    cached = os.path.join(folder, f"{cache_key(nodes, release_id(data_folder))}.parquet")
    if os.path.exists(cached):
        log("Predictions read from the cache")
        return pd.read_parquet(cached)
    t = (compute_fn or compute)(nodes, log=log)
    try:
        os.makedirs(folder, exist_ok=True)
        t.to_parquet(cached + ".tmp", index=False)
        os.replace(cached + ".tmp", cached)
    except OSError as error:                            # a read-only cache still shows the result
        log(f"Predictions not cached: {error}")
    return t


# ------------------------------------------------------------------------------------------ trust
def band_of(confidence) -> np.ndarray:
    """The confidence band name of each confidence ("" where unknown)."""
    c = np.asarray(confidence, float)
    i = np.clip(np.searchsorted(BANDS, c, side="right") - 1, 0, len(BAND_NAMES) - 1)
    return np.where(np.isnan(c), "", np.array(BAND_NAMES, object)[i])


def benchmark_precision() -> pd.DataFrame:
    """Per confidence band: genes, right and precision on held-out gene families (`BENCHMARK`)."""
    rows = [{"band": b, "genes": n, "right": r, "precision": r / n if n else np.nan}
            for b, (r, n) in BENCHMARK.items()]
    return pd.DataFrame(rows, columns=["band", "genes", "right", "precision"])


def held_out_precision(table: pd.DataFrame, by_label: bool = False) -> pd.DataFrame:
    """How often the predicted label was right, per confidence band, on the genes that carry a label.

    The predictions for labelled genes are made out of fold with each gene family on one side only
    (`methods.label_transfer`), so this is the check on this data of what the benchmark measured.

    :returns: band (and label), genes, right, precision; precision NaN for an empty band.
    """
    t = table[table["known"].notna()].copy()
    t["band"] = band_of(t["confidence"])
    t["right"] = (t["predicted"].astype(str) == t["known"].astype(str)).astype(int)
    keys = (["label"] if by_label else []) + ["band"]
    g = t.groupby(keys)["right"].agg(["size", "sum"]).rename(columns={"size": "genes", "sum": "right"})
    if by_label:
        full = pd.MultiIndex.from_product([sorted(t["label"].unique()), BAND_NAMES], names=keys)
    else:
        full = pd.Index(BAND_NAMES, name="band")
    g = g.reindex(full).fillna(0).astype(int).reset_index()
    g["precision"] = np.where(g["genes"] > 0, g["right"] / g["genes"].clip(lower=1), np.nan)
    return g


def chance(table: pd.DataFrame) -> pd.Series:
    """Per label class, how often always guessing its commonest known label would be right."""
    t = table[table["known"].notna()]
    return t.groupby("label")["known"].agg(lambda k: k.astype(str).value_counts(normalize=True).iloc[0])


def in_words(precision) -> str:
    """A rate of being right as plain words: 0.91 -> "about 9 in 10 right"."""
    if precision is None or precision != precision:
        return "unknown"
    n = int(round(float(precision) * 10))
    if n <= 0:
        return "fewer than 1 in 10 right"
    if n >= 10:
        return "nearly always right"
    return f"about {n} in 10 right"


def band_precision(confidence, bands: pd.DataFrame | None = None) -> np.ndarray:
    """The held-out precision of the band each confidence falls in (benchmark bands by default)."""
    bands = benchmark_precision() if bands is None else bands
    lookup = dict(zip(bands["band"], bands["precision"]))
    return np.array([lookup.get(b, np.nan) for b in band_of(confidence)], float)


# ------------------------------------------------------------------------------------------ reading
def reading(table: pd.DataFrame, genes=None, label: str | None = None, min_confidence: float = 0.0,
            products: dict | None = None) -> pd.DataFrame:
    """The prediction table as it is shown and exported: filtered, with trust in numbers and in words.

    :param genes: the genes to show (None or empty: every gene).
    :param label: one label class, or None for every class.
    :param min_confidence: hide predictions less confident than this.
    :param products: {gene: product description}, for the product column.
    :returns: `COLUMNS`, most confident first (your genes in the order given).
    """
    t = table
    if genes:
        t = t[t["gene"].astype(str).isin({str(g) for g in genes})]
    if label:
        t = t[t["label"] == label]
    t = t[t["confidence"].fillna(0) >= float(min_confidence)]
    p = band_precision(t["confidence"].to_numpy())
    out = pd.DataFrame({
        "gene": t["gene"].astype(str).to_numpy(),
        "product": [str((products or {}).get(g, "")) for g in t["gene"].astype(str)],
        "label class": t["label"].to_numpy(),
        "predicted": t["predicted"].astype(str).to_numpy(),
        "confidence": t["confidence"].astype(float).round(2).to_numpy(),
        "right on held-out genes": np.round(p, 2),
        "how far to trust it": [in_words(x) for x in p],
        "supported by": (t["supported_by"].fillna("").astype(str).to_numpy() if "supported_by" in t
                         else np.full(len(t), "", object)),
        "already known": t["known"].where(t["known"].notna(), "").astype(str).to_numpy(),
    }, columns=COLUMNS)
    if genes:
        order = {str(g): i for i, g in enumerate(genes)}
        out = out.assign(_o=out["gene"].map(order)).sort_values(["_o", "confidence"], ascending=[True, False])
        return out.drop(columns="_o").reset_index(drop=True)
    return out.sort_values("confidence", ascending=False, kind="stable").reset_index(drop=True)


def gene_sentences(shown: pd.DataFrame, limit: int = 6) -> list:
    """Plain sentences for the first genes of a reading: the most confident new calls, never as facts."""
    out = []
    for gene, rows in list(shown.groupby("gene", sort=False))[:limit]:
        new = rows[rows["already known"] == ""].sort_values("confidence", ascending=False)
        known = rows[rows["already known"] != ""]
        parts = [f"{r['label class']}: probably {r['predicted']} ({r['how far to trust it']} at this "
                 f"confidence)" for _i, r in new.head(3).iterrows()]
        product = str(rows["product"].iloc[0]) if "product" in rows else ""
        name = f"{gene} ({product})" if product and product != "nan" else gene
        if not parts:
            text = f"{name}: every label shown is already known"
        else:
            text = f"{name} — " + "; ".join(parts)
        if len(known):
            right = int((known["predicted"] == known["already known"]).sum())
            text += (f". Of its {len(known)} known label{'s' if len(known) != 1 else ''}, the model, not "
                     f"shown {'them' if len(known) != 1 else 'it'}, gets {right} right")
        out.append(text + ".")
    return out
