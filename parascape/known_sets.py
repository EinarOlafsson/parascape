"""Known gene sets that must cluster together, and how well a partition keeps them together.

Positive controls for a clustering (annotation only, never features): the cytoplasmic ribosome and the
proteasome (KEGG), the inner membrane complex and glideosome, rhoptry and microneme proteins (product names),
apicoplast and mitochondrial ribosomal proteins (hyperLOPIT niche), and the cell-cycle phase sets.

"Kept together" is the share of within-set gene pairs placed in one cluster; it is read against the same share
after the cluster labels are permuted over the clustered genes (a size-matched null). One implementation for
the app, the benchmark scripts (cluster_all_normalisation.py) and the confounder supplement
(`parascape.confounders.known_biology`).
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

KEGG_LABELS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "interaction_labels",
                           "kegg_pathway_label.tsv")
PHASES = ("G1a", "G1b", "S", "M", "C")


def positive_controls(nodes: pd.DataFrame, min_genes: int = 5) -> dict:
    """{name: gene row indices} of the sets that must cluster together (sets with >= min_genes genes)."""
    prod = nodes["product"].astype(str).str.lower()
    niche = nodes["lopit_unified"].astype(str)
    kegg = pd.read_csv(KEGG_LABELS, sep="\t")
    kegg = kegg.set_index("gene_id")["label"].reindex(nodes["gene_id"].astype(str)).astype(str).to_numpy()
    ribo = prod.str.contains("ribosomal protein")
    sets = {
        "cytoplasmic ribosome": (kegg == "Ribosome (tgo03010)") & ~niche.isin(["apicoplast", "mitochondrion"]).to_numpy(),
        "proteasome": kegg == "Proteasome (tgo03050)",
        "IMC and glideosome": prod.str.contains(r"inner membrane complex|\bimc\d*\b|glideosome|gliding|gap4[05]|gap50|"
                                                r"myosin a\b|mlc1", regex=True).to_numpy(),
        "rhoptry": prod.str.contains(r"rhoptry|\brop\d+|\bron\d+", regex=True).to_numpy(),
        "microneme": prod.str.contains(r"microneme|\bmic\d+", regex=True).to_numpy(),
        "apicoplast ribosome": (ribo & (niche == "apicoplast")).to_numpy(),
        "mitochondrial ribosome": (ribo & (niche == "mitochondrion")).to_numpy(),
    }
    out = {k: np.flatnonzero(v) for k, v in sets.items() if np.sum(v) >= min_genes}
    if "cellcycle_phase" in nodes:
        for ph in PHASES:
            m = np.flatnonzero(nodes["cellcycle_phase"].astype(str).to_numpy() == ph)
            if len(m) >= min_genes:
                out[f"cell-cycle {ph}"] = m
    return out


def kept_together(part, idx) -> float:
    """Share of the pairs of clustered set members (part >= 0) that share a cluster; NaN under two members."""
    part = np.asarray(part)
    idx = np.asarray(idx)
    m = idx[part[idx] >= 0]
    if len(m) < 2:
        return np.nan
    c = np.bincount(part[m])
    return float((c * (c - 1)).sum() / (len(m) * (len(m) - 1)))


def permute(part, rng):
    """The partition with its labels permuted over the clustered genes (cluster sizes kept)."""
    out = np.array(part, copy=True)
    on = out >= 0
    out[on] = rng.permutation(out[on])
    return out


def control_scores(part, sets: dict, n_null: int = 30, seed: int = 0) -> list:
    """Per set: kept together, the mean over n_null permutations, their ratio, and one permuted partition scored
    the same way (a shuffled-genes reference)."""
    rng = np.random.default_rng(seed)
    nulls = [permute(part, rng) for _ in range(n_null)]
    rows = []
    for name, idx in sets.items():
        real = kept_together(part, idx)
        null = float(np.nanmean([kept_together(p, idx) for p in nulls]))
        sh = kept_together(nulls[0], idx)
        rows.append({"control": name, "genes": int(len(idx)), "kept_together": real, "null": null,
                     "ratio": real / null if null > 0 else np.nan, "shuffled_genes": sh,
                     "shuffled_ratio": sh / null if null > 0 else np.nan})
    return rows
