"""RIP-seq / MeRIP / m5C-IP / eCLIP enrichment per gene (instruction 104, Einar 2026-11-30).

For each public Toxoplasma study that immunoprecipitated RNA (an RNA-binding protein, or an RNA modification) next to a
matched input, `scripts/rip/rip_merip_enrichment.py` quantifies both with salmon against ME49 and writes
log2((IP TPM + 1) / (input TPM + 1)) per gene, the median over the study's replicate pairs. `scripts/rip/build_rip_table.py`
ships that as `data/rip_merip/rip_merip_enrichment.parquet` (one `rip_<study>_<target>_<condition>` column each).

The columns are ENRICHMENT, not abundance: a high value says the gene's RNA was pulled down more than its input level
predicts. `specificity` asks whether that is real: do the genes the immunoprecipitated factor is known to bind score higher
than the same number of randomly chosen genes?
"""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

TABLE_DIR = "rip_merip"
TABLE = "rip_merip_enrichment.parquet"
COLUMNS_TSV = "rip_merip_columns.tsv"
BFD1 = "TGME49_200385"


def _root() -> str:
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", TABLE_DIR)


def column_name(study: str, target: str, condition: str) -> str:
    """Node column for one study x target x condition, e.g. `rip_PRJNA693180_m6A_bradyzoite`."""
    return "rip_" + re.sub(r"[^A-Za-z0-9]+", "_", f"{study}_{target}_{condition}").strip("_")


def columns() -> tuple:
    """The shipped column names, read from the column list (empty before the table is built)."""
    path = os.path.join(_root(), COLUMNS_TSV)
    return tuple(pd.read_csv(path, sep="\t")["column"]) if os.path.exists(path) else ()


def labels(base: str = "", log=print, resolve=None, root: str | None = None) -> pd.DataFrame:
    """Per-gene enrichment columns, indexed by gene id; joined by `build_graph.load_nodes`."""
    root = root or _root()
    path = os.path.join(root, TABLE)
    if not os.path.exists(path):
        log(f"RIP/MeRIP enrichment: no table at {root}; columns left out")
        return pd.DataFrame()
    t = pd.read_parquet(path).set_index("gene_id")
    if resolve is not None:
        t.index = pd.Index([resolve(g) or g for g in t.index], name="gene_id")
        t = t[~t.index.duplicated()]
    log(f"RIP/MeRIP enrichment: {t.shape[1]} columns, {int(t.notna().any(axis=1).sum()):,} genes")
    return t


def target_sets(nodes: pd.DataFrame) -> list:
    """Known-target tests: (column prefix, what the set is, genes). Sets come from other ParaScape columns or the papers.

    * BFD2 (= ROCY1) binds the BFD1 mRNA (Licon et al. 2023, Waldman et al. 2020): one gene, reported as a rank.
    * m6A MeRIP: genes whose m6A peaks were called by an independent study (`n_m6a_peaks`, GSE168155).
    * eIF4E1 / eIF4E2: the mRNAs of ribosomal proteins, the canonical cap-binding translation targets (an assumption
      stated here, not a result of those papers: their target lists are not in the local record).
    """
    ids = pd.Index(nodes.index if nodes.index.name == "gene_id" else nodes["gene_id"].astype(str))
    nodes = nodes.set_index(ids) if nodes.index is not ids else nodes
    prod = nodes["product"].fillna("") if "product" in nodes else pd.Series("", index=ids)
    m6a = set(nodes.index[nodes["n_m6a_peaks"].notna()]) if "n_m6a_peaks" in nodes else set()
    ribo = set(nodes.index[prod.str.contains(r"ribosomal protein", case=False)])
    return [("rip_PRJNA926983", "BFD1 mRNA (BFD2 target)", {BFD1}),
            ("rip_PRJNA873055", "BFD1 mRNA (ROCY1 = BFD2 target)", {BFD1}),
            ("rip_PRJNA693180", "genes with m6A peaks (GSE168155)", m6a),
            ("rip_PRJNA1017398", "ribosomal-protein mRNAs", ribo)]


def specificity(table: pd.DataFrame, nodes: pd.DataFrame, n_shuffle: int = 2000, seed: int = 0) -> pd.DataFrame:
    """Do known targets score higher than random genes? One row per (column, target set).

    `mean_target` = mean enrichment of the target genes; `null_mean` / `null_sd` = the same statistic over `n_shuffle`
    random gene sets of equal size drawn from the genes the column measured (the shuffled-gene null);
    `z` = (mean_target - null_mean) / null_sd; `p` = fraction of shuffles >= the target mean (add-one);
    `auc` = probability a target gene outranks a non-target gene. Single-gene sets report `z` and `p` as the gene's rank.
    Fold over the shuffled null (Einar: "the null is the shuffled set; divide by it"): `top10_target` = share of the
    targets in the column's top 10 % of genes, `top10_null` = the same share averaged over the shuffles (with its 2.5 and
    97.5 % shuffle quantiles), `fold_top10` = top10_target / top10_null. `percentile` = mean percentile rank of the targets
    (50 = random), the readable number for a one-gene set.
    """
    rng = np.random.default_rng(seed)
    rows = []
    for prefix, what, genes in target_sets(nodes):
        for col in [c for c in table.columns if c.startswith(prefix)]:
            v = table[col].dropna()
            hit = v.index.isin(list(genes))
            k = int(hit.sum())
            if k == 0 or k == len(v):
                continue
            x = v.to_numpy(dtype=float)
            obs = x[hit].mean()
            idx = rng.random((n_shuffle, len(x))).argpartition(k, axis=1)[:, :k] if len(x) * n_shuffle < 5e7 else None
            if idx is None:
                idx = np.array([rng.choice(len(x), k, replace=False) for _ in range(n_shuffle)])
            null = x[idx].mean(axis=1)
            ranks = pd.Series(x).rank().to_numpy()
            auc = (ranks[hit].sum() - k * (k + 1) / 2) / (k * (len(x) - k))
            top = ranks > 0.9 * len(x)
            top_null = top[idx].mean(axis=1)
            rows.append({"column": col, "target_set": what, "n_targets": k, "n_genes": len(x), "mean_target": obs,
                         "null_mean": null.mean(), "null_sd": null.std(), "z": (obs - null.mean()) / null.std(),
                         "p": (1 + (null >= obs).sum()) / (n_shuffle + 1), "auc": auc,
                         "top10_target": top[hit].mean(), "top10_null": top_null.mean(),
                         "top10_null_lo": np.quantile(top_null, 0.025), "top10_null_hi": np.quantile(top_null, 0.975),
                         "fold_top10": top[hit].mean() / top_null.mean(),
                         "percentile": 100 * ranks[hit].mean() / len(x)})
    return pd.DataFrame(rows)
