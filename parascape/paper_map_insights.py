#!/usr/bin/env python3
"""Biological read-outs of the gene map and of the label benchmark, for paper Figures 1 and 2 (item 137).

Einar 2026-12-11: every main-figure panel must carry a biological conclusion, and every number must come
from a ParaScape module. The figure scripts only load files and draw; the arithmetic is here:

* :func:`neighbour_same_share` -- do proteins of one hyperLOPIT compartment sit next to each other on the
  map more often than the same labels shuffled among the localised proteins?
* :func:`share_by_bins` -- the share of uncharacterised genes per bin of how many proteomes detect them.
* :func:`cluster_of_group` / :func:`driver_matrix` -- which kind of evidence separates the cluster that holds
  most proteins of each compartment from the rest of the genome.
* :func:`most_cited_examples` -- the most-cited named proteins of each compartment and the compartment
  probabilities the label model gave them while their gene family was hidden (chosen by citations, not by
  whether they were recovered, so misses are shown too).
* :func:`integration_only_counts` -- known genes recovered at certainty >= 0.8 that no model trained on one
  data type reaches (same rule as :func:`parascape.inference_findings.integration_only`).
* :func:`benchmark_summary` / :func:`pooled_reliability` -- seed summaries of the held-out benchmark and the
  calibration curve pooled over label types.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

#: hyperLOPIT coarse niche (Barylyuk et al. 2020, as in `lopit_markers_coarse.tsv`) -> figure group.
#: Seven groups get a colour; the rest are drawn as "other localised".
FIGURE_GROUP = {
    "rhoptries": "secretory organelles", "micronemes": "secretory organelles",
    "dense granules": "secretory organelles",
    "ribosome": "ribosome",
    "nucleus": "nucleus",
    "mitochondrion": "mitochondrion",
    "apicoplast": "apicoplast",
    "ER": "ER and Golgi", "Golgi": "ER and Golgi", "endomembrane vesicles": "ER and Golgi",
    "IMC": "pellicle", "plasma membrane": "pellicle", "apical": "pellicle",
    "tubulin cytoskeleton": "pellicle",
    "cytosol": "other localised", "proteasome": "other localised",
}
GROUP_ORDER = ["secretory organelles", "ribosome", "nucleus", "mitochondrion", "apicoplast", "ER and Golgi",
               "pellicle", "other localised"]

#: compartments of the example heatmap (finer than the map groups: the secretory organelles apart)
EXAMPLE_GROUP = {
    "rhoptries": "rhoptries", "micronemes": "micronemes", "dense granules": "dense granules",
    "ribosome": "ribosome", "nucleus": "nucleus", "mitochondrion": "mitochondrion", "apicoplast": "apicoplast",
    "ER": "ER and Golgi", "Golgi": "ER and Golgi", "endomembrane vesicles": "ER and Golgi",
    "IMC": "pellicle", "plasma membrane": "pellicle", "apical": "pellicle", "tubulin cytoskeleton": "pellicle",
    "cytosol": "cytosol", "proteasome": "cytosol",
}
EXAMPLE_ORDER = ["rhoptries", "micronemes", "dense granules", "pellicle", "apicoplast", "mitochondrion",
                 "ER and Golgi", "nucleus", "ribosome", "cytosol"]

#: views of `cluster_all` drivers -> evidence kind (columns of the driver heatmap)
VIEW_GROUP = {
    "rna_centred": "RNA-seq", "rna_contrasts": "RNA-seq",
    "translation": "ribosome profiling",
    "protein_abundance": "protein abundance",
    "modification": "modifications",
    "interaction": "interactions",
    "structure_computed": "structure", "structure_measured": "structure", "3di": "structure",
    "secondary_structure": "structure",
    "sequence": "sequence", "esm": "sequence", "domain": "sequence",
    "conservation": "conservation",
}
VIEW_ORDER = ["RNA-seq", "ribosome profiling", "protein abundance", "modifications", "interactions",
              "structure", "sequence", "conservation"]


def neighbour_same_share(xy, groups, k: int = 5, n_shuffle: int = 200, seed: int = 0) -> pd.DataFrame:
    """Per group: mean share of each member's k nearest LABELLED neighbours (on the map) in the same group,
    against the same share with the group labels permuted among the labelled genes (`n_shuffle` times).

    Returns group, members, observed, shuffled (mean of permutations), shuffled_hi (97.5th percentile),
    fold (observed / shuffled) and p (share of permutations reaching the observed value, +1 corrected)."""
    from sklearn.neighbors import NearestNeighbors
    X = np.asarray(xy, float)
    g = np.asarray(groups, object)
    if len(X) <= k:
        raise ValueError("need more labelled genes than neighbours")
    _, j = NearestNeighbors(n_neighbors=k + 1).fit(X).kneighbors(X)
    j = j[:, 1:]

    def per_group(lab):
        same = (lab[j] == lab[:, None]).mean(1)
        return pd.Series(same).groupby(lab).mean()

    obs = per_group(g)
    rng = np.random.default_rng(seed)
    perm = pd.concat([per_group(rng.permutation(g)) for _ in range(n_shuffle)], axis=1).reindex(obs.index)
    out = pd.DataFrame({"group": obs.index, "members": pd.Series(g).value_counts().reindex(obs.index).values,
                        "observed": obs.values, "shuffled": perm.mean(axis=1).values,
                        "shuffled_hi": perm.quantile(0.975, axis=1).values})
    out["fold"] = out["observed"] / out["shuffled"]
    out["p"] = [(1 + (perm.loc[r].values >= obs[r]).sum()) / (1 + n_shuffle) for r in obs.index]
    return out.reset_index(drop=True)


def share_by_bins(flag, values, edges, labels=None) -> pd.DataFrame:
    """Share of `flag` (e.g. uncharacterised) per bin of `values` (e.g. proteomes detecting the protein).
    Bins are right-closed: (edges[i], edges[i+1]]. Returns bin, genes, flagged, share."""
    f = pd.Series(np.asarray(flag, bool))
    v = pd.Series(np.asarray(values, float))
    b = pd.cut(v, edges, labels=labels)
    t = pd.DataFrame({"bin": b, "f": f}).dropna(subset=["bin"])
    out = t.groupby("bin", observed=False)["f"].agg(genes="size", flagged="sum").reset_index()
    out["share"] = out["flagged"] / out["genes"].where(out["genes"] > 0)
    return out


def cluster_of_group(clusters: pd.Series, groups: pd.Series) -> pd.DataFrame:
    """For each group: the cluster that holds most of its labelled members, how many, and its share.
    `clusters` and `groups` are indexed by gene."""
    d = pd.DataFrame({"cluster": clusters, "group": groups}).dropna()
    rows = []
    for grp, sub in d.groupby("group"):
        vc = sub["cluster"].value_counts()
        rows.append({"group": grp, "cluster": int(vc.index[0]), "members_in_cluster": int(vc.iloc[0]),
                     "members": len(sub), "share": vc.iloc[0] / len(sub)})
    return pd.DataFrame(rows)


def driver_matrix(drivers: pd.DataFrame, rows: dict, view_group: dict = VIEW_GROUP, value: str = "separation",
                  order=VIEW_ORDER) -> pd.DataFrame:
    """Rows (name -> cluster) x evidence kind: the largest `value` (cluster_all drivers: distance of the cluster
    mean from the rest of the genome in that view) over the views of each kind."""
    d = drivers.copy()
    d["kind"] = d["view"].map(view_group)
    d = d.dropna(subset=["kind"])
    m = d.groupby(["cluster", "kind"])[value].max().unstack()
    out = pd.DataFrame({name: m.loc[c] if c in m.index else pd.Series(dtype=float) for name, c in rows.items()}).T
    return out.reindex(columns=[c for c in order if c in out.columns])


def most_cited_examples(proba: pd.DataFrame, fine_to_group: dict, names: pd.Series, citations: pd.Series,
                        known_group: pd.Series, per_group: int = 2, order=None) -> pd.DataFrame:
    """The `per_group` most-cited NAMED known proteins of each group, with the model probability summed per
    group. `proba`: gene_id-indexed class probabilities (fine classes as columns); `fine_to_group`: fine
    class -> group; `known_group`: the group of each known gene. Ties broken by gene id.

    Returns gene_id, name, citations, known, predicted, p_known, then one column per group."""
    cls = [c for c in proba.columns if c in fine_to_group]
    P = proba[cls].T.groupby(pd.Series(fine_to_group).reindex(cls).values).sum().T
    groups = order or list(dict.fromkeys(pd.Series(fine_to_group).values))
    P = P.reindex(columns=groups).fillna(0.0)
    nm = names.reindex(P.index)
    ok = nm.notna() & ~nm.astype(str).isin(["", "N/A", "nan", "None"]) & known_group.reindex(P.index).notna()
    t = pd.DataFrame({"name": nm[ok], "citations": citations.reindex(P.index[ok]).fillna(0).astype(int),
                      "known": known_group.reindex(P.index[ok])})
    t = t.rename_axis("gene_id").reset_index().sort_values(["citations", "gene_id"], ascending=[False, True])
    pick = t.groupby("known", sort=False).head(per_group)
    pick["known"] = pd.Categorical(pick["known"], groups, ordered=True)
    pick = pick.sort_values(["known", "citations"], ascending=[True, False])
    pr = P.loc[pick["gene_id"]]
    pick["predicted"] = pr.idxmax(axis=1).values
    pick["p_known"] = [pr.loc[g, k] for g, k in zip(pick["gene_id"], pick["known"].astype(str))]
    pick["known"] = pick["known"].astype(str)
    return pd.concat([pick.reset_index(drop=True), pr.reset_index(drop=True)], axis=1)


def integration_only_counts(calls: pd.DataFrame, single_cols, min_all: float = 0.8,
                            max_single: float = 0.5) -> pd.DataFrame:
    """Known genes (column `known` not null) per label: how many the integrated model calls right at
    certainty >= `min_all` (`conf_all`), and how many of those no single-type model gives >= `max_single` on
    the same value (NaN counts as below), i.e. recovered only by merging data. For a right call the value is
    the known one, so the single-type certainty is the certainty on the truth."""
    from parascape.inference_findings import integration_only
    d = calls[calls["known"].notna()].copy()
    d["right"] = d["predicted"].astype(str) == d["known"].astype(str)
    conf = d["conf_all"].to_numpy(float)
    single = d[list(single_cols)]
    only = integration_only(conf, single, min_all=min_all, max_single=max_single)
    best = np.nanmax(np.where(np.isnan(single.to_numpy(float)), -1.0, single.to_numpy(float)), axis=1)
    d["confident_right"] = d["right"] & (conf >= min_all)
    d["integration_only"] = d["confident_right"] & only
    d["single_confident"] = d["confident_right"] & (best >= min_all)
    g = d.groupby("label")
    out = pd.DataFrame({"known": g.size(), "right": g["right"].sum(), "confident_right": g["confident_right"].sum(),
                        "single_confident": g["single_confident"].sum(),
                        "integration_only": g["integration_only"].sum()})
    out["between"] = out["confident_right"] - out["single_confident"] - out["integration_only"]
    return out.reset_index()


def benchmark_summary(scores: pd.DataFrame, split: str, labels, methods) -> pd.DataFrame:
    """AUPRC per label x method on one split: mean, sd, worst seed, seeds and the per-seed values."""
    s = scores[(scores["split"] == split) & scores["label"].isin(labels) & scores["method"].isin(methods)]
    rows = []
    for (lab, m), g in s.groupby(["label", "method"]):
        v = g.sort_values("seed")["auprc"].to_numpy(float)
        rows.append({"label": lab, "method": m, "mean": v.mean(), "sd": v.std(ddof=1) if len(v) > 1 else np.nan,
                     "worst": v.min(), "seeds": len(v), "values": ";".join(f"{x:.4f}" for x in v),
                     "chance": g["chance"].iloc[0], "n_test": int(g["n_test"].iloc[0])})
    return pd.DataFrame(rows)


def pooled_reliability(rel: pd.DataFrame, score: str = "p_correct") -> pd.DataFrame:
    """Calibration pooled over label types: per control and certainty bin, gene-weighted mean stated certainty
    (`predicted`) and observed share right (`observed`)."""
    r = rel[rel["score"] == score].copy()
    r["pw"] = r["predicted"] * r["genes"]
    r["ow"] = r["observed"] * r["genes"]
    g = r.groupby(["control", "bin"], sort=False)[["genes", "pw", "ow"]].sum().reset_index()
    g["predicted"] = g["pw"] / g["genes"]
    g["observed"] = g["ow"] / g["genes"]
    return g.drop(columns=["pw", "ow"])


def neighbourhood_composition(clusters: pd.Series, rows: dict, uncharacterised: pd.Series,
                              stage_up: pd.Series | None = None) -> pd.DataFrame:
    """Per named neighbourhood (name -> cluster): genes, uncharacterised and characterised counts, and the
    share of measured genes flagged in `stage_up` (e.g. up in the cat enteroepithelial stages; NaN = not
    measured). All series are indexed by gene."""
    out = []
    for name, c in rows.items():
        g = clusters.index[clusters == c]
        u = uncharacterised.reindex(g).fillna(False).astype(bool)
        r = {"row": name, "cluster": int(c), "genes": len(g), "uncharacterised": int(u.sum()),
             "characterised": int((~u).sum())}
        if stage_up is not None:
            s = stage_up.reindex(g).dropna().astype(bool)
            r.update({"stage_measured": len(s), "stage_up": int(s.sum()),
                      "stage_up_share": s.mean() if len(s) else np.nan})
        out.append(r)
    return pd.DataFrame(out)
