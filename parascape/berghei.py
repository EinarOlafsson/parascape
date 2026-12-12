"""*P. berghei* as a species of its own: the orthologue bridge and the Toxoplasma comparison (item 138).

Einar, 2026-12-12: "why do you compare to p.f. Most studies are on berghei right?" The paper figures
compared Toxoplasma with *P. falciparum* alone, because falciparum has the omics and the only
Plasmodium hyperLOPIT map. Most malaria GENETICS, though, is done in *P. berghei*: PlasmoGEM scores
knockouts through the whole life cycle, and the single-gene literature of the rodent parasites is a
corpus of its own (`data/literature_affinage_pb/`, read under
`scripts/literature_affinage/READING_RULES_PB.md`). This module is the bridge that makes the
comparison possible, and the two scores the figure panel shows.

## The bridge

`bridge()` joins *P. berghei* genes to a target space through OrthoMCL orthogroups -- the same
release 6.21 groups file every other orthology bridge in ParaScape uses (dataset `orthomcl_groups`;
`parascape.fitness_inference.berghei_to_falciparum` reads it the same way), and NOT PlasmoDB, whose
ortholog tables now sit behind a login (`veupathdb-downloads-gone`). The Toxoplasma and falciparum
node tables already carry their orthogroup, so only the berghei side is read from the file.

A pair is `one_to_one` when its orthogroup holds exactly one gene of each species. Everything that
transfers a label uses those only: a group with paralogues on either side names no single
orthologue, and picking one would be a guess dressed as a mapping. Counts on release 6.21:
4,945 berghei genes, 2,217 one-to-one with *T. gondii* (of 3,371 pairs) and 3,640 with
*P. falciparum* -- the same 3,640 the fitness matrix of item 135 found, and that mapping agreed with
the pairing the PlasmoGEM consortium publishes itself (Spearman 0.999).

## What a transferred label claims, and the weights

A berghei measurement carried onto another species is evidence about the ORTHOLOGUE. Each
transferred row records the item-134 ordered distance class of berghei from the target space and the
weight of that class -- `rodent-infecting Plasmodium` (0.4) for *P. falciparum* and `outside
Plasmodium` (0.2) for *T. gondii* -- the same classes
`scripts/literature_affinage/stage3_tables.py`, `parascape.fitness_inference.DISTANCE_WEIGHT` and
`parascape.computational_validation.CROSS_GENUS_WEIGHT` already use. The weight is RECORDED and
applied nowhere by default: a weighted score is reported beside the unweighted one, and which to
believe is for a benchmark to decide.

## The two comparisons of the figure panel

1. `compare_places`: a Toxoplasma place call (hyperLOPIT niche or the compartment its own papers
   show) against the compartment the *P. berghei* literature shows for the orthologue. Agreement is
   the shared-organelle rule of `computational_validation.places`, so the rodent niches and the
   Toxoplasma ones are compared in one vocabulary, and each group is reported beside the same
   comparison with the berghei labels shuffled among the same genes.
2. `fitness_concordance`: the Toxoplasma CRISPR fitness score of a gene against the PlasmoGEM
   blood-stage class of the one-to-one orthologue. Two readings, both against a shuffled baseline:
   the median fitness per PlasmoGEM class, and the concordance of the two calls once the Toxoplasma
   score is cut at its own published threshold for "required" -- so the question is whether a gene
   the mouse parasite cannot lose is also a gene the tachyzoite cannot lose.

Nothing here applies a weight silently, nothing merges contexts, and every number comes with the
shuffled baseline of the same genes (`enrichment-baseline-is-the-shuffled-null`).
"""
from __future__ import annotations

import gzip
import os

import numpy as np
import pandas as pd

from . import computational_validation as CV

#: OrthoMCL four-letter abbreviation of each space in the groups file.
ORTHOMCL = {"Pb": "pber", "Pf": "pfal", "Tg": "tgon"}

#: The item-134 distance class of *P. berghei* read from each target space, and its weight. The
#: falciparum arm calls the rodent parasites `rodent-infecting Plasmodium` (0.4); from Toxoplasma
#: every Plasmodium is `outside Plasmodium` (0.2).
DISTANCE = {"Pf": ("rodent-infecting Plasmodium", 0.4), "Tg": ("outside Plasmodium", 0.2)}

#: The Toxoplasma fitness score below which the genome-wide CRISPR screen calls a gene required
#: (Sidik et al., Cell 2016: a phenotype score under -2 is the paper threshold for a fitness-conferring
#: gene). Used only to turn a continuous score into a two-class call for the concordance.
REQUIRED_BELOW = -2.0

#: Shuffles behind every baseline, and the seed that fixes them.
SHUFFLES, SEED = 1000, 0


def orthogroups(groups_path: str, abbrev: str = "pber", prefix: str = "") -> pd.DataFrame:
    """gene_id, orthogroup for one species of the OrthoMCL groups file.

    `prefix` keeps only ids starting with it, which is how a species with several id forms in one
    release is held to its canonical one."""
    tag = abbrev + "|"
    rows = []
    opener = gzip.open if str(groups_path).endswith(".gz") else open
    with opener(groups_path, "rt") as fh:
        for line in fh:
            group, _, rest = line.partition(":")
            if tag not in rest:
                continue
            for member in rest.split():
                if member.startswith(tag):
                    gene = member[len(tag):]
                    if not prefix or gene.startswith(prefix):
                        rows.append((gene, group.strip()))
    return pd.DataFrame(rows, columns=["gene_id", "orthogroup"]).drop_duplicates()


def bridge(groups_path: str, nodes: pd.DataFrame, space: str = "Tg") -> pd.DataFrame:
    """*P. berghei* genes joined to one space: pb, gene_id, orthogroup, one_to_one, distance, weight.

    `nodes` is that space's node table (gene_id, orthogroup). The weight is the item-134 class weight
    for one-to-one pairs and that weight divided by the larger side of the group otherwise, so a
    family counts once -- the rule `computational_validation.orthology_pairs` uses."""
    distance, weight = DISTANCE[space]
    pb = orthogroups(groups_path, ORTHOMCL["Pb"], prefix="PBANKA_")
    other = nodes[["gene_id", "orthogroup"]].dropna().astype(str).drop_duplicates()
    j = pb.merge(other, on="orthogroup", suffixes=("_pb", ""))
    npb = j.groupby("orthogroup")["gene_id_pb"].transform("nunique")
    nother = j.groupby("orthogroup")["gene_id"].transform("nunique")
    one_to_one = (npb == 1) & (nother == 1)
    return pd.DataFrame({"pb": j["gene_id_pb"].to_numpy(), "gene_id": j["gene_id"].to_numpy(),
                         "orthogroup": j["orthogroup"].to_numpy(), "one_to_one": one_to_one.to_numpy(),
                         "distance_class": distance,
                         "weight": np.where(one_to_one, weight,
                                            weight / np.maximum(npb, nother)).astype(float)})


def berghei_places(contexts: pd.DataFrame, direct_only: bool = False) -> pd.DataFrame:
    """Per *P. berghei* gene: the compartments the rodent-malaria literature shows, and its weight.

    `contexts` is `literature_gene_contexts.parquet` of the berghei arm -- one row per gene AND
    context, which is why the compartments of a gene measured in several stages are joined rather
    than one of them chosen (item 134: contexts are never merged, and a disagreement between them is
    a disagreement, not an error). `direct_only` keeps the findings measured in the reference line
    ANKA."""
    c = contexts.copy()
    c = c[c["lit_compartment"].astype(str).str.strip().ne("")]
    if direct_only and "evidence_type" in c:
        c = c[c["evidence_type"].astype(str).eq("direct")]
    if c.empty:
        return pd.DataFrame(columns=["gene_id", "place", "contexts", "weight"])
    g = c.groupby(c["gene_id"].astype(str))
    out = pd.DataFrame({"place": g["lit_compartment"].agg(lambda s: " | ".join(sorted(set(map(str, s))))),
                        "contexts": g.size(),
                        "weight": g["orthology_weight"].max() if "orthology_weight" in c else 1.0})
    return out.rename_axis("gene_id").reset_index()


def _shuffled(right: np.ndarray, calls: np.ndarray, truths: np.ndarray, shuffles: int, seed: int) -> dict:
    """The share right, its Wilson interval, and the same share with the truths shuffled."""
    rng = np.random.default_rng(seed)
    share = float(np.mean(right)) if len(right) else np.nan
    draws = np.array([np.mean([CV.same_place(a, b) for a, b in zip(calls, rng.permutation(truths))])
                      for _ in range(shuffles)]) if len(right) else np.array([np.nan])
    lo, hi = CV.wilson(int(np.sum(right)), len(right))
    return {"n": int(len(right)), "right": int(np.sum(right)), "share": share, "lo": lo, "hi": hi,
            "shuffled": float(np.nanmean(draws)), "shuffled_lo": float(np.nanquantile(draws, 0.025)),
            "shuffled_hi": float(np.nanquantile(draws, 0.975)),
            "p_shuffled": float(((draws >= share).sum() + 1) / (len(draws) + 1))}


def compare_places(calls: pd.DataFrame, pb_places: pd.DataFrame, pairs: pd.DataFrame,
                   one_to_one: bool = True, source_col: str = "pb", shuffles: int = SHUFFLES,
                   seed: int = SEED) -> pd.DataFrame:
    """Toxoplasma place calls against the *P. berghei* literature compartment of the orthologue.

    `calls`: gene_id, label, value (and `status` when the caller separates established from
    proposed). `pb_places`: `berghei_places` output. `pairs`: `bridge` output, whose source column is
    named by `source_col` -- so the SAME comparison runs against another species by passing that
    species pair table (`computational_validation.orthology_pairs` with its column named here), which
    is what the figure panel does to put *P. falciparum* and *P. berghei* side by side. One row per label and
    status group: how many calls the berghei labels test, the share that share an organelle group,
    the Wilson interval, the same share with the berghei labels shuffled among those genes, and the
    weighted share (each call weighted by the item-134 weight of the pair it crossed)."""
    p = pairs[pairs["one_to_one"].astype(bool)] if one_to_one else pairs
    truth = pb_places.rename(columns={"gene_id": source_col, "place": "pb_place", "weight": "pb_weight"})
    m = p.merge(truth, on=source_col).merge(calls.assign(gene_id=calls["gene_id"].astype(str)), on="gene_id")
    if m.empty:
        return pd.DataFrame()
    m["right"] = [CV.same_place(v, t) for v, t in zip(m["value"], m["pb_place"])]
    m["pair_weight"] = m["weight"] * m.get("pb_weight", 1.0)
    keys = ["label"] + (["status"] if "status" in m else [])
    rows = []
    for key, part in m.groupby(keys, dropna=False):
        stat = _shuffled(part["right"].to_numpy(), part["value"].to_numpy(object),
                         part["pb_place"].to_numpy(object), shuffles, seed)
        named = dict(zip(keys, key if isinstance(key, tuple) else (key,)))
        rows.append({**named, "genes": int(part["gene_id"].nunique()), **stat,
                     "weighted_share": float(np.average(part["right"], weights=part["pair_weight"])),
                     "mean_weight": float(part["pair_weight"].mean())})
    return pd.DataFrame(rows)


def fitness_concordance(tg_fitness: pd.DataFrame, plasmogem: pd.DataFrame, pairs: pd.DataFrame,
                        column: str = "fit_invitro_hff", required_below: float = REQUIRED_BELOW,
                        shuffles: int = SHUFFLES, seed: int = SEED) -> tuple:
    """Toxoplasma CRISPR fitness against the PlasmoGEM blood-stage class of the 1:1 orthologue.

    `tg_fitness`: gene_id and the fitness column. `plasmogem`: the long label table (gene_id = the
    berghei gene, step, phenotype) or any frame with `gene_id`, `step` and `phenotype`. Returns
    (per-class table, concordance table). The per-class table gives the Toxoplasma fitness
    distribution of each PlasmoGEM class -- median, quartiles and the standard deviation, so a panel
    can draw dispersion on every value (house style) -- beside the median of the same genes with the
    classes shuffled. The concordance table cuts the Toxoplasma score at `required_below` and asks
    how often the two species agree that a gene is required, against the same agreement with the
    classes shuffled."""
    pg = plasmogem[plasmogem["step"].eq("blood") & plasmogem["phenotype"].notna()]
    pg = pg[pg["space"].eq("Pb")] if "space" in pg else pg
    pg = pg[["gene_id", "phenotype"]].rename(columns={"gene_id": "pb", "phenotype": "pb_class"})
    p = pairs[pairs["one_to_one"].astype(bool)][["pb", "gene_id", "weight"]]
    f = tg_fitness[["gene_id", column]].dropna()
    f["gene_id"] = f["gene_id"].astype(str)
    m = p.merge(pg, on="pb").merge(f, on="gene_id").drop_duplicates(["pb", "gene_id"])
    if m.empty:
        return pd.DataFrame(), pd.DataFrame()
    rng = np.random.default_rng(seed)
    values = m[column].to_numpy(float)
    classes = m["pb_class"].to_numpy(object)
    draws = {c: [] for c in np.unique(classes)}
    for _ in range(shuffles):
        mixed = rng.permutation(classes)
        for c in draws:
            draws[c].append(float(np.median(values[mixed == c])))
    rows = []
    for c in sorted(draws):
        v = values[classes == c]
        rows.append({"plasmogem_class": c, "genes": int(len(v)), "median": float(np.median(v)),
                     "q1": float(np.quantile(v, 0.25)), "q3": float(np.quantile(v, 0.75)),
                     "mean": float(np.mean(v)), "sd": float(np.std(v, ddof=1)) if len(v) > 1 else np.nan,
                     "shuffled_median": float(np.mean(draws[c])),
                     "shuffled_lo": float(np.quantile(draws[c], 0.025)),
                     "shuffled_hi": float(np.quantile(draws[c], 0.975)),
                     "share_required_in_toxo": float(np.mean(v < required_below))})
    per_class = pd.DataFrame(rows)

    tg_required = values < required_below
    pb_required = classes == "essential"
    agree = tg_required == pb_required
    rng = np.random.default_rng(seed)
    fl = np.array([float(np.mean(tg_required == rng.permutation(pb_required))) for _ in range(shuffles)])
    lo, hi = CV.wilson(int(agree.sum()), len(agree))
    conc = pd.DataFrame([{
        "genes": int(len(agree)), "agree": int(agree.sum()), "share": float(agree.mean()),
        "lo": lo, "hi": hi, "shuffled": float(fl.mean()),
        "shuffled_lo": float(np.quantile(fl, 0.025)), "shuffled_hi": float(np.quantile(fl, 0.975)),
        "p_shuffled": float(((fl >= agree.mean()).sum() + 1) / (len(fl) + 1)),
        "both_required": int(np.sum(tg_required & pb_required)),
        "toxo_only": int(np.sum(tg_required & ~pb_required)),
        "berghei_only": int(np.sum(~tg_required & pb_required)),
        "neither": int(np.sum(~tg_required & ~pb_required)),
        "weighted_share": float(np.average(agree, weights=m["weight"].to_numpy(float))),
        "fitness_column": column, "required_below": required_below}])
    return per_class, conc


def default_groups_path() -> str:
    """Where the release build keeps the OrthoMCL groups file, when it is there."""
    for path in ("/media/carruthers/mnt2/parascape/labels/raw/groups_OrthoMCL-6.21.txt.gz",):
        if os.path.exists(path):
            return path
    return ""
