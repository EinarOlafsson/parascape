#!/usr/bin/env python3
"""How far back a gene can be traced: in which lineages an orthologue exists.

Einar, 2026-12-03: "lineage specificity should be another feature." The biology behind it is that
effectors are typically coccidia-restricted and fast-evolving, while the machinery that carries them
is ancient and shared far beyond the phylum. So a gene's phyletic reach is a candidate signal for the
distinction the map finds hardest, between a secreted protein and an exported one.

## One orthology, the one ParaScape already has

Nothing here computes a second orthology. Inside Coccidia the presence of an orthologue is ToxoDB's
own ortholog table, which is the OrthoMCL OG6 assignment -- the same assignment the `orthogroup`
column of the gene table carries -- projected onto the organisms ToxoDB holds. Beyond Coccidia it is
the OrthoMCL per-organism tables already in the dataset tree, joined on that same `orthogroup`.

## Both answers, because they are different questions

    lineage_depth            an ordered depth: how far back the gene can be traced
    lineage_in_*             the raw presence profile, one flag per lineage

A depth alone hides the genes that break the ladder: one with a Plasmodium orthologue and no
coccidian one is not the same animal as one found at every level, and only the profile shows it.

The ladder, and the depth each level gives:

    0  Toxoplasma gondii only        no orthologue in another species
    1  Sarcocystidae                 Hammondia, Neospora, Besnoitia, Sarcocystis, Cystoisospora
    2  Coccidia                      Eimeriidae: Eimeria, Cyclospora
    3  Apicomplexa beyond Coccidia   Plasmodium falciparum, Cryptosporidium parvum
    4  Eukaryota beyond Apicomplexa  Trypanosoma brucei

The step between Apicomplexa and eukaryotes broadly is NOT resolved: the organism spaces ParaScape
holds contain no alveolate outside Apicomplexa, so "eukaryotes broadly" rests on one outgroup. That
is said here rather than filled in with a guess.

## The columns

| column | what it is |
|---|---|
| `lineage_depth` | 0-4, the deepest level reached |
| `lineage_in_sarcocystidae` | an orthologue in a sarcocystid other than Toxoplasma |
| `lineage_in_eimeriidae` | an orthologue in Eimeria or Cyclospora |
| `lineage_in_apicomplexa_other` | an orthologue in Plasmodium or Cryptosporidium |
| `lineage_in_eukaryote_outgroup` | an orthologue in Trypanosoma brucei |
| `lineage_n_sarcocystidae_genomes` | how many sarcocystid genomes carry one |
| `lineage_n_eimeriidae_genomes` | how many eimeriid genomes carry one |
| `lineage_n_coccidia_genomes` | how many coccidian genomes carry one, in all |
| `lineage_n_lineages` | how many of the four levels are reached |
| `lineage_depth_name` | the depth in words: a record, never a feature |

Another strain of Toxoplasma gondii does not count as another lineage, which is why
`lineage_depth` 0 means the gene is known from this species alone.

## The circularity to keep in mind

A gene missing from other lineages may simply be harder to annotate or to sequence. The measured
correlations with gene length, low-complexity content and whether the gene has any measurement at
all are recorded in the analysis folder of 2026-12-03 and summarised in `CAVEAT`. Read lineage depth
as partly a statement about how well a gene is characterised, not purely about its evolution.

Built by `scripts/build_strain_lineage_features.py`; the release is in
`parascape/data/toxodb_strain_lineage_provenance.json`.
"""
from __future__ import annotations

import os

import pandas as pd

from .strain_divergence import provenance, release_note          # one provenance for both features

TABLE = "toxodb_lineage_breadth.tsv"

#: the numeric columns this adds to the gene table, in the order they are shown
COLUMNS = ("lineage_depth", "lineage_in_sarcocystidae", "lineage_in_eimeriidae",
           "lineage_in_apicomplexa_other", "lineage_in_eukaryote_outgroup",
           "lineage_n_sarcocystidae_genomes", "lineage_n_eimeriidae_genomes",
           "lineage_n_coccidia_genomes", "lineage_n_lineages")
#: the depth in words: a record, never a feature
TEXT_COLUMNS = ("lineage_depth_name",)
#: the depths, in words, in order
DEPTHS = ("Toxoplasma gondii only", "Sarcocystidae", "Coccidia", "Apicomplexa beyond Coccidia",
          "Eukaryota beyond Apicomplexa")
#: what a reader must be told along with the number
CAVEAT = ("Lineage depth is partly a statement about how well a gene is characterised: a "
          "lineage-restricted gene is also, on average, a shorter gene with less measured about it. "
          "The measured strength of that confounding is in the 2026-12-03 analysis folder.")


def lineage_breadth(base: str, resolve=None, log=print) -> pd.DataFrame:
    """Per-gene phyletic profile and ordered depth, indexed by resolved gene id."""
    path = os.path.join(base, "parascape", "data", TABLE)
    if not os.path.exists(path):
        return pd.DataFrame()
    d = pd.read_csv(path, sep="\t")
    if "gene_id" not in d.columns:
        return pd.DataFrame()
    genes = d["gene_id"].astype(str)
    if resolve is not None:
        genes = genes.map(lambda g: resolve(g) or g)
    keep = [c for c in COLUMNS + TEXT_COLUMNS if c in d.columns]
    out = d[keep].copy()
    for c in keep:
        if c in COLUMNS:
            out[c] = pd.to_numeric(out[c], errors="coerce")
    out.index = pd.Index(genes, name="gene_id")
    out = out.groupby(level=0).first()
    if "lineage_depth" in out.columns:
        spread = out["lineage_depth"].value_counts().sort_index()
        log("lineage breadth (OrthoMCL OG6 through ToxoDB and the organism tables): "
            + ", ".join(f"{DEPTHS[int(k)]} {v:,}" for k, v in spread.items()))
    return out


__all__ = ["lineage_breadth", "COLUMNS", "TEXT_COLUMNS", "DEPTHS", "CAVEAT", "TABLE",
           "provenance", "release_note"]
