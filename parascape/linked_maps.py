"""Two maps open side by side, kept in step: a selection in one highlights its counterparts in the other.

Instruction 53, Phase 2; Einar, 2026-11-30: "Keep source open". Opening another species leaves the first
window open, and the two are linked: selecting genes in one window highlights, in the other, every gene
that answers to them there. "Answers to" depends on which two maps are linked, and the rule is named on
screen every time, because a highlight with no stated rule looks like a measurement:

| from -> to | rule |
|---|---|
| the same space, another lens | the same genes |
| Toxoplasma <-> Plasmodium | same OrthoMCL orthogroup (`orthogroup` in both node tables) |
| host proteins <-> host genes of one species | the protein-gene link table of its gene pack (`host_links`) |
| mouse genes <-> human genes | `human_ortholog` of the mouse gene table (a human symbol), matched to `gene_name` |
| anything else | none: the dock says the two maps have no link, and nothing is highlighted |

Every rule is the union rule of `host_links`: everything a selected gene names is highlighted, never one
chosen partner, and a selected gene that names nothing is counted. Nothing numeric travels; only which
rows are highlighted. The highlight never replaces the selection or gate of the other window.
"""
from __future__ import annotations

import pandas as pd

from . import host_links
from .organisms import FALCIPARUM, HUMAN, MOUSE, TOXOPLASMA

#: Parasite space codes whose node tables carry `orthogroup`.
PARASITES = (TOXOPLASMA, FALCIPARUM)

#: Plain names for the maps, used in the sentence the dock shows.
NAMES = {TOXOPLASMA: "Toxoplasma", FALCIPARUM: "Plasmodium", HUMAN: "human genes", MOUSE: "mouse genes",
         HUMAN + "P": "human proteins", MOUSE + "P": "mouse proteins"}


def _pairs(a, b) -> pd.DataFrame:
    return pd.DataFrame({"a": pd.Series(a, dtype=object).astype(str),
                         "b": pd.Series(b, dtype=object).astype(str)})


def rule(src_code: str, dst_code: str) -> str:
    """The rule that links two maps, in words; "" when they are not linked by anything."""
    if src_code == dst_code:
        return "the same genes (the same space through another lens)"
    if {src_code, dst_code} <= set(PARASITES):
        return "shared OrthoMCL orthogroup"
    if host_links.GENE_OF_PROTEIN.get(src_code) == dst_code or host_links.PROTEIN_OF_GENE.get(src_code) == dst_code:
        return "the protein-gene links of the gene pack"
    if {src_code, dst_code} == {"Hs", "Mm"}:
        return "human-mouse orthology (the human_ortholog symbol of the mouse table, matched to human gene names)"
    return ""


def counterparts(src_code: str, src_nodes: pd.DataFrame, ids, dst_code: str,
                 dst_nodes: pd.DataFrame) -> host_links.Carried:
    """What a selection of `ids` in the `src_code` map answers to in the `dst_code` map.

    Returns a `host_links.Carried`: `ids` to highlight on the other side, `unresolved` for the selected
    genes that name nothing there, and a one-sentence `summary()`. Raises KeyError when the two maps
    have no link at all, so a caller can say so instead of showing an empty highlight as a result.
    """
    asked = [str(i) for i in ids]
    direction = f"from {NAMES.get(src_code, src_code)} to {NAMES.get(dst_code, dst_code)}"
    if src_code == dst_code:
        table = _pairs(src_nodes["gene_id"], src_nodes["gene_id"])
    elif {src_code, dst_code} <= set(PARASITES):
        a = src_nodes[["gene_id", "orthogroup"]].dropna()
        b = dst_nodes[["gene_id", "orthogroup"]].dropna()
        joined = a.merge(b, on="orthogroup", suffixes=("_a", "_b"))
        table = _pairs(joined["gene_id_a"], joined["gene_id_b"])
    elif src_code in host_links.GENE_OF_PROTEIN and host_links.GENE_OF_PROTEIN[src_code] == dst_code:
        return host_links.genes_of(dst_code, asked)
    elif src_code in host_links.PROTEIN_OF_GENE and host_links.PROTEIN_OF_GENE[src_code] == dst_code:
        return host_links.proteins_of(src_code, asked)
    elif {src_code, dst_code} == {"Hs", "Mm"}:
        # `human_ortholog` holds the human gene SYMBOL; it reaches human genes through `gene_name`, and a
        # symbol shared by several Ensembl genes reaches all of them (the union rule).
        mouse = (src_nodes if src_code == "Mm" else dst_nodes)[["gene_id", "human_ortholog"]].dropna()
        human = (dst_nodes if src_code == "Mm" else src_nodes)[["gene_id", "gene_name"]].dropna()
        joined = mouse.merge(human, left_on="human_ortholog", right_on="gene_name", suffixes=("_mm", "_hs"))
        table = (_pairs(joined["gene_id_mm"], joined["gene_id_hs"]) if src_code == "Mm"
                 else _pairs(joined["gene_id_hs"], joined["gene_id_mm"]))
    else:
        raise KeyError(f"no link between the {src_code} and {dst_code} maps")
    # Only partners that exist in the other map can be highlighted there.
    table = table[table["b"].isin(set(dst_nodes["gene_id"].astype(str)))]
    return host_links._carry(table, "a", "b", asked, direction, dst_code)
