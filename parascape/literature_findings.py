"""What single-gene papers established about each gene, read from their abstracts.

The free Affinage run (Einar, 2026-11-24; after Di Bernardo and Cheeseman 2026, arXiv 2607.02217).
Each abstract linked to a gene was read once for every gene it names. Only findings that the paper
shows by a direct experiment, for a protein that the abstract itself names, were kept. Fixed rule
checks with no model then screened the result. The scripts, rules and checks are in
`scripts/literature_affinage/`.

Three arms, one implementation. The Toxoplasma run of 2026-11-24 (2,963 abstracts) was extended on
2026-12-10 with the papers published since; the same machinery was run over the *Plasmodium
falciparum* literature with that organism's compartments, gene names and reading rules
(`READING_RULES_PF.md`); and on 2026-12-12 over the rodent-malaria literature -- *P. berghei*,
*P. yoelii*, *P. chabaudi* -- keyed to PBANKA genes (`READING_RULES_PB.md`, Einar: "Most studies are
on berghei right?"). The tables have the same columns on every arm and differ only in their folder,
so a caller names an organism rather than a path.

On the rodent arm the reference is *P. berghei* ANKA, the strain of the reference genome: a finding
measured in ANKA is `direct`, a clone or reporter line of ANKA is `orthology` at 0.95 and any other
berghei line at 0.9, another rodent-malaria species (*yoelii*, *chabaudi*) is the closest OTHER
species class -- berghei shares the subgenus Vinckeia with them, so they sit where the Laverania sit
for falciparum, at 0.8 -- and the primate parasites, *falciparum* among them, are 0.6
(`scripts/literature_affinage/stage3_tables.py`). `parascape.berghei` carries these labels, and the
PlasmoGEM phenotypes of `parascape.plasmogem_labels`, onto the Toxoplasma and falciparum orthologues.

The five tables per arm (`data/literature_affinage/`, `data/literature_affinage_pf/`,
`data/literature_affinage_pb/`):

- `literature_findings.parquet`: one row per finding, with its paper, method, method tier and
  context (species, strain, stage, evidence type);
- `literature_gene_labels.parquet`: one label per gene, for the gene table and the benchmark;
- `literature_gene_contexts.parquet`: one row per gene AND context, for the gene card;
- `literature_partner_pairs.parquet`: gene pairs from partner and complex findings;
- `literature_doubts.parquet`: gene-matching errors noticed while reading.

## Context, and why a label is not just a label

Einar, 2026-12-10: "for the gene maps and information slots, strain and lifecycle stage should be
taken into account. And for Plasmodium, so should species." So every finding carries the species,
the strain and the life-cycle stage it was measured in, contexts are never merged, and a gene with
different results in different contexts keeps a row per context in `contexts()`.

Where the context comes from (Einar, 2026-12-11: "Why are you looking at the abstract? You should
look at the accession database metadata ... And if it is not there it should be in the methods
section"). Abstracts name a strain in a few percent of papers, so a context stage reads, per paper,
the deposits linked to it (GEO sample characteristics, SRA/BioSample attributes, PRIDE projects whose
publication is that paper) and then the Methods of its full text (PMC), and records on each finding
`strain_source` / `stage_source` / `species_source` (`accession: <ids>`, `methods: <PMCID>`,
`abstract`, `unspecified`) and `strain_rule` (how a paper's strains were attached to this finding:
`named in finding`, `only strain in paper`, `paper strain set` written "A|B", ...). The per-paper
table is `paper_contexts.parquet` in each work folder (`scripts/literature_affinage/stage4_*`).

`evidence_type` says how the finding reaches the gene it is filed under:

- `direct` -- measured in the reference strain of the reference species: 3D7 for *P. falciparum*,
  ME49 for Toxoplasma. Einar counts another strain of the same species as orthology (2026-12-11,
  "every strain separate"), weighted high and ranked closer than any other species: NF54, the
  parent of 3D7, 0.95 and every other falciparum line or isolate 0.9; another type II Toxoplasma
  strain 0.95 and type I, III or atypical 0.9 (`phylo_distance`);
- `orthology` -- measured on another species' orthologue, which Einar asked to be treated as a kind
  of orthology transfer (2026-12-10). It is a claim about the orthologue, so it is its own
  provenance group in the label catalogue and the benchmark, never pooled with the direct labels;
- `unspecified` -- no source says (for Toxoplasma: no source names the strain), and nothing is
  guessed.

An orthology-transferred label also records WHERE it came from and how far that is (Einar,
2026-12-10: "the closer the species is the more weight the orthology has"): `lit_source_species`,
`lit_phylo_distance` -- ordered classes, because the published absolute divergence times for these
species disagree by more than an order of magnitude -- and `lit_orthology_weight`, which is 1 for a
direct label and falls with distance. The weight is RECORDED AND USED NOWHERE by default: what it
should be is for the benchmark to decide. The first check of the claim is the hyperLOPIT agreement
per distance class (`scripts/literature_affinage/compare_hyperlopit.py`), and on 2026-12-10 it did
not yet support it: 68.8% of 16 primate-parasite contexts and 66.7% of 21 rodent ones agreed at the
organelle level against 25% of 4 from the closest class of all, which is a sample too small to read
either way.

The per-gene `lit_*` columns are built from the DIRECT findings when a gene has any, and
`lit_evidence_type` says which kind of evidence the row rests on.

These are OBSERVED labels from the source group `literature_affinage`. Literature co-mention
and attention depth come from the same papers, so they must not be used to score these labels
(the circularity rule of the Infer benchmark).
"""
from __future__ import annotations

import os

import pandas as pd

from . import organisms

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

#: Organism code -> the folder its tables live in. One run per arm, one folder per run: merging them
#: would put PF3D7 and TGME49 rows in one table whose gene ids cannot collide but whose compartment
#: vocabularies are different, and a reader could not tell which map a compartment belongs to.
ROOTS = {organisms.TOXOPLASMA: os.path.join(DATA, "literature_affinage"),
         organisms.FALCIPARUM: os.path.join(DATA, "literature_affinage_pf"),
         organisms.BERGHEI: os.path.join(DATA, "literature_affinage_pb")}

HERE = ROOTS[organisms.TOXOPLASMA]
SOURCE_GROUP = "literature_affinage"

#: Gene-table columns this provides. The counts are integers, `lit_host_facing` a boolean, and the
#: rest text; `lit_evidence_type`, `lit_species`, `lit_strains` and `lit_stages` are the context of
#: the label, which is why they are columns and not a footnote (item 134).
COLUMNS = ("lit_compartment", "lit_host_facing", "lit_n_papers", "lit_n_localisation", "lit_n_phenotype",
           "lit_n_activity", "lit_n_partner", "lit_n_complex", "lit_n_host_facing", "lit_n_structure")

#: The context columns, shipped beside the labels above.
CONTEXT_COLUMNS = ("lit_evidence_type", "lit_species", "lit_strains", "lit_stages",
                   "lit_n_direct", "lit_n_orthology", "lit_n_contexts",
                   "lit_source_species", "lit_phylo_distance", "lit_orthology_weight")

#: Counts among the context columns, so a loader knows which to make integers.
_CONTEXT_COUNTS = ("lit_n_direct", "lit_n_orthology", "lit_n_contexts")

#: And the one that is a fraction: 1.0 for a direct label, lower the further the species it came from.
_CONTEXT_FLOATS = ("lit_orthology_weight",)


def root(organism: str = organisms.TOXOPLASMA) -> str:
    """The folder holding one arm's tables."""
    return ROOTS[organism]


def _read(name: str, root: str = HERE) -> pd.DataFrame:
    path = os.path.join(root, name)
    return pd.read_parquet(path) if os.path.exists(path) else pd.DataFrame()


def findings(root: str = HERE, organism: str | None = None) -> pd.DataFrame:
    """Every admitted finding, one row each."""
    return _read("literature_findings.parquet", ROOTS[organism] if organism else root)


def contexts(root: str = HERE, organism: str | None = None) -> pd.DataFrame:
    """One row per gene AND context (species, strain, stage), with that context's own labels."""
    return _read("literature_gene_contexts.parquet", ROOTS[organism] if organism else root)


def pairs(root: str = HERE, organism: str | None = None) -> pd.DataFrame:
    """Gene pairs from established partner and complex findings, with their papers."""
    return _read("literature_partner_pairs.parquet", ROOTS[organism] if organism else root)


def doubts(root: str = HERE, organism: str | None = None) -> pd.DataFrame:
    """What the readers flagged: genes matched to the wrong paper, proteins not listed."""
    return _read("literature_doubts.parquet", ROOTS[organism] if organism else root)


def labels(base: str = "", log=print, resolve=None, root: str = HERE,
           organism: str | None = None) -> pd.DataFrame:
    """Per-gene columns for the gene table, indexed by gene id. `base` is unused, kept for symmetry."""
    t = _read("literature_gene_labels.parquet", ROOTS[organism] if organism else root)
    if t.empty:
        log(f"literature findings: no table at {ROOTS[organism] if organism else root}; columns left out")
        return pd.DataFrame()
    t = t.set_index("gene_id")
    if resolve is not None:
        t.index = pd.Index([resolve(g) or g for g in t.index], name="gene_id")
        t = t[~t.index.duplicated()]
    out = pd.DataFrame(index=t.index)
    out["lit_compartment"] = t["lit_compartment"].fillna("").astype(str)
    out["lit_host_facing"] = t["lit_host_facing"].astype(bool)
    for c in COLUMNS[2:]:
        out[c] = pd.to_numeric(t.get(c, 0), errors="coerce").fillna(0).astype(int)
    for c in CONTEXT_COLUMNS:
        if c in _CONTEXT_COUNTS:
            out[c] = pd.to_numeric(t.get(c, 0), errors="coerce").fillna(0).astype(int)
        elif c in _CONTEXT_FLOATS:
            # Left as NaN where there is no label: a weight of 0 would read as "transferred from
            # infinitely far away" and a weight of 1 as "measured here", and neither is true.
            out[c] = pd.to_numeric(t.get(c, float("nan")), errors="coerce").astype(float)
        else:
            # "direct" is NOT a default here: a gene with no entry gets "", because the alternative
            # would assert that an unread gene was measured in the reference species.
            out[c] = t.get(c, pd.Series("", index=t.index)).fillna("").astype(str)
    orthology = int((out["lit_evidence_type"] == "orthology").sum())
    log(f"literature findings: {len(out):,} genes, {int((out.lit_compartment != '').sum()):,} with a "
        f"compartment shown by experiment, {int(out.lit_host_facing.sum())} host-facing"
        + (f", {orthology} resting on another species' orthologue" if orthology else ""))
    return out
