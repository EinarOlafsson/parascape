"""Organism spaces of the RNA snapshots: which builds a study of each parasite is quantified against.

Toxoplasma and P. falciparum never share a matrix. Each organism has its own snapshot (its own folder, its
own manifest, its own gene axis); a plan row belongs to exactly one organism, decided by the references it
was quantified against. Toxoplasma keeps the constants of :mod:`parascape.expression_contrast` unchanged, so
its snapshots are built exactly as before.
"""
from __future__ import annotations

from dataclasses import dataclass
import re

from . import expression_contrast as X


@dataclass(frozen=True)
class Organism:
    """One parasite's RNA space."""
    name: str                    # key used by the snapshot scripts and workers
    label: str                   # species, as shown to a person
    competitive: dict            # build -> {host species: Ensembl gene-id prefix}
    default_competitive: str     # the build whose host rows are dropped, not kept apart
    alternatives: tuple          # parasite-only builds added beside the competitive one
    references: tuple            # every build of this organism
    gene_pattern: str            # parasite gene ids of this organism
    scope: str                   # manifest scope of its competitive snapshot
    folder: str = "rnaseq"       # its component folder in a data release

    @property
    def root(self) -> str:
        """Where the installed release keeps this organism's snapshot."""
        return X.NAS if self.name == "toxoplasma" else X.NAS_PF

    def is_competitive(self, reference: str) -> bool:
        """Whether a reference is this parasite plus a labelled host transcriptome."""
        return reference in self.competitive

    def host_label(self, reference: str) -> str:
        """The host species of a competitive build, as written in sample sheets."""
        return " + ".join(self.competitive[reference])

    def host_species(self, gene: str, reference: str) -> str | None:
        """The species of one ``HOST:`` gene id under a competitive build, or None if it is not one of them."""
        m = re.match(r"^HOST:(ENS[A-Z]*G)\d", str(gene))
        if not m:
            return None
        return {prefix: species for species, prefix in self.competitive.get(reference, {}).items()}.get(m.group(1))

    def owns(self, references) -> bool:
        """Whether a plan row with these references belongs to this organism."""
        return organism_of(references) is self


TOXOPLASMA = Organism(
    name="toxoplasma", label="Toxoplasma gondii",
    competitive=X.HOST_REFERENCES, default_competitive=X.COMPETITIVE,
    alternatives=("ME49", "GT1", "VEG"), references=X.REFERENCES,
    gene_pattern=r"^(TGME49|TGGT1|TGVEG)_",
    scope="Partial queue snapshot; competitive ME49 + host reference (human/mouse, or the study host species)")

#: P. falciparum 3D7 (Ensembl Genomes release 63) with human cells: blood-stage parasites live in human
#: erythrocytes, and liver-stage or cultured-cell studies are human too, so one human competitive build.
PLASMODIUM = Organism(
    name="pf", label="Plasmodium falciparum 3D7",
    competitive={"Pf3D7_host": {"human": "ENSG"}}, default_competitive="Pf3D7_host",
    alternatives=("Pf3D7",), references=("Pf3D7", "Pf3D7_host"),
    gene_pattern=r"^PF3D7_",
    scope="Partial queue snapshot; competitive P. falciparum 3D7 + human reference", folder="rnaseq_pf")

ORGANISMS = {o.name: o for o in (TOXOPLASMA, PLASMODIUM)}


def organism_of(references) -> Organism:
    """The organism of a plan row. A row naming builds of two organisms is refused, never guessed."""
    refs = set(references)
    found = [o for o in (PLASMODIUM,) if refs & set(o.references)]
    if found and refs - set(found[0].references):
        raise ValueError(f"references of more than one organism: {sorted(refs)}")
    return found[0] if found else TOXOPLASMA


def route(genes, root: str | None = None, reference: str = X.COMPETITIVE) -> tuple:
    """(root, reference) that answers these genes: P. falciparum genes read the Pf snapshot, anything else
    the Toxoplasma one (unchanged). Genes of both organisms in one request are refused, never mixed."""
    genes = [str(g) for g in genes]
    pf = [bool(re.match(PLASMODIUM.gene_pattern, g, re.I)) for g in genes]
    if any(pf) and not all(pf):
        raise ValueError("Genes of two organisms in one request; ask for Toxoplasma and P. falciparum separately")
    if not any(pf):
        return (root or TOXOPLASMA.root), reference
    if reference == X.COMPETITIVE or reference not in PLASMODIUM.references:
        reference = PLASMODIUM.default_competitive
    return PLASMODIUM.root, reference
