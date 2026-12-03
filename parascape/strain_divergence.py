#!/usr/bin/env python3
"""How much a gene's SEQUENCE differs between the three Toxoplasma reference lineages.

Einar, 2026-12-03: between-strain sequence variance should be a feature of the dataset, available to
every label and every module, not an analysis run once. He said sequence, not expression: expression
between strains is `parascape/distinguishing.py` and is a different question.

Why it is worth a feature of its own: the host-interacting effectors ARE this parasite's polymorphic
loci -- ROP5, ROP18, ROP16, GRA15 -- while the secretory machinery that carries them is not. So a
per-gene polymorphism rate is a candidate for the hardest distinction in the map, between a protein
that is merely secreted and one that reaches the host.

## What is compared

ME49 (type II), GT1 (type I) and VEG (type III), each gene against its *syntenic* counterpart in the
other two, from the strains' own annotated protein and coding sequences. Synteny rather than
orthogroup membership, because a polymorphic family's paralogue would otherwise be compared against
the wrong copy, which reads as divergence that is not there.

## The columns

| column | what it is |
|---|---|
| `strain_aa_identity_mean` | mean amino-acid identity over the lineage pairs compared |
| `strain_aa_identity_min` | the least identical pair: how far apart the two most different lineages are |
| `strain_aa_diff_per_kaa` | differing alignment columns per 1000 residues, averaged over pairs |
| `strain_aa_polymorphic_sites` | ME49 residues that differ from, or are missing in, another lineage |
| `strain_aa_polymorphic_per_kaa` | the same per 1000 residues of the ME49 protein |
| `strain_pn` | nonsynonymous differences per nonsynonymous site (Nei-Gojobori) |
| `strain_ps` | synonymous differences per synonymous site |
| `strain_pn_ps` | their ratio: above about 1 is diversifying selection, well below it purifying |
| `strain_nt_diff_per_kb` | coding differences per 1000 bases |
| `strain_n_strains` | **how many of the three lineages had a sequence at all** |
| `strain_pairs_compared` | lineage pairs actually compared |
| `strain_pairs_length_mismatch` | pairs left out because their lengths differ by over a quarter |
| `strain_ambiguous_synteny` | the syntenic call was not unique and the most identical was taken |

`strain_n_strains` is the column that keeps the feature honest. A gene with no GT1 counterpart has no
divergence to report, and a reader who cannot tell that from a divergence of zero will read a gap in
one assembly as conservation across three lineages. Every divergence column is missing, not zero,
where fewer than two lineages had a sequence.

## What the numbers look like when they are right

Amino-acid differences per 1000 residues, median: SRS/SAG surface antigens 38, the ROP16 / ROP18 /
ROP5 / GRA15 virulence loci 38, ribosomal proteins 7.5, a random 150 genes 6.6. pN/pS, median: 0.61
for SRS/SAG, 0.40 for the virulence loci, 0.25 for ribosomal proteins. That ordering is the check:
the surface antigens are what host immunity sees, the virulence loci are the classic strain-typing
markers, and the ribosomal core is the same in every lineage. A rebuild that does not reproduce it
has joined the wrong strain or the wrong column.

## Not the SNP table

`parascape/variation.py` carries ToxoDB's SNP counts over every strain it has high-throughput
sequencing for: dozens of isolates, read off short reads against the ME49 reference, as raw counts
with no length normalisation and no record of which strains were covered. This is the three named
lineages, from their own assemblies and annotations, length-normalised, with a per-site nonsynonymous
rate. They are complementary and they stay separate columns. The SNP columns keep the `conservation`
view they have always had, so nothing already drawn changes its inputs.

Built by `scripts/build_strain_lineage_features.py` from the downloads of
`scripts/fetch_strain_lineage_sources.sh`; the release the sequences came from is in
`parascape/data/toxodb_strain_lineage_provenance.json` and `provenance()` reads it.
"""
from __future__ import annotations

import json
import os

import pandas as pd

TABLE = "toxodb_strain_divergence.tsv"
PROVENANCE = "toxodb_strain_lineage_provenance.json"

#: the numeric columns this adds to the gene table, in the order they are shown
COLUMNS = ("strain_aa_identity_mean", "strain_aa_identity_min", "strain_aa_diff_per_kaa",
           "strain_aa_polymorphic_sites", "strain_aa_polymorphic_per_kaa", "strain_pn", "strain_ps",
           "strain_pn_ps", "strain_nt_diff_per_kb", "strain_nonsyn_diffs", "strain_syn_diffs",
           "strain_n_strains", "strain_pairs_compared", "strain_pairs_length_mismatch",
           "strain_codon_pairs", "strain_ambiguous_synteny", "strain_aa_lineages_vs_me49",
           "strain_me49_length")
#: which lineages had a sequence, as text: a record, never a feature
TEXT_COLUMNS = ("strain_strains",)


def _path(base: str, name: str) -> str:
    return os.path.join(base, "parascape", "data", name)


def provenance(base: str) -> dict:
    """The ToxoDB release and retrieval date the sequences came from, or {} when not recorded."""
    path = _path(base, PROVENANCE)
    if not os.path.exists(path):
        return {}
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def release_note(base: str) -> str:
    """One line naming the release, for a module that shows where a number came from."""
    p = provenance(base)
    if not p:
        return "between-strain sequence variance: release not recorded"
    return (f"ME49 / GT1 / VEG sequences from ToxoDB release {p.get('release', '?')} "
            f"({p.get('release_date', 'date not recorded')}), retrieved {p.get('retrieved', '?')}")


def strain_divergence(base: str, resolve=None, log=print) -> pd.DataFrame:
    """Per-gene between-lineage sequence divergence, indexed by resolved gene id.

    Missing is missing: a gene whose GT1 and VEG counterparts are both absent carries
    `strain_n_strains` = 1 and no divergence, rather than a divergence of zero.
    """
    path = _path(base, TABLE)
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
    log(f"between-strain sequence variance (ToxoDB ME49/GT1/VEG): {len(keep)} columns, "
        f"{int(out['strain_pairs_compared'].gt(0).sum()):,} of {len(out):,} genes compared")
    return out
