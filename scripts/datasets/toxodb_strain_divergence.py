#!/usr/bin/env python3
"""Between-strain sequence variance (COMPUTED)

How far a gene's sequence differs between the type I, II and III reference strains

    level / kind : reference / variation
    provides     : strain_aa_identity_mean, strain_aa_identity_min, strain_aa_diff_per_kaa, strain_aa_polymorphic_sites, strain_aa_polymorphic_per_kaa, strain_pn, strain_ps, strain_pn_ps, strain_nt_diff_per_kb, strain_n_strains, strain_pairs_compared
    coverage     : see parascape/data/toxodb_strain_lineage_provenance.json
    citation     : Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024
    PMID         : 37953350
    accession    : ToxoDB ME49 / GT1 / VEG
    url          : https://toxodb.org/toxo/service/record-types/transcript/searches/GenesByTaxon/reports/attributesTabular
    local path   : parascape/data/toxodb_strain_divergence.tsv

Quirks that cost time once:
    Protein and coding sequences of ME49 (type II), GT1 (type I) and VEG (type III), each gene
    against its SYNTENIC counterpart, compared by scripts/build_strain_lineage_features.py
    (banded global alignment, Nei-Gojobori 1986 for the per-site rates). Since release 71 the
    public Current_Release download paths answer 404 and the service answers 401 anonymously, so
    the sequences come through the WDK service with a logged-in session; the release and date
    are in toxodb_strain_lineage_provenance.json. Verified against known biology: amino-acid
    differences per 1000 residues come out at 38 for the SRS/SAG surface antigens and the
    ROP16/ROP18/ROP5/GRA15 virulence loci, 7.5 for ribosomal proteins and 6.6 for a random 150
    genes. Distinct from toxodb_strain_snps, which is read-level SNP counts over dozens of
    isolates with no length normalisation.

Fetches the source, reads it, resolves its accessions to current ToxoDB ME49, and reports the
coverage that resolution achieves. The shipped columns are assembled by
`parascape.build_graph.load_nodes()`; this script is the per-dataset view of the same source, for
inspecting or re-fetching one dataset without running the whole build.

Run:  python scripts/datasets/toxodb_strain_divergence.py
"""
from _common import run

KEY = "toxodb_strain_divergence"

if __name__ == "__main__":
    run(KEY)
