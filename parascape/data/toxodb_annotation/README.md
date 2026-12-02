# ToxoDB gene annotation snapshot (2026-12-02)

Fetched on 2026-12-02 from the ToxoDB WDK service (https://toxodb.org/toxo/service) with an authenticated
session. The service needs a login since VEuPathDB release 71; no credential is stored here. Each file is the
plain tableTabular or attributesTabular report of the gene search `GenesByTaxonGene` (or the transcript search
`GenesByTaxon` for the attributes) with organism "Toxoplasma gondii ME49":

- `gene_annotation.tsv.gz`: attributes `gene_product`, `gene_name`, `ec_numbers`, `ec_numbers_derived`;
- `products.tsv.gz`: table AllProducts, i.e. every product with its evidence code, reference and assigning source;
- `go_terms.tsv.gz`: table GOTerms, i.e. GO terms with their evidence code and source;
- `user_comments.tsv.gz`: table UserComments, i.e. community comments (headline, PubMed IDs, author).

Used by `parascape.inference_findings.annotation_verdict` to tell whether a label call agrees or disagrees with
the existing annotation, and on what basis (experimental or computational).
