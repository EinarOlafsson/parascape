# UniProt-GOA biological-process annotations for Toxoplasma gondii (2026-12-04)

Downloaded on 2026-12-04 by `scripts/labels/build_process_labels.py --fetch` from the QuickGO annotation
service (https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch, aspect biological_process,
taxonUsage exact), one file per UniProt taxon:

- `quickgo_bp_508771.tsv.gz`: T. gondii ME49 (every row is used);
- `quickgo_bp_5811.tsv.gz` (species-level entries), `quickgo_bp_507601.tsv.gz` (GT1),
  `quickgo_bp_432359.tsv.gz` (VEG), `quickgo_bp_383379.tsv.gz` (RH): only the non-IEA rows are used,
  i.e. the curated experimental and similarity annotations made on other-strain entries;
- `uniprot_to_tgme49.tsv`: accession -> TGME49 gene for those rows (`how`: ME49 symbol, the local accession
  list, the UniProt VEuPathDB cross-reference, or the ORF name through the ToxoDB syntenic ortholog table).

Read by `parascape.process_labels` together with the ToxoDB GOTerms snapshot
(`../toxodb_annotation/go_terms.tsv.gz`) and go-basic.obo (release 2026-07-26).
