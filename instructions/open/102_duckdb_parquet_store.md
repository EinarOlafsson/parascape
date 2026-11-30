# 102. One DuckDB + Parquet store for the release data

**Einar, 2026-11-24:** "what type of database is parascape using? I have recently overhauled spacrs database structure to use duckDB and parquett. what database structure would be best for parascape? ... is the data stored in a way that makes all parascape functions work as fast as possible?" He chose **"Start-up fixes, then DuckDB"**.

## Done first: the start-up fixes

Commit `7a9b1bcd` cut opening from 17.8 s to 6.7 s by building docks and panels when they are first shown. Reading the data took only 1.8 s of the 17.8.

## What a release holds (data-0.0.13.0, measured 2026-11-24)

| Files | Count | Size | Read by |
|---|---|---|---|
| JSON | 8,378, of which 5,513 in `processing_audit/` and 1,736 in `deposited_values/` | | the audit and coverage panels, on demand |
| Parquet | 998, of which 634 in `processing_audit/`, 147 in `source_matrices/` and 124 in `rnaseq/` | | the gene table, the track record, the omics |
| CSV / TSV | 1,113, of which 915 in `processing_audit/` and 125 in `rnaseq/` | | the same |
| all | 10,934 files | 1.2 GB | |

## Read costs (cold disk cache not forced; WS, mnt1)

| What | Time |
|---|---|
| `nodes.parquet` (8,140 x 443) | 0.38 s |
| `track_record.shipped()` (1,047,574 rows), first call | 0.37 s |
| all 5,513 audit JSON files | 2.2 s |
| all 124 RNA-seq Parquet files | 2.3 s |
| 906 audit CSV files | 0.5 s |

**Reading is not what makes ParaScape slow.** The case for DuckDB is structure, not speed:
- one queryable store instead of about 10,900 files;
- a schema per table;
- queries across studies without loading every table;
- the same layout as spaCR (DuckDB + Parquet).

## Plan, if Einar confirms it

1. **Store:** keep Parquet as the storage format. Write one `parascape.duckdb` per release, holding views over the Parquet files plus small tables converted from the JSON records. The release stays readable without DuckDB.
2. **Convert first:**
   - the 5,513 audit JSON records, as one Parquet table per record kind;
   - the 1,736 `deposited_values` JSON files;
   - the RNA-seq per-study tables, as one long table (study, run, gene, value) partitioned by study.
3. **Query layer:** `parascape.store`, the one place that opens the store. Loaders move to it one at a time, each with a test that the old and new readers give the same frame (within dtype tolerance, as spaCR does).
4. **Dependency:** `duckdb` (2.0.0, as in the spacr env) added to `pyproject.toml` and to the starplast env.

## Decision (Einar, 2026-11-25)

Asked whether the structural gain was worth a new dependency, given that reading is not slow, he chose **"Parquet first, no DuckDB yet"**:
- convert the 7,249 JSON records and the per-study RNA-seq tables into a few Parquet tables, with no new dependency;
- add DuckDB later, only if a query needs it.

Steps 1 and 4 of the plan above wait. Steps 2 and 3 go ahead with pandas/pyarrow as the reader.

## Done when

- the Parquet tables are built by the release build;
- every loader of the converted records reads through `parascape.store`;
- the file count of a release is under 500;
- the full suite passes.

## Progress 2026-11-25

- **`parascape/store.py`:** a packed folder is one `<folder>.pack.parquet` (path, exact bytes, SHA-256). The exact bytes are kept because the audit records are content-addressed: their names, receipts and manifests carry digests of the bytes. `store.read_bytes(path)` serves a file from disk, or else from its folder's pack.
- **Release builder:** it packs every audit folder that no module names (worked out from the code at build time, so a folder that gains a reader ships loose again), plus the folders in `store.READ_THROUGH_STORE`. Those are now `all_geo_samples` and `pride_projects`, whose only reader, the coverage panel, moved to the store.
- **Measured on data-0.0.13.0:** 10,934 files become **5,219**. The archive stays 945 MB. One pack restored byte for byte (1,894 of 1,894 files).
- **Next:**
  - `deposited_values` (1,736 files, 8 reader modules);
  - `protein_column_design_links` (611, read by `source_design_links`);
  - `source_matrices` (741);
  - `rnaseq` (251).

## Progress 2026-11-30

Counted on the 0.0.15.0 manifest: **5,928 files; with these changes the next release would ship about
1,100** (409 packs). Nothing is released by this; it takes effect at the next data release.

- **Packs read one file without reading the rest.** A pack now has one Parquet row group per file, and
  `store.read_bytes` reads the small `path` column, then only the row group it needs, checking that file's
  digest. Listing the 147 source matrices reads 0.4 MB, not their 527 MB of values (0.26 s). A pack under
  8 MB is read whole in one read. The footer of each pack is kept, so a row group is read without parsing
  the footer again. The cache of row groups is bounded (256 MB). Packs from 0.0.14.0 and 0.0.15.0 (one row
  group) still read.
  New in `parascape/store.py`: `subfolders`, `files_in`, `sha256`, `clear_cache`, and `exists` reads only the index.
- **One pack per sub-folder** (`store.PACKED_PER_SUBFOLDER`), built by `scripts/build_data_release.py`:
  - `rnaseq/matrices` and `rnaseq/host_matrices`: 1,568 files become 186 packs. Readers:
    `expression_contrast.available/load/matrix_reference/host_available/load_host`, `coexpression.load`,
    `rna_profiles.technical_qc`. The snapshot digests in `snapshot.json` still hold, because the bytes are exact.
  - `source_matrices` and `platform_identifiers`: 969 files become 159 packs plus the top-level records.
    Reader: `source_matrices` (catalogue, profiles, technical QC, identifier lookup).
  - `deposited_values`: the 1,736 files are the metadata of 574 tables whose values are optional components
    installed elsewhere (`manifest.json`, `validation.json`, `optional_data.json`, `catalogue.json`); they become
    20 packs. Only a metadata-only sub-folder is packed (`store.METADATA_ONLY`); one holding value files ships
    loose, because the value readers open those from disk. Readers: `deposited_values.manifest/catalogue`,
    `optional_deposited_data.plan`, `deposited_values_panel`. On the real metadata the catalogue lists the same
    574 tables (0.33 s packed, 0.07 s loose) and the install plans are identical.
  - `sparse_datasets` ships whole as `sparse_datasets.pack.parquet` (`store.PACKED_WHOLE`; 181 descriptor
    files). Readers: `sparse_values.catalogue/_checked/SparseDataset`, `optional_sparse_data.plan`. The 180
    real descriptors catalogue identically.
- **Whole audit folders, read through the store** (`store.READ_THROUGH_STORE`):
  `protein_identifier_evidence`, `accession_identifier_evidence`, `reference_identifiers` (799 files, 3 packs).
- `scripts/smoke_installed_expression.py` reads the same files through the store.
- **Dry run of the release builder on the 0.0.15.0 staging folder** (nothing published; output in a scratch
  folder): **1,103 files** (was 5,928), 1,607 MB (was 1,673 MB). Extracted, it lists the same 772 RNA matrices,
  574 deposited tables, 147 source matrices, 180 sparse descriptors and 54 reference sources as the loose
  staging folder, and the RNA QC of PRJNA1008424 gives its 16 rows.
- Checked on real data: 16 RNA matrices and a host matrix, 6 reference-identifier sources and 5 source
  matrices read identically from loose files and from packs.
- Tests: `tests/test_store.py` (loose and packed RNA matrices, listing, bounded cache, one row group read,
  old one-group packs, a damaged file refused, the release packing per study, a symlinked study refused),
  `tests/test_source_matrices.py`, `tests/test_reference_identifiers.py`,
  `tests/test_protein_identifier_evidence.py`, `tests/test_optional_deposited_data.py` (a packed core folder
  catalogues, plans, installs and queries like the loose one), `tests/test_optional_sparse_data.py` (a packed
  descriptor folder plans, installs and reads), `tests/test_data_release_builder.py`.
- **Still to do for "under 500":** `workbook_cells` (167, component metadata), the 301 loose audit files, and 52
  icons; about 1,100 files are left, of which about 130 are the top-level tables.
