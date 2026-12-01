# Software inventory of the open ParaScape items, 2026-11-30

Einar, 2026-11-30: "Keep working on implementing all items on the parascape progress list, so all software
items are implemented."

Read from the status sections of every file in `instructions/open/`, then checked against the code and the
commit history on nightly (952d6a55), because several files were behind the work. Where a file still lists
something as open that a commit already did, the commit is named here and the item is not counted as open.

Types: **software** (code to write, nothing blocks it) · **processing** (data processing that automation is
already doing) · **Einar** (waits on his decision or on something only he can do) · **paper** (figures and
text).

## Open software items (the ones this pass works through)

| id | what | blocks it | effort |
|---|---|---|---|
| 53.a | Bin labels of a binned colour read `(-2.2199999999999998, -0.24]`; show rounded edges | nothing | 1 h |
| 102.a | Ship `rnaseq/matrices` (1,544 of the 5,928 files of 0.0.15.0) packed one Parquet per study, read through `parascape.store` | nothing; takes effect at the next data release | 1 day |
| 102.b | Ship `deposited_values` (about 1,700 files, 8 reader modules) through the store | nothing, but the optional components install into the same folder, so it needs care | 1 day |
| 102.c | Ship `processing_audit/protein_identifier_evidence` (609) and `reference_identifiers` (174) through the store | nothing | half a day |
| 53.b | The "linked spaces" dock: keep a parasite map and a host map in step (today a menu entry and a window method) | nothing | 1 day |
| 53.c | Tissue lens for the rat and cat gene spaces (Bgee is already in their packs) | building is free; shipping needs a pack publish (99.a) | half a day |

## Done already, but the instruction file still lists it as open

| id | what | done in |
|---|---|---|
| 99 step 1 | packs carry a Hugging Face default host and a shipped index | recorded in 99 (2026-11-17) |
| 99 step 2 follow-up | new component parts record the Hugging Face address first | `scripts/build_data_components.py` `part_addresses` |
| 99 step 3 | a release cannot ship a descriptor with an empty primary address | `scripts/build_data_release.py` `_refuse_an_empty_primary_address` |
| 101 A2 | GSE229505 host table per host gene | ee5d5ae0 |
| 101 B2/B3 | every paper analysis runnable inside ParaScape (Findings module) | 723fa9b4 |
| 103 | score the STRING/CORUM labels in E1; pair tables in the binding-partner benchmark | 70484439, 65cc61a8 (E1 reads node columns); fdc6fc6f (E12) |
| 104 | enrichment projects as interaction evidence, joined as an edge layer | a020ddac, 8a9c27ca |
| 104 | per-condition MS values (SDRF and curated designs) | 34716cbd, 048b995e |
| 104 | six notebook builders read the host-aware loader | ee2f9f07, 7f673412 |

## Being done by another session now (not touched here)

| id | what | type |
|---|---|---|
| 104 | discovery watchdog (daily timer, per-organism catalogues) | software, but a new systemd timer (a service) and recorded by another session today |
| 104 | E17 per-label feature importance | software; running in sched as `parascape-infer-e17` |
| 104 | chromatin peak pipeline, RIP/MeRIP enrichment | processing |

## Data processing that automation is already doing (record only)

| id | what | state |
|---|---|---|
| 69 | RNA-seq queue (download, trim, quantify) and its catalogue | running services |
| 81 | re-quantification of the earlier runs | `parascape-requant.service` installed, waits for the queue |
| 104 | MS uniform search incl. jPOST, MassIVE; 48 GB retries; PXD052656 per-run test | MS queue |
| 104 | RNA snapshot builds as runs verify | snapshot timer |

## Waits on Einar (record only)

| id | what | waits for |
|---|---|---|
| 41 | remaining empty slots | experiments not yet published, the `HELD_OUT_OF_NODES` hold he kept, no `pyBigWig` |
| 65.04 | 2 slot decisions and the batch-5 replacement | his decision |
| 80 | closed 2026-11-30 ("Close it") | done |
| 99.a | publish the organism/host packs to Hugging Face | decided: with 0.0.16.0 |
| 99.b | 38 citations recorded only as journal + article number; 5 GEO series with no linked paper | a person, not a guess |
| 101 C2/C3 | reorganise bands / retire modules | recommended against; his call |
| 102 steps 1, 4 | DuckDB | he chose "Parquet first, no DuckDB yet" |
| 53.d | edge layers for host spaces | decided 2026-11-30, see below |
| 104 | 16 RNA modification studies other than RIP/MeRIP; MNase, Hi-C, CUT&RUN | recorded for later |

## Paper writing (record only)

| id | what |
|---|---|
| 100 | superseded by 101 |
| 101 A1, A3, A5-A8 | figures and manuscript (parascape-paper repo) |

## Counts

6 software items open, 9 listed as open but already done, 3 in another session's hands, 4 automated
processing, 9 waiting on Einar, 2 paper.

## Progress of this pass

| id | done | commit |
|---|---|---|
| 53.a | bin labels with the fewest digits that keep edges distinct | 48c15ebc |
| 102 | per-file row-group packs; readers through the store; a release 5,928 -> 1,103 files | f9fc3e71 |

## Einar's decisions, 2026-11-30

| id | his choice | what follows |
|---|---|---|
| 53.b | "Keep source open" | opening a species leaves the first window open; a dock links the two maps, so selecting genes in one highlights their counterparts (orthologs) in the other |
| 53.d | "Measured PPI + coexpression" | host edges from STRING experimental and database pairs plus coexpression in our processed host RNA-seq; no text mining; human and mouse first |
| 80 | "Close it" | the specificity score is the product; moved to done |
| 99.a | "publish packs with 0.0.16.0" | the packs are published at data release 0.0.16.0, not before |
| env | (coordinator) | starplast `PARASCAPE_CACHE` now points at `stage-0.0.15.0`, so the suite stops failing on the stale 0.0.13.0 cache |
