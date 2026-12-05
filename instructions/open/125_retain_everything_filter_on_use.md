# 125 Retain everything in the base dataset; filter on use (all data types)
Einar 2026-12-05: "i like to retain as much information as possible in the base dataset and filter upon use. that way, especially here, we wont ever need to redownload anything we just change a threshold. please apply this principle to all data types"
PRINCIPLE (standing): ingest keeps every value and the evidence needed to judge it (counts n, q-values, QC numbers, flags); no gene, run, peptide, peak or study is dropped at ingest. Every filter becomes a parameter applied when the data are used (clustering, inference, app, page), with defaults equal to today's behaviour, and every result reports what each threshold kept.
TO DO: audit every ingest-time filter per data type (RNA, MS, chromatin, arrays, tables, labels, Plasmodium too) -> move to use-time; RNA part = 124.
Einar 2026-12-05 on raw files: "Keep processed only" -- raw FASTQ and MS RAW are still deleted after processing; every PROCESSED value is kept with its n and QC (mzML + full PSM table stay as now).
STATE: audit dispatched 2026-12-05.
