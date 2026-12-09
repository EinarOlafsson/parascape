# 109 Plasmodium ParaScape (all species) and its network page
Einar 2026-12-04: "start a search for all plasmodium datasets for all species … do the same thing as we have done for Toxoplasma … print a list … how many downloadable (test each download) for each modality … create a parascape dataset exclusively for plasmodium and build the plasmodium network page … keep 75 % for Toxo until Toxoplasma finishes, 25 % to the plasmodium queue"; "most relevant modalities first … small datasets first … DNA sequencing at the bottom"; "let me know when the plasmodium page is up".
STATE 2026-12-04: discovery agent running (output plasmodium/discovery/: datasets.tsv, summary.tsv, queue_order.tsv with tiers). OPEN: print list + per-modality counts; show size/time; 25 % capped services; downloads tier 1 → 3; Plasmodium dataset; network page (tab un-greyed); tell Einar when live.

STATE 2026-12-04 (discovery done, 9b89610e): 1,509 functional datasets / 21 modalities, 1,452 download-tested ok; 1,449 resequencing + host-only excluded by default. Tiers: 1 = functional <=10 GB, no single-cell: 761 datasets, 1.6 TB, ~9 days at 25 %; 2 = larger functional + all single-cell: 691, 60.9 TB, ~338 days; 3 = resequencing: 966, 277 TB. Outputs plasmodium/discovery/ (list.txt, datasets.tsv, summary.tsv, queue_order.tsv). Disk: NAS 7.2 TB free, mnt2 2.9 TB free.

Einar 2026-12-04: "start tier 1 now, decide tier 2 later" -- "not 25% of the whole machine, 25% of the current parascape allowance". ParaScape allowance = CPUs 0-7,16-23 (16 logical) and ~62 GB RAM (memory parascape-cpu-limit-during-tutorials). Split: Toxoplasma 12 CPUs (0-5,16-21) ~47 GB; Plasmodium 4 CPUs (6-7,22-23) ~15 GB, hard-capped (AllowedCPUs + MemoryMax). Plasmodium takes the whole allowance once Toxoplasma finishes.

Einar 2026-12-04: "Have you made the plasmodium web page resource with the current data we already have?" -- Not yet. DECISION: build a FIRST Plasmodium network page now from the existing P. falciparum data (data-2026-11-18-slots/pf_nodes.parquet: 5,720 genes x 168 measurements; pf_graph.npz: xyz layout + 8 edge types co-expression/co-translation/domain/struct/orthogroup/IP-MS/XL-MS/co-mention), same page design as the T. gondii network page, at protected/parascape-network-pf/, and un-grey the "Plasmodium spp. network" tab. Later releases replace the data as tier-1 downloads are processed. OPEN until live; tell Einar when live.

STATE 2026-12-04 ~18:20 (tier-1 pipeline being set up; details and revert steps in the next STATE block when it is running).
Resource split live: parascape-pf.slice (AllowedCPUs=6-7,22-23, MemoryMax=15G) for every parascape-pf-* unit;
Toxoplasma units CPUAffinity 0-5 16-21 (running processes re-pinned with taskset), resource guard fast 0-5,16-21,
protected 0-5, wide 8-14,24-30 unchanged. References building (parascape-pf-references), plan built
(scripts/plasmodium/pf_store.py plan -> parascape_omics_plasmodium/catalogue/).

STATE 2026-12-04 (Pf page built): FIRST P. falciparum 3D7 network page at /projects/parascape-network-pf/ (same password as the T. gondii network), built by scripts/plasmodium/build_pf_site_data.py from data-2026-11-18-slots (pf_nodes + pf_graph): 5,720 genes, 39,236 scored links (co-expression, co-translation, IP-MS, XL-MS, co-mention; domain/orthogroup/TM-align structure shown, not scored), 2 maps (packaged 3-D UMAP on its 2 main axes; same recipe refit in 2-D), cluster_all at 3 resolutions + site inference, 7 labels (schizont hyperLOPIT, ExportPred, PlasmoGEM Pb essentiality by ortholog, signal peptide, TM, EC, derived stage), piggyBac MIS/MFS as map colours. site-src: one shared page template (protected/<page>/org.json). Not yet for Pf: 3-D structure viewer, map/clustering grid, data-subset clusterings, screens. Replace data as tier-1 downloads are processed.

STATE 2026-12-04 ~18:50 -- TIER 1 RUNNING (token-free systemd user services; autoheal restarts them).
Resource split (25 % of the ParaScape allowance), verified with `systemctl --user show`:
* NEW ~/.config/systemd/user/parascape.slice (parent, CPUWeight=10) and parascape-pf.slice (AllowedCPUs=6-7,22-23,
  MemoryMax=15G, MemoryHigh=14G, MemorySwapMax=0, CPUWeight=10); cpuset.cpus.effective = 6-7,22-23.
* NEW parascape-pf-.service.d/90-pf-share.conf: Slice=parascape-pf.slice, CPUAffinity=6-7 22-23 for every
  parascape-pf-* unit (sorts after the generic parascape-.service.d drop-ins, so it wins).
* NEW parascape-.service.d/70-toxo-cpus-pf-share-20261204.conf: Toxoplasma units CPUAffinity=0-5 16-21 (running
  processes re-pinned with `taskset -a -cp 0-5,16-21`). Toxoplasma RAM is NOT hard-capped at ~47 GB as a whole (it
  would need moving the running units into their own slice = restarts); per-unit caps unchanged, ~40 GB in use.
* NEW parascape-resource-guard.service.d/70-pf-share-20261204.conf: guard fast 0-5,16-21, protected 0-5, wide
  8-14,24-30 (unchanged; never a Pf CPU; only parascape-quant-cached is widened). omics_resource_guard.py counts CPU
  of units in parascape.slice/*.slice as ParaScape's own.
Units (all parascape-pf-*, in parascape-pf.slice): pf-references (oneshot), pf-quant (omics_quant.py, 1 worker,
4 threads, 6G), pf-downloads (omics_download_cache.py, 60 GiB cache on mnt2, 1G), pf-queue.service + .timer
(omics_queue_supervisor.py with PARASCAPE_QUEUE_SERVICES; enabled), pf-ms (ms_uniform_queue.py 4, 10G), pf-tables
(pf_store.py fetch, 2G), pf-chromatin (pf_store.py chromatin -> scripts/chromatin/run_study.py, no sched, 4G).
Code: scripts/plasmodium/pf_store.py (references / plan / fetch / chromatin / progress), deployed beside the Toxo
workers in ~/.local/share/parascape-download-worker/ (+ chromatin/ copy). Shared scripts got species parameters with
Toxoplasma defaults: omics_quant.py (Plasmodium organisms; ENA https->ftp fallback), omics_queue_supervisor.py
(PARASCAPE_QUEUE_SERVICES/TIMER), ms_uniform_queue.py + ms_uniform_search.py (PARASCAPE_MS_ROOT/STATE/SCRATCH,
--fasta), chromatin run_study.py + process_run.sh (PARASCAPE_CHROMATIN_REF/INDEX/OUTROOT/SCRATCH/THREADS).
Store: /nas_mnt/carruthers/Einar/parascape_omics_plasmodium/ (catalogue/, rnaseq/, prepared_ms_uniform/, chromatin/,
tables/, arrays/, published_pride/acquisition_plan.json, processing_audit/, progress.json; references -> symlink).
Work dirs: /media/carruthers/mnt2/parascape/plasmodium/pipeline/ (download_cache/automation = plan + supervisor
state, quant/ms/chromatin scratch). State: ~/.local/state/parascape-pf-{ms,tables,chromatin}/.
References: /nas_mnt/carruthers/Einar/parascape_omics/references/Plasmodium/<name> for Pf3D7 (links to the
2026-11-30 build), PvP01, PbANKA, Py17X, PcAS, PkH, PcyB (+ <name>_host: human for Pf/Pv/Pk/Pcy, mouse for Pb/Py/Pc):
Ensembl Protists r63 cDNA/genome/protein/GFF3 with sha256, salmon (decoys) + kallisto, bowtie2/ + promoters,
ms_fasta/ (species + one host + contaminants). DEVIATIONS: (1) P. cynomolgi M has no public annotation (NCBI
GCA_900180395.1 feature count 0; PlasmoDB downloads 404 even with the logged-in cookie) -> strain B (PcyB). (2) host
kallisto indexes (parasite + whole human/mouse transcriptome) OOM in the 15 GB slice -> built through sched
(--ram 32, P2, label parascape-pf-kallisto-<name>_host), queued behind spaCR; RNA runs of Pv/Pb/Py/Pc/Pk/Pcy are held
out of the plan until their host index exists, then pf-references re-plans and restarts pf-quant/pf-downloads by
itself. (3) MS FASTA has the species' own host only (Toxo has human+mouse; that index needs 24-32 GB).
Plan (tier 1, 761): table 159, array 246 (GEO/ArrayExpress incl. ChIP-chip), ms 145 (122 to search, 23 recorded
unsupported at plan time), rnaseq 83 (822 runs; 693 Pf3D7 runs planned now), chromatin 39, in_toxo_store 20 (runs
already quantified in the Toxoplasma store by pf-batch1 -- not redone), deferred 69 (genomic/long-read/colour-space/
small-RNA/bisulfite/Hi-C/CUT&RUN: no Toxoplasma pipeline for that kind; reasons in catalogue/tier1_manifest.tsv).
First datasets end to end: table PMC13369866 (tables/PMC13369866/done.json, 18.6 MB zip, sha256); 49 more tables
(Metabolomics Workbench); RNA SRR14163269 (rnaseq/PRJNA720348/SRR14163269: salmon+kallisto x Pf3D7, Pf3D7_host,
done.json); MS JPST000238 and PXD019717 -> unsupported.json (unconvertible RAW / FID files, as Toxo records them).
Progress: `python3 ~/.local/share/parascape-download-worker/pf_store.py progress [--by-modality]`, the "Pf tier1"
item of watchdog/check.sh (+ ACTION lines for dead Pf services / OOM); autoheal.sh restarts dead Pf services and holds
a hung Pf MS search (~/.local/state/parascape-pf-ms/held.json); the Toxo hang rule now skips Plasmodium searches.
STOP: systemctl --user stop parascape-pf-queue.timer parascape-pf-{quant,downloads,ms,tables,chromatin,references}
(and `touch .../download_cache/automation/PAUSE`; autoheal would otherwise restart them: comment its Pf block).
REVERT: stop as above; systemctl --user disable parascape-pf-queue.timer; delete ~/.config/systemd/user/
parascape-pf-*.service, parascape-pf-queue.timer, parascape-pf.slice, parascape.slice, parascape-pf-.service.d/,
parascape-.service.d/70-toxo-cpus-pf-share-20261204.conf, parascape-resource-guard.service.d/70-pf-share-20261204.conf;
daemon-reload; restart parascape-resource-guard (Toxo processes pick up 0-7,16-23 on their next restart, or taskset
them). watchdog backups: check.sh.bak-before-pf-20261204, autoheal.sh.bak-before-pf-20261204. When Toxoplasma
finishes: give Plasmodium the whole allowance by raising the slice (AllowedCPUs=0-7,16-23, MemoryMax=62G) and
PARASCAPE_THREADS in parascape-pf-quant.

STATE 2026-12-04 19:01: first P. falciparum 3D7 network page LIVE at https://einarolafsson.github.io/projects/parascape-network-pf/ (site-src 316f04b; builder scripts/plasmodium/build_pf_site_data.py, 0f46e026); Plasmodium tab live. Einar told.

Einar 2026-12-04: the Plasmodium page gets its own password (value given in chat; never written to the repo). DONE: GitHub secret PARASCAPE_PF_PASSWORD on site-src; build.mjs maps parascape-network-pf to it; deploy.yml passes it; a password change now redeploys the page.

STATE 2026-12-08 (website refresh, approved by Einar "that sounds like a good plan!"): P. falciparum page rebuilt from the tier-1 store (read 2026-12-08: 569 of 672 queued tier-1 datasets done), site-src c5d3c21. New scripts/plasmodium/build_pf_tier1_views.py (views -> /media/carruthers/mnt2/parascape/plasmodium/site_build/views, manifest.json) and scripts/plasmodium/pf_arrays.py (GEO/ArrayExpress -> per-study gene matrices, 51 GPL tables fetched, site_build/arrays/summary.tsv). RNA-seq: 219 Pf3D7 runs / 24 studies, expression_views QC passes 131 runs / 13 studies; no study has a control word, so representation "b" (centred within study, 99 condition columns) is used, not "c". Arrays: 150 of 200 Pf accessions read (6,972 samples; 50 skipped: no gene mapping on 16 platforms, empty matrices, CEL-only ArrayExpress). Tables: 4 of 23 GEO supplements with a PF3D7 column (78 sample columns; statistics columns dropped). MS: 95 projects / 100 instrument folders re-searched, 37 admitted (>= 100 genes), weight 0 in clustering (E15 protein_abundance), on the gene card. build_pf_site_data.py: cluster_all defaults (RNA runs replace published expression, arrays/tables NEW_VIEW_WEIGHT 0.5) with a 100-SEED consensus (item 101 instability): 5,067 genes clustered (was 5,318: published expression columns now weight 0) into 26 clusters (14 / 45 at the other resolutions); main map = 2-D UMAP of the cluster_all profile (5,204 genes), alt map = the 2026-11-18 layout; edges unchanged (2026-11-18 pf_graph, 39,236 scored); labels unchanged (7); new card section "Reprocessed public data". Tally Pf 292 studies / 8,057 samples; Tg 475 / 6,795; datasets list 748 (567 with PMID; Pf tier-1 RNA/MS/chromatin added). OPEN: Pf links from the tier-1 data (co-expression), control curation for Pf RNA ("c"), CEL arrays, the 16 unmapped platforms.
