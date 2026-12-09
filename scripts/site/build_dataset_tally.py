"""Dataset tally for the network pages: studies and samples per modality, for one organism.

Einar, 2026-12-04 / 2026-12-06 (instruction 119): a small button right of the gene search field that
shows all dataset counts by modality -- Modality | Studies | Samples, with a total -- computed from the
data, never typed in.

Where the numbers come from (the same sources and rules as the table agreed on 2026-12-04):

  reprocessed RNA   the datasets list behind /projects/parascape/datasets/ (`parascape_datasets.json`,
                    written by build_datasets_page.py): one row per study, `runs` = samples.
  reprocessed MS    the uniform PRIDE re-search: a project counts once its search is finished
                    (`prepared_ms_uniform/<project>/done.json`); samples = its raw runs. The pull-down
                    (IP-MS) projects are shown as an "of which" row and are not added to the total again.
  chromatin         realigned ATAC-seq / ChIP-seq studies: rows of each study's runs.tsv.
  published tables  `parascape.datasets.REGISTRY` entries of the organism, by kind; samples = the value
                    columns the dataset gives (conditions, replicates, controls), statistics columns
                    (p, FDR, SD, hit calls ...) not counted, at least 1 per dataset. Reference
                    annotations (identity, orthology, domains, structures, literature, epitopes) are
                    not datasets of an experiment and are left out.

Samples include controls. Studies count datasets: a paper that gives two modalities is counted under both.

    python scripts/site/build_dataset_tally.py --organism tg --out .../assets/sealed/dataset_tally.json
    python scripts/site/build_dataset_tally.py --organism pf --out ...
"""
from __future__ import annotations

import argparse
import csv
import datetime
import glob
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

DATASETS_JSON = "/media/carruthers/mnt3/claude/site-src/src/assets/data/parascape_datasets.json"
MS_DONE = "/nas_mnt/carruthers/Einar/parascape_omics/prepared_ms_uniform"
MS_CURATED = os.path.join(ROOT, "parascape", "data", "ms_uniform", "ms_curated_projects.tsv")
CHROM = "/media/carruthers/mnt2/parascape/chromatin_scratch"
#: P. falciparum tier-1 store (instruction 109) and the page build's own reading of it
PF_STORE = "/nas_mnt/carruthers/Einar/parascape_omics_plasmodium"
PF_BUILD = "/media/carruthers/mnt2/parascape/plasmodium/site_build"

#: registry kind -> modality row. Kinds not listed are reference annotations and are not counted.
KIND = {
    "RNAseq": "RNA-seq (published tables)", "transcription": "RNA-seq (published tables)",
    "scRNAseq": "Single-cell RNA-seq",
    "LongRead": "Long-read RNA (nanopore)", "nanopore": "Long-read RNA (nanopore)",
    "RIPseq": "RIP-seq / MeRIP", "MeRIP": "RIP-seq / MeRIP",
    "microarray": "Microarray",
    "Ribo-seq": "Ribosome profiling", "RiboSeq": "Ribosome profiling", "riboseq": "Ribosome profiling",
    "CRISPR_screen": "CRISPR / genetic screens", "barcode_screen": "CRISPR / genetic screens",
    "insertion screen": "CRISPR / genetic screens", "imaging_screen": "CRISPR / genetic screens",
    "proteomics": "Proteomics (published tables)", "RDeeP": "Proteomics (published tables)",
    "IPMS": "IP-MS / pull-down (published tables)", "IP-MS": "IP-MS / pull-down (published tables)",
    "crosslink_MS": "Crosslinking MS (XL-MS)", "XLMS": "Crosslinking MS (XL-MS)",
    "LOPIT": "Spatial proteomics (hyperLOPIT)",
    "BioID": "Proximity labelling (BioID / TurboID)", "proximity_labelling": "Proximity labelling (BioID / TurboID)",
    "phosphoproteomics": "Modifications (phospho, acetyl, lipid ...)", "acetylation": "Modifications (phospho, acetyl, lipid ...)",
    "lactylation": "Modifications (phospho, acetyl, lipid ...)", "myristoylation": "Modifications (phospho, acetyl, lipid ...)",
    "palmitoylation": "Modifications (phospho, acetyl, lipid ...)",
    "ATACseq": "Chromatin (ChIP / ATAC / CUT&Tag)", "ChIPseq": "Chromatin (ChIP / ATAC / CUT&Tag)",
    "CUTandTAG": "Chromatin (ChIP / ATAC / CUT&Tag)", "ChIPchip": "Chromatin (ChIP / ATAC / CUT&Tag)",
    "metabolomics": "Metabolomics / lipidomics", "lipidomics": "Metabolomics / lipidomics",
    "variation": "Variation (strains, field, drug selection)", "in_vitro_evolution": "Variation (strains, field, drug selection)",
}
#: columns that are statistics of a value, not a sample (the rule used for the 2026-12-04 table)
STAT = re.compile(r"(padj|fdr|_sd|_call|_ci_|ci_low|ci_high|_hit|stringent|^n_|has_|confidence|_beta|pc\d\d|svm_score|"
                  r"reduced|member|accuracy|donors|^edge:|^bridge:|complex_|agreement|pseudotime|_dependence|_delta$|"
                  r"signature|_T2$|qvalue)")
#: computed layers are ParaScape's own derivations, not datasets
COMPUTED = re.compile(r"\((DERIVED|COMPUTED)")


def registry_rows(org: str) -> dict:
    from parascape import datasets as D
    out = {}
    for x in D.REGISTRY:
        if x.organism != org or COMPUTED.search(x.name or ""):
            continue
        row = KIND.get(x.kind)
        if not row:
            continue
        n = max(1, len([c for c in (x.columns or ()) if not STAT.search(c)]))
        s = out.setdefault(row, [0, 0])
        s[0] += 1
        s[1] += n
    return out


def tg_reprocessed(dj: dict) -> tuple:
    rows, sub = {}, None
    for x in dj["rna"]:
        if x["organism"] != "T. gondii":
            continue
        row = {"RNA-Seq": "RNA-seq (reprocessed)", "RIP-Seq": "RIP-seq / MeRIP",
               "OTHER": "Other RNA libraries (reprocessed)"}.get(x["assay"], "Other RNA libraries (reprocessed)")
        s = rows.setdefault(row, [0, 0])
        s[0] += 1
        s[1] += int(x["runs"] or 0)
    done = {}
    for f in glob.glob(os.path.join(MS_DONE, "*", "done.json")):
        d = json.load(open(f))
        done[d.get("project") or os.path.basename(os.path.dirname(f))] = len(d.get("runs") or [])
    if done:
        rows["Proteomics (MS, re-searched)"] = [len(done), sum(done.values())]
        ip = set()
        if os.path.exists(MS_CURATED):
            ip = {r["project"] for r in csv.DictReader(open(MS_CURATED), delimiter="\t")
                  if r.get("experiment_type") == "enrichment_ip"}
        ipd = [p for p in done if p in ip]
        if ipd:
            sub = ("of which IP-MS / pull-down", len(ipd), sum(done[p] for p in ipd))
    n_st = n_run = 0
    for t in sorted(glob.glob(os.path.join(CHROM, "PRJ*", "runs.tsv"))):
        k = sum(1 for _ in open(t)) - 1
        if k > 0:
            n_st += 1
            n_run += k
    if n_st:
        rows["Chromatin (ATAC-seq / ChIP-seq, realigned)"] = [n_st, n_run]
    return rows, sub


def pf_tier1() -> tuple:
    """P. falciparum rows from the processed tier-1 store, counted as the page build reads them
    (scripts/plasmodium/build_pf_tier1_views.py): ({row: [studies, samples]}, note)."""
    rows = {}
    st = {}
    for f in glob.glob(os.path.join(PF_STORE, "rnaseq", "*", "*", "done.json")):
        d = json.load(open(f))
        if d.get("species") == "P. falciparum":
            st[d["study"]] = st.get(d["study"], 0) + 1
    if st:
        rows["RNA-seq (reprocessed)"] = [len(st), sum(st.values())]
    ms = {}
    for f in glob.glob(os.path.join(PF_STORE, "prepared_ms_uniform", "*", "done.json")):
        d = json.load(open(f))
        if "/Pf3D7/" in str(d.get("fasta", "")):
            ms[d.get("project") or os.path.basename(os.path.dirname(f))] = len(d.get("runs") or [])
    if ms:
        rows["Proteomics (MS, re-searched)"] = [len(ms), sum(ms.values())]
    summ = os.path.join(PF_BUILD, "arrays", "summary.tsv")
    if os.path.exists(summ):
        ok = [r for r in csv.DictReader(open(summ), delimiter="\t") if r["status"] == "ok"]
        rows["Microarray (GEO / ArrayExpress, read)"] = [len(ok), sum(int(r["n_samples"] or 0) for r in ok)]
    n_st = n_run = 0
    for t in glob.glob(os.path.join(PF_STORE, "chromatin", "PRJ*", "runs.tsv")):
        if os.path.exists(os.path.join(os.path.dirname(t), "done.json")):
            n_st += 1
            n_run += max(0, sum(1 for _ in open(t)) - 1)
    if n_st:
        rows["Chromatin (ATAC-seq / ChIP-seq, realigned)"] = [n_st, n_run]
    tab = os.path.join(PF_BUILD, "views", "tables.tsv")
    if os.path.exists(tab):
        ok = [r for r in csv.DictReader(open(tab), delimiter="\t") if r["status"] == "ok"]
        if ok:
            rows["Published gene tables (GEO supplements)"] = [len(ok), sum(int(float(r["columns"] or 0)) for r in ok)]
    prog = json.load(open(os.path.join(PF_STORE, "progress.json")))
    note = ("P. falciparum public datasets processed by ParaScape (tier-1 store read %s: %s of %s queued tier-1 "
            "datasets of all Plasmodium species done, %s RNA-seq runs), plus the published tables of the 2026-11-18 "
            "table. Rows count P. falciparum only; microarrays and gene tables count the studies whose genes could be "
            "read." % (datetime.date.today().isoformat(), prog.get("done"), prog.get("queued"), prog.get("rna_runs_done")))
    return rows, note


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--organism", choices=("tg", "pf"), required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    dj = json.load(open(DATASETS_JSON))
    notes = []
    if a.organism == "tg":
        rows, sub = tg_reprocessed(dj)
        for k, v in registry_rows("Tg").items():
            s = rows.setdefault(k, [0, 0])
            s[0] += v[0]
            s[1] += v[1]
        notes.append("Reprocessed RNA-seq: the studies on the datasets page (built %s); proteomics: the PRIDE "
                     "projects whose uniform re-search has finished, the rest are still being searched."
                     % dj["meta"].get("built", "?"))
    else:
        rows, sub = registry_rows("Pf"), None
        more, note = pf_tier1()
        for k, v in more.items():
            s = rows.setdefault(k, [0, 0])
            s[0] += v[0]
            s[1] += v[1]
        notes.append(note)
    notes.append("Samples include controls; for published tables they are the value columns a dataset gives "
                 "(conditions and replicates), at least one per dataset. Studies count datasets, so a paper "
                 "with two modalities is counted twice.")
    order = sorted(rows, key=lambda k: (-rows[k][1], k))
    out_rows = []
    for k in order:
        out_rows.append({"modality": k, "studies": rows[k][0], "samples": rows[k][1]})
        if sub and k == "Proteomics (MS, re-searched)":
            out_rows.append({"modality": sub[0], "studies": sub[1], "samples": sub[2], "sub": True})
    total = {"studies": sum(v[0] for v in rows.values()), "samples": sum(v[1] for v in rows.values())}
    res = {"organism": a.organism, "computed": datetime.date.today().isoformat(), "rows": out_rows,
           "total": total, "notes": notes}
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(res, f, indent=1)
    for r in out_rows:
        print(("  " if r.get("sub") else "") + r["modality"], r["studies"], r["samples"], sep="\t")
    print("Total", total["studies"], total["samples"], sep="\t")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
