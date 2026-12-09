"""Dataset quality table for the network pages: one row per dataset (study) per modality, with the sample
fingerprint checks of item 126 summed over its samples, and every sample kept for a detail view.

Einar, 2026-12-08 (instruction 129): the dataset panel (the dot right of the gene search) gets one tab per
modality with one row per dataset and everything we collect about the study data (strain confirmation,
mycoplasma, ...), a QC summary tab per modality, and a "Data quality" setting that excludes flagged
samples / studies.

Sources (read, never written):

  fingerprints   catalogue/strain_check.tsv on the T. gondii store (one row per checked run, every
                 organism; written by parascape/strain_check.py `progress`). source = reads (full check)
                 or mapping_rate (weak strain-only check of runs whose reads were already deleted).
  datasets       the datasets page list (site-src src/assets/data/parascape_datasets.json): title and
                 publication of each study, the reprocessed RNA / chromatin / proteomics studies.
  T. gondii      runs of a study: rnaseq/<study>/<run>/ on the store; chromatin runs.tsv; MS re-search
                 done.json runs; published tables: parascape.datasets.REGISTRY (same rules and sample
                 count as build_dataset_tally.py).
  Plasmodium     tier-1 manifest of the Plasmodium store, a dataset counted once its done.json /
                 unsupported.json marker exists (the rule of scripts/plasmodium/pf_store.py progress);
                 runs of an RNA study from catalogue/plan.jsonl; registry tables of Pf / Pb.

A sample with no fingerprint row is "not checked" (never blank). Nothing is dropped here: flags only; the
page decides what to exclude from the viewer's settings.

Run flags (codes the page uses):
  myco     mycoplasma contaminated (>= 100 reads per million, item 126 rule)
  strain   strain mismatch against the label
  species  parasite species or host species mismatch against the label
  lib      library facts conflict with the archive metadata (e.g. submitted PAIRED, archive holds one file)
  nc       not checked (no fingerprint, or only the weak mapping-rate strain check)
Low-confidence calls are judged on the page from `c` (lowest confidence among the calls made) against the
viewer's threshold.

    python scripts/site/build_dataset_qc.py --organism tg --out <site-src>/protected/parascape-network/assets/sealed/dataset_qc.json
    python scripts/site/build_dataset_qc.py --organism pf --out <site-src>/protected/parascape-network-pf/assets/sealed/dataset_qc.json
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

TG_STORE = "/nas_mnt/carruthers/Einar/parascape_omics"
PF_STORE = "/nas_mnt/carruthers/Einar/parascape_omics_plasmodium"
FINGERPRINTS = os.path.join(TG_STORE, "catalogue", "strain_check.tsv")
DATASETS_JSON = "/media/carruthers/mnt3/claude/site-src/src/assets/data/parascape_datasets.json"
CHROM = "/media/carruthers/mnt2/parascape/chromatin_scratch"
MS_CURATED = os.path.join(ROOT, "parascape", "data", "ms_uniform", "ms_curated_projects.tsv")
RUN_RE = re.compile(r"^[SED]RR\d+$")

#: tab id -> tab name, in the order the page shows them
TABS = [
    ("rna", "RNA-seq"), ("rip", "RIP / CLIP-seq"), ("ribo", "Ribosome profiling"), ("sc", "Single-cell RNA-seq"),
    ("lr", "Long-read RNA"), ("oseq", "Other sequencing"), ("array", "Microarray"), ("prot", "Proteomics"),
    ("ip", "IP-MS / proximity"), ("ptm", "Modifications (PTM)"), ("lopit", "Spatial proteomics"),
    ("xl", "Crosslinking MS"), ("chrom", "Chromatin"), ("meth", "DNA methylation"), ("screen", "Genetic screens"),
    ("metab", "Metabolomics / lipidomics"), ("var", "Variation"),
]
#: registry kind -> tab (kinds not listed are reference annotations, not datasets of an experiment)
KIND_TAB = {
    "RNAseq": "rna", "transcription": "rna", "scRNAseq": "sc", "LongRead": "lr", "nanopore": "lr",
    "RIPseq": "rip", "MeRIP": "rip", "microarray": "array", "Ribo-seq": "ribo", "RiboSeq": "ribo", "riboseq": "ribo",
    "CRISPR_screen": "screen", "barcode_screen": "screen", "insertion screen": "screen", "imaging_screen": "screen",
    "proteomics": "prot", "RDeeP": "prot", "IPMS": "ip", "IP-MS": "ip", "BioID": "ip", "proximity_labelling": "ip",
    "crosslink_MS": "xl", "XLMS": "xl", "LOPIT": "lopit",
    "phosphoproteomics": "ptm", "acetylation": "ptm", "lactylation": "ptm", "myristoylation": "ptm",
    "palmitoylation": "ptm", "ATACseq": "chrom", "ChIPseq": "chrom", "CUTandTAG": "chrom", "ChIPchip": "chrom",
    "metabolomics": "metab", "lipidomics": "metab", "variation": "var", "in_vitro_evolution": "var",
}
#: Plasmodium tier-1 manifest modality -> tab (None = reference data, not a dataset of an experiment)
PF_MOD_TAB = {
    "bulk RNA-seq": "rna", "RIP/CLIP-seq": "rip", "microarray": "array", "chromatin": "chrom",
    "proteomics: whole proteome": "prot", "proteomics: secretome/EV": "prot", "proteomics: IP/pull-down/proximity": "ip",
    "proteomics: PTM": "ptm", "proteomics: spatial/LOPIT": "lopit", "proteomics: crosslinking MS": "xl",
    "metabolomics/lipidomics": "metab", "genetic screen": "screen", "DNA methylation": "meth",
    "other sequencing": "oseq", "structures (AlphaFold DB)": None, "reference genome": None,
    "interaction (STRING)": None, "orthology": None, "curated (ParaScape registry)": None,
}
#: organism codes of the fingerprint table on each page
PAGE_ORGS = {"tg": {"toxoplasma"}, "pf": {"pf", "pb", "pv", "pk", "py", "pc", "pcy", "pkn", "pch"}}
REG_ORGS = {"tg": {"Tg"}, "pf": {"Pf", "Pb"}}
#: gene-card values that come from one dataset (short key in the page's gene table -> registry key)
CARD_COLUMNS = {"ees": "ees_vs_tachyzoite_log2", "sx8": "sexual_stage_8dpi_log2fc", "mero": "rna51780_mero_r3",
                "bz28": "invivo_BZ_28DPI_1", "bz90": "invivo_BZ_90DPI_1", "bz120": "invivo_BZ_120DPI_2"}


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def fingerprint_rows(org: str) -> dict:
    """run -> compact fingerprint (only the fields the page shows)."""
    out = {}
    if not os.path.exists(FINGERPRINTS):
        return out
    for r in csv.DictReader(open(FINGERPRINTS), delimiter="\t"):
        if r.get("organism") not in PAGE_ORGS[org]:
            continue
        reads = r.get("source") == "reads"
        flags = []
        if r.get("mycoplasma_status") == "contaminated":
            flags.append("myco")
        if r.get("strain_status") == "mismatch":
            flags.append("strain")
        if r.get("species_status") == "mismatch" or r.get("host_status") == "mismatch":
            flags.append("species")
        if r.get("library_status") == "mismatch":
            flags.append("lib")
        if not reads:
            flags.append("nc")
        confs = [_f(r.get(k)) for k, call in (("strain_confidence", r.get("call") in ("strain", "mixed")),
                                              ("species_confidence", bool(r.get("species_called"))))
                 if call]
        confs = [c for c in confs if c is not None]
        viruses = r.get("viruses_detected") or ""
        out[r["run"]] = {k: v for k, v in {
            "r": r["run"], "study": r.get("study"), "o": r.get("organism"),
            "src": "reads" if reads else "mapping rate (weak)",
            "lab": r.get("label") or "", "labt": r.get("label_type") or "",
            "call": r.get("called") or "", "callk": r.get("call") or "", "ctype": r.get("called_type") or "",
            "within": r.get("called_within") or "", "sites": r.get("informative_sites") or "",
            "sc": _f(r.get("strain_confidence") or r.get("confidence")),
            "st": r.get("strain_status") or "undetermined", "ev": r.get("strain_evidence") or "",
            "sp": r.get("species_called") or "", "ss": r.get("species_status") or "",
            "spc": _f(r.get("species_confidence")),
            "h": r.get("host_species") or "", "hs": r.get("host_status") or "", "hc": _f(r.get("host_confidence")),
            "sex": r.get("host_sex") or "",
            "my": _f(r.get("mycoplasma_rpm")), "mt": r.get("mycoplasma_top") or "",
            "ms": r.get("mycoplasma_status") or "", "mst": r.get("mycoplasma_strain") or "",
            "v": viruses, "vr": r.get("virus_rpm") or "",
            "lib": r.get("library") or "", "lay": r.get("library_layout_from_data") or "",
            "str": r.get("strandedness") or "", "ls": r.get("library_status") or "", "lf": r.get("library_flags") or "",
            "dr": r.get("pf_drug_mutant") or "", "drx": r.get("pf_drug_mixed") or "",
            "drc": r.get("pf_drug_codons_covered") or "",
            "c": round(min(confs), 3) if confs else None, "f": flags,
            "ck": (r.get("checked") or "")[:10],
        }.items() if v not in ("", None, [])}
        out[r["run"]]["f"] = flags
        out[r["run"]]["src"] = "reads" if reads else "mapping rate (weak)"
    return out


def _pub(x: dict) -> dict | None:
    p = x.get("publication")
    if isinstance(p, dict) and (p.get("pmid") or p.get("doi")):
        return {k: p.get(k) for k in ("pmid", "doi", "title", "year") if p.get(k)}
    pm = [q for q in (x.get("pmids") or []) if q]
    if pm:
        return {"pmid": str(pm[0])}
    return None


def datasets_index(dj: dict) -> dict:
    idx = {}
    for lst in ("rna", "chromatin", "proteomics"):
        for x in dj.get(lst, []):
            for a in {x.get("accession"), x.get("bioproject")} - {None, ""}:
                idx.setdefault(a, x)
    return idx


def _runs_in(path: str) -> list:
    try:
        return sorted(d for d in os.listdir(path) if RUN_RE.match(d))
    except OSError:
        return []


def registry_datasets(org: str) -> list:
    from parascape import datasets as D
    from build_dataset_tally import STAT, COMPUTED
    out = []
    for x in D.REGISTRY:
        if x.organism not in REG_ORGS[org] or COMPUTED.search(x.name or ""):
            continue
        tab = KIND_TAB.get(x.kind)
        if not tab:
            continue
        n = max(1, len([c for c in (x.columns or ()) if not STAT.search(c)]))
        pub = {"pmid": str(x.pmid)} if x.pmid else None
        if pub and x.citation:
            pub["title"] = x.citation
        out.append({"id": "reg:" + x.key, "acc": x.accession or x.key, "tab": tab, "title": x.name,
                    "pub": pub, "cite": None if x.pmid else (x.citation or None), "n": n, "src": "published table",
                    "org": x.organism, "runs": None, "url": x.url})
    return out


def tg_datasets(dj: dict) -> list:
    out = []
    for x in dj.get("rna", []):
        if x.get("organism") != "T. gondii":
            continue
        tab = {"RNA-Seq": "rna", "RIP-Seq": "rip"}.get(x.get("assay"), "oseq")
        runs = _runs_in(os.path.join(TG_STORE, "rnaseq", x["accession"]))
        out.append({"id": x["accession"], "acc": x["accession"], "tab": tab, "title": x.get("title") or "",
                    "pub": _pub(x), "n": int(x.get("runs") or 0), "src": "reprocessed (reads)",
                    "org": "T. gondii", "runs": runs, "url": x.get("data_url"),
                    "alt": x.get("bioproject")})
    for x in dj.get("chromatin", []):
        t = os.path.join(CHROM, x["accession"], "runs.tsv")
        runs = [r["run_accession"] for r in csv.DictReader(open(t), delimiter="\t")] if os.path.exists(t) else []
        out.append({"id": x["accession"], "acc": x["accession"], "tab": "chrom", "title": x.get("title") or "",
                    "pub": _pub(x), "n": len(runs), "src": "realigned (reads)", "org": "T. gondii",
                    "runs": runs, "url": x.get("data_url")})
    ip = set()
    if os.path.exists(MS_CURATED):
        ip = {r["project"] for r in csv.DictReader(open(MS_CURATED), delimiter="\t")
              if r.get("experiment_type") == "enrichment_ip"}
    meta = {x["accession"]: x for x in dj.get("proteomics", [])}
    for f in sorted(glob.glob(os.path.join(TG_STORE, "prepared_ms_uniform", "*", "done.json"))):
        d = json.load(open(f))
        p = d.get("project") or os.path.basename(os.path.dirname(f))
        x = meta.get(p, {})
        runs = [os.path.splitext(os.path.basename(r.get("source") or ""))[0] for r in (d.get("runs") or [])]
        out.append({"id": p, "acc": p, "tab": "ip" if p in ip else "prot", "title": x.get("title") or "",
                    "pub": _pub(x), "n": len(runs), "src": "re-searched (raw spectra)", "org": "T. gondii",
                    "runs": runs, "url": x.get("data_url") or "https://www.ebi.ac.uk/pride/archive/projects/" + p})
    return out


def pf_datasets(dj: dict, didx: dict) -> list:
    store = PF_STORE
    man = list(csv.DictReader(open(os.path.join(store, "catalogue", "tier1_manifest.tsv")), delimiter="\t"))
    plan = collections.defaultdict(list)
    pp = os.path.join(store, "catalogue", "plan.jsonl")
    if os.path.exists(pp):
        for line in open(pp):
            if line.strip():
                r = json.loads(line)
                plan[r["study"]].append((r["run_accession"], r.get("library_strategy") or ""))
    titles = {}
    fl = os.path.join(store, "catalogue", "fetch_list.jsonl")
    if os.path.exists(fl):
        for line in open(fl):
            if line.strip():
                r = json.loads(line)
                titles[r["accession"]] = (r.get("title") or "", r.get("n_samples") or "")
    safe = lambda a: re.sub(r"[^A-Za-z0-9_.:-]", "_", a).replace(":", "_")
    out, seen = [], set()
    for e in man:
        tab = PF_MOD_TAB.get(e["modality"], "oseq")
        if tab is None:
            continue
        k, acc = e["kind"], e["accession"]
        runs, n, src, done_meta = None, None, "", {}
        if (acc, tab) in seen:
            continue                     # the manifest lists a few accessions twice under one modality
        seen.add((acc, tab))
        if k == "rnaseq":
            # a study listed under two modalities: each tab takes the runs of its library strategy
            want = {"rip": {"RIP-Seq"}, "rna": {"RNA-Seq"}, "oseq": {"OTHER"}}.get(tab, set())
            allr = plan.get(acc, [])
            runs = sorted(r for r, ls in allr if ls in want) or sorted(r for r, _ in allr)
            if not any(os.path.exists(os.path.join(store, "rnaseq", acc, r, "done.json")) for r in runs):
                continue
            n, src = len(runs), "reprocessed (reads)"
        elif k == "in_toxo_store":
            runs = _runs_in(os.path.join(TG_STORE, "rnaseq", acc))
            if not runs:
                continue
            n, src = len(runs), "reprocessed (reads, T. gondii store)"
        elif k == "ms":
            d = os.path.join(store, "prepared_ms_uniform", acc)
            if os.path.exists(os.path.join(d, "done.json")):
                dd = json.load(open(os.path.join(d, "done.json")))
                runs = [os.path.splitext(os.path.basename(r.get("source") or ""))[0] for r in (dd.get("runs") or [])]
                n, src = len(runs), "re-searched (raw spectra)"
            elif os.path.exists(os.path.join(d, "unsupported.json")):
                n, src = None, "raw format not searchable; published tables only"
            else:
                continue
        elif k == "chromatin":
            if not os.path.exists(os.path.join(store, "chromatin", acc, "done.json")):
                continue
            t = os.path.join(store, "chromatin", acc, "runs.tsv")
            runs = [r["run_accession"] for r in csv.DictReader(open(t), delimiter="\t")] if os.path.exists(t) else []
            n, src = len(runs) or None, "realigned (reads)"
        elif k in ("table", "array"):
            d = os.path.join(store, "arrays" if k == "array" else "tables", safe(acc), "done.json")
            if not os.path.exists(d):
                continue
            try:
                done_meta = json.load(open(d))
            except ValueError:
                done_meta = {}
            if k == "array":
                n = len([f for f in (done_meta.get("files") or []) if not str(f.get("name", "")).startswith("matrix/")]) or None
            src = "array files" if k == "array" else "published / deposited tables"
        else:
            continue
        x = didx.get(acc, {})
        t, ns = titles.get(acc, ("", ""))
        if n is None and str(ns).isdigit():
            n = int(ns)
        pub = _pub(x) if x else None
        if not pub and acc.startswith("PMC"):
            pub = {"pmc": acc}
        out.append({"id": acc, "acc": acc, "tab": tab, "title": x.get("title") or done_meta.get("title") or t or "",
                    "pub": pub, "n": n, "src": src, "org": e.get("species") or "", "runs": runs,
                    "url": x.get("data_url"), "assay": e.get("assay") or ""})
    return out


def build(org: str) -> dict:
    dj = json.load(open(DATASETS_JSON))
    didx = datasets_index(dj)
    fp = fingerprint_rows(org)
    ds = (tg_datasets(dj) if org == "tg" else pf_datasets(dj, didx)) + registry_datasets(org)
    # studies with fingerprints that are not on either list (e.g. a study still being processed)
    by_study = collections.defaultdict(list)
    for r in fp.values():
        by_study[r["study"]].append(r["r"])
    known = set()
    for d in ds:
        known.update({d["acc"], d.get("alt")} - {None})
    for st, runs in sorted(by_study.items()):
        if st in known:
            continue
        x = didx.get(st, {})
        ds.append({"id": st, "acc": st, "tab": "rna", "title": x.get("title") or "", "pub": _pub(x) if x else None,
                   "n": len(runs), "src": "reprocessed (reads), study still in progress", "org": "",
                   "runs": sorted(runs), "url": x.get("data_url")})
    # attach the runs' fingerprints: every run of a study, checked or not
    # a checked run missing from the study's run list joins the first dataset of that study that lists runs
    # (never two: an accession under two modalities splits its runs by library strategy)
    listed = {r for d in ds for r in (d["runs"] or [])}
    extra = collections.defaultdict(set)
    for d in ds:
        if d["runs"] is None:
            continue
        for a in (d["acc"], d.get("alt")):
            for r in by_study.get(a or "", []):
                if r not in listed:
                    extra[id(d)].add(r)
                    listed.add(r)
    for d in ds:
        runs = d.pop("runs")
        if runs is None:
            d["S"] = None          # no per-sample list for this dataset (published table)
            continue
        names = set(runs) | extra[id(d)]
        d["S"] = [fp.get(r) or {"r": r, "f": ["nc"]} for r in sorted(names)]
        for s in d["S"]:
            s.pop("study", None)
        if d["n"] in (None, 0) or len(d["S"]) > (d["n"] or 0):
            d["n"] = len(d["S"])
    for d in ds:
        d.pop("alt", None)
        for k in [k for k, v in d.items() if v in (None, "") and k not in ("S", "n", "pub")]:
            d.pop(k)
    card = {}
    if org == "tg":
        from parascape import datasets as D
        for short, col in CARD_COLUMNS.items():
            for x in D.REGISTRY:
                if col in (x.columns or ()):
                    card[short] = {"id": "reg:" + x.key, "name": x.name}
    tabs_used = [t for t in TABS if any(d["tab"] == t[0] for d in ds)]
    return {"organism": org, "computed": datetime.date.today().isoformat(),
            "fingerprints": {"file": "catalogue/strain_check.tsv (item 126)", "runs": len(fp),
                             "reads": sum(1 for r in fp.values() if r["src"] == "reads")},
            "tabs": [{"id": t, "name": n} for t, n in tabs_used], "datasets": ds, "card": card,
            "notes": [
                "One row per dataset (study). A sample's checks come from its reads (item 126: strain from SNP "
                "panels of every sequenced genome, species, host, mycoplasma, viruses, library facts, Pf drug "
                "alleles); runs whose reads were deleted before the checks existed have only a weak mapping-rate "
                "strain estimate and count as not checked. Modalities without reads (published tables, arrays, "
                "proteomics so far) are not checked yet.",
                "Flags never drop data; the Data quality setting in the View panel decides what is excluded."]}


def summary(res: dict) -> list:
    """QC numbers per tab (what the page's QC summary shows with no exclusions)."""
    rows = []
    for t in res["tabs"]:
        ds = [d for d in res["datasets"] if d["tab"] == t["id"]]
        S = [s for d in ds for s in (d["S"] or [])]
        chk = [s for s in S if "nc" not in s["f"]]
        c = collections.Counter(s.get("st") for s in chk)
        rows.append({"tab": t["name"], "datasets": len(ds), "samples": sum(d["n"] or 0 for d in ds),
                     "checked": len(chk), "match": c["match"], "mismatch": c["mismatch"],
                     "myco": sum(1 for s in chk if s.get("ms") == "contaminated"),
                     "lib": sum(1 for s in chk if "lib" in s["f"]),
                     "virus": sum(1 for s in chk if s.get("v"))})
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--organism", choices=("tg", "pf"), required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    res = build(a.organism)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(res, f, separators=(",", ":"))
    for r in summary(res):
        print("\t".join(str(v) for v in r.values()))
    print("datasets", len(res["datasets"]), "bytes", os.path.getsize(a.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
