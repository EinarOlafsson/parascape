"""Every dataset ParaScape uses, with a link to the data and to the original publication, for the website.

Einar, 2026-12-04: a datasets page detailing all the datasets, with links to the dataset and the original
publication on NCBI, the NCBI links shown as PMIDs with "PMID" in front.

Four sources, because ParaScape holds its data in four shapes:

  curated     `parascape.datasets.REGISTRY` -- the hand-described datasets (tables from papers, screens,
              localisation, references), each with its accession and PMID where confirmed.
  rna         the uniformly requantified RNA-seq studies, from the quantification plan (one row per study).
  proteomics  the PRIDE projects in the uniform re-search (`pride_ms_uniform_selection.json`, keep list).
  chromatin   ATAC-seq / ChIP-seq studies in the chromatin store, and the RIP-seq studies.

PMIDs, in order of trust: the registry's own (hand-checked); our GEO catalogue (`catalogue_coverage.tsv`);
PRIDE's project record; NCBI's link from the BioProject or GEO series to PubMed. A study with no linked
publication gets none -- it is listed as unpublished or unlinked, never given a guessed PMID.

NCBI E-utilities are called at under three requests a second with a generic tool name and no contact
details. Results are cached in --cache so a rerun does not query again.

    python scripts/site/build_datasets_page.py --out DIR [--cache FILE]
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

AUDIT = "/nas_mnt/carruthers/Einar/parascape_omics/processing_audit"
PLAN = os.path.expanduser("~/.cache/parascape-downloads/automation/plan.jsonl")
CHROM = ["/media/carruthers/mnt2/parascape/chromatin_scratch", "/nas_mnt/carruthers/Einar/parascape_omics/chromatin"]
RIP = "/nas_mnt/carruthers/Einar/parascape_omics/rip_merip/enrichment_pairs.parquet"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "parascape-datasets-page"


def _get(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": TOOL})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return None


class Pubmed:
    """PMIDs linked to a GEO series or BioProject by NCBI, cached."""

    def __init__(self, cache_path):
        self.path = cache_path
        self.c = json.load(open(cache_path)) if cache_path and os.path.exists(cache_path) else {}

    def save(self):
        if self.path:
            json.dump(self.c, open(self.path, "w"), indent=0)

    def _eu(self, what, **q):
        q.update(tool=TOOL, retmode="json")
        time.sleep(0.36)
        t = _get(EUTILS + what + "?" + urllib.parse.urlencode(q))
        return json.loads(t) if t else None

    def lookup(self, acc):
        if acc in self.c:
            return self.c[acc]
        db, term = ("gds", f"{acc}[ACCN]") if acc.startswith("GSE") else ("bioproject", f"{acc}[PRJA]")
        pmids = []
        s = self._eu("esearch.fcgi", db=db, term=term)
        ids = (s or {}).get("esearchresult", {}).get("idlist", [])
        if ids:
            ln = self._eu("elink.fcgi", dbfrom=db, db="pubmed", id=ids[0])
            for ls in (ln or {}).get("linksets", []):
                for d in ls.get("linksetdbs", []):
                    if d.get("dbto") == "pubmed":
                        pmids += [str(x) for x in d.get("links", [])]
        self.c[acc] = sorted(set(pmids), key=int)[:3]
        return self.c[acc]


ACC = re.compile(r"\b(GSE\d+|PXD\d+|PRJ(?:NA|DB|EB)\d+|ERP\d+|E-MTAB-\d+)\b")


def links(acc):
    """Where a study's data can be opened. An accession field with more than one accession or extra text
    ("PXD073843 / eLife Supplementary File 1") links to its first accession."""
    if not acc:
        return None
    m = ACC.search(acc)
    if not m:
        return None
    acc = m.group(1)
    if acc.startswith("GSE"):
        return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}"
    if acc.startswith("PXD"):
        return f"https://www.ebi.ac.uk/pride/archive/projects/{acc}"
    if acc.startswith(("PRJNA", "PRJDB")):
        return f"https://www.ncbi.nlm.nih.gov/bioproject/{acc}"
    if acc.startswith(("PRJEB", "ERP", "E-MTAB")):
        return (f"https://www.ebi.ac.uk/ena/browser/view/{acc}" if not acc.startswith("E-MTAB")
                else f"https://www.ebi.ac.uk/biostudies/arrayexpress/studies/{acc}")
    return None


def page_url(url):
    """A registry source URL as a link a reader can open, or None. Download recipes are not pages: URL
    templates ({acc}, <study>) are dropped; VEuPathDB service reports (login only since release 71) and
    Current_Release downloads (gone) become the site's search or downloads page; Europe PMC REST calls
    become the PMC article; bare API endpoints are dropped. Checked with curl on 2026-12-06."""
    if not url or re.search(r"[{}<>]", url):
        return None
    m = re.match(r"(https://(?:toxodb|plasmodb)\.org/\w+)/service/record-types/(\w+)/searches/(\w+)/", url)
    if m:
        return f"{m.group(1)}/app/search/{m.group(2)}/{m.group(3)}"
    m = re.match(r"https://(toxodb|plasmodb)\.org/common/downloads/", url)
    if m:
        return f"https://{m.group(1)}.org/{'toxo' if m.group(1) == 'toxodb' else 'plasmo'}/app/downloads"
    m = re.match(r"https://www\.ebi\.ac\.uk/europepmc/webservices/rest/(PMC\d+)/", url)
    if m:
        return f"https://pmc.ncbi.nlm.nih.gov/articles/{m.group(1)}/"
    if re.match(r"https://eutils\.ncbi\.nlm\.nih\.gov/|https://www\.ebi\.ac\.uk/ena/portal/api/|https://alphafold\.ebi\.ac\.uk/api/", url):
        return None
    return url


def curated():
    from parascape import datasets as D
    out = []
    for d in D.REGISTRY:
        out.append({"name": d.name, "kind": d.kind, "level": d.level, "organism": d.organism,
                    "accession": d.accession, "data_url": links(d.accession) or page_url(d.url),
                    "pmids": [d.pmid] if d.pmid else [], "citation": d.citation, "coverage": d.coverage})
    return out


def catalogue():
    rows = list(csv.DictReader(open(f"{AUDIT}/catalogue_coverage.tsv"), delimiter="\t"))
    return {r["accession"]: r for r in rows}


def rna(cat, pm):
    by = collections.defaultdict(list)
    for line in open(PLAN):
        r = json.loads(line)
        by[r["study_accession"]].append(r)
    out = []
    for prj, rs in sorted(by.items()):
        gse = next((r["study"] for r in rs if str(r.get("study", "")).startswith("GSE")), None)
        c = cat.get(gse) if gse else None
        pmids = [p.strip() for p in (c.get("pubmed") or "").replace(",", ";").split(";") if p.strip()] if c else []
        if not pmids:
            pmids = pm.lookup(gse) if gse else []
        if not pmids:
            pmids = pm.lookup(prj)
        org = "P. falciparum" if any("Pf3D7" in str(r.get("references")) for r in rs) else "T. gondii"
        strat = collections.Counter(r.get("library_strategy", "") for r in rs).most_common(1)[0][0]
        out.append({"accession": gse or prj, "bioproject": prj, "data_url": links(gse or prj),
                    "title": (c or {}).get("title") or "", "runs": len(rs), "organism": org, "assay": strat,
                    "pmids": pmids})
    return out


def proteomics():
    sel = json.load(open(f"{AUDIT}/pride_ms_uniform_selection.json"))
    held = json.load(open(os.path.expanduser("~/.local/state/parascape-ms-uniform/held.json")))
    out = []
    for p in sel["keep"]:
        acc = p["project"]
        t = _get(f"https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}")
        pmids, title = [], p.get("title", "")
        if t:
            try:
                j = json.loads(t)
                title = j.get("title") or title
                for ref in j.get("references", []) or []:
                    pid = ref.get("pubmedID") or ref.get("pubmedId")
                    if pid and str(pid) not in ("0", "None"):
                        pmids.append(str(pid))
            except ValueError:
                pass
        time.sleep(0.2)
        out.append({"accession": acc, "data_url": links(acc), "title": title, "organism": p.get("taxa", ""),
                    "status": "held: " + held[acc].split(".")[0] if acc in held else "re-searched",
                    "pmids": sorted(set(pmids))})
    return out


def chromatin_and_rip(pm):
    out = []
    seen = set()
    for root in CHROM:
        if os.path.isdir(root):
            for d in sorted(os.listdir(root)):
                if d.startswith("PRJ") and d not in seen:
                    seen.add(d)
                    out.append({"accession": d, "data_url": links(d), "assay": "ATAC-seq / ChIP-seq",
                                "pmids": pm.lookup(d)})
    try:
        import pandas as pd
        for s in sorted(pd.read_parquet(RIP, columns=["study"])["study"].astype(str).unique()):
            out.append({"accession": s, "data_url": links(s), "assay": "RIP-seq / MeRIP", "pmids": pm.lookup(s)})
    except Exception:
        pass
    return out


PF_STORE = "/nas_mnt/carruthers/Einar/parascape_omics_plasmodium"
PF_DISCOVERY = "/media/carruthers/mnt2/parascape/plasmodium/discovery/datasets.tsv"


def pf_tier1(data, pm):
    """P. falciparum studies processed in the Plasmodium tier-1 store (instruction 109), added to the rna,
    proteomics and chromatin sections. Titles and PMIDs from the discovery table (the repository records it read),
    then NCBI's link to PubMed; an RNA study already listed (the earlier P. falciparum batch quantified in the
    Toxoplasma store) is updated, not repeated."""
    import glob
    disc = {}
    for r in csv.DictReader(open(PF_DISCOVERY), delimiter="\t"):
        for k in [r["accession"]] + [x for x in r.get("other_ids", "").split(";") if x]:
            disc.setdefault(k, r)

    def pmids(*accs):
        for a in accs:
            r = disc.get(a)
            if r and r.get("pmid"):
                return [p.strip() for p in r["pmid"].replace(",", ";").split(";") if p.strip()]
        for a in accs:
            got = pm.lookup(a) if a else []
            if got:
                return got
        return []

    runs = collections.Counter()
    for f in glob.glob(os.path.join(PF_STORE, "rnaseq", "*", "*", "done.json")):
        d = json.load(open(f))
        if d.get("species") == "P. falciparum":
            runs[d["study"]] += 1
    have = {r.get("bioproject") or r["accession"]: r for r in data["rna"]}
    for prj, n in sorted(runs.items()):
        r = disc.get(prj, {})
        gse = next((x for x in r.get("other_ids", "").split(";") if x.startswith("GSE")), None)
        row = have.get(prj)
        if row is not None:
            row["runs"] = max(int(row.get("runs") or 0), n)
            continue
        data["rna"].append({"accession": gse or prj, "bioproject": prj, "data_url": links(gse or prj),
                            "title": r.get("title", ""), "runs": n, "organism": "P. falciparum", "assay": "RNA-Seq",
                            "pmids": pmids(prj, gse)})
    for f in sorted(glob.glob(os.path.join(PF_STORE, "prepared_ms_uniform", "*", "done.json"))):
        d = json.load(open(f))
        if "/Pf3D7/" not in str(d.get("fasta", "")):
            continue
        acc = d.get("project") or os.path.basename(os.path.dirname(f))
        r = disc.get(acc, {})
        data["proteomics"].append({"accession": acc, "data_url": links(acc), "title": r.get("title", ""),
                                   "organism": "Plasmodium falciparum", "status": "re-searched", "pmids": pmids(acc)})
    for f in sorted(glob.glob(os.path.join(PF_STORE, "chromatin", "PRJ*", "done.json"))):
        acc = os.path.basename(os.path.dirname(f))
        data["chromatin"].append({"accession": acc, "data_url": links(acc), "assay": "ATAC-seq / ChIP-seq",
                                  "organism": "P. falciparum", "pmids": pmids(acc)})
    pm.save()


RESOLVED = os.path.join(ROOT, "data", "dataset_publications_resolved.tsv")


def resolved_publications(path=RESOLVED):
    """Publications found from primary sources for studies whose repository record lists none
    (instruction 127): accession -> row of data/dataset_publications_resolved.tsv. Columns: accession, pmid,
    doi, title, year, source (repository / full-text mention / preprint), evidence."""
    if not os.path.exists(path):
        return {}
    return {r["accession"]: r for r in csv.DictReader(open(path), delimiter="\t") if r.get("accession")}


def apply_resolved(data, res=None):
    """Fill gaps only: a repository-derived PMID always wins over a resolved one."""
    res = resolved_publications() if res is None else res
    import re
    n = 0
    for sec in ("curated", "rna", "chromatin", "proteomics"):
        for r in data.get(sec, []):
            if r.get("pmids"):
                continue
            keys = [r.get("accession") or "", r.get("bioproject") or ""]
            keys += re.findall(r"(?:PXD|MSV|JPST|GSE|PRJ[A-Z]{1,2}|ERP|SRP)\d+", " ".join(keys))
            hits = [res[k] for k in dict.fromkeys(keys) if k in res]
            if not hits:
                continue
            pm = [h["pmid"] for h in hits if h.get("pmid")]
            if pm:
                r["pmids"] = list(dict.fromkeys(pm))
            hit = hits[0]
            r["publication"] = {k: hit.get(k, "") for k in ("pmid", "doi", "title", "year", "source")}
            n += 1
    return n


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--cache", default=None)
    ap.add_argument("--relink", default=None, metavar="DATASETS_JSON",
                    help="re-derive only the links (and the curated rows) of an existing datasets.json, without "
                         "querying NCBI again; writes OUT/datasets.json")
    a = ap.parse_args(argv)
    if a.relink:
        data = json.load(open(a.relink))
        data["curated"] = curated()
        for sec in ("rna", "chromatin", "proteomics"):
            for r in data[sec]:
                r["data_url"] = links(r.get("accession"))
        apply_resolved(data)
        secs = [data[k] for k in ("curated", "rna", "chromatin", "proteomics")]
        data["meta"].update(datasets=sum(map(len, secs)), with_pmid=sum(1 for sec in secs for r in sec if r.get("pmids")),
                            relinked=time.strftime("%Y-%m-%d"))
        os.makedirs(a.out, exist_ok=True)
        json.dump(data, open(os.path.join(a.out, "datasets.json"), "w"), separators=(",", ":"))
        print("relinked", sum(len(data[k]) for k in ("curated", "rna", "chromatin", "proteomics")), flush=True)
        return 0
    os.makedirs(a.out, exist_ok=True)
    pm = Pubmed(a.cache)
    cat = catalogue()
    data = {"curated": curated()}
    print("curated", len(data["curated"]), flush=True)
    data["rna"] = rna(cat, pm); pm.save(); print("rna studies", len(data["rna"]), flush=True)
    data["chromatin"] = chromatin_and_rip(pm); pm.save(); print("chromatin+rip", len(data["chromatin"]), flush=True)
    data["proteomics"] = proteomics(); print("proteomics", len(data["proteomics"]), flush=True)
    pf_tier1(data, pm)
    print("with P. falciparum tier 1: rna", len(data["rna"]), "proteomics", len(data["proteomics"]),
          "chromatin", len(data["chromatin"]), flush=True)
    apply_resolved(data)
    n_pm = sum(1 for sec in data.values() for r in sec if r.get("pmids"))
    n = sum(len(sec) for sec in data.values())
    data["meta"] = {"datasets": n, "with_pmid": n_pm, "built": time.strftime("%Y-%m-%d"),
                    "note": ("PMIDs come from the curated registry, our GEO catalogue, the PRIDE project record, "
                             "or NCBI's link from the study to PubMed. A study without one has no linked "
                             "publication; none is guessed.")}
    json.dump(data, open(os.path.join(a.out, "datasets.json"), "w"), separators=(",", ":"))
    print(json.dumps(data["meta"], indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
