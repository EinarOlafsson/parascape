"""Stage 4a of the Affinage runs: fetch what each paper's experiments were done in, from its deposits and Methods.

Einar, 2026-12-11: "Why are you looking at the abstract? You should look at the accession database
metadata. The information should be there. And if it is not there it should be in the methods section
or ncbi for nih funded research." The readers took strain and stage from the abstract only, so almost
every finding came out strain "unspecified". This stage fetches, for every paper behind a finding:

1. the accession records linked to it: NCBI elink pubmed -> gds (GEO), sra, bioproject, biosample; the
   GEO sample characteristics of each linked series; the BioSample attributes (strain, isolate,
   dev_stage, cell_type, host, ...) of each linked sample, project and SRA run; and the PRIDE projects
   whose publication is that PubMed id (one PRIDE search per organism keyword, matched on `pubmedID`);
2. the full text, for its Methods: elink pubmed -> pmc (link name `pubmed_pmc`, NOT the default
   `pubmed_pmc_refs`, which lists the papers that CITE it), then the PMC XML by NCBI efetch (20 a
   request), the NCBI BioC (PMC open access) JSON where efetch gives no body, and Europe PMC
   full-text XML last (it answers in about 15 s). Accession numbers written in the full
   text (GSE, PXD, PRJNA/PRJEB, SAMN/SAMEA) are fetched as well: a deposit the paper names is linked
   to it even when NCBI has no link.

Nothing is interpreted here: `stage4_context_extract.py` reads the cache. Every reply is cached under
`<work>/context_cache/`, one file per item, and an item that has a file is never fetched again, so the
stage resumes where it stopped. NCBI: tool `parascape-literature`, no e-mail and no key, at most
3 requests a second (one every 0.36 s here). Europe PMC and PRIDE get the same pacing.

usage: stage4_context_fetch.py WORK_FOLDER [toxo|pf|pb] [--done MARKER]
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = {"tool": "parascape-literature"}          # no e-mail, no key (Einar, 2026-12-10)
DELAY = 0.36                                     # under 3 requests a second
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
BIOC = "https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/{pmcid}/unicode"
PRIDE = "https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword={kw}&pageSize=100&page={page}"
PRIDE_KEYWORDS = {"toxo": ("Toxoplasma",), "pf": ("Plasmodium", "malaria"),
                  "pb": ("Plasmodium", "malaria")}
LINK_DBS = ("gds", "sra", "bioproject", "biosample")
#: A project or series links to many samples, which almost always share their parasite attributes;
#: the first ones are enough to read the strain and stage from, and keep the run polite.
MAX_SAMPLES_PER_PROJECT = 40
#: Accession numbers as written in a paper's data-availability text.
ACCESSION_RE = re.compile(r"\b(GSE\d{3,8}|PXD\d{6}|PRJ(?:NA|EB|DB)\d{3,9}|SAM(?:N|EA|D)\d{5,11})\b")

_last = [0.0]


def get(url: str, params: dict | None = None, binary: bool = False, tries: int = 4, missing=(400, 404)):
    """One polite GET: paced, retried on a server error or a 429, None on a code in `missing`.

    Europe PMC answers 500 for an article it has no full text of, so its calls pass 500 in `missing`.
    """
    if params:
        url = url + ("&" if "?" in url else "?") + urllib.parse.urlencode(params, doseq=True)
    for attempt in range(tries):
        wait = DELAY - (time.time() - _last[0])
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "parascape-literature"})
            with urllib.request.urlopen(req, timeout=60) as r:
                data = r.read()
            return data if binary else data.decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            if e.code in missing:
                return None
            time.sleep((10 if e.code == 429 else 2) * (attempt + 1))
        except Exception:  # noqa: BLE001 -- network errors are retried, then reported
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"failed after {tries} tries: {url[:200]}")


def write_gz(path: Path, text: str) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with gzip.open(tmp, "wt", encoding="utf-8") as f:
        f.write(text)
    tmp.replace(path)


def write_json(path: Path, obj) -> None:
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj))
    tmp.replace(path)


def paper_pmids(work: Path) -> list[str]:
    """Every pmid behind a finding (both pmids of a shared abstract)."""
    F = pd.read_parquet(work / "tables" / "literature_findings.parquet", columns=["pmid", "pmids"])
    return sorted({p for row in F.pmids.astype(str) for p in row.split(";") if p.strip()} | set(F.pmid.astype(str)),
                  key=int)


def elinks(pmids: list[str], cache: Path, log) -> dict:
    """pmid -> {db: [uids]} for the accession databases and PMC, 100 pmids per request."""
    d = cache / "elink"; d.mkdir(parents=True, exist_ok=True)
    todo = [p for p in pmids if not (d / f"{p}.json").exists()]
    log(f"elink: {len(pmids) - len(todo)} cached, {len(todo)} to fetch")
    for i in range(0, len(todo), 100):
        chunk = todo[i:i + 100]
        out = {p: {} for p in chunk}
        for db in LINK_DBS + ("pmc",):
            txt = get(f"{EUTILS}/elink.fcgi", {"dbfrom": "pubmed", "db": db, "linkname": f"pubmed_{db}",
                                               "id": chunk, "retmode": "json", **TOOL})
            for ls in (json.loads(txt).get("linksets", []) if txt else []):
                for p in ls.get("ids", []):
                    for ldb in ls.get("linksetdbs", []):
                        if ldb.get("linkname") == f"pubmed_{db}":
                            out[str(p)][db] = [str(x) for x in ldb.get("links", [])]
        for p, links in out.items():
            write_json(d / f"{p}.json", links)
        log(f"  elink {i + len(chunk)}/{len(todo)}")
    return {p: json.loads((d / f"{p}.json").read_text()) for p in pmids}


def esummary(db: str, uids: list[str], cache: Path, log) -> dict:
    """uid -> esummary record, cached per uid."""
    d = cache / f"esummary_{db}"; d.mkdir(parents=True, exist_ok=True)
    todo = sorted({u for u in uids if not (d / f"{u}.json").exists()})
    for i in range(0, len(todo), 150):
        chunk = todo[i:i + 150]
        txt = get(f"{EUTILS}/esummary.fcgi", {"db": db, "id": ",".join(chunk), "retmode": "json", **TOOL})
        res = json.loads(txt).get("result", {}) if txt else {}
        for u in chunk:
            write_json(d / f"{u}.json", res.get(u, {}))
        log(f"  esummary {db} {i + len(chunk)}/{len(todo)}")
    return {u: json.loads((d / f"{u}.json").read_text()) for u in uids if (d / f"{u}.json").exists()}


def geo_samples(gse: str, cache: Path) -> None:
    """GEO sample records (characteristics, source, organism) of one series, brief SOFT text."""
    d = cache / "geo_soft"; d.mkdir(parents=True, exist_ok=True)
    f = d / f"{gse}.txt.gz"
    if f.exists():
        return
    txt = get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",
              {"acc": gse, "targ": "gsm", "view": "brief", "form": "text"}) or ""
    # Keep only the lines that describe samples; a big series' brief text is mostly repeats.
    keep = [l for l in txt.splitlines() if l.startswith(("^SAMPLE", "!Sample_title", "!Sample_source_name",
                                                         "!Sample_organism", "!Sample_characteristics"))]
    write_gz(f, "\n".join(keep))


def biosamples(uids: list[str], cache: Path, log) -> None:
    """BioSample attributes, parsed, one JSON per uid."""
    d = cache / "biosample"; d.mkdir(parents=True, exist_ok=True)
    todo = sorted({u for u in uids if not (d / f"{u}.json").exists()})
    for i in range(0, len(todo), 100):
        chunk = todo[i:i + 100]
        txt = get(f"{EUTILS}/efetch.fcgi", {"db": "biosample", "id": ",".join(chunk), "retmode": "xml", **TOOL})
        got = {}
        if txt:
            for bs in ET.fromstring(txt).iter("BioSample"):
                attrs = {a.get("attribute_name") or a.get("harmonized_name") or "": (a.text or "")
                         for a in bs.iter("Attribute")}
                org = bs.find(".//Organism")
                got[str(bs.get("id"))] = {"accession": bs.get("accession"),
                                          "organism": org.get("taxonomy_name") if org is not None else "",
                                          "title": (bs.findtext(".//Title") or ""), "attributes": attrs}
        for u in chunk:
            write_json(d / f"{u}.json", got.get(u, {}))
        log(f"  biosample {i + len(chunk)}/{len(todo)}")


def link_out(dbfrom: str, db: str, uids: list[str], cache: Path) -> dict:
    """uid -> linked uids (gds/sra/bioproject -> biosample), cached per uid, capped per uid."""
    d = cache / f"elink_{dbfrom}_{db}"; d.mkdir(parents=True, exist_ok=True)
    for u in sorted(set(uids)):
        f = d / f"{u}.json"
        if f.exists():
            continue
        txt = get(f"{EUTILS}/elink.fcgi", {"dbfrom": dbfrom, "db": db, "id": u, "retmode": "json", **TOOL})
        links = []
        for ls in (json.loads(txt).get("linksets", []) if txt else []):
            for ldb in ls.get("linksetdbs", []):
                if ldb.get("dbto") == db:
                    links += [str(x) for x in ldb.get("links", [])]
        write_json(f, links[:MAX_SAMPLES_PER_PROJECT])
    return {u: json.loads((d / f"{u}.json").read_text()) for u in set(uids)}


def esearch_uids(db: str, term: str, cache: Path) -> list[str]:
    """uids for an accession written in a paper (GSE..., PRJNA..., SAMN...)."""
    d = cache / f"esearch_{db}"; d.mkdir(parents=True, exist_ok=True)
    f = d / f"{term}.json"
    if not f.exists():
        txt = get(f"{EUTILS}/esearch.fcgi", {"db": db, "term": f"{term}[Accession]" if db != "gds" else f"{term}[ACCN]",
                                            "retmode": "json", "retmax": 5, **TOOL})
        write_json(f, json.loads(txt).get("esearchresult", {}).get("idlist", []) if txt else [])
    return json.loads(f.read_text())


def fulltext_batch(pmcids: list[str], cache: Path, log) -> None:
    """NCBI PMC efetch, 20 articles a request: the body of every PMC article the publisher lets out.

    Articles whose record has no <body> (a scanned back issue, a publisher that withholds the XML)
    are left for `fulltext` to try elsewhere.
    """
    d = cache / "fulltext"; d.mkdir(parents=True, exist_ok=True)
    tried = d / "_efetch_tried.txt"
    done = set(tried.read_text().split()) if tried.exists() else set()
    todo = [p for p in pmcids if p not in done and not any((d / f"{p}{s}").exists()
                                                           for s in (".xml.gz", ".bioc.json.gz", ".none"))]
    for i in range(0, len(todo), 20):
        chunk = todo[i:i + 20]
        x = get(f"{EUTILS}/efetch.fcgi", {"db": "pmc", "id": ",".join(c[3:] for c in chunk), "retmode": "xml", **TOOL})
        for art in re.findall(r"<article[\s>].*?</article>", x or "", flags=re.S):
            ids = re.findall(r'<article-id pub-id-type="(?:pmc|pmcid|pmcaid)">(?:PMC)?(\d+)</article-id>', art)
            hit = next((f"PMC{n}" for n in ids if f"PMC{n}" in chunk), None)
            if hit and "<body" in art:
                write_gz(d / f"{hit}.xml.gz", art)
        with open(tried, "a") as f:
            f.write("\n".join(chunk) + "\n")
        if (i // 20) % 10 == 0:
            log(f"  PMC efetch {i + len(chunk)}/{len(todo)}")


def _is_json(text: str) -> bool:
    """BioC answers a missing article with 200 and "[Error] : No result can be found"."""
    try:
        json.loads(text)
        return True
    except ValueError:
        return False


def fulltext(pmcid: str, cache: Path) -> str:
    """A cached body, else NCBI BioC (open access) JSON, else Europe PMC XML; `.none` when none has one."""
    d = cache / "fulltext"; d.mkdir(parents=True, exist_ok=True)
    for suffix in (".xml.gz", ".bioc.json.gz", ".none"):
        if (d / f"{pmcid}{suffix}").exists():
            return suffix
    # 2026-12-11: one server error must not stop the run (BioC failed 4x on PMC1876535 and the whole
    # Pf fetch died). A failed source falls through; if a source FAILED (not "missing"), no .none
    # marker is written, so the next run tries that paper again.
    errored = False
    try:
        b = get(BIOC.format(pmcid=pmcid), missing=(400, 404, 500))
    except RuntimeError:
        b, errored = None, True
    if b and _is_json(b):
        write_gz(d / f"{pmcid}.bioc.json.gz", b)
        return ".bioc.json.gz"
    # Europe PMC answers slowly (about 15 s), so it is the last resort.
    try:
        x = get(EPMC.format(pmcid=pmcid), missing=(400, 404, 500))
    except RuntimeError:
        x, errored = None, True
    if x and "<body" in x:
        write_gz(d / f"{pmcid}.xml.gz", x)
        return ".xml.gz"
    if not errored:
        (d / f"{pmcid}.none").write_text("")
    return ".none"


def fulltext_accessions(pmcid: str, suffix: str, cache: Path) -> list[str]:
    if suffix == ".none":
        return []
    with gzip.open(cache / "fulltext" / f"{pmcid}{suffix}", "rt", encoding="utf-8") as f:
        return sorted(set(ACCESSION_RE.findall(f.read())))


def pride(organism: str, cache: Path, log) -> None:
    """Every PRIDE project for the organism keywords, with its references, one file per page."""
    d = cache / "pride"; d.mkdir(parents=True, exist_ok=True)
    for kw in PRIDE_KEYWORDS[organism]:
        page = 0
        while True:
            f = d / f"{kw}_{page:03d}.json"
            if not f.exists():
                txt = get(PRIDE.format(kw=urllib.parse.quote(kw), page=page))
                rows = json.loads(txt) if txt else []
                write_json(f, rows)
            rows = json.loads(f.read_text())
            if len(rows) < 100:
                break
            page += 1
        log(f"  PRIDE {kw}: {page + 1} pages")


def pride_project(acc: str, cache: Path) -> None:
    d = cache / "pride_project"; d.mkdir(parents=True, exist_ok=True)
    f = d / f"{acc}.json"
    if not f.exists():
        txt = get(f"https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}")
        write_json(f, json.loads(txt) if txt else {})


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("work"); ap.add_argument("organism", choices=("toxo", "pf", "pb"))
    ap.add_argument("--done", help="marker file written when the stage finishes")
    ap.add_argument("--limit", type=int, default=0, help="first N papers only (a pilot)")
    a = ap.parse_args(argv)
    work = Path(a.work); cache = work / "context_cache"; cache.mkdir(exist_ok=True)
    t0 = time.time()

    def log(msg):
        print(f"[{time.strftime('%H:%M:%S')}] {a.organism} {msg}", flush=True)

    pmids = paper_pmids(work)
    if a.limit:
        pmids = pmids[:a.limit]
    log(f"{len(pmids)} papers")
    links = elinks(pmids, cache, log)
    pride(a.organism, cache, log)

    # GEO: series records, then each series' sample characteristics.
    gds = sorted({u for v in links.values() for u in v.get("gds", [])})
    summ = esummary("gds", gds, cache, log)
    series = sorted({s.get("accession") for s in summ.values() if str(s.get("entrytype", "")).upper() == "GSE"})
    log(f"GEO: {len(gds)} gds uids, {len(series)} series")
    for n, gse in enumerate(series):
        geo_samples(gse, cache)
        if n % 50 == 0:
            log(f"  GEO soft {n}/{len(series)}")

    # BioSample: direct links, through BioProject, through SRA.
    bs = {u for v in links.values() for u in v.get("biosample", [])}
    for db in ("bioproject", "sra"):
        uids = sorted({u for v in links.values() for u in v.get(db, [])})
        log(f"{db}: {len(uids)} uids")
        for got in link_out(db, "biosample", uids, cache).values():
            bs |= set(got)

    # Full text: Methods, and the accession numbers the paper writes.
    pmc = {p: ("PMC" + v["pmc"][0]) for p, v in links.items() if v.get("pmc")}
    log(f"full text: {len(pmc)} of {len(pmids)} papers in PMC")
    fulltext_batch(sorted(set(pmc.values())), cache, log)
    written = {}
    for n, (p, pmcid) in enumerate(sorted(pmc.items())):
        suffix = fulltext(pmcid, cache)
        written[p] = fulltext_accessions(pmcid, suffix, cache)
        if n % 100 == 0:
            log(f"  full text {n}/{len(pmc)} ({time.time() - t0:.0f} s)")
    write_json(cache / "fulltext_accessions.json", written)

    # Deposits the paper writes but NCBI does not link: GEO series and BioSamples by accession.
    named = sorted({acc for v in written.values() for acc in v})
    log(f"accessions written in full texts: {len(named)}")
    for acc in named:
        if acc.startswith("GSE"):
            geo_samples(acc, cache)
        elif acc.startswith("PXD"):
            pride_project(acc, cache)
        elif acc.startswith("PRJ"):
            for u in esearch_uids("bioproject", acc, cache):
                bs |= set(link_out("bioproject", "biosample", [u], cache)[u])
        elif acc.startswith("SAM"):
            bs |= set(esearch_uids("biosample", acc, cache))
    biosamples(sorted(bs), cache, log)
    log(f"done in {time.time() - t0:.0f} s")
    if a.done:
        Path(a.done).write_text(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
