"""Finding data in the public repositories, and putting it in the download queue.

WHY THIS IS IN PARASCAPE AND NOT IN A SCRIPT
============================================
Einar, 2026-12-20: "the mechanism for searching these databases and adding to the download queue
and downloading and pre-processing and adding to ParaScape, that should all be done by a module in
ParaScape, so that we do not just have some random script doing it that we might lose."

That is the whole reason this file exists. The searching had been done by a watchdog script outside
the repository, which worked but was invisible: nobody opening ParaScape could see which
repositories had been asked, when, or what they returned, and a machine that lost the script lost
the mechanism. Everything here is therefore declared rather than written into a command, and the
module beside this file draws it.

WHAT IT KNOWS, AND WHAT IT DELIBERATELY DOES NOT
================================================
It knows how to ask each repository what it holds for an organism, which answers ParaScape already
has, and which of the rest can be turned into per-gene columns with a pipeline that exists today.
It does NOT download anything and it does NOT run a pipeline: it writes a line into the download
queue, which the existing download and preparation services read. A search is cheap and safe; a
download is neither, so the two are kept apart and only the queue line crosses between them.

THE REPOSITORIES, AND WHY EACH ONE IS HERE
==========================================
Four of them were already swept daily, and three were not. The sweep that found this gap, on
2026-12-20, is worth recording because it is the argument for the three:

* ENA, PRIDE, MassIVE and jPOST were covered. For *Toxoplasma* they are essentially complete: of
  159 PRIDE projects, ParaScape held 159.
* **ProteomeXchange central** was not covered, and it is the only route to **iProX** and
  **Panorama Public**. Twenty-three *Toxoplasma* projects were invisible for that reason alone.
* **GEO** was reached only through the reads a study put in ENA, so a series whose only deposit is
  a processed matrix -- every microarray -- could not be seen.
* **SRA** and **BioStudies** close the last corners: a study that has not propagated to ENA, and
  ArrayExpress submissions that never went to GEO.

Public endpoints, no credentials, and nothing about the person is sent: the user agent names the
software and the queries carry an organism name and nothing else.
"""
from __future__ import annotations

import json
import os
import re
import time
import urllib.parse
import urllib.request
from dataclasses import dataclass, field

#: Named in every request. It says what the software is and carries nothing about who runs it.
USER_AGENT = "parascape-data-sources/1.0 (public-data search)"

#: Seconds between requests to one repository. NCBI asks for no more than three a second without a
#: key, and the slowest repository here is happier still with a pause.
PAUSE_S = 0.40

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


@dataclass(frozen=True)
class Organism:
    """One organism a search can be run for.

    :param key: the name used in file names and in the queue.
    :param name: what it is called on screen.
    :param taxon: the NCBI taxonomy identifier, used by the SRA search.
    :param terms: the names to search repositories by, widest first. Several are needed because a
        repository indexes by whatever the depositor typed, so "Cryptosporidium parvum" and
        "Cryptosporidium tyzzeri" are different searches.
    """

    key: str
    name: str
    taxon: int
    terms: tuple


#: The organisms ParaScape builds corpora for. Anything else is a search nobody has asked for.
ORGANISMS = (
    Organism("toxoplasma", "Toxoplasma gondii", 5811,
             ("Toxoplasma gondii", "Toxoplasma")),
    Organism("plasmodium", "Plasmodium", 5820,
             ("Plasmodium falciparum", "Plasmodium berghei", "Plasmodium vivax",
              "Plasmodium knowlesi", "Plasmodium yoelii", "Plasmodium chabaudi")),
    Organism("cryptosporidium", "Cryptosporidium", 5806,
             ("Cryptosporidium parvum", "Cryptosporidium hominis", "Cryptosporidium tyzzeri",
              "Cryptosporidium muris", "Cryptosporidium andersoni", "Cryptosporidium baileyi")),
)


def organism(key: str) -> Organism:
    """The organism with this key.

    :param key: one of the keys in :data:`ORGANISMS`.
    :raises KeyError: naming the key, when there is no such organism.
    """
    for o in ORGANISMS:
        if o.key == key:
            return o
    raise KeyError(key)


@dataclass(frozen=True)
class Candidate:
    """One dataset a repository holds, before anything has been decided about it.

    :param repository: which repository answered, as a :class:`Repository` key. For
        ProteomeXchange the sub-repository is kept too (``px:iProX``), because that is the whole
        reason ProteomeXchange is asked.
    :param accession: the identifier to download by.
    :param title: what the depositor called it.
    :param data_type: the kind of measurement, in whatever words the repository uses. Normalised
        by :func:`measurement` before anything is decided on it.
    :param date: release date as the repository gives it, for sorting newest first.
    :param samples: how many samples, where the repository says.
    :param note: anything else worth showing: keywords, the linked project.
    """

    repository: str
    accession: str
    title: str = ""
    data_type: str = ""
    date: str = ""
    samples: str = ""
    note: str = ""

    @property
    def url(self) -> str:
        """Where a person can read about this dataset, or an empty string when unknown."""
        a = self.accession
        if a.startswith("GSE"):
            return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}"
        if a.startswith("PXD") or a.startswith("IPX"):
            return f"https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID={a}"
        if a.startswith("MSV"):
            return f"https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession={a}"
        if a.startswith("JPST"):
            return f"https://repository.jpostdb.org/entry/{a}"
        if re.match(r"[SED]RP\d|PRJ", a):
            return f"https://www.ebi.ac.uk/ena/browser/view/{a}"
        if a.startswith(("S-", "E-")):
            return f"https://www.ebi.ac.uk/biostudies/studies/{a}"
        return ""


# ------------------------------------------------------------------------------------- what it is
#: How each repository spells a kind of measurement, mapped to the words ParaScape uses. The left
#: side is lower case and matched as a substring, longest first, so "expression profiling by array"
#: is decided before "expression profiling".
_MEASUREMENTS = (
    ("expression profiling by high throughput sequencing", "RNA-seq"),
    ("expression profiling by array", "expression array"),
    ("genome binding/occupancy profiling by genome tiling array", "chromatin"),
    ("genome binding/occupancy profiling", "chromatin"),
    ("genome variation profiling", "genome variation"),
    ("methylation profiling", "DNA methylation"),
    ("non-coding rna profiling", "non-coding RNA"),
    ("protein profiling by protein array", "protein array"),
    ("rna-seq", "RNA-seq"),
    ("ssrna-seq", "RNA-seq"),
    ("mirna-seq", "non-coding RNA"),
    ("ncrna-seq", "non-coding RNA"),
    ("ribo-seq", "ribosome profiling"),
    ("rip-seq", "RNA binding"),
    ("chip-seq", "chromatin"),
    ("atac-seq", "chromatin"),
    ("mnase-seq", "chromatin"),
    ("hi-c", "genome organisation"),
    ("bisulfite-seq", "DNA methylation"),
    ("wgs", "genome sequencing"),
    ("wga", "genome sequencing"),
    ("amplicon", "amplicon"),
    ("targeted-capture", "amplicon"),
)

#: Read from the title, and only when the repository declared no type at all. Deliberately short:
#: every entry here is a phrase that means one kind of measurement and nothing else.
_TITLE_WORDS = (
    ("rna-seq", "RNA-seq"),
    ("rnaseq", "RNA-seq"),
    ("rna sequencing", "RNA-seq"),
    ("transcriptome", "RNA-seq"),
    ("transcriptomic", "RNA-seq"),
    ("transcription profiling", "expression array"),
    ("expression profiling", "expression array"),
    ("microarray", "expression array"),
    ("chip-seq", "chromatin"),
    ("chip-chip", "chromatin"),
    ("atac-seq", "chromatin"),
    ("cut&run", "chromatin"),
    ("cut&tag", "chromatin"),
    ("ribosome profiling", "ribosome profiling"),
    ("ribo-seq", "ribosome profiling"),
    ("hi-c", "genome organisation"),
    ("proteome", "proteomics"),
    ("proteomic", "proteomics"),
)

#: What ParaScape can turn into per-gene columns today, and with which preparation. A kind that is
#: not here is still recorded as a candidate: it is reported with the reason it cannot be taken,
#: which is how the next pipeline gets asked for rather than quietly never built.
PIPELINES = {
    "RNA-seq": "rnaseq",
    "expression array": "array",
    "non-coding RNA": "rnaseq",
    "ribosome profiling": "rnaseq",
    "RNA binding": "rip",
    "chromatin": "chromatin",
    "genome organisation": "chromatin",
    "proteomics": "ms",
}

#: Why a kind cannot be taken yet, in plain words, shown beside the candidate.
NOT_YET = {
    "genome sequencing": "needs a variant pipeline, which ParaScape does not have",
    "genome variation": "needs a variant pipeline, which ParaScape does not have",
    "amplicon": "one locus, so it gives no genome-wide column",
    "DNA methylation": "needs a methylation pipeline, which ParaScape does not have",
    "protein array": "needs a protein-array pipeline, which ParaScape does not have",
    "": "the repository does not say what kind of measurement it is",
}


def measurement(candidate: Candidate) -> str:
    """What kind of measurement a candidate is, in the words ParaScape uses.

    :param candidate: the dataset as a repository described it.
    :returns: a kind such as ``"RNA-seq"`` or ``"chromatin"``, or an empty string when the
        repository said nothing recognisable. Proteomics is decided by the repository rather than
        by the text, because a mass-spectrometry repository holds nothing else.
    """
    if candidate.repository.startswith(("px", "pride", "massive", "jpost")):
        return "proteomics"
    text = (candidate.data_type or "").lower()
    for spelling, kind in _MEASUREMENTS:
        if spelling in text:
            return kind
    # ArrayExpress records their type as the bare word "study", so the kind has to come from the
    # title. A title is what the depositor wrote, not a declared field, so it is read only when
    # the repository itself said nothing, and only for the spellings that leave no room for doubt.
    title = (candidate.title or "").lower()
    for spelling, kind in _TITLE_WORDS:
        if spelling in title:
            return kind
    return ""


def integrable(candidate: Candidate) -> tuple:
    """Whether ParaScape can turn this dataset into per-gene columns today.

    :param candidate: the dataset.
    :returns: ``(pipeline, reason)``. ``pipeline`` is the preparation to run and ``reason`` is an
        empty string when it can be taken; when it cannot, ``pipeline`` is empty and ``reason``
        says why in plain words, so that the candidate stays visible as a thing to build for
        rather than disappearing from the list.
    """
    kind = measurement(candidate)
    if kind in PIPELINES:
        return PIPELINES[kind], ""
    return "", NOT_YET.get(kind, f"no preparation for {kind}")


# ------------------------------------------------------------------------------------------ http
def fetch(url: str, params: dict | None = None, timeout: int = 120, retries: int = 4,
          pause: float = PAUSE_S, headers: dict | None = None) -> bytes:
    """One GET against a public endpoint, retried with a growing pause.

    Spaces are written ``%20`` rather than ``+``: one repository answers 400 to a ``+``, and a
    search that silently returns nothing is worse than a slow one.

    :param url: the endpoint.
    :param params: query parameters, or None.
    :param timeout: seconds to wait for the whole response.
    :param retries: how many times to try before giving up.
    :param pause: seconds before the first try, multiplied by the try number after that.
    :param headers: extra request headers, which is how a sign-in is carried. Never logged.
    :returns: the body.
    :raises RuntimeError: naming the endpoint and the last error, when every try failed.
    """
    if params:
        url = url + ("&" if "?" in url else "?") + urllib.parse.urlencode(
            params, quote_via=urllib.parse.quote)
    last = None
    for k in range(retries):
        try:
            time.sleep(pause * (1 + k))
            head = {"User-Agent": USER_AGENT}
            head.update(headers or {})
            req = urllib.request.Request(url, headers=head)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:                                        # noqa: BLE001
            last = e
    raise RuntimeError(f"{url[:160]} :: {last}")


def _json(url: str, params: dict | None = None, get=None) -> object:
    """The body of a GET, read as JSON."""
    return json.loads((get or fetch)(url, params).decode("utf-8", "replace"))


# ----------------------------------------------------------------------------------- repositories
def _geo(org: Organism, get=None) -> list:
    """Every GEO series for the organism, with its type and sample count."""
    out, seen = [], set()
    for term in org.terms:
        found = _json(f"{EUTILS}/esearch.fcgi",
                      dict(db="gds", term=f'"{term}"[Organism] AND gse[Entry Type]',
                           retmax=2000, retmode="json"), get)
        ids = found["esearchresult"].get("idlist", [])
        for i in range(0, len(ids), 200):
            got = _json(f"{EUTILS}/esummary.fcgi",
                        dict(db="gds", id=",".join(ids[i:i + 200]), retmode="json"), get)["result"]
            for uid in got.get("uids", []):
                r = got[uid]
                acc = r.get("accession", "")
                if not acc or acc in seen:
                    continue
                seen.add(acc)
                out.append(Candidate("geo", acc, r.get("title", ""), r.get("gdstype", ""),
                                     r.get("pdat", ""), str(r.get("n_samples", "")), ""))
    return out


def _sra(org: Organism, get=None) -> list:
    """SRA studies by taxon, which catches anything ENA has not mirrored."""
    out, seen = [], set()
    ids = _json(f"{EUTILS}/esearch.fcgi",
                dict(db="sra", term=f"txid{org.taxon}[Organism:exp]", retmax=5000,
                     retmode="json"), get)["esearchresult"].get("idlist", [])
    for i in range(0, len(ids), 300):
        got = _json(f"{EUTILS}/esummary.fcgi",
                    dict(db="sra", id=",".join(ids[i:i + 300]), retmode="json"),
                    get).get("result", {})
        for uid in got.get("uids", []):
            x = got[uid].get("expxml", "")
            study = re.search(r'<Study acc="(\w+)"', x)
            name = re.search(r'<Study acc="\w+" name="(.*?)"', x)
            project = re.search(r"Bioproject>(\w+)<", x)
            strategy = (re.search(r"<LIBRARY_STRATEGY>(.*?)<", x)
                        or re.search(r'library_strategy="(.*?)"', x))
            acc = (study.group(1) if study else "") or (project.group(1) if project else "")
            if not acc or acc in seen:
                continue
            seen.add(acc)
            out.append(Candidate("sra", acc, (name.group(1) if name else "")[:300],
                                 strategy.group(1) if strategy else "",
                                 got[uid].get("createdate", ""), "",
                                 project.group(1) if project else ""))
    return out


def _proteomexchange(org: Organism, get=None) -> list:
    """ProteomeXchange central, which is the only route to iProX and Panorama Public.

    Rows come back as lists rather than objects, in the order accession, title, repository,
    organism, _, files, instrument, publication, submitter, date, keywords.
    """
    out, seen = [], set()
    for term in org.terms:
        for page in range(1, 21):
            got = _json("https://proteomecentral.proteomexchange.org/api/proxi/v0.1/datasets",
                        dict(keywords=term, pageSize=100, pageNumber=page), get)
            rows = got.get("datasets") or []
            if not rows:
                break
            for r in rows:
                if not isinstance(r, list) or not r:
                    continue
                acc = str(r[0])
                if acc in seen:
                    continue
                seen.add(acc)
                where = str(r[2]) if len(r) > 2 else "?"
                out.append(Candidate(f"px:{where}", acc,
                                     str(r[1])[:300] if len(r) > 1 else "",
                                     str(r[6])[:80] if len(r) > 6 else "",
                                     str(r[9]) if len(r) > 9 else "", "",
                                     str(r[10])[:160] if len(r) > 10 else ""))
    return out


def _biostudies(org: Organism, get=None) -> list:
    """EBI BioStudies, which holds ArrayExpress.

    Europe PMC literature records are dropped here rather than later: they are papers, not data,
    and they outnumber the data records five to one.
    """
    out, seen = [], set()
    for term in org.terms:
        for page in range(1, 11):
            got = _json("https://www.ebi.ac.uk/biostudies/api/v1/search",
                        dict(query=term, pageSize=100, page=page), get)
            hits = got.get("hits", [])
            if not hits:
                break
            for h in hits:
                acc = h.get("accession", "")
                if not acc or acc in seen or acc.startswith("S-EPMC"):
                    continue
                seen.add(acc)
                out.append(Candidate("biostudies", acc, (h.get("title") or "")[:300],
                                     h.get("type", ""), str(h.get("release_date", "")), "", ""))
    return out



#: Which VEuPathDB site holds which organism. Each site is a separate project with its own
#: datasets, so the organism decides the address.
VEUPATHDB_SITES = {
    "toxoplasma": ("toxodb.org", "toxo"),
    "plasmodium": ("plasmodb.org", "plasmo"),
    "cryptosporidium": ("cryptodb.org", "cryptodb"),
}


def _veupathdb(org: Organism, get=None) -> list:
    """The datasets a VEuPathDB site holds for this organism.

    VEuPathDB is here because it hosts analyses that were never deposited anywhere else, and
    because since release 71 its public download paths answer 404 and its service answers 401:
    reaching it at all now needs a sign-in. The sign-in is a session cookie taken from a signed-in
    browser, named ``Authorization``; ParaScape keeps it in the system keyring and sends it as a
    cookie, and never writes it anywhere else.
    """
    site, project = VEUPATHDB_SITES.get(org.key, ("", ""))
    if not site:
        return []
    body = _json(f"https://{site}/{project}/service/record-types/dataset/searches/"
                 "AllDatasets/reports/standard",
                 dict(reportConfig=json.dumps(
                     {"attributes": ["dataset_id", "display_name", "summary", "release_date",
                                     "type"], "tables": []})), get)
    out, seen = [], set()
    for rec in _rows_at(body, "records"):
        a = rec.get("attributes", rec) if isinstance(rec, dict) else {}
        acc = str(a.get("dataset_id", "")).strip()
        if not acc or acc in seen:
            continue
        seen.add(acc)
        out.append(Candidate("veupathdb", acc, str(a.get("display_name", ""))[:300],
                             str(a.get("type", "")), str(a.get("release_date", "")), "",
                             str(a.get("summary", ""))[:160]))
    return out


@dataclass(frozen=True)
class Repository:
    """One public repository a search can ask.

    :param key: short name, used in the candidate rows and in the settings.
    :param name: what it is called on screen.
    :param note: one plain line saying what asking it adds that the others do not.
    :param ask: the function that queries it, taking an :class:`Organism`.
    :param covered_elsewhere: True when a service outside ParaScape already sweeps it daily, so the
        tick box can start unticked without the repository being forgotten.
    :param auth: how a sign-in is carried, when one is needed: ``cookie:<name>`` sends the stored
        value as that cookie, ``bearer`` as an Authorization bearer token, ``basic`` as an
        Authorization basic header. Empty means the repository is open.
    :param sign_in_hint: what to paste in, in plain words, shown in the sign-in box.
    """

    key: str
    name: str
    note: str
    ask: object = field(repr=False, default=None)
    covered_elsewhere: bool = False
    auth: str = ""
    sign_in_hint: str = ""

    @property
    def needs_sign_in(self) -> bool:
        """Whether this repository answers only to somebody who has signed in."""
        return bool(self.auth)


#: Every repository, in the order they are offered.
REPOSITORIES = (
    Repository("geo", "NCBI GEO",
               "series whose only deposit is a processed table, which a search of the read "
               "archives cannot see", _geo),
    Repository("px", "ProteomeXchange",
               "the only route to iProX and Panorama Public, which no other search here reaches",
               _proteomexchange),
    Repository("sra", "NCBI SRA",
               "studies that have not propagated to the European archive", _sra),
    Repository("biostudies", "EBI BioStudies",
               "ArrayExpress submissions that never went to GEO", _biostudies),
    Repository("veupathdb", "VEuPathDB",
               "analyses hosted on ToxoDB, PlasmoDB and CryptoDB that were never deposited "
               "anywhere else", _veupathdb,
               auth="cookie:Authorization",
               sign_in_hint="Sign in at toxodb.org in a browser, then paste the value of the "
                            "cookie named Authorization. It is kept in the system keyring and "
                            "never written anywhere else."),
)


def repository(key: str) -> Repository:
    """The repository with this key.

    :param key: one of the keys in :data:`REPOSITORIES`.
    :raises KeyError: naming the key, when there is no such repository.
    """
    for r in all_repositories():
        if r.key == key:
            return r
    raise KeyError(key)


def search(org: Organism, repositories=(), get=None, on_progress=None) -> list:
    """Ask the chosen repositories what they hold for an organism.

    A repository that fails is reported and the rest continue: a search that returns most of the
    answer is useful, and one that stops at the first timeout is not.

    :param org: the organism to search for.
    :param repositories: repository keys. Empty means every one of them.
    :param get: the function that performs a GET, for tests. Defaults to :func:`fetch`, with the
        sign-in headers added for a repository that needs one.
    :param on_progress: called as ``on_progress(repository_name, count, error)`` after each
        repository, where ``error`` is an empty string when it answered.
    :returns: every candidate found, in the order the repositories were asked.
    """
    out = []
    for key in (repositories or tuple(r.key for r in all_repositories())):
        r = repository(key)
        try:
            if r.needs_sign_in and not signed_in(r.key) and get is None:
                raise NotSignedIn(f"{r.name} answers only when you are signed in")
            ask = get
            if ask is None and r.needs_sign_in:
                head = auth_headers(r)
                def ask(url, params=None, _h=head, **kw):            # noqa: E306
                    return fetch(url, params, headers=_h, **kw)
            got = list(r.ask(org, ask))
            out += got
            if on_progress:
                on_progress(r.name, len(got), "")
        except Exception as e:                                        # noqa: BLE001
            if on_progress:
                on_progress(r.name, 0, str(e)[:200])
    return out


# ----------------------------------------------------------------------------- what is already in
#: Every shape of accession ParaScape records, so that a free-text source line such as
#: "GSE66669 / Nat Commun Supplementary Data 2" still matches the series it names.
ACCESSION = re.compile(r"(?:GSE|GDS|PRJ[A-Z]{2}|[SED]RP|PXD|IPX|MSV|JPST)\d+|E-[A-Z]+-\d+")


def accessions_in(text: str) -> set:
    """Every accession named anywhere in a piece of text.

    :param text: a source line, a file name, a study title.
    :returns: the accessions it names, as a set.
    """
    return set(ACCESSION.findall(str(text)))


def known_accessions(paths=(), extra=(), include_registry: bool = True) -> set:
    """Everything ParaScape already holds, as accessions.

    Read from the places that record what has been taken in: the column registers of the built
    corpora, the dataset registry, and the folders of the uniform preparation, which are named by
    accession. A path that is absent is skipped rather than raising, because a search has to work
    on a machine that has only some of the stores mounted.

    :param paths: files and folders to read. Empty means :data:`KNOWN_PATHS`.
    :param extra: accessions to count as known whatever the files say.
    :param include_registry: also count every accession named in the dataset registry. Turned off
        by tests that need to know exactly what a given folder contributed.
    :returns: every accession ParaScape holds.
    """
    out = set(extra)
    for p in (paths or KNOWN_PATHS):
        p = os.path.expanduser(p)
        try:
            if os.path.isdir(p):
                out |= {x.split(".")[0] for x in os.listdir(p)}
            elif p.endswith(".parquet"):
                import pandas as pd
                d = pd.read_parquet(p)
                for col in d.columns:
                    if d[col].dtype == object:
                        for v in d[col].dropna().astype(str):
                            out |= accessions_in(v)
            elif os.path.isfile(p):
                with open(p, encoding="utf-8", errors="replace") as f:
                    for line in f:
                        out |= accessions_in(line)
        except Exception:                                             # noqa: BLE001
            continue
    if include_registry:
        try:
            from . import datasets as D
            for x in D.registry():
                out |= accessions_in(getattr(x, "accession", "") or "")
        except Exception:                                             # noqa: BLE001
            pass
    return {a for a in out if ACCESSION.fullmatch(a)}


#: Where what ParaScape holds is recorded. Folders are named by accession; the parquet registers
#: name their sources in free text, which :func:`accessions_in` reads.
KNOWN_PATHS = (
    "/media/carruthers/mnt2/parascape/live_inputs/columns.parquet",
    "/media/carruthers/mnt2/parascape/live_inputs_pf/columns.parquet",
    "/nas_mnt/carruthers/Einar/parascape_omics/matrices",
    "/nas_mnt/carruthers/Einar/parascape_omics/prepared_ms_uniform",
    "/nas_mnt/carruthers/Einar/parascape_omics/prepared_ms_genes",
    "/nas_mnt/carruthers/Einar/parascape_omics/chromatin",
    "/nas_mnt/carruthers/Einar/parascape_omics/geo_series_matrices",
    "/nas_mnt/carruthers/Einar/parascape_omics/prepared_all_sparse_datasets",
    "/nas_mnt/carruthers/Einar/parascape_omics/prepared_deposited_values",
    "/nas_mnt/carruthers/Einar/parascape_omics/metabolomics_workbench",
    "/nas_mnt/carruthers/Einar/parascape_omics/catalogue/plan.jsonl",
)


def not_held(candidates, known) -> list:
    """The candidates ParaScape does not already have.

    A candidate is held when its own accession is known, or when the project it names is: a GEO
    series and the read project behind it are the same study under two names.

    :param candidates: what the repositories returned.
    :param known: accessions ParaScape holds, from :func:`known_accessions`.
    :returns: the candidates that are new, in the order given.
    """
    out = []
    for c in candidates:
        if c.accession.split(".")[0] in known:
            continue
        if c.note and accessions_in(c.note) & known:
            continue
        out.append(c)
    return out


# ------------------------------------------------------------------------------------- the queue
#: Where the download services read their work from.
QUEUE_PATH = "~/.cache/parascape-downloads/automation/discovered.jsonl"


@dataclass(frozen=True)
class Queued:
    """What a call to :func:`queue_add` did.

    :param added: accessions written into the queue.
    :param already: accessions that were in it already.
    :param skipped: ``(accession, reason)`` for candidates no pipeline can take yet.
    """

    added: tuple = ()
    already: tuple = ()
    skipped: tuple = ()

    @property
    def line(self) -> str:
        """One sentence saying what happened, for the module to show."""
        bits = [f"{len(self.added)} added to the queue"]
        if self.already:
            bits.append(f"{len(self.already)} were in it already")
        if self.skipped:
            bits.append(f"{len(self.skipped)} cannot be prepared yet")
        return ", ".join(bits) + "."


def queue_read(path: str = "") -> dict:
    """What is in the download queue now, by accession.

    :param path: the queue file. Empty means :data:`QUEUE_PATH`.
    :returns: accession to the stored row. An absent file is an empty queue, not an error.
    """
    p = os.path.expanduser(path or QUEUE_PATH)
    out = {}
    try:
        with open(p, encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                try:
                    row = json.loads(line)
                except ValueError:
                    continue
                if row.get("accession"):
                    out[row["accession"]] = row
    except OSError:
        pass
    return out


def queue_add(candidates, org: Organism, path: str = "", only_integrable: bool = True) -> Queued:
    """Write candidates into the download queue.

    The queue is appended to, never rewritten, and an accession already in it is left alone: the
    download services read this file while it is being written, and a rewrite would lose whatever
    they had marked. Nothing is downloaded here.

    :param candidates: the datasets to queue.
    :param org: the organism they belong to, recorded on every row.
    :param path: the queue file. Empty means :data:`QUEUE_PATH`.
    :param only_integrable: when True, a candidate no pipeline can take is recorded as skipped
        rather than queued. Set False to queue it anyway, which is how a new pipeline gets its
        first work.
    :returns: a :class:`Queued` saying what was written.
    """
    p = os.path.expanduser(path or QUEUE_PATH)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    have = queue_read(p)
    added, already, skipped, rows = [], [], [], []
    for c in candidates:
        pipeline, reason = integrable(c)
        if only_integrable and not pipeline:
            skipped.append((c.accession, reason))
            continue
        if c.accession in have:
            already.append(c.accession)
            continue
        rows.append(dict(accession=c.accession, organism=org.key, repository=c.repository,
                         title=c.title, data_type=c.data_type, measurement=measurement(c),
                         pipeline=pipeline, date=c.date, samples=c.samples, note=c.note,
                         found=time.strftime("%Y-%m-%d"), state="queued"))
        added.append(c.accession)
    if rows:
        with open(p, "a", encoding="utf-8") as f:
            for row in rows:
                f.write(json.dumps(row) + "\n")
    return Queued(tuple(added), tuple(already), tuple(skipped))


def queue_counts(path: str = "") -> dict:
    """How much work is in the queue, by state and by preparation.

    :param path: the queue file. Empty means :data:`QUEUE_PATH`.
    :returns: ``{"total": n, "state": {...}, "pipeline": {...}}``.
    """
    rows = queue_read(path).values()
    state, pipeline = {}, {}
    for r in rows:
        state[r.get("state", "queued")] = state.get(r.get("state", "queued"), 0) + 1
        k = r.get("pipeline") or "none"
        pipeline[k] = pipeline.get(k, 0) + 1
    return dict(total=len(list(rows)), state=state, pipeline=pipeline)


def summarise(candidates) -> list:
    """Candidates counted by what kind of measurement they are.

    :param candidates: the datasets to count.
    :returns: ``(kind, count, pipeline, reason)`` rows, the ones ParaScape can take first and the
        largest first within that, which is the order the module lists them in.
    """
    counts, why = {}, {}
    for c in candidates:
        kind = measurement(c) or "unknown"
        counts[kind] = counts.get(kind, 0) + 1
        why[kind] = integrable(c)
    rows = [(k, n, why[k][0], why[k][1]) for k, n in counts.items()]
    rows.sort(key=lambda r: (r[2] == "", -r[1]))
    return rows


# ------------------------------------------------------------------- signing in to a repository
#: The keyring service the repository sign-ins are remembered under. The user name is the
#: repository key, so one machine can hold a sign-in for each.
KEYRING_SERVICE = "parascape-data-sources"


def _keyring():
    """The system keyring, when the ``keyring`` package is importable.

    It is optional. Without it a sign-in lasts as long as the session and nothing is written to
    disk, which is the safe failure: a credential belongs in the keyring or nowhere.
    """
    try:
        import keyring
        return keyring
    except Exception:                                                 # noqa: BLE001
        return None


#: Sign-ins held only for this session, used when there is no keyring. Never written anywhere.
_SESSION_SIGN_INS: dict = {}


def sign_in(key: str, secret: str, remember: bool = True) -> bool:
    """Remember the sign-in for one repository.

    The value is never written to a log, a file of ours, or any message: it goes to the system
    keyring, or, when there is no keyring, into memory for this session only.

    :param key: the repository key.
    :param secret: the cookie value, token or ``user:password`` the repository needs.
    :param remember: write it to the system keyring, so it survives a restart.
    :returns: True when it went to the keyring, False when it is held for this session only.
    """
    _SESSION_SIGN_INS[key] = secret
    ring = _keyring() if remember else None
    if ring is None:
        return False
    try:
        ring.set_password(KEYRING_SERVICE, key, secret)
        return True
    except Exception:                                                 # noqa: BLE001
        return False


def signed_in(key: str) -> bool:
    """Whether a sign-in is held for this repository, without reading what it is."""
    return bool(_sign_in_value(key))


def forget_sign_in(key: str) -> None:
    """Drop the sign-in for one repository, from this session and from the keyring."""
    _SESSION_SIGN_INS.pop(key, None)
    ring = _keyring()
    if ring is not None:
        try:
            ring.delete_password(KEYRING_SERVICE, key)
        except Exception:                                             # noqa: BLE001
            pass


def _sign_in_value(key: str) -> str:
    """The stored sign-in for a repository, or an empty string. Internal: never shown or logged."""
    if key in _SESSION_SIGN_INS:
        return _SESSION_SIGN_INS[key] or ""
    ring = _keyring()
    if ring is None:
        return ""
    try:
        return ring.get_password(KEYRING_SERVICE, key) or ""
    except Exception:                                                 # noqa: BLE001
        return ""


def auth_headers(repo: "Repository") -> dict:
    """The request headers that carry the sign-in for a repository.

    :param repo: the repository about to be asked.
    :returns: the headers to add, empty when the repository is open or nothing is signed in.
    :raises NotSignedIn: never. A repository that needs a sign-in and has none is reported by
        :func:`search` as a repository that did not answer, with the reason, so one missing
        sign-in does not stop the rest of a search.
    """
    if not repo.auth:
        return {}
    secret = _sign_in_value(repo.key)
    if not secret:
        return {}
    how = repo.auth.split(":", 1)
    if how[0] == "cookie":
        name = how[1] if len(how) > 1 else "Authorization"
        return {"Cookie": f"{name}={secret}"}
    if how[0] == "bearer":
        return {"Authorization": f"Bearer {secret}"}
    if how[0] == "basic":
        import base64
        return {"Authorization": "Basic " + base64.b64encode(secret.encode()).decode()}
    return {}


class NotSignedIn(RuntimeError):
    """A repository was asked that answers only to somebody signed in."""


# ------------------------------------------------------------------------ repositories of your own
#: Where repositories added by hand are remembered. One JSON list, so it can be read, edited and
#: copied to another machine; it holds no sign-in, which lives in the keyring.
CUSTOM_PATH = "~/.config/ParaScape/data_sources.json"


def _rows_at(body: object, path: str) -> list:
    """The list of rows inside a JSON answer, by a dotted path.

    :param body: the parsed answer.
    :param path: ``"records.hits"`` walks two keys. An empty path means the answer is the list.
    :returns: the rows, or an empty list when the path leads nowhere.
    """
    cur = body
    for step in [s for s in (path or "").split(".") if s]:
        if isinstance(cur, dict):
            cur = cur.get(step)
        else:
            return []
    return cur if isinstance(cur, list) else []


def custom_repositories(path: str = "") -> list:
    """Every repository added by hand on this computer.

    :param path: the file to read. Empty means :data:`CUSTOM_PATH`.
    :returns: :class:`Repository` rows, each able to ask its endpoint. A file that is absent or
        unreadable gives an empty list rather than an error: a broken file of your own must not
        stop the built-in repositories from being searched.
    """
    p = os.path.expanduser(path or CUSTOM_PATH)
    try:
        with open(p, encoding="utf-8") as f:
            saved = json.load(f)
    except Exception:                                                 # noqa: BLE001
        return []
    return [_custom_repository(d) for d in saved if d.get("key") and d.get("url")]


def _custom_repository(d: dict) -> Repository:
    """Build one repository from its saved description."""
    def ask(org: Organism, get=None, _d=d):
        out, seen = [], set()
        for term in org.terms:
            body = _json(_d["url"].replace("{term}", urllib.parse.quote(term)), None, get)
            for row in _rows_at(body, _d.get("rows", "")):
                if not isinstance(row, dict):
                    continue
                acc = str(row.get(_d.get("accession_field", "accession"), "")).strip()
                if not acc or acc in seen:
                    continue
                seen.add(acc)
                out.append(Candidate(_d["key"], acc,
                                     str(row.get(_d.get("title_field", "title"), ""))[:300],
                                     str(row.get(_d.get("type_field", "type"), "")),
                                     str(row.get(_d.get("date_field", "date"), "")), "", ""))
        return out
    return Repository(d["key"], d.get("name", d["key"]),
                      d.get("note", "a repository added on this computer"), ask,
                      auth=d.get("auth", ""), sign_in_hint=d.get("sign_in_hint", ""))


def add_custom_repository(key: str, name: str, url: str, rows: str = "", note: str = "",
                          accession_field: str = "accession", title_field: str = "title",
                          type_field: str = "type", date_field: str = "date", auth: str = "",
                          sign_in_hint: str = "", path: str = "") -> Repository:
    """Remember a repository of your own, and return it ready to ask.

    :param key: a short name, unique on this computer.
    :param name: what it is called on screen.
    :param url: the search address, with ``{term}`` where the organism name goes.
    :param rows: dotted path to the list of records inside the answer; empty when the answer is
        the list itself.
    :param note: one line saying what asking it adds.
    :param accession_field: the field of a record that holds the identifier.
    :param title_field: the field that holds the title.
    :param type_field: the field that says what kind of measurement it is.
    :param date_field: the field that holds the release date.
    :param auth: how a sign-in is carried, as :class:`Repository` describes.
    :param sign_in_hint: what to paste in, in plain words.
    :param path: the file to write. Empty means :data:`CUSTOM_PATH`.
    :returns: the repository.
    :raises ValueError: when the key is one of the built-in repositories, or the address has no
        ``{term}`` in it, which would search for the same thing whatever the organism.
    """
    if any(r.key == key for r in REPOSITORIES):
        raise ValueError(f"{key} is a built-in repository")
    if "{term}" not in url:
        raise ValueError("the address needs {term} where the organism name goes")
    p = os.path.expanduser(path or CUSTOM_PATH)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    try:
        with open(p, encoding="utf-8") as f:
            saved = [d for d in json.load(f) if d.get("key") != key]
    except Exception:                                                 # noqa: BLE001
        saved = []
    d = dict(key=key, name=name, url=url, rows=rows, note=note or "a repository added on this "
             "computer", accession_field=accession_field, title_field=title_field,
             type_field=type_field, date_field=date_field, auth=auth, sign_in_hint=sign_in_hint)
    saved.append(d)
    with open(p, "w", encoding="utf-8") as f:
        json.dump(saved, f, indent=1)
    return _custom_repository(d)


def forget_custom_repository(key: str, path: str = "") -> None:
    """Remove a repository of your own, and its sign-in."""
    p = os.path.expanduser(path or CUSTOM_PATH)
    try:
        with open(p, encoding="utf-8") as f:
            saved = [d for d in json.load(f) if d.get("key") != key]
    except Exception:                                                 # noqa: BLE001
        return
    with open(p, "w", encoding="utf-8") as f:
        json.dump(saved, f, indent=1)
    forget_sign_in(key)


def all_repositories(path: str = "") -> tuple:
    """Every repository that can be searched: the built-in ones, then the ones added by hand.

    :param path: the file of custom repositories. Empty means :data:`CUSTOM_PATH`.
    """
    return tuple(REPOSITORIES) + tuple(custom_repositories(path))
