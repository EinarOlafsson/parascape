"""Stage 4b of the Affinage runs: the species, strain(s) and stage(s) of each paper, from its deposits and Methods.

Reads what `stage4_context_fetch.py` cached and writes `<work>/tables/paper_contexts.parquet` (and a
`.tsv` beside it): one row per paper with

- `species`, `strains`, `stages`: " | "-joined sets, "unspecified" when nothing was found;
- `source`: where the strain came from, in Einar's order (2026-12-11) -- `accession: <ids>` (the GEO,
  SRA/BioSample or PRIDE records linked to the paper or named in it), else `methods: <PMCID>` (the
  Methods section of the full text), else `unspecified`. `stage_source` and `species_source` say the
  same for those fields;
- `strains_accession`, `strains_methods`, `stages_accession`, `stages_methods`: both sources' sets,
  so a reader can see where they agree;
- `evidence`: the matched text, about 120 characters around the first mention of each strain.

Everything here is a fixed pattern, no model. The rules:

- A strain is counted only where the text says the parasite is that strain. The vocabulary is
  case-sensitive ("RH", not "Rh" or "rh"); short or ambiguous names (CTG, CEP, MAS, K1, IT, W2, AS,
  ...) count only beside a word such as strain, parasites, isolate, clone, line, type or
  background; and a mention followed by genome, database, proteome, annotation, reference,
  sequence or release, or preceded by ToxoDB/PlasmoDB, is the SEARCH DATABASE or the reference
  genome, not the parasite used, and is not counted (proteomics deposits search "ME49" or "GT1"
  whatever strain they grew).
- Derivatives keep their background: RHΔku80, RHΔhxgprt, RH-YFP and TATi are RH; PruΔku80 is PRU;
  the canonical names and the Toxoplasma lineages are those of `parascape.strain_labels`.
- Strains of other Plasmodium species (ANKA, NK65, 17XNL, ...) are recorded with their species, so
  a finding is given only strains of the species it was measured in.
- A stage counts when it is at least a fifth of the paper's stage mentions and named at least twice
  (Methods); a deposit's `dev_stage`/`life stage`/`cell type` field counts on one mention.

usage: stage4_context_extract.py WORK_FOLDER [toxo|pf]
"""
from __future__ import annotations

import gzip
import json
import re
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from parascape import strain_labels  # noqa: E402

UNSPECIFIED = "unspecified"
TG, PF = "T. gondii", "P. falciparum"

#: Words that make a short strain name a strain: the parasite is being described.
CONTEXT = re.compile(r"strain|parasite|tachyzoite|bradyzoite|isolate|clone|line\b|lines\b|lineage|type\s*I|"
                     r"background|parental|cyst|oocyst|culture|infect|merozoite|sporozoite|gametocyte|"
                     r"[Δ∆]|knock|cl\d", re.IGNORECASE)
#: Words after a strain name that make it a reference genome or a search database instead.
NOT_USED_AFTER = re.compile(r"^[\s\-(),]{0,3}(?:v?\d+(?:\.\d+)?\s+)?(?:\w+\s+){0,2}?"
                            r"(?:genome|database|proteome|annotation|reference|sequence|release|"
                            r"gene\s+model|ortholog|homolog|locus|assembly|transcriptome|db\b|protein\s+database)",
                            re.IGNORECASE)
NOT_USED_BEFORE = re.compile(r"(?:ToxoDB|PlasmoDB|VEuPathDB|database|genome)\W{0,3}(?:\w+\W+){0,3}$", re.IGNORECASE)

# (canonical strain, species, regex, needs a context word)
_B = r"(?<![A-Za-z0-9_])"
_E = r"(?![A-Za-z0-9])"
TOXO_STRAINS = [
    ("RH", TG, _B + r"RH(?:-?88)?(?=[Δ∆]|delta|Delta|ku80|Ku80|KU80|hx|HX|TATi|-?YFP|-?GFP|-?[Ll]uc|-dTom|Tom|"
                   r"-?Tir1|-?TIR1|_|-|[^A-Za-z0-9]|$)", False),
    ("RH", TG, _B + r"TATi(?:-?1)?" + r"(?=[Δ∆]|ku80|[^A-Za-z0-9]|$)", True),
    ("PRU", TG, _B + r"(?:Pru|PRU|Prugniaud)(?=[Δ∆]|delta|ku80|Ku80|[^A-Za-z0-9]|$)", False),
    ("ME49", TG, _B + r"ME-?49(?=[Δ∆]|delta|ku80|EW|[^A-Za-z0-9]|$)", False),
    ("VEG", TG, _B + r"VEG" + _E, False),
    ("GT1", TG, _B + r"GT-?1" + _E, True),
    ("PLK", TG, _B + r"PLK" + _E, True),
    ("CTG", TG, _B + r"CTG" + _E, True),
    ("CEP", TG, _B + r"CEP" + _E, True),
    ("COUG", TG, _B + r"COUG(?:AR)?" + _E, True),
    ("FOU", TG, _B + r"FOU" + _E, True),
    ("MAS", TG, _B + r"MAS" + _E, True),
    ("CAST", TG, _B + r"CAST(?:ELLS)?" + _E, True),
    ("ARI", TG, _B + r"ARI" + _E, True),
    ("VAND", TG, _B + r"VAND" + _E, True),
    ("RUB", TG, _B + r"RUB" + _E, True),
    ("p89", TG, _B + r"P89|p89" + _E, True),
    ("GUY", TG, _B + r"GUY-[A-Z]{3}" + _E, False),
    ("TgCATBr", TG, _B + r"TgCATBr\d+" + _E, False),
    ("TgCatPRC2", TG, _B + r"TgCatPRC2" + _E, False),
    ("WH3", TG, _B + r"(?:TgCtwh3|WH3)" + _E, True),
    ("WH6", TG, _B + r"(?:TgCtwh6|WH6)" + _E, True),
    ("TgHB1", TG, _B + r"TgHB1" + _E, False),
    ("Beverley", TG, _B + r"Beverley" + _E, True),
    ("NTE", TG, _B + r"NTE" + _E, True),
    ("DEG", TG, _B + r"DEG" + _E, True),
    ("76K", TG, _B + r"76K" + _E, True),
    ("C56", TG, _B + r"C56" + _E, True),
]
PF_STRAINS = [
    ("3D7", PF, _B + r"3D7(?:A|-?iGP|-?E5)?(?=[^A-Za-z0-9]|$|[Δ∆])", False),
    ("NF54", PF, _B + r"NF54(?:attB|-?iGP|/iGP)?(?=[^A-Za-z0-9]|$|[Δ∆])", False),
    ("NF135", PF, _B + r"NF135(?:\.C10)?" + _E, False),
    ("NF166", PF, _B + r"NF166" + _E, False),
    ("Dd2", PF, _B + r"Dd2" + _E, False),
    ("W2", PF, _B + r"W2(?:mef)?" + _E, True),
    ("HB3", PF, _B + r"HB3" + _E, False),
    ("7G8", PF, _B + r"7G8" + _E, False),
    ("K1", PF, _B + r"K1" + _E, True),
    ("FCR3", PF, _B + r"FCR-?3" + _E, False),
    ("FCB", PF, _B + r"FCB" + _E, True),
    ("IT4", PF, _B + r"IT4(?:/25/5)?" + _E, False),
    ("IT", PF, _B + r"IT" + _E, True),
    ("Cam3.II", PF, _B + r"Cam3\.?II" + _E, False),
    ("D10", PF, _B + r"D10" + _E, True),
    ("D6", PF, _B + r"D6" + _E, True),
    ("FC27", PF, _B + r"FC27" + _E, False),
    ("GB4", PF, _B + r"GB4" + _E, True),
    ("CS2", PF, _B + r"CS2" + _E, True),
    ("E5", PF, _B + r"E5" + _E, True),
    ("Palo Alto", PF, _B + r"Palo Alto" + _E, True),
    ("Santa Lucia", PF, _B + r"Santa Lucia" + _E, True),
    ("field isolates", PF, r"\b(?:field|clinical|patient)\s+isolates?\b", False),
    ("ANKA", "P. berghei", _B + r"(?:Pb)?ANKA" + _E, False),
    ("NK65", "P. berghei", _B + r"NK65" + _E, False),
    ("K173", "P. berghei", _B + r"K173" + _E, True),
    ("17XNL", "P. yoelii", _B + r"(?:Py)?17X(?:NL)?(?:\s?\(?NL\)?)?(?=[^A-Za-z0-9]|$)", False),
    ("17XL", "P. yoelii", _B + r"(?:Py)?17XL" + _E, False),
    ("YM", "P. yoelii", _B + r"YM" + _E, True),
    ("AS", "P. chabaudi", _B + r"AS" + _E + r"(?=\s+(?:strain|clone|parasites|line))", False),
    ("A1-H.1", "P. knowlesi", _B + r"A1-?H\.?1" + _E, False),
    ("Sal-1", "P. vivax", _B + r"Sal(?:vador)?-?\s?I?1?" + r"(?=\s+(?:strain|isolate|line))", False),
]
#: The rodent-malaria lines, for the *P. berghei* arm. ANKA is the reference genome and the lines
#: built on it are named as clones of it ("ANKA 507", "ANKA 2.34"), so each clone is its own entry
#: and `stage3_tables.pb_strain_class` ranks them one class below bare ANKA. The *falciparum* and
#: other primate lines are kept at the end, because this corpus also carries experiments on the
#: falciparum orthologue and those are findings here (Einar, 2026-12-12).
PB = "P. berghei"
PB_STRAINS = [
    ("ANKA 507", PB, _B + r"(?:Pb)?ANKA[ _-]?507" + _E, False),
    ("ANKA 820", PB, _B + r"(?:Pb)?ANKA[ _-]?820" + _E, False),
    ("ANKA 2.34", PB, _B + r"(?:Pb)?ANKA[ _-]?2\.34" + _E, False),
    ("ANKA 2.33", PB, _B + r"(?:Pb)?ANKA[ _-]?2\.33" + _E, False),
    ("ANKA cl15cy1", PB, _B + r"(?:Pb)?ANKA[ _-]?cl ?15 ?cy ?1" + _E, False),
    ("ANKA", PB, _B + r"(?:Pb)?ANKA(?![ _-]?(?:507|820|2\.3[34]|cl))" + _E, False),
    ("NK65", PB, _B + r"NK ?65" + _E, False),
    ("K173", PB, _B + r"K ?173" + _E, False),
    ("SP11", PB, _B + r"SP ?11" + _E, True),
    ("17XNL", "P. yoelii", _B + r"(?:Py)?17X(?:NL)?(?:\s?\(?NL\)?)?(?=[^A-Za-z0-9]|$)", False),
    ("17XL", "P. yoelii", _B + r"(?:Py)?17XL" + _E, False),
    ("YM", "P. yoelii", _B + r"YM" + _E, True),
    ("AS", "P. chabaudi", _B + r"AS" + _E + r"(?=\s+(?:strain|clone|parasites|line))", False),
    ("AJ", "P. chabaudi", _B + r"AJ" + _E + r"(?=\s+(?:strain|clone|parasites|line))", False),
    ("CB", "P. chabaudi", _B + r"CB" + _E + r"(?=\s+(?:strain|clone|parasites|line))", False),
    ("3D7", PF, _B + r"3D7(?:A|-?iGP|-?E5)?(?=[^A-Za-z0-9]|$|[Δ∆])", False),
    ("NF54", PF, _B + r"NF54(?:attB|-?iGP|/iGP)?(?=[^A-Za-z0-9]|$|[Δ∆])", False),
    ("Dd2", PF, _B + r"Dd2" + _E, False),
    ("A1-H.1", "P. knowlesi", _B + r"A1-?H\.?1" + _E, False),
]
#: The strains each organism's text is searched for. Plasmodium names are not searched in the
#: Toxoplasma text ("RH5", "K1") and the other way round.
VOCAB = {"toxo": TOXO_STRAINS, "pf": PF_STRAINS, "pb": PB_STRAINS}

SPECIES_PATTERNS = {
    "toxo": [(TG, r"\b(?:T\.|Toxoplasma)\s*gondii\b"), ("N. caninum", r"\b(?:N\.|Neospora)\s*caninum\b"),
             ("H. hammondi", r"\b(?:H\.|Hammondia)\s*hammondi\b")],
    "pf": [(PF, r"\b(?:P\.|Plasmodium)\s*falciparum\b"), ("P. berghei", r"\b(?:P\.|Plasmodium)\s*berghei\b"),
           ("P. yoelii", r"\b(?:P\.|Plasmodium)\s*yoelii\b"), ("P. vivax", r"\b(?:P\.|Plasmodium)\s*vivax\b"),
           ("P. knowlesi", r"\b(?:P\.|Plasmodium)\s*knowlesi\b"),
           ("P. chabaudi", r"\b(?:P\.|Plasmodium)\s*chabaudi\b"),
           ("P. cynomolgi", r"\b(?:P\.|Plasmodium)\s*cynomolgi\b"),
           ("T. gondii", r"\b(?:T\.|Toxoplasma)\s*gondii\b")],
}
#: The rodent-malaria arm reads the same species names; the reference is P. berghei.
SPECIES_PATTERNS["pb"] = SPECIES_PATTERNS["pf"]

STAGES = {
    "toxo": [("tachyzoite", r"tachyzoites?"), ("bradyzoite", r"bradyzoites?|tissue cysts?|in vitro cysts?"),
             ("sporozoite", r"sporozoites?|sporulated oocysts?|oocysts?"),
             ("sexual", r"merozoites?|enteroepithelial|macrogamet|microgamet|sexual stages?")],
    "pf": [("ring", r"\brings?\b(?:-stage)?|ring stages?"), ("trophozoite", r"trophozoites?"),
           ("schizont", r"schizonts?"), ("merozoite", r"merozoites?"), ("gametocyte", r"gametocytes?"),
           ("gamete", r"\bgametes?\b|zygotes?|exflagellat"), ("ookinete", r"ookinetes?"),
           ("oocyst", r"oocysts?"), ("sporozoite", r"sporozoites?"),
           ("liver stage", r"liver[- ]stages?|exo-?erythrocytic|hepatocytes? infect|EEFs?\b")],
}
#: The rodent life cycle has the same stages the falciparum patterns name, plus the zygote and the
#: merosome, which only the rodent literature measures.
STAGES["pb"] = STAGES["pf"] + [("zygote", r"zygotes?"), ("merosome", r"merosomes?")]
#: Deposit fields that say a stage.
STAGE_KEYS = re.compile(r"stage|dev|life|cell.?type|source|sample.?type|tissue|title|characteristics|description|protocol", re.I)
STRAIN_KEYS = re.compile(r"strain|isolate|genotype|background|parasite|line|organism|source|characteristics|title", re.I)


# ---------------------------------------------------------------- text from the cache

def _itertext(el) -> str:
    return " ".join(t.strip() for t in el.itertext() if t and t.strip())


def methods_text(cache: Path, pmcid: str) -> tuple[str, str]:
    """The Methods section of a cached full text, and which part was used ("methods" or "body")."""
    d = cache / "fulltext"
    if (d / f"{pmcid}.xml.gz").exists():
        raw = gzip.open(d / f"{pmcid}.xml.gz", "rt", encoding="utf-8").read()
        try:
            root = ET.fromstring(raw)
        except ET.ParseError:
            root = ET.fromstring(re.sub(r"<!DOCTYPE[^>]*>", "", raw))
        body = root.find(".//body")
        if body is None:
            return "", "none"
        parts = []
        for sec in body.iter("sec"):
            kind = (sec.get("sec-type") or "").lower()
            title = (sec.findtext("title") or "").lower()
            if "method" in kind or re.search(r"method|materials|experimental procedure|experimental section", title):
                parts.append(_itertext(sec))
        if parts:
            return "\n".join(parts), "methods"
        return _itertext(body), "body"
    if (d / f"{pmcid}.bioc.json.gz").exists():
        doc = json.loads(gzip.open(d / f"{pmcid}.bioc.json.gz", "rt", encoding="utf-8").read())
        docs = doc if isinstance(doc, list) else [doc]
        passages = [p for c in docs for dd in c.get("documents", []) for p in dd.get("passages", [])]
        meth = [p.get("text", "") for p in passages if str(p.get("infons", {}).get("section_type", "")).upper() == "METHODS"]
        if meth:
            return "\n".join(meth), "methods"
        rest = [p.get("text", "") for p in passages
                if str(p.get("infons", {}).get("section_type", "")).upper() not in ("REF", "TITLE", "ABSTRACT")]
        return "\n".join(rest), "body"
    return "", "none"


def accession_records(cache: Path, pmid: str, links: dict, written: list, summ: dict, pride_by_pmid: dict) -> list:
    """(accession id, field name, value) for every deposit linked to or named by the paper."""
    out = []
    series = {summ[u].get("accession") for u in links.get("gds", []) if u in summ
              and str(summ[u].get("entrytype", "")).upper() == "GSE"}
    series |= {a for a in written if a.startswith("GSE")}
    for gse in sorted(s for s in series if s):
        f = cache / "geo_soft" / f"{gse}.txt.gz"
        if not f.exists():
            continue
        for line in gzip.open(f, "rt", encoding="utf-8"):
            if line.startswith("!Sample_"):
                key, _, val = line[1:].partition(" = ")
                out.append((gse, key.strip(), val.strip()))
    # BioSamples: direct links, through BioProject and SRA, and the ones the paper names.
    bs = set(links.get("biosample", []))
    for db in ("bioproject", "sra"):
        for u in links.get(db, []):
            f = cache / f"elink_{db}_biosample" / f"{u}.json"
            if f.exists():
                bs |= set(json.loads(f.read_text()))
    for acc in written:
        if acc.startswith("PRJ"):
            f = cache / "esearch_bioproject" / f"{acc}.json"
            for u in (json.loads(f.read_text()) if f.exists() else []):
                g = cache / "elink_bioproject_biosample" / f"{u}.json"
                if g.exists():
                    bs |= set(json.loads(g.read_text()))
        elif acc.startswith("SAM"):
            f = cache / "esearch_biosample" / f"{acc}.json"
            bs |= set(json.loads(f.read_text()) if f.exists() else [])
    for u in sorted(bs):
        f = cache / "biosample" / f"{u}.json"
        rec = json.loads(f.read_text()) if f.exists() else {}
        if not rec:
            continue
        acc = rec.get("accession") or f"biosample:{u}"
        out.append((acc, "organism", rec.get("organism", "")))
        for k, v in rec.get("attributes", {}).items():
            out.append((acc, k, v))
    # PRIDE: projects whose publication is this pmid, and the ones the paper names.
    projects = dict(pride_by_pmid.get(pmid, {}))
    for acc in written:
        if acc.startswith("PXD"):
            f = cache / "pride_project" / f"{acc}.json"
            if f.exists() and acc not in projects:
                projects[acc] = json.loads(f.read_text())
    for acc, p in sorted(projects.items()):
        if not p:
            continue
        for key in ("title", "projectDescription", "sampleProcessingProtocol"):
            out.append((acc, key, str(p.get(key) or "")))
        for o in p.get("organisms") or []:
            out.append((acc, "organism_taxon", o.get("name", "") if isinstance(o, dict) else str(o)))
    return out


# ---------------------------------------------------------------- patterns

def strain_mentions(text: str, organism: str, field_context: bool = False) -> list:
    """(strain, species, snippet) for every counted mention, in text order."""
    hits = []
    for name, species, rx, needs_context in VOCAB[organism]:
        for m in re.finditer(rx, text):
            before, after = text[max(0, m.start() - 40):m.start()], text[m.end():m.end() + 60]
            if NOT_USED_AFTER.match(after) or NOT_USED_BEFORE.search(before):
                continue
            if needs_context and not field_context and not CONTEXT.search(before[-30:] + " " + after[:30]):
                continue
            hits.append((m.start(), name, species,
                         re.sub(r"\s+", " ", text[max(0, m.start() - 60):m.end() + 60]).strip()))
    hits.sort()
    # TATi is a derivative of RH: one mention, one strain.
    return [(n, s, snip) for _, n, s, snip in hits]


def stage_counts(text: str, organism: str) -> Counter:
    c = Counter()
    for name, rx in STAGES[organism]:
        c[name] += len(re.findall(rx, text, flags=re.IGNORECASE))
    return c


def chosen_stages(c: Counter, min_count: int = 2, share: float = 0.2) -> list:
    total = sum(c.values())
    return sorted(s for s, n in c.items() if n >= min_count and n >= share * total)


def species_counts(text: str, organism: str) -> Counter:
    return Counter({sp: len(re.findall(rx, text)) for sp, rx in SPECIES_PATTERNS[organism]})


def lineage(strain: str) -> str | None:
    """Toxoplasma lineage (I, II, III, atypical) of a canonical strain, per `parascape.strain_labels`."""
    if strain in ("GUY", "TgCATBr"):
        return "atypical"
    return strain_labels.lineage_of(strain)


def summarise(hits: list) -> tuple[list, dict, dict]:
    """Strains (most mentioned first), species per strain, and one snippet per strain."""
    count, species, snip = Counter(), {}, {}
    for n, s, sn in hits:
        count[n] += 1
        species[n] = s
        snip.setdefault(n, sn)
    return [n for n, _ in count.most_common()], species, snip


# ---------------------------------------------------------------- per paper

def paper_contexts(work: Path, organism: str) -> pd.DataFrame:
    cache = work / "context_cache"
    F = pd.read_parquet(work / "tables" / "literature_findings.parquet", columns=["pmid", "pmids"])
    pmids = sorted({p for row in F.pmids.astype(str) for p in row.split(";") if p.strip()} | set(F.pmid.astype(str)),
                   key=int)
    summ = {}
    for f in (cache / "esummary_gds").glob("*.json") if (cache / "esummary_gds").exists() else []:
        summ[f.stem] = json.loads(f.read_text())
    pride_by_pmid = defaultdict(dict)
    for f in sorted((cache / "pride").glob("*.json")) if (cache / "pride").exists() else []:
        for p in json.loads(f.read_text()):
            # The search lists references as text: "<citation>--pubMed:39372795--doi: ...".
            for ref in p.get("references") or []:
                text = json.dumps(ref) if isinstance(ref, dict) else str(ref)
                for pm in re.findall(r'pubMed(?:ID|Id)?\W{0,3}(\d{5,9})', text, flags=re.IGNORECASE):
                    pride_by_pmid[pm][p["accession"]] = p
    written_all = json.loads((cache / "fulltext_accessions.json").read_text()) \
        if (cache / "fulltext_accessions.json").exists() else {}
    rows = []
    for pmid in pmids:
        f = cache / "elink" / f"{pmid}.json"
        links = json.loads(f.read_text()) if f.exists() else {}
        written = written_all.get(pmid, [])
        pmcid = ("PMC" + links["pmc"][0]) if links.get("pmc") else ""

        # 1. accession metadata
        recs = accession_records(cache, pmid, links, written, summ, pride_by_pmid)
        acc_hits, acc_stage, acc_species, acc_ids = [], Counter(), Counter(), set()
        protocol_strains = set()
        for acc, key, val in recs:
            if not val:
                continue
            is_field = bool(STRAIN_KEYS.search(key)) and key not in ("projectDescription", "sampleProcessingProtocol",
                                                                    "title")
            if key == "organism_taxon":
                continue  # read below, only when the protocols name no strain
            h = strain_mentions(val, organism, field_context=is_field)
            if h:
                acc_ids.add(acc)
                if acc.startswith("PXD"):
                    protocol_strains |= {n for n, _, _ in h}
            acc_hits += h
            if STAGE_KEYS.search(key):
                c = stage_counts(val, organism)
                if sum(c.values()):
                    acc_ids.add(acc)
                acc_stage += c
            acc_species += species_counts(val, organism)
        # PRIDE's organism term often names the SEARCH DATABASE ("Toxoplasma gondii ME49"), so it is
        # used only when the project's own text names no strain.
        for acc, key, val in recs:
            if key == "organism_taxon" and acc not in {a for a in acc_ids if a.startswith("PXD")}:
                h = strain_mentions(val, organism, field_context=True)
                if h and not protocol_strains:
                    acc_ids.add(acc)
                    acc_hits += [(n, s, f"PRIDE organism term: {val}") for n, s, _ in h]
        acc_strains, acc_sp_of, acc_snip = summarise(acc_hits)
        # A deposit field names a stage once per sample; any stage a deposit states counts.
        acc_stages = chosen_stages(acc_stage, min_count=1, share=0.1)

        # 2. Methods
        text, part = methods_text(cache, pmcid) if pmcid else ("", "none")
        m_hits = strain_mentions(text, organism) if text else []
        m_strains, m_sp_of, m_snip = summarise(m_hits)
        m_stages = chosen_stages(stage_counts(text, organism)) if text else []
        m_species = species_counts(text, organism) if text else Counter()

        if acc_strains:
            strains, sp_of, snip, source = acc_strains, acc_sp_of, acc_snip, "accession: " + ",".join(sorted(acc_ids))
        elif m_strains:
            strains, sp_of, snip, source = m_strains, m_sp_of, m_snip, f"methods: {pmcid}" + (
                "" if part == "methods" else " (whole text; no Methods heading)")
        else:
            strains, sp_of, snip, source = [], {}, {}, UNSPECIFIED
        if acc_stages:
            stages, stage_source = acc_stages, "accession: " + ",".join(sorted(acc_ids))
        elif m_stages:
            stages, stage_source = m_stages, f"methods: {pmcid}"
        else:
            stages, stage_source = [], UNSPECIFIED
        sp_counts = acc_species if sum(acc_species.values()) else m_species
        total = sum(sp_counts.values())
        species = sorted(s for s, n in sp_counts.items() if total and n >= 0.2 * total)
        species_source = ("accession" if sum(acc_species.values()) else f"methods: {pmcid}") if species else UNSPECIFIED
        rows.append({
            "pmid": pmid, "pmcid": pmcid, "fulltext": part,
            "species": " | ".join(species) or UNSPECIFIED, "species_source": species_source,
            "strains": " | ".join(strains) or UNSPECIFIED,
            "strain_species": " | ".join(f"{s}={sp_of[s]}" for s in strains),
            "lineages": " | ".join(sorted({lineage(s) or "not placed" for s in strains})) if organism == "toxo" and strains else "",
            "stages": " | ".join(stages) or UNSPECIFIED, "stage_source": stage_source,
            "source": source,
            "strains_accession": " | ".join(acc_strains), "strains_methods": " | ".join(m_strains),
            "stages_accession": " | ".join(acc_stages), "stages_methods": " | ".join(m_stages),
            "accessions_linked": ",".join(sorted({a for a, _, _ in recs})),
            "evidence": " || ".join(f"{s}: …{snip[s]}…" for s in strains[:4]),
        })
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 2 or args[1] not in ("toxo", "pf", "pb"):
        raise SystemExit("usage: stage4_context_extract.py WORK_FOLDER toxo|pf|pb")
    work, organism = Path(args[0]), args[1]
    P = paper_contexts(work, organism)
    P.to_parquet(work / "tables" / "paper_contexts.parquet", index=False)
    P.to_csv(work / "tables" / "paper_contexts.tsv", sep="\t", index=False)
    kind = P.source.str.split(":").str[0]
    print(json.dumps({"papers": len(P), "strain_source": kind.value_counts().to_dict(),
                      "stage_source": P.stage_source.str.split(":").str[0].value_counts().to_dict(),
                      "fulltext": P.fulltext.value_counts().to_dict()}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
