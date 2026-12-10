"""Biological process / pathway of each Toxoplasma gondii ME49 gene, from Gene Ontology, in two labels.

Einar, 2026-12-04: "proteins in different pathways like oxidative phosphorylation or autophagy, or
exocytosis, etcetera -- by evidence and by orthology (separate)".

``go_process_evidence``  -- "Process, by evidence (GO)" (evidence type: observed)
    gene-process pairs supported by an EXPERIMENTAL GO evidence code (`EXPERIMENTAL_CODES`): an
    experiment on the Toxoplasma protein, read by a GO curator (ToxoDB/VEuPathDB, UniProt, SigSci ...).
``go_process_orthology`` -- "Process, copied by orthology or predicted (GO)" (copied by orthology)
    gene-process pairs supported ONLY by a sequence-similarity, phylogenetic or electronic code
    (`ORTHOLOGY_CODES`: ISS ISO ISA ISM IGC IBA IBD IKR IRD RCA IEA). A pair that also has
    experimental support belongs to the evidence label and is removed here, so no gene-process pair is
    counted twice; a gene can still be in both labels for DIFFERENT processes.

TAS, IC, NAS and ND are in neither label: TAS/NAS are author statements without the experiment in
the cited paper, IC is a curator inference from other annotations and ND says "no data". None of
them is an experiment on the protein, and none is a transfer from another organism either.

Processes are a curated, readable list (`PROCESS_TERMS`), each defined by one or more GO
biological-process terms TOGETHER WITH ALL THEIR DESCENDANTS: an annotation to term T counts for a
process when one of the process terms is T or an ancestor of T through ``is_a`` or ``part_of``
(the true-path rule; go-basic.obo has no cycles in these relations). Obsolete terms are followed to
their ``replaced_by`` term, secondary ids (``alt_id``) to their primary id; NOT-qualified
annotations are dropped.

Outputs per label (see :func:`build`):

- a long table ``gene_id, process, go_id, go_name, evidence_code, reference, pmid, source`` --
  every annotation row that puts a gene in a process (``go_id`` is the annotated term, not the
  process term);
- a single-valued summary ``gene_id, value`` for colouring: among the gene's processes in THAT
  label, the one with the fewest genes in that label (the least common, hence most specific,
  category: "translation" yields to "ribosome biogenesis", "vesicle-mediated transport" to
  "exocytosis"); ties go to the earlier entry of `PROCESS_TERMS`. Genes without any process -> None.
"""
from __future__ import annotations

import datetime as _dt
import json
import os
import re
from collections import Counter, defaultdict
from typing import Iterable, Mapping

import pandas as pd

EXPERIMENTAL_CODES = ("EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP")
ORTHOLOGY_CODES = ("ISS", "ISO", "ISA", "ISM", "IGC", "IBA", "IBD", "IKR", "IRD", "RCA", "IEA")
#: codes deliberately in neither label (see the module docstring)
EXCLUDED_CODES = ("TAS", "NAS", "IC", "ND")

EVIDENCE_NAME = "Process, by evidence (GO)"
ORTHOLOGY_NAME = "Process, copied by orthology or predicted (GO)"
KEYS = {"evidence": "go_process_evidence", "orthology": "go_process_orthology"}

#: process -> GO biological-process terms that define it (each with all its descendants). Order is the
#: reading order of the legend and the tie-break of the summary rule. Every id is a current (not
#: obsolete) BP term of go-basic.obo release 2026-07-26 (tests/test_process_labels.py checks it when the
#: ontology file is present). GO has no apicoplast-import term, so the chloroplast-targeting term stands in.
PROCESS_TERMS: dict = {
    # membrane traffic and secretion
    "autophagy": ("GO:0006914",),                                     # autophagy
    "exocytosis / regulated secretion": ("GO:0006887", "GO:0045055"),   # exocytosis; regulated exocytosis
    "endocytosis": ("GO:0006897",),                                   # endocytosis
    "vesicle-mediated transport": ("GO:0016192",),                    # vesicle-mediated transport
    "Golgi / ER transport": ("GO:0048193", "GO:0006888"),             # Golgi vesicle transport; ER to Golgi
    "protein transport": ("GO:0015031",),                             # protein transport
    "nucleocytoplasmic transport": ("GO:0006913",),                   # nucleocytoplasmic transport
    "protein import into apicoplast": ("GO:0045036",),                # protein targeting to chloroplast
    "protein import into mitochondrion": ("GO:0070585", "GO:7770058", "GO:0030150"),
    "transmembrane transport (ions, metabolites)": (                  # transmembrane transport; monoatomic ion,
        "GO:0055085", "GO:0006811", "GO:0015849", "GO:0006865",       # organic acid, amino acid, carbohydrate,
        "GO:0008643", "GO:0015931", "GO:0006869"),                    # nucleobase-containing compound, lipid transport
    "ion / redox homeostasis": ("GO:0048878", "GO:0045454"),          # chemical homeostasis; cell redox homeostasis
    # energy and central carbon metabolism
    "oxidative phosphorylation / electron transport": ("GO:0006119", "GO:0022904", "GO:0015986"),
    "TCA cycle": ("GO:0006099",),                                     # tricarboxylic acid cycle
    "glycolysis / gluconeogenesis": ("GO:0006096", "GO:0006094"),     # glycolytic process; gluconeogenesis
    "carbohydrate metabolism": ("GO:0005975",),                       # carbohydrate metabolic process
    # biosynthesis
    "fatty-acid biosynthesis": ("GO:0006633",),                       # fatty acid biosynthetic process
    "lipid metabolism": ("GO:0006629",),                              # lipid metabolic process
    "isoprenoid biosynthesis": ("GO:0008299",),                       # isoprenoid biosynthetic process
    "heme biosynthesis": ("GO:0006783",),                             # heme biosynthetic process
    "Fe-S cluster assembly": ("GO:0016226",),                         # iron-sulfur cluster assembly
    "nucleotide metabolism": ("GO:0009117",),                         # nucleotide metabolic process
    "amino-acid metabolism": ("GO:0006520",),                         # amino acid metabolic process
    "vitamin metabolism": ("GO:0006766",),                            # vitamin metabolic process
    # protein life cycle
    "translation": ("GO:0006412",),                                   # translation
    "tRNA aminoacylation": ("GO:0043039",),                           # tRNA aminoacylation
    "ribosome biogenesis": ("GO:0042254",),                           # ribosome biogenesis
    "protein folding": ("GO:0006457",),                               # protein folding
    "response to ER stress": ("GO:0034976",),                         # response to endoplasmic reticulum stress
    "protein glycosylation / GPI anchor": (                           # glycoprotein biosynthetic process (replaces
        "GO:0009101", "GO:0006487", "GO:0006493", "GO:0006506"),     # protein glycosylation); N-, O-linked; GPI anchor
    "ubiquitin-proteasome system": (                                  # ubiquitin-dependent catabolism; proteasomal
        "GO:0006511", "GO:0010498", "GO:0016567", "GO:0016579"),     # catabolism; (de)ubiquitination
    "proteolysis / protein catabolism": ("GO:0006508", "GO:0030163"),  # proteolysis; protein catabolic process
    # nucleus
    "transcription": ("GO:0006351", "GO:0006355"),                    # DNA-templated transcription; its regulation
    "mRNA splicing": ("GO:0008380",),                                 # RNA splicing
    "RNA processing, modification and decay": ("GO:0006396", "GO:0009451", "GO:0006402"),
    "DNA replication": ("GO:0006260",),                               # DNA replication
    "DNA repair / recombination": ("GO:0006281", "GO:0006310"),       # DNA repair; DNA recombination
    "chromatin organisation": ("GO:0006325",),                        # chromatin organization
    "cell cycle / cell division": ("GO:0007049", "GO:0051301"),       # cell cycle; cell division
    # signalling, structure, organelles
    "signal transduction / protein phosphorylation": ("GO:0007165", "GO:0006468", "GO:0006470"),
    "cytoskeleton / microtubule-based process": ("GO:0007010", "GO:0007017"),
    "mitochondrion organisation": ("GO:0007005",),                    # mitochondrion organization
    "apicoplast / plastid organisation": ("GO:0009657",),             # plastid organization
    "ER / Golgi / vacuole organisation": ("GO:0007029", "GO:0007030", "GO:0007033"),
    "response to oxidative stress": ("GO:0006979",),                  # response to oxidative stress
    "response to drugs / xenobiotics": ("GO:0009410",),               # response to xenobiotic stimulus
    # parasite-host biology
    "cell motility": ("GO:0048870",),                                 # cell motility
    "gliding motility": ("GO:0071976",),                              # cell gliding
    "host-cell invasion": ("GO:0044409",),                            # symbiont entry into host
    "egress": ("GO:0035891",),                                        # exit from host cell
    "bradyzoite differentiation / dormancy": ("GO:0022611", "GO:0045165"),  # dormancy process; cell fate commitment
    "interaction with host": ("GO:0044419",),                         # interspecies interaction between organisms
}



# ------------------------------------------------------------------------------------------- ontology
class GOGraph:
    """Biological-process part of a GO OBO file: names, parents (is_a + part_of), id redirects."""

    def __init__(self, names: Mapping[str, str], parents: Mapping[str, Iterable[str]],
                 redirect: Mapping[str, str] | None = None, version: str = ""):
        self.names = dict(names)
        self.parents = {k: tuple(v) for k, v in parents.items()}
        self.redirect = dict(redirect or {})
        self.version = version
        self._anc: dict = {}

    def primary(self, go_id: str):
        """The current id of a term (alt_id -> primary, obsolete -> replaced_by), None when unknown/obsolete."""
        seen = set()
        while go_id in self.redirect and go_id not in seen:
            seen.add(go_id)
            go_id = self.redirect[go_id]
        return go_id if go_id in self.names else None

    def ancestors(self, go_id: str) -> frozenset:
        """The term itself and every ancestor through is_a and part_of."""
        if go_id in self._anc:
            return self._anc[go_id]
        out, stack = {go_id}, [go_id]
        while stack:
            for p in self.parents.get(stack.pop(), ()):
                if p not in out:
                    out.add(p)
                    stack.append(p)
        self._anc[go_id] = frozenset(out)
        return self._anc[go_id]


def read_obo(path: str, namespace: str = "biological_process") -> GOGraph:
    """Parse go-basic.obo (no dependency): [Term] stanzas of one namespace, is_a and part_of edges."""
    names, parents, redirect = {}, defaultdict(list), {}
    version = ""
    cur: dict | None = None

    def flush(t):
        if not t or t.get("ns") != namespace:
            return
        if t.get("obsolete"):
            if t.get("replaced_by"):
                redirect[t["id"]] = t["replaced_by"]
            return
        names[t["id"]] = t.get("name", "")
        parents[t["id"]].extend(t.get("parents", []))
        for a in t.get("alt", []):
            redirect[a] = t["id"]

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip()
            if line.startswith("["):
                flush(cur)
                cur = {"parents": [], "alt": []} if line == "[Term]" else None
                continue
            if cur is None or ":" not in line:
                continue
            k, v = line.split(":", 1)
            v = v.strip()
            if k == "id":
                cur["id"] = v
            elif k == "name":
                cur["name"] = v
            elif k == "namespace":
                cur["ns"] = v
            elif k == "is_a":
                cur["parents"].append(v.split()[0])
            elif k == "relationship" and v.startswith("part_of "):
                cur["parents"].append(v.split()[1])
            elif k == "alt_id":
                cur["alt"].append(v)
            elif k == "is_obsolete" and v == "true":
                cur["obsolete"] = True
            elif k == "replaced_by":
                cur["replaced_by"] = v
        flush(cur)
    return GOGraph(names, parents, redirect, version)


# ------------------------------------------------------------------------------------------ the labels
LONG_COLUMNS = ["gene_id", "process", "go_id", "go_name", "evidence_code", "reference", "pmid", "source"]


def _pmid(ref) -> str | None:
    m = re.search(r"PMID:\s*(\d+)", str(ref or ""))
    return m.group(1) if m else None


def process_pairs(ann: pd.DataFrame, go: GOGraph, terms: Mapping[str, Iterable[str]] = PROCESS_TERMS) -> pd.DataFrame:
    """Every annotation row (gene_id, go_id, evidence_code, reference, source) that falls under a process.

    Returns the long table (`LONG_COLUMNS` plus `evidence_class`: "experimental", "orthology" or None
    for the excluded codes), one row per (annotation row, process), duplicates removed."""
    term_proc = defaultdict(list)
    for proc, ids in terms.items():
        for t in ids:
            term_proc[go.primary(t) or t].append(proc)
    rows = []
    for r in ann.itertuples(index=False):
        g = go.primary(str(r.go_id))
        if g is None:
            continue
        procs = sorted({p for a in go.ancestors(g) for p in term_proc.get(a, ())})
        code = str(r.evidence_code)
        cls = "experimental" if code in EXPERIMENTAL_CODES else "orthology" if code in ORTHOLOGY_CODES else None
        ref = None if pd.isna(r.reference) or str(r.reference) in ("", "N/A") else str(r.reference)
        for p in procs:
            rows.append((r.gene_id, p, g, go.names.get(g, ""), code, ref, _pmid(ref), r.source, cls))
    out = pd.DataFrame(rows, columns=LONG_COLUMNS + ["evidence_class"])
    return out.drop_duplicates().reset_index(drop=True)


def split_evidence(pairs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(evidence long table, orthology long table). Orthology keeps only (gene, process) pairs that have no
    experimental row, so the two labels never count the same pair."""
    ev = pairs[pairs["evidence_class"] == "experimental"]
    exp_pairs = set(zip(ev["gene_id"], ev["process"]))
    orth = pairs[pairs["evidence_class"] == "orthology"]
    keep = [(g, p) not in exp_pairs for g, p in zip(orth["gene_id"], orth["process"])]
    orth = orth[keep]
    return (ev[LONG_COLUMNS].reset_index(drop=True), orth[LONG_COLUMNS].reset_index(drop=True))


def summary(long: pd.DataFrame, genes: Iterable[str], order: Iterable[str] = PROCESS_TERMS) -> pd.DataFrame:
    """gene_id, value: the gene's least common process within this label (ties: earlier in `order`); None
    for genes without one. Gene order follows `genes`."""
    rank = {p: i for i, p in enumerate(order)}
    gp = long[["gene_id", "process"]].drop_duplicates()
    size = gp["process"].value_counts().to_dict()
    best = {}
    for g, p in zip(gp["gene_id"], gp["process"]):
        key = (size[p], rank.get(p, len(rank)), p)
        if g not in best or key < best[g][0]:
            best[g] = (key, p)
    genes = list(genes)
    value = pd.Series([best[g][1] if g in best else None for g in genes], dtype=object)
    return pd.DataFrame({"gene_id": pd.Series(genes, dtype=object), "value": value})


def membership_counts(long: pd.DataFrame, order: Iterable[str] = PROCESS_TERMS) -> dict:
    """process -> number of genes with that process in the long table (every process, zeros included)."""
    c = long[["gene_id", "process"]].drop_duplicates()["process"].value_counts()
    return {p: int(c.get(p, 0)) for p in order}


# ------------------------------------------------------------------------------------- source readers
def read_toxodb(path: str) -> pd.DataFrame:
    """ToxoDB GOTerms table (parascape/data/toxodb_annotation/go_terms.tsv.gz): BP rows, NOT rows dropped."""
    t = pd.read_csv(path, sep="\t", dtype=str, quoting=3)
    t = t[(t["Ontology"] == "Biological Process") & (t["Is Not"].fillna("") == "")]
    return pd.DataFrame({"gene_id": t["Gene ID"].values, "go_id": t["GO ID"].values,
                         "evidence_code": t["Evidence Code"].values, "reference": t["Reference"].values,
                         "source": ("ToxoDB:" + t["Source"].fillna("")).values})


def read_quickgo(path: str, accession_to_gene: Mapping[str, str], non_iea_only: bool = False) -> tuple:
    """A QuickGO annotation download (TSV): BP rows mapped UniProt accession -> TGME49 gene; NOT rows dropped.
    Returns (table, number of rows whose accession has no ME49 gene)."""
    t = pd.read_csv(path, sep="\t", dtype=str)
    t = t[(t["GO ASPECT"] == "P") & ~t["QUALIFIER"].fillna("").str.startswith("NOT")]
    if non_iea_only:
        t = t[t["GO EVIDENCE CODE"] != "IEA"]
    gene = t["GENE PRODUCT ID"].map(accession_to_gene)
    missing = int(gene.isna().sum())
    t = t[gene.notna()]
    return (pd.DataFrame({"gene_id": gene[gene.notna()].values, "go_id": t["GO TERM"].values,
                          "evidence_code": t["GO EVIDENCE CODE"].values, "reference": t["REFERENCE"].values,
                          "source": ("UniProt-GOA:" + t["ASSIGNED BY"].fillna("")).values}), missing)


# --------------------------------------------------------------------------------------------- writing
def sidecar(which: str, sources: list, method: str, counts: Mapping, extra: Mapping | None = None) -> dict:
    """The metadata record written beside a label table: its name, kind of evidence, sources, method and counts."""
    return {"name": EVIDENCE_NAME if which == "evidence" else ORTHOLOGY_NAME,
            "evidence": "observed" if which == "evidence" else "copied by orthology",
            "sources": sources, "method": method, "counts": dict(counts),
            **dict(extra or {}), "built": _dt.date.today().isoformat()}


def write(out_dir: str, key: str, table: pd.DataFrame, long: pd.DataFrame, meta: dict) -> None:
    """`<key>.parquet` (gene_id, value), `<key>_long.parquet` and `<key>.json` in `out_dir`."""
    os.makedirs(out_dir, exist_ok=True)
    table.to_parquet(os.path.join(out_dir, f"{key}.parquet"), index=False)
    long.to_parquet(os.path.join(out_dir, f"{key}_long.parquet"), index=False)
    with open(os.path.join(out_dir, f"{key}.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
        fh.write("\n")


def build(ann: pd.DataFrame, go: GOGraph, genes: Iterable[str], terms: Mapping | None = None) -> dict:
    """Both labels from one annotation table restricted to `genes`: {which: (summary, long, counts)}."""
    terms = PROCESS_TERMS if terms is None else terms
    genes = list(genes)
    ann = ann[ann["gene_id"].isin(set(genes))]
    ev, orth = split_evidence(process_pairs(ann, go, terms))
    out = {}
    for which, long in (("evidence", ev), ("orthology", orth)):
        s = summary(long, genes, terms)
        c = {k: int(v) for k, v in Counter(s["value"].dropna()).most_common()}
        c["None"] = int(s["value"].isna().sum())
        out[which] = (s, long, {"summary": c,
                                "membership": membership_counts(long, terms),
                                "genes_with_any": int(long["gene_id"].nunique())})
    return out
