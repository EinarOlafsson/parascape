"""Build the two GO process labels (parascape.process_labels) into site_labels/.

    python scripts/labels/build_process_labels.py [--fetch] [--out DIR]

--fetch downloads (polite: <= 2 requests per second, generic User-Agent):
  * QuickGO (EBI GOA) biological-process annotations, taxon-exact, for T. gondii ME49 (508771, every row) and
    for the other T. gondii UniProt taxa -- 5811 (species), 507601 (GT1), 432359 (VEG), 383379 (RH) -- of which
    only the non-IEA rows are used (experiments on RH/GT1 proteins are annotated there; their IEA rows repeat the
    pipeline already run on the ME49 entries). Saved gzipped in parascape/data/go_annotation/.
  * UniProt -> TGME49 gene for every accession in those files that the ME49 symbol does not give: the local
    accession list (~/foldseek/our_accessions.json) first, else the UniProt VEuPathDB cross-reference
    (a TGME49_ id), else the entry ORF name (TGGT1_/TGVEG_/TGRH88_) through the ToxoDB syntenic ortholog table.
    Saved as parascape/data/go_annotation/uniprot_to_tgme49.tsv.
  * go-basic.obo into /media/carruthers/mnt2/parascape/go_process/ (31 MB, not in git).
The ToxoDB GOTerms snapshot is parascape/data/toxodb_annotation/go_terms.tsv.gz (fetched 2026-12-02).
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import io
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import process_labels as P  # noqa: E402

NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
OUT = "/media/carruthers/mnt2/parascape/site_labels"
GO_DIR = "/media/carruthers/mnt2/parascape/go_process"
OBO = os.path.join(GO_DIR, "go-basic.obo")
OBO_URL = "http://purl.obolibrary.org/obo/go/go-basic.obo"
DATA = os.path.join(ROOT, "parascape", "data", "go_annotation")
TOXODB_GO = os.path.join(ROOT, "parascape", "data", "toxodb_annotation", "go_terms.tsv.gz")
ACC_LOCAL = os.path.expanduser("~/foldseek/our_accessions.json")
ORTHOLOGS = "/media/carruthers/mnt2/parascape/site_labels/tg_strain_orthologs.tsv"
ME49_TAXON = "508771"
OTHER_TAXA = {"5811": "T. gondii (species)", "507601": "GT1", "432359": "VEG", "383379": "RH"}
QUICKGO = ("https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId={t}&taxonUsage=exact"
           "&aspect=biological_process&downloadLimit=2000000&selectedFields=geneProductId,symbol,qualifier,goId,"
           "goAspect,evidenceCode,goEvidence,reference,withFrom,taxonId,assignedBy,date")
UA = {"User-Agent": "parascape-research-client/1.0"}

SOURCES = {
    "toxodb": {"name": "ToxoDB GO terms (GOTerms table, Toxoplasma gondii ME49)",
               "citation": "Alvarez-Jarreta J et al. VEuPathDB: the eukaryotic pathogen, vector and host bioinformatics "
                           "resource center in 2023. Nucleic Acids Res 2024;52:D808-D816",
               "pmid": "37953350", "url": "https://toxodb.org/toxo/app/record/gene/TGME49_200010#GOTerms"},
    "goa": {"name": "UniProt-GOA annotations via QuickGO (T. gondii taxa 508771, 5811, 507601, 432359, 383379)",
            "citation": "Huntley RP et al. The GOA database: Gene Ontology annotation updates for 2015. "
                        "Nucleic Acids Res 2015;43:D1057-D1063",
            "pmid": "25378336", "url": "https://www.ebi.ac.uk/QuickGO/annotations?taxonId=508771&taxonUsage=exact"},
    "go": {"name": "Gene Ontology (go-basic.obo)",
           "citation": "The Gene Ontology Consortium. The Gene Ontology knowledgebase in 2023. Genetics 2023;224:iyad031",
           "pmid": "36866529", "url": OBO_URL},
}


def get(url: str, accept: str = "text/tsv") -> bytes:
    time.sleep(0.5)
    with urllib.request.urlopen(urllib.request.Request(url, headers={**UA, "Accept": accept}), timeout=600) as r:
        return r.read()


def fetch() -> None:
    os.makedirs(DATA, exist_ok=True)
    os.makedirs(GO_DIR, exist_ok=True)
    for t in [ME49_TAXON, *OTHER_TAXA]:
        if os.path.exists(os.path.join(DATA, f"quickgo_bp_{t}.tsv.gz")):
            continue
        raw = get(QUICKGO.format(t=t))
        with gzip.open(os.path.join(DATA, f"quickgo_bp_{t}.tsv.gz"), "wb") as fh:
            fh.write(raw)
        print("QuickGO", t, raw.count(b"\n") - 1, "rows", flush=True)
    if not os.path.exists(OBO):
        with open(OBO, "wb") as fh:
            fh.write(get(OBO_URL, "*/*"))
    if not os.path.exists(os.path.join(DATA, "FETCHED")):
        with open(os.path.join(DATA, "FETCHED"), "w") as fh:
            fh.write(dt.date.today().isoformat() + "\n")
    accession_map(refresh=True)


def _goa_tables() -> dict:
    return {t: pd.read_csv(os.path.join(DATA, f"quickgo_bp_{t}.tsv.gz"), sep="\t", dtype=str)
            for t in [ME49_TAXON, *OTHER_TAXA]}


def accession_map(refresh: bool = False) -> dict:
    """UniProt accession -> TGME49 gene, cached in uniprot_to_tgme49.tsv."""
    path = os.path.join(DATA, "uniprot_to_tgme49.tsv")
    if os.path.exists(path) and not refresh:
        t = pd.read_csv(path, sep="\t", dtype=str)
        return dict(zip(t["accession"], t["gene_id"]))
    tabs = _goa_tables()
    need, rows = {}, []
    for t, d in tabs.items():
        if t != ME49_TAXON:
            d = d[d["GO EVIDENCE CODE"] != "IEA"]
        for a, s in zip(d["GENE PRODUCT ID"], d["SYMBOL"]):
            need.setdefault(a, s)
    local = {}
    if os.path.exists(ACC_LOCAL):
        local = {k: v[1] for k, v in json.load(open(ACC_LOCAL)).items()
                 if isinstance(v, list) and len(v) > 1 and str(v[1]).startswith("TGME49_")}
    todo = []
    for a, s in need.items():
        if isinstance(s, str) and s.startswith("TGME49_"):
            rows.append((a, s, "ME49 symbol"))
        elif a in local:
            rows.append((a, local[a], "local accession list"))
        elif re.fullmatch(r"[A-Z][0-9][A-Z0-9]{3}[0-9]|[A-Z][0-9][A-Z0-9]{3}[0-9][A-Z0-9]{4}", a):
            # UniProt accessions only; RNAcentral ids (URS..., non-coding RNAs) without a TGME49 symbol stay unmapped
            todo.append(a)
    orth = pd.read_csv(ORTHOLOGS, sep="\t", dtype=str, usecols=[0, 2, 8])
    orth.columns = ["gene_id", "ortholog", "syntenic"]
    orth = orth[orth["syntenic"] == "yes"]
    o2me = orth.groupby("ortholog")["gene_id"].agg(lambda x: x.iloc[0] if x.nunique() == 1 else None).dropna().to_dict()
    for i in range(0, len(todo), 100):
        q = " OR ".join(f"accession:{a}" for a in todo[i:i + 100])
        url = ("https://rest.uniprot.org/uniprotkb/search?format=tsv&size=500&fields=accession,gene_orf,xref_veupathdb&query="
               + urllib.parse.quote(q))
        t = pd.read_csv(io.BytesIO(get(url, "*/*")), sep="\t", dtype=str)
        for a, orf, xr in zip(t["Entry"], t["Gene Names (ORF)"].fillna(""), t["VEuPathDB"].fillna("")):
            me = sorted(set(re.findall(r"TGME49_\d+", xr)))
            if len(me) == 1:
                rows.append((a, me[0], "UniProt VEuPathDB cross-reference"))
                continue
            hit = {o2me[o] for o in re.findall(r"TG\w+_\d+", orf) if o in o2me}
            if len(hit) == 1:
                rows.append((a, hit.pop(), "ORF name -> ToxoDB syntenic ortholog"))
    t = pd.DataFrame(rows, columns=["accession", "gene_id", "how"]).drop_duplicates("accession")
    t.to_csv(path, sep="\t", index=False)
    print("accessions mapped", len(t), "of", len(need), flush=True)
    return dict(zip(t["accession"], t["gene_id"]))


def annotations() -> tuple[pd.DataFrame, dict]:
    amap = accession_map()
    parts, stats = [P.read_toxodb(TOXODB_GO)], {}
    for t in [ME49_TAXON, *OTHER_TAXA]:
        a, miss = P.read_quickgo(os.path.join(DATA, f"quickgo_bp_{t}.tsv.gz"), amap, non_iea_only=t != ME49_TAXON)
        parts.append(a)
        stats[f"quickgo_{t}"] = {"rows_used": int(len(a)), "rows_without_me49_gene": miss}
    ann = pd.concat(parts, ignore_index=True)
    return ann, stats


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fetch", action="store_true", help="download QuickGO, UniProt mapping and go-basic.obo first")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    if a.fetch:
        fetch()
    go = P.read_obo(OBO)
    ids = pd.read_parquet(NODES, columns=["gene_id"])["gene_id"].astype(str).tolist()
    ann, stats = annotations()
    fetched = open(os.path.join(DATA, "FETCHED")).read().strip() if os.path.exists(os.path.join(DATA, "FETCHED")) else ""
    res = P.build(ann, go, ids)
    bp_exp = ann[ann["evidence_code"].isin(P.EXPERIMENTAL_CODES) & ann["gene_id"].isin(set(ids))]
    any_exp = int(bp_exp["gene_id"].nunique())
    for which, (summ, long, counts) in res.items():
        codes = P.EXPERIMENTAL_CODES if which == "evidence" else P.ORTHOLOGY_CODES
        method = (
            f"GO biological-process annotations of T. gondii ME49 genes with evidence codes {', '.join(codes)}"
            + ("" if which == "evidence" else
               "; gene-process pairs that also have an experimental code are left to the evidence label, so the two "
               "labels never count the same pair")
            + ". Sources: ToxoDB GOTerms (snapshot 2026-12-02; VEuPathDB curation, UniProt, InterPro2GO, JCVI) and "
            f"UniProt-GOA via QuickGO (downloaded {fetched}; ME49 entries all rows, other T. gondii strain entries "
            "non-IEA rows only, mapped to TGME49 genes). Each process in parascape/process_labels.py PROCESS_TERMS is "
            f"one or more GO terms with all their descendants (is_a and part_of; go-basic.obo {go.version}); NOT "
            "annotations dropped; obsolete ids followed to replaced_by. A gene can be in several processes (the long "
            f"table {P.KEYS[which]}_long.parquet); the single value shown is its least common process in this label "
            "(fewest genes, i.e. most specific), ties to the earlier process in PROCESS_TERMS; genes without one: None. "
            "TAS, NAS, IC and ND annotations are in neither label.")
        extra = {"key": P.KEYS[which], "membership_counts": counts["membership"],
                 "genes_with_any": counts["genes_with_any"], "genes_with_any_experimental_bp": any_exp,
                 "genes_total": len(ids), "go_version": go.version, "quickgo_downloaded": fetched,
                 "source_rows": stats, "process_terms": {k: list(v) for k, v in P.PROCESS_TERMS.items()}}
        meta = P.sidecar(which, list(SOURCES.values()), method, counts["summary"], extra)
        P.write(a.out, P.KEYS[which], summ, long, meta)
        print(f"== {meta['name']} ({P.KEYS[which]}): {counts['genes_with_any']} genes with a process", flush=True)
        for p in P.PROCESS_TERMS:
            print(f"   {p:50s} members {counts['membership'][p]:5d}   summary {counts['summary'].get(p, 0):5d}")
    print("genes with ANY experimental BP annotation (any GO term):", any_exp, "of", len(ids))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
