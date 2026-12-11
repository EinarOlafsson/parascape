"""Stage 0 for a later Affinage run: new PubMed papers, a rescan with today's gene matching, and the corpus.

The first run (Toxoplasma, 2026-11-24) read the release `mentions.parquet`, which was scanned once from
an abstract corpus fetched in August 2026 (plus open-access full texts that are no longer on disk). A
second run needs three things that file cannot give (Einar, 2026-12-10):
- papers published since the corpus was fetched: one PubMed esearch by entry date (EDAT) with the
  organism query, then efetch of the PMIDs the corpus does not have;
- gene-paper pairs that the CURRENT gene matching finds (`parascape.identity`, with the fixes made
  after the first run) in the abstracts: the whole abstract corpus plus the new papers is rescanned,
  and these rows replace the release's abstract rows; full-text rows are kept as they were;
- the same corpus rules as `stage0_corpus.py`: papers naming more than 50 genes are dropped, each gene
  keeps its 20 most specific papers.

`--organism pf` builds the Plasmodium falciparum index exactly as the release does
(`plasmodium.gene_index`: current PF3D7_ ids, the older PFxxxxw/c, PFnn_nnnn and MALn ids, PlasmoDB
symbols and their Pf- forms). The Toxoplasma matching is not changed.

`--previous` names an earlier work folder: its batch files say which papers were already read, and
only the others get an abstract record here (`abstracts.jsonl`); `gene_papers.parquet` keeps every
selected pair so stage 1 can list the genes each paper names.

NCBI E-utilities: tool `parascape-literature`, no e-mail and no key, at most 3 requests a second;
every reply is cached under `<out>/pubmed_new/` so a rerun does not ask again.

Outputs in --out: `new_abstracts.jsonl` (corpus format), `mentions.parquet` (combined),
`mentions_rescan.parquet`, `gene_papers.parquet`, `abstracts.jsonl`, `stage0_summary.json`.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from parascape import corpus, identity, literature  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stage0_corpus as S0  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = {"tool": "parascape-literature"}       # no e-mail, no key (Einar, 2026-12-10)
DELAY = 0.4                                   # under 3 requests a second

QUERIES = {
    # the query the Toxoplasma abstract corpus was harvested with (harvest_pubmed_all.py)
    "toxo": ('"Toxoplasma"[Title/Abstract] OR "Toxoplasma gondii"[MeSH Terms] OR '
             '"toxoplasmosis"[MeSH Terms] OR "T. gondii"[Title/Abstract]'),
    # the query of scripts/fetch_pubmed_corpus.py, which built the Plasmodium corpus
    "pf": '"Plasmodium falciparum"[Title/Abstract]',
}


def _post(endpoint: str, params: dict) -> bytes:
    body = urllib.parse.urlencode({**params, **TOOL}).encode()
    for attempt in range(4):
        try:
            with urllib.request.urlopen(f"{EUTILS}/{endpoint}", data=body, timeout=120) as r:
                out = r.read()
            time.sleep(DELAY)
            return out
        except Exception as e:                       # transient NCBI errors: back off
            print(f"{endpoint}: {e}; retry {attempt + 1}")
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"{endpoint} failed")


def search_new(query: str, since: str, cache: Path) -> list[str]:
    """PMIDs entered into PubMed since `since` (YYYY/MM/DD) that match the query, cached as JSON."""
    path = cache / f"esearch_since_{since.replace('/', '')}.json"
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        term = f'({query}) AND ("{since}"[EDAT] : "3000"[EDAT])'
        found = json.loads(_post("esearch.fcgi", {"db": "pubmed", "term": term, "retmode": "json",
                                                  "retmax": 9999}))["esearchresult"]
        if int(found.get("count", 0)) > 9999:
            raise RuntimeError(f"{found['count']} papers since {since}: split the date range")
        path.write_text(json.dumps({"term": term, "count": found.get("count"), "ids": found.get("idlist", [])}))
    return json.loads(path.read_text())["ids"]


def fetch_corpus_records(pmids: list[str], cache: Path) -> list[dict]:
    """efetch 200 at a time (cached), in the abstract-corpus format corpus.iter_abstracts reads."""
    cache.mkdir(parents=True, exist_ok=True)
    out = []
    for start in range(0, len(pmids), 200):
        chunk = pmids[start:start + 200]
        path = cache / f"efetch_{start:06d}_{chunk[0]}.xml"
        if not path.exists():
            path.write_bytes(_post("efetch.fcgi", {"db": "pubmed", "id": ",".join(chunk), "retmode": "xml"}))
        for r in S0.parse(path.read_bytes()):
            out.append({"pmid": r["pmid"], "year": r["year"], "journal": r["journal"], "title": r["title"],
                        "abstract": r["abstract"], "mesh": [], "pubtypes": r["types"]})
        print(f"new papers {min(start + 200, len(pmids))}/{len(pmids)}")
    return out


UNIPROT = ("https://rest.uniprot.org/uniprotkb/stream?query=organism_id:36329"
           "&fields=accession,reviewed,gene_names,xref_veupathdb&format=tsv")
#: Literature names of P. falciparum genes that neither PlasmoDB symbols nor UniProt carry, each
#: cited in hundreds of corpus abstracts (counted 2026-12-10): K13 353, PfK13 299.
PF_CURATED = {"K13": "PF3D7_1343700"}


def pf_aliases(ix, symbols: dict, cache: Path) -> dict:
    """Register Plasmodium-only literature names in the index, as `alias` (below a PlasmoDB symbol).

    PlasmoDB's own alias lists sit behind a login since VEuPathDB release 71, so the open sources are
    used: UniProt gene-name synonyms of entries with exactly one PlasmoDB PF3D7 cross-reference
    (`PFS230`, `MSP-1`), the `Pfs` form of the sexual-stage P-number symbols (P25 -> Pfs25, P48/45 ->
    Pfs48/45, as the field writes them), and PF_CURATED. Each passes `identity.matchable_symbol`; a
    string another gene also claims is withdrawn by the index, as for every other name.
    """
    path = cache / "pf3d7_uniprot_genes.tsv"
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(UNIPROT, headers={"User-Agent": "parascape-literature"})
        with urllib.request.urlopen(req, timeout=300) as r:
            path.write_bytes(r.read())
    u = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    added = {"uniprot": 0, "pfs": 0, "curated": 0}
    for names, xref in zip(u["Gene Names"], u["VEuPathDB"]):
        genes = {x.split(":", 1)[1] for x in xref.strip(";").split(";") if x.startswith("PlasmoDB:PF3D7_")}
        if len(genes) != 1:
            continue
        gid = genes.pop()
        for n in names.split():
            if identity.matchable_symbol(n) and not ix.accession_rx.fullmatch(n):
                ix._add(n, gid, "alias", strict=not any(c.isdigit() for c in n))
                added["uniprot"] += 1
    for gid, sym in symbols.items():
        if re.fullmatch(r"P\d+(/\d+)?", sym):
            ix._add("Pfs" + sym[1:], gid, "alias")
            added["pfs"] += 1
    for n, gid in PF_CURATED.items():
        ix._add(n, gid, "alias")
        ix._add("Pf" + n, gid, "alias")
        added["curated"] += 1
    return added


def gene_index(organism: str, release: Path, cache: Path):
    """The release's own index for this organism, built from the release tables."""
    if organism == "pf":
        nodes = pd.read_parquet(release / "pf_nodes.parquet", columns=["gene_id"])
        ix = identity.build_index(nodes.gene_id, str(release / "plasmodb_identity.tsv"),
                                  accession_rx=identity.PF_ACC_RX, canonical_prefix="PF3D7",
                                  symbol_prefix="Pf")
        t = pd.read_csv(release / "plasmodb_identity.tsv", sep="\t", dtype=str, keep_default_na=False)
        print("Pf aliases added:", pf_aliases(ix, dict(zip(t.gene_id, t.gene_name.str.strip())), cache))
        return ix
    nodes = pd.read_parquet(release / "nodes.parquet", columns=["gene_id"])
    ix = identity.build_index(nodes.gene_id, str(release / "toxodb_identity.tsv"))
    identity.add_strain_accessions(ix, {"GT1": str(release / "toxodb_strain_gt1.tsv"),
                                        "VEG": str(release / "toxodb_strain_veg.tsv")})
    return ix


def read_pmids(work: Path) -> set[str]:
    """PMIDs listed in any batch file of an earlier work folder."""
    return {p["pmid"] for b in (work / "batches").glob("*.json") for p in json.loads(b.read_text())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", choices=sorted(QUERIES), required=True)
    ap.add_argument("--corpus", required=True, help="the abstract corpus JSONL the release was scanned from")
    ap.add_argument("--release", required=True, help="release folder (nodes, identity tables, mentions)")
    ap.add_argument("--since", required=True, help="EDAT lower bound for new papers, YYYY/MM/DD")
    ap.add_argument("--out", required=True)
    ap.add_argument("--previous", action="append", default=[], help="earlier work folder(s) already read")
    args = ap.parse_args(argv)                               # unknown arguments are an error
    out, release = Path(args.out), Path(args.release)
    out.mkdir(parents=True, exist_ok=True)

    have = {json.loads(l)["pmid"] for l in open(args.corpus) if l.strip()}
    new_ids = [p for p in search_new(QUERIES[args.organism], args.since, out / "pubmed_new") if p not in have]
    new = fetch_corpus_records(sorted(new_ids, key=int), out / "pubmed_new")
    with open(out / "new_abstracts.jsonl", "w") as f:
        for r in new:
            f.write(json.dumps(r) + "\n")

    ix = gene_index(args.organism, release, out / "uniprot")
    docs = list(corpus.iter_abstracts(args.corpus)) + list(corpus.iter_abstracts(str(out / "new_abstracts.jsonl")))
    rescan, _, _ = literature.scan(docs, ix)
    rescan.to_parquet(out / "mentions_rescan.parquet", index=False)
    old = pd.read_parquet(release / ("pf_mentions.parquet" if args.organism == "pf" else "mentions.parquet"))
    mentions = pd.concat([old[old.source != "abstract"], rescan], ignore_index=True)
    mentions.to_parquet(out / "mentions.parquet", index=False)

    gp = S0.gene_papers(mentions)
    gp.to_parquet(out / "gene_papers.parquet", index=False)
    done = set().union(*(read_pmids(Path(p)) for p in args.previous)) if args.previous else set()
    want = set(gp.pmid) - done
    # Abstract records: the corpus file and the new papers already hold them; no second efetch.
    records = {}
    for path in (args.corpus, out / "new_abstracts.jsonl"):
        for l in open(path):
            r = json.loads(l)
            if r.get("pmid") in want:
                records[r["pmid"]] = {"pmid": r["pmid"], "title": r.get("title", ""),
                                      "abstract": r.get("abstract", ""), "year": str(r.get("year") or ""),
                                      "journal": r.get("journal", ""), "types": r.get("pubtypes", [])}
    with open(out / "abstracts.jsonl", "w") as f:
        for p in sorted(records, key=int):
            f.write(json.dumps(records[p]) + "\n")

    old_ab = old[old.source == "abstract"]
    pairs = lambda m: set(zip(m.gene_id, m.pmid.astype(str)))
    summary = {
        "organism": args.organism, "corpus": args.corpus, "corpus_papers": len(have), "since": args.since,
        "new_papers_pubmed": len(new_ids), "new_papers_named_gene": int(rescan[rescan.pmid.isin(set(new_ids))].pmid.nunique()),
        "release_abstract_pairs": len(pairs(old_ab)), "rescan_abstract_pairs": len(pairs(rescan)),
        "pairs_gained_by_rescan": len(pairs(rescan) - pairs(old_ab)),
        "pairs_lost_by_rescan": len(pairs(old_ab) - pairs(rescan)),
        "selected_genes": int(gp.gene_id.nunique()), "selected_pairs": len(gp), "selected_papers": int(gp.pmid.nunique()),
        "already_read_papers": len(done & set(gp.pmid)), "papers_to_read": len(want),
        "with_abstract": sum(bool(r["abstract"].strip()) for r in records.values()),
        "genes_with_unread_papers": int(gp[gp.pmid.isin(want)].gene_id.nunique()),
    }
    (out / "stage0_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
