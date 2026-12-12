"""Stage 0 for the P. berghei arm (item 138, Einar 2026-12-12): rodent-malaria corpus, PBANKA gene matching, selection.

Unlike `stage0_refresh.py` there is no earlier release corpus for these papers, so the whole PubMed
result is fetched (esearch, efetch 200 at a time; tool `parascape-literature`, no e-mail, no key, at
most 3 requests a second, every reply cached under `<out>/pubmed/`), then scanned with a PBANKA index.

Query: "Plasmodium berghei" OR "Plasmodium yoelii" OR "Plasmodium chabaudi" in title/abstract.

Gene index (genes = the Pb gene pack's `pb_gene_nodes.parquet`):
- PBANKA_nnnnnnn accessions, plus the older six-digit PlasmoGEM ids (PBANKA_nnnnnn);
- the PlasmoGEM name, and every UniProt gene name of an entry with exactly one PBANKA cross-reference
  (as the Pf arm did), also in the `Pb` form;
- P. yoelii (PY17X_) and P. chabaudi (PCHAS_) accessions: PlasmoDB orthology tables sit behind a login,
  so a PY/PCHAS UniProt entry is mapped to a PBANKA gene only when one of its gene names is a name that
  belongs to exactly one PBANKA gene. This is a name match, not an orthology call, and is reported as
  such; PY/PCHAS entries without such a name stay unmapped.

Corpus rules are those of `stage0_corpus.py` (more than 50 genes: dropped; 20 papers per gene).
`--pf-work` names the Pf arm folder: a (PBANKA gene, pmid) pair is skipped when that paper was listed
in the Pf arm with the gene's P. falciparum ortholog (`pf_ortholog` of the gene pack). Outputs in
--out: `corpus.jsonl`, `pb_identity.tsv`, `mentions.parquet`, `gene_papers.parquet`, `skip_pairs.parquet`,
`abstracts.jsonl`, `stage0_summary.json`.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from parascape import corpus, identity, literature  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stage0_corpus as S0  # noqa: E402
import stage0_refresh as R  # noqa: E402

QUERY = ('"Plasmodium berghei"[Title/Abstract] OR "Plasmodium yoelii"[Title/Abstract] OR '
         '"Plasmodium chabaudi"[Title/Abstract]')
UNIPROT = ("https://rest.uniprot.org/uniprotkb/stream?query=(taxonomy_id:5821+OR+taxonomy_id:5861"
           "+OR+taxonomy_id:5825)&fields=accession,organism_id,gene_names,xref_veupathdb&format=tsv")
PB_ACC_RX = re.compile(r"\b(?:PBANKA_(\d{6,7})|PY17X_\d{7}|PCHAS_\d{7})\b", re.I)


def search_all(cache: Path) -> list[str]:
    """Every PMID matching the query, cached; split by year if the count passes the esearch cap."""
    path = cache / "esearch_all.json"
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        ids = []
        for y in range(1960, 2028):
            term = f'({QUERY}) AND ("{y}"[PDAT])'
            r = json.loads(R._post("esearch.fcgi", {"db": "pubmed", "term": term, "retmode": "json",
                                                    "retmax": 9999}))["esearchresult"]
            assert int(r["count"]) <= 9999
            ids += r["idlist"]
        # papers without a publication year
        r = json.loads(R._post("esearch.fcgi", {"db": "pubmed", "term": f"({QUERY})", "retmode": "json",
                                                "retmax": 0}))["esearchresult"]
        path.write_text(json.dumps({"query": QUERY, "count_all": r["count"], "ids": sorted(set(ids), key=int)}))
    return json.loads(path.read_text())["ids"]


def build_identity(nodes: pd.DataFrame, cache: Path, plasmogem: str | None = None):
    """(identity table, extra aliases, report) for the PBANKA index."""
    path = cache / "rodent_uniprot_genes.tsv"
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(UNIPROT, headers={"User-Agent": "parascape-literature"})
        with urllib.request.urlopen(req, timeout=300) as r:
            path.write_bytes(r.read())
    u = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    ids = set(nodes.gene_id)
    prev = {g: [] for g in ids}
    name = {g: "" for g in ids}
    for g, n in zip(nodes.gene_id, nodes.plasmogem_name.fillna("")):
        if identity.matchable_symbol(n.strip()):
            name[g] = n.strip()
    aliases = []                                             # (string, PBANKA id)
    pb_names = {}                                            # name -> set(PBANKA)
    rodent = []
    for names, xref in zip(u["Gene Names"], u["VEuPathDB"]):
        refs = {x.split(":", 1)[1] for x in xref.strip(";").split(";") if ":" in x}
        pb = {r for r in refs if r.startswith("PBANKA_") and r in ids}
        words = [w for w in names.split() if not re.fullmatch(r"(PBANKA|PY17X|PCHAS)_\w+", w)]
        if len(pb) == 1:
            g = next(iter(pb))
            for w in words:
                if identity.matchable_symbol(w) and not PB_ACC_RX.fullmatch(w):
                    aliases.append((w, g))
                    pb_names.setdefault(w.upper(), set()).add(g)
                    if not name[g]:
                        name[g] = w
        elif not pb:
            others = [r for r in refs if re.match(r"(PY17X|PCHAS)_", r)]
            if others and words:
                rodent.append((others, words))
    # name -> PBANKA genes the name belongs to (PlasmoGEM names too)
    for g, n in name.items():
        if n:
            pb_names.setdefault(n.upper(), set()).add(g)
    mapped = 0
    for others, words in rodent:
        hit = {g for w in words for g in pb_names.get(w.upper(), ())}
        if len(hit) == 1 and any(identity.matchable_symbol(w) for w in words):
            g = next(iter(hit))
            for o in others:
                aliases.append((o, g))
                mapped += 1
    t = pd.DataFrame({"gene_id": sorted(ids)})
    t["gene_name"] = t.gene_id.map(name)
    t["product"] = t.gene_id.map(dict(zip(nodes.gene_id, nodes["product"].fillna(""))))
    t["previous_ids"] = ""
    if plasmogem:
        d = pd.read_csv(plasmogem, sep="\t", dtype=str, keep_default_na=False, usecols=["gene_id", "plasmogem_id"])
        t["previous_ids"] = t.gene_id.map(dict(zip(d.gene_id, d.plasmogem_id))).fillna("")
    return t, aliases, {"uniprot_aliases": len(aliases) - mapped, "py_pchas_accessions_name_mapped": mapped,
                        "rodent_entries_without_pbanka": len(rodent)}


def pf_skip_pairs(gp_pairs: pd.DataFrame, nodes: pd.DataFrame, pf_work: Path) -> pd.DataFrame:
    """(PBANKA gene, pmid) pairs already read in the Pf arm with the gene's ortholog."""
    orth = dict(zip(nodes.gene_id, nodes.pf_ortholog))
    read = set()
    for b in (pf_work / "batches").glob("*.json"):
        for it in json.loads(b.read_text()):
            read.update((g["gene_id"], it["pmid"]) for g in it["genes"])
    keep = [(g, p) for g, p in zip(gp_pairs.gene_id, gp_pairs.pmid.astype(str))
            if orth.get(g) and (orth[g], p) in read]
    return pd.DataFrame(keep, columns=["gene_id", "pmid"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--nodes", required=True, help="pb_gene_nodes.parquet of the Pb gene pack")
    ap.add_argument("--plasmogem", help="deposit_plasmogem_phenotypes.tsv (older six-digit PBANKA ids)")
    ap.add_argument("--pf-work", required=True, help="Pf arm work folder (batches already read)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    nodes = pd.read_parquet(args.nodes)

    pmids = search_all(out / "pubmed")
    recs = R.fetch_corpus_records(pmids, out / "pubmed")
    with open(out / "corpus.jsonl", "w") as f:
        for r in recs:
            f.write(json.dumps(r) + "\n")

    t, aliases, rep = build_identity(nodes, out / "uniprot", args.plasmogem)
    t.to_csv(out / "pb_identity.tsv", sep="\t", index=False)
    ix = identity.build_index(nodes.gene_id, str(out / "pb_identity.tsv"), accession_rx=PB_ACC_RX,
                              canonical_prefix="PBANKA", symbol_prefix="Pb")
    for s, g in aliases:
        ix._add(s, g, "alias", strict=not any(c.isdigit() for c in s))
        if not PB_ACC_RX.fullmatch(s):
            ix._add("Pb" + s, g, "alias")
    mentions, _, _ = literature.scan(list(corpus.iter_abstracts(str(out / "corpus.jsonl"))), ix)
    mentions.to_parquet(out / "mentions.parquet", index=False)
    gp = S0.gene_papers(mentions)
    gp["pmid"] = gp.pmid.astype(str)
    skip = pf_skip_pairs(gp, nodes, Path(args.pf_work))
    skip.to_parquet(out / "skip_pairs.parquet", index=False)
    gp.to_parquet(out / "gene_papers.parquet", index=False)
    sk = set(zip(skip.gene_id, skip.pmid))
    keep = gp[[(g, p) not in sk for g, p in zip(gp.gene_id, gp.pmid)]]
    want = set(keep.pmid)
    with open(out / "abstracts.jsonl", "w") as f:
        for r in sorted(recs, key=lambda r: int(r["pmid"])):
            if r["pmid"] in want:
                f.write(json.dumps({"pmid": r["pmid"], "title": r["title"], "abstract": r["abstract"],
                                    "year": str(r.get("year") or ""), "journal": r["journal"],
                                    "types": r.get("pubtypes", [])}) + "\n")
    summary = {"query": QUERY, "pubmed_papers": len(pmids), "named_a_gene_any": int(mentions.pmid.nunique()),
               **rep, "selected_genes": int(gp.gene_id.nunique()), "selected_pairs": len(gp),
               "selected_papers": int(gp.pmid.nunique()), "pairs_skipped_read_in_pf": len(skip),
               "pairs_to_read": len(keep), "genes_to_read": int(keep.gene_id.nunique()),
               "papers_to_read": len(want)}
    (out / "stage0_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
