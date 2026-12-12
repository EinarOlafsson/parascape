"""Stage 1 batches for the free Toxoplasma Affinage run: papers grouped for reading.

Each batch is one JSON file of papers. Each paper carries its abstract and the ParaScape
genes it names (gene id, ToxoDB name, product). A reader follows READING_RULES.md and
writes `findings/<batch>.jsonl`. A batch whose findings file exists is done; a rerun
skips it.

A paper lists EVERY gene that its title or abstract names (from the release `mentions.parquet`),
not only the genes for which Stage 0 selected it. The first run listed only the latter, so a paper
picked for one gene was read without the well-studied genes it also names: ROP18, MIC2, AMA1 and
GRA2 had more than 20 papers each and were missing from 976 gene-paper pairs in 564 papers that
had been read (the readers reported 214 of these as "unlisted protein" doubts, 2026-11-24).

`--skip-pairs` (item 138) drops gene-paper pairs from the lists, and papers left with no gene.

`--supplement` writes `supp_<n>.json` batches for papers that already have findings, listing
only the genes the first pass left out; `already_read` names the genes read before, for context.

`--incremental` (second run, 2026-12-10) reads Stage 0 from `--stage0` (a `stage0_refresh.py`
folder) and writes `inc_<n>.json` into the same `batches/`: every paper no batch has listed yet,
with all the genes it names, then every paper already read that now names more genes (today's
gene matching), with only those genes and `already_read`, as in a supplement batch.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

MAX_GENES_PER_PAPER = 50     # the same catalogue cut as Stage 0


def named_in_abstract(mentions: pd.DataFrame, pmids) -> pd.DataFrame:
    """(gene_id, pmid) pairs where the title or abstract names the gene, for papers of at most 50 genes."""
    m = mentions.dropna(subset=["pmid"]).copy()
    m["pmid"] = m["pmid"].astype(str).str.replace(r"\.0$", "", regex=True).str.strip()
    m = m[m.pmid.str.fullmatch(r"\d+")]
    fan = m.groupby("pmid").gene_id.nunique()
    m = m[m.pmid.map(fan) <= MAX_GENES_PER_PAPER]
    m = m[m.pmid.isin(set(pmids)) & m.section.isin(["title", "abstract"])]
    return m[["gene_id", "pmid"]].drop_duplicates().reset_index(drop=True)


def gene_lists(gp: pd.DataFrame, named: pd.DataFrame, pmids) -> pd.Series:
    """pmid -> sorted gene ids: the Stage 0 selection plus every gene the abstract names."""
    both = pd.concat([gp[["gene_id", "pmid"]].astype(str), named.astype(str)])
    both = both[both.pmid.isin(set(pmids))]
    return both.groupby("pmid").gene_id.apply(lambda s: sorted(set(s)))


def _gene(ident, g):
    return {"gene_id": g,
            "name": ident.gene_name.get(g, "") if g in ident.index else "",
            "product": ident["product"].get(g, "") if g in ident.index else ""}


def main(argv=None) -> int:
    """Write the batch files."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", required=True, help="the Stage 0 output folder")
    ap.add_argument("--identity", required=True, help="toxodb_identity.tsv of the release")
    ap.add_argument("--mentions", required=True, help="mentions.parquet of the release")
    ap.add_argument("--per-batch", type=int, default=60)
    ap.add_argument("--supplement", action="store_true",
                    help="write supp_<n>.json for genes the first pass did not list")
    ap.add_argument("--incremental", action="store_true",
                    help="write inc_<n>.json for papers and genes no batch has listed")
    ap.add_argument("--skip-pairs", help="parquet of (gene_id, pmid) pairs already read elsewhere (P. berghei arm: "
                    "read in the Pf arm with the gene's ortholog); those pairs are not listed")
    ap.add_argument("--stage0", help="Stage 0 folder (gene_papers, abstracts); default --work")
    args = ap.parse_args(argv)
    if args.supplement and args.incremental:
        sys.exit("--supplement and --incremental are separate passes")
    work = Path(args.work)
    stage0 = Path(args.stage0) if args.stage0 else work
    gp = pd.read_parquet(stage0 / "gene_papers.parquet")
    gp["pmid"] = gp.pmid.astype(str)
    ident = (pd.read_csv(args.identity, sep="\t", dtype=str, keep_default_na=False)
             .drop_duplicates("gene_id").set_index("gene_id"))
    papers = {}
    with open(stage0 / "abstracts.jsonl") as f:
        for line in f:
            r = json.loads(line)
            if r["abstract"].strip():
                papers[r["pmid"]] = r
    out = work / "batches"
    listed = {}
    if args.incremental:
        # A paper read before is listed again only for the genes no batch gave it; its record is
        # taken from the batch that listed it.
        for b in sorted(out.glob("*.json")):
            for it in json.loads(b.read_text()):
                listed.setdefault(it["pmid"], set()).update(g["gene_id"] for g in it["genes"])
                papers.setdefault(it["pmid"], it)
    named = named_in_abstract(pd.read_parquet(args.mentions), papers)
    if args.skip_pairs:
        sk = pd.read_parquet(args.skip_pairs).astype(str)
        sk = set(zip(sk.gene_id, sk.pmid))
        gp = gp[[(g, p) not in sk for g, p in zip(gp.gene_id, gp.pmid)]]
        named = named[[(g, p) not in sk for g, p in zip(named.gene_id, named.pmid)]]
        papers = {p: r for p, r in papers.items() if p in set(gp.pmid)}
    genes = gene_lists(gp, named, papers)
    out.mkdir(exist_ok=True); (work / "findings").mkdir(exist_ok=True)

    if args.incremental:
        if any(out.glob("inc_*.json")):
            sys.exit("inc batches exist already; start a new run folder or remove them first")
        todo = {p: [g for g in genes[p] if g not in listed.get(p, set())] for p in genes.index}
        todo = {p: gs for p, gs in todo.items() if gs}
        prefix = "inc"
        extra = lambda p: {"already_read": sorted(listed[p])} if p in listed else {}
    elif args.supplement:
        listed = {}
        for b in sorted(out.glob("batch_*.json")):
            for it in json.loads(b.read_text()):
                listed[it["pmid"]] = {g["gene_id"] for g in it["genes"]}
        todo = {p: [g for g in genes[p] if g not in listed[p]] for p in genes.index if p in listed}
        todo = {p: gs for p, gs in todo.items() if gs}
        prefix, extra = "supp", lambda p: {"already_read": sorted(listed[p])}
    else:
        # The audit reads each findings file against ITS batch file; rewriting a batch that has
        # findings would make every one of them fail A1.
        if any((work / "findings").glob("batch_*.jsonl")):
            sys.exit("findings exist for these batches; use --supplement, or start in a new --work folder")
        todo = dict(genes.items())
        prefix, extra = "batch", lambda p: {}

    # Incremental: new papers first, then the papers read before (supplement items).
    order = sorted(todo, key=lambda p: (p in listed, papers[p]["year"], p))
    n = 0
    for b in range(0, len(order), args.per_batch):
        items = []
        for p in order[b:b + args.per_batch]:
            r = papers[p]
            items.append({"pmid": p, "year": r["year"], "journal": r["journal"], "title": r["title"],
                          "abstract": r["abstract"], "genes": [_gene(ident, g) for g in todo[p]],
                          **extra(p)})
        (out / f"{prefix}_{n:03d}.json").write_text(json.dumps(items, indent=1))
        n += 1
    print(json.dumps({"papers": len(order), "pairs": sum(map(len, todo.values())),
                      "batches": n, "prefix": prefix, "per_batch": args.per_batch}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
