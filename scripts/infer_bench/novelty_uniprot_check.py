"""A UniProt spot check on the named sets of the novelty audit (check 3, done directly instead of through GO).

The package holds no UniProt accession per Toxoplasma gene, so `novelty_audit.py` reads UniProt only through
the GO terms ToxoDB imports from it ("gouniprot"). This script asks UniProt itself, one gene at a time, for
the sets small enough to query: the genes added to the curated pathways (the 25 new ETC members among them),
the seed-set candidates of one question, and the surviving claims. It reports, per gene, whether the UniProt
entry (protein name, keywords, GO terms, function comment) already implies the call, using the same
`inference_findings.database_support`.

    python -I novelty_uniprot_check.py --out DIR [--genes FILE]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import inference_findings as IF  # noqa: E402
from parascape import pathway_atlas as PA  # noqa: E402

FIELDS = "accession,protein_name,reviewed,keyword,go,cc_function,cc_subcellular_location,protein_families"
URL = "https://rest.uniprot.org/uniprotkb/search"


def fetch(gene: str, tries: int = 3) -> list:
    """Every UniProt entry that names this gene id, as dicts of the fields above."""
    q = urllib.parse.urlencode({"query": gene, "fields": FIELDS, "format": "tsv", "size": "10"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(f"{URL}?{q}", timeout=60) as r:
                rows = list(csv.DictReader(r.read().decode().splitlines(), delimiter="\t"))
            return rows
        except Exception as exc:                                    # noqa: BLE001 - a gap is recorded
            if attempt == tries - 1:
                return [{"error": str(exc)}]
            time.sleep(2 * (attempt + 1))
    return []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--audit", default="/media/carruthers/mnt2/parascape/novelty_audit_2026_12_03")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    want = []
    P = pd.read_csv(os.path.join(args.audit, "pathway_members_novelty.csv"))
    for _, r in P[P["verdict"] == "new"].iterrows():
        want.append((f"pathway: {r['value']}", r["gene_id"], "pathway", r["value"],
                     list(PA.PATHWAY_TERMS.get(r["value"], []))))
    S = pd.read_csv(os.path.join(args.audit, "seed_candidates_novelty.csv"))
    for _, r in S[(S["verdict"] == "new") & (S["set"] == "seed set: plant-like-vacuole")].iterrows():
        want.append((r["set"], r["gene_id"], "complex", r["value"],
                     ["vacuol", "cathepsin", "pyrophosphatase", "lysosom", "proteolysis", "acidic"]))
    T = pd.read_csv(os.path.join(args.audit, "strongest_surviving_claims.csv"))
    for _, r in T.iterrows():
        want.append(("strongest surviving claim", r["gene_id"], r["kind"], r["value"], []))
    out, seen = [], {}
    for set_name, gene, kind, value, words in want:
        if gene not in seen:
            seen[gene] = fetch(gene)
        entries = seen[gene]
        texts, acc, reviewed = [], [], []
        for e in entries:
            if "error" in e:
                texts.append(("UniProt error", e["error"]))
                continue
            acc.append(e.get("Entry", ""))
            reviewed.append(e.get("Reviewed", ""))
            for k in ("Protein names", "Keywords", "Gene Ontology (GO)", "Function [CC]",
                      "Subcellular location [CC]", "Protein families"):
                if e.get(k):
                    texts.append((f"UniProt {k}", e[k]))
        reason = IF.database_support(kind, value, (), texts, words)
        out.append({"set": set_name, "gene_id": gene, "kind": kind, "value": value,
                    "uniprot_entries": len(acc), "accessions": ";".join(acc),
                    "any_reviewed": any(r == "reviewed" for r in reviewed),
                    "uniprot_says_more_than_uncharacterised":
                        any("uncharacterized" not in str(t).lower() and k == "UniProt Protein names"
                            for k, t in texts),
                    "uniprot_implies_the_call": reason})
    D = pd.DataFrame(out)
    D.to_csv(os.path.join(args.out, "uniprot_spot_check.csv"), index=False)
    summary = {}
    for s, d in D.groupby("set"):
        summary[s] = {"genes": int(len(d)), "with a UniProt entry": int((d["uniprot_entries"] > 0).sum()),
                      "any reviewed entry": int(d["any_reviewed"].sum()),
                      "named beyond uncharacterised": int(d["uniprot_says_more_than_uncharacterised"].sum()),
                      "UniProt implies the call": int(d["uniprot_implies_the_call"].astype(bool).sum())}
    json.dump(summary, open(os.path.join(args.out, "uniprot_spot_check.json"), "w"), indent=1)
    print(pd.DataFrame(summary).T.to_string())


if __name__ == "__main__":
    main()
