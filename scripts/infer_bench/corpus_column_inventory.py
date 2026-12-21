"""What every column of the corpus is: its modality, its study, its condition and its role.

Einar 2026-12-21: "we need to make sure that we read the data correctly, that every data modality
is read, every study is indicated, and every condition in every study is indicated ... and nothing
else should happen until we have all of that information."

RNA is the only modality that carried this already (`column_facts.tsv`: study, stage, host,
untreated). Every other modality reaches the benchmark as a bare array, so this script rebuilds the
provenance from the release itself: each deposited table names its own columns, and those names are
the column names of the gene table, so a column can be traced back to the file it was deposited
from and therefore to the study behind it.

    python scripts/infer_bench/corpus_column_inventory.py --release DIR --out FILE.tsv

Writes one row per column with what is known and what is not, and prints the coverage per modality
so that the gaps are visible rather than silently absent.
"""
import argparse
import glob
import json
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

#: words in a column name that say the column is an untreated or reference condition
CONTROL_WORDS = ("_ut", "untreated", "control", "_ctrl", "_wt", "parental", "mock", "vehicle",
                 "dmso", "naive", "baseline", "_uninf")
TREATED_WORDS = ("_t_", "treated", "infect", "_ko", "knockout", "stress", "alkaline", "_ifn",
                 "depleted", "_iaa", "shield", "induced")


def deposit_columns(release):
    """column name -> the deposited file it came from, for every deposited table in the release."""
    out = {}
    for path in sorted(glob.glob(os.path.join(release, "deposit_*.tsv"))):
        try:
            head = pd.read_csv(path, sep="\t", nrows=0)
        except Exception as exc:                                   # a table we cannot read is a gap
            print("  cannot read %s: %s" % (os.path.basename(path), exc), flush=True)
            continue
        for c in head.columns:
            out.setdefault(str(c), os.path.basename(path))
    pack = os.path.join(release, "deposited_values", "catalogue.json")
    if os.path.exists(pack):
        # the catalogue lists pack directories by name; each pack names its own columns in the
        # parquet files it holds, so the pack directory is the source of those columns
        for name in json.load(open(pack)).get("packs") or []:
            d = os.path.join(release, "deposited_values", str(name))
            for f in sorted(glob.glob(os.path.join(d, "*.parquet"))):
                try:
                    head = pd.read_parquet(f).head(0)
                except Exception:
                    continue
                for c in head.columns:
                    out.setdefault(str(c), "deposited_values/%s" % name)
    return out


def study_of(source, column):
    """The study behind a deposited file, when its name or the column carries an accession."""
    for text in (column, source):
        m = re.search(r"(GSE\d+|PXD\d+|SRP\d+|E-[A-Z]+-\d+|MSV\d+)", str(text), re.I)
        if m:
            return m.group(1).upper()
    m = re.match(r"deposit_(.+)\.tsv", str(source or ""))
    return ("deposit:" + m.group(1)) if m else None


def role_of(column):
    """control, treatment, or unknown, read from the column name."""
    low = str(column).lower()
    if any(w in low for w in CONTROL_WORDS):
        return "control"
    if any(w in low for w in TREATED_WORDS):
        return "treatment"
    return "unknown"


def from_registry(column, organism="Tg"):
    """What the dataset registry knows about one node column.

    `parascape.datasets` is the project source of truth for provenance and already resolves 448 of
    the 463 non-RNA columns to a dataset with its accession and PMID. What it does NOT carry is the
    condition a column was measured in, or whether that condition is a control, which is the gap
    this inventory exists to make visible (Einar 2026-12-21)."""
    from parascape import datasets as DS
    d = DS.provenance(column, organism) or DS.provenance(column)
    if d is None:
        return None
    return dict(modality="%s / %s" % (d.level, d.kind), dataset=d.key, dataset_name=d.name,
                study=d.accession or (("PMID " + d.pmid) if d.pmid else ""),
                computed=bool(d.derived_from), coverage=d.coverage)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--release", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--organism", default="Tg")
    ap.add_argument("--rna-facts", default=None,
                    help="column_facts.tsv, which already carries study, stage and untreated")
    ap.add_argument("--rna-references", default=None,
                    help="contrast_reference_decisions.tsv: the reference condition per RNA study")
    a = ap.parse_args()

    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    nodes = pd.read_parquet(os.path.join(a.release, "nodes.parquet"))
    cols = [str(c) for c in nodes.columns]
    dep = deposit_columns(a.release)

    rna = {}
    if a.rna_facts and os.path.exists(a.rna_facts):
        for _i, r in pd.read_csv(a.rna_facts, sep="\t").iterrows():
            rna[str(r["column"])] = r

    rows = []
    for c in sorted(rna):
        r = rna[c]
        rows.append(dict(column=c, modality="RNA / expression", dataset="source_matrices",
                         study=str(r.get("study") or ""), condition=str(c).split("|")[-1],
                         role="control" if bool(r.get("untreated")) else "treatment",
                         source=str(r.get("study") or ""), has_study=True, has_condition=True,
                         has_role=True))
    for c in cols:
        got = from_registry(c, a.organism)
        src = dep.get(c, "")
        rows.append(dict(column=c,
                         modality=(got or {}).get("modality", ""),
                         dataset=(got or {}).get("dataset", ""),
                         study=(got or {}).get("study", ""),
                         condition="", role="unknown", source=src,
                         has_study=bool((got or {}).get("study")),
                         has_condition=False, has_role=False))
    out = pd.DataFrame(rows)
    out.to_csv(a.out, sep="\t", index=False)

    print("\ncoverage, by what the corpus can say about a column")
    g = out.groupby(out.modality.replace("", "unregistered")).agg(
        columns=("column", "size"), study=("has_study", "sum"),
        condition=("has_condition", "sum"), role=("has_role", "sum"))
    print(g.sort_values("columns", ascending=False).to_string())
    print("\ntotal %d columns: study %d, condition %d, control/treatment %d"
          % (len(out), out.has_study.sum(), out.has_condition.sum(), out.has_role.sum()))
    print("->", a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
