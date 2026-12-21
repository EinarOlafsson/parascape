"""Every fact about every run, in one table.

Einar 2026-12-21: "I want you to produce the run level master table ... I'm just making sure that
the foundation for figure 2 isn't shit."

The facts were in five places and nothing joined them. This is the join, one row per sequencing
run, with the corpus column the run feeds so that anything measured per run can be carried to the
column it describes. Every field keeps the distinction that matters: STATED by the depositor, or
CALLED from the data. A value that no read ever confirmed is marked as such rather than presented
beside a verified one.

Sources
    settings/<name>/inputs.pkl             column_runs: which runs each corpus column is made of
    catalogue/strain_reference.tsv         strain, type (I/II/III/atypical/unstated), the reference
                                           genome each run was quantified against, and the evidence
    catalogue/strain_check.tsv             from the reads: strain and type called, species purity,
                                           mycoplasma, mixed infection, library layout
    catalogue/sample_facts.tsv             from the values: stage, host cell, host sex, whether a
                                           claimed knockout is silent, duplicates and swaps
    matrices/<study>/*_samples.tsv         instrument, library strategy, read count, sample title

    python scripts/infer_bench/run_master_table.py --inputs FILE.pkl --out FILE.tsv
"""
import argparse
import glob
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

STORE = os.environ.get("PARASCAPE_OMICS", "/nas_mnt/carruthers/Einar/parascape_omics")
NOT_CHECKED = "not checked (no reads)"

#: source file -> (key column, {column in the file: name in the master table})
SOURCES = {
    "catalogue/strain_reference.tsv": ("run_accession", {
        "strain": "strain_stated", "strain_type": "strain_type_stated",
        "reference": "reference_genome", "decision": "reference_decision",
        "evidence_source": "strain_evidence_source", "citation": "strain_citation",
        "scientific_name": "scientific_name", "host_build": "host_build"}),
    "catalogue/strain_check.tsv": ("run", {
        "organism": "organism", "label": "strain_label", "label_type": "strain_type_label",
        "called": "strain_called", "called_type": "strain_type_called",
        "haplogroup": "haplogroup", "strain_status": "strain_status",
        "species_called": "species_called", "species_share": "species_share",
        "species_status": "species_status", "mycoplasma_rpm": "mycoplasma_rpm",
        "mycoplasma_status": "mycoplasma_status", "mycoplasma_strain": "mycoplasma_strain",
        "mixed_infection": "mixed_infection", "library_layout_from_data": "library_layout_called",
        "strandedness": "strandedness", "library_status": "library_status",
        "constructs_detected": "constructs_detected", "viruses_detected": "viruses_detected"}),
    "catalogue/sample_facts.tsv": ("run", {
        "sample_title": "sample_title", "stage": "stage", "stage_confidence": "stage_confidence",
        "host_cell_type": "host_cell_type", "host_sex": "host_sex",
        "knockout": "knockout_called", "knockout_claimed": "knockout_claimed",
        "knockout_confidence": "knockout_confidence", "identity": "identity",
        "duplicate_of": "duplicate_of", "nearest_run": "nearest_run",
        "parasite_genes_measured": "parasite_genes_measured",
        "host_genes_measured": "host_genes_measured"}),
}
#: fields that can only come from raw reads, so an empty value means not checked, not missing
READ_ONLY = ("strain_called", "strain_type_called", "haplogroup", "strain_status",
             "species_called", "species_share", "species_status", "mycoplasma_rpm",
             "mycoplasma_status", "mixed_infection", "library_status", "strandedness")


def sample_tables():
    """Run metadata from the per-study sample tables, deduplicated across quantifiers."""
    want = {"run_accession": "run", "study": "study_table", "instrument_model": "instrument",
            "library_strategy": "library_strategy", "library_layout": "library_layout_stated",
            "read_count": "read_count", "condition": "condition_stated",
            "sample_title": "sample_title_table", "scientific_name": "scientific_name_table"}
    out = []
    for f in sorted(glob.glob(os.path.join(STORE, "matrices", "*", "*_samples.tsv"))):
        try:
            t = pd.read_csv(f, sep="\t", low_memory=False)
        except Exception:
            continue
        have = {k: v for k, v in want.items() if k in t.columns}
        if "run_accession" not in have:
            continue
        s = t[list(have)].rename(columns=have)
        s["study_dir"] = os.path.basename(os.path.dirname(f))
        out.append(s)
    if not out:
        return pd.DataFrame(columns=["run"])
    d = pd.concat(out, ignore_index=True)
    d["run"] = d["run"].astype(str)
    return d.drop_duplicates("run")


def corpus_columns(inputs):
    """run -> the corpus column it is part of, from the rebuilt corpus."""
    D = pickle.load(open(inputs, "rb"))
    cr = D.get("column_runs") or {}
    rows = [(c, r) for c, v in cr.items() for r in str(v).split(";") if r]
    return pd.DataFrame(rows, columns=["corpus_column", "run"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--inputs", required=True, help="a corpus inputs.pkl that carries column_runs")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    base = sample_tables()
    print("%d runs in the per-study sample tables" % len(base), flush=True)
    runs = set(base["run"])

    frames = {}
    for path, (key, cols) in SOURCES.items():
        full = os.path.join(STORE, path)
        if not os.path.exists(full):
            print("  MISSING SOURCE %s" % full, flush=True)
            continue
        t = pd.read_csv(full, sep="\t", low_memory=False)
        have = {k: v for k, v in cols.items() if k in t.columns}
        t["run"] = t[key].astype(str)
        frames[path] = t[["run"] + list(have)].rename(columns=have).drop_duplicates("run")
        runs |= set(frames[path]["run"])
        print("  %-38s %5d runs, %2d fields" % (os.path.basename(path), len(frames[path]),
                                                len(have)), flush=True)

    M = pd.DataFrame({"run": sorted(runs)})
    M = M.merge(base, on="run", how="left")
    for f in frames.values():
        M = M.merge(f, on="run", how="left", suffixes=("", "_dup"))
    M = M[[c for c in M.columns if not c.endswith("_dup")]]

    cc = corpus_columns(a.inputs)
    M = M.merge(cc, on="run", how="left")
    M["in_corpus"] = M["corpus_column"].notna()
    M["study"] = M["study_dir"].fillna(M.get("study_table"))
    M["checked_from_reads"] = M.get("strain_status").notna() if "strain_status" in M else False
    for c in READ_ONLY:
        if c in M.columns:
            M.loc[M[c].isna(), c] = NOT_CHECKED

    front = ["run", "study", "corpus_column", "in_corpus", "checked_from_reads", "organism",
             "condition_stated", "sample_title", "strain_stated", "strain_type_stated",
             "strain_type_called", "strain_status", "reference_genome", "reference_decision",
             "mycoplasma_status", "species_status", "stage", "host_cell_type",
             "knockout_claimed", "knockout_called", "duplicate_of"]
    M = M[[c for c in front if c in M.columns] + [c for c in M.columns if c not in front]]
    M.to_csv(a.out, sep="\t", index=False)

    print("\n%d runs, %d fields; %d reach the corpus, in %d columns"
          % (len(M), M.shape[1], int(M.in_corpus.sum()), M.corpus_column.nunique()))
    inc = M[M.in_corpus]
    print("\nof the runs that reach the corpus:")
    for c in ("strain_type_stated", "reference_genome", "stage", "host_cell_type",
              "strain_status", "mycoplasma_status", "species_status"):
        if c in inc.columns:
            v = inc[c].astype(str)
            known = ~v.isin(("", "nan", "unknown", "undetermined", "unstated", NOT_CHECKED))
            print("  %-20s %4d/%4d (%3.0f%%)   %s"
                  % (c, known.sum(), len(inc), 100 * known.mean(),
                     v[known].value_counts().head(3).to_dict()))
    print("->", a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
