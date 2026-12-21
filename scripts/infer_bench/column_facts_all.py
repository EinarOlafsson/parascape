"""Everything known about every column of the corpus, for every modality.

Einar 2026-12-21: "all the data needs to be accessible for each study and column", joined on the
ME49 reference, with the strain type, the treatment or knockout, mycoplasma and the rest. The facts
exist already, in sources nothing ever joined to the columns the map is built from. This joins them
and, for every field, says where the value came from: stated by the depositor, called from the
data, or not known.

Sources
    parascape.datasets                     modality, study accession, PMID, citation
    catalogue/strain_check.tsv             from the reads: strain and type called against the label,
                                           species purity, mycoplasma, mixed infection, library type
    catalogue/sample_facts.tsv             from the values: stage, host cell, host sex, whether a
                                           claimed knockout is silent, duplicates and swaps
    catalogue/strain_reference.tsv         which genome each run was quantified against
    matrices/<study>/*_samples.tsv         run to condition, read count, instrument, strategy
    column_facts.tsv                       which RNA column is untreated
    contrast_reference_decisions.tsv       the reference condition of each RNA study

    python scripts/infer_bench/column_facts_all.py --release DIR --inventory FILE --out FILE
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

STORE = os.environ.get("PARASCAPE_OMICS", "/nas_mnt/carruthers/Einar/parascape_omics")
NO_READS = "no reads deposited"
UNKNOWN = ""

#: every field the schema carries, as field -> (where it comes from, how runs become one column)
#: "worst" never lets a clean majority hide one bad run; "mode" is the usual value; "any" lists.
SCHEMA = {
    # what was measured
    # STATED by the depositor, for every run, with the evidence that was read; and CALLED from
    # the reads, which exists for far fewer runs. Keeping them apart is the point: a stated type
    # that no read ever confirmed is not the same fact as one that was verified.
    "strain_stated": ("strain_reference", "mode"),
    "strain_type_stated": ("strain_reference", "mode"),
    "strain_evidence": ("strain_reference", "mode"),
    "strain_label": ("strain_check", "mode"), "strain_called": ("strain_check", "mode"),
    "strain_type_label": ("strain_check", "mode"), "strain_type_called": ("strain_check", "mode"),
    "haplogroup": ("strain_check", "mode"), "strain_status": ("strain_check", "worst"),
    "stage": ("sample_facts", "mode"), "stage_confidence": ("sample_facts", "mode"),
    "host_cell_type": ("sample_facts", "mode"), "host_sex": ("sample_facts", "mode"),
    # what was done to it
    "knockout": ("sample_facts", "mode"), "knockout_claimed": ("sample_facts", "mode"),
    "knockout_confidence": ("sample_facts", "mode"),
    # how it was processed
    "reference_genome": ("strain_reference", "mode"), "quantifier": ("samples", "mode"),
    "instrument": ("samples", "mode"), "library_strategy": ("samples", "mode"),
    "library_layout": ("strain_check", "mode"), "strandedness": ("strain_check", "mode"),
    # whether it can be trusted
    "species_status": ("strain_check", "worst"), "species_share": ("strain_check", "mode"),
    "mycoplasma_status": ("strain_check", "worst"), "mycoplasma_rpm": ("strain_check", "max"),
    "mixed_infection": ("strain_check", "any"), "library_status": ("strain_check", "worst"),
    "identity": ("sample_facts", "mode"), "duplicate_of": ("sample_facts", "any"),
}
#: the fields that can only be answered from raw reads
READ_ONLY = ("strain_called", "strain_type_called", "haplogroup", "strain_status",
             "species_status", "species_share", "mycoplasma_status", "mycoplasma_rpm",
             "mixed_infection", "library_status", "strandedness", "library_layout")
#: for a "worst" field, fine to bad, so the column reports its worst run
WORST = ("ok", "pass", "match", "clean", "consistent", "unlabelled", "not applicable",
         "undetermined", "unknown", "uncertain", "warn", "flag", "mismatch", "contaminated", "fail")
#: the column names each source uses for the schema fields above
RENAME = {"strain_check": {"label": "strain_label", "called": "strain_called",
                           "label_type": "strain_type_label", "called_type": "strain_type_called",
                           "library": "library_type", "library_layout_from_data": "library_layout"},
          "strain_reference": {"reference": "reference_genome", "strain": "strain_stated",
                               "strain_type": "strain_type_stated",
                               "evidence_source": "strain_evidence"},
          "samples": {"instrument_model": "instrument"}}


def run_to_column():
    """run -> the corpus column it belongs to, plus the per-run facts the sample table carries."""
    from parascape.expression_views import condition_key
    rows = []
    for d in sorted(glob.glob(os.path.join(STORE, "matrices", "*"))):
        study = os.path.basename(d)
        f = os.path.join(d, "kallisto_ME49_samples.tsv")
        if not os.path.exists(f):
            continue
        s = pd.read_csv(f, sep="\t", low_memory=False)
        if "condition" not in s or "run_accession" not in s:
            continue
        cond = s["condition"].astype(str).map(condition_key).astype(str)
        keep = pd.DataFrame({"run": s["run_accession"].astype(str), "study": study,
                             "condition": cond, "column": study + "|" + cond})
        for c in ("instrument_model", "library_strategy", "read_count"):
            if c in s:
                keep[c] = s[c]
        keep["quantifier"] = np.where(s.get("kallisto", pd.Series(False, index=s.index))
                                      .astype(str).str.lower().isin(("true", "1")),
                                      "kallisto", "salmon")
        rows.append(keep)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def _one(series, how):
    """Several runs, one column value, without hiding a bad run inside a good majority."""
    v = [str(x) for x in series.dropna().tolist() if str(x) not in ("", "nan", "None")]
    if not v:
        return UNKNOWN
    if how == "any":
        return "; ".join(sorted(set(v))[:3])
    if how == "max":
        n = pd.to_numeric(pd.Series(v), errors="coerce")
        return float(n.max()) if n.notna().any() else UNKNOWN
    if how == "worst":
        rank = {w: i for i, w in enumerate(WORST)}
        return sorted(v, key=lambda x: rank.get(str(x).lower(), len(WORST)))[-1]
    return pd.Series(v).mode().iat[0]


def gather(rtc):
    """Every per-run source joined onto the runs, then collapsed to one row per column."""
    out = rtc.copy()
    for name, path in (("strain_check", "catalogue/strain_check.tsv"),
                       ("sample_facts", "catalogue/sample_facts.tsv"),
                       ("strain_reference", "catalogue/strain_reference.tsv")):
        full = os.path.join(STORE, path)
        if not os.path.exists(full):
            print("  missing source: %s" % full, flush=True)
            continue
        t = pd.read_csv(full, sep="\t", low_memory=False).rename(columns=RENAME.get(name, {}))
        key = "run_accession" if "run_accession" in t.columns and "run" not in t.columns else "run"
        t[key] = t[key].astype(str)
        want = [key] + [c for c in SCHEMA if c in t.columns and c not in out.columns]
        out = out.merge(t[want].drop_duplicates(key), left_on="run", right_on=key, how="left")
        if key != "run":
            out = out.drop(columns=[key])
    agg = {f: out.groupby("column")[f].apply(lambda s, h=how: _one(s, h))
           for f, (_src, how) in SCHEMA.items() if f in out.columns}
    got = pd.DataFrame(agg)
    got["runs"] = out.groupby("column").size()
    return got


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--release", required=True)
    ap.add_argument("--inventory", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    inv = pd.read_csv(a.inventory, sep="\t")
    rtc = run_to_column()
    print("%d runs mapped to %d columns" % (len(rtc), rtc.column.nunique() if len(rtc) else 0),
          flush=True)
    got = gather(rtc) if len(rtc) else pd.DataFrame()
    out = inv.merge(got, left_on="column", right_index=True, how="left") if len(got) else inv

    for f in SCHEMA:
        if f not in out.columns:
            out[f] = UNKNOWN
        out[f] = out[f].astype(object).where(out[f].notna(), UNKNOWN)
    for f in READ_ONLY:
        blank = out[f].astype(str).isin(("", "nan"))
        out.loc[blank, f] = NO_READS
    # a column whose perturbation is a named knockout is a genetic perturbation; a column the RNA
    # facts marked untreated is a control; nothing else is guessed from the condition string
    out["perturbation_kind"] = np.where(out.get("knockout_claimed", "").astype(str).ne(""),
                                        "genetic", np.where(out.role.astype(str).eq("control"),
                                                            "none", "unknown"))
    out.to_csv(a.out, sep="\t", index=False)

    print("\nwhat is known, per modality (% of columns)")
    out["kind"] = out.modality.fillna("").replace("", "unregistered")
    show = ["study", "condition", "role", "strain_type_stated", "strain_type_called",
            "strain_status",
            "mycoplasma_status", "species_status", "stage", "host_cell_type", "knockout_claimed",
            "reference_genome"]
    show = [c for c in show if c in out.columns]
    g = out.groupby("kind")
    rep = pd.DataFrame({f: g[f].apply(lambda s: 100.0 * np.mean(
        [str(x) not in ("", "nan", "False", "unknown", "undetermined", "unlabelled", "unstated", NO_READS)
         for x in s])) for f in show})
    rep["columns"] = g.size()
    print(rep.sort_values("columns", ascending=False).head(12).round(0).to_string())
    print("->", a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
