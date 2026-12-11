#!/usr/bin/env python3
"""Every quality control ParaScape runs, summarised from the stored outputs for the paper supplement.

Item 137 (Einar 2026-12-11, Figure 1 feedback): "There should be supplementary panels for all of the
quality controls as well." The checks themselves live elsewhere and are not re-run here:

* per-sample read checks (item 126): `catalogue/strain_check.tsv` (written by `strain_check.py`) and
  the expression-derived facts `catalogue/sample_facts.tsv`;
* RNA-seq quantification: the confounder build's `qc_runs.csv` and `runs_annotated.csv`, and the
  frozen snapshot's `snapshot.json` (reference per study);
* mass spectrometry: the release `ms_uniform/ms_project_abundance_projects.tsv` (genes identified,
  admission and the reason a project was not admitted);
* chromatin: one `stats.json` per run and one MACS3 `peaks_peaks.narrowPeak` per sample;
* RIP-seq / MeRIP: replicate agreement table;
* dataset admission (item 65 `biological_eligibility.tsv`) and refusals recorded in item 41;
* the data-quality exclusion grid (`qc_sets/<organism>/index.json`, :mod:`parascape.qc_exclusion`) and
  the clustering stability against consensus size (`parascape.cluster_stability` output).

Each function returns a tidy table. A check that has no stored result returns an empty table and the
caller says so; nothing is imputed.

Outcome vocabulary of a per-run check (column `outcome`):

  agrees        the call agrees with the label the archive gives
  called        a call was made and there is no label to check it against
  flagged       the call contradicts the label, or a contaminant / conflict was found
  undetermined  the check ran and could not make a call
A run the check never reached is not a row (it is "not checked" and counted by the caller).
"""
from __future__ import annotations

import glob
import json
import os
import re

import numpy as np
import pandas as pd

OUTCOMES = ("agrees", "called", "flagged", "undetermined")

#: Read checks on `strain_check.tsv` (full checks only: source == "reads"):
#: name -> (status column, {value: outcome}, confidence column or None, organisms or None = all)
READ_CHECKS = {
    "mycoplasma": ("mycoplasma_status", {"clean": "agrees", "trace": "agrees", "contaminated": "flagged",
                                         "undetermined": "undetermined"}, "mycoplasma_confidence", None),
    "strain": ("strain_status", {"match": "agrees", "unlabelled": "called", "mismatch": "flagged",
                                 "undetermined": "undetermined"}, "strain_confidence", None),
    "species": ("species_status", {"match": "agrees", "mismatch": "flagged",
                                   "undetermined": "undetermined"}, "species_confidence", None),
    "host species": ("host_species", {"Homo sapiens": "called", "Mus musculus": "called",
                                      "Chlorocebus sabaeus": "called", "Sus scrofa": "called",
                                      "mixed": "called", "undetermined": "undetermined"},
                     "host_confidence", None),
    "mouse strain": ("mouse_strain", None, None, None),
    "sex": ("host_sex", {"male": "called", "female": "called", "undetermined": "undetermined"},
            "sex_confidence", None),
    "library": ("library_status", {"match": "agrees", "mismatch": "flagged"}, None, None),
    "mixed infection": ("mixed_infection", {"single": "agrees", "mixed": "flagged",
                                            "undetermined": "undetermined"}, None, None),
    "virus": ("viruses_detected", None, "virus_confidence", None),
    "constructs": ("constructs_detected", None, None, None),
    "Pf drug alleles": ("pf_drug_mutant", None, None, {"pf"}),
}

#: Expression-derived checks on `sample_facts.tsv`: name -> (column, {value: outcome}, confidence)
FACT_CHECKS = {
    "stage": ("stage", {"tachyzoite": "called", "bradyzoite": "called", "converting": "called",
                        "undetermined": "undetermined"}, "stage_confidence"),
    "host cell type": ("host_cell_type", "called-unless-undetermined", "host_cell_type_confidence"),
    "sex": ("host_sex", {"male": "called", "female": "called", "undetermined": "undetermined"},
            "host_sex_confidence"),
    "knockout": ("knockout", {"absent as claimed": "agrees", "still expressed": "flagged",
                              "undetermined": "undetermined"}, "knockout_confidence"),
    "duplicates and swaps": ("identity", {"consistent": "agrees", "duplicate": "flagged",
                                          "possible label swap": "flagged",
                                          "undetermined": "undetermined"}, "identity_confidence"),
}

PLASMODIUM = {"pf", "pb", "pv", "pk", "py", "pc", "pcy", "pkn", "pch"}


def _outcome_presence(v):
    """Checks that only report what they FOUND (virus, constructs, drug alleles, mouse strain)."""
    if pd.isna(v) or str(v).strip() == "":
        return None
    return "undetermined" if str(v) == "undetermined" else "flagged"


def read_check_outcomes(table: pd.DataFrame, runs=None) -> pd.DataFrame:
    """Long table run x check of `strain_check.tsv`: outcome and confidence of every full read check.

    `runs` restricts the table to those runs (e.g. the runs of a frozen snapshot). Presence-only checks
    (virus, constructs, Pf drug alleles, mouse strain) report a run as `flagged` when something was
    found ("detected"), and leave it out otherwise, because absence there is not a call.
    """
    t = table[table["source"] == "reads"]
    if runs is not None:
        t = t[t["run"].isin(set(runs))]
    rows = []
    for name, (col, mapping, conf, orgs) in READ_CHECKS.items():
        part = t if orgs is None else t[t["organism"].isin(orgs)]
        for r in part.itertuples(index=False):
            v = getattr(r, col)
            if mapping is None:
                if name == "mouse strain":
                    out = None if pd.isna(v) else ("undetermined" if v == "undetermined" else "called")
                else:
                    out = _outcome_presence(v)
            else:
                out = mapping.get(v) if isinstance(v, str) else None
            if out is None:
                continue
            c = getattr(r, conf) if conf else np.nan
            rows.append({"run": r.run, "study": r.study, "organism": r.organism, "check": name,
                         "value": v, "outcome": out, "confidence": pd.to_numeric(c, errors="coerce")})
    return pd.DataFrame(rows, columns=["run", "study", "organism", "check", "value", "outcome", "confidence"])


def fact_outcomes(facts: pd.DataFrame, runs=None) -> pd.DataFrame:
    """Long table run x check of the expression-derived sample facts (`sample_facts.tsv`)."""
    t = facts if runs is None else facts[facts["run"].isin(set(runs))]
    rows = []
    for name, (col, mapping, conf) in FACT_CHECKS.items():
        for r in t[["run", "study", col, conf]].itertuples(index=False):
            v = r[2]
            if not isinstance(v, str) or v == "not applicable":
                continue
            if mapping == "called-unless-undetermined":
                out = "undetermined" if v == "undetermined" else "called"
            else:
                out = mapping.get(v)
            if out is None:
                continue
            rows.append({"run": r[0], "study": r[1], "check": name, "value": v, "outcome": out,
                         "confidence": pd.to_numeric(r[3], errors="coerce")})
    return pd.DataFrame(rows, columns=["run", "study", "check", "value", "outcome", "confidence"])


def outcome_counts(long: pd.DataFrame, total_runs: int | None = None) -> pd.DataFrame:
    """Check x outcome run counts, plus `checked` and (when `total_runs` is given) `not_checked`."""
    if not len(long):
        return pd.DataFrame(columns=["check", *OUTCOMES, "checked"])
    c = long.pivot_table(index="check", columns="outcome", values="run", aggfunc="nunique", fill_value=0)
    for o in OUTCOMES:
        if o not in c.columns:
            c[o] = 0
    c = c[list(OUTCOMES)]
    c["checked"] = c.sum(axis=1)
    if total_runs is not None:
        c["not_checked"] = total_runs - c["checked"]
    c["median_confidence"] = long.groupby("check")["confidence"].median()
    return c.reset_index()


def mycoplasma(table: pd.DataFrame, runs=None) -> pd.DataFrame:
    """Runs with a full mycoplasma check: reads per million, species, strain and their confidences."""
    t = table[(table["source"] == "reads") & table["mycoplasma_status"].notna()]
    if runs is not None:
        t = t[t["run"].isin(set(runs))]
    return t[["run", "study", "organism", "mycoplasma_rpm", "mycoplasma_status", "mycoplasma_top",
              "mycoplasma_confidence", "mycoplasma_strain", "mycoplasma_strain_confidence"]].reset_index(drop=True)


def strain_calls(table: pd.DataFrame, runs=None) -> pd.DataFrame:
    """Label type x called type of every T. gondii run with a full strain check (counts)."""
    t = table[(table["source"] == "reads") & (table["organism"] == "toxoplasma")
              & (table["strain_status"] != "not applicable")]
    if runs is not None:
        t = t[t["run"].isin(set(runs))]
    lab = t["label_type"].fillna("no label").replace({"": "no label"}).astype(str)
    lab = lab.where(lab.isin(["I", "II", "III"]), "other / no label")
    call = t["called_type"].fillna("undetermined").astype(str)
    call = call.where(call.isin(["I", "II", "III"]), "undetermined")
    return pd.crosstab(lab, call).reindex(index=["I", "II", "III", "other / no label"],
                                          columns=["I", "II", "III", "undetermined"], fill_value=0)


# --------------------------------------------------------------------------- RNA-seq
def rna_runs(qc_runs_csv: str, runs_annotated_csv: str) -> pd.DataFrame:
    """One row per quantified run: read count, parasite share, host share, overall mapping rate."""
    q = pd.read_csv(qc_runs_csv)
    a = pd.read_csv(runs_annotated_csv, usecols=["run", "study", "mapping_rate", "layout", "platform"])
    a = a.drop_duplicates(["study", "run"])
    return q.merge(a, on=["run", "study"], how="left")


def runs_per_reference(snapshot_json: str) -> pd.DataFrame:
    """Runs and studies per quantification reference of a frozen snapshot.

    Every run is quantified against ME49 (+ the host of its study); runs of type I or type III
    parasites are ALSO quantified against their own strain (GT1, VEG; instruction 123) when that has
    landed, and the snapshot's `own_strain` block says how many of a study's runs it covers.
    """
    s = json.load(open(snapshot_json))
    rows = {}
    for st in s["studies"]:
        ref = s.get("study_host_reference", {}).get(st["study"], "ME49_host")
        r = rows.setdefault(ref, [0, 0])
        r[0] += 1
        r[1] += int(st["completed_runs"])
    own = s.get("own_strain", {}).get("studies") or []
    if isinstance(own, str):
        import ast
        own = ast.literal_eval(own)
    for st in own:
        for ref in st.get("references") or []:
            if ref.startswith("ME49"):
                continue
            r = rows.setdefault(f"{ref} (own strain)", [0, 0])
            r[0] += 1
            r[1] += int(st.get("own_strain_runs") or 0) if len([x for x in st["references"]
                                                               if not x.startswith("ME49")]) == 1 else 0
    return pd.DataFrame([{"reference": k, "studies": v[0], "runs": v[1]} for k, v in rows.items()])


def colour_space_runs(verified_json: str) -> int:
    """Runs of a snapshot quantified by the AB SOLiD colour-space route (`colourspace_<ref>` tables)."""
    v = json.load(open(verified_json))
    return sum(1 for rec in v.values() if "colourspace_" in json.dumps(rec.get("signature", [])))


# --------------------------------------------------------------------------- mass spectrometry
REASON_CLASS = (
    (r"curated as", "measures enrichment, not abundance"),
    (r"genes \(< ", "fewer than 100 genes identified"),
    (r"Spearman", "disagrees with the existing proteome"),
)


def ms_projects(projects_tsv: str, curated_tsv: str | None = None) -> pd.DataFrame:
    """Per searched MS project (and instrument): raw files, genes identified at q <= 0.01 with unique
    peptides (`ms_genes`), admission as an abundance measurement, and the class of the reason when not."""
    p = pd.read_csv(projects_tsv, sep="\t")
    p["reason"] = "admitted"
    for pat, label in REASON_CLASS:
        p.loc[~p["admitted"] & p["why_not"].astype(str).str.contains(pat, regex=True), "reason"] = label
    p.loc[~p["admitted"] & (p["reason"] == "admitted"), "reason"] = "other"
    return p


# --------------------------------------------------------------------------- chromatin
def chromatin_runs(root: str) -> pd.DataFrame:
    """Alignment and duplicate statistics of every realigned chromatin run (`runs/<run>/stats.json`)."""
    rows = []
    for f in sorted(glob.glob(os.path.join(root, "PRJ*", "runs", "*", "stats.json"))):
        d = json.load(open(f))
        d["study"] = f.split(os.sep)[-4]
        rows.append(d)
    return pd.DataFrame(rows)


def chromatin_peaks(root: str) -> pd.DataFrame:
    """MACS3 peaks called per chromatin sample (lines of `samples/<sample>/peaks_peaks.narrowPeak`)."""
    rows = []
    for f in sorted(glob.glob(os.path.join(root, "PRJ*", "samples", "*", "peaks_peaks.narrowPeak"))):
        with open(f) as fh:
            n = sum(1 for _ in fh)
        rows.append({"study": f.split(os.sep)[-4], "sample": f.split(os.sep)[-2], "peaks": n})
    return pd.DataFrame(rows, columns=["study", "sample", "peaks"])


# --------------------------------------------------------------------------- admission
VERDICTS = ("organism", "quantity", "assay", "evidence_grade", "unit", "stage", "access", "mapping")


def admission_verdicts(eligibility_tsv: str) -> pd.DataFrame:
    """Check x verdict counts of the dataset-admission audit (item 65), and the final admission."""
    t = pd.read_csv(eligibility_tsv, sep="\t")
    rows = []
    for v in VERDICTS:
        for val, n in t[f"{v}_verdict"].value_counts().items():
            rows.append({"check": v, "verdict": val, "datasets": int(n)})
    for val, n in t["admission"].value_counts().items():
        rows.append({"check": "admission", "verdict": val, "datasets": int(n)})
    return pd.DataFrame(rows)


_REFUSED = re.compile(r"^\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|\s*refused\s*[—-]+\s*([^|]+?)\s*\|", re.M)


def refused_candidates(ledger_md: str) -> pd.DataFrame:
    """Candidate datasets refused in a ledger item (table rows `| source | slot | refused — reason |`)."""
    txt = open(ledger_md).read()
    rows = [{"candidate": a.strip(), "slot": b.strip(), "reason": c.replace("*", "").strip()}
            for a, b, c in _REFUSED.findall(txt)]
    return pd.DataFrame(rows, columns=["candidate", "slot", "reason"]).drop_duplicates()


# --------------------------------------------------------------------------- grid and stability
def exclusion_grid(index_json: str) -> pd.DataFrame:
    """One row per exclusion combination of a precomputed QC-set index (`qc_exclusion.key` order)."""
    d = json.load(open(index_json))
    rows = []
    for k, v in d["sets"].items():
        rows.append({"key": k or "none", "n_exclusions": 0 if not k else len(k.split("+")),
                     "runs_excluded": v.get("samples_excluded"), "studies_excluded": v.get("studies_excluded"),
                     "runs_passing": v.get("rna_runs_passing"), "studies_passing": v.get("rna_studies_passing"),
                     "genes_clustered": v.get("genes_clustered"), "clusters": v.get("clusters"),
                     "ari_vs_all_samples": v.get("ari_vs_all_samples")})
    out = pd.DataFrame(rows)
    out.attrs.update({k: d.get(k) for k in ("consensus", "rna_runs", "rna_studies", "flag_counts", "built")})
    return out


def stability(numbers_json: str) -> pd.DataFrame:
    """Pairwise ARI between independent consensus clusterings, per consensus size (long table)."""
    d = json.load(open(numbers_json))
    rows = []
    for size, v in d.items():
        for i, a in enumerate(v.get("ari", [])):
            rows.append({"consensus_seeds": int(size), "pair": i, "ari": a})
    return pd.DataFrame(rows).sort_values(["consensus_seeds", "pair"]).reset_index(drop=True)
