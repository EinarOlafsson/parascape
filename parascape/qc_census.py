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


# --------------------------------------------------------------------------- how each read check is defined
#: Where the read-check panels are kept. The application takes the same value from
#: PARASCAPE_STRAIN_PANEL when it is set; `parascape.strain_check` builds and reads them there.
def _panel_dir(panel_dir: str | None = None) -> str:
    """The strain-panel directory: the argument, then PARASCAPE_STRAIN_PANEL, then the store."""
    from parascape import strain_check as SC
    return panel_dir or str(SC.PANEL_DIR)


def check_rules() -> pd.DataFrame:
    """One row per read check: what it counts, in which panel, and the exact rule that calls a run positive.

    Every number here is read from the constants the check itself uses
    (:mod:`parascape.strain_check`), so the table cannot drift from the code that wrote the calls.
    Columns: `check`, `panel`, `counted`, `positive`, `undetermined`, `not_positive`, `reported`.
    """
    from parascape import strain_check as SC
    read_rule = (f"a read counts for one group when at least 2 k-mers of that group are seen in it "
                 f"and no k-mer of another group (k = {SC.K}, canonical, low-complexity k-mers removed, "
                 f"k-mers shared between groups or with a host transcriptome removed when the panel was built)")
    sample = f"the first {SC.MAX_READS:,} reads of the run"
    rows = [
        {"check": "mycoplasma", "panel": "mycoplasma.npz",
         "counted": f"reads of 7 cell-culture mollicute genomes; {read_rule}; "
                    f"a species counts only when its reads are spread over the genome "
                    f"(>= {SC.MYCO_MIN_BINS} distinct 1-kb bins, or >= 20 reads outside rRNA)",
         "positive": f"contaminated: >= {SC.MYCO_CONTAMINATED:.0f} supported reads per million sampled reads; "
                     f"trace: >= {SC.MYCO_TRACE:.0f} and < {SC.MYCO_CONTAMINATED:.0f}",
         "undetermined": f"fewer than {SC.MYCO_MIN_READS:,} reads sampled",
         "not_positive": f"clean: < {SC.MYCO_TRACE:.0f} supported reads per million",
         "reported": "mycoplasma_status, mycoplasma_rpm, mycoplasma_top, mycoplasma_strain"},
        {"check": "virus", "panel": "viruses.npz",
         "counted": f"reads of 5 virus genomes (2 parasite viruses, 3 cell-culture / serum viruses); {read_rule}",
         "positive": f"detected: >= {SC.VIRUS_MIN_READS} reads AND >= {SC.VIRUS_MIN_COVERAGE:.0%} of that "
                     f"genome panel k-mers seen at least once",
         "undetermined": "never undetermined: absence of reads is reported as not detected",
         "not_positive": "trace: reads seen but below either threshold (index hopping from another library of "
                         "the same lane); not detected: no reads",
         "reported": "viruses_detected, virus_rpm, virus_confidence"},
        {"check": "host species", "panel": "host.npz",
         "counted": f"reads of 10 host transcriptomes (Ensembl 116 cDNA), 1 k-mer in {2 ** 6} kept by hash; "
                    f"{read_rule}",
         "positive": "the top host is called when it holds >= 80 % of the host-specific reads; below that the "
                     "run is called mixed",
         "undetermined": f"fewer than {SC.MIN_HOST_READS} host-specific reads (a blood-stage or purified-parasite "
                         f"sample has almost no host mRNA)",
         "not_positive": "match / mismatch against the host the archive states, where it states one",
         "reported": "host_species, host_status, host_confidence"},
        {"check": "host sex", "panel": "host_sex.npz",
         "counted": "reads of XIST / Xist and of every chrY transcript, after removing k-mers found elsewhere "
                    "in the same transcriptome (so X-linked homologues and the pseudoautosomal copies do not count)",
         "positive": "male: >= 10 chrY reads; female: >= 10 XIST reads and < 3 chrY reads",
         "undetermined": "neither rule met (cell lines lose the Y chromosome or XIST)",
         "not_positive": "not applicable when the host is not human or mouse",
         "reported": "host_sex, sex_confidence"},
        {"check": "parasite species", "panel": "species.npz",
         "counted": f"reads of 26 apicomplexan reference genomes, 1 k-mer in {2 ** 5} kept by hash; {read_rule}",
         "positive": f"called at >= {SC.MIN_SPECIES_READS} species-specific reads AND >= 100 per million sampled, "
                     f"with the top species holding >= 80 % of them; below 80 % the run is called mixed species",
         "undetermined": f"fewer than {SC.MIN_SPECIES_READS} species-specific reads or fewer than 100 per million "
                         f"(k-mer noise in a host-only library)",
         "not_positive": "mismatch when the called species is not the species the archive states",
         "reported": "species_called, species_share, species_status, species_confidence"},
        {"check": "strain", "panel": "toxo_strains.npz / pf_lines.npz",
         "counted": "alleles at variant sites of single-copy, expressed transcripts, one k-mer pair per site; "
                    "a site is informative when one allele holds >= 80 % of the reads covering it",
         "positive": f"a strain fits when the sample differs from it at <= {SC.FIT:.0%} of the compared sites; "
                     f"strains within {SC.WITHIN:.0%} of the closest are reported with it",
         "undetermined": f"fewer than {SC.MIN_SITES} informative sites",
         "not_positive": "mismatch when the clonal type called contradicts the type the publication or the "
                         "archive states; unlabelled when there is no strain to check against",
         "reported": "called, called_type, differs, informative_sites, strain_status, strain_confidence"},
        {"check": "mixed infection", "panel": "toxo_strains.npz / pf_lines.npz",
         "counted": "sites covered by >= 4 reads where a second allele holds a meaningful share",
         "positive": f"mixed when the fraction of such sites is above the calibrated single-strain range",
         "undetermined": "too few deeply covered sites",
         "not_positive": "single", "reported": "mixed_infection, two_allele_fraction, minor_allele_share"},
    ]
    out = pd.DataFrame(rows, columns=["check", "panel", "counted", "positive", "undetermined",
                                      "not_positive", "reported"])
    out.attrs["read_sample"] = sample
    out.attrs["k"] = SC.K
    return out


def check_panels(panel_dir: str | None = None) -> pd.DataFrame:
    """One row per built k-mer panel: kind, k, hash sampling, groups and how many k-mers each group kept."""
    d = _panel_dir(panel_dir)
    rows = []
    for path in sorted(glob.glob(os.path.join(d, "*.json"))):
        try:
            m = json.load(open(path))
        except ValueError:
            continue
        if not isinstance(m, dict) or "kind" not in m:
            continue
        name = os.path.basename(path)[:-5]
        groups = m.get("groups") or m.get("strains") or []
        per = m.get("kmers_per_group") or {}
        rows.append({"panel": f"{name}.npz", "kind": m.get("kind"), "k": m.get("k"),
                     "hash_sampling": m.get("sampling") or "all k-mers",
                     "groups": len(groups), "sites": m.get("n_sites"), "kmers": m.get("n_kmers"),
                     "kmers_smallest_group": min(per.values()) if per else None,
                     "kmers_largest_group": max(per.values()) if per else None,
                     "built": m.get("built"), "version": m.get("version"),
                     "what": (m.get("what") or m.get("genes_rule") or "")})
    return pd.DataFrame(rows, columns=["panel", "kind", "k", "hash_sampling", "groups", "sites", "kmers",
                                       "kmers_smallest_group", "kmers_largest_group", "built", "version", "what"])


def panel_sequences(panel_dir: str | None = None) -> pd.DataFrame:
    """Every reference sequence a read-check panel was built from: group, accession, checksum, k-mers kept.

    Read from each panel own `<panel>.json` (its `sources` block) and from `sources.json`, so the table
    names the exact file each call was made against.
    """
    d = _panel_dir(panel_dir)
    shared = {}
    spath = os.path.join(d, "sources.json")
    if os.path.exists(spath):
        shared = json.load(open(spath))
    rows = []
    for path in sorted(glob.glob(os.path.join(d, "*.json"))):
        name = os.path.basename(path)[:-5]
        try:
            m = json.load(open(path))
        except ValueError:
            continue
        if not isinstance(m, dict) or "kind" not in m:
            continue
        per = m.get("kmers_per_group") or {}
        src = m.get("sources") or {}
        acc = m.get("accessions") or {}
        for group, rec in src.items():
            files, assembly, sha, url, bytes_ = [], "", "", "", None
            if isinstance(rec, str):
                files = [rec]
            elif isinstance(rec, list):
                files = [str(x) for x in rec]
            elif isinstance(rec, dict):
                files = [rec.get("file")] if rec.get("file") else list(rec.get("files") or [])
                assembly = rec.get("assembly") or ""
                sha, url, bytes_ = rec.get("sha256", ""), rec.get("url", ""), rec.get("bytes")
                if rec.get("accessions"):
                    assembly = assembly or ", ".join(rec["accessions"])
            if not assembly and isinstance(acc.get(group), list):
                assembly = ", ".join(acc[group])
            for f in files or [""]:
                rows.append({"panel": f"{name}.npz", "group": group, "accession": assembly,
                             "file": os.path.basename(f or ""), "sha256": sha, "bytes": bytes_,
                             "url": url, "kmers_in_panel": per.get(group)})
    have = {(r["group"], r["file"]) for r in rows}
    for key, rec in shared.items():
        kind, _, group = key.partition(":")
        if not isinstance(rec, dict):
            continue
        #: a sequence already listed under the panel it went into is not repeated here
        if (group, os.path.basename(rec.get("file") or "")) in have:
            continue
        rows.append({"panel": f"{kind} (downloaded, in sources.json)", "group": group,
                     "accession": rec.get("assembly") or ", ".join(rec.get("accessions") or []),
                     "file": os.path.basename(rec.get("file") or ""), "sha256": rec.get("sha256", ""),
                     "bytes": rec.get("bytes"), "url": rec.get("url", ""), "kmers_in_panel": None})
    out = pd.DataFrame(rows, columns=["panel", "group", "accession", "file", "sha256", "bytes", "url",
                                      "kmers_in_panel"])
    return out.drop_duplicates(["panel", "group", "file"]).sort_values(["panel", "group"]).reset_index(drop=True)


#: A run is listed as a positive call of a check when its stored status is one of these.
POSITIVE_STATUS = {"mycoplasma": ("contaminated", "trace"), "parasite species": ("mismatch",),
                   "strain": ("mismatch",)}


def positive_calls(table: pd.DataFrame, runs=None) -> pd.DataFrame:
    """Every run a read check called positive, with the reads behind the call.

    `reads_per_million` is the stored rate; `supported_reads` is that rate times the number of reads
    sampled in the run, which is the count of reads that carried the panel k-mers. Virus rows carry the
    rate of the detected virus; a run with two detected viruses gives two rows.
    """
    t = table[table["source"] == "reads"]
    if runs is not None:
        t = t[t["run"].isin(set(runs))]
    rows = []

    def add(r, check, call, rpm, conf, evidence):
        n = pd.to_numeric(r.reads_sampled, errors="coerce")
        rate = pd.to_numeric(rpm, errors="coerce")
        rows.append({"run": r.run, "study": r.study, "organism": r.organism, "check": check, "call": call,
                     "reads_sampled": None if pd.isna(n) else int(n),
                     "reads_per_million": None if pd.isna(rate) else float(rate),
                     "supported_reads": None if pd.isna(rate) or pd.isna(n) else int(round(rate * n / 1e6)),
                     "confidence": pd.to_numeric(conf, errors="coerce"), "evidence": evidence})

    for r in t.itertuples(index=False):
        if r.mycoplasma_status in POSITIVE_STATUS["mycoplasma"]:
            add(r, "mycoplasma", f"{r.mycoplasma_status}: {r.mycoplasma_top}", r.mycoplasma_rpm,
                r.mycoplasma_confidence, f"strain {r.mycoplasma_strain}" if isinstance(r.mycoplasma_strain, str) else "")
        if isinstance(r.viruses_detected, str) and r.viruses_detected not in ("", "undetermined"):
            rates = {}
            if isinstance(r.virus_rpm, str):
                for part in r.virus_rpm.split(","):
                    k, _, v = part.partition("=")
                    rates[k.strip()] = v
            for v in [x.strip() for x in r.viruses_detected.split(",") if x.strip()]:
                add(r, "virus", f"detected: {v}", rates.get(v), r.virus_confidence, "")
        if r.species_status == "mismatch":
            add(r, "parasite species", f"called {r.species_called}", np.nan, r.species_confidence,
                f"{r.species_share} of the species-specific reads" if pd.notna(r.species_share) else "")
        if r.strain_status == "mismatch":
            add(r, "strain", f"labelled {r.label or 'unlabelled'}, called {r.called}", np.nan,
                r.strain_confidence, f"{r.informative_sites} informative sites, differs at {r.differs}")
    return pd.DataFrame(rows, columns=["run", "study", "organism", "check", "call", "reads_sampled",
                                       "reads_per_million", "supported_reads", "confidence", "evidence"])
