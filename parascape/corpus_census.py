#!/usr/bin/env python3
"""What went into one data release: studies, samples and years per data type, and genes per data type.

Paper Figure 1 (item 137, Einar 2026-12-11) states how much of the published *Toxoplasma* record one
release holds. Those numbers used to be typed into captions or counted by a website script
(`scripts/site/build_dataset_tally.py`), which counts the LIVE store and so drifts away from any frozen
release. This module counts a release from what that release itself holds:

* reprocessed RNA-seq: the frozen snapshot's `snapshot.json` (studies and verified runs);
* re-searched mass spectrometry: the release `ms_uniform/ms_project_abundance_projects.tsv`
  (projects and raw files), split by what each project measures (`ms_curated_projects.tsv`);
* realigned chromatin: one `runs.tsv` per study of the chromatin store that the release was built from;
* RIP-seq / MeRIP: the release `rip_merip/rip_merip_columns.tsv`;
* published tables: the `parascape.datasets.REGISTRY` entries of the organism whose columns are IN the
  release node table, samples counted as in the website tally (value columns, statistics not counted,
  at least one per dataset).

Every study is put in ONE information category from :data:`parascape.aggregate_corpus.EXPERIMENTAL`
(the same eleven categories the gene-level coverage uses), so the study counts and the gene coverage
of a figure share one vocabulary. Categories that are computable from the genome alone (sequence,
domain, predicted fold, conservation) are reference data, not experiments, and are not counted.

A study is counted once per category: a paper that gives RNA-seq and a proteome is counted under both,
a GEO series reprocessed from its reads AND shipped as a published table is counted once.

Years. A study is placed in the year of its publication when one is linked (earliest linked PMID,
from PubMed), and otherwise in the year its deposit became public (ENA `first_public`, the PRIDE
archive folder, or the year in a registry citation). Which one was used is kept per study
(`year_source`), because the two are not the same thing and a reader must be able to tell them apart.
"""
from __future__ import annotations

import glob
import json
import os
import re
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

from . import aggregate_corpus as ag

#: Short labels for the eleven experimental categories, as in paper figure 7A.
SHORT = {"transcript": "RNA", "translation": "Ribo.", "protein_abundance": "Prot.", "place": "Loc.",
         "fitness": "Fitn.", "modification": "Mod.", "interaction": "Inter.",
         "structure_measured": "Struct.", "chromatin": "Chrom.", "phenotype": "Phen.",
         "host_response": "Host"}

#: Plain names for legends.
NAME = {"transcript": "transcript level (RNA-seq, arrays)", "translation": "ribosome profiling",
        "protein_abundance": "protein abundance (MS)", "place": "localisation",
        "fitness": "CRISPR fitness screens", "modification": "post-translational and RNA modification",
        "interaction": "physical interaction (IP-MS, proximity, crosslinking, RIP)",
        "structure_measured": "measured structure (thermal stability)",
        "chromatin": "chromatin accessibility and marks", "phenotype": "perturbation phenotype",
        "host_response": "host response"}

#: MS project type (ms_curated_projects.tsv `experiment_type`) -> information category. Projects not
#: curated were searched but not described; they are counted as protein abundance, the default of a
#: whole-sample search, and say so in `origin`.
MS_CATEGORY = {"whole_proteome": "protein_abundance", "secretome": "protein_abundance",
               "other": "protein_abundance", "not curated": "protein_abundance",
               "subcellular_fraction": "place", "enrichment_ip": "interaction",
               "proximity_labelling": "interaction", "crosslinking": "interaction",
               "ptm_enrichment": "modification"}

#: Registry kinds that are reference annotations, not datasets of an experiment (as in the tally).
NOT_AN_EXPERIMENT = re.compile(r"\((DERIVED|COMPUTED)")
#: Columns that are statistics of a value, not a sample (the rule of the website tally, 2026-12-04).
STAT = re.compile(r"(padj|fdr|_sd|_call|_ci_|ci_low|ci_high|_hit|stringent|^n_|has_|confidence|_beta|pc\d\d|"
                  r"svm_score|reduced|member|accuracy|donors|^edge:|^bridge:|complex_|agreement|pseudotime|"
                  r"_dependence|_delta$|signature|_T2$|qvalue)")

#: Registry entries that are NOT studies of their own in a census, with the reason. The first two are
#: views of data counted already from the raw files (the MS re-search and its pull-down pairs); the
#: literature entry is text mining; the two corpus memberships stand for many studies each and are
#: replaced by those studies (:func:`interaction_corpus_studies`).
REGISTRY_SKIP = {
    "ms_uniform_research": "the uniform MS re-search, counted from its projects",
    "pulldown_reprocessed": "pull-down pairs of the MS re-search, counted from its projects",
    "literature_affinage": "literature text mining, not a measurement",
    "bioid_corpus_membership": "stands for many proximity-labelling studies, counted one by one",
    "ipms_corpus_membership": "stands for many IP-MS studies, counted one by one",
}

ORIGIN_READS = "reprocessed from raw data"
ORIGIN_TABLE = "published table"
COLUMNS = ["accession", "category", "origin", "detail", "samples", "pmids", "deposit_year"]


# --------------------------------------------------------------------------- studies per source
def rna_studies(snapshot_json: str, ena_dir: str | None = None) -> pd.DataFrame:
    """Reprocessed RNA-seq: one row per study of a frozen snapshot, samples = verified runs.

    `ena_dir` holds one ENA run report per study (`<bioproject>.tsv` with `first_public`), as written
    by `parascape.confounders.ena_reports`; the deposit year is the earliest `first_public`.
    """
    snap = json.load(open(snapshot_json))
    design = None
    sd = os.path.join(os.path.dirname(snapshot_json), "sample_design.tsv")
    if os.path.exists(sd):
        design = pd.read_csv(sd, sep="\t", usecols=["run_accession", "study_accession", "study"],
                             low_memory=False)
    rows = []
    for s in snap["studies"]:
        year = np.nan
        if ena_dir and design is not None:
            for proj in design.loc[design.study == s["study"], "study_accession"].dropna().unique():
                f = os.path.join(ena_dir, f"{proj}.tsv")
                if os.path.exists(f):
                    d = pd.read_csv(f, sep="\t", usecols=lambda c: c == "first_public")
                    y = pd.to_datetime(d.get("first_public"), errors="coerce").dt.year.min()
                    if pd.notna(y):
                        year = y if pd.isna(year) else min(year, y)
        rows.append({"accession": s["study"], "category": "transcript", "origin": ORIGIN_READS,
                     "detail": "RNA-seq", "samples": int(s["completed_runs"]), "pmids": "",
                     "deposit_year": year})
    return pd.DataFrame(rows, columns=COLUMNS)


def _pride_year(done_json: str):
    """The year of the PRIDE archive folder a project's raw files were fetched from (its release)."""
    try:
        d = json.load(open(done_json))
    except (OSError, ValueError):
        return np.nan
    for r in d.get("runs") or []:
        m = re.search(r"/archive/(\d{4})/\d{2}/", str(r.get("url", "")))
        if m:
            return int(m.group(1))
    return np.nan


def ms_studies(projects_tsv: str, curated_tsv: str, done_root: str | None = None) -> pd.DataFrame:
    """Re-searched MS projects of a release: samples = raw files searched, category from its type."""
    p = pd.read_csv(projects_tsv, sep="\t")
    cur = pd.read_csv(curated_tsv, sep="\t").set_index("project")["experiment_type"]
    rows = []
    for proj, part in p.groupby("project"):
        kind = cur.get(proj, "not curated")
        year = _pride_year(os.path.join(done_root, proj, "done.json")) if done_root else np.nan
        rows.append({"accession": proj, "category": MS_CATEGORY.get(kind, "protein_abundance"),
                     "origin": ORIGIN_READS, "detail": f"MS ({kind.replace('_', ' ')})",
                     "samples": int(part["files"].sum()), "pmids": "", "deposit_year": year})
    return pd.DataFrame(rows, columns=COLUMNS)


def chromatin_studies(root: str) -> pd.DataFrame:
    """Realigned ATAC-seq / ChIP-seq studies: one `runs.tsv` per study folder, samples = its runs."""
    rows = []
    for t in sorted(glob.glob(os.path.join(root, "PRJ*", "runs.tsv"))):
        n = sum(1 for _ in open(t)) - 1
        if n > 0:
            rows.append({"accession": os.path.basename(os.path.dirname(t)), "category": "chromatin",
                         "origin": ORIGIN_READS, "detail": "ATAC-seq / ChIP-seq", "samples": n,
                         "pmids": "", "deposit_year": np.nan})
    return pd.DataFrame(rows, columns=COLUMNS)


def rip_studies(columns_tsv: str) -> pd.DataFrame:
    """RIP-seq / MeRIP studies of a release, samples = enrichment columns (one per target and condition).

    Methylated-RNA IP (a modification: m6A, m5C) is `modification`; IP of an RNA-binding protein is
    `interaction`, the rule of `information_categories` for these columns (instruction 104).
    """
    t = pd.read_csv(columns_tsv, sep="\t")
    rows = []
    for study, part in t.groupby("study"):
        mod = part["target"].astype(str).str.contains(r"^m\d|m6A|m5C|m1A|ac4C", case=False, regex=True)
        for cat, sub in (("modification", part[mod]), ("interaction", part[~mod])):
            if len(sub):
                rows.append({"accession": study, "category": cat, "origin": ORIGIN_READS,
                             "detail": "MeRIP" if cat == "modification" else "RIP-seq",
                             "samples": int(len(sub)), "pmids": "", "deposit_year": np.nan})
    return pd.DataFrame(rows, columns=COLUMNS)


def registry_studies(node_columns, organism: str = "Tg", registry=None) -> pd.DataFrame:
    """Published tables of the registry whose columns are in the release node table.

    The category is the experimental category most of the dataset columns carry
    (`information_categories.categories_of`); a dataset with no experimental column is reference
    data and is left out. Samples = value columns, statistics not counted, at least one.
    """
    from . import datasets as D
    from . import information_categories as ic
    have = set(node_columns)
    rows = []
    for d in (registry if registry is not None else D.REGISTRY):
        if D.organism_of(d) != organism or NOT_AN_EXPERIMENT.search(d.name or "") or d.key in REGISTRY_SKIP:
            continue
        cols = [c for c in (d.columns or ()) if c in have]
        if not cols:
            continue
        votes = {}
        for c in cols:
            for cat in ic.categories_of(c):
                if cat in ag.EXPERIMENTAL:
                    votes[cat] = votes.get(cat, 0) + 1
        if not votes:
            continue
        cat = max(sorted(votes), key=lambda k: votes[k])
        m = re.search(r"\b(19[89]\d|20[0-3]\d)\b", d.citation or "")
        rows.append({"accession": d.accession or d.key, "category": cat, "origin": ORIGIN_TABLE,
                     "detail": d.kind, "samples": max(1, len([c for c in cols if not STAT.search(c)])),
                     "pmids": d.pmid or "", "deposit_year": int(m.group(1)) if m else np.nan,
                     "registry_key": d.key})
    return pd.DataFrame(rows, columns=COLUMNS + ["registry_key"])


def interaction_corpus_studies(studies_parquet: str, parsed_only: bool = True) -> pd.DataFrame:
    """The pull-down and proximity-labelling papers behind the interaction corpus, one row each.

    `interaction_studies.parquet` of a release lists every paper whose supplementary tables were read
    (PMID, year, method, genes). A paper whose tables could not be parsed contributes no gene and is
    left out when `parsed_only` (the default); the caller reports how many.
    """
    t = pd.read_parquet(studies_parquet)
    if parsed_only:
        t = t[t["parsed"].astype(bool)]
    return pd.DataFrame({"accession": "PMID:" + t["pmid"].astype(str), "category": "interaction",
                         "origin": ORIGIN_TABLE, "detail": t["method"].astype(str),
                         "samples": 1, "pmids": t["pmid"].astype(str),
                         "deposit_year": pd.to_numeric(t["year"], errors="coerce")}, columns=COLUMNS)


def combine(*parts: pd.DataFrame) -> pd.DataFrame:
    """One table of studies; a study is counted once per category (reprocessed wins over a table)."""
    t = pd.concat([p for p in parts if p is not None and len(p)], ignore_index=True)
    t["_order"] = (t.origin != ORIGIN_READS).astype(int)
    t = (t.sort_values(["_order", "accession"]).drop_duplicates(["accession", "category"])
         .drop(columns="_order").reset_index(drop=True))
    return t


# --------------------------------------------------------------------------- years
def attach_pmids(studies: pd.DataFrame, datasets_json: str) -> pd.DataFrame:
    """Fill `pmids` of reprocessed studies from the datasets page list (`parascape_datasets.json`).

    That list links each study to PubMed in a stated order of trust (registry, GEO catalogue, PRIDE
    record, NCBI link) and never guesses one; a study it links to nothing keeps no PMID.
    """
    dj = json.load(open(datasets_json))
    link = {}
    for key in ("rna", "proteomics", "chromatin", "curated"):
        for x in dj.get(key, []):
            ids = [str(p) for p in (x.get("pmids") or []) if str(p).strip()]
            pub = x.get("publication") or {}
            if pub.get("pmid"):
                ids.append(str(pub["pmid"]))
            for acc in {x.get("accession"), x.get("bioproject")} - {None}:
                if ids:
                    link.setdefault(acc, set()).update(ids)
    out = studies.copy()
    out["pmids"] = [";".join(sorted(set(str(p).split(";")) - {""} | link.get(a, set())))
                    for a, p in zip(out.accession, out.pmids.fillna(""))]
    return out


def parse_esummary(payload: dict) -> dict:
    """{pmid: year} from an NCBI esummary JSON reply (`pubdate` begins with the year)."""
    res = payload.get("result", {})
    out = {}
    for uid in res.get("uids", []):
        m = re.match(r"(\d{4})", str(res.get(uid, {}).get("pubdate", "")))
        if m:
            out[str(uid)] = int(m.group(1))
    return out


def fetch_pubmed_years(pmids, cache_csv: str, batch: int = 200) -> pd.DataFrame:
    """PubMed year of each PMID, cached in `cache_csv` (pmid,year); only missing PMIDs are asked for.

    NCBI E-utilities, a generic tool name and no contact details, one request per `batch` PMIDs.
    """
    have = pd.read_csv(cache_csv, dtype={"pmid": str}) if os.path.exists(cache_csv) else \
        pd.DataFrame({"pmid": pd.Series(dtype=str), "year": pd.Series(dtype=float)})
    want = sorted({str(p) for p in pmids if str(p).isdigit()} - set(have.pmid))
    got = {}
    for i in range(0, len(want), batch):
        q = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(want[i:i + batch]),
                                    "retmode": "json", "tool": "parascape"})
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        with urllib.request.urlopen(urllib.request.Request(url, data=q.encode()), timeout=60) as r:
            got.update(parse_esummary(json.loads(r.read().decode())))
    new = pd.DataFrame({"pmid": list(got), "year": list(got.values())})
    out = pd.concat([have, new], ignore_index=True).drop_duplicates("pmid")
    if len(new):
        out.to_csv(cache_csv, index=False)
    return out


def assign_years(studies: pd.DataFrame, pmid_years: dict) -> pd.DataFrame:
    """`year`: earliest linked publication year, else the deposit year; `year_source` says which."""
    out = studies.copy()
    years, source = [], []
    for p, dep in zip(out.pmids.fillna(""), out.deposit_year):
        ys = [pmid_years[x] for x in str(p).split(";") if x in pmid_years]
        if ys:
            years.append(min(ys))
            source.append("publication")
        elif pd.notna(dep):
            years.append(int(dep))
            source.append("deposit")
        else:
            years.append(np.nan)
            source.append("none")
    out["year"] = years
    out["year_source"] = source
    return out


# --------------------------------------------------------------------------- summaries
def per_category(studies: pd.DataFrame) -> pd.DataFrame:
    """Studies and samples per category and origin, in the order of :data:`SHORT`."""
    g = studies.groupby(["category", "origin"]).agg(studies=("accession", "size"),
                                                    samples=("samples", "sum")).reset_index()
    g["order"] = g.category.map({c: i for i, c in enumerate(SHORT)})
    return g.sort_values(["order", "origin"]).drop(columns="order").reset_index(drop=True)


def per_year(studies: pd.DataFrame) -> pd.DataFrame:
    """Year x category study counts (studies with no year are left out and counted by the caller)."""
    t = studies.dropna(subset=["year"]).copy()
    t["year"] = t.year.astype(int)
    m = t.pivot_table(index="year", columns="category", values="accession", aggfunc="count", fill_value=0)
    cols = [c for c in SHORT if c in m.columns]
    m = m[cols]
    return m.reindex(range(m.index.min(), m.index.max() + 1), fill_value=0)


def gene_matrix(nodes: pd.DataFrame, categories=ag.EXPERIMENTAL) -> pd.DataFrame:
    """Gene x category measured (bool), genes ordered by how many categories measure them (most first),
    then by the category order, so the matrix reads as nested blocks."""
    M = ag.is_measured(nodes)
    cols = [c for c in categories if c in M.columns]
    # columns ordered by how many genes they measure (most first; ties in category order)
    cols = sorted(cols, key=lambda c: (-int(M[c].sum()), cols.index(c)))
    M = M[cols]
    key = M.sum(axis=1)
    lex = M.astype(int).astype(str).agg("".join, axis=1)
    order = pd.DataFrame({"n": key, "lex": lex}).sort_values(["n", "lex"], ascending=[False, False]).index
    return M.loc[order]


def types_per_gene(M: pd.DataFrame) -> pd.Series:
    """Number of genes measured by k categories, k = 0..ncols."""
    return M.sum(axis=1).value_counts().reindex(range(M.shape[1] + 1), fill_value=0)
