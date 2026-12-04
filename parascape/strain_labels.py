"""Per-gene strain labels: which lineage expresses a gene highest, carries a divergent allele, has it.

Three labels, each a colour-by on the site and a target for inference:

``strain_expression``
    Which of the four lineages -- type I, type II, type III, atypical (everything outside I/II/III:
    FOU, MAS, GAB, COUG, CAST, p89, RUB, VAND, TgCatPRC2, haplogroups 4-16) -- transcribes the gene
    highest, from ParaScape's own uniformly reprocessed RNA-seq. Study identity explains most of
    the variance in this corpus, so the comparison is made WITHIN a study that profiled several
    lineages under one condition, and a gene is called biased only when the winning lineage beats
    the next by a stated log2 margin with at least two runs behind it. Everything else is
    ``no bias``, which here means "not resolved by these studies", not "equal across lineages".

``strain_allele``
    Which lineages carry a divergent allele -- the gene's amino-acid divergence from the ME49
    (type II) reference is in the top `top_fraction` of that lineage's genes -- and, separately,
    which lineages carry a PUBLISHED virulence allele. Multi-valued, so it is a long table.

``strain_presence``
    Whether the gene exists in each lineage's genome, from ToxoDB syntenic ortholog calls across
    the sequenced strain genomes, plus one categorical summary per gene.

The thresholds are arguments with the defaults recorded in the sidecars, never hidden constants,
and every count the site or a figure shows comes from the functions here.
"""

from __future__ import annotations

import datetime as _dt
import json
import os
import re
from dataclasses import dataclass
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

#: the four lineage labels, in the order the site shows them
LINEAGES = ("I", "II", "III", "atypical")

#: Toxoplasma strain -> lineage. The sequenced strain genomes in ToxoDB come first, then the
#: strains that appear in the RNA-seq corpus. "atypical" is every strain outside the three clonal
#: North American/European lineages, including the South American and haplogroup 4-16 isolates.
STRAIN_LINEAGE: Mapping[str, str] = {
    # type I
    "GT1": "I", "RH": "I", "RH-88": "I", "RH-dTom": "I",
    # type II
    "ME49": "II", "PRU": "II", "PLK": "II", "ME49EW": "II",
    # type III
    "VEG": "III", "CTG": "III", "CEP": "III",
    # atypical: haplogroups 4-16, South American and other non-clonal isolates
    "ARI": "atypical", "CAST": "atypical", "COUG": "atypical", "FOU": "atypical",
    "GAB2-2007-GAL-DOM2": "atypical", "MAS": "atypical", "p89": "atypical",
    "RUB": "atypical", "TgCATBr5": "atypical", "TgCATBr9": "atypical",
    "TgCATBr44": "atypical", "TgCatPRC2": "atypical", "VAND": "atypical",
    "GUY-DOS": "atypical", "GUY-KOE": "atypical", "GUY-MAT": "atypical",
    "CASTELLS": "atypical", "WH3": "atypical", "WH6": "atypical", "TgHB1": "atypical",
}

#: strains the corpus names that this table deliberately does NOT place in a lineage, because the
#: haplogroup they belong to is not something these sources state (B41, B73, BOF, DEG, GPHT, RAY,
#: ROD, WTD3, M4, NTE). Their runs are left out of the expression label rather than guessed at.
UNPLACED_STRAINS = ("B41", "B73", "BOF", "DEG", "GPHT", "RAY", "ROD", "WTD3", "M4", "NTE")

#: the strain genomes ToxoDB sequenced, which is what presence/absence can be read from
SEQUENCED_STRAINS = ("GT1", "RH-88", "ME49", "VEG", "ARI", "CAST", "COUG", "FOU",
                     "GAB2-2007-GAL-DOM2", "MAS", "p89", "RUB", "TgCATBr9", "TgCatPRC2", "VAND")

#: how a strain is spelled in sample metadata -> the canonical strain name. Longest match wins, so
#: "TgCATBr44" is not read as "TgCATBr4", and knock-out/tagged derivatives keep their background
#: ("RHdeltaku80" is RH). Host strain names (C57BL/6, BALB/c, Lewis) match nothing here on purpose.
STRAIN_SPELLINGS: Mapping[str, str] = {
    "gt1": "GT1", "rh-88": "RH-88", "rh88": "RH-88", "rh": "RH", "rhdeltaku80": "RH",
    "rhku80": "RH", "rh-dtom": "RH-dTom", "rh-dtomato": "RH-dTom",
    "me49": "ME49", "me-49": "ME49", "me49ew": "ME49EW", "pru": "PRU", "prugniaud": "PRU",
    "pruku80": "PRU", "plk": "PLK",
    "veg": "VEG", "ctg": "CTG", "cep": "CEP",
    "ari": "ARI", "cast": "CAST", "castells": "CASTELLS", "coug": "COUG", "cougar": "COUG",
    "fou": "FOU", "gab2-2007-gal-dom2": "GAB2-2007-GAL-DOM2", "gab": "GAB2-2007-GAL-DOM2",
    "mas": "MAS", "p89": "p89", "rub": "RUB", "vand": "VAND",
    "tgcatbr5": "TgCATBr5", "tgcatbr9": "TgCATBr9", "tgcatbr44": "TgCATBr44",
    "tgcatprc2": "TgCatPRC2", "guy-dos": "GUY-DOS", "guy-koe": "GUY-KOE", "guy-mat": "GUY-MAT",
    "bof": "BOF", "b41": "B41", "b73": "B73", "deg": "DEG", "gpht": "GPHT", "ray": "RAY",
    "rod": "ROD", "wtd3": "WTD3", "m4": "M4", "nte": "NTE",
    "wh3": "WH3", "wh6": "WH6", "hb1": "TgHB1", "tghb1": "TgHB1",
}

#: a published virulence allele, one entry per locus, each with the PMID that reports it. These are
#: the loci where the ALLELE, not the expression level, is the known difference between lineages.
@dataclass(frozen=True)
class VirulenceAllele:
    """A locus where a published ALLELE (not its expression) separates lineages, with the PMID reporting it."""

    gene_id: str
    gene_name: str
    lineages: tuple
    pmid: str
    note: str


VIRULENCE_ALLELES: tuple = (
    VirulenceAllele(
        "TGME49_205250", "ROP18", ("I", "II"), "16845389",
        "The rhoptry kinase whose allele and expression level separate the acutely virulent type I "
        "strains from type III, which carries a promoter insertion and transcribes it poorly; "
        "type II carries an expressed, intermediate allele."),
    VirulenceAllele(
        "TGME49_308090", "ROP5", ("I", "III"), "21911384",
        "A polymorphic pseudokinase cluster that works with ROP18 against host IRGs. The type I "
        "and type III alleles confer virulence in mice; the type II alleles do not."),
    VirulenceAllele(
        "TGME49_262730", "ROP16", ("I", "III"), "17183265",
        "The injected kinase that phosphorylates host STAT3/STAT6. The type I and type III alleles "
        "are active on STAT6; the type II allele is not."),
    VirulenceAllele(
        "TGME49_275470", "GRA15", ("II",), "21203862",
        "The dense granule protein that activates host NF-kB. The type II allele does so; the "
        "type I and type III alleles are truncated or inactive."),
)

#: provenance of the measurements each label is built from
SOURCES = {
    "expression": [
        {"name": "ParaScape reprocessed Toxoplasma RNA-seq",
         "citation": "ParaScape uniform reprocessing of public Toxoplasma gondii RNA-seq runs "
                     "(salmon against the ToxoDB ME49 transcriptome), per-run log2 TPM",
         "pmid": None,
         "url": "https://www.ebi.ac.uk/ena"},
        {"name": "Melo et al. transcriptional panel of Toxoplasma strains",
         "citation": "Melo MB et al., Transcriptional analysis of murine macrophages infected with "
                     "different Toxoplasma strains identifies novel regulation of host signaling "
                     "pathways. PLoS Pathog 2013",
         "pmid": "24348253",
         "url": "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA114693"},
    ],
    "allele": [
        {"name": "ToxoDB strain genome protein sequences",
         "citation": "Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host "
                     "bioinformatics resource center in 2023. Nucleic Acids Res 2024",
         "pmid": "37953350",
         "url": "https://toxodb.org"},
    ],
    "presence": [
        {"name": "ToxoDB syntenic orthologs across the sequenced Toxoplasma strain genomes",
         "citation": "Alvarez-Jarreta J et al., VEuPathDB: the eukaryotic pathogen, vector and host "
                     "bioinformatics resource center in 2023. Nucleic Acids Res 2024",
         "pmid": "37953350",
         "url": "https://toxodb.org"},
    ],
}

_SPELLING_RE = re.compile(
    r"(?<![A-Za-z0-9])(" +
    "|".join(re.escape(k) for k in sorted(STRAIN_SPELLINGS, key=len, reverse=True)) +
    r")(?![A-Za-z0-9])", re.IGNORECASE)


def lineage_of(strain: str):
    """The lineage of a canonical strain name, or None when the strain is not one we place."""
    return STRAIN_LINEAGE.get(strain)


def strain_from_text(text: str):
    """The canonical Toxoplasma strain a sample's metadata names, or None.

    Several strains in one string (a study that lists its whole panel in every record) is not a
    strain call, so None comes back rather than the first match.
    """
    if not text:
        return None
    found = {STRAIN_SPELLINGS[m.group(1).lower()] for m in _SPELLING_RE.finditer(text)}
    # a derivative keeps its background: RH and RH-88 in one string is still RH
    if {"RH", "RH-88"} <= found:
        found.discard("RH-88")
    if len(found) != 1:
        return None
    return next(iter(found))


def lineage_from_text(text: str):
    """The lineage a sample's metadata names, by strain or by an explicit "type II" phrase."""
    strain = strain_from_text(text)
    if strain is not None:
        lin = lineage_of(strain)
        if lin is not None:
            return lin
    m = re.findall(r"type\s+(I{1,3})(?![A-Za-z0-9])", text or "", re.IGNORECASE)
    if len({x.upper() for x in m}) == 1:
        return m[0].upper()
    return None


# ------------------------------------------------------------------ run metadata

def load_run_lineages(qc_path: str, plan_path: str, registry_dir: str,
                      biosample_path: str) -> pd.DataFrame:
    """One row per reprocessed RNA-seq run with the strain and lineage its metadata names.

    The strain is nowhere in one field: it is in the GEO sample characteristics, in the BioSample
    attributes, or only in the sample title. All three are read and joined into one string per run,
    and `strain_from_text` is asked once. A run whose metadata names no strain, names several, or
    names a strain `STRAIN_LINEAGE` does not place, comes back with lineage None and is left out of
    the label rather than guessed at.
    """
    qc = pd.read_parquet(qc_path)
    plan = pd.read_json(plan_path, lines=True)
    # a run can be planned more than once (a revision, or two references); the metadata is the same
    plan = plan.drop_duplicates(subset=["run_accession"], keep="last").set_index("run_accession")
    links = pd.read_parquet(os.path.join(registry_dir, "run_links.parquet"))
    ann = pd.read_parquet(os.path.join(registry_dir, "annotations.parquet"))
    bios = pd.read_parquet(biosample_path)

    geo_text = (ann.assign(f=ann["tag"].astype(str) + "=" + ann["value"].astype(str))
                .groupby("geo_sample")["f"].apply(" | ".join))
    bios_text = (bios.assign(f=bios["tag"].astype(str) + "=" + bios["value"].astype(str))
                 .groupby("biosample")["f"].apply(" | ".join))
    run_to_geo = dict(zip(links["run_accession"], links["geo_sample"]))

    rows = []
    for key, rec in qc.iterrows():
        run = rec["run"]
        meta = plan.loc[run] if run in plan.index else None
        geo = run_to_geo.get(run) or (meta.get("sample_alias") if meta is not None else None)
        bio = meta.get("sample_accession") if meta is not None else None
        title = meta.get("sample_title") if meta is not None else None
        text = " | ".join(str(x) for x in (
            geo_text.get(geo, ""), bios_text.get(bio, ""), f"title={title or ''}") if x)
        strain = strain_from_text(text)
        rows.append({"run": key, "run_accession": run, "study": rec["study"],
                     "condition": rec.get("condition"), "pass": bool(rec["pass"]),
                     "strain": strain,
                     "lineage": lineage_of(strain) if strain else None,
                     "metadata": text})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ (a) strain-biased expression

def expression_bias(expr: pd.DataFrame, runs: pd.DataFrame, margin: float = 1.0,
                    min_runs: int = 2, min_lineages: int = 2) -> pd.DataFrame:
    """Which lineage transcribes each gene highest, compared within studies.

    `expr` is genes (index) x runs (columns) of log2 TPM. `runs` has one row per usable run with
    columns ``run`` (matching a column of `expr`), ``study`` and ``lineage``.

    Within each study that profiled at least `min_lineages` lineages, the per-lineage mean is taken
    and the top lineage wins the study when it beats the runner-up mean by `margin` log2 units with
    at least `min_runs` of its own runs at or above that runner-up mean plus the margin. A gene
    keeps a lineage only when the studies that call it agree; studies that disagree, and genes no
    study calls, come out as ``no bias``.
    """
    need = {"run", "study", "lineage"}
    if not need <= set(runs.columns):
        raise ValueError(f"runs needs columns {sorted(need)}")
    runs = runs[runs["run"].isin(expr.columns) & runs["lineage"].isin(LINEAGES)]
    genes = expr.index
    votes: dict = {}
    per_study = []
    for study, block in runs.groupby("study", sort=True):
        counts = block["lineage"].value_counts()
        if len(counts) < min_lineages:
            continue
        values = {lin: expr.loc[:, list(grp["run"])].to_numpy(dtype=float)
                  for lin, grp in block.groupby("lineage", sort=True)}
        means = pd.DataFrame({lin: v.mean(axis=1) for lin, v in values.items()}, index=genes)
        order = np.argsort(-means.to_numpy(), axis=1)
        cols = np.array(means.columns)
        top, second = cols[order[:, 0]], cols[order[:, 1]]
        sorted_means = np.take_along_axis(means.to_numpy(), order, axis=1)
        gap = sorted_means[:, 0] - sorted_means[:, 1]
        support = np.zeros(len(genes), dtype=int)
        for lin, v in values.items():
            hit = (top == lin)
            if not hit.any():
                continue
            cut = (sorted_means[:, 1] + margin)[hit][:, None]
            support[hit] = (v[hit] >= cut).sum(axis=1)
        called = (gap >= margin) & (support >= min_runs)
        per_study.append(pd.DataFrame({
            "gene_id": genes, "study": study, "lineage": np.where(called, top, None),
            "gap_log2": gap, "support_runs": support, "runner_up": second,
            "n_lineages": len(counts), "n_runs": len(block),
        }))
        for gene, lin in zip(genes[called], top[called]):
            votes.setdefault(gene, set()).add(lin)
    out = []
    for gene in genes:
        got = votes.get(gene, set())
        if len(got) == 1:
            out.append((gene, next(iter(got)), "one lineage"))
        elif len(got) > 1:
            out.append((gene, "no bias", "studies disagree"))
        else:
            out.append((gene, "no bias", "no study resolves it"))
    table = pd.DataFrame(out, columns=["gene_id", "value", "reason"])
    table.attrs["per_study"] = (pd.concat(per_study, ignore_index=True)
                               if per_study else pd.DataFrame())
    return table


def expression_bias_pooled(expr: pd.DataFrame, runs: pd.DataFrame, margin: float = 1.0,
                           min_runs: int = 2) -> pd.DataFrame:
    """The fallback: per-lineage medians across studies with the study effect removed first.

    Each run is centred on its own study's mean for that gene, so a study that happens to hold one
    lineage cannot move that lineage on its own level. Used only for genes no within-study
    comparison reaches, and reported separately so the two are never mistaken for each other.
    """
    runs = runs[runs["run"].isin(expr.columns) & runs["lineage"].isin(LINEAGES)]
    mat = expr.loc[:, list(runs["run"])].to_numpy(dtype=float)
    study = runs["study"].to_numpy()
    centred = np.empty_like(mat)
    for s in np.unique(study):
        sel = study == s
        centred[:, sel] = mat[:, sel] - mat[:, sel].mean(axis=1, keepdims=True)
    lineage = runs["lineage"].to_numpy()
    med = {}
    counts = {}
    for lin in LINEAGES:
        sel = lineage == lin
        if sel.sum() == 0:
            continue
        med[lin] = np.median(centred[:, sel], axis=1)
        counts[lin] = int(sel.sum())
    means = pd.DataFrame(med, index=expr.index)
    order = np.argsort(-means.to_numpy(), axis=1)
    cols = np.array(means.columns)
    sorted_means = np.take_along_axis(means.to_numpy(), order, axis=1)
    gap = sorted_means[:, 0] - sorted_means[:, 1]
    top = cols[order[:, 0]]
    enough = np.array([counts.get(t, 0) >= min_runs for t in top])
    value = np.where((gap >= margin) & enough, top, "no bias")
    return pd.DataFrame({"gene_id": expr.index, "value": value, "gap_log2": gap,
                         "runner_up": cols[order[:, 1]]})


# ------------------------------------------------------------------ (b) divergent/virulent allele

def divergence_labels(divergence: pd.DataFrame, top_fraction: float = 0.05) -> pd.DataFrame:
    """Which lineages carry a divergent allele, one row per gene and lineage that does.

    `divergence` has one row per gene and strain with ``aa_diff_per_kaa``: amino-acid differences
    per 1000 aligned residues between that strain's syntenic protein and the ME49 protein. Strains
    are pooled into their lineage by taking the gene's maximum, so one divergent genome in a
    lineage is enough, and the threshold is the `top_fraction` upper quantile of that lineage's own
    genes -- a per-lineage cut, because the atypical genomes are further from ME49 overall.
    """
    d = divergence.dropna(subset=["aa_diff_per_kaa"]).copy()
    d["lineage"] = d["strain"].map(STRAIN_LINEAGE)
    d = d[d["lineage"].isin([l for l in LINEAGES if l != "II"])]
    per = (d.groupby(["gene_id", "lineage"])["aa_diff_per_kaa"].max().reset_index())
    rows = []
    thresholds = {}
    for lin, block in per.groupby("lineage"):
        cut = float(np.quantile(block["aa_diff_per_kaa"], 1.0 - top_fraction))
        thresholds[lin] = cut
        hit = block[block["aa_diff_per_kaa"] >= cut]
        for rec in hit.itertuples(index=False):
            rows.append({"gene_id": rec.gene_id, "lineage": lin, "value": f"divergent in {lin}",
                         "aa_diff_per_kaa": float(rec.aa_diff_per_kaa), "evidence": "divergence"})
    for allele in VIRULENCE_ALLELES:
        for lin in allele.lineages:
            rows.append({"gene_id": allele.gene_id, "lineage": lin,
                         "value": f"published virulence allele in {lin}",
                         "aa_diff_per_kaa": None, "evidence": "published allele",
                         "pmid": allele.pmid, "gene_name": allele.gene_name})
    out = pd.DataFrame(rows)
    out.attrs["thresholds"] = thresholds
    return out


def allele_summary(labels: pd.DataFrame, genes: Iterable[str]) -> pd.DataFrame:
    """One categorical value per gene from the long allele table, for a single colour-by."""
    by_gene = {}
    for rec in labels.itertuples(index=False):
        by_gene.setdefault(rec.gene_id, {"div": set(), "vir": set()})
        key = "vir" if rec.evidence == "published allele" else "div"
        by_gene[rec.gene_id][key].add(rec.lineage)
    rows = []
    for gene in genes:
        got = by_gene.get(gene)
        if not got:
            rows.append((gene, "no divergent lineage"))
            continue
        if got["vir"]:
            rows.append((gene, "published virulence allele (" +
                         ", ".join(sorted(got["vir"])) + ")"))
        elif len(got["div"]) == 3:
            rows.append((gene, "divergent in every lineage"))
        else:
            rows.append((gene, "divergent in " + ", ".join(sorted(got["div"]))))
    return pd.DataFrame(rows, columns=["gene_id", "value"])


# ------------------------------------------------------------------ (c) presence / absence

def presence_labels(synteny: pd.DataFrame, genes: Iterable[str],
                    strains: Sequence[str] = SEQUENCED_STRAINS,
                    assessed: Iterable[str] | None = None) -> pd.DataFrame:
    """Whether each gene has a syntenic counterpart in each lineage's sequenced genomes.

    `synteny` has one row per ME49 gene and strain it was found syntenic in. A lineage counts the
    gene present when at least one of its sequenced genomes carries it, and the ME49 gene itself is
    present in type II by construction -- that is stated rather than measured.

    `assessed` is the set of genes the ortholog pipeline placed in an ortholog group at all. A gene
    outside it has no row to be absent from, so it is marked not assessed instead of absent: "no
    ortholog was ever computed" and "the other genomes do not have it" are different statements.
    """
    assessed = None if assessed is None else set(assessed)
    have = {(g, s) for g, s in zip(synteny["gene_id"], synteny["strain"])}
    by_lineage: dict = {}
    for strain in strains:
        lin = STRAIN_LINEAGE.get(strain)
        if lin:
            by_lineage.setdefault(lin, []).append(strain)
    rows = []
    for gene in genes:
        known = assessed is None or gene in assessed
        for lin in LINEAGES:
            members = by_lineage.get(lin, [])
            if lin == "II":
                present, n = True, len(members)
            else:
                hits = [s for s in members if (gene, s) in have]
                present, n = bool(hits), len(hits)
            rows.append({"gene_id": gene, "lineage": lin, "present": present,
                         "assessed": known, "n_strains_with_gene": n,
                         "n_strains_sequenced": len(members)})
    return pd.DataFrame(rows)


def presence_summary(presence: pd.DataFrame) -> pd.DataFrame:
    """One phrase per gene: present in all, which lineages it is missing from, or not assessed."""
    rows = []
    for gene, block in presence.groupby("gene_id", sort=False):
        if "assessed" in block.columns and not bool(block["assessed"].all()):
            rows.append((gene, "not assessed"))
            continue
        missing = sorted(block.loc[~block["present"], "lineage"],
                         key=lambda x: LINEAGES.index(x))
        if not missing:
            rows.append((gene, "present in all"))
        elif len(missing) == len(LINEAGES) - 1:
            rows.append((gene, "ME49 only"))
        else:
            rows.append((gene, "absent in " + ", ".join(missing)))
    return pd.DataFrame(rows, columns=["gene_id", "value"])


# ------------------------------------------------------------------ sidecars

def _jsonable(value, where: str = ""):
    """numpy and pandas scalars and containers as plain JSON, so a sidecar never half-writes."""
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, pd.Series):
        return {str(k): _jsonable(v, where) for k, v in value.items()}
    if isinstance(value, Mapping):
        return {str(k): _jsonable(v, f"{where}.{k}") for k, v in value.items()}
    if isinstance(value, (list, tuple, set, np.ndarray)):
        return [_jsonable(v, where) for v in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError(f"{type(value).__name__} at {where or '<root>'} cannot go in a sidecar")


def sidecar(name: str, kind: str, method: str, thresholds: Mapping, counts: Mapping) -> dict:
    """The JSON that travels with a label file: what it is, where it came from, what it counted."""
    return {
        "name": name,
        "evidence": "observed",
        "sources": SOURCES[kind],
        "method": method,
        "thresholds": _jsonable(thresholds, "thresholds"),
        "counts": _jsonable(counts, "counts"),
        "built": _dt.date.today().isoformat(),
    }


def write_label(out_dir: str, stem: str, table: pd.DataFrame, meta: dict) -> str:
    """Write a label table as `<stem>.parquet` and its metadata as `<stem>.json` in `out_dir`; returns the parquet path."""
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"{stem}.parquet")
    # `attrs` travels into the parquet metadata as JSON, and the working tables carry whole frames
    # there (the per-study detail), so the label file is written without them.
    plain = table.copy()
    plain.attrs = {}
    plain.to_parquet(path, index=False)
    with open(os.path.join(out_dir, f"{stem}.json"), "w") as fh:
        json.dump(meta, fh, indent=1, sort_keys=True)
        fh.write("\n")
    return path
