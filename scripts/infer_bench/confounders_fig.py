"""Supplementary figure: the major confounding variables of the RNA-seq compendium, and how much of the
per-gene variance each normalisation removes (Einar, 2026-12-01).

Every run of the RNA-seq snapshot is annotated with the technical and biological variables that differ
between studies, read from the run metadata (ENA run report, BioSample attributes, GEO series matrix text,
the salmon run reports); a value that cannot be read is left unknown, never guessed. Each variable is
then scored, per gene, as the share of the gene variance across conditions it explains (adjusted R^2),
in each representation ParaScape can use:

  as measured          condition means of log2(TPM + 1) (`expression_views` QC and gene filter);
  centred within study each gene z-scored within its study;
  relative to control  log2 fold change against the curated study control
                       (parascape/data/contrast_reference_decisions.tsv);
  centred + control    the two together (each gene scaled to unit variance in each, then joined);
  housekeeping genes   every run rescaled by its mean log expression over the 100 genes whose expression
                       varies least between studies (lowest coefficient of variation of study means).

Single-cell (Xue et al. 2020, eLife 9:e54129, GEO GSE145800; per-cell phase as published): the share of
gene variance explained by the published cell-cycle phase, depth, mapping rate, plate and day, as
measured and after regressing out per-cell phase scores computed from the published phase genes.

Known biology: each bulk representation clustered alone with the ParaScape clustering (cluster_all),
and coarse sets (ribosome, proteasome, organelles) kept together over the size-matched null, as in
cluster_all_normalisation.py; shuffled genes as the reference.

Stages (resumable, each writes DATA/<stage>.DONE): annotate, variance, singlecell, biology, figure.

    PARASCAPE_CACHE=.../data-0.0.13.1-hostslots python scripts/infer_bench/confounders_fig.py --out DIR \
        [--stages annotate,variance] [--pilot]
"""
from __future__ import annotations

import argparse
import glob
import gzip
import json
import os
import re
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

OMICS = "/nas_mnt/carruthers/Einar/parascape_omics"
SNAP = f"{OMICS}/app_snapshots/current"
RUNS = f"{OMICS}/rnaseq"
SERIES = f"{OMICS}/geo_series_matrices/files"
SC = f"{OMICS}/prepared_anndata_layers"
NODES15 = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
DECISIONS = os.path.join(ROOT, "parascape", "data", "contrast_reference_decisions.tsv")
STAGES = ("annotate", "variance", "singlecell", "biology", "figure")
N_HOUSEKEEPING = 100
#: Published qPCR reference genes of Toxoplasma, checked against the data-driven choice (CV rank only).
QPCR_REFERENCE = {"TGME49_209030": "actin (ACT1)", "TGME49_289690": "GAPDH1",
                  "TGME49_266960": "beta-tubulin", "TGME49_316400": "alpha1-tubulin"}
ENA_FIELDS = ("run_accession,library_selection,library_source,library_strategy,library_layout,base_count,"
              "read_count,nominal_length,library_construction_protocol,study_title,experiment_title,"
              "instrument_model,first_public")

# Display names (figure) and the kind of each confounder: categorical or numeric.
CONFOUNDERS = [
    ("study", "Study", "cat"),
    ("strain_type", "Parasite strain type", "cat"),
    ("life_stage", "Life stage", "cat"),
    ("host_cell", "Host cell type", "cat"),
    ("host_species", "Host species", "cat"),
    ("library_prep", "Library prep", "cat"),
    ("stranded", "Strandedness", "cat"),
    ("platform", "Sequencer", "cat"),
    ("read_length", "Read length", "cat"),
    ("layout", "Single / paired end", "cat"),
    ("log_depth", "Sequencing depth", "num"),
    ("mapping_rate", "Mapping rate", "num"),
    ("parasite_share", "Parasite read share", "num"),
    ("log_hours", "Infection time", "num"),
]
REPS = [("measured", "As measured"), ("centred", "Centred within study"), ("control", "Relative to control"),
        ("both", "Centred + control"), ("housekeeping", "Housekeeping genes")]


# =========================================================================================== annotation
def ena_reports(out_dir: str, studies) -> pd.DataFrame:
    """ENA read-run report of every study (cached in out_dir/ena/<accession>.tsv)."""
    os.makedirs(out_dir, exist_ok=True)
    frames = []
    for acc in sorted(set(studies)):
        p = os.path.join(out_dir, f"{acc}.tsv")
        if not os.path.exists(p) or os.path.getsize(p) < 50:
            url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run"
                   f"&fields={ENA_FIELDS}&format=tsv")
            subprocess.run(["curl", "-s", "--max-time", "120", url, "-o", p], check=False)
        try:
            frames.append(pd.read_csv(p, sep="\t", dtype=str))
        except (OSError, ValueError):
            pass
    return pd.concat(frames, ignore_index=True).drop_duplicates("run_accession").set_index("run_accession")


def series_text() -> dict:
    """{GSM: text} of title, source, characteristics, extract protocol and series title from every GEO
    series matrix on the NAS."""
    out = {}
    for path in glob.glob(os.path.join(SERIES, "*", "*_series_matrix.txt.gz")):
        rows = {}
        series = ""
        try:
            with gzip.open(path, "rt", errors="replace") as fh:
                for line in fh:
                    if line.startswith("!series_matrix_table_begin"):
                        break
                    key, _, rest = line.rstrip("\n").partition("\t")
                    vals = [v.strip('"') for v in rest.split("\t")]
                    if key in ("!Series_title",):
                        series += " " + " ".join(vals)
                    if key in ("!Sample_geo_accession", "!Sample_title", "!Sample_source_name_ch1",
                               "!Sample_characteristics_ch1", "!Sample_extract_protocol_ch1",
                               "!Sample_description", "!Sample_organism_ch1"):
                        rows.setdefault(key, []).append(vals)
        except (OSError, EOFError):
            continue
        gsm = rows.get("!Sample_geo_accession", [[]])[0]
        for i, g in enumerate(gsm):
            txt = {k: " | ".join(v[i] for v in vv if i < len(v)) for k, vv in rows.items() if k != "!Sample_geo_accession"}
            txt["series"] = series
            out[g] = txt
    return out


def salmon_report(study: str, run: str, reference: str) -> dict:
    """Mapping rate (all reads, parasite + host transcripts), strand bias and fragment length of a run."""
    for sub in ("requant", ""):
        d = os.path.join(RUNS, study, run, sub, f"salmon_{reference}")
        try:
            meta = json.load(open(os.path.join(d, "aux_info", "meta_info.json")))
        except (OSError, ValueError):
            continue
        try:
            lib = json.load(open(os.path.join(d, "lib_format_counts.json")))
        except (OSError, ValueError):
            lib = {}
        return {"mapping_rate": meta.get("percent_mapped"), "strand_bias": lib.get("strand_mapping_bias"),
                "frag_length": meta.get("frag_length_mean"), "salmon_processed": meta.get("num_processed")}
    return {}


T1 = r"\b(rh|gt-?1|type[\s-]*i)\b|rh[\s_-]*(delta|Δ|ku80|hxg|tati|ku)|\brh(?=[A-Z_Δ])|tati"
T2 = r"\b(me-?49|pru|prugniaud|plk|76k|type[\s-]*ii)\b|me49|prugniaud|pru(?=[Δ_ ])"
T3 = r"\b(veg|cep|ctg|type[\s-]*iii|ned)\b"
ATYP = r"\b(coug|guy-?\w+|mas|fou|cast(ells)?|tgcatbr\d+|p89|bof|rub|vand|b41|gab\d|tgca\w+|type[\s-]*(x|12|vi|iv))\b"


def strain_type(text: str):
    t = text.lower()
    hits = [k for k, rx in (("type I", T1), ("type II", T2), ("type III", T3), ("atypical", ATYP))
            if re.search(rx, t, flags=re.I)]
    # "type II" matches the type I pattern's "type i" only through \b, which re treats correctly; a text
    # naming two types (a cross, a comparison) is left unknown.
    return hits[0] if len(hits) == 1 else None


def life_stage(text: str):
    t = text.lower()
    if re.search(r"merozoite|enteroepithelial|feline intestin|cat intestin|\bees\b", t):
        return "merozoite"
    if re.search(r"sporozoite|oocyst", t):
        return "sporozoite / oocyst"
    if re.search(r"bradyzoite|\bbrady\b|tissue cyst|\bcysts?\b|alkaline|ph ?8|ph8|co2[- ]?(starv|depriv)|"
                 r"stage conver|bradyzoite differentiat|differentiation medium|chronic(ally)? infect|chronic stage", t):
        return "bradyzoite"
    if re.search(r"tachyzoite|\btachy\b|acute", t):
        return "tachyzoite"
    return None


HOST_CELL = [
    ("fibroblast", r"\bhff|foreskin|fibroblast|\bbj\b|\bhfk|nih ?3t3|\bmef\b|\bmefs\b|hs27|\bhdf"),
    ("macrophage / monocyte", r"macrophage|bmdm|raw ?264|thp-?1|monocyte|\bu937|\bj774|microglia(?!l)"),
    ("dendritic cell", r"dendritic|\bbmdc|\bdcs?\b"),
    ("neural", r"neuron|astrocyte|brain cell|neural|\bglia|\bpc12|sh-?sy5y|cortical|hippocamp"),
    ("epithelial", r"epitheli|hela|hek ?293|\bhek\b|caco|\bvero\b|\bmdbk|\bmdck|intestin|organoid|keratinocyte|"
                   r"retinal pigment|arpe|hepat|huh|hepg2|\bu2os"),
    ("endothelial", r"endotheli|huvec|hbmec"),
    ("muscle", r"myotube|c2c12|muscle|myoblast|skeletal"),
    ("lymphocyte", r"t cell|b cell|lymphocyte|splenocyte|pbmc|nk cell|jurkat"),
    ("trophoblast / placenta", r"trophoblast|placent|bewo|jeg-?3|htr-?8"),
    ("tissue (in vivo)", r"\bbrain\b|\bliver\b|spleen|\blung|\bin vivo|mouse model|peritoneal|intestin|\bmuscle tissue|"
                         r"piglet|\beye\b|retina|\bblood\b|placenta tissue|cortex|tissue cyst|infected (mice|mouse|rats?|cats?|pigs?)"),
    ("no host (extracellular)", r"extracellular|egressed|purified parasite|free parasites|axenic"),
]

HOST_SPECIES = [("human", r"homo sapiens|\bhuman\b|\bhff\b|foreskin|hela|hek|thp-?1|caco|huvec|u937|\bbj\b|arpe|hepg2|"
                          r"huh|bewo|jeg|htr-?8|\bu2os|sh-?sy5y|jurkat|pbmc|hbmec|hs27"),
                ("mouse", r"mus musculus|\bmouse\b|\bmice\b|murine|bmdm|raw ?264|j774|c2c12|nih ?3t3|\bmef|bmdc|balb|c57"),
                ("cow", r"bos taurus|bovine|\bcow\b|calf|\bmdbk"),
                ("pig", r"sus scrofa|porcine|\bpig\b|piglet"),
                ("rat", r"rattus|\brat\b"),
                ("hamster", r"mesocricetus|hamster"),
                ("monkey", r"vero|chlorocebus|macaca|monkey"),
                ("cat", r"felis|\bcat\b|feline"),
                ("dog", r"canis|\bdog\b|canine|mdck"),
                ("chicken", r"gallus|chicken")]


def host_cell(text: str):
    t = text.lower()
    for name, rx in HOST_CELL:
        if re.search(rx, t):
            return name
    return None


def host_species(text: str):
    t = text.lower()
    hits = [name for name, rx in HOST_SPECIES if re.search(rx, t)]
    return hits[0] if len(hits) == 1 else None


def library_prep(protocol: str, selection: str):
    t = (protocol or "").lower()
    poly = re.search(r"poly ?\(?a\)?|polya|oligo ?\(?d ?t|oligo-dt|mrna (library|isolation|enrich|purif|selection|seq)|"
                     r"truseq (stranded )?mrna|truseq rna|nebnext poly|dynabeads mrna|smart-?seq|mrna-seq|"
                     r"illumina mrna|quantseq|sense mrna|ultra ii directional rna.*poly", t)
    ribo = re.search(r"ribo-?zero|ribozero|rrna[- ]?(depl|remov|reduc)|ribosomal rna (depl|remov)|riboerase|"
                     r"ribominus|ribo-?off|total rna (library|seq)|truseq stranded total|depletion of rrna|"
                     r"rrna was removed|rnase h", t)
    sel = (selection or "").lower()
    if poly and not ribo:
        return "poly(A) selected"
    if ribo and not poly:
        return "rRNA depleted"
    if "polya" in sel or "oligo-dt" in sel:
        return "poly(A) selected"
    if "inverse rrna" in sel:
        return "rRNA depleted"
    return None


def platform(model: str):
    m = (model or "").lower()
    for name, rx in (("NovaSeq", "novaseq"), ("NextSeq", "nextseq"), ("HiSeq 3000/4000/X", r"hiseq (3000|4000|x)"),
                     ("HiSeq 2000/2500", r"hiseq (1000|1500|2000|2500)"), ("MiSeq", "miseq"),
                     ("Genome Analyzer", "genome analyzer"), ("BGI / MGI", "bgiseq|mgiseq|dnbseq"),
                     ("Nanopore", "minion|gridion|promethion"), ("other", ".")):
        if re.search(rx, m):
            return name
    return None


def hours(text: str):
    """Infection or culture time in hours from free text; several different times -> unknown."""
    t = text.lower()
    found = set()
    for m in re.finditer(r"(\d+(?:\.\d+)?)\s*(?:-|_)?\s*(h|hr|hrs|hour|hours|hpi|hpe|hpt)\b", t):
        found.add(float(m.group(1)))
    for m in re.finditer(r"(\d+(?:\.\d+)?)\s*(?:-|_)?\s*(d|day|days|dpi)\b", t):
        found.add(24 * float(m.group(1)))
    for m in re.finditer(r"\bday\s*(\d+(?:\.\d+)?)\b", t):
        found.add(24 * float(m.group(1)))
    for m in re.finditer(r"(\d+(?:\.\d+)?)\s*(min|minutes)\b", t):
        found.add(float(m.group(1)) / 60)
    return found.pop() if len(found) == 1 else None


def annotate(out: str, log) -> pd.DataFrame:
    design = pd.read_csv(os.path.join(SNAP, "sample_design.tsv"), sep="\t", dtype=str)
    snap = json.load(open(os.path.join(SNAP, "snapshot.json")))
    ref_of = snap.get("study_host_reference", {})
    ena = ena_reports(os.path.join(out, "data", "ena"), design["study_accession"])
    log(f"ENA reports: {len(ena)} runs")
    geo = series_text()
    log(f"GEO series matrix text: {len(geo)} samples")
    rows = []
    for _, r in design.iterrows():
        e = ena.loc[r.run_accession] if r.run_accession in ena.index else pd.Series(dtype=object)
        try:
            attrs = json.loads(r.attributes_json) if isinstance(r.attributes_json, str) else {}
        except ValueError:
            attrs = {}
        g = geo.get(str(r.sample_alias), {})
        skip = ("ENA-", "INSDC", "NCBI submission", "BioSampleModel", "collection", "geo_loc", "lat_lon",
                "replicate", "Replicate", "biomaterial", "collected_by", "collector", "env_")
        attr_txt = " | ".join(str(v) for k, v in attrs.items() if not k.startswith(skip))
        run_txt = " | ".join(str(x) for x in (r.sample_title, r.condition_group, attr_txt, r.scientific_name,
                                               e.get("experiment_title", ""), g.get("!Sample_title", ""),
                                               g.get("!Sample_source_name_ch1", ""),
                                               g.get("!Sample_characteristics_ch1", "")) if isinstance(x, str))
        study_txt = " | ".join(str(x) for x in (e.get("study_title", ""), g.get("series", "")) if isinstance(x, str))
        protocol = " ".join(str(x) for x in (e.get("library_construction_protocol", ""),
                                             g.get("!Sample_extract_protocol_ch1", "")) if isinstance(x, str))
        rec = {"run": r.run_accession, "study": r.study, "sample_title": r.sample_title}
        # each variable from the run text first, then the study text; its source is recorded
        for key, fn in (("strain_type", strain_type), ("life_stage", life_stage), ("host_cell", host_cell),
                        ("host_species", host_species)):
            v, src = fn(run_txt), "run metadata"
            if v is None and key != "host_species":
                v, src = fn(study_txt), "study title"
            if v is None and key == "host_species":
                hc = host_cell(run_txt)
                v, src = (host_species(study_txt), "study title") if hc != "no host (extracellular)" else (None, "")
            rec[key], rec[key + "_source"] = v, (src if v is not None else "")
        rec["library_prep"] = library_prep(protocol, e.get("library_selection", ""))
        rec["library_prep_source"] = "library protocol (ENA/GEO)" if rec["library_prep"] else ""
        rec["platform"] = platform(r.instrument_model)
        rec["layout"] = {"PAIRED": "paired", "SINGLE": "single"}.get(str(r.library_layout))
        reads = pd.to_numeric(e.get("read_count", r.read_count), errors="coerce")
        bases = pd.to_numeric(e.get("base_count"), errors="coerce")
        rl = bases / reads / (2 if rec["layout"] == "paired" else 1) if reads and reads > 0 else np.nan
        rec["read_length_bp"] = rl
        rec["read_length"] = (None if not np.isfinite(rl) else "<= 50 bp" if rl <= 55 else "51-100 bp" if rl <= 105
                              else "101-150 bp" if rl <= 155 else "> 150 bp")
        rec["read_count"] = pd.to_numeric(r.read_count, errors="coerce")
        rec["log_depth"] = np.log10(rec["read_count"]) if rec["read_count"] and rec["read_count"] > 0 else np.nan
        h = hours(" | ".join(str(x) for x in (r.sample_title, r.condition_group, attr_txt,
                                              g.get("!Sample_characteristics_ch1", "")) if isinstance(x, str)))
        rec["hours"] = h
        rec["log_hours"] = np.log2(h + 1) if h is not None else np.nan
        rec.update(salmon_report(r.study, r.run_accession, ref_of.get(r.study, "ME49_host")))
        sb = rec.get("strand_bias")
        rec["stranded"] = (None if sb is None else "stranded" if (sb < 0.2 or sb > 0.8) else "unstranded")
        rows.append(rec)
    A = pd.DataFrame(rows).set_index("run")
    # Parasites grown in a cultured cell line with no stage-conversion cue anywhere in the study are
    # tachyzoites; neurons and muscle cells are excluded (parasites convert there spontaneously).
    culture = ("fibroblast", "epithelial", "macrophage / monocyte", "dendritic cell", "endothelial", "lymphocyte",
               "trophoblast / placenta", "no host (extracellular)")
    other = A.groupby("study")["life_stage"].agg(lambda s: s.dropna().isin(["bradyzoite", "merozoite",
                                                                            "sporozoite / oocyst"]).any())
    infer = A["life_stage"].isna() & A["host_cell"].isin(culture) & ~A["study"].map(other).astype(bool)
    A.loc[infer, "life_stage"] = "tachyzoite"
    A.loc[infer, "life_stage_source"] = "in vitro culture, no stage-conversion cue"
    return A


# =========================================================================================== variance
def adj_r2(A: np.ndarray, x, kind: str) -> np.ndarray:
    """Per row of A (genes x columns), adjusted R^2 of the columns on x (categorical or numeric), over the
    columns where x is known. Missing values of A are filled with the row mean."""
    x = pd.Series(x)
    known = x.notna().to_numpy().copy()
    if kind == "cat":
        counts = x[known].value_counts()
        keep_levels = counts[counts >= 2].index
        known &= x.isin(keep_levels).to_numpy()
    if known.sum() < 4:
        return np.full(A.shape[0], np.nan)
    X = A[:, known].astype(float)
    mu = np.nanmean(X, axis=1, keepdims=True)
    X = np.where(np.isnan(X), mu, X)
    n = X.shape[1]
    tot = ((X - mu) ** 2).sum(axis=1)
    if kind == "cat":
        codes, levels = pd.factorize(x[known])
        k = len(levels) - 1
        if k < 1:
            return np.full(A.shape[0], np.nan)
        between = np.zeros(len(X))
        for j in range(len(levels)):
            m = codes == j
            between += m.sum() * (X[:, m].mean(axis=1) - mu[:, 0]) ** 2
        r2 = between / np.where(tot > 0, tot, np.nan)
    else:
        v = x[known].to_numpy(float)
        if np.nanstd(v) == 0:
            return np.full(A.shape[0], np.nan)
        v = (v - v.mean()) / v.std()
        k = 1
        r = ((X - mu) @ v) / np.sqrt(np.where(tot > 0, tot, np.nan) * n)
        r2 = r ** 2
    if n - k - 1 <= 0:
        return np.full(A.shape[0], np.nan)
    return np.clip(1 - (1 - r2) * (n - 1) / (n - k - 1), 0, 1)


def condition_annotation(ann: pd.DataFrame, R: pd.DataFrame, cond: pd.DataFrame) -> pd.DataFrame:
    """Run annotation collapsed to the conditions: the categorical value shared by the runs (unknown when
    they disagree), the mean of a numeric one."""
    runs = R[R["pass"]].copy()
    runs = runs.join(ann.drop(columns=["study", "read_count"], errors="ignore"), on="run")
    runs["parasite_share"] = runs["parasite_rate"]
    runs["cond_col"] = runs["study"] + "|" + runs["condition"]
    out = {}
    for key, _name, kind in CONFOUNDERS:
        if key == "study":
            out[key] = cond["study"]
            continue
        g = runs.groupby("cond_col")[key]
        if kind == "cat":
            out[key] = g.agg(lambda s: s.dropna().iloc[0] if s.dropna().nunique() == 1 and s.notna().all() else None)
        else:
            out[key] = g.mean()
    return pd.DataFrame(out).reindex(cond.index)


def housekeeping_genes(M: pd.DataFrame, R: pd.DataFrame, n=N_HOUSEKEEPING) -> pd.DataFrame:
    """Coefficient of variation of each gene study mean TPM across studies (genes at >= 10 TPM in every
    study); the n lowest are the housekeeping set."""
    runs = R.index[R["pass"]]
    T = 2 ** M[runs].astype(float) - 1
    S = T.T.groupby(R.loc[runs, "study"].to_numpy()).mean().T
    ok = (S >= 10).all(axis=1)
    cv = (S.std(axis=1) / S.mean(axis=1)).where(ok)
    out = pd.DataFrame({"cv": cv, "min_study_tpm": S.min(axis=1), "studies": S.shape[1]})
    out["rank"] = out["cv"].rank()
    out["housekeeping"] = out["rank"] <= n
    return out.sort_values("rank")


def stage_variance(out, log, pilot=False, ann_path=None):
    from parascape import expression_views as EV
    ann = pd.read_csv(ann_path or os.path.join(out, "data", "runs_annotated.csv"), index_col=0)
    M, R = EV.load_runs(SNAP, log=log)
    if pilot:
        keep = R["study"].isin(sorted(R["study"].unique())[:25])
        M, R = M.loc[:, keep.to_numpy()], R[keep]
    R = EV.qc(M, R)
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond)
    genes = gf.index[gf["keep"]]
    ctl = EV.control_columns(cond, EV._read(DECISIONS), EV._read(os.path.join(SNAP, "sample_design.tsv")))
    reps = EV.representations(M, R, C, cond, genes, ctl)
    hk = housekeeping_genes(M.loc[genes], R)
    hk.to_csv(os.path.join(out, "data", "housekeeping_cv.csv"))
    hk_genes = hk.index[hk["housekeeping"]]
    # housekeeping: every run shifted by its mean log expression over the housekeeping genes, then the
    # same condition means
    runs = R.index[R["pass"]]
    off = M.loc[hk_genes, runs].mean(axis=0)
    Mh = M[runs] - off + off.mean()
    Ch, _ = EV.condition_means(Mh, R.loc[runs])
    eval_genes = genes.difference(hk_genes)
    frames = {"measured": reps["a2"][0], "centred": reps["b"][0], "control": reps["c"][0],
              "housekeeping": Ch.loc[genes]}
    R.to_csv(os.path.join(out, "data", "qc_runs.csv"))
    cond.to_csv(os.path.join(out, "data", "conditions.csv"))
    json.dump(ctl, open(os.path.join(out, "data", "controls.json"), "w"), indent=1)
    cann = condition_annotation(ann, R, cond)
    cann.to_csv(os.path.join(out, "data", "conditions_annotated.csv"))
    rows, per_gene = [], {}
    rng = np.random.default_rng(0)
    for rep, F in frames.items():
        F = F.loc[eval_genes]
        A = F.to_numpy(float)
        ca = cann.reindex(F.columns)
        for key, _name, kind in CONFOUNDERS:
            r2 = adj_r2(A, ca[key].to_numpy(), kind)
            per_gene[(rep, key)] = r2
            known = ca[key].notna()
            rows.append({"representation": rep, "confounder": key, "median_r2": float(np.nanmedian(r2)),
                         "columns": int(known.sum()), "studies": int(cond.loc[F.columns[known], "study"].nunique()),
                         "levels": int(ca[key].nunique()) if kind == "cat" else np.nan})
        # shuffled reference: the study labels permuted over the columns
        r2 = adj_r2(A, rng.permutation(ca["study"].to_numpy()), "cat")
        per_gene[(rep, "shuffled_study")] = r2
        rows.append({"representation": rep, "confounder": "shuffled_study", "median_r2": float(np.nanmedian(r2)),
                     "columns": int(A.shape[1]), "studies": int(cond.loc[F.columns, "study"].nunique())})
    # centred + control: both, each gene scaled to unit variance within each, joined
    B = frames["centred"].loc[eval_genes]
    Cc = frames["control"].loc[eval_genes]
    Cc = Cc.sub(Cc.mean(axis=1), axis=0).div(Cc.std(axis=1).replace(0, np.nan), axis=0)
    Bs = B.div(B.std(axis=1).replace(0, np.nan), axis=0)
    J = pd.concat([Bs, Cc], axis=1)
    cols = list(Bs.columns) + list(Cc.columns)
    ca = pd.concat([cann.reindex(Bs.columns), cann.reindex(Cc.columns)])
    for key, _name, kind in CONFOUNDERS + [("shuffled_study", "", "cat")]:
        x = ca[key].to_numpy() if key != "shuffled_study" else rng.permutation(ca["study"].to_numpy())
        r2 = adj_r2(J.to_numpy(float), x, kind)
        per_gene[("both", key)] = r2
        known = pd.Series(x).notna().to_numpy()
        rows.append({"representation": "both", "confounder": key, "median_r2": float(np.nanmedian(r2)),
                     "columns": int(known.sum()), "studies": int(pd.Series([c.split("|")[0] for c in cols])[known].nunique())})
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(out, "data", "variance_explained.csv"), index=False)
    pg = pd.DataFrame({f"{rep}:{key}": v for (rep, key), v in per_gene.items()}, index=eval_genes)
    pg.to_parquet(os.path.join(out, "data", "variance_per_gene.parquet"))
    # the same variance computed with the existing per-gene study R^2 for a cross-check
    stats = {"runs": int(len(R)), "runs_pass": int(R["pass"].sum()), "studies": int(R["study"].nunique()),
             "studies_pass": int(R.loc[R["pass"], "study"].nunique()), "conditions": int(len(cond)),
             "genes_kept": int(len(genes)), "genes_evaluated": int(len(eval_genes)),
             "studies_with_control": len(ctl), "columns": {k: int(f.shape[1]) for k, f in frames.items()},
             "housekeeping_genes": list(map(str, hk_genes)),
             "qpcr_reference_cv_rank": {QPCR_REFERENCE[g]: (float(hk.loc[g, "rank"]) if g in hk.index else None)
                                        for g in QPCR_REFERENCE},
             "genes_with_cv": int(hk["cv"].notna().sum())}
    json.dump(stats, open(os.path.join(out, "data", "variance_stats.json"), "w"), indent=1, default=float)
    log(f"variance: {stats['runs_pass']} runs, {stats['conditions']} conditions, {len(eval_genes)} genes")
    log(res.pivot(index="confounder", columns="representation", values="median_r2").round(3).to_string())
    # the expression frames for the biology stage
    for rep, F in frames.items():
        F.astype(np.float32).to_parquet(os.path.join(out, "data", f"rep_{rep}.parquet"))
    json.dump({"centred": list(map(float, reps["b"][1])), "control": list(map(float, reps["c"][1])),
               "measured": list(map(float, reps["a2"][1])),
               "housekeeping": list(map(float, EV._study_scale(Ch.columns, cond)))},
              open(os.path.join(out, "data", "rep_scales.json"), "w"))


# =========================================================================================== single cell
SC_TOP_GENES = 2000
#: held-out-genes label-transfer benchmark (E22): F1 per label for each RNA-seq normalisation, all data combined
LABEL_BENCH = "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run/f1_per_label_long.csv"
NORM_E = [("centred", "all combined | RNA centred", "Centred within study"),
          ("control", "all combined | RNA vs control", "Relative to control"),
          ("both", "all combined | RNA centred + vs control (current)", "Centred + control"),
          ("mad", "all combined | RNA median/MAD", "Median/MAD")]
SC_DATASETS = {"RH (type I)": "GSM4306214_0701+0702_adata_allg.h5",
               "ME49 (type II)": "GSM4306208_011_me49_adata_allg.h5",
               "Pru (type II)": "GSM4306210_pru_adata_allg.h5"}


def _decode(cell):
    d = json.loads(cell)
    if "bytes_hex" in d:
        return bytes.fromhex(d["bytes_hex"]).decode("utf8", "replace")
    return np.frombuffer(bytes.fromhex(d["logical_array_bytes_hex"]), dtype=np.dtype(d["dtype"]))[0].item()


def _axis(ref):
    art = ref["original_axis_artifacts"][0]
    base = os.path.join(SC, "sparse_axes", art["directory"])
    a = pd.read_parquet(os.path.join(base, "axis.parquet"))
    man = json.load(open(os.path.join(base, "manifest.json")))
    heads = [h.split("#", 1)[1] for h in art["original_headers"]]
    df = pd.DataFrame([[r[0]] + [_decode(x) for x in r[1:]] for r in a.original_fields], columns=heads)
    for k, v in man.get("original_categorical_declarations", {}).items():
        if k in df:
            cats = [bytes.fromhex(x["bytes_hex"]).decode().strip('"') for x in v["values"]["values"]]
            df[k] = [cats[int(c)] if int(c) >= 0 else None for c in df[k]]
    return df


def load_sc(filename):
    """(cells x genes log2(CPM + 1) of parasite genes on ME49 accessions, obs table) of one Xue et al.
    2020 AnnData layer, from the prepared sparse records."""
    cov = json.load(open(os.path.join(SC, "coverage.json")))
    rec = next(r for r in cov["results"] if r["source_url"].endswith("/" + filename))
    d = json.load(open(os.path.join(SC, "sparse_datasets", rec["file"])))
    obs, var = _axis(d["axis_roles"]["barcodes"]), _axis(d["axis_roles"]["features"])
    art = d["coordinate_artifact"]
    e = pd.read_parquet(os.path.join(SC, "sparse_coordinates", art["directory"], art["output_name"]),
                        columns=["source_row", "source_column", "value"])
    X = np.zeros((len(obs), len(var)), np.float32)
    X[e.source_row.to_numpy() - 1, e.source_column.to_numpy() - 1] = e.value.to_numpy(np.float32)
    gid = var.iloc[:, 0].astype(str)
    par = gid.str.startswith(("TGME49_", "TGGT1_")).to_numpy()
    X = X[:, par]
    # cross-strain accessions map by numeric suffix (parascape/identity.py)
    genes = gid[par].str.replace(r"^TGGT1_", "TGME49_", regex=True).to_numpy()
    lib = X.sum(axis=1, keepdims=True)
    X = np.log2(X / np.where(lib > 0, lib, 1) * 1e6 + 1)
    return pd.DataFrame(X, index=obs["index"].astype(str), columns=genes), obs


def stage_singlecell(out, log):
    nodes = pd.read_parquet(NODES15, columns=["gene_id", "cellcycle_phase"])
    phase_genes = nodes.dropna(subset=["cellcycle_phase"]).groupby("cellcycle_phase")["gene_id"].apply(list).to_dict()
    rows, per_gene = [], {}
    for name, fn in SC_DATASETS.items():
        X, obs = load_sc(fn)
        expressed = (X > 0).mean(axis=0) >= 0.05
        X = X.loc[:, expressed]
        X = X.loc[:, ~X.columns.duplicated()]
        # phase scores: mean z-scored expression of each published phase gene set
        Z = (X - X.mean()) / X.std().replace(0, np.nan)
        sets = {ph: [g for g in gl if g in Z.columns] for ph, gl in phase_genes.items()}
        S = pd.DataFrame({ph: Z[g].mean(axis=1) for ph, g in sets.items() if len(g) >= 5}).fillna(0)
        D = np.column_stack([np.ones(len(S)), S.to_numpy()])
        beta, *_ = np.linalg.lstsq(D, X.to_numpy(float), rcond=None)
        Xr = X.to_numpy(float) - D[:, 1:] @ beta[1:]
        used = set(g for gl in sets.values() for g in gl)
        # evaluated: the SC_TOP_GENES most variable genes outside the phase sets (most genes of a single
        # cell are dropouts, so the median over all of them says nothing)
        var = X.var(axis=0).to_numpy()
        outside = np.array([g not in used for g in X.columns])
        cut = np.sort(var[outside])[::-1][min(SC_TOP_GENES, outside.sum()) - 1]
        ev = outside & (var >= cut)
        cov = {"cell_cycle": ("Cell-cycle phase", "cat", obs.get("cell_cycle")),
               "log_depth": ("Sequencing depth", "num", np.log10(pd.to_numeric(obs.get("read_sum"), errors="coerce"))),
               "mapping_rate": ("Mapping rate", "num", pd.to_numeric(obs.get("percent_mapped"), errors="coerce")),
               "batch": ("Plate / batch", "cat", obs.get("batch")),
               "dpi": ("Days of differentiation", "cat", obs.get("dpi"))}
        for rep, A in (("measured", X.to_numpy(float)[:, ev]), ("cellcycle_regressed", Xr[:, ev])):
            for key, (_disp, kind, x) in cov.items():
                if x is None:
                    continue
                r2 = adj_r2(A.T, np.asarray(x), kind)
                per_gene[(name, rep, key)] = pd.Series(r2, index=X.columns[ev])
                rows.append({"dataset": name, "representation": rep, "confounder": key,
                             "median_r2": float(np.nanmedian(r2)), "cells": int(len(X)),
                             "genes": int(ev.sum()), "phase_genes_used": int(len(used))})
        log(f"single cell {name}: {len(X)} cells, {ev.sum()} genes outside the phase sets")
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(out, "data", "singlecell_variance.csv"), index=False)
    pg = pd.concat({f"{d}|{r}|{k}": s for (d, r, k), s in per_gene.items()}, axis=1)
    pg.to_parquet(os.path.join(out, "data", "singlecell_per_gene.parquet"))
    log(res.pivot_table(index=["dataset", "confounder"], columns="representation", values="median_r2").round(3).to_string())


# =========================================================================================== biology
def stage_biology(out, log, seeds=3):
    import cluster_all_normalisation as CN
    from parascape import cluster_all as CA
    from parascape import expression_views as EV
    nodes = pd.read_parquet(NODES15)
    ids = nodes["gene_id"].astype(str).to_numpy()
    sets = {k: v for k, v in CN.positive_controls(nodes).items() if not k.startswith("cell-cycle")}
    scales = json.load(open(os.path.join(out, "data", "rep_scales.json")))
    frames = {r: pd.read_parquet(os.path.join(out, "data", f"rep_{r}.parquet")) for r in ("measured", "centred",
                                                                                             "control", "housekeeping")}
    views = {"measured": {"rna_conditions": "measured"}, "centred": {"rna_centred": "centred"},
             "control": {"rna_contrasts": "control"}, "both": {"rna_centred": "centred", "rna_contrasts": "control"},
             "housekeeping": {"rna_conditions": "housekeeping"}}
    path = os.path.join(out, "data", "biology.csv")
    rows = pd.read_csv(path).to_dict("records") if os.path.exists(path) else []
    done = {(r["representation"], r["seed"]) for r in rows}
    for seed in range(seeds):
        for rep, vv in views.items():
            if (rep, seed) in done:
                continue
            extras = {v: EV.as_view(frames[f], scales[f], ids) for v, f in vv.items()}
            w = {"transcript": 0.0, **{v: 2.0 for v in vv}}
            t = time.time()
            r = CA.cluster_all(nodes, views=list(vv), weights=w, extras=extras, exclude=set(), labels={},
                               seed=seed, min_cover=0.0, expression=())
            for c in CN.control_scores(r.partition, sets, n_null=30, seed=seed):
                rows.append({"representation": rep, "seed": seed, **c})
            log(f"biology {rep} seed {seed}: {len(np.unique(r.partition[r.partition >= 0]))} clusters "
                f"({time.time() - t:.0f}s)")
            pd.DataFrame(rows).to_csv(path, index=False)


# =========================================================================================== figure
FIGSTYLE = os.path.expanduser("~/.claude/skills/spacr-graphs")
SC_CONF = [("cell_cycle", "Cell-cycle phase"), ("log_depth", "Sequencing depth"), ("mapping_rate", "Mapping rate"),
           ("batch", "Plate / batch"), ("dpi", "Day of differentiation")]
SC_REPS = [("measured", "As measured"), ("cellcycle_regressed", "Cell cycle regressed")]
SET_SHORT = {"cytoplasmic ribosome": "ribosome", "proteasome": "proteasome", "IMC and glideosome": "IMC",
             "rhoptry": "rhoptry", "microneme": "microneme", "apicoplast ribosome": "apicoplast ribo.",
             "mitochondrial ribosome": "mito. ribosome"}
CONF_NAME = {k: n for k, n, _ in CONFOUNDERS}
REP_NAME = dict(REPS)


def _low_blue():
    """Sequential map, blue = low variance explained (Einar, figure 2A preference)."""
    from matplotlib.colors import LinearSegmentedColormap
    import spacr_figstyle as sfs
    return LinearSegmentedColormap.from_list("blue_low", [sfs.BLUE, sfs.LIGHTBLUE, "#EEF3F7"])


def _heat(fig, sfs, left, bottom, V, rows, cols, cell, cmap, norm, rowlabels=True):
    ax = sfs.heatmap_axes(fig, left, bottom, len(cols), len(rows), cell_in=cell)
    im = ax.imshow(V, cmap=cmap, norm=norm, aspect="equal", alpha=sfs.ALPHA, interpolation="nearest")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows if rowlabels else [""] * len(rows))
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    return ax, im


def _violins(ax, sfs, groups, colors, ylim):
    ax.set_ylim(*ylim)
    sfs.cond_plot(ax, groups, colors=colors, kind="violin", points=False)


def draw(out, log):
    sys.path.insert(0, FIGSTYLE)
    import spacr_figstyle as sfs
    from matplotlib.colors import PowerNorm, LogNorm
    from matplotlib.patches import Patch
    sfs.apply_style()
    d = os.path.join(out, "data")
    V = pd.read_csv(os.path.join(d, "variance_explained.csv"))
    PG = pd.read_parquet(os.path.join(d, "variance_per_gene.parquet"))
    SV = pd.read_csv(os.path.join(d, "singlecell_variance.csv"))
    SPG = pd.read_parquet(os.path.join(d, "singlecell_per_gene.parquet"))
    BIO = pd.read_csv(os.path.join(d, "biology.csv"))
    stats = json.load(open(os.path.join(d, "variance_stats.json")))
    ann = pd.read_csv(os.path.join(d, "runs_annotated.csv"), index_col=0)

    # ---- A: confounders x representations, median per-gene adjusted R^2 (%)
    confs = [k for k, _n, _k in CONFOUNDERS]
    reps = [k for k, _n in REPS]
    A = 100 * V.pivot(index="confounder", columns="representation", values="median_r2").reindex(index=confs, columns=reps)
    A.index = [CONF_NAME[k] for k in A.index]
    A.columns = [REP_NAME[k] for k in A.columns]
    A.to_csv(os.path.join(out, "panel_A_bulk_median_variance_pct.csv"))
    scA = (100 * SV.groupby(["confounder", "representation"])["median_r2"].median().unstack()
           .reindex(index=[k for k, _ in SC_CONF], columns=[k for k, _ in SC_REPS]))
    scA.index = [n for _k, n in SC_CONF]
    scA.columns = [n for _k, n in SC_REPS]
    scA.to_csv(os.path.join(out, "panel_A_singlecell_median_variance_pct.csv"))
    SV.to_csv(os.path.join(out, "panel_A_singlecell_per_dataset.csv"), index=False)
    # studies / columns behind each confounder (the legend gives n)
    m = V[V["representation"] == "measured"].set_index("confounder")
    cover = pd.DataFrame({"confounder": [CONF_NAME[k] for k in confs],
                          "runs_annotated": [int(ann[k].notna().sum()) if k in ann else int(len(ann)) for k in confs],
                          "studies_annotated_all_runs": [int(ann.dropna(subset=[k])["study"].nunique()) if k in ann
                                                         else int(ann["study"].nunique()) for k in confs],
                          "conditions_scored": [int(m.loc[k, "columns"]) for k in confs],
                          "studies_scored": [int(m.loc[k, "studies"]) for k in confs],
                          "levels": [m.loc[k, "levels"] for k in confs]})
    cover.to_csv(os.path.join(out, "confounder_coverage.csv"), index=False)

    W, H = 8.2, 8.1
    fig = sfs.figure(W, H)
    cell = 0.24
    cmap = _low_blue()
    hi = float(np.ceil(max(np.nanmax(A.to_numpy()), np.nanmax(scA.to_numpy())) / 10) * 10)
    norm = PowerNorm(0.4, vmin=0, vmax=hi)  # square-root-like: small shares stay readable next to study
    topA = H - 0.35
    axA, im = _heat(fig, sfs, 1.45, topA - len(A) * cell, A.to_numpy(float), list(A.index), list(A.columns), cell,
                    cmap, norm)
    sfs.panel_letter(fig, axA, "A", dx_in=1.40)
    axS, _ = _heat(fig, sfs, 4.55, topA - len(scA) * cell, scA.to_numpy(float), list(scA.index), list(scA.columns),
                   cell, cmap, norm)
    axA.set_title("Bulk RNA-seq", fontsize=sfs.FONT_PT)
    axS.set_title("Single cell", fontsize=sfs.FONT_PT)
    cbx = sfs.free_axes(fig, 5.15 + 0.2, topA - len(scA) * cell, 0.08, len(scA) * cell, kind="other")
    cb = fig.colorbar(im, cax=cbx)
    cb.set_label("Variance explained (%)")
    cb.set_ticks([t for t in (0, 1, 10, 20, 40, 60, 80) if t <= hi])
    cb.outline.set_visible(False)
    cb.solids.set_alpha(sfs.ALPHA)

    # ---- B: per-gene distributions, the three biggest confounders, as measured vs least confounded
    big = A["As measured"].sort_values(ascending=False).index[:3]
    keys = {CONF_NAME[k]: k for k in confs}
    groups, colors, ticks, brows = [], [], [], []
    for name in big:
        k = keys[name]
        cand = V[(V["confounder"] == k) & (V["representation"] != "measured")].copy()
        cand["order"] = cand["representation"].map({r: i for i, (r, _n) in enumerate(REPS)})
        best = cand.sort_values(["median_r2", "order"]).iloc[0]["representation"]
        for rep, col in (("measured", None), (best, sfs.BLUE)):
            v = 100 * PG[f"{rep}:{k}"].dropna().to_numpy()
            groups.append(v)
            colors.append(sfs.CONTROL if rep == "measured" else col)
            brows.append(pd.DataFrame({"confounder": name, "representation": REP_NAME[rep], "variance_pct": v}))
        ticks.append((name, REP_NAME[best]))
    pd.concat(brows).to_csv(os.path.join(out, "panel_B_per_gene.csv"), index=False)
    rowB = topA - len(A) * cell
    hB = 0.95
    axB = sfs.cond_axes(fig, 4.55, rowB, len(groups), hB)
    _violins(axB, sfs, groups, colors, (-4, 104))
    axB.set_xticks([0.5 + 2 * i for i in range(len(big))])
    axB.set_xticklabels([t[0] for t in ticks], rotation=45, ha="right", rotation_mode="anchor")
    axB.set_ylabel("Variance explained (%)")
    sfs.panel_letter(fig, axB, "B")

    # ---- C: single cell, variance explained by the published phase, before / after regression
    groups, colors, crow = [], [], []
    for ds in SC_DATASETS:
        for rep, col in (("measured", None), ("cellcycle_regressed", sfs.BLUE)):
            v = 100 * SPG[f"{ds}|{rep}|cell_cycle"].dropna().to_numpy()
            groups.append(v)
            colors.append(sfs.CONTROL if rep == "measured" else col)
            crow.append(pd.DataFrame({"dataset": ds, "representation": dict(SC_REPS)[rep], "variance_pct": v}))
    pd.concat(crow).to_csv(os.path.join(out, "panel_C_per_gene.csv"), index=False)
    axC = sfs.cond_axes(fig, 6.45, rowB, len(groups), hB)
    _violins(axC, sfs, groups, colors, (-4, 104))
    axC.set_xticks([0.5 + 2 * i for i in range(len(SC_DATASETS))])
    axC.set_xticklabels(list(SC_DATASETS), rotation=45, ha="right", rotation_mode="anchor")
    axC.set_ylabel("By phase (%)")
    sfs.panel_letter(fig, axC, "C")
    fig.legend([Patch(color=sfs.CONTROL, alpha=sfs.ALPHA, lw=0), Patch(color=sfs.BLUE, alpha=sfs.ALPHA, lw=0)],
               ["As measured (ref.)", "Normalised"], loc="upper left", bbox_to_anchor=(4.55 / W, (rowB - 0.95) / H),
               ncol=2, handlelength=1.0, borderaxespad=0)

    # ---- D: known biology kept together, fold over the size-matched null
    bio = BIO.groupby(["control", "representation"])["ratio"].mean().unstack()
    shuf = BIO.groupby("control")["shuffled_ratio"].mean()
    order = [k for k in SET_SHORT if k in bio.index]
    D = bio.reindex(index=order, columns=reps)
    D.columns = [REP_NAME[c] for c in D.columns]
    D["Shuffled genes (ref.)"] = shuf.reindex(order)
    D.index = [SET_SHORT[k] for k in D.index]
    D.to_csv(os.path.join(out, "panel_D_fold_over_null.csv"))
    BIO.to_csv(os.path.join(out, "panel_D_per_seed.csv"), index=False)
    vals = D.to_numpy(float)
    lo = max(np.nanmin(vals[vals > 0]), 0.3)
    dnorm = LogNorm(vmin=min(lo, 0.5), vmax=max(np.nanmax(vals), 2))
    rowD = rowB - 1.3 - len(D) * cell
    axD, imD = _heat(fig, sfs, 5.9, rowD, vals, list(D.index), list(D.columns), cell,
                     "Blues", dnorm)
    sfs.panel_letter(fig, axD, "D", dx_in=5.9 - 4.13)
    cbd = sfs.free_axes(fig, 5.9 + len(D.columns) * cell + 0.08, rowD, 0.08, len(D) * cell,
                        kind="other")
    cbD = fig.colorbar(imD, cax=cbd)
    cbD.set_label("Kept together\n(fold over null)")
    cbD.outline.set_visible(False)
    cbD.solids.set_alpha(sfs.ALPHA)

    # ---- E: label prediction on held-out genes with each normalisation (all data combined)
    LB = pd.read_csv(LABEL_BENCH).groupby(["method", "label"])["f1"].mean().reset_index()
    E = {name: LB[LB["method"] == m]["f1"].to_numpy() for _k, m, name in NORM_E}
    pd.DataFrame([{"representation": n, "label": lab, "f1": f} for _k, m, n in NORM_E
                  for lab, f in LB[LB["method"] == m][["label", "f1"]].itertuples(index=False)]).to_csv(
        os.path.join(out, "panel_E_f1_per_label.csv"), index=False)
    axE = sfs.cond_axes(fig, 0.75, 1.25, len(E), 1.35)
    axE.set_ylim(-0.03, 1.0)
    sfs.cond_plot(axE, list(E.values()), colors=[sfs.BLUE] * len(E), kind="box", rng=np.random.default_rng(0))
    axE.set_xticks(range(len(E)))
    axE.set_xticklabels(list(E), rotation=45, ha="right", rotation_mode="anchor")
    axE.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axE.set_ylabel("F1 score")
    sfs.panel_letter(fig, axE, "E", dx_in=0.70)
    Estats = {n: (float(np.median(v)), float(np.mean(v)), int(len(v))) for n, v in E.items()}

    problems = sfs.check_figure(fig)
    log(f"check_figure: {problems if problems else 'no problems'}")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(out, f"supp_confounders.{ext}"), dpi=300)
    json.dump({"check_figure": [str(p) for p in problems], "biggest": list(big),
               "best": {t[0]: t[1] for t in ticks}}, open(os.path.join(out, "figure_check.json"), "w"), indent=1)
    write_legend(out, A, scA, cover, D, stats, ticks, SV, Estats)


def write_legend(out, A, scA, cover, D, stats, ticks, SV, Estats=None):
    shuffled = pd.read_csv(os.path.join(out, "data", "variance_explained.csv"))
    sh = shuffled[shuffled["confounder"] == "shuffled_study"].set_index("representation")["median_r2"] * 100
    cov = cover.set_index("confounder")
    n_line = "; ".join(f"{c}: {int(r.studies_scored)} studies, {int(r.conditions_scored)} conditions"
                       for c, r in cov.iterrows())
    best = "; ".join(f"{a}: {b.lower()}" for a, b in ticks)
    cells = SV.groupby("dataset")["cells"].first()
    txt = f"""PRELIMINARY (data snapshot of 2026-12-01; metadata parsed by rules, not yet checked study by study)

**Supplementary Figure. Confounding variables in the Toxoplasma RNA-seq compendium, and how much of each
the normalisations remove.**

**(A)** Median share of per-gene variance explained by each variable (adjusted R², %) in each representation
of the bulk compendium (left; {stats['runs_pass']} runs passing quality control, {stats['studies_pass']} studies,
{stats['conditions']} conditions, {stats['genes_evaluated']} genes) and of three single-cell datasets (right;
Xue et al., 2020, GEO GSE145800: RH {cells.get('RH (type I)', 0)} cells, ME49 {cells.get('ME49 (type II)', 0)} cells,
Pru {cells.get('Pru (type II)', 0)} cells; median over the datasets that record the variable). Bulk values are
computed over condition means (replicate runs averaged); a categorical variable is scored over the conditions
where it is known and each of its levels occurs at least twice, a numeric one as a linear fit. Representations:
*as measured*, log2(TPM + 1); *centred within study*, each gene z-scored within its study; *relative to control*,
log2 fold change against the curated control of the study ({stats['studies_with_control']} studies with a
control); *centred + control*, both representations joined, each gene scaled to unit variance in each;
*housekeeping genes*, each run shifted by its mean log expression over the {N_HOUSEKEEPING} genes whose
study-mean TPM varies least between studies (lowest coefficient of variation; genes at ≥ 10 TPM in every study;
these genes are left out of the scores). A data-driven set was used because the published qPCR reference genes
of *Toxoplasma* are few and were validated in single conditions; in these data their coefficient-of-variation
ranks are {', '.join(f'{k} {int(v) if v is not None else "n/a"}' for k, v in stats['qpcr_reference_cv_rank'].items())}
of {stats['genes_with_cv']}. Single cell: *cell cycle regressed*, each gene minus a linear fit on five per-cell
phase scores (mean z-scored expression of the published phase genes of each phase, G1a, G1b, S, M and C; Xue et
al., 2020, supplementary file 3); scored on the {SC_TOP_GENES} most variable genes outside the phase gene sets.
Study labels permuted over the conditions explain {sh.max():.2f} % or less in every representation (reference).
Number of studies and conditions per variable: {n_line}.
Variables: parasite strain type, life stage, host cell type and host species from the sample title,
BioSample attributes and GEO characteristics, else the study title (parasites in a cultured cell line with no
stage-conversion cue anywhere in the study were called tachyzoites; neurons and muscle cells excluded);
library prep (poly(A) selection or rRNA depletion) from the library protocol (ENA, GEO); strandedness from the
strand bias of the reads (salmon); sequencer and single / paired end from ENA; read length = bases / reads
(ENA); sequencing depth = log10 reads; mapping rate = % of reads mapped to the parasite + host transcriptome
(salmon); parasite read share = parasite-assigned reads / all reads; infection time = hours given in the sample
text (log2). Single cell: depth = reads per cell, mapping rate as published, plate / batch and day of
differentiation (days in alkaline medium) as published.

**(B)** Per-gene variance explained by the three variables that explain most as measured (grey, reference),
and in the representation that removes most of each (blue; {best}). Violins; black line, median.

**(C)** Per-gene variance explained by the published cell-cycle phase of each cell, as measured (grey,
reference) and after regressing out the phase scores (blue), in each single-cell dataset. Violins; black line,
median.

**(D)** Known biology kept together when the genes are clustered on each representation alone (ParaScape
clustering, three seeds): share of within-set gene pairs placed in the same cluster, as fold over the same
share in the clustering with genes shuffled (size-matched null, 30 permutations); last column, a shuffled
clustering scored the same way (reference). The housekeeping column equals the as-measured one: the clustering
standardises every column, which removes a per-run shift. Sets: cytoplasmic ribosome (KEGG tgo03010, outside apicoplast and
mitochondrion), proteasome (KEGG tgo03050), inner membrane complex and glideosome, rhoptry and microneme
(product names), apicoplast and mitochondrial ribosomal proteins (hyperLOPIT). Log colour scale.

**(E)** Gene-label prediction on held-out genes (the untouched 20 % of gene families) by the ParaScape label
model with all data combined, for each RNA-seq normalisation; median/MAD is each column against the median and
median absolute deviation of the study controls. Box plots (median, interquartile range, 5-95 % whiskers) of the
F1 score over the n = {next(iter(Estats.values()))[2] if Estats else 11} labels (points). Mean F1:
{"; ".join(f"{k[0].lower() + k[1:]} {v[1]:.3f}" for k, v in (Estats or {}).items())}. The choice changes the mean F1 by
at most {(max(v[1] for v in Estats.values()) - min(v[1] for v in Estats.values())) if Estats else 0:.3f}.

Sources: ENA read-run reports (cached in data/ena/), BioSample attributes and GEO series matrices of the
ParaScape omics store; Xue Y, Theisen TC, Rastogi S, et al. A single-parasite transcriptional atlas of
*Toxoplasma gondii* reveals novel control of antigen expression. eLife 2020;9:e54129.
"""
    open(os.path.join(out, "legend.md"), "w").write(txt)


# =========================================================================================== main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default=",".join(STAGES))
    ap.add_argument("--pilot", action="store_true", help="first 25 studies only, into OUT/pilot")
    args = ap.parse_args(argv)
    stages = [s for s in args.stages.split(",") if s]
    bad = [s for s in stages if s not in STAGES]
    if bad:
        ap.error(f"unknown stage(s): {', '.join(bad)}")
    out = os.path.join(args.out, "pilot") if args.pilot else args.out
    os.makedirs(os.path.join(out, "data"), exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    for s in stages:
        marker = os.path.join(out, "data", f"{s}.DONE")
        if os.path.exists(marker) and s != "figure":
            log(f"{s}: done before")
            continue
        if s == "annotate":
            ann = annotate(args.out if not args.pilot else out, log)
            ann.to_csv(os.path.join(out, "data", "runs_annotated.csv"))
            cov = {k: int(ann[k].notna().sum()) for k, _n, _k in CONFOUNDERS if k in ann}
            log(f"annotated runs: {cov}")
        elif s == "variance":
            stage_variance(out, log, pilot=args.pilot,
                           ann_path=os.path.join(args.out, "data", "runs_annotated.csv"))
        elif s == "singlecell":
            stage_singlecell(out, log)
        elif s == "biology":
            stage_biology(out, log, seeds=1 if args.pilot else 3)
        elif s == "figure":
            draw(out, log)
        open(marker, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log("all stages done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
