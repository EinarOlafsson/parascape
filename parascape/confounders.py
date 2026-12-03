"""The confounding variables of the RNA-seq compendium, and how much of the per-gene variance each
normalisation removes (Einar, 2026-12-01; the confounder supplement).

Every run of the RNA-seq snapshot is annotated with the technical and biological variables that differ
between studies, read from the run metadata (ENA run report, BioSample attributes, GEO series matrix text,
the salmon run reports); a value that cannot be read is left unknown, never guessed (`annotate_runs`). Each
variable is then scored, per gene, as the share of the gene variance across conditions it explains (adjusted
R^2, `adj_r2`), in each representation ParaScape can use (`variance_explained`):

  as measured          condition means of log2(TPM + 1) (`expression_views` QC and gene filter);
  centred within study each gene z-scored within its study;
  relative to control  log2 fold change against the curated study control;
  centred + control    the two together (each gene scaled to unit variance in each, then joined);
  housekeeping genes   every run rescaled by its mean log expression over the 100 genes whose expression
                       varies least between studies (`housekeeping_genes`).

Single cell (Xue et al. 2020, eLife 9:e54129, GSE145800): the share of gene variance explained by the
published cell-cycle phase, depth, mapping rate, plate and day, as measured and after regressing out per-cell
phase scores (`singlecell_variance`). Known biology: each representation clustered alone with
`cluster_all` and the `known_sets` positive controls kept together over the size-matched null
(`known_biology`). `figure_tables` turns the stage outputs into the numbers each panel shows.

One implementation for the app (`variance_explained` on any runs root and annotation), the supplement script
(scripts/infer_bench/confounders_fig.py, now a thin caller) and the figure.
"""
from __future__ import annotations

import glob
import gzip
import json
import os
import re
import subprocess
import time

import numpy as np
import pandas as pd

OMICS = os.environ.get("PARASCAPE_OMICS", "/nas_mnt/carruthers/Einar/parascape_omics")
SNAP = f"{OMICS}/app_snapshots/current"
RUNS = f"{OMICS}/rnaseq"
SERIES = f"{OMICS}/geo_series_matrices/files"
SC = f"{OMICS}/prepared_anndata_layers"
DECISIONS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "contrast_reference_decisions.tsv")
N_HOUSEKEEPING = 100
#: Published qPCR reference genes of Toxoplasma, checked against the data-driven choice (CV rank only).
QPCR_REFERENCE = {"TGME49_209030": "actin (ACT1)", "TGME49_289690": "GAPDH1",
                  "TGME49_266960": "beta-tubulin", "TGME49_316400": "alpha1-tubulin"}
ENA_FIELDS = ("run_accession,library_selection,library_source,library_strategy,library_layout,base_count,"
              "read_count,nominal_length,library_construction_protocol,study_title,experiment_title,"
              "instrument_model,first_public")

#: (key, display name, kind) of every bulk confounder: categorical or numeric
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
SC_TOP_GENES = 2000
SC_DATASETS = {"RH (type I)": "GSM4306214_0701+0702_adata_allg.h5",
               "ME49 (type II)": "GSM4306208_011_me49_adata_allg.h5",
               "Pru (type II)": "GSM4306210_pru_adata_allg.h5"}
SC_CONF = [("cell_cycle", "Cell-cycle phase"), ("log_depth", "Sequencing depth"), ("mapping_rate", "Mapping rate"),
           ("batch", "Plate / batch"), ("dpi", "Day of differentiation")]
SC_REPS = [("measured", "As measured"), ("cellcycle_regressed", "Cell cycle regressed")]
SET_SHORT = {"cytoplasmic ribosome": "ribosome", "proteasome": "proteasome", "IMC and glideosome": "IMC",
             "rhoptry": "rhoptry", "microneme": "microneme", "apicoplast ribosome": "apicoplast ribo.",
             "mitochondrial ribosome": "mito. ribosome"}
#: label benchmark methods (label_benchmark f1_per_label_long.csv) for each RNA-seq normalisation, all data combined
NORM_E = [("centred", "all combined | RNA centred", "Centred within study"),
          ("control", "all combined | RNA vs control", "Relative to control"),
          ("both", "all combined | RNA centred + vs control (current)", "Centred + control"),
          ("mad", "all combined | RNA median/MAD", "Median/MAD")]
#: the representations each known-biology clustering uses: {representation: {view: frame}}
BIOLOGY_VIEWS = {"measured": {"rna_conditions": "measured"}, "centred": {"rna_centred": "centred"},
                 "control": {"rna_contrasts": "control"},
                 "both": {"rna_centred": "centred", "rna_contrasts": "control"},
                 "housekeeping": {"rna_conditions": "housekeeping"}}


# =========================================================================================== metadata readers
def ena_reports(out_dir: str, studies) -> pd.DataFrame:
    """ENA read-run report of every study (cached in out_dir/<accession>.tsv; downloaded when missing)."""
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


def series_text(series_dir: str = SERIES) -> dict:
    """{GSM: {field: text}} of title, source, characteristics, extract protocol and series title from every GEO
    series matrix under series_dir/*/."""
    out = {}
    for path in glob.glob(os.path.join(series_dir, "*", "*_series_matrix.txt.gz")):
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


def salmon_report(study: str, run: str, reference: str, runs_root: str = RUNS) -> dict:
    """Mapping rate (all reads, parasite + host transcripts), strand bias and fragment length of a run."""
    for sub in ("requant", ""):
        d = os.path.join(runs_root, study, run, sub, f"salmon_{reference}")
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


# =========================================================================================== text parsers
T1 = r"\b(rh|gt-?1|type[\s-]*i)\b|rh[\s_-]*(delta|Δ|ku80|hxg|tati|ku)|\brh(?=[A-Z_Δ])|tati"
T2 = r"\b(me-?49|pru|prugniaud|plk|76k|type[\s-]*ii)\b|me49|prugniaud|pru(?=[Δ_ ])"
T3 = r"\b(veg|cep|ctg|type[\s-]*iii|ned)\b"
ATYP = r"\b(coug|guy-?\w+|mas|fou|cast(ells)?|tgcatbr\d+|p89|bof|rub|vand|b41|gab\d|tgca\w+|type[\s-]*(x|12|vi|iv))\b"


def strain_type(text: str):
    """"type I", "type II", "type III" or "atypical" when the text names exactly one; else None."""
    t = text.lower()
    hits = [k for k, rx in (("type I", T1), ("type II", T2), ("type III", T3), ("atypical", ATYP))
            if re.search(rx, t, flags=re.I)]
    # a text naming two types (a cross, a comparison) is left unknown
    return hits[0] if len(hits) == 1 else None


def life_stage(text: str):
    """Life stage named in run metadata text, or None."""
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


#: P. falciparum intraerythrocytic stages. Hours post invasion are read on the Bozdech 2003 PLoS Biol
#: convention used by the field: ring 0-20 h, trophozoite 20-32 h, schizont 32-48 h.
PF_HPI_BOUNDS = ((20.0, "ring"), (32.0, "trophozoite"), (48.0, "schizont"))


def plasmodium_stage(text: str):
    """The P. falciparum stage named in run or condition metadata text, or None.

    Sexual stages are kept apart from the asexual intraerythrocytic cycle, because they are not a counterpart of
    anything in a Toxoplasma tachyzoite culture. An hours-post-invasion label is converted with PF_HPI_BOUNDS.
    Underscores and punctuation are read as word breaks, so "Pf_troph_un" names a trophozoite."""
    t = re.sub(r"[^a-z0-9.]+", " ", str(text).lower())
    if re.search(r"gametocyt|(?<![a-z])sexual stage|male gamet|female gamet", t):
        return "gametocyte"
    if re.search(r"sporozoit|liver stage|exo erythrocytic|ookinete|oocyst", t):
        return "mosquito / liver"
    if re.search(r"merozoit|\bmz\b", t):
        return "merozoite"
    if re.search(r"schizont|\bschiz\b|\bsz\b", t):
        return "schizont"
    if re.search(r"trophozoit|\btroph\b", t):
        return "trophozoite"
    if re.search(r"\bring\b|\brings\b", t):
        return "ring"
    m = re.search(r"(\d+(?:\.\d+)?)\s*(?:hpi|h\b|hours? post invasion)", t)
    if m:
        h = float(m.group(1)) % 48.0
        for edge, name in PF_HPI_BOUNDS:
            if h < edge:
                return name
    return None


PF_STAGE_ATTRIBUTES = ("developmental stage", "develpmental stage", "stage", "dev_stage", "source_name",
                       "cell type", "sample_type", "tissue")


def plasmodium_run_stage(design, metadata: dict, attributes=PF_STAGE_ATTRIBUTES) -> pd.DataFrame:
    """Per run of a P. falciparum snapshot design: study and the stage its BioSample text names (or None)."""
    rows = []
    for _, r in design.iterrows():
        a = (metadata.get(str(r.get("sample_accession")), {}) or {}).get("attributes", {}) or {}
        txt = " | ".join([str(r.get("sample_title") or ""), str(r.get("condition_group") or "")]
                         + [str(a[k]) for k in attributes if a.get(k)])
        rows.append({"run": r.get("run_accession"), "study": str(r.get("study")),
                     "stage": plasmodium_stage(txt)})
    return pd.DataFrame(rows)


def plasmodium_condition_stage(cond: pd.DataFrame, design=None, metadata: dict | None = None) -> pd.Series:
    """Stage per condition column of a P. falciparum condition table, as far as the metadata states it.

    First the column's own name (study and condition) is read. A column the name does not settle takes the
    stage of its study, but only when every run of that study that names a stage names the SAME one; a study
    that mixes stages leaves its unnamed columns unknown. Nothing is guessed: unknown stays NaN."""
    stage = pd.Series([plasmodium_stage(str(i)) for i in cond.index], index=cond.index, dtype=object)
    if design is not None and metadata is not None:
        R = plasmodium_run_stage(design, metadata).dropna(subset=["stage"])
        one = {s: g["stage"].iloc[0] for s, g in R.groupby("study") if g["stage"].nunique() == 1}
        fill = cond["study"].astype(str).map(one)
        stage = stage.where(stage.notna(), fill)
    return stage.rename("pf_stage")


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
    """Host cell type named in run metadata text, or None."""
    t = text.lower()
    for name, rx in HOST_CELL:
        if re.search(rx, t):
            return name
    return None


def host_species(text: str):
    """Host species named in run metadata text, or None."""
    t = text.lower()
    hits = [name for name, rx in HOST_SPECIES if re.search(rx, t)]
    return hits[0] if len(hits) == 1 else None


def library_prep(protocol: str, selection: str):
    """Library preparation kind from protocol text and library selection, or None."""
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
    """Sequencing platform family from the instrument model, or None."""
    m = (model or "").lower()
    for name, rx in (("NovaSeq", "novaseq"), ("NextSeq", "nextseq"), ("HiSeq 3000/4000/X", r"hiseq (3000|4000|x)"),
                     ("HiSeq 2000/2500", r"hiseq (1000|1500|2000|2500)"), ("MiSeq", "miseq"),
                     ("Genome Analyzer", "genome analyzer"), ("BGI / MGI", "bgiseq|mgiseq|dnbseq"),
                     ("Nanopore", "minion|gridion|promethion"), ("other", ".")):
        if re.search(rx, m):
            return name
    return None


def hours(text: str):
    """Infection or culture time in hours from free text; several different times -> None."""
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


def read_length_bin(rl):
    """Read length grouped into a bin, or None."""
    if not np.isfinite(rl):
        return None
    return "<= 50 bp" if rl <= 55 else "51-100 bp" if rl <= 105 else "101-150 bp" if rl <= 155 else "> 150 bp"


#: cultured cell lines in which parasites without a stage-conversion cue are tachyzoites
CULTURE = ("fibroblast", "epithelial", "macrophage / monocyte", "dendritic cell", "endothelial", "lymphocyte",
           "trophoblast / placenta", "no host (extracellular)")


def annotate_runs(design: pd.DataFrame, ena: pd.DataFrame, geo: dict, study_reference: dict,
                  runs_root: str = RUNS) -> pd.DataFrame:
    """One row per run with every confounder (and the source it was read from); unknown stays None/NaN.

    design: the snapshot sample_design.tsv; ena: `ena_reports`; geo: `series_text`; study_reference:
    {study: salmon reference name} (snapshot.json study_host_reference)."""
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
        rec["read_length"] = read_length_bin(rl)
        rec["read_count"] = pd.to_numeric(r.read_count, errors="coerce")
        rec["log_depth"] = np.log10(rec["read_count"]) if rec["read_count"] and rec["read_count"] > 0 else np.nan
        h = hours(" | ".join(str(x) for x in (r.sample_title, r.condition_group, attr_txt,
                                              g.get("!Sample_characteristics_ch1", "")) if isinstance(x, str)))
        rec["hours"] = h
        rec["log_hours"] = np.log2(h + 1) if h is not None else np.nan
        rec.update(salmon_report(r.study, r.run_accession, study_reference.get(r.study, "ME49_host"), runs_root))
        sb = rec.get("strand_bias")
        rec["stranded"] = (None if sb is None else "stranded" if (sb < 0.2 or sb > 0.8) else "unstranded")
        rows.append(rec)
    A = pd.DataFrame(rows).set_index("run")
    # Parasites grown in a cultured cell line with no stage-conversion cue anywhere in the study are
    # tachyzoites; neurons and muscle cells are excluded (parasites convert there spontaneously).
    other = A.groupby("study")["life_stage"].agg(lambda s: s.dropna().isin(["bradyzoite", "merozoite",
                                                                            "sporozoite / oocyst"]).any())
    infer = A["life_stage"].isna() & A["host_cell"].isin(CULTURE) & ~A["study"].map(other).astype(bool)
    A.loc[infer, "life_stage"] = "tachyzoite"
    A.loc[infer, "life_stage_source"] = "in vitro culture, no stage-conversion cue"
    return A


def annotate_snapshot(snapshot: str = SNAP, ena_dir: str | None = None, series_dir: str = SERIES,
                      runs_root: str = RUNS, log=None) -> pd.DataFrame:
    """`annotate_runs` on an RNA-seq snapshot directory (sample_design.tsv + snapshot.json)."""
    log = log or (lambda *_a: None)
    design = pd.read_csv(os.path.join(snapshot, "sample_design.tsv"), sep="\t", dtype=str)
    snap = json.load(open(os.path.join(snapshot, "snapshot.json")))
    ena = ena_reports(ena_dir or os.path.join(snapshot, "ena"), design["study_accession"])
    log(f"ENA reports: {len(ena)} runs")
    geo = series_text(series_dir)
    log(f"GEO series matrix text: {len(geo)} samples")
    return annotate_runs(design, ena, geo, snap.get("study_host_reference", {}), runs_root)


# =========================================================================================== variance
def adj_r2(A: np.ndarray, x, kind: str) -> np.ndarray:
    """Per row of A (genes x columns), adjusted R^2 of the columns on x (kind "cat" or "num"), over the columns
    where x is known (categorical levels seen once are dropped). Missing values of A get the row mean."""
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
    """Run annotation collapsed to the conditions: the categorical value shared by all runs (unknown when they
    disagree or one is unknown), the mean of a numeric one."""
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


def housekeeping_genes(M: pd.DataFrame, R: pd.DataFrame, n: int = N_HOUSEKEEPING) -> pd.DataFrame:
    """Coefficient of variation of each gene's study-mean TPM across studies (genes at >= 10 TPM in every study);
    the n lowest are the housekeeping set. M: genes x runs log2(TPM + 1); R: run table with pass and study."""
    runs = R.index[R["pass"]]
    T = 2 ** M[runs].astype(float) - 1
    S = T.T.groupby(R.loc[runs, "study"].to_numpy()).mean().T
    ok = (S >= 10).all(axis=1)
    cv = (S.std(axis=1) / S.mean(axis=1)).where(ok)
    out = pd.DataFrame({"cv": cv, "min_study_tpm": S.min(axis=1), "studies": S.shape[1]})
    out["rank"] = out["cv"].rank()
    out["housekeeping"] = out["rank"] <= n
    return out.sort_values("rank")


def housekeeping_rescaled(M: pd.DataFrame, R: pd.DataFrame, hk_genes) -> pd.DataFrame:
    """Every passing run shifted by its mean log expression over the housekeeping genes (mean shift kept)."""
    runs = R.index[R["pass"]]
    off = M.loc[hk_genes, runs].mean(axis=0)
    return M[runs] - off + off.mean()


def variance_table(frames: dict, cann: pd.DataFrame, cond: pd.DataFrame, seed: int = 0) -> tuple:
    """Median per-gene adjusted R^2 of every confounder in every representation (plus "both": centred and
    control joined, each gene scaled to unit variance in each), with study labels permuted as the reference.

    frames: {"measured", "centred", "control", "housekeeping": genes x condition columns}, the same genes.
    Returns (table: representation, confounder, median_r2, columns, studies, levels; per_gene {(rep, key): r2})."""
    rows, per_gene = [], {}
    rng = np.random.default_rng(seed)
    for rep, F in frames.items():
        A = F.to_numpy(float)
        ca = cann.reindex(F.columns)
        for key, _name, kind in CONFOUNDERS:
            r2 = adj_r2(A, ca[key].to_numpy(), kind)
            per_gene[(rep, key)] = r2
            known = ca[key].notna()
            rows.append({"representation": rep, "confounder": key, "median_r2": float(np.nanmedian(r2)),
                         "columns": int(known.sum()), "studies": int(cond.loc[F.columns[known], "study"].nunique()),
                         "levels": int(ca[key].nunique()) if kind == "cat" else np.nan})
        r2 = adj_r2(A, rng.permutation(ca["study"].to_numpy()), "cat")
        per_gene[(rep, "shuffled_study")] = r2
        rows.append({"representation": rep, "confounder": "shuffled_study", "median_r2": float(np.nanmedian(r2)),
                     "columns": int(A.shape[1]), "studies": int(cond.loc[F.columns, "study"].nunique())})
    B = frames["centred"]
    Cc = frames["control"]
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
                     "columns": int(known.sum()),
                     "studies": int(pd.Series([c.split("|")[0] for c in cols])[known].nunique())})
    return pd.DataFrame(rows), per_gene


def variance_explained(annotation: pd.DataFrame, runs_root: str = SNAP, decisions: str = DECISIONS,
                       pilot_studies: int | None = None, log=None) -> dict:
    """The bulk stage: QC, condition means, representations (`expression_views`), housekeeping genes and the
    variance each confounder explains per gene in each representation (`variance_table`).

    Returns {"table", "per_gene" (DataFrame genes x "rep:key"), "housekeeping" (CV table), "runs", "conditions",
    "controls", "condition_annotation", "frames" (representation -> kept genes x conditions, housekeeping genes
    included; the scores leave them out), "scales", "stats"}."""
    from . import expression_views as EV
    log = log or (lambda *_a: None)
    M, R = EV.load_runs(runs_root, log=log)
    if pilot_studies:
        keep = R["study"].isin(sorted(R["study"].unique())[:pilot_studies])
        M, R = M.loc[:, keep.to_numpy()], R[keep]
    R = EV.qc(M, R)
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond)
    genes = gf.index[gf["keep"]]
    ctl = EV.control_columns(cond, EV._read(decisions), EV._read(os.path.join(runs_root, "sample_design.tsv")))
    reps = EV.representations(M, R, C, cond, genes, ctl)
    hk = housekeeping_genes(M.loc[genes], R)
    hk_genes = hk.index[hk["housekeeping"]]
    runs = R.index[R["pass"]]
    Ch, _ = EV.condition_means(housekeeping_rescaled(M, R, hk_genes), R.loc[runs])
    eval_genes = genes.difference(hk_genes)
    frames = {"measured": reps["a2"][0], "centred": reps["b"][0], "control": reps["c"][0],
              "housekeeping": Ch.loc[genes]}
    cann = condition_annotation(annotation, R, cond)
    table, per_gene = variance_table({k: F.loc[eval_genes] for k, F in frames.items()}, cann, cond)
    pg = pd.DataFrame({f"{rep}:{key}": v for (rep, key), v in per_gene.items()}, index=eval_genes)
    stats = {"runs": int(len(R)), "runs_pass": int(R["pass"].sum()), "studies": int(R["study"].nunique()),
             "studies_pass": int(R.loc[R["pass"], "study"].nunique()), "conditions": int(len(cond)),
             "genes_kept": int(len(genes)), "genes_evaluated": int(len(eval_genes)),
             "studies_with_control": len(ctl), "columns": {k: int(f.shape[1]) for k, f in frames.items()},
             "housekeeping_genes": list(map(str, hk_genes)),
             "qpcr_reference_cv_rank": {QPCR_REFERENCE[g]: (float(hk.loc[g, "rank"]) if g in hk.index else None)
                                        for g in QPCR_REFERENCE},
             "genes_with_cv": int(hk["cv"].notna().sum())}
    scales = {"centred": list(map(float, reps["b"][1])), "control": list(map(float, reps["c"][1])),
              "measured": list(map(float, reps["a2"][1])),
              "housekeeping": list(map(float, EV._study_scale(Ch.columns, cond)))}
    log(f"variance: {stats['runs_pass']} runs, {stats['conditions']} conditions, {len(eval_genes)} genes")
    return {"table": table, "per_gene": pg, "housekeeping": hk, "runs": R, "conditions": cond, "controls": ctl,
            "condition_annotation": cann, "frames": frames,
            "scales": scales, "stats": stats}


# =========================================================================================== single cell
def _decode(cell):
    d = json.loads(cell)
    if "bytes_hex" in d:
        return bytes.fromhex(d["bytes_hex"]).decode("utf8", "replace")
    return np.frombuffer(bytes.fromhex(d["logical_array_bytes_hex"]), dtype=np.dtype(d["dtype"]))[0].item()


def _axis(ref, sc_root):
    art = ref["original_axis_artifacts"][0]
    base = os.path.join(sc_root, "sparse_axes", art["directory"])
    a = pd.read_parquet(os.path.join(base, "axis.parquet"))
    man = json.load(open(os.path.join(base, "manifest.json")))
    heads = [h.split("#", 1)[1] for h in art["original_headers"]]
    df = pd.DataFrame([[r[0]] + [_decode(x) for x in r[1:]] for r in a.original_fields], columns=heads)
    for k, v in man.get("original_categorical_declarations", {}).items():
        if k in df:
            cats = [bytes.fromhex(x["bytes_hex"]).decode().strip('"') for x in v["values"]["values"]]
            df[k] = [cats[int(c)] if int(c) >= 0 else None for c in df[k]]
    return df


def load_sc(filename: str, sc_root: str = SC) -> tuple:
    """(cells x parasite genes log2(CPM + 1) on ME49 accessions, obs table) of one prepared AnnData layer."""
    cov = json.load(open(os.path.join(sc_root, "coverage.json")))
    rec = next(r for r in cov["results"] if r["source_url"].endswith("/" + filename))
    d = json.load(open(os.path.join(sc_root, "sparse_datasets", rec["file"])))
    obs, var = _axis(d["axis_roles"]["barcodes"], sc_root), _axis(d["axis_roles"]["features"], sc_root)
    art = d["coordinate_artifact"]
    e = pd.read_parquet(os.path.join(sc_root, "sparse_coordinates", art["directory"], art["output_name"]),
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


def cell_variance(X: pd.DataFrame, obs: pd.DataFrame, phase_genes: dict, top_genes: int = SC_TOP_GENES) -> tuple:
    """One single-cell dataset: per-gene adjusted R^2 of every per-cell variable, as measured and after
    regressing out per-cell phase scores (mean z-scored expression of each published phase gene set, >= 5
    genes). Scored on the `top_genes` most variable genes expressed in >= 5 % of cells outside the phase sets.

    Returns ({(representation, variable): Series of r2 by gene}, evaluated genes, phase genes used)."""
    expressed = (X > 0).mean(axis=0) >= 0.05
    X = X.loc[:, expressed]
    X = X.loc[:, ~X.columns.duplicated()]
    Z = (X - X.mean()) / X.std().replace(0, np.nan)
    sets = {ph: [g for g in gl if g in Z.columns] for ph, gl in phase_genes.items()}
    S = pd.DataFrame({ph: Z[g].mean(axis=1) for ph, g in sets.items() if len(g) >= 5}).fillna(0)
    D = np.column_stack([np.ones(len(S)), S.to_numpy()])
    beta, *_ = np.linalg.lstsq(D, X.to_numpy(float), rcond=None)
    Xr = X.to_numpy(float) - D[:, 1:] @ beta[1:]
    used = set(g for gl in sets.values() for g in gl)
    var = X.var(axis=0).to_numpy()
    outside = np.array([g not in used for g in X.columns])
    cut = np.sort(var[outside])[::-1][min(top_genes, outside.sum()) - 1]
    ev = outside & (var >= cut)
    cov = {"cell_cycle": ("cat", obs.get("cell_cycle")),
           "log_depth": ("num", np.log10(pd.to_numeric(obs.get("read_sum"), errors="coerce"))),
           "mapping_rate": ("num", pd.to_numeric(obs.get("percent_mapped"), errors="coerce")),
           "batch": ("cat", obs.get("batch")),
           "dpi": ("cat", obs.get("dpi"))}
    out = {}
    for rep, A in (("measured", X.to_numpy(float)[:, ev]), ("cellcycle_regressed", Xr[:, ev])):
        for key, (kind, x) in cov.items():
            if x is None:
                continue
            out[(rep, key)] = pd.Series(adj_r2(A.T, np.asarray(x), kind), index=X.columns[ev])
    return out, X.columns[ev], used


def singlecell_variance(phase_genes: dict, datasets: dict = SC_DATASETS, sc_root: str = SC, log=None) -> tuple:
    """`cell_variance` on every dataset: (table dataset, representation, confounder, median_r2, cells, genes,
    phase_genes_used; per-gene DataFrame with columns "dataset|representation|variable")."""
    log = log or (lambda *_a: None)
    rows, per_gene = [], {}
    for name, fn in datasets.items():
        X, obs = load_sc(fn, sc_root)
        res, ev, used = cell_variance(X, obs, phase_genes)
        for (rep, key), s in res.items():
            per_gene[(name, rep, key)] = s
            rows.append({"dataset": name, "representation": rep, "confounder": key,
                         "median_r2": float(np.nanmedian(s.to_numpy())), "cells": int(len(X)),
                         "genes": int(len(ev)), "phase_genes_used": int(len(used))})
        log(f"single cell {name}: {len(X)} cells, {len(ev)} genes outside the phase sets")
    pg = pd.concat({f"{d}|{r}|{k}": s for (d, r, k), s in per_gene.items()}, axis=1)
    return pd.DataFrame(rows), pg


def phase_gene_sets(nodes: pd.DataFrame) -> dict:
    """{phase: genes} of the published cell-cycle phase (node column cellcycle_phase)."""
    return nodes.dropna(subset=["cellcycle_phase"]).groupby("cellcycle_phase")["gene_id"].apply(list).to_dict()


# =========================================================================================== known biology
def known_biology(nodes: pd.DataFrame, frames: dict, scales: dict, seeds: int = 3, rows: list | None = None,
                  n_null: int = 30, on_row=None, log=None) -> list:
    """Each representation clustered alone (`cluster_all`, its RNA-seq views only) and the `known_sets` positive
    controls (cell-cycle sets left out) kept together over the size-matched null, per seed.

    frames / scales: the "measured", "centred", "control", "housekeeping" frames and study scales of
    `variance_explained`. rows: rows already done (resume); on_row(rows) is called after each clustering."""
    from . import cluster_all as CA
    from . import expression_views as EV
    from . import known_sets as KS
    log = log or (lambda *_a: None)
    ids = nodes["gene_id"].astype(str).to_numpy()
    sets = {k: v for k, v in KS.positive_controls(nodes).items() if not k.startswith("cell-cycle")}
    rows = list(rows or [])
    done = {(r["representation"], r["seed"]) for r in rows}
    for seed in range(seeds):
        for rep, vv in BIOLOGY_VIEWS.items():
            if (rep, seed) in done:
                continue
            extras = {v: EV.as_view(frames[f], scales[f], ids) for v, f in vv.items()}
            w = {"transcript": 0.0, **{v: 2.0 for v in vv}}
            t = time.time()
            r = CA.cluster_all(nodes, views=list(vv), weights=w, extras=extras, exclude=set(), labels={},
                               seed=seed, min_cover=0.0, expression=())
            for c in KS.control_scores(r.partition, sets, n_null=n_null, seed=seed):
                rows.append({"representation": rep, "seed": seed, **c})
            log(f"biology {rep} seed {seed}: {len(np.unique(r.partition[r.partition >= 0]))} clusters "
                f"({time.time() - t:.0f}s)")
            if on_row:
                on_row(rows)
    return rows


# =========================================================================================== figure numbers
def figure_tables(V: pd.DataFrame, PG: pd.DataFrame, SV: pd.DataFrame, SPG: pd.DataFrame, BIO: pd.DataFrame,
                  ann: pd.DataFrame, label_f1: pd.DataFrame | None = None) -> dict:
    """Every number the confounder supplement shows, from the stage outputs.

    A: confounders x representations, median per-gene variance explained (%), bulk and single cell (median
    over datasets); coverage: runs / studies / conditions behind each confounder; B: the three confounders
    explaining most as measured, each with the representation removing most of it (lowest median; ties to the
    earlier representation) and their per-gene values; C: per-gene variance explained by phase, as measured and
    regressed, per dataset; D: known sets kept together (fold over null, mean over seeds) per representation and
    the shuffled-genes reference; E: label-benchmark F1 per label for each RNA-seq normalisation (label_f1 =
    label_benchmark f1_per_label_long.csv), with (median, mean, n)."""
    conf_name = {k: n for k, n, _ in CONFOUNDERS}
    rep_name = dict(REPS)
    confs = [k for k, _n, _k in CONFOUNDERS]
    reps = [k for k, _n in REPS]
    A = 100 * V.pivot(index="confounder", columns="representation", values="median_r2").reindex(index=confs,
                                                                                               columns=reps)
    A.index = [conf_name[k] for k in A.index]
    A.columns = [rep_name[k] for k in A.columns]
    scA = (100 * SV.groupby(["confounder", "representation"])["median_r2"].median().unstack()
           .reindex(index=[k for k, _ in SC_CONF], columns=[k for k, _ in SC_REPS]))
    scA.index = [n for _k, n in SC_CONF]
    scA.columns = [n for _k, n in SC_REPS]
    m = V[V["representation"] == "measured"].set_index("confounder")
    cover = pd.DataFrame({"confounder": [conf_name[k] for k in confs],
                          "runs_annotated": [int(ann[k].notna().sum()) if k in ann else int(len(ann)) for k in confs],
                          "studies_annotated_all_runs": [int(ann.dropna(subset=[k])["study"].nunique()) if k in ann
                                                         else int(ann["study"].nunique()) for k in confs],
                          "conditions_scored": [int(m.loc[k, "columns"]) for k in confs],
                          "studies_scored": [int(m.loc[k, "studies"]) for k in confs],
                          "levels": [m.loc[k, "levels"] for k in confs]})
    big = list(A["As measured"].sort_values(ascending=False).index[:3])
    keys = {conf_name[k]: k for k in confs}
    B, ticks = [], []
    for name in big:
        k = keys[name]
        cand = V[(V["confounder"] == k) & (V["representation"] != "measured")].copy()
        cand["order"] = cand["representation"].map({r: i for i, (r, _n) in enumerate(REPS)})
        best = cand.sort_values(["median_r2", "order"]).iloc[0]["representation"]
        for rep in ("measured", best):
            B.append(pd.DataFrame({"confounder": name, "representation": rep_name[rep],
                                   "variance_pct": 100 * PG[f"{rep}:{k}"].dropna().to_numpy()}))
        ticks.append((name, rep_name[best]))
    C = []
    for ds in SC_DATASETS:
        for rep, _n in SC_REPS:
            C.append(pd.DataFrame({"dataset": ds, "representation": dict(SC_REPS)[rep],
                                   "variance_pct": 100 * SPG[f"{ds}|{rep}|cell_cycle"].dropna().to_numpy()}))
    bio = BIO.groupby(["control", "representation"])["ratio"].mean().unstack()
    shuf = BIO.groupby("control")["shuffled_ratio"].mean()
    order = [k for k in SET_SHORT if k in bio.index]
    D = bio.reindex(index=order, columns=reps)
    D.columns = [rep_name[c] for c in D.columns]
    D["Shuffled genes (ref.)"] = shuf.reindex(order)
    D.index = [SET_SHORT[k] for k in D.index]
    out = {"A": A, "A_singlecell": scA, "coverage": cover, "B": pd.concat(B, ignore_index=True), "B_biggest": big,
           "B_best": ticks, "C": pd.concat(C, ignore_index=True), "D": D}
    if label_f1 is not None:
        LB = label_f1.groupby(["method", "label"])["f1"].mean().reset_index()
        E = pd.DataFrame([{"representation": n, "label": lab, "f1": f} for _k, mth, n in NORM_E
                          for lab, f in LB[LB["method"] == mth][["label", "f1"]].itertuples(index=False)])
        out["E"] = E
        out["E_stats"] = {n: (float(np.median(g["f1"])), float(np.mean(g["f1"])), int(len(g)))
                          for n, g in ((n, E[E["representation"] == n]) for _k, _m, n in NORM_E)}
    return out
