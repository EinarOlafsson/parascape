"""Proteome-wide short-linear-motif (SLiM) scan for Toxoplasma gondii ME49.

Every ELM class regex (http://elm.eu.org/elms/elms_index.tsv; LIG, DOC, DEG, MOD,
CLV, TRG) is run over every protein, with overlapping matches (lookahead). On top of
ELM we add apicomplexan signals ELM lacks (``CUSTOM_CLASSES`` below), each with its
literature regex and reference. ELM motifs are short and many match by chance, so
every class also gets the hits expected in a once-shuffled copy of each protein
(seed 0, same composition) and an observed/expected ratio. Nothing is filtered on it.

Outputs (under ``site_labels/``): motif_hits.parquet, motif_genes.parquet,
motif_classes.json, README.md.  Positions are 1-based, end inclusive.
"""
from __future__ import annotations

import csv
import datetime as _dt
import io
import json
import re
import shutil
import sys
import urllib.request
from pathlib import Path

import numpy as np

ELM_URL = "http://elm.eu.org/elms/elms_index.tsv"
ELM_CLASS_URL = "http://elm.eu.org/elms/{}"
SITE_LABELS = Path("/media/carruthers/mnt2/parascape/site_labels")
ELM_DIR = SITE_LABELS / "elm"
NODES = Path("/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet")

# ESCRT / late-domain family, kept clearly named. In the ELM table these are the
# LYPxL classes (ALIX), LIG_PTAP_UEV_1 (.P[TS]AP. = PTAP and PSAP, TSG101 UEV) and
# LIG_WW_1 (PP.Y = PPxY, Nedd4-family WW). Our own ESCRT_LATE_* classes below give the
# bare late-domain cores explicitly.
ESCRT_ELM_IDS = {"LIG_PTAP_UEV_1", "LIG_WW_1"}
ESCRT_ELM_PREFIXES = ("LIG_LYPXL", "ESCRT_LATE_")
FFAT_PREFIX = "TRG_ER_FFAT"

# Own classes. Positions use the whole protein; "window" is applied by ``scan_custom``.
# SP-dependent classes only fire when the gene has a signal peptide (has_signal_peptide).
CUSTOM_CLASSES = [
    dict(id="ESCRT_LATE_PTAP_PSAP", name="ESCRT late domain P(T/S)AP",
         description="Core of the TSG101-UEV binding late-domain motif (PTAP and PSAP).",
         regex=r"P[TS]AP", source="VerPlank et al. 2001 PNAS 98:7724-7729; "
                                  "Votteler & Sundquist 2013 Cell Host Microbe 14:232-241",
         requires_sp=False, window=None),
    dict(id="ESCRT_LATE_YPxL", name="ESCRT late domain (L)YPxL (ALIX binding)",
         description="Core YPxL / LYPxL ALIX-binding late-domain motif.",
         regex=r"L?YP.L", source="Strack et al. 2003 Cell 114:689-699; "
                                 "Votteler & Sundquist 2013 Cell Host Microbe 14:232-241",
         requires_sp=False, window=None),
    dict(id="ESCRT_LATE_PPxY", name="ESCRT late domain PPxY (Nedd4-family WW binding)",
         description="Core PPxY late-domain motif.",
         regex=r"PP.Y", source="Kikonyogo et al. 2001 PNAS 98:11199-11204; "
                               "Votteler & Sundquist 2013 Cell Host Microbe 14:232-241",
         requires_sp=False, window=None),
    dict(id="APICO_PEXEL_RxLxEQD", name="PEXEL (RxLxE/Q/D) after signal peptide",
         description="Plasmodium export element, Marti 2004 / Hiller 2004: R-x-L-x-[EQD] "
                     "downstream of a signal peptide (window 10-120 aa). Heuristic window; "
                     "signal peptide from the has_signal_peptide column.",
         regex=r"R.L.[EQD]", source="Marti et al. 2004 Science doi:10.1126/science.1092400; "
                                    "Hiller et al. 2004 Science doi:10.1126/science.1093423",
         requires_sp=True, window=(10, 120)),
    dict(id="APICO_TEXEL_RRLxx", name="TEXEL (RRLxx) after signal peptide",
         description="Toxoplasma export element, RRL-x-x, cleaved by ASP5 (Coffey 2015; "
                     "Hammoudi 2015), downstream of a signal peptide (window 10-120 aa).",
         regex=r"RRL..", source="Coffey et al. 2015 eLife doi:10.7554/eLife.10809; "
                                "Hammoudi et al. 2015 PLoS Pathog doi:10.1371/journal.ppat.1005211",
         requires_sp=True, window=(10, 120)),
    dict(id="APICO_ER_RETENTION_KHDEL", name="ER retention C-terminal (K/H)DEL or SDEL",
         description="C-terminal ER-retrieval signal (K/H)DEL; SDEL is the Plasmodium/"
                     "apicomplexan variant. Anchored to the protein C-terminus.",
         regex=r"(?:[KH]DEL|SDEL)$", source="Munro & Pelham 1987 Cell 48:899-907; "
                                            "Raykhel et al. 2007 J Cell Biol doi:10.1083/jcb.200703178",
         requires_sp=False, window=None),
    dict(id="APICO_GPI_CTERM_HEURISTIC", name="GPI-anchor C-terminal signal (heuristic)",
         description="HEURISTIC, not a validated predictor: signal peptide present, <=1 predicted "
                     "TM, and the last 22 residues are >=60% hydrophobic with no K/R/D/E in the "
                     "last 15. Modelled on the omega-site-downstream hydrophobic tail of "
                     "GPI-anchored SAG1-family proteins.",
         regex="(function)", source="Eisenhaber et al. 1998 J Mol Biol 292:741-758 "
                                    "(GPI signal architecture); heuristic implementation here",
         requires_sp=True, window=None),
]
# Mitochondrial / apicoplast bipartite leaders are NOT scanned: nodes.parquet has no
# predictor column for them (surface_apicoplast_* / surface_mitochondrion_* are experimental
# proteomics, not sequence predictions), and we do not invent one.

_HYDROPHOBIC = set("AILMFVWC")


def parse_elm_table(text: str) -> list[dict]:
    """Parse the ELM class TSV (comment lines start with '#'; first non-comment is the header)."""
    lines = [l for l in text.splitlines() if l.strip() and not l.startswith("#")]
    rows = list(csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t", quotechar='"'))
    out = []
    for r in rows:
        out.append(dict(
            id=r["ELMIdentifier"], accession=r["Accession"], name=r["FunctionalSiteName"],
            description=r["Description"], regex=r["Regex"],
            elm_probability=float(r["Probability"]) if r.get("Probability") else None,
            elm_instances=int(r["#Instances"]) if r.get("#Instances") else None,
            source="ELM", url=ELM_CLASS_URL.format(r["ELMIdentifier"])))
    return out


def load_elm_table(cache_dir: Path = ELM_DIR) -> tuple[list[dict], str]:
    """Return (classes, download_date). Downloads once, then reuses the dated cache."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cached = sorted(cache_dir.glob("elms_index_*.tsv"))
    if not cached:
        data = urllib.request.urlopen(ELM_URL, timeout=120).read().decode("utf-8")
        date = _dt.date.today().isoformat()
        (cache_dir / f"elms_index_{date}.tsv").write_text(data)
        cached = [cache_dir / f"elms_index_{date}.tsv"]
    path = cached[-1]
    date = path.stem.split("_")[-1]
    return parse_elm_table(path.read_text()), date


def compile_elm(classes: list[dict]):
    """Compile each regex inside a lookahead so overlapping matches are all found."""
    ok, bad = [], []
    for c in classes:
        try:
            ok.append((c, re.compile("(?=(" + c["regex"] + "))")))
        except re.error as e:
            bad.append((c["id"], str(e)))
    return ok, bad


def scan_elm(seq: str, compiled) -> list[tuple]:
    """All (class_id, start, end, matched) hits, 1-based inclusive, overlaps included."""
    hits = []
    for c, rx in compiled:
        for m in rx.finditer(seq):
            s = m.group(1)
            hits.append((c["id"], m.start() + 1, m.start() + len(s), s))
    return hits


def _gpi_hit(seq: str, has_sp: bool, n_tm) -> list[tuple]:
    if not has_sp or len(seq) < 60 or (n_tm is not None and n_tm > 1):
        return []
    tail = seq[-22:]
    frac = sum(a in _HYDROPHOBIC for a in tail) / 22.0
    if frac >= 0.6 and not any(a in "KRDE" for a in seq[-15:]):
        return [("APICO_GPI_CTERM_HEURISTIC", len(seq) - 21, len(seq), tail)]
    return []


def scan_custom(seq: str, has_sp: bool, n_tm=None) -> list[tuple]:
    """Hits of the apicomplexan classes ELM lacks (`CUSTOM_CLASSES`) as (class id, start, end, match), 1-based.

    Classes that need a signal peptide are skipped without one; a class with a `window` only counts a
    match starting inside it; the GPI anchor is a C-terminal heuristic rather than a regex.
    """
    hits = []
    for c in CUSTOM_CLASSES:
        if c["id"] == "APICO_GPI_CTERM_HEURISTIC":
            hits += _gpi_hit(seq, has_sp, n_tm)
            continue
        if c["requires_sp"] and not has_sp:
            continue
        for m in re.finditer("(?=(" + c["regex"] + "))", seq):
            s, e = m.start() + 1, m.start() + len(m.group(1))
            if c["window"] and not (c["window"][0] <= s <= c["window"][1]):
                continue
            hits.append((c["id"], s, e, m.group(1)))
    return hits


def is_escrt(class_id: str) -> bool:
    """True for the ELM classes that bind the ESCRT machinery (the ids in `ESCRT_ELM_IDS` or with an ESCRT prefix)."""
    return class_id in ESCRT_ELM_IDS or class_id.startswith(ESCRT_ELM_PREFIXES)


def shuffled(seq: str, rng) -> str:
    """The sequence with its residues permuted (same composition): the null each class's expected hits come from."""
    a = np.array(list(seq))
    return "".join(a[rng.permutation(len(a))])


def run(out_dir: Path = SITE_LABELS, nodes: Path = NODES) -> dict:
    """Scan every protein in `nodes`, write the hit, per-gene and per-class tables into `out_dir`, return a summary.

    Each protein is also scanned once shuffled (seed 0) to give every class its expected hits and an
    observed/expected ratio. Downloads the ELM class table on first use (cached in `ELM_DIR`).
    """
    import pandas as pd
    from collections import Counter
    df = pd.read_parquet(nodes, columns=["gene_id", "sequence", "has_signal_peptide", "n_tm"])
    df = df.sort_values("gene_id").reset_index(drop=True)
    elm, date = load_elm_table()
    compiled, bad = compile_elm(elm)
    meta = {c["id"]: c for c in elm}
    for c in CUSTOM_CLASSES:
        meta[c["id"]] = dict(c, source=c["source"], url=None)
    rows, null_n = [], Counter()
    rng = np.random.default_rng(0)
    for g, seq, sp, ntm in zip(df.gene_id, df.sequence, df.has_signal_peptide, df.n_tm):
        seq = seq.rstrip("*").upper()
        sp = bool(sp)
        for h in scan_elm(seq, compiled) + scan_custom(seq, sp, ntm):
            rows.append((g, *h))
        sh = shuffled(seq, rng)
        for h in scan_elm(sh, compiled) + scan_custom(sh, sp, ntm):
            null_n[h[0]] += 1
    hits = pd.DataFrame(rows, columns=["gene_id", "motif_id", "start", "end", "matched"])
    hits["motif_name"] = hits.motif_id.map(lambda i: meta[i]["name"])
    hits["description"] = hits.motif_id.map(lambda i: meta[i]["description"])
    hits["is_escrt"] = hits.motif_id.map(is_escrt)
    hits["is_ffat"] = hits.motif_id.str.startswith(FFAT_PREFIX)
    genes = hits.groupby(["gene_id", "motif_id"]).size().rename("n_hits").reset_index()
    obs = hits.motif_id.value_counts()
    ngenes = hits.groupby("motif_id").gene_id.nunique()
    classes = []
    for cid, c in meta.items():
        o, e = int(obs.get(cid, 0)), int(null_n.get(cid, 0))
        classes.append(dict(
            id=cid, name=c["name"], description=c["description"], regex=c["regex"],
            source=c["source"], url=c.get("url"), accession=c.get("accession"),
            family=("ESCRT_late_domain" if is_escrt(cid) else "FFAT" if cid.startswith(FFAT_PREFIX) else None),
            observed_hits=o, observed_genes=int(ngenes.get(cid, 0)),
            expected_hits_shuffled=e,
            obs_over_exp=(o / e) if e else None,
            obs_over_exp_pseudocount=(o + 1) / (e + 1),
            null="one shuffle per protein, numpy default_rng(0), proteins sorted by gene_id"))
    out_dir.mkdir(parents=True, exist_ok=True)
    hits.to_parquet(out_dir / "motif_hits.parquet", index=False)
    genes.to_parquet(out_dir / "motif_genes.parquet", index=False)
    (out_dir / "motif_classes.json").write_text(json.dumps(classes, indent=1))
    summ = dict(
        classes_scanned=len(compiled) + len(CUSTOM_CLASSES), regex_failed=bad, elm_date=date,
        classes_hit=int((obs > 0).sum()), genes_hit=int(hits.gene_id.nunique()),
        total_hits=len(hits), proteins=len(df),
        escrt_hits=int(hits.is_escrt.sum()), escrt_genes=int(hits[hits.is_escrt].gene_id.nunique()),
        ffat_hits=int(hits.is_ffat.sum()), ffat_genes=int(hits[hits.is_ffat].gene_id.nunique()),
        kdel_hits=int((hits.motif_id == "APICO_ER_RETENTION_KHDEL").sum()))
    (out_dir / "README.md").write_text(
        "# Toxoplasma ME49 short linear motifs\n\n"
        f"Protein sequences: `sequence` column of {nodes} (one annotated ME49 protein per gene).\n"
        f"ELM class table downloaded {date} from {ELM_URL} (cached in elm/). Generated by "
        "`parascape/motifs.py`. Positions 1-based, end inclusive; overlapping matches kept.\n\n"
        + "\n".join(f"- {k}: {v}" for k, v in summ.items()) +
        "\n\nFiles: motif_hits.parquet (long), motif_genes.parquet (gene_id, motif_id, n_hits), "
        "motif_classes.json (with shuffled-null expected hits and obs/exp; not used to filter). "
        "Mitochondrial/apicoplast leaders are not scanned (no predictor column exists). "
        "The GPI class is a heuristic.\n")
    return summ


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
