#!/usr/bin/env python3
"""Positive controls for colour-space (AB SOLiD) quantifications, before they are trusted (2026-12-10).

Each check compares per-gene values of colour-space runs (scripts/colour_space_quant.py, read straight from the
store) with base-space salmon runs of the same strain / stage already in the RNA snapshot, against a gene-shuffled
baseline (the same comparison with the base-space gene labels permuted):

  * profile: Spearman rho of mean log2(TPM + 1) over genes, and fold_top10 -- the share of the colour-space top 10 %
    genes that are also in the base-space top 10 %, over the same share after shuffling;
  * contrast: Spearman rho of log2 fold changes (e.g. pH 8.2 / pH 7.x) between the two platforms, fold_top10 of the
    most-induced 10 %;
  * markers: log2 fold change pH 8 / pH 7 of the bradyzoite markers BAG1, LDH2, ENO1, SRS9 (must go up);
  * mapping rates from each run's done.json.

    python colour_space_control.py --out DIR [--snapshot SNAPSHOT_RNA_DIR] [--root NAS]
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from parascape import expression_contrast as X

NAS = "/nas_mnt/carruthers/Einar/parascape_omics"
REF = "ME49_host"
MARKERS = {"BAG1": "TGME49_259020", "LDH2": "TGME49_291040", "ENO1": "TGME49_268860", "SRS9": "TGME49_320190"}
SHUFFLES = 1000

#: Colour-space groups (study, run sample titles matched by prefix) and their base-space comparators
#: (study in the snapshot, sample titles matched by regular expression).
PROFILES = [
    # RH tachyzoites: PRJNA257998 RH pH 7 against GSE159515 RH tachyzoites (RH.Tz.A/B) and GSE217226 RH controls
    ("RH tachyzoite (pH 7) vs GSE159515 RH tachyzoite", "PRJNA257998", r"^RH_pH7", "GSE159515", r"RH\.Tz"),
    ("RH tachyzoite (pH 7) vs GSE217226 RH control", "PRJNA257998", r"^RH_pH7", "GSE217226", r"RH_control"),
    ("PLK tachyzoite (pH 7) vs PRJNA819218 Pru pH 7.4", "PRJNA257998", r"^PLK_pH7", "PRJNA819218", r"^Pru_\d_pH7\.4"),
    ("CZ tachyzoite vs PRJNA819218 Pru pH 7.4", "PRJEB7935", r"tachyzoite", "PRJNA819218", r"^Pru_\d_pH7\.4"),
]
CONTRASTS = [
    # alkaline bradyzoite switch, same direction on both platforms: pH 8.x / pH 7.x
    ("RH pH 8 / pH 7 vs Pru pH 8.2 / 7.4 (PRJNA819218)", "PRJNA257998", r"^RH_pH7", r"^RH_pH8",
     "PRJNA819218", r"^Pru_\d_pH7\.4", r"^Pru_\d_pH8\.2"),
    ("PLK pH 8 / pH 7 vs Pru pH 8.2 / 7.4 (PRJNA819218)", "PRJNA257998", r"^PLK_pH7", r"^PLK_pH8",
     "PRJNA819218", r"^Pru_\d_pH7\.4", r"^Pru_\d_pH8\.2"),
    ("CTG pH 8 / pH 7 vs Pru pH 8.2 / 7.4 (PRJNA819218)", "PRJNA257998", r"^CTG_pH7", r"^CTG_pH8",
     "PRJNA819218", r"^Pru_\d_pH7\.4", r"^Pru_\d_pH8\.2"),
    ("RH pH 8 / pH 7 vs ME49 pH 8.2 / 7.0 (GSE208647)", "PRJNA257998", r"^RH_pH7", r"^RH_pH8",
     "GSE208647", r"pH7\.0", r"pH8\.2"),
    # merozoite programme: CZ merozoite / tachyzoite against AP2XII-1 depletion (merozoite genes on), 60 h / 0 h
    ("CZ merozoite / tachyzoite vs AP2XII-1 iKD +IAA 60h / 0h (GSE228580)", "PRJEB7935", r"tachyzoite",
     r"merozoite", "GSE228580", r"IAA 0h", r"IAA 60h"),
]


def colour_matrix(study: str, root: str):
    """TPM (genes x runs) and samples of a study's colour-space runs, from the store."""
    _c, tpm, _l, samples = X.matrices(study, "salmon", REF, root)
    keep = samples[samples.get("quantifier", pd.Series(index=samples.index, dtype=object)) == X.COLOUR_SPACE]
    return tpm[keep.run_accession.tolist()], keep


def base_matrix(study: str, snapshot: str):
    _c, tpm, _l, samples = X.load(study, "salmon", REF, snapshot, own_strain=False)
    return tpm, samples


def pick(tpm, samples, pattern):
    runs = samples[samples.sample_title.astype(str).str.contains(pattern, regex=True)].run_accession.tolist()
    runs = [r for r in runs if r in tpm.columns]
    return tpm[runs], runs


def _top_overlap(a: pd.Series, b: pd.Series, frac: float = 0.10) -> float:
    k = max(1, int(round(len(a) * frac)))
    return len(set(a.nlargest(k).index) & set(b.nlargest(k).index)) / k


def compare(a: pd.Series, b: pd.Series, rng) -> dict:
    """Spearman rho and top-10 % overlap of two per-gene series, each against a gene-shuffled baseline."""
    genes = a.index.intersection(b.index)
    a, b = a[genes], b[genes]
    rho = float(spearmanr(a, b).correlation)
    top = _top_overlap(a, b)
    null_rho, null_top = [], []
    values = b.to_numpy()
    for _ in range(SHUFFLES):
        s = pd.Series(rng.permutation(values), index=genes)
        null_rho.append(spearmanr(a, s).correlation)
        null_top.append(_top_overlap(a, s))
    null_rho, null_top = np.array(null_rho), np.array(null_top)
    return {"genes": len(genes), "rho": round(rho, 4), "rho_shuffled_mean": round(float(null_rho.mean()), 4),
            "rho_shuffled_q975": round(float(np.quantile(null_rho, 0.975)), 4),
            "rho_percentile": round(float((null_rho < rho).mean() * 100), 2),
            "top10_overlap": round(top, 4), "top10_shuffled_mean": round(float(null_top.mean()), 4),
            "fold_top10": round(top / null_top.mean(), 2) if null_top.mean() else None}


def log_mean(tpm: pd.DataFrame) -> pd.Series:
    return np.log2(tpm.fillna(0) + 1).mean(axis=1)


def expressed(*series, floor: float = 1.0):
    """Genes with mean TPM >= floor (log2 >= 1) in at least one of the series."""
    idx = series[0].index
    for s in series[1:]:
        idx = idx.intersection(s.index)
    keep = np.zeros(len(idx), bool)
    for s in series:
        keep |= (s[idx] >= np.log2(floor + 1)).to_numpy()
    return idx[keep]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", default=NAS)
    ap.add_argument("--snapshot", default=os.path.join(NAS, "app_snapshots", "current"))
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261210)
    report = {"reference": REF, "snapshot": os.path.realpath(args.snapshot), "shuffles": SHUFFLES,
              "profiles": [], "contrasts": [], "markers": [], "mapping": []}
    colour = {}
    for study in sorted({p[1] for p in PROFILES} | {c[1] for c in CONTRASTS}):
        try:
            colour[study] = colour_matrix(study, args.root)
        except ValueError as e:
            print(f"{study}: {e}", flush=True)
    for study, (_tpm, samples) in colour.items():
        for row in samples.itertuples():
            done = json.loads((Path(args.root) / "rnaseq" / study / row.run_accession / "done.json").read_text())
            for ref, m in done.get("mapping", {}).items():
                report["mapping"].append({"study": study, "run": row.run_accession, "sample": row.sample_title,
                                          "reference": ref, "reads": m["reads"], "aligned": m["aligned"],
                                          "rate": m["rate"], "host_share": getattr(row, "host_share", None)
                                          if ref == REF else None})
    base_cache = {}

    def base(study):
        if study not in base_cache:
            base_cache[study] = base_matrix(study, args.snapshot)
        return base_cache[study]

    for label, cs_study, cs_pat, b_study, b_pat in PROFILES:
        if cs_study not in colour:
            continue
        a, a_runs = pick(*colour[cs_study], cs_pat)
        b, b_runs = pick(*base(b_study), b_pat)
        if not a_runs or not b_runs:
            continue
        la, lb = log_mean(a), log_mean(b)
        genes = expressed(la, lb)
        report["profiles"].append({"check": label, "colour_runs": a_runs, "base_runs": b_runs,
                                   **compare(la[genes], lb[genes], rng)})
    for label, cs_study, cs_a, cs_b, b_study, b_a, b_b in CONTRASTS:
        if cs_study not in colour:
            continue
        a0, r0 = pick(*colour[cs_study], cs_a)
        a1, r1 = pick(*colour[cs_study], cs_b)
        b0, s0 = pick(*base(b_study), b_a)
        b1, s1 = pick(*base(b_study), b_b)
        if not (r0 and r1 and s0 and s1):
            continue
        genes = expressed(log_mean(a0), log_mean(a1), log_mean(b0), log_mean(b1))
        lfc_cs = (log_mean(a1) - log_mean(a0))[genes]
        lfc_b = (log_mean(b1) - log_mean(b0))[genes]
        report["contrasts"].append({"check": label, "colour_runs": [r0, r1], "base_runs": [s0, s1],
                                    **compare(lfc_cs, lfc_b, rng)})
    if "PRJNA257998" in colour:
        tpm, samples = colour["PRJNA257998"]
        for strain in ("RH", "PLK", "CTG"):
            p7, r7 = pick(tpm, samples, rf"^{strain}_pH7")
            p8, r8 = pick(tpm, samples, rf"^{strain}_pH8")
            if not (r7 and r8):
                continue
            for name, gene in MARKERS.items():
                if gene in tpm.index:
                    m7, m8 = float(p7.loc[gene].mean()), float(p8.loc[gene].mean())
                    report["markers"].append({"strain": strain, "marker": name, "gene": gene,
                                              "tpm_pH7": round(m7, 2), "tpm_pH8": round(m8, 2),
                                              "log2fc": round(float(np.log2((m8 + 1) / (m7 + 1))), 3),
                                              "up": m8 > m7, "runs_pH7": len(r7), "runs_pH8": len(r8)})
    (out / "colour_space_control.json").write_text(json.dumps(report, indent=2) + "\n")
    for key in ("profiles", "contrasts", "markers", "mapping"):
        if report[key]:
            pd.DataFrame(report[key]).to_csv(out / f"{key}.tsv", sep="\t", index=False)
    print(json.dumps({k: report[k] for k in ("profiles", "contrasts", "markers")}, indent=1), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
