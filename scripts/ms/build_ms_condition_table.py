"""Per-condition protein abundance for admitted uniform-MS projects, from the CURATED sample designs (instruction 104).

Conditions come from parascape/data/ms_uniform/ms_curated_files.tsv (each raw file's condition, curated from the
PRIDE description, SDRF and file names; 2026-11-28: replaces the uncurated PRIDE SDRF reading, which let in
projects whose values measure enrichment, not abundance). Only projects curated as abundance-meaningful and
admitted to ms_project_abundance are used. Writes parascape/data/ms_uniform/ms_condition_abundance.parquet, long
form: gene_id, project, condition, files, mean_log2 (mean of the median-centred log2 Top3 over the condition's
raw files), and ms_condition_designs.tsv (one row per project x instrument x condition).

    python scripts/ms/build_ms_condition_table.py
"""
from __future__ import annotations

import glob
import os
import re
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import ms_genes as M  # noqa: E402

OMICS = "/nas_mnt/carruthers/Einar/parascape_omics"


def stem(name) -> str:
    return re.sub(r"\.(mzML\.gz|mzML|raw|RAW|d|wiff|mgf)$", "", os.path.basename(str(name)))


def main() -> int:
    D0 = os.path.join(ROOT, "parascape", "data", M.TABLE_DIR)
    adm = pd.read_csv(os.path.join(D0, M.PROJECTS_TSV), sep="\t")
    admitted = {str(x).split("_")[0] for x in adm.loc[adm["admitted"], "project"]}
    proj = pd.read_csv(os.path.join(D0, "ms_curated_projects.tsv"), sep="\t")
    meaningful = set(proj.loc[proj["abundance_meaningful"].astype(str) == "True", "project"])
    files = pd.read_csv(os.path.join(D0, "ms_curated_files.tsv"), sep="\t").fillna("")
    long, designs = [], []
    for p in sorted(admitted & meaningful):
        cond_of = {stem(r): c for r, c in zip(files.loc[files.project == p, "raw_file"],
                                              files.loc[files.project == p, "condition"]) if c}
        for gp in sorted(glob.glob(os.path.join(OMICS, "prepared_ms_genes", p, "sage_*", "genes.parquet"))):
            G = pd.read_parquet(gp)
            groups: dict = {}
            for c in G.columns:
                if stem(c) in cond_of:
                    groups.setdefault(cond_of[stem(c)], []).append(c)
            for cond, cols in groups.items():
                v = G[cols].mean(axis=1, skipna=True).dropna()
                long.append(pd.DataFrame({"gene_id": v.index, "project": p, "condition": cond,
                                          "files": len(cols), "mean_log2": v.to_numpy("float32")}))
                designs.append({"project": p, "instrument": os.path.basename(os.path.dirname(gp)),
                                "condition": cond, "files": len(cols), "design_source": "ms_curated_files.tsv"})
    L = pd.concat(long, ignore_index=True)
    L.to_parquet(os.path.join(D0, "ms_condition_abundance.parquet"), index=False)
    D = pd.DataFrame(designs)
    D.to_csv(os.path.join(D0, "ms_condition_designs.tsv"), sep="\t", index=False)
    print(f"{D['project'].nunique()} projects, {len(D)} conditions, {L['gene_id'].nunique():,} genes, {len(L):,} values")
    print(D.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
