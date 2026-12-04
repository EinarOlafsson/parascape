"""Einar's ESCRT-recruitment CRISPR screen as a ParaScape FEATURE (gene level, permutation regression).

Einar, 2026-12-04: "make sure you include my crispr screen maxvit coefficients and xgboost coefficients" and
"use the results from the permutation analysis not OLS". The screen is a measurement, so it is a feature
(gene card, colour gradient), not a label.

Source: Data S12 of the EAF1 submission (version_3/submit/supplementary_data/Data_S12_permutation_regression.xlsx):
exact 2,000,000-permutation within-plate Freedman-Lane regression, gene level, for the XGBoost and the MaxViT
classifier (sheets XGB_gene_primary, MaxViT_gene_primary). Per gene: the standardised marginal effect
(effect_estimate), its BH q value and whether it is a primary gene hit. Screen gene ids are GT1 numbers; they are
mapped to ME49 through ToxoDB syntenic orthologs (site_labels/tg_strain_orthologs.tsv), falling back to the same
number only where ME49 has that gene id and no syntenic GT1 ortholog says otherwise.

    python scripts/site/escrt_screen_feature.py --out /media/carruthers/mnt2/parascape/site_features
"""
from __future__ import annotations

import argparse
import json
import os

import pandas as pd

S12 = ("/media/carruthers/mnt3/claude/toxoplasma_projects/manuscript/version_3/submit/supplementary_data/"
       "Data_S12_permutation_regression.xlsx")
ORTHO = "/media/carruthers/mnt2/parascape/site_labels/tg_strain_orthologs.tsv"
NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"


def gt1_to_me49() -> dict:
    o = pd.read_csv(ORTHO, sep="\t", usecols=[0, 2, 8], header=0)
    o.columns = ["me49", "orth", "syntenic"]
    o = o[o["orth"].astype(str).str.startswith("TGGT1_")]
    o = o.sort_values("syntenic", ascending=False)          # 'yes' before 'no'
    m = {}
    for r in o.itertuples():
        m.setdefault(r.orth, r.me49)
    return m


def read_model(sheet: str, prefix: str, ids: set, mp: dict) -> pd.DataFrame:
    d = pd.read_excel(S12, sheet_name=sheet)
    gt1 = "TGGT1_" + d["gene"].astype(str)
    me = gt1.map(mp)
    same = "TGME49_" + d["gene"].astype(str)
    me = me.where(me.notna(), same.where(same.isin(ids)))
    return pd.DataFrame({"gene_id": me, f"{prefix}_effect": d["effect_estimate"].astype(float),
                         f"{prefix}_q": d["bh_q_value"].astype(float),
                         f"{prefix}_hit": d["primary_gene_hit"].astype(bool),
                         f"{prefix}_wells": d["support_wells"]}).dropna(subset=["gene_id"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    ids = set(pd.read_parquet(NODES, columns=["gene_id"])["gene_id"].astype(str))
    mp = gt1_to_me49()
    x = read_model("XGB_gene_primary", "escrt_xgb", ids, mp)
    m = read_model("MaxViT_gene_primary", "escrt_maxvit", ids, mp)
    t = x.merge(m, on="gene_id", how="outer").drop_duplicates("gene_id")
    t.to_parquet(os.path.join(a.out, "escrt_screen.parquet"), index=False)
    side = {"name": "ESCRT recruitment screen (TSG101 at the vacuole), permutation regression",
            "kind": "feature", "status": "unpublished (bioRxiv)",
            "source": {"citation": "Olafsson EB et al., A pooled image-based CRISPR screen identifies EAF1 as a "
                                   "T. gondii modulator of ESCRT subversion. bioRxiv 2026",
                       "url": "https://doi.org/10.64898/2026.07.08.737057", "file": S12},
            "method": "exact 2,000,000-permutation within-plate Freedman-Lane regression, gene level; effect = "
                      "standardised marginal effect; q = Benjamini-Hochberg",
            "genes": int(len(t)), "xgb_hits": int(t["escrt_xgb_hit"].fillna(False).sum()),
            "maxvit_hits": int(t["escrt_maxvit_hit"].fillna(False).sum())}
    json.dump(side, open(os.path.join(a.out, "escrt_screen.json"), "w"), indent=1)
    print(json.dumps(side, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
