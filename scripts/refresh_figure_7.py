"""Figure 7: the essentiality agreement gains the baseline that makes it readable.

Einar, 2026-12-03 (`figure_reconciliation.md`, W6 -- the mildest of the six). Nothing in figure 7
is wrong. Panel B reports Cohen kappa 0.630 for localisation (757 pairs), Spearman 0.314 for
essentiality (2,148 pairs, p = 2.8e-50), 0.027 for codon bias and 0.907 for protein length as the
pairing control, and the three-species module reproduces the essentiality number exactly.

What it is quoted without is its null, and the null is high. Matched random RE-PAIRING of the same
two distributions -- Toxoplasma phenotype scores against P. falciparum mutagenesis-index scores,
the same genes, the pairing broken -- already puts **36.4 %** of pairs in the same part of their
own rankings. The orthologue pairing reaches **45.6 %**. The enrichment is **1.25x**, p is at the
permutation floor, and the null-bound FDR for a single agreeing pair is **0.80**
(`berghei_arm_2026_12_03/three_species_essentiality/`, `parascape.essentiality_across_species`
against `distinguishing.pairing_null`).

The honest reading, and the one the figure should invite: an agreeing pair is weak evidence; the
ordering over thousands of pairs is strong evidence. Panel B is a bar per property in four
different statistics, so a 36 % line across it would be wrong for three of the four bars. The
baseline therefore goes in a panel of its own, in the units it is measured in, in the empty space
beside panel D. Panel B is untouched.

    OMP_NUM_THREADS=1 ~/anaconda3/envs/starplast/bin/python -I scripts/refresh_figure_7.py
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from parascape import figstyle as FS            # noqa: E402
import paper_refresh as PR                      # noqa: E402

THREE = ("/media/carruthers/mnt2/parascape/berghei_arm_2026_12_03/three_species_essentiality")


def main() -> None:
    ag = pd.read_csv(os.path.join(THREE, "agreement.csv"))
    fdr = pd.read_csv(os.path.join(THREE, "fdr_rows.csv"))
    r = ag[(ag["a"] == "Tg") & (ag["b"] == "Pf")].iloc[0]
    bound = fdr[fdr["result"].str.contains("Tg vs Pf")].iloc[0]

    obs, null, sd = (float(r["share_within_delta"]) * 100,
                     float(r["null_share_within_delta"]) * 100,
                     float(r["null_share_sd"]) * 100)
    FS.use()
    fig, ax = FS.ref_bars([obs, null], ["orthologues", "re-paired"],
                          highlight=["orthologues"], err=[[0, 0], [0, sd]],
                          ylabel="Pairs agreeing (%)")
    ax.set_ylim(0, 70)
    # The bracket the reference papers put a comparison under, with the test named.
    y = max(obs, null) + 7
    ax.plot([0, 0, 1, 1], [obs + 2, y, y, null + sd + 2], color=FS.INK, lw=0.5)
    ax.text(1.4, y + 1.0, f"{float(r['enrichment_over_random_pairing']):.2f}x, "
                          f"p = {float(r['p_empirical']):.3f}",
            ha="center", va="bottom", fontsize=FS.NOTE_PT, color=FS.INK)
    ax.text(0.98, 0.02, f"n = {int(r['pairs']):,} pairs", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=FS.NOTE_PT, color=FS.INK)

    data = pd.DataFrame([
        {"pairing": "orthologues", "pairs": int(r["pairs"]), "agreeing_percent": obs, "sd": 0.0},
        {"pairing": "matched random re-pairing", "pairs": int(r["pairs"]),
         "agreeing_percent": null, "sd": sd},
    ])
    stats = pd.DataFrame([
        {"statistic": "agreement", "value": "ranks within 20 points of each other",
         "note": "each gene placed in its own species' essentiality ranking: Toxoplasma phenotype "
                 "score, P. falciparum mutagenesis index score"},
        {"statistic": "orthologue pairs", "value": int(r["pairs"]),
         "note": "one-to-one orthogroups measured in both screens"},
        {"statistic": "agreeing, orthologues", "value": float(r["share_within_delta"]), "note": ""},
        {"statistic": "agreeing, matched re-pairing",
         "value": float(r["null_share_within_delta"]),
         "note": f"{int(r['permutations'])} re-pairings of the same two distributions "
                 f"(distinguishing.pairing_null), SD {r['null_share_sd']:.4f}"},
        {"statistic": "enrichment over random pairing",
         "value": float(r["enrichment_over_random_pairing"]), "note": ""},
        {"statistic": "p, empirical", "value": float(r["p_empirical"]),
         "note": f"floor 1/{int(r['permutations']) + 1}"},
        {"statistic": "Spearman rho", "value": float(r["spearman_rho"]),
         "note": f"p = {r['spearman_p']:.2e}; the number panel B reports, reproduced exactly"},
        {"statistic": "median rank gap", "value": float(r["median_rank_gap"]),
         "note": f"{r['null_median_rank_gap']:.2f} under matched re-pairing"},
        {"statistic": "null-bound FDR per pair", "value": float(bound["fdr"]),
         "note": "an agreeing pair is weak evidence; the ordering over thousands of pairs is "
                 "strong evidence. 0.72 for P. falciparum against P. berghei and 0.71 for "
                 "Toxoplasma against P. berghei"},
        {"statistic": "confounders", "value": "assay, setting and threshold",
         "note": "human fibroblast culture against human erythrocyte culture, different assays, "
                 "and a P. falciparum mutagenesis-index cut of 0.633 derived in the module "
                 "because the published cut could not be verified"},
        {"statistic": "release", "value": "0.0.14.0 plus the native P. berghei arm",
         "note": "panels A to D of this figure read 0.0.13.1-hostslots"},
    ])
    PR.write_panel(7, "e", fig, data, stats, sources=[
        f"{THREE}/agreement.csv and fdr_rows.csv\n"
        "  copied beside this note; written by scripts/three_species_essentiality.py through\n"
        "  parascape.essentiality_across_species and parascape.distinguishing.pairing_null.\n",
    ], source_files=[os.path.join(THREE, f) for f in ("agreement.csv", "fdr_rows.csv")])
    PR.add_panel(7, "e", beside="d")
    PR.compose(7)


if __name__ == "__main__":
    main()
