"""Figure: does the chromatin pipeline's ATAC promoter signal track known biology? (pilot positive control)

DEVELOPMENT FIGURE made by a script from chromatin/<study>/ (pipeline in scripts/chromatin/). PRJNA923619 ATAC,
4 runs. A: promoter accessibility (log2 CPM + 1, strand-aware TSS-1000..+200) of ribosomal-protein genes, genes
silent in tachyzoites (FPKM < 1, nodes expr_tachy) and all genes, untreated replicate 1 (boxes: median, IQR,
5-95 %). B: Spearman rho of promoter signal against tachyzoite expression per run, against two controls: expression
labels shuffled across genes (1000 permutations, mean) and same-width random windows on the same contig.

    python scripts/chromatin/fig_atac_control.py STUDY_DIR NODES OUT_DIR
"""
from __future__ import annotations

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402

MM = 1 / 25.4


def main(argv=None) -> int:
    study, nodes_path, out = (argv if argv is not None else sys.argv[1:])
    os.makedirs(out, exist_ok=True)
    F.use()
    S = pd.read_csv(os.path.join(study, "promoter_log2cpm.tsv"), sep="\t").set_index("gene_id")
    P = pd.read_csv(os.path.join(study, "positive_control.tsv"), sep="\t")
    n = pd.read_parquet(nodes_path, columns=["gene_id", "product", "expr_tachy"]).set_index("gene_id")
    ribo = n["product"].astype(str).str.contains(r"ribosomal protein", case=False) & ~n["product"].astype(str).str.contains("mitochondrial|apicoplast", case=False)
    silent = (2 ** n["expr_tachy"] - 1) < 1
    s = S.iloc[:, 0]
    groups = [("all genes (ref.)", s.dropna(), F.CONTROL), ("ribosomal protein", s[s.index.isin(n.index[ribo])].dropna(), F.ACCENT),
              ("silent in tachyzoites", s[s.index.isin(n.index[silent])].dropna(), F.MAGENTA)]
    slot = F.SLOT_IN * 25.4
    W, Hh = 2 * slot * 4 + 60, 72
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    ax = fig.add_axes([18 / W, 26 / Hh, slot * 3 / W, 40 / Hh])
    for i, (name, v, c) in enumerate(groups):
        bp = ax.boxplot(v, positions=[i], widths=F.BAR_FRACTION, patch_artist=True, showfliers=False, whis=(5, 95),
                        medianprops={"color": F.INK, "lw": 0.9})
        for b in bp["boxes"]:
            b.set(facecolor=c, alpha=F.ALPHA, lw=0.6)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], rotation=90)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylim(0, max(np.percentile(g[1], 97) for g in groups) * 1.1)
    ax.set_ylabel("Promoter ATAC (log2 CPM)", labelpad=2)
    fig.text(3 / W, 1 - 2 / Hh, "A", fontsize=F.LETTER_PT, weight="bold", va="top")
    x0 = 18 + slot * 3 + 24
    ax2 = fig.add_axes([x0 / W, 26 / Hh, slot * 3 / W, 40 / Hh])
    rho = P.spearman_rho.to_numpy(); lab = P.label_shuffle_mean.to_numpy(); win = P.shuffled_window_rho.to_numpy()
    for j, (vals, c, name) in enumerate([(lab, F.CONTROL, "labels shuffled (ref.)"), (win, F.SECOND_GREY, "random windows"),
                                         (rho, F.ACCENT, "promoters")]):
        ax2.bar(j, vals.mean(), width=F.BAR_FRACTION, color=c, alpha=F.ALPHA, lw=0)
        ax2.scatter(np.full(len(vals), j) + np.linspace(-0.12, 0.12, len(vals)), vals, s=6, color=F.INK, alpha=F.ALPHA, lw=0, zorder=3)
    ax2.set_xticks(range(3))
    ax2.set_xticklabels(["labels shuffled (ref.)", "random windows", "promoters"], rotation=90)
    ax2.set_xlim(-0.6, 2.6)
    ax2.set_ylim(-0.05, 0.65)
    ax2.axhline(0, color=F.INK, lw=0.6, ls=":", alpha=0.6)
    ax2.set_ylabel("Spearman (ρ) with expression", labelpad=2)
    fig.text((x0 - 15) / W, 1 - 2 / Hh, "B", fontsize=F.LETTER_PT, weight="bold", va="top")
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_atac_control.{ext}"), dpi=300, bbox_inches="tight")
    print({g[0]: (len(g[1]), round(float(np.median(g[1])), 2)) for g in groups}, rho.round(3))
    return 0


if __name__ == "__main__":
    sys.exit(main())
