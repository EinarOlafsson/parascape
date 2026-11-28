"""Figure: do the re-processed secretomes of microneme-secretion mutants lose microneme proteins? (positive control)

DEVELOPMENT FIGURE made by a script. PXD024210: excreted-secreted antigens of three secretion mutants (dominant-
negative FER1, temperature-sensitive DOC2, FER2 conditional knockdown) and the RHKu80 control, searched with Sage
(ms_condition_abundance.parquet, curated designs). Per protein: log2 abundance in the mutant minus the control
(median-centred log2 Top3; proteins seen in both). Proteins grouped by hyperLOPIT niche (nodes `lopit_map`):
micronemes (expected to drop: FER1, DOC2 and FER2 are needed for microneme exocytosis), dense granules, and every
other protein (ref.). Two-sided Mann-Whitney U, microneme or dense-granule proteins vs the rest, Holm-corrected.

    python scripts/ms/fig_ms_secretion_mutants.py NODES OUT_DIR
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402

MM = 1 / 25.4
MUTANTS = ("dominant-negative FER1", "tsDOC2 temperature-sensitive", "FER2 conditional knockdown")
SHORT = {"dominant-negative FER1": "FER1 DN", "tsDOC2 temperature-sensitive": "DOC2 ts",
         "FER2 conditional knockdown": "FER2 KD"}
GROUPS = (("other proteins (ref.)", F.CONTROL), ("micronemes", F.ACCENT), ("dense granules", F.TEAL))


def main(argv=None) -> int:
    nodes_path, out = (argv if argv is not None else sys.argv[1:])
    os.makedirs(out, exist_ok=True)
    F.use()
    T = pd.read_parquet(os.path.join(ROOT, "parascape", "data", "ms_uniform", "ms_condition_abundance.parquet"))
    T = T[T.project == "PXD024210"].pivot_table(index="gene_id", columns="condition", values="mean_log2")
    niche = pd.read_parquet(nodes_path, columns=["gene_id", "lopit_map"]).set_index("gene_id")["lopit_map"]
    g = niche.reindex(T.index).fillna("").astype(str).str.lower()
    grp = np.where(g.str.contains("microneme"), "micronemes",
                   np.where(g.str.contains("dense granule"), "dense granules", "other proteins (ref.)"))
    rows, data = [], {}
    for m in MUTANTS:
        d = (T[m] - T["RHKu80 control"]).dropna()
        gg = pd.Series(grp, index=T.index).reindex(d.index)
        for name, _c in GROUPS:
            data[(m, name)] = d[gg == name].to_numpy()
        for name in ("micronemes", "dense granules"):
            a, b = data[(m, name)], data[(m, "other proteins (ref.)")]
            p = mannwhitneyu(a, b).pvalue if len(a) >= 3 else np.nan
            rows.append({"mutant": m, "group": name, "n": len(a), "n_ref": len(b), "median": np.median(a),
                         "median_ref": np.median(b), "p": p})
    S = pd.DataFrame(rows)
    order = np.argsort(S.p.fillna(1).to_numpy())
    holm = np.empty(len(S))
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(S) - rank) * (S.p.fillna(1).iloc[i])))
        holm[i] = running
    S["p_holm"] = holm
    S.to_csv(os.path.join(out, "secretion_mutants.csv"), index=False)
    print(S.round(4).to_string(index=False))
    slot = F.SLOT_IN * 25.4
    k = len(GROUPS)
    pw = slot * (k * len(MUTANTS) + len(MUTANTS) - 1)
    W, Hh = pw + 30, 70
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    ax = fig.add_axes([18 / W, 16 / Hh, pw / W, 48 / Hh])
    allv = np.concatenate([v for v in data.values() if len(v)])
    lo, hi = np.quantile(allv, [0.005, 0.995])
    for i, m in enumerate(MUTANTS):
        for j, (name, colr) in enumerate(GROUPS):
            v = data[(m, name)]
            x = i * (k + 1) + j
            if len(v) > 20:
                bp = ax.boxplot(v, positions=[x], widths=F.BAR_FRACTION, patch_artist=True, showfliers=False,
                                whis=(5, 95), medianprops={"color": F.INK, "lw": 0.9})
                for b in bp["boxes"]:
                    b.set(facecolor=colr, alpha=F.ALPHA, lw=0.6)
            else:
                ax.bar(x, np.median(v) if len(v) else 0, width=F.BAR_FRACTION, color=colr, alpha=F.ALPHA, lw=0)
                ax.scatter(x + np.random.default_rng(j).uniform(-0.15, 0.15, len(v)), np.clip(v, lo, hi), s=4,
                           color=colr, alpha=F.ALPHA, lw=0, zorder=3)
    ax.axhline(0, color=F.INK, lw=0.6, ls=":", alpha=0.6)
    ax.set_xticks([i * (k + 1) + (k - 1) / 2 for i in range(len(MUTANTS))])
    ax.set_xticklabels([SHORT[m] for m in MUTANTS])
    ax.set_xlim(-0.6, (len(MUTANTS) - 1) * (k + 1) + k - 0.4)
    pad = 0.08 * (hi - lo)
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_ylabel("Mutant - control (log2)", labelpad=2)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    fig.legend([Patch(color=c, alpha=F.ALPHA) for _n, c in GROUPS] + [Line2D([], [], color=F.INK, lw=0.6, ls=":")],
               [n for n, _c in GROUPS] + ["no change"], loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, 0.0), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_secretion_mutants.{ext}"), dpi=300, bbox_inches="tight")
    return 0


if __name__ == "__main__":
    sys.exit(main())
