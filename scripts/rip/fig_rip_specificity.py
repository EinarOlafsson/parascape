"""Figure: do RIP/MeRIP enrichments rank the known targets above shuffled genes?

DEVELOPMENT FIGURE. Every number comes from `parascape.rip_merip.specificity` (the shipped enrichment columns and the
node table's own labels), not from a separate calculation. Grey = mean enrichment of the same number of randomly chosen
genes (2,000 shuffles; whiskers = 95 % of the shuffles), accent = mean enrichment of the known targets.

    PARASCAPE_CACHE=<release dir> python scripts/rip/fig_rip_specificity.py OUT_DIR
"""
import os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, ROOT)
from parascape import figstyle as F, rip_merip as R, build_graph
MM = 1 / 25.4


def main(out):
    os.makedirs(out, exist_ok=True); F.use()
    nodes = pd.read_parquet(os.path.join(build_graph.OUT, "nodes.parquet")).set_index("gene_id")
    T = R.specificity(R.labels(log=lambda *a: None), nodes)
    T["label"] = (T.column.str.replace("rip_", "", regex=False).str.replace("_", " ") + "  (" + T.target_set + ", n=" + T.n_targets.astype(str) + ")")
    T.round(4).to_csv(os.path.join(out, "rip_specificity.csv"), index=False); print(T.round(3).to_string(index=False))
    slot = F.SLOT_IN * 25.4; n = len(T); pw = slot * (2 * n + n - 1); W_, H = pw + 30, 100
    fig = plt.figure(figsize=(W_ * MM, H * MM)); ax = fig.add_axes([18 / W_, 56 / H, pw / W_, 38 / H])
    for i, r in enumerate(T.itertuples()):
        ax.bar(i * 3, r.null_mean, width=F.BAR_FRACTION, color=F.CONTROL, alpha=F.ALPHA, lw=0)
        ax.errorbar(i * 3, r.null_mean, yerr=1.96 * r.null_sd, color=F.INK, lw=0.6, capsize=1.5)
        ax.bar(i * 3 + 1, r.mean_target, width=F.BAR_FRACTION, color=F.ACCENT, alpha=F.ALPHA, lw=0)
    ax.set_xticks([i * 3 + 0.5 for i in range(n)]); ax.set_xticklabels(T.label, rotation=90)
    ax.set_xlim(-0.6, (n - 1) * 3 + 1.6); ax.axhline(0, color=F.INK, lw=0.6, ls=":", alpha=0.6)
    ax.set_ylabel("Mean log2 (IP / input)", labelpad=2)
    from matplotlib.patches import Patch
    fig.legend([Patch(color=F.CONTROL, alpha=F.ALPHA), Patch(color=F.ACCENT, alpha=F.ALPHA)], ["shuffled genes (same number)", "known targets"],
               loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.04), fontsize=F.FONT_PT)
    for ext in ("png", "svg"): fig.savefig(os.path.join(out, f"fig_rip_specificity.{ext}"), dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main(sys.argv[1])
