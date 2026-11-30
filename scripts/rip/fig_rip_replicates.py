"""Figure: are RIP/MeRIP enrichment profiles reproducible? Replicate-pair agreement per study and target.

DEVELOPMENT FIGURE made by a script from parascape_omics/rip_merip/enrichment_pairs.parquet. For each study x target x
condition with >= 2 replicate pairs: Spearman rho between the replicates' per-gene log2(IP/input) (genes with TPM
support in both), mean over replicate pairs; reference = the same with one replicate's genes shuffled (mean of 100).

    python scripts/rip/fig_rip_replicates.py OUT_DIR
"""
import itertools, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd
from scipy.stats import spearmanr
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, ROOT)
from parascape import figstyle as F
MM = 1 / 25.4


def main(out):
    os.makedirs(out, exist_ok=True); F.use()
    L = pd.read_parquet("/nas_mnt/carruthers/Einar/parascape_omics/rip_merip/enrichment_pairs.parquet")
    L["key"] = L.study + " " + L.target.str.split(" ").str[0] + " " + L.condition.astype(str)
    rng = np.random.default_rng(0); rows = []
    for k, g in L.groupby("key"):
        W = g.pivot_table(index="gene_id", columns="replicate", values="log2_ip_over_input").dropna()
        if W.shape[1] < 2 or len(W) < 100: continue
        r = [spearmanr(W[a], W[b])[0] for a, b in itertools.combinations(W.columns, 2)]
        n = [np.mean([spearmanr(W[a], rng.permutation(W[b].to_numpy()))[0] for _ in range(100)]) for a, b in itertools.combinations(W.columns, 2)]
        rows.append({"study_target": k, "replicates": W.shape[1], "genes": len(W), "rho": np.mean(r), "shuffled": np.mean(n)})
    T = pd.DataFrame(rows).sort_values("rho"); T.to_csv(os.path.join(out, "rip_replicates.csv"), index=False); print(T.round(3).to_string(index=False))
    slot = F.SLOT_IN * 25.4; n = len(T); pw = slot * (2 * n + n - 1); W_, H = pw + 30, 90
    fig = plt.figure(figsize=(W_ * MM, H * MM)); ax = fig.add_axes([18 / W_, 46 / H, pw / W_, 38 / H])
    for i, r in enumerate(T.itertuples()):
        ax.bar(i * 3, r.shuffled, width=F.BAR_FRACTION, color=F.CONTROL, alpha=F.ALPHA, lw=0)
        ax.bar(i * 3 + 1, r.rho, width=F.BAR_FRACTION, color=F.ACCENT, alpha=F.ALPHA, lw=0)
    ax.set_xticks([i * 3 + 0.5 for i in range(n)]); ax.set_xticklabels(T.study_target, rotation=90)
    ax.set_xlim(-0.6, (n - 1) * 3 + 1.6); ax.set_ylim(-0.1, 1); ax.axhline(0, color=F.INK, lw=0.6, ls=":", alpha=0.6)
    ax.set_ylabel("Replicate Spearman (ρ)", labelpad=2)
    from matplotlib.patches import Patch
    fig.legend([Patch(color=F.CONTROL, alpha=F.ALPHA), Patch(color=F.ACCENT, alpha=F.ALPHA)], ["genes shuffled (ref.)", "replicate pairs"],
               loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.06), fontsize=F.FONT_PT)
    for ext in ("png", "svg"): fig.savefig(os.path.join(out, f"fig_rip_replicates.{ext}"), dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main(sys.argv[1])
