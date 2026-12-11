"""Figure: RIP/MeRIP per-gene IP-over-input enrichment, positive controls against shuffled genes (instruction 104).

DEVELOPMENT FIGURE made by a script. Every positive-control number comes from `parascape.rip_merip.specificity` (the
shipped enrichment columns and the node table's own labels), the replicate-pair values from the same function applied
to each replicate pair's own log2 ratio (parascape_omics/rip_merip/enrichment_pairs.parquet).

    A  share of the known targets in the top 10 % of genes, against equal-sized shuffled gene sets (fold = ratio)
    B  BFD1 mRNA percentile in the two BFD2 (= ROCY1) pull-downs, against one shuffled gene
    C  replicate agreement (Spearman between replicate pairs) against one replicate's genes shuffled

Writes, never overwriting: fig_rip_enrichment_<ver>.png/.svg, rip_enrichment_<ver>.csv (source data, A and B),
rip_replicates_<ver>.csv (C), rip_pairs_<ver>.csv (the IP/input pairs and the reason for each) and
fig_rip_enrichment_<ver>.md (legend).

    PARASCAPE_CACHE=<release dir> python scripts/rip/fig_rip_enrichment.py OUT_DIR [--version v1]
"""
import argparse, itertools, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import spearmanr
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, ROOT)
from parascape import figstyle as F, rip_merip as R, build_graph

NAS = "/nas_mnt/carruthers/Einar/parascape_omics"
PAIRS_LONG = os.path.join(NAS, "rip_merip", "enrichment_pairs.parquet")
RUNS = os.path.join(NAS, "processing_audit", "rip_merip_2026_11_29", "runs.tsv")
MM = 1 / 25.4
SHORT = {"rip_PRJNA693180_m6A_tachyzoite": "m6A tachyzoite", "rip_PRJNA693180_m6A_bradyzoite": "m6A bradyzoite",
         "rip_PRJNA1017398_eIF4E1_eIF4E1": "eIF4E1", "rip_PRJNA1017398_eIF4E2_eIF4E2": "eIF4E2",
         "rip_PRJNA926983_HA_BFD2_stress": "HA-BFD2", "rip_PRJNA873055_ROCY1_ROCY1": "ROCY1"}


def pair_table():
    """One row per IP/input pair with the GEO sample titles that justify it."""
    runs = pd.read_csv(RUNS, sep="\t")
    ev = runs.set_index("run_accession")
    P = pd.read_parquet(PAIRS_LONG, columns=["study", "target", "condition", "replicate", "ip_run", "input_run"]).drop_duplicates()
    P["gse"] = P.ip_run.map(ev.gse)
    P["ip_sample"], P["input_sample"] = P.ip_run.map(ev.evidence), P.input_run.map(ev.evidence)
    P["ip_reads"], P["input_reads"] = P.ip_run.map(ev.read_count), P.input_run.map(ev.read_count)
    P["reason"] = ("same study, target, condition and replicate number in the GEO sample titles ('"
                   + P.ip_sample.str.split(": ").str[1] + "' with '" + P.input_sample.str.split(": ").str[1] + "')")
    P["column"] = [R.column_name(s, t.split(" ")[0], str(c)) for s, t, c in zip(P.study, P.target, P.condition)]
    P["flag"] = np.where(P.ip_reads < 5e6, "IP run has fewer than 5 M reads", "")
    return P.sort_values(["study", "condition", "replicate"]).reset_index(drop=True)


def replicate_specificity(nodes):
    """`specificity` on each replicate pair's own log2 ratio (column name = shipped column + '__rep<k>')."""
    L = pd.read_parquet(PAIRS_LONG)
    L["column"] = [R.column_name(s, t.split(" ")[0], str(c)) for s, t, c in zip(L.study, L.target, L.condition)]
    W = L.assign(col=L.column + "__rep" + L.replicate.astype(str)).pivot_table(index="gene_id", columns="col",
                                                                               values="log2_ip_over_input")
    S = R.specificity(W, nodes, n_shuffle=200)
    S["shipped_column"] = S.column.str.split("__").str[0]
    return S, L


def replicate_agreement(L, rng):
    rows = []
    for col, g in L.groupby("column"):
        W = g.pivot_table(index="gene_id", columns="replicate", values="log2_ip_over_input").dropna()
        if W.shape[1] < 2:
            continue
        pairs = list(itertools.combinations(W.columns, 2))
        rho = [spearmanr(W[a], W[b])[0] for a, b in pairs]
        null = [np.mean([spearmanr(W[a], rng.permutation(W[b].to_numpy()))[0] for _ in range(100)]) for a, b in pairs]
        rows.append({"column": col, "replicates": W.shape[1], "genes": len(W), "rho_mean": np.mean(rho),
                     "rho_pairs": ";".join(f"{x:.3f}" for x in rho), "shuffled_mean": np.mean(null)})
    return pd.DataFrame(rows).sort_values("rho_mean").reset_index(drop=True)


def bars(ax, i, null, null_lo, null_hi, obs, points):
    ax.bar(i, null, width=F.BAR_FRACTION, color=F.CONTROL, alpha=F.ALPHA, lw=0)
    if null_lo is not None:
        ax.errorbar(i, null, yerr=[[null - null_lo], [null_hi - null]], color=F.INK, lw=0.6, capsize=1.5)
    ax.bar(i + 1, obs, width=F.BAR_FRACTION, color=F.ACCENT, alpha=F.ALPHA, lw=0)
    if len(points):
        jit = np.linspace(-0.12, 0.12, len(points)) if len(points) > 1 else [0]
        ax.scatter(i + 1 + np.asarray(jit), points, s=6, color=F.INK, alpha=F.ALPHA, lw=0, zorder=3)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("--version", default="v1")
    a = ap.parse_args()
    out, v = a.out, a.version
    names = {k: os.path.join(out, f"{k}_{v}.{e}") for k, e in (("fig_rip_enrichment", "png"), ("rip_enrichment", "csv"),
                                                                 ("rip_replicates", "csv"), ("rip_pairs", "csv"))}
    clash = [p for p in list(names.values()) + [os.path.join(out, f"fig_rip_enrichment_{v}.svg")] if os.path.exists(p)]
    if clash:
        sys.exit(f"refusing to overwrite: {clash}")
    os.makedirs(out, exist_ok=True); F.use()
    nodes = pd.read_parquet(os.path.join(build_graph.OUT, "nodes.parquet")).set_index("gene_id")
    table = R.labels(log=lambda *x: None)
    T = R.specificity(table, nodes)
    S, L = replicate_specificity(nodes)
    rep = replicate_agreement(L, np.random.default_rng(0))
    P = pair_table()
    T["label"] = T.column.map(SHORT)
    T["replicate_top10"] = T.column.map(S.groupby("shipped_column").top10_target.apply(lambda s: ";".join(f"{x:.4f}" for x in s)))
    T["replicate_percentile"] = T.column.map(S.groupby("shipped_column").percentile.apply(lambda s: ";".join(f"{x:.2f}" for x in s)))
    T.to_csv(names["rip_enrichment"], index=False); rep.to_csv(names["rip_replicates"], index=False)
    P.to_csv(names["rip_pairs"], index=False)
    print(T.drop(columns=["replicate_top10", "replicate_percentile"]).round(3).to_string(index=False)); print(rep.round(3).to_string(index=False))

    A = T[T.n_targets > 1].reset_index(drop=True); B = T[T.n_targets == 1].reset_index(drop=True)
    slot = F.SLOT_IN * 25.4
    wa, wb, wc = (slot * (3 * len(A) - 1), slot * (3 * len(B) - 1), slot * (3 * len(rep) - 1))
    W_ = 18 + wc + 6; H = 170
    fig = plt.figure(figsize=(W_ * MM, H * MM))
    axA = fig.add_axes([18 / W_, (H - 50) / H, wa / W_, 38 / H])
    axB = fig.add_axes([(18 + wa + 22) / W_, (H - 50) / H, wb / W_, 38 / H])
    axC = fig.add_axes([18 / W_, 56 / H, wc / W_, 38 / H])
    for i, r in A.iterrows():
        pts = [float(x) * 100 for x in r.replicate_top10.split(";")]
        bars(axA, i * 3, r.top10_null * 100, r.top10_null_lo * 100, r.top10_null_hi * 100, r.top10_target * 100, pts)
    axA.set_ylabel("Known targets in top 10 % (%)", labelpad=2); axA.set_ylim(0, 65)
    for i, r in B.iterrows():
        pts = [float(x) for x in r.replicate_percentile.split(";")]
        bars(axB, i * 3, 50.0, 2.5, 97.5, r.percentile, pts)
    axB.set_ylabel("BFD1 mRNA percentile", labelpad=2); axB.set_ylim(0, 105)
    for i, r in rep.iterrows():
        pts = [float(x) for x in r.rho_pairs.split(";")]
        bars(axC, i * 3, r.shuffled_mean, None, None, r.rho_mean, pts)
    axC.set_ylabel("Replicate Spearman (ρ)", labelpad=2); axC.set_ylim(-0.05, 1.0)
    for ax, labels in ((axA, A.label), (axB, B.label),
                       (axC, rep.column.str.replace(r"^rip_PRJNA\d+_", "", regex=True).str.replace("_", " ", regex=False))):
        n = len(labels)
        ax.set_xticks([i * 3 + 0.5 for i in range(n)]); ax.set_xticklabels(labels, rotation=90)
        ax.set_xlim(-0.6, (n - 1) * 3 + 1.6)
    for ax, letter in ((axA, "A"), (axB, "B"), (axC, "C")):
        ax.text(-0.02, 1.04, letter, transform=ax.transAxes, ha="right", va="bottom", fontsize=F.LETTER_PT, fontweight="bold")
    fig.legend([Patch(color=F.CONTROL, alpha=F.ALPHA), Line2D([], [], color=F.INK, lw=0.6),
                Patch(color=F.ACCENT, alpha=F.ALPHA), Line2D([], [], ls="", marker="o", ms=2.5, color=F.INK, alpha=F.ALPHA)],
               ["shuffled genes (ref.)", "95 % of shuffles", "measured", "one replicate pair"],
               loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.0), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_rip_enrichment_{v}.{ext}"), dpi=300, bbox_inches="tight")
    try:
        sys.path.insert(0, os.path.expanduser("~/.claude/skills/spacr-graphs")); import spacr_figstyle as sfs
        print("check_figure:", sfs.check_figure(fig))
    except Exception as exc:
        print("check_figure unavailable:", exc)


if __name__ == "__main__":
    main()
