"""Figure 6: the `effect on host` row is recomputed on the rebuilt host-facing label.

Einar, 2026-12-03 (`figure_reconciliation.md`, W2). `effect on host` was the strongest row in the
figure -- mRNA 0.903 (z = 15.1), and the figure's best combination, mRNA -> +ESM-2 -> +chromatin
reaching 0.981 in panel F. It was computed on a label whose positives are 585 genes a paper calls
host-facing and whose negatives are EVERY OTHER GENE, so the negative class is the absence of a
report rather than a measured negative, and the easy variants of that label reach Cramer V
0.87-0.89 against the hyperLOPIT niche (`hostfacing_2026_12_03/label_circularity.csv`): they
restate where the protein is.

`parascape.host_facing_label` defines the label properly. The `secretory` variant holds secretion
constant -- 81 published host-facing positives against 43 curated and gold negatives whose
published localisation stops short of the host, no hyperLOPIT markers on either side -- and its
Cramer V against the niche is 0.60. **That is the label this row is recomputed on**, through the
same pipeline the row was made with (`build_information_matrix`: median imputation,
standardisation, PCA to at most 30 dimensions, cosine k-nearest neighbours with k = 15, 2 seeds x
2-fold cross-fitting, five label permutations as the null, a cell called when the gain clears
twice the replicate difference and twice the null SD). Nothing else in the figure moves.

The label declares the columns it is near a restatement of (PVM proximity labelling, the
host-transcription effector screen, organelle-surface proximity labelling and the two per-gene
counts they feed); those are dropped from every view before the row is scored, as
`infer_benchmark.exclusions` does for every other label.

Panel F's greedy ladder is recomputed for the same label by the same rule (up to four classes, a
class admitted only if it adds more than 0.005).

    OMP_NUM_THREADS=1 ~/anaconda3/envs/starplast/bin/python -I scripts/refresh_figure_6.py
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
from parascape import figstyle as FS                # noqa: E402
from parascape import host_facing_label as HF       # noqa: E402
import build_information_matrix as IM               # noqa: E402
import build_figure06_v3 as F6                      # noqa: E402
import paper_refresh as PR                          # noqa: E402

LIVE = "/media/carruthers/mnt3/claude/repo/starplast/results/information_matrix_2026_11_20"
HOSTFACING = "/media/carruthers/mnt2/parascape/hostfacing_2026_12_03"
LABEL = "effect on host"
VARIANT = "secretory"
N_NULL = 5


def rebuilt_label(nodes: pd.DataFrame):
    """The `secretory` variant per gene, and the columns it declares as near-restatements."""
    prov = pd.read_csv(os.path.join(HOSTFACING, "host_facing_provenance.csv"))
    y = HF.label(nodes["gene_id"].astype(str), prov, VARIANT)
    tcols = HF.all_labels(nodes["gene_id"].astype(str), prov, variants=(VARIANT,))[VARIANT][2]
    k = pd.Series(y, dtype=object).dropna().astype(str)
    print(f"  {VARIANT}: {len(k)} genes labelled, {int((k == HF.POSITIVE).sum())} positive, "
          f"{int((k == HF.NEGATIVE).sum())} negative")
    return y, tcols


def row(mats: dict, y, views: list) -> pd.DataFrame:
    """One row of panel A: every view scored on this label, against permuted labels."""
    out = []
    for v in views:
        E = mats.get(v)
        if E is None:
            continue
        s0, n0 = IM.cell(E, y, "binary", 0)
        s1, _ = IM.cell(E, y, "binary", 1)
        nulls = []
        for b in range(N_NULL):
            yp = y.copy()
            ok = pd.notna(yp)
            yp[ok] = np.random.default_rng(100 + b).permutation(yp[ok])
            nulls.append(IM.cell(E, yp, "binary", 0)[0])
        nm, ns = float(np.nanmean(nulls)), float(np.nanstd(nulls, ddof=1))
        sc = float(np.nanmean([s0, s1]))
        out.append({"label": LABEL, "kind": "binary", "view": v, "genes": n0, "score": sc,
                    "seed0": s0, "seed1": s1, "replicate_diff": abs(s0 - s1), "null_mean": nm,
                    "null_sd": ns, "gain": sc - nm,
                    "z": (sc - nm) / ns if ns > 0 else np.nan,
                    "called": bool((sc - nm) > max(2 * abs(s0 - s1), 2 * ns))})
        print(f"    {v:20s} n={n0:5d} score={sc:.3f} null={nm:.3f} "
              f"gain={sc - nm:+.3f} called={out[-1]['called']}")
    return pd.DataFrame(out)


def greedy(mats: dict, y, views: list) -> pd.DataFrame:
    """Panel F's ladder for this label, by the rule the panel was built with."""
    chosen, best, steps = [], -np.inf, []
    for step in range(4):
        cand = []
        for v in views:
            if v in chosen or v not in mats:
                continue
            E = np.hstack([mats[x] for x in chosen + [v]])
            cand.append((IM.cell(E, y, "binary", 0)[0], v))
        cand = [c for c in cand if np.isfinite(c[0])]
        if not cand:
            break
        s, v = max(cand)
        if s <= best + 0.005:
            break
        chosen.append(v)
        best = s
        steps.append({"label": LABEL, "step": step + 1, "views": "+".join(chosen), "score": s})
        print(f"    step {step + 1}: +{v} -> {s:.3f}")
    return pd.DataFrame(steps)


def main() -> None:
    nodes = pd.read_parquet(os.path.join(IM.CACHE, "nodes.parquet"))
    views_cols = IM.build_views(nodes)
    extra = IM.extra_views(nodes)
    y, tcols = rebuilt_label(nodes)

    drop = IM.exclusions(tcols, views_cols)
    print(f"  dropped as near-restatements of the label: {len(drop)} columns")
    mats = {}
    for name, cols in views_cols.items():
        keep = [c for c in cols if c not in drop]
        if len(keep) < 2:
            continue
        X = nodes[keep].to_numpy(float)
        cover = (~np.isnan(X)).mean(axis=1) >= 0.5
        if cover.sum() >= 100:
            mats[name] = IM.embed(X, cover)
    for name, X in extra.items():
        cover = ~np.isnan(X).any(axis=1)
        if cover.sum() >= 100:
            mats[name] = IM.embed(X, cover)

    cells = pd.read_csv(os.path.join(LIVE, "cells.tsv"), sep="\t")
    views = [v for v in F6.VN if v in set(cells.view)]
    print("  panel A row:")
    new = row(mats, y, views)
    print("  panel F ladder:")
    comb_new = greedy(mats, y, views)

    # ---------------------------------------------------------------- panel A, redrawn
    real = cells[~cells.label.str.startswith(("PLANTED", "RANDOM"))]
    real = pd.concat([new, real[real.label != LABEL]], ignore_index=True)
    labs = [l for l in F6.LN if l in set(real.label)]
    G = real.pivot_table(index="label", columns="view", values="gain").reindex(index=labs,
                                                                              columns=views)
    C = real.pivot_table(index="label", columns="view", values="called").reindex(index=labs,
                                                                                columns=views)
    FS.use()
    figa, _ = F6.heat(G.to_numpy(float), [F6.LN[l] for l in labs], [F6.VN[v] for v in views],
                      "Gain over shuffled labels", vmin=0, vmax=0.6,
                      mask=C.fillna(False).to_numpy(bool))
    stats_a = real[["label", "view", "genes", "score", "null_mean", "null_sd", "replicate_diff",
                    "gain", "z", "called"]]
    PR.write_panel(6, "a", figa, real, stats_a, sources=[
        f"{LIVE}/cells.tsv\n"
        "  every row but 'effect on host', unchanged, release 0.0.13.1-hostslots;\n",
        f"{HOSTFACING}/host_facing_provenance.csv\n"
        "  the rebuilt label, copied beside this note; written by\n"
        "  scripts/infer_bench/host_facing_rebuild.py through parascape.host_facing_label.\n",
    ], source_files=[os.path.join(HOSTFACING, "host_facing_provenance.csv")])

    # ---------------------------------------------------------------- panel F, redrawn
    comb = pd.read_csv(os.path.join(LIVE, "combinations.tsv"), sep="\t")
    comb = pd.concat([comb_new, comb[comb.label != LABEL]], ignore_index=True)
    FS.use()
    figf, ax = FS.square_figure()
    for q, l in enumerate(labs):
        s_ = comb[comb.label == l]
        if s_.empty:
            continue
        ax.plot(s_.step, s_.score, "-o", ms=3, lw=1.0,
                color=FS.SERIES[q % len(FS.SERIES)] if q < 6 else FS.CONTROL, label=F6.LN[l])
    ax.set_xlabel("Information classes combined")
    ax.set_ylabel("Held-out score (AUC or $\\rho$)")
    ax.set_xticks([1, 2, 3, 4])
    ax.set_ylim(0, 1)
    FS.legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=2)
    PR.write_panel(6, "f", figf, comb, comb, sources=[
        f"{LIVE}/combinations.tsv\n  every label but 'effect on host', unchanged;\n",
        f"{HOSTFACING}/host_facing_provenance.csv\n  the rebuilt label (see panel A).\n",
    ])

    PR.compose(6)
    new.to_csv("/media/carruthers/mnt2/parascape/figure6_effect_on_host_rebuilt.tsv", sep="\t",
               index=False)
    comb_new.to_csv("/media/carruthers/mnt2/parascape/figure6_effect_on_host_ladder.tsv",
                    sep="\t", index=False)


if __name__ == "__main__":
    main()
