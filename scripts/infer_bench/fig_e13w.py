"""Figure of E13w: the app's naming rule with and without the E15 view weights in "Tested groups".

DEVELOPMENT FIGURE made by a script from e13_naming_floor.py run twice (--only-benchmarked, with and without
--no-view-weights) on every Infer question. Per question and floor: mean over 3 folds of naming precision (named
label = true label, questions naming at least one gene) and coverage (share of held-out labelled genes named).
A precision, B coverage; floors 15 (app default), 10 and 5; uniform weights = reference (grey). Wilcoxon signed-rank
test, paired by question.

    python scripts/infer_bench/fig_e13w.py E13W_DIR OUT_DIR
"""
from __future__ import annotations

import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import wilcoxon  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402

MM = 1 / 25.4
FLOORS = (15, 10, 5)


def main(argv=None) -> int:
    src, out = (argv if argv is not None else sys.argv[1:])
    os.makedirs(out, exist_ok=True)
    F.use()
    g = {}
    for arm in ("uniform", "weighted"):
        d = pd.concat(pd.read_csv(f) for f in glob.glob(os.path.join(src, arm, "naming_part*.csv")))
        g[arm] = d.groupby(["holdout", "floor"])[["precision", "coverage"]].mean()
    M = g["uniform"].join(g["weighted"], lsuffix="_u", rsuffix="_w", how="inner").reset_index()
    slot = F.SLOT_IN * 25.4
    pw = slot * (2 * len(FLOORS) + len(FLOORS) - 1)
    W, Hh = 2 * pw + 50, 70
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    stats = []
    for p, (metric, ylab) in enumerate((("precision", "Naming precision (%)"), ("coverage", "Coverage (%)"))):
        ax = fig.add_axes([(18 + p * (pw + 25)) / W, 22 / Hh, pw / W, 40 / Hh])
        top = 0
        for i, fl in enumerate(FLOORS):
            m = M[M["floor"] == fl][[f"{metric}_u", f"{metric}_w"]].dropna() * 100
            if metric == "coverage":
                m = m[(m > 0).any(axis=1)]
            x0 = i * 3
            for j, (col, colr) in enumerate(((f"{metric}_u", F.CONTROL), (f"{metric}_w", F.ACCENT))):
                v = m[col].to_numpy()
                bp = ax.boxplot(v, positions=[x0 + j], widths=F.BAR_FRACTION, patch_artist=True, showfliers=False,
                                whis=(5, 95), medianprops={"color": F.INK, "lw": 0.9})
                for b in bp["boxes"]:
                    b.set(facecolor=colr, alpha=F.ALPHA, lw=0.6)
                ax.scatter(x0 + j + np.random.default_rng(i).uniform(-0.15, 0.15, len(v)), v, s=1.5, color=colr,
                           alpha=F.ALPHA, lw=0, zorder=3)
                top = max(top, v.max() if len(v) else 0)
            pv = wilcoxon(m.iloc[:, 1], m.iloc[:, 0]).pvalue if (m.iloc[:, 1] != m.iloc[:, 0]).any() else 1.0
            stats.append({"metric": metric, "floor": fl, "questions": len(m), "uniform_mean": m.iloc[:, 0].mean(),
                          "weighted_mean": m.iloc[:, 1].mean(), "wilcoxon_p": pv})
        ax.set_xticks([i * 3 + 0.5 for i in range(len(FLOORS))])
        ax.set_xticklabels([f"floor {f}" for f in FLOORS])
        ax.set_xlim(-0.6, (len(FLOORS) - 1) * 3 + 1.6)
        ax.set_ylim(-3, 105 if metric == "precision" else top * 1.08 + 1)
        ax.set_ylabel(ylab, labelpad=2)
        fig.text((4 + p * (pw + 25)) / W, 1 - 2 / Hh, "AB"[p], fontsize=F.LETTER_PT, weight="bold", va="top")
    from matplotlib.patches import Patch
    fig.legend([Patch(color=F.CONTROL, alpha=F.ALPHA), Patch(color=F.ACCENT, alpha=F.ALPHA)],
               ["uniform view weights (ref.)", "E15 view weights"], loc="lower center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, -0.02), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_e13w.{ext}"), dpi=300, bbox_inches="tight")
    S = pd.DataFrame(stats)
    S.round(4).to_csv(os.path.join(out, "e13w_summary.csv"), index=False)
    M.round(4).to_csv(os.path.join(out, "e13w_per_question.csv"), index=False)
    print(S.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
