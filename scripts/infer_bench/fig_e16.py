"""Figure of E16: predicting binding partners from edge layers and profile similarity.

DEVELOPMENT FIGURE made by a script from e16_partner_layers.py output. Per target (STRING pairs measured in
Toxoplasma; StarPath crosslinks), AUROC on held-out gene families (5 family folds, degree-matched decoys) for:
profile cosine alone, all graph layers (gradient boosting), layers + profile, and layers + profile trained on
shuffled labels (negative control, grey, hatched). Literature layers excluded (they add nothing: E16 models.csv).

    python scripts/infer_bench/fig_e16.py E16_DIR OUT_DIR
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402

MM = 1 / 25.4
TARGETS = (("STRING, measured in Toxoplasma", "STRING, measured"), ("crosslink (XL-MS, measured)", "crosslinks"))


def main(argv=None) -> int:
    src, out = (argv if argv is not None else sys.argv[1:])
    os.makedirs(out, exist_ok=True)
    F.use()
    S = pd.read_csv(os.path.join(src, "single_features.csv"))
    M = pd.read_csv(os.path.join(src, "models.csv"))
    series = [("profile similarity alone", F.ACCENT_LIGHT, None), ("all layers", F.TEAL, None),
              ("layers + profile", F.ACCENT, None), ("layers + profile, shuffled labels (ref.)", F.CONTROL, "////")]
    rows = []
    for key, short in TARGETS:
        prof = S[(S.target == key) & (S.feature == "profile cosine")].auroc.iloc[0]
        m = M[(M.target == key)]
        g = lambda name, sh: m[(m.model == name) & (m.shuffled_labels == sh)].auroc.iloc[0]
        vals = [prof, g("all layers, no literature", False), g("all layers + profile, no literature", False),
                g("all layers + profile, no literature", True)]
        rows += [{"target": short, "model": s[0], "auroc": v} for s, v in zip(series, vals)]
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "e16_summary.csv"), index=False)
    k = len(series)
    slot = F.SLOT_IN * 25.4
    pw = slot * (k * len(TARGETS) + len(TARGETS) - 1)
    W, Hh = pw + 30, 66
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    ax = fig.add_axes([18 / W, 14 / Hh, pw / W, 44 / Hh])
    for i, (_key, short) in enumerate(TARGETS):
        for j, (name, colr, hatch) in enumerate(series):
            v = T[(T.target == short) & (T.model == name)].auroc.iloc[0]
            ax.bar(i * (k + 1) + j, v, width=F.BAR_FRACTION, color=colr, alpha=F.ALPHA, lw=0, hatch=hatch,
                   edgecolor=F.INK if hatch else None)
    ax.axhline(0.5, color=F.INK, lw=0.6, ls=":", alpha=0.6)
    ax.set_xticks([i * (k + 1) + (k - 1) / 2 for i in range(len(TARGETS))])
    ax.set_xticklabels([s for _k, s in TARGETS])
    ax.set_xlim(-0.6, (len(TARGETS) - 1) * (k + 1) + k - 0.4)
    ax.set_ylim(0, 1)
    ax.set_ylabel("AUROC", labelpad=2)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    fig.legend([Patch(facecolor=c, alpha=F.ALPHA, hatch=h, edgecolor=F.INK if h else c) for _n, c, h in series]
               + [Line2D([], [], color=F.INK, lw=0.6, ls=":")], [n for n, _c, _h in series] + ["chance"],
               loc="upper center", ncol=1, frameon=False, bbox_to_anchor=(0.5, 0.0), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_e16.{ext}"), dpi=300, bbox_inches="tight")
    print(T.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
