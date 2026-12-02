"""DEVELOPMENT FIGURE: do the per-gene chromatin columns pass their positive control? (instruction 104)

Every number comes from `parascape.chromatin_genes.figure_data()`, the table the app ships beside the node
columns. A: Spearman rho of each column with tachyzoite expression (colour = control status; grey = the same
reads counted in random windows, the reference). B: promoter signal of the top minus the bottom expression decile
(log2 units). Columns that fail are drawn and labelled, not hidden. Bars and gaps follow `parascape.figstyle`.

    python scripts/chromatin/fig_chromatin_columns.py OUT_DIR
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import chromatin_genes as C, figstyle as F  # noqa: E402

MM = 1 / 25.4
STATUS_COLOUR = {"pass": F.ACCENT, "weak": F.AMBER, "unsigned": F.TEAL, "fail": F.MAGENTA}


def label(r) -> str:
    m = r["mark"]
    kind = ("ATAC" if m == "atac" else "H4 K5/8/12/16ac" if m == "h4k5ack8ack12ack16ac"
            else m.upper().replace("ME", "me").replace("AC", "ac"))
    return f"{kind} {r['study'].replace('PRJNA', '')}" + (" (no input)" if r["no_input"] else "")


def main(argv=None) -> int:
    out = (argv if argv is not None else sys.argv[1:])[0]
    os.makedirs(out, exist_ok=True)
    F.use()
    t = C.figure_data()
    t = t.sort_values("spearman_rho", ascending=False).reset_index(drop=True)
    n = len(t)
    slot = F.SLOT_IN * 25.4
    W, H = 2 * (slot * n + 30) + 12, 92
    fig = plt.figure(figsize=(W * MM, H * MM))
    x = np.arange(n)
    for k, (col, lab, letter) in enumerate([("spearman_rho", "Spearman (ρ) with expression", "A"),
                                            ("top_minus_bottom_decile", "Top minus bottom decile (log2)", "B")]):
        x0 = 16 + k * (slot * n + 30)
        ax = fig.add_axes([x0 / W, 44 / H, slot * n / W, 44 / H])
        ax.bar(x, t[col], width=F.BAR_FRACTION, color=[STATUS_COLOUR[s] for s in t["status"]], alpha=F.ALPHA, lw=0)
        if col == "spearman_rho":
            ax.scatter(x, t["shuffled_window_rho"], s=8, color=F.CONTROL, zorder=3, lw=0, label="random windows (ref.)")
        ax.axhline(0, color=F.INK, lw=0.6, ls=":", alpha=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels([label(r) for _, r in t.iterrows()], rotation=90)
        ax.set_xlim(-0.6, n - 0.4)
        ax.set_ylabel(lab, labelpad=2)
        fig.text((x0 - 14) / W, 1 - 2 / H, letter, fontsize=F.LETTER_PT, weight="bold", va="top")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c, alpha=F.ALPHA) for c in STATUS_COLOUR.values()]
    fig.axes[1].legend(handles + [plt.Line2D([], [], marker="o", ls="", color=F.CONTROL, ms=3)],
                       ["pass", "weak (flagged)", "no a priori sign", "fail (dropped)", "random windows (ref.)"],
                       loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_chromatin_columns.{ext}"), dpi=300, bbox_inches="tight")
    print(t[["column", "spearman_rho", "status"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
