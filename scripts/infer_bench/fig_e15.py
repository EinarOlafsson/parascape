"""Figure of E15: one clustering strategy for all labels, searched globally, against the references and controls.

DEVELOPMENT FIGURE made by a script from the E15 output folder (`real/` and `shuffled/`, the same search run on
shuffled development labels). All scores are class recovery F1 on the UNTOUCHED gene families (E7 final split).
A. per label: E8 reference, E10 default (the earlier app default), the E15 shared choice, the best strategy
   found for that label alone (per_label.json, when present), and the shared choice of the shuffled-label search
   (negative control, hatched);
B. ablation: the E15 choice with one part at a time set back to the E10 default; mean F1 over the 11 labels.

    python scripts/infer_bench/fig_e15.py E15_DIR OUT_DIR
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
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parascape import figstyle as F  # noqa: E402
import fig_e9 as FE9  # noqa: E402

MM = 1 / 25.4
SHORT = {**FE9.FE8_SHORT, "KEGG pathway (copied by orthology)": "KEGG pathway, orthology",
         "hyperLOPIT niche (copied by orthology)": "hyperLOPIT niche, orthology"}
ABL_NAME = {"chosen": "E15 choice", "uniform view weights": "uniform view weights",
            "uniform weights, chromatin/abundance/fitness off": "uniform, 3 views off",
            "15 neighbours": "15 neighbours", "resolution 4.0": "resolution 4.0",
            "no consensus": "no consensus", "E10 default": "E10 default (ref.)"}


def main(argv=None) -> int:
    src, out = (argv if argv is not None else sys.argv[1:])
    os.makedirs(out, exist_ok=True)
    F.use()
    real = json.load(open(os.path.join(src, "real", "final.json")))["results"]
    shuf = json.load(open(os.path.join(src, "shuffled", "final.json")))["results"]
    pl_path = os.path.join(src, "real", "per_label.json")
    own = json.load(open(pl_path)) if os.path.exists(pl_path) else {}
    labels = list(real["chosen"]["per_label"])
    series = [("E8 reference (ref.)", F.CONTROL, [real["E8 reference"]["per_label"][l] for l in labels], None),
              ("E10 default", F.ACCENT_LIGHT, [real["E10 default"]["per_label"][l] for l in labels], None),
              ("E15 shared choice", F.ACCENT, [real["chosen"]["per_label"][l] for l in labels], None),
              ("best for this label alone", F.TEAL,
               [own.get(l, {}).get("untouched_own", np.nan) for l in labels], None),
              ("shared choice, shuffled-label search", F.MAGENTA,
               [shuf["chosen"]["per_label"][l] for l in labels], "////")]
    n, k = len(labels), len(series)
    slot = F.SLOT_IN * 25.4
    pw = slot * (k * n + (n - 1) * 0.5)
    abl = pd.read_csv(os.path.join(src, "real", "ablation.csv"))
    bw = slot * len(abl)
    W = max(pw, bw) + 30
    Hh = 8 + 42 + 58 + 40 + 40
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    ax = fig.add_axes([22 / W, 1 - 50 / Hh, pw / W, 42 / Hh])
    x0 = np.arange(n) * (k + 0.5)
    for j, (name, col, v, hatch) in enumerate(series):
        ax.bar(x0 + j, np.nan_to_num(np.asarray(v, float)), width=F.BAR_FRACTION, color=col, alpha=F.ALPHA,
               label=name, hatch=hatch, edgecolor=F.INK if hatch else None, lw=0)
    ax.set_xticks(x0 + (k - 1) / 2)
    ax.set_xticklabels([SHORT.get(l, l) for l in labels], rotation=90)
    ax.set_xlim(-0.6, x0[-1] + k - 0.4)
    ax.set_ylim(0, 0.75)
    ax.set_ylabel("Class recovery F1", labelpad=2)
    fig.text(2 / W, 1 - 6 / Hh, "A", fontsize=F.LETTER_PT, weight="bold", va="top")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.32), ncol=3, frameon=False, fontsize=F.FONT_PT)
    ax2 = fig.add_axes([22 / W, 1 - 150 / Hh, bw / W, 40 / Hh])
    cols = [F.CONTROL if v == "E10 default" else (F.ACCENT if v == "chosen" else F.ACCENT_LIGHT)
            for v in abl["variant"]]
    ax2.bar(np.arange(len(abl)), abl["untouched"], width=F.BAR_FRACTION, color=cols, alpha=F.ALPHA, lw=0)
    ax2.set_xticks(np.arange(len(abl)))
    ax2.set_xticklabels([ABL_NAME.get(v, v) for v in abl["variant"]], rotation=90)
    ax2.set_xlim(-0.6, len(abl) - 0.4)
    ax2.set_ylim(0, 0.35)
    ax2.set_ylabel("Mean F1, 11 labels", labelpad=2)
    fig.text(2 / W, 1 - 104 / Hh, "B", fontsize=F.LETTER_PT, weight="bold", va="top")
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_e15.{ext}"), dpi=300, bbox_inches="tight")
    tab = pd.DataFrame({name: v for name, _c, v, _h in series}, index=labels)
    tab.loc["mean"] = tab.mean()
    tab.round(3).to_csv(os.path.join(out, "e15_per_label.csv"))
    abl.round(4).to_csv(os.path.join(out, "e15_ablation.csv"), index=False)
    print(tab.round(3).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
