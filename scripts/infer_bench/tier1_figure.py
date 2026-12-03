"""Figure: the six tier-1 checks against evidence the model never read.

Plots only. Every number comes from `tier1_checks.py`, i.e. from the ParaScape package functions
`independent_checks.calibration_summary / label_overlap / compartment_consistency / consistency_by_side /
consistency_null / coverage_vs_reliability / suspect_annotation / suspect_split`,
`inference_findings.reliability_curve / crossfit_correct` and `cluster_validation.withheld_structure`.

  A  reliability: the calibrated probability of being right against the share of held-out known genes that
     were right, per label class, with the 95 % interval of each bin and the diagonal
  B  the same, pooled, with the raw model score as the uncalibrated competitor and shuffled labels; the
     expected calibration error of each as a token
  C  expected calibration error per label class, the raw score's as a black tick
  D  coverage against certainty: calls surviving each cutoff, and how often a held-out gene there was right
  E  measured pairs scored against the compartment calls: how many pairs fall in each verdict
  F  the consistent share per pair set, beside the shuffled-compartment null
  G  crosslinked and bait-prey pairs recovered by a map built with no interaction column, beside its null
  H  the calls that contradict an existing annotation, by what is wrong with that annotation
  I  how far the annotation that checks a call could have produced the label it was trained on

    python -I tier1_figure.py --data DIR [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
SKILL = "/home/carruthers/.claude/skills/spacr-graphs"
sys.path.insert(0, SKILL)
from parascape.inference_findings import rate_with_ci  # noqa: E402
import spacr_figstyle as sfs  # noqa: E402
from matplotlib import font_manager  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

FONTS = "/home/carruthers/.local/share/fonts"
GREY, BLUE, TEAL, NAVY, LBLUE, MAG, AMBER = (sfs.CONTROL, sfs.BLUE, sfs.TEAL, sfs.NAVY, sfs.LIGHTBLUE,
                                             sfs.MAGENTA, sfs.AMBER)
#: label class -> (short name, colour, line style); the colours of the inference figures
CLASSES = {"hyperLOPIT niche": ("LOPIT", TEAL, "-"),
           "compartment (papers)": ("compt", TEAL, "--"),
           "complex (CORUM human, copied by orthology)": ("CORUM", BLUE, "-"),
           "KEGG pathway (copied by orthology)": ("KEGG", MAG, "-"),
           "interaction module (STRING, measured in Toxoplasma)": ("STRtg", NAVY, "-"),
           "interaction module (STRING, copied by orthology)": ("STRor", NAVY, "--"),
           "enzymatic function (EC class)": ("EC", AMBER, "-"),
           "host-facing (papers)": ("host", LBLUE, "-")}
ORDER = list(CLASSES)
#: a reliability bin is drawn only with at least this many held-out genes behind it
MIN_BIN = 10
#: the three verdicts of the compartment check, dark to light in one hue
VERDICT_COLOUR = {"same compartment": NAVY, "adjacent and compatible": LBLUE, "incompatible": GREY}
#: the pair sets of panels E and F, shortened for the category axis
PAIRSETS = {"crosslinks (XL-MS, StarPath)": "XL-MS", "IP-MS / proximity bait-prey": "IP-MS",
            "proximity labelling bait-prey": "prox."}
#: panels E and F group the two bait-prey sets together, so both panels show the same conditions
GROUPS = {"XL-MS": ["crosslinks (XL-MS, StarPath)"],
          "bait-prey": ["IP-MS / proximity bait-prey", "proximity labelling bait-prey"]}
#: the pair sets of panel G
WITHHELD = {"crosslinks": "XL-MS", "top 5": "top 5", "top 10": "top 10", "all": "all prey"}
#: the suspect classes of panel H, shortened ("published correction" is 0 in both sets and is named in the
#: legend instead of taking a slot)
SUSPECT = {"disputed in a user comment": "disputed", "automatic transfer only": "transfer",
           "hedged product name": "hedged", "no reason to doubt it": "sound"}


def read(data):
    j = os.path.join(data, "tier1_numbers.json")
    return {"rel": pd.read_csv(os.path.join(data, "check1_reliability.csv")),
            "cal": pd.read_csv(os.path.join(data, "check1_calibration.csv")),
            "ovl": pd.read_csv(os.path.join(data, "check2_label_overlap.csv")),
            "split": pd.read_csv(os.path.join(data, "check3_split.csv")),
            "null": pd.read_csv(os.path.join(data, "check3_null.csv")),
            "cov": pd.read_csv(os.path.join(data, "check4_coverage.csv")),
            "sus": pd.read_csv(os.path.join(data, "check5_split.csv")),
            "wh": pd.read_csv(os.path.join(data, "check6_withheld_structure.csv")),
            "nums": json.load(open(j)) if os.path.exists(j) else {}}


def four_ticks(ax, lo, hi, axis="y", n=5, pct=False):
    """At least four tick numbers on a numerical axis (round 7)."""
    t = np.linspace(lo, hi, n)
    (ax.set_yticks if axis == "y" else ax.set_xticks)(t)
    lab = [f"{v:g}" for v in (100 * t if pct else t)]
    (ax.set_yticklabels if axis == "y" else ax.set_xticklabels)(lab)


def tilt(ax, names):
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names, rotation=45, ha="right", rotation_mode="anchor")


# ------------------------------------------------------------------ panels

def panel_A(fig, R, left, bottom, size):
    ax = sfs.square_axes(fig, left, bottom, size)
    ax.plot([0, 100], [0, 100], **sfs.REFLINE)
    for lab in ORDER:
        name, col, ls = CLASSES[lab]
        r = R[(R["label"] == lab) & (R["score"] == "calibrated") & (R["genes"] >= MIN_BIN)]
        r = r.sort_values("predicted")
        if not len(r):
            continue
        ax.plot(100 * r["predicted"], 100 * r["observed"], color=col, ls=ls, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
        for _, b in r.iterrows():                       # the bin's 95 % interval as a thin vertical line
            ax.plot([100 * b["predicted"]] * 2, [100 * b["lo"], 100 * b["hi"]], color=col, lw=sfs.DATA_LW,
                    alpha=sfs.ALPHA, solid_capstyle="butt")
    ax.set_xlim(-3, 103)
    ax.set_ylim(-3, 103)
    four_ticks(ax, 0, 100)
    four_ticks(ax, 0, 100, "x")
    ax.set_xlabel("Probability of being right (%)")
    ax.set_ylabel("Held-out genes right (%)")
    sfs.panel_letter(fig, ax, "A")
    return ax


def panel_B(fig, R, C, left, bottom, size):
    ax = sfs.square_axes(fig, left, bottom, size)
    ax.plot([0, 100], [0, 100], **sfs.REFLINE)
    for name, col in (("calibrated", BLUE), ("raw model score", NAVY), ("shuffled labels", GREY)):
        r = R[(R["score"] == name) & (R["genes"] >= MIN_BIN) & (R["label"] == "all classes pooled")]
        if not len(r):
            continue
        g = r.sort_values("predicted")
        ax.fill_between(100 * g["predicted"], 100 * g["lo"], 100 * g["hi"], color=col, alpha=0.25, lw=0)
        ax.plot(100 * g["predicted"], 100 * g["observed"], color=col, lw=sfs.DATA_LW, alpha=sfs.ALPHA,
                zorder=5 if name == "calibrated" else 3)
    P = C[C["label"] == "all classes pooled"].set_index("score")
    ax.set_xlim(-3, 103)
    ax.set_ylim(-3, 103)
    four_ticks(ax, 0, 100)
    four_ticks(ax, 0, 100, "x")
    for i, (name, col) in enumerate((("calibrated", BLUE), ("raw model score", NAVY))):
        if name in P.index:
            ax.text(4, 96 - 15 * i, f"ECE {100 * P.loc[name, 'ece']:.1f}%", color=col, ha="left",
                    va="top", fontsize=sfs.SMALL_PT)
    ax.set_xlabel("Probability of being right (%)")
    ax.set_ylabel("Held-out genes right (%)")
    sfs.panel_letter(fig, ax, "B")
    return ax


def panel_C(fig, C, left, bottom, height):
    ax = sfs.cond_axes(fig, left, bottom, len(ORDER), height)
    ax.set_ylim(0, 26)
    cal = C[C["score"] == "calibrated"].set_index("label")
    raw = C[C["score"] == "raw model score"].set_index("label")
    vals = [100 * cal.loc[l, "ece"] if l in cal.index else np.nan for l in ORDER]
    sfs.cond_plot(ax, [[v] for v in vals], colors=[CLASSES[l][1] for l in ORDER], kind="bar", points=False)
    for i, l in enumerate(ORDER):                       # the uncalibrated score as this class's reference
        if l in raw.index:
            y = 100 * raw.loc[l, "ece"]
            ax.plot([i - 0.3, i + 0.3], [min(y, 25.4)] * 2, color="black", lw=sfs.LINE_PT,
                    solid_capstyle="butt", zorder=4)
    ax.set_yticks([0, 5, 10, 15, 20, 25])
    tilt(ax, [CLASSES[l][0] for l in ORDER])
    ax.set_ylabel("Calibration error (%)")
    sfs.panel_letter(fig, ax, "C")
    return ax


def panel_D(fig, V, left, bottom, size):
    ax = sfs.square_axes(fig, left, bottom, size)
    A = V[V["label"] == "all classes"].sort_values("cutoff")
    ax.plot(100 * A["cutoff"], 100 * A["coverage"], color=BLUE, lw=sfs.DATA_LW, alpha=sfs.ALPHA,
            marker="o", ms=2.2, mew=0)
    ax.plot(100 * A["cutoff"], 100 * A["precision"], color=TEAL, lw=sfs.DATA_LW, alpha=sfs.ALPHA,
            marker="o", ms=2.2, mew=0)
    ax.fill_between(100 * A["cutoff"], 100 * A["precision_lo"], 100 * A["precision_hi"], color=TEAL,
                    alpha=0.25, lw=0)
    ax.set_xlim(-3, 103)
    ax.set_ylim(0, 103)
    four_ticks(ax, 0, 100)
    four_ticks(ax, 0, 100, "x")
    ax.text(50, 20, "coverage", color=BLUE, ha="center", va="bottom", fontsize=sfs.SMALL_PT)
    ax.text(50, 86, "precision", color=TEAL, ha="center", va="bottom", fontsize=sfs.SMALL_PT)
    ax.set_xlabel("Certainty cutoff (%)")
    ax.set_ylabel("Calls kept / right (%)")
    sfs.panel_letter(fig, ax, "D")
    return ax


def _pair_rows(S, sides=("both known", "tests a call")):
    """One row per (group, side): the three verdict counts summed over the group's pair sets, and the
    consistent share with its Wilson interval recomputed on the pooled counts."""
    rows = []
    for short, keys in GROUPS.items():
        for sd in sides:
            d = S[S["pair_set"].isin(keys) & (S["side"] == sd)]
            if not len(d):
                continue
            c = {v: int(d.loc[d["verdict"] == v, "pairs"].sum()) for v in VERDICT_COLOUR}
            n = sum(c.values())
            k = c["same compartment"] + c["adjacent and compatible"]
            r, lo, hi = rate_with_ci(k, n)
            rows.append({"group": short, "short": short, "side": sd, "n": n, **c,
                         "consistent": r, "lo": lo, "hi": hi})
    return pd.DataFrame(rows)


def panel_E(fig, S, left, bottom, height):
    R = _pair_rows(S)
    ax = sfs.cond_axes(fig, left, bottom, len(R), height)
    w = sfs.BAR_FRAC
    for i, (_, r) in enumerate(R.iterrows()):
        base = 0
        for v, c in VERDICT_COLOUR.items():
            ax.bar(i, r[v], w, bottom=base, color=c, alpha=sfs.ALPHA, lw=0)
            base += r[v]
    ax.set_ylim(0, 700)
    ax.set_yticks([0, 175, 350, 525, 700])
    tilt(ax, ["markers" if s == "both known" else "a call" for s in R["side"]])
    for ps in R["short"].unique():
        k = np.flatnonzero((R["short"] == ps).to_numpy())
        sfs.group_line(ax, k.min(), k.max(), ps, y_axes=-0.46)
    ax.set_ylabel("Measured pairs")
    ax.legend(handles=[Patch(color=c, alpha=sfs.ALPHA, lw=0, label=n) for n, c in
                       (("same", VERDICT_COLOUR["same compartment"]),
                        ("adjacent", VERDICT_COLOUR["adjacent and compatible"]),
                        ("incompat.", VERDICT_COLOUR["incompatible"]))],
              loc="upper right", frameon=False, handlelength=1.0, labelspacing=0.25,
              borderpad=0.1, handletextpad=0.4)
    sfs.panel_letter(fig, ax, "E")
    return ax


def panel_F(fig, S, N, left, bottom, height):
    R = _pair_rows(S, sides=("tests a call",))
    slots, cols, names, vals, err = [], [], [], [], []
    for _, r in R.iterrows():
        n = N[N["pair_set"].isin(GROUPS[r["group"]]) & (N["verdict"] == "consistent (same or adjacent)")]
        nm, nlo, nhi = (float(n["null_mean"].mean()), float(n["null_lo"].mean()), float(n["null_hi"].mean()))
        slots += [len(slots), len(slots) + 1]
        cols += [NAVY, GREY]
        names += [r["short"], "shuffled"]
        vals += [100 * r["consistent"], 100 * nm]
        err += [(100 * (r["consistent"] - r["lo"]), 100 * (r["hi"] - r["consistent"])),
                (100 * (nm - nlo), 100 * (nhi - nm))]
    ax = sfs.cond_axes(fig, left, bottom, len(slots), height)
    ax.set_ylim(0, 103)
    sfs.cond_plot(ax, [[v] for v in vals], colors=cols, kind="bar", points=False)
    ax.errorbar(slots, vals, yerr=np.array(err).T, fmt="none", ecolor="black", elinewidth=sfs.LINE_PT,
                alpha=sfs.ALPHA, zorder=4)
    four_ticks(ax, 0, 100)
    tilt(ax, names)
    ax.set_ylabel("Pairs consistent (%)")
    sfs.panel_letter(fig, ax, "F")
    return ax


def panel_G(fig, W, left, bottom, height):
    W = W[W["null"] == "genes shuffled, cluster sizes kept"].set_index("pairs")
    slots, cols, names, vals, pts = [], [], [], [], []
    for key, short in WITHHELD.items():
        if key not in W.index:
            continue
        r = W.loc[key]
        slots += [len(slots), len(slots) + 1]
        cols += [BLUE, GREY]
        names += [short, "shuffled"]
        vals += [r["kept_pct"], r["null_pct"]]
        pts += [[r["kept_pct_min"], r["kept_pct_max"]], []]
    ax = sfs.cond_axes(fig, left, bottom, len(slots), height)
    ax.set_ylim(0, 36)
    sfs.cond_plot(ax, [[v] for v in vals], colors=cols, kind="bar", points=False)
    ax.set_yticks([0, 10, 20, 30])
    rng = np.random.default_rng(0)
    for i, p in enumerate(pts):                         # the seed-to-seed spread, 75 % of the bar width
        if len(p):
            sfs.jitter_points(ax, i, p, cols[i], rng=rng, width=0.75 * sfs.BAR_FRAC)
    tilt(ax, names)
    ax.set_ylabel("Pairs in one module (%)")
    sfs.panel_letter(fig, ax, "G")
    return ax


def panel_H(fig, S, left, bottom, height):
    sets = (("questioned (computational annotation)", "computational", BLUE),
            ("likely wrong (experimental annotation)", "experimental", NAVY))
    slots, cols, names, vals = [], [], [], []
    for cls, short in SUSPECT.items():
        for key, _nm, col in sets:
            d = S[(S["conflict_set"] == key) & (S["class"] == cls)]
            slots.append(len(slots))
            cols.append(col)
            names.append(short)
            vals.append(int(d["conflicts"].iloc[0]) if len(d) else 0)
    ax = sfs.cond_axes(fig, left, bottom, len(slots), height)
    ax.set_ylim(0, 36)
    sfs.cond_plot(ax, [[v] for v in vals], colors=cols, kind="bar", points=False)
    ax.set_yticks([0, 10, 20, 30])
    ax.set_xticks(range(len(slots)))
    ax.set_xticklabels([""] * len(slots))
    for j, short in enumerate(SUSPECT.values()):
        sfs.group_line(ax, 2 * j, 2 * j + 1, short, y_axes=-0.10)
    for i, v in enumerate(vals):
        if not v:
            ax.text(i, 1, "none", ha="center", va="bottom", rotation=90, color=GREY,
                    fontsize=sfs.SMALL_PT)
    ax.set_ylabel("Conflicting calls")
    ax.legend(handles=[Patch(color=col, alpha=sfs.ALPHA, lw=0, label=nm) for _k, nm, col in sets],
              loc="upper left", frameon=False, handlelength=1.0, labelspacing=0.25, borderpad=0.1,
              handletextpad=0.4)
    sfs.panel_letter(fig, ax, "H")
    return ax


def panel_I(fig, O, left, bottom, height):
    O = O.set_index("label")
    ax = sfs.cond_axes(fig, left, bottom, len(ORDER), height)
    ax.set_ylim(0, 103)
    vals = [100 * O.loc[l, "route_overlap"] if l in O.index else np.nan for l in ORDER]
    cols = [TEAL if (l in O.index and bool(O.loc[l, "independent_in_kind"])) else BLUE for l in ORDER]
    sfs.cond_plot(ax, [[v] for v in vals], colors=cols, kind="bar", points=False)
    for i, v in enumerate(vals):
        if not (v > 0):
            ax.text(i, 2, "none", ha="center", va="bottom", rotation=90, color=GREY,
                    fontsize=sfs.SMALL_PT)
    four_ticks(ax, 0, 100)
    tilt(ax, [CLASSES[l][0] for l in ORDER])
    for t, c in zip(ax.get_xticklabels(), cols):
        t.set_color(c)
    ax.set_ylabel("Same route as the label (%)")
    sfs.panel_letter(fig, ax, "I")
    return ax


def figure(D):
    W, H = 7.2, 8.45
    fig = sfs.figure(W, H)
    sq, bh = 1.46, 1.46
    r1 = H - 0.34 - sq
    r2 = r1 - 1.56 - bh
    r3 = r2 - 1.26 - bh
    panel_A(fig, D["rel"], 0.62, r1, sq)
    panel_B(fig, D["rel"], D["cal"], 2.80, r1, sq)
    panel_C(fig, D["cal"], 5.10, r1, bh)
    panel_D(fig, D["cov"], 0.62, r2, sq)
    panel_E(fig, D["split"], 2.90, r2, bh)
    panel_F(fig, D["split"], D["null"], 4.90, r2, bh)
    panel_G(fig, D["wh"], 0.70, r3, bh)
    panel_H(fig, D["sus"], 3.00, r3, bh)
    panel_I(fig, D["ovl"], 5.10, r3, bh)
    hand = [Line2D([], [], color=CLASSES[c][1], ls=CLASSES[c][2], lw=sfs.DATA_LW, alpha=sfs.ALPHA,
                   label=CLASSES[c][0]) for c in ORDER]
    fig.legend(handles=hand, loc="upper left", bbox_to_anchor=(0.62 / W, (r1 - 0.72) / H), ncol=8,
               frameon=False, handlelength=1.2, columnspacing=0.7)
    hand2 = [Line2D([], [], color=BLUE, lw=sfs.DATA_LW, alpha=sfs.ALPHA, label="calibrated"),
             Line2D([], [], color=NAVY, lw=sfs.DATA_LW, alpha=sfs.ALPHA, label="raw model score"),
             Line2D([], [], color=GREY, lw=sfs.DATA_LW, alpha=sfs.ALPHA, label="shuffled labels (ref.)"),
             Line2D([], [], **sfs.REFLINE, label="perfect calibration"),
             Line2D([], [], color="black", lw=sfs.LINE_PT, label="raw model score (C)")]
    fig.legend(handles=hand2, loc="upper left", bbox_to_anchor=(0.62 / W, (r1 - 0.96) / H), ncol=5,
               frameon=False, handlelength=1.2, columnspacing=0.7)
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="/media/carruthers/mnt2/parascape/tier1_2026_12_03/data")
    ap.add_argument("--out", default="/media/carruthers/mnt2/parascape/tier1_2026_12_03")
    args = ap.parse_args(argv)
    for fn in os.listdir(FONTS) if os.path.isdir(FONTS) else []:
        if fn.lower().endswith(".ttf"):
            font_manager.fontManager.addfont(os.path.join(FONTS, fn))
    sfs.apply_style()
    D = read(args.data)
    fig = figure(D)
    probs = sfs.check_figure(fig)
    print("check_figure:", probs if probs else "clean")
    os.makedirs(args.out, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(args.out, f"figure_tier1_checks.{ext}"), dpi=300)
    plt.close(fig)
    print("wrote", os.path.join(args.out, "figure_tier1_checks.png"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
