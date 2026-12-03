"""Supplementary figure: how certain is each label call (Einar 2026-12-02), and table S8 with the certainty.

Plots only: every number comes from fig34_compute.py --stages certainty (paper_figs_v16/data), i.e. from the
ParaScape package functions inference_findings.calibrated_correct, crossfit_correct, reliability_curve,
size_matched_p, bh_q, label_specificity, chance_corrected and ks_uniform.

  A  reliability: probability of being right (calibrated out of fold) against the share right, per label class;
     shuffled labels in grey
  B  P values against the uniform (quantile-quantile): calls, known genes held out, shuffled labels
  C  shuffled labels: mean probability of being right per class, black tick = chance rate
  D  probability of being right of every call, per label class
  E  information content of the called label, per class (broad labels low)
  F  certainty: probability of being right beyond a random label of the same size

    python -I figS_certainty.py [--out DIR] [--tables DIR ...]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
import fig34 as F15  # noqa: E402
import fig34_v16 as F16  # noqa: E402

OUT = F16.OUT
DATA = F16.DATA
V4, sfs = F15.V4, F15.sfs
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

GREY, NAVY, TEAL, LBLUE, BLUE, MAG, AMBER = F15.GREY, F15.NAVY, F15.TEAL, F15.LBLUE, F15.PARA, F15.MAG, F15.AMBER
#: label class -> (short name, colour, line style); colours follow the label kinds of figures 3-4
CLASSES = {"hyperLOPIT niche": ("hyperLOPIT", TEAL, "-"),
           "compartment (papers)": ("compartment", TEAL, "--"),
           "complex (CORUM human, copied by orthology)": ("CORUM", BLUE, "-"),
           "KEGG pathway (copied by orthology)": ("KEGG", MAG, "-"),
           "interaction module (STRING, measured in Toxoplasma)": ("STRING Tg", NAVY, "-"),
           "interaction module (STRING, copied by orthology)": ("STRING orth.", NAVY, "--"),
           "enzymatic function (EC class)": ("EC class", AMBER, "-"),
           "host-facing (papers)": ("host-facing", LBLUE, "-")}
ORDER = list(CLASSES)
#: reliability bins drawn only with at least this many held-out genes
MIN_BIN = 10
NEW_COLS = F16.CERTAINTY_COLS


def read(data=DATA):
    return {"cert": pd.read_csv(os.path.join(data, "call_certainty.csv"), dtype={"predicted": str}),
            "rel": pd.read_csv(os.path.join(data, "certainty_reliability.csv")),
            "ctl": pd.read_csv(os.path.join(data, "certainty_controls.csv")).set_index("label"),
            "pd": pd.read_csv(os.path.join(data, "certainty_p_distributions.csv.gz"))}


def ticks(ax):
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([CLASSES[c][0] for c in ORDER], rotation=90)


def qq(ax, p, colour, ls="-"):
    p = np.sort(np.asarray(p, float)[~np.isnan(p)])
    if not len(p):
        return
    exp = -np.log10((np.arange(1, len(p) + 1) - 0.5) / len(p))
    ax.plot(exp, -np.log10(p), color=colour, ls=ls, lw=sfs.DATA_LW, alpha=sfs.ALPHA)


def figure(D, nums):
    C, R, K, P = D["cert"], D["rel"], D["ctl"], D["pd"]
    W, H = 7.2, 5.95
    fig = sfs.figure(W, H)
    sq = 1.55
    top = H - 0.30
    row1 = top - sq
    # A reliability
    axA = sfs.square_axes(fig, 0.50, row1, sq)
    axA.plot([0, 100], [0, 100], **sfs.REFLINE)
    for lab in ORDER:
        name, col, ls = CLASSES[lab]
        r = R[(R["label"] == lab) & (R["control"] == "real") & (R["score"] == "p_correct") & (R["genes"] >= MIN_BIN)]
        axA.plot(100 * r["predicted"], 100 * r["observed"], color=col, ls=ls, lw=sfs.DATA_LW, alpha=sfs.ALPHA)
        s = R[(R["label"] == lab) & (R["control"] == "shuffled") & (R["genes"] >= MIN_BIN)]
        axA.plot(100 * s["predicted"], 100 * s["observed"], color=GREY, lw=0.7, alpha=sfs.ALPHA)
    axA.set_xlim(-3, 103)
    axA.set_ylim(-3, 103)
    axA.set_xlabel("Probability of being right (%)")
    axA.set_ylabel("Held-out genes right (%)")
    sfs.panel_letter(fig, axA, "A")
    nums["A"] = R.round(4).to_dict("records")
    # B quantile-quantile of P values
    axB = sfs.square_axes(fig, 2.60, row1, sq)
    groups = (("calls", BLUE, "-"), ("held-out known", TEAL, "-"), ("shuffled", GREY, "-"))
    mx = 0
    for g, col, ls in groups:
        p = P.loc[P["control"] == g, "p"].to_numpy(float)
        qq(axB, p, col, ls)
        mx = max(mx, -np.log10(np.nanmin(p)), -np.log10(0.5 / max(np.isfinite(p).sum(), 1)))
    axB.plot([0, mx], [0, mx], **sfs.REFLINE)
    axB.set_xlim(-0.1, mx * 1.03)
    axB.set_ylim(-0.1, mx * 1.03)
    axB.set_xlabel("Expected P (−log10)")
    axB.set_ylabel("Observed P (−log10)")
    sfs.panel_letter(fig, axB, "B")
    nums["B"] = {g: {"n": int((P["control"] == g).sum()),
                     "share_below_0.05": float(np.nanmean(P.loc[P["control"] == g, "p"] < 0.05))} for g, _, _ in groups}
    # C shuffled labels: mean probability of being right with the chance rate
    axC = sfs.cond_axes(fig, 4.98, row1, len(ORDER), sq)
    axC.set_ylim(0, 105)
    vals = [100 * K.loc[c, "negative_mean_p_correct_known"] for c in ORDER]
    sfs.cond_plot(axC, [[v] for v in vals], colors=[GREY] * len(ORDER), kind="bar", points=False)
    for i, c in enumerate(ORDER):
        ch = 100 * K.loc[c, "negative_chance_rate"]
        axC.plot([i - 0.38, i + 0.38], [ch, ch], color="black", lw=1.0, solid_capstyle="butt")
    ticks(axC)
    axC.set_ylabel("Probability of being right (%)")
    sfs.panel_letter(fig, axC, "C")
    nums["C"] = K[["negative_mean_p_correct_known", "negative_chance_rate", "negative_held_out_right",
                   "negative_ks_P"]].round(4).to_dict("index")
    # D-F distributions over the calls
    row2 = 0.86
    hh = 1.55
    specs = (("D", "p_correct", "Probability of being right (%)", 100, (0, 105)),
             ("E", "label_information_bits", "Information content (bits)", 1, None),
             ("F", "certainty", "Certainty (%)", 100, (0, 105)))
    left = 0.50
    for letter, col, ylab, k, ylim in specs:
        ax = sfs.cond_axes(fig, left, row2, len(ORDER), hh)
        data = [k * C.loc[C["label"] == c, col].to_numpy(float) for c in ORDER]
        if ylim is None:
            hi = np.nanmax(np.concatenate(data))
            ylim = (0, hi * 1.08)
        ax.set_ylim(*ylim)
        lo = ylim[0] + 0.02 * (ylim[1] - ylim[0])
        hi = ylim[1] - 0.02 * (ylim[1] - ylim[0])
        sfs.cond_plot(ax, [np.clip(d, lo, hi) for d in data], colors=[CLASSES[c][1] for c in ORDER], many="violin")
        ticks(ax)
        ax.set_ylabel(ylab)
        sfs.panel_letter(fig, ax, letter)
        nums[letter] = {CLASSES[c][0]: {"n": int(len(d)), "median": float(np.nanmedian(d))} for c, d in zip(ORDER, data)}
        left += len(ORDER) * sfs.SLOT_IN + 0.64
    hand = [Line2D([], [], color=CLASSES[c][1], ls=CLASSES[c][2], lw=sfs.DATA_LW, alpha=sfs.ALPHA,
                   label=CLASSES[c][0]) for c in ORDER]
    fig.legend(handles=hand, loc="upper left", bbox_to_anchor=(0.06 / W, (row1 - 0.44) / H), ncol=4,
               frameon=False, handlelength=1.6, columnspacing=1.0)
    hand2 = [Line2D([], [], color=c, lw=sfs.DATA_LW, alpha=sfs.ALPHA, label=g) for g, c in
             (("calls", BLUE), ("known genes held out", TEAL), ("shuffled labels", GREY))]
    hand2 += [Line2D([], [], **sfs.REFLINE, label="perfect calibration / uniform P"),
              Line2D([], [], color="black", lw=1.0, label="chance rate (C)")]
    fig.legend(handles=hand2, loc="upper left", bbox_to_anchor=(0.06 / W, (row1 - 0.86) / H), ncol=3,
               frameon=False, handlelength=1.6, columnspacing=1.0)
    return fig


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--data", default=DATA, help="output folder of fig34_compute.py")
    ap.add_argument("--tables", action="append", default=[],
                    help="also write supp_table_S8_novelty_of_all_calls.csv into this folder (repeatable)")
    args = ap.parse_args(argv)
    F16.DATA = args.data
    V4.style()
    D = read(args.data)
    nums = {"controls": D["ctl"].round(4).reset_index().to_dict("records")}
    fig = figure(D, nums)
    probs = sfs.check_figure(fig)
    print("check_figure:", probs if probs else "clean")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(args.out, f"figS_certainty.{ext}"), dpi=300)
    plt.close(fig)
    C = D["cert"]
    nums["per_label"] = C.groupby("label").agg(n=("p_correct", "size"), median_p_correct=("p_correct", "median"),
                                               q_below_005=("q_value", lambda q: int((q < 0.05).sum())),
                                               median_certainty=("certainty", "median"),
                                               median_bits=("label_information_bits", "median")).round(4).to_dict("index")
    json.dump(nums, open(os.path.join(args.out, "figS_certainty_numbers.json"), "w"), indent=1, default=str)
    for d in [args.out] + args.tables:                   # table S8, written by fig34_v16.tables
        F16.tables(out=d, s8_only=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
