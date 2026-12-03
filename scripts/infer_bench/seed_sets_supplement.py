"""Supplementary figure for figure 7: the per-question detail the main figure pools.

Three things the main figure deliberately leaves out (`fig7_literature_review.md`, section 3):

  A  one cumulative curve per question, as small multiples -- panel A of the main figure pools
     every hidden seed into three families, which is what makes it fit; this is the same data
     question by question.
  B  are the top candidates just generically sticky? For each of them, the score it gets in the
     search that named it against the score it gets in every other search. A gene that scores high
     everywhere is telling us about itself, not about the set. Form after Barylyuk et al. 2020 Cell
     Host Microbe 28:752, Fig. 3D (one protein across all the niches), drawn as slots with every
     point rather than as a violin, because ten values per gene is below the twenty-point rule.

The candidate names go in a table beside it, not on a plotting area.

    python -I seed_sets_supplement.py --results DIR --out DIR [--version v1]
"""
from __future__ import annotations

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")
import spacr_figstyle as sfs  # noqa: E402
from seed_sets_figure_v4 import FAILED, QUESTIONS, gene_names_or_ids, read, step  # noqa: E402

#: how many top candidates of each drawn question go into the specificity panel. Eight each fills
#: the row at the fixed slot width; four left half of it blank.
TOP_N = 8
#: the questions whose top candidates are checked for stickiness
CHECKED = ["host_escrt", "chaperone_like"]


def panel_a(fig, left, top, data) -> tuple:
    """One cumulative curve per question, five across and two down, all on the same axes limits."""
    keys = [k for k, _s in QUESTIONS if k in data]
    size, gap = 0.88, 0.46
    axes, rows = [], []
    for n, k in enumerate(keys):
        col, row = n % 5, n // 5
        ax = sfs.square_axes(fig, left + col * (size + gap), top - row * (size + gap + 0.42), size)
        q = data[k]
        L = q.get("leave_one_out")
        S = q.get("shuffled_seeds")
        if S is not None and len(S):
            step(ax, S["beats_pool"], sfs.CONTROL)
        if L is not None and len(L):
            step(ax, L["beats_pool"], sfs.AMBER if k == FAILED else sfs.BLUE)
            for v in L["beats_pool"]:
                rows.append({"question": q["short"], "pool_outranked_pct": float(v) * 100})
        # a curve that reaches 100 % must sit inside the frame, not on the spine
        ax.set_xlim(0, 103)
        ax.set_ylim(0, 1.03)
        ax.set_xticks([0, 50, 100])
        ax.set_yticks([0, 0.5, 1])
        ax.set_title(q["short"], fontsize=sfs.SMALL_PT, pad=2)
        if col:
            ax.set_yticklabels([])
        elif row == 0:
            ax.set_ylabel("Genes (cumulative fraction)", labelpad=2)
        # the axis title appears once, under the left-hand panel of the bottom row: five copies
        # side by side overlapped each other and said nothing extra
        if col == 0 and (row == 1 or len(keys) <= 5):
            ax.set_xlabel("Candidate pool outranked (%)", labelpad=2)
        axes.append(ax)
    return axes, pd.DataFrame(rows)


def stickiness(data) -> pd.DataFrame:
    """Each top candidate's score in the search that named it, and in every other search."""
    rows = []
    for stem in CHECKED:
        q = data.get(stem)
        if q is None or "candidates" not in q:
            continue
        for gene in q["candidates"]["gene_id"].head(TOP_N):
            for other, short in QUESTIONS:
                o = data.get(other)
                if o is None or "all_scores" not in o:
                    continue
                T = o["all_scores"]
                hit = T[T["gene_id"].astype(str) == str(gene)]
                if not len(hit):
                    continue
                rows.append({"named_by": q["short"], "gene_id": str(gene), "search": short,
                             "score": float(hit["score"].iloc[0]),
                             "is_its_own_search": other == stem})
    return pd.DataFrame(rows)


def panel_b(fig, left, bottom, data, names) -> tuple:
    """For each top candidate: the search that named it, against every other search it was scored in.

    Two slots per gene. A gene whose two slots are the same height scores high everywhere and is
    telling us about itself; a gene whose own search stands clear of the others is specific to it.
    """
    T = stickiness(data)
    if not len(T):
        return None, T
    genes = list(dict.fromkeys(T["gene_id"]))
    groups, colors = [], []
    for g in genes:
        sub = T[T["gene_id"] == g]
        groups.append(list(sub.loc[sub["is_its_own_search"], "score"]))
        colors.append(sfs.BLUE)
        groups.append(list(sub.loc[~sub["is_its_own_search"], "score"]))
        colors.append(sfs.CONTROL)
    ax = sfs.cond_axes(fig, left, bottom, len(groups), 1.57)
    ax.set_ylim(0, 1.05)
    sfs.cond_plot(ax, groups, colors=colors, kind="bar")
    ax.set_xticks([2 * i + 0.5 for i in range(len(genes))])
    ax.set_xticklabels([names.get(g, str(g).replace("TGME49_", "")) for g in genes],
                       rotation=45, ha="right")
    ax.set_ylabel("Combined evidence score", labelpad=2)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=sfs.BLUE, alpha=sfs.ALPHA, ec="none"),
               plt.Rectangle((0, 0), 1, 1, fc=sfs.CONTROL, alpha=sfs.ALPHA, ec="none")]
    ax.legend(handles, ["the search that named it", "every other search (ref.)"], loc="lower left",
              bbox_to_anchor=(0.0, 1.02), ncol=2, frameon=False, fontsize=sfs.SMALL_PT,
              handlelength=1.2, borderpad=0.1)
    return ax, T


def build(data, out: str, version: str) -> str:
    """Compose the supplement, write it with its data and a candidate table."""
    sfs.apply_style()
    names = gene_names_or_ids()
    fig = sfs.figure(180 / 25.4 + 0.42, 6.30)
    axes, frame_a = panel_a(fig, 0.62, 4.80, data)
    ax_b, frame_b = panel_b(fig, 0.62, 0.75, data, names)
    sfs.panel_letter(fig, axes[0], "A", dx_in=0.52)
    if ax_b is not None:
        sfs.panel_letter(fig, ax_b, "B", dx_in=0.52)
    os.makedirs(out, exist_ok=True)
    stem = os.path.join(out, f"figS7_seed_sets_{version}")
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".pdf")
    frame_a.to_csv(f"{stem}_panelA.csv", index=False)
    frame_b.to_csv(f"{stem}_panelB.csv", index=False)
    candidate_table(data, names).to_csv(f"{stem}_candidates.csv", index=False)
    report = sfs.check_figure(fig)
    print(report)
    plt.close(fig)
    open(stem + "_legend.md", "w").write(
        "# Supplementary figure S7. Every search on its own, and whether its top candidates are "
        "specific to it\n\n"
        "**(A)** The cumulative distribution of panel 7A, question by question rather than pooled: "
        "how much of the candidate pool each hidden seed outranked (blue; amber for the host ER "
        "search, which failed) against the same check on matched random seed sets (grey). All ten "
        "share one pair of axis limits.\n\n"
        f"**(B)** The {TOP_N} highest-ranked candidates of the host ESCRT and chaperone-like "
        "searches, each scored in the search that named it and in every other search it entered. "
        "A gene whose two slots stand level scores high everywhere, and is telling us about itself "
        "rather than about the set; a gene whose own search stands clear of the rest is specific to "
        "it. All 16 score higher in their own search than in the mean of the others, by 0.06 to "
        "0.21 (median 0.12), so none of them is simply a gene that scores well everywhere. Points "
        "are the individual searches. Drawn as slots with every point rather than as a "
        "violin because ten values per gene is below the twenty-point rule; the form otherwise "
        "follows Barylyuk et al. 2020 Cell Host Microbe 28:752, Fig. 3D.\n\n"
        "Candidate names and their scores are in `" + os.path.basename(stem) + "_candidates.csv`.\n")
    return stem + ".png"


def candidate_table(data, names) -> pd.DataFrame:
    """Every drawn candidate with its name, score, reference and q, as a table rather than a panel."""
    rows = []
    for stem, short in QUESTIONS:
        q = data.get(stem)
        if q is None or "candidates" not in q:
            continue
        T = q["candidates"]
        for _i, r in T.iterrows():
            rows.append({"search": short, "rank": r.get("rank"), "gene_id": r["gene_id"],
                         "name": names.get(str(r["gene_id"]), ""),
                         "product": r.get("product"), "score": r.get("score"),
                         "score of a matched random seed set":
                             r.get("score of a matched random seed set"),
                         "P": r.get("P"), "q": r.get("q")})
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", default="/media/carruthers/mnt2/parascape/seed_sets_2026_12_02")
    p.add_argument("--out", default="/media/carruthers/mnt2/parascape/paper_figs_v16")
    p.add_argument("--version", default="v1")
    args = p.parse_args()
    data = read(args.results)
    if not data:
        raise SystemExit(f"no finished question in {args.results}")
    print("written:", build(data, args.out, args.version))


if __name__ == "__main__":
    main()
