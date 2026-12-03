"""Figure 7 v5: seed-set searches, with the evidence matrix as circles (Einar, 2026-12-03).

v5 differs from v4 in panel D alone. A heatmap cell is now a CIRCLE: colour carries the value
as before, and AREA carries how much data backs the cell, drawn with the package helper
`figstyle.circle_heatmap` so every figure of this paper shares one implementation.

Untested cells carry the mark the helper draws, and the legend explains it. v4 left them
blank, which was wrong: Einar's standing rule is that white reads as a value, and the
per-level counts this module now reports prove the point -- v4 drew "no member could be
tested at all" and "every member was tested and nothing was found" as the same empty square.

What follows is v4's description, which still holds for the other three panels.

v3 was four bar charts and a full page of air. Einar: "way too much whitespace, and don't only use
bar graphs -- check the literature how these types of data are generally shown." The review is
`/media/carruthers/mnt2/parascape/fig7_literature_review.md`; its governing finding is that
"candidate pool outranked (%)" is a percentile rank, and the field summarises many such numbers as
a CUMULATIVE DISTRIBUTION, never one bar per question (GeneMANIA, Mostafavi et al. 2008 Genome Biol
9(Suppl 1):S4, Fig. 8, over 300 GO categories). Bars in that literature compare METHODS, not
questions. The cumulative distribution of the positives' ranks is the ROC curve, so this gives
ROC's information on an axis a parasitologist reads directly.

  A  cumulative curves: hidden seeds, held-out genes, host ER, matched random   (does it work)
  B  slope plot, one line per question from its own matched random reference    (and for which)
  C  ranked-score curves over the whole pool, two questions                     (what it found)
  D  the evidence heatmap, levels as rows, questions as columns                 (why they belong)

Every number is read from the files `parascape.seed_sets` and `parascape.seed_set_features` wrote.

    python -I seed_sets_figure_v4.py --results DIR --out DIR [--version v4]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SKILL = "/home/carruthers/.claude/skills/spacr-graphs"
sys.path.insert(0, SKILL)
import spacr_figstyle as sfs  # noqa: E402
sys.path.insert(0, ROOT)
from parascape import figstyle as FS  # noqa: E402  (the shared circle helper)

#: the questions, in the one order the whole figure uses (panel B legend and panel D columns)
QUESTIONS = [
    ("host_escrt", "host ESCRT"), ("chaperone_like", "chaperone"),
    ("host_nuclear", "host nucleus"), ("myr_dependent", "MYR export"),
    ("gra45_clients", "GRA45 clients"), ("cyst_wall", "cyst wall"),
    ("rhoptry_injected", "ROP injected"), ("rhoptry_retained", "ROP retained"),
    ("apicoplast_no_signal", "apicoplast"), ("host_er_recruitment", "host ER"),
]
#: the question that failed: it gets its own line family so the failure reads without a word
FAILED = "host_er_recruitment"
#: the two questions whose candidate ranking is drawn in panel C
RANKED = [("host_escrt", "host ESCRT"), ("chaperone_like", "chaperone-like")]
#: panel D rows, in order. Sequence is NOT among them: every one of these sets is secretory, so it
#: sat at the floor of the scale in all ten columns and crushed the levels that do differ.
LEVELS = [("why_domains", "domains"), ("why_motifs", "motifs"),
          ("why_secondary_structure", "secondary structure"), ("why_structure_summary", "fold")]

MM = 1 / 25.4                       # the layout is specified in millimetres
A4_LIVE = 180 * MM                  # 210 mm page, 15 mm margins


def read(folder: str) -> dict:
    """Every table the two modules wrote, per question. A question without files is simply absent."""
    out = {}
    for stem, short in QUESTIONS:
        if not os.path.exists(os.path.join(folder, f"{stem}.DONE")):
            continue
        q = {"stem": stem, "short": short}
        for what in ("candidates", "leave_one_out", "held_out_check", "all_scores",
                     "shuffled_seeds", "why_domains", "why_motifs", "why_secondary_structure",
                     "why_structure_summary", "why_levels"):
            path = os.path.join(folder, f"{stem}_{what}.csv")
            if os.path.exists(path):
                q[what] = pd.read_csv(path)
        path = os.path.join(folder, f"{stem}_index.json")
        if os.path.exists(path):
            q["index"] = json.load(open(path))
        out[stem] = q
    return out


def gene_names_or_ids(path: str | None = None) -> dict:
    """gene id -> the name a biologist uses (GRA35, MYR1), where ToxoDB records one."""
    path = path or os.path.join(ROOT, "parascape", "data", "toxodb_identity.tsv")
    if not os.path.exists(path):
        return {}
    T = pd.read_csv(path, sep="\t", usecols=["gene_id", "gene_name"], dtype=str)
    return {str(g): str(n) for g, n in zip(T["gene_id"], T["gene_name"])
            if isinstance(n, str) and n.strip() not in ("", "nan", "N/A")
            and not n.startswith("TGME49")}


def step(ax, values, color, label=None, lw=None):
    """One cumulative step curve: the share of genes at or below each value."""
    v = np.sort(np.asarray(values, float))
    v = v[np.isfinite(v)]
    if not len(v):
        return 0
    y = np.arange(1, len(v) + 1) / len(v)
    ax.step(np.concatenate([[0], v]) * 100, np.concatenate([[0], y]), where="post", color=color,
            lw=lw or sfs.DATA_LW, alpha=sfs.ALPHA, label=label)
    return len(v)


# ---------------------------------------------------------------------------------- panels
def panel_a(fig, left, bottom, size, data) -> tuple:
    """Cumulative distribution of how much of the candidate pool each hidden gene outranked.

    Three families of genes on one axis, which is what lets this single panel carry all ten
    questions: every seed hidden from one of the nine working searches; every seed of the one
    search that failed; and the genes that were deliberately never given to a search at all. The
    grey is the same check run on seed sets drawn to match the given genes.
    """
    ax = sfs.square_axes(fig, left, bottom, size)
    families = {"seeds hidden, 9 searches": ([], sfs.BLUE), "seeds hidden, host ER": ([], sfs.AMBER),
                "genes kept out": ([], sfs.TEAL), "matched random genes (ref.)": ([], sfs.CONTROL)}
    for stem, _short in QUESTIONS:
        q = data.get(stem)
        if q is None:
            continue
        L = q.get("leave_one_out")
        if L is not None and len(L):
            key = "seeds hidden, host ER" if stem == FAILED else "seeds hidden, 9 searches"
            families[key][0].extend(L["beats_pool"].astype(float))
        H = q.get("held_out_check")
        if H is not None and len(H):
            H = H[H["role"].astype(str).str.startswith("held-out positive") & H["rank"].notna()]
            families["genes kept out"][0].extend(1 - (H["rank"] - 1) / H["of"])
        S = q.get("shuffled_seeds")
        if S is not None and len(S):
            families["matched random genes (ref.)"][0].extend(S["beats_pool"].astype(float))
    counts, rows = {}, []
    for name, (values, color) in families.items():
        counts[name] = step(ax, values, color, label=name)
        for v in values:
            rows.append({"family": name, "pool_outranked_pct": float(v) * 100})
    # a curve that reaches 100 % must sit inside the frame, not on the spine
    ax.set_xlim(0, 103)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel("Candidate pool outranked (%)", labelpad=2)
    ax.set_ylabel("Genes (cumulative fraction)", labelpad=2)
    ax.legend(loc="upper left", frameon=False, fontsize=sfs.SMALL_PT, handlelength=1.4,
              borderpad=0.1, labelspacing=0.25)
    return ax, pd.DataFrame(rows), counts


def panel_b(fig, left, bottom, width, height, data) -> tuple:
    """Each question from its own matched random reference to what it actually reached.

    Two positions on the x axis and one line per question, so the whole comparison costs a fifth of
    the width ten pairs of bars would. The one search that failed is the only line that descends.
    """
    ax = sfs.free_axes(fig, left, bottom, width, height, kind="other")
    rows = []
    for stem, short in QUESTIONS:
        q = data.get(stem)
        if q is None or "index" not in q:
            continue
        i = q["index"]
        a, b = i.get("shuffled_seed_mean"), i.get("leave_one_out_mean_beats_pool")
        if a is None or b is None:
            continue
        color = sfs.AMBER if stem == FAILED else sfs.BLUE
        ax.plot([0, 1], [a * 100, b * 100], color=color, lw=sfs.DATA_LW, alpha=sfs.ALPHA,
                label=short)
        rows.append({"question": short, "matched_random_pct": a * 100, "observed_pct": b * 100,
                     "descends": b < a})
    ax.set_xlim(-0.28, 1.28)
    ax.set_ylim(0, 105)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["matched\nrandom", "genes\ngiven"])
    ax.set_ylabel("Candidate pool outranked (%)", labelpad=2)
    ax.tick_params(axis="x", length=0)
    return ax, pd.DataFrame(rows)


def panel_c(fig, left, bottom, size, data) -> tuple:
    """Where the top candidates sit on the whole ranked pool, for two questions.

    A score of 0.08 to 0.29 above the matched reference means nothing as ten rectangles; it means a
    great deal once the tail it sits on top of is visible (Young et al. 2019 Nat Commun 10:3963,
    Fig. 2d).
    """
    ax = sfs.square_axes(fig, left, bottom, size)
    rows = []
    for (stem, label), color in zip(RANKED, (sfs.BLUE, sfs.NAVY)):
        q = data.get(stem)
        if q is None or "all_scores" not in q:
            continue
        T = q["all_scores"].copy()
        T = T[~T["is_seed"].astype(bool)] if "is_seed" in T else T
        gap = (T["score"] - T["score of a matched random seed set"]).to_numpy(float)
        gap = gap[np.isfinite(gap)]
        gap = np.sort(gap)[::-1]
        ax.plot(np.arange(1, len(gap) + 1), gap, color=color, lw=sfs.DATA_LW, alpha=sfs.ALPHA,
                label=label)
        for r, v in enumerate(gap, 1):
            rows.append({"question": label, "rank": r, "score_above_matched_random": float(v)})
    ax.axhline(0, **sfs.REFLINE)
    ax.plot([], [], label="matched random sets (ref.)", **sfs.REFLINE)
    ax.set_xscale("log")
    ax.set_xlim(1, max((int(x["rank"]) for x in rows), default=10))
    ax.set_xlabel("Candidate rank", labelpad=2)
    ax.set_ylabel("Score above matched random sets", labelpad=2)
    ax.legend(loc="upper right", frameon=False, fontsize=sfs.SMALL_PT, handlelength=1.4,
              borderpad=0.1, labelspacing=0.25)
    return ax, pd.DataFrame(rows)


def panel_d(fig, left, bottom, cell, data) -> tuple:
    """Which kind of shared feature explains each set: levels as rows, searches as columns.

    Colour is the strongest enrichment at that level. The AREA of each circle is how many members
    of the set the level could be read on at all -- a different question, and one that was
    invisible while these were squares. Three states, kept apart by the helper because a missing
    value IS the mask and so the two cannot drift apart:

    * **a mark and no circle** -- nothing could be read: no member carries an InterPro entry, or
      none has a structural model.
    * **a pale, full-size circle** -- the level was read on the members and nothing came of it.
      That is a result, not an absence.
    * **a dark circle** -- a strong shared feature, its size saying how much of the set backs it.

    Drawn by `figstyle.circle_heatmap`, shared with the other figures of this paper.
    """
    keys = [k for k, _s in QUESTIONS if k in data]
    levels = [n for _w, n in LEVELS]
    values = np.full((len(levels), len(keys)), np.nan)
    support = np.zeros_like(values)
    rows = []
    for j, k in enumerate(keys):
        T = data[k].get("why_levels")
        if T is None or not len(T):
            continue
        T = T.set_index("level")
        for i, level in enumerate(levels):
            if level not in T.index:
                continue
            r = T.loc[level]
            members, q = float(r["members tested"]), float(r["strongest q"])
            support[i, j] = members
            if members > 0 and np.isfinite(q):
                values[i, j] = -np.log10(max(q, 1e-6))
            rows.append({"level": level, "question": data[k]["short"],
                         "members tested": int(members), "of members": int(r["of members"]),
                         "features tested": int(r["features tested"]),
                         "features at q < 0.05": int(r["features at q < 0.05"]),
                         "strongest q": q,
                         "drawn as": "circle" if np.isfinite(values[i, j]) else "not tested"})
    ax = FS.circle_heatmap_axes(fig, left, bottom, len(keys), len(levels), cell_in=cell)
    cmap = matplotlib.colormaps["YlGnBu"]
    top = float(np.nanmax(values)) if np.isfinite(values).any() else 1.0
    norm = matplotlib.colors.Normalize(vmin=0, vmax=top)
    scale = FS.circle_heatmap(ax, values, support, cmap, norm, cell_in=cell)
    ax.set_xticklabels([data[k]["short"] for k in keys], rotation=45, ha="right")
    ax.set_yticklabels(levels)
    box = ax.get_position()
    w, _h = fig.get_size_inches()
    cax = fig.add_axes([box.x1 + 0.016, box.y0, 0.013, box.height])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label("Strongest enrichment (-log₁₀ q)", labelpad=2)
    cb.outline.set_linewidth(sfs.AXIS_LW)
    # the key carries its own words, so it needs real width, not a sliver beside the colour bar
    kax = fig.add_axes([(left + len(keys) * cell + 0.82) / w, box.y0, 1.05 / w, box.height])
    FS.circle_size_key(kax, scale, title="Members tested")
    return ax, pd.DataFrame(rows)


# ---------------------------------------------------------------------------------- the figure
def build(data, out: str, version: str) -> tuple:
    """Compose the figure, write it with its per-panel data, its legend and its provenance."""
    sfs.apply_style()
    # Row 1 packs to the full live width: a square, a narrow slope plot, a square, with only the
    # room each value axis needs between them. Row 2 is the transposed heatmap and its colour bar.
    side = 2.05                                       # 52 mm square plot areas
    fig = sfs.figure(A4_LIVE + 0.42, 6.15)
    panels, frames = {}, {}
    row1 = 3.60
    panels["A"], frames["A"], counts = panel_a(fig, 0.56, row1, side, data)
    panels["B"], frames["B"] = panel_b(fig, 3.55, row1, 1.05, side, data)
    panels["C"], frames["C"] = panel_c(fig, 5.22, row1, side, data)
    # 14 mm cells so the heatmap and its colour bar reach the full live width
    panels["D"], frames["D"] = panel_d(fig, 1.16, 0.95, 0.44, data)
    for letter, ax in panels.items():
        sfs.panel_letter(fig, ax, letter, dx_in=0.62 if letter == "B" else
                         (0.98 if letter == "D" else 0.52))
    os.makedirs(out, exist_ok=True)
    stem = os.path.join(out, f"fig7_seed_sets_{version}")
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".pdf")
    for letter, frame in frames.items():
        if frame is not None and len(frame):
            frame.to_csv(f"{stem}_panel{letter}.csv", index=False)
    report = sfs.check_figure(fig)
    print(report)
    size = fig.get_size_inches()
    plt.close(fig)
    open(stem + "_legend.md", "w").write(legend(data, counts, frames))
    open(stem + "_provenance.md", "w").write(provenance(data, report, size))
    return stem + ".png", counts


def legend(data, counts, frames) -> str:
    """The figure legend: each panel, the caveats, and what a blank heatmap cell means."""
    L = ["# Figure 7. From a handful of genes a user trusts to candidates, with how far to trust them",
         "",
         "**Status: PRELIMINARY.** Every number comes from `parascape.seed_sets` (the ranking and "
         "its two checks) and `parascape.seed_set_features` (what the members share); the drawing "
         "script computes nothing. Ten seed sets were curated gene by gene from the primary "
         "literature, each gene with the experiment it comes from "
         "(`parascape/data/seed_set_queries.tsv`). Genes marked held-out positive or negative "
         "control were never given to a ranking.", ""]
    L += [f"**(A)** Cumulative distribution of how much of the candidate pool a gene outranked. "
          f"Every seed was hidden in turn and looked for again from the others: "
          f"{counts.get('seeds hidden, 9 searches', 0)} hidden seeds over the nine searches that "
          f"worked (blue) and {counts.get('seeds hidden, host ER', 0)} over the host ER search that "
          f"did not (amber). Green: {counts.get('genes kept out', 0)} genes that were deliberately "
          f"never given to a search and should still be found. Grey: the same check on "
          f"{counts.get('matched random genes (ref.)', 0):,} genes from seed sets drawn to match "
          f"the given genes on recorded partners and on how alike they are to every other gene. A "
          f"curve pressed against the right-hand edge means almost every gene beat almost the whole "
          f"pool. Form after Mostafavi et al. 2008 Genome Biol 9(Suppl 1):S4, Fig. 8, which "
          f"summarises many questions as a cumulative distribution rather than one bar each.", ""]
    L += ["**(B)** Each search from its own matched random reference to what it reached, one line "
          "per search, in the order of the panel D columns. Host ER is the only line that "
          "descends.", ""]
    L += ["**(C)** The whole ranked candidate pool of two searches, as the combined evidence score "
          "MINUS the score the same gene gets from matched random seed sets. The score itself "
          "barely varies among the top ten, because they are all near the top of the pool; what "
          "separates them is how much the given genes added. Rank is on a logarithmic axis so the "
          "head of the tail is visible. The ten highest-ranked genes are, for host ESCRT: GRA35, "
          "MYR1, GRA28, GRA33, GRA31, GRA32, RON4, GRA57, GRA44, NSM; and for chaperone-like: "
          "MIC20, GRA76, MIC11, MIC10, MIC21, TGME49_239752, MIC5, CLP1, MIC17A, SUB1. Form after "
          "Young et al. 2019 Nat Commun 10:3963, Fig. 2d.", ""]
    L += ["**(D)** What the members of each set share, read against background gene sets matched "
          "for length, hydrophobicity and low-complexity share. **Colour** is the strongest "
          "enrichment at that level, as -log₁₀ of its false-discovery rate. **Circle "
          "area** is how many members of the set the level could be read on at all: a domain test "
          "needs the member to carry an InterPro entry, a fold test needs it to have a structural "
          "model, and those differ sharply between these sets. **A cross with no circle** marks a "
          "level that could not be read on a single member -- nothing was looked at. All five such "
          "cells are on the domain level, and each means that no member of that set carries an "
          "InterPro entry at all: a statement about what has been ANNOTATED, not a claim that "
          "those proteins have no domains. **A pale full-size circle** is a level that was read "
          "and came back with nothing, which is a result and not an absence; the two are only "
          "confusable if such a cell is left blank, which is why it is not. The size key gives the "
          "circle areas, the colour bar the colours. **A fifth level, sequence, is not drawn**: "
          "every one of these sets is secretory, so every one is enriched for signal peptides, "
          "charge and composition at the floor of the scale, and the row would only repeat this "
          "sentence while crushing the four levels that do differ. Every count behind every "
          "circle, and the sequence tests, are in `*_why_levels.csv` and `*_why_sequence.csv`.", ""]
    for stem, short in QUESTIONS:
        q = data.get(stem)
        if q is None:
            continue
        i = q.get("index", {})
        bits = [f"**{short}**: {len(i.get('seeds', []))} genes given"]
        if i.get("pool_size") and i.get("universe") and i["pool_size"] < i["universe"]:
            bits.append(f"a required label left {i['pool_size']:,} of {i['universe']:,} genes as "
                        f"candidates")
        if i.get("shuffled_seed_P") is not None:
            bits.append(f"P = {i['shuffled_seed_P']:.3f} against the matched random seed sets")
        L.append("- " + "; ".join(bits) + ".")
    L += ["", "**Two searches are not independent of each other.** The host-nucleus and the "
          "MYR-export searches were asked as separate questions, but their curated seed sets are "
          "almost the same genes -- the effectors shown to reach the host nucleus are largely the "
          "same ones shown to need MYR1 to get there. Their lines agree in B and their columns "
          "agree in D because they are nearly the same search, not because one confirms the other.",
          ""]
    L += ["**The host ESCRT list is partly circular at its top.** GRA35, its first candidate, earns "
          "its host-edge score from affinity purifications (PRIDE PXD080696) published in the same "
          "manuscript as two of the given genes, EAF1 and GRA14. MYR1, the second, is supported by "
          "an independent study (PXD016383). The candidates below them draw on no pull-down of "
          "their own.", ""]
    L += ["**Held out as an independent check.** The pooled imaging screen of host TSG101 "
          "recruitment is in no view of the clustering and in none of the four evidence channels, "
          "so it was never an input to the host ESCRT search; where it puts its hits is in "
          "`host_escrt_independent_screen.csv`.", ""]
    L += ["Fonts: Open Sans; the Light weight is not installed on this machine and falls back to "
          "Regular.", ""]
    return "\n".join(L) + "\n"


def provenance(data, report, size) -> str:
    """Where every number came from, what changed from v3, and what the layout check said."""
    L = ["# Provenance", "",
         "Figure drawn by `scripts/infer_bench/seed_sets_figure_v4.py` from the files written by "
         "`scripts/infer_bench/seed_sets_run.py`, which calls only `parascape.seed_sets` and "
         "`parascape.seed_set_features`. The numbers are identical to v3; only the forms and the "
         "layout changed.", "",
         f"Canvas {size[0] * 25.4:.0f} x {size[1] * 25.4:.0f} mm (A4 live width is 180 mm).", "",
         "## What changed from v3, and why", "",
         "Design follows `/media/carruthers/mnt2/parascape/fig7_literature_review.md`.", "",
         "- The twenty paired bars of v3 panel A became one cumulative distribution (A) and one "
         "slope plot (B). \"Candidate pool outranked\" is a percentile rank, and the field plots "
         "the distribution of such a number, not one bar per question (Mostafavi et al. 2008, "
         "Fig. 8; bars in that literature compare methods, not questions).",
         "- v3 panel B, five bars of nearly equal height, is gone: those genes are now the green "
         "line family of panel A, measured on the same axis as everything else.",
         "- v3 panels C and D, twenty near-identical rectangles over a 0.08-0.29 range, became one "
         "ranked-score curve panel over the whole pool (Young et al. 2019, Fig. 2d).",
         "- The heatmap is transposed to four rows by ten columns, which is what lets it fill a row "
         "instead of forcing an empty column beside it.",
         "- Untested heatmap cells are blank. v3 marked them with crosses, which are symbol markers "
         "on the plotting area.",
         "- `parascape.seed_sets.shuffled_seeds` now keeps every hidden gene of the control, not "
         "only the mean per draw, because the grey curve of panel A is a distribution over genes.",
         "", "## Files read", ""]
    for stem, short in QUESTIONS:
        q = data.get(stem)
        if q is None:
            L.append(f"- {short}: not finished when this figure was drawn.")
            continue
        L.append(f"- {short}: " + ", ".join(f"`{stem}_{w}.csv`" for w in sorted(q)
                                            if w not in ("stem", "short", "index")) + ".")
    L += ["", "## Layout check (`spacr_figstyle.check_figure`)", "",
          ("\n".join(f"- {x}" for x in report) if report else "- nothing flagged."), ""]
    return "\n".join(L) + "\n"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", default="/media/carruthers/mnt2/parascape/seed_sets_2026_12_02")
    p.add_argument("--out", default="/media/carruthers/mnt2/parascape/paper_figs_v16")
    p.add_argument("--version", default="v4")
    args = p.parse_args()
    data = read(args.results)
    if not data:
        raise SystemExit(f"no finished question in {args.results}")
    print(f"questions: {', '.join(data)}")
    path, counts = build(data, args.out, args.version)
    print("genes per family:", counts)
    print("written:", path)


if __name__ == "__main__":
    main()
