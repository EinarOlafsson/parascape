"""Figure 7: a handful of genes you trust, and what the data make of them (Einar, 2026-12-02).

One claim: from one to fourteen genes a user already believes belong together, ParaScape names more
members of the set, says how far to trust each one against matched random seed sets, and says what
the members share.

  A  each given gene hidden and looked for again, against matched random seed sets   (is it real)
  B  genes deliberately NOT given, and where the ranking puts them                   (does it work)
  C  the host ESCRT candidates, each against what a random matched seed set scores it (what it found)
  D  the chaperone-like candidates, the same way                                      (and again)
  E  what the members share, level by level, against a matched background             (why they belong)
  F  structural neighbours among the members, against the same background             (the fold case)

Every number is read from the files `parascape.seed_sets` and `parascape.seed_set_features` wrote;
this script computes nothing of its own.

    python -I seed_sets_figure.py --results DIR --out DIR [--version v1]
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

#: the questions, in the order they are told, with the short name a tick can carry
QUESTIONS = [
    ("host_escrt", "host ESCRT"), ("chaperone_like", "chaperone"),
    ("host_nuclear", "host nucleus"), ("myr_dependent", "MYR export"),
    ("gra45_clients", "GRA45 clients"), ("cyst_wall", "cyst wall"),
    ("rhoptry_injected", "ROP injected"), ("rhoptry_retained", "ROP retained"),
    ("apicoplast_no_signal", "apicoplast"), ("host_er_recruitment", "host ER"),
]
#: the stage-2 levels, in the order they are read
#: the levels drawn in panel E. Sequence is NOT among them: every one of these sets is secretory,
#: so every one is enriched for signal peptides at the floor of the scale, and a column that is the
#: same maximum in every row only repeats what the legend can say in a sentence.
LEVELS = [("why_domains", "domains"), ("why_motifs", "motifs"),
          ("why_secondary_structure", "secondary structure"), ("why_structure_summary", "fold")]
PLOT_H = 1.57                       # 40 mm plot height, shared by every panel row
A4_W = 8.27                         # 210 mm


def gene_names(path: str | None = None) -> dict:
    """gene id -> the name a biologist uses (GRA35, MYR1), where ToxoDB records one."""
    path = path or os.path.join(ROOT, "parascape", "data", "toxodb_identity.tsv")
    if not os.path.exists(path):
        return {}
    T = pd.read_csv(path, sep="\t", usecols=["gene_id", "gene_name"], dtype=str)
    return {str(g): str(n) for g, n in zip(T["gene_id"], T["gene_name"])
            if isinstance(n, str) and n.strip() not in ("", "nan", "N/A")
            and not n.startswith("TGME49")}


def gene_label(gene_id: str, names: dict) -> str:
    """A gene as a tick label: its name where it has one, else the short identifier."""
    return names.get(str(gene_id), str(gene_id).replace("TGME49_", ""))


def read(folder: str) -> dict:
    """Every table the two modules wrote, per question. A question without files is simply absent."""
    out = {}
    for stem, short in QUESTIONS:
        if not os.path.exists(os.path.join(folder, f"{stem}.DONE")):
            continue
        q = {"stem": stem, "short": short}
        for what in ("candidates", "leave_one_out", "held_out_check", "all_scores", "motifs",
                     "independent_screen", "why_sequence", "why_domains", "why_motifs",
                     "why_added_only_domains", "why_structure_pairs",
                     "why_structure_fold_not_sequence", "why_secondary_structure", "why_order",
                     "why_structure_summary", "sequence_vs_all"):
            path = os.path.join(folder, f"{stem}_{what}.csv")
            if os.path.exists(path):
                q[what] = pd.read_csv(path)
        path = os.path.join(folder, f"{stem}_index.json")
        if os.path.exists(path):
            q["index"] = json.load(open(path))
        out[stem] = q
    return out


# ---------------------------------------------------------------------------------- panels
def panel_a(fig, left, bottom, data) -> tuple:
    """Each given gene hidden and looked for again, beside matched random seed sets.

    Two slots per question: the given genes (every one a point over the bar) and the matched random
    seed sets put through the same check. A question with one given gene has nothing to hide it
    from, so its slot says so.
    """
    keys = [k for k, _s in QUESTIONS if k in data]
    groups, colors, labels, missing = [], [], [], []
    for k in keys:
        q = data[k]
        L = q.get("leave_one_out")
        mine = list(L["beats_pool"] * 100) if L is not None and len(L) else []
        idx = q.get("index", {})
        shuffled = idx.get("shuffled_seed_mean")
        groups.append(mine)
        colors.append(sfs.BLUE)
        labels.append(q["short"])
        groups.append([shuffled * 100] if shuffled is not None else [])
        colors.append(sfs.CONTROL)
        labels.append("")
        if not mine:
            missing.append(len(groups) - 2)
        if shuffled is None:
            missing.append(len(groups) - 1)
    ax = sfs.cond_axes(fig, left, bottom, len(groups), PLOT_H)
    ax.set_ylim(0, 105)
    sfs.cond_plot(ax, groups, colors=colors, kind="bar")
    for i in missing:
        ax.text(i, 4, "n/s", ha="center", va="bottom", rotation=90, color=sfs.CONTROL,
                fontsize=sfs.SMALL_PT)
    ax.set_xticks([2 * j + 0.5 for j in range(len(keys))])
    ax.set_xticklabels([data[k]["short"] for k in keys], rotation=45, ha="right")
    ax.set_ylabel("Candidate pool outranked (%)", labelpad=2)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=sfs.BLUE, alpha=sfs.ALPHA, ec="none"),
               plt.Rectangle((0, 0), 1, 1, fc=sfs.CONTROL, alpha=sfs.ALPHA, ec="none")]
    ax.legend(handles, ["genes given", "matched random genes (ref.)"], loc="lower left",
              bbox_to_anchor=(0.0, 1.02), ncol=2, frameon=False, fontsize=sfs.SMALL_PT,
              handlelength=1.2, borderpad=0.1)
    rows = []
    for k in keys:
        q = data[k]
        L = q.get("leave_one_out")
        idx = q.get("index", {})
        rows.append({"question": q["short"], "genes given": len(L) if L is not None else 0,
                     "mean pool outranked (%)": float(L["beats_pool"].mean() * 100) if L is not None
                     and len(L) else np.nan,
                     "matched random mean (%)": (idx.get("shuffled_seed_mean") or np.nan) * 100,
                     "matched random 95th percentile (%)": (idx.get("shuffled_seed_q95") or np.nan) * 100,
                     "P": idx.get("shuffled_seed_P"), "draws": idx.get("shuffled_seed_draws")})
    return ax, pd.DataFrame(rows)


def panel_b(fig, left, bottom, data) -> tuple:
    """Genes deliberately not given, and where the ranking puts them.

    Each point is one gene that was kept out of the seeds on purpose; its height is the share of the
    candidate pool it outranks. The dotted line is where a gene lands by chance.
    """
    # a question with no held-out gene simply has no bar: nothing is written on the plotting area,
    # and the legend names those questions and says why
    keys, groups, labels = [], [], []
    for k, _s in QUESTIONS:
        if k not in data or "held_out_check" not in data[k]:
            continue
        H = data[k]["held_out_check"]
        H = H[H["role"].astype(str).str.startswith("held-out positive") & H["rank"].notna()]
        if not len(H):
            continue
        keys.append(k)
        groups.append(list((1 - (H["rank"] - 1) / H["of"]) * 100))
        labels.append(data[k]["short"])
    ax = sfs.cond_axes(fig, left, bottom, max(len(groups), 1), PLOT_H)
    ax.set_ylim(0, 105)
    sfs.cond_plot(ax, groups, colors=[sfs.TEAL] * len(groups), kind="bar")
    ax.axhline(50, **sfs.REFLINE)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(labels, rotation=45, ha="right")
    ax.set_ylabel("Candidate pool outranked (%)", labelpad=2)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=sfs.TEAL, alpha=sfs.ALPHA, ec="none"),
               plt.Line2D([0], [0], **sfs.REFLINE)]
    ax.legend(handles, ["genes kept out", "chance (ref.)"], loc="lower left",
              bbox_to_anchor=(0.0, 1.02), ncol=2, frameon=False, fontsize=sfs.SMALL_PT,
              handlelength=1.2, borderpad=0.1)
    rows = []
    for k, v in zip(keys, groups):
        rows.append({"question": data[k]["short"], "genes kept out and scored": len(v),
                     "median pool outranked (%)": float(np.median(v)) if v else np.nan,
                     "in the top 20 of the pool": int(sum(
                         1 for _i, r in data[k]["held_out_check"].iterrows()
                         if str(r["role"]).startswith("held-out positive") and r["rank"] == r["rank"]
                         and r["rank"] <= 20))})
    return ax, pd.DataFrame(rows)


def candidate_panel(fig, left, bottom, q, names, n=10) -> tuple:
    """The top candidates of one question, as what the given genes added.

    The combined score alone barely varies between the top candidates -- they are all near the top
    of the pool, which is why they are candidates -- so the bar is the score MINUS the score the
    same gene gets from seed sets drawn to match the given genes. That difference is what the given
    genes contributed, and it is the quantity that separates one candidate from another.
    """
    T = q["candidates"].head(n).copy()
    T["gap"] = T["score"] - T["score of a matched random seed set"]
    groups = [[v] for v in T["gap"]]
    ax = sfs.cond_axes(fig, left, bottom, max(len(groups), 1), PLOT_H)
    ax.set_ylim(0, max(float(T["gap"].max()) * 1.25, 0.05))
    sfs.cond_plot(ax, groups, colors=[sfs.BLUE] * len(groups), kind="bar", points=False)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([gene_label(g, names) for g in T["gene_id"]], rotation=45, ha="right")
    ax.set_ylabel("Score above matched random sets", labelpad=2)
    keep = [c for c in ["rank", "gene_id", "product", "score",
                        "score of a matched random seed set", "gap", "P", "q"] if c in T.columns]
    return ax, T[keep]


def panel_e(fig, left, bottom, data) -> tuple:
    """What the members share, level by level: how much of each level separates them from a matched
    background. The cell is the strongest effect found at that level, so an empty-looking row is a
    set whose members share nothing the background does not."""
    keys = [k for k, _s in QUESTIONS if k in data]
    M = np.full((len(keys), len(LEVELS)), np.nan)
    counts = np.zeros_like(M)
    for i, k in enumerate(keys):
        for j, (what, name) in enumerate(LEVELS):
            T = data[k].get(what)
            if T is None or not len(T):
                continue
            if name == "fold":
                # the fold level has one test: are the members structural neighbours of each other
                # more than a matched background set is
                v = float(T["P"].iloc[0]) if "P" in T else np.nan
                if np.isfinite(v):
                    counts[i, j] = 1 if v < 0.05 else 0
                    M[i, j] = -np.log10(max(v, 1e-6)) if v < 0.05 else np.nan
                continue
            if "q" not in T:
                continue
            sig = T[T["q"] < 0.05]
            counts[i, j] = len(sig)
            if len(sig):
                M[i, j] = -np.log10(max(float(sig["q"].min()), 1e-6))
    ax = sfs.heatmap_axes(fig, left, bottom, len(LEVELS), len(keys), cell_in=0.30)
    ax.set_frame_on(False)
    # the scale follows the data: the one level that always runs into the 1e-6 floor (sequence) is
    # not drawn at all, so nothing here saturates and the levels that differ stay apart
    top = float(np.nanmax(M)) if np.isfinite(M).any() else 1.0
    im = ax.imshow(M, cmap="YlGnBu", vmin=0, vmax=top, aspect="equal", interpolation="nearest")
    ax.set_xticks(range(len(LEVELS)))
    ax.set_xticklabels([n for _w, n in LEVELS], rotation=45, ha="right")
    ax.set_yticks(range(len(keys)))
    ax.set_yticklabels([data[k]["short"] for k in keys])
    ax.tick_params(length=0)
    sfs.mark_undefined(ax, [(i, j) for i in range(len(keys)) for j in range(len(LEVELS))
                            if not np.isfinite(M[i, j])])
    cb = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.06)
    cb.set_label("Strongest enrichment (-log₁₀ q)", labelpad=2)
    cb.outline.set_linewidth(sfs.AXIS_LW)
    rows = [{"question": data[k]["short"], "level": n, "features at q < 0.05": int(counts[i, j]),
             "strongest -log10 q": M[i, j]}
            for i, k in enumerate(keys) for j, (_w, n) in enumerate(LEVELS)]
    return ax, pd.DataFrame(rows)


def structure_table(data) -> pd.DataFrame:
    """Structural neighbours among the members against the matched background, as source data.

    It is the "fold" column of panel E; the numbers behind that column are written out here rather
    than drawn again.
    """
    rows = []
    for k, _short in QUESTIONS:
        if k not in data:
            continue
        S = data[k].get("why_structure_summary")
        P = data[k].get("why_structure_pairs")
        rows.append({"question": data[k]["short"],
                     "pairs among the members": int(len(P)) if P is not None else 0,
                     "pairs in a matched background set":
                         float(S["pairs in a matched background set"].iloc[0]) if S is not None
                         and len(S) else np.nan,
                     "P": float(S["P"].iloc[0]) if S is not None and len(S) else np.nan,
                     "members with no structural model":
                         int(S["members with no structural model"].iloc[0]) if S is not None
                         and len(S) else np.nan})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------- the figure
def build(data, out: str, version: str) -> str:
    """Compose the figure, write it as PNG and PDF with its data and its legend."""
    sfs.apply_style()
    names = gene_names()
    fig = sfs.figure(A4_W, 9.9)
    panels, frames = {}, {}
    panels["A"], frames["A"] = panel_a(fig, 0.80, 7.75, data)
    panels["B"], frames["B"] = panel_b(fig, 0.80, 5.15, data)
    if "host_escrt" in data:
        panels["C"], frames["C"] = candidate_panel(fig, 4.75, 5.15, data["host_escrt"], names)
    if "chaperone_like" in data:
        panels["D"], frames["D"] = candidate_panel(fig, 0.95, 2.55, data["chaperone_like"], names)
    panels["E"], frames["E"] = panel_e(fig, 5.10, 1.12, data)
    frames["F"] = structure_table(data)
    for letter, ax in panels.items():
        # C and D carry a long value-axis title, so their letter sits left of it, not on it
        sfs.panel_letter(fig, ax, letter, dx_in=0.74 if letter in ("C", "D") else 0.42)
    os.makedirs(out, exist_ok=True)
    stem = os.path.join(out, f"fig7_seed_sets_{version}")
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".pdf")
    for letter, frame in frames.items():
        if frame is not None and len(frame):
            frame.to_csv(f"{stem}_panel{letter}.csv", index=False)
    report = sfs.check_figure(fig)
    print(report)
    plt.close(fig)
    open(stem + "_legend.md", "w").write(legend(data, frames))
    open(stem + "_provenance.md", "w").write(provenance_note(data, report))
    return stem + ".png"


def legend(data, frames) -> str:
    """The figure legend: what each panel shows, what was held out, and what a filter left."""
    L = ["# Figure 7. From a handful of genes a user trusts to candidates, with how far to trust them",
         "",
         "**Status: PRELIMINARY.** Every number comes from `parascape.seed_sets` (the ranking and "
         "its two checks) and `parascape.seed_set_features` (what the members share); the drawing "
         "script computes nothing.", ""]
    L += ["Ten seed sets were curated gene by gene from the primary literature, each gene with the "
          "experiment it comes from (`parascape/data/seed_set_queries.tsv`). Genes marked held-out "
          "positive or negative control were never given to a ranking.", ""]
    L += ["**(A)** Each given gene was hidden in turn and looked for again from the others; the bar "
          "is the mean share of the candidate pool the hidden gene outranks and each point is one "
          "gene. The grey slot beside it is the same check run on 200 seed sets drawn to match the "
          "given genes on how many recorded partners they have and on how alike they are to every "
          "other gene. \"n/s\" marks a set with one gene, which cannot be hidden from itself.", ""]
    L += ["**(B)** Genes deliberately kept out of the seeds, and the share of the candidate pool the "
          "ranking puts them above. The dotted line is chance. The rhoptry, apicoplast and host ER "
          "searches have no bar because they had no held-out positive: their curated sets name "
          "negative controls and second-tier members, which are read in their own tables rather "
          "than here.", ""]
    L += ["**(C, D)** The ten highest-ranked candidates of the host ESCRT and the chaperone-like "
          "questions. The combined evidence score barely varies between them -- they are all near "
          "the top of the pool, which is why they are candidates -- so the bar is that score MINUS "
          "the score the same gene gets from seed sets drawn to match the given genes. That "
          "difference is what the given genes contributed. Genes carry their ToxoDB name where they "
          "have one and the short TGME49_ identifier otherwise. "
          "", ""]
    L += ["**(E)** What the members share, read against background gene sets matched for length, "
          "hydrophobicity and low-complexity share. The cell is the strongest enrichment at that "
          "level, as -log\u2081\u2080 of its false-discovery rate. A cross marks a level with "
          "nothing at a false-discovery rate below 5 %. The fold column is one test: whether the "
          "members are structural neighbours of each other more than a matched background set is "
          "(`*_why_structure_summary.csv`). **A fifth level, sequence, is not drawn.** Every one of "
          "these sets is secretory, so every one is enriched for signal peptides, charge and "
          "composition at the floor of the scale; a column that is the same maximum in all ten rows "
          "would only repeat what this sentence says, and it crushed the four levels that do "
          "differ. The sequence tests are in `*_why_sequence.csv` for every search.", ""]
    L += ["**(F)** Pairs of members whose AlphaFold models align at a template-modelling score of "
          "0.7 or more (Foldseek, shipped with the package).", ""]
    for stem, short in QUESTIONS:
        q = data.get(stem)
        if q is None:
            continue
        idx = q.get("index", {})
        bits = [f"**{short}**: {len(idx.get('seeds', []))} genes given"]
        if idx.get("pool_size") and idx.get("universe") and idx["pool_size"] < idx["universe"]:
            bits.append(f"a required label left {idx['pool_size']:,} of {idx['universe']:,} genes as "
                        f"candidates")
        if idx.get("shuffled_seed_P") is not None:
            bits.append(f"P = {idx['shuffled_seed_P']:.3f} against the matched random seed sets")
        L.append("- " + "; ".join(bits) + ".")
    L += ["", "**Two searches are not independent of each other.** The host-nucleus and the "
          "MYR-export searches were asked as separate questions, but their curated seed sets are "
          "almost the same genes -- the effectors shown to reach the host nucleus are largely the "
          "same ones shown to need MYR1 to get there. Their panels agree because they are nearly "
          "the same search, not because one confirms the other.", ""]
    L += ["**The host ESCRT list is partly circular at its top.** GRA35, its first candidate, earns "
          "its host-edge score from affinity purifications (PRIDE PXD080696) published in the same "
          "manuscript as two of the given genes, EAF1 and GRA14. MYR1, the second, is supported by "
          "an independent study (PXD016383). The candidates below them draw on no pull-down of "
          "their own.", ""]
    L += ["**Held out as an independent check.** The pooled imaging screen of host TSG101 "
          "recruitment is in no view of the clustering and in none of the four channels, so it was "
          "never an input to the host ESCRT question; where it puts its hits is reported in "
          "`host_escrt_independent_screen.csv`. ", ""]
    L += ["Fonts: Open Sans; the Light weight is not installed on this machine and falls back to "
          "Regular.", ""]
    return "\n".join(L) + "\n"


def provenance_note(data, report) -> str:
    """Where every number came from, and what the layout check said."""
    L = ["# Provenance", "",
         "Figure drawn by `scripts/infer_bench/seed_sets_figure.py` from the files written by "
         "`scripts/infer_bench/seed_sets_run.py`, which calls only `parascape.seed_sets` and "
         "`parascape.seed_set_features`.", "", "## Files read", ""]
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
    p.add_argument("--version", default="v1")
    args = p.parse_args()
    data = read(args.results)
    if not data:
        raise SystemExit(f"no finished question in {args.results}")
    print(f"questions: {', '.join(data)}")
    print("written:", build(data, args.out, args.version))


if __name__ == "__main__":
    main()
