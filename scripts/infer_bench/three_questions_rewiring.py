"""Figure 5: does identity rewire the map? Stage, strain and organism, each with its own control.

Einar, 2026-12-03: the three questions become ONE main figure, so the paper asks the same question of
three kinds of identity and answers it the same way each time. The three standalone figures
(`three_questions_draw.py`) are kept as supplements, where their full panel sets live.

One row per identity, two panels per row: the left panel is the POSITIVE CONTROL -- does the method
recover what is already published for this identity? -- and the right panel is the RESULT against a
null. A row whose control fails cannot have its result believed, and the figure is laid out so that is
obvious at a glance.

  A  stage control   published bradyzoite / tachyzoite markers, and whether each comes out the
                     published way
  B  stage result    genes called in each direction, against the shuffled null
  C  strain control  published type I / type II / type III loci, in the contrast the data can carry
  D  strain result   genes called per lineage contrast, against the size-matched null
  E  organism control  Toxoplasma-Plasmodium orthologue pairs agreeing, against random pairing
  F  organism result   how many orthologues keep the difference in every P. falciparum stratum

Plots only: every number is read from the tables `three_questions.py` wrote. Nothing is computed here
beyond reading, sorting and counting.

    python -I three_questions_rewiring.py --data DIR --out DIR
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
sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")
import spacr_figstyle as sfs  # noqa: E402
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)
import three_questions_draw as TQ  # noqa: E402  (one implementation of short/tilt/pad/ticks/key)

UP_B, UP_A, GREY = sfs.BLUE, sfs.MAGENTA, sfs.CONTROL
#: Marker and locus names are a texture, not a message: a reader looks ONE up, nobody reads the row.
#: Einar 2026-12-03 -- below 8 pt is allowed exactly here, and the axis titles stay at 8 pt.
SMALL_TICK = 6.0
#: Dense control axes set their own slot: 26 stage markers at the standard 0.22 in would need 5.7 in,
#: wider than a half-row. The labels are a texture (see SMALL_TICK), so the slot tightens with them.
STAGE_SLOT, LOCUS_SLOT = 0.125, 0.185


def key_below(ax, entries, ncol=3, dy=-0.30, x=0.5):
    """A frameless colour key UNDER the axes, never over the data (house rule: nothing on the plot
    area). Placed below the tilted tick labels, so it cannot collide with them."""
    import matplotlib.patches as mpatches
    handles = [mpatches.Patch(facecolor=c, edgecolor=c, alpha=sfs.ALPHA, label=t) for t, c in entries]
    lg = ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(x, dy), ncol=ncol,
                   frameon=False, handlelength=0.9, handletextpad=0.4, columnspacing=1.0,
                   borderpad=0.0, labelspacing=0.2)
    return lg


def _obs_vs_null(ax, observed, null_values, labels, colours):
    """Observed counts as bars, each with its null beside it in control grey.

    The null is drawn as a bar of the null MEDIAN with a black line from its 5th to its 95th
    percentile, so the reader sees the spread rather than a point that invites over-reading.
    """
    x = 0
    ticks_at, ticks_lab = [], []
    for obs, nulls, lab, col in zip(observed, null_values, labels, colours):
        ax.bar(x, obs, sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=col)
        nulls = np.asarray(nulls, float)
        nulls = nulls[np.isfinite(nulls)]
        med = float(np.median(nulls)) if len(nulls) else 0.0
        ax.bar(x + 1, med, sfs.BAR_FRAC, color=GREY, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=GREY)
        if len(nulls):
            lo, hi = np.percentile(nulls, [5, 95])
            ax.plot([x + 1, x + 1], [lo, hi], color="black", lw=sfs.LINE_PT, solid_capstyle="butt")
        ticks_at += [x + 0.5]
        ticks_lab += [lab]
        x += 2.6
    ax.set_xticks(ticks_at)
    ax.set_xticklabels(ticks_lab)
    # the last null bar sits at (x - 2.6) + 1; keep the same 0.8 margin on the right as on the left
    # (was x - 1.8, which cut the last null bar at the right spine)
    ax.set_xlim(-0.8, x - 2.6 + 1.8)
    return ticks_at


def panel_stage_control(fig, data, left, bottom, numbers, tables):
    L = pd.read_csv(os.path.join(data, "stage", "literature.csv"))
    L = L.sort_values("effect", ascending=False).reset_index(drop=True)
    ax = sfs.cond_axes(fig, left, bottom, len(L), 1.15, slot=STAGE_SLOT, dense=True)
    for i, r in L.iterrows():
        e = float(r["effect"])
        col = GREY if r["agreement"] != "agrees" else (UP_B if e > 0 else UP_A)
        ax.bar(i, e, sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=sfs.LINE_PT, edgecolor=col)
    ax.axhline(0, color="black", lw=sfs.LINE_PT)
    ax.set_ylabel("log$_2$ fold change\n(bradyzoite / tachyzoite)", labelpad=2)
    TQ.tilt(ax, [TQ.short(x, 12) for x in L["name"]])
    ax.tick_params(axis="x", labelsize=SMALL_TICK)
    TQ.pad(ax, L["effect"], frac=0.18)
    TQ.ticks(ax, n=4)
    ax.set_xlim(-2.2, len(L) - 0.5)
    key_below(ax, [("higher in bradyzoites", UP_B), ("higher in tachyzoites", UP_A),
                   ("not called (ref.)", GREY)], ncol=3, dy=-0.55, x=0.50)
    tables["A_stage_markers"] = L
    numbers["stage_markers"] = L["agreement"].value_counts().to_dict()
    return ax


def panel_stage_result(fig, data, left, bottom, numbers, tables):
    counts = json.load(open(os.path.join(data, "stage", "counts.json")))["typeII"]
    chance = pd.read_csv(os.path.join(data, "stage", "chance.csv"))
    ax = sfs.cond_axes(fig, left, bottom, 10, 1.15)
    _obs_vs_null(ax,
                 [counts["called_b"], counts["called_a"]],
                 [chance["called_b"], chance["called_a"]],
                 ["higher in\nbradyzoites", "higher in\ntachyzoites"],
                 [UP_B, UP_A])
    ax.set_ylabel("Genes called", labelpad=2)
    TQ.ticks(ax)
    key_below(ax, [("observed", UP_B), ("shuffled null (ref.)", GREY)], ncol=2, dy=-0.40)
    tables["B_stage_calls"] = pd.DataFrame([counts])
    numbers["stage_calls"] = counts
    return ax


def panel_strain_control(fig, data, left, bottom, numbers, tables):
    L = pd.read_csv(os.path.join(data, "strain", "literature.csv"))
    L = L[L["agreement"] != "not asked here"].sort_values("effect", ascending=False).reset_index(drop=True)
    ax = sfs.cond_axes(fig, left, bottom, max(len(L), 4), 1.15, slot=LOCUS_SLOT, dense=True)
    for i, r in L.iterrows():
        col = UP_B if r["agreement"] == "agrees" else GREY
        ax.bar(i, float(r["effect"]), sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA,
               lw=sfs.LINE_PT, edgecolor=col)
    ax.axhline(0, color="black", lw=sfs.LINE_PT)
    ax.set_ylabel("log$_2$ fold change\n(type I / type II)", labelpad=2)
    TQ.tilt(ax, [TQ.short(x, 12) for x in L["name"]])
    ax.tick_params(axis="x", labelsize=SMALL_TICK)
    TQ.pad(ax, L["effect"], frac=0.18)
    TQ.ticks(ax, n=4)
    ax.set_xlim(-1.6, max(len(L), 4) - 0.5)
    key_below(ax, [("recovered", UP_B), ("not called (ref.)", GREY)], ncol=2, dy=-0.50)
    tables["C_strain_loci"] = L
    numbers["strain_loci"] = L["agreement"].value_counts().to_dict()
    return ax


def panel_strain_result(fig, data, left, bottom, numbers, tables):
    counts = json.load(open(os.path.join(data, "strain", "counts.json")))
    key = "tachyzoite_or_unknown__I_vs_II"
    c = counts[key]
    null = pd.read_csv(os.path.join(data, "strain", "chance_typeII_size.csv"))
    col = "called" if "called" in null else null.columns[-1]
    ax = sfs.cond_axes(fig, left, bottom, 10, 1.15)
    _obs_vs_null(ax,
                 [c["called_b"], c["called_a"]],
                 [null[col] / 2.0, null[col] / 2.0],
                 ["higher in\ntype II", "higher in\ntype I"],
                 [UP_B, UP_A])
    ax.set_ylabel("Genes called", labelpad=2)
    TQ.ticks(ax)
    key_below(ax, [("observed", UP_B), ("size-matched null (ref.)", GREY)], ncol=2, dy=-0.40)
    tables["D_strain_calls"] = pd.DataFrame([c])
    numbers["strain_calls"] = {key: c}
    return ax


def panel_organism_control(fig, data, left, bottom, numbers, tables):
    counts = json.load(open(os.path.join(data, "organism", "counts.json")))
    ax = sfs.cond_axes(fig, left, bottom, 10, 1.15)
    obs = [100 * counts["pairing_level"]["observed_within_delta"],
           100 * counts["pairing_rank"]["observed_within_delta"]]
    ran = [[100 * counts["pairing_level"]["random_within_delta"]],
           [100 * counts["pairing_rank"]["random_within_delta"]]]
    _obs_vs_null(ax, obs, ran, ["abundance", "rank"], [UP_B, UP_B])
    ax.set_ylabel("Pairs agreeing (%)", labelpad=2)
    TQ.ticks(ax)
    key_below(ax, [("true pairing", UP_B), ("random pairing (ref.)", GREY)], ncol=2, dy=-0.30)
    numbers["organism_pairing"] = {"level": counts["pairing_level"], "rank": counts["pairing_rank"]}
    tables["E_organism_pairing"] = pd.DataFrame(
        [{"view": "abundance", **counts["pairing_level"]}, {"view": "rank", **counts["pairing_rank"]}])
    return ax


def panel_organism_result(fig, data, left, bottom, numbers, tables):
    counts = json.load(open(os.path.join(data, "organism", "counts.json")))
    order = ["every stratum", "some strata", "none"]
    cols = {"every stratum": UP_B, "some strata": sfs.TEAL, "none": GREY}
    groups = {"abundance": counts["strata_level"], "rank": counts["strata_rank"]}
    ax = sfs.cond_axes(fig, left, bottom, 10, 1.15)
    for i, (gname, g) in enumerate(groups.items()):
        base = 0.0
        total = float(sum(g.get(k, 0) for k in order))
        for k in order:
            v = 100.0 * float(g.get(k, 0)) / total if total else 0.0
            ax.bar(i, v, sfs.BAR_FRAC, bottom=base, color=cols[k], alpha=sfs.ALPHA,
                   lw=sfs.LINE_PT, edgecolor=cols[k])
            base += v
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(list(groups))
    ax.set_xlim(-0.8, len(groups) - 0.2)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Orthologues (%)", labelpad=2)
    TQ.ticks(ax)
    key_below(ax, [("every stratum", UP_B), ("some strata", sfs.TEAL), ("none (ref.)", GREY)], ncol=3, dy=-0.30)
    numbers["organism_strata"] = groups
    tables["F_organism_strata"] = pd.DataFrame(groups).T.reindex(columns=order)
    return ax


def draw(data, out):
    sfs.apply_style()
    W, H = 7.10, 6.75
    fig = sfs.figure(W, H)
    numbers, tables = {}, {}
    rows = [
        (panel_stage_control, panel_stage_result, 5.15, "Life-cycle stage"),
        (panel_strain_control, panel_strain_result, 2.85, "Strain lineage"),
        (panel_organism_control, panel_organism_result, 0.55, "Organism"),
    ]
    axes, letters = [], iter("ABCDEF")
    for ctrl, res, bottom, _title in rows:
        axes.append((ctrl(fig, data, 0.95, bottom, numbers, tables), next(letters)))
        axes.append((res(fig, data, 4.70, bottom, numbers, tables), next(letters)))
    for ax, letter in axes:
        sfs.panel_letter(fig, ax, letter)
    report = sfs.check_figure(fig)
    stem = os.path.join(out, "fig_rewiring_v1")
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".pdf")
    fig.savefig(stem + ".svg")
    json.dump(numbers, open(stem + "_numbers.json", "w"), indent=1, default=str)
    for name, t in tables.items():
        t.to_csv(f"{stem}_{name}.csv", index=True)
    plt.close(fig)
    return report, numbers


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    report, _n = draw(a.data, a.out)
    print(f"rewiring: check_figure -> {report if report else 'no problems'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
