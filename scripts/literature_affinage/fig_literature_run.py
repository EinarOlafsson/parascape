#!/usr/bin/env python3
"""One figure for the second literature run: what was read, does it agree, and where did it come from.

Four panels, Toxoplasma beside *P. falciparum*:

A findings per kind of experiment;
B agreement of the compartment read from papers with the organism's hyperLOPIT map, each beside the
  same comparison with the labels shuffled between the genes;
C how many findings were measured in the reference species and how many were transferred from
  another, and for the transferred ones, how far away that species is;
D whether a transferred compartment agrees with the map more when the species is closer -- Einar's
  question of 2026-12-10, asked of the data rather than assumed.

Every number comes from the run's own modules (`parascape.literature_findings` for the tables,
`compare_hyperlopit` for the agreement rule and the shuffled baseline), never from a literal typed
here. House style: ~/.claude/skills/spacr-graphs.

    python scripts/literature_affinage/fig_literature_run.py [OUT_DIR]
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SKILL = os.path.expanduser("~/.claude/skills/spacr-graphs")
for p in (ROOT, HERE, SKILL):
    sys.path.insert(0, p)

import compare_hyperlopit as CH  # noqa: E402
import spacr_figstyle as sfs  # noqa: E402

from parascape import literature_findings as LF  # noqa: E402

OUT = "/media/carruthers/mnt3/claude/parascape-paper/literature"
VERSION = "v1"

#: One colour per organism, in every panel (one colour per identity).
COLOUR = {"Tg": sfs.BLUE, "Pf": sfs.TEAL}
TITLE = {"Tg": "T. gondii", "Pf": "P. falciparum"}

#: Which hyperLOPIT column each arm is compared against, and the organism key of the agreement rule.
LOPIT = {"Tg": ("nodes.parquet", "compartment", "toxo"),
         "Pf": ("pf_nodes.parquet", "lopit_pf_location", "pf")}

#: The kinds of finding, in the order the gene card reads them, with short tick labels.
KINDS = (("localisation", "local."), ("host_facing", "host"), ("activity", "activity"),
         ("phenotype", "pheno."), ("partner", "partner"), ("complex", "complex"),
         ("structure", "struct."))

#: The distance classes, closest first, with short tick labels.
DISTANCES = (("same subgenus (Laverania)", "Laverania"),
             ("other primate-infecting Plasmodium", "primate"),
             ("rodent-infecting Plasmodium", "rodent"),
             ("outside Plasmodium", "outside"))


def agreement(code: str) -> dict:
    """Measured and shuffled agreement of one arm, through the comparison module's own rules."""
    table, column, organism = LOPIT[code]
    nodes = pd.read_parquet(os.path.join(ROOT, "parascape", "data", table), columns=["gene_id", column])
    labels = LF.labels(log=lambda *a: None, organism=code)
    t = labels[labels["lit_compartment"].ne("")].reset_index()
    t = t.merge(nodes.rename(columns={column: "hyperlopit"}), on="gene_id", how="inner")
    t = t[t["hyperlopit"].notna() & t["hyperlopit"].astype(str).ne("unassigned")]
    direct = t[t["lit_evidence_type"].eq("direct")]
    same = [CH.same_organelle(a, b, organism)
            for a, b in zip(direct["lit_compartment"], direct["hyperlopit"])]
    null = CH.shuffled_rate(direct["lit_compartment"].to_numpy(), direct["hyperlopit"].to_numpy(),
                            organism)
    # Every shuffle on its own, so the baseline is drawn as the distribution it is.
    rng = np.random.default_rng(CH.SEED)
    lit, lop = direct["lit_compartment"].to_numpy(object), direct["hyperlopit"].to_numpy(object)
    draws = [100 * np.mean([CH.same_organelle(x, y, organism)
                            for x, y in zip(rng.permutation(lit), lop)]) for _ in range(CH.SHUFFLES)]
    return {"genes": len(direct), "percent": 100 * float(np.mean(same)),
            "shuffled_percent": null["same_organelle"], "shuffles": np.asarray(draws)}


def distance_agreement(code: str) -> pd.DataFrame:
    """Per distance class: how often a transferred compartment agrees with the map, and on how many rows."""
    table, column, organism = LOPIT[code]
    nodes = pd.read_parquet(os.path.join(ROOT, "parascape", "data", table), columns=["gene_id", column])
    c = LF.contexts(organism=code)
    c = c[c["evidence_type"].eq("orthology") & c["lit_compartment"].astype(str).ne("")]
    t = c.merge(nodes.rename(columns={column: "hyperlopit"}), on="gene_id", how="inner")
    t = t[t["hyperlopit"].notna()]
    rows = []
    for name, short in DISTANCES:
        part = t[t["phylo_distance"].eq(name)]
        same = [CH.same_organelle(a, b, organism)
                for a, b in zip(part["lit_compartment"], part["hyperlopit"])]
        rows.append({"distance": name, "label": short, "contexts": len(part),
                     "genes": int(part["gene_id"].nunique()) if len(part) else 0,
                     "weight": float(part["orthology_weight"].iloc[0]) if len(part) else np.nan,
                     "percent": 100 * float(np.mean(same)) if len(part) else np.nan})
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    """Draw the figure, write the source data and the legend, and print the checks."""
    out = (argv or sys.argv[1:] or [OUT])[0]
    os.makedirs(out, exist_ok=True)
    findings = {c: LF.findings(organism=c) for c in ("Tg", "Pf")}
    labels = {c: LF.labels(log=lambda *a: None, organism=c) for c in ("Tg", "Pf")}
    agree = {c: agreement(c) for c in ("Tg", "Pf")}
    distance = distance_agreement("Pf")

    sfs.apply_style()
    # Two rows on an A4 width: what was read (A, B) above where it came from (C, D). Every plot area
    # is the same height, and a condition axis is n slots wide, so the panels line up.
    fig = sfs.figure(7.2, 4.6)
    H = 1.15
    TOP, BOTTOM = 3.05, 0.95

    # --- A: findings per kind, one sub-plot per organism, same order and the same y axis.
    top = max(int(f.kind.value_counts().max()) for f in findings.values())
    axes_a = []
    for i, code in enumerate(("Tg", "Pf")):
        ax = sfs.cond_axes(fig, 0.62 + i * 1.85, TOP, len(KINDS), H)
        counts = [int((findings[code].kind == k).sum()) for k, _ in KINDS]
        ax.set_ylim(0, top * 1.08)
        sfs.cond_plot(ax, counts, colors=[COLOUR[code]] * len(KINDS), kind="bar", points=False)
        ax.set_xticks(range(len(KINDS)))
        ax.set_xticklabels([s for _, s in KINDS], rotation=45, ha="right")
        ax.set_title(TITLE[code], fontsize=sfs.FONT_PT, color=COLOUR[code])
        if i == 0:
            ax.set_ylabel("Findings")
        else:
            ax.set_yticklabels([])
        axes_a.append(ax)
    sfs.panel_letter(fig, axes_a[0], "A")

    # --- B: agreement with the hyperLOPIT map, each arm beside its own shuffled baseline.
    ax_b = sfs.cond_axes(fig, 4.65, TOP, 4, H)
    ax_b.set_ylim(0, 100)
    order = [("Tg", False), ("Tg", True), ("Pf", False), ("Pf", True)]
    for i, (code, shuffled) in enumerate(order):
        if shuffled:
            sfs.cond_plot(ax_b, [None] * i + [agree[code]["shuffles"]],
                          colors=[sfs.CONTROL] * (i + 1), kind="box", points=False)
        else:
            sfs.cond_plot(ax_b, [None] * i + [[agree[code]["percent"]]],
                          colors=[COLOUR[code]] * (i + 1), kind="bar", points=False)
    ax_b.set_xticks(range(4))
    ax_b.set_xticklabels(["papers", "shuffled", "papers", "shuffled"], rotation=45, ha="right")
    ax_b.set_ylabel("Genes agreeing with\nhyperLOPIT (%)")
    # Abbreviated because the axis is four slots wide; spelled out in the legend.
    sfs.group_line(ax_b, 0, 1, "T.g.", y_axes=-0.52)
    sfs.group_line(ax_b, 2, 3, "P.f.", y_axes=-0.52)
    sfs.panel_letter(fig, ax_b, "B")

    # --- C: where the findings were measured, and how far the transferred ones came from.
    ax_c = sfs.cond_axes(fig, 0.62, BOTTOM, 2, H)
    direct = [int((findings[c].evidence_type == "direct").sum()) for c in ("Tg", "Pf")]
    other = [int((findings[c].evidence_type != "direct").sum()) for c in ("Tg", "Pf")]
    ax_c.set_ylim(0, max(d + o for d, o in zip(direct, other)) * 1.15)
    sfs.cond_plot(ax_c, direct, colors=[COLOUR["Tg"], COLOUR["Pf"]], kind="bar", points=False)
    for i, (d, o) in enumerate(zip(direct, other)):
        if o:
            ax_c.bar(i, o, sfs.BAR_FRAC, bottom=d, color=sfs.CONTROL, alpha=sfs.ALPHA, lw=0)
    ax_c.set_xticks(range(2))
    ax_c.set_xticklabels([TITLE["Tg"], TITLE["Pf"]], rotation=45, ha="right")
    ax_c.set_ylabel("Findings")
    sfs.panel_letter(fig, ax_c, "C")

    ax_c2 = sfs.cond_axes(fig, 2.10, BOTTOM, len(DISTANCES), H)
    counts = [int((findings["Pf"].phylo_distance == name).sum()) for name, _ in DISTANCES]
    ax_c2.set_ylim(0, max(counts) * 1.15)
    sfs.cond_plot(ax_c2, counts, colors=[sfs.CONTROL] * len(DISTANCES), kind="bar", points=False)
    ax_c2.set_xticks(range(len(DISTANCES)))
    ax_c2.set_xticklabels([s for _, s in DISTANCES], rotation=45, ha="right")
    ax_c2.set_ylabel("Transferred findings")
    ax_c2.set_title(TITLE["Pf"], fontsize=sfs.FONT_PT, color=COLOUR["Pf"])

    # --- D: does a closer species agree more? The direct rate is the line to beat.
    ax_d = sfs.cond_axes(fig, 4.65, BOTTOM, len(DISTANCES), H)
    ax_d.set_ylim(0, 100)
    ax_d.axhline(agree["Pf"]["percent"], label="P. falciparum (direct)", **sfs.REFLINE)
    values = [0 if np.isnan(v) else v for v in distance["percent"]]
    sfs.cond_plot(ax_d, values, colors=[COLOUR["Pf"]] * len(DISTANCES), kind="bar", points=False)
    for i, (v, n) in enumerate(zip(distance["percent"], distance["contexts"])):
        if n and (np.isnan(v) or v == 0):
            # A measured zero: the bar has no height, so the value is written in its slot.
            ax_d.text(i, 2, "0 %", ha="center", va="bottom", fontsize=sfs.TICK_PT, color=sfs.CONTROL)
        elif not n:
            ax_d.text(i, 2, "none", ha="center", va="bottom", fontsize=sfs.TICK_PT, color=sfs.CONTROL)
    ax_d.set_xticks(range(len(DISTANCES)))
    ax_d.set_xticklabels(list(distance["label"]), rotation=45, ha="right")
    ax_d.set_ylabel("Transferred labels agreeing\nwith hyperLOPIT (%)")
    ax_d.legend(loc="upper left", fontsize=sfs.TICK_PT, borderaxespad=0.2)
    sfs.panel_letter(fig, ax_d, "D")

    for name in (f"fig_literature_run_{VERSION}.png", f"fig_literature_run_{VERSION}.svg"):
        fig.savefig(os.path.join(out, name), bbox_inches=None)

    # --- source data, one row per drawn element.
    rows = []
    for code in ("Tg", "Pf"):
        for kind, short in KINDS:
            rows.append({"panel": "A", "organism": TITLE[code], "category": kind,
                         "value": int((findings[code].kind == kind).sum()), "unit": "findings"})
        rows.append({"panel": "B", "organism": TITLE[code], "category": "read from papers",
                     "value": round(agree[code]["percent"], 1), "unit": "% agreeing",
                     "n": agree[code]["genes"]})
        rows.append({"panel": "B", "organism": TITLE[code], "category": "labels shuffled",
                     "value": agree[code]["shuffled_percent"], "unit": "% agreeing (mean of shuffles)",
                     "n": agree[code]["genes"]})
        rows.append({"panel": "C", "organism": TITLE[code], "category": "direct",
                     "value": int((findings[code].evidence_type == "direct").sum()), "unit": "findings"})
        rows.append({"panel": "C", "organism": TITLE[code], "category": "transferred",
                     "value": int((findings[code].evidence_type != "direct").sum()), "unit": "findings"})
        rows.append({"panel": "C", "organism": TITLE[code], "category": "genes with a label",
                     "value": int(len(labels[code])), "unit": "genes"})
    for r in distance.itertuples(index=False):
        rows.append({"panel": "C", "organism": TITLE["Pf"], "category": r.distance,
                     "value": int((findings["Pf"].phylo_distance == r.distance).sum()),
                     "unit": "transferred findings", "orthology_weight": r.weight})
        rows.append({"panel": "D", "organism": TITLE["Pf"], "category": r.distance,
                     "value": None if np.isnan(r.percent) else round(r.percent, 1),
                     "unit": "% agreeing", "n": r.contexts, "orthology_weight": r.weight})
    source = os.path.join(out, f"literature_run_{VERSION}.csv")
    pd.DataFrame(rows).to_csv(source, index=False)

    problems = sfs.check_figure(fig)
    print("\n".join(problems) if problems else "check_figure: no problems")
    print(f"wrote {out}/fig_literature_run_{VERSION}.png and {source}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
