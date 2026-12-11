#!/usr/bin/env python3
"""Figure v2 of the literature run: the context of every finding, read from deposits and Methods.

Item 134, Einar 2026-12-11: "Why are you looking at the abstract? You should look at the accession
database metadata ... And if it is not there it should be in the methods section". v1
(`fig_literature_run.py`) stays as it was; this figure shows what the context stage changed.

A where each paper's strain came from: the deposits linked to it, its Methods, its abstract, or
  nowhere (papers, stacked by source), Toxoplasma beside *P. falciparum*;
B the findings by evidence type before the context stage (abstract only) and after it;
C the Toxoplasma strains the findings were measured in;
D agreement with the organism's hyperLOPIT map per context -- by strain class on both arms, then
  by species distance for *P. falciparum* -- each with its shuffled-label baseline as a black tick.

Every number comes from the run's own tables (`parascape.literature_findings`, the per-paper
`paper_contexts.parquet` of each work folder) and `compare_hyperlopit.context_agreement`; the
"before" counts come from the tables as committed before the context stage (git `--before`
revision). House style: ~/.claude/skills/spacr-graphs.

    python scripts/literature_affinage/fig_literature_run_v2.py --before REV [OUT_DIR]
"""
from __future__ import annotations

import argparse
import io
import os
import subprocess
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
import stage3_tables as S3  # noqa: E402

from parascape import literature_findings as LF  # noqa: E402

OUT = "/media/carruthers/mnt3/claude/parascape-paper/literature"
VERSION = "v2"
WORK = {"Tg": "/media/carruthers/mnt2/parascape/affinage", "Pf": "/media/carruthers/mnt2/parascape/affinage_pf"}
TITLE = {"Tg": "T. gondii", "Pf": "P. falciparum"}
FOLDER = {"Tg": "literature_affinage", "Pf": "literature_affinage_pf"}
LOPIT = {"Tg": ("nodes.parquet", "compartment", "toxo"), "Pf": ("pf_nodes.parquet", "lopit_pf_location", "pf")}

SOURCES = (("accession", "deposit", sfs.BLUE), ("methods", "Methods", sfs.TEAL),
           ("abstract", "abstract", sfs.MAGENTA), ("unspecified", "none", sfs.CONTROL))
EVIDENCE = (("direct", sfs.NAVY), ("orthology", sfs.LIGHTBLUE), ("unspecified", sfs.CONTROL))
#: Context classes of panel D, closest first, with short tick labels.
TG_CLASSES = ((S3.SAME_STRAIN, "ME49"), (S3.SAME_LINEAGE, "type II"), (S3.OTHER_LINEAGE, "other"),
              (S3.LINEAGE_NOT_PLACED, "unplaced"), (S3.STRAIN_UNKNOWN, "none"))
PF_CLASSES = ((S3.PF_SAME_STRAIN, "3D7"), (S3.PF_PARENT, "NF54"), (S3.PF_OTHER_LINE, "other"),
              (S3.PF_STRAIN_UNKNOWN, "none"), (S3.SUBGENUS, "Lav."), (S3.PRIMATE, "primate"),
              (S3.RODENT, "rodent"))
#: Panel C: the strains named singly in at least this many findings get their own slot.
MIN_STRAIN_FINDINGS = 10
#: Panel D: a context class with fewer rows than this is written "n<5" in its slot, not drawn.
MIN_CONTEXTS = 5


def before_findings(rev: str, code: str) -> pd.DataFrame:
    """The findings table as committed at `rev` (before the context stage)."""
    blob = subprocess.run(["git", "show", f"{rev}:parascape/data/{FOLDER[code]}/literature_findings.parquet"],
                          cwd=ROOT, capture_output=True, check=True).stdout
    return pd.read_parquet(io.BytesIO(blob))


def paper_sources(code: str, findings: pd.DataFrame) -> pd.Series:
    """Papers behind a finding by where their strain came from (the best source over their findings)."""
    rank = {k: i for i, (k, _, _) in enumerate(SOURCES)}
    src = findings.strain_source.astype(str).str.split(":").str[0].str.strip()
    best = src.map(rank).groupby(findings.pmid).min()
    return best.map({i: k for k, i in rank.items()}).value_counts().reindex([k for k, _, _ in SOURCES]).fillna(0)


def agreement(code: str, classes) -> pd.DataFrame:
    table, column, organism = LOPIT[code]
    nodes = pd.read_parquet(os.path.join(ROOT, "parascape", "data", table), columns=["gene_id", column])
    a = CH.context_agreement(LF.contexts(organism=code), nodes.rename(columns={column: "hyperlopit"}),
                             organism, "phylo_distance").set_index("phylo_distance")
    return a.reindex([c for c, _ in classes])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--before", required=True, help="git revision of the tables before the context stage")
    ap.add_argument("out", nargs="?", default=OUT)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    codes = ("Tg", "Pf")
    after = {c: LF.findings(organism=c) for c in codes}
    before = {c: before_findings(a.before, c) for c in codes}
    papers = {c: paper_sources(c, after[c]) for c in codes}
    agree = {"Tg": agreement("Tg", TG_CLASSES), "Pf": agreement("Pf", PF_CLASSES)}

    tg = after["Tg"].strain.astype(str)
    single = tg[~tg.str.contains(r"\|") & tg.ne("unspecified")].value_counts()
    named = [s for s, n in single.items() if n >= MIN_STRAIN_FINDINGS]
    strain_rows = [(s, int(single[s])) for s in named]
    strain_rows.append(("other", int(single[~single.index.isin(named)].sum())))
    strain_rows.append(("several", int(tg.str.contains(r"\|").sum())))
    strain_rows.append(("none", int(tg.eq("unspecified").sum())))

    sfs.apply_style()
    fig = sfs.figure(7.2, 4.45)
    H, TOP, BOTTOM = 1.15, 3.0, 0.9

    # --- A: papers by where their strain came from (stacked absolute counts).
    ax_a = sfs.cond_axes(fig, 0.62, TOP, 2, H)
    tops = np.zeros(2)
    for key, short, colour in SOURCES:
        vals = np.array([papers[c][key] for c in codes], float)
        ax_a.bar(range(2), vals, sfs.BAR_FRAC, bottom=tops, color=colour, alpha=sfs.ALPHA, lw=0, label=short)
        tops += vals
    ax_a.set_ylim(0, tops.max() * 1.05)
    ax_a.set_xticks(range(2)); ax_a.set_xticklabels(["T.g.", "P.f."], rotation=45, ha="right")
    ax_a.set_ylabel("Papers")
    ax_a.legend(loc="upper left", bbox_to_anchor=(1.0, 1.02), frameon=False, fontsize=sfs.SMALL_PT,
                handlelength=0.8, borderaxespad=0.1, title="strain from", title_fontsize=sfs.SMALL_PT)
    sfs.panel_letter(fig, ax_a, "A")

    # --- B: findings by evidence type, before and after, per organism.
    ax_b = sfs.cond_axes(fig, 2.35, TOP, 4, H)
    order = [("Tg", before), ("Tg", after), ("Pf", before), ("Pf", after)]
    tops = np.zeros(4)
    for key, colour in EVIDENCE:
        vals = np.array([int((t[c].evidence_type == key).sum()) for c, t in order], float)
        ax_b.bar(range(4), vals, sfs.BAR_FRAC, bottom=tops, color=colour, alpha=sfs.ALPHA, lw=0, label=key)
        tops += vals
    ax_b.set_ylim(0, tops.max() * 1.05)
    ax_b.set_xticks(range(4)); ax_b.set_xticklabels(["before", "after"] * 2, rotation=45, ha="right")
    ax_b.set_ylabel("Findings")
    sfs.group_line(ax_b, 0, 1, "T.g.", y_axes=-0.36)
    sfs.group_line(ax_b, 2, 3, "P.f.", y_axes=-0.36)
    ax_b.legend(loc="upper left", bbox_to_anchor=(1.0, 1.02), frameon=False, fontsize=sfs.SMALL_PT,
                handlelength=0.8, borderaxespad=0.1)
    sfs.panel_letter(fig, ax_b, "B")

    # --- C: Toxoplasma strains.
    ax_c = sfs.cond_axes(fig, 4.75, TOP, len(strain_rows), H)
    vals = [n for _, n in strain_rows]
    colours = [sfs.BLUE] * (len(strain_rows) - 1) + [sfs.CONTROL]
    ax_c.set_ylim(0, max(vals) * 1.08)
    sfs.cond_plot(ax_c, vals, colors=colours, kind="bar", points=False)
    ax_c.set_xticks(range(len(strain_rows)))
    ax_c.set_xticklabels([s for s, _ in strain_rows], rotation=45, ha="right")
    ax_c.set_ylabel("Findings")
    ax_c.set_title(TITLE["Tg"], fontsize=sfs.FONT_PT, color=sfs.BLUE)
    sfs.panel_letter(fig, ax_c, "C")

    # --- D: hyperLOPIT agreement per context, with each group's shuffled baseline as a black tick.
    n_tg, n_pf = len(TG_CLASSES), len(PF_CLASSES)
    ax_d = sfs.cond_axes(fig, 0.62, BOTTOM, n_tg + n_pf, H)
    ax_d.set_ylim(0, 100)
    pct = list(agree["Tg"].same_organelle_percent) + list(agree["Pf"].same_organelle_percent)
    null = list(agree["Tg"].same_organelle_percent_shuffled) + list(agree["Pf"].same_organelle_percent_shuffled)
    cols = [sfs.BLUE] * n_tg + [sfs.TEAL] * n_pf
    ns = list(agree["Tg"].contexts.fillna(0)) + list(agree["Pf"].contexts.fillna(0))
    for i, (v, z, col, n) in enumerate(zip(pct, null, cols, ns)):
        if v is None or (isinstance(v, float) and np.isnan(v)) or n < MIN_CONTEXTS:
            # Too few rows to read a rate from: the slot says so instead of drawing one.
            ax_d.text(i, 2, "n<5" if n else "none", ha="center", va="bottom", fontsize=sfs.TICK_PT,
                      color=sfs.CONTROL, rotation=90)
            continue
        ax_d.bar(i, v, sfs.BAR_FRAC, color=col, alpha=sfs.ALPHA, lw=0)
        if z is not None and not np.isnan(z):
            ax_d.plot([i - sfs.BAR_FRAC / 2, i + sfs.BAR_FRAC / 2], [z, z], color="black", lw=sfs.LINE_PT * 2)
    ax_d.plot([], [], color="black", lw=sfs.LINE_PT * 2, label="shuffled")
    ax_d.set_xticks(range(n_tg + n_pf))
    ax_d.set_xticklabels([s for _, s in TG_CLASSES] + [s for _, s in PF_CLASSES], rotation=45, ha="right")
    ax_d.set_ylabel("Context labels agreeing\nwith hyperLOPIT (%)")
    sfs.group_line(ax_d, 0, n_tg - 1, "T.g.", y_axes=-0.44)
    sfs.group_line(ax_d, n_tg, n_tg + n_pf - 1, "P.f.", y_axes=-0.44)
    ax_d.legend(loc="upper left", bbox_to_anchor=(1.0, 1.02), frameon=False, fontsize=sfs.SMALL_PT,
                handlelength=1.0, borderaxespad=0.1)
    sfs.panel_letter(fig, ax_d, "D")

    for name in (f"fig_literature_run_{VERSION}.png", f"fig_literature_run_{VERSION}.svg",
                 f"fig_literature_run_{VERSION}.pdf"):
        fig.savefig(os.path.join(a.out, name), bbox_inches=None)

    rows = []
    for c in codes:
        for key, _, _ in SOURCES:
            rows.append({"panel": "A", "organism": TITLE[c], "category": key, "value": int(papers[c][key]),
                         "unit": "papers"})
        for label, t in (("before", before), ("after", after)):
            for key, _ in EVIDENCE:
                rows.append({"panel": "B", "organism": TITLE[c], "category": f"{label}: {key}",
                             "value": int((t[c].evidence_type == key).sum()), "unit": "findings"})
    for s, n in strain_rows:
        rows.append({"panel": "C", "organism": TITLE["Tg"], "category": s, "value": n, "unit": "findings"})
    for c, classes in (("Tg", TG_CLASSES), ("Pf", PF_CLASSES)):
        for (name, _), r in zip(classes, agree[c].itertuples()):
            rows.append({"panel": "D", "organism": TITLE[c], "category": name,
                         "value": None if pd.isna(r.same_organelle_percent) else r.same_organelle_percent,
                         "shuffled": None if pd.isna(r.same_organelle_percent_shuffled) else r.same_organelle_percent_shuffled,
                         "n": 0 if pd.isna(r.contexts) else int(r.contexts),
                         "orthology_weight": S3.ORTHOLOGY_WEIGHT[name], "unit": "% context rows agreeing"})
    source = os.path.join(a.out, f"literature_run_{VERSION}.csv")
    pd.DataFrame(rows).to_csv(source, index=False)
    problems = sfs.check_figure(fig)
    print("\n".join(problems) if problems else "check_figure: no problems")
    print(f"wrote {a.out}/fig_literature_run_{VERSION}.png and {source}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
