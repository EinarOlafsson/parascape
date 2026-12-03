"""Bring figure 12 up to date without redesigning it (Einar, 2026-12-03).

Figure 12 was composed on 20 November and Einar likes it. Four things about it had gone out of
date, and this script fixes exactly those, panel by panel, reusing the drawing code the figure was
made with so that nothing moves that does not have to.

    A, B  unchanged. The embedding is the hand-made one in the deposited h5ad; it predates the
          `cluster_search.choose_map` rule and is kept for continuity with the published figure.
          The README now says so.
    C     unchanged in form. The per-row n is added as a token at the row end, because only 4,190
          of 15,177 cells carry a published subtype and the rows are shares of the LABELLED cells
          alone: G10's row rested on 8 cells and was drawn at the same weight as M6's 666.
    D     repointed at the module computation. Seven calls gained, one lost (Compound 1 CTGara on
          M9), and a THIRD MARK for a cell that was tested but cannot be told from expression --
          15 of 69 such cells were being drawn as ordinary coloured dots, which reads a refusal
          as a result.
    E     repointed at the same table, which is where it always drew its "reached" set from. Under
          the better-controlled statistic M3 and M4 ARE reached, so they lose their candidate
          labels and only M1 and G10 keep one.
    F     unchanged in form; the legend now states that the PLVAC genes are corroborated by an
          independent seed-set search and the autophagy set is not.

The treatment table is swapped INTO `pubfig`'s own loader (`d["drugcluster"]`) under the column
names it expects, so panels D and E are drawn by the same functions as before and only the numbers
change.

    OMP_NUM_THREADS=1 ~/anaconda3/envs/toxo-sc/bin/python -I refresh_figure_12.py
"""
from __future__ import annotations

import json
import os
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BRADY = "/media/carruthers/mnt3/claude/brady_metabolic_classes"
PAPER = "/media/carruthers/mnt3/claude/parascape-paper"
FIG = os.path.join(PAPER, "main_figures", "figure_12")
MODULE_TABLE = "/media/carruthers/mnt2/parascape/brady_sc_2026_12_03/drug_by_cluster_module.tsv"
RES = f"{BRADY}/results_v150f"

sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(BRADY, "notebooks"))
from parascape import figstyle as FS            # noqa: E402
import pubfig as PF                             # noqa: E402

ORDER = ["M5", "M8", "M3", "M4", "M7", "M1", "M2", "M6", "M9", "G10"]
SUBTYPES = list("ABCDE")
KNOWN_INHIBITOR = {"CPL": "LHVS"}
SHORT_TARGET = {"nucleoside diphosphate kinase": "NDK"}

#: The mark for a cell the module tested and then refused: the marker set sits too far from the
#: middle of the expression range for a matched set to be drawn around it, so an effect there
#: cannot be told from expression itself. Distinct from the cross, which means nobody measured
#: enough markers to test at all.
REFUSED_MARK = "~"


# --------------------------------------------------------------- the treatment table, as legacy
def legacy_shaped() -> pd.DataFrame:
    """The module's treatment mapping under the column names `pubfig` expects.

    `parascape.cluster_axis.test_clusters_against_axis` writes one row per cluster per effect kind;
    the drawers want one row per cluster with an `absolute_*` and a `signed_*` column family. The
    translation is mechanical and adds one column of its own, `expression_matched`, which the old
    table had no concept of.
    """
    N = pd.read_csv(MODULE_TABLE, sep="\t")
    N = N[N["family"].isin(("paper", "published"))].copy()
    N["cluster_kind"] = N["family"].map({"paper": "our region", "published": "published group"})
    wide = []
    for (kind, treatment, cluster), g in N.groupby(["cluster_kind", "treatment", "cluster"]):
        row = {"cluster_kind": kind, "cluster": cluster, "treatment": treatment,
               "treatment_label": g["treatment_label"].iloc[0],
               "n_markers": int(g["n_markers"].iloc[0]),
               "n_in_treatment": int(g["n_measured"].iloc[0]),
               "testable": bool(g["testable"].iloc[0])}
        for kind_name, effect in (("absolute", "size of the move"), ("signed", "direction")):
            e = g[g["effect_kind"] == effect]
            if not len(e):
                continue
            e = e.iloc[0]
            row[f"{kind_name}_z"] = e["z"]
            row[f"{kind_name}_q"] = e["q"]
            row[f"{kind_name}_effect"] = e["observed"]
            row[f"{kind_name}_detection_floor"] = e["detection_limit"]
            row[f"{kind_name}_over_floor"] = e["over_detection_limit"]
            row[f"{kind_name}_reaches"] = bool(e["reaches"])
            row["expression_matched"] = bool(e["expression_matched"]) \
                if pd.notna(e["expression_matched"]) else False
        row["reaches_cluster"] = bool(row.get("signed_reaches", False))
        wide.append(row)
    return pd.DataFrame(wide)


def refused_mask(t: pd.DataFrame, rows, cols) -> pd.DataFrame:
    """Cells that were tested and then refused: testable, but not expression-matched."""
    t = t.copy()
    t["refused"] = t["testable"] & ~t["expression_matched"]
    return (t.pivot_table(index="treatment", columns="cluster", values="refused")
            .reindex(index=rows, columns=cols).fillna(0).astype(bool))


def mark_refused(ax, mask: pd.DataFrame):
    """The third state, drawn so it cannot be read as a weak result."""
    m = np.asarray(mask, dtype=bool)
    yy, xx = np.nonzero(m)
    for x, y in zip(xx, yy):
        ax.text(x, y, REFUSED_MARK, ha="center", va="center", fontsize=5.2, color=PF.MUTED,
                zorder=7)


# ------------------------------------------------------------------------------------ panel C
def panel_c(obs) -> tuple:
    """Share of each region's LABELLED cells per published subtype, with the denominator shown."""
    t = pd.crosstab(obs["cluster"].astype(str), obs["published_subtype"].astype(str))
    full = t.reindex([r for r in ORDER if r in t.index])
    t = full[[s for s in SUBTYPES if s in full.columns]]
    n = t.sum(axis=1)
    share = t.div(n.replace(0, np.nan), axis=0) * 100
    FS.use()
    nr, nc = share.shape
    cell = FS.SLOT_IN
    n_w, bar_w, bar_gap = 0.52, 0.09, 0.10          # room for the n tokens, then the colour bar
    w = 0.8 + nc * cell + n_w + bar_gap + bar_w + 0.42
    h = 0.5 + nr * cell + 0.7
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0.8 / w, 0.7 / h, nc * cell / w, nr * cell / h])
    im = ax.imshow(share.to_numpy(), cmap="Blues", vmin=0, vmax=100, aspect="equal")
    ax.set_xticks(range(nc)); ax.set_xticklabels(share.columns)
    ax.set_yticks(range(nr)); ax.set_yticklabels(share.index)
    ax.set_xlabel("Published subtype"); ax.set_ylabel("Cluster")
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    # The denominator, as a token at the row end. Eight labelled cells and 666 were being drawn
    # at the same visual weight; a reader cannot see that without the n.
    for i, r in enumerate(share.index):
        ax.text(nc - 0.35, i, f"n = {int(n.loc[r]):,}", ha="left", va="center",
                fontsize=FS.NOTE_PT, color=FS.INK)
    cax = fig.add_axes([(0.8 + nc * cell + n_w + bar_gap) / w, 0.7 / h,
                        bar_w / w, nr * cell / h])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Cells (%)"); cb.outline.set_linewidth(0.6)
    data = share.copy()
    data.insert(0, "n_labelled", n)
    data["n_cells_total"] = full.sum(axis=1)
    return fig, data, full


# ------------------------------------------------------------------------------------ panel D
def panel_d(table) -> tuple:
    """Treatment x cluster, drawn exactly as before: colour = signed marker shift (z), size =
    -log10 q, x where the treatment measured too few marker genes.

    One mark is added. A cell the module tested and then REFUSED -- its marker set lying too far
    from the middle of the expression range for a matched set to be drawn around it -- was being
    drawn as an ordinary coloured dot, which reads a refusal as a result. It now carries a tilde.
    """
    t = table[table["cluster_kind"] == "our region"]
    # The row order of the published figure, taken from the table it was drawn from, so the rows
    # do not reshuffle under a rebuild.
    before = pd.read_csv(f"{RES}/drug_by_cluster.tsv", sep="\t")
    order = list(dict.fromkeys(before[before.cluster_kind == "our region"]["treatment_label"]))
    trt = [l for l in order if l in set(t["treatment_label"])]
    trt += [l for l in dict.fromkeys(t["treatment_label"]) if l not in trt]
    FS.use()
    fig, ax = FS.plot_figure(len(ORDER) * 4.6, len(trt) * 4.6, extra_bottom_mm=2)
    RC = dict(PF.REGION_COLOUR); RC.setdefault("G10", FS.BACKGROUND)
    n_refused = 0
    for yi, tr in enumerate(trt):
        for xi, reg in enumerate(ORDER):
            r = t[(t["treatment_label"] == tr) & (t["cluster"] == reg)]
            if r.empty or not bool(r["testable"].iloc[0]) or pd.isna(r["signed_z"].iloc[0]):
                ax.scatter(xi, yi, marker="x", s=10, color=FS.CONTROL, lw=0.6)
                continue
            if not bool(r["expression_matched"].iloc[0]):
                ax.text(xi, yi, REFUSED_MARK, ha="center", va="center", fontsize=FS.NOTE_PT,
                        color=FS.CONTROL)
                n_refused += 1
                continue
            zv = float(r["signed_z"].iloc[0]); qv = float(r["signed_q"].iloc[0])
            size = 6 + 22 * min(4.0, -np.log10(max(qv, 1e-4)))
            ax.scatter(xi, yi, s=size, c=[zv], cmap="RdBu_r", vmin=-3, vmax=3, lw=0.3,
                       edgecolor=FS.INK)
    ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER, rotation=90)
    for tl, reg in zip(ax.get_xticklabels(), ORDER):
        tl.set_color(RC.get(reg, FS.INK))
    short_t = {"transcriptome": "RNA", "proteome": "protein"}

    def tname(x):
        parts = [q.strip() for q in x.split(",")]
        return parts[0] if len(parts) == 1 else f"{parts[0]}, {short_t.get(parts[1], parts[1])}"

    ax.set_yticks(range(len(trt))); ax.set_yticklabels([tname(x) for x in trt])
    ax.set_xlim(-0.6, len(ORDER) - 0.4); ax.set_ylim(len(trt) - 0.5, -0.5)
    ax.tick_params(length=0)
    sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=plt.Normalize(-3, 3))
    cb = fig.colorbar(sm, ax=ax, fraction=0.05, pad=0.03)
    cb.set_label("Marker shift (z-score)"); cb.outline.set_linewidth(0.6)
    for qv, lab in ((0.05, "q = 0.05"), (0.001, "q = 0.001")):
        ax.scatter([], [], s=6 + 22 * -np.log10(qv), color="white", edgecolor=FS.INK, lw=0.3,
                   label=lab)
    ax.scatter([], [], marker="x", s=10, color=FS.CONTROL, label="not measured")
    ax.plot([], [], ls="", marker=r"$\sim$", ms=4, color=FS.CONTROL,
            label="not separable")
    FS.legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=3)
    print(f"  panel d: {n_refused} cells refused (tested, not separable from expression)")
    return fig, t


# ------------------------------------------------------------------------------------ panel E
def reached(table) -> dict:
    """Per region: the treatment reaching it hardest, and its signed effect on the markers."""
    d = table[(table.cluster_kind == "our region") & table.reaches_cluster.astype(bool)]
    out = {}
    for reg, g in d.groupby("cluster"):
        b = g.reindex(g["signed_z"].abs().sort_values(ascending=False).index).iloc[0]
        out[reg] = (str(b["treatment_label"]).split(",")[0], float(b["signed_effect"]))
    return out


def candidates() -> dict:
    """Per region: its top druggable genes, for the regions no treatment reaches."""
    d = pd.read_csv(f"{RES}/druggability.tsv", sep="\t")
    d = d[d["q_bh"] < 0.05].sort_values("rank_in_region")

    def name(sym, prod):
        if isinstance(sym, str) and sym.strip() and sym.lower() != "nan":
            return sym
        prod = str(prod).replace(", putative", "").strip()
        return prod if prod and prod.lower() != "nan" else None

    out = {}
    for r, g in d.groupby("region_highest"):
        out[r] = [n for n in (name(sy, pr) for sy, pr in zip(g["symbol"], g["product"])) if n]
    return out


def panel_e(d, R, C) -> tuple:
    """The map with the treatment that reaches each region, and a candidate where none does."""
    def text_candidate(reg):
        if reg in R:
            drug, eff = R[reg]
            return f"{reg}: {drug} {eff:+.2f}"
        genes = C.get(reg, [])
        for g in genes:
            if g in KNOWN_INHIBITOR:
                return f"{reg}: {KNOWN_INHIBITOR[g]} †"
        if genes:
            return f"{reg}: {SHORT_TARGET.get(genes[0], genes[0])} †"
        return f"{reg}: n.d."

    labels = {r: text_candidate(r) for r in PF.REGIONS}
    fig = plt.figure(figsize=(100.0 / 25.4, 58.0 / 25.4))
    g = fig.add_gridspec(1, 3, width_ratios=[0.95, 1.1, 0.95], wspace=0.03)
    PF.annotated_map(fig, g[0], g[1], g[2], d, labels, fontsize=FS.FONT_PT)
    for t in fig.findobj(matplotlib.text.Text):
        if "†" in t.get_text():
            t.set_fontstyle("italic")
    rows = [{"region": r, "label": labels[r],
             "kind": "measured" if r in R else ("candidate" if C.get(r) else "none")}
            for r in PF.REGIONS]
    return fig, pd.DataFrame(rows)


# ------------------------------------------------------------------------------- write a panel
def write_panel(letter: str, fig, data: pd.DataFrame, stats: pd.DataFrame, sources: list) -> None:
    folder = os.path.join(FIG, f"panel_{letter}")
    os.makedirs(os.path.join(folder, "source_data"), exist_ok=True)
    sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")
    import spacr_figstyle as sfs
    report = sfs.check_figure(fig)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(folder, f"panel_{letter}.{ext}"),
                    dpi=600 if ext == "png" else None, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    if report:
        print(f"  panel {letter}: check_figure -> {report}")
    data.to_csv(os.path.join(folder, "data.csv"), index=True)
    stats.to_csv(os.path.join(folder, "stats.csv"), index=False)
    note = os.path.join(folder, "source_data", "SOURCE_DATA_LOCATION.txt")
    with open(note, "w") as fh:
        fh.write("Source data not copied whole into the repository.\n\n")
        for s in sources:
            fh.write(f"{s}\n")
    print(f"  panel {letter}: written")


def compose() -> None:
    """The composed figure, each panel PDF placed where the layout says, letters stamped."""
    import pymupdf as fitz
    pt = 72.0 / 25.4
    lay = json.load(open(os.path.join(FIG, "figure_12_layout.json")))
    doc = fitz.open()
    page = doc.new_page(width=lay["width_mm"] * pt, height=lay["height_mm"] * pt)
    bold = os.path.expanduser("~/.local/share/fonts/OpenSans-Bold.ttf")
    for p in lay["panels"]:
        letter = p["letter"]
        rect = fitz.Rect(p["x_mm"] * pt, p["top_mm"] * pt,
                         (p["x_mm"] + p["w_mm"]) * pt, (p["top_mm"] + p["h_mm"]) * pt)
        src = fitz.open(os.path.join(FIG, f"panel_{letter}", f"panel_{letter}.pdf"))
        page.show_pdf_page(rect, src, 0, keep_proportion=True)
        src.close()
        page.insert_text(fitz.Point(p["x_mm"] * pt, p["letter_top_mm"] * pt + 10.0 * 0.9),
                         letter.upper(), fontsize=10.0, fontname="osb", fontfile=bold,
                         color=(0, 0, 0))
    doc.save(os.path.join(FIG, "figure_12.pdf"), garbage=4, deflate=True)
    page.get_pixmap(dpi=600).save(os.path.join(FIG, "figure_12.png"))
    doc.close()
    print("  composed figure_12.pdf and .png")


def main() -> None:
    table = legacy_shaped()
    print(f"treatment table: {len(table)} rows, "
          f"{int(table.reaches_cluster.sum())} reached (signed)")

    PF.use("v150f")
    d = PF.load(with_expression=False)
    d["drugcluster"] = table                      # the only swap; the drawers are unchanged

    import anndata as ad
    a = ad.read_h5ad(f"{BRADY}/data/processed/v150f_clustered.h5ad", backed="r")
    obs = a.obs.copy()

    H5AD_NOTE = (f"{BRADY}/data/processed/v150f_clustered.h5ad\n"
                 "  on disk at the path above (workstation 'carruthers');")
    MODULE_NOTE = (f"{MODULE_TABLE}\n"
                   "  written by scripts/brady_singlecell/brady_singlecell_run.py, which computes it\n"
                   "  through parascape.cluster_axis.test_clusters_against_axis;")

    fig, data, full = panel_c(obs)
    stats = full.reset_index().rename(columns={"index": "cluster"})
    write_panel("c", fig, data, stats, [H5AD_NOTE])

    fig, t = panel_d(table)
    write_panel("d", fig, t.set_index(["cluster", "treatment"]), t, [MODULE_NOTE])

    R, C = reached(table), candidates()
    print("  reached regions:", ", ".join(sorted(R)))
    fig, rows = panel_e(d, R, C)
    # stats.csv keeps the whole candidate table the panel chooses from, as the folder carried
    # before: the labels alone are not enough to check a candidate call.
    cand = pd.read_csv(f"{RES}/druggability.tsv", sep="\t")
    write_panel("e", fig, rows.set_index("region"), cand[cand["q_bh"] < 0.05],
                [MODULE_NOTE, f"{RES}/druggability.tsv"])

    compose()


if __name__ == "__main__":
    main()
