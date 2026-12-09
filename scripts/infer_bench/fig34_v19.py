"""Figures 3 and 4, version 19: TEN versions of each, for Einar to choose from (round 10, 2026-12-03).

Einar: "the figure in general looks messy, there is too much whitespace ... these concepts can be
visualized in more intuitive ways. Try out some different versions and I'll tell you which ones I like."

Every version obeys the house rules AND the Lourido conventions survey
(`/media/carruthers/mnt2/parascape/lourido_figure_conventions.md`):
  * tokens on the plotting area (gene names, n, counts, threshold names) but never a SENTENCE, and
    never a legend strip under the figure: keys are frameless, inside the axes, in an empty corner;
  * known vs proposed is ONE HUE, dark = established, light = proposed (hyperLOPIT Fig 3B);
  * genes are NAMED, "TGME49_285700 (GRA20)", never a bare number;
  * a confidence or confusion matrix is a FILLED SQUARE heatmap; circles are kept only where the area
    carries a real second variable;
  * violin when the shape is the message, Tukey box when >= 4 categories are ranked on one score;
  * panels are small and packed; gaps are filled with keys and labels, not left empty.

    python -I fig34_v19.py [--only fig3|fig4] [--versions 1,2,3]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import fig34 as F15  # noqa: E402
import fig_house_v18 as HS  # noqa: E402
from fig_house_v18 import letter, tilt  # noqa: E402
from parascape import figstyle as FS  # noqa: E402
from parascape import inference_findings as IF  # noqa: E402

V16 = "/media/carruthers/mnt2/parascape/paper_figs_v16"
DATA = os.path.join(V16, "data")
OUT = "/media/carruthers/mnt2/parascape/paper_figs_v19"
HOST = "/media/carruthers/mnt2/parascape/hostfacing_2026_12_03"
#: the corrected host-facing analysis. `variant_summary.auc_positive` in the earlier run is a
#: CALIBRATION measure despite its name, and 0.653 is the share of positives, which is the chance level
#: for average precision and not for an AUC. Never quote the two together; read the discrimination AUC
#: from here instead. READ, never recomputed.
IDEAS = "/media/carruthers/mnt2/parascape/hostfacing_ideas_2026_12_03"
#: the false-discovery audit (nightly dde5a4e5). READ, never recomputed.
FDR = "/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03"
#: Einar's ruling (round 10): figure 3's headline FDR is the CORRECTED 13.5 %, with the 5.4 %
#: held-out rate shown beside it, because for the one label class whose label and whose check come
#: from independent sources the real error is 2.5x the held-out rate.
FDR_HEADLINE = (0.134668, 0.085827, 0.205002)
FDR_HELDOUT = 0.054167
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
F15.DATA, F15.OUT = DATA, V16
V4, V5, sfs = F15.V4, F15.V5, F15.sfs

import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402

GREY, PARA, NAVY, TEAL, LBLUE = F15.GREY, F15.PARA, F15.NAVY, F15.TEAL, F15.LBLUE
MAG, AMBER = F15.MAG, F15.AMBER
KIND = F15.KIND
CMAP = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", "#78AED2", NAVY])
#: one hue, dark = established, light = newly proposed (hyperLOPIT Fig 3B)
KNOWN_DARK, PROPOSED_LIGHT = NAVY, "#9FC3DF"
#: the five classes a call takes against the ToxoDB annotation. The three that sit on the
#: "how well known is it" axis are one blue family, dark to light; the two that are errors keep
#: their own hues because they are a different kind of thing.
NOV_COL = {"validated": NAVY, "supported": "#78AED2", "new": "#CFE2F0",
           "incorrect": MAG, "conflicting": AMBER}
NOV_ORDER = ["validated", "incorrect", "supported", "conflicting", "new"]
VERDICT_TO_CLASS = {"validated": "validated", "likely wrong": "incorrect", "supported": "supported",
                    "questioned": "conflicting", "new": "new"}
#: how many single data types reach a call on its own; an ordinal, so one blue family
DEP_BINS = [(-1, 0, "0"), (0, 1, "1"), (1, 2, "2"), (2, 4, "3-4"), (4, 99, ">4")]
DEP_COL = ["#0A3A66", "#13629E", PARA, "#78AED2", "#CFE2F0"]
TYPES = ["RNA-seq", "ribosome profiling", "protein abundance", "modifications", "interaction partners",
         "sequence and structure", "conservation"]
TYPE_SHORT = {"RNA-seq": "RNA", "ribosome profiling": "Ribo", "protein abundance": "Prot",
              "modifications": "PTM", "interaction partners": "Int",
              "sequence and structure": "Seq", "conservation": "Cons", "all": "All"}
LABELS8 = [("hyperLOPIT niche", "LOPIT"), ("compartment (papers)", "Comp"),
           ("complex (CORUM human, copied by orthology)", "Cplx"),
           ("KEGG pathway (copied by orthology)", "Path"),
           ("interaction module (STRING, measured in Toxoplasma)", "STR-Tg"),
           ("interaction module (STRING, copied by orthology)", "STR-or"),
           ("enzymatic function (EC class)", "EC"), ("host-facing (papers)", "Host")]
SET_SHORT = {"Aminoacyl-tRNA biosynthesis": "aa-tRNA", "Propanoate metabolism": "Propan.",
             "Pentose phosphate pathway": "PPP", "TCA cycle": "TCA",
             "Carbon fixation by Calvin cycle": "Calvin", "Pyruvate metabolism": "Pyruv.",
             "Pyrimidine metabolism": "Pyrim.", "Purine metabolism": "Purine",
             "Fructose and mannose metabolism": "Fru/Man", "Oxidative phosphorylation": "OXPHOS",
             "ligases": "EC 6", "oxidoreductases": "EC 1", "lyases": "EC 4", "isomerases": "EC 5",
             "transferases": "EC 2", "hydrolases": "EC 3"}


# ----------------------------------------------------------------------------------------- data
_D = {}


def load():
    if _D:
        return _D
    D = F15.read()
    D["groups"] = pd.read_csv(os.path.join(DATA, "proposal_groups.csv"))
    D["edges"] = pd.read_csv(os.path.join(DATA, "proposal_edges.csv.gz"))
    D["tc"] = pd.read_csv(os.path.join(DATA, "type_confidence.csv.gz"), low_memory=False)
    D["tm"] = pd.read_csv(os.path.join(DATA, "type_measurements.csv.gz")).set_index("gene_id")
    D["hop_label"] = pd.read_csv(os.path.join(DATA, "held_out_precision_by_label.csv"))
    D["sets"] = pd.read_csv(os.path.join(DATA, "metabolic_set_best_share.csv"))
    D["hev"] = pd.read_csv(os.path.join(DATA, "host_evidence.csv")).set_index("gene_id")
    M = pd.read_csv(os.path.join(V14, "map.csv"))
    D["map"] = M.set_index("gene_id")[["x", "y"]]
    # --- the rebuilt host-facing label (nightly a3510bea); READ, never recomputed
    D["hf_num"] = pd.read_csv(os.path.join(HOST, "figure_4_host_facing_numbers.csv"))
    D["hf_calls"] = pd.read_csv(os.path.join(HOST, "call_certainty.csv"))
    D["hf_prov"] = pd.read_csv(os.path.join(HOST, "host_facing_provenance.csv"))
    D["hf_types"] = pd.read_csv(os.path.join(HOST, "data_type_recovery.csv"))
    D["hf_pr"] = pd.read_csv(os.path.join(HOST, "precision_recall.csv.gz"))
    D["fdr_class"] = pd.read_csv(os.path.join(FDR, "fdr_by_label_class.csv")).set_index("label")
    D["fdr_host"] = pd.read_csv(os.path.join(FDR, "host_facing_fdr.csv"))
    C = D["calls"]
    C["klass"] = C["verdict"].map(VERDICT_TO_CLASS)
    tcols = [f"conf {t}" for t in TYPES]
    C["n_types"] = IF.types_reaching(C[tcols])
    _D.update(D)
    return _D


def gene_label(D, g, with_id=True, n=26):
    """`TGME49_285700 (GRA20)` the way eLife 93877 Fig 4H writes `TGGT1_218240 (IMC25)`."""
    nm = str(D["gname"].get(g, "") or "").strip()
    if nm in ("", "nan", "None"):
        p = str(D["product"].get(g, "") or "")
        p = p.replace(", putative", "").replace("hypothetical protein", "hypothetical")
        nm = p[:16] + ("…" if len(p) > 16 else "")
    s = (str(g) if with_id else str(g).replace("TGME49_", "")) + (f" ({nm})" if nm else "")
    return s if len(s) <= n else s[:n - 1] + "…"


def is_uncharacterised(D, g):
    p = str(D["product"].get(g, "") or "").lower()
    return ("hypothetical" in p) or ("unspecified" in p) or p in ("", "nan")


# ----------------------------------------------------------------------------------- primitives
def key_in_axes(ax, entries, loc="upper right", title=None):
    """A frameless key INSIDE the axes, coloured text, no handles (eLife 80336 Fig 2E)."""
    from matplotlib.lines import Line2D
    labs = ([title] if title else []) + [t for t, _c in entries]
    cols = (["black"] if title else []) + [c for _t, c in entries]
    lg = ax.legend(handles=[Line2D([], [], ls="", marker="") for _ in labs], labels=labs, loc=loc,
                   frameon=False, handlelength=0, handletextpad=0, borderaxespad=0.2,
                   labelspacing=0.25, labelcolor=cols, fontsize=sfs.FONT_PT)
    return lg


def square_heat(fig, left, bottom, ncols, nrows, cell, M, norm=None, cmap=CMAP, mark=None):
    """A FILLED SQUARE heatmap -- the form his corpus uses for a confidence or confusion matrix."""
    ax = fig.add_axes(sfs._rect(fig, left, bottom, ncols * cell, nrows * cell))
    ax._fs_n, ax._fs_kind, ax._fs_cells = None, "heatmap", (ncols, nrows)
    fig._fs_axes.append(ax)
    A = np.asarray(M, float)
    ax.imshow(np.where(np.isfinite(A), A, np.nan), cmap=cmap, norm=norm or Normalize(0, 1),
              aspect="auto", extent=(-0.5, ncols - 0.5, nrows - 0.5, -0.5), interpolation="nearest")
    if mark is not None:
        for i, j in zip(*np.nonzero(~np.isfinite(A))):
            ax.text(j, i, mark, ha="center", va="center", fontsize=sfs.FONT_PT, color="black")
    ax.set_xticks(range(ncols))
    ax.set_yticks(range(nrows))
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    return ax


def cbar(fig, left, bottom, w, h, norm=None, cmap=CMAP, title="Confidence", ticks=None,
         horiz=False):
    """A colour bar aligned with its matrix: same height beside it, or same width beneath it."""
    if ticks is None:                 # a short bar cannot carry 0.8 and 1 without them touching
        ticks = (0, 0.5, 0.8, 1) if (w if horiz else h) >= 1.30 else (0, 0.5, 1)
    cax = fig.add_axes(sfs._rect(fig, left, bottom, w, h))
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm or Normalize(0, 1), cmap=cmap), cax=cax,
                      orientation="horizontal" if horiz else "vertical")
    cb.set_ticks(list(ticks))
    cb.set_ticklabels([f"{t:g}" for t in ticks])
    cb.outline.set_linewidth(sfs.LINE_PT)
    cb.ax.tick_params(length=2, width=sfs.LINE_PT, pad=1.0)
    cb.set_label(title, labelpad=2)
    if not horiz:
        cax.yaxis.set_label_position("right")
    cax._fs_n, cax._fs_kind = None, "other"
    fig._fs_axes.append(cax)
    return cb


def callout(fig, left, top, width, rows, title=None, lh=0.175):
    """A NAMED GENE CALLOUT TABLE (Brieflow Fig 5A): bold = established member, regular coloured =
    characterised but a possible novel role, italic = uncharacterised. His answer to a network."""
    n = len(rows) + (1 if title else 0)
    ax = fig.add_axes(sfs._rect(fig, left, top - n * lh, width, n * lh))
    ax.set_axis_off()
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlim(0, 1)
    ax.set_ylim(n, 0)
    y = 0
    if title:
        ax.text(0, 0.5, title, ha="left", va="center", fontsize=sfs.FONT_PT, fontweight="semibold")
        y = 1
    for text, colour, style in rows:
        kw = dict(fontweight="bold") if style == "bold" else (dict(style="italic") if style == "italic" else {})
        ax.text(0, y + 0.5, text, ha="left", va="center", fontsize=sfs.FONT_PT, color=colour, **kw)
        y += 1
    ax._fs_n, ax._fs_kind = None, "other"
    fig._fs_axes.append(ax)
    return ax


def style():
    V4.style()
    plt.rcParams.update({"axes.linewidth": sfs.LINE_PT, "xtick.major.width": sfs.LINE_PT,
                         "ytick.major.width": sfs.LINE_PT, "lines.linewidth": sfs.LINE_PT,
                         "patch.linewidth": sfs.LINE_PT, "font.size": 8.0, "axes.labelsize": 8.0,
                         "axes.titlesize": 8.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0})


# ------------------------------------------------------------------------------- content panels
def exemplars(D, n=4):
    """The four clusters of known biology holding integration-only members, as v18 chose them."""
    G = D["groups"]
    g3 = IF.pick_groups(G[G["scope"] == "new|integration_only"], n=3, min_enrichment=5,
                        by="proposed_poorly_annotated")
    g2 = IF.pick_groups(G[(G["scope"] == "supported|integration_only") & ~G["label"].isin(g3["label"])],
                        n=1, min_enrichment=5, by="proposed_poorly_annotated")
    gid = list(g3["group"]) + list(g2["group"])
    return [D["groups"].set_index("group").loc[g] for g in gid[:n]]


def group_title(D, g, n=26):
    m = re.match(r"module \d+ \(hub TGME49_\d+: (.*)\)", str(g["value"]))
    v = f"STRING: {m.group(1).replace(' protein, putative', '')}" if m else \
        F15.short_value(g["label"], g["value"], D["gname"]).replace(" in eukaryotes", "")
    v = (v.replace("mitochondrion", "mito.").replace("ribosomal subunit", "ribosome")
         .replace("mitochondrial", "mito.").replace(" protein, putative", ""))
    return v if len(v) <= n else v[:n - 1] + "…"


def p_dependency(fig, x, y, h, D, labs, short):
    """How many single data types reach each new call on its own. 0 = only the merged profile does."""
    C = D["calls"]
    newc = C[C["new_call"]]
    ax = sfs.cond_axes(fig, x, y, len(labs), h)
    T = pd.DataFrame({nm: [((newc["label"] == l) & (newc["n_types"] > lo) & (newc["n_types"] <= hi)).sum()
                           for l in labs] for lo, hi, nm in DEP_BINS}, index=labs)
    P = 100 * T.div(T.sum(axis=1).clip(lower=1), axis=0)
    bot = np.zeros(len(labs))
    for col, nm in zip(DEP_COL, [b[2] for b in DEP_BINS]):
        ax.bar(range(len(labs)), P[nm], sfs.BAR_FRAC, bottom=bot, color=col, lw=0)
        bot += P[nm].to_numpy()
    mid = np.r_[0, np.cumsum(P.iloc[-1].to_numpy())]
    for k, (col, nm) in enumerate(zip(DEP_COL, [b[2] for b in DEP_BINS])):
        if P.iloc[-1].to_numpy()[k] > 7:          # direct coloured label, his first-choice legend
            ax.text(len(labs) - 0.62, (mid[k] + mid[k + 1]) / 2, nm, ha="left", va="center",
                    fontsize=sfs.FONT_PT, color=col)
    tilt(ax, [short[l] for l in labs])
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0, 100)
    HS.ticks(ax, 0, 100, 5)
    ax.set_ylabel("New calls (%)", labelpad=2)
    return ax, T


def p_classes(fig, x, y, h, D, labs, short, pct=False):
    """What every new call is against the ToxoDB annotation, as counts (denominators must show)."""
    C = D["calls"]
    newc = C[C["new_call"]]
    ax = sfs.cond_axes(fig, x, y, len(labs), h)
    T = (newc.groupby(["label", "klass"]).size().unstack(fill_value=0)
         .reindex(index=labs, columns=NOV_ORDER, fill_value=0))
    V = 100 * T.div(T.sum(axis=1).clip(lower=1), axis=0) if pct else T
    bot = np.zeros(len(labs))
    for c in NOV_ORDER:
        ax.bar(range(len(labs)), V[c], sfs.BAR_FRAC, bottom=bot, color=NOV_COL[c], lw=0)
        bot += V[c].to_numpy()
    tilt(ax, [short[l] for l in labs])
    ax.tick_params(axis="x", pad=4.0)
    if pct:
        ax.set_ylim(0, 100)
        HS.ticks(ax, 0, 100, 5)
        ax.set_ylabel("New calls (%)", labelpad=2)
    else:
        top = max(3000, int(np.ceil(1.08 * bot.max() / 1000.0)) * 1000)   # 3000 unless the data reach it
        ax.set_ylim(0, top)
        HS.ticks(ax, 0, top, top // 1000 + 1)            # one tick per 1000 (4 ticks at 3000, as before)
        ax.set_ylabel("New calls (n)", labelpad=2)
    return ax, T


def p_fdr(fig, x, y, h, D, labs, short, headline=True):
    """FALSE DISCOVERY RATE per label class, read from the audit, never recomputed.

    The class's own measured rate against the ToxoDB annotation is the black bar with its grey 95 %
    band; the same model's held-out rate is the grey dashed reference. A class that cannot support an
    estimate is drawn as an UPPER BOUND -- an open arrow at the bound, with no bar -- because printing
    a point estimate on 0 of 26 would be a number with no power. The class name is written in black
    where the label and the check are independent of each other, and in grey where they are not: a
    label copied by orthology, or read from the same ToxoDB fields the check uses, cannot check
    itself. Einar's headline (round 10) is the CORRECTED rate, drawn as the black threshold line."""
    FC = D["fdr_class"]
    ax = sfs.cond_axes(fig, x, y, len(labs), h)
    rows = []
    for i, l in enumerate(labs):
        if l not in FC.index:
            continue
        r = FC.loc[l]
        est = str(r["annotation_status"]) == "estimated"
        indep = str(r["annotation_independent"])
        col = "black" if indep == "yes" else (GREY if indep == "partly" else "#B9B9B9")
        hi = 100 * float(r["annotation_hi"])
        if est:
            ax.fill_between([i - 0.42, i + 0.42], [100 * float(r["annotation_lo"])] * 2, [hi] * 2,
                            color=GREY, alpha=0.35, lw=0)
            ax.plot([i - 0.42, i + 0.42], [100 * float(r["annotation_fdr"])] * 2, color="black",
                    lw=1.2, solid_capstyle="butt", zorder=5)
        else:
            ax.annotate("", (i, min(hi, 39)), xytext=(i, 0), zorder=5,
                        arrowprops=dict(arrowstyle="-|>", lw=sfs.LINE_PT, color="#9A9A9A",
                                        mutation_scale=6))
            ax.text(i, min(hi, 37) + 1.0, f"\u2264{hi:.0f}", ha="center", va="bottom",
                    fontsize=sfs.FONT_PT, color="#9A9A9A")
        ho = 100 * float(r["held_out_fdr"])
        ax.plot([i - 0.42, i + 0.42], [ho] * 2, color=GREY, lw=1.0, ls=(0, (2, 1.5)),
                solid_capstyle="butt", zorder=4)
        ax.get_xticklabels()
        rows.append({"label": l, "annotation_fdr": float(r["annotation_fdr"]),
                     "status": str(r["annotation_status"]), "independent": indep,
                     "held_out_fdr": float(r["held_out_fdr"])})
    if headline:
        ax.axhline(100 * FDR_HEADLINE[0], color="black", lw=1.0, zorder=6)

        ax.axhline(100 * FDR_HELDOUT, color=GREY, lw=1.0, ls=(0, (2, 1.5)), zorder=6)

    if headline:
        key_in_axes(ax, [("13.5 % corrected", "black"), ("5.4 % held out", GREY)], "upper left")
    tilt(ax, [short[l] for l in labs])
    for tl, l in zip(ax.get_xticklabels(), labs):
        if l in FC.index:
            ind = str(FC.loc[l, "annotation_independent"])
            tl.set_color("black" if ind == "yes" else (GREY if ind == "partly" else "#B9B9B9"))
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0, 42)
    HS.ticks(ax, 0, 40, 5)
    ax.set_ylabel("False discovery rate (%)", labelpad=2)
    return ax, rows


def p_error(fig, x, y, h, D, labs, short):
    return p_fdr(fig, x, y, h, D, labs, short)


def p_network(fig, x, y, size, D, g, label_nodes=True, fade=False, max_known=30, title=None):
    """A node-link cluster. His corpus has NO networks, so this is kept only for the versions that
    test it against the callout table -- and then every node in it is NAMED."""
    import networkx as nx
    ax = sfs.free_axes(fig, x, y, size, size, kind="other")
    known = str(g["known_genes"]).split(";")
    prop = str(g["proposed_genes"]).split(";")
    E = D["edges"][D["edges"]["group"] == g.name]
    if len(known) > max_known:
        near = E[E["a"].isin(prop) | E["b"].isin(prop)]
        keep = list(dict.fromkeys([v for v in pd.concat([near["a"], near["b"]]) if v in set(known)]))
        known = (keep + [k for k in known if k not in set(keep)])[:max_known]
    nodes = set(known) | set(prop)
    E = E[E["a"].isin(nodes) & E["b"].isin(nodes)]
    G = nx.Graph()
    G.add_nodes_from(sorted(nodes))
    for _, e in E.iterrows():
        G.add_edge(e["a"], e["b"], w=max(e["weight"], 0.05))
    pos = nx.spring_layout(G, weight="w", seed=1, k=1.6 / np.sqrt(max(len(nodes), 1)))
    P = np.array(list(pos.values()))
    mid = P.mean(axis=0)
    far = {n: float(np.hypot(*(np.asarray(p) - mid))) for n, p in pos.items()}
    rmax = max(far.values()) or 1.0
    al = (lambda n, f=0.2, t=1.0: t - (t - f) * (far[n] / rmax) ** 1.3) if fade else (lambda n, f=0, t=0.9: t)
    for _, e in E[E["kind"] == "profile"].iterrows():
        ax.plot(*zip(pos[e["a"]], pos[e["b"]]), color=GREY, lw=sfs.LINE_PT,
                alpha=min(al(e["a"], 0.1, 0.6), al(e["b"], 0.1, 0.6)), zorder=1)
    for _, e in E[E["kind"] != "profile"].iterrows():
        ax.plot(*zip(pos[e["a"]], pos[e["b"]]), color="black", lw=sfs.LINE_PT,
                alpha=min(al(e["a"], 0.2, 1.0), al(e["b"], 0.2, 1.0)), zorder=2)
    ax.scatter([pos[n][0] for n in known], [pos[n][1] for n in known], s=10, color=KNOWN_DARK,
               lw=0, zorder=3)
    ax.scatter([pos[n][0] for n in prop], [pos[n][1] for n in prop], s=22, color=PROPOSED_LIGHT,
               lw=0.4, edgecolors=KNOWN_DARK, zorder=4)
    if label_nodes:
        placed = []
        spanx = float(np.ptp(P[:, 0])) or 1.0
        spany = float(np.ptp(P[:, 1])) or 1.0
        for k, n in enumerate(prop):
            px_, py_ = pos[n]
            if any(abs(py_ - b) < 0.17 * spany for _a, b in placed):
                continue
            right = px_ > mid[0] - 0.12 * spanx
            dy = 4
            ax.annotate(gene_label(D, n, with_id=False, n=11), pos[n], textcoords="offset points",
                        xytext=(-4 if right else 4, dy), fontsize=sfs.FONT_PT, color="black",
                        ha="right" if right else "left", annotation_clip=True, clip_on=True)
            placed.append((px_, py_))
            if len(placed) >= 3:
                break
    xs, ys = P[:, 0], P[:, 1]
    px = (xs.max() - xs.min()) * (0.16 if label_nodes else 0.08) + 1e-3
    py = (ys.max() - ys.min()) * (0.20 if label_nodes else 0.08) + 1e-3
    ax.set_xlim(xs.min() - px, xs.max() + px)
    ax.set_ylim(ys.min() - py, ys.max() + py * 1.6)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    if title:
        ax.set_title(title, fontsize=sfs.FONT_PT, pad=1, loc="left")
    return ax, known, prop


def p_callout(fig, x, top, width, D, g, title=None, max_rows=10, lh=0.175, nchar=22):
    """His answer to a network: the cluster's genes NAMED, with the typographic code of Brieflow
    Fig 5A -- bold = established member, regular coloured = characterised but a possible novel role,
    italic = uncharacterised."""
    known = str(g["known_genes"]).split(";")
    prop = str(g["proposed_genes"]).split(";")
    rows = []
    for n in known[:3]:
        rows.append((gene_label(D, n, n=nchar), KNOWN_DARK, "bold"))
    if len(known) > 3:
        rows.append((f"+{len(known) - 3} more known", GREY, "regular"))
    for n in prop[:max_rows - len(rows)]:
        rows.append((gene_label(D, n, n=nchar), PARA,
                     "italic" if is_uncharacterised(D, n) else "regular"))
    return callout(fig, x, top, width, rows, title=title, lh=lh)


def p_confmat(fig, x, bottom, D, label, genes, cell=0.16, transpose=True, circles=False,
              row_labels=True, labels_right=False):
    """Calibrated confidence in the proposed value, one row per data type and all data.

    `transpose`: genes down the LEFT, where there is room to NAME them (the survey's suggestion for
    the 22-column version). A filled SQUARE heatmap unless `circles`, which is kept only where the
    measurement count behind each cell is worth a second channel."""
    tc = D["tc"][D["tc"]["label"] == label].set_index("gene_id").reindex(genes)
    cols = [f"conf {t}" for t in TYPES]
    M = np.c_[tc[cols].to_numpy(float), tc["conf_all"].to_numpy(float)]        # genes x (types+all)
    tm = D["tm"].reindex(genes)
    S = np.c_[tm[list(TYPES)].to_numpy(float), tm["all"].to_numpy(float)]
    S = np.where(np.isfinite(S), S, 0.0)
    V = np.where(S > 0, M, np.nan)
    names = [TYPE_SHORT[t] for t in TYPES] + ["All"]
    A = V if transpose else V.T
    nr, nc = A.shape
    if circles:
        ax = FS.circle_heatmap_axes(fig, x, bottom, nc, nr, cell_in=cell)
        ax._fs_n, ax._fs_kind, ax._fs_cells = None, "heatmap", (nc, nr)
        fig._fs_axes.append(ax)
        scale = FS.circle_heatmap(ax, A, (S if transpose else S.T), CMAP, Normalize(0, 1),
                                  cell_in=cell, area="log", support_max=1600)
        ax._fs_scale = scale
    else:
        ax = square_heat(fig, x, bottom, nc, nr, cell, A, mark="×")
        ax._fs_scale = None
    if transpose:
        if labels_right:                      # row labels on the RIGHT, as eLife 93877 Fig 4H does
            ax.yaxis.tick_right()
            ax.yaxis.set_label_position("right")
        ax.set_yticklabels([gene_label(D, g, with_id=False, n=20) for g in genes] if row_labels else [])
        ax.set_xticklabels(names, rotation=45, ha="right", rotation_mode="anchor")
    else:
        ax.set_yticklabels(names)
        ax.set_xticklabels([gene_label(D, g, with_id=False, n=18) for g in genes], rotation=45,
                           ha="right", rotation_mode="anchor")
    return ax, pd.DataFrame(V, index=genes, columns=names)


def p_map(fig, x, y, size, D, highlight=(), title=None, names=None):
    """The gene map with the highlighted clusters shaded and NAMED on the map itself, the rest a
    plain grey background cloud (hyperLOPIT Fig 1E-G, Brieflow Fig 5A)."""
    ax = sfs.square_axes(fig, x, y, size)
    M = D["map"]
    gl = D["genes"].reindex(M.index)
    ax.scatter(M["x"], M["y"], s=0.6, color="#DCDCDC", lw=0, rasterized=True, zorder=1)
    for k, (cl, col) in enumerate(highlight):
        m = (gl["cluster"] == cl).to_numpy()
        ax.scatter(M["x"][m], M["y"][m], s=2.2, color=col, lw=0, rasterized=True, zorder=2)
        if names:
            cx, cy = M["x"][m].median(), M["y"][m].median()
            ox, oy = ((-6, 62), (70, 16), (6, -62), (-72, -26))[k % 4]
            ax.annotate(names[k], (cx, cy), textcoords="offset points", xytext=(ox, oy),
                        fontsize=sfs.FONT_PT, color=col, ha="center", va="center",
                        fontweight="semibold", zorder=5,
                        arrowprops=dict(arrowstyle="-", lw=sfs.LINE_PT, color=col))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP 1", labelpad=2)
    ax.set_ylabel("UMAP 2", labelpad=2)
    if title:
        ax.set_title(title, fontsize=sfs.FONT_PT, pad=1, loc="left")
    return ax


def p_rank(fig, x, y, size, D, name_top=8):
    """Every call ranked by certainty, as he ranks every protein (eLife 80336 Fig 2E): a grey curve,
    the classes recoloured in place, thresholds labelled in grey on the plot, hits NAMED."""
    ax = sfs.square_axes(fig, x, y, size)
    C = D["calls"][D["calls"]["new_call"]].copy()
    if "certainty" not in C.columns:
        C["certainty"] = C["confidence"]
    C = C.sort_values("certainty", ascending=False).reset_index(drop=True)
    r = np.arange(1, len(C) + 1)
    ax.scatter(r, C["certainty"], s=0.5, color="#D2D2D2", lw=0, rasterized=True, zorder=1)
    for k in ("validated", "new"):
        m = (C["klass"] == k).to_numpy()
        ax.scatter(r[m], C["certainty"].to_numpy()[m], s=0.7, color=NOV_COL[k], lw=0,
                   rasterized=True, zorder=2)
    ax.axhline(0.8, color=GREY, lw=sfs.LINE_PT, ls=(0, (2, 1.5)), zorder=3)
    ax.text(len(C) * 0.50, 0.81, "0.8", ha="center", va="bottom", fontsize=sfs.FONT_PT, color=GREY)
    ax.set_xlim(0, len(C))
    ax.set_ylim(0, 1)
    HS.ticks(ax, 0, 1, 5)
    HS.ticks(ax, 0, len(C), 4, axis="x", fmt="%.0f")
    ax.set_xlabel("Call rank", labelpad=2)
    ax.set_ylabel("Certainty", labelpad=2)
    return ax, C


def p_typerecovery(fig, x, y, h, D, variant="union"):
    """What each data type alone recovers of the host-facing label, as the area under the
    precision-recall curve against that label's chance rate (grey line). Read, not recomputed."""
    T = D["hf_types"].query("variant == @variant").copy()
    T["short"] = T["data_type"].map(TYPE_SHORT).fillna(T["data_type"])
    T = T.sort_values("average_precision", ascending=False)
    ax = sfs.cond_axes(fig, x, y, len(T), h)
    for i, (_, r) in enumerate(T.iterrows()):
        ax.bar(i, r["average_precision"], sfs.BAR_FRAC, color=PARA, lw=0)
    ax.axhline(float(T["chance_rate"].iloc[0]), color=GREY, lw=1.0, ls=(0, (2, 1.5)), zorder=4)
    ax.text(len(T) - 0.5, float(T["chance_rate"].iloc[0]) + 0.01, "chance", ha="right", va="bottom",
            fontsize=sfs.FONT_PT, color=GREY)
    tilt(ax, list(T["short"]))
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0, 0.8)
    HS.ticks(ax, 0, 0.8, 5)
    ax.set_ylabel("Area under precision-\nrecall curve", labelpad=2)
    return ax, T


def p_setrecovery(fig, x, y, h, D, box=False):
    """Every known metabolic set against ITS OWN shuffled clusters, as a PAIRED GREY BAR in the
    adjacent slot -- his pairing idiom -- not a floating crossbar."""
    S = D["sets"].copy()
    S["kind"] = S["set"].str.split("|").str[0]
    S["value"] = S["set"].str.split("|", n=1).str[1]
    S["cat"] = [IF.kegg_category(v) if k == "pathway" else "metabolism" for k, v in zip(S["kind"], S["value"])]
    Sm = S[S["cat"] == "metabolism"].sort_values(["kind", "observed"], ascending=[False, False])
    names = [SET_SHORT.get(F15.set_name(v), F15.set_name(v)) for v in Sm["set"]]
    if box:                       # >= 4 categories ranked on one score -> Tukey boxes (round 10)
        ax = sfs.cond_axes(fig, x, y, 2, h)
        ax.boxplot([Sm["random_mean"].to_numpy(), Sm["observed"].to_numpy()], positions=[0, 1],
                   widths=sfs.BAR_FRAC, patch_artist=True, showfliers=False, whis=1.5,
                   medianprops=dict(color="black", lw=sfs.LINE_PT),
                   boxprops=dict(facecolor=GREY, edgecolor="black", lw=sfs.LINE_PT),
                   whiskerprops=dict(color="black", lw=sfs.LINE_PT),
                   capprops=dict(color="black", lw=sfs.LINE_PT))
        ax.findobj(matplotlib.patches.PathPatch)[1].set_facecolor(PARA)
        tilt(ax, ["shuffled", "observed"])
        ax.tick_params(axis="x", pad=4.0)
        ax.set_ylim(0, 1)
        HS.ticks(ax, 0, 1, 5)
        ax.set_ylabel("Members in best\ncluster (fraction)", labelpad=2)
        return ax, Sm
    ax = sfs.cond_axes(fig, x, y, len(Sm), h)
    w = sfs.BAR_FRAC / 2
    for i, (_, r) in enumerate(Sm.iterrows()):
        ax.bar(i - w / 2, r["random_mean"], w, color=GREY, lw=0)
        ax.bar(i + w / 2, r["observed"], w, color=PARA, lw=0)
        if r["observed"] > r["random_hi"]:
            ax.text(i + w / 2, min(r["observed"], 0.94) + 0.02, "*", ha="center", va="bottom",
                    fontsize=sfs.FONT_PT)
    tilt(ax, names)
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0, 1)
    HS.ticks(ax, 0, 1, 5)
    ax.set_ylabel("Members in best\ncluster (fraction)", labelpad=2)
    return ax, Sm


def union_groups(D):
    """The rebuilt host-facing label, per gene: its known positives, and the calls ParaScape makes."""
    prov = D["hf_prov"]
    known_pos = set(prov.loc[prov["call"] == "host-facing", "gene_id"])
    calls = D["hf_calls"].query("variant == 'union'").copy()
    calls["new"] = ~calls["gene_id"].isin(set(prov["gene_id"]))
    return known_pos, calls


def p_sptexel(fig, x, y, h, D, aupr_first=False):
    """Signs of a host-facing protein, on the REBUILT (union) label, with the area under the
    precision-recall curve as the first group so the two-bar panel does not float alone (survey)."""
    known_pos, calls = union_groups(D)
    hev = D["hev"]
    new_cands = [g for g in calls.loc[calls["new"], "gene_id"] if g in hev.index]
    groups = [("random genes", GREY, list(hev.index)),
              ("known host-facing", KNOWN_DARK, [g for g in known_pos if g in hev.index]),
              ("new candidates", PROPOSED_LIGHT, new_cands)]
    flags = [("signal_peptide", "SP"), ("texel", "TEXEL")]
    HF = D["hf_num"].query("section == 'prediction'").pivot(index="variant", columns="name",
                                                            values="value").astype(float)
    nvar = 2 if aupr_first else 0
    ax = sfs.cond_axes(fig, x, y, nvar + 3 * len(flags) + (1 if aupr_first else 0), h)
    rows = []
    if aupr_first:
        for i, v in enumerate(("union", "secretory")):
            ax.bar(i, 100 * HF.loc[v, "average_precision"], sfs.BAR_FRAC, color=PARA, lw=0)
            ax.plot([i - sfs.BAR_FRAC / 2, i + sfs.BAR_FRAC / 2], [100 * HF.loc[v, "chance_rate"]] * 2,
                    color=GREY, lw=1.1, solid_capstyle="butt", zorder=4)
            rows.append({"group": "AUPRC " + v, "value": float(HF.loc[v, "average_precision"]),
                         "chance": float(HF.loc[v, "chance_rate"])})
        V4.group_line(ax, 0, 1, "AUPRC", 0.05)
    off = nvar + (1 if aupr_first else 0)
    for i, (col, short) in enumerate(flags):
        for j, (gname, c, genes) in enumerate(groups):
            v = hev.reindex(genes)[col].dropna().astype(bool)
            p, lo, hi = IF.rate_with_ci(int(v.sum()), int(len(v)))
            ax.bar(off + 3 * i + j, 100 * p, sfs.BAR_FRAC, color=c, lw=0)
            ax.plot([off + 3 * i + j] * 2, [100 * lo, 100 * hi], color="black", lw=sfs.LINE_PT,
                    solid_capstyle="butt")
            rows.append({"flag": col, "group": gname, "n": int(len(v)), "share": round(p, 3)})
        V4.group_line(ax, off + 3 * i, off + 3 * i + 2, short, 0.05)
    ax.set_xticks([])
    ax.set_ylim(0, 100)
    HS.ticks(ax, 0, 100, 5)
    ax.set_ylabel("Genes (%)", labelpad=2)
    return ax, rows


def p_hostfdr(fig, x, y, h, D):
    """FALSE DISCOVERY RATE of the POSITIVE host-facing calls at half recall, per label variant, read
    from the audit. This is the honest quantity: accuracy over all known genes flatters the label,
    because 87-90 % of it is negatives."""
    T = D["fdr_host"].set_index("variant").reindex(["papers", "evidence", "union", "secretory"])
    T = T.rename(columns={"held_out_fdr": "fdr", "lo": "fdr_lo", "hi": "fdr_hi"})
    ax = sfs.cond_axes(fig, x, y, len(T), h)
    for i, (v, r) in enumerate(T.iterrows()):
        ax.bar(i, 100 * float(r["fdr"]), sfs.BAR_FRAC, color=MAG if v == "secretory" else PARA, lw=0)
        ax.plot([i, i], [100 * float(r["fdr_lo"]), 100 * float(r["fdr_hi"])], color="black",
                lw=sfs.LINE_PT, solid_capstyle="butt")
    tilt(ax, ["papers", "evid.", "union", "secret."])
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0, 70)
    HS.ticks(ax, 0, 60, 4)
    ax.set_ylabel("False discovery rate (%)", labelpad=2)
    return ax, T


def p_secretory_auc(fig, x, y, h, D):
    """How well each data type, and all of them together, sorts an EXPORTED protein from one that only
    travels the secretory route: positive-class AUC on the `secretory` variant, where chance is 0.5.

    This is the quantity the earlier run never reported. It reported a calibration measure (0.677)
    against the share of positives (0.653), which are two different kinds of number. All the data
    together reaches 0.751 and beats every single data type."""
    A = pd.read_csv(os.path.join(IDEAS, "arm_summary.csv")).set_index("arm")
    all_row = A.loc["all data (published: views, embedding and spreading)"]
    T = pd.read_csv(os.path.join(HOST, "data_type_recovery.csv")).query("variant == 'secretory'")
    T = T.sort_values("auc_positive", ascending=False)
    names = ["all data"] + [TYPE_SHORT.get(t, t) for t in T["data_type"]]
    vals = [float(all_row["auc"])] + list(T["auc_positive"].astype(float))
    ax = sfs.cond_axes(fig, x, y, len(names), h)
    for i, v in enumerate(vals):
        ax.bar(i, v, sfs.BAR_FRAC, color=PARA, lw=0, zorder=2)
    ax.plot([0, 0], [float(all_row["auc_lo"]), float(all_row["auc_hi"])], color="black",
            lw=sfs.LINE_PT, solid_capstyle="butt", zorder=5)
    ax.axhline(0.5, color=GREY, lw=1.0, ls=(0, (2, 1.5)), zorder=3)
    ax.text(1.01, 0.5, "chance", ha="left", va="center", fontsize=sfs.FONT_PT,   # at the line end, off the bars
            color="black", transform=ax.get_yaxis_transform())
    tilt(ax, names)
    ax.tick_params(axis="x", pad=4.0)
    ax.set_ylim(0, 0.9)
    HS.ticks(ax, 0, 0.8, 5)
    ax.set_ylabel("Exported vs secretory (AUC)", labelpad=2)
    return ax, {"all_data": float(all_row["auc"]), "lo": float(all_row["auc_lo"]),
                "hi": float(all_row["auc_hi"]), "p": float(all_row["p_value"]),
                "by_type": dict(zip(T["data_type"], T["auc_positive"].astype(float)))}


def p_hostnull(fig, x, y, size, D):
    """Precision against recall for the
    rebuilt label, union against secretory, with each variant's own chance rate as its flat line."""
    ax = sfs.square_axes(fig, x, y, size)
    PR = D["hf_pr"].query("model == 'all data'")
    HF = D["hf_num"].query("section == 'prediction'").pivot(index="variant", columns="name",
                                                            values="value").astype(float)
    for v, col in (("union", PARA), ("secretory", MAG)):
        sub = PR[PR["variant"] == v].sort_values("recall")
        ax.plot(sub["recall"], sub["precision"], color=col, lw=1.0, zorder=3)
        ax.axhline(float(HF.loc[v, "chance_rate"]), color=col, lw=sfs.LINE_PT, ls=(0, (2, 1.5)),
                   zorder=2)
        ax.text(0.02, float(HF.loc[v, "chance_rate"]) + 0.015, f"{HF.loc[v, 'chance_rate']:.2f}",
                ha="left", va="bottom", fontsize=sfs.FONT_PT, color=col)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    HS.ticks(ax, 0, 1, 5)
    HS.ticks(ax, 0, 1, 5, axis="x")
    ax.set_xlabel("Recall", labelpad=2)
    ax.set_ylabel("Precision", labelpad=2)
    key_in_axes(ax, [(f"union {HF.loc['union', 'average_precision']:.2f}", PARA),
                     (f"secretory {HF.loc['secretory', 'average_precision']:.2f}", MAG)],
                loc="upper right")
    return ax, HF


# =============================================================================== FIGURE 3, ten ways
LABS = None
SHORT = None


def _labs(D):
    global LABS, SHORT
    if LABS is None:
        newc = D["calls"][D["calls"]["new_call"]]
        LABS = [l for l, _s in LABELS8 if (newc["label"] == l).any()]
        SHORT = dict(LABELS8)
    return LABS, SHORT


def f3_v01(D):
    """Version 1 -- the current figure, cleaned: no sentence legends, errors drawn as data plus a grey
    band, every network node named, square confidence heatmaps, keys inside the axes."""
    labs, short = _labs(D)
    W, H = 7.5, 7.2
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.15
    ax, _ = p_dependency(fig, 0.66, t - hb, hb, D, labs, short)
    letter(fig, 0.02, H - 0.02, "A")
    bx = 0.66 + len(labs) * sfs.SLOT_IN + 0.78
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, H - 0.02, "B")
    cx = bx + len(labs) * sfs.SLOT_IN + 0.78
    axc, _ = p_error(fig, cx, t - hb, hb, D, labs, short)
    letter(fig, cx - 0.56, H - 0.02, "C")
    t2 = t - hb - 0.62
    for i, g in enumerate(exemplars(D)):
        col, rw = i % 2, i // 2
        x0, y0 = 0.30 + col * 3.60, t2 - rw * 2.55
        p_network(fig, x0, y0 - 1.35, 1.35, D, g, label_nodes=True, title=group_title(D, g))
        hx = x0 + 1.92
        genes = str(g["proposed_genes"]).split(";")[:6]
        cell = 0.16
        axh, _ = p_confmat(fig, hx, y0 - 8 * cell, D, g["label"], genes, cell=cell, transpose=False)
        cbar(fig, hx + len(genes) * cell + 0.10, y0 - 8 * cell, 0.07, 8 * cell)
        letter(fig, x0 - 0.26, y0 + 0.22, "DEFG"[i])
    return fig, "networks with every node named, square confidence heatmaps, keys inside the axes"


def f3_v02(D):
    """Version 2 -- NO networks: his convention, a named gene callout table per cluster beside its
    confidence heatmap, with bold/regular/italic carrying evidence status."""
    labs, short = _labs(D)
    W, H = 7.5, 6.6
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.15
    ax, _ = p_dependency(fig, 0.66, t - hb, hb, D, labs, short)
    letter(fig, 0.02, H - 0.02, "A")
    bx = 0.66 + len(labs) * sfs.SLOT_IN + 0.78
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, H - 0.02, "B")
    cx = bx + len(labs) * sfs.SLOT_IN + 0.78
    axc, _ = p_error(fig, cx, t - hb, hb, D, labs, short)
    letter(fig, cx - 0.56, H - 0.02, "C")
    t2 = t - hb - 0.60
    for i, g in enumerate(exemplars(D)):
        col, rw = i % 2, i // 2
        x0, y0 = 0.30 + col * 3.70, t2 - rw * 2.20
        p_callout(fig, x0, y0, 1.60, D, g, title=group_title(D, g, 22), max_rows=8)
        genes = str(g["proposed_genes"]).split(";")[:6]
        hx = x0 + 2.12
        axh, _ = p_confmat(fig, hx, y0 - 0.16 - 8 * 0.16, D, g["label"], genes, cell=0.16,
                           transpose=False)
        cbar(fig, hx + len(genes) * 0.16 + 0.10, y0 - 0.16 - 8 * 0.16, 0.07, 8 * 0.16)
        letter(fig, x0 - 0.26, y0 + 0.04, "DEFG"[i])
    return fig, "named callout tables instead of networks (his convention), bold/regular/italic status"


def f3_v03(D):
    """Version 3 -- map-centred: one big gene map with the four clusters shaded and named on it, the
    callout tables beside it, and the summary bars as a narrow side column."""
    labs, short = _labs(D)
    W, H = 7.5, 5.4
    fig = sfs.figure(W, H)
    t = H - 0.22
    ex = exemplars(D)
    cols = [PARA, TEAL, MAG, AMBER]
    axm = p_map(fig, 0.55, t - 3.1, 3.1, D, [(int(g["cluster"]), c) for g, c in zip(ex, cols)])
    key_in_axes(axm, [(group_title(D, g, 20), c) for g, c in zip(ex, cols)], "lower left")
    letter(fig, 0.02, H - 0.02, "A")
    for i, (g, c) in enumerate(zip(ex, cols)):
        x0 = 3.95 + (i % 2) * 1.80
        y0 = t - (i // 2) * 1.55
        p_callout(fig, x0, y0, 1.70, D, g, title=group_title(D, g, 20), max_rows=7)
        letter(fig, x0 - 0.22, y0 + 0.04, "BCDE"[i])
    hb = 0.95
    ax, _ = p_dependency(fig, 0.66, 0.60, hb, D, labs, short)
    letter(fig, 0.02, 1.80, "F")
    bx = 0.66 + len(labs) * sfs.SLOT_IN + 0.78
    axb, _ = p_classes(fig, bx, 0.60, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, 1.80, "G")
    cx = bx + len(labs) * sfs.SLOT_IN + 0.78
    p_fdr(fig, cx, 0.60, hb, D, labs, short, headline=False)
    letter(fig, cx - 0.56, 1.80, "H")
    return fig, "the gene map as the hero, clusters named on it, callout tables beside, bars demoted"


def f3_v04(D):
    """Version 4 -- deliberately MINIMAL: four panels. What needed merging, what it is against the
    annotation, one worked cluster, its confidence. Everything else to the supplement."""
    labs, short = _labs(D)
    W, H = 7.5, 3.9
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.20
    ax, _ = p_dependency(fig, 0.66, t - hb, hb, D, labs, short)
    letter(fig, 0.02, H - 0.02, "A")
    bx = 0.66 + len(labs) * sfs.SLOT_IN + 0.80
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, H - 0.02, "B")
    g = exemplars(D)[0]
    cx = bx + len(labs) * sfs.SLOT_IN + 0.80
    p_callout(fig, cx, t, 1.65, D, g, title=group_title(D, g, 22), max_rows=9)
    letter(fig, cx - 0.22, t + 0.04, "C")
    genes = str(g["proposed_genes"]).split(";")[:6]
    cell = 0.16
    hy = t - hb - 0.80
    axh, _ = p_confmat(fig, 1.60, hy - len(genes) * cell, D, g["label"], genes, cell=cell,
                       transpose=True)
    cbar(fig, 1.60 + 8 * cell + 0.10, hy - len(genes) * cell, 0.07, len(genes) * cell)
    letter(fig, 0.02, hy + 0.20, "D")
    return fig, "minimal: four panels only, one worked cluster, the rest to the supplement"


def f3_v05(D):
    """Version 5 -- evidence-first: the hero is a square matrix of which data type carries which label
    class, aggregated over all calls, with the per-gene detail reduced to one exemplar."""
    labs, short = _labs(D)
    W, H = 7.5, 5.6
    fig = sfs.figure(W, H)
    t = H - 0.22
    C = D["calls"][D["calls"]["new_call"]]
    M = np.array([[C.loc[C["label"] == l, f"conf {ty}"].mean() for ty in TYPES] + 
                  [C.loc[C["label"] == l, "conf_all"].mean()] for l in labs])
    cell = 0.24
    ax = square_heat(fig, 1.15, t - len(labs) * cell, len(TYPES) + 1, len(labs), cell, M)
    ax.set_yticklabels([short[l] for l in labs])
    ax.set_xticklabels([TYPE_SHORT[ty] for ty in TYPES] + ["All"], rotation=45, ha="right",
                       rotation_mode="anchor")
    cbar(fig, 1.15 + (len(TYPES) + 1) * cell + 0.10, t - len(labs) * cell, 0.07, len(labs) * cell,
         title="Mean confidence")
    letter(fig, 0.02, H - 0.02, "A")
    hb = 1.15
    bx = 1.15 + (len(TYPES) + 1) * cell + 1.35
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, H - 0.02, "B")
    t2 = t - max(len(labs) * cell, hb) - 0.75
    g = exemplars(D)[0]
    p_callout(fig, 0.30, t2, 1.70, D, g, title=group_title(D, g, 22), max_rows=8)
    letter(fig, 0.02, t2 + 0.04, "C")
    genes = str(g["proposed_genes"]).split(";")[:6]
    p_confmat(fig, 2.25, t2 - 0.16 - 8 * 0.16, D, g["label"], genes, cell=0.16, transpose=False)
    cbar(fig, 2.25 + len(genes) * 0.16 + 0.10, t2 - 0.16 - 8 * 0.16, 0.07, 8 * 0.16)
    letter(fig, 2.00, t2 + 0.04, "D")
    ax2, _ = p_dependency(fig, 4.30, t2 - 1.05, 1.05, D, labs, short)
    letter(fig, 3.95, t2 + 0.04, "E")
    return fig, "evidence first: a square label-class x data-type matrix as the hero panel"


def f3_v06(D):
    """Version 6 -- the rank plot as the hero (eLife 80336 Fig 2E): every call ranked, thresholds
    labelled on the plot, the exemplar genes named with leader lines."""
    labs, short = _labs(D)
    W, H = 7.5, 4.6
    fig = sfs.figure(W, H)
    t = H - 0.22
    axr, C = p_rank(fig, 0.66, t - 2.45, 2.45, D)
    key_in_axes(axr, [("validated", NOV_COL["validated"]), ("new", NOV_COL["new"])], "lower left")
    letter(fig, 0.02, H - 0.02, "A")
    hb = 1.15
    bx = 3.28
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, H - 0.02, "B")
    cx = bx + len(labs) * sfs.SLOT_IN + 0.62
    axc, _ = p_error(fig, cx, t - hb, hb, D, labs, short)
    letter(fig, cx - 0.52, H - 0.02, "C")
    g = exemplars(D)[0]
    p_callout(fig, 3.80, t - hb - 0.78, 1.70, D, g, title=group_title(D, g, 22), max_rows=7)
    letter(fig, 3.55, t - hb - 0.61, "D")
    genes = str(g["proposed_genes"]).split(";")[:6]
    p_confmat(fig, 5.70, t - hb - 0.93 - 8 * 0.16, D, g["label"], genes, cell=0.16, transpose=False)
    cbar(fig, 5.70 + len(genes) * 0.16 + 0.10, t - hb - 0.93 - 8 * 0.16, 0.07, 8 * 0.16)
    letter(fig, 5.45, t - hb - 0.74, "E")
    return fig, "a ranked-call plot as the hero, in his rank-plot idiom, with named hits"


def f3_v07(D):
    """Version 7 -- no networks and no callout tables: each exemplar is a TRANSPOSED confidence
    matrix with the gene names down the left, where there is room to name them properly."""
    labs, short = _labs(D)
    W, H = 7.5, 6.5
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.10
    ax, _ = p_dependency(fig, 0.66, t - hb, hb, D, labs, short)
    letter(fig, 0.02, H - 0.02, "A")
    bx = 0.66 + len(labs) * sfs.SLOT_IN + 0.78
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, H - 0.02, "B")
    cx = bx + len(labs) * sfs.SLOT_IN + 0.78
    p_error(fig, cx, t - hb, hb, D, labs, short)
    letter(fig, cx - 0.56, H - 0.02, "C")
    t2 = t - hb - 0.80
    cell = 0.16
    for i, g in enumerate(exemplars(D)):
        col, rw = i % 2, i // 2
        genes = str(g["proposed_genes"]).split(";")[:8]
        x0 = 1.55 + col * 3.75
        y0 = t2 - rw * 2.45
        axh, _ = p_confmat(fig, x0, y0 - len(genes) * cell, D, g["label"], genes, cell=cell,
                           transpose=True)
        axh.set_title(group_title(D, g, 26), fontsize=sfs.FONT_PT, pad=1, loc="left")
        cbar(fig, x0 + 8 * cell + 0.10, y0 - len(genes) * cell, 0.07, len(genes) * cell)
        letter(fig, x0 - 1.28, y0 + 0.20, "DEFG"[i])
    return fig, "exemplars as transposed matrices with the genes named down the left, no networks"


def f3_v08(D):
    """Version 8 -- two dense columns: every summary statistic stacked at the left, the four
    exemplars as compact callout+matrix pairs at the right. Packed, with no interior gutters."""
    labs, short = _labs(D)
    W, H = 7.5, 7.3
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.05
    ax, _ = p_dependency(fig, 0.66, t - hb, hb, D, labs, short)
    letter(fig, 0.02, H - 0.02, "A")
    axb, _ = p_classes(fig, 0.66, t - 2 * hb - 0.62, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, 0.02, t - hb - 0.58, "B")
    p_error(fig, 0.66, t - 3 * hb - 1.24, hb, D, labs, short)
    letter(fig, 0.02, t - 2 * hb - 1.20, "C")
    cell = 0.16
    for i, g in enumerate(exemplars(D)):
        y0 = t - i * 1.52
        p_callout(fig, 2.78, y0, 1.40, D, g, title=group_title(D, g, 18), max_rows=5, nchar=17)
        genes = str(g["proposed_genes"]).split(";")[:6]
        p_confmat(fig, 5.55, y0 - 0.14 - len(genes) * cell, D, g["label"], genes, cell=cell,
                  transpose=True)
        letter(fig, 2.52, y0 + 0.04, "DEFG"[i])
    cbar(fig, 7.22, t - 4 * 1.52 + 0.50, 0.07, 1.00, title="")
    return fig, "two dense columns, no interior gutters: all statistics left, all exemplars right"


def f3_v09(D):
    """Version 9 (radical) -- one LEDGER: the strongest new calls as named rows, each with its own
    inline strip of per-data-type confidence, read like a table rather than looked at like a plot."""
    labs, short = _labs(D)
    W, H = 7.5, 5.8
    fig = sfs.figure(W, H)
    t = H - 0.22
    C = D["calls"][D["calls"]["new_call"] & D["calls"]["integration_only"]].copy()
    C = C.sort_values("conf_all", ascending=False).drop_duplicates("gene_id").head(22)
    genes = list(C["gene_id"])
    cell = 0.17
    tc = D["tc"].set_index(["label", "gene_id"])
    rows = []
    for gid, lab in zip(C["gene_id"], C["label"]):
        try:
            r = tc.loc[(lab, gid)]
        except KeyError:
            rows.append([np.nan] * 8)
            continue
        rows.append([float(r[f"conf {ty}"]) for ty in TYPES] + [float(r["conf_all"])])
    A = np.array(rows)
    ax = square_heat(fig, 2.05, t - len(genes) * cell, 8, len(genes), cell, A, mark="×")
    ax.set_yticklabels([gene_label(D, g, with_id=False, n=24) for g in genes])
    ax.set_xticklabels([TYPE_SHORT[ty] for ty in TYPES] + ["All"], rotation=45, ha="right",
                       rotation_mode="anchor")
    for i, (gid, lab) in enumerate(zip(C["gene_id"], C["label"])):
        ax.text(8.7, i, short[lab] if lab in short else lab[:6], ha="left", va="center",
                fontsize=sfs.FONT_PT, color=GREY)
    cbar(fig, 2.05 + 8 * cell + 0.58, t - len(genes) * cell, 0.07, len(genes) * cell,
         title="")
    letter(fig, 0.02, H - 0.02, "A")
    hb = 1.05
    bx = 4.95
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, H - 0.02, "B")
    ax2, _ = p_dependency(fig, bx, t - 2 * hb - 0.70, hb, D, labs, short)
    letter(fig, bx - 0.56, t - hb - 0.66, "C")
    p_error(fig, bx, t - 3 * hb - 1.40, hb, D, labs, short)
    letter(fig, bx - 0.56, t - 2 * hb - 1.36, "D")
    return fig, "radical: a named ledger of the strongest calls, read as a table, not a plot"


def f3_v10(D):
    """Version 10 (radical) -- the null as the backdrop (eLife 85654 Fig 1D): every call as a point,
    best single data type against all data, the exemplar genes named on the plot with leader lines."""
    labs, short = _labs(D)
    W, H = 7.5, 4.2
    fig = sfs.figure(W, H)
    t = H - 0.22
    ax = sfs.square_axes(fig, 0.72, t - 2.5, 2.5)
    C = D["calls"][D["calls"]["new_call"]]
    ax.scatter(C["best_single"], C["conf_all"], s=0.8, color="#D2D2D2", lw=0, rasterized=True,
               zorder=1)
    io = C[C["integration_only"]]
    ax.scatter(io["best_single"], io["conf_all"], s=1.1, color=PARA, lw=0, rasterized=True, zorder=2)
    ax.axvline(0.5, color=GREY, lw=sfs.LINE_PT, ls=(0, (2, 1.5)), zorder=3)
    ax.text(0.49, 0.805, "0.5", ha="right", va="bottom", fontsize=sfs.FONT_PT, color=GREY)
    g = exemplars(D)[0]
    named = [p for p in str(g["proposed_genes"]).split(";")[:1]]
    sub = C[C["gene_id"].isin(named) & (C["label"] == g["label"])]
    for _, r in sub.iterrows():
        ax.annotate(gene_label(D, r["gene_id"], with_id=False, n=14), (r["best_single"], r["conf_all"]),
                    textcoords="offset points", xytext=(5, 3), fontsize=sfs.FONT_PT, color="black",
                    arrowprops=dict(arrowstyle="-", lw=sfs.LINE_PT, color=GREY))
    ax.set_xlim(0, 1)
    ax.set_ylim(0.78, 1.01)
    HS.ticks(ax, 0.8, 1.0, 5)
    HS.ticks(ax, 0, 1, 5, axis="x")
    ax.set_xlabel("Best single data type", labelpad=2)
    ax.set_ylabel("All data combined", labelpad=2)
    key_in_axes(ax, [(f"integration-only (n = {len(io):,})", PARA),
                     (f"other new calls (n = {len(C) - len(io):,})", "#AFAFAF")], "center left")
    letter(fig, 0.02, H - 0.02, "A")
    hb = 1.10
    bx = 3.85
    axb, _ = p_classes(fig, bx, t - hb, hb, D, labs, short)
    key_in_axes(axb, [(c, NOV_COL[c]) for c in NOV_ORDER[::-1]], "upper left")
    letter(fig, bx - 0.56, H - 0.02, "B")
    p_callout(fig, 3.85, t - hb - 0.60, 1.70, D, g, title=group_title(D, g, 22), max_rows=7)
    letter(fig, 3.60, t - hb - 0.56, "C")
    genes = str(g["proposed_genes"]).split(";")[:6]
    p_confmat(fig, 5.80, t - hb - 0.74 - 8 * 0.16, D, g["label"], genes, cell=0.16, transpose=False)
    cbar(fig, 5.80 + len(genes) * 0.16 + 0.10, t - hb - 0.74 - 8 * 0.16, 0.07, 8 * 0.16)
    letter(fig, 5.55, t - hb - 0.56, "D")
    return fig, "radical: the whole call cloud as the backdrop, exemplars named on it with leaders"


FIG3 = [f3_v01, f3_v02, f3_v03, f3_v04, f3_v05, f3_v06, f3_v07, f3_v08, f3_v09, f3_v10]


# =============================================================================== FIGURE 4, ten ways
def metab_group(D):
    G = D["groups"]
    Gm = G[(G["scope"] == "all|confident") & G["label"].isin(F15.METAB_LABELS)].copy()
    Gm["cat"] = [IF.kegg_category(v) if "KEGG" in l else "metabolism"
                 for l, v in zip(Gm["label"], Gm["value"])]
    Gk = Gm[(Gm["cat"] == "metabolism") & Gm["label"].str.contains("KEGG")]
    gm = (IF.pick_groups(Gk, n=1, min_enrichment=2) if len(Gk) else
          IF.pick_groups(Gm[Gm["cat"] == "metabolism"], n=1)).iloc[0]
    return D["groups"].set_index("group").loc[gm["group"]]


def host_callout(fig, x, top, width, D, max_rows=12, title="Host-facing cluster"):
    """The rebuilt (union) host-facing label, as a NAMED callout table: its known members in bold,
    the genes ParaScape adds in regular or italic. This replaces the 120-node blob."""
    known_pos, calls = union_groups(D)
    cl = calls.groupby("cluster").size().idxmax()
    sub = calls[calls["cluster"] == cl]
    kn = [g for g in sub["gene_id"] if g in known_pos]
    new = list(sub.loc[sub["new"], "gene_id"])
    rows = [(gene_label(D, g, n=22), KNOWN_DARK, "bold") for g in kn[:3]]
    if len(kn) > 3:
        rows.append((f"+{len(kn) - 3} more known", GREY, "regular"))
    for g in new[:max_rows - len(rows)]:
        rows.append((gene_label(D, g, n=22), PARA, "italic" if is_uncharacterised(D, g) else "regular"))
    rows.append((f"cluster {cl}: n = {len(sub)}", GREY, "regular"))
    return callout(fig, x, top, width, rows, title=title), cl, sub


def f4_v01(D):
    """Version 1 -- the current figure, corrected: paired grey control bars, the two-bar AUPRC panel
    merged into the evidence panel, every network node named, E-G on the rebuilt label."""
    W, H = 7.5, 6.4
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.15
    axa, _ = p_setrecovery(fig, 0.72, t - hb, hb, D)
    key_in_axes(axa, [("shuffled", GREY), ("observed", PARA)], "upper center")
    letter(fig, 0.02, H - 0.02, "A")
    g = metab_group(D)
    bx = 5.05
    p_callout(fig, bx, t + 0.06, 1.55, D, g, title=group_title(D, g, 20), max_rows=7)
    letter(fig, bx - 0.22, t + 0.10, "B")
    genes = str(g["proposed_genes"]).split(";")[:7]
    t2 = t - hb - 0.98
    p_confmat(fig, 0.95, t2 - 8 * 0.165, D, g["label"], genes, cell=0.16, transpose=False)
    cbar(fig, 0.95 + len(genes) * 0.165 + 0.10, t2 - 8 * 0.165, 0.07, 8 * 0.165)
    letter(fig, 0.02, t2 + 0.20, "C")
    axd, _ = p_sptexel(fig, 3.25, t2 - 1.15, 1.15, D)
    key_in_axes(axd, [("random (ref.)", GREY), ("known", KNOWN_DARK), ("new", PROPOSED_LIGHT)],
                "upper right")
    letter(fig, 2.86, t2 + 0.30, "D")
    axf, _ = p_hostfdr(fig, 5.00, t2 - 1.15, 1.15, D)
    letter(fig, 4.52, t2 + 0.30, "E")
    host_callout(fig, 6.05, t2 - 1.62, 1.45, D, max_rows=8)
    letter(fig, 5.82, t2 - 1.58, "F")
    return fig, "corrected current layout: paired grey controls, AUPRC merged, host panel on the union label"


def f4_v02(D):
    """Version 2 -- SPLIT: metabolism only. Host-facing becomes its own figure, because the two
    questions are two questions and one figure should answer one."""
    W, H = 7.5, 4.3
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.25
    axa, _ = p_setrecovery(fig, 0.72, t - hb, hb, D)
    key_in_axes(axa, [("shuffled clusters", GREY), ("observed", PARA)], "upper right")
    letter(fig, 0.02, H - 0.02, "A")
    g = metab_group(D)
    t2 = t - hb - 0.80
    p_callout(fig, 0.30, t2, 1.90, D, g, title=group_title(D, g, 24), max_rows=10)
    letter(fig, 0.02, t2 + 0.04, "B")
    genes = str(g["proposed_genes"]).split(";")[:7]
    cell = 0.17
    axh, _ = p_confmat(fig, 3.55, t2 - 0.26 - len(genes) * cell, D, g["label"], genes, cell=cell,
                       transpose=True)
    cbar(fig, 3.55 + 8 * cell + 0.10, t2 - 0.26 - len(genes) * cell, 0.07, len(genes) * cell)
    letter(fig, 2.70, t2 + 0.04, "C")
    axb, Sm = p_setrecovery(fig, 6.45, t2 - 1.05, 1.05, D, box=True)
    letter(fig, 6.00, t2 + 0.20, "D")
    return fig, "split: metabolism alone, host-facing moved to its own figure"


def f4_v03(D):
    """Version 3 -- host-facing only: the precision-recall pair with each variant's own chance rate
    (the right chance level for average precision), then what each data type recovers, then the named
    cluster."""
    W, H = 7.5, 4.6
    fig = sfs.figure(W, H)
    t = H - 0.22
    p_hostnull(fig, 0.72, t - 2.3, 2.3, D)
    letter(fig, 0.02, H - 0.02, "A")
    axt, _ = p_typerecovery(fig, 3.60, t - 1.15, 1.15, D)
    letter(fig, 3.20, H - 0.02, "B")
    axd, _ = p_sptexel(fig, 5.55, t - 1.15, 1.15, D)
    key_in_axes(axd, [("random (ref.)", GREY), ("known", KNOWN_DARK), ("new", PROPOSED_LIGHT)],
                "upper right")
    letter(fig, 5.20, H - 0.02, "C")
    axf, _ = p_hostfdr(fig, 3.95, t - 2.95, 1.15, D)
    letter(fig, 3.50, t - 1.62, "D")
    host_callout(fig, 5.40, t - 1.72, 1.95, D, max_rows=10)
    letter(fig, 5.15, t - 1.68, "E")
    return fig, "host-facing alone, with the precision-recall pair as panel A"


def f4_v04(D):
    """Version 4 -- deliberately MINIMAL: four panels. Does metabolism cluster, one worked cluster,
    does host-facing survive its own control, what the host cluster contains."""
    W, H = 7.5, 3.2
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.15
    axa, Sm = p_setrecovery(fig, 0.72, t - hb, hb, D, box=True)
    key_in_axes(axa, [(f"n = {len(Sm)} sets", GREY)], "upper left")
    letter(fig, 0.02, H - 0.02, "A")
    g = metab_group(D)
    p_callout(fig, 1.70, t, 1.70, D, g, title=group_title(D, g, 22), max_rows=8)
    letter(fig, 1.46, t + 0.04, "B")
    p_hostnull(fig, 3.95, t - 1.95, 1.95, D)
    letter(fig, 3.60, H - 0.02, "C")
    host_callout(fig, 6.10, t, 1.35, D, max_rows=9)
    letter(fig, 5.88, t + 0.04, "D")
    return fig, "minimal: four panels, two for metabolism and two for host-facing"


def f4_v05(D):
    """Version 5 -- callout tables everywhere, no node-link layout at all, both halves kept."""
    W, H = 7.5, 5.6
    fig = sfs.figure(W, H)
    t = H - 0.22
    hb = 1.15
    axa, _ = p_setrecovery(fig, 0.72, t - hb, hb, D)
    key_in_axes(axa, [("shuffled clusters", GREY), ("observed", PARA)], "upper right")
    letter(fig, 0.02, H - 0.02, "A")
    g = metab_group(D)
    t2 = t - hb - 0.76
    p_callout(fig, 0.30, t2, 1.85, D, g, title=group_title(D, g, 24), max_rows=9)
    letter(fig, 0.02, t2 + 0.04, "B")
    genes = str(g["proposed_genes"]).split(";")[:7]
    cell = 0.16
    p_confmat(fig, 3.05, t2 - 0.26 - len(genes) * cell, D, g["label"], genes, cell=cell,
              transpose=True)
    cbar(fig, 3.05 + 8 * cell + 0.10, t2 - 0.26 - len(genes) * cell, 0.07, len(genes) * cell,
         title="")
    letter(fig, 2.35, t2 + 0.04, "C")
    host_callout(fig, 4.95, t2, 1.85, D, max_rows=6)
    letter(fig, 4.70, t2 + 0.04, "D")
    axt, _ = p_typerecovery(fig, 5.30, t2 - 2.60, 1.00, D)
    letter(fig, 4.64, t2 - 1.38, "E")
    return fig, "callout tables for both clusters, no networks anywhere"


def f4_v06(D):
    """Version 6 -- map-centred: the metabolic sets and the host-facing cluster shaded on the gene
    map and named there, with the controls beside it."""
    W, H = 7.5, 4.2
    fig = sfs.figure(W, H)
    t = H - 0.22
    g = metab_group(D)
    _k, calls = union_groups(D)
    hcl = int(calls.groupby("cluster").size().idxmax())
    p_map(fig, 0.55, t - 2.6, 2.6, D, [(int(g["cluster"]), PARA), (hcl, MAG)],
          names=None)
    key_in_axes(fig.axes[-1], [(group_title(D, g, 18), PARA), ("host-facing", MAG)], "lower left")
    letter(fig, 0.02, H - 0.02, "A")
    hb = 1.05
    axa, _ = p_setrecovery(fig, 4.15, t - hb, hb, D, box=True)
    letter(fig, 3.75, H - 0.02, "B")
    p_hostnull(fig, 5.05, t - 1.75, 1.75, D)
    letter(fig, 4.75, H - 0.02, "C")
    p_callout(fig, 3.55, t - 1.95, 1.60, D, g, title=group_title(D, g, 20), max_rows=7)
    letter(fig, 3.30, t - 1.91, "D")
    host_callout(fig, 5.45, t - 2.30, 1.80, D, max_rows=7)
    letter(fig, 5.20, t - 2.26, "E")
    return fig, "the gene map as the hero, both clusters shaded and named on it"


def f4_v07(D):
    """Version 7 -- recovery-first: what each data type alone recovers, for the host-facing label,
    as the hero, with the metabolic control beside it."""
    W, H = 7.5, 4.4
    fig = sfs.figure(W, H)
    t = H - 0.22
    axt, T = p_typerecovery(fig, 0.80, t - 1.45, 1.45, D)
    key_in_axes(axt, [("union label, n = 601", GREY)], "upper right")
    letter(fig, 0.02, H - 0.02, "A")
    p_hostnull(fig, 3.40, t - 1.90, 1.90, D)
    letter(fig, 3.10, H - 0.02, "B")
    axd, _ = p_sptexel(fig, 5.80, t - 1.45, 1.45, D, aupr_first=False)
    key_in_axes(axd, [("random (ref.)", GREY), ("known", KNOWN_DARK), ("new", PROPOSED_LIGHT)],
                "upper right")
    letter(fig, 5.45, H - 0.02, "C")
    t2 = t - 2.15
    axa, _ = p_setrecovery(fig, 0.80, t2 - 1.15, 1.15, D)
    key_in_axes(axa, [("shuffled", GREY), ("observed", PARA)], "upper center")
    letter(fig, 0.02, t2 + 0.20, "D")
    g = metab_group(D)
    p_callout(fig, 5.60, t2, 1.80, D, g, title=group_title(D, g, 22), max_rows=8)
    letter(fig, 5.35, t2 + 0.04, "E")
    return fig, "recovery first: per-data-type AUPRC for the rebuilt label as the hero panel"


def f4_v08(D):
    """Version 8 -- rank-position strips (EMBO J MIC idiom): where each metabolic set's members and
    the host-facing members fall in the global ranking, instead of a summary bar."""
    W, H = 7.5, 5.1
    fig = sfs.figure(W, H)
    t = H - 0.22
    S = D["sets"].copy()
    S["kind"] = S["set"].str.split("|").str[0]
    S["value"] = S["set"].str.split("|", n=1).str[1]
    S["cat"] = [IF.kegg_category(v) if k == "pathway" else "metabolism"
                for k, v in zip(S["kind"], S["value"])]
    Sm = S[S["cat"] == "metabolism"].sort_values("observed", ascending=False)
    names = [SET_SHORT.get(F15.set_name(v), F15.set_name(v)) for v in Sm["set"]]
    ax = fig.add_axes(sfs._rect(fig, 1.15, t - len(Sm) * 0.16, 3.0, len(Sm) * 0.16))
    ax._fs_n, ax._fs_kind = None, "other"
    fig._fs_axes.append(ax)
    for i, (_, r) in enumerate(Sm.iterrows()):
        ax.plot([r["random_lo"], r["random_hi"]], [i, i], color=GREY, lw=2.4, alpha=0.5,
                solid_capstyle="butt", zorder=1)
        ax.plot([r["random_mean"]], [i], marker="|", color=GREY, ms=5, mew=sfs.LINE_PT, zorder=2)
        ax.plot([r["observed"]], [i], marker="o", color=PARA, ms=3.2, mew=0, zorder=3)
        ax.text(1.01, i, f"{int(r['members'])}", ha="left", va="center", fontsize=sfs.FONT_PT,
                color=GREY)
    ax.set_yticks(range(len(Sm)))
    ax.set_yticklabels(names)
    ax.set_ylim(len(Sm) - 0.5, -0.5)
    ax.set_xlim(0, 1)
    HS.ticks(ax, 0, 1, 5, axis="x")
    ax.set_xlabel("Members in best cluster (fraction)", labelpad=2)
    ax.tick_params(length=2, width=sfs.LINE_PT)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    key_in_axes(ax, [("observed", PARA), ("shuffled, 95 % range", GREY)], "lower right")
    letter(fig, 0.02, H - 0.02, "A")
    p_hostnull(fig, 5.00, t - 1.95, 1.95, D)
    letter(fig, 4.70, H - 0.02, "B")
    host_callout(fig, 5.00, t - 2.42, 1.90, D, max_rows=8)
    letter(fig, 4.75, t - 2.38, "C")
    g = metab_group(D)
    p_callout(fig, 1.55, t - len(Sm) * 0.16 - 0.88, 1.90, D, g, title=group_title(D, g, 22),
              max_rows=4)
    letter(fig, 1.30, t - len(Sm) * 0.16 - 0.84, "D")
    return fig, "rank-position strips: each set's observed share against its own shuffled range"


def f4_v09(D):
    """Version 9 (radical) -- one evidence ledger for both halves: every claim as a named row with
    its own inline confidence strip, metabolism above, host-facing below."""
    W, H = 7.5, 5.6
    fig = sfs.figure(W, H)
    t = H - 0.22
    g = metab_group(D)
    cell = 0.16
    mg = str(g["proposed_genes"]).split(";")[:7]
    axm, _ = p_confmat(fig, 2.10, t - len(mg) * cell, D, g["label"], mg, cell=cell, transpose=True)
    axm.set_title("metabolism", fontsize=sfs.FONT_PT, pad=1, loc="left")
    cbar(fig, 2.10 + 8 * cell + 0.10, t - len(mg) * cell, 0.07, len(mg) * cell, title="")
    letter(fig, 0.02, H - 0.02, "A")
    t2 = t - len(mg) * cell - 0.95
    _k, calls = union_groups(D)
    cl = calls.groupby("cluster").size().idxmax()
    sub = calls[calls["cluster"] == cl].sort_values("certainty", ascending=False).head(12)
    hg = list(sub["gene_id"])
    axh = fig.add_axes(sfs._rect(fig, 2.10, t2 - len(hg) * cell, 2 * cell, len(hg) * cell))
    axh._fs_n, axh._fs_kind, axh._fs_cells = None, "heatmap", (2, len(hg))
    fig._fs_axes.append(axh)
    A = sub[["confidence", "certainty"]].to_numpy(float)
    axh.imshow(A, cmap=CMAP, norm=Normalize(0, 1), aspect="auto",
               extent=(-0.5, 1.5, len(hg) - 0.5, -0.5), interpolation="nearest")
    axh.set_yticks(range(len(hg)))
    axh.set_yticklabels([gene_label(D, x, with_id=False, n=22) for x in hg])
    axh.set_xticks([0, 1])
    axh.set_xticklabels(["conf.", "certainty"], rotation=45, ha="right", rotation_mode="anchor")
    axh.tick_params(length=0)
    for s in axh.spines.values():
        s.set_visible(False)
    axh.set_title("host-facing", fontsize=sfs.FONT_PT, pad=1, loc="left")
    cbar(fig, 2.10 + 2 * cell + 0.22, t2 - len(hg) * cell, 0.07, len(hg) * cell, title="")
    letter(fig, 0.02, t2 + 0.20, "B")
    axa, _ = p_setrecovery(fig, 4.60, t - 1.10, 1.10, D, box=True)
    letter(fig, 4.22, H - 0.02, "C")
    p_hostnull(fig, 5.50, t - 1.80, 1.80, D)
    letter(fig, 5.20, H - 0.02, "D")
    axt, _ = p_typerecovery(fig, 4.70, t2 - 1.10, 1.10, D)
    letter(fig, 4.32, t2 + 0.20, "E")
    return fig, "radical: one evidence ledger of named claims for both halves"


def f4_v10(D):
    """Version 10 (radical) -- how far the data get on the hard question, said three ways, with
    metabolism reduced to one control. All the data together separates exported proteins from merely
    secretory ones (AUC 0.751), modestly, and no single data type does."""
    W, H = 7.5, 4.5
    fig = sfs.figure(W, H)
    t = H - 0.22
    p_hostnull(fig, 0.75, t - 2.25, 2.25, D)
    letter(fig, 0.02, H - 0.02, "A")
    HF = D["hf_num"].query("section == 'prediction'").pivot(index="variant", columns="name",
                                                            values="value").astype(float)
    variants = ["papers", "evidence", "union", "secretory"]
    ax, auc = p_secretory_auc(fig, 3.86, t - 1.20, 1.20, D)
    letter(fig, 3.24, H - 0.02, "B")
    cx = 3.86 + 8 * sfs.SLOT_IN + 0.78
    ax2 = sfs.cond_axes(fig, cx, t - 1.20, len(variants), 1.20)
    for i, v in enumerate(variants):
        n = HF.loc[v, "calls"]
        k = HF.loc[v, "calls_certainty_ge_0.8"]
        ax2.bar(i, n, sfs.BAR_FRAC, color="#D7D7D7", lw=0)
        ax2.bar(i, k, sfs.BAR_FRAC, color=MAG if v == "secretory" else PARA, lw=0)
        if i >= 3:
            ax2.text(i, n + 20, f"{int(k)}", ha="center", va="bottom", fontsize=sfs.FONT_PT,
                     color=GREY)
    tilt(ax2, ["papers", "evid.", "union", "secret."])
    ax2.tick_params(axis="x", pad=4.0)
    ax2.set_ylim(0, 900)
    HS.ticks(ax2, 0, 900, 4)
    ax2.set_ylabel("Calls (n)", labelpad=2)
    key_in_axes(ax2, [("cert. >= 0.8", PARA), ("all calls", "#B4B4B4")], "upper left")
    letter(fig, cx - 0.56, H - 0.02, "C")
    t2 = t - 2.45
    axa, Sm = p_setrecovery(fig, 3.70, t2 - 1.25, 1.05, D, box=True)
    key_in_axes(axa, [(f"metabolism, n = {len(Sm)}", GREY)], "upper left")
    letter(fig, 3.35, t2 + 0.00, "D")
    host_callout(fig, 5.10, t2 + 0.14, 2.10, D, max_rows=6)
    letter(fig, 4.85, t2 + 0.18, "E")
    return fig, "radical: how far the data get on the hard question; metabolism as one control"


FIG4 = [f4_v01, f4_v02, f4_v03, f4_v04, f4_v05, f4_v06, f4_v07, f4_v08, f4_v09, f4_v10]


# ---------------------------------------------------------------------------------- contact sheet
def contact_sheet(paths, captions, out, cols=5, thumb_w=760):
    from PIL import Image, ImageDraw
    ims = []
    for p in paths:
        im = Image.open(p).convert("RGB")
        h = int(im.height * thumb_w / im.width)
        ims.append(im.resize((thumb_w, h), Image.LANCZOS))
    rows = int(np.ceil(len(ims) / cols))
    cw = thumb_w + 20
    rhs = [max(ims[r * cols + c].height for c in range(cols) if r * cols + c < len(ims)) + 46
           for r in range(rows)]
    sheet = Image.new("RGB", (cw * cols, sum(rhs)), "white")
    d = ImageDraw.Draw(sheet)
    y = 0
    for r in range(rows):
        for c in range(cols):
            i = r * cols + c
            if i >= len(ims):
                break
            x = c * cw + 10
            d.text((x, y + 6), f"v{i + 1:02d}  {captions[i][:84]}", fill="black")
            sheet.paste(ims[i], (x, y + 26))
        y += rhs[r]
    sheet.save(out)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--only", default="both", choices=["both", "fig3", "fig4"])
    ap.add_argument("--versions", default="")
    args = ap.parse_args(argv)
    style()
    D = load()
    want = [int(v) for v in args.versions.split(",") if v.strip()] if args.versions else None
    report = {}
    for name, builders in (("fig3", FIG3), ("fig4", FIG4)):
        if args.only != "both" and args.only != name:
            continue
        d = os.path.join(args.out, name)
        os.makedirs(d, exist_ok=True)
        paths, caps = [], []
        for i, fn in enumerate(builders, start=1):
            p = os.path.join(d, f"{name}_v{i:02d}.png")
            if want and i not in want:
                if os.path.exists(p):
                    paths.append(p)
                    caps.append(report.get(f"{name}_v{i:02d}", ""))
                continue
            fig, cap = fn(D)
            probs = sfs.check_figure(fig)
            print(f"{name} v{i:02d}: {'clean' if not probs else probs}", flush=True)
            # crop the empty canvas margins: his figures have no interior or exterior voids, and
            # the panels are already sized in inches, so trimming only removes white space
            fig.savefig(p, dpi=300, bbox_inches="tight", pad_inches=0.02)
            fig.savefig(p.replace(".png", ".pdf"), bbox_inches="tight", pad_inches=0.02)
            plt.close(fig)
            paths.append(p)
            caps.append(cap)
            report[f"{name}_v{i:02d}"] = cap
        if len(paths) == len(builders):
            contact_sheet(paths, caps, os.path.join(args.out, f"{name}_contact.png"))
    json.dump(report, open(os.path.join(args.out, "captions.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
