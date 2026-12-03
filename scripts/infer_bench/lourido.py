"""The Lourido-lab drawing conventions, as forms we can compose.

Built from `/media/carruthers/mnt2/parascape/lourido_figure_conventions.md`, which was read from
the figure pixels of eLife 85654 Fig 1, eLife 93877 Figs 1 and 4, eLife 80336 Fig 2, and from the
publishers' own captions for the rest. Section numbers below refer to that document.

What this module exists to stop us doing again: replacing one of his forms with a technically
compliant substitute. Each function here is one of his, with the construction details that make it
read the way his do.
"""
from __future__ import annotations

import os
import sys

import numpy as np

SKILL = "/home/carruthers/.claude/skills/spacr-graphs"
if SKILL not in sys.path:
    sys.path.insert(0, SKILL)
import spacr_figstyle as sfs  # noqa: E402
import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import fig_house_v18 as HS  # noqa: E402

#: UpSet matrix (section 1): black dots joined by a black line for the sets in the intersection,
#: LIGHT GREY dots for the sets not in it, alternating pale row bands behind them.
DOT_ON, DOT_OFF, BAND = "#000000", "#C8C8C8", "#F2F2F2"
#: One hue, dark and light, for established against newly proposed (section 5, hyperLOPIT Fig 3B).
#: Never two unrelated colours.
KNOWN_DARK, PROPOSED_LIGHT = "#15457E", "#9DC3E6"
#: Sequential ramps. No viridis appears anywhere in the corpus (X5).
BLUES = plt.get_cmap("Blues")
GREENS = plt.get_cmap("Greens")


def blues(lo=0.0, hi=1.0):
    """White->blue, the ramp his heatmaps use for a one-sided quantity."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("white_blue", ["#FFFFFF", "#9DC3E6", "#2F6FB0", "#0B2E5C"])


# ------------------------------------------------------------------------------ section 1: UpSet
def upset(ax_bar, ax_mat, values, columns, rows, colours, *, counts=None, row_counts=None,
          bar_label_fmt="%.2f", xlabel=None, ylim=None, points=None, rng=None):
    """An UpSet plot built the way eLife 85654 Fig 1E is built.

    `ax_bar` carries the bars, `ax_mat` the membership matrix underneath it, sharing the column
    pitch. His construction, and the parts we had wrong: the matrix is BLACK dots joined by a line
    with LIGHT GREY dots for absence (we had filled blue squares); the value is printed ABOVE every
    bar (we printed none); the intersection size is printed at the RIGHT END of each matrix row (we
    had none); there are NO set-size side bars (we had none either, which was right); and the
    matrix gets its own x axis title.

    `points`: optional per-column arrays drawn over the bars, at the house 75 % jitter.
    """
    n = len(columns)
    for j, v in enumerate(values):
        ax_bar.bar(j, v, sfs.BAR_FRAC, color=colours[j], alpha=sfs.ALPHA, lw=0, zorder=1)
    if points is not None:
        rng = np.random.default_rng(0) if rng is None else rng
        half = sfs.BAR_FRAC * HS.JITTER_FRAC / 2.0
        for j, p in enumerate(points):
            p = np.asarray(p, float)
            p = p[np.isfinite(p)]
            if len(p):
                ax_bar.scatter(j + rng.uniform(-half, half, len(p)), p, s=2.5, color=colours[j],
                               alpha=sfs.ALPHA, lw=0, zorder=3)
    ax_bar.set_xlim(-0.5, n - 0.5)
    if ylim:
        ax_bar.set_ylim(*ylim)
    top = ax_bar.get_ylim()[1]
    if counts:
        # Only when the caller explicitly asks. Einar, 2026-12-03 (round 11): never a number on
        # top of a bar -- a p value is fine, a count or the bar height is not. That overrides the
        # survey, which records him printing counts above bars in eLife 85654 Fig 1E.
        for j, v in enumerate(values):
            ax_bar.text(j, min(v, top) + 0.015 * top, str(counts[j]), ha="center", va="bottom",
                        fontsize=sfs.FONT_PT, rotation=90)
    ax_bar.set_xticks([])
    # the membership matrix
    for i in range(0, len(rows), 2):
        ax_mat.axhspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    for j, c in enumerate(columns):
        on = [i for i, r in enumerate(rows) if r in c]
        ax_mat.scatter([j] * len(rows), range(len(rows)), s=11, color=DOT_OFF, lw=0, zorder=1)
        if on:
            ax_mat.scatter([j] * len(on), on, s=11, color=DOT_ON, lw=0, zorder=3)
            ax_mat.plot([j, j], [min(on), max(on)], color=DOT_ON, lw=sfs.LINE_PT, zorder=2,
                        solid_capstyle="butt")
    if row_counts is not None:
        for i, rc in enumerate(row_counts):
            ax_mat.text(n - 0.35, i, str(rc), ha="left", va="center", fontsize=sfs.FONT_PT)
    ax_mat.set_xlim(-0.5, n - 0.5)
    ax_mat.set_ylim(len(rows) - 0.5, -0.5)
    ax_mat.set_xticks([])
    ax_mat.set_yticks(range(len(rows)))
    for sp in ("top", "right", "bottom", "left"):
        ax_mat.spines[sp].set_visible(False)
    ax_mat.tick_params(length=0)
    if xlabel:
        ax_mat.set_xlabel(xlabel, labelpad=2)
    return ax_bar, ax_mat


# ----------------------------------------------- sections 3 and 4: filled square-cell heatmaps
def heatmap(fig, left, bottom, M, rows, cols, *, cell=0.155, cmap=None, norm=None, cbar="right",
            cbar_gap=0.10,
            cbar_title="", ticks=None, ticklabels=None, xlabel=None, ylabel=None, rotate_x=90,
            undefined=None, row_right=False):
    """A filled square-cell heatmap with its colour bar aligned to the matrix.

    Section 3: his confusion-matrix equivalent is a filled heatmap, not a circle-area matrix.
    Section 4: square cells, no axis frame, colour bar either vertical immediately right of the
    matrix at the same height, or horizontal centred under it.
    """
    cmap = blues() if cmap is None else cmap
    nr, nc = M.shape
    from matplotlib.colors import Normalize
    norm = Normalize(np.nanmin(M), np.nanmax(M)) if norm is None else norm
    ax = sfs.heatmap_axes(fig, left, bottom, nc, nr, cell_in=cell)
    ax.imshow(np.ma.masked_invalid(np.asarray(M, float)), cmap=cmap, norm=norm, aspect="auto",
              extent=(-0.5, nc - 0.5, nr - 0.5, -0.5), interpolation="nearest")
    if undefined:
        for i, j in undefined:
            ax.text(j, i, "×", ha="center", va="center", fontsize=sfs.FONT_PT)
    ax.set_yticks(range(nr))
    ax.set_yticklabels(rows)
    if row_right:
        ax.yaxis.tick_right()
    ax.set_xticks(range(nc))
    ax.set_xticklabels(cols, rotation=rotate_x,
                       ha="right" if rotate_x == 45 else "center",
                       rotation_mode="anchor" if rotate_x == 45 else None)
    for sp in ("top", "right", "bottom", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=0)
    if xlabel:
        ax.set_xlabel(xlabel, labelpad=2)
    if ylabel:
        ax.set_ylabel(ylabel, labelpad=2)
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    if cbar == "right":
        cax = fig.add_axes(sfs._rect(fig, left + nc * cell + cbar_gap, bottom, 0.07, nr * cell))
        cb = fig.colorbar(sm, cax=cax)
        cb.ax.yaxis.set_label_position("left")
    elif cbar == "below":
        cax = fig.add_axes(sfs._rect(fig, left, bottom - 0.42, nc * cell, 0.08))
        cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    else:
        return ax, None
    if ticks is not None:
        cb.set_ticks(ticks)
        cb.set_ticklabels(ticklabels if ticklabels is not None else ["%g" % t for t in ticks])
    cb.outline.set_linewidth(sfs.LINE_PT)
    cb.ax.tick_params(length=2, width=sfs.LINE_PT)
    cb.set_label(cbar_title, labelpad=2)
    return ax, cb


def group_brackets(ax, groups, *, x=-0.012, pad=0.3, colour="#000000"):
    x0 = x
    """Rows grouped by a thin vertical line on the left with the group name beside it.

    eLife 93877 Fig 4H (section 4). This is his device, and it replaces colouring every row label
    by its group, which is ours and which the survey says to drop.
    `groups`: [(name, first_row_index, last_row_index), ...].
    """
    tr = ax.get_yaxis_transform()
    for k, (name, i0, i1) in enumerate(groups):
        x = x0
        ax.plot([x, x], [i0 - 0.5 + 0.08, i1 + 0.5 - 0.08], transform=tr, color=colour,
                lw=sfs.LINE_PT, clip_on=False, solid_capstyle="butt")
        # the group name is written HORIZONTALLY beside its line. Rotated names span many rows
        # and collide as soon as two one-row groups sit next to each other.
        ax.text(x - 0.012, (i0 + i1) / 2.0, name, transform=tr, ha="right", va="center",
                fontsize=sfs.FONT_PT, color=colour)
    return ax


# ------------------------------------------------------------- section 9: enrichment dot plot
def dotplot(fig, left, bottom, size, colour, rows, cols, *, cell=0.155, cmap=None, norm=None,
            size_ticks=None, size_title="", colour_title="", key_left=None, xlabel=None,
            max_frac=0.80, min_frac=0.14):
    """His enrichment dot plot: circle AREA = enrichment, circle COLOUR = significance.

    Section 9. The details that make it his and not ours: the circles are SMALL and OUTLINED, the
    ramp is sequential green or blue (never viridis), faint grey gridlines sit behind them, and the
    SIZE KEY IS DRAWN AS OPEN CIRCLES, stacked under the colour bar outside the axes.
    """
    cmap = GREENS if cmap is None else cmap
    S = np.asarray(size, float)
    C = np.asarray(colour, float)
    nr, nc = S.shape
    from matplotlib.colors import Normalize
    norm = Normalize(np.nanmin(C), np.nanmax(C)) if norm is None else norm
    ax = sfs.heatmap_axes(fig, left, bottom, nc, nr, cell_in=cell)
    for i in range(nr):
        ax.plot([-0.5, nc - 0.5], [i, i], color="#EDEDED", lw=sfs.LINE_PT, zorder=0)
    smax = np.nanmax(S) if np.isfinite(S).any() else 1.0
    cell_pt = cell * 72.0
    d = cell_pt * (min_frac + (max_frac - min_frac) * np.sqrt(np.clip(S, 0, None) / max(smax, 1e-9)))
    area = np.pi * (d / 2.0) ** 2
    r, c = np.nonzero(np.isfinite(S) & np.isfinite(C))
    ax.scatter(c, r, s=area[r, c], c=C[r, c], cmap=cmap, norm=norm, lw=0.3, edgecolors="#555555",
               zorder=3)
    ax.set_xlim(-0.5, nc - 0.5)
    ax.set_ylim(nr - 0.5, -0.5)
    ax.set_yticks(range(nr))
    ax.set_yticklabels(rows)
    ax.set_xticks(range(nc))
    ax.set_xticklabels(cols, rotation=45, ha="right", rotation_mode="anchor")
    for sp in ("top", "right", "bottom", "left"):
        ax.spines[sp].set_visible(True)
        ax.spines[sp].set_linewidth(sfs.LINE_PT)
    ax.tick_params(length=0)
    if xlabel:
        ax.set_xlabel(xlabel, labelpad=2)
    # both keys outside the axes, stacked: colour bar above, OPEN-circle size key below
    kl = left + nc * cell + 0.12 if key_left is None else key_left
    cax = fig.add_axes(sfs._rect(fig, kl, bottom + nr * cell - 0.52, 0.72, 0.075))
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                      orientation="horizontal")
    cb.outline.set_linewidth(sfs.LINE_PT)
    cb.ax.tick_params(length=2, width=sfs.LINE_PT)
    cb.set_label(colour_title, labelpad=2)
    cb.ax.xaxis.set_label_position("top")
    if size_ticks is None:
        size_ticks = [t for t in (1, 2, 4, 8) if t <= smax] or [round(smax, 1)]
    axk = sfs.free_axes(fig, kl, bottom + nr * cell - 1.30, 0.72, 0.62, kind="other")
    axk.set_axis_off()
    axk.set_xlim(-0.6, len(size_ticks) - 0.4)
    axk.set_ylim(-1.1, 1.3)
    axk.text(-0.5, 1.15, size_title, ha="left", va="top", fontsize=sfs.FONT_PT)
    for i, t in enumerate(size_ticks):
        dd = cell_pt * (min_frac + (max_frac - min_frac) * np.sqrt(t / max(smax, 1e-9)))
        axk.scatter([i], [0.15], s=np.pi * (dd / 2) ** 2, facecolors="none", edgecolors="#555555",
                    lw=0.4)
        axk.text(i, -0.65, "%g" % t, ha="center", va="center", fontsize=sfs.FONT_PT)
    return ax


# ------------------------------------------- sections 5 and 6: named gene callout tables
def callout(ax, entries, *, title=None, colour="#000000", line_h=1.0):
    """A callout table of NAMED genes beside a map or a cluster (Brieflow Fig 5A, section 5).

    `entries`: [(text, status), ...] where status is "known" (bold), "role" (regular, coloured) or
    "unknown" (italic). The typographic code is his, verbatim: bold for established members,
    regular coloured for characterised genes with a possible novel role, italic for uncharacterised.
    This is the fix for "our figures never name a gene" (X2).
    """
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    n = len(entries) + (1 if title else 0)
    ax.set_ylim(n * line_h, 0)
    y = 0.5
    if title:
        ax.text(0, y, title, ha="left", va="center", fontsize=sfs.FONT_PT, color=colour,
                fontweight="semibold")
        y += line_h
    for text, status in entries:
        kw = dict(fontweight="bold") if status == "known" else (
            dict(style="italic") if status == "unknown" else {})
        ax.text(0, y, text, ha="left", va="center", fontsize=sfs.FONT_PT, color=colour, **kw)
        y += line_h
    return ax


def known_proposed_bars(ax, names, known, proposed, *, hue_known=KNOWN_DARK,
                        hue_proposed=PROPOSED_LIGHT, totals=False):
    """Stacked counts per class, ESTABLISHED DARK and NEWLY PROPOSED LIGHT, one hue.

    hyperLOPIT Fig 3B verbatim (section 5): "Marker proteins ... are indicated in a dark color,
    newly assigned protein predictions ... in a light color." One hue, two values, never two
    unrelated colours. `totals` prints the total above each bar, which is his token idiom.
    """
    known = np.asarray(known, float)
    proposed = np.asarray(proposed, float)
    x = np.arange(len(names))
    ax.bar(x, known, sfs.BAR_FRAC, color=hue_known, alpha=sfs.ALPHA, lw=0)
    ax.bar(x, proposed, sfs.BAR_FRAC, bottom=known, color=hue_proposed, alpha=sfs.ALPHA, lw=0)
    ax.set_xlim(-0.5, len(names) - 0.5)
    if totals:
        # kept only for callers that opt in; the house rule is no number on top of a bar (round 11)
        top = ax.get_ylim()[1]
        for i, t in enumerate(known + proposed):
            ax.text(i, t + 0.015 * top, "%d" % t, ha="center", va="bottom", fontsize=sfs.FONT_PT,
                    rotation=90)
    return ax


def rank_plot(ax, values, names, *, highlight=None, colour="#0A77B8", background="#C8C8C8",
              reference=None, reference_name=None, ylabel=None, xlabel="Rank"):
    """His rank plot (section 11, eLife 80336 Fig 2E): every item as a small point in rank order,
    the interesting ones recoloured in place and NAMED on the plotting area, thresholds drawn as
    horizontal lines and labelled in grey at the right end of the line."""
    v = np.asarray(values, float)
    order = np.argsort(-v)
    ax.scatter(np.arange(len(v)), v[order], s=4, color=background, lw=0, zorder=2)
    hi = set(highlight or [])
    for k, idx in enumerate(order):
        if names[idx] in hi:
            ax.scatter([k], [v[idx]], s=8, color=colour, lw=0, zorder=3)
            ax.text(k + len(v) * 0.04, v[idx] + (0.05 if k % 2 else -0.05), names[idx],
                    ha="left", va="center", fontsize=sfs.FONT_PT, color=colour)
    if reference is not None:
        ax.axhline(reference, color="#8C8C8C", lw=sfs.LINE_PT, ls=(0, (1.5, 1.5)))
        if reference_name:
            ax.text(len(v) * 0.99, reference, reference_name, ha="right", va="bottom",
                    fontsize=sfs.FONT_PT, color="#8C8C8C")
    ax.set_xlim(-len(v) * 0.02, len(v) * 1.02)
    if ylabel:
        ax.set_ylabel(ylabel)
    ax.set_xlabel(xlabel)
    return ax


def corner_key(ax, entries, loc="upper right", marker="o", **kw):
    """A frameless key with coloured dots, inside the axes, in an empty corner (section 12,
    preference 2). Never a legend strip under the figure."""
    handles = [Line2D([], [], ls="", marker=marker, ms=3.5, color=c, alpha=sfs.ALPHA, label=t)
               for t, c in entries]
    kw.setdefault("labelspacing", 0.2)
    kw.setdefault("borderaxespad", 0.2)
    return ax.legend(handles=handles, loc=loc, frameon=False, handletextpad=0.3, **kw)
