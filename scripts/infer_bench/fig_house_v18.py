"""House-style helpers for the round-7 rules (maintainer, 2026-12-03).

One module so figures 1 and 2 (and whatever follows) obey the rules by construction rather than
by remembering them:

* panel letters are Open Sans SemiBold capitals;
* every line is 0.5 pt (that lives in `spacr_figstyle.LINE_PT`);
* a numerical axis carries at least four tick numbers;
* an x label longer than six characters is abbreviated, and a string x label is tilted 45 degrees;
* a legend is COLOURED LABEL TEXT, not a key box;
* an UpSet combination matrix is drawn as a heatmap, not as a dot grid.
"""
from __future__ import annotations

import os
import sys

import numpy as np

SKILL = "/home/carruthers/.claude/skills/spacr-graphs"
if SKILL not in sys.path:
    sys.path.insert(0, SKILL)
import spacr_figstyle as sfs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

#: used / not used in a combination matrix. Two steps of one hue, both from the same scale, so the
#: matrix reads as a heatmap rather than as a second palette.
USED, UNUSED = "#2F6FB0", "#E8EDF2"
#: UpSet dots: used, and the pale dot that marks a row the column does not use.
UPSET_ON, UPSET_OFF = "#222222", "#DDDDDD"

#: Where a bar carries jittered replicate points, the cloud of dots is THREE QUARTERS as wide as
#: the bar it sits on (maintainer, 2026-12-03, round 9). One number, one implementation, so every
#: figure inherits it: pass it nowhere, call `bar_points`.
JITTER_FRAC = 0.75


def letter(fig, x_in, y_in, s):
    """Panel letter: Open Sans SemiBold capital, 10 pt, outside the plotting area."""
    W, H = fig.get_size_inches()
    fig.text(x_in / W, y_in / H, s.upper(), fontsize=sfs.LETTER_PT, fontweight=sfs.LETTER_WEIGHT,
             va="top", ha="left")


def ticks(ax, lo, hi, n=None, axis="y", fmt="%g"):
    """At least four evenly spaced tick numbers on a numerical axis (round-7 rule)."""
    n = max(sfs.MIN_TICKS, n or sfs.MIN_TICKS)
    v = np.linspace(lo, hi, n)
    f = ax.set_yticks if axis == "y" else ax.set_xticks
    g = ax.set_yticklabels if axis == "y" else ax.set_xticklabels
    f(v)
    g([fmt % t for t in v])
    return v


def abbreviate(s, n=None):
    """Shorten a category label to the round-7 limit without turning it into a riddle."""
    n = n or sfs.MAX_XLABEL_CHARS
    s = str(s)
    if len(s) <= n:
        return s
    for long, short in (("interaction module", "module"), ("copied by orthology", "ortho."),
                        ("measured in Toxoplasma", "meas."), ("enzymatic function", "enzyme"),
                        ("hyperLOPIT niche", "LOPIT"), ("complex", "cplx"), ("pathway", "path"),
                        ("module", "mod."), ("ribosome profiling", "ribo-seq"),
                        ("MS abundance", "MS"), ("CRISPR fitness screens", "CRISPR"),
                        ("conservation", "conserv."), ("sequence / structure", "seq/struct"),
                        ("crosslinks", "XL"), ("chromatin", "chrom.")):
        s = s.replace(long, short)
    return s


def tilt(ax, labels, abbrev=True):
    """String x labels: tilted 45 degrees, abbreviated past six characters (round-7 rule)."""
    lab = [abbreviate(s) if abbrev else str(s) for s in labels]
    ax.set_xticks(range(len(lab)))
    ax.set_xticklabels(lab, rotation=45, ha="right", rotation_mode="anchor")
    return lab


def text_legend(ax, entries, loc="upper right", **kw):
    """A legend that is COLOURED LABEL TEXT, with no key box and no handles (round-7 rule).

    `entries`: [(text, colour), ...]. It costs one text width per entry instead of a handle, a
    gap, a text width and a frame.
    """
    handles = [Line2D([], [], ls="", marker="", label=t) for t, _c in entries]
    lg = ax.legend(handles=handles, labels=[t for t, _c in entries], loc=loc, frameon=False,
                   handlelength=0, handletextpad=0, borderaxespad=0.1,
                   labelcolor=[c for _t, c in entries], **kw)
    return lg


def legend_line(fig, x_in, y_in, entries, title="", gap_pt=3.0):
    """A legend written as COLOURED LABEL TEXT on one FIGURE-level line, with an optional leading
    title in black (round-7 rule, figure-level form).

    `text_legend` above puts the same idea inside one axes. This one is for a banner line that
    belongs to a whole ROW of panels rather than to any one of them, which is what figures 3 and 4
    need under their first row. `entries`: [(colour, text), ...]. Position is in inches.
    """
    from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea
    W, H = fig.get_size_inches()
    kids = ([TextArea(title, textprops=dict(fontsize=sfs.FONT_PT, color="black"))] if title else [])
    kids += [TextArea(t, textprops=dict(fontsize=sfs.FONT_PT, color=c)) for c, t in entries]
    box = AnchoredOffsetbox(loc="lower left", child=HPacker(children=kids, pad=0, sep=gap_pt, align="center"),
                            pad=0.0, borderpad=0.0, frameon=False,
                            bbox_to_anchor=(x_in / W, y_in / H), bbox_transform=fig.transFigure)
    fig.add_artist(box)
    return box


def upset_matrix(ax, columns, rows, on=UPSET_ON, off=UPSET_OFF, band="#F3F3F3"):
    """The UpSet intersection matrix in its ESTABLISHED form: a dot per (row, column), filled
    where the column uses the row, with a line joining the filled dots of a column.

    Reinstated 2026-12-03 (round 8). The heatmap substitute below was technically compliant and
    harder to read; the field converged on the dot grid for a reason, so this is what figure 1
    uses. Columns keep the pitch of the chart above them so the two line up.
    """
    n = len(columns)
    for i in range(0, len(rows), 2):
        ax.axhspan(i - 0.5, i + 0.5, color=band, lw=0, zorder=0)
    for j, c in enumerate(columns):
        used_rows = [i for i, r in enumerate(rows) if r in c]
        ax.scatter([j] * len(rows), range(len(rows)), s=14, color=off, lw=0, zorder=1)
        if used_rows:
            ax.scatter([j] * len(used_rows), used_rows, s=14, color=on, lw=0, zorder=3)
            ax.plot([j, j], [min(used_rows), max(used_rows)], color=on, lw=sfs.LINE_PT, zorder=2,
                    solid_capstyle="butt")
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xticks([])
    ax.set_yticks(range(len(rows)))
    for sp in ("top", "right", "bottom", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=0)
    return ax


def combination_heatmap(ax, columns, rows, used=USED, unused=UNUSED):
    """SUPERSEDED 2026-12-03 (round 8) by `upset_matrix`; kept only so the v18 figures still draw.

    The UpSet combination matrix as a heatmap rather than a dot grid.

    `columns`: one iterable of row names per column. Columns keep the pitch of the chart above
    them, so the two line up; the cells are therefore not square and that is deliberate -- this is
    a presence matrix, not a quantity.
    """
    M = np.array([[1.0 if r in c else 0.0 for c in columns] for r in rows])
    from matplotlib.colors import ListedColormap
    ax.imshow(M, cmap=ListedColormap([unused, used]), vmin=0, vmax=1, aspect="auto",
              extent=(-0.5, len(columns) - 0.5, len(rows) - 0.5, -0.5), interpolation="nearest")
    # thin white separators, or the filled cells of neighbouring columns merge into one block and
    # the reader can no longer see which column is which
    for j in range(len(columns) + 1):
        ax.plot([j - 0.5, j - 0.5], [-0.5, len(rows) - 0.5], color="white", lw=sfs.LINE_PT, zorder=3,
                solid_capstyle="butt")
    for i in range(len(rows) + 1):
        ax.plot([-0.5, len(columns) - 0.5], [i - 0.5, i - 0.5], color="white", lw=sfs.LINE_PT, zorder=3,
                solid_capstyle="butt")
    ax.set_xticks([])
    ax.set_yticks(range(len(rows)))
    for s in ("top", "right", "bottom", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    return M


def violins(ax, groups, colours, width=None, rng=None):
    """Violins at one per slot, median as a short black line inside (maintainer, twice asked).

    Drawn whatever the group size: Einar's instruction of 2026-12-03 overrides the twenty-point
    rule for these panels.
    """
    w = width or sfs.BAR_FRAC
    lo, hi = ax.get_ylim()
    for i, (g, c) in enumerate(zip(groups, colours)):
        g = np.asarray(g, float)
        g = g[np.isfinite(g)]
        if not len(g):
            continue
        vp = ax.violinplot([np.clip(g, lo, hi)], positions=[i], widths=w, showextrema=False)
        for b in vp["bodies"]:
            b.set_facecolor(c)
            b.set_edgecolor("none")
            b.set_alpha(sfs.ALPHA)
        ax.plot([i - w / 2.6, i + w / 2.6], [np.median(g)] * 2, color="black", lw=sfs.LINE_PT, zorder=4,
                solid_capstyle="butt")
    ax.set_xlim(-0.5, len(groups) - 0.5)


def bar_points(ax, x, values, colour, bar_frac=None, jitter_frac=JITTER_FRAC, rng=None, s=3.0,
               zorder=3):
    """One bar with its replicate points jittered across JITTER_FRAC of the BAR width.

    The bar is the mean; every value is drawn over it. The spread is 75 per cent of the bar width
    (round 9), measured on the bar rather than on the slot, so the cloud stays inside the bar and
    two neighbouring bars never share a point.
    """
    w = sfs.BAR_FRAC if bar_frac is None else bar_frac
    rng = np.random.default_rng(0) if rng is None else rng
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    ax.bar(x, float(np.mean(v)) if len(v) else np.nan, w, color=colour, alpha=sfs.ALPHA, lw=0,
           zorder=1)
    if len(v):
        half = w * jitter_frac / 2.0
        ax.scatter(x + rng.uniform(-half, half, len(v)), v, s=s, color=colour, alpha=sfs.ALPHA,
                   lw=0, zorder=zorder)
    return float(np.mean(v)) if len(v) else float("nan")
