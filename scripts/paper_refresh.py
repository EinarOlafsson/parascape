"""Write one corrected panel into the paper repository, and recompose its figure.

Einar, 2026-12-03: six of the twelve main figures carry a claim now known to be wrong
(`/media/carruthers/mnt2/parascape/figure_reconciliation.md`, part 0). The corrections are panel
surgery, not rebuilds: the figure keeps its design, one panel's numbers or one panel's statistic
changes, and the composed figure is rebuilt from the panel PDFs already in the repository.

`scripts/refresh_figure_12.py` (2026-12-03) did this for figure 12 and is the pattern; this module
is the part of it that every other correction needs, so the five corrections below share one
implementation of writing a panel and composing a figure.

    write_panel(8, "d", fig, data, stats, sources)        # panel_d/{png,pdf,data.csv,stats.csv}
    compose(8)                                            # figure_8.{pdf,png} from the layout

A figure that gains a panel (9 and 11 both do: the reliability diagram and the corrected
host-facing result) gets a row added to its `figure_N_layout.json` with `add_panel`, which is
committed, so the layout is a recorded file and not a number inside a script.
"""
from __future__ import annotations

import json
import os
import sys

import matplotlib.pyplot as plt
import pandas as pd

PAPER = "/media/carruthers/mnt3/claude/parascape-paper"
#: Every panel of the twelve reads this release. The numbers folded in on 2026-12-03 come from
#: 0.0.14.0 plus two feature families built after it, so each legend states its release per panel
#: (Einar, 2026-12-03: a mixed-release paper must be visible, not hidden).
RELEASE = "0.0.13.1-hostslots"
GAP_MM = 4.0


def figure_dir(n: int) -> str:
    return os.path.join(PAPER, "main_figures", f"figure_{n}")


def write_panel(n: int, letter: str, fig, data, stats, sources=(), source_files=()) -> None:
    """Save a panel's PNG, vector PDF, plotted data, statistics and source-data note."""
    folder = os.path.join(figure_dir(n), f"panel_{letter}")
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
    if data is not None:
        frame = data if isinstance(data, pd.DataFrame) else pd.DataFrame(data)
        frame.to_csv(os.path.join(folder, "data.csv"),
                     index=isinstance(frame.index, pd.Index)
                     and not isinstance(frame.index, pd.RangeIndex))
    if stats is not None:
        (stats if isinstance(stats, pd.DataFrame) else pd.DataFrame(stats)).to_csv(
            os.path.join(folder, "stats.csv"), index=False)
    for s in source_files:
        import shutil
        dst = os.path.join(folder, "source_data", os.path.basename(s))
        if os.path.abspath(s) != os.path.abspath(dst):       # a panel may list what it already holds
            shutil.copyfile(s, dst)
    if sources:
        with open(os.path.join(folder, "source_data", "SOURCE_DATA_LOCATION.txt"), "w") as fh:
            fh.write("Source data not copied whole into the repository.\n\n")
            for s in sources:
                fh.write(f"{s}\n")
    print(f"  panel {letter}: written")


def add_panel(n: int, letter: str, beside: str | None = None) -> None:
    """Give a new panel its own row under the figure, and widen the page to it if it needs it.

    A correction that adds a panel (the reliability diagram of figure 9, the corrected host-facing
    result of figure 11) must not move the panels already drawn, so the new panel goes in a row of
    its own at the bottom and every existing entry is left exactly as it is.
    """
    path = os.path.join(figure_dir(n), f"figure_{n}_layout.json")
    lay = json.load(open(path))
    if any(p["letter"] == letter for p in lay["panels"]):
        print(f"  layout: panel {letter} already placed")
        return
    pdf = os.path.join(figure_dir(n), f"panel_{letter}", f"panel_{letter}.pdf")
    from pypdf import PdfReader
    box = PdfReader(pdf).pages[0].mediabox
    w_mm, h_mm = float(box.width) * 25.4 / 72.0, float(box.height) * 25.4 / 72.0
    if beside:
        # Into the empty space on an existing row, which is where Einar would put it: he fills
        # whitespace rather than stretching around it.
        nb = next(p for p in lay["panels"] if p["letter"] == beside)
        x, top, letter_top = nb["x_mm"] + nb["w_mm"] + GAP_MM, nb["top_mm"], nb["letter_top_mm"]
        lay["height_mm"] = max(lay["height_mm"], top + h_mm)
    else:
        x = min(p["x_mm"] for p in lay["panels"])
        letter_top = lay["height_mm"] + GAP_MM
        top = letter_top + 3.2
        lay["height_mm"] = top + h_mm
    lay["panels"].append({"letter": letter, "x_mm": x, "top_mm": top, "w_mm": w_mm, "h_mm": h_mm,
                          "letter_top_mm": letter_top})
    lay["width_mm"] = max(lay["width_mm"], x + w_mm)
    json.dump(lay, open(path, "w"), indent=1)
    print(f"  layout: panel {letter} added, page now "
          f"{lay['width_mm']:.1f} x {lay['height_mm']:.1f} mm")


def _letter_overlay(lay: dict, path: str) -> None:
    """A page of nothing but the panel letters, to lay over the merged panels.

    `tools/build_repo.py` stamps them with PyMuPDF's `insert_text`. **PyMuPDF is not installed in
    any environment on this machine** (checked 2026-12-03 across every conda environment), which
    is why `scripts/refresh_figure_12.py` wrote its panels but left `figure_12.pdf` as it was.
    Matplotlib draws the same letters into a PDF of the same page size, and `pypdf` -- which IS
    installed -- merges the pages, so no environment has to change.
    """
    import matplotlib
    from matplotlib import font_manager
    import matplotlib.pyplot as plt
    W, H = lay["width_mm"] / 25.4, lay["height_mm"] / 25.4
    fig = plt.figure(figsize=(W, H))
    bold = os.path.expanduser("~/.local/share/fonts/OpenSans-Bold.ttf")
    kw = {"fontproperties": font_manager.FontProperties(fname=bold)} if os.path.exists(bold) \
        else {"fontweight": "bold"}
    for p in lay["panels"]:
        fig.text(p["x_mm"] / lay["width_mm"],
                 1.0 - p["letter_top_mm"] / lay["height_mm"],
                 str(p["letter"]).upper(), fontsize=10.0, color="black", ha="left", va="top",
                 **kw)
    with matplotlib.rc_context({"pdf.fonttype": 42}):
        fig.savefig(path, transparent=True)
    plt.close(fig)


def compose(n: int) -> None:
    """The composed figure, each panel PDF placed where the layout says, letters stamped.

    The panels stay VECTOR: each panel PDF is merged into the page with a scale and a translation,
    never redrawn and never rasterised, so the composed figure is exactly the panels that the
    folder holds. The PNG beside it is rendered from that PDF.
    """
    from pypdf import PdfReader, PdfWriter, Transformation
    from pypdf.generic import RectangleObject
    pt = 72.0 / 25.4
    FIG = figure_dir(n)
    lay = json.load(open(os.path.join(FIG, f"figure_{n}_layout.json")))
    W, H = lay["width_mm"] * pt, lay["height_mm"] * pt
    writer = PdfWriter()
    page = writer.add_blank_page(width=W, height=H)
    for p in lay["panels"]:
        letter = p["letter"]
        src = PdfReader(os.path.join(FIG, f"panel_{letter}", f"panel_{letter}.pdf")).pages[0]
        sw, sh = float(src.mediabox.width), float(src.mediabox.height)
        k = min(p["w_mm"] * pt / sw, p["h_mm"] * pt / sh)          # keep_proportion
        # PDF space counts from the bottom; the layout counts from the top of the page.
        x = p["x_mm"] * pt + (p["w_mm"] * pt - sw * k) / 2.0
        y = H - p["top_mm"] * pt - p["h_mm"] * pt + (p["h_mm"] * pt - sh * k) / 2.0
        page.merge_transformed_page(src, Transformation().scale(k).translate(x, y))
    over = os.path.join("/tmp", f"letters_figure_{n}.pdf")
    _letter_overlay(lay, over)
    page.merge_page(PdfReader(over).pages[0])
    page.mediabox = RectangleObject((0, 0, W, H))
    out = os.path.join(FIG, f"figure_{n}.pdf")
    with open(out, "wb") as fh:
        writer.write(fh)
    os.remove(over)
    png = os.path.join(FIG, f"figure_{n}.png")
    rc = os.system(f"pdftoppm -r 600 -png -singlefile {out!r} {os.path.splitext(png)[0]!r}")
    print(f"  composed figure_{n}.pdf" + (" and .png" if rc == 0 else
                                          f" (PNG not rendered: pdftoppm rc={rc})"))


#: An environment that holds `pypdf` and `matplotlib`. A figure whose panels are drawn in another
#: environment (figure 12 is drawn in `toxo-sc`, which has the single-cell stack and no pypdf)
#: composes by calling this file there.
COMPOSE_PYTHON = os.environ.get(
    "PARASCAPE_COMPOSE_PYTHON",
    os.path.expanduser("~/anaconda3/envs/starplast/bin/python"))


def compose_elsewhere(n: int) -> None:
    """Compose figure `n` in an environment that has pypdf, for a caller that does not."""
    import subprocess
    subprocess.run([COMPOSE_PYTHON, "-I", os.path.abspath(__file__), str(n)], check=True)


if __name__ == "__main__":
    compose(int(sys.argv[1]))
