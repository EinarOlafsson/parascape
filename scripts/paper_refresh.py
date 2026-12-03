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

#: The paper repository. Overridable so that a test can point the whole module at a scratch copy
#: of one figure folder rather than at the real deposit.
PAPER = os.environ.get("PARASCAPE_PAPER", "/media/carruthers/mnt3/claude/parascape-paper")
#: Every panel of the twelve reads this release. The numbers folded in on 2026-12-03 come from
#: 0.0.14.0 plus two feature families built after it, so each legend states its release per panel
#: (Einar, 2026-12-03: a mixed-release paper must be visible, not hidden).
RELEASE = "0.0.13.1-hostslots"
GAP_MM = 4.0


#: Where a figure folder may live. A main figure is named by its number; a supplementary or
#: development figure is named in full (`supplementary_figure_6b`), so both an int and a name
#: reach the same functions and nothing needs a second copy of the compose code.
FIGURE_FOLDERS = ("main_figures", "supplementary_figures", "development_figures")


def figure_name(n) -> str:
    """`12` -> `figure_12`; a name is already a name."""
    return f"figure_{n}" if isinstance(n, int) or str(n).isdigit() else str(n)


def figure_dir(n) -> str:
    """The folder holding a figure's panels, layout and composed files."""
    name = figure_name(n)
    for folder in FIGURE_FOLDERS:
        path = os.path.join(PAPER, folder, name)
        if os.path.isdir(path):
            return path
    return os.path.join(PAPER, "main_figures", name)      # a figure being created


def layout_path(n) -> str:
    """The recorded placement of a figure's panels."""
    return os.path.join(figure_dir(n), f"{figure_name(n)}_layout.json")


def panel_pdfs(n) -> list:
    """Every panel PDF the layout places, in the layout's order."""
    lay = json.load(open(layout_path(n)))
    return [os.path.join(figure_dir(n), f"panel_{p['letter']}", f"panel_{p['letter']}.pdf")
            for p in lay["panels"]]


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
    path = layout_path(n)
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


def panel_placement(lay: dict, p: dict, src_w: float, src_h: float) -> tuple:
    """Where one panel's page lands on the composed page, in PDF points.

    Returns `(k, x, y)`: the keep-proportion scale and the translation in PDF coordinates, which
    count from the BOTTOM left while the layout counts from the TOP left. One function, because
    `compose` places the panel by these numbers and `scripts/paper_audit.py` crops the composed
    page by them to check that the panel really is there.
    """
    pt = 72.0 / 25.4
    H = lay["height_mm"] * pt
    k = min(p["w_mm"] * pt / src_w, p["h_mm"] * pt / src_h)
    x = p["x_mm"] * pt + (p["w_mm"] * pt - src_w * k) / 2.0
    y = H - p["top_mm"] * pt - p["h_mm"] * pt + (p["h_mm"] * pt - src_h * k) / 2.0
    return k, x, y


def compose(n, out_dir: str | None = None) -> str:
    """The composed figure, each panel PDF placed where the layout says, letters stamped.

    The panels stay VECTOR: each panel PDF is merged into the page with a scale and a translation,
    never redrawn and never rasterised, so the composed figure is exactly the panels that the
    folder holds. The PNG beside it is rendered from that PDF.

    `out_dir` writes the pair somewhere other than the figure folder, which is how the audit
    compares a fresh composition against the committed one without touching the repository.
    """
    require_compose_dependencies()
    from pypdf import PdfReader, PdfWriter, Transformation
    from pypdf.generic import RectangleObject
    pt = 72.0 / 25.4
    FIG = figure_dir(n)
    name = figure_name(n)
    lay = json.load(open(layout_path(n)))
    W, H = lay["width_mm"] * pt, lay["height_mm"] * pt
    writer = PdfWriter()
    page = writer.add_blank_page(width=W, height=H)
    for p in lay["panels"]:
        letter = p["letter"]
        src = PdfReader(os.path.join(FIG, f"panel_{letter}", f"panel_{letter}.pdf")).pages[0]
        sw, sh = float(src.mediabox.width), float(src.mediabox.height)
        k, x, y = panel_placement(lay, p, sw, sh)
        page.merge_transformed_page(src, Transformation().scale(k).translate(x, y))
    dest = out_dir or FIG
    os.makedirs(dest, exist_ok=True)
    over = os.path.join(dest, f"letters_{name}.pdf")
    _letter_overlay(lay, over)
    page.merge_page(PdfReader(over).pages[0])
    page.mediabox = RectangleObject((0, 0, W, H))
    out = os.path.join(dest, f"{name}.pdf")
    with open(out, "wb") as fh:
        writer.write(fh)
    os.remove(over)
    render_png(out, os.path.join(dest, f"{name}.png"))
    print(f"  composed {name}.pdf and .png")
    return out


def render_png(pdf: str, png: str, dpi: int = 600) -> None:
    """Rasterise a composed PDF beside itself, and FAIL if the rasteriser is not there.

    This used to be a bare `os.system` whose return code was printed and ignored, so a figure
    could keep a PNG from an older composition while its PDF was current -- the same silent skip
    that left `figure_12.pdf` stale behind correct panels. A missing or failing `pdftoppm` is now
    an error.
    """
    import subprocess
    stem = os.path.splitext(png)[0]
    try:
        r = subprocess.run(["pdftoppm", "-r", str(dpi), "-png", "-singlefile", pdf, stem],
                           capture_output=True, text=True)
        rc, err = r.returncode, r.stderr.strip()
    except OSError as exc:                      # pdftoppm is not on PATH at all
        rc, err = -1, str(exc)
    if rc != 0 or not os.path.exists(png):
        raise RuntimeError(
            f"pdftoppm could not render {os.path.basename(pdf)} (rc={rc}). "
            f"The PNG beside a composed figure must never be left from an older composition. "
            f"Install poppler-utils, or render the PNG by hand.\n{err}")


#: Everything the compose step needs, and where each one comes from if it is missing. A compose
#: that cannot run must say so and stop: on 2026-12-03 `tools/build_repo.py` was believed broken
#: because PyMuPDF was absent from every conda environment, when in fact it is vendored at the
#: PYTHONPATH its own docstring names -- and in between, a compose step that skipped quietly had
#: left `figure_12.pdf` stale behind corrected panels for a fortnight.
COMPOSE_REQUIREMENTS = (
    ("pypdf", "pip install pypdf, or use an environment that has it (starplast, spacr)"),
    ("matplotlib", "the panel letters are drawn with it"),
)


def missing_compose_dependencies() -> list:
    """Which compose requirements this interpreter cannot import, with the remedy for each."""
    import importlib.util
    out = []
    for module, where in COMPOSE_REQUIREMENTS:
        try:
            found = importlib.util.find_spec(module) is not None
        except (ImportError, ValueError):
            found = False
        if not found:
            out.append((module, where))
    import shutil as _sh
    if _sh.which("pdftoppm") is None:
        out.append(("pdftoppm", "apt install poppler-utils; the composed PNG is rendered with it"))
    return out


def require_compose_dependencies() -> None:
    """Stop, loudly, rather than compose nothing."""
    missing = missing_compose_dependencies()
    if missing:
        lines = "\n".join(f"  - {m}: {w}" for m, w in missing)
        raise ImportError(
            "the figure compose step cannot run in this interpreter "
            f"({sys.executable}); it is missing:\n{lines}\n"
            "Composing is not optional: skipping it leaves a composed figure that disagrees "
            "with its own panels. Run it in an environment that has these, or through "
            "paper_refresh.compose_elsewhere().")


#: An environment that holds `pypdf` and `matplotlib`. A figure whose panels are drawn in another
#: environment (figure 12 is drawn in `toxo-sc`, which has the single-cell stack and no pypdf)
#: composes by calling this file there.
COMPOSE_PYTHON = os.environ.get(
    "PARASCAPE_COMPOSE_PYTHON",
    os.path.expanduser("~/anaconda3/envs/starplast/bin/python"))


def compose_elsewhere(n) -> None:
    """Compose figure `n` in an environment that has pypdf, for a caller that does not."""
    import subprocess
    subprocess.run([COMPOSE_PYTHON, "-I", os.path.abspath(__file__), str(n)], check=True)


if __name__ == "__main__":
    compose(sys.argv[1])
