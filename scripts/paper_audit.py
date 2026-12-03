"""Check that every composed paper figure really holds the panels its folder now holds.

Einar, 2026-12-03: `figure_12.pdf` was found stale behind corrected panel PDFs. The compose step
of `scripts/refresh_figure_12.py` imported PyMuPDF, the import failed, and the refresh wrote its
panels and left the composed figure as it was -- so the figure disagreed with its own panels while
every provenance file beside it looked right. The question this module answers is how many other
figures are in that state, and it answers it for all of them, main and supplementary, on content
rather than on dates.

Two tests, with different blind spots.

**The date test** compares the composed PDF's and PNG's modification times against every file the
layout places under them. A composed file older than one of its panels is stale by definition.
It is cheap and it proves staleness, but it cannot prove freshness: a `git clone`, a `git
checkout` or a `cp -r` rewrites modification times without touching content, and in this
repository every composed figure not recomposed on 2026-12-03 carries one single minute,
2026-11-25 07:14, which is the fingerprint of exactly that. So a pass here means nothing on its
own.

**The content test** is the one that decides. The figure is composed afresh from the panel PDFs
the folder holds now, into a scratch directory, and both pages -- committed and fresh -- are
rasterised at the same resolution. Because the two pages are the same size, the rasters are
pixel-aligned, so each panel's rectangle can be compared pixel for pixel with no tolerance for
alignment at all. The rectangles come from `paper_refresh.panel_placement`, the one function
`compose` itself places panels by.

A figure composed by this same `pypdf` path comes out at exactly zero differing pixels. A figure
composed by the older `tools/build_repo.py` PyMuPDF path comes out at a few ten-thousandths:
PyMuPDF subsets the embedded fonts, so a glyph's antialiasing lands a shade differently. The
threshold below sits well above that floor and far below anything a changed panel produces.

The committed PNG is checked too, against a render of the committed PDF, because a compose step
that wrote the PDF and failed to rasterise it leaves exactly the same kind of lie one level down.

What this catches: a panel whose drawing has changed in any visible way, a panel placed at the
wrong size or position, a panel missing from the composition, a page whose dimensions no longer
match the layout, a PNG from an older composition than the PDF beside it. What it CANNOT catch:
a change too small to survive rasterisation at the chosen resolution; a panel that is wrong in the
same way in both files; a wrong NUMBER that happens to be drawn with identical ink; and anything
outside the panel rectangles -- notably the stamped panel letters, deliberately excluded because
the two compose implementations draw them with different font machinery. It also says nothing
about whether a panel is CORRECT, only that the composition agrees with it.

Usage, from the starplast environment:

    ~/anaconda3/envs/starplast/bin/python -I scripts/paper_audit.py            # every figure
    ~/anaconda3/envs/starplast/bin/python -I scripts/paper_audit.py 12 6b      # a few
    ... scripts/paper_audit.py --dpi 200                                       # finer
    ... scripts/paper_audit.py --rebuild                                       # recompose failures
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

import paper_refresh as PR                                                       # noqa: E402

#: A pixel counts as different above this, on 0-255 grey. Below it is rasteriser dither.
TOL = 24
#: The share of a panel's pixels that may differ and still be called a match. The `pypdf` path
#: gives 0.000000 and the PyMuPDF path up to 0.0006 on the same panels, from font subsetting; a
#: panel that has actually been redrawn gives percent.
MATCH_FRACTION = 0.002
#: The resolution both compose paths render the composed PNG at, and therefore the resolution the
#: PNG is checked against its own PDF at.
PNG_DPI = 600


def figures() -> list:
    """Every composed figure the repository holds: main, then supplementary, then development.

    Development figures were left out of the first sweep on 2026-12-03 and all seven turned out
    to carry the mis-sourced PNG the other twenty-five had. A default that covers less than the
    repository is how a defect survives an audit, so the default is everything.
    """
    out = []
    for folder in ("main_figures", "supplementary_figures", "development_figures"):
        base = os.path.join(PR.PAPER, folder)
        if not os.path.isdir(base):
            continue
        for name in sorted(os.listdir(base), key=_number_then_name):
            if os.path.exists(os.path.join(base, name, f"{name}_layout.json")):
                out.append(name)
    return out


def _number_then_name(name: str):
    import re
    digits = re.findall(r"\d+", name)
    return (int(digits[0]) if digits else 999, name)


# --------------------------------------------------------------------------------- the date test
def dates(name: str) -> dict:
    """Modification times of the composed pair and of every file the layout places under it."""
    FIG = PR.figure_dir(name)
    lay = json.load(open(PR.layout_path(name)))
    composed = [os.path.join(FIG, f"{name}.pdf"), os.path.join(FIG, f"{name}.png")]
    inputs = [PR.layout_path(name)]
    for p in lay["panels"]:
        folder = os.path.join(FIG, f"panel_{p['letter']}")
        for ext in ("pdf", "png"):
            path = os.path.join(folder, f"panel_{p['letter']}.{ext}")
            if os.path.exists(path):
                inputs.append(path)
    have = [c for c in composed if os.path.exists(c)]
    newest = max(inputs, key=os.path.getmtime)
    oldest_composed = min(have, key=os.path.getmtime) if have else None
    return {"composed": oldest_composed,
            "composed_mtime": os.path.getmtime(oldest_composed) if oldest_composed else None,
            "missing_composed": [c for c in composed if not os.path.exists(c)],
            "newest_input": newest, "newest_input_mtime": os.path.getmtime(newest),
            "stale_by_date": bool(oldest_composed is not None
                                  and os.path.getmtime(oldest_composed)
                                  < os.path.getmtime(newest))}


# ------------------------------------------------------------------------------ the content test
def _render(pdf: str, dpi: float, stem: str) -> "object":
    from PIL import Image
    r = subprocess.run(["pdftoppm", "-r", f"{dpi:.6f}", "-png", "-singlefile", pdf, stem],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"pdftoppm failed on {pdf}: {r.stderr.strip()}")
    return Image.open(stem + ".png").convert("L")


def panel_boxes(name: str, dpi: float) -> dict:
    """Each panel's rectangle on the composed page, in pixels at `dpi`."""
    from pypdf import PdfReader
    FIG = PR.figure_dir(name)
    lay = json.load(open(PR.layout_path(name)))
    H = lay["height_mm"] * 72.0 / 25.4
    boxes = {}
    for p in lay["panels"]:
        letter = p["letter"]
        pdf = os.path.join(FIG, f"panel_{letter}", f"panel_{letter}.pdf")
        if not os.path.exists(pdf):
            boxes[letter] = None
            continue
        box = PdfReader(pdf).pages[0].mediabox
        sw, sh = float(box.width), float(box.height)
        k, x, y = PR.panel_placement(lay, p, sw, sh)
        left = int(round(x / 72.0 * dpi))
        top = int(round((H - y - sh * k) / 72.0 * dpi))
        boxes[letter] = (left, top,
                         left + int(sw * k / 72.0 * dpi), top + int(sh * k / 72.0 * dpi))
    return boxes


def _differing(a, b, box=None) -> float:
    """Share of pixels whose grey differs by more than `TOL`."""
    import numpy as np
    if box is not None:
        a, b = a.crop(box), b.crop(box)
    x, y = np.asarray(a, dtype=np.int16), np.asarray(b, dtype=np.int16)
    if x.shape != y.shape:
        return 1.0
    return float((np.abs(x - y) > TOL).mean())


def content(name: str, dpi: int = 200) -> dict:
    """Does the committed composition hold the panels the folder holds now?"""
    from pypdf import PdfReader
    FIG = PR.figure_dir(name)
    composed = os.path.join(FIG, f"{name}.pdf")
    lay = json.load(open(PR.layout_path(name)))
    pt = 72.0 / 25.4
    result = {"panels": {}, "notes": [], "png_differing": None}
    if not os.path.exists(composed):
        result.update(verdict="no composed PDF", mismatched=[], worst=None)
        return result
    want = (lay["width_mm"] * pt, lay["height_mm"] * pt)
    page_box = PdfReader(composed).pages[0].mediabox
    got = (float(page_box.width), float(page_box.height))
    if max(abs(a - b) for a, b in zip(want, got)) > 1.0:
        result["notes"].append(f"page is {got[0]:.1f} x {got[1]:.1f} pt where the layout asks "
                               f"{want[0]:.1f} x {want[1]:.1f} pt")
    with tempfile.TemporaryDirectory(prefix="paper_audit_") as tmp:
        fresh = PR.compose(name, out_dir=os.path.join(tmp, "fresh"))
        have = _render(composed, dpi, os.path.join(tmp, "have"))
        want_img = _render(fresh, dpi, os.path.join(tmp, "want"))
        if have.size != want_img.size:
            result["notes"].append(f"composed page {have.size} px against {want_img.size} px "
                                   "for the same layout")
        else:
            for letter, box in panel_boxes(name, dpi).items():
                if box is None:
                    result["panels"][letter] = None
                    result["notes"].append(f"panel {letter}: no PDF to compare")
                    continue
                result["panels"][letter] = _differing(have, want_img, box)
        result["png_differing"] = _png_check(name, tmp)
    if result["png_differing"]:
        result["notes"].append(f"the PNG is not a render of the PDF beside it "
                               f"({result['png_differing']:.4f} of pixels differ)")
    bad = {k: v for k, v in result["panels"].items() if v is None or v > MATCH_FRACTION}
    result["mismatched"] = sorted(bad)
    result["worst"] = max((v for v in result["panels"].values() if v is not None), default=None)
    result["verdict"] = "matches its panels" if not bad and not result["notes"] \
        else "DISAGREES: " + "; ".join([f"panel {k}" for k in result["mismatched"]]
                                       + result["notes"])
    return result


def _png_check(name: str, tmp: str):
    """Is the deposited PNG a picture of the PDF beside it, or of some other composition?

    The PNG is rendered from the PDF at `PNG_DPI`, by both compose paths, so the comparison is
    exact: same pixel size, same pixels. A PNG of a different composition fails on its size, or
    on a share of its pixels far above zero. Until 2026-12-03 the PNG came instead from
    `scripts/assemble_paper_figures.py`, a raster composition of the panel PNGs built by an
    unrelated path, and the two drifted; see the module docstring.
    """
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    FIG = PR.figure_dir(name)
    png = os.path.join(FIG, f"{name}.png")
    if not os.path.exists(png):
        return None
    ref = _render(os.path.join(FIG, f"{name}.pdf"), PNG_DPI, os.path.join(tmp, "pngref"))
    got = Image.open(png).convert("L")
    if got.size != ref.size:
        return 1.0
    return _differing(got, ref)


# ------------------------------------------------------------------------------------------ main
def audit(names: list, dpi: int) -> list:
    rows = []
    for name in names:
        d = dates(name)
        c = content(name, dpi=dpi)
        rows.append({"figure": name, **d, **c})
        print(f"{name:26s} {'STALE-DATE' if d['stale_by_date'] else 'date-ok':11s} "
              f"worst panel {('%.5f' % c['worst']) if c['worst'] is not None else '-':9s} "
              f"png {('%.4f' % c['png_differing']) if c['png_differing'] is not None else '-':7s}"
              f" {c['verdict']}")
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("figures", nargs="*", help="figure numbers or names; default every figure")
    ap.add_argument("--dpi", type=int, default=200, help="rasterisation for the content test")
    ap.add_argument("--rebuild", action="store_true",
                    help="recompose the figures whose PDF disagrees with its panels, re-render "
                         "the PNG of a figure whose only fault is its PNG, then re-check")
    ap.add_argument("--json", help="write the audit table here")
    args = ap.parse_args(argv)

    missing = PR.missing_compose_dependencies()
    if missing:
        print("the compose dependencies are not all here:", file=sys.stderr)
        for module, where in missing:
            print(f"  - {module}: {where}", file=sys.stderr)
        return 2

    names = [PR.figure_name(f) if str(f).isdigit() else _resolve(f) for f in args.figures] \
        or figures()
    rows = audit(names, args.dpi)
    # A date alone does not decide: see the module docstring on 2026-11-25 07:14. Only the content
    # test sends a figure to be recomposed.
    failed = [r["figure"] for r in rows if r["mismatched"] or r["notes"]]
    dated = [r["figure"] for r in rows if r["stale_by_date"] and r["figure"] not in failed]
    if dated:
        print(f"\nolder than their panels by date but matching on content: {', '.join(dated)}")
    if args.rebuild and failed:
        # A figure whose PDF holds the right panels and whose PNG is a picture of something else
        # needs its PNG rendered, not its PDF rebuilt: the smallest change that makes the deposit
        # tell one story.
        png_only = [r["figure"] for r in rows
                    if r["figure"] in failed and not r["mismatched"] and r["png_differing"]
                    and len(r["notes"]) == 1]
        recompose = [f for f in failed if f not in png_only]
        if png_only:
            print(f"\nre-rendering the PNG of {len(png_only)}: {', '.join(png_only)}")
            for name in png_only:
                FIG = PR.figure_dir(name)
                PR.render_png(os.path.join(FIG, f"{name}.pdf"), os.path.join(FIG, f"{name}.png"))
        if recompose:
            print(f"\nrecomposing {len(recompose)}: {', '.join(recompose)}")
            for name in recompose:
                PR.compose(name)
        print()
        rows = audit(failed, args.dpi)
        failed = [r["figure"] for r in rows if r["mismatched"] or r["notes"]]
    if args.json:
        json.dump(rows, open(args.json, "w"), indent=1, default=str)
    print(f"\n{len(rows) - len(failed)} of {len(rows)} figures agree with their panels")
    return 1 if failed else 0


def _resolve(f: str) -> str:
    """`6b` -> `supplementary_figure_6b`, for a supplementary figure named the short way."""
    if os.path.isdir(PR.figure_dir(f)):
        return PR.figure_name(f)
    for candidate in (f"supplementary_figure_{f}", f"figure_{f}", f"development_figure_{f}"):
        if os.path.isdir(os.path.join(PR.PAPER, "main_figures", candidate)) \
                or os.path.isdir(os.path.join(PR.PAPER, "supplementary_figures", candidate)) \
                or os.path.isdir(os.path.join(PR.PAPER, "development_figures", candidate)):
            return candidate
    raise SystemExit(f"no figure folder for {f!r}")


if __name__ == "__main__":
    raise SystemExit(main())
