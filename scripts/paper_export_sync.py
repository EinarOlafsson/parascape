"""Bring `results/paper_export` up to the figures the paper repository now holds.

Einar, 2026-12-03. The paper has two stores and they point at each other the wrong way round.

  * `results/paper_export/` is written by the figure builders through `scripts/paper_panels.py`.
  * `parascape-paper/{main,supplementary,development}_figures/` is laid out from that export by
    `parascape-paper/tools/build_repo.py`, which DELETES every figure folder first.

So the export is the source and the repository is the copy -- except that the corrections of
2026-12-03 were made by `scripts/refresh_figure_*.py`, which write panels straight into the
REPOSITORY and never touch the export. Six figures were therefore corrected in the copy while the
source stood at 2026-11-20, and the generated documents (`manuscript/parascape_manuscript.docx`,
the per-figure `README.md` files, `slides/`) still carry what those figures said before. Running
the generator would have reverted all six, which is what `build_repo.refuse_to_overwrite_newer_
figures()` now stops.

This module closes the loop in the only direction that does not lose work. **The builders cannot
reproduce the corrected panels**: a correction lives in a `refresh_figure_*.py` script that
re-points one panel at a different table, and the builder it corrects is unchanged, so re-running
the builders would redraw the figures as they stood on 20 November. The repository holds the
approved figures; the export is brought up to them.

Nothing is composed and nothing is drawn here. Panel folders, the layout and the composed pair are
copied as they stand -- so the approved layout is preserved exactly, which re-composing through
`assemble_paper_figures.py` would NOT do, since that repacks rows by width and would move panels
Einar has signed off. The manifest is rewritten through `paper_panels.manifest()`, the function
that writes every other manifest, and each panel keeps the one-line `what` it already had, taken
from the figure's README table when the panel is new.

    ~/anaconda3/envs/starplast/bin/python -I scripts/paper_export_sync.py --check
    ~/anaconda3/envs/starplast/bin/python -I scripts/paper_export_sync.py
"""
from __future__ import annotations

import argparse
import filecmp
import glob
import json
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)

import paper_panels as PP                                                        # noqa: E402
import paper_refresh as PR                                                       # noqa: E402

FOLDER = {"main": "main_figures", "supplementary": "supplementary_figures",
          "development": "development_figures"}


def readme_what(fig_dir: str) -> dict:
    """The one-line description of each panel, from the figure's README table.

    `build_repo.readme()` writes that table from the manifest, so reading it back is reading the
    manifest's own words. A panel added by a correction has a line there -- the correction pass
    wrote it -- and no entry in the stale manifest, which is exactly the gap to fill.
    """
    path = os.path.join(fig_dir, "README.md")
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        m = re.match(r"^\|\s*([A-Za-z])\s*\|\s*(.*?)\s*\|\s*$", line)
        if m:
            out[m.group(1).lower()] = m.group(2)
    return out


def figure_state(export_dir: str, fig_dir: str, letters: list) -> list:
    """What differs between the export's copy of a figure and the repository's."""
    diff = []
    for letter in letters:
        a = os.path.join(export_dir, f"panel_{letter}")
        b = os.path.join(fig_dir, f"panel_{letter}")
        if not os.path.isdir(a):
            diff.append(f"panel {letter} is new")
        elif not _same_tree(a, b):
            diff.append(f"panel {letter} differs")
    name = os.path.basename(fig_dir)
    for f in (f"{name}_layout.json", f"{name}.pdf", f"{name}.png"):
        a, b = os.path.join(export_dir, f), os.path.join(fig_dir, f)
        if not os.path.exists(a) or not filecmp.cmp(a, b, shallow=False):
            diff.append(f"{f} differs")
    # The one-line description of a panel is part of the figure too: `build_repo.readme()` writes
    # the README from the manifest, so a manifest whose wording is older than the README will
    # overwrite a correction the moment the documents are rebuilt.
    mpath = os.path.join(export_dir, "manifest.json")
    if os.path.exists(mpath):
        listed = {p["letter"]: p.get("what", "")
                  for p in json.load(open(mpath))["panels"]}
        for letter, text in readme_what(fig_dir).items():
            if letter in letters and text and listed.get(letter, "") != text:
                diff.append(f"panel {letter} description differs")
    return diff


def _same_tree(a: str, b: str) -> bool:
    cmp = filecmp.dircmp(a, b)
    if cmp.left_only or cmp.right_only or cmp.funny_files:
        return False
    _, mismatch, errors = filecmp.cmpfiles(a, b, cmp.common_files, shallow=False)
    if mismatch or errors:
        return False
    return all(_same_tree(os.path.join(a, d), os.path.join(b, d)) for d in cmp.common_dirs)


def sync_figure(name: str, kind: str, title: str, export_dir: str, fig_dir: str) -> list:
    """Copy the repository's figure over the export's, and rewrite the manifest."""
    lay = json.load(open(os.path.join(fig_dir, f"{name}_layout.json")))
    letters = [p["letter"] for p in lay["panels"]]
    changed = figure_state(export_dir, fig_dir, letters)
    if not changed:
        return []
    old = {p["letter"]: p for p in json.load(
        open(os.path.join(export_dir, "manifest.json")))["panels"]}
    what = readme_what(fig_dir)

    for letter in letters:                                    # the panel folders, whole
        dst = os.path.join(export_dir, f"panel_{letter}")
        if os.path.isdir(dst):
            shutil.rmtree(dst)
        shutil.copytree(os.path.join(fig_dir, f"panel_{letter}"), dst)
    # A panel folder in the export that the layout does not place is a leftover from the figure
    # that held this number before -- `paper_panels.panel()` writes into a folder named after the
    # figure, and the Results-order renumbering is a permutation. `build_repo.main()` already
    # ignores them through its `keep` set, so they reach nothing. They are NOT deleted here: a
    # synchroniser's job is to carry the repository's figures across, and deleting files nobody
    # asked about is how a tool does harm quietly. An earlier run of this function did delete
    # them, before this was understood; nine such folders went from supplementary figures 3a, 4a
    # and 8a, none of them listed in a manifest, a layout or the repository.
    orphans = sorted(f for f in os.listdir(export_dir)
                     if f.startswith("panel_") and f[len("panel_"):] not in letters)
    if orphans:
        changed.append(f"left alone: {', '.join(orphans)} (in no layout; build_repo ignores them)")
    for f in (f"{name}_layout.json", f"{name}.pdf", f"{name}.png"):
        shutil.copyfile(os.path.join(fig_dir, f), os.path.join(export_dir, f))

    # The manifest, through the one function that writes manifests. `axes_top_mm` and `scale` are
    # read only by `assemble_paper_figures.compose`, which this path does not run -- the composed
    # figure is copied, not re-composed -- so a new panel carries the neutral values rather than a
    # number invented here.
    PP._REGISTRY[name] = [
        {"letter": letter,
         "png": os.path.join(export_dir, f"panel_{letter}", f"panel_{letter}.png"),
         "pdf": os.path.join(export_dir, f"panel_{letter}", f"panel_{letter}.pdf"),
         "axes_top_mm": old.get(letter, {}).get("axes_top_mm", 0.0),
         "scale": old.get(letter, {}).get("scale", 1.0),
         # The REPOSITORY's README wins. It is the corrected record: a correction pass rewrites
         # the panel's line there and never touches the export, so preferring the manifest -- as
         # this did at first -- carries the stale description forward and `build_repo.readme()`
         # then writes it back over the correct one. That reverted figure 9's panel B to
         # "calibration: vote share vs accuracy", the very panel the correction replaced.
         "what": what.get(letter) or old.get(letter, {}).get("what", "")}
        for letter in letters]
    PP.manifest(name, kind, title, os.path.join(export_dir, f"{name}.png"),
                layout=os.path.join(export_dir, f"{name}_layout.json"))
    return changed


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="report what differs and change nothing")
    args = ap.parse_args(argv)

    legends_path = os.path.join(PR.PAPER, "tools", "legends.json")
    legends = json.load(open(legends_path)) if os.path.exists(legends_path) else {}
    touched, missing = [], []
    for mpath in sorted(glob.glob(os.path.join(PP.EXPORT, "*", "manifest.json"))):
        m = json.load(open(mpath))
        name, kind = m["figure"], m["kind"]
        fig_dir = os.path.join(PR.PAPER, FOLDER[kind], name)
        if not os.path.isdir(fig_dir):
            missing.append(name)
            continue
        export_dir = os.path.dirname(mpath)
        # The title the repository now gives the figure, which is where a withdrawn claim was
        # replaced; the manifest's own title is the one it had before.
        title = legends.get(name, {}).get("title") or m["title"]
        letters = [p["letter"] for p in json.load(
            open(os.path.join(fig_dir, f"{name}_layout.json")))["panels"]]
        if args.check:
            changed = figure_state(export_dir, fig_dir, letters)
            if title != m["title"]:
                changed.append("title differs")
        else:
            changed = sync_figure(name, kind, title, export_dir, fig_dir)
        if changed:
            touched.append(name)
            print(f"{name:26s} {'; '.join(changed)}")
    if missing:
        print(f"\nin the export with no figure in the repository: {', '.join(missing)}")
    verb = "differ from" if args.check else "synchronised to"
    print(f"\n{len(touched)} of {len(glob.glob(os.path.join(PP.EXPORT, '*', 'manifest.json')))} "
          f"figures {verb} the repository")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
