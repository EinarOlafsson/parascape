"""Build the user guides and pdoc API reference into docs/site.

The published site carries two builds side by side (`.github/workflows/docs.yml`): the release docs,
built from `main`, at the site root, and the development docs, built from `nightly`, under
`nightly/`. `--channel nightly` builds the second kind (a banner on every page, source links to the
nightly branch); `--mark DIR --channel release` adds the release banner, with its link to the nightly
docs, to a site built by an older copy of this script that knows nothing about channels.

Two checks fail the build rather than publish a hole: every public module of the package must have
an API page (pdoc only warns when a module cannot be imported, and then leaves it out), and every
relative link of the guide pages must resolve inside the built site.
"""
from __future__ import annotations

import argparse
import html
import os
import pkgutil
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PAGES = {"index": "docs/index.md", "guide": "docs/guide.md", "API": "docs/API.md",
         "rna-expression": "docs/rna-expression.md",
         "datasets": "docs/datasets.md", "structures": "docs/structures.md",
         "protein-sequences": "docs/protein-sequences.md", "releases": "docs/releases.md",
         "workflows": "docs/workflows.md", "benchmark-0.43": "docs/benchmark-0.43.md",
         "repository-review": "docs/repository-review.md",
         "scientific-roadmap": "docs/scientific-roadmap.md", "changelog": "CHANGELOG.md",
         "calibration": "docs/calibration.md", "scorecards": "docs/scorecards.md",
         "strategy_cards": "docs/strategy_cards.md",
         "graphspace": "docs/graphspace.md", "dataset_selection": "docs/dataset_selection.md",
         "provenance": "docs/provenance.md", "ground-truth": "docs/ground-truth.md",
         "splits": "docs/splits.md", "baselines": "docs/baselines.md", "capabilities": "docs/capabilities.md", "artifacts": "docs/artifacts.md", "record-scorecards": "docs/record-scorecards.md"}


SITE_URL = "https://einarolafsson.github.io/parascape/"
NIGHTLY_URL = SITE_URL + "nightly/"
REPO_BLOB = "https://github.com/EinarOlafsson/parascape/blob/"
BANNER_MARK = "<!-- parascape-docs-channel -->"
BANNER_STYLE = ("margin:0;padding:8px 16px;font:14px/1.45 system-ui,sans-serif;text-align:center;"
                "position:relative;z-index:10;")
BANNERS = {
    "nightly": (f'<div class="ps-channel" role="note" style="{BANNER_STYLE}background:#fff3d1;color:#4d3800;'
                f'border-bottom:1px solid #e2c36b">Development version (nightly): this documents the code on '
                f'the <code>nightly</code> branch, not the released package. The released documentation is at '
                f'<a href="{SITE_URL}" style="color:#7a4a00;font-weight:600">{SITE_URL}</a>.</div>'),
    "release": (f'<div class="ps-channel" role="note" style="{BANNER_STYLE}background:#e5eff1;color:#192c3e;'
                f'border-bottom:1px solid #c9dade">Documentation of the released package. The development '
                f'version (nightly) is documented at <a href="{NIGHTLY_URL}" style="color:#066b72;'
                f'font-weight:600">{NIGHTLY_URL}</a>.</div>'),
}


def public_modules() -> list:
    """Every public module of the package, dotted, as pdoc names its pages (subpackages included)."""
    import parascape
    out = ["parascape"]
    for m in pkgutil.walk_packages(parascape.__path__, "parascape."):
        if not any(part.startswith("_") for part in m.name.split(".")):
            out.append(m.name)
    return sorted(out)


def missing_api_pages(api_dir: Path) -> list:
    """Public modules without a generated page: pdoc warns and skips a module it cannot import."""
    return [m for m in public_modules() if not (api_dir / (m.replace(".", "/") + ".html")).exists()]


def broken_links(output: Path, pages) -> dict:
    """Relative links of the rendered guide pages that point at no file of the built site."""
    bad = {}
    for page in pages:
        text = (output / f"{page}.html").read_text(encoding="utf-8")
        for href in re.findall(r'href="([^"]+)"', text):
            if re.match(r"^[a-z][a-z0-9+.-]*:", href) or href.startswith(("#", "//")):
                continue
            target = (output / href.split("#")[0].split("?")[0])
            if not target.exists():
                bad.setdefault(page, []).append(href)
    return bad


#: docs/ folders copied into the site as they are
COPIED = ("assets", "screenshots", "deck", "tutorial")


def site_link(source: str, target: str, branch: str) -> str:
    """A relative link of a guide as it must read in the built site.

    Guide pages and the copied folders stay relative; any other file of the repository (a results
    scorecard, an instruction, a script) is linked on GitHub at the branch being documented, since
    the site does not carry it. Absolute and in-page links are left alone."""
    if re.match(r"^[a-z][a-z0-9+.-]*:", target) or target.startswith(("#", "/")):
        return target
    path, hash_, frag = target.partition("#")
    first = path.split("/")[0]
    if first in COPIED or first == "api" or ("/" not in path and path.endswith(".html")
                                             and Path(path).stem in {*PAGES, "changelog"}):
        return target
    repo = Path(os.path.normpath(ROOT / Path(source).parent / path))
    try:
        rel = repo.relative_to(ROOT).as_posix()
    except ValueError:
        return target
    parts = rel.split("/")
    if len(parts) > 1 and parts[0] == "docs" and parts[1] in COPIED:
        return "/".join(parts[1:]) + hash_ + frag
    if repo.exists():
        return REPO_BLOB + branch + "/" + rel + hash_ + frag
    return target


def mark_site(site: Path, channel: str) -> int:
    """Put the channel banner at the top of every HTML page of a built site; returns the pages marked.

    Idempotent: a page already carrying a banner is left alone."""
    banner = BANNER_MARK + BANNERS[channel]
    n = 0
    for path in site.rglob("*.html"):
        text = path.read_text(encoding="utf-8")
        if BANNER_MARK in text:
            continue
        new, k = re.subn(r"(<body\b[^>]*>)", lambda m: m[1] + banner, text, count=1)
        if k:
            path.write_text(new, encoding="utf-8")
            n += 1
    return n


def main(argv=None):
    """Generate import-based API pages and render the Markdown guides beside them."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--channel", choices=("release", "nightly"), default=None,
                    help="mark every page as the release or the nightly (development) build")
    ap.add_argument("--mark", metavar="DIR", default=None,
                    help="only add the --channel banner to an already built site in DIR")
    ap.add_argument("--output", metavar="DIR", default=str(ROOT / "docs" / "site"))
    args = ap.parse_args(argv)
    if args.mark:
        if not args.channel:
            ap.error("--mark needs --channel")
        print(f"Marked {mark_site(Path(args.mark), args.channel)} pages as {args.channel}")
        return
    import markdown2
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    branch = "nightly" if args.channel == "nightly" else "main"
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen", PYQTGRAPH_QT_LIB="PySide6")
    subprocess.run([sys.executable, "-m", "pdoc", "--output-directory", str(output / "api"),
                    "--docformat", "markdown", "--no-show-source",
                    "--edit-url", f"parascape={REPO_BLOB}{branch}/parascape/",
                    "parascape"],
                   cwd=ROOT, env=env, check=True)
    missing = missing_api_pages(output / "api")
    if missing:
        sys.exit(f"pdoc wrote no page for {len(missing)} public module(s), most likely an import "
                 f"failure (see its warnings above): {', '.join(missing)}")
    shutil.copytree(ROOT / "docs" / "assets", output / "assets", dirs_exist_ok=True)
    shutil.copytree(ROOT / "docs" / "screenshots", output / "screenshots", dirs_exist_ok=True)
    shutil.copytree(ROOT / "docs" / "deck", output / "deck", dirs_exist_ok=True)
    # The tutorials and their screen captures, which are built by scripts/build_tutorials.py and
    # scripts/tutorial_video.py and committed; without this they exist only in the repository.
    if (ROOT / "docs" / "tutorial").is_dir():
        shutil.copytree(ROOT / "docs" / "tutorial", output / "tutorial", dirs_exist_ok=True)
    shutil.copy2(ROOT / "parascape/data/icons/parascape.svg", output / "assets/icon.svg")
    css = '''body{margin:0;background:#f6f8fa;color:#192c3e;font:17px/1.65 system-ui,sans-serif}
    main{max-width:980px;margin:auto;padding:32px}nav{display:flex;gap:20px;flex-wrap:wrap}
    nav a{font-weight:600}a{color:#066b72}h1,h2,h3{line-height:1.2;color:#102a43}
    h1{font-size:2.5rem;margin-top:42px}h2{margin-top:40px}img{max-width:100%;height:auto}
    pre{padding:20px;background:#102a43;color:#e7f5f5;overflow-x:auto;border-radius:8px}
    code{font-size:.9em}table{display:block;overflow-x:auto;border-collapse:collapse;width:100%}
    td,th{padding:12px;border-bottom:1px solid #d7e1e6;text-align:left;vertical-align:top}
    th{background:#e5eff1}footer{margin-top:48px;color:#526879}'''
    (output / "style.css").write_text(css, encoding="utf-8")
    other = {"nightly": f'<a href="{SITE_URL}">Release docs</a>',
             "release": f'<a href="{NIGHTLY_URL}">Nightly docs</a>'}.get(args.channel, "")
    for page, source in PAGES.items():
        text = (ROOT / source).read_text(encoding="utf-8")
        # Relative guide links resolve both in the repository and in the built site.
        text = re.sub(r'\]\((?:docs/)?([\w.-]+)\.md(#[^)]*)?\)',
                      lambda m: ("](" + ((m[1] if m[1] != "CHANGELOG" else "changelog") + ".html"
                                 if m[1] in {*PAGES, "CHANGELOG"}
                                 else REPO_BLOB + branch + "/" + m[1] + ".md")
                                 + (m[2] or "") + ")"),
                      text)
        text = text.replace("](docs/assets/", "](assets/")
        text = text.replace("](" + REPO_BLOB + "main/", "](" + REPO_BLOB + branch + "/")
        text = re.sub(r"\]\(([^)\s]+)\)", lambda m: "](" + site_link(source, m[1], branch) + ")", text)
        body = markdown2.markdown(text, extras=["fenced-code-blocks", "tables", "header-ids"])
        title = html.escape(text.splitlines()[0].lstrip("# "))
        rendered = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title} · ParaScape</title><link rel="icon" href="assets/icon.svg" type="image/svg+xml">
<link rel="stylesheet" href="style.css"></head><body><main>
<nav aria-label="Main"><a href="index.html">ParaScape</a><a href="guide.html">Guide</a>
<a href="API.html">API</a><a href="tutorial/index.html">Tutorials</a>
<a href="datasets.html">Datasets</a><a href="changelog.html">Changes</a>
<a href="https://github.com/EinarOlafsson/parascape">GitHub</a>{other}</nav>
{body}<footer>ParaScape · Einar Olafsson</footer></main></body></html>'''
        (output / f"{page}.html").write_text(rendered, encoding="utf-8")
    bad = broken_links(output, PAGES)
    if bad:
        sys.exit("guide links that resolve to nothing in the built site:\n" + "\n".join(
            f"  {page}.html: {', '.join(sorted(set(hrefs)))}" for page, hrefs in sorted(bad.items())))
    if args.channel:
        print(f"Marked {mark_site(output, args.channel)} pages as {args.channel}")
    print(f"Documentation: {output / 'index.html'}")


if __name__ == "__main__":
    main()
