"""The website network page, served to the ParaScape app from local files (instruction 130).

ONE IMPLEMENTATION. The app does not have a network view of its own: it shows the page of the website
(`site-src/protected/parascape-network/index.html`, one template for every organism, filled from each page's
``org.json``) in a Qt web view. This module only *serves* that template:

* it finds the page files (:func:`find_root`) laid out as in the website source -- ``protected/<page>/`` with
  ``org.json`` and ``assets/``, ``src/_partials`` and ``src/assets`` -- in ``$PARASCAPE_NETWORK_PAGE``, in the
  data directory under ``network_page/``, or in the workstation checkout of the website source;
* it fills the template as the website build does (`tools/build.mjs` ``render`` + ``sealAssets``), except that
  every file reference points at this server and ends in ``#plain`` -- the data are read UNSEALED from the
  local files and the app holds no password. The page tests ``window.PS_APP`` (set here, never on the website)
  and then skips decryption, hides the site header and shows the app controls;
* it serves the page and its files on ``127.0.0.1`` (:class:`PageServer`), read-only, from the page and site
  folders only.

The bridge for local compute and saved analyses is `parascape.network_bridge`; the window is
`parascape.network_app`.
"""
from __future__ import annotations

import gzip
import http.server
import json
import mimetypes
import os
import re
import threading
import urllib.parse
from dataclasses import dataclass

#: organism -> (website page folder, what the app calls the view, species)
ORGANISMS = {
    "tg": ("parascape-network", "Toxoplasma network", "Toxoplasma gondii"),
    "pf": ("parascape-network-pf", "Plasmodium network", "Plasmodium falciparum"),
}
#: the workstation checkout of the website source, the last place looked for the page files
WORKSTATION_SITE = "/media/carruthers/mnt3/claude/site-src"
#: the live-compute inputs of an organism on the workstation (T. gondii `scripts/site/export_live_inputs.py`,
#: P. falciparum `scripts/plasmodium/export_pf_live_inputs.py`)
WORKSTATION_LIVE = {"tg": "/media/carruthers/mnt2/parascape/live_inputs",
                    "pf": "/media/carruthers/mnt2/parascape/live_inputs_pf"}
#: placeholders the website build fills that mean nothing in the app (language menus, the asset version)
_EMPTY_VARS = {"LANG_HEAD": "", "LANG_MENU": "", "LANG_FOOT": "", "SPACR_LANGS": "", "ASSET_VERSION": "app"}


def _roots():
    env = os.environ.get("PARASCAPE_NETWORK_PAGE")
    if env:
        yield env
    try:
        from . import paths
        yield os.path.join(paths.data_dir(), "network_page")
    except Exception:                                   # no data directory yet: try the next place
        pass
    yield WORKSTATION_SITE


def is_root(root: str) -> bool:
    """Whether `root` holds the page files: the shared template and the site partials."""
    return bool(root) and os.path.isfile(os.path.join(root, "protected", ORGANISMS["tg"][0], "index.html")) \
        and os.path.isdir(os.path.join(root, "src", "_partials"))


def find_root() -> str | None:
    """The first folder holding the page files (see the module docstring), or None."""
    for root in _roots():
        if is_root(root):
            return root
    return None


def live_inputs_dir(organism: str, root: str | None = None) -> str | None:
    """The live-compute export of an organism (`live_compute.load_inputs`), or None when there is none.

    Looked for in ``$PARASCAPE_LIVE_INPUTS_<ORG>``, ``<root>/live_inputs/<org>`` (the installed data: see
    :func:`stage`) and the workstation export."""
    cands = [os.environ.get(f"PARASCAPE_LIVE_INPUTS_{organism.upper()}", "")]
    if root:
        cands.append(os.path.join(root, "live_inputs", organism))
    cands.append(WORKSTATION_LIVE.get(organism, ""))
    for c in cands:
        if c and os.path.isfile(os.path.join(c, "manifest.json")) and os.path.isfile(os.path.join(c, "blocks.npz")):
            return c
    return None


@dataclass
class Page:
    """One organism page: its folder (org.json, assets/), the template it is built from and the site folder."""
    organism: str
    name: str
    folder: str
    template: str
    site: str
    org: dict

    @property
    def title(self) -> str:
        """What the app calls the view ("Toxoplasma network")."""
        return ORGANISMS[self.organism][1]

    def available(self) -> bool:
        """Whether the page has its data folder."""
        return os.path.isdir(os.path.join(self.folder, "assets"))


def page(organism: str, root: str | None = None) -> Page:
    """The page of an organism under `root` (default :func:`find_root`). Raises FileNotFoundError with the
    places looked in when the page files are not there."""
    if organism not in ORGANISMS:
        raise KeyError(f"unknown organism {organism!r}; known: {', '.join(ORGANISMS)}")
    root = root or find_root()
    if not root:
        raise FileNotFoundError("the network page files were not found (looked in $PARASCAPE_NETWORK_PAGE, "
                                "<data>/network_page and " + WORKSTATION_SITE + ")")
    name = ORGANISMS[organism][0]
    folder = os.path.join(root, "protected", name)
    org_file = os.path.join(folder, "org.json")
    org = json.load(open(org_file, encoding="utf-8")) if os.path.isfile(org_file) else {}
    own = os.path.join(folder, "index.html")
    template = own if os.path.isfile(own) else os.path.join(root, "protected", org.get("template", name), "index.html")
    return Page(organism, name, folder, template, os.path.join(root, "src"), org)


def _walk(base: str):
    for d, _sub, files in os.walk(base):
        for f in files:
            yield os.path.join(d, f)


def ref(organism: str, rel: str) -> str:
    """The app reference of one page file: served by :class:`PageServer`, unsealed (``#plain``)."""
    return f"/d/{organism}/{rel}#plain"


def render(p: Page, panel: str = "") -> str:
    """The page HTML for the app: the template filled as the website build fills it, with every sealed file
    reference replaced by a plain local one, and ``window.PS_APP`` set (the page's app-mode hook)."""
    html = open(p.template, encoding="utf-8").read()
    part = lambda n: open(os.path.join(p.site, "_partials", n), encoding="utf-8").read()  # noqa: E731
    for key, file in (("{{HEAD}}", "head.html"), ("{{HEADER}}", "header.html"), ("{{FOOTER}}", "footer.html"),
                      ("{{ABOUT}}", "about.html")):
        if key in html:
            html = html.replace(key, part(file), 1)

    def sealed_dir(m):
        base = os.path.join(p.folder, m.group(1))
        out = {}
        if os.path.isdir(base):
            for f in sorted(_walk(base)):
                out[os.path.relpath(f, base).replace(os.sep, "/")] = ref(p.organism, os.path.relpath(f, p.folder)
                                                                         .replace(os.sep, "/"))
        return json.dumps(out)
    html = re.sub(r"\{\{SEALED_DIR:([^}]+)\}\}", sealed_dir, html)
    html = re.sub(r"\{\{SEALED_OPT:([^}]+)\}\}",
                  lambda m: ref(p.organism, m.group(1)) if os.path.isfile(os.path.join(p.folder, m.group(1))) else "",
                  html)
    html = re.sub(r"\{\{SEALED:([^}]+)\}\}", lambda m: ref(p.organism, m.group(1)), html)
    org = p.org or {}
    variables = dict(_EMPTY_VARS)
    variables.update(org.get("vars") or {})
    variables["ORG_JSON"] = json.dumps(org.get("page") or {}).replace("<", "\\u003c")
    api = os.path.join(os.path.dirname(p.site), "data", "parascape_api_modules.json")
    try:
        variables["PARASCAPE_API_MODULES"] = json.dumps(json.load(open(api, encoding="utf-8"))["modules"])
    except Exception:
        variables["PARASCAPE_API_MODULES"] = "[]"

    def fill(m):
        if m.group(1) not in variables:
            raise KeyError(f"the page template has a placeholder the app does not fill: {m.group(0)}")
        return variables[m.group(1)]
    html = re.sub(r"\{\{([A-Z_]+)\}\}", fill, html)
    app = json.dumps({"organism": p.organism, "panel": panel}).replace("<", "\\u003c")
    # the app is dark: the page follows it unless the user picked a theme on the page before
    boot = (f"window.PS_APP={app};try{{if(!localStorage.getItem(\"theme\"))localStorage.setItem(\"theme\",\"dark\")}}"
            "catch(e){}")
    return html.replace("<head>", f"<head>\n<script>{boot}</script>", 1)


def page_gene_ids(p: Page) -> list:
    """The gene ids of the page, in its order (the order of every clustering and map it reads)."""
    for rel in ("assets/sealed/nodes.json.gz", "assets/nodes.json"):
        f = os.path.join(p.folder, rel)
        if os.path.isfile(f):
            opener = gzip.open if f.endswith(".gz") else open
            with opener(f, "rt", encoding="utf-8") as fh:
                return list(json.load(fh)["cols"]["ids"])
    raise FileNotFoundError(f"{p.name} has no gene table (assets/nodes.json or assets/sealed/nodes.json.gz)")


# ============================================================================================ packaging
#: the live-compute files copied for an organism (`live_compute.INPUT_FILES` and the optional ones)
LIVE_FILES = ("manifest.json", "genes.parquet", "columns.parquet", "blocks.npz", "gene_counts.parquet",
              "rna_all_genes.npz", "choice_columns.parquet", "choice_columns.npz")


def page_data_files(site: str, organism: str, live: str | None) -> dict:
    """{relative path in the sealed index: source file} of everything of an organism page that is DATA (sealed
    in a release): the page folder except its template, and its live-compute export as
    ``live_inputs/<org>/<file>``. Hidden files are skipped."""
    folder = os.path.join(site, "protected", ORGANISMS[organism][0])
    data = {}
    if os.path.isdir(folder):
        for f in sorted(_walk(folder)):
            r = os.path.relpath(f, folder)
            if r != "index.html" and not any(part.startswith(".") for part in r.split(os.sep)):
                data[r.replace(os.sep, "/")] = f
    if live:
        for f in LIVE_FILES:
            if os.path.isfile(os.path.join(live, f)):
                data[f"live_inputs/{organism}/{f}"] = os.path.join(live, f)
    return data


def stage(dest: str, site: str | None = None, live: dict | None = None, passwords: dict | None = None,
          sealed_with: dict | None = None) -> dict:
    """Copy everything the app pages need into `dest`, laid out as :func:`find_root` looks for it, so the app
    does not depend on a checkout of the website source. The data release ships `dest` as
    ``<data>/network_page``.

    Page code is copied readable: each page template (``protected/<page>/index.html``), the site partials and
    assets (``src/_partials``, ``src/assets``) and the API module list (``data/parascape_api_modules.json``).
    Page DATA -- the rest of ``protected/<page>/`` (org.json, assets) and the live-compute export of each
    organism (`live`: {organism: folder}, default :func:`live_inputs_dir`, as ``live_inputs/<org>/``) -- is
    sealed with that organism's password when `passwords` ({organism: password}) is given
    (`parascape.sealed_pages`, ``sealed/<page>/``), and copied readable otherwise (a local, private copy).
    An organism without a password in `passwords` is refused rather than shipped readable. `sealed_with`
    ({organism: (index entries, index.bin bytes)}) seals with keys derived elsewhere instead
    (`sealed_pages.seal_with_entries`; the site-src workflow that holds the passwords).
    Hidden files are skipped. Returns {"files", "bytes", "pages", "live", "sealed"}."""
    import shutil
    from . import sealed_pages as SP
    site = site or find_root()
    if not site or not is_root(site):
        raise FileNotFoundError(f"no page files in {site!r}")
    if os.path.exists(dest) and os.listdir(dest):
        raise FileExistsError(f"{dest} is not empty")
    os.makedirs(dest, exist_ok=True)
    out = {"files": 0, "bytes": 0, "pages": [], "live": {}, "sealed": {}}

    def copy(src, rel):
        target = os.path.join(dest, rel)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        shutil.copyfile(src, target)
        out["files"] += 1
        out["bytes"] += os.path.getsize(target)

    def visible(base):
        for f in sorted(_walk(base)):
            r = os.path.relpath(f, base)
            if not any(part.startswith(".") for part in r.split(os.sep)):
                yield f, r.replace(os.sep, "/")

    for rel in (os.path.join("src", "_partials"), os.path.join("src", "assets")):
        for f, r in visible(os.path.join(site, rel)):
            copy(f, os.path.join(rel, r))
    api = os.path.join(site, "data", "parascape_api_modules.json")
    if os.path.isfile(api):
        copy(api, os.path.join("data", "parascape_api_modules.json"))
    live = live if live is not None else {o: live_inputs_dir(o) for o in ORGANISMS}
    for org, (name, _title, _species) in ORGANISMS.items():
        folder = os.path.join(site, "protected", name)
        if not os.path.isdir(folder):
            continue
        if os.path.isfile(os.path.join(folder, "index.html")):
            copy(os.path.join(folder, "index.html"), os.path.join("protected", name, "index.html"))  # page code
        data = page_data_files(site, org, live.get(org))
        out["live"][org] = [r.rsplit("/", 1)[1] for r in data if r.startswith("live_inputs/")]
        if sealed_with is not None:
            if org not in sealed_with:
                raise ValueError(f"no delivered keys for the {ORGANISMS[org][1]}; refusing to ship it readable")
            entries, blob = sealed_with[org]
            res = SP.seal_with_entries(data, dest, name, entries, blob)
            out["files"] += res["files"] + 1
            out["bytes"] += res["bytes"]
            out["sealed"][org] = res["files"]
        elif passwords is not None:
            if not passwords.get(org):
                raise ValueError(f"no password to seal the {ORGANISMS[org][1]} with; refusing to ship it readable")
            res = SP.seal_page(data, dest, passwords[org], name)
            out["files"] += res["files"] + 1
            out["bytes"] += res["bytes"]
            out["sealed"][org] = res["files"]
        else:
            for r, f in data.items():
                copy(f, r if r.startswith("live_inputs/") else os.path.join("protected", name, r))
        out["pages"].append(org)
    return out


# ============================================================================================ server
class _Handler(http.server.BaseHTTPRequestHandler):
    server_version = "ParaScape"

    def log_message(self, *_a):                         # quiet: the app has its own console
        pass

    def _send(self, code: int, body: bytes, ctype: str = "text/plain; charset=utf-8") -> None:
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _file(self, base: str, rel: str) -> None:
        base = os.path.realpath(base)
        path = os.path.realpath(os.path.join(base, rel))
        if not path.startswith(base + os.sep) or not os.path.isfile(path):
            self._send(404, b"not found")
            return
        ctype = mimetypes.guess_type(path)[0] or "application/octet-stream"
        if path.endswith(".gz"):
            ctype = "application/octet-stream"          # the page gunzips it itself, as on the website
        with open(path, "rb") as fh:
            self._send(200, fh.read(), ctype)

    def do_HEAD(self):                                  # noqa: N802
        self.do_GET()

    def do_GET(self):                                   # noqa: N802
        srv = self.server
        url = urllib.parse.urlsplit(self.path)
        path = urllib.parse.unquote(url.path)
        parts = path.strip("/").split("/")
        try:
            if path == "/qwebchannel.js":
                self._send(200, srv.qwebchannel, "text/javascript; charset=utf-8")
            elif len(parts) == 1 and parts[0] in srv.pages:
                q = urllib.parse.parse_qs(url.query)
                panel = (q.get("panel") or [""])[0]
                self._send(200, render(srv.pages[parts[0]], panel if panel == "datasets" else "").encode("utf-8"),
                           "text/html; charset=utf-8")
            elif parts[0] == "d" and len(parts) > 2 and parts[1] in srv.pages:
                self._file(srv.pages[parts[1]].folder, "/".join(parts[2:]))
            elif path == "/assets/js/visits.js":        # the website visit counter: not in the app
                self._send(200, b"", "text/javascript; charset=utf-8")
            elif parts[0] == "assets" or path == "/favicon.svg":
                self._file(srv.site, path.lstrip("/"))
            else:
                self._send(404, b"not found")
        except Exception as error:                      # a broken file must not stop the server
            self._send(500, f"{type(error).__name__}: {error}".encode())


class PageServer:
    """The network pages of every organism on ``http://127.0.0.1:<port>/<organism>``, in a daemon thread.

    Read-only and local: files are served only from each page folder (``/d/<organism>/...``) and the site
    folder (``/assets/...``). ``?panel=datasets`` serves the page as the dataset panel alone.

    A SEALED root (the installed data release, `parascape.sealed_pages`) is served from its unsealed copy in
    the user cache (`cache`, default `sealed_pages.cache_root`): an organism unsealed from this release is
    there at once; any other is :meth:`locked` until :meth:`unlock` is given its password."""

    def __init__(self, root: str | None = None, qwebchannel: bytes = b"", port: int = 0, cache: str | None = None):
        from . import sealed_pages as SP
        root = root or find_root()
        if not root:
            raise FileNotFoundError("the network page files were not found")
        self.sealed_root = root if any(SP.is_sealed(root, n) for n, _t, _s in ORGANISMS.values()) else None
        if self.sealed_root:
            root = cache or SP.cache_root()
            SP._copy_code(self.sealed_root, root)
        self.root = root
        self.pages: dict = {}
        self.refresh()
        self._httpd = http.server.ThreadingHTTPServer(("127.0.0.1", int(port)), _Handler)
        self._httpd.daemon_threads = True
        self._httpd.pages = self.pages
        self._httpd.site = os.path.join(root, "src")
        self._httpd.qwebchannel = qwebchannel
        self._thread = threading.Thread(target=self._httpd.serve_forever, name="parascape-page-server", daemon=True)
        self._thread.start()

    def refresh(self) -> None:
        """Re-read which pages can be served (in place: the handler holds the same dict)."""
        from . import sealed_pages as SP
        found = {}
        for o, (name, _t, _s) in ORGANISMS.items():
            if self.sealed_root and SP.is_sealed(self.sealed_root, name) \
                    and not SP.is_unsealed(self.sealed_root, name, self.root):
                continue                                  # sealed, and not unsealed from this release
            p = page(o, self.root)
            if p.available():
                found[o] = p
        self.pages.clear()
        self.pages.update(found)

    def locked(self, organism: str) -> bool:
        """Whether the page of an organism is installed but sealed (it needs its password)."""
        from . import sealed_pages as SP
        return bool(self.sealed_root) and organism not in self.pages \
            and SP.is_sealed(self.sealed_root, ORGANISMS[organism][0])

    def unlock(self, organism: str, password: str, progress=None) -> None:
        """Unseal an organism page with its password into the cache and serve it (`sealed_pages.WrongPassword`
        when the password is wrong; nothing is written then)."""
        from . import sealed_pages as SP
        SP.unseal(self.sealed_root, ORGANISMS[organism][0], password, self.root, progress)
        self.refresh()

    @property
    def port(self) -> int:
        """The port the pages are served on."""
        return self._httpd.server_address[1]

    def url(self, organism: str, panel: str = "", gene: str = "") -> str:
        """The address of an organism page (optionally the dataset panel alone, or focused on a gene)."""
        u = f"http://127.0.0.1:{self.port}/{organism}"
        if panel:
            u += f"?panel={panel}"
        if gene:
            u += "#" + urllib.parse.quote(gene)
        return u

    def close(self) -> None:
        """Stop serving."""
        self._httpd.shutdown()
        self._httpd.server_close()
