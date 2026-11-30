"""Write an executed Jupyter notebook from Python, without Jupyter.

The project rule is that every data download, analysis and figure is kept as an annotated notebook
in the tree. This builds one by running each code cell in a shared namespace, capturing what it
prints and the value of its last expression, and writing the .ipynb with those outputs -- so the
notebook on disk is what actually ran, not a template someone forgot to execute.

    nb = ExecutedNotebook("title")
    nb.md("## A heading", "Why this step exists.")
    nb.code("x = 1 + 1", "x")          # lines joined; the last expression becomes the output
    nb.write("notebooks/example.ipynb")
"""
from __future__ import annotations

import ast
import base64
import contextlib
import io
import json
import os
import time


class ExecutedNotebook:
    def __init__(self, title: str, namespace: dict | None = None):
        self.title = title
        self.ns = {} if namespace is None else namespace
        self.cells = []
        self.count = 0

    def md(self, *paragraphs: str):
        text = "\n\n".join(paragraphs)
        self.cells.append({"cell_type": "markdown", "metadata": {},
                           "source": text.splitlines(keepends=True)})

    def code(self, *lines: str):
        import pandas as pd
        source = "\n".join(lines)
        self.count += 1
        tree = ast.parse(source)
        body, last = source, None
        if tree.body and isinstance(tree.body[-1], ast.Expr):
            start = tree.body[-1].lineno - 1
            src_lines = source.splitlines()
            body, last = "\n".join(src_lines[:start]), "\n".join(src_lines[start:])
        buf = io.StringIO()
        t0 = time.monotonic()
        value = None
        with contextlib.redirect_stdout(buf):
            exec(compile(body, f"<cell {self.count}>", "exec"), self.ns)
            if last is not None:
                value = eval(compile(last, f"<cell {self.count}>", "eval"), self.ns)
        outputs = []
        if buf.getvalue():
            outputs.append({"output_type": "stream", "name": "stdout", "text": buf.getvalue()})
        if value is not None:
            data = {}
            if hasattr(value, "savefig"):
                png = io.BytesIO()
                value.savefig(png, format="png", dpi=90, bbox_inches="tight")
                data = {"image/png": base64.b64encode(png.getvalue()).decode(),
                        "text/plain": "<figure>"}
                import matplotlib.pyplot as plt
                plt.close(value)
                outputs.append({"output_type": "display_data", "metadata": {}, "data": data})
            else:
                if isinstance(value, (pd.DataFrame, pd.Series)):
                    shown = value.head(20) if len(value) > 20 else value
                    data = {"text/plain": shown.to_string()}
                    if isinstance(shown, pd.DataFrame):
                        data["text/html"] = shown.to_html(float_format=lambda x: f"{x:.4g}")
                else:
                    data = {"text/plain": repr(value)}
                outputs.append({"output_type": "execute_result", "execution_count": self.count,
                                "metadata": {}, "data": data})
        self.cells.append({"cell_type": "code", "execution_count": self.count,
                           "metadata": {"seconds": round(time.monotonic() - t0, 2)},
                           "source": source.splitlines(keepends=True), "outputs": outputs})
        return value

    def write(self, path: str):
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        preface = [{"cell_type": "markdown", "metadata": {}, "source": text.splitlines(keepends=True)}
                   for text in getattr(self, "preface", [])]
        nb = {"cells": [{"cell_type": "markdown", "metadata": {},
                         "source": [f"# {self.title}\n"]}] + preface + self.cells,
              "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python",
                                          "name": "python3"},
                           "language_info": {"name": "python"}},
              "nbformat": 4, "nbformat_minor": 5}
        with open(path, "w") as fh:
            json.dump(nb, fh, indent=1)
        return path


# --------------------------------------------------------------------------- RNA matrix convention
#: The suffix of the 2026-11-29 rebuilds that include the studies quantified against their own host
#: species (rat, pig, hamster, cow); appended to each builder's results folder and notebook name so
#: the earlier outputs are never overwritten.
HOSTS_SUFFIX = "_hosts_2026_11_29"


def rna_run_options(argv=None, suffix: str = HOSTS_SUFFIX):
    """Options shared by the RNA notebook builders: output suffix, matrix selection, snapshot pin.

    ``--matrices convention`` (default) reads every study under the ``ME49_host`` convention through
    ``parascape.expression_contrast.load`` -- the study's own-species host build where it has no
    human/mouse one. ``--matrices human_mouse`` keeps only studies with the combined human + mouse
    ``ME49_host`` build, the selection used before 2026-11-29 (kept for like-for-like comparison).
    Unknown arguments are an error, never ignored.
    """
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--suffix", default=suffix,
                   help="appended to the results folder and notebook name (default %(default)s)")
    p.add_argument("--matrices", choices=("convention", "human_mouse"), default="convention")
    p.add_argument("--snapshot", default="",
                   help="app snapshot folder name to read (default: the newest complete one)")
    p.add_argument("--out-root", default="",
                   help="write results/ and notebooks/ under this folder instead of the repository")
    p.add_argument("--exclude-studies", default="",
                   help="comma-separated studies removed from the matrix selection, e.g. PRJNA394179,PRJNA785130")
    p.add_argument("--exclude-reason", default=EXCLUDE_REASON,
                   help="why the excluded studies are removed; stated in the notebook")
    opt = p.parse_args(argv)
    opt.exclude = tuple(sorted({x.strip() for x in opt.exclude_studies.split(",") if x.strip()}))
    return opt


#: Why PRJNA394179 (hamster) and PRJNA785130 (cow) are left out of the paper versions (Einar, 2026-11-29).
EXCLUDE_REASON = ("almost all reads are host reads (median host share 0.99 and 1.00), so the parasite "
                  "profile is too thin to measure: median per-sample quality 0.10 and 0.06 "
                  "(results/rna_sample_quality_2026_11_06_hosts_2026_11_29)")


def exclusion_note(nb, opt) -> None:
    """State in the notebook, right under the title, which studies were removed and why."""
    if getattr(opt, "exclude", ()):
        if not hasattr(nb, "preface"):
            nb.preface = []
        nb.preface.append(f"**Studies removed from this build:** {', '.join(opt.exclude)}. Why: "
                          f"{opt.exclude_reason}. Every other study is read under the ME49_host "
                          f"convention (matrices: `{opt.matrices}`).")


def rna_matrix_lines(mode: str, snap: str = "snap", exclude: tuple = (), reason: str = "") -> list:
    """Notebook code that selects studies and reads salmon matrices under the ME49_host convention.

    Defines ``HOST_BUILD`` (study -> build on disk) and ``load_salmon(study)`` -> (counts, tpm,
    lengths, samples), parasite genes only, TPM closed over parasite genes.
    """
    return [
        "from parascape import expression_contrast as EC",
        f"MATRIX_MODE = {mode!r}   # 'convention': own-species host build where a study has no human/mouse one; "
        "'human_mouse': combined ME49_host build only (pre 2026-11-29 selection)",
        f"_av = EC.available(str({snap} / 'rna'))",
        "_av = _av[_av.quantifier == 'salmon']",
        "_av = _av[_av.convention == 'ME49_host'] if MATRIX_MODE == 'convention' else _av[_av.reference == 'ME49_host']",
        f"EXCLUDED_STUDIES = {tuple(exclude)!r}   # removed on purpose; reason: {reason if exclude else '-'}",
        "_av = _av[~_av.study.isin(EXCLUDED_STUDIES)]",
        "HOST_BUILD = _av.drop_duplicates('study').set_index('study').reference.to_dict()",
        "print('studies removed on purpose:', list(EXCLUDED_STUDIES) or 'none')",
        f"def load_salmon(study): return EC.load(study, 'salmon', 'ME49_host', root=str({snap} / 'rna'))",
        "print(len(HOST_BUILD), 'studies with a salmon ME49_host-convention matrix;',",
        "      sum(v != 'ME49_host' for v in HOST_BUILD.values()), 'on their own host build:',",
        "      {s: v for s, v in HOST_BUILD.items() if v != 'ME49_host'})",
    ]


def snapshot_line(pin: str, var: str, root: str, extra: str = "") -> str:
    """``var = ...`` choosing the pinned snapshot, or the newest complete one as before."""
    newest = (f"sorted(p for p in {root}.iterdir() if re.fullmatch(r'\\d{{8}}T\\d{{6}}Z-\\d+', p.name) "
              f"and (p / 'rna/snapshot.json').exists(){extra})[-1]")
    return f"{var} = ({root} / {pin!r}) if {pin!r} else {newest}"
