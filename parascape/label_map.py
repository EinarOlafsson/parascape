"""Labels on the gene map: the data and the reading behind the Infer module "Labels on the map" view.

Einar, 2026-12-04 (instruction 105, app part): the ParaScape web page View panel -- a map, a clustering,
colour by clusters or any label, known (filled) / inferred (ring) / confidence (arc), a confidence floor,
a legend, edges, a gene card that starts with the inference, and "find where my genes cluster" -- in the
desktop app, "with basically the same interface as the webpage", plus free choice of the data and every
clustering setting, computed on this machine.

This module holds no Qt and implements no inference of its own (one implementation rule):

  label calls and their calibrated confidence   `site_inference.infer_label` (the web page runs its exact
                                                 port, `parascape/web/site_inference.js`)
  gene-set search                                `gene_set_search.rank_maps` / `rank_clusterings`
  computing a clustering, map and neighbours     `live_compute.cached_compute` on the exported study blocks,
                                                 cached on disk by `live_compute.spec_key`

What it adds is the reading the page does in its own script: which category a gene shows under the
toggles (`draw_state`), the legend rows (`legend_rows`), the gene card rows (`card_rows`), the partners a
gene is linked to (`partners`), and the export of the calls (`export_calls`).

The data are the files the web page is built from (`scripts/site/build_site_inference.py`): `nodes.json`
(gene order, names, the ParaScape map), `inference_v2/labels.json`, `inference_v2/clusterings/*.json.gz`,
`inference_v2/maps/*.json.gz`, `subsets/{clusterings,maps}/*.json.gz` and, when present, `network.min.json`
(evidence links) and `profile_knn.json.gz` (most similar profiles). They load as instant presets; the
folder is `PARASCAPE_LABEL_MAP_DATA` (default: the network browser build folder on the workstation).
"""
from __future__ import annotations

import colorsys
import glob
import gzip
import json
import os
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import gene_set_search as GS
from . import site_inference as SI

DATA_ENV = "PARASCAPE_LABEL_MAP_DATA"
DEFAULT_DATA = "/media/carruthers/mnt2/parascape/network_browser"
LIVE_ENV = "PARASCAPE_LIVE_INPUTS"
DEFAULT_LIVE = "/media/carruthers/mnt2/parascape/live_inputs"
#: the "colour by" value that colours by cluster rather than by a label
CLUSTERS = "__cl__"
#: the calling thresholds of `site_inference.infer_label`, as the web page uses them
DEFAULT_CALLING = {"min_known": 3, "min_calibration": 20, "enrich": 3.0}

INPUT_NAME = {"e_features": "every column (no PCA)",
              "a_whitened424": "PCA 99 %, whitened", "b_pca99": "PCA 99 %", "c_tvn": "typical-variation normalisation",
              "d_top50": "first 50 PCs", "d_top50w": "first 50 PCs, whitened"}
ALGO_NAME = {"leiden": "Leiden (modularity)", "leiden_cpm": "Leiden (CPM)", "louvain": "Louvain",
             "infomap": "Infomap", "nsbm": "nested SBM", "leiden_phate": "Leiden on the PHATE graph",
             "hdbscan": "HDBSCAN"}
#: evidence types of a link (network.min.json), in the order and colours of the web page
EVIDENCE_TYPES = (("xlms", "crosslinking MS", "#0A77B8"), ("ip_ms", "IP-MS", "#283868"),
                  ("pulldown_reprocessed", "pull-down (reprocessed)", "#7A4FA3"),
                  ("coexpression", "co-expression", "#0A9878"), ("cotranslation", "co-translation", "#5BC27A"),
                  ("cofitness", "co-fitness", "#C2185B"), ("struct", "predicted structure contact", "#E8912A"),
                  ("unwritten_interaction", "interaction reported in papers", "#B5651D"),
                  ("comention", "co-mentioned in abstracts", "#8C8C8C"),
                  ("comention_ft", "co-mentioned in full text", "#B8B8B8"))
EDGE_SOURCES = (("profile", "Most similar profiles", "#0A77B8"),
                ("evidence", "Evidence that two genes interact", "#0A77B8"),
                ("cluster", "Same cluster", "#7A4FA3"), ("label", "Same label value", "#E8912A"))
EVIDENCE_WORDS = {"observed": "measured in Toxoplasma",
                  "copied by orthology": "measured in another organism and copied through orthologs",
                  "read from papers": "read from single-gene papers"}


def data_dir() -> str:
    """The folder of the web page data (`PARASCAPE_LABEL_MAP_DATA`, else the workstation build folder)."""
    return os.environ.get(DATA_ENV) or DEFAULT_DATA


def live_inputs_dir() -> str:
    """The folder of the exported study blocks that `live_compute` clusters (`PARASCAPE_LIVE_INPUTS`)."""
    return os.environ.get(LIVE_ENV) or DEFAULT_LIVE


# ============================================================================================ colours
def colour(k: int, light: bool = False) -> tuple:
    """The web page colour of category `k` (golden-angle hues), as 0-255 RGB."""
    h = (k * 137.508) % 360
    s = (58 if light else 52) / 100
    lum = ((44 if k < 12 else 56) if light else (66 if k < 12 else 54)) / 100
    r, g, b = colorsys.hls_to_rgb(h / 360, lum, s)
    return int(round(r * 255)), int(round(g * 255)), int(round(b * 255))


def unlabelled_colour(light: bool = False) -> tuple:
    """Grey of genes with nothing to show (the web page DIMC)."""
    return (196, 198, 202) if light else (74, 78, 88)


# ============================================================================================ data
@dataclass
class Label:
    """One categorical label of the catalogue: its values (raw and tidied), the known value per gene."""
    name: str
    short: str
    evidence: str
    values: list
    display: list
    known: np.ndarray                    # index into values per gene, -1 = unknown
    sources: list = field(default_factory=list)

    def value_array(self) -> np.ndarray:
        """Known values per gene as objects (None = unknown), the input of `site_inference.infer_label`."""
        out = np.full(len(self.known), None, dtype=object)
        k = self.known >= 0
        out[k] = np.asarray(self.values, dtype=object)[self.known[k]]
        return out


@dataclass
class Clustering:
    """A partition of the genes (-1 = not clustered), its cluster names and where it came from."""
    id: str
    meta: dict
    cl: np.ndarray
    names: dict = field(default_factory=dict)
    knn: list | None = None              # most similar profiles per gene, from a computed result

    @property
    def name(self) -> str:
        """Its name on screen."""
        return self.meta.get("name") or self.id


@dataclass
class Layout:
    """A 2-D map: x, y per gene (NaN = not placed)."""
    id: str
    meta: dict
    x: np.ndarray
    y: np.ndarray

    @property
    def name(self) -> str:
        """Its name on screen."""
        m = self.meta
        if m.get("name"):
            return m["name"]
        return " · ".join(str(m[k]) for k in ("input_name", "method", "setting") if m.get(k)) or self.id


def _read_json(path: str):
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as fh:
            return json.load(fh)
    with open(path) as fh:
        return json.load(fh)


def setting_name(algo: str, k: str, r: str) -> str:
    """Readable settings of one grid partition key, e.g. k10 r4 -> '10 neighbours, resolution 4'."""
    kk, rr = k.lstrip("k"), r.lstrip("r")
    if algo == "hdbscan":
        return f"min cluster size {rr}" + (f", min samples {kk}" if kk not in ("0", "") else "")
    if algo == "infomap":
        return f"{kk} neighbours, Markov time {rr}"
    if algo == "nsbm":
        return f"{kk} neighbours, level {rr}"
    return f"{kk} neighbours, resolution {rr}"


def meta_from_id(cid: str) -> dict:
    """The catalogue entry of a grid clustering from its file name (input__algo__k__r__s), as
    `build_site_inference.grid_clusterings` names it."""
    parts = cid.split("__")
    if len(parts) != 5:
        return {"id": cid, "name": cid, "input": "other", "algorithm": "other", "input_name": "other",
                "algorithm_name": "other", "setting": cid}
    inp, algo, k, r, _s = parts
    if inp.startswith("MAP-"):
        src, mth, prm = (inp[4:].split("--") + ["", "", ""])[:3]
        inp, algo = src, f"HDBSCAN on {mth} map ({prm.replace('_', ' ')})"
        algo_name = algo
    else:
        algo_name = ALGO_NAME.get(algo, algo)
    setting = setting_name("hdbscan" if algo.startswith("HDBSCAN") else algo, k, r)
    return {"id": cid, "name": f"{algo_name}, {INPUT_NAME.get(inp, inp)}, {setting}", "input": inp,
            "algorithm": algo, "input_name": INPUT_NAME.get(inp, inp), "algorithm_name": algo_name,
            "setting": setting, "default": False}


def map_meta_from_id(mid: str) -> dict:
    """The catalogue entry of a grid map from its file name (input__method__params)."""
    parts = mid.split("__")
    if len(parts) != 3:
        return {"id": mid, "input": "other", "input_name": "other", "method": "other", "setting": mid}
    inp, mth, prm = parts
    setting = (prm.replace("n_neighbors", "neighbours ").replace("_min_dist", ", min. distance ")
               .replace("knn", "k ").replace("_t", ", t ").replace("_gamma", ", gamma ")
               .replace("_decay", ", decay ").replace("n_inliers", "inliers "))
    return {"id": mid, "input": inp, "input_name": INPUT_NAME.get(inp, inp), "method": mth, "setting": setting}


class WebData:
    """The web page data in one folder: genes, labels, the clusterings and maps on offer (loaded on use),
    evidence links and most similar profiles (loaded on use), and the clusterings computed here."""

    def __init__(self, root: str | None = None):
        self.root = root or data_dir()
        self.ids: list = []
        self.names: list = []
        self.products: list = []
        self.index: dict = {}
        self.labels: list = []
        self.clusterings: dict = {}      # id -> catalogue entry (meta + "path")
        self.maps: dict = {}             # id -> catalogue entry (meta + "path")
        self._cl_cache: dict = {}
        self._layouts: dict = {}
        self._adj = None
        self._pknn = None

    # ------------------------------------------------------------------ loading
    @staticmethod
    def available(root: str | None = None) -> bool:
        """Whether the folder holds the page data (nodes.json and inference_v2/labels.json)."""
        root = root or data_dir()
        return (os.path.exists(os.path.join(root, "nodes.json"))
                and os.path.exists(os.path.join(root, "inference_v2", "labels.json")))

    def load(self) -> "WebData":
        """Read the genes, the labels and the catalogue of clusterings and maps (not their contents)."""
        nodes = _read_json(os.path.join(self.root, "nodes.json"))
        c = nodes["cols"]
        self.ids = [str(g) for g in c["ids"]]
        self.names = [n or "" for n in c.get("n", [None] * len(self.ids))]
        self.products = [p or "" for p in c.get("p", [None] * len(self.ids))]
        self.index = {g: i for i, g in enumerate(self.ids)}
        n = len(self.ids)
        meta = nodes.get("meta", {})
        for lid, xs, ys, name in (("1a", "x", "y", "ParaScape map: 30 neighbours, 99 % of the variance"),
                                  ("alt", "x2", "y2", "UMAP, 15 neighbours, default settings")):
            if xs in c:
                x = np.array([np.nan if v is None else float(v) for v in c[xs]])
                y = np.array([np.nan if v is None else float(v) for v in c[ys]])
                self._layouts[lid] = Layout(lid, {"id": lid, "input": "ParaScape", "input_name": "ParaScape",
                                                  "method": "UMAP", "setting": name, "name": name,
                                                  "note": meta.get("map" if lid == "1a" else "map2", "")}, x, y)
        lab = _read_json(os.path.join(self.root, "inference_v2", "labels.json"))
        if int(lab.get("genes", n)) != n:
            raise ValueError(f"labels.json has {lab.get('genes')} genes, nodes.json {n}")
        self.labels = [Label(r["name"], r.get("short", r["name"]), r.get("evidence", ""), list(r["values"]),
                             list(r.get("display") or r["values"]), np.asarray(r["known"], int),
                             list(r.get("sources", []))) for r in lab["labels"]]
        self._catalogue()
        return self

    def _catalogue(self) -> None:
        for sub, kind in (("inference_v2", "grid"), ("subsets", "subset")):
            cdir = os.path.join(self.root, sub, "clusterings")
            idx = {}
            p = os.path.join(cdir, "index.json")
            if os.path.exists(p):
                idx = {m["id"]: m for m in _read_json(p)}
            for f in sorted(glob.glob(os.path.join(cdir, "*.json.gz"))):
                cid = os.path.basename(f)[:-8]
                m = dict(idx.get(cid) or meta_from_id(cid))
                if kind == "subset":
                    m.setdefault("subset", cid.split("__")[0])
                self.clusterings[cid] = {**m, "path": f, "kind": kind}
            mdir = os.path.join(self.root, sub, "maps")
            midx = {}
            p = os.path.join(mdir, "index.json")
            if os.path.exists(p):
                midx = {m["id"]: m for m in _read_json(p)}
            for f in sorted(glob.glob(os.path.join(mdir, "*.json.gz"))):
                mid = os.path.basename(f)[:-8]
                m = dict(midx.get(mid) or map_meta_from_id(mid))
                if kind == "subset":
                    m.update(input="subsets", input_name="data subsets", method="UMAP",
                             setting=m.get("name") or mid)
                self.maps[mid] = {**m, "path": f, "kind": kind}
        for lid, lay in self._layouts.items():
            self.maps.setdefault(lid, {**lay.meta, "path": None, "kind": "paper"})
        if "parascape" in self.clusterings:
            self.clusterings["parascape"]["default"] = True

    # ------------------------------------------------------------------ contents
    def label(self, name: str) -> Label | None:
        """The label of that name, or None."""
        return next((lab for lab in self.labels if lab.name == name), None)

    def default_clustering_id(self) -> str | None:
        """The ParaScape clustering (the paper one), else the first on offer."""
        for cid, m in self.clusterings.items():
            if m.get("default"):
                return cid
        return next(iter(self.clusterings), None)

    def clustering(self, cid: str) -> Clustering:
        """A clustering by id, read from its file on first use."""
        if cid not in self._cl_cache:
            entry = self.clusterings[cid]
            d = _read_json(entry["path"])
            cl = np.array([-1 if v is None else int(v) for v in d["cl"]], int)
            if len(cl) != len(self.ids):
                raise ValueError(f"clustering {cid} has {len(cl)} genes, not {len(self.ids)}")
            meta = {**{k: v for k, v in entry.items() if k != "path"}, **(d.get("meta") or {})}
            if entry.get("default"):
                meta["default"] = True
            self._cl_cache[cid] = Clustering(cid, meta, cl, {str(k): v for k, v in (d.get("names") or {}).items()})
        return self._cl_cache[cid]

    def layout(self, lid: str) -> Layout:
        """A map by id, read from its file on first use."""
        if lid not in self._layouts:
            entry = self.maps[lid]
            d = _read_json(entry["path"])
            x = np.array([np.nan if v is None else float(v) for v in d["x"]])
            y = np.array([np.nan if v is None else float(v) for v in d["y"]])
            if len(x) != len(self.ids):
                raise ValueError(f"map {lid} has {len(x)} genes, not {len(self.ids)}")
            meta = {**{k: v for k, v in entry.items() if k != "path"}, **(d.get("meta") or {})}
            self._layouts[lid] = Layout(lid, meta, x, y)
        return self._layouts[lid]

    def adjacency(self) -> dict:
        """Evidence links per gene ({gene: [{"g", "e": {type: weight}}]}), from network.min.json."""
        if self._adj is None:
            p = next((os.path.join(self.root, f) for f in ("network.min.json", "network.json")
                      if os.path.exists(os.path.join(self.root, f))), None)
            self._adj = _read_json(p)["adj"] if p else {}
        return self._adj

    def profile_knn(self):
        """Most similar profiles per gene index ([[j, similarity], ...]) from profile_knn.json.gz, or None."""
        if self._pknn is None:
            p = os.path.join(self.root, "profile_knn.json.gz")
            self._pknn = _read_json(p)["nn"] if os.path.exists(p) else False
        return self._pknn or None

    # ------------------------------------------------------------------ computed here
    def add_computed(self, result: dict, genes, name: str) -> tuple:
        """Register a `live_compute` result as a clustering (and a map, when it has one) in this gene order.

        Returns (clustering id, map id or None)."""
        cl, x, y, knn = place_result(result, genes, self.ids)
        key = result["meta"]["cache_key"][:12]
        spec = result["meta"]["spec"]
        cid = f"computed-{key}"
        meta = {"id": cid, "name": name, "input": "computed", "input_name": "Computed here",
                "algorithm": spec["algorithm"], "algorithm_name": ALGO_NAME.get(spec["algorithm"], spec["algorithm"]),
                "setting": name, "spec": spec, "cache_key": result["meta"]["cache_key"], "kind": "computed"}
        self.clusterings[cid] = {**meta, "path": None}
        self._cl_cache[cid] = Clustering(cid, meta, cl, {}, knn)
        mid = None
        if x is not None:
            mid = f"computed-{key}"
            mm = {"id": mid, "input": "computed", "input_name": "Computed here", "method": spec["map_method"],
                  "setting": name, "name": f"{spec['map_method']} of: {name}", "kind": "computed"}
            self.maps[mid] = {**mm, "path": None}
            self._layouts[mid] = Layout(mid, mm, x, y)
        return cid, mid


def place_result(result: dict, genes, ids: list) -> tuple:
    """A `live_compute` result (in the export gene order `genes`) in the gene order `ids`:
    (cluster per gene, x, y (or None, None), most similar profiles per gene as [[j, similarity]])."""
    pos = {str(g): i for i, g in enumerate(ids)}
    at = np.array([pos.get(str(g), -1) for g in genes])
    n = len(ids)
    cl = np.full(n, -1, int)
    part = np.asarray(result["partition"], int)
    ok = at >= 0
    cl[at[ok]] = part[ok]
    x = y = None
    if result.get("map"):
        x, y = np.full(n, np.nan), np.full(n, np.nan)
        for j, i in enumerate(at):
            if i >= 0 and result["map"]["x"][j] is not None:
                x[i], y[i] = float(result["map"]["x"][j]), float(result["map"]["y"][j])
    knn = [[] for _ in range(n)]
    for j, i in enumerate(at):
        if i >= 0:
            knn[i] = [[int(at[k]), float(s)] for k, s in result["knn"][j] if at[k] >= 0]
    return cl, x, y, knn


# ============================================================================================ the calls
def calls(cl: np.ndarray, label: Label, min_known: int = 3, min_calibration: int = 20, enrich: float = 3.0) -> dict:
    """One label called from one clustering by `site_inference.infer_label`, with the result indexed by the
    label's own value order: {"inf": index per gene (-1), "conf": float per gene (nan), "c": rounded percent
    per gene (-1, the web page form), "calibration": {...}}."""
    r = SI.infer_label(cl, label.value_array(), min_known=min_known, min_calibration=min_calibration, enrich=enrich)
    remap = np.array([label.values.index(v) for v in r["values"]], int) if r["values"] else np.zeros(0, int)
    inf = np.where(r["inf"] >= 0, remap[np.clip(r["inf"], 0, max(len(remap) - 1, 0))] if len(remap) else -1, -1)
    conf = r["conf"]
    c = np.where(np.isfinite(conf), np.round(100 * np.nan_to_num(conf)), -1).astype(int)
    return {"inf": inf.astype(int), "conf": conf, "c": c, "calibration": r["calibration"]}


class CallCache:
    """Calls per (clustering, label, thresholds), so a toggle or a redraw never recomputes them."""

    def __init__(self, size: int = 120):
        self.size, self.items = size, {}

    def get(self, clustering: Clustering, label: Label, calling: dict) -> dict:
        """The calls of `label` from `clustering` under the thresholds `calling`."""
        key = (clustering.id, label.name, tuple(sorted(calling.items())))
        if key not in self.items:
            if len(self.items) >= self.size:
                self.items.pop(next(iter(self.items)))
            self.items[key] = calls(clustering.cl, label, **calling)
        return self.items[key]

    def clear(self) -> None:
        """Forget every call."""
        self.items.clear()


# ============================================================================================ the reading
@dataclass
class ViewState:
    """What the View panel shows: the label (or clusters), the three toggles, the confidence floor (percent),
    hidden categories, the picked category, colour overrides."""
    label: str = CLUSTERS
    show_known: bool = True
    show_inferred: bool = True
    show_confidence: bool = True
    min_conf: int = 0
    hidden: set = field(default_factory=set)
    pick: int | None = None
    palette: dict = field(default_factory=dict)      # {label or CLUSTERS: {category: (r, g, b)}}


def draw_state(state: ViewState, cl: np.ndarray, known: np.ndarray | None = None, f: dict | None = None) -> dict:
    """Per gene, what the map draws (the page functions catOf, colourOf, ringOf, hiddenNode):

    cat    the category the gene shows (cluster, else known value when Known is on, else its inferred value when
           Inferred is on and its confidence reaches the floor; -1 = none) -- legend, hide and pick act on it
    fill   the category of the filled dot (-1 = grey): the cluster, or the known value when Known is on
    ring   the inferred category drawn as a ring (-1 = none): only where no known value is shown
    arc    the ring length, 0-1: the confidence when Confidence is on, else 1 (a whole ring)
    hidden the gene sits in a hidden category
    picked the gene sits in the picked category
    """
    n = len(cl)
    if state.label == CLUSTERS or known is None:
        cat = np.asarray(cl, int).copy()
        fill = cat.copy()
        ring = np.full(n, -1, int)
        arc = np.zeros(n)
    else:
        known = np.asarray(known, int)
        shown_known = (known >= 0) & state.show_known
        ring = np.full(n, -1, int)
        arc = np.zeros(n)
        if f is not None and state.show_inferred:
            ok = (f["inf"] >= 0) & (f["c"] >= state.min_conf) & ~shown_known
            ring[ok] = f["inf"][ok]
            arc[ok] = np.maximum(0.02, f["c"][ok] / 100.0) if state.show_confidence else 1.0
        fill = np.where(shown_known, known, -1)
        cat = np.where(shown_known, known, ring)
    hidden = np.isin(cat, list(state.hidden)) if state.hidden else np.zeros(n, bool)
    picked = (cat == state.pick) if state.pick is not None else np.zeros(n, bool)
    return {"cat": cat, "fill": fill, "ring": ring, "arc": arc, "hidden": hidden, "picked": picked}


def legend_rows(state: ViewState, cl: np.ndarray, label: Label | None = None, f: dict | None = None,
                names: dict | None = None) -> list:
    """The legend: one row per category {k, name, full, known, inferred (None for clusters)}, largest first for
    clusters and in value order for a label, then the grey row ("not in a cluster" / "unlabelled")."""
    rows = []
    if state.label == CLUSTERS or label is None:
        ids, counts = np.unique(cl[cl >= 0], return_counts=True)
        for k, c in sorted(zip(ids.tolist(), counts.tolist()), key=lambda t: -t[1]):
            nm = (names or {}).get(str(k))
            rows.append({"k": int(k), "name": nm or f"cluster {k}", "full": nm or f"cluster {k}", "known": int(c),
                         "inferred": None})
        rows.append({"k": -1, "name": "not in a cluster", "full": "not in a cluster", "known": int((cl < 0).sum()),
                     "inferred": None})
        return rows
    d = draw_state(state, cl, label.known, f)
    nv = len(label.values)
    kn = np.bincount(label.known[label.known >= 0], minlength=nv)
    inf = np.zeros(nv, int)
    if f is not None:
        m = (label.known < 0) & (f["inf"] >= 0) & (f["c"] >= state.min_conf)
        inf = np.bincount(f["inf"][m], minlength=nv)
    for k, v in enumerate(label.values):
        rows.append({"k": k, "name": label.display[k], "full": v, "known": int(kn[k]),
                     "inferred": int(inf[k]) if f is not None else None})
    rows.append({"k": -1, "name": "unlabelled",
                 "full": "no known value" + (" and no inferred call above the confidence floor"
                                             if state.show_inferred else ""),
                 "known": int((d["cat"] < 0).sum()), "inferred": None})
    return rows


def card_rows(i: int, data: WebData, clustering: Clustering, cache: CallCache, calling: dict,
              min_conf: int = 0) -> list:
    """The Inference section of the gene card: for every label, its known value, or its inferred value with
    the calibrated confidence (percent) and whether that is below the floor, or no call."""
    out = []
    for lab in data.labels:
        k = int(lab.known[i])
        if k >= 0:
            out.append({"label": lab.name, "short": lab.short, "status": "known", "k": k,
                        "value": lab.display[k], "raw": lab.values[k], "confidence": None, "below_floor": False})
            continue
        f = cache.get(clustering, lab, calling)
        j = int(f["inf"][i])
        if j >= 0:
            c = int(f["c"][i])
            out.append({"label": lab.name, "short": lab.short, "status": "inferred", "k": j,
                        "value": lab.display[j], "raw": lab.values[j], "confidence": c,
                        "below_floor": c < min_conf})
        else:
            out.append({"label": lab.name, "short": lab.short, "status": "no call", "k": -1, "value": "",
                        "raw": "", "confidence": None, "below_floor": False})
    return out


def cluster_mates(i: int, cl: np.ndarray) -> np.ndarray:
    """The other genes of gene i's cluster (empty when it is not clustered)."""
    if cl[i] < 0:
        return np.zeros(0, int)
    m = np.flatnonzero(cl == cl[i])
    return m[m != i]


def export_calls(data: WebData, clustering: Clustering, cache: CallCache, calling: dict, spec_text: str,
                 min_conf: int = 0, labels=None) -> pd.DataFrame:
    """Every known value and every inferred call at or above `min_conf` percent, one row per gene and label:
    gene_id, gene_name, label, value (raw), value_shown (tidied), status (known / inferred), confidence (0-1,
    empty for known), clustering (the clustering and the calling thresholds)."""
    rows = []
    calling_text = ", ".join(f"{k} {v}" for k, v in sorted(calling.items()))
    for lab in data.labels:
        if labels is not None and lab.name not in labels:
            continue
        f = cache.get(clustering, lab, calling)
        kn = np.flatnonzero(lab.known >= 0)
        inf = np.flatnonzero((lab.known < 0) & (f["inf"] >= 0) & (f["c"] >= min_conf))
        for i in kn:
            k = lab.known[i]
            rows.append((data.ids[i], data.names[i], lab.name, lab.values[k], lab.display[k], "known", np.nan))
        for i in inf:
            k = f["inf"][i]
            rows.append((data.ids[i], data.names[i], lab.name, lab.values[k], lab.display[k], "inferred",
                         round(float(f["conf"][i]), 4)))
    out = pd.DataFrame(rows, columns=["gene_id", "gene_name", "label", "value", "value_shown", "status",
                                      "confidence"])
    out["clustering"] = f"{clustering.name} [{clustering.id}]; calling: {calling_text}; floor {min_conf} %; {spec_text}"
    return out.sort_values(["label", "status", "gene_id"], kind="stable").reset_index(drop=True)


# ============================================================================================ edges
def nearest_on_map(i: int, cands: np.ndarray, layout: Layout, n: int) -> list:
    """The `n` candidates nearest gene i on the map (all in order when i is not placed)."""
    cands = np.asarray(cands, int)
    if not np.isfinite(layout.x[i]):
        return cands[:n].tolist()
    d = np.hypot(layout.x[cands] - layout.x[i], layout.y[cands] - layout.y[i])
    d = np.where(np.isfinite(d), d, 1e18)
    return cands[np.argsort(d, kind="stable")[:n]].tolist()


def partners(i: int, source: str, data: WebData, clustering: Clustering, layout: Layout, cat: np.ndarray | None = None,
             types=None, min_types: int = 1, max_n: int = 10) -> list:
    """The genes linked to gene i under an edge source, strongest first: [(j, strength, type)].

    profile   the most similar profiles (the computed result when the clustering was computed here, else
              profile_knn.json.gz)
    evidence  links with at least `min_types` of the ticked evidence `types`; strength = summed weight, type =
              the strongest counted one
    cluster   the nearest cluster mates on the map
    label     the nearest genes showing the same category (`cat`, from `draw_state`)
    """
    out = []
    if source == "evidence":
        types = set(t for t, _n, _c in EVIDENCE_TYPES) if types is None else set(types)
        for e in data.adjacency().get(data.ids[i], []):
            j = data.index.get(e["g"])
            if j is None:
                continue
            counted = {t: w for t, w in (e.get("e") or {}).items() if t in types}
            if len(counted) >= max(1, min_types):
                best = max(counted, key=counted.get)
                out.append((j, float(sum(counted.values())), best))
        out.sort(key=lambda t: -t[1])
        return out[:max_n]
    if source == "profile":
        nn = clustering.knn if clustering.knn is not None else data.profile_knn()
        if not nn or i >= len(nn):
            return []
        return [(int(j), float(s), "profile") for j, s in nn[i][:max_n]]
    if source == "cluster":
        m = cluster_mates(i, clustering.cl)
        return [(j, 1.0, "cluster") for j in nearest_on_map(i, m, layout, max_n)]
    if source == "label":
        if cat is None or cat[i] < 0:
            return []
        m = np.flatnonzero(cat == cat[i])
        m = m[m != i]
        return [(j, 1.0, "label") for j in nearest_on_map(i, m, layout, max_n)]
    raise ValueError(f"unknown edge source {source!r}")


# ============================================================================================ gene sets
def parse_genes(text: str, data: WebData) -> tuple:
    """Gene ids or names in free text (spaces, commas, semicolons, lines) -> (indices found, words not found).
    A bare number is read as TGME49_<number>, as on the web page."""
    by_name = {}
    for i, nm in enumerate(data.names):
        if nm:
            by_name.setdefault(nm.upper(), i)
    hit, miss = [], []
    for t in re.split(r"[\s,;]+", text or ""):
        t = t.strip()
        if not t:
            continue
        u = t.upper()
        i = data.index.get(t)
        if i is None:
            i = data.index.get("TGME49_" + re.sub(r"^TGME49_?", "", u))
        if i is None:
            i = by_name.get(u)
        if i is None:
            miss.append(t)
        elif i not in hit:
            hit.append(i)
    return hit, miss


def rank_gene_set(idx, data: WebData, maps: list | None = None, clusterings: list | None = None,
                  top: int = 8, log=None) -> dict:
    """Where a set of genes sits most tightly: maps by spread and clusterings by fold (`gene_set_search`),
    over every map and clustering on offer (or the ids given). Reads each from disk once."""
    log = log or (lambda *_a: None)
    maps = list(data.maps) if maps is None else maps
    clusterings = list(data.clusterings) if clusterings is None else clusterings
    coords = {}
    for n, mid in enumerate(maps):
        lay = data.layout(mid)
        coords[mid] = (lay.x, lay.y)
        if n % 25 == 24:
            log(f"reading maps: {n + 1} of {len(maps)}")
    parts = {}
    for n, cid in enumerate(clusterings):
        parts[cid] = data.clustering(cid).cl
        if n % 50 == 49:
            log(f"reading clusterings: {n + 1} of {len(clusterings)}")
    m = GS.rank_maps(coords, idx)[:top]
    c = GS.rank_clusterings(parts, idx)[:top]
    return {"maps": [(k, data.layout(k).name, r) for k, r in m],
            "clusterings": [(k, data.clustering(k).name, r) for k, r in c], "n": len(idx)}


# ============================================================================================ local compute
def spec_name(spec: dict) -> str:
    """A computed clustering named by its settings, e.g. 'Leiden (CPM), PCA 99 %, whitened, 15 neighbours,
    resolution 0.005, 5 runs, seed 0; all data'."""
    a = spec["algorithm"]
    parts = [ALGO_NAME.get(a, a), INPUT_NAME.get(spec["feature_step"], spec["feature_step"])]
    if a == "hdbscan":
        parts.append(f"min cluster size {spec['min_cluster_size']}, min samples {spec['min_samples']}")
    else:
        word = "Markov time" if a == "infomap" else "resolution"
        parts.append(f"{spec['k']} neighbours, {word} {spec['resolution']:g}, {spec['consensus']} runs, "
                     f"seed {spec['seed']}")
    views = "all data" if spec["views"] == "all" else f"{len(spec['views'])} kinds of data"
    extra = []
    if spec.get("weights"):
        extra.append("weights " + ", ".join(f"{k} {v:g}" for k, v in spec["weights"].items()))
    if spec.get("exclude_studies"):
        extra.append(f"{len(spec['exclude_studies'])} studies left out")
    gt = [f"{w} {spec[k]:g}" for k, w in (("min_studies", "min. studies"), ("min_runs", "min. runs"),
                                           ("flat_quantile", "flatness cut")) if k in spec]
    if gt:
        extra.append("RNA-seq genes: " + ", ".join(gt))
    return ", ".join(parts) + "; " + "; ".join([views] + extra)


def gene_stats(live_dir: str | None = None):
    """The n of every gene (item 124): the export gene_counts.parquet in the live inputs folder, else the release
    snapshot gene_expression_n.tsv (`expression_views.load_gene_stats`); None when neither exists."""
    import pandas as pd
    path = os.path.join(live_dir or live_inputs_dir(), "gene_counts.parquet")
    try:
        st = pd.read_parquet(path)
        st["gene_id"] = st["gene_id"].astype(str)
        return st.set_index("gene_id")
    except (OSError, ValueError, ImportError):
        pass
    try:
        from . import expression_views as EV
        return EV.load_gene_stats()
    except Exception:  # noqa: BLE001 - no release on this computer
        return None


def gene_threshold_count(stats, min_studies=None, min_runs=None, flat_quantile=None) -> tuple:
    """(genes the RNA-seq data take, genes) under these gene thresholds (`expression_views.apply_thresholds`;
    None = default), counted over the genes of the release gene table ("in_nodes") when the table marks them."""
    from . import expression_views as EV
    gf = EV.apply_thresholds(stats, min_studies, min_runs, flat_quantile)
    if "in_nodes" in gf:
        gf = gf[gf["in_nodes"].astype(bool)]
    return int(gf["keep"].sum()), int(len(gf))


def compute_cached(spec: dict, inputs, cache_dir: str, log=None, cancel=None) -> tuple:
    """`live_compute.cached_compute` with a folder cache (results/<spec key>.json.gz): (result, loaded from
    the cache?)."""
    from . import live_compute as LC
    blob, hit = LC.cached_compute(spec, inputs, LC.DirCache(cache_dir), log=log, cancel=cancel)
    return LC.decode_result(blob), hit


def compute_cache_dir() -> str:
    """The folder where clusterings computed here are kept, keyed by `live_compute.spec_key`."""
    from . import paths
    return os.path.join(paths.user_cache_dir(), "label_map_compute")
