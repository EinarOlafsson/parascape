"""Live clustering, map and nearest neighbours of a chosen part of the paper profile (web page compute service).

The ParaScape web page lets a reader remove kinds of information (views) or single studies and recompute the
clusters, the 2-D map and each gene's nearest neighbours. This module is that computation, run by the Hugging Face
Space `einarolafsson/parascape-compute` and testable on the desktop. It reuses the package code the app and the
paper use, and implements nothing of its own:

  views prepared        `cluster_all.view_blocks` (median fill, z-score, per-column scale), `cluster_all._covered`
  profile               `cluster_search.weighted_blocks` + `cluster_search.profile_inputs` (feature steps
                        a_whitened424 = `cluster_all.embed`, b_pca99, d_top50, d_top50w)
  clusters              `cluster_all.consensus_partition` (cosine kNN graph `cluster_all.knn_graph`, Leiden /
                        Leiden-CPM / Louvain, seed consensus) or `cluster_search.hdbscan_partition`
  map                   `cluster_search.embed_map` (UMAP, densMAP, PaCMAP, TriMap, MDE, PHATE)

Saved results (Einar 2026-12-04: the same request from any user later is loaded, not recomputed): `spec_key` =
sha256 of the canonical validated spec (`canonical_spec`) and the inputs version (`inputs_version`, a hash of the
export, so a new release never hits old entries); `cached_compute` looks the key up in a `ResultCache` and stores the
gzipped result after computing. `DirCache` (results/<key>.json.gz + index.jsonl) is the layout of the private
Hugging Face dataset `einarolafsson/parascape-live-cache` the Space writes; `LRUCache` sits in front of it.

Inputs are the study-level blocks written by `scripts/site/export_live_inputs.py` (`load_inputs`).

Spec (every key optional except none; unknown keys and values are rejected, `validate`):
  views              "all" or a list of view names (a view kind such as "transcript" takes its RNA-seq run views)
  exclude_studies    studies whose columns are left out (study ids of the export, `studies`)
  weights            {view: weight 0-4} over the paper weights
  feature_step       profile the clusters and neighbours are computed on (b_pca99 = the page default,
                     chosen by figure 2; a_whitened424 is the first published network)
  algorithm          leiden | leiden_cpm | louvain | hdbscan | infomap (where installed; resolution = Markov time)
  k, resolution, consensus, seed    graph methods (paper: 15, 0.005, 5, 0)
  min_cluster_size, min_samples     hdbscan
  map_method         UMAP | densMAP | PaCMAP | TriMap | MDE | PHATE | none, with map_params and map_feature_step
  knn                neighbours listed per gene (0-50)
  min_studies, min_runs, flat_quantile   (item 124) which genes the RNA-seq run views take (`expression_views.
                     apply_thresholds`; defaults = the paper, MIN_GENE_STUDIES / MIN_GENE_RUNS / FLAT_QUANTILE).
                     A gene below them is left out of the RNA-seq input only; it keeps its other data. Needs the
                     optional export files gene_counts.parquet (the n of every gene) and rna_all_genes.npz (the
                     RNA-seq views for every gene); a key equal to its default is dropped, so the paper spec and
                     its cache key do not change.
  ms_min_genes, ms_min_rho, ms_abundance_only, chromatin_statuses, chromatin_no_input   (item 125) which uniform MS
                     re-search projects and chromatin columns are taken (`column_choices`; defaults = the node
                     table). Needs the optional export files choice_columns.parquet + choice_columns.npz (every
                     project / built column); a key equal to its default is dropped.

Result (`compute`): {"partition": cluster per gene in the order of the release nodes.parquet (-1 = unplaced),
"map": {"x": [...], "y": [...]} rescaled to 0-1000 (None = unplaced), "knn": [[[gene index, cosine similarity],
...] per gene], "meta": {...}}.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import cluster_all as CA
from . import cluster_search as CS

FEATURE_STEPS = tuple(CS.INPUTS)
#: Infomap (`cluster_search.infomap`, optional library `infomap`) runs where it is installed: its `resolution`
#: is the Markov time, and its seed runs are joined by `cluster_all.consensus_of_runs` as in the search grid
ALGORITHMS = tuple(CS.APP_METHODS) + ("infomap",)
GRAPH_ALGORITHMS = tuple(a for a in ALGORITHMS if a in CA.METHODS or a == "infomap")
OPTIONAL_ALGORITHMS = {"infomap": "infomap"}
#: map method -> {parameter: (type, low, high, default)}; the defaults are the paper map's where it has one
MAP_PARAMS = {
    "UMAP": {"n_neighbors": (int, 2, 200, 30), "min_dist": (float, 0.0, 1.0, 0.1)},
    "densMAP": {"n_neighbors": (int, 2, 200, 30), "min_dist": (float, 0.0, 1.0, 0.1)},
    "PaCMAP": {"n_neighbors": (int, 2, 200, 10)},
    "TriMap": {"n_inliers": (int, 2, 100, 10)},
    "MDE": {"n_neighbors": (int, 2, 200, 10)},
    "PHATE": {"knn": (int, 2, 100, 10), "t": ("auto_or_int", 1, 200, "auto"), "gamma": (float, -1.0, 1.0, 1.0),
              "decay": (int, 1, 200, 40)},
    "none": {},
}
MAP_MODULES = {"UMAP": "umap", "densMAP": "umap", "PaCMAP": "pacmap", "TriMap": "trimap", "MDE": "pymde",
               "PHATE": "phate", "none": None}
#: The page default, and every value in it comes from the stepwise result of figure 2 of the paper
#: (Einar 2026-12-26: "All of these default values should be based on the stepwise results in
#: figure 2"), read from the cascade of /media/carruthers/mnt2/parascape/controls:
#:
#:   profile      b_pca99, the components keeping 99 % of the variance, NOT whitened: 249 components
#:                on the current corpus, normalised AUPRC 66.5 against 49.1 for the same components
#:                whitened, which is what the page used before. Keeping every axis (551) scores the
#:                same 66.5, so the reduction is taken at the point the score stops moving.
#:   map          the same profile. The map ran on the first 50 components before this, and 50 is
#:                below the range the sweep found flat (100 scored 49.9 and 20 scored 48.6 against
#:                57.1 for no reduction on the sweep that tested them).
#:   clustering   Leiden on modularity, k 30, resolution 0.2 -- the chain the cascade carries
#:                (cascade_choice.json "chain"), in place of Leiden-CPM at 0.005 with k 15.
#:
#: The clusters and the map the page shows must be rebuilt when this changes, or the published
#: layout and these settings no longer describe each other. The settings the first published
#: network was built with, for reproducing it: feature_step a_whitened424, map_feature_step
#: d_top50, leiden_cpm, k 15, resolution 0.005, consensus 5, knn 10.
#: The step name `cluster_all.embed` builds under the current defaults, so that the profile the app
#: clusters on is never filed under the name of a profile it is not (Einar 2026-12-31: no PCA, every
#: column). `test_live_compute.test_paper_partition_reproduced` holds the v1 build reproducible.
DEFAULT_FEATURE_STEP = ("e_features" if CA.COMPONENTS is None
                        else ("a_whitened424" if CA.WHITEN else "b_pca99"))
PAPER_SPEC = {"views": "all", "exclude_studies": [], "weights": {}, "feature_step": DEFAULT_FEATURE_STEP,
              "algorithm": "leiden", "k": 30, "resolution": 0.2, "consensus": 5, "seed": 0,
              "map_method": "UMAP", "map_params": {"n_neighbors": 30, "min_dist": 0.1},
              "map_feature_step": DEFAULT_FEATURE_STEP,
              "knn": 30}
#: The settings the FIRST published network was built with (cluster_fig_v14: Leiden-CPM 0.005, k 15,
#: 5-seed consensus on the whitened profile; map on the first 50 components). Kept so that published
#: layout can still be reproduced exactly after PAPER_SPEC moved to the figure-2 answer.
PUBLISHED_V1_SPEC = {"views": "all", "exclude_studies": [], "weights": {}, "feature_step": "a_whitened424",
                     "algorithm": "leiden_cpm", "k": 15, "resolution": 0.005, "consensus": 5, "seed": 0,
                     "map_method": "UMAP", "map_params": {"n_neighbors": 30, "min_dist": 0.1},
                     "map_feature_step": "d_top50", "knn": 10}
#: The neighbours and resolution each algorithm starts at. Leiden on modularity takes the figure-2
#: values from PAPER_SPEC, because that is the pair of settings the figure swept and kept (k 30,
#: resolution 0.2), and a page that defaults to Leiden must default to the swept setting as well.
GRAPH_DEFAULTS = {"leiden_cpm": {"k": CA.default_knn("leiden_cpm"), "resolution": CA.RESOLUTION["leiden_cpm"]},
                  "leiden": {"k": PAPER_SPEC["k"], "resolution": PAPER_SPEC["resolution"]},
                  "louvain": {"k": CA.default_knn("louvain"), "resolution": CA.RESOLUTION["louvain"]},
                  "infomap": {"k": 15, "resolution": 1.0}}
HDBSCAN_DEFAULTS = {"min_cluster_size": 20, "min_samples": 0}
COMMON_KEYS = {"views", "exclude_studies", "weights", "feature_step", "algorithm", "map_method", "map_params",
               "map_feature_step", "knn"} | {"min_studies", "min_runs", "flat_quantile"} | {
                   "ms_min_genes", "ms_min_rho", "ms_abundance_only", "chromatin_statuses", "chromatin_no_input"}
#: item 125: which MS projects and chromatin columns are taken (`column_choices.KEYS`)
CHOICE_KEYS = ("ms_min_genes", "ms_min_rho", "ms_abundance_only", "chromatin_statuses", "chromatin_no_input")
#: item 124: gene thresholds of the RNA-seq run views -> (type, low, high)
GENE_THRESHOLD_KEYS = {"min_studies": (int, 0, 10_000), "min_runs": (int, 0, 1_000_000),
                       "flat_quantile": (float, 0.0, 0.5)}
#: the RNA-seq run views the gene thresholds apply to (the presence view never decides which genes are placed)
THRESHOLD_VIEWS = ("rna_centred", "rna_contrasts", "rna_samples", "rna_conditions", "rna_median_mad")
GRAPH_KEYS = {"k", "resolution", "consensus", "seed"}
#: seed runs of a re-cluster (Einar 2026-12-10): QUICK (seconds) is the default; EXACT is the seed count of the
#: page default clustering (the paper's since p1208c500; about 7 min on 2 threads) and reproduces it. EXACT is the
#: one allowed value above MAX_CONSENSUS: arbitrary large seed counts are refused.
QUICK_CONSENSUS = 5
EXACT_CONSENSUS = 500
MAX_CONSENSUS = 10
HDBSCAN_KEYS = {"min_cluster_size", "min_samples"}
MAX_KNN = 50
MAX_WEIGHT = 4.0
#: fewest genes a profile may cover to be clustered
MIN_PLACED = 50


class SpecError(ValueError):
    """A request that names an unknown key, view, study, method or an out-of-range value."""


class Cancelled(RuntimeError):
    """`compute` was asked to stop (its `cancel` callable returned True) between two of its steps."""


def _check(cancel, step: str) -> None:
    if cancel is not None and cancel():
        raise Cancelled(f"stopped before {step}")


#: The nine kinds of data the web page and the app offer as tick boxes ("Data used in the clustering"), each
#: standing for the export views it groups (`scripts/site/build_view_subsets.py` GROUPS, the same table).
#: Chromatin and CRISPR fitness carry weight 0 in the paper strategy, so they start unticked and, when ticked,
#: enter at weight 1 (`site_view_spec`).
SITE_VIEWS = (("transcript", "RNA-seq"), ("translation", "ribosome profiling"), ("chromatin", "chromatin"),
              ("protein_abundance", "protein abundance"), ("fitness", "CRISPR fitness"),
              ("interaction", "interaction partners"), ("sequence", "sequence"),
              ("structure_computed", "predicted structure"), ("conservation", "conservation"))
#: P. falciparum export views (`scripts/plasmodium/export_pf_live_inputs.py`): microarrays and published gene tables
#: are RNA levels, the uniform MS amounts protein abundance.
SITE_GROUPS = {"transcript": ("transcript", "rna_centred", "rna_contrasts", "rna_samples", "rna_conditions",
               "arrays", "tables"),
               "translation": ("translation",), "chromatin": ("chromatin",),
               "protein_abundance": ("protein_abundance", "modification", "ms_abundance"),
               "fitness": ("fitness", "phenotype", "host_response"), "interaction": ("interaction",),
               "sequence": ("sequence", "esm", "secondary_structure", "domain"),
               "structure_computed": ("structure_computed", "structure_measured", "3di"),
               "conservation": ("conservation", "strain_variation", "lineage", "place")}
#: weight a paper-weight-0 view enters with when the user ticks it
ADDED_VIEW_WEIGHT = 1.0


def site_group(view: str) -> str | None:
    """The site tick box an export view belongs to (None for a view no box names)."""
    for group, members in SITE_GROUPS.items():
        if view in members:
            return group
    return None


def default_site_views(views: list) -> list:
    """The tick boxes ticked by default for an export's views: every group with a view of nonzero paper weight."""
    on = {site_group(v["name"]) for v in views if float(v.get("weight", 0)) > 0}
    return [g for g, _ in SITE_VIEWS if g in on]


def site_view_spec(ticked, views: list, weights: dict | None = None) -> dict:
    """The `views` and `weights` part of a spec for a set of ticked site groups.

    `views` is the export view list (`LiveInputs.views`). The default ticks with no weight changes give
    {"views": "all", "weights": {}}, so they hit the same cache entry as the paper spec. A ticked group whose
    views have paper weight 0 enters at `ADDED_VIEW_WEIGHT`; `weights` ({view: weight}) overrides any view.
    Raises SpecError when nothing is ticked."""
    ticked = [g for g, _ in SITE_VIEWS if g in set(ticked)]
    if not ticked:
        raise SpecError("tick at least one kind of data")
    weights = {k: float(v) for k, v in (weights or {}).items()}
    paper = {v["name"]: float(v.get("weight", 0)) for v in views}
    if set(ticked) == set(default_site_views(views)):
        changed = {k: w for k, w in weights.items() if k in paper and w != paper[k]}
        if not changed:
            return {"views": "all", "weights": {}}
    chosen = [v["name"] for v in views if site_group(v["name"]) in ticked]
    if not chosen:
        raise SpecError("the ticked kinds of data have no columns in this export")
    w = {}
    for name in chosen:
        if name in weights:
            if weights[name] != paper[name]:
                w[name] = weights[name]
        elif paper[name] == 0:
            w[name] = ADDED_VIEW_WEIGHT
    return {"views": chosen, "weights": w}


@dataclass
class LiveInputs:
    """The exported study-level blocks (`scripts/site/export_live_inputs.py`)."""
    genes: np.ndarray                 # gene ids, nodes.parquet order
    views: list                       # [{"name", "mode": table|extra, "fill", "weight", ...}] in profile order
    mats: dict                        # view -> genes x columns float32 (raw values)
    columns: pd.DataFrame             # view, column, study, study_name, accession, scale (rows in matrix order)
    manifest: dict
    version: str = ""                 # sha256 of the export files (`inputs_version`): part of every cache key
    gene_stats: pd.DataFrame | None = None   # item 124: the n of every gene (gene_counts.parquet), by gene_id
    rna_all: dict = field(default_factory=dict)   # item 124: RNA-seq views for every gene (rna_all_genes.npz)
    choice_mats: dict = field(default_factory=dict)   # item 125: view -> genes x every MS / chromatin column
    choice_columns: pd.DataFrame | None = None        # item 125: view, column, study, ... of choice_mats

    def gene_thresholds(self) -> dict:
        """The default gene thresholds of this export (`expression_views.thresholds`)."""
        from . import expression_views as EV
        t = EV.thresholds()
        t.update({k: v for k, v in ((self.manifest.get("gene_filter") or {}).get("thresholds") or {}).items()
                  if k in GENE_THRESHOLD_KEYS})
        return t

    def gene_keep(self, spec: dict) -> tuple:
        """(per gene of `genes`, whether the RNA-seq views take it; `expression_views.filter_report`) under the
        spec thresholds over the export defaults."""
        from . import expression_views as EV
        if self.gene_stats is None:
            raise SpecError("this export has no per-gene counts (gene_counts.parquet): gene thresholds cannot be set")
        t = self.gene_thresholds()
        t.update({k: spec[k] for k in GENE_THRESHOLD_KEYS if k in spec})
        t.pop("specific_tau", None)
        gf = EV.apply_thresholds(self.gene_stats, **t)
        keep = gf["keep"].reindex(pd.Index(self.genes)).fillna(False).astype(bool).to_numpy()
        rep = EV.filter_report(gf, **t)
        rep["kept_of_genes"] = [int(keep.sum()), int(len(keep))]
        return keep, rep

    @property
    def view_names(self) -> list:
        return [v["name"] for v in self.views]

    def studies(self) -> pd.DataFrame:
        """One row per study: id, name, accession, views and columns."""
        g = self.columns.groupby("study", sort=True)
        return pd.DataFrame({"study": list(g.groups), "study_name": g["study_name"].first().to_numpy(),
                             "accession": g["accession"].first().to_numpy(),
                             "views": g["view"].agg(lambda s: sorted(set(s))).to_numpy(),
                             "columns": g.size().to_numpy()})


def load_inputs(directory: str) -> LiveInputs:
    """Read an export directory (manifest.json, genes.parquet, columns.parquet, blocks.npz)."""
    manifest = json.load(open(os.path.join(directory, "manifest.json")))
    genes = pd.read_parquet(os.path.join(directory, "genes.parquet"))["gene_id"].astype(str).to_numpy()
    columns = pd.read_parquet(os.path.join(directory, "columns.parquet"))
    with np.load(os.path.join(directory, "blocks.npz")) as z:
        mats = {v["name"]: z[v["name"]].astype(np.float32) for v in manifest["views"]}
    version = inputs_version(directory)
    stats, rna_all = None, {}
    if all(os.path.exists(os.path.join(directory, f)) for f in OPTIONAL_INPUT_FILES):
        stats = pd.read_parquet(os.path.join(directory, "gene_counts.parquet"))
        stats["gene_id"] = stats["gene_id"].astype(str)
        stats = stats.set_index("gene_id")
        with np.load(os.path.join(directory, "rna_all_genes.npz")) as z:
            rna_all = {k: z[k].astype(np.float32) for k in z.files}
    for v in manifest["views"]:
        n = int((columns["view"] == v["name"]).sum())
        if mats[v["name"]].shape != (len(genes), n):
            raise ValueError(f"export is inconsistent: view {v['name']} has shape {mats[v['name']].shape}, "
                             f"{n} columns listed")
        if v["name"] in rna_all and rna_all[v["name"]].shape != mats[v["name"]].shape:
            raise ValueError(f"export is inconsistent: rna_all_genes {v['name']} has shape "
                             f"{rna_all[v['name']].shape}, the block {mats[v['name']].shape}")
    choice_mats, choice_columns = {}, None
    if all(os.path.exists(os.path.join(directory, f)) for f in CHOICE_INPUT_FILES):
        choice_columns = pd.read_parquet(os.path.join(directory, "choice_columns.parquet"))
        with np.load(os.path.join(directory, "choice_columns.npz")) as z:
            choice_mats = {k: z[k].astype(np.float32) for k in z.files}
        for v, m in choice_mats.items():
            if m.shape != (len(genes), int((choice_columns["view"] == v).sum())):
                raise ValueError(f"export is inconsistent: choice_columns {v} has shape {m.shape}")
    return LiveInputs(genes, manifest["views"], mats, columns, manifest, version, stats, rna_all,
                      choice_mats, choice_columns)


INPUT_FILES = ("manifest.json", "genes.parquet", "columns.parquet", "blocks.npz")
#: item 124, read when both are present (and then part of the version): the n of every gene, the RNA-seq views
#: for every gene
OPTIONAL_INPUT_FILES = ("gene_counts.parquet", "rna_all_genes.npz")
#: item 125, read when both are present: every MS re-search project and chromatin column, by view
CHOICE_INPUT_FILES = ("choice_columns.parquet", "choice_columns.npz")


def inputs_version(directory: str) -> str:
    """sha256 over the export files: a new export (new release) gives a new version, so old cache entries are
    simply not hit."""
    h = hashlib.sha256()
    names = INPUT_FILES + (OPTIONAL_INPUT_FILES if all(os.path.exists(os.path.join(directory, f))
                                                       for f in OPTIONAL_INPUT_FILES) else ())
    names += CHOICE_INPUT_FILES if all(os.path.exists(os.path.join(directory, f)) for f in CHOICE_INPUT_FILES) else ()
    for name in names:
        h.update(name.encode() + b"\0")
        with open(os.path.join(directory, name), "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
    return h.hexdigest()


# ============================================================================================ spec
def _number(name, x, kind, lo, hi, hint=""):
    if kind == "auto_or_int":
        if x == "auto":
            return x
        kind = int
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise SpecError(f"{name} must be a number, got {x!r}")
    if kind is int:
        if float(x) != int(x):
            raise SpecError(f"{name} must be a whole number, got {x!r}")
        x = int(x)
    else:
        x = float(x)
        if not math.isfinite(x):
            raise SpecError(f"{name} must be finite")
    if not lo <= x <= hi:
        raise SpecError(f"{name} must be between {lo} and {hi}{hint}, got {x}")
    return x


def validate(spec: dict, inputs: LiveInputs) -> dict:
    """The complete spec (defaults filled in) or SpecError naming the first problem. Rejects unknown keys,
    keys that do not apply to the chosen algorithm or map, unknown views, studies and methods, and values out
    of range."""
    if not isinstance(spec, dict):
        raise SpecError("the spec must be a JSON object")
    algorithm = spec.get("algorithm", PAPER_SPEC["algorithm"])
    if algorithm not in ALGORITHMS:
        raise SpecError(f"unknown algorithm {algorithm!r}; choose from {', '.join(ALGORITHMS)}")
    allowed = COMMON_KEYS | (GRAPH_KEYS if algorithm in GRAPH_ALGORITHMS else HDBSCAN_KEYS)
    unknown = sorted(set(spec) - allowed)
    if unknown:
        raise SpecError(f"unknown or inapplicable keys for {algorithm}: {', '.join(unknown)}")
    out = {"algorithm": algorithm}
    # views
    views = spec.get("views", "all")
    available = inputs.view_names
    if views == "all":
        out["views"] = "all"
    elif isinstance(views, list) and views and all(isinstance(v, str) for v in views):
        kinds = {"transcript"} if any(v.startswith("rna_") for v in available) else set()
        bad = sorted(set(views) - set(available) - kinds)
        if bad:
            raise SpecError(f"unknown views: {', '.join(bad)}; available: {', '.join(available)}")
        if len(set(views)) != len(views):
            raise SpecError("views are listed twice")
        out["views"] = [v for v in available if v in views] + sorted(set(views) & kinds - set(available))
    else:
        raise SpecError('views must be "all" or a non-empty list of view names')
    # studies
    ex = spec.get("exclude_studies", [])
    if not isinstance(ex, list) or not all(isinstance(s, str) for s in ex):
        raise SpecError("exclude_studies must be a list of study ids")
    bad = sorted(set(ex) - set(inputs.columns["study"]))
    if bad:
        raise SpecError(f"unknown studies: {', '.join(bad[:10])}")
    out["exclude_studies"] = sorted(set(ex))
    # weights
    w = spec.get("weights", {})
    if not isinstance(w, dict):
        raise SpecError("weights must be an object {view: weight}")
    bad = sorted(set(w) - set(available))
    if bad:
        raise SpecError(f"weights name unknown views: {', '.join(bad)}")
    out["weights"] = {v: _number(f"weights.{v}", x, float, 0.0, MAX_WEIGHT) for v, x in sorted(w.items())}
    # profile
    for key in ("feature_step", "map_feature_step"):
        default = PAPER_SPEC[key] if key == "feature_step" else None
        step = spec.get(key, default)
        if step is None:
            continue
        if step not in FEATURE_STEPS:
            raise SpecError(f"unknown {key} {step!r}; choose from {', '.join(FEATURE_STEPS)}")
        out[key] = step
    out.setdefault("map_feature_step", out["feature_step"])
    # clustering
    if algorithm in GRAPH_ALGORITHMS:
        d = GRAPH_DEFAULTS[algorithm]
        out["k"] = _number("k", spec.get("k", d["k"]), int, 2, 100)
        out["resolution"] = _number("resolution", spec.get("resolution", d["resolution"]), float, 1e-6, 100.0)
        c = spec.get("consensus", PAPER_SPEC["consensus"])
        out["consensus"] = (EXACT_CONSENSUS if isinstance(c, int) and not isinstance(c, bool) and c == EXACT_CONSENSUS
                            else _number("consensus", c, int, 1, MAX_CONSENSUS, f" (or exactly {EXACT_CONSENSUS}, the "
                                         "exact re-cluster)"))
        out["seed"] = _number("seed", spec.get("seed", 0), int, 0, 2 ** 31 - 1)
    else:
        out["min_cluster_size"] = _number("min_cluster_size", spec.get("min_cluster_size",
                                                                       HDBSCAN_DEFAULTS["min_cluster_size"]), int, 2, 1000)
        out["min_samples"] = _number("min_samples", spec.get("min_samples", HDBSCAN_DEFAULTS["min_samples"]),
                                     int, 0, 200)
    # map
    method = spec.get("map_method", "none")
    if method not in MAP_PARAMS:
        raise SpecError(f"unknown map_method {method!r}; choose from {', '.join(MAP_PARAMS)}")
    params = spec.get("map_params", {})
    if not isinstance(params, dict):
        raise SpecError("map_params must be an object")
    bad = sorted(set(params) - set(MAP_PARAMS[method]))
    if bad:
        raise SpecError(f"unknown map_params for {method}: {', '.join(bad)}")
    out["map_method"] = method
    out["map_params"] = {p: _number(f"map_params.{p}", params.get(p, dflt), kind, lo, hi)
                         for p, (kind, lo, hi, dflt) in MAP_PARAMS[method].items()}
    out["knn"] = _number("knn", spec.get("knn", PAPER_SPEC["knn"]), int, 0, MAX_KNN)
    # gene thresholds of the RNA-seq views (item 124): kept only where they differ from the export defaults
    given = {k: _number(k, spec[k], *GENE_THRESHOLD_KEYS[k]) for k in GENE_THRESHOLD_KEYS if k in spec}
    if given:
        default = inputs.gene_thresholds()
        given = {k: x for k, x in given.items() if x != default[k]}
        if given and inputs.gene_stats is None:
            raise SpecError("this export has no per-gene counts (gene_counts.parquet): gene thresholds cannot be set")
        out.update(given)
    # MS projects and chromatin columns (item 125): kept only where they differ from the defaults
    try:
        choice = CC_choose({k: spec[k] for k in CHOICE_KEYS if k in spec})
    except ValueError as error:
        raise SpecError(str(error)) from None
    if choice and not inputs.choice_mats:
        raise SpecError("this export has no choice_columns files: MS project and chromatin choices cannot be set")
    out.update(choice)
    return out


def CC_choose(choice: dict) -> dict:
    """The validated non-default MS / chromatin column choice of a spec (`column_choices.choose`)."""
    from . import column_choices as CC
    return CC.choose(choice)


def choice_block(name: str, A: np.ndarray, m: np.ndarray, spec: dict, inputs: "LiveInputs") -> np.ndarray:
    """View `name` with its MS / chromatin columns replaced by the ones the spec chooses (item 125): the view's
    other columns as they are, then the chosen columns from the every-column export, minus excluded studies."""
    from . import column_choices as CC
    ms, ch = CC.columns({k: spec[k] for k in CHOICE_KEYS if k in spec})
    managed = set(inputs.choice_columns["column"])
    cols = inputs.columns.loc[inputs.columns["view"] == name, "column"].to_numpy()[m]
    base = np.array([c not in managed for c in cols], bool)
    cc = inputs.choice_columns[inputs.choice_columns["view"] == name].reset_index(drop=True)
    take = (cc["column"].isin(set(ms) | set(ch)) & ~cc["study"].isin(spec.get("exclude_studies", []))).to_numpy()
    return np.hstack([A[:, base], inputs.choice_mats[name][:, take]])


def _canon(x):
    if isinstance(x, dict):
        return {str(k): _canon(v) for k, v in sorted(x.items())}
    if isinstance(x, (list, tuple)):
        return [_canon(v) for v in x]
    if isinstance(x, bool) or x is None or isinstance(x, str):
        return x
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        f = float(f"{float(x):.12g}")
        return int(f) if f.is_integer() and abs(f) < 2 ** 53 else f
    raise TypeError(f"cannot canonicalise {type(x).__name__}")


def canonical_spec(spec: dict) -> str:
    """The validated spec as canonical JSON: sorted keys, sorted view and study lists, numbers normalised
    (12 significant digits; a whole float equals the integer)."""
    s = dict(spec)
    if isinstance(s.get("views"), list):
        s["views"] = sorted(s["views"])
    if isinstance(s.get("exclude_studies"), list):
        s["exclude_studies"] = sorted(s["exclude_studies"])
    return json.dumps(_canon(s), sort_keys=True, separators=(",", ":"))


def spec_key(spec: dict, version: str = "") -> str:
    """Result cache key: sha256 of the canonical validated spec and the inputs version (`inputs_version`)."""
    return hashlib.sha256((canonical_spec(spec) + "|" + version).encode()).hexdigest()


# ============================================================================================ result cache
def encode_result(result: dict) -> bytes:
    """A result as gzipped compact JSON (what the cache stores and the service sends)."""
    import gzip
    return gzip.compress(json.dumps(result, separators=(",", ":")).encode(), compresslevel=6, mtime=0)


def decode_result(blob: bytes) -> dict:
    """A result from its gzipped JSON (the inverse of `encode_result`)."""
    import gzip
    return json.loads(gzip.decompress(blob))


class ResultCache:
    """Cache interface: get(key) -> gzipped result bytes or None; put(key, blob, record) stores it, `record` is
    the index line (spec, key, created, runtime). Subclasses: `DirCache` (a local folder, the desktop app),
    `LRUCache` (memory, in front of another cache); the Space adds a Hugging Face dataset store."""

    def get(self, key: str):
        """The gzipped result stored under `key`, or None."""
        raise NotImplementedError

    def put(self, key: str, blob: bytes, record: dict) -> None:
        """Store a gzipped result under `key`, with its index line `record`."""
        raise NotImplementedError


class DirCache(ResultCache):
    """results/<key>.json.gz and index.jsonl in a folder (the layout of the Hugging Face cache dataset)."""

    def __init__(self, root: str):
        self.root = root
        os.makedirs(os.path.join(root, "results"), exist_ok=True)

    def path(self, key):
        """The file of a cache key (refuses anything that is not a 64-character hex key)."""
        if not all(c in "0123456789abcdef" for c in key) or len(key) != 64:
            raise ValueError("not a cache key")
        return os.path.join(self.root, "results", key + ".json.gz")

    def get(self, key):
        """The stored gzipped result, or None."""
        p = self.path(key)
        if not os.path.exists(p):
            return None
        with open(p, "rb") as fh:
            return fh.read()

    def put(self, key, blob, record):
        """Write the result atomically and append its index line."""
        p = self.path(key)
        tmp = p + ".tmp"
        with open(tmp, "wb") as fh:
            fh.write(blob)
        os.replace(tmp, p)
        with open(os.path.join(self.root, "index.jsonl"), "a") as fh:
            fh.write(json.dumps(record, sort_keys=True) + "\n")


class LRUCache(ResultCache):
    """In-memory LRU of up to `size` results in front of an optional `backing` cache."""

    def __init__(self, size: int = 64, backing: ResultCache | None = None):
        from collections import OrderedDict
        self.size, self.backing, self.items = size, backing, OrderedDict()

    def _keep(self, key, blob):
        self.items[key] = blob
        self.items.move_to_end(key)
        while len(self.items) > self.size:
            self.items.popitem(last=False)

    def get(self, key):
        """From memory, else from the backing cache (then kept in memory)."""
        if key in self.items:
            self.items.move_to_end(key)
            return self.items[key]
        blob = self.backing.get(key) if self.backing else None
        if blob is not None:
            self._keep(key, blob)
        return blob

    def put(self, key, blob, record):
        """Keep in memory and store in the backing cache."""
        self._keep(key, blob)
        if self.backing:
            self.backing.put(key, blob, record)


def index_record(result: dict) -> dict:
    """The index.jsonl line of a result."""
    m = result["meta"]
    return {"key": m["cache_key"], "spec": m["spec"], "inputs_version": m["inputs"]["version"],
            "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "runtime_s": m["runtime_s"]["total"]}


def cached_compute(spec: dict, inputs: "LiveInputs", cache: ResultCache, log=None, cancel=None) -> tuple:
    """(gzipped result, cached?) for a spec: the stored result when the key is known, else `compute` and store.
    The spec is validated first, so an invalid request never reaches the cache; a cancelled compute stores
    nothing."""
    s = validate(spec, inputs)
    key = spec_key(s, inputs.version)
    blob = cache.get(key)
    if blob is not None:
        return blob, True
    result = compute(s, inputs, log=log, cancel=cancel)
    blob = encode_result(result)
    cache.put(key, blob, index_record(result))
    return blob, False


def available_algorithms() -> list:
    """The clustering algorithms whose library this environment has."""
    import importlib.util
    return [a for a in ALGORITHMS if a not in OPTIONAL_ALGORITHMS or
            importlib.util.find_spec(OPTIONAL_ALGORITHMS[a]) is not None]


def available_map_methods() -> list:
    """The map methods whose library this environment has."""
    import importlib.util
    return [m for m, mod in MAP_MODULES.items() if mod is None or importlib.util.find_spec(mod) is not None]


# ============================================================================================ compute
def profile(spec: dict, inputs: LiveInputs):
    """The chosen views and studies prepared and weighted as `cluster_all._prepare` does.

    Returns (blocks, weights, rows, {feature step: genes(rows) x components}, columns used per view)."""
    keep = ~inputs.columns["study"].isin(spec["exclude_studies"]).to_numpy()
    thresholds = any(k in spec for k in GENE_THRESHOLD_KEYS)
    gene_keep = inputs.gene_keep(spec)[0] if thresholds else None
    choices = any(k in spec for k in CHOICE_KEYS)
    table_views, extras, ncols = {}, {}, {}
    frames = {}
    for v in inputs.views:
        name = v["name"]
        m = keep[(inputs.columns["view"] == name).to_numpy()]
        if not m.any():
            continue
        A = inputs.mats[name][:, m]
        if choices and name in inputs.choice_mats:
            A = choice_block(name, A, m, spec, inputs)
            if A.shape[1] == 0:
                continue
        if thresholds and name in THRESHOLD_VIEWS:
            # every gene's values where exported, then only the genes the thresholds keep
            A = (inputs.rna_all[name][:, m] if name in inputs.rna_all else A).copy()
            A[~gene_keep] = np.nan
        ncols[name] = int(A.shape[1])
        if v["mode"] == "table":
            cols = [f"{name}::{j}" for j in range(A.shape[1])]
            frames[name] = pd.DataFrame(A.astype(float), columns=cols)
            table_views[name] = cols
        else:
            sc = inputs.columns.loc[inputs.columns["view"] == name, "scale"].to_numpy(float)[m]
            scale = None if np.isnan(sc).all() else sc
            X = CA.ExtraView(A.astype(float), scale, bool(v["fill"])) if (v["fill"] or scale is not None) else \
                A.astype(float)
            if CA._covered(X) >= CA.MIN_GENES:
                extras[name] = X
    available = [v for v in inputs.view_names if v in table_views or v in extras]
    try:
        chosen = CA.choose_views(available, spec["views"])
    except ValueError as error:
        raise SpecError(str(error)) from None
    w = {v["name"]: float(v["weight"]) for v in inputs.views}
    w.update(spec["weights"])
    w = {v: w[v] for v in chosen}
    if not any(x > 0 for x in w.values()):
        raise SpecError("no information left: every chosen view has weight 0 or no columns after the exclusions")
    nodes = pd.concat([frames[v] for v in chosen if v in table_views], axis=1) if any(
        v in table_views for v in chosen) else pd.DataFrame(index=range(len(inputs.genes)))
    blocks = CA.view_blocks(nodes, {v: table_views[v] for v in chosen if v in table_views},
                            {v: extras[v] for v in chosen if v in extras})
    blocks = {v: blocks[v] for v in chosen}                   # profile order = export order, as the paper
    X, rows = CS.weighted_blocks(blocks, w)
    if len(rows) < MIN_PLACED:
        raise SpecError(f"only {len(rows)} genes are covered by the chosen information (need {MIN_PLACED})")
    if X.shape[1] <= 2:
        raise SpecError("the chosen information has too few columns to build a profile")
    steps, _evr = CS.profile_inputs(X)
    # the profile in float64 exactly as cluster_all clusters it (profile_inputs keeps float32), under the
    # step name the current defaults produce: no PCA since 2026-12-31, the whitened PCA before that.
    E, rows_e = CA.embed(blocks, w)
    if not np.array_equal(rows_e, rows):
        raise AssertionError("cluster_all.embed and cluster_search.weighted_blocks cover different genes")
    steps[DEFAULT_FEATURE_STEP] = E
    return blocks, w, rows, steps, {v: ncols[v] for v in chosen}


def rna_gene_filter(spec: dict, inputs: LiveInputs) -> dict | None:
    """How many genes the RNA-seq views took under the spec gene thresholds (`LiveInputs.gene_keep`); None when
    the export has no per-gene counts."""
    if inputs.gene_stats is None:
        return None
    return inputs.gene_keep(spec)[1]


def _rescale(Y: np.ndarray) -> np.ndarray:
    """2-D map to 0-1000 on the longer axis, aspect kept, centred."""
    lo, hi = Y.min(axis=0), Y.max(axis=0)
    span = float(max((hi - lo).max(), 1e-12))
    Z = (Y - lo) / span * 1000.0
    Z += (1000.0 - Z.max(axis=0)) / 2.0
    return Z


def neighbours(F: np.ndarray, k: int) -> tuple:
    """(indices into F's rows, cosine similarities) of each row's k nearest other rows."""
    from sklearn.neighbors import NearestNeighbors
    k = min(k, len(F) - 1)
    dist, ind = NearestNeighbors(n_neighbors=k + 1, metric="cosine").fit(F).kneighbors(F)
    out_i = np.empty((len(F), k), int)
    out_s = np.empty((len(F), k), float)
    for r in range(len(F)):                                   # drop the gene itself (ties may move it)
        sel = [j for j in range(k + 1) if ind[r, j] != r][:k]
        out_i[r], out_s[r] = ind[r, sel], 1.0 - dist[r, sel]
    return out_i, out_s


def run_label(spec: dict) -> str:
    """What a re-cluster is called on the page: quick (QUICK_CONSENSUS seeds), exact (EXACT_CONSENSUS, the seed count
    of the page default) or a re-cluster with its seed count; a method without seed runs is just a re-cluster."""
    c = spec.get("consensus")
    if c is None or spec.get("algorithm") == "hdbscan":
        return "re-cluster"
    if c == EXACT_CONSENSUS:
        return f"exact re-cluster ({EXACT_CONSENSUS} seeds)"
    if c == QUICK_CONSENSUS:
        return f"quick re-cluster ({QUICK_CONSENSUS} seeds)"
    return f"re-cluster ({c} seed{'s' if c != 1 else ''})"


def compute(spec: dict, inputs: LiveInputs, log=None, cancel=None) -> dict:
    """Clusters, map and nearest neighbours of the spec on the exported inputs (see the module docstring).

    `cancel`: an optional callable; when it returns True, `Cancelled` is raised before the next step (profile,
    clustering, map, neighbours), so the desktop app can stop a run it no longer wants."""
    log = log or (lambda *_a: None)
    t = {"start": time.time()}
    spec = validate(spec, inputs)
    _check(cancel, "the profile")
    log("step 1 of 4: preparing the profile")
    blocks, w, rows, steps, ncols = profile(spec, inputs)
    t["profile"] = time.time()
    _check(cancel, "the clustering")
    F = steps[spec["feature_step"]].astype(np.float64)
    n = len(inputs.genes)
    log(f"step 2 of 4: clustering {len(rows)} genes on {F.shape[1]} components ({spec['feature_step']})")
    if spec["algorithm"] not in available_algorithms():
        raise SpecError(f"{spec['algorithm']} is not installed here; available: {', '.join(available_algorithms())}")
    if spec["algorithm"] == "infomap":
        A = CA.knn_graph(F, min(spec["k"], len(F) - 1))
        part_r = CA.consensus_of_runs([CS.infomap(A, spec["resolution"], spec["seed"] + 97 * b)
                                       for b in range(spec["consensus"])])
    elif spec["algorithm"] in GRAPH_ALGORITHMS:
        every = max(1, spec["consensus"] // 20)            # ~20 progress lines, and a stop check after every run

        def on_run(done, total):
            _check(cancel, "the clustering")
            if total > 1 and (done % every == 0 or done == total):
                log(f"step 2 of 4: clustering, seed run {done} of {total} ({100 * done // total} %)")
        part_r, _conf, _coh = CA.consensus_partition(F, spec["k"], spec["resolution"], spec["consensus"], spec["seed"],
                                                     spec["algorithm"], on_run=on_run)
    else:
        Fn = F / np.linalg.norm(F, axis=1, keepdims=True)
        part_r = CS.hdbscan_partition(Fn, spec["min_cluster_size"], spec["min_samples"])
    part = np.full(n, -1, int)
    part[rows] = part_r
    t["cluster"] = time.time()
    _check(cancel, "the map")
    x = y = None
    if spec["map_method"] != "none":
        log(f"step 3 of 4: {spec['map_method']} map")
        if spec["map_method"] not in available_map_methods():
            raise SpecError(f"map method {spec['map_method']} is not installed here; available: "
                            f"{', '.join(available_map_methods())}")
        M = steps[spec["map_feature_step"]].astype(np.float64)
        params = dict(spec["map_params"])
        Y = _rescale(np.asarray(CS.embed_map(M, spec["map_method"], params), float))
        x, y = [None] * n, [None] * n
        for r, (a, b) in zip(rows, Y):
            x[int(r)], y[int(r)] = round(float(a), 2), round(float(b), 2)
    t["map"] = time.time()
    _check(cancel, "the neighbours")
    knn = [[] for _ in range(n)]
    if spec["knn"] > 0:
        log("step 4 of 4: nearest neighbours")
        ind, sim = neighbours(F, spec["knn"])
        for r, (ii, ss) in enumerate(zip(ind, sim)):
            knn[int(rows[r])] = [[int(rows[j]), round(float(s), 4)] for j, s in zip(ii, ss)]
    t["knn"] = time.time()
    placed = part >= 0
    meta = {"spec": spec, "cache_key": spec_key(spec, inputs.version), "run_label": run_label(spec), "genes": int(n), "genes_placed": int(placed.sum()),
            "genes_profiled": int(len(rows)), "clusters": int(len(np.unique(part[placed]))),
            "components": int(F.shape[1]), "rna_gene_filter": rna_gene_filter(spec, inputs), "views_used": {v: {"columns": ncols[v], "weight": w[v]} for v in w},
            "runtime_s": {"profile": round(t["profile"] - t["start"], 2), "cluster": round(t["cluster"] - t["profile"], 2),
                          "map": round(t["map"] - t["cluster"], 2), "knn": round(t["knn"] - t["map"], 2),
                          "total": round(t["knn"] - t["start"], 2)},
            "inputs": {"version": inputs.version, "source_commit": inputs.manifest.get("source_commit", ""),
                       "created": inputs.manifest.get("created", "")}}
    return {"partition": part.tolist(), "map": None if x is None else {"x": x, "y": y}, "knn": knn, "meta": meta}
