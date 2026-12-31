"""Your own analyses of the network page: a request turned into a live-compute spec, the result put in the page
order, and saved to / opened from disk (instruction 130).

The ParaScape app shows the website network page (`parascape.network_page`) and lets the user compute ANY
clustering and map, on any kinds of data, studies and Data quality exclusions, on their own computer. The
computing is `parascape.live_compute` (the same code as the web compute service); this module is only the
translation either side of it, kept free of Qt so it can be tested on its own:

  request -> spec   :func:`build_spec`: the page tick boxes (`live_compute.site_view_spec`), the studies left out
                    by hand plus those the Data quality settings leave out, the method and its settings; checked
                    by `live_compute.validate`
  result -> page    :func:`to_page`: partition, map and nearest neighbours re-indexed from the export gene order
                    to the page gene order, in the page formats (clusterings/*.json.gz {meta, cl, names}, maps
                    {x, y}, profile_knn {k, input, nn})
  save / open       :func:`save`, :func:`load`, :func:`listing`: one gzipped JSON file per analysis
                    (``*.parascape.json.gz``) holding the settings, the data selection, the result and the gene
                    ids it is ordered by, so it reopens on a later page with the genes matched by id.
"""
from __future__ import annotations

import datetime
import gzip
import json
import os
import re
import uuid

from . import live_compute as LC

FORMAT = "parascape-analysis/1"
SUFFIX = ".parascape.json.gz"
#: display names, as the page's precomputed clusterings name them
ALGORITHM_NAMES = {"leiden_cpm": "Leiden (CPM)", "leiden": "Leiden (modularity)", "louvain": "Louvain",
                   "hdbscan": "HDBSCAN", "infomap": "Infomap"}
FEATURE_NAMES = {"e_features": "every column (no PCA)",
                 "a_whitened424": "PCA 99 %, whitened", "b_pca99": "PCA 99 %", "d_top50": "first 50 PCs",
                 "d_top50w": "first 50 PCs, whitened"}


def default_folder() -> str:
    """Where analyses are saved unless the user chooses another place."""
    return os.path.join(os.path.expanduser("~"), "Documents", "ParaScape analyses")


# ============================================================================================ request -> spec
def build_spec(request: dict, inputs: "LC.LiveInputs") -> tuple:
    """(validated spec, notes) for a page request.

    `request`: {"spec": method and settings (live_compute keys), "ticks": the kinds of data ticked (page view
    names), "exclude_studies": studies left out by hand, "quality": {"studies": studies the Data quality
    settings leave out}}. Studies the export does not hold are ignored and counted in the notes. Raises
    `live_compute.SpecError` for an invalid request."""
    if not isinstance(request, dict):
        raise LC.SpecError("the request must be an object")
    spec = dict(request.get("spec") or {})
    for key in ("views", "weights", "exclude_studies"):
        spec.pop(key, None)
    notes = []
    ticks = request.get("ticks")
    if ticks is not None:
        spec.update(LC.site_view_spec(list(ticks), inputs.views))
    known = set(inputs.columns["study"])
    by_hand = {str(s) for s in request.get("exclude_studies") or []}
    quality = {str(s) for s in (request.get("quality") or {}).get("studies") or []}
    unknown = (by_hand | quality) - known
    if unknown:
        notes.append(f"{len(unknown)} studies named are not in the local inputs and were ignored")
    spec["exclude_studies"] = sorted((by_hand | quality) & known)
    if quality & known:
        notes.append(f"{len(quality & known)} studies left out by the Data quality settings")
    return LC.validate(spec, inputs), notes


def summary(spec: dict, meta: dict | None = None) -> str:
    """One line saying what an analysis is: method, settings, data left out and what came out."""
    alg = spec.get("algorithm", "")
    words = [LC.run_label(spec).capitalize(), ALGORITHM_NAMES.get(alg, alg)]
    if "k" in spec:
        words.append(f"k {spec['k']}, resolution {spec['resolution']:g}")
    if "min_cluster_size" in spec:
        words.append(f"smallest cluster {spec['min_cluster_size']}")
    words.append(FEATURE_NAMES.get(spec.get("feature_step", ""), spec.get("feature_step", "")))
    if spec.get("views", "all") != "all":
        words.append(f"{len(spec['views'])} views")
    if spec.get("exclude_studies"):
        words.append(f"{len(spec['exclude_studies'])} studies left out")
    if meta:
        words.append(f"{meta.get('clusters', 0):,} clusters of {meta.get('genes_placed', 0):,} genes")
    return ", ".join(w for w in words if w)


def map_summary(spec: dict) -> str:
    """One line naming the map of an analysis."""
    if spec.get("map_method", "none") == "none":
        return ""
    params = ", ".join(f"{k} {v}" for k, v in sorted((spec.get("map_params") or {}).items()))
    step = FEATURE_NAMES.get(spec.get("map_feature_step", ""), spec.get("map_feature_step", ""))
    return f"{spec['map_method']}" + (f" ({params})" if params else "") + (f" on {step}" if step else "")


# ============================================================================================ result -> page
def to_page(result: dict, export_genes, page_ids) -> dict:
    """The live-compute result in the page order and formats: {"clustering", "map", "knn", "unmatched"}.

    Genes of the page that the export does not hold are unplaced (-1, no map position, no neighbours)."""
    at = {str(g): i for i, g in enumerate(page_ids)}
    pos = [at.get(str(g), -1) for g in export_genes]
    n = len(page_ids)
    cl = [-1] * n
    for e, p in enumerate(pos):
        if p >= 0:
            cl[p] = int(result["partition"][e])
    names = {str(k): f"cluster {k}" for k in sorted({c for c in cl if c >= 0})}
    clustering = {"meta": {k: v for k, v in result["meta"].items() if k != "spec"}, "cl": cl, "names": names}
    m = None
    if result.get("map"):
        x, y = [None] * n, [None] * n
        for e, p in enumerate(pos):
            if p >= 0:
                x[p], y[p] = result["map"]["x"][e], result["map"]["y"][e]
        m = {"x": x, "y": y}
    knn = None
    if any(result.get("knn") or []):
        nn = [[] for _ in range(n)]
        for e, p in enumerate(pos):
            if p >= 0:
                nn[p] = [[pos[j], s] for j, s in result["knn"][e] if pos[j] >= 0]
        k = max(len(r) for r in result["knn"])
        step = result["meta"]["spec"].get("feature_step", "")
        knn = {"k": k, "input": f"{FEATURE_NAMES.get(step, step)}, cosine (computed on this computer)", "nn": nn}
    return {"clustering": clustering, "map": m, "knn": knn, "unmatched": int(sum(p < 0 for p in pos))}


def record(organism: str, name: str, spec: dict, request: dict, result: dict, export_genes, page_ids,
           notes=()) -> dict:
    """An analysis as the page loads it and as it is saved: settings, data selection, result, gene ids."""
    placed = to_page(result, export_genes, page_ids)
    meta = result["meta"]
    selection = {"ticks": list(request.get("ticks") or []),
                 "exclude_studies": sorted({str(s) for s in request.get("exclude_studies") or []}),
                 "quality": request.get("quality") or {}}
    return {"format": FORMAT, "id": uuid.uuid4().hex[:12], "name": str(name or summary(spec))[:120],
            "organism": organism, "created": datetime.datetime.now().isoformat(timespec="seconds"),
            "spec": spec, "selection": selection, "notes": list(notes),
            "summary": summary(spec, meta), "map_summary": map_summary(spec), "run_label": LC.run_label(spec),
            "inputs": meta.get("inputs", {}), "runtime_s": meta.get("runtime_s", {}),
            "genes": [str(g) for g in page_ids], **{k: placed[k] for k in ("clustering", "map", "knn")}}


# ============================================================================================ disk
def _slug(name: str) -> str:
    s = re.sub(r"[^A-Za-z0-9._ -]+", "", name).strip().replace(" ", "_")
    return (s or "analysis")[:80]


def save(rec: dict, path: str | None = None, folder: str | None = None) -> str:
    """Write an analysis; returns the file. Without `path`, a file named after the analysis in `folder`
    (default :func:`default_folder`); an existing file of ANOTHER analysis is never overwritten."""
    rec = {k: v for k, v in rec.items() if k != "path"}
    if path is None:
        folder = folder or default_folder()
        os.makedirs(folder, exist_ok=True)
        base = os.path.join(folder, _slug(rec["name"]))
        path, i = base + SUFFIX, 2
        while os.path.exists(path) and _peek(path).get("id") != rec["id"]:
            path, i = f"{base}_{i}{SUFFIX}", i + 1
    elif not path.endswith(SUFFIX):
        path += SUFFIX
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".part"
    with gzip.open(tmp, "wt", encoding="utf-8") as fh:
        json.dump(rec, fh, separators=(",", ":"))
    os.replace(tmp, path)
    return path


def _peek(path: str) -> dict:
    try:
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def _remap(rec: dict, page_ids) -> dict:
    """An analysis saved against another gene order, matched to `page_ids` by gene id."""
    old = rec.get("genes") or []
    if list(old) == [str(g) for g in page_ids]:
        return rec
    at = {str(g): i for i, g in enumerate(page_ids)}
    pos = [at.get(str(g), -1) for g in old]
    n = len(page_ids)
    cl = [-1] * n
    for o, p in enumerate(pos):
        if p >= 0:
            cl[p] = rec["clustering"]["cl"][o]
    rec["clustering"]["cl"] = cl
    if rec.get("map"):
        x, y = [None] * n, [None] * n
        for o, p in enumerate(pos):
            if p >= 0:
                x[p], y[p] = rec["map"]["x"][o], rec["map"]["y"][o]
        rec["map"] = {"x": x, "y": y}
    if rec.get("knn"):
        nn = [[] for _ in range(n)]
        for o, p in enumerate(pos):
            if p >= 0:
                nn[p] = [[pos[j], s] for j, s in rec["knn"]["nn"][o] if pos[j] >= 0]
        rec["knn"]["nn"] = nn
    lost = sum(p < 0 for p in pos)
    rec.setdefault("notes", []).append(f"saved with another gene table: matched by gene id ({lost} genes not on this page)")
    rec["genes"] = [str(g) for g in page_ids]
    return rec


def load(path: str, page_ids=None, organism: str | None = None) -> dict:
    """Read an analysis (matched to `page_ids` when given). Raises ValueError for a file that is not one, or
    is of another organism than `organism`."""
    rec = _peek(path)
    if rec.get("format") != FORMAT:
        raise ValueError(f"{os.path.basename(path)} is not a saved ParaScape analysis")
    if organism and rec.get("organism") != organism:
        raise ValueError(f"{os.path.basename(path)} is an analysis of another organism ({rec.get('organism')})")
    if page_ids is not None:
        rec = _remap(rec, page_ids)
    rec["path"] = os.path.abspath(path)
    return rec


def listing(folder: str | None = None, organism: str | None = None) -> list:
    """The analyses in `folder`, newest first: [{"path", "name", "when", "summary", "organism"}]."""
    folder = folder or default_folder()
    out = []
    if not os.path.isdir(folder):
        return out
    for f in os.listdir(folder):
        if not f.endswith(SUFFIX):
            continue
        rec = _peek(os.path.join(folder, f))
        if rec.get("format") != FORMAT or (organism and rec.get("organism") != organism):
            continue
        out.append({"path": os.path.join(folder, f), "name": rec.get("name", f), "created": rec.get("created", ""),
                    "when": rec.get("created", "").replace("T", " ")[:16], "summary": rec.get("summary", ""),
                    "organism": rec.get("organism", "")})
    return sorted(out, key=lambda r: r["created"], reverse=True)
