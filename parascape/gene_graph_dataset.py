"""The T. gondii gene network as one machine-learning dataset: genes, feature views, typed edges, labels.

Ledger item 136 (Einar 2026-12-11): "I want to test using a graph transformer to learn the toxoplasma gene
network so it can do inference". Every learner of that benchmark (Infer, label propagation, boosted trees,
logistic regression, ESM-2 / structure alone, the graph transformer) reads THIS module, so they see the same
genes, the same features, the same edges, the same labels and the same splits.

What is in a `GeneGraph`:

* nodes: the 8,140 T. gondii ME49 genes of the node table, in its order;
* features: every block of the Infer benchmark (`label_benchmark.build_inputs`, the "all combined | RNA vs
  control" configuration that Infer reports), one column per measured value, missing values kept as NaN
  (nothing is imputed here; a learner decides). Every column carries its view, its dataset and the year
  that dataset was published (for the dated-forward test);
* edges: the 13 edge layers of the graph (`edge_layers`), typed, never merged, each with the year of its
  data and what it was built from;
* labels: every benchmark label plus the rebuilt host-facing label (evidence-backed negatives), the imaging
  screen and the experimental GO processes, each with its evidence group from `label_catalogue`. Training
  uses the direct-evidence group only (observed in Toxoplasma, or read from Toxoplasma papers); the labels
  copied by orthology are a separate group (item 134) and are never trained or scored together with it;
* circularity: for every label, the feature columns and edge layers that may NOT feed it, with the reason
  (`circular_layers`, `circular_columns`, `allowed`, `leakage_audit`). A layer or column built from a
  label, or from the same experiment as the label, never feeds that label's head.

Splits (`splits`), identical for every learner:

* `family`: five folds of gene families (orthogroups; `infer_benchmark.families`) over the development genes,
  scored out of fold;
* `held-out`: train on the development families, score the untouched 1,626 genes (`infer_benchmark.final_split`);
* `dated-forward`: the E21 protocol at one window: train on literature findings dated before the window,
  score genes first reported at or after it, with every feature and edge layer published at or after the
  window removed (`dated_forward`);
* `shuffled`: the held-out split with the development labels permuted (the floor).

The bundle is written once by `build` + `save` (starplast environment, it reads the package) and read back
by `load` with numpy alone, so the graph model can train in an environment that has PyTorch Geometric.
"""
from __future__ import annotations

import json
import os
import pickle
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import edge_layers as EL
from . import infer_benchmark as IB
from . import label_catalogue as LC

#: the label-benchmark inputs (`label_benchmark.build_inputs`) of the figure-1 run: identical features to Infer
DEFAULT_INPUTS = "/media/carruthers/mnt2/parascape/infer_bench/E22_prov_2026_12_02/run/inputs.pkl"
#: E21 run: PubMed and ENA years already looked up (no network needed to rebuild)
DEFAULT_E21 = "/media/carruthers/mnt2/parascape/infer_bench/E21_2026_12_01/run"
DEFAULT_SITE_LABELS = "/media/carruthers/mnt2/parascape/site_labels"
DEFAULT_OUT = "/media/carruthers/mnt2/parascape/ml136"
#: the Infer configuration (`label_benchmark.PARA_CFG`): every data type plus RNA-seq against controls
RNA_BLOCK = "rna_contrasts"

#: views computed from the genome alone: kept in every dated window (E21 `GENOME_VIEWS` plus the extra views)
GENOME_VIEWS = ("sequence", "structure_computed", "conservation", "domain", "esm", "secondary_structure", "3di")
#: the views that count as "ESM-2 / structure" for the sequence-only arm (d)
ESM_STRUCTURE_VIEWS = ("esm", "structure_computed", "structure_measured", "secondary_structure", "3di")

#: what each edge layer is built from: "genome" (computed from sequence), "literature" (papers, or defined
#: by the absence of a co-mention), "label:<name>" (built from a label), or node columns whose datasets date it
LAYER_SOURCE = {
    "comention": "literature", "comention_ft": "literature",
    "structural_hole": "literature", "unwritten_interaction": "literature",
    "compartment": "label:hyperLOPIT niche",
    "orthogroup": "genome", "domain": "genome", "struct": "genome",
    "coexpression": ("rna108740_",), "cofitness": ("fit_invitro_hff", "fit_invivo_PE", "fit_invivo_lung",
                                                   "fit_invivo_liver", "fit_invivo_spleen", "fit_naive_bmdm",
                                                   "fit_ifng"),
    "cotranslation": ("rpf",), "xlms": ("n_xlink_partners",), "ip_ms": ("n_ipms_partners",),
}
#: a label's type, for reporting per label type
LABEL_TYPE = {
    "hyperLOPIT niche": "location", "compartment (papers)": "location",
    "hyperLOPIT niche (copied by orthology)": "location",
    "enzymatic function (EC class)": "function", "KEGG pathway (copied by orthology)": "function",
    "host-facing (papers)": "host-facing", "effect on host": "host-facing",
    "host-facing (evidence-backed negatives)": "host-facing",
    "interaction module (STRING, measured in Toxoplasma)": "complex / module",
    "interaction module (STRING, copied by orthology)": "complex / module",
    "complex (CORUM human, copied by orthology)": "complex / module",
    "cell-cycle phase": "cell-cycle phase", "imaging phenotype": "phenotype",
}
#: labels whose negative class is the absence of a report, not evidence: positive-unlabelled
PU_LABELS = ("effect on host", "host-facing (papers)")
#: labels that use the hyperLOPIT place (the label is a place, or its negatives come from hyperLOPIT markers)
PLACE_LABELS = ("hyperLOPIT niche", "compartment (papers)", "hyperLOPIT niche (copied by orthology)",
                "host-facing (evidence-backed negatives)", "dated: localisation (9 coarse)")
#: labels read from papers (the literature layers come from the same papers)
PAPER_LABELS = ("compartment (papers)", "host-facing (papers)", "host-facing (evidence-backed negatives)",
                "dated: localisation (9 coarse)", "dated: host-facing")
#: host-facing labels: the per-gene counts of host-proximity assays are near restatements of them
HOST_LABELS = ("effect on host", "host-facing (papers)", "host-facing (evidence-backed negatives)",
               "dated: host-facing")
HOST_COLUMNS = ("n_proximity_partners", "n_host_targets")
#: smallest GO process kept as a binary head (positives)
GO_MIN_DIRECT = 20
GO_MIN_ORTHO = 40
DIRECT = (LC.OBSERVED, LC.PAPERS)
ORTHOLOGY = (LC.COPIED, LC.ORTHOLOGY_PAPERS)
#: E21 coarse compartments of the literature localisations (`scripts/infer_bench/e20_coarse_forward.COARSE`)
COARSE = {"nucleus - chromatin": "nucleus", "nucleus - non-chromatin": "nucleus", "cytosol": "cytosol",
          "mitochondrion - membranes": "mitochondrion", "mitochondrion - soluble": "mitochondrion",
          "rhoptries": "apical secretory", "micronemes": "apical secretory", "dense granules": "apical secretory",
          "apical": "apical secretory", "conoid": "apical secretory", "IMC": "pellicle / PM / IMC",
          "PM - integral": "pellicle / PM / IMC", "PM - peripheral": "pellicle / PM / IMC",
          "basal complex": "pellicle / PM / IMC", "tubulin cytoskeleton": "pellicle / PM / IMC", "ER": "ER",
          "Golgi": "Golgi / vesicles", "endomembrane vesicles": "Golgi / vesicles", "apicoplast": "apicoplast",
          "PVM": "PV / PVM / cyst wall", "PV lumen": "PV / PVM / cyst wall", "cyst wall": "PV / PVM / cyst wall"}
DATED_WINDOW = 2020


@dataclass
class Label:
    """One label: per-gene values (None = unlabelled), kind, evidence group, type and PU flag."""

    y: np.ndarray
    kind: str                 # "categorical" | "binary"
    evidence: str             # a `label_catalogue.EVIDENCE` value
    type: str                 # location / function / host-facing / complex / module / cell-cycle / phenotype
    pu: bool = False          # the negative class is "not reported", not "shown not to be"
    positive: str | None = None   # binary: the positive class

    @property
    def group(self) -> str:
        """`direct` (trained) or `orthology` (kept apart, item 134)."""
        return "direct" if self.evidence in DIRECT else "orthology"

    def classes(self, mask=None) -> list:
        """Classes among labelled genes (in `mask`), most frequent first; binary: [negative, positive]."""
        y = self.y if mask is None else self.y[mask]
        y = y[pd.notna(y)]
        if self.kind == "binary":
            neg = [c for c in pd.unique(y) if c != self.positive]
            return [neg[0] if neg else "other", self.positive]
        return list(pd.Series(y).value_counts().index)


@dataclass
class GeneGraph:
    """Genes, features with their view / dataset / year, typed edges, labels."""

    ids: np.ndarray
    fam: np.ndarray
    fin: np.ndarray
    X: np.ndarray                     # genes x columns, float32, NaN = not measured
    col_view: np.ndarray
    col_name: np.ndarray
    col_year: np.ndarray              # float, NaN = undated; genome views carry 0
    edges: dict                       # layer -> (a, b, w)
    layer_year: dict                  # layer -> year (0 genome, nan literature / undated)
    labels: dict = field(default_factory=dict)
    curated_weights: dict = field(default_factory=dict)   # Infer's view weights (cluster_all_select)
    lit_findings: pd.DataFrame | None = None   # dated literature findings (gene_id, kind, compartment, year)
    study: pd.DataFrame | None = None          # how studied each gene is (`study_table`), for the bias controls

    @property
    def n(self) -> int:
        return len(self.ids)

    @property
    def views(self) -> list:
        return list(pd.unique(self.col_view))

    @property
    def dev(self) -> np.ndarray:
        return ~self.fin

    def view_mask(self, views) -> np.ndarray:
        return np.isin(self.col_view, list(views))


# ============================================================================================ circularity
def circular_layers(name: str) -> dict:
    """{edge layer: reason} of the layers that may not feed label `name`."""
    out = {}
    if name in PLACE_LABELS:
        out["compartment"] = "built from the hyperLOPIT compartment, which is (or supplies negatives of) this label"
    go_experimental = name.startswith("GO: ") and "(copied by orthology)" not in name
    if name.startswith("GO: ") and not go_experimental:
        out["domain"] = "electronic GO (InterPro2GO) is assigned from the same domain matches"
    if name in PAPER_LABELS or go_experimental:
        for layer in ("comention", "comention_ft"):
            out[layer] = "co-mention in the same papers the label is read from"
        for layer in ("structural_hole", "unwritten_interaction"):
            out[layer] = "defined by the absence of a literature co-mention"
    if name == "interaction module (STRING, measured in Toxoplasma)":
        out["ip_ms"] = "the same pulldowns can be in STRING's experiments channel"
        out["unwritten_interaction"] = "merges the IP-MS pulldowns (same experiments as STRING's)"
    if name.startswith("dated: "):
        for layer in ("comention", "comention_ft", "structural_hole", "unwritten_interaction"):
            out.setdefault(layer, "built from literature of every year (would see the future)")
    return out


def circular_columns(name: str, gg: GeneGraph) -> dict:
    """{column: reason} of feature columns that may not feed label `name` (on top of what Infer already drops:
    the place view, lopit, cell-cycle, EC and every label column, `infer_benchmark.exclusions`)."""
    out = {}
    if name in HOST_LABELS or name == "GO: interaction with host":
        for c in HOST_COLUMNS:
            if c in set(gg.col_name):
                out[c] = "count of host-proximity / host-target assays: near a restatement of host-facing"
    if name == "interaction module (STRING, measured in Toxoplasma)" and "n_ipms_partners" in set(gg.col_name):
        out["n_ipms_partners"] = "the same pulldowns can be in STRING's experiments channel"
    return out


def allowed(gg: GeneGraph, name: str) -> tuple:
    """(column mask, edge layers) that may feed label `name`."""
    bad_cols = circular_columns(name, gg)
    bad_layers = circular_layers(name)
    cols = ~np.isin(gg.col_name, list(bad_cols))
    layers = [layer for layer in gg.edges if layer not in bad_layers]
    return cols, layers


def circularity_groups(gg: GeneGraph, names) -> dict:
    """{group key: [labels]}: labels sharing the same allowed columns and layers share one graph pass."""
    groups: dict = {}
    for n in names:
        cols, layers = allowed(gg, n)
        key = (tuple(sorted(circular_columns(n, gg))), tuple(sorted(set(gg.edges) - set(layers))))
        groups.setdefault(key, []).append(n)
    return groups


def leakage_audit(gg: GeneGraph, names=None) -> pd.DataFrame:
    """One row per label: what it may use and what it may not, with reasons.

    Columns: label, group, type, kind, genes labelled, views used (columns), columns left out (with reason),
    edge layers used, edge layers left out (with reason), and Infer's standing exclusion.
    """
    rows = []
    for n in (names or list(gg.labels)):
        lab = gg.labels[n]
        cols, layers = allowed(gg, n)
        used_views = pd.Series(gg.col_view[cols]).value_counts(sort=False)
        rows.append({
            "label": n, "group": lab.group, "evidence": lab.evidence, "type": lab.type, "kind": lab.kind,
            "positive_unlabelled": lab.pu, "genes_labelled": int(pd.notna(lab.y).sum()),
            "views_used": "; ".join(f"{v} ({k})" for v, k in used_views.items()),
            "columns_used": int(cols.sum()),
            "columns_left_out": "; ".join(f"{c}: {r}" for c, r in circular_columns(n, gg).items()) or "none",
            "layers_used": ", ".join(sorted(layers)),
            "layers_left_out": "; ".join(f"{k}: {r}" for k, r in circular_layers(n).items()) or "none",
            "standing_exclusion": ("Infer's benchmark drops, for every label: the place view, every lopit, "
                                   "cell-cycle, EC and label column (infer_benchmark.exclusions)"),
        })
    return pd.DataFrame(rows)


# ============================================================================================ build
def _year_of_citation(text) -> float:
    m = re.findall(r"\b(19[89]\d|20[0-3]\d)\b", str(text or ""))
    return float(m[-1]) if m else np.nan


def column_years(names, views, pubmed_years: dict) -> np.ndarray:
    """Publication year of each column's dataset; genome-computed views 0; unknown NaN."""
    from . import datasets as DS
    out = np.full(len(names), np.nan)
    for i, (c, v) in enumerate(zip(names, views)):
        if v in GENOME_VIEWS:
            out[i] = 0.0
            continue
        try:
            d = DS.provenance(c)
        except Exception:  # noqa: BLE001 - an unknown column is undated, not fatal
            d = None
        if d is None:
            continue
        y = np.nan
        if d.pmid and str(d.pmid) in pubmed_years and pubmed_years[str(d.pmid)]:
            y = float(pubmed_years[str(d.pmid)])
        if not np.isfinite(y):
            y = _year_of_citation(d.citation)
        out[i] = y
    return out


def _block_columns(D: dict, release: str) -> dict:
    """{block name: column names} of the label-benchmark blocks, rebuilt the way `build_inputs` made them."""
    from . import cluster_all as CA
    from . import label_benchmark as LB
    nodes = pd.read_parquet(os.path.join(release, "nodes.parquet"))
    cfg = json.load(open(os.path.join(IB.select_dir(), "final.json")))["chosen"]
    views = CA.feature_views(nodes, set(D["left_out_circular"]), min_cover=cfg["min_cover"])
    out = {}
    for t, (vs, cols, xs) in LB.TYPES.items():
        for v in vs:
            if v in views:
                out[f"{t}:{v}"] = list(views[v])
        if cols:
            out[t] = [c for c in cols if c in nodes and c not in D["left_out_circular"]]
        for x in xs:
            out[f"{t}:{x}"] = None
    out[RNA_BLOCK] = list(D["rna_columns"]["c"])
    return out


def _labels(D: dict, cache: str, release: str, site_labels: str) -> dict:
    from . import host_facing_label as HF
    from . import literature_findings as LF
    ids = pd.Index(np.asarray(D["ids"]).astype(str))
    out = {}
    for name, (y, kind) in D["labels"].items():
        y = np.array([None if (v is None or (isinstance(v, float) and np.isnan(v))) else str(v) for v in y], object)
        pos = None
        if kind == "binary":
            pos = "host-facing"
        out[name] = Label(y, kind, LC.ENTRIES[name]["evidence"], LABEL_TYPE[name], name in PU_LABELS, pos)
    lit = LF.labels(log=lambda *a: None)
    prov = HF.provenance(os.path.join(cache, "information_map"), lit)
    y = HF.label(ids, prov, "union", lit)
    out["host-facing (evidence-backed negatives)"] = Label(
        y, "binary", LC.ENTRIES["host-facing (evidence-backed negatives)"]["evidence"], "host-facing", False,
        HF.POSITIVE)
    nodes = pd.read_parquet(os.path.join(cache, "nodes.parquet"))
    img = nodes["screen_any_phenotype"].astype(object).to_numpy()
    y = np.array([None if v is None or (isinstance(v, float) and np.isnan(v)) else
                  ("defect" if str(v) == "True" else "no defect") for v in img], object)
    out["imaging phenotype"] = Label(y, "binary", LC.OBSERVED, "phenotype", False, "defect")
    for fname, evidence, lo in (("go_process_evidence_long.parquet", LC.OBSERVED, GO_MIN_DIRECT),
                                ("go_process_orthology_long.parquet", LC.COPIED, GO_MIN_ORTHO)):
        path = os.path.join(site_labels, fname)
        if not os.path.exists(path):
            continue
        g = pd.read_parquet(path)
        for proc, genes in g.groupby("process")["gene_id"]:
            genes = set(genes.astype(str))
            if len(genes & set(ids)) < lo:
                continue
            y = np.where(ids.isin(genes), "member", "other").astype(object)
            tag = "" if evidence == LC.OBSERVED else " (copied by orthology)"
            out[f"GO: {proc}{tag}"] = Label(y, "binary", evidence, "function", True, "member")
    return out


def build(inputs: str = DEFAULT_INPUTS, cache: str | None = None, release: str | None = None,
          e21: str = DEFAULT_E21, site_labels: str = DEFAULT_SITE_LABELS, log=print) -> GeneGraph:
    """Assemble the dataset from the Infer benchmark inputs, the edge layers and the label sources."""
    cache = cache or IB.cache_dir()
    release = release or IB.release_dir()
    D = pickle.load(open(inputs, "rb"))
    names = _block_columns(D, release)
    from . import label_benchmark as LB
    blocks = [b for t in LB.TYPES for b in D["members"].get(t, [])] + [RNA_BLOCK]
    X, cv, cn = [], [], []
    for b in blocks:
        A = np.asarray(D["blocks"][b], np.float32)
        view = b.split(":")[-1] if ":" in b else b
        cols = names.get(b) or [f"{view}_{j}" for j in range(A.shape[1])]
        if len(cols) != A.shape[1]:
            raise ValueError(f"block {b}: {A.shape[1]} columns but {len(cols)} names")
        X.append(A)
        cv += [view] * A.shape[1]
        cn += list(cols)
    X = np.hstack(X)
    pmy = {}
    if os.path.exists(os.path.join(e21, "pubmed_years.json")):
        pmy = json.load(open(os.path.join(e21, "pubmed_years.json")))
    cv, cn = np.array(cv, object), np.array(cn, object)
    years = column_years(cn, cv, pmy)
    # RNA-seq columns: the study's first public date (E21 looked it up at ENA)
    ri = os.path.join(e21, "inputs.pkl")
    if os.path.exists(ri):
        R = pickle.load(open(ri, "rb"))["rna"].get(RNA_BLOCK)
        if R is not None:
            sy = {s: (np.nan if y is None else float(y)) for s, y in zip(R["study"], R["year"])}
            for i in np.flatnonzero(cv == RNA_BLOCK):
                years[i] = sy.get(str(cn[i]).split("|")[0], np.nan)
    edges = EL.load(cache)
    edges = {k: (np.asarray(a, np.int64), np.asarray(b, np.int64), np.asarray(w, np.float32))
             for k, (a, b, w) in edges.items()}
    nodes = pd.read_parquet(os.path.join(cache, "nodes.parquet"))
    lyear = {}
    for layer in edges:
        src = LAYER_SOURCE.get(layer, None)
        if src == "genome":
            lyear[layer] = 0.0
        elif isinstance(src, tuple):
            cols = [c for c in nodes.columns if any(c == s or c.startswith(s) for s in src)]
            yy = column_years(cols, ["?"] * len(cols), pmy)
            lyear[layer] = float(np.max(yy)) if len(yy) and np.isfinite(yy).all() else np.nan
        else:
            lyear[layer] = np.nan
    fam = IB.families(nodes)
    gg = GeneGraph(ids=np.asarray(D["ids"]).astype(str), fam=np.asarray(fam, object), fin=np.asarray(D["fin"], bool),
                   X=X, col_view=cv, col_name=cn, col_year=years, edges=edges, layer_year=lyear)
    if not (np.asarray(D["fam"]) == gg.fam).all():
        raise ValueError("gene families differ from the benchmark's")
    gg.labels = _labels(D, cache, release, site_labels)
    gg.curated_weights = {k: float(v) for k, v in D["curated_weights"].items()}
    f = pd.read_parquet(os.path.join(release, "literature_affinage", "literature_findings.parquet"))
    gg.lit_findings = f[f["year"].notna() & f["gene_id"].notna() & f["pmid"].notna()][
        ["gene_id", "kind", "compartment", "year"]].reset_index(drop=True)
    log(f"gene graph: {gg.n} genes, {X.shape[1]} feature columns in {len(gg.views)} views, "
        f"{len(edges)} edge layers ({sum(len(e[0]) for e in edges.values()):,} edges), {len(gg.labels)} labels")
    return gg


# ============================================================================================ save / load
def save(gg: GeneGraph, path: str) -> str:
    """One .npz (numpy only) plus the labels and findings as plain arrays."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    arr = {"ids": np.asarray(gg.ids, dtype=str), "fam": np.asarray(gg.fam, dtype=str), "fin": gg.fin, "X": gg.X,
           "col_view": np.asarray(gg.col_view, dtype=str), "col_name": np.asarray(gg.col_name, dtype=str),
           "col_year": gg.col_year}
    for k, (a, b, w) in gg.edges.items():
        arr[f"edge__{k}__a"], arr[f"edge__{k}__b"], arr[f"edge__{k}__w"] = a, b, w
    meta = {"layer_year": {k: (None if not np.isfinite(v) else v) for k, v in gg.layer_year.items()},
            "labels": {}, "curated_weights": gg.curated_weights}
    for i, (n, lab) in enumerate(gg.labels.items()):
        arr[f"label__{i}"] = np.array(["" if v is None else str(v) for v in lab.y])
        meta["labels"][n] = {"i": i, "kind": lab.kind, "evidence": lab.evidence, "type": lab.type,
                             "pu": lab.pu, "positive": lab.positive}
    if gg.lit_findings is not None:
        for c in gg.lit_findings.columns:
            arr[f"lit__{c}"] = np.asarray(gg.lit_findings[c].astype(str).tolist(), dtype=str) if c != "year" \
                else gg.lit_findings[c].to_numpy(float)
    if gg.study is not None:
        for c in gg.study.columns:
            arr[f"study__{c}"] = gg.study[c].to_numpy(float)
    arr["meta"] = np.array(json.dumps(meta))
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, **arr)
    os.replace(tmp, path)
    return path


def load(path: str = os.path.join(DEFAULT_OUT, "gene_graph.npz")) -> GeneGraph:
    """Read a bundle written by `save` (numpy and pandas only)."""
    z = np.load(path, allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    edges = {}
    for k in z.files:
        if k.startswith("edge__") and k.endswith("__a"):
            n = k[len("edge__"):-len("__a")]
            edges[n] = (z[f"edge__{n}__a"], z[f"edge__{n}__b"], z[f"edge__{n}__w"])
    labels = {}
    for n, m in meta["labels"].items():
        y = z[f"label__{m['i']}"].astype(object)
        y[y == ""] = None
        labels[n] = Label(y, m["kind"], m["evidence"], m["type"], m["pu"], m["positive"])
    lit = None
    if "lit__gene_id" in z.files:
        lit = pd.DataFrame({c: z[f"lit__{c}"] for c in ("gene_id", "kind", "compartment", "year")})
        lit["compartment"] = lit["compartment"].replace({"None": None, "nan": None})
    ly = {k: (np.nan if v is None else float(v)) for k, v in meta["layer_year"].items()}
    st = [k for k in z.files if k.startswith("study__")]
    study = pd.DataFrame({k[len("study__"):]: z[k] for k in st}) if st else None
    return GeneGraph(study=study, ids=z["ids"].astype(object), fam=z["fam"].astype(object), fin=z["fin"], X=z["X"],
                     col_view=z["col_view"].astype(object), col_name=z["col_name"].astype(object),
                     col_year=z["col_year"], edges=edges, layer_year=ly, labels=labels, lit_findings=lit,
                     curated_weights=meta.get("curated_weights", {}))


# ============================================================================================ study bias
#: node-table columns that say how much a gene has been studied (publication counts by depth)
STUDY_COLUMNS = ("n_publications", "n_papers_focal", "n_papers_substantive", "n_papers_incidental")


def study_table(gg: GeneGraph, nodes: pd.DataFrame, site_labels: str = DEFAULT_SITE_LABELS) -> pd.DataFrame:
    """How studied each gene is (Gillis & Pavlidis 2011): publication counts, GO annotations of any evidence,
    a named (not 'hypothetical') product, measured columns and views, and the degree in every edge layer.
    The study-bias controls predict labels from these alone."""
    t = nodes.set_index(nodes["gene_id"].astype(str)).reindex(pd.Index(gg.ids).astype(str))
    out = pd.DataFrame(index=range(gg.n))
    for c in STUDY_COLUMNS:
        out[c] = pd.to_numeric(t[c], errors="coerce").fillna(0).to_numpy() if c in t else 0.0
    n_go = pd.Series(0.0, index=pd.Index(gg.ids).astype(str))
    for f in ("go_process_evidence_long.parquet", "go_process_orthology_long.parquet"):
        path = os.path.join(site_labels, f)
        if os.path.exists(path):
            n_go = n_go.add(pd.read_parquet(path).groupby("gene_id").size().astype(float), fill_value=0)
    out["n_go_annotations"] = n_go.reindex(pd.Index(gg.ids).astype(str)).fillna(0).to_numpy()
    prod = t["product"].astype(str).str.lower() if "product" in t else pd.Series("", index=t.index)
    out["named_product"] = (~prod.str.contains("hypothetical|uncharacteri|unspecified|^nan$")).astype(float).to_numpy()
    out["n_measured"] = (~np.isnan(gg.X)).sum(axis=1).astype(float)
    out["n_views"] = sum((~np.isnan(gg.X[:, gg.col_view == v]).all(axis=1)).astype(float)
                         for v in pd.unique(gg.col_view))
    for layer, (a, b, _w) in gg.edges.items():
        out[f"degree:{layer}"] = (np.bincount(a, minlength=gg.n) + np.bincount(b, minlength=gg.n)).astype(float)
    return out


def studied(gg: GeneGraph) -> np.ndarray:
    """True for genes some paper has studied (any publication or any focal / substantive paper)."""
    if gg.study is None:
        raise ValueError("the bundle has no study table (`study_table`)")
    s = gg.study
    return ((s["n_publications"] > 0) | (s["n_papers_focal"] > 0) | (s["n_papers_substantive"] > 0)).to_numpy()


def study_holdout(gg: GeneGraph) -> np.ndarray:
    """The study-bias holdout (Liu et al. 2020): True for genes whose whole gene FAMILY no paper has studied.
    Train on the studied families, test on the unstudied ones; no family is on both sides."""
    st = pd.Series(studied(gg)).groupby(pd.Series(gg.fam)).transform("any").to_numpy()
    return ~st


# ============================================================================================ co-fitness variants
def cofitness_variants(gg: GeneGraph, nodes: pd.DataFrame, log=print) -> dict:
    """Co-fitness layers built the item-135 way (every genome-wide condition, top 0.1 % of gene pairs, top 25
    per gene) after different preprocessing (literature review item 8): `cofit_v2` raw (the shipped layer),
    `cofit_whiten` GLS whitening (Wainberg et al. 2021), `cofit_pc1` the first principal component removed,
    `cofit_pcor` partial correlation between genes from a Ledoit-Wolf shrunk precision matrix (Gheorghe &
    Hart 2022 style). {name: (a, b, w)} in `gg` gene order."""
    from sklearn.covariance import LedoitWolf

    from . import fitness_inference as FI
    t = nodes.set_index(nodes["gene_id"].astype(str)).reindex(pd.Index(gg.ids).astype(str)).reset_index(drop=True)
    t["gene_id"] = np.asarray(gg.ids).astype(str)
    X, _meta = FI.tg_matrix(t)
    core = FI.core_columns(X)
    rows = np.flatnonzero(FI.profile_genes(X, core))
    Z = FI.impute(FI.robust_scale(X[core]).to_numpy(float)[rows])
    out = {}

    def edges(C, name):
        thr = float(np.quantile(C[np.triu_indices(len(C), 1)], 1 - FI.COFITNESS_V2["quantile"]))
        a, b, w = FI.cofitness_edges(C, rows, thr, kmax=FI.COFITNESS_V2["kmax"])
        out[name] = (np.asarray(a, np.int64), np.asarray(b, np.int64), np.asarray(w, np.float32))
        log(f"{name}: {len(a):,} edges, r >= {thr:.3f}")
    for name, method in (("cofit_v2", "raw"), ("cofit_whiten", "whiten"), ("cofit_pc1", "pc1")):
        edges(FI.correlation(FI.normalise(Z, method)), name)
    Zc = FI.normalise(Z, "raw")
    prec = LedoitWolf().fit(Zc.T).precision_            # genes x genes, conditions as samples
    d = np.sqrt(np.clip(np.diag(prec), 1e-12, None))
    pc = (-prec / d[:, None] / d[None, :]).astype(np.float32)
    np.fill_diagonal(pc, 0.0)
    edges(pc, "cofit_pcor")
    return out


# ============================================================================================ homology
FOLDSEEK_ALLVALL = ("/home/carruthers/foldseek/naive_allvall.tsv", "/home/carruthers/foldseek/cleaned_allvall.tsv")


def homolog_pairs(gg: GeneGraph, tables=FOLDSEEK_ALLVALL, min_fident: float = 0.2) -> np.ndarray:
    """(i, j) gene-index pairs that are homologous at >= `min_fident` identity (Littmann et al. 2021 used
    20 %): any pair of the ME49 structure all-versus-all (Foldseek, whole proteins and domain segments;
    columns query, target, alntmscore, fident, qcov, tcov, evalue) at that identity, plus every pair in one
    orthogroup. Pairs Foldseek did not report count as below the threshold."""
    idx = {g: i for i, g in enumerate(map(str, gg.ids))}
    pairs = set()
    for path in tables:
        if not os.path.exists(path):
            continue
        t = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 3], names=["q", "t", "fident"])
        t = t[t["fident"] >= min_fident]
        q = t["q"].astype(str).str.split("__").str[0].map(idx)
        r = t["t"].astype(str).str.split("__").str[0].map(idx)
        ok = q.notna() & r.notna() & (q != r)
        pairs |= set(zip(q[ok].astype(int), r[ok].astype(int)))
    fam = pd.Series(np.asarray(gg.fam, object))
    for _f, members in fam[~fam.astype(str).str.startswith("self:")].groupby(fam).groups.items():
        m = list(members)
        pairs |= {(a, b) for a in m for b in m if a != b}
    arr = np.array(sorted(pairs), dtype=np.int64).reshape(-1, 2)
    return arr


# ============================================================================================ splits
@dataclass
class Task:
    """One label on one split: values, train / test masks, and what the learner may use."""

    split: str
    label: str
    y: np.ndarray
    kind: str
    train: np.ndarray
    test: np.ndarray
    cols: np.ndarray
    layers: list
    pu: bool
    positive: str | None
    fold: np.ndarray | None = None     # family split: the fold of every development gene
    type: str = ""

    def classes(self) -> list:
        lab = Label(self.y, self.kind, LC.OBSERVED, self.type, self.pu, self.positive)
        return lab.classes(self.train)


def family_folds(gg: GeneGraph, n: int = 5, seed: int = 136) -> np.ndarray:
    """Fold of every development gene by family (-1 for held-out genes)."""
    f = IB.family_folds(gg.fam, n, seed)
    return np.where(gg.dev, f, -1)


def inner_folds(gg: GeneGraph, train: np.ndarray, n: int = 3, seed: int = 7) -> np.ndarray:
    """Family folds inside a training set (for out-of-fold calibration and early stopping), -1 elsewhere."""
    f = IB.family_folds(gg.fam, n, seed)
    return np.where(train, f, -1)


def dated_forward(gg: GeneGraph, year: int = DATED_WINDOW) -> dict:
    """E21 at one window: {label: (y, train, test)} for localisation (9 coarse) and host-facing, read from the
    dated literature findings. Train on findings dated before `year`; test genes are those whose FIRST finding
    of the class is dated at or after it (a gene with an earlier finding is never a test gene)."""
    f = gg.lit_findings
    idx = pd.Index(gg.ids)
    out = {}
    loc = f[(f["kind"] == "localisation") & f["compartment"].notna()].copy()
    loc = loc[~loc["compartment"].astype(str).str.contains(r"\|")]
    loc["coarse"] = loc["compartment"].map(COARSE)
    loc = loc[loc["coarse"].notna()]
    first = loc.sort_values("year").groupby("gene_id").agg(
        year=("year", "min"), coarse=("coarse", lambda s: s.iloc[0]))
    # ties within the first year: the most frequent coarse class that year (E21)
    for g, grp in loc.groupby("gene_id"):
        yr = grp["year"].min()
        first.loc[g, "coarse"] = grp.loc[grp["year"] == yr, "coarse"].value_counts().index[0]
    yl = first["coarse"].reindex(idx)
    ry = first["year"].reindex(idx).to_numpy(float)
    y = np.array([None if pd.isna(v) else v for v in yl], object)
    has = pd.notna(y)
    out["dated: localisation (9 coarse)"] = (y, has & (ry < year), has & (ry >= year))
    fa = f.groupby("gene_id")["year"].min().reindex(idx).to_numpy(float)
    fh = f[f["kind"] == "host_facing"].groupby("gene_id")["year"].min().reindex(idx).to_numpy(float)
    fa, fh = np.nan_to_num(fa, nan=9999), np.nan_to_num(fh, nan=9999)
    test = ((fh >= year) & (fh < 9999)) | ((fa >= year) & (fa < 9999) & (fh == 9999))
    train = (fa < year) & ~test
    y = np.full(gg.n, None, object)
    y[train] = np.where(fh[train] < year, "host-facing", "not host-facing")
    y[test] = np.where(fh[test] < 9999, "host-facing", "not host-facing")
    out["dated: host-facing"] = (y, train, test)
    return out


def dated_columns(gg: GeneGraph, year: int = DATED_WINDOW) -> np.ndarray:
    """Columns whose dataset was public before `year` or that are computed from the genome."""
    return np.isfinite(gg.col_year) & (gg.col_year < year)


def dated_layers(gg: GeneGraph, year: int = DATED_WINDOW) -> list:
    """Edge layers built only from genome or data public before `year` (literature layers never)."""
    return [k for k, y in gg.layer_year.items() if np.isfinite(y) and y < year]


def training_labels(gg: GeneGraph) -> list:
    """The direct-evidence labels with enough labelled genes to train and score."""
    return [n for n, lab in gg.labels.items() if lab.group == "direct" and _enough(lab, gg)]


def orthology_labels(gg: GeneGraph) -> list:
    return [n for n, lab in gg.labels.items() if lab.group == "orthology" and _enough(lab, gg)]


def _enough(lab: Label, gg: GeneGraph) -> bool:
    lab_dev = lab.y[gg.dev & pd.notna(lab.y)]
    lab_fin = lab.y[gg.fin & pd.notna(lab.y)]
    if lab.kind == "binary":
        return (lab_dev == lab.positive).sum() >= 10 and (lab_fin == lab.positive).sum() >= 3
    return len(lab_dev) >= 30 and len(lab_fin) >= 10


def shuffle_labels(y: np.ndarray, mask: np.ndarray, seed: int) -> np.ndarray:
    """`y` with the labelled genes of `mask` permuted among themselves."""
    y = y.copy()
    m = mask & pd.notna(y)
    y[m] = np.random.default_rng(seed).permutation(y[m])
    return y


def splits(gg: GeneGraph, names=None, include=("family", "held-out", "dated-forward", "shuffled"),
           shuffle_seed: int = 4242, seed: int = 0) -> list:
    """Every Task of the benchmark, identical for every learner. `seed` > 0 repeats the benchmark with
    another draw of the family folds and of the shuffled labels (the seed spread of the keep rule); the
    held-out genes and the dated window never change."""
    names = names or training_labels(gg)
    out = []
    folds = family_folds(gg, seed=136 + seed)
    shuffle_seed = shuffle_seed + seed
    for n in names:
        lab = gg.labels[n]
        cols, layers = allowed(gg, n)
        has = pd.notna(lab.y)
        common = dict(label=n, kind=lab.kind, cols=cols, layers=layers, pu=lab.pu, positive=lab.positive,
                      type=lab.type)
        if "family" in include:
            out.append(Task("family", y=lab.y, train=gg.dev & has, test=gg.dev & has, fold=folds, **common))
        if "held-out" in include:
            out.append(Task("held-out", y=lab.y, train=gg.dev & has, test=gg.fin & has, **common))
        if "shuffled" in include:
            ys = shuffle_labels(lab.y, gg.dev, shuffle_seed)
            out.append(Task("shuffled", y=np.where(gg.fin, lab.y, ys), train=gg.dev & has, test=gg.fin & has,
                            **common))
    if "study-holdout" in include and gg.study is not None:
        poor = study_holdout(gg)
        for n in names:
            lab = gg.labels[n]
            cols, layers = allowed(gg, n)
            has = pd.notna(lab.y)
            te = poor & has
            tr = ~poor & has
            enough = ((lab.y[te] == lab.positive).sum() >= 3 and (lab.y[tr] == lab.positive).sum() >= 10
                      if lab.kind == "binary" else te.sum() >= 10 and tr.sum() >= 30)
            if enough:
                out.append(Task("study-holdout", label=n, y=lab.y, kind=lab.kind, train=~poor & has, test=te,
                                cols=cols, layers=layers, pu=lab.pu, positive=lab.positive, type=lab.type))
    if "dated-forward" in include:
        dc, dl = dated_columns(gg), dated_layers(gg)
        for n, (y, tr, te) in dated_forward(gg).items():
            cols, _ = allowed(gg, n)
            layers = [layer for layer in dl if layer not in circular_layers(n)]
            pos = "host-facing" if "host-facing" in n else None
            out.append(Task("dated-forward", label=n, y=y, kind="binary" if pos else "categorical", train=tr,
                            test=te, cols=cols & dc, layers=layers, pu=False, positive=pos,
                            type="host-facing" if pos else "location"))
    return out


def with_cofitness_v2(gg: GeneGraph, nodes: pd.DataFrame, log=print) -> GeneGraph:
    """`gg` with its `cofitness` layer replaced by the shipped v2 layer (item 135, Einar 2026-12-11:
    `fitness_inference.cofitness_layer`, every genome-wide condition). `nodes`: a node table holding the
    fitness conditions, reindexed here to `gg`'s genes; the layer is dated by its newest screen."""
    from . import fitness_inference as FI
    t = nodes.set_index(nodes["gene_id"].astype(str)).reindex(pd.Index(gg.ids).astype(str)).reset_index(drop=True)
    t["gene_id"] = np.asarray(gg.ids).astype(str)
    a, b, w, thr, core = FI.cofitness_layer(t)
    edges = dict(gg.edges)
    edges["cofitness"] = (np.asarray(a, np.int64), np.asarray(b, np.int64), np.asarray(w, np.float32))
    yy = column_years(list(core), ["?"] * len(core), {})
    ly = dict(gg.layer_year)
    ly["cofitness"] = float(np.max(yy)) if len(yy) and np.isfinite(yy).all() else np.nan
    log(f"co-fitness v2: {len(a):,} edges over {len(core)} conditions, r >= {thr:.3f}")
    from dataclasses import replace
    return replace(gg, edges=edges, layer_year=ly)


# ============================================================================================ circularity audit
def circularity_audit(gg: GeneGraph, release: str | None = None) -> pd.DataFrame:
    """The three circularity pitfalls the literature review names, checked on the data (ledger 136):

    1. hyperLOPIT markers as labels AND features: feature columns from the place view or any lopit /
       ortholopit column, and which labels may use the hyperLOPIT `compartment` layer;
    2. ToxoDB electronic (IEA) GO terms: any GO-derived feature column, and which GO labels use IEA codes;
    3. literature labels from papers that also published a feature dataset: labelled genes of the
       papers labels whose finding comes from a PMID that is also a feature column's dataset PMID.
    One row per check: check, finding, count, detail."""
    from . import datasets as DS
    rows = []
    place = [c for c, v in zip(gg.col_name, gg.col_view) if v == "place" or str(c).startswith(("lopit", "ortholopit"))]
    rows.append({"check": "hyperLOPIT in features", "count": len(place),
                 "finding": "no place view or lopit column among the feature columns" if not place
                 else "place / lopit columns among the features", "detail": ", ".join(place[:10])})
    users = [n for n in gg.labels if "compartment" in allowed(gg, n)[1]]
    rows.append({"check": "hyperLOPIT compartment layer", "count": len(users),
                 "finding": "the layer built from hyperLOPIT feeds no place or host-facing label; labels that may use it",
                 "detail": "; ".join(users)})
    go_cols = [c for c in gg.col_name if "go_" in str(c).lower() or str(c).lower().startswith("go")]
    rows.append({"check": "GO terms in features", "count": len(go_cols),
                 "finding": "no GO-derived feature column" if not go_cols else "GO-derived feature columns",
                 "detail": ", ".join(go_cols[:10])})
    go_ev = [n for n in gg.labels if n.startswith("GO: ") and "orthology" not in n]
    go_or = [n for n in gg.labels if n.startswith("GO: ") and "orthology" in n]
    rows.append({"check": "IEA GO in labels", "count": len(go_or),
                 "finding": (f"{len(go_ev)} GO labels use experimental codes only (trained); {len(go_or)} carry "
                             "IEA / similarity codes and are kept in the orthology group, never trained with "
                             "direct evidence; their domain layer is left out (InterPro2GO)"), "detail": ""})
    pm_feat = {}
    for c in gg.col_name:
        try:
            d = DS.provenance(str(c))
        except Exception:  # noqa: BLE001
            d = None
        if d is not None and d.pmid:
            pm_feat.setdefault(str(d.pmid), d.key)
    rel = release or IB.release_dir()
    f = pd.read_parquet(os.path.join(rel, "literature_affinage", "literature_findings.parquet"))
    f = f[f["kind"].isin(["localisation", "host_facing"]) & f["pmid"].notna()]
    f["pmid"] = f["pmid"].astype(str).str.replace(r"\.0$", "", regex=True)
    shared = f[f["pmid"].isin(pm_feat)]
    for name, kind in (("compartment (papers)", "localisation"), ("host-facing (papers)", "host_facing")):
        if name not in gg.labels:
            continue
        y = gg.labels[name].y
        lab = set(np.asarray(gg.ids)[pd.notna(y)].astype(str))
        g_all = f[(f["kind"] == kind) & f["gene_id"].astype(str).isin(lab)].groupby("gene_id")["pmid"].apply(set)
        only = [g for g, ps in g_all.items() if ps and ps <= set(pm_feat)]
        some = shared[(shared["kind"] == kind) & shared["gene_id"].astype(str).isin(lab)]
        rows.append({"check": f"{name}: label from a feature dataset's paper", "count": len(only),
                     "finding": (f"{len(only)} labelled genes whose every finding comes from a paper that also "
                                 f"published a feature dataset; {some['gene_id'].nunique()} with at least one"),
                     "detail": "; ".join(f"PMID {p} ({pm_feat[p]})" for p in sorted(set(some["pmid"]))[:8])})
    return pd.DataFrame(rows)
