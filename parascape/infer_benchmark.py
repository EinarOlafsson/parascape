"""The shared ground of the Infer benchmark: labels, gene families, the held-out split, circular columns,
the chosen clustering strategy, known interacting pairs, and how a partition is scored against labels.

Einar 2026-12-01: "Make sure that the data shown in all figures is naturally generated as the output of a
parascape module." Everything the paper figures on label prediction and clustering compute starts here, so
the app, the benchmark scripts (scripts/infer_bench) and the figure scripts read ONE implementation:

* labels: the 11 benchmark labels (`LABELS`): hyperLOPIT niche, compartment from papers, hyperLOPIT niche
  copied by orthology, CORUM complex, EC class, KEGG pathway, host-facing protein, effect on the host,
  STRING module measured in Toxoplasma, STRING module copied by orthology, cell-cycle phase;
  (`information_labels` + `added_labels`, each with the columns that define it);
* gene families (`families`: orthogroups, a gene without one its own family) and family folds;
* the held-out genes (`final_split`): the untouched 20 % of gene families, drawn once (seed 2026);
* circular columns (`exclusions`): for every label, the columns from its own dataset, the place view for
  location labels and the cell-cycle time course for cell-cycle phase -- left out of every feature set;
* `BenchmarkContext`: the clustering strategy chosen on development genes (cluster_all_select), its views,
  weights and RNA-seq representations, on the release the figures use;
* `pair_sets`: known interacting pairs (StarPath crosslinks, STRING measured in Toxoplasma, STRING copied by
  orthology >= 700, CORUM copied by orthology);
* `recovery_f1` / `score_partition`: the F1 of labelling held-out genes from clusters enriched (training
  genes, hypergeometric, BH q < 0.05) for a class.

Paths are read from the environment so the same code runs on any release:
PARASCAPE_CACHE (labels, views; data-0.0.13.1-hostslots for the paper), PARASCAPE_BENCH_RELEASE (node table,
RNA-seq runs and literature of the release, stage-0.0.15.0), PARASCAPE_SELECT (cluster_all_select output),
PARASCAPE_DECISIONS (curated control choices), PARASCAPE_INTERACTION_LABELS (STRING / CORUM build).
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

from . import label_catalogue as LC

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CACHE = "/media/carruthers/mnt1/parascape_data/data-0.0.13.1-hostslots"
DEFAULT_RELEASE = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0"
DEFAULT_SELECT = "/media/carruthers/mnt2/parascape/infer_bench/cluster_all_select_2026_11_30"
DEFAULT_LABELS_DIR = "/media/carruthers/mnt2/parascape/labels/interaction_2026_11_25"
STRUCTURE_SEQS = os.environ.get("PARASCAPE_STRUCTURE_SEQS", "/media/carruthers/mnt2/parascape/structure_seqs")

#: kNN neighbours of the figure-6 information matrix; share of genes a column must measure
K = 15
MIN_COVER = 0.2
VIEW_CATS = ["transcript", "translation", "chromatin", "protein_abundance", "modification",
             "fitness", "place", "interaction", "sequence", "structure_computed", "conservation",
             "strain_variation", "lineage", "domain", "host_response", "phenotype"]
#: the held-out genes: this share of gene families, drawn once with this seed (E7)
FINAL_SEED = 2026
FINAL_SHARE = 0.20
#: smallest class a literature compartment keeps
MIN_CLASS = 10
#: the 11 benchmark labels (E15 onwards)
LABELS = ("host-facing (papers)", "effect on host", "hyperLOPIT niche", "compartment (papers)",
          "enzymatic function (EC class)", "cell-cycle phase", "interaction module (STRING, measured in Toxoplasma)",
          "interaction module (STRING, copied by orthology)", "complex (CORUM human, copied by orthology)",
          "KEGG pathway (copied by orthology)", "hyperLOPIT niche (copied by orthology)")
#: labels copied from orthologs (the orthology-transfer baseline uses them, the target left out)
ORTHO_LABELS = ("hyperLOPIT niche (copied by orthology)", "KEGG pathway (copied by orthology)",
                "interaction module (STRING, copied by orthology)", "complex (CORUM human, copied by orthology)")
#: kinds cluster_all_select weighted with one shared weight (`new_kinds`)
NEW_KINDS = ("modification", "domain", "structure_measured", "host_response", "phenotype", "place")
#: the known interacting pairs that score a clustering (E24 primary score)
PAIR_SETS = ("crosslink (XL-MS, measured)", "STRING, measured in Toxoplasma", "CORUM, copied by orthology")
#: data types as (table views, table columns, extra views), for leave-one-out and one-type-alone arms
DATA_TYPES = {
    "RNA-seq": (("transcript",), (), ("rna_contrasts", "rna_centred")),
    "ribosome profiling": (("translation",), (), ()),
    "MS abundance": (("protein_abundance",), (), ()),
    "PTM": (("modification",), (), ()),
    "IP-MS / proximity": ((), ("n_ipms_partners", "n_proximity_partners", "n_host_targets"), ()),
    "crosslinks": ((), ("n_xlink_partners",), ()),
    "chromatin": (("chromatin",), (), ()),
    "fitness screens": (("fitness", "phenotype"), (), ()),
    "sequence / structure": (("sequence", "structure_computed", "structure_measured", "domain"), (),
                             ("esm", "secondary_structure", "3di")),
    "conservation": (("conservation",), (), ()),
    # 2026-12-03: the two features added as features in their own right. This dict and
    # `label_benchmark.TYPES` must stay in step -- a type present in one and missing from the other
    # is how the crosslinks stayed out of the benchmark for months.
    "between-strain variation": (("strain_variation",), (), ()),
    "lineage breadth": (("lineage",), (), ()),
}


def cache_dir() -> str:
    """The cache the labels and views are read from (PARASCAPE_CACHE)."""
    return os.environ.get("PARASCAPE_CACHE", DEFAULT_CACHE)


def release_dir() -> str:
    """The release holding the node table, RNA-seq runs and literature (PARASCAPE_BENCH_RELEASE)."""
    return os.environ.get("PARASCAPE_BENCH_RELEASE", DEFAULT_RELEASE)


def select_dir() -> str:
    """The cluster_all_select output with the chosen strategy (PARASCAPE_SELECT)."""
    return os.environ.get("PARASCAPE_SELECT", DEFAULT_SELECT)


def decisions_file() -> str:
    """The curated control choices for RNA-seq contrasts (PARASCAPE_DECISIONS)."""
    return os.environ.get("PARASCAPE_DECISIONS", os.path.join(release_dir(), "contrast_reference_decisions.tsv"))


def labels_dir() -> str:
    """The STRING / CORUM pair tables (PARASCAPE_LABELS_DIR)."""
    return os.environ.get("PARASCAPE_LABELS_DIR", DEFAULT_LABELS_DIR)


# ============================================================================================ views
def dataset_of(col):
    """The dataset key a column comes from, or None."""
    from . import datasets as DS
    try:
        d = DS.provenance(col)
        return d.key if d is not None else None
    except Exception:
        return None


def datasets_of(col) -> set:
    """Every dataset key that produces a column of this name (both organisms use some names, e.g. ec_number)."""
    from . import datasets as DS
    return {d.key for d in DS.REGISTRY if col in d.columns}


def build_views(nodes: pd.DataFrame) -> dict:
    """{view: columns} of every kind of information with >= 2 numeric columns measured in >= 20 % of genes."""
    from . import information_categories as IC
    views = {}
    for cat in VIEW_CATS:
        cols = [c for c in nodes.columns if cat in IC.categories_of(c)
                and pd.api.types.is_numeric_dtype(nodes[c])
                and nodes[c].notna().mean() >= MIN_COVER and nodes[c].nunique() > 2]
        if len(cols) >= 2:
            views[cat] = cols
    return views


def extra_views(nodes: pd.DataFrame) -> dict:
    """The views that are not node columns (ESM-2, secondary structure, 3Di): `cluster_all.extra_views`."""
    from . import cluster_all as CA
    return CA.extra_views(nodes["gene_id"].astype(str), structure_dir=STRUCTURE_SEQS)


# ============================================================================================ labels
def information_labels(nodes: pd.DataFrame, imap: pd.DataFrame) -> dict:
    """{label: (per-gene values, kind, columns that define it)} of the figure-6 information matrix."""
    ids = nodes["gene_id"].astype(str)
    v = imap.reindex(ids)
    L = {}
    hf = v["host_facing"].astype(str) == "True"
    niche = v["compartment_hyperlopit"].astype(str)
    # Positive-unlabelled: host-facing genes against all other genes. Defining negatives as internally
    # localised hyperLOPIT markers made the label a copy of the niche (Cramer V 0.99), so any association
    # with localisation was circular.
    y = np.where(hf.to_numpy(), "host-facing", "other").astype(object)
    L["effect on host"] = (y, "binary", ["pvm_proximity", "hosttx_effectors"])
    ec = nodes["ec_number"].astype(str).str.extract(r"^(\d)")[0]
    L["enzymatic function (EC class)"] = (ec.where(ec.notna()).to_numpy(object), "categorical", ["ec_number"])
    L["hyperLOPIT niche"] = (niche.where(niche != "nan").to_numpy(object), "categorical", ["__place__"])
    L["phenotype score, fibroblasts"] = (nodes["fit_invitro_hff"].to_numpy(float), "continuous", ["fit_invitro_hff"])
    # Wang 2020 reports the opposite sign to the other screens; flipped so negative = loss costs growth.
    L["phenotype score, IFN-gamma macrophages"] = (-nodes["fit_ifng"].to_numpy(float), "continuous", ["fit_ifng"])
    L["phenotype score, in vivo (brain)"] = (nodes["fit_invivo_brain"].to_numpy(float), "continuous",
                                             ["fit_invivo_brain"])
    L["cell-cycle phase"] = (nodes["cellcycle_phase"].astype(object).where(
        nodes["cellcycle_phase"].notna()).to_numpy(object), "categorical", ["__cellcycle__"])
    L["nutrient dependence (glucose)"] = (nodes["fit_glucose_dependence"].to_numpy(float), "continuous",
                                          ["fit_glucose_dependence"])
    img = nodes["screen_any_phenotype"].astype(object)
    L["imaging phenotype"] = (img.where(img.notna()).astype(str).to_numpy(object), "binary", ["screen_any_phenotype"])
    return L


def literature_labels(nodes: pd.DataFrame) -> dict:
    """Compartment and host-facing from the literature findings, in the label format.

    Labels are trained and scored WITHIN an evidence type (Einar, item 134, 2026-12-10). A label
    whose only finding was measured on another species' orthologue, or for Toxoplasma in another strain
    than the reference ME49 (Einar, 2026-12-11: cross-strain is orthology, weighted high), is a claim
    about that orthologue or strain,
    so it is a label of its own -- `compartment (papers, another strain or species)` -- and is emitted only
    when enough genes carry it to score. Pooling the two would let one species' localisation be
    graded as another's and would read as though it had been measured here.
    """
    from . import literature_findings as LF
    t = LF.labels(log=lambda *a: None).reindex(nodes["gene_id"].astype(str))
    comp = t["lit_compartment"].fillna("").astype(str)
    comp = comp.where(comp.ne("") & ~comp.str.contains(r"\|"))
    evidence = t.get("lit_evidence_type", pd.Series("direct", index=t.index)).fillna("").astype(str)
    transferred = comp.where(evidence.eq("orthology"))
    comp = comp.where(~evidence.eq("orthology"))

    def big_enough(series: pd.Series) -> pd.Series:
        """Classes with fewer than `MIN_CLASS` genes are dropped, not scored on a handful."""
        counts = series.value_counts()
        return series.where(series.map(counts).fillna(0) >= MIN_CLASS)

    studied = t["lit_n_papers"].fillna(0) > 0
    hf = np.where(t["lit_host_facing"].fillna(False).astype(bool), "host-facing",
                  np.where(studied, "not host-facing", None)).astype(object)
    out = {"compartment (papers)": (big_enough(comp).to_numpy(object), "categorical", ["__place__"]),
           "host-facing (papers)": (hf, "binary", [])}
    other = big_enough(transferred)
    if other.notna().sum() >= MIN_CLASS:
        out["compartment (papers, another strain or species)"] = (other.to_numpy(object), "categorical", ["__place__"])
    return out


def interaction_labels(nodes: pd.DataFrame) -> dict:
    """STRING and CORUM labels: node columns when the release carries them, else the shipped table, else the
    build named by PARASCAPE_INTERACTION_LABELS."""
    from . import interaction_labels as IL
    if all(c in nodes for c in IL.COLUMNS):
        return {label: (nodes[c].astype(object).where(nodes[c].notna()).to_numpy(object), "categorical", [])
                for c, label in IL.COLUMNS.items()}
    t = IL.table()
    path = os.environ.get("PARASCAPE_INTERACTION_LABELS", os.path.join(DEFAULT_LABELS_DIR, "labels.parquet"))
    if t.empty and os.path.exists(path):
        t = pd.read_parquet(path)
    if t.empty:
        return {}
    t = t.set_index("gene_id").reindex(nodes["gene_id"].astype(str))
    return {c: (t[c].astype(object).where(t[c].notna()).to_numpy(object), "categorical", []) for c in t.columns}


def pathway_labels(nodes: pd.DataFrame) -> dict:
    """KEGG pathway (copied by orthology) and the hyperLOPIT niche copied by orthology."""
    out = {}
    path = os.path.join(HERE, "data", "interaction_labels", "kegg_pathway_label.tsv")
    if os.path.exists(path):
        t = pd.read_csv(path, sep="\t").set_index("gene_id")["label"].reindex(nodes["gene_id"].astype(str))
        out["KEGG pathway (copied by orthology)"] = (t.astype(object).where(t.notna()).to_numpy(object),
                                                     "categorical", [])
    if "ortholopit_label" in nodes:
        v = nodes["ortholopit_label"].astype(object).where(nodes["ortholopit_label"].notna())
        out["hyperLOPIT niche (copied by orthology)"] = (v.to_numpy(object), "categorical", ["__place__"])
    return out


def added_labels(nodes: pd.DataFrame) -> dict:
    """Every label outside figure 6: literature, STRING / CORUM, KEGG pathway and ortholog niche."""
    return {**literature_labels(nodes), **interaction_labels(nodes), **pathway_labels(nodes)}


def exclusions(target_cols, views, source_datasets=()) -> set:
    """Columns to drop from every view for a label defined by `target_cols`: same dataset, or whole classes.

    `source_datasets` (item 139, Einar 2026-12-12: "so we never infer in a circle"): registry keys of every
    dataset the label was derived from (`label_catalogue.source_datasets`); every feature column produced by
    one of them is dropped too -- a stage label built from stage RNA-seq loses those RNA-seq columns."""
    drop = set()
    src = set(source_datasets)
    if src:
        for vv in views.values():
            for c in vv:
                if datasets_of(c) & src:
                    drop.add(c)
    for t in target_cols:
        if t == "__place__":
            drop |= set(views.get("place", []))
            drop |= {c for vv in views.values() for c in vv if c.startswith("lopit")}
        elif t == "__cellcycle__":
            drop |= {c for vv in views.values() for c in vv if c.startswith("cellcycle")}
        else:
            key = dataset_of(t)
            for vv in views.values():
                for c in vv:
                    if c == t or (key and dataset_of(c) == key):
                        drop.add(c)
    return drop


# ============================================================================================ families
def families(nodes: pd.DataFrame) -> np.ndarray:
    """Each gene's orthogroup; a gene without one is its own family."""
    og = nodes["orthogroup"].astype(str) if "orthogroup" in nodes else pd.Series("", index=nodes.index)
    bad = og.isin(["", "nan", "None"])
    return np.where(bad, "self:" + nodes["gene_id"].astype(str), og).astype(object)


def family_folds(fam: np.ndarray, n: int, seed: int) -> np.ndarray:
    """A fold per gene such that every family is in exactly one fold (families shuffled by seed)."""
    uniq = pd.unique(fam)
    order = np.random.default_rng(seed).permutation(len(uniq))
    fold_of = {f: i % n for i, f in zip(range(len(uniq)), uniq[order])}
    return np.array([fold_of[f] for f in fam])


def final_split(fam: np.ndarray) -> np.ndarray:
    """True for genes whose family is in the untouched 20 % (the held-out genes)."""
    uniq = pd.unique(fam)
    rng = np.random.default_rng(FINAL_SEED)
    chosen = set(rng.choice(uniq, int(round(FINAL_SHARE * len(uniq))), replace=False))
    return np.array([f in chosen for f in fam])


# ============================================================================================ loading
def load():
    """Nodes, views, extra views and every label of the cache (PARASCAPE_CACHE)."""
    nodes = pd.read_parquet(os.path.join(cache_dir(), "nodes.parquet"))
    imap = pd.read_parquet(os.path.join(cache_dir(), "information_map", "values.parquet"))
    return nodes, build_views(nodes), extra_views(nodes), information_labels(nodes, imap)


def setup(shuffled: bool = False, log=print):
    """The benchmark ground: (nodes, views without circular columns, extra views, {label: (y, kind)}, drop,
    dev, fin, inner folds [(train, validation)] x 3, all labels)."""
    nodes, views, extra, L = load()
    L.update(added_labels(nodes))
    fam = families(nodes)
    fin = final_split(fam)
    dev = ~fin
    labels = {}
    for i, name in enumerate(LABELS):
        y, kind, _t = L[name]
        y = np.asarray(y, dtype=object)
        if shuffled:
            m = dev & pd.notna(y)
            y = y.copy()
            y[m] = np.random.default_rng(4242 + i).permutation(y[m])
        labels[name] = (y, kind)
    # One strategy for every label: every column circular for ANY label is left out.
    drop = set()
    for name in LABELS:
        drop |= set(exclusions(L[name][2], views, LC.source_datasets(name)))
    views = {v: [c for c in cols if c not in drop] for v, cols in views.items()}
    views = {v: cols for v, cols in views.items() if cols}
    inner = family_folds(fam, 3, 7)
    folds = [(dev & (inner != f), dev & (inner == f)) for f in range(3)]
    if log:
        log(f"{len(drop)} circular columns left out; views: {', '.join(views)}")
    return nodes, views, extra, labels, drop, dev, fin, folds, L


class BenchmarkContext:
    """The chosen clustering strategy on the release: labels, split, views, weights, RNA-seq representations.

    (Was `scripts/infer_bench/cluster_fig_v2.Ctx`.)"""

    def __init__(self, log=print, extra_rna: bool = False, exclude_runs=(), tvn: bool = False):
        """exclude_runs: RNA-seq run accessions left out of the RNA views before the run QC (instruction 129,
        `qc_exclusion`); studies then under the passing-run minimum drop out by the usual rule."""
        from . import cluster_all as CA
        from . import expression_views as EV
        self.CA, self.EV, self.log = CA, EV, log
        self.nodes13, self.views13, self.extra, self.labels, _drop13, self.dev, self.fin, self.folds, L = \
            setup(False, log=log)
        self.all_labels = L
        rel = release_dir()
        self.nodes = pd.read_parquet(os.path.join(rel, "nodes.parquet"))
        self.ids = self.nodes["gene_id"].astype(str).to_numpy()
        self.drop = set()
        allviews = CA.feature_views(self.nodes, min_cover=0.0)
        for name in LABELS:
            self.drop |= set(exclusions(L[name][2], allviews, LC.source_datasets(name)))
        rna = os.path.join(rel, "rnaseq")
        M, R = EV.load_runs(rna, log=log)
        if len(exclude_runs):
            gone = R["run"].astype(str).isin(set(map(str, exclude_runs)))
            log(f"runs excluded: {int(gone.sum())} of {len(R)} ({R.loc[gone, 'study'].nunique()} studies touched)")
            R = R[~gone]
            M = M[list(R.index)]
        self.R = EV.qc(M, R)
        self.C, self.cond = EV.condition_means(M, self.R)
        self.gf = EV.gene_filter(self.C, self.cond)
        ctl = EV.control_columns(self.cond, EV._read(decisions_file()),
                                 EV._read(os.path.join(rna, "sample_design.tsv")))
        design = None
        if extra_rna:
            from . import batch_methods as BM
            design = BM.design_from_samples(EV._read(os.path.join(rna, "sample_design.tsv")),
                                            self.cond, self.R[self.R["pass"]])
            log(f"E23 lineage design: {list(design.columns)}, "
                f"{int((design.sum(axis=1) > 0).sum()) if design.shape[1] else 0} of "
                f"{len(self.cond)} conditions placed")
        self.reps = EV.representations(M, self.R, self.C, self.cond, self.gf.index[self.gf["keep"]], ctl,
                                       extra=extra_rna, design=design, log=log if extra_rna else None)
        if tvn:                                # E24 arms, opt-in like extra_rna
            from . import batch_methods as BM
            self.reps.update(BM.tvn_representations(M, self.R, self.C, self.cond, self.gf.index[self.gf["keep"]],
                                                    ctl, log=log))
        self.M = M
        self.cfg = json.load(open(os.path.join(select_dir(), "final.json")))["chosen"]
        views = {"current": [], "b": ["rna_centred"], "c": ["rna_contrasts"], "d": ["rna_centred", "rna_contrasts"]}
        key = {"rna_centred": "b", "rna_contrasts": "c"}
        self.ev = {v: EV.as_view(*self.reps[key[v]], self.ids) for v in views[self.cfg["rna"]]}

    def weights(self) -> dict:
        """Weights of the chosen strategy per view."""
        w = {k: self.cfg["new_kinds"] for k in NEW_KINDS}
        w["protein_abundance"] = self.cfg["protein"]
        w["transcript"] = 2.0 if self.cfg["rna"] == "current" else 0.0
        w.update({v: 2.0 for v in self.ev})
        return w

    def run(self, seed=0, drop_cols=(), extra_keep=None, nodes=None, ev=None, extra=None, read=False):
        """The chosen strategy (`cluster_all.cluster_all`). extra_keep: {extra view: kept-feature mask or False}."""
        extras = dict(self.extra if extra is None else extra)
        extras.update(self.ev if ev is None else ev)
        for v, keep in (extra_keep or {}).items():
            if v not in extras:
                continue
            if keep is False or (hasattr(keep, "sum") and keep.sum() == 0):
                extras.pop(v)
                continue
            A, scale, fill = self.CA._unpack(extras[v])
            extras[v] = self.CA.ExtraView(A[:, keep], None if scale is None else np.asarray(scale)[keep], fill) \
                if fill or scale is not None else A[:, keep]
        return self.CA.cluster_all(self.nodes if nodes is None else nodes, weights=self.weights(), extras=extras,
                                   exclude=self.drop | set(drop_cols), min_cover=self.cfg["min_cover"],
                                   labels=None if read else {}, seed=seed, expression=())

    def final_parts(self) -> dict:
        """{seed: partition} of the chosen strategy, as cluster_all_select stored them."""
        z = np.load(os.path.join(select_dir(), "partitions.npz"), allow_pickle=True)
        key = json.dumps(self.cfg, sort_keys=True)
        return {int(k.rsplit("|", 1)[1]): z[k] for k in z.files if k.startswith(key + "|")}

    def used_columns(self) -> list:
        """[(view, column or feature index)] of every column with weight > 0 in the chosen strategy."""
        w = self.weights()
        views = self.CA.feature_views(self.nodes, self.drop, min_cover=self.cfg["min_cover"])
        out = [(v, c) for v, cols in views.items() if w.get(v, self.CA.default_weights([v])[v]) > 0 for c in cols]
        for v, X in {**self.extra, **self.ev}.items():
            if w.get(v, self.CA.default_weights([v])[v]) > 0:
                A, _s, _f = self.CA._unpack(X)
                out += [(v, j) for j in range(A.shape[1])]
        return out


# ============================================================================================ known pairs
def pair_sets(idx: dict, labels_directory: str | None = None) -> dict:
    """{pair set: unique sorted (i, j) row pairs} of known interacting pairs, `idx` mapping gene id -> row."""
    d = labels_directory or labels_dir()
    out = {}
    xl = pd.read_parquet(os.path.join(HERE, "data", "crosslink_models.parquet"))
    out["crosslink (XL-MS, measured)"] = xl[["gene_a", "gene_b"]]
    s = pd.read_parquet(os.path.join(d, "pairs_string_measured_in_toxoplasma.parquet"))
    out["STRING, measured in Toxoplasma"] = s[["gene_a", "gene_b"]]
    s = pd.read_parquet(os.path.join(d, "pairs_string_copied_by_orthology.parquet"))
    out["STRING, copied by orthology"] = s.loc[s["combined_score"] >= 700, ["gene_a", "gene_b"]]
    c = pd.read_parquet(os.path.join(d, "pairs_corum_copied_by_orthology.parquet"))
    out["CORUM, copied by orthology"] = c[["gene_a", "gene_b"]]
    clean = {}
    for k, t in out.items():
        a = t["gene_a"].astype(str).map(idx)
        b = t["gene_b"].astype(str).map(idx)
        ok = a.notna() & b.notna() & (a != b)
        P = np.c_[a[ok].astype(int), b[ok].astype(int)]
        clean[k] = np.unique(np.sort(P, axis=1), axis=0) if len(P) else np.zeros((0, 2), int)
    return clean


# ============================================================================================ scoring
def bh(p) -> np.ndarray:
    """Benjamini-Hochberg q-values (NaN stays NaN)."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return q
    v = p[ok]
    order = np.argsort(v)
    ranked = v[order] * len(v) / (np.arange(len(v)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(v)
    out[order] = np.minimum(ranked, 1)
    q[ok] = out
    return q


def recovery_f1(c_full, y, kind, train, val) -> tuple:
    """Macro F1 on validation genes of 'in a cluster enriched (training genes, BH q < 0.05) for my class'.

    Binary labels score the minority class only; a class with no validation gene is left out, a class no
    cluster calls scores 0. Returns (macro F1, {class: F1})."""
    r = recovery_prf(c_full, y, kind, train, val)
    return r["f1"], r["per_class"]


def score_prf(full, labels: dict, train, val) -> dict:
    """Mean over labels of recovery F1, precision and recall (`recovery_prf`), per label, and the largest cluster
    share. Precision beside F1: recall alone rewards a few giant clusters."""
    per = {n: recovery_prf(full, y, kind, train, val) for n, (y, kind) in labels.items()}
    on = full[full >= 0]
    out = {k: float(np.nanmean([p[k] for p in per.values()])) for k in ("f1", "precision", "recall")}
    out["per_label"] = {n: p["f1"] for n, p in per.items()}
    out["largest"] = float(np.bincount(on).max() / len(on)) if len(on) else 1.0
    return out


def recovery_prf(c_full, y, kind, train, val) -> dict:
    """`recovery_f1` with its macro precision and recall: {"f1", "precision", "recall", "per_class" (F1)}."""
    from scipy.stats import hypergeom
    tr = train & pd.notna(y) & (c_full >= 0)
    counts = pd.Series(y[tr]).value_counts()
    if len(counts) < 2:
        return {"f1": np.nan, "per_class": {}, "precision": np.nan, "recall": np.nan}
    classes = [counts.index[-1]] if kind == "binary" else list(counts.index)
    N = int(tr.sum())
    keys, ps = [], []
    for k in np.unique(c_full[tr]):
        m = tr & (c_full == k)
        n = int(m.sum())
        for cls in classes:
            x = int((y[m] == cls).sum())
            if x:
                keys.append((k, cls))
                ps.append(hypergeom.sf(x - 1, N, int(counts[cls]), n))
    q = bh(np.array(ps)) if ps else np.array([])
    enr: dict = {}
    for (k, cls), qq in zip(keys, q):
        if qq < 0.05:
            enr.setdefault(cls, set()).add(k)
    va = val & pd.notna(y)
    per, prec, rec = {}, {}, {}
    for cls in classes:
        truth = va & (y == cls)
        pred = va & np.isin(c_full, list(enr.get(cls, set())))
        tp = int((truth & pred).sum())
        p = tp / pred.sum() if pred.sum() else 0.0
        r = tp / truth.sum() if truth.sum() else np.nan
        per[cls] = 2 * p * r / (p + r) if (p + r) and np.isfinite(r) else 0.0
        if np.isfinite(r):
            prec[cls], rec[cls] = p, r
    vals = [v for v in per.values() if np.isfinite(v)]
    return {"f1": (float(np.mean(vals)) if vals else np.nan), "per_class": per,
            "precision": float(np.mean(list(prec.values()))) if prec else np.nan,
            "recall": float(np.mean(list(rec.values()))) if rec else np.nan}


def score_partition(full, labels: dict, train, val) -> tuple:
    """(mean recovery F1 over labels, {label: F1}, largest cluster share) of a partition of every gene."""
    f1 = {n: recovery_f1(full, y, kind, train, val)[0] for n, (y, kind) in labels.items()}
    on = full[full >= 0]
    largest = float(np.bincount(on).max() / len(on)) if len(on) else 1.0
    return float(np.nanmean(list(f1.values()))), f1, largest
