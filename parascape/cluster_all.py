"""Cluster genes on ALL the information ParaScape holds, or on a chosen part of it (Einar, 2026-11-30).

"In parascape i want to be able to take all the information or all the relevant information and
cluster it." This is that: every numeric column of the gene table, grouped into kinds of
information (`information_categories`), plus the protein-language, secondary-structure and 3Di
views when their files are present, clustered with the strategy that won the Infer benchmark on
genes it had never seen (E15, `scripts/infer_bench/e15_global_search.py`, 2026-11-28):

* one block per kind of information: median fill inside the genes the block covers (half its
  columns measured), z-scored, then scaled by ``weight / sqrt(columns)`` so a kind with many
  columns does not outvote one with few;
* the blocks side by side, every column kept (`COMPONENTS` None: no PCA, and `WHITEN` False);
* a cosine k-nearest-neighbour graph, community detection with 5 seeds, and the consensus cut from
  the co-association of the seeds (average linkage on 1 - co-association). The default
  (`DEFAULT_METHOD`) is Leiden CPM at resolution 0.005 on 15 neighbours, chosen by the
  clustering-settings search (`cluster_search`, Infer benchmark E24); E15's Louvain at resolution
  3.97 on 10 neighbours remains available as ``method="louvain"``.

E15 chose the weights for the kinds it tested; every kind it did not test (place, modification,
domain, measured structure, host response, phenotype) starts at `NEW_VIEW_WEIGHT` (0.5, chosen on
development genes). All are adjustable.

Never features: names and accessions (`identity`), study effort (`attention`), what a protein is
held to do (`function`, a label), the literature findings and their counts (``lit_*``), and every
column of a slot whose role is not ``feature`` (`slots.json`: targets such as the STRING / CORUM
modules, metadata such as adjusted p-values, and the slots marked never). Labels are read AGAINST
the clusters, never used to make them.

Per gene: the cluster and a confidence (mean co-association with the rest of its cluster, as in
`methods.benchmarked`). Per cluster: size, cohesion, the known labels it is enriched for
(hypergeometric, Benjamini-Hochberg), each with its enrichment over what the same choice gives on
shuffled labels (not over 1: a small cluster wins a best-class fold by its shape alone), and the
kinds of information that drive it (how far the cluster stands from the other genes in each block,
in standard deviations, against a random group of the same size).

Validation on untouched gene families: `scripts/infer_bench/cluster_all_validate.py`.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

#: The kinds of information that become views, in the order they are shown. A column with several
#: categories joins the first of these it carries (the rule `methods.view_scale` uses).
VIEW_ORDER = ("transcript", "translation", "chromatin", "protein_abundance", "modification", "fitness",
              "place", "interaction", "sequence", "structure_computed", "structure_measured",
              "conservation", "strain_variation", "lineage", "domain", "host_response", "phenotype")
#: Views that are not columns of the gene table.
EXTRA_VIEWS = ("esm", "secondary_structure", "3di")
#: Categories that never make a cluster: names, study effort, and the functional annotations that
#: are themselves labels.
NOT_FEATURE_CATEGORIES = ("identity", "attention", "function")
#: Column prefixes that are labels or literature counts, whatever category they carry.
LABEL_PREFIXES = ("lit_",)

#: Plain names for the views, for the screen.
VIEW_NAMES = {
    "transcript": "RNA levels", "translation": "translation", "chromatin": "chromatin",
    "protein_abundance": "protein amounts", "modification": "modifications", "fitness": "fitness screens",
    "place": "location", "interaction": "partners", "sequence": "sequence features",
    "structure_computed": "predicted structure", "structure_measured": "measured structure",
    "conservation": "conservation", "strain_variation": "between-strain variation",
    "lineage": "lineage breadth", "domain": "domains", "host_response": "host response",
    "phenotype": "phenotypes", "esm": "protein language model", "secondary_structure": "secondary structure",
    "3di": "fold alphabet (3Di)", "rna_samples": "RNA-seq runs", "rna_conditions": "RNA-seq conditions",
    "rna_centred": "RNA-seq, centred within each study", "rna_contrasts": "RNA-seq, against controls",
    "rna_presence": "RNA-seq, switched on or off", "ms_presence": "protein detected or not",
}

#: E15 chosen strategy (infer_bench/e15_2026_11_28/real/final.json, the finalist with the best F1 x stability).
E15_WEIGHTS = {"transcript": 2.0, "translation": 2.0, "chromatin": 0.0, "protein_abundance": 0.0,
               "fitness": 0.0, "interaction": 2.0, "sequence": 1.5, "structure_computed": 1.5,
               "conservation": 1.0, "esm": 1.5, "secondary_structure": 0.5, "3di": 0.5}
E15_KNN = 10
E15_RESOLUTION = 3.972487570387013
E15_CONSENSUS = 5
#: Scale every principal component to the same spread (Einar, 2026-12-31: the profile takes the components
#: holding 99 % of the variance, NOT whitened, and that is the default). Whitening scored a normalised AUPRC
#: of 49.1 against 66.5 for the same components unwhitened (controls/auprc_components.jsonl); the network page
#: has not offered a whitened arm since 2026-12-30, and `live_compute.PAPER_SPEC` already reads `b_pca99`.
#: `PUBLISHED_V1_SPEC` (feature step `a_whitened424`) is the build that used True.
WHITEN = False
#: How many principal components the profile keeps. None = no PCA at all, every weighted column kept
#: (Einar 2026-12-31: "no PCA is as good as PCA so we should default to no PCA and all features").
#: Every column scored 66.52 against 66.51 for the 99 % PCA on the held-out label tasks, a tie, so the
#: profile keeps the columns themselves rather than discarding directions for no measured gain.
#: 0.99 reproduces the PCA profile (`b_pca99`, or `a_whitened424` with whiten=True).
COMPONENTS = None
#: Weight of a view E15 did not test.
#: Weight of a view E15 did not test (modification, domain, measured structure, host response, phenotype,
#: place). 0.5 was chosen on development genes by cluster_all_select.py (2026-11-30; 1.0 before).
NEW_VIEW_WEIGHT = 0.5

#: The views E17 (leave-one-view-out, infer_bench/e17_2026_11_30/view_importance.csv) found to count,
#: stably and above the shuffled-label control, for each known label. "Relevant" is their union.
USEFUL_FOR = {
    "KEGG pathway (copied by orthology)": ("conservation", "esm", "structure_computed"),
    "cell-cycle phase": ("interaction", "transcript"),
    "compartment (papers)": ("3di", "conservation", "secondary_structure", "sequence", "structure_computed",
                             "transcript", "translation"),
    "complex (CORUM human, copied by orthology)": ("esm", "translation"),
    "effect on host": ("3di", "conservation", "interaction", "secondary_structure", "translation"),
    "enzymatic function (EC class)": ("3di", "esm"),
    "host-facing (papers)": ("3di", "interaction", "transcript"),
    "hyperLOPIT niche": ("3di", "conservation", "esm", "structure_computed", "transcript"),
    "hyperLOPIT niche (copied by orthology)": ("esm",),
    "interaction module (STRING, copied by orthology)": ("esm", "structure_computed"),
    "interaction module (STRING, measured in Toxoplasma)": ("conservation", "interaction", "structure_computed",
                                                            "transcript"),
}
RELEVANT = tuple(v for v in VIEW_ORDER + EXTRA_VIEWS if any(v in s for s in USEFUL_FOR.values()))

#: RNA-seq representations added by default (`expression_views`); () = the published table columns only.
#: Set from the normalisation benchmark (scripts/infer_bench/cluster_all_normalisation.py).
#: 2026-11-30 selection: the runs against their matched controls ("c") replace the table columns.
DEFAULT_EXPRESSION = ("c",)
MIN_GENES = 50
#: Share of genes a column must measure to be used (E15 and figure 6 used 0.2). Set by the selection on
#: development genes (scripts/infer_bench/cluster_all_select.py).
MIN_COVER = 0.2
#: Item 122 (on/off genes, Einar 2026-12-05). Presence / absence views: per study and condition, detected or
#: not, centred within the study (`expression_views.presence`, `ms_genes.presence_view`). They add
#: information about genes already placed and never decide which genes are placed: a gene covered by them
#: alone is not clustered, so turning them on does not change the gene universe.
ADDON_VIEWS = ("rna_presence", "ms_presence")
#: Presence / absence views by default (decided by scripts/infer_bench/on_off_genes.py).
DEFAULT_PRESENCE = False
#: Weight of each presence view when used (chosen on development genes by on_off_genes.py).
PRESENCE_WEIGHT = 0.5
#: How a view fills its missing values: {view: "median" | "censored"}; a view not named takes "median"
#: (E15). "censored" applies only to the columns starting with CENSORED_PREFIXES (the uniform MS re-search,
#: where missing means not detected): a missing value is drawn below the detected values of that column
#: (Perseus-style down-shifted normal, CENSOR_SHIFT SD below the mean, CENSOR_WIDTH SD wide, seeded, never
#: above the lowest detected value), and such a column counts as measured for every gene.
DEFAULT_MISSING: dict = {}
CENSORED_PREFIXES = ("msu_",)
CENSOR_SHIFT = 1.8
CENSOR_WIDTH = 0.3
STRUCTURE_DIR = os.environ.get("PARASCAPE_STRUCTURE_SEQS", "/media/carruthers/mnt2/parascape/structure_seqs")


# ------------------------------------------------------------------------------------------- columns
def excluded_columns(nodes: pd.DataFrame) -> dict:
    """Every column of `nodes` that may never make a cluster, with the reason, in plain words."""
    from . import information_categories as IC
    out = {}
    for c in nodes.columns:
        cats = set(IC.categories_of(str(c)))
        if str(c).startswith(LABEL_PREFIXES):
            out[c] = "a literature finding or count: a label, never a feature"
        elif cats & set(NOT_FEATURE_CATEGORIES):
            out[c] = f"{', '.join(sorted(cats & set(NOT_FEATURE_CATEGORIES)))}: never a feature"
    try:
        from . import slots as SL
        for slot in SL.all_slots():
            if slot.role == "feature":
                continue
            for c in SL.declared_columns(nodes, slot):
                out.setdefault(c, f"{slot.name}: a {slot.role} slot, never a feature")
    except Exception:                                   # the catalogue is optional in a bare checkout
        pass
    return out


def _view_of(column: str):
    from . import information_categories as IC
    own = IC.categories_of(str(column))
    return next((v for v in VIEW_ORDER if v in own), None)


def feature_views(nodes: pd.DataFrame, exclude=(), min_genes: int = MIN_GENES, min_cover: float | None = None,
                  censored=()) -> dict:
    """{view: [columns]} over every usable numeric column: measured for >= `min_genes` genes and at least
    `min_cover` of all genes (None: MIN_COVER), not constant, not excluded (`excluded_columns`, plus
    `exclude`). Columns starting with a prefix in `censored` (missing = not detected, filled below the
    detected values) need only `min_genes`: every gene counts as measured in them."""
    min_cover = MIN_COVER if min_cover is None else min_cover
    floor = min_genes
    min_genes = max(min_genes, int(np.ceil(min_cover * len(nodes))))
    censored = tuple(censored)
    banned = set(excluded_columns(nodes)) | set(exclude)
    views: dict = {}
    for c in nodes.columns:
        if c in banned or pd.api.types.is_bool_dtype(nodes[c]) or not pd.api.types.is_numeric_dtype(nodes[c]):
            continue
        x = nodes[c]
        need = floor if censored and str(c).startswith(censored) else min_genes
        if x.notna().sum() < need or x.nunique(dropna=True) < 2:
            continue
        v = _view_of(c)
        if v is not None:
            views.setdefault(v, []).append(c)
    return {v: views[v] for v in VIEW_ORDER if v in views}


def extra_views(gene_ids, which=EXTRA_VIEWS, structure_dir: str = STRUCTURE_DIR) -> dict:
    """{view: genes x features} for the views that are not columns, where their files exist.

    The same features as figure 6 and E15 (`scripts/build_information_matrix.extra_views`): the
    ESM-2 embedding, helix / strand / coil composition with its nine transitions, and the 20-letter
    3Di composition of the predicted fold. A missing file leaves the view out, quietly."""
    ids = pd.Index(pd.Series(gene_ids).astype(str))
    out = {}
    if "esm" in which:
        try:
            from . import paths
            path = paths.cache_file("esm_features.parquet")
            if not os.path.exists(path):
                path = os.path.join(os.path.dirname(__file__), "data", "esm_features.parquet")
            e = pd.read_parquet(path)
            if "gene_id" in e.columns:
                e = e.set_index("gene_id")
            out["esm"] = e.reindex(ids).to_numpy(float)
        except Exception:
            pass
    ssp = os.path.join(structure_dir, "secondary_structure.parquet")
    if "secondary_structure" in which and os.path.exists(ssp):
        s = pd.read_parquet(ssp).drop_duplicates("gene_id").set_index("gene_id")
        di = ["HH", "HE", "HC", "EH", "EE", "EC", "CH", "CE", "CC"]

        def comp(seq):
            n = max(len(seq), 1)
            pairs = [seq[i:i + 2] for i in range(len(seq) - 1)]
            m = max(len(pairs), 1)
            return [seq.count(c) / n for c in "HEC"] + [pairs.count(d) / m for d in di]
        ss = np.array([comp(x) for x in s["ss"]])
        out["secondary_structure"] = pd.DataFrame(ss, index=s.index).reindex(ids).to_numpy(float)
    fa = os.path.join(structure_dir, "3di.fasta")
    if "3di" in which and os.path.exists(fa) and os.path.exists(ssp):
        seqs, name = {}, None
        with open(fa) as fh:
            for ln in fh:
                ln = ln.strip()
                if ln.startswith(">"):
                    name = ln[1:].split()[0]
                elif name:
                    seqs[name] = seqs.get(name, "") + ln
        sp = pd.read_parquet(ssp)
        acc2gene = dict(zip(sp["uniprot"], sp["gene_id"]))
        rows = {}
        for k, v in seqs.items():
            g = acc2gene.get(k.split("-")[1] if k.startswith("AF-") else k)
            if g:
                n = max(len(v), 1)
                rows[g] = [v.count(c) / n for c in "ACDEFGHIKLMNPQRSTVWY"]
        if rows:
            out["3di"] = pd.DataFrame.from_dict(rows, orient="index").reindex(ids).to_numpy(float)
    return out


def default_weights(views) -> dict:
    """E15 weights for the views E15 tested; NEW_VIEW_WEIGHT for every other view."""
    return {v: float(E15_WEIGHTS.get(v, NEW_VIEW_WEIGHT)) for v in views}


# ------------------------------------------------------------------------------------------- blocks
def censored_fill(X: np.ndarray, columns, seed: int = 0) -> np.ndarray:
    """X with the missing values of `columns` (boolean mask) drawn below the detected values of each column.

    Left-censored (missing = not detected): Perseus-style normal CENSOR_SHIFT SD below the column mean and
    CENSOR_WIDTH SD wide, capped at the lowest detected value, one seeded generator per column."""
    X = np.array(X, float, copy=True)
    for j in np.flatnonzero(np.asarray(columns, bool)):
        x = X[:, j]
        seen = x[np.isfinite(x)]
        holes = ~np.isfinite(x)
        if not holes.any() or len(seen) < 2:
            continue
        mu, sd = float(seen.mean()), float(seen.std())
        draw = np.random.default_rng(seed * 1009 + j).normal(mu - CENSOR_SHIFT * sd, CENSOR_WIDTH * sd, holes.sum())
        x[holes] = np.minimum(draw, seen.min())
    return X


#: How much of a view a gene must actually be measured in to be kept in it at all. A gene below
#: this is blanked across the WHOLE view, including the columns that did measure it, so the number
#: decides how much real data is discarded: at 0.5 the proteomics view keeps 3,005 genes of the
#: 5,317 that have a measurement. Nobody chose 0.5; it was written inline. It is a module constant
#: so that f2_build_setting can sweep it and the figure can show what each value is worth
#: (Einar 2026-12-21).
MIN_MEASURED = 0.5


#: How a hole is filled once a gene is kept. "median" puts the column median in every hole, so
#: every gene missing from that column gets the SAME number and genes that are missing together
#: become artificially similar: the fill invents structure. "draw" takes an independent random
#: value from the observed values of that column instead, so two filled genes have no reason to
#: agree. Drawing adds no information -- a heavily filled gene is close to noise either way -- but
#: noise dilutes a gene toward no signal rather than inventing a relationship, and running several
#: draws says how much a result depends on what was invented (Einar 2026-12-21).
FILL = "median"
#: which draw this build is. block() takes its own `seed` for the censored fill, so the two are
#: combined: a build with a different FILL_SEED invents different numbers everywhere, which is
#: what makes several builds an estimate of how much a result depends on the invention.
FILL_SEED = 0


def measured_mask(X: np.ndarray, extra: bool = False, min_measured: float | None = None,
                  censored=None) -> np.ndarray:
    """True where a value was actually MEASURED, as `block` sees it before anything is filled.

    `block` returns one array in which a measured value and an invented one look the same, so
    nothing downstream can tell them apart: a test that scores a model against a filled value is
    scoring it against a number the pipeline made up, and with median fill those numbers are
    trivially predictable because a column fills every hole with one value. This records the
    difference so a score can be taken on measurements only (Einar 2026-12-21)."""
    X = np.asarray(X, float)
    seen = ~np.isnan(X)
    if censored is not None and np.any(censored):
        seen = seen | np.asarray(censored, bool)
    want = MIN_MEASURED if min_measured is None else float(min_measured)
    cover = (seen.all(axis=1) if extra
             else (seen.mean(axis=1) >= want if want > 0 else seen.any(axis=1)))
    out = np.zeros(X.shape, bool)
    out[cover] = seen[cover]
    return out


def block(X: np.ndarray, extra: bool = False, scale=None, censored=None, seed: int = 0,
          min_measured: float | None = None, fill: str | None = None) -> np.ndarray:
    """One view prepared as E15 prepares it: rows outside its coverage NaN, median fill, z-score.

    Coverage: a table view covers a gene with at least half its columns measured; an extra view a
    gene with every feature present. `scale` multiplies the z-scored columns (per-column weights, e.g.
    1/sqrt(columns of a study) so that every study counts the same inside one view). `censored`: a
    boolean mask of left-censored columns (`censored_fill`), filled before coverage and z-scoring, so
    they count as measured for every gene."""
    X = np.asarray(X, float)
    if censored is not None and np.any(censored):
        X = censored_fill(X, censored, seed)
    want = MIN_MEASURED if min_measured is None else float(min_measured)
    # at 0 a gene is kept if it was measured even once; the holes are then median filled below,
    # so a low setting trades invented values for coverage and the sweep says which costs more
    cover = (~np.isnan(X).any(axis=1) if extra
             else ((~np.isnan(X)).mean(axis=1) >= want if want > 0
                   else (~np.isnan(X)).any(axis=1)))
    Xc = X[cover].copy()
    if not extra:
        med = np.nanmedian(Xc, axis=0) if len(Xc) else np.zeros(X.shape[1])
        med = np.where(np.isfinite(med), med, 0.0)
        holes = np.isnan(Xc)
        how = FILL if fill is None else str(fill)
        if how == "draw" and len(Xc):
            # one independent value per hole, drawn from what that column actually measured, so
            # no two filled genes share a number by construction
            rng = np.random.default_rng((FILL_SEED, seed))
            rows, colsj = np.where(holes)
            vals = np.empty(len(rows), float)
            for j in np.unique(colsj):
                seen = Xc[~holes[:, j], j]
                where = colsj == j
                vals[where] = (rng.choice(seen, size=int(where.sum()), replace=True)
                               if len(seen) else med[j])
            Xc[rows, colsj] = vals
        else:
            Xc[holes] = np.take(med, np.where(holes)[1])
    sd = Xc.std(axis=0) if len(Xc) else np.ones(X.shape[1])
    sd[sd == 0] = 1.0
    Xc = (Xc - (Xc.mean(axis=0) if len(Xc) else 0)) / sd
    if scale is not None:
        Xc = Xc * np.asarray(scale, float)[None, :]
    out = np.full(X.shape, np.nan, dtype=np.float32)
    out[cover] = Xc
    return out


@dataclass
class ExtraView:
    """A view that is not columns of the gene table, with how to prepare it.

    `fill`: treat it like a table view (cover = half the columns measured, median fill) rather than
    requiring every feature. `scale`: per-column multipliers after z-scoring."""
    X: np.ndarray
    scale: np.ndarray | None = None
    fill: bool = False


def _unpack(X):
    if isinstance(X, ExtraView):
        return X.X, X.scale, X.fill
    return X, None, False


def _covered(X) -> int:
    A, _s, fill = _unpack(X)
    ok = (~np.isnan(A)).mean(axis=1) >= 0.5 if fill else ~np.isnan(A).any(axis=1)
    return int(ok.sum())


def view_blocks(nodes: pd.DataFrame, views: dict, extras: dict, missing: dict | None = None, seed: int = 0) -> dict:
    """{view: prepared block} for the table views then the extra views. `missing`: {view: "censored"} for the
    views whose CENSORED_PREFIXES columns are left-censored (None: DEFAULT_MISSING)."""
    missing = DEFAULT_MISSING if missing is None else missing
    out = {}
    for v, cols in views.items():
        cens = (np.array([str(c).startswith(CENSORED_PREFIXES) for c in cols])
                if missing.get(v, "median") == "censored" else None)
        out[v] = block(nodes[cols].to_numpy(float), censored=cens, seed=seed)
    for v, X in extras.items():
        A, scale, fill = _unpack(X)
        out[v] = block(A, extra=not fill, scale=scale)
    return out


def weighted(blocks: dict, weights: dict, universe=None) -> tuple:
    """The weighted blocks side by side (NaN kept) and the genes they place: those with at least half the
    weighted columns of the non-add-on views measured (ADDON_VIEWS never decide it), or, when `universe`
    (a boolean mask over genes) is given, exactly those genes."""
    use = [(v, b) for v, b in blocks.items() if weights.get(v, 0.0) > 0 and b.shape[1]]
    if not use:
        raise ValueError("no information left to cluster: every chosen view has weight 0")
    parts = [b * weights[v] / np.sqrt(max(b.shape[1], 1)) for v, b in use]
    X = np.hstack(parts)
    if universe is not None:
        return X, np.flatnonzero(np.asarray(universe, bool))
    core = [p for (v, _b), p in zip(use, parts) if v not in ADDON_VIEWS] or parts
    rows = np.flatnonzero((~np.isnan(np.hstack(core))).mean(axis=1) >= 0.5)
    return X, rows


def embed(blocks: dict, weights: dict, universe=None, whiten: bool = WHITEN,
          components=COMPONENTS):
    """The weighted blocks side by side, by default every column (no PCA). Returns (embedding, rows it
    covers); `universe` as in `weighted`.

    :param components: what PCA keeps: None (default, `COMPONENTS`) does no PCA and keeps every weighted
        column; a float is the share of the variance to hold (0.99 = the former profile); an int is a
        number of components.

    :param whiten: scale every component to the same spread. Default False (`WHITEN`): whitening scored
        a normalised AUPRC of 49.1 against 66.5 for the same components unwhitened
        (controls/auprc_components.jsonl), and the staircase of figure 2 kept the unwhitened profile at
        its representation level. True reproduces the first published build (`a_whitened424`).
    """
    from sklearn.decomposition import PCA
    E, rows = weighted(blocks, weights, universe)
    E = np.nan_to_num(E[rows]).astype(np.float64)
    if components is not None and E.shape[1] > 2:
        E = PCA(n_components=components, whiten=bool(whiten), random_state=0).fit_transform(E)
    return E, rows


def presence_views(gene_ids, log=None) -> dict:
    """{view: ExtraView} of the presence / absence views (RNA-seq runs, MS re-search), where they load."""
    log = log or (lambda *_a: None)
    out = {}
    try:
        from . import expression_views as EV
        out.update(EV.build(gene_ids, which=("p",), log=log))
    except Exception as error:                          # the runs are an optional part of the data
        log(f"RNA-seq presence not used ({error})")
    try:
        from . import ms_genes as MG
        v = MG.presence_view(gene_ids)
        if v is not None:
            out["ms_presence"] = v
    except Exception as error:
        log(f"MS presence not used ({error})")
    return out


def _prepare(nodes, views, weights, extras, exclude, expression, min_cover, log, missing=None, presence=None,
             universe=None, seed=0, gene_thresholds: dict | None = None, report: dict | None = None,
             whiten: bool = WHITEN, components=COMPONENTS):
    """The chosen views prepared and weighted, and the integrated embedding (shared by clustering and
    label transfer, so both read the same information). `gene_thresholds`, `report`: `cluster_all`."""
    missing = DEFAULT_MISSING if missing is None else dict(missing)
    presence = DEFAULT_PRESENCE if presence is None else presence
    censored = CENSORED_PREFIXES if "censored" in missing.values() else ()
    table_views = feature_views(nodes, exclude, min_cover=min_cover, censored=censored)
    if extras is None:
        log("Reading the sequence and structure views")
        extras = extra_views(nodes["gene_id"] if "gene_id" in nodes else nodes.index)
    expression = DEFAULT_EXPRESSION if expression is None else tuple(expression)
    if expression:
        try:
            from . import expression_views as EV
            log("Reading the RNA-seq runs (quality checks, condition means)")
            more = EV.build(nodes["gene_id"].astype(str), which=expression, log=log,
                            report=report, **dict(gene_thresholds or {}))
            extras = {**extras, **more}
            # The runs replace the published expression columns: the weight asked for "transcript" (RNA
            # levels) goes to the runs, and the table columns are left out.
            given = dict(weights or {})
            w_rna = given.pop("transcript", E15_WEIGHTS["transcript"])
            weights = {**given, "transcript": 0.0, **{v: w_rna for v in more}}
        except Exception as error:                      # the runs are an optional part of the data
            log(f"RNA-seq runs not used ({error}); the published expression columns stand in")
    if presence:
        log("Reading which genes are switched on or off between conditions")
        more = presence_views(nodes["gene_id"].astype(str) if "gene_id" in nodes else nodes.index, log)
        extras = {**extras, **more}
        weights = {**{v: PRESENCE_WEIGHT for v in more}, **dict(weights or {})}
    extras = {v: X for v, X in extras.items() if _covered(X) >= MIN_GENES}
    chosen = choose_views(list(table_views) + list(extras), views)
    w = default_weights(chosen)
    for v, x in (weights or {}).items():
        if v in w:
            w[v] = float(x)
    used = {v: table_views[v] for v in chosen if v in table_views}
    used_extra = {v: extras[v] for v in chosen if v in extras}
    log(f"Preparing {len(used) + len(used_extra)} kinds of information "
        f"({sum(len(c) for c in used.values())} columns)")
    blocks = view_blocks(nodes, used, used_extra, missing, seed)
    E, rows = embed(blocks, w, universe, whiten=whiten, components=components)
    return used, used_extra, w, blocks, E, rows


# ------------------------------------------------------------------------------------------- partition
def _louvain(A, resolution: float, seed: int) -> np.ndarray:
    import networkx as nx
    g = nx.from_scipy_sparse_array(A)
    out = np.empty(A.shape[0], int)
    for c, m in enumerate(nx.community.louvain_communities(g, weight="weight", resolution=resolution,
                                                           seed=seed)):
        out[list(m)] = c
    return out


def _leiden(A, resolution: float, seed: int) -> np.ndarray:
    """Leiden communities (leidenalg, RBConfigurationVertexPartition, edge-weighted), as Brieflow clusters."""
    import igraph as ig
    import leidenalg as la
    from scipy.sparse import triu
    U = triu(A, k=1).tocoo()
    g = ig.Graph(n=A.shape[0], edges=list(zip(U.row.tolist(), U.col.tolist())))
    g.es["weight"] = U.data.tolist()
    p = la.find_partition(g, la.RBConfigurationVertexPartition, weights="weight", resolution_parameter=resolution,
                          seed=int(seed))
    return np.asarray(p.membership, int)


def _leiden_cpm(A, resolution: float, seed: int) -> np.ndarray:
    """Leiden with the constant Potts model (leidenalg CPMVertexPartition): a community must be denser than
    `resolution` (share of possible edges), so the size of the communities does not depend on the graph size."""
    import igraph as ig
    import leidenalg as la
    from scipy.sparse import triu
    U = triu(A, k=1).tocoo()
    g = ig.Graph(n=A.shape[0], edges=list(zip(U.row.tolist(), U.col.tolist())))
    g.es["weight"] = U.data.tolist()
    p = la.find_partition(g, la.CPMVertexPartition, weights="weight", resolution_parameter=resolution, seed=int(seed))
    return np.asarray(p.membership, int)


#: community detection on the kNN graph: "louvain" (networkx, E15), "leiden" (leidenalg modularity, Brieflow)
#: or "leiden_cpm" (leidenalg constant Potts model)
METHODS = {"louvain": _louvain, "leiden": _leiden, "leiden_cpm": _leiden_cpm}
#: Infer benchmark E23 (2026-12-01): Leiden at resolution 4 was not worse than Louvain on held-out genes.
#: Infer benchmark E24 (2026-12-01, hyperparameter search over inputs x methods x k x resolution, scored by
#: known interacting pairs, known gene sets and held-out F1 together): Leiden CPM at resolution 0.005 on the
#: k = 15 graph is the best set whose largest cluster stays <= 10 % of genes and whose F1 is kept; on held-out
#: genes its combined score is 1.132 (SD 0.010, 3 seeds) against 0.995 (SD 0.018) for Leiden 4 at k 10, with
#: F1 0.304 vs 0.300, known pairs in one cluster 0.429 vs 0.394 and known sets 0.232 vs 0.176 above random.
DEFAULT_METHOD = "leiden_cpm"
RESOLUTION = {"louvain": E15_RESOLUTION, "leiden": 4.0, "leiden_cpm": 0.005}
#: neighbours in the cosine kNN graph per method (E24: 15 for Leiden CPM; E15's 10 otherwise)
KNN = {"leiden_cpm": 15}


def default_knn(method: str | None = None) -> int:
    """Neighbours in the cosine kNN graph for `method` (default method if None): 15 for Leiden-CPM (E24), else E15's 10."""
    return KNN.get(method or DEFAULT_METHOD, E15_KNN)


def knn_graph(E: np.ndarray, k: int):
    """Symmetric, unweighted cosine k-nearest-neighbour graph (scipy CSR, 1.0 on every edge)."""
    from scipy.sparse import csr_matrix
    from sklearn.neighbors import NearestNeighbors
    n = len(E)
    _, ind = NearestNeighbors(n_neighbors=k + 1, metric="cosine").fit(E).kneighbors(E)
    r = np.repeat(np.arange(n), k)
    A = csr_matrix((np.ones(len(r)), (r, ind[:, 1:].ravel())), shape=(n, n))
    return ((A + A.T) > 0).astype(float)


def coassociation(runs) -> np.ndarray:
    """Share of the runs that put each pair of genes in one group (genes x genes, float32)."""
    runs = [np.asarray(r) for r in runs]
    n = len(runs[0])
    C = np.zeros((n, n), np.float32)
    for lab in runs:
        C += lab[:, None] == lab[None, :]
    C /= len(runs)
    return C


def consensus_cut(runs, C: np.ndarray | None = None) -> np.ndarray:
    """The consensus of several partitions: average linkage on 1 - co-association, cut at the median number of
    groups of the runs (one run: that run). Cluster numbers are not ordered; see `size_order`."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    runs = [np.asarray(r) for r in runs]
    if len(runs) == 1:
        return runs[0]
    kk = max(int(np.median([len(np.unique(lab)) for lab in runs])), 2)
    D = 1.0 - (coassociation(runs) if C is None else C)
    np.fill_diagonal(D, 0.0)
    part = fcluster(linkage(squareform(D, checks=False), method="average"), t=kk, criterion="maxclust") - 1
    del D
    return part


def size_order(part: np.ndarray) -> np.ndarray:
    """Old -> new cluster number, largest cluster 0 (ties keep their order)."""
    order = np.argsort(-np.bincount(part), kind="stable")
    new = np.empty_like(order)
    new[order] = np.arange(len(order))
    return new


def consensus_of_runs(runs) -> np.ndarray:
    """`consensus_cut` renumbered by size (int32): the consensus rule of `consensus_partition` on given runs."""
    part = consensus_cut(runs)
    return size_order(part)[part].astype(np.int32)


def consensus_partition(E: np.ndarray, knn: int | None = None, resolution: float | None = None,
                        consensus: int = E15_CONSENSUS, seed: int = 0, method: str | None = None,
                        on_run=None):
    """E15 clustering: cosine kNN graph, communities (`method`, Louvain or Leiden) with `consensus` seeds,
    average-linkage cut of 1 - co-association at the median seed group count. Returns (partition,
    confidence per gene, cohesion per cluster). `on_run(done, total)`, when given, is called after every seed run
    (progress of a long consensus; it may raise to stop the run). It does not change the result."""
    method = method or DEFAULT_METHOD
    if method not in METHODS:
        raise ValueError(f"unknown clustering method {method!r}; choose from {sorted(METHODS)}")
    resolution = RESOLUTION[method] if resolution is None else resolution
    knn = default_knn(method) if knn is None else knn
    n = len(E)
    A = knn_graph(E, min(knn, n - 1))
    total = max(consensus, 1)
    runs = []
    for b in range(total):
        runs.append(METHODS[method](A, resolution, seed + 97 * b))
        if on_run is not None:
            on_run(b + 1, total)
    C = coassociation(runs)
    part = consensus_cut(runs, C)
    confidence = np.full(n, np.nan)
    cohesion = {}
    for c in np.unique(part):
        m = np.flatnonzero(part == c)
        if len(m) < 2:
            cohesion[int(c)] = np.nan
            continue
        per = (C[np.ix_(m, m)].sum(axis=1) - 1.0) / (len(m) - 1)
        confidence[m] = per
        cohesion[int(c)] = float(per.mean())
    # Renumber by size, largest first, so cluster 0 is the largest everywhere it is shown.
    new = size_order(part)
    return new[part], confidence, {int(new[c]): v for c, v in cohesion.items()}


# ------------------------------------------------------------------------------------------- labels
def known_labels(nodes: pd.DataFrame) -> dict:
    """{plain label name: object array (None = unknown)} for the known labels in the gene table."""
    out = {}

    def col(name, c, transform=None):
        if c in nodes.columns:
            v = nodes[c].astype(object)
            if transform is not None:
                v = v.map(lambda x: transform(x) if pd.notna(x) else None)
            v = v.where(v.notna() & (v.astype(str).str.strip() != "") & ~v.astype(str).isin(
                ["nan", "None", "unassigned"]), None)
            if v.notna().sum() >= 10:
                out[name] = v.to_numpy(object)
    col("hyperLOPIT niche", "lopit_unified")
    col("hyperLOPIT niche (copied by orthology)", "ortholopit_label")
    col("cell-cycle phase", "cellcycle_phase")
    col("compartment (papers)", "lit_compartment", lambda x: None if "|" in str(x) else x)
    col("host-facing (papers)", "lit_host_facing", lambda x: "host-facing" if str(x) == "True" else None)
    col("enzymatic function (EC class)", "ec_number",
        lambda x: f"EC {str(x)[0]}" if str(x)[:1].isdigit() else None)
    col("interaction module (STRING, measured in Toxoplasma)", "string_module_measured")
    col("interaction module (STRING, copied by orthology)", "string_module_orthology")
    col("complex (CORUM human, copied by orthology)", "corum_complex_orthology")
    path = os.path.join(os.path.dirname(__file__), "data", "interaction_labels", "kegg_pathway_label.tsv")
    if os.path.exists(path) and "gene_id" in nodes.columns:
        t = pd.read_csv(path, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["label"]
        v = t.reindex(nodes["gene_id"].astype(str)).astype(object)
        out["KEGG pathway (copied by orthology)"] = v.where(v.notna(), None).to_numpy(object)
    return out


#: Labels whose own measurements sit in a view: with that view in the clustering, the label is partly an input.
LABEL_INPUTS = {"hyperLOPIT niche": ("place",), "hyperLOPIT niche (copied by orthology)": ("place",),
                "compartment (papers)": ("place",), "cell-cycle phase": ("transcript",)}


def _bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    if not len(p):
        return p
    order = np.argsort(p)
    ranked = p[order] * len(p) / (np.arange(len(p)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty_like(p)
    q[order] = np.minimum(ranked, 1)
    return q


def _counts(part, y_codes, n_clusters, n_classes):
    M = np.zeros((n_clusters, n_classes))
    np.add.at(M, (part, y_codes), 1)
    return M


def enrichment(partition: np.ndarray, labels: dict, shuffles: int = 20, seed: int = 0,
               q_max: float = 0.05) -> pd.DataFrame:
    """Every (cluster, label, class) enriched at BH q < `q_max` (hypergeometric, BH within each label).

    `fold` is the share of the cluster labelled genes in the class over the share overall.
    `fold_vs_shuffled` divides it by the fold the SAME choice (the class with the smallest p in that
    cluster) reaches when the label is shuffled among labelled genes, averaged over `shuffles` seeds:
    in a small cluster the best class beats 1 by shape alone, and that is the baseline to beat."""
    from scipy.stats import hypergeom
    rows = []
    rng = np.random.default_rng(seed)
    for name, y in labels.items():
        y = np.asarray(y, object)
        lab = np.flatnonzero((partition >= 0) & pd.notna(y))
        if len(lab) < 20:
            continue
        classes, codes = np.unique(y[lab].astype(str), return_inverse=True)
        if len(classes) < 1:
            continue
        part = partition[lab]
        nc = int(partition.max()) + 1
        N = len(lab)
        K = np.bincount(codes, minlength=len(classes)).astype(float)
        n_c = np.bincount(part, minlength=nc).astype(float)

        def best_fold(M):
            P = hypergeom.sf(M - 1, N, K[None, :], n_c[:, None])
            P = np.where(M > 0, P, 1.0)
            j = P.argmin(axis=1)
            with np.errstate(invalid="ignore", divide="ignore"):
                f = (M[np.arange(nc), j] / n_c) / (K[j] / N)
            return P, f

        M = _counts(part, codes, nc, len(classes))
        P, _ = best_fold(M)
        null = np.zeros(nc)
        for _b in range(shuffles):
            null += best_fold(_counts(part, rng.permutation(codes), nc, len(classes)))[1]
        null /= max(shuffles, 1)
        tested = M > 0
        q = np.ones_like(P)
        q[tested] = _bh(P[tested])
        for c, j in zip(*np.nonzero(tested & (q < q_max))):
            fold = (M[c, j] / n_c[c]) / (K[j] / N)
            rows.append({"cluster": int(c), "label": name, "class": classes[j], "genes": int(M[c, j]),
                         "labelled_in_cluster": int(n_c[c]), "fold": float(fold),
                         "fold_vs_shuffled": float(fold / null[c]) if null[c] > 0 else np.nan,
                         "p": float(P[c, j]), "q": float(q[c, j])})
    cols = ["cluster", "label", "class", "genes", "labelled_in_cluster", "fold", "fold_vs_shuffled", "p", "q"]
    return pd.DataFrame(rows, columns=cols).sort_values(["cluster", "q", "fold"], ascending=[True, True, False],
                                                        ignore_index=True)


def drivers(partition: np.ndarray, blocks: dict) -> pd.DataFrame:
    """How far each cluster stands from the other genes in each view, against a random group.

    `separation` is the distance between the cluster mean and the mean of the other genes in the
    view (z-scored, so in standard deviations per feature: norm / sqrt(features)), over the genes
    the view covers. `vs_random` divides it by what a random group of the same size gives,
    sqrt(1/m + 1/(N - m)): 1 means "no more apart than chance", 3 means three times that."""
    rows = []
    nc = int(partition.max()) + 1 if (partition >= 0).any() else 0
    for v, b in blocks.items():
        cov = ~np.isnan(b).any(axis=1) & (partition >= 0)
        if cov.sum() < 10:
            continue
        X = b[cov].astype(np.float64)
        p = partition[cov]
        N = len(p)
        tot = X.sum(axis=0)
        sums = np.zeros((nc, X.shape[1]))
        np.add.at(sums, p, X)
        m = np.bincount(p, minlength=nc).astype(float)
        for c in range(nc):
            if m[c] < 2 or N - m[c] < 2:
                continue
            d = sums[c] / m[c] - (tot - sums[c]) / (N - m[c])
            sep = float(np.linalg.norm(d) / np.sqrt(X.shape[1]))
            rows.append({"cluster": c, "view": v, "covered": int(m[c]), "separation": sep,
                         "vs_random": sep / np.sqrt(1 / m[c] + 1 / (N - m[c]))})
    return pd.DataFrame(rows, columns=["cluster", "view", "covered", "separation", "vs_random"])


# ------------------------------------------------------------------------------------------- the whole
@dataclass
class Result:
    """The clustering of all information and its reading."""
    partition: np.ndarray                    # cluster per gene, -1 = too little information
    confidence: np.ndarray                   # mean co-association with the rest of its cluster
    table: pd.DataFrame                      # one row per cluster
    enrichment: pd.DataFrame
    drivers: pd.DataFrame
    views: dict                              # view -> columns used (extra views: [])
    weights: dict
    settings: dict = field(default_factory=dict)
    embedding: np.ndarray | None = None      # the PCA profile of the clustered genes (rows)
    rows: np.ndarray | None = None           # which genes the embedding rows are
    blocks: dict | None = None               # the prepared views (z-scored, NaN where not covered)

    def genes(self, gene_ids) -> pd.DataFrame:
        """One row per gene: its cluster and how firmly it sits there."""
        return pd.DataFrame({"gene_id": list(gene_ids), "cluster": self.partition,
                             "confidence": np.round(self.confidence, 3)})


def choose_views(available, choice="all") -> list:
    """The views for a choice: "all", "relevant" (E17 found them useful), a label name from
    USEFUL_FOR, or an explicit list of view names."""
    available = list(available)
    if choice in (None, "all"):
        return available
    def kind(v):                                        # the RNA-seq run views are RNA levels
        if v == "ms_presence":
            return "protein_abundance"
        return "transcript" if str(v).startswith("rna_") else v
    if choice == "relevant":
        return [v for v in available if kind(v) in RELEVANT]
    if isinstance(choice, str) and choice in USEFUL_FOR:
        return [v for v in available if kind(v) in USEFUL_FOR[choice]]
    if isinstance(choice, str):
        raise ValueError(f"unknown view choice {choice!r}")
    wanted = set(choice)
    unknown = wanted - set(VIEW_ORDER) - set(EXTRA_VIEWS) - set(available)
    if unknown:
        raise ValueError(f"unknown views: {', '.join(sorted(unknown))}")
    return [v for v in available if v in wanted or kind(v) in wanted]


def cluster_all(nodes: pd.DataFrame, views="all", weights: dict | None = None, extras: dict | None = None,
                exclude=(), labels: dict | None = None, seed: int = 0, knn: int | None = None,
                resolution: float | None = None, consensus: int = E15_CONSENSUS, shuffles: int = 20,
                expression=None, min_cover: float | None = None, log=None, method: str | None = None,
                missing: dict | None = None, presence: bool | None = None, universe=None,
                gene_thresholds: dict | None = None, column_choices: dict | None = None,
                whiten: bool = WHITEN, components=COMPONENTS) -> Result:
    """Cluster the genes of `nodes` on all information, or the chosen views.

    :param views: "all", "relevant", a label name (the views useful for it), or a list of views.
    :param weights: per-view weights over the defaults (`default_weights`); 0 leaves a view out.
    :param extras: {view: genes x features} for the views that are not columns; None loads them
        (`extra_views`), {} uses none.
    :param exclude: further columns to keep out (the benchmark passes the circular ones).
    :param labels: {name: per-gene labels} to read the clusters by; None reads `known_labels`.
    :param expression: which RNA-seq representations to add from the runs of the data release
        (`expression_views`: "b" centred within study, "c" against matched controls); they then replace
        the published expression columns of the table. None takes DEFAULT_EXPRESSION; () uses the table.
    :param method: community detection, "leiden_cpm", "leiden" or "louvain" (None: DEFAULT_METHOD);
        `resolution` None takes that method's chosen resolution (RESOLUTION), `knn` None its graph size (KNN).
    :param missing: {view: "median" | "censored"} (None: DEFAULT_MISSING); "censored" fills the not-detected
        MS re-search columns of the view below their detected values instead of with the median.
    :param presence: add the presence / absence views (None: DEFAULT_PRESENCE); they never change which
        genes are clustered.
    :param universe: a boolean mask over genes: cluster exactly these (None: the genes the views cover).
    :param gene_thresholds: which genes the RNA-seq run views take (item 124; `expression_views.gene_filter`):
        {"min_studies", "min_runs", "flat_quantile", "specific_tau"}, each optional (None / missing = the
        default). A gene below them is left out of the RNA-seq clustering input only. How many genes each
        threshold kept and removed is in `settings["rna_gene_filter"]`.
    :param column_choices: which MS re-search projects and chromatin columns are taken (item 125;
        `column_choices.KEYS`, e.g. {"ms_min_genes": 50, "chromatin_statuses": ["pass"]}); None / {} = the
        node table's own (the defaults). Recorded in `settings["column_choices"]`.
    """
    log = log or (lambda *_a: None)
    from . import column_choices as CC
    choice = CC.choose(column_choices)
    nodes = CC.apply(nodes, choice, log=log)
    report: dict = {}
    used, used_extra, w, blocks, E, rows = _prepare(nodes, views, weights, extras, exclude, expression,
                                                     min_cover, log, missing, presence, universe, seed,
                                                     gene_thresholds=gene_thresholds, report=report,
                                                     whiten=whiten, components=components)
    log(f"Clustering {len(rows):,} genes ({E.shape[1]} "
        f"{'columns' if components is None else 'components'}{', whitened' if whiten else ''})")
    method = method or DEFAULT_METHOD
    resolution = RESOLUTION[method] if resolution is None else resolution
    knn = default_knn(method) if knn is None else knn
    part_r, conf_r, cohesion = consensus_partition(E, knn, resolution, consensus, seed, method)
    n = len(nodes)
    part = np.full(n, -1)
    part[rows] = part_r
    conf = np.full(n, np.nan)
    conf[rows] = conf_r
    log("Reading the clusters against the known labels")
    labels = known_labels(nodes) if labels is None else labels
    enr = enrichment(part, labels, shuffles=shuffles, seed=seed)
    log("Finding what drives each cluster")
    drv = drivers(part, {v: b for v, b in blocks.items() if w.get(v, 0) > 0})
    inputs = {name for name, vs in LABEL_INPUTS.items() if any(w.get(v, 0) > 0 for v in vs)}
    table = summarise(part, cohesion, enr, drv, inputs)
    settings = {"knn": knn, "method": method, "resolution": resolution, "consensus": consensus, "seed": seed,
                "genes_clustered": int(len(rows)), "components": int(E.shape[1]), "whitened": bool(whiten), "pca": components,
                "clusters": int(len(cohesion)), "labels_among_inputs": sorted(inputs),
                "rna_gene_filter": report or None, "column_choices": choice or None,
                "source": "Infer benchmark E15 strategy (2026-11-28), all information (2026-11-30)"}
    return Result(part, conf, table, enr, drv, {**used, **{v: [] for v in used_extra}}, w, settings,
                  embedding=E.astype(np.float32), rows=rows,
                  blocks={v: b for v, b in blocks.items() if w.get(v, 0) > 0})


def gene_evidence(result: "Result", genes) -> pd.DataFrame:
    """For each gene, the views that pull it toward its cluster.

    Per view: the cosine between the gene (minus the other genes' mean) and its cluster mean (minus
    the same): 1 = the gene sits in the direction its cluster departs from the rest, 0 = unrelated.
    Only views that cover the gene. Rows: gene, cluster, view, toward_cluster, cluster_vs_random."""
    part = result.partition
    rows = []
    drv = result.drivers.set_index(["cluster", "view"])["vs_random"] if len(result.drivers) else pd.Series(dtype=float)
    for v, b in (result.blocks or {}).items():
        cov = ~np.isnan(b).any(axis=1) & (part >= 0)
        if cov.sum() < 10:
            continue
        cache: dict = {}
        for g in genes:
            c = part[g]
            if c < 0 or not cov[g]:
                continue
            if c not in cache:
                inn = cov & (part == c)
                out = cov & (part != c)
                cache[c] = None if inn.sum() < 2 or out.sum() < 2 else (
                    b[out].mean(axis=0), b[inn].mean(axis=0) - b[out].mean(axis=0))
            if cache[c] is None:
                continue
            rest, d = cache[c]
            x = b[g] - rest
            den = float(np.linalg.norm(d) * np.linalg.norm(x))
            rows.append({"gene": int(g), "cluster": int(c), "view": v,
                         "toward_cluster": float(x @ d / den) if den > 0 else np.nan,
                         "cluster_vs_random": float(drv.get((c, v), np.nan))})
    return pd.DataFrame(rows, columns=["gene", "cluster", "view", "toward_cluster", "cluster_vs_random"])


#: "Known for" lists a label only when the cluster holds it at least this many times more than the same
#: choice on shuffled labels: a significant class that shuffled labels match (1.0x) says nothing.
KNOWN_FOR_MIN = 1.25


def summarise(partition, cohesion, enr, drv, inputs=()) -> pd.DataFrame:
    """One row per cluster: size, cohesion, the top three labels and the top three drivers, in words."""
    rows = []
    sizes = np.bincount(partition[partition >= 0])
    for c in range(len(sizes)):
        e = enr[(enr["cluster"] == c) & (enr["fold_vs_shuffled"] >= KNOWN_FOR_MIN)].head(3)
        known = "; ".join(
            f"{r['class']} ({r['label']}{', partly an input' if r['label'] in inputs else ''}): "
            f"{r['genes']} of {r['labelled_in_cluster']}, {r['fold_vs_shuffled']:.1f}x shuffled"
            for _i, r in e.iterrows())
        d = drv[drv["cluster"] == c].sort_values("vs_random", ascending=False).head(3)
        drives = ", ".join(f"{VIEW_NAMES.get(r['view'], r['view'])} ({r['vs_random']:.1f}x)"
                           for _i, r in d.iterrows())
        rows.append({"cluster": c, "genes": int(sizes[c]), "cohesion": round(float(cohesion.get(c, np.nan)), 3),
                     "known for": known or "nothing enriched", "driven by": drives})
    return pd.DataFrame(rows, columns=["cluster", "genes", "cohesion", "known for", "driven by"])


def predict_labels(nodes: pd.DataFrame, labels: dict, families, views="all", weights: dict | None = None,
                   extras: dict | None = None, exclude=(), expression=None, min_cover: float | None = None,
                   log=None, missing: dict | None = None, presence: bool | None = None) -> pd.DataFrame:
    """Label every gene by supervised label transfer on the same information the clustering uses.

    Infer benchmark E18 (2026-12-01): per label, `methods.label_transfer` (per-view kNN, boosting, kNN and
    label spreading on the integrated embedding, stacked per label, family-held-out) beat naming clusters
    on untouched gene families and on annotations first published 2024-26. `confidence` is the
    calibrated chance that the predicted label is right (fitted out of fold); for genes that carry a
    label the prediction is out of fold, so it can be checked against `known`.

    :param labels: {label name: per-gene labels, None where unknown}.
    :param families: a gene family per gene (orthogroup; a gene without one its own family).
    :returns: one row per gene and label: gene, label, predicted, confidence, known.
    """
    from . import methods as M
    log = log or (lambda *_a: None)
    _u, _x, _w, blocks, E, rows = _prepare(nodes, views, weights, extras, exclude, expression, min_cover, log,
                                           missing, presence)
    blocks = {v: b for v, b in blocks.items() if _w.get(v, 0) > 0}
    genes = nodes["gene_id"].astype(str).to_numpy() if "gene_id" in nodes else nodes.index.astype(str).to_numpy()
    out = []
    for name, y in labels.items():
        log(f"Learning {name}")
        r = M.label_transfer(blocks, y, families, embedding=E, rows=rows)
        out.append(pd.DataFrame({"gene": genes, "label": name, "predicted": r["predicted"],
                                 "confidence": r["confidence"], "known": pd.Series(y, dtype=object).to_numpy(),
                                 "supported_by": supporting_views(r.get("support") or {}, n=len(genes))}))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
        columns=["gene", "label", "predicted", "confidence", "known", "supported_by"])


#: A view backs a predicted label when its neighbours carry that label at least this many times chance.
SUPPORT_MIN = 1.5


def supporting_views(support: dict, top: int = 3, floor: float = SUPPORT_MIN, n: int = 0) -> np.ndarray:
    """Per gene, the kinds of data whose neighbours most back the predicted label, in words.

    :param support: {view: per gene, times chance the view's neighbours carry the predicted label}
        (`methods.label_transfer` "support"; NaN where the view does not measure the gene).
    :param n: the number of genes, for when there is no view at all.
    :returns: strings such as "RNA levels 3.1x, partners 2.0x"; "" where no view reaches `floor`.
    """
    if not support:
        return np.full(n, "", object)
    names = list(support)
    S = np.vstack([np.asarray(support[v], float) for v in names]).T
    S = np.where(np.isnan(S), -np.inf, S)
    order = np.argsort(-S, axis=1)[:, :top]
    out = np.empty(len(S), object)
    for g in range(len(S)):
        out[g] = ", ".join(f"{VIEW_NAMES.get(names[j], names[j])} {S[g, j]:.1f}x"
                           for j in order[g] if S[g, j] >= floor)
    return out
