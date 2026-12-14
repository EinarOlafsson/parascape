"""How well each data type (view), and all views without a label's own source, predict each label type.

Paper Fig 1C-F (item 137, 2026-12-12). One implementation for the app, the CLI and the figure scripts:

* **Embeddings.** Per view: genes with data -> log1p for non-negative columns with skew > 2 -> median
  imputation -> z-score -> PCA (<= 50 components or the number of columns) -> 15-nearest-neighbour graph
  (unweighted, symmetric) -> Leiden (RBConfiguration) at resolutions 0.5, 1, 2, 4, 8, seeds 0-2. Several views
  are joined by scaling each view's PCs to unit total variance, concatenating (0 where a gene lacks the view) and
  running PCA again. UMAP is for display only.
* **Targets.** Per label type, classes from the label-type catalogue (`label_types`), with the real classes of
  the gene-graph labels (`gene_graph_dataset`) where the catalogue stores "known". Classes with fewer than 10
  genes are dropped; a type with fewer than 2 classes left is not testable. Positive-only types are member vs
  non-member among the genes of the embedding; continuous types are tertiles.
* **Held-out score.** 5-fold cross-validation, folds grouped by OrthoMCL family (`infer_benchmark.family_folds`),
  3 seeds -> 15 values per cell. A held-out gene's score for class c is the share of the labelled training genes
  in its cluster that carry c (the training share of c if its cluster has none). AUROC = macro one-vs-rest;
  AUPRC = macro average precision (binary / positive-only: the rarer class), chance = class frequency.
* **Resolution.** Nested: for each embedding, seed and outer fold, chosen on the training genes of that fold only
  (4 inner family folds; inner AUROC averaged over the testable label types of the embedding).
* **Significance.** Shuffled labels only as a test, never as a divisor: labels permuted among the labelled genes,
  all 15 runs rescored; empirical p with sequential stopping (Besag & Clifford 1991; 20 to 200 permutations,
  stop at 10 exceedances); Benjamini-Hochberg over all testable cells (`infer_benchmark.bh`).
* **Source removal.** `data/label_types/source_removal.tsv`: per label type the views removed for the
  "all minus source" row, with the reason (whole views, conservative).
* **New calls (Fig 2A, `calls`).** On the all-minus-source embedding of each label type and the same family folds:
  per outer fold, a per-gene predictor (`PREDICTORS`: ParaScape weighted views, cluster share averaged over the 3 Leiden seeds, share among
  the 15 nearest labelled genes on the integrated PCs, the item-136 logistic regression and XGBoost of `methods`)
  is chosen on 4 inner family folds of the training genes and scores the held-out genes. Per class, the held-out
  precision of the genes scoring >= s (at least 10 genes), made conservative (minimum over stricter thresholds), is
  the calibrated precision of a call at s. Genes with no label of the type are called "new" at calibrated precision
  >= each of `PRECISIONS` (0.95 ... 0.7); negative classes are never called. Positive-only and membership types (`OPEN_WORLD`: EC,
  complex, domain family ...) are calibrated over every gene, genes without a label counting as wrong (strict:
  under-estimates precision where members are unrecorded), and their candidates are scored out of fold. The 5
  per-fold held-out precisions are kept. Significance: labels shuffled among the held-out genes of each fold
  against the fixed held-out scores (`heldout_test`), BH across label types.
* **Zooms.** `zoom_choice`: stable clusters (best-match Jaccard across seeds, `cluster_stability`) holding many
  known members of one label class and several unlabelled genes, one per label category.

* **Integration (ParaScape = the whole).** Four ways to join the views a label is allowed to use: concatenated
  PCs (unit variance per view, PCA again), balanced (10 PCs per view, unit variance, no second PCA), kNN-graph
  fusion (per-view 15-NN graphs summed, weighted Leiden) and weighted views (per-view cluster scores averaged
  with weights = inner AUROC above chance). Per seed and outer fold the one with the best inner AUROC (training
  genes only) is the ParaScape predictor; `integrate` writes it as the "all minus source" row.
* **Fair comparison with the parts.** A part is not scored on label types it is a source of (`part_values`).

* **Organisms.** `inputs` (`predictiveness_inputs`) writes the genes x features inputs of T. gondii or
  P. falciparum; `--families` gives the CV families (OrthoMCL groups) when there is no gene graph; source-removal
  rows may be organism-specific (`source_removal`).

CLI: ``python -m parascape.predictiveness inputs|score|integrate|umap|zooms|calls ...`` (``parascape-predictiveness``).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

from . import cluster_stability as CS
from .infer_benchmark import bh, family_folds

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
SOURCE_REMOVAL = os.path.join(DATA, "label_types", "source_removal.tsv")
#: columns that are not biology (ParaScape list, build_information_map_fills_notebook.NOT_BIOLOGY)
NOT_BIOLOGY = ("n_holes", "fit_density_dependence_log10padj", "crispr_gra17_candidate")
K, NPC, MIN_CLASS, NFOLD = 15, 50, 10, 5
RESOLUTIONS = (0.5, 1.0, 2.0, 4.0, 8.0)
SEEDS = (0, 1, 2)
POS_ONLY = {"secreted / exported", "antigen / epitope", "antisense / alternative transcription",
            "kinase / phosphatase substrate", "host-protein interactor"}
TERTILE = {"fitness in vitro", "fitness in vivo"}
KEGG_HOST = ((5000, 5999), (7000, 7999), (4210, 4213), (4260, 4272), (4360, 4382), (4610, 4672), (4710, 4714),
             (4720, 4750), (4910, 4980))
ALL_MINUS_SOURCE = "all minus source"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# --------------------------------------------------------------------------------------------- source removal
def source_removal(path: str = SOURCE_REMOVAL, organism: str | None = None) -> pd.DataFrame:
    """The source-removal table: type, removed_views (space separated), reason, unsure. Rows with an empty
    `organism` hold for every organism; a row naming an organism (tg / pf) replaces the general row of that type
    for that organism (the same label type can come from columns that sit in other views there)."""
    t = pd.read_csv(path, sep="\t", keep_default_na=False)
    t["removed_views"] = t["removed_views"].astype(str)
    if "organism" not in t.columns:
        t["organism"] = ""
    general = t[t.organism == ""]
    own = t[t.organism == organism] if organism else t.iloc[:0]
    t = pd.concat([general[~general.type.isin(own.type)], own], ignore_index=True)
    return t.set_index("type")


def removed_views(table: pd.DataFrame, label_type: str) -> list:
    return [v for v in table.loc[label_type, "removed_views"].split() if v]


# --------------------------------------------------------------------------------------------- embeddings
def load_inputs(inputs: str):
    """genes x features, coverage and views (`maxproj_inputs` layout); NOT_BIOLOGY columns dropped."""
    G = pd.read_parquet(os.path.join(inputs, "genes.parquet")).set_index("gene_id")
    cov = pd.read_parquet(os.path.join(inputs, "coverage.parquet")).set_index("gene_id").loc[G.index]
    with open(os.path.join(inputs, "views.json")) as fh:
        V = {v["name"]: [c for c in v["columns"] if c not in NOT_BIOLOGY] for v in json.load(fh)}
    return G, cov, V


def prep_view(G: pd.DataFrame, cols, covered) -> np.ndarray:
    X = G.loc[covered, cols].astype(float)
    for c in X.columns:
        v = X[c].dropna()
        if len(v) and v.min() >= 0 and v.skew() > 2:
            X[c] = np.log1p(X[c])
    X = X.fillna(X.median())
    X = X.loc[:, X.std() > 0]
    return ((X - X.mean()) / X.std()).values


def pca(X: np.ndarray, n: int = NPC) -> np.ndarray:
    from sklearn.decomposition import PCA
    n = min(n, X.shape[1], X.shape[0] - 1)
    if n >= X.shape[1]:
        return X - X.mean(0)
    return PCA(n_components=n, random_state=0).fit_transform(X)


def knn_indices(P: np.ndarray, k: int = K) -> np.ndarray:
    """The k nearest neighbours of every gene (self excluded): the graph used for clustering."""
    from sklearn.neighbors import NearestNeighbors
    _, idx = NearestNeighbors(n_neighbors=k + 1).fit(P).kneighbors(P)
    return idx[:, 1:]


def leiden_partitions(P: np.ndarray, resolutions=RESOLUTIONS, seeds=SEEDS) -> dict:
    """{resolution: array seeds x genes} on the unweighted symmetric kNN graph (built once)."""
    import igraph as ig
    import leidenalg
    idx = knn_indices(P)
    src = np.repeat(np.arange(len(P)), idx.shape[1])
    g = ig.Graph(n=len(P), edges=list(zip(src.tolist(), idx.ravel().tolist())), directed=False)
    g.simplify()
    return {r: np.vstack([np.asarray(leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition,
                                                                resolution_parameter=r, seed=s).membership)
                          for s in seeds]) for r in resolutions}


def embedding_name(views, all_views) -> str:
    if len(views) == 1:
        return views[0]
    return "all" if len(views) == len(all_views) else "minus__" + "_".join(sorted(set(all_views) - set(views)))


def embed(views, G, cov, V, cache: str | None = None, seeds=SEEDS, resolutions=RESOLUTIONS):
    """(genes, PCs, partitions) for one view or several joined; cached as <cache>/<name>.npz."""
    name = embedding_name(views, list(V))
    f = os.path.join(cache, name + ".npz") if cache else None
    if f and os.path.exists(f):
        z = np.load(f)
        return z["genes"], z["P"], {r: z[f"C_{r}"] for r in resolutions}
    if len(views) == 1:
        covered = cov[views[0]].values
        P = pca(prep_view(G, V[views[0]], covered))
    else:
        covered = cov[list(views)].values.any(1)
        blocks = []
        for v in views:
            cv = cov[v].values
            Pv = pca(prep_view(G, V[v], cv))
            Pv = Pv / np.sqrt(Pv.var(0).sum())
            B = np.zeros((len(G), Pv.shape[1])); B[cv] = Pv
            blocks.append(B[covered])
        P = pca(np.hstack(blocks))
    genes = np.where(covered)[0]
    C = leiden_partitions(P, resolutions, seeds)
    if f:
        os.makedirs(cache, exist_ok=True)
        np.savez_compressed(f, genes=genes, P=P.astype(np.float32), **{f"C_{r}": c for r, c in C.items()})
    return genes, P.astype(np.float32), C


def umap_layout(P: np.ndarray, seed: int = 0) -> np.ndarray:
    import umap
    return umap.UMAP(n_neighbors=K, min_dist=0.3, random_state=seed).fit_transform(P).astype(np.float32)


# --------------------------------------------------------------------------------------------- targets
def kegg_host(label) -> bool:
    import re
    m = re.search(r"\((?:tgo|map|ko)(\d{5})\)\s*$", str(label))
    return bool(m) and any(lo <= int(m.group(1)) <= hi for lo, hi in KEGG_HOST)


def gene_graph_labels(path: str, ids) -> dict:
    """{label name: per-gene class array} from a gene-graph bundle (same gene order as `ids`)."""
    z = np.load(path, allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    if not (z["ids"].astype(str) == np.asarray(ids, str)).all():
        raise ValueError("gene graph ids differ from the genes table")
    return {n: z[f"label__{m['i']}"].astype(object) for n, m in meta["labels"].items()}


def families_from_gene_graph(path: str, ids) -> np.ndarray:
    fam = np.load(path, allow_pickle=False)["fam"].astype(str)
    return np.where(fam == "", np.asarray(ids, str), fam)


def families_from_table(path: str, ids) -> np.ndarray:
    """Gene families from a gene_id, family table (`predictiveness_inputs` writes families.parquet); a gene
    without a family is its own family."""
    t = pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path, sep=None, engine="python")
    fam = t.astype(str).set_index("gene_id")["family"].reindex(np.asarray(ids, str))
    bad = (fam.isna() | fam.isin(["", "nan", "None"])).to_numpy()
    return np.where(bad, np.asarray(ids, str), fam.fillna("").to_numpy(str))


def gene_families(gene_graph, families, ids) -> np.ndarray:
    """The CV families: a families table if given, else the gene graph's, else every gene its own family."""
    if families:
        return families_from_table(families, ids)
    return families_from_gene_graph(gene_graph, ids) if gene_graph else np.asarray(ids, str).copy()


#: label types whose measured rows are used when the catalogue also holds papers / orthology rows (as the T. gondii
#: gene graph uses the measured hyperLOPIT niche for compartment): type -> text in the catalogue `label`
MEASURED_FIRST = {"compartment": "hyperLOPIT"}


def targets(labels: pd.DataFrame, ids, gg: dict | None = None) -> dict:
    """label type -> dict(kind 'cls' | 'pos', sets {gene index: frozenset(classes)}, note).

    Without a gene graph (P. falciparum) the catalogue values are the classes; a catalogue type that holds one
    class only (it lists members, e.g. palmitoylated, host-facing from papers) is member vs non-member among the
    genes of the embedding, like the positive-only types."""
    ix = {g: i for i, g in enumerate(ids)}
    T = {}

    def from_gg(name, drop=lambda v: False):
        return {i: frozenset([v]) for i, v in enumerate(gg[name]) if v != "" and not drop(v)}

    for t, d in labels.groupby("type", sort=False):
        if t in POS_ONLY:
            T[t] = dict(kind="pos", sets={ix[g]: frozenset(["member"]) for g in d.gene_id if g in ix},
                        note="member vs non-member among genes of the embedding")
            continue
        if t in TERTILE:
            v = pd.to_numeric(d["value"], errors="coerce"); keep = v.notna()
            q = pd.qcut(v[keep], 3, labels=["low", "middle", "high"])
            T[t] = dict(kind="cls", sets={ix[g]: frozenset([c]) for g, c in zip(d.gene_id[keep], q) if g in ix},
                        note="tertiles of the score")
            continue
        known = {"compartment": ("hyperLOPIT niche", None, "hyperLOPIT niche (measured)"),
                 "EC": ("enzymatic function (EC class)", None, "EC class (first digit)"),
                 "cell-cycle phase": ("cell-cycle phase", None, "phase"),
                 "interaction module": ("interaction module (STRING, copied by orthology)", None, "STRING module (copied by orthology)"),
                 "complex": ("complex (CORUM human, copied by orthology)", None, "CORUM complex"),
                 "pathway": ("KEGG pathway (copied by orthology)", kegg_host, "KEGG pathway, host maps excluded"),
                 "imaging phenotype": ("imaging phenotype", None, "defect / no defect")}
        if gg is not None and t in known:
            name, drop, note = known[t]
            s = from_gg(name, drop or (lambda v: False))
        elif gg is not None and t == "GO process":
            s = {}
            for n, y in gg.items():
                if n.startswith("GO: "):
                    term = n[4:].replace(" (copied by orthology)", "")
                    for i in np.where(y == "member")[0]:
                        s[i] = s.get(i, frozenset()) | {term}
            note = "GO slim term; a gene may hold several (correct if any is predicted)"
        elif gg is not None and t == "host-facing":
            pos = set()
            for n in ("host-facing (papers)", "effect on host", "host-facing (evidence-backed negatives)"):
                pos |= set(np.where(gg[n] == "host-facing")[0])
            neg = set(np.where(gg["host-facing (evidence-backed negatives)"] == "not host-facing")[0]) - pos
            s = {i: frozenset(["host-facing"]) for i in pos} | {i: frozenset(["not host-facing"]) for i in neg}
            note = "host-facing vs evidence-backed negatives"
        elif t == "life-cycle requirement (PlasmoGEM)":
            dd = d[d["label"].str.contains("blood stage")]
            s = {ix[g]: frozenset([v]) for g, v in zip(dd.gene_id, dd.value) if g in ix}
            note = "blood-stage knockout phenotype"
        elif d["value"].astype(str).nunique() == 1:
            T[t] = dict(kind="pos", sets={ix[g]: frozenset(["member"]) for g in d.gene_id if g in ix},
                        note="member vs non-member among genes of the embedding (catalogue lists members only)")
            continue
        else:
            dd, note = d, "catalogue value"
            if t in MEASURED_FIRST and d["label"].astype(str).str.contains(MEASURED_FIRST[t]).any():
                dd = d[d["label"].astype(str).str.contains(MEASURED_FIRST[t])]
                note = f"catalogue value, {MEASURED_FIRST[t]} rows only (measured)"
            dd = dd.drop_duplicates("gene_id")
            s = {ix[g]: frozenset([str(v)]) for g, v in zip(dd.gene_id, dd.value) if g in ix}
        T[t] = dict(kind="cls", sets=s, note=note)
    return T


def setup(tgt: dict, genes):
    """(rows, Y genes x classes bool, class names) for the labelled genes of an embedding, or None."""
    gpos = {g: k for k, g in enumerate(genes)}
    if tgt["kind"] == "pos":
        rows = np.arange(len(genes))
        mem = np.array([g in tgt["sets"] for g in genes])
        Y = np.stack([mem, ~mem], 1); names = ["member", "non-member"]
    else:
        items = [(gpos[i], s) for i, s in tgt["sets"].items() if i in gpos]
        if not items:
            return None
        rows = np.array([k for k, _ in items])
        names = sorted(set().union(*[s for _, s in items]))
        ci = {c: j for j, c in enumerate(names)}
        Y = np.zeros((len(rows), len(names)), bool)
        for r, (_, s) in enumerate(items):
            for c in s:
                Y[r, ci[c]] = True
    keep_c = Y.sum(0) >= MIN_CLASS
    Y = Y[:, keep_c]; names = [n for n, k in zip(names, keep_c) if k]
    keep_r = Y.any(1)
    Y, rows = Y[keep_r], rows[keep_r]
    if len(names) < 2:
        return None
    return rows, Y, names


# --------------------------------------------------------------------------------------------- scoring
def cluster_shares(Y, cl, ncl, tr) -> np.ndarray:
    """clusters x classes: share of the labelled training genes in each cluster carrying the class (the training
    share of the class for a cluster without labelled training genes)."""
    cnt = np.zeros((ncl, Y.shape[1])); np.add.at(cnt, cl[tr], Y[tr])
    n = np.zeros(ncl); np.add.at(n, cl[tr], 1)
    return np.where(n[:, None] > 0, cnt / np.maximum(n, 1)[:, None], Y[tr].mean(0)[None, :])


def class_scores(Y, cl, ncl, tr, te):
    """Per held-out gene and class: share of the labelled training genes in its cluster carrying the class."""
    return cluster_shares(Y, cl, ncl, tr)[cl[te]], Y[te]


def auroc(S, Yt) -> float:
    """Macro one-vs-rest AUROC over classes with positive and negative genes (ties = average rank)."""
    from scipy.stats import rankdata
    return auroc_ranked(rankdata(S, axis=0), Yt)


def auroc_ranked(R, Yt) -> float:
    """`auroc` from the column ranks R of the scores (lets a permutation test rank the scores once)."""
    npos = Yt.sum(0); nneg = len(Yt) - npos
    ok = (npos > 0) & (nneg > 0)
    if not ok.any():
        return np.nan
    return float((((R[:, ok] * Yt[:, ok]).sum(0) - npos[ok] * (npos[ok] + 1) / 2) / (npos[ok] * nneg[ok])).mean())


def auprc(S, Yt) -> tuple:
    """(macro average precision, macro chance = class frequency); tied scores are one threshold; for two
    classes only the rarer is scored."""
    npos = Yt.sum(0); nneg = len(Yt) - npos
    ok = np.where((npos > 0) & (nneg > 0))[0]
    if Yt.shape[1] == 2 and len(ok) == 2:
        ok = ok[[int(np.argmin(npos[ok]))]]
    if not len(ok):
        return np.nan, np.nan
    ap = []
    for c in ok:
        o = np.argsort(-S[:, c], kind="mergesort"); s, y = S[o, c], Yt[o, c]
        last = np.r_[np.where(np.diff(s) != 0)[0], len(s) - 1]
        tp = np.cumsum(y)[last]; prec = tp / (last + 1); rec = tp / npos[c]
        ap.append(np.sum(np.diff(np.r_[0, rec]) * prec))
    return float(np.mean(ap)), float((npos[ok] / len(Yt)).mean())


def choose_resolutions(setups: dict, C: dict, fam, genes, seeds=SEEDS):
    """Nested resolution choice: {(seed, fold): resolution} and the sweep table (inner AUROC per type)."""
    W, folds = [], {}
    for t, (rws, Y, _) in setups.items():
        fl = fam[genes[rws]]
        for s_i, sd in enumerate(seeds):
            fo = family_folds(fl, NFOLD, sd); folds[(t, sd)] = fo
            for f in range(NFOLD):
                tri = np.where(fo != f)[0]; inn = family_folds(fl[tri], 4, 100 + sd)
                for r in C:
                    cl = C[r][s_i][rws]; ncl = C[r][s_i].max() + 1
                    v = []
                    for g in range(4):
                        tr = np.zeros(len(Y), bool); te = np.zeros(len(Y), bool)
                        tr[tri[inn != g]] = True; te[tri[inn == g]] = True
                        v.append(auroc(*class_scores(Y, cl, ncl, tr, te)))
                    W.append(dict(type=t, seed=sd, fold=f, res=r, inner_auroc=np.nanmean(v)))
    W = pd.DataFrame(W)
    if W.empty:
        return {}, W, folds
    m = W.groupby(["seed", "fold", "res"]).inner_auroc.mean().reset_index()
    choice = m.loc[m.groupby(["seed", "fold"]).inner_auroc.idxmax()].set_index(["seed", "fold"]).res.to_dict()
    return choice, W, folds


def score_cell(Y, runs, perms: int = 200, seed: int = 7) -> tuple:
    """Observed AUROC / AUPRC per run and the permutation test of their means."""
    def evalall(Yx):
        o = []
        for (_, _, _, cl, ncl, tr, te) in runs:
            S, Yt = class_scores(Yx, cl, ncl, tr, te)
            o.append((auroc(S, Yt),) + auprc(S, Yt))
        return np.array(o)
    obs = evalall(Y); st = np.nanmean(obs, 0)
    rng = np.random.default_rng(seed); null = []
    for k in range(perms):
        null.append(np.nanmean(evalall(Y[rng.permutation(len(Y))]), 0))
        if k + 1 >= 20 and min(sum(x[0] >= st[0] for x in null), sum(x[1] >= st[1] for x in null)) >= 10:
            break
    return obs, st, np.array(null)


def score_embedding(row, emb, types, T, genes, C, fam, REM, seeds=SEEDS, perms=200):
    """Rows (one per type), points (15 per type) and the resolution sweep for one embedding."""
    setups = {t: setup(T[t], genes) for t in types}
    choice, W, folds = choose_resolutions({t: s for t, s in setups.items() if s is not None}, C, fam, genes, seeds)
    R_, P_ = [], []
    for t, s in setups.items():
        base = dict(row=row, embedding=emb, type=t, target=T[t]["note"],
                    removed_views=" ".join(removed_views(REM, t)) if row == ALL_MINUS_SOURCE else "")
        if s is None:
            R_.append(base | dict(testable=False)); continue
        rws, Y, names = s
        runs = []
        for s_i, sd in enumerate(seeds):
            fo = folds[(t, sd)]
            for f in range(NFOLD):
                r = choice[(sd, f)]
                runs.append((sd, f, r, C[r][s_i][rws], C[r][s_i].max() + 1, fo != f, fo == f))
        obs, st, null = score_cell(Y, runs, perms)
        npm = len(null)
        R_.append(base | dict(testable=True, n_genes=len(rws), n_classes=len(names), n_perms=npm,
                              auroc_mean=st[0], auroc_sd=np.nanstd(obs[:, 0], ddof=1),
                              null_auroc_mean=null[:, 0].mean(), null_auroc_sd=null[:, 0].std(),
                              p_auroc=(1 + (null[:, 0] >= st[0]).sum()) / (1 + npm),
                              auprc_mean=st[1], auprc_sd=np.nanstd(obs[:, 1], ddof=1), auprc_chance=st[2],
                              null_auprc_mean=null[:, 1].mean(), null_auprc_sd=null[:, 1].std(),
                              p_auprc=(1 + (null[:, 1] >= st[1]).sum()) / (1 + npm),
                              res_mode=pd.Series([x[2] for x in runs]).mode().iloc[0],
                              res_used=" ".join(f"{x:g}" for x in sorted({x[2] for x in runs}))))
        P_.append(pd.DataFrame([dict(row=row, type=t, seed=x[0], fold=x[1], res=x[2], auroc=o[0], auprc=o[1],
                                     auprc_chance=o[2]) for x, o in zip(runs, obs)]))
    if len(W):
        W = W.assign(row=row, embedding=emb)
    return R_, (pd.concat(P_) if P_ else pd.DataFrame()), W


def score(inputs, labels, gene_graph, out, organism="tg", perms=200, seeds=SEEDS, removal=SOURCE_REMOVAL,
          families=None):
    """Every view, all views, and all minus source for every label type; writes scores_<org>_auroc.csv,
    scores_<org>_auroc_points.csv and resolution_sweep_<org>_auroc.csv. Resumable (parts in the cache).
    `families`: a gene_id, family table for the CV folds (default: the gene graph's families)."""
    G, cov, V = load_inputs(inputs)
    views = list(V)
    ids = G.index.astype(str).to_numpy()
    gg = gene_graph_labels(gene_graph, ids) if gene_graph else None
    fam = gene_families(gene_graph, families, ids)
    T = targets(pd.read_parquet(labels), ids, gg)
    REM = source_removal(removal, organism)
    missing = sorted(set(T) - set(REM.index))
    if missing:
        raise SystemExit(f"types without a source-removal row: {missing}")
    cache = os.path.join(out, f"cache_{organism}"); part = os.path.join(cache, "parts"); os.makedirs(part, exist_ok=True)
    jobs = [(v, [v], list(T)) for v in views] + [("all", views, list(T))]
    jobs += [(ALL_MINUS_SOURCE, [v for v in views if v not in removed_views(REM, t)], [t]) for t in T]
    rows, pts, sweep = [], [], []
    for row, vs, types in jobs:
        emb = embedding_name(vs, views)
        tag = os.path.join(part, f"{row}__{types[0] if len(types) == 1 else 'ALL'}".replace("/", "_").replace(" ", "_") + ".pkl")
        if os.path.exists(tag):
            r_, p_, w_ = pd.read_pickle(tag)
        else:
            genes, _, C = embed(vs, G, cov, V, cache, seeds)
            r_, p_, w_ = score_embedding(row, emb, types, T, genes, C, fam, REM, seeds, perms)
            pd.to_pickle((r_, p_, w_), tag); log("scored", row, emb)
        rows += r_; pts.append(p_); sweep.append(w_)
    S = pd.DataFrame(rows)
    m = S.testable.astype(bool)
    S.loc[m, "q_auroc"] = bh(S.loc[m, "p_auroc"].values)
    S.loc[m, "q_auprc"] = bh(S.loc[m, "p_auprc"].values)
    S.insert(0, "organism", organism)
    S.to_csv(os.path.join(out, f"scores_{organism}_auroc.csv"), index=False)
    pd.concat([p for p in pts if len(p)]).to_csv(os.path.join(out, f"scores_{organism}_auroc_points.csv"), index=False)
    pd.concat([w for w in sweep if len(w)]).to_csv(os.path.join(out, f"resolution_sweep_{organism}_auroc.csv"), index=False)
    return S


# --------------------------------------------------------------------------------------------- ParaScape vs parts
#: the biggest parts ParaScape is compared with (Fig 1D): display name -> view
PARTS = {"RNA-seq": "transcript", "proteomics": "protein_abundance", "fitness": "fitness", "ESM": "esm"}


def holm(p) -> np.ndarray:
    """Holm step-down adjusted p values."""
    p = np.asarray(p, float); o = np.argsort(p); m = len(p); out = np.empty(m); run = 0.0
    for r, i in enumerate(o):
        run = max(run, (m - r) * p[i]); out[i] = min(run, 1.0)
    return out


def _organism_of(S: pd.DataFrame):
    return str(S["organism"].dropna().iloc[0]) if "organism" in S and S["organism"].notna().any() else None


def part_values(S: pd.DataFrame, view: str, metric: str = "auroc", removal: pd.DataFrame | None = None) -> pd.Series:
    """A part's score per label type, with the same source rule as ParaScape: a part is not scored on the label
    types it is a source of (those cells drop out). The organism's own source rows are read from S.organism."""
    REM = source_removal(organism=_organism_of(S)) if removal is None else removal
    T = S[S.testable.astype(bool) & (S.row == view)].set_index("type")[f"{metric}_mean"]
    keep = [t for t in T.index if t not in REM.index or view not in removed_views(REM, t)]
    return T.loc[keep]


def compare_with_parts(S: pd.DataFrame, metric: str = "auroc", parts: dict = PARTS,
                       reference: str = ALL_MINUS_SOURCE, removal: pd.DataFrame | None = None) -> pd.DataFrame:
    """Paired Wilcoxon signed-rank test, ParaScape (all views minus the label's source) vs each part, over the
    label types testable in both and NOT circular for the part (`part_values`); Holm across the parts."""
    from scipy.stats import wilcoxon
    ref = S[S.testable.astype(bool) & (S.row == reference)].set_index("type")[f"{metric}_mean"]
    rows = []
    for name, view in parts.items():
        if not (S.row == view).any():
            continue                                    # the organism has no such view
        part = part_values(S, view, metric, removal)
        common = ref.index.intersection(part.index)
        a, b = ref.loc[common].values, part.loc[common].values
        w = wilcoxon(a, b)
        rows.append(dict(metric=metric, comparison=f"ParaScape vs {name}", n_label_types=len(common),
                         n_circular_dropped=int(S[(S.row == view) & S.testable.astype(bool)].shape[0] - len(part)),
                         median_parascape=float(np.median(a)), median_part=float(np.median(b)),
                         median_difference=float(np.median(a - b)), W=float(w.statistic), p=float(w.pvalue)))
    R = pd.DataFrame(rows)
    R["p_holm"] = holm(R.p.values)
    return R


# --------------------------------------------------------------------------------------------- integration
#: how ParaScape joins the views (Einar 2026-12-12); the one used is chosen per seed and outer fold on the
#: training genes (inner AUROC averaged over label types), never on the held-out fold
INTEGRATIONS = ("concatenated", "balanced", "graph fusion", "weighted views")
BAL_PCS = 10


def _leiden_graph(n, a, b, w, resolutions, seeds) -> dict:
    import igraph as ig
    import leidenalg
    g = ig.Graph(n=n, edges=list(zip(a.tolist(), b.tolist())), directed=False)
    g.es["weight"] = w.tolist()
    return {r: np.vstack([np.asarray(leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition,
                                                                weights="weight", resolution_parameter=r,
                                                                seed=s).membership) for s in seeds])
            for r in resolutions}


def balanced_embed(views, G, cov, V, cache=None, seeds=SEEDS, resolutions=RESOLUTIONS):
    """(a) every view reduced to the same number of PCs (BAL_PCS) with unit total variance, concatenated with no
    second PCA: each view has the same dimension and the same weight."""
    name = "bal__" + embedding_name(views, list(V))
    f = os.path.join(cache, name + ".npz") if cache else None
    if f and os.path.exists(f):
        z = np.load(f)
        return z["genes"], {r: z[f"C_{r}"] for r in resolutions}
    covered = cov[list(views)].values.any(1)
    blocks = []
    for v in views:
        cv = cov[v].values
        Pv = pca(prep_view(G, V[v], cv), BAL_PCS)
        Pv = Pv / np.sqrt(Pv.var(0).sum())
        B = np.zeros((len(G), BAL_PCS)); B[cv, :Pv.shape[1]] = Pv
        blocks.append(B[covered])
    C = leiden_partitions(np.hstack(blocks), resolutions, seeds)
    genes = np.where(covered)[0]
    if f:
        np.savez_compressed(f, genes=genes, **{f"C_{r}": c for r, c in C.items()})
    return genes, C


def fused_partitions(views, G, cov, V, cache=None, seeds=SEEDS, resolutions=RESOLUTIONS):
    """(c) kNN-graph fusion: the 15-NN graphs of the single views summed (edge weight = number of views in which
    the two genes are neighbours), then Leiden on the weighted graph."""
    name = "fuse__" + embedding_name(views, list(V))
    f = os.path.join(cache, name + ".npz") if cache else None
    if f and os.path.exists(f):
        z = np.load(f)
        return z["genes"], {r: z[f"C_{r}"] for r in resolutions}
    covered = cov[list(views)].values.any(1)
    genes = np.where(covered)[0]; pos = np.full(len(G), -1); pos[genes] = np.arange(len(genes))
    pairs = []
    for v in views:
        gv, Pv, _ = embed([v], G, cov, V, cache, seeds, resolutions)
        idx = knn_indices(Pv)
        a = pos[gv][np.repeat(np.arange(len(gv)), idx.shape[1])]; b = pos[gv][idx.ravel()]
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        pairs.append(np.unique(lo * len(genes) + hi))           # one edge per pair per view
    key, w = np.unique(np.concatenate(pairs), return_counts=True)
    C = _leiden_graph(len(genes), key // len(genes), key % len(genes), w.astype(float), resolutions, seeds)
    if f:
        np.savez_compressed(f, genes=genes, **{f"C_{r}": c for r, c in C.items()})
    return genes, C


def _on(genes_t, genes_v, C):
    """Partitions of a view mapped onto the genes of an integration; genes without the view form one extra
    cluster."""
    pos = {g: k for k, g in enumerate(genes_v)}
    m = np.array([pos.get(g, -1) for g in genes_t])
    out = {}
    for r, c in C.items():
        cc = np.where(m[None, :] >= 0, c[:, np.maximum(m, 0)], c.max(1, keepdims=True) + 1)
        out[r] = cc
    return out


def _inner(Y, cl, ncl, tri, inn, n_inner=4):
    v = []
    for g in range(n_inner):
        tr = np.zeros(len(Y), bool); te = np.zeros(len(Y), bool)
        tr[tri[inn != g]] = True; te[tri[inn == g]] = True
        v.append(auroc(*class_scores(Y, cl, ncl, tr, te)))
    return np.array(v)


def _weighted_scores(Y, parts, w, tr, te):
    """(b) per-view cluster scores averaged with weights w (one per view)."""
    S = 0.0
    for (cl, ncl), wi in zip(parts, w):
        if wi > 0:
            S = S + wi * class_scores(Y, cl, ncl, tr, te)[0]
    return S / w.sum(), Y[te]


def _weights(Y, parts, tri, inn, leave=None):
    """(b) weight of a view = its inner AUROC above chance on the training genes (inner folds; `leave` drops one
    inner fold, used when the weighted predictor itself is scored on inner folds). Equal weights if none > 0.5."""
    a = np.array([[x for g, x in enumerate(_inner(Y, cl, ncl, tri, inn)) if g != leave] for cl, ncl in parts])
    w = np.maximum(np.nanmean(a, 1) - 0.5, 0)
    return w if w.sum() > 0 else np.ones(len(parts))


def integrate_type(t, T, views_t, G, cov, V, fam, cache, seeds=SEEDS, perms=200):
    """Score the four integrations for one label type with nested choices, then permutation-test the ParaScape
    predictor (the integration chosen per seed and outer fold on inner folds). Returns (summary row, points)."""
    genes, Cc = embed(views_t, G, cov, V, cache, seeds)[0::2]
    gb, Cb = balanced_embed(views_t, G, cov, V, cache, seeds)
    gf, Cf = fused_partitions(views_t, G, cov, V, cache, seeds)
    assert (gb == genes).all() and (gf == genes).all()
    s = setup(T[t], genes)
    if s is None:
        return None, pd.DataFrame()
    rows, Y, names = s
    Cv = {}
    for v in views_t:
        gv, _, Cvv = embed([v], G, cov, V, cache, seeds)
        Cv[v] = _on(genes, gv, Cvv)
    PARTN = {"concatenated": Cc, "balanced": Cb, "graph fusion": Cf}
    fl = fam[genes[rows]]
    pts, runs = [], []
    for s_i, sd in enumerate(seeds):
        fo = family_folds(fl, NFOLD, sd)
        for f in range(NFOLD):
            tr, te = fo != f, fo == f
            tri = np.where(tr)[0]; inn = family_folds(fl[tri], 4, 100 + sd)
            spec, inner = {}, {}
            for var, C in PARTN.items():
                sc = {r: np.nanmean(_inner(Y, C[r][s_i][rows], C[r][s_i].max() + 1, tri, inn)) for r in C}
                r = max(sc, key=sc.get); spec[var] = r; inner[var] = sc[r]
            rv = {}
            for v in views_t:
                sc = {r: np.nanmean(_inner(Y, Cv[v][r][s_i][rows], Cv[v][r][s_i].max() + 1, tri, inn)) for r in Cv[v]}
                rv[v] = max(sc, key=sc.get)
            parts = [(Cv[v][rv[v]][s_i][rows], Cv[v][rv[v]][s_i].max() + 1) for v in views_t]
            iv = []
            for g in range(4):                    # weighted predictor on inner fold g, weights from the other three
                w = _weights(Y, parts, tri, inn, leave=g)
                trg = np.zeros(len(Y), bool); teg = np.zeros(len(Y), bool)
                trg[tri[inn != g]] = True; teg[tri[inn == g]] = True
                iv.append(auroc(*_weighted_scores(Y, parts, w, trg, teg)))
            inner["weighted views"] = np.nanmean(iv); spec["weighted views"] = parts
            for var in INTEGRATIONS:
                if var == "weighted views":
                    S_, Yt = _weighted_scores(Y, parts, _weights(Y, parts, tri, inn), tr, te)
                else:
                    C = PARTN[var]; r = spec[var]
                    S_, Yt = class_scores(Y, C[r][s_i][rows], C[r][s_i].max() + 1, tr, te)
                pts.append(dict(type=t, seed=sd, fold=f, integration=var, inner_auroc=inner[var], auroc=auroc(S_, Yt),
                                auprc=auprc(S_, Yt)[0], auprc_chance=auprc(S_, Yt)[1],
                                resolution=spec[var] if var != "weighted views" else np.nan))
            runs.append((sd, f, tr, te, tri, inn, spec, inner))
    P = pd.DataFrame(pts)
    # the ParaScape predictor: per (seed, fold) the integration with the best inner AUROC
    P["chosen"] = False
    for (sd, f), d in P.groupby(["seed", "fold"]):
        P.loc[d.inner_auroc.idxmax(), "chosen"] = True
    chosen = P[P.chosen].set_index(["seed", "fold"]).integration.to_dict()

    def evalall(Yx):
        o = []
        for s_i, (sd, f, tr, te, tri, inn, spec, _) in enumerate(runs):
            var = chosen[(sd, f)]; k = seeds.index(sd) if isinstance(seeds, list) else list(seeds).index(sd)
            if var == "weighted views":
                parts = spec[var]
                S_, Yt = _weighted_scores(Yx, parts, _weights(Yx, parts, tri, inn), tr, te)
            else:
                C = PARTN[var]; r = spec[var]
                S_, Yt = class_scores(Yx, C[r][k][rows], C[r][k].max() + 1, tr, te)
            o.append((auroc(S_, Yt),) + auprc(S_, Yt))
        return np.array(o)

    obs = evalall(Y); st = np.nanmean(obs, 0)
    rng = np.random.default_rng(7); null = []
    for k in range(perms):
        null.append(np.nanmean(evalall(Y[rng.permutation(len(Y))]), 0))
        if k + 1 >= 20 and min(sum(x[0] >= st[0] for x in null), sum(x[1] >= st[1] for x in null)) >= 10:
            break
    null = np.array(null); npm = len(null)
    row = dict(row=ALL_MINUS_SOURCE, embedding="integration", type=t, target=T[t]["note"], testable=True,
               n_genes=len(rows), n_classes=len(names), n_perms=npm,
               auroc_mean=st[0], auroc_sd=np.nanstd(obs[:, 0], ddof=1), null_auroc_mean=null[:, 0].mean(),
               null_auroc_sd=null[:, 0].std(), p_auroc=(1 + (null[:, 0] >= st[0]).sum()) / (1 + npm),
               auprc_mean=st[1], auprc_sd=np.nanstd(obs[:, 1], ddof=1), auprc_chance=st[2],
               null_auprc_mean=null[:, 1].mean(), null_auprc_sd=null[:, 1].std(),
               p_auprc=(1 + (null[:, 1] >= st[1]).sum()) / (1 + npm),
               integration_used=" ".join(f"{k}:{v}" for k, v in pd.Series(chosen).value_counts().items()))
    return row, P


def integration_fold_values(P: pd.DataFrame, metric: str = "auroc") -> pd.DataFrame:
    """Held-out score per label type, outer fold and integration (mean over seeds; 5 values per type), plus the
    ParaScape predictor (the integration chosen in that seed and fold)."""
    a = P.groupby(["integration", "type", "fold"])[metric].mean().reset_index()
    c = P[P.chosen].groupby(["type", "fold"])[metric].mean().reset_index().assign(integration="ParaScape (chosen)")
    return pd.concat([a, c], ignore_index=True)


def compare_integrations(P: pd.DataFrame, metric: str = "auroc", reference: str = "ParaScape (chosen)") -> pd.DataFrame:
    """Per integration: median over label types of the held-out score (type = mean of its 15 values), and a paired
    Wilcoxon signed-rank test against the chosen predictor over label types; Holm across integrations."""
    from scipy.stats import wilcoxon
    F = integration_fold_values(P, metric).groupby(["integration", "type"])[metric].mean().unstack(0)
    rows = []
    for var in INTEGRATIONS:
        ok = F[[var, reference]].dropna()
        w = wilcoxon(ok[reference], ok[var]) if (ok[reference] != ok[var]).any() else None
        rows.append(dict(metric=metric, integration=var, n_label_types=len(ok), median=float(ok[var].median()),
                         median_parascape=float(ok[reference].median()),
                         median_difference=float((ok[reference] - ok[var]).median()),
                         times_chosen=int((P.chosen & (P.integration == var)).sum()),
                         W=np.nan if w is None else float(w.statistic), p=1.0 if w is None else float(w.pvalue)))
    R = pd.DataFrame(rows)
    R["p_holm"] = holm(R.p.values)
    return R


def integrate(inputs, labels, gene_graph, out, organism="tg", perms=200, seeds=SEEDS, removal=SOURCE_REMOVAL,
              families=None):
    """Replace the "all minus source" row of scores_<org>_auroc.csv by the ParaScape predictor (integration chosen
    on inner folds) and recompute q over all cells -> scores_<org>_parascape.csv; all integrations per type, seed
    and fold -> integration_<org>.csv. Resumable (per-type parts in the cache)."""
    G, cov, V = load_inputs(inputs)
    views = list(V)
    ids = G.index.astype(str).to_numpy()
    gg = gene_graph_labels(gene_graph, ids) if gene_graph else None
    fam = gene_families(gene_graph, families, ids)
    T = targets(pd.read_parquet(labels), ids, gg)
    REM = source_removal(removal, organism)
    cache = os.path.join(out, f"cache_{organism}"); part = os.path.join(cache, "integration_parts")
    os.makedirs(part, exist_ok=True)
    S = pd.read_csv(os.path.join(out, f"scores_{organism}_auroc.csv"))
    rows, pts = [], []
    for t in T:
        tag = os.path.join(part, t.replace("/", "_").replace(" ", "_") + ".pkl")
        if os.path.exists(tag):
            r_, p_ = pd.read_pickle(tag)
        else:
            r_, p_ = integrate_type(t, T, [v for v in views if v not in removed_views(REM, t)], G, cov, V, fam,
                                    cache, list(seeds), perms)
            pd.to_pickle((r_, p_), tag); log("integrated", t)
        if r_ is not None:
            rows.append(r_ | dict(removed_views=" ".join(removed_views(REM, t)))); pts.append(p_)
    old = S[S.row == ALL_MINUS_SOURCE]
    new = pd.DataFrame(rows)
    keep_untestable = old[~old.type.isin(new.type)]
    S2 = pd.concat([S[S.row != ALL_MINUS_SOURCE].drop(columns=["q_auroc", "q_auprc"], errors="ignore"),
                    new.assign(organism=organism), keep_untestable.drop(columns=["q_auroc", "q_auprc"], errors="ignore")],
                   ignore_index=True)
    m = S2.testable.astype(bool)
    S2.loc[m, "q_auroc"] = bh(S2.loc[m, "p_auroc"].values)
    S2.loc[m, "q_auprc"] = bh(S2.loc[m, "p_auprc"].values)
    S2.to_csv(os.path.join(out, f"scores_{organism}_parascape.csv"), index=False)
    P = pd.concat(pts); P.to_csv(os.path.join(out, f"integration_{organism}.csv"), index=False)
    return S2, P


# --------------------------------------------------------------------------------------------- zooms
#: five categories, one zoom each; tier = preference inside a category (Einar 2026-12-12)
CATEGORY = {"compartment": ("location", 1), "sub-organelle position": ("location", 2), "host-cell destination": ("location", 2),
            "complex": ("complex", 1), "interaction module": ("complex", 2), "physical partner": ("complex", 3),
            "pathway": ("function", 1), "GO process": ("function", 1), "EC": ("function", 2),
            "host-facing": ("host-facing", 1), "secreted / exported": ("host-facing", 1), "multigene family": ("host-facing", 1),
            "fitness in vitro": ("phenotype / stage", 1), "fitness in vivo": ("phenotype / stage", 1),
            "imaging phenotype": ("phenotype / stage", 1), "cell-cycle phase": ("phenotype / stage", 1),
            "stage-specific": ("phenotype / stage", 2), "condition-specific fitness": ("phenotype / stage", 2)}
CATEGORY_ORDER = ("location", "complex", "function", "host-facing", "phenotype / stage")
ONLY = {"fitness in vitro": {"low"}, "fitness in vivo": {"low"}}
NEG = {"not host-facing", "no defect", "non-member", "no stage bias", "typical"}


def cluster_stability(C: np.ndarray) -> np.ndarray:
    """Per cluster of seed 0: mean best-match Jaccard with the clusters of the other seeds."""
    return np.mean([CS.best_match_jaccard(C[0], C[s]) for s in range(1, len(C))], axis=0)


def zoom_choice(T: dict, genes, C: np.ndarray, gene_ids, min_stability=0.8, min_known=10, min_purity=0.6,
                min_unlabelled=3, min_cluster_share=0.25) -> pd.DataFrame:
    """Candidate (cluster, label class) zooms with stability, purity (known / labelled for the type), cluster
    share (known / cluster size), n known / unlabelled and gene ids; one chosen per category (relaxed to
    stability 0.7, purity 0.5 and half the cluster share when a category has none). The cluster share keeps a few known members lost in a
    large cluster from being shown as a module of that class."""
    cl = C[0]; stab = cluster_stability(C); gid = np.asarray(gene_ids)[genes]
    gpos = {g: k for k, g in enumerate(genes)}
    rows = []
    for t, (cat, tier) in CATEGORY.items():
        if t not in T:
            continue
        lab = {gpos[i]: s for i, s in T[t]["sets"].items() if i in gpos}
        for c in np.unique(cl):
            memb = np.nonzero(cl == c)[0]
            labelled = [m for m in memb if m in lab]; unl = [m for m in memb if m not in lab]
            if not labelled:
                continue
            cnt = pd.Series([x for m in labelled for x in lab[m]]).value_counts()
            cnt = cnt[[k for k in cnt.index if k not in NEG and (t not in ONLY or k in ONLY[t])]]
            if cnt.empty:
                continue
            cls, nk = cnt.index[0], int(cnt.iloc[0])
            rows.append(dict(category=cat, type=t, label=cls, tier=tier, cluster=int(c), cluster_size=len(memb),
                             stability=float(stab[c]), n_known=nk, purity=nk / len(labelled), n_unlabelled=len(unl),
                             known_ids=" ".join(gid[[m for m in labelled if cls in lab[m]]]),
                             candidate_ids=" ".join(gid[unl])))
    R = pd.DataFrame(rows)
    if R.empty:
        return R
    R["rank_score"] = R.n_known * R.purity
    R["cluster_share"] = R.n_known / R.cluster_size
    common = (R.n_known >= min_known) & (R.n_unlabelled >= min_unlabelled)
    R["eligible"] = common & (R.stability >= min_stability) & (R.purity >= min_purity) & (R.cluster_share >= min_cluster_share)
    # relaxed (a sparse label such as hyperLOPIT covers < 10 % of genes): half the cluster share
    R["eligible_relaxed"] = common & (R.stability >= 0.7) & (R.purity >= 0.5) & (R.cluster_share >= min_cluster_share / 2)
    R = R.sort_values(["tier", "rank_score"], ascending=[True, False]).reset_index(drop=True)
    R["chosen"] = False; R["relaxed"] = False; used = set()
    for cat in CATEGORY_ORDER:
        for col in ("eligible", "eligible_relaxed"):
            cand = R[(R.category == cat) & R[col] & ~R.cluster.isin(used)]
            if len(cand):
                i = cand.index[0]; R.loc[i, "chosen"] = True; R.loc[i, "relaxed"] = col != "eligible"
                used.add(R.loc[i, "cluster"]); break
    order = {c: k for k, c in enumerate(CATEGORY_ORDER)}
    E = R[R.eligible_relaxed | R.chosen].copy()
    E["_o"] = E.category.map(order)
    return E.sort_values(["chosen", "_o", "tier", "rank_score"], ascending=[False, True, True, False]).drop(columns="_o")


# --------------------------------------------------------------------------------------------- calls (Fig 2A)
#: minimum held-out precision of a new call (Fig 2A columns)
PRECISIONS = (0.95, 0.9, 0.85, 0.8, 0.75, 0.7)
#: classes that say "no" (negatives or the default state): never called as a new label
NO_CALL = set(NEG) | {"none predicted", "no excess", "not responsive", "not synthetic-lethal", "no effect", "no change",
                      "not enriched", "mixed", "tested, not engaged"}
NO_LABEL = "no label of this type"
#: membership types: the catalogue lists the members of each class only (an EC number, a complex, a domain family,
#: a TF family ...), so a gene without a label may belong to no class at all. Their precision is measured against
#: every gene of the embedding, genes without a label counting as wrong (as for the positive-only types).
OPEN_WORLD = {"EC", "complex", "pathway", "interaction module", "GO process", "InterPro domain family",
              "transporter / channel family", "transcription factor", "fold class", "multigene family",
              "host-cell destination", "sub-organelle position", "physical partner", "PTM", "RNA-binding / m6A",
              "condition-specific fitness", "cell-cycle phase"}


def setup_open(tgt: dict, genes):
    """(rows, Y, names) over every gene of the embedding: the classes (>= 10 genes) plus NO_LABEL for genes with
    none of them; None when no class is left."""
    gpos = {g: k for k, g in enumerate(genes)}
    names = sorted(set().union(*tgt["sets"].values())) if tgt["sets"] else []
    ci = {c: j for j, c in enumerate(names)}
    Y = np.zeros((len(genes), len(names)), bool)
    for i, cs in tgt["sets"].items():
        if i in gpos:
            for c in cs:
                Y[gpos[i], ci[c]] = True
    keep = [j for j, n in enumerate(names) if Y[:, j].sum() >= MIN_CLASS and n not in NO_CALL]
    Y = Y[:, keep]; names = [names[j] for j in keep]
    if not names:
        return None
    return np.arange(len(genes)), np.hstack([Y, ~Y.any(1)[:, None]]), names + [NO_LABEL]


def calibration(s, y, min_n: int = MIN_CLASS) -> tuple:
    """Held-out precision curve of one class. Returns (thresholds descending, calibrated precision): for each
    distinct held-out score s with at least `min_n` held-out genes scoring >= s, the precision of those genes,
    made conservative as the minimum over all thresholds >= s (so a call that passes p passes it at every
    stricter threshold too)."""
    o = np.argsort(-np.asarray(s, float), kind="mergesort"); s, y = np.asarray(s, float)[o], np.asarray(y, bool)[o]
    if not len(s):
        return np.array([]), np.array([])
    last = np.r_[np.where(np.diff(s) != 0)[0], len(s) - 1]
    n = last + 1; prec = np.cumsum(y)[last] / n
    k = n >= min_n
    return s[last][k], np.minimum.accumulate(prec[k])


def calibrated_precision(x, th, cons) -> np.ndarray:
    """Estimated precision of a call at score x: the calibrated precision of the largest held-out threshold
    <= x (the top threshold's value above the curve; 0 below its lowest threshold)."""
    x = np.asarray(x, float)
    if not len(th):
        return np.zeros(len(x))
    j = np.searchsorted(-th, -x, side="left")
    return np.where(j < len(th), cons[np.minimum(j, len(th) - 1)], 0.0)


#: per-gene predictors for the calls (Einar 2026-12-12); one is chosen per label type and outer fold on inner folds
PREDICTORS = ("weighted views", "cluster share", "kNN share", "logistic", "xgboost")
#: No class cap on XGBoost any more (Einar 2026-12-14): it was 10, which kept the arm out of the widest label
#: types, and the head-to-head showed the method itself is fine at 24 and 28 classes. The largest class count in
#: the T. gondii catalogue is 65 (InterPro domain family), then 41 (fold class); None means every label type gets
#: the arm, and a build that cannot fit one raises (`methods.xgboost_proba`) instead of being skipped quietly.
XGB_MAX_CLASSES = None
#: the widest label type in the catalogue, for the run-time note in the paper
LARGEST_LABEL_CLASSES = 65
N_INNER = 4


def label_strings(Y, names) -> np.ndarray:
    """One class name per labelled row for the single-label learners: the class, or the rarest of several."""
    rare = np.argsort(Y.sum(0), kind="mergesort")
    first = np.array([next(j for j in rare if row[j]) for row in Y])
    return np.asarray(names, object)[first]


def _fit_views(ctx: dict, Y, tr) -> dict:
    """{view: (clusters, number of clusters, weight)} of the weighted-views predictor: per view the resolution and the
    weight (inner AUROC above chance, weights sum to 1) from inner folds of the training genes."""
    rws = ctx["rws"]; tri = np.where(tr)[0]
    inn = family_folds(ctx["fl"][tri], N_INNER, 100)
    parts, emb = [], []
    for Cr in ctx["Cv"].values():
        sc = {r: np.nanmean(_inner(Y, Cr[r][0][rws], Cr[r][0].max() + 1, tri, inn)) for r in Cr}
        r = max(sc, key=sc.get)
        parts.append((Cr[r][0][rws], Cr[r][0].max() + 1)); emb.append(Cr[r][0])
    w = _weights(Y, parts, tri, inn)
    return {v: (cl, ncl, wi / w.sum()) for v, (_, ncl), cl, wi in zip(ctx["Cv"], parts, emb, w) if wi > 0}


def view_shares(ctx: dict, Y, tr, query, fit: dict | None = None) -> dict:
    """{view: weight x cluster shares of the query genes}; their sum is the weighted-views score."""
    fit = fit or _fit_views(ctx, Y, tr)
    return {v: wi * cluster_shares(Y, cl[ctx["rws"]], ncl, tr)[cl[query]] for v, (cl, ncl, wi) in fit.items()}


def predictor_scores(name: str, ctx: dict, Y, tr, query, res=None) -> np.ndarray:
    """Scores (query genes x classes) of one predictor trained on the labelled rows `tr` (bool over rows).

    * weighted views: ParaScape's own integration (`integrate`, "weighted views"): per view, cluster shares at the
      resolution best on inner folds of the training genes, averaged with weights = inner AUROC above chance
      (`_inner`, `_weights`);
    * cluster share: share of the labelled training genes in the gene's Leiden cluster (`cluster_shares`) on the
      concatenated embedding, averaged over the Leiden seeds at resolution `res`;
    * kNN share: share among its 15 nearest labelled training genes in the same embedding (the integrated PCs);
    * logistic / xgboost: `methods.logistic_proba` / `methods.xgboost_proba` (the item-136 learners) on the
      feature columns of the input views; positive-only types by PU bagging.
    `query` = embedding gene indices; ctx holds rws, P (PCs), C (partitions), Cv (per-view partitions on the
    embedding genes, `_on`), fl (families of the rows), X (features), y (label strings per embedding gene), fam,
    names, pu."""
    rws, names = ctx["rws"], ctx["names"]
    query = np.asarray(query, int)
    if not len(query):
        return np.zeros((0, Y.shape[1]))
    if name == "cluster share":
        return np.mean([cluster_shares(Y, Pp[rws], Pp.max() + 1, tr)[Pp[query]] for Pp in ctx["C"][res]], axis=0)
    if name == "weighted views":
        return sum(view_shares(ctx, Y, tr, query).values())
    if name == "kNN share":
        from sklearn.neighbors import NearestNeighbors
        tri = rws[tr]
        nn = NearestNeighbors(n_neighbors=min(K, len(tri))).fit(ctx["P"][tri])
        idx = nn.kneighbors(ctx["P"][query], return_distance=False)
        return Y[tr][idx].mean(1)
    from . import methods as MT
    trm = np.zeros(len(ctx["P"]), bool); trm[rws[tr]] = True
    tem = np.zeros(len(ctx["P"]), bool); tem[query] = True
    if name == "logistic":
        Pq = MT.logistic_proba(ctx["X"], ctx["y"], trm, tem, list(names), pu_positive=ctx["pu"])
    elif name == "xgboost":
        Pq = MT.xgboost_proba(ctx["X"], ctx["y"], trm, tem, list(names), ctx["fam"], pu_positive=ctx["pu"])
    else:
        raise ValueError(name)
    return np.asarray(Pq, float)[np.searchsorted(np.flatnonzero(tem), query)]


def predictors_for(names, predictors=PREDICTORS) -> list:
    out = []
    for p in predictors:
        if p == "xgboost":
            try:
                import xgboost  # noqa: F401
            except ImportError:
                continue
            if XGB_MAX_CLASSES is not None and len(names) > XGB_MAX_CLASSES:
                continue
        out.append(p)
    return out


def heldout_test(oof, Y, fo, perms: int = 1000, seed: int = 7) -> tuple:
    """Shuffled-label test of held-out scores: mean over folds of the macro AUROC, against labels permuted among
    the held-out genes of each fold (scores fixed: they were made without those labels). Sequential stopping
    (Besag & Clifford 1991: at 10 exceedances). Returns (statistic, p, permutations)."""
    from scipy.stats import rankdata
    parts = [(rankdata(oof[fo == f], axis=0), Y[fo == f]) for f in range(NFOLD) if (fo == f).any()]
    st = np.nanmean([auroc_ranked(R, Yt) for R, Yt in parts])
    rng = np.random.default_rng(seed); ge = 0; k = 0
    for k in range(1, perms + 1):
        ge += np.nanmean([auroc_ranked(R, Yt[rng.permutation(len(Yt))]) for R, Yt in parts]) >= st
        if ge >= 10:
            break
    return float(st), (1 + ge) / (1 + k), k


def type_setup(tgt: dict, genes, C: dict, fam, seed: int = 0, open_world: bool = False, P=None, X=None, Cv=None):
    """What every predictor of one label type works on: dict(rws, Y, names, ctx, choice, fo), or None when the type
    is not testable. `choice` = the nested Leiden resolution per (seed, fold), `fo` = the outer family fold per row."""
    st = setup_open(tgt, genes) if open_world or tgt["kind"] == "pos" else setup(tgt, genes)
    if st is None:
        return None
    rws, Y, names = st
    ys = np.full(len(genes), None, object); ys[rws] = label_strings(Y, names)
    ctx = dict(rws=rws, names=names, C=C, P=P, X=X, y=ys, fam=np.asarray(fam)[genes], Cv=Cv,
               fl=np.asarray(fam)[genes[rws]], pu="member" if tgt["kind"] == "pos" else None)
    choice, _, folds = choose_resolutions({"t": st}, C, fam, genes, (seed,))
    return dict(rws=rws, Y=Y, names=names, ctx=ctx, choice=choice, fo=folds[("t", seed)])


def callable_classes(names) -> list:
    """Column indices of the classes that can be called as a new label (no negatives, no NO_LABEL)."""
    return [j for j, c in enumerate(names) if c not in NO_CALL and c != NO_LABEL]


def type_calls(tgt: dict, known: set, genes, C: dict, fam, precisions=PRECISIONS, seed: int = 0, gene_ids=None,
               open_world: bool = False, P=None, X=None, predictors=("cluster share",), perms: int = 1000,
               Cv: dict | None = None):
    """New calls for one label type on one embedding (5-fold CV grouped by family).

    * Predictors (`predictor_scores`): for every outer fold, each predictor is scored on N_INNER inner family folds
      of the training genes (macro AUROC) and the best is used for the held-out genes of that fold; the Leiden
      resolution of the cluster share is the nested choice of `choose_resolutions`. Every labelled gene is scored
      once, out of fold. All predictors' held-out AUROC per fold are returned for comparison.
    * Calibration per class on the pooled held-out scores (`calibration`).
    * Candidates: genes of the embedding with no label of the type (`known`), scored by the predictor chosen most
      often, trained on all labelled genes. Positive-only and `open_world` types (`setup_open`): every gene of the
      embedding is held out once and genes without a label count as wrong; the candidates are those genes, scored
      out of fold. Negative classes (`NO_CALL`) are never called.
    * Significance: `heldout_test` on the held-out scores of the chosen predictor.
    * Fold values: per fold, the precision of the held-out calls that pass each p (5 values).
    `genes` are indices into `gene_ids` (the embedding genes); `known` holds such indices; P = PCs and X = feature
    columns of the embedding genes (needed by kNN share and the learners).
    Returns (summary dict, calls DataFrame, predictor comparison DataFrame, per-class counts DataFrame) or None
    when not testable here."""
    open_world = open_world or tgt["kind"] == "pos"
    ts = type_setup(tgt, genes, C, fam, seed, open_world, P, X, Cv)
    if ts is None:
        return None
    rws, Y, names, ctx, choice, fo = (ts[k] for k in ("rws", "Y", "names", "ctx", "choice", "fo"))
    preds = [p for p in predictors_for(names, predictors) if p != "weighted views" or Cv]
    fl = ctx["fl"]
    oof = {p: np.zeros(Y.shape, float) for p in preds}
    cmp_rows, chosen = [], {}
    for f in range(NFOLD):
        tr, te = fo != f, fo == f
        tri = np.where(tr)[0]; inn = family_folds(fl[tri], N_INNER, 100 + seed)
        r = choice[(seed, f)]; inner = {}
        for p in preds:
            iv = []
            for g in range(N_INNER):
                trg = np.zeros(len(Y), bool); trg[tri[inn != g]] = True
                teg = tri[inn == g]
                iv.append(auroc(predictor_scores(p, ctx, Y, trg, rws[teg], r), Y[teg]))
            inner[p] = float(np.nanmean(iv))
            oof[p][te] = predictor_scores(p, ctx, Y, tr, rws[te], r)
        chosen[f] = max(inner, key=lambda p: (inner[p], -preds.index(p)))
        for p in preds:
            cmp_rows.append(dict(predictor=p, fold=f, inner_auroc=inner[p], auroc=auroc(oof[p][te], Y[te]),
                                 auprc=auprc(oof[p][te], Y[te])[0], chosen=p == chosen[f],
                                 resolution=r if p == "cluster share" else np.nan))
    S = np.zeros(Y.shape)
    for f in range(NFOLD):
        S[fo == f] = oof[chosen[f]][fo == f]
    use = pd.Series(list(chosen.values())).mode().iloc[0]
    res = pd.Series([choice[(seed, f)] for f in range(NFOLD)]).mode().iloc[0]
    callable_ = callable_classes(names)
    cal = {j: calibration(S[:, j], Y[:, j]) for j in callable_}
    gid = np.asarray(genes) if gene_ids is None else np.asarray(gene_ids)[genes]
    if open_world:
        cand = np.array([k for k in np.where(Y[:, -1])[0] if genes[rws[k]] not in known], int)
        cand_genes, Sc = gid[rws[cand]], S[cand]
    else:
        lab = np.zeros(len(genes), bool); lab[rws] = True
        unl = np.array([k for k in range(len(genes)) if not lab[k] and genes[k] not in known], int)
        Sc = predictor_scores(use, ctx, Y, np.ones(len(Y), bool), unl, res)
        cand_genes = gid[unl]
    E = np.zeros((len(cand_genes), len(names)))
    Eh = np.zeros(Y.shape)
    for j in callable_:
        E[:, j] = calibrated_precision(Sc[:, j], *cal[j])
        Eh[:, j] = calibrated_precision(S[:, j], *cal[j])
    best = E.max(1) if len(names) else np.zeros(len(cand_genes))
    stat, p_val, npm = heldout_test(S, Y, fo, perms)
    summ = dict(kind=tgt["kind"], open_world=open_world, n_labelled_used=len(rws), n_classes=len(names),
                n_candidates=len(cand_genes), resolution=res, predictors="; ".join(preds),
                predictor_used="; ".join(chosen[f] for f in range(NFOLD)), predictor_candidates=use,
                heldout_auroc=stat, p_heldout=p_val, n_perms=npm,
                max_precision=max([float(c[1][0]) if len(c[1]) else 0.0 for c in cal.values()] or [0.0]))
    for p in precisions:
        summ[f"new_{p:g}"] = int((best >= p).sum())
        fp = []
        for f in range(NFOLD):
            m = fo == f
            called = Eh[m][:, callable_] >= p
            fp.append(float((called & Y[m][:, callable_]).sum() / called.sum()) if called.sum() else np.nan)
        summ[f"heldout_calls_{p:g}"] = int((Eh[:, callable_] >= p).sum())
        summ[f"precision_folds_{p:g}"] = " ".join("nan" if np.isnan(v) else f"{v:.3f}" for v in fp)
        summ[f"precision_mean_{p:g}"] = float(np.nanmean(fp)) if np.isfinite(fp).any() else np.nan
        summ[f"precision_sd_{p:g}"] = float(np.nanstd(fp, ddof=1)) if np.isfinite(fp).sum() > 1 else np.nan
    per_class = pd.DataFrame([dict(label_class=names[j], n_known_class=int(Y[:, j].sum()),
                                   max_precision=float(cal[j][1][0]) if len(cal[j][1]) else 0.0,
                                   **{f"new_{p:g}": int((E[:, j] >= p).sum()) for p in precisions})
                              for j in callable_])
    rows = []
    lo = min(precisions)
    for k, j in zip(*np.where(E >= lo)):
        rows.append(dict(gene_id=cand_genes[k], label_class=names[j], score=float(Sc[k, j]),
                         estimated_precision=float(E[k, j]),
                         min_precision_passed=max(p for p in precisions if E[k, j] >= p)))
    return (summ, pd.DataFrame(rows, columns=["gene_id", "label_class", "score", "estimated_precision",
                                              "min_precision_passed"]), pd.DataFrame(cmp_rows), per_class)


_W = {}


def part_path(part: str, t: str) -> str:
    return os.path.join(part, t.replace("/", "_").replace(" ", "_") + ".pkl")


def type_inputs(w: dict, t: str, per_view: bool = True) -> dict:
    """Embedding, partitions, features and per-view partitions of a label type (all data minus its source views)."""
    G, cov, V = w["G"], w["cov"], w["V"]
    vs = [v for v in w["views"] if v not in removed_views(w["REM"], t)]
    genes, P, C = embed(vs, G, cov, V, w["cache"])
    cols = [c for v in vs for c in V[v]]
    Cv = None
    if per_view:
        Cv = {}
        for v in vs:
            gv, _, Cvv = embed([v], G, cov, V, w["cache"])
            Cv[v] = _on(genes, gv, Cvv)
    return dict(genes=genes, P=P, C=C, X=G.iloc[genes][cols].to_numpy(np.float32), Cv=Cv,
                col_view=np.array([v for v in vs for _ in V[v]]))


def _calls_part(t):
    """One label type of `calls` (module-level so worker processes can run it); cached as a part file."""
    w = _W
    tag = part_path(w["part"], t)
    if os.path.exists(tag):
        return tag
    d = type_inputs(w, t, "weighted views" in w["predictors"])
    r = type_calls(w["T"][t], w["known"][t], d["genes"], d["C"], w["fam"], w["precisions"], w["seed"], w["ids"],
                   t in OPEN_WORLD, P=d["P"], X=d["X"], predictors=w["predictors"], perms=w["perms"], Cv=d["Cv"])
    pd.to_pickle(r, tag)
    log("calls", t, None if r is None else {p: r[0][f"new_{p:g}"] for p in w["precisions"]},
        None if r is None else r[0]["predictor_used"])
    return tag


def calls_context(inputs, labels, gene_graph, out, organism="tg", removal=SOURCE_REMOVAL, seed: int = 0,
                  families=None) -> dict:
    """Everything `calls` and its checks (`call_checks`) read, loaded once."""
    G, cov, V = load_inputs(inputs)
    ids = G.index.astype(str).to_numpy()
    gg = gene_graph_labels(gene_graph, ids) if gene_graph else None
    fam = gene_families(gene_graph, families, ids)
    L = pd.read_parquet(labels)
    T = targets(L, ids, gg)
    ix = {g: i for i, g in enumerate(ids)}
    known = {t: {ix[g] for g in L.loc[L["type"] == t, "gene_id"] if g in ix} | set(T[t]["sets"]) for t in T}
    return dict(G=G, cov=cov, V=V, views=list(V), ids=ids, fam=fam, T=T, REM=source_removal(removal, organism), known=known,
                cache=os.path.join(out, f"cache_{organism}"), seed=seed)


def calls(inputs, labels, gene_graph, out, organism="tg", perms=1000, precisions=PRECISIONS, removal=SOURCE_REMOVAL,
          seed: int = 0, predictors=PREDICTORS, workers: int = 1, tag: str = "calls", existing_only: bool = False,
          families=None):
    """Fig 2A: per label type the known genes and the new genes called at held-out precision >= each p, on the
    all-minus-source embedding of the type (embeddings cached by `score`), with the per-gene predictor chosen on
    inner folds (`type_calls`). Significance = `heldout_test`, Benjamini-Hochberg across the testable label types.
    Writes <tag>_<org>_summary.csv, <tag>_<org>_genes.csv (gene, label type, class, score, estimated precision)
    <tag>_<org>_predictors.csv (held-out AUROC / AUPRC per label type, predictor and fold) and
    <tag>_<org>_classes.csv (per label class: known genes and new genes at each p) and <tag>_<org>_categories.csv
    (per label category of `label_categories.tsv`: union of the significant types' new genes). `existing_only`:
    aggregate only the label types already finished (files <tag>_partial_*), computing nothing. Resumable: one
    part file per label type in <out>/cache_<org>/<tag>_parts; `workers` label types at a time."""
    w = calls_context(inputs, labels, gene_graph, out, organism, removal, seed, families)
    T, REM, views, ids, known = (w[k] for k in ("T", "REM", "views", "ids", "known"))
    part = os.path.join(w["cache"], f"{tag}_parts"); os.makedirs(part, exist_ok=True)
    _W.update(w, part=part, precisions=precisions, predictors=tuple(predictors), perms=perms)
    types = list(T)
    if existing_only:            # progress view of a running job: aggregate the finished label types only
        types = [t for t in types if os.path.exists(part_path(part, t))]
        tags = [part_path(part, t) for t in types]
        tag = f"{tag}_partial"
    elif workers > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(workers) as pool:
            tags = pool.map(_calls_part, types, chunksize=1)
    else:
        tags = [_calls_part(t) for t in types]
    summ, gl, cmp_, cls_ = [], [], [], []
    for t, f in zip(types, tags):
        vs = [v for v in views if v not in removed_views(REM, t)]
        base = dict(type=t, n_known=len(known[t]), embedding=embedding_name(vs, views),
                    removed_views=" ".join(removed_views(REM, t)))
        r = pd.read_pickle(f)
        if r is None:
            summ.append(base | dict(testable=False)); continue
        s, g, c, k = r
        summ.append(base | dict(testable=True) | s)
        gl.append(g.assign(label_type=t)); cmp_.append(c.assign(type=t)); cls_.append(k.assign(type=t))
    R = pd.DataFrame(summ); R.insert(0, "organism", organism)
    m = R.testable.astype(bool)
    R.loc[m, "q_heldout"] = bh(R.loc[m, "p_heldout"].values)
    R["significant"] = R.q_heldout < 0.05
    R.to_csv(os.path.join(out, f"{tag}_{organism}_summary.csv"), index=False)
    GL = pd.concat(gl) if gl else pd.DataFrame(columns=["gene_id", "label_class", "score", "estimated_precision",
                                                        "min_precision_passed", "label_type"])
    GL = GL[["gene_id", "label_type", "label_class", "score", "estimated_precision", "min_precision_passed"]]
    GL = GL.sort_values(["label_type", "estimated_precision", "score"], ascending=[True, False, False])
    GL.to_csv(os.path.join(out, f"{tag}_{organism}_genes.csv"), index=False)
    kid = {t: {ids[i] for i in ks} for t, ks in known.items()}
    category_counts(R, GL, kid, precisions).to_csv(os.path.join(out, f"{tag}_{organism}_categories.csv"), index=False)
    CP = pd.concat(cmp_) if cmp_ else pd.DataFrame()
    CP.to_csv(os.path.join(out, f"{tag}_{organism}_predictors.csv"), index=False)
    if cls_:
        K = pd.concat(cls_)
        K[["type"] + [c for c in K.columns if c != "type"]].to_csv(os.path.join(out, f"{tag}_{organism}_classes.csv"),
                                                                   index=False)
    return R, GL, CP


LABEL_CATEGORIES = os.path.join(DATA, "label_types", "label_categories.tsv")


def label_categories(path: str = LABEL_CATEGORIES) -> pd.DataFrame:
    """type -> category (about 8 groups for the short Fig 2A), with the category order."""
    return pd.read_csv(path, sep="\t", keep_default_na=False)


def category_counts(R: pd.DataFrame, GL: pd.DataFrame, known: dict, precisions=PRECISIONS,
                    categories: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per category: known genes (union over its label types), and new genes at each p = union over its testable
    label types of the genes with a call of estimated precision >= p (a gene new for two types counts once).
    `known` = {type: set of gene ids}."""
    Cg = label_categories() if categories is None else categories
    cat = dict(zip(Cg["type"], Cg["category"]))
    missing = sorted(set(R["type"]) - set(cat))
    if missing:
        raise ValueError(f"label types without a category: {missing}")
    best = GL.groupby(["label_type", "gene_id"]).estimated_precision.max().reset_index()
    rows = []
    for c in pd.unique(Cg["category"]):
        types = [t for t in R["type"] if cat[t] == c]
        if not types:
            continue
        tst = [t for t in types if bool(R.set_index("type").loc[t, "testable"])]
        sig = [t for t in tst if bool(R.set_index("type").loc[t, "significant"])]
        b = best[best.label_type.isin(sig)]
        row = dict(category=c, n_types=len(types), n_testable=len(tst), n_significant=len(sig),
                   types="; ".join(types), n_known=len(set().union(*[known[t] for t in types])))
        for p in precisions:
            row[f"new_{p:g}"] = int(b.loc[b.estimated_precision >= p, "gene_id"].nunique())
        rows.append(row)
    return pd.DataFrame(rows)


def compare_predictors(CP: pd.DataFrame, metric: str = "auroc") -> pd.DataFrame:
    """Per label type and predictor: mean and SD of the held-out metric over the 5 folds and how often it was
    chosen on the inner folds."""
    g = CP.groupby([k for k in ("type", "predictor") if k in CP.columns])
    return pd.DataFrame({f"{metric}_mean": g[metric].mean(), f"{metric}_sd": g[metric].std(ddof=1),
                         "times_chosen": g.chosen.sum(), "n_folds": g.size()}).reset_index()


# --------------------------------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="parascape-predictiveness", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("score", help="per-view and all-minus-source AUROC / AUPRC with the permutation test")
    for p in (s,):
        p.add_argument("--inputs", required=True); p.add_argument("--labels", required=True)
        p.add_argument("--gene-graph", default=None); p.add_argument("--out", required=True)
        p.add_argument("--organism", default="tg"); p.add_argument("--perms", type=int, default=200)
        p.add_argument("--removal", default=SOURCE_REMOVAL)
    i = sub.add_parser("integrate", help="compare the integrations and write the ParaScape row (after score)")
    i.add_argument("--inputs", required=True); i.add_argument("--labels", required=True)
    i.add_argument("--gene-graph", default=None); i.add_argument("--out", required=True)
    i.add_argument("--organism", default="tg"); i.add_argument("--perms", type=int, default=200)
    i.add_argument("--removal", default=SOURCE_REMOVAL)
    u = sub.add_parser("umap", help="add a display UMAP to a cached embedding")
    u.add_argument("--cache", required=True); u.add_argument("--name", required=True)
    z = sub.add_parser("zooms", help="choose the cluster zooms on the all-views embedding")
    for p in (z,):
        p.add_argument("--inputs", required=True); p.add_argument("--labels", required=True)
        p.add_argument("--gene-graph", default=None); p.add_argument("--out", required=True)
        p.add_argument("--organism", default="tg")
    c = sub.add_parser("calls", help="known and new genes per label type at held-out precision >= p (Fig 2A)")
    c.add_argument("--inputs", required=True); c.add_argument("--labels", required=True)
    c.add_argument("--gene-graph", default=None); c.add_argument("--out", required=True)
    c.add_argument("--organism", default="tg"); c.add_argument("--perms", type=int, default=1000)
    c.add_argument("--removal", default=SOURCE_REMOVAL)
    c.add_argument("--precision", type=float, nargs="+", default=list(PRECISIONS))
    c.add_argument("--predictors", nargs="+", default=list(PREDICTORS), choices=list(PREDICTORS))
    c.add_argument("--workers", type=int, default=1); c.add_argument("--tag", default="calls")
    for p in (s, i, c):
        p.add_argument("--families", default=None, help="gene_id, family table for the CV folds (families.parquet)")
    n = sub.add_parser("inputs", help="write genes.parquet / coverage.parquet / views.json / families.parquet of "
                                      "an organism (parascape.predictiveness_inputs)")
    n.add_argument("--organism", required=True, choices=["tg", "pf"]); n.add_argument("--out", required=True)
    n.add_argument("--esm", default=None, help="gene-keyed ESM-2 feature parquet")
    n.add_argument("--structure-dir", default=None, help="directory with secondary_structure.parquet + 3di.fasta")
    n.add_argument("--chromatin-store", default=None, help="chromatin store (used when the node table has no chromatin view)")
    a = ap.parse_args(argv)
    if a.cmd == "inputs":
        from . import predictiveness_inputs as PI
        man = PI.build_inputs(a.organism, a.out, a.esm, a.structure_dir, a.chromatin_store)
        log("inputs:", man["genes"], "genes;", {k: v["columns"] for k, v in man["views"].items()},
            "missing:", man["missing_views"])
    elif a.cmd == "calls":
        R, GL, _ = calls(a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.perms, tuple(a.precision), a.removal,
                         predictors=a.predictors, workers=a.workers, tag=a.tag, families=a.families)
        log("calls: wrote", len(R), "label types and", len(GL), "gene calls")
    elif a.cmd == "score":
        S = score(a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.perms, removal=a.removal, families=a.families)
        m = S.testable.astype(bool)
        log("wrote", len(S), "rows; AUROC q<0.05:", int((S.q_auroc < 0.05).sum()), "of", int(m.sum()))
    elif a.cmd == "integrate":
        S2, P = integrate(a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.perms, removal=a.removal,
                          families=a.families)
        log("integrated", int(S2.testable.sum()), "cells; chosen:", P[P.chosen].integration.value_counts().to_dict())
    elif a.cmd == "umap":
        f = os.path.join(a.cache, a.name + ".npz"); zz = dict(np.load(f))
        if "U" not in zz:
            zz["U"] = umap_layout(zz["P"]); np.savez_compressed(f, **zz)
        log("umap", a.name)
    else:
        G, cov, V = load_inputs(a.inputs)
        ids = G.index.astype(str).to_numpy()
        T = targets(pd.read_parquet(a.labels), ids, gene_graph_labels(a.gene_graph, ids) if a.gene_graph else None)
        S = pd.read_csv(os.path.join(a.out, f"scores_{a.organism}_auroc.csv"))
        res = float(S[(S.row == "all") & S.testable.astype(bool)].res_mode.mode().iloc[0])
        genes, _, C = embed(list(V), G, cov, V, os.path.join(a.out, f"cache_{a.organism}"))
        E = zoom_choice(T, genes, C[res], ids).assign(resolution=res)
        E.to_csv(os.path.join(a.out, "zoom_choice.csv"), index=False)
        log("zooms", E[E.chosen][["category", "type", "label", "cluster", "stability", "n_known", "n_unlabelled"]].to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
