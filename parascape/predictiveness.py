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
* **Zooms.** `zoom_choice`: stable clusters (best-match Jaccard across seeds, `cluster_stability`) holding many
  known members of one label class and several unlabelled genes, one per label category.

CLI: ``python -m parascape.predictiveness score|umap|zooms ...`` (``parascape-predictiveness``).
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
def source_removal(path: str = SOURCE_REMOVAL) -> pd.DataFrame:
    """The source-removal table: type, removed_views (space separated), reason, unsure."""
    t = pd.read_csv(path, sep="\t", keep_default_na=False)
    t["removed_views"] = t["removed_views"].astype(str)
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


def targets(labels: pd.DataFrame, ids, gg: dict | None = None) -> dict:
    """label type -> dict(kind 'cls' | 'pos', sets {gene index: frozenset(classes)}, note)."""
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
        else:
            dd = d.drop_duplicates("gene_id")
            s = {ix[g]: frozenset([str(v)]) for g, v in zip(dd.gene_id, dd.value) if g in ix}
            note = "catalogue value"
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
def class_scores(Y, cl, ncl, tr, te):
    """Per held-out gene and class: share of the labelled training genes in its cluster carrying the class."""
    cnt = np.zeros((ncl, Y.shape[1])); np.add.at(cnt, cl[tr], Y[tr])
    n = np.zeros(ncl); np.add.at(n, cl[tr], 1)
    frac = np.where(n[:, None] > 0, cnt / np.maximum(n, 1)[:, None], Y[tr].mean(0)[None, :])
    return frac[cl[te]], Y[te]


def auroc(S, Yt) -> float:
    """Macro one-vs-rest AUROC over classes with positive and negative genes (ties = average rank)."""
    from scipy.stats import rankdata
    npos = Yt.sum(0); nneg = len(Yt) - npos
    ok = (npos > 0) & (nneg > 0)
    if not ok.any():
        return np.nan
    R = rankdata(S[:, ok], axis=0)
    return float((((R * Yt[:, ok]).sum(0) - npos[ok] * (npos[ok] + 1) / 2) / (npos[ok] * nneg[ok])).mean())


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


def score(inputs, labels, gene_graph, out, organism="tg", perms=200, seeds=SEEDS, removal=SOURCE_REMOVAL):
    """Every view, all views, and all minus source for every label type; writes scores_<org>_auroc.csv,
    scores_<org>_auroc_points.csv and resolution_sweep_<org>_auroc.csv. Resumable (parts in the cache)."""
    G, cov, V = load_inputs(inputs)
    views = list(V)
    ids = G.index.astype(str).to_numpy()
    gg = gene_graph_labels(gene_graph, ids) if gene_graph else None
    fam = families_from_gene_graph(gene_graph, ids) if gene_graph else ids.copy()
    T = targets(pd.read_parquet(labels), ids, gg)
    REM = source_removal(removal)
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


def compare_with_parts(S: pd.DataFrame, metric: str = "auroc", parts: dict = PARTS,
                       reference: str = ALL_MINUS_SOURCE) -> pd.DataFrame:
    """Paired Wilcoxon signed-rank test, ParaScape (all views minus the label's source) vs each part, over the
    label types testable in both; Holm across the parts."""
    from scipy.stats import wilcoxon
    T = S[S.testable.astype(bool)].set_index(["row", "type"])[f"{metric}_mean"]
    ref = T.xs(reference, level="row")
    rows = []
    for name, view in parts.items():
        part = T.xs(view, level="row")
        common = ref.index.intersection(part.index)
        a, b = ref.loc[common].values, part.loc[common].values
        w = wilcoxon(a, b)
        rows.append(dict(metric=metric, comparison=f"ParaScape vs {name}", n_label_types=len(common),
                         median_parascape=float(np.median(a)), median_part=float(np.median(b)),
                         median_difference=float(np.median(a - b)), W=float(w.statistic), p=float(w.pvalue)))
    R = pd.DataFrame(rows)
    R["p_holm"] = holm(R.p.values)
    return R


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
    u = sub.add_parser("umap", help="add a display UMAP to a cached embedding")
    u.add_argument("--cache", required=True); u.add_argument("--name", required=True)
    z = sub.add_parser("zooms", help="choose the cluster zooms on the all-views embedding")
    for p in (z,):
        p.add_argument("--inputs", required=True); p.add_argument("--labels", required=True)
        p.add_argument("--gene-graph", default=None); p.add_argument("--out", required=True)
        p.add_argument("--organism", default="tg")
    a = ap.parse_args(argv)
    if a.cmd == "score":
        S = score(a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.perms, removal=a.removal)
        m = S.testable.astype(bool)
        log("wrote", len(S), "rows; AUROC q<0.05:", int((S.q_auroc < 0.05).sum()), "of", int(m.sum()))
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
