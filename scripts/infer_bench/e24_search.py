"""E24 of the Infer benchmark: hyperparameter search for gene clustering and maps, scored by known genes.

Einar 2026-12-01: "try everything and see what gets the best score"; the positive control is how well KNOWN
INTERACTING PROTEINS and known gene sets cluster together. Inputs come from `e24_inputs.py` (inputs.npz,
meta.pkl): the E23 profile whitened (a, cluster_all now), the same 99 % PCA unwhitened (b, Brieflow align.py),
Brieflow TVN (c; with every gene as the reference it is a rotation of (a), checked, not re-run), and the first
50 components unwhitened (d) and whitened (d_w).

Clustering grid (every partition a 5-seed consensus, `cluster_all.consensus_partition` rule: co-association,
average linkage cut at the median seed count):
  cosine kNN graph, k in KNNS: Leiden modularity (RBConfiguration) x RES_MOD, Leiden CPM x RES_CPM,
  Louvain x RES_LOUV, Infomap (two-level) x Markov time MARKOV, nested SBM (graph-tool, levels 0-2);
  Brieflow: Leiden (RBConfiguration) on PHATE's diffusion operator (cosine, decay 40, knn PH_GRAPH_KNN) x RES_PH;
  HDBSCAN on the L2-normalised profile (min cluster size x min samples) and on every 2-D map.
Maps: PHATE (knn x t x gamma, decay 40), UMAP and densMAP (n_neighbors x min_dist), PaCMAP, TriMap, MDE.

PRIMARY score (chosen on development genes, reported on held-out genes):
  pairs  - co-clustering excess of known interacting pairs: share of pairs in one cluster minus the share for
           random gene pairs (sum n_k(n_k-1) / N(N-1)), mean over StarPath crosslinks, STRING measured in
           Toxoplasma and CORUM complexes (copied by orthology); development pairs = both genes development,
           held-out pairs = at least one held-out gene. Enrichment (share / random) is reported beside it.
  sets   - the same excess for pairs inside known multi-member sets (every value of the 11 benchmark labels with
           >= 5 development members: complexes, STRING modules, hyperLOPIT niches, compartments, KEGG, EC, cell
           cycle, host-facing), mean over sets within a label then over labels.
  f1     - development: mean recovery F1 over the 3 inner family folds (E15 protocol); held-out: F1 of the
           cluster-based labelling of held-out families (E23).
  combined = mean of the three, each divided by the current default (a, k 10, Leiden modularity 4).
  Chosen = best combined (development) among sets whose largest cluster is <= 10 % of genes and whose
  development F1 is >= 97 % of the default's (the excess scores alone reward a few giant clusters).
SECONDARY (maps): trustworthiness / continuity at k 10 and 30, kNN-10 preservation, Spearman correlation of
  inter-cluster centroid distances (profile vs map), island separation (silhouette of clusters >= 15 genes) and
  the share of stray members (most of a gene's 15 map neighbours outside its cluster), against the winning
  partition; and the map's own primary score: AUROC of known-pair map distance against random pairs.

    python e24_search.py --dir RUN parts [--jobs N]      # every partition (resumable, one file each)
    python e24_search.py --dir RUN embed [--jobs N]      # every map (resumable)
    python e24_search.py --dir RUN score [--jobs N]      # scores, extra seeds for the leaders, outputs
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

INPUTS = ("a_whitened424", "b_pca99", "d_top50", "d_top50w")
KNNS = (10, 15, 30)
RES_MOD = (0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0)
RES_CPM = (0.005, 0.01, 0.02, 0.05, 0.1, 0.2)
RES_LOUV = (1.0, 2.0, 4.0, 8.0)
MARKOV = (0.5, 1.0, 2.0)
PH_GRAPH_KNN = (5, 10, 30)
RES_PH = (1.0, 2.0, 5.0, 12.0, 20.0)
HDB_MCS = (5, 10, 20, 40, 80)
HDB_MS = (0, 3)                     # 0: min_samples = min_cluster_size (sklearn default)
HDB_MAP_MCS = (10, 20, 40)
CONSENSUS = 5
PAIR_SETS = ("crosslink (XL-MS, measured)", "STRING, measured in Toxoplasma", "CORUM, copied by orthology")
BASELINE = "a_whitened424__leiden__k10__r4__s0"
BRIEFLOW = "a_whitened424__leiden_phate__k10__r12__s0"      # aconcagua config: cosine PHATE, Leiden 12
LEADERS = 6
SEEDS_EXTRA = (1, 2)
MAX_LARGEST = 0.10
F1_KEEP = 0.97


def key(inp, method, k, r, s):
    return f"{inp}__{method}__k{k}__r{r:g}__s{s}"


def parse(name):
    inp, method, k, r, s = name.split("__")
    return inp, method, int(k[1:]), float(r[1:]), int(s[1:])


# ============================================================================================ partitions
def _limit():
    import threadpoolctl
    threadpoolctl.threadpool_limits(1)


def knn_graph(E, k):
    from scipy.sparse import csr_matrix
    from sklearn.neighbors import NearestNeighbors
    n = len(E)
    _, ind = NearestNeighbors(n_neighbors=k + 1, metric="cosine").fit(E).kneighbors(E)
    r = np.repeat(np.arange(n), k)
    A = csr_matrix((np.ones(len(r)), (r, ind[:, 1:].ravel())), shape=(n, n))
    return ((A + A.T) > 0).astype(float)


def _igraph(A):
    import igraph as ig
    from scipy.sparse import triu
    U = triu(A, k=1).tocoo()
    g = ig.Graph(n=A.shape[0], edges=list(zip(U.row.tolist(), U.col.tolist())))
    g.es["weight"] = U.data.tolist()
    return g


def leiden_cpm(A, resolution, seed):
    import leidenalg as la
    g = _igraph(A)
    return np.asarray(la.find_partition(g, la.CPMVertexPartition, weights="weight", resolution_parameter=resolution,
                                        seed=int(seed)).membership, int)


def leiden_mod(A, resolution, seed):
    import leidenalg as la
    g = _igraph(A)
    return np.asarray(la.find_partition(g, la.RBConfigurationVertexPartition, weights="weight",
                                        resolution_parameter=resolution, seed=int(seed)).membership, int)


def infomap(A, markov, seed):
    from infomap import Infomap
    from scipy.sparse import triu
    im = Infomap(silent=True, two_level=True, num_trials=1, seed=int(seed) + 1, markov_time=float(markov))
    U = triu(A, k=1).tocoo()
    for a, b, w in zip(U.row.tolist(), U.col.tolist(), U.data.tolist()):
        im.add_link(a, b, w)
    for i in range(A.shape[0]):
        im.add_node(i)
    im.run()
    out = np.full(A.shape[0], -1)
    for node, mod in im.get_modules().items():
        out[node] = mod
    return out


def consensus(runs):
    """cluster_all.consensus_partition's rule on given runs: co-association, average linkage cut at the median
    number of groups; clusters renumbered by size."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    runs = [np.asarray(r) for r in runs]
    if len(runs) == 1:
        part = runs[0]
    else:
        n = len(runs[0])
        C = np.zeros((n, n), np.float32)
        for lab in runs:
            C += lab[:, None] == lab[None, :]
        C /= len(runs)
        kk = max(int(np.median([len(np.unique(lab)) for lab in runs])), 2)
        D = 1.0 - C
        del C
        np.fill_diagonal(D, 0.0)
        part = fcluster(linkage(squareform(D, checks=False), method="average"), t=kk, criterion="maxclust") - 1
        del D
    order = np.argsort(-np.bincount(part), kind="stable")
    new = np.empty_like(order)
    new[order] = np.arange(len(order))
    return new[part].astype(np.int32)


def task_graph(d, inp, method, k, res_list, seed):
    """All resolutions of one method on one kNN graph (the graph built once)."""
    _limit()
    from parascape import cluster_all as CA
    X = np.load(os.path.join(d, "inputs.npz"))[inp].astype(np.float64)
    todo = [r for r in res_list if not os.path.exists(os.path.join(d, "parts", key(inp, method, k, r, seed) + ".npy"))]
    if not todo:
        return []
    A = knn_graph(X, k)
    fn = {"leiden": leiden_mod, "louvain": CA._louvain, "leiden_cpm": leiden_cpm, "infomap": infomap}[method]
    done = []
    for r in todo:
        t0 = time.time()
        part = consensus([fn(A, r, seed + 97 * b) for b in range(CONSENSUS)])
        np.save(os.path.join(d, "parts", key(inp, method, k, r, seed) + ".npy"), part)
        done.append((key(inp, method, k, r, seed), round(time.time() - t0, 1)))
    return done


def task_nsbm(d, inp, k, seed):
    _limit()
    names = [key(inp, "nsbm", k, lev, seed) for lev in (0, 1, 2)]
    if all(os.path.exists(os.path.join(d, "parts", n + ".npy")) for n in names):
        return []
    import graph_tool.all as gt
    gt.openmp_set_num_threads(1)
    from scipy.sparse import triu
    X = np.load(os.path.join(d, "inputs.npz"))[inp].astype(np.float64)
    A = knn_graph(X, k)
    U = triu(A, k=1).tocoo()
    levels = {0: [], 1: [], 2: []}
    t0 = time.time()
    for b in range(CONSENSUS):
        gt.seed_rng(seed + 97 * b + 1)
        np.random.seed(seed + 97 * b + 1)
        g = gt.Graph(directed=False)
        g.add_vertex(A.shape[0])
        g.add_edge_list(np.c_[U.row, U.col])
        st = gt.minimize_nested_blockmodel_dl(g)
        for lev in levels:
            levels[lev].append(np.asarray(st.project_level(lev).get_blocks().a, int))
    for lev, runs in levels.items():
        np.save(os.path.join(d, "parts", key(inp, "nsbm", k, lev, seed) + ".npy"), consensus(runs))
    return [(n, round(time.time() - t0, 1)) for n in names]


def phate_operator(X, knn):
    import phate
    p = phate.PHATE(n_components=2, knn=knn, knn_dist="cosine", decay=40, random_state=42, n_jobs=1, verbose=0)
    p.fit(X)
    from scipy.sparse import csr_matrix, issparse
    W = p.graph.diff_op
    W = W if issparse(W) else csr_matrix(np.asarray(W))
    if W.shape[0] != X.shape[0]:
        raise RuntimeError(f"PHATE diffusion operator is {W.shape}, not genes x genes")
    return ((W + W.T) / 2).tocsr()


def task_phate_graph(d, inp, knn, res_list, seeds):
    """Brieflow phate_leiden_clustering.py: Leiden (RBConfiguration) on PHATE's symmetrised diffusion operator."""
    _limit()
    todo = [(r, s) for r in res_list for s in seeds
            if not os.path.exists(os.path.join(d, "parts", key(inp, "leiden_phate", knn, r, s) + ".npy"))]
    if not todo:
        return []
    X = np.load(os.path.join(d, "inputs.npz"))[inp].astype(np.float64)
    A = phate_operator(X, knn)
    done = []
    for r, s in todo:
        t0 = time.time()
        part = consensus([leiden_mod(A, r, s + 97 * b) for b in range(CONSENSUS)])
        np.save(os.path.join(d, "parts", key(inp, "leiden_phate", knn, r, s) + ".npy"), part)
        done.append((key(inp, "leiden_phate", knn, r, s), round(time.time() - t0, 1)))
    return done


def task_hdbscan(d, inp, mcs, ms):
    name = key(inp, "hdbscan", ms, mcs, 0)
    path = os.path.join(d, "parts", name + ".npy")
    if os.path.exists(path):
        return []
    _limit()
    from sklearn.cluster import HDBSCAN
    X = np.load(os.path.join(d, "inputs.npz"))[inp].astype(np.float64)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    lab = HDBSCAN(min_cluster_size=mcs, min_samples=None if ms == 0 else ms).fit_predict(X)
    out = np.full(len(lab), -1, np.int32)
    on = lab >= 0
    if on.any():
        order = np.argsort(-np.bincount(lab[on]), kind="stable")
        new = np.empty_like(order)
        new[order] = np.arange(len(order))
        out[on] = new[lab[on]]
    np.save(path, out)
    return [(name, 0)]


def graph_tasks(seed=0, inputs=INPUTS):
    T = []
    for inp in inputs:
        for k in KNNS:
            for m, grid in (("leiden", RES_MOD), ("leiden_cpm", RES_CPM), ("louvain", RES_LOUV), ("infomap", MARKOV)):
                T.append(("graph", inp, m, k, grid, seed))
            T.append(("nsbm", inp, k, seed))
        for pk in PH_GRAPH_KNN:
            T.append(("phate_graph", inp, pk, RES_PH, (seed,)))
        for mcs in HDB_MCS:
            for ms in HDB_MS:
                T.append(("hdbscan", inp, mcs, ms))
    return T


def run_task(d, t):
    kind = t[0]
    try:
        if kind == "graph":
            return task_graph(d, *t[1:])
        if kind == "nsbm":
            return task_nsbm(d, *t[1:])
        if kind == "phate_graph":
            return task_phate_graph(d, *t[1:])
        if kind == "hdbscan":
            return task_hdbscan(d, *t[1:])
        if kind == "embed":
            return task_embed(d, *t[1:])
    except Exception as error:                     # one failing method must not stop the grid
        msg = f"{t}: {type(error).__name__}: {error}"
        with open(os.path.join(d, "failures.log"), "a") as fh:
            fh.write(msg + "\n")
        return [("FAILED " + msg, 0)]
    raise ValueError(kind)


def run_all(d, tasks, jobs, log):
    from joblib import Parallel, delayed
    # slowest first (nested SBM, PHATE graphs, Louvain), so the tail is short
    rank = {"nsbm": 0, "phate_graph": 1, "embed": 2, "graph": 3, "hdbscan": 4}
    tasks = sorted(tasks, key=lambda t: (rank[t[0]], 0 if (t[0] == "graph" and t[2] == "louvain") else 1))
    log(f"tasks: {len(tasks)}")
    for res in Parallel(n_jobs=jobs, backend="loky", return_as="generator_unordered")(
            delayed(run_task)(d, t) for t in tasks):
        for name, sec in res:
            log(f"  {name}  {sec}s")


# ============================================================================================ maps
def map_grid():
    G = []
    for k in (5, 10, 30):
        for t in ("auto", 5, 10, 20):
            for g in (1, 0):
                G.append(("PHATE", {"knn": k, "t": t, "gamma": g, "decay": 40}))
    for nn in (10, 30, 50):
        for md in (0.1, 0.5):
            G.append(("UMAP", {"n_neighbors": nn, "min_dist": md}))
            G.append(("densMAP", {"n_neighbors": nn, "min_dist": md}))
    for nn in (10, 30):
        G.append(("PaCMAP", {"n_neighbors": nn}))
        G.append(("MDE", {"n_neighbors": nn}))
    for ni in (10, 20):
        G.append(("TriMap", {"n_inliers": ni}))
    return G


def map_name(inp, method, params):
    return f"{inp}__{method}__" + "_".join(f"{k}{v}" for k, v in params.items())


def task_embed(d, inp, method, params):
    name = map_name(inp, method, params)
    path = os.path.join(d, "maps", name + ".npy")
    if os.path.exists(path):
        return []
    _limit()
    t0 = time.time()
    X = np.load(os.path.join(d, "inputs.npz"))[inp].astype(np.float64)
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
    if method == "PHATE":
        import phate
        Y = phate.PHATE(n_components=2, knn=params["knn"], decay=params["decay"], t=params["t"],
                        gamma=params["gamma"], knn_dist="cosine", random_state=0, n_jobs=1, verbose=0).fit_transform(X)
    elif method in ("UMAP", "densMAP"):
        import umap
        Y = umap.UMAP(n_neighbors=params["n_neighbors"], min_dist=params["min_dist"], metric="cosine",
                      densmap=method == "densMAP", random_state=0, n_jobs=1).fit_transform(X)
    elif method == "PaCMAP":
        import pacmap
        Y = pacmap.PaCMAP(n_components=2, n_neighbors=params["n_neighbors"], random_state=0).fit_transform(Xn)
    elif method == "TriMap":
        import trimap
        Y = trimap.TRIMAP(n_inliers=params["n_inliers"], distance="angular", verbose=False).fit_transform(Xn)
    elif method == "MDE":
        import pymde
        import torch
        torch.set_num_threads(1)
        pymde.seed(0)
        Y = pymde.preserve_neighbors(torch.tensor(Xn, dtype=torch.float32), embedding_dim=2,
                                     n_neighbors=params["n_neighbors"], device="cpu", verbose=False).embed().numpy()
    else:
        raise ValueError(method)
    np.save(path, np.asarray(Y, np.float32))
    return [(name, round(time.time() - t0, 1))]


# ============================================================================================ scoring
class Scorer:
    def __init__(self, d):
        M = pickle.load(open(os.path.join(d, "meta.pkl"), "rb"))
        self.M = M
        self.rows, self.ids = M["rows"], M["ids"]
        self.n = len(self.rows)
        self.dev_r = M["dev"][self.rows]
        self.fin_r = M["fin"][self.rows]
        self.labels = {n: (np.asarray(y, object), k) for n, (y, k) in M["labels"].items()}
        self.pairs = {}
        for name, P in M["pairs"].items():
            dv = self.dev_r[P[:, 0]] & self.dev_r[P[:, 1]]
            self.pairs[name] = (P, dv)
        # known sets: each label value with >= 5 development members (binary: the positive class if <= 1500)
        self.sets = {}
        for lab, (y, kind) in self.labels.items():
            yr = y[self.rows]
            ok = pd.notna(yr)
            vc = pd.Series(yr[ok & self.dev_r]).value_counts()
            values = [vc.index[-1]] if kind == "binary" else list(vc.index[vc >= 5])
            S = []
            for v in values:
                m = np.flatnonzero(ok & (yr == v))
                if kind == "binary" and len(m) > 1500:
                    continue
                S.append(m)
            if S:
                self.sets[lab] = S

    def null(self, p):
        c = np.bincount(p[p >= 0]).astype(float)
        return float((c * (c - 1)).sum() / (self.n * (self.n - 1)))

    @staticmethod
    def _same_pairs(p, members):
        q = p[members]
        q = q[q >= 0]
        if not len(q):
            return 0.0
        c = np.bincount(q).astype(float)
        return float((c * (c - 1) / 2).sum())

    def primary(self, p):
        """p: partition of the clustered genes (rows), -1 = unassigned."""
        import e11_optimize as E11
        import e15_global_search as E15
        out = {}
        nul = self.null(p)
        out["null_same_cluster"] = nul
        px = {"dev": [], "heldout": []}
        for name, (P, dv) in self.pairs.items():
            same = (p[P[:, 0]] == p[P[:, 1]]) & (p[P[:, 0]] >= 0)
            short = name.split(",")[0].split(" (")[0]
            for part, m in (("dev", dv), ("heldout", ~dv)):
                sh = float(same[m].mean()) if m.any() else np.nan
                out[f"pairs_{part} | {name}"] = sh - nul
                out[f"pairs_enrich_{part} | {name}"] = sh / nul if nul else np.nan
                if name in PAIR_SETS:
                    px[part].append(sh - nul)
            del short
        for part in ("dev", "heldout"):
            out[f"pairs_{part}"] = float(np.nanmean(px[part]))
        sx = {"dev": [], "heldout": []}
        for lab, S in self.sets.items():
            per = {"dev": [], "heldout": []}
            for m in S:
                md = m[self.dev_r[m]]
                s_all, s_dev = self._same_pairs(p, m), self._same_pairs(p, md)
                t_all, t_dev = len(m) * (len(m) - 1) / 2, len(md) * (len(md) - 1) / 2
                if t_dev:
                    per["dev"].append(s_dev / t_dev - nul)
                if t_all - t_dev:
                    per["heldout"].append((s_all - s_dev) / (t_all - t_dev) - nul)
            for part in per:
                v = float(np.mean(per[part])) if per[part] else np.nan
                out[f"sets_{part} | {lab}"] = v
                sx[part].append(v)
        for part in sx:
            out[f"sets_{part}"] = float(np.nanmean(sx[part]))
        full = np.full(len(self.ids), -1)
        full[self.rows] = p
        out["f1_dev"] = float(np.mean([E15.score(full, self.labels, tr, va)[0] for tr, va in self.M["folds"]]))
        per = {n: E11.recovery_f1(full, y, k, self.M["dev"], self.M["fin"])[0] for n, (y, k) in self.labels.items()}
        out["f1_heldout"] = float(np.nanmean(list(per.values())))
        on = p[p >= 0]
        sizes = np.bincount(on) if len(on) else np.array([0])
        out.update({"clusters": int((sizes > 0).sum()), "assigned_share": float(len(on) / self.n),
                    "largest_share": float(sizes.max() / self.n), "size_median": float(np.median(sizes[sizes > 0])),
                    "clusters_15_150": int(((sizes >= 15) & (sizes <= 150)).sum())})
        return out


def score_part(d, name, scorer=None):
    path = os.path.join(d, "scores", name + ".json")
    if os.path.exists(path):
        return json.load(open(path))
    _limit()
    S = scorer or _scorer(d)
    p = np.load(os.path.join(d, "parts", name + ".npy"))
    r = {"set": name, **S.primary(p)}
    json.dump(r, open(path, "w"))
    return r


_S = {}


def _scorer(d):
    if d not in _S:
        _S[d] = Scorer(d)
    return _S[d]


def combine(df, base):
    for part in ("dev", "heldout"):
        comps = [f"pairs_{part}", f"sets_{part}", f"f1_{part}"]
        df[f"combined_{part}"] = np.mean([df[c] / base[c] for c in comps], axis=0)
    return df


# ---------------------------------------------------------------------------------- map scores
def map_scores(d, name, ref_part):
    path = os.path.join(d, "map_scores", name + ".json")
    if os.path.exists(path):
        return json.load(open(path))
    _limit()
    from scipy.stats import spearmanr
    from sklearn.manifold import trustworthiness
    from sklearn.metrics import roc_auc_score, silhouette_score
    from sklearn.neighbors import NearestNeighbors
    inp = name.split("__")[0]
    X = np.load(os.path.join(d, "inputs.npz"))[inp].astype(np.float64)
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
    Y = np.load(os.path.join(d, "maps", name + ".npy")).astype(np.float64)
    out = {"map": name}
    if not np.isfinite(Y).all():
        out["error"] = "non-finite coordinates"
        json.dump(out, open(path, "w"))
        return out
    for k in (10, 30):
        out[f"trustworthiness_{k}"] = float(trustworthiness(Xn, Y, n_neighbors=k))
        out[f"continuity_{k}"] = float(trustworthiness(Y, Xn, n_neighbors=k))
    _, iX = NearestNeighbors(n_neighbors=11).fit(Xn).kneighbors(Xn)
    _, iY = NearestNeighbors(n_neighbors=16).fit(Y).kneighbors(Y)
    out["knn10_preserved"] = float(np.mean([len(set(a[1:]) & set(b[1:11])) / 10 for a, b in zip(iX, iY)]))
    p = ref_part
    sizes = np.bincount(p[p >= 0])
    big = np.flatnonzero(sizes >= 5)
    cX = np.array([Xn[p == c].mean(0) for c in big])
    cY = np.array([Y[p == c].mean(0) for c in big])
    from scipy.spatial.distance import pdist
    out["intercluster_dist_spearman"] = float(spearmanr(pdist(cX, "cosine"), pdist(cY)).correlation)
    isl = np.isin(p, np.flatnonzero((sizes >= 15)))
    out["island_silhouette"] = float(silhouette_score(Y[isl], p[isl], random_state=0, sample_size=min(5000, isl.sum())))
    stray = (p[iY[:, 1:]] == p[:, None]).mean(1) < 0.5
    out["stray_share"] = float(stray[isl].mean())
    # the map's own primary: known-pair distance against random pairs
    S = _scorer(d)
    rng = np.random.default_rng(0)
    aucs = {"dev": [], "heldout": []}
    for pname, (P, dv) in S.pairs.items():
        if pname not in PAIR_SETS:
            continue
        R = rng.integers(0, len(Y), size=(len(P) * 5, 2))
        R = R[R[:, 0] != R[:, 1]]
        dr = np.linalg.norm(Y[R[:, 0]] - Y[R[:, 1]], axis=1)
        dp = np.linalg.norm(Y[P[:, 0]] - Y[P[:, 1]], axis=1)
        for part, m in (("dev", dv), ("heldout", ~dv)):
            if m.sum() < 10:
                continue
            a = roc_auc_score(np.r_[np.ones(m.sum()), np.zeros(len(dr))], -np.r_[dp[m], dr])
            out[f"pair_auc_{part} | {pname}"] = float(a)
            aucs[part].append(a)
    for part in aucs:
        out[f"pair_auc_{part}"] = float(np.mean(aucs[part]))
    json.dump(out, open(path, "w"))
    return out


def map_hdbscan(d, name):
    """HDBSCAN on a 2-D map -> partitions in parts/ under the map's name."""
    from sklearn.cluster import HDBSCAN
    Y = np.load(os.path.join(d, "maps", name + ".npy")).astype(np.float64)
    made = []
    for mcs in HDB_MAP_MCS:
        nm = f"MAP-{name.replace('__', '--')}__hdbscan_map__k0__r{mcs}__s0"
        path = os.path.join(d, "parts", nm + ".npy")
        if not os.path.exists(path):
            lab = HDBSCAN(min_cluster_size=mcs).fit_predict(Y)
            out = np.full(len(lab), -1, np.int32)
            on = lab >= 0
            if on.any():
                order = np.argsort(-np.bincount(lab[on]), kind="stable")
                new = np.empty_like(order)
                new[order] = np.arange(len(order))
                out[on] = new[lab[on]]
            np.save(path, out)
        made.append(nm)
    return made


# ============================================================================================ main stages
def stage_parts(d, jobs, log):
    os.makedirs(os.path.join(d, "parts"), exist_ok=True)
    run_all(d, graph_tasks(0), jobs, log)
    # Brieflow TVN (c): with every gene as reference it is a rotation of (a); check the kNN graphs agree
    Z = np.load(os.path.join(d, "inputs.npz"))
    from sklearn.neighbors import NearestNeighbors
    ia = NearestNeighbors(n_neighbors=11, metric="cosine").fit(Z["a_whitened424"]).kneighbors()[1]
    ic = NearestNeighbors(n_neighbors=11, metric="cosine").fit(Z["c_tvn"]).kneighbors()[1]
    same = float(np.mean([len(set(x) & set(y)) / 10 for x, y in zip(ia[:, :10], ic[:, :10])]))
    json.dump({"tvn_vs_whitened_knn10_overlap": same}, open(os.path.join(d, "tvn_check.json"), "w"))
    log(f"TVN vs whitened: kNN-10 overlap {same:.4f}")


def stage_embed(d, jobs, log):
    os.makedirs(os.path.join(d, "maps"), exist_ok=True)
    run_all(d, [("embed", inp, m, p) for inp in INPUTS for m, p in map_grid()], jobs, log)


def stage_score(d, jobs, log):
    from joblib import Parallel, delayed
    os.makedirs(os.path.join(d, "scores"), exist_ok=True)
    os.makedirs(os.path.join(d, "map_scores"), exist_ok=True)

    def score_many(names):
        names = sorted(set(names))
        return list(Parallel(n_jobs=jobs, backend="loky")(delayed(score_part)(d, nm) for nm in names))

    parts = [f[:-4] for f in os.listdir(os.path.join(d, "parts")) if f.endswith(".npy") and "__s0" in f
             and not f.startswith("MAP-")]
    log(f"scoring {len(parts)} partitions (seed 0)")
    G = pd.DataFrame(score_many(parts))
    base = G.set_index("set").loc[BASELINE]
    G = combine(G, base)
    # leaders on development genes, plus the baseline and Brieflow's exact recipe, get two more seeds
    # Guard (E24 first pass): the excess co-clustering of pairs and sets keeps rising as clusters merge, so the
    # unconstrained top sets are a few giant clusters that halve held-out F1. A set is eligible to be chosen only
    # if its largest cluster holds <= MAX_LARGEST of the genes and its development F1 is >= F1_KEEP x the default.
    G["eligible"] = (G["largest_share"] <= MAX_LARGEST) & (G["f1_dev"] >= F1_KEEP * base["f1_dev"])
    lead = (list(G.sort_values("combined_dev", ascending=False)["set"].head(LEADERS))
            + list(G[G["eligible"]].sort_values("combined_dev", ascending=False)["set"].head(LEADERS))
            + [BASELINE, BRIEFLOW])
    extra = []
    for nm in dict.fromkeys(lead):
        inp, method, k, r, _s = parse(nm)
        for s in SEEDS_EXTRA:
            if method in ("leiden", "louvain", "leiden_cpm", "infomap"):
                extra.append(("graph", inp, method, k, (r,), s))
            elif method == "nsbm":
                extra.append(("nsbm", inp, k, s))
            elif method == "leiden_phate":
                extra.append(("phate_graph", inp, k, (r,), (s,)))
    run_all(d, list(dict.fromkeys(extra)), jobs, log)
    seeded = []
    for nm in dict.fromkeys(lead):
        inp, method, k, r, _s = parse(nm)
        for s in SEEDS_EXTRA:
            x = key(inp, method, k, r, s)
            if os.path.exists(os.path.join(d, "parts", x + ".npy")):
                seeded.append(x)
    Sx = combine(pd.DataFrame(score_many(seeded)), base) if seeded else pd.DataFrame(columns=G.columns)
    allseed = pd.concat([G, Sx], ignore_index=True)
    allseed["base_set"] = allseed["set"].str.replace(r"__s\d+$", "", regex=True)
    sd = allseed.groupby("base_set").agg(combined_heldout_mean=("combined_heldout", "mean"),
                                         combined_heldout_sd=("combined_heldout", "std"),
                                         f1_heldout_mean=("f1_heldout", "mean"), f1_heldout_sd=("f1_heldout", "std"),
                                         pairs_heldout_mean=("pairs_heldout", "mean"),
                                         sets_heldout_mean=("sets_heldout", "mean"), seeds=("set", "size"))
    G["base_set"] = G["set"].str.replace(r"__s\d+$", "", regex=True)
    G = G.merge(sd, left_on="base_set", right_index=True, how="left")
    top = G.sort_values("combined_dev", ascending=False).iloc[0]
    log(f"unconstrained top (development): {top['set']}  combined dev {top['combined_dev']:.3f}  held-out "
        f"{top['combined_heldout_mean']:.3f}; largest cluster {top['largest_share']:.2f}")
    win = G[G["eligible"]].sort_values("combined_dev", ascending=False).iloc[0]
    log(f"winner (development): {win['set']}  combined dev {win['combined_dev']:.3f}  held-out "
        f"{win['combined_heldout_mean']:.3f} +- {win['combined_heldout_sd']:.3f}")
    wpart = np.load(os.path.join(d, "parts", win["set"] + ".npy"))
    # maps: secondary scores against the winning partition, the map's pair AUROC, HDBSCAN on every map
    maps = sorted(f[:-4] for f in os.listdir(os.path.join(d, "maps")) if f.endswith(".npy"))
    log(f"scoring {len(maps)} maps")
    Mp = pd.DataFrame(list(Parallel(n_jobs=max(1, jobs // 2), backend="loky")(
        delayed(map_scores)(d, m, wpart) for m in maps)))
    mparts = [x for m in maps for x in map_hdbscan(d, m)]
    Hm = combine(pd.DataFrame(score_many(mparts)), base)
    # tables
    sec = ["trustworthiness_10", "trustworthiness_30", "continuity_10", "continuity_30", "knn10_preserved",
           "intercluster_dist_spearman", "island_silhouette"]
    bmap = "a_whitened424__PHATE__knn10_tauto_gamma1_decay40"
    Mi = Mp.set_index("map")
    if "error" in Mi:
        Mi = Mi[Mi["error"].isna()]
    # some secondary measures are near zero or negative for the current PHATE map, so maps are compared by
    # percentile rank across the grid (1 = best), not by ratios to the current map
    Mi["secondary_score"] = np.mean([Mi[c].rank(pct=True) for c in sec] + [(-Mi["stray_share"]).rank(pct=True)],
                                    axis=0)
    Mi["map_primary_dev"] = Mi["pair_auc_dev"].rank(pct=True)
    Mi["map_primary_heldout"] = Mi["pair_auc_heldout"].rank(pct=True)
    Mi["map_score_dev"] = (Mi["secondary_score"] + Mi["map_primary_dev"]) / 2
    Mi["is_current_default"] = Mi.index == bmap
    Hm["map"] = Hm["set"].str.split("__").str[0].str[4:].str.replace("--", "__")
    best_h = Hm.sort_values("combined_dev").groupby("map").tail(1).set_index("map")
    Mi = Mi.join(best_h[["set", "combined_dev", "combined_heldout", "f1_heldout", "pairs_heldout", "sets_heldout"]]
                 .add_prefix("hdbscan_on_map_"))
    Mi = Mi.reset_index()
    Mi["method"] = Mi["map"].str.split("__").str[1]
    Mi["input"] = Mi["map"].str.split("__").str[0]
    # outputs
    G["kind"] = "clustering"
    for i, col in enumerate(("input", "method", "knn_or_min_samples", "resolution_or_param", "seed")):
        G[col] = [parse(s)[i] for s in G["set"]]
    G["chosen"] = G["set"] == win["set"]
    G["unconstrained_top"] = G["set"] == top["set"]
    G["is_current_default"] = G["set"] == BASELINE
    G["is_brieflow_recipe"] = G["set"] == BRIEFLOW
    Mi["kind"] = "map"
    Mi["chosen"] = False
    best_map_per_method = Mi.sort_values("map_score_dev").groupby("method").tail(1)
    overall_map = Mi.sort_values("map_score_dev").iloc[-1]["map"]
    Mi.loc[Mi["map"] == overall_map, "chosen"] = True
    Mi["best_of_method"] = Mi["map"].isin(best_map_per_method["map"])
    Hm["kind"] = "clustering on map (HDBSCAN)"
    grid = pd.concat([G.drop(columns=["base_set"]), Hm.drop(columns=["map"]), Mi], ignore_index=True, sort=False)
    lead_cols = ["kind", "set", "map", "input", "method", "knn_or_min_samples", "resolution_or_param", "seed", "chosen",
                 "is_current_default", "is_brieflow_recipe", "combined_dev", "combined_heldout", "combined_heldout_mean",
                 "combined_heldout_sd", "pairs_dev", "sets_dev", "f1_dev", "pairs_heldout", "sets_heldout",
                 "f1_heldout", "f1_heldout_mean", "f1_heldout_sd", "seeds", "clusters", "assigned_share",
                 "largest_share", "size_median", "clusters_15_150", "secondary_score", "map_primary_dev",
                 "map_primary_heldout", "map_score_dev", "pair_auc_dev", "pair_auc_heldout"] + sec + ["stray_share"]
    lead_cols = [c for c in lead_cols if c in grid]
    grid = grid[lead_cols + [c for c in grid.columns if c not in lead_cols]]
    grid.round(5).to_csv(os.path.join(d, "hyperparameter_grid.csv"), index=False)
    ids = S_ids(d)
    for _i, r in best_map_per_method.iterrows():
        Y = np.load(os.path.join(d, "maps", r["map"] + ".npy"))
        pd.DataFrame({"gene_id": ids, "x": Y[:, 0], "y": Y[:, 1], "cluster": wpart, "map": r["map"],
                      "cluster_set": win["set"]}).to_csv(os.path.join(d, f"{r['method'].lower()}_best.csv"), index=False)
    res = {"winner": win["set"], "baseline": BASELINE, "brieflow_recipe": BRIEFLOW,
           "guard": {"max_largest_share": MAX_LARGEST, "f1_dev_keep": F1_KEEP},
           "unconstrained_top_row": G[G["set"] == top["set"]].iloc[0].to_dict(),
           "winner_row": G[G["set"] == win["set"]].iloc[0].to_dict(),
           "baseline_row": G[G["set"] == BASELINE].iloc[0].to_dict(),
           "brieflow_row": G[G["set"] == BRIEFLOW].iloc[0].to_dict() if (G["set"] == BRIEFLOW).any() else None,
           "best_map": overall_map, "best_map_per_method": best_map_per_method["map"].tolist(),
           "top10_dev": G.sort_values("combined_dev", ascending=False).head(10)[
               ["set", "combined_dev", "combined_heldout_mean", "combined_heldout_sd", "pairs_heldout",
                "sets_heldout", "f1_heldout_mean"]].round(4).to_dict("records"),
           "tvn_check": json.load(open(os.path.join(d, "tvn_check.json"))) if os.path.exists(
               os.path.join(d, "tvn_check.json")) else None}
    json.dump(res, open(os.path.join(d, "results.json"), "w"), indent=1, default=str)
    log("score stage done")


def S_ids(d):
    M = pickle.load(open(os.path.join(d, "meta.pkl"), "rb"))
    return M["ids"][M["rows"]]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("stage", choices=("parts", "embed", "score"))
    a = ap.parse_args(argv)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)  # noqa: E731
    {"parts": stage_parts, "embed": stage_embed, "score": stage_score}[a.stage](a.dir, a.jobs, log)
    open(os.path.join(a.dir, f"{a.stage}.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
