"""Search clustering and map settings by how well KNOWN interacting genes end up together (Infer benchmark E24).

Einar 2026-12-01: "try everything and see what gets the best score"; the positive control is how well known
interacting proteins and known gene sets cluster together. This module is that search, used by the app
(Infer, "Cluster all information" -> "Search clustering settings"), by `scripts/infer_bench/e24_*.py` and by the
paper figures (figure 2 and the hyperparameter supplement): one implementation (Einar 2026-12-01: "the data shown
in all figures is naturally generated as the output of a parascape module").

Inputs (`profile_inputs`): the weighted blocks of `cluster_all`, before its PCA, give
  e_features     every weighted column, no PCA (= `cluster_all.embed` since 2026-12-31, checked);
  a_whitened424  PCA keeping 99 % of the variance, whitened (the first published build);
  b_pca99        the same components, not whitened (Brieflow align.py);
  c_tvn          Brieflow typical-variation normalisation with every gene as the reference (a rotation of a);
  d_top50        the first 50 components, not whitened; d_top50w the same, whitened.

Clustering grid (every partition a 5-seed consensus, `cluster_all.consensus_of_runs`): cosine kNN graph
(`cluster_all.knn_graph`), k in KNNS: Leiden modularity x RES_MOD, Leiden CPM x RES_CPM, Louvain x RES_LOUV
(`cluster_all` community functions), Infomap x MARKOV, nested SBM (graph-tool, levels 0-2); Leiden on PHATE's
diffusion operator (Brieflow) x RES_PH; HDBSCAN on the L2-normalised profile and on every 2-D map. Infomap, graph-tool,
PHATE and the map libraries are optional: a method whose library is missing is recorded in failures.log.

Maps (`map_grid`): PHATE, UMAP, densMAP, PaCMAP, TriMap, MDE.

Primary score (`Scorer.primary`; chosen on development genes, reported on held-out genes):
  pairs  - share of known pairs in one cluster minus the share for random gene pairs, mean over `PAIR_SETS`;
  sets   - the same excess for pairs inside known label sets (values with >= 5 development members);
  f1     - recovery F1 (`infer_benchmark.recovery_f1`): development = mean over 3 inner family folds;
  combined = mean of the three, each divided by the baseline set's. Chosen = best combined (development) among
  sets whose largest cluster is <= MAX_LARGEST of genes and whose development F1 is >= F1_KEEP x the baseline's.
Secondary (maps, `map_scores`): trustworthiness / continuity, kNN-10 preservation, between-cluster distance
Spearman, island silhouette, stray share, and known-pair AUROC of map distance against random pairs.

Figure helpers: `cluster_pair_enrichment`, `core_members`, `cluster_names`, `compact_clusters`.

Directory layout of a search (`run_grid_search`): inputs.npz, meta.pkl, parts/*.npy, maps/*.npy, scores/*.json,
map_scores/*.json, hyperparameter_grid.csv, <method>_best.csv, results.json, failures.log, <stage>.DONE.
"""
from __future__ import annotations

import json
import os
import pickle
import time

import numpy as np
import pandas as pd

from . import cluster_all as CA
from .infer_benchmark import PAIR_SETS

INPUTS = ("e_features", "a_whitened424", "b_pca99", "d_top50", "d_top50w")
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
BASELINE = "a_whitened424__leiden__k10__r4__s0"
BRIEFLOW = "a_whitened424__leiden_phate__k10__r12__s0"      # aconcagua config: cosine PHATE, Leiden 12
LEADERS = 6
SEEDS_EXTRA = (1, 2)
MAX_LARGEST = 0.10
F1_KEEP = 0.97
#: every clustering family of the grid; the app runs the ones its environment has
METHODS = ("leiden", "leiden_cpm", "louvain", "infomap", "nsbm", "leiden_phate", "hdbscan")
#: the families that need nothing beyond the app environment
APP_METHODS = ("leiden", "leiden_cpm", "louvain", "hdbscan")
SECONDARY = ["trustworthiness_10", "trustworthiness_30", "continuity_10", "continuity_30", "knn10_preserved",
             "intercluster_dist_spearman", "island_silhouette"]
CURRENT_MAP = "a_whitened424__PHATE__knn10_tauto_gamma1_decay40"


def key(inp, method, k, r, s) -> str:
    """Name of one partition: input__method__k__resolution__seed."""
    return f"{inp}__{method}__k{k}__r{r:g}__s{s}"


def parse(name):
    """(input, method, k, resolution, seed) from a partition name."""
    inp, method, k, r, s = name.split("__")
    return inp, method, int(k[1:]), float(r[1:]), int(s[1:])


def _limit():
    import threadpoolctl
    threadpoolctl.threadpool_limits(1)


def _load_input(d, inp):
    return np.load(os.path.join(d, "inputs.npz"))[inp].astype(np.float64)


# ============================================================================================ inputs
def profile_inputs(X: np.ndarray, E: np.ndarray | None = None) -> tuple:
    """The search inputs from the weighted blocks side by side (genes x columns, NaN filled).

    Returns ({input name: genes x components float32}, explained variance ratio of the 99 % PCA).

    `e_features` is the weighted columns themselves, no PCA: since 2026-12-31 that is what
    `cluster_all.embed` builds by default (`cluster_all.COMPONENTS` None). `E`, when given, is the
    profile `cluster_all` actually built, and it must be one of the inputs here, whichever profile the
    current defaults produce; the check catches a search that scores a profile the app does not use."""
    from sklearn.decomposition import PCA
    pca = PCA(n_components=0.99, random_state=0).fit(X)
    S = pca.transform(X)
    W = PCA(n_components=0.99, whiten=True, random_state=0).fit_transform(X)
    Z = (S - S.mean(0)) / S.std(0)                          # Brieflow TVN, every gene the reference
    Z = PCA(random_state=0).fit(Z).transform(Z)
    tvn = (Z - Z.mean(0)) / Z.std(0)
    inputs = {"a_whitened424": W.astype(np.float32), "b_pca99": S.astype(np.float32),
              "c_tvn": tvn.astype(np.float32), "d_top50": S[:, :50].astype(np.float32),
              "d_top50w": W[:, :50].astype(np.float32), "e_features": X.astype(np.float32)}
    if E is not None:
        E = np.asarray(E)
        same = [n for n, A in inputs.items()
                if A.shape == E.shape and np.allclose(np.abs(A), np.abs(E), atol=1e-6)]
        if not same:
            raise AssertionError("cluster_all.embed built a profile none of the search inputs match "
                                 f"(embedding {E.shape}, inputs {{{', '.join(f'{n} {A.shape}' for n, A in inputs.items())}}})")
        inputs[same[0]] = E.astype(np.float32)
    return inputs, pca.explained_variance_ratio_


def weighted_blocks(blocks: dict, weights: dict) -> tuple:
    """The blocks weighted and side by side exactly as `cluster_all.embed` takes them, before its PCA.

    Returns (X of the covered genes, NaN filled, float64; rows)."""
    X, rows = CA.weighted(blocks, weights)              # one implementation of the weighting and coverage
    return np.nan_to_num(X[rows]).astype(np.float64), rows


def prepare_benchmark(out: str, log=print, reference_prep: str | None = None) -> dict:
    """Stage 1 of the paper search: the chosen strategy's profile (`BenchmarkContext`), the inputs, the labels,
    the split and the known pairs, written to out/inputs.npz and out/meta.pkl. Returns the meta dict."""
    from . import infer_benchmark as IB
    os.makedirs(out, exist_ok=True)
    ctx = IB.BenchmarkContext(log)
    _u, _x, w, blocks, E, rows = CA._prepare(ctx.nodes, "all", ctx.weights(), {**ctx.extra, **ctx.ev}, ctx.drop, (),
                                             ctx.cfg["min_cover"], log)
    X, rows_x = weighted_blocks(blocks, w)
    if not np.array_equal(rows, rows_x):
        raise AssertionError("weighted blocks cover other genes than cluster_all.embed")
    log(f"weighted blocks: {X.shape}")
    inputs, evr = profile_inputs(X, E)
    same = None
    if reference_prep and os.path.exists(reference_prep):
        old = pickle.load(open(reference_prep, "rb"))
        same = bool(old["E"].shape == E.shape and np.allclose(np.abs(old["E"]), np.abs(E), atol=1e-5)
                    and np.array_equal(old["rows"], rows))
    log(f"components kept at 99 %: {inputs['b_pca99'].shape[1]}; identical to the reference profile: {same}")
    np.savez(os.path.join(out, "inputs.npz"), **inputs, explained_variance_ratio=evr)
    ids = ctx.ids
    pairs = IB.pair_sets({g: i for i, g in enumerate(ids[rows])})
    for k, P in pairs.items():
        log(f"pairs {k}: {len(P)}")
    hyp = ctx.nodes["product"].astype(str).str.contains("hypothetical", case=False).to_numpy()
    M = {"ids": ids, "rows": rows, "labels": ctx.labels, "dev": ctx.dev, "fin": ctx.fin, "folds": ctx.folds,
         "hyp": hyp, "weights": w, "pairs": pairs, "same_as_e23": same,
         "evr_cumsum_at_k": {k: float(evr[:k].sum()) for k in (50, 100, 200, inputs["b_pca99"].shape[1])}}
    pickle.dump(M, open(os.path.join(out, "meta.pkl"), "wb"), protocol=4)
    return M


def prepare_from_result(out: str, result, nodes: pd.DataFrame, labels: dict | None = None, log=print) -> dict:
    """Search inputs from a `cluster_all.Result` (the app): its whitened profile is input a_whitened424, the
    labels `cluster_all.known_labels` (or given), held-out genes and folds from `infer_benchmark`, known pairs
    from `infer_benchmark.pair_sets` (the ones whose files exist)."""
    from . import infer_benchmark as IB
    os.makedirs(out, exist_ok=True)
    rows = np.asarray(result.rows)
    E = np.asarray(result.embedding, np.float64)
    np.savez(os.path.join(out, "inputs.npz"), a_whitened424=E.astype(np.float32))
    ids = nodes["gene_id"].astype(str).to_numpy()
    lab = CA.known_labels(nodes) if labels is None else labels
    kinds = {n: ("binary" if len(pd.Series(y).dropna().unique()) <= 2 else "categorical") for n, y in lab.items()}
    labs = {n: (np.asarray(y, object), kinds[n]) for n, y in lab.items()}
    fam = IB.families(nodes)
    fin = IB.final_split(fam)
    dev = ~fin
    inner = IB.family_folds(fam, 3, 7)
    folds = [(dev & (inner != f), dev & (inner == f)) for f in range(3)]
    try:
        pairs = IB.pair_sets({g: i for i, g in enumerate(ids[rows])})
    except (OSError, FileNotFoundError) as error:         # the STRING / CORUM builds are optional
        log(f"known pairs: only the crosslinks ({error})")
        xl = pd.read_parquet(os.path.join(os.path.dirname(__file__), "data", "crosslink_models.parquet"))
        pos = {g: i for i, g in enumerate(ids[rows])}
        a, b = xl["gene_a"].astype(str).map(pos), xl["gene_b"].astype(str).map(pos)
        ok = a.notna() & b.notna() & (a != b)
        P = np.c_[a[ok].astype(int), b[ok].astype(int)]
        pairs = {PAIR_SETS[0]: np.unique(np.sort(P, axis=1), axis=0) if len(P) else np.zeros((0, 2), int)}
    hyp = nodes["product"].astype(str).str.contains("hypothetical", case=False).to_numpy() \
        if "product" in nodes else np.zeros(len(ids), bool)
    M = {"ids": ids, "rows": rows, "labels": labs, "dev": dev, "fin": fin, "folds": folds, "hyp": hyp,
         "weights": dict(result.weights), "pairs": pairs, "same_as_e23": None}
    pickle.dump(M, open(os.path.join(out, "meta.pkl"), "wb"), protocol=4)
    return M


# ============================================================================================ partitions
def infomap(A, markov, seed):
    """Two-level Infomap on the graph (optional library `infomap`)."""
    try:
        from infomap import Infomap
    except ImportError as error:  # optional: the parascape-embed environment has it
        raise ImportError("this method needs the optional package infomap") from error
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


#: community detection on a graph, by grid name (one implementation: the cluster_all functions)
GRAPH_METHODS = {"leiden": CA._leiden, "louvain": CA._louvain, "leiden_cpm": CA._leiden_cpm, "infomap": infomap}


def task_graph(d, inp, method, k, res_list, seed):
    """All resolutions of one method on one kNN graph (the graph built once)."""
    _limit()
    todo = [r for r in res_list if not os.path.exists(os.path.join(d, "parts", key(inp, method, k, r, seed) + ".npy"))]
    if not todo:
        return []
    A = CA.knn_graph(_load_input(d, inp), k)
    fn = GRAPH_METHODS[method]
    done = []
    for r in todo:
        t0 = time.time()
        part = CA.consensus_of_runs([fn(A, r, seed + 97 * b) for b in range(CONSENSUS)])
        np.save(os.path.join(d, "parts", key(inp, method, k, r, seed) + ".npy"), part)
        done.append((key(inp, method, k, r, seed), round(time.time() - t0, 1)))
    return done


def task_nsbm(d, inp, k, seed):
    """Nested stochastic block model (graph-tool), levels 0-2, each a consensus over CONSENSUS fits."""
    _limit()
    names = [key(inp, "nsbm", k, lev, seed) for lev in (0, 1, 2)]
    if all(os.path.exists(os.path.join(d, "parts", n + ".npy")) for n in names):
        return []
    try:
        import graph_tool.all as gt
    except ImportError as error:  # optional: the parascape-embed environment has it
        raise ImportError("this method needs the optional package graph-tool") from error
    gt.openmp_set_num_threads(1)
    from scipy.sparse import triu
    A = CA.knn_graph(_load_input(d, inp), k)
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
        np.save(os.path.join(d, "parts", key(inp, "nsbm", k, lev, seed) + ".npy"), CA.consensus_of_runs(runs))
    return [(n, round(time.time() - t0, 1)) for n in names]


def phate_operator(X, knn):
    """PHATE's symmetrised diffusion operator (cosine, decay 40) as a genes x genes graph."""
    try:
        import phate
    except ImportError as error:  # optional: the parascape-embed environment has it
        raise ImportError("this method needs the optional package phate") from error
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
    A = phate_operator(_load_input(d, inp), knn)
    done = []
    for r, s in todo:
        t0 = time.time()
        part = CA.consensus_of_runs([CA._leiden(A, r, s + 97 * b) for b in range(CONSENSUS)])
        np.save(os.path.join(d, "parts", key(inp, "leiden_phate", knn, r, s) + ".npy"), part)
        done.append((key(inp, "leiden_phate", knn, r, s), round(time.time() - t0, 1)))
    return done


def hdbscan_partition(X, mcs, ms=0) -> np.ndarray:
    """HDBSCAN labels renumbered by size (-1 = noise)."""
    from sklearn.cluster import HDBSCAN
    lab = HDBSCAN(min_cluster_size=mcs, min_samples=None if ms == 0 else ms).fit_predict(X)
    out = np.full(len(lab), -1, np.int32)
    on = lab >= 0
    if on.any():
        new = CA.size_order(lab[on])
        out[on] = new[lab[on]]
    return out


def task_hdbscan(d, inp, mcs, ms):
    """HDBSCAN on the L2-normalised profile (one setting), saved as a partition."""
    name = key(inp, "hdbscan", ms, mcs, 0)
    path = os.path.join(d, "parts", name + ".npy")
    if os.path.exists(path):
        return []
    _limit()
    X = _load_input(d, inp)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    np.save(path, hdbscan_partition(X, mcs, ms))
    return [(name, 0)]


def graph_tasks(seed=0, inputs=INPUTS, methods=METHODS):
    """The clustering grid as task tuples."""
    T = []
    for inp in inputs:
        for k in KNNS:
            for m, grid in (("leiden", RES_MOD), ("leiden_cpm", RES_CPM), ("louvain", RES_LOUV), ("infomap", MARKOV)):
                if m in methods:
                    T.append(("graph", inp, m, k, grid, seed))
            if "nsbm" in methods:
                T.append(("nsbm", inp, k, seed))
        if "leiden_phate" in methods:
            for pk in PH_GRAPH_KNN:
                T.append(("phate_graph", inp, pk, RES_PH, (seed,)))
        if "hdbscan" in methods:
            for mcs in HDB_MCS:
                for ms in HDB_MS:
                    T.append(("hdbscan", inp, mcs, ms))
    return T


def run_task(d, t):
    """Run one grid task; a failing method is logged to failures.log and does not stop the grid."""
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


def run_all(d, tasks, jobs, log=print):
    """Run tasks (slowest first) on `jobs` workers; every task resumes from its files."""
    rank = {"nsbm": 0, "phate_graph": 1, "embed": 2, "graph": 3, "hdbscan": 4}
    tasks = sorted(tasks, key=lambda t: (rank[t[0]], 0 if (t[0] == "graph" and t[2] == "louvain") else 1))
    log(f"tasks: {len(tasks)}")
    if jobs <= 1:
        results = (run_task(d, t) for t in tasks)
    else:
        try:
            from joblib import Parallel, delayed
        except ImportError as error:  # optional: the parascape-embed environment has it
            raise ImportError("this method needs the optional package joblib (installed with scikit-learn)") from error
        results = Parallel(n_jobs=jobs, backend="loky", return_as="generator_unordered")(
            delayed(run_task)(d, t) for t in tasks)
    for res in results:
        for name, sec in res:
            log(f"  {name}  {sec}s")


# ============================================================================================ maps
def map_grid():
    """The map settings searched: [(method, parameters)]."""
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


def map_name(inp, method, params) -> str:
    """Name of one map: input__method__parameters."""
    return f"{inp}__{method}__" + "_".join(f"{k}{v}" for k, v in params.items())


def embed_map(X: np.ndarray, method: str, params: dict) -> np.ndarray:
    """A 2-D map of the profile X by one method of the grid (libraries imported when asked for)."""
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
    if method == "PHATE":
        try:
            import phate
        except ImportError as error:  # optional: the parascape-embed environment has it
            raise ImportError("this method needs the optional package phate") from error
        return phate.PHATE(n_components=2, knn=params["knn"], decay=params["decay"], t=params["t"],
                           gamma=params["gamma"], knn_dist="cosine", random_state=0, n_jobs=1,
                           verbose=0).fit_transform(X)
    if method in ("UMAP", "densMAP"):
        import umap
        return umap.UMAP(n_neighbors=params["n_neighbors"], min_dist=params["min_dist"], metric="cosine",
                         densmap=method == "densMAP", random_state=0, n_jobs=1).fit_transform(X)
    if method == "PaCMAP":
        try:
            import pacmap
        except ImportError as error:  # optional: the parascape-embed environment has it
            raise ImportError("this method needs the optional package pacmap") from error
        return pacmap.PaCMAP(n_components=2, n_neighbors=params["n_neighbors"], random_state=0).fit_transform(Xn)
    if method == "TriMap":
        try:
            import trimap
        except ImportError as error:  # optional: the parascape-embed environment has it
            raise ImportError("this method needs the optional package trimap") from error
        return trimap.TRIMAP(n_inliers=params["n_inliers"], distance="angular", verbose=False).fit_transform(Xn)
    if method == "MDE":
        try:
            import pymde
        except ImportError as error:  # optional: the parascape-embed environment has it
            raise ImportError("this method needs the optional package pymde") from error
        import torch
        torch.set_num_threads(1)
        pymde.seed(0)
        return pymde.preserve_neighbors(torch.tensor(Xn, dtype=torch.float32), embedding_dim=2,
                                        n_neighbors=params["n_neighbors"], device="cpu",
                                        verbose=False).embed().numpy()
    raise ValueError(method)


def task_embed(d, inp, method, params):
    """Compute one 2-D map (optional embedding packages) and save it."""
    name = map_name(inp, method, params)
    path = os.path.join(d, "maps", name + ".npy")
    if os.path.exists(path):
        return []
    _limit()
    t0 = time.time()
    Y = embed_map(_load_input(d, inp), method, params)
    np.save(path, np.asarray(Y, np.float32))
    return [(name, round(time.time() - t0, 1))]


# ============================================================================================ scoring
class Scorer:
    """The primary score of a partition of the clustered genes, from a search directory's meta.pkl."""

    def __init__(self, d=None, meta: dict | None = None):
        M = meta if meta is not None else pickle.load(open(os.path.join(d, "meta.pkl"), "rb"))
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
            if not len(vc):
                continue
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
        """Share of random gene pairs that fall in one cluster of partition p."""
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
        from .infer_benchmark import recovery_f1, score_partition
        out = {}
        nul = self.null(p)
        out["null_same_cluster"] = nul
        px = {"dev": [], "heldout": []}
        for name, (P, dv) in self.pairs.items():
            same = (p[P[:, 0]] == p[P[:, 1]]) & (p[P[:, 0]] >= 0)
            for part, m in (("dev", dv), ("heldout", ~dv)):
                sh = float(same[m].mean()) if m.any() else np.nan
                out[f"pairs_{part} | {name}"] = sh - nul
                out[f"pairs_enrich_{part} | {name}"] = sh / nul if nul else np.nan
                if name in PAIR_SETS:
                    px[part].append(sh - nul)
        for part in ("dev", "heldout"):
            out[f"pairs_{part}"] = float(np.nanmean(px[part])) if px[part] else np.nan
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
            out[f"sets_{part}"] = float(np.nanmean(sx[part])) if sx[part] else np.nan
        full = np.full(len(self.ids), -1)
        full[self.rows] = p
        out["f1_dev"] = float(np.mean([score_partition(full, self.labels, tr, va)[0] for tr, va in self.M["folds"]]))
        per = {n: recovery_f1(full, y, k, self.M["dev"], self.M["fin"])[0] for n, (y, k) in self.labels.items()}
        out["f1_heldout"] = float(np.nanmean(list(per.values())))
        on = p[p >= 0]
        sizes = np.bincount(on) if len(on) else np.array([0])
        out.update({"clusters": int((sizes > 0).sum()), "assigned_share": float(len(on) / self.n),
                    "largest_share": float(sizes.max() / self.n), "size_median": float(np.median(sizes[sizes > 0]))
                    if (sizes > 0).any() else np.nan,
                    "clusters_15_150": int(((sizes >= 15) & (sizes <= 150)).sum())})
        return out


_S = {}


def _scorer(d):
    if d not in _S:
        _S[d] = Scorer(d)
    return _S[d]


def score_part(d, name, scorer=None):
    """The primary score of one partition file, cached in scores/<name>.json."""
    path = os.path.join(d, "scores", name + ".json")
    if os.path.exists(path):
        return json.load(open(path))
    _limit()
    S = scorer or _scorer(d)
    p = np.load(os.path.join(d, "parts", name + ".npy"))
    r = {"set": name, **S.primary(p)}
    json.dump(r, open(path, "w"))
    return r


def combine(df, base):
    """combined_<dev|heldout> = mean of pairs, sets and F1, each divided by the baseline's."""
    for part in ("dev", "heldout"):
        comps = [f"pairs_{part}", f"sets_{part}", f"f1_{part}"]
        df[f"combined_{part}"] = np.mean([df[c] / base[c] for c in comps], axis=0)
    return df


def map_scores(d, name, ref_part, scorer=None):
    """Secondary scores of one map against the winning partition, and its known-pair AUROC (cached)."""
    path = os.path.join(d, "map_scores", name + ".json")
    if os.path.exists(path):
        return json.load(open(path))
    _limit()
    from scipy.spatial.distance import pdist
    from scipy.stats import spearmanr
    from sklearn.manifold import trustworthiness
    from sklearn.metrics import roc_auc_score, silhouette_score
    from sklearn.neighbors import NearestNeighbors
    X = _load_input(d, name.split("__")[0])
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
    out["intercluster_dist_spearman"] = float(spearmanr(pdist(cX, "cosine"), pdist(cY)).correlation)
    isl = np.isin(p, np.flatnonzero((sizes >= 15)))
    out["island_silhouette"] = float(silhouette_score(Y[isl], p[isl], random_state=0, sample_size=min(5000, isl.sum())))
    stray = (p[iY[:, 1:]] == p[:, None]).mean(1) < 0.5
    out["stray_share"] = float(stray[isl].mean())
    S = scorer or _scorer(d)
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
        out[f"pair_auc_{part}"] = float(np.mean(aucs[part])) if aucs[part] else np.nan
    json.dump(out, open(path, "w"))
    return out


#: Map tie-break (2026-12-02): when the two leading maps (the best setting of each method, ranked by the
#: development map score) have held-out known-pair AUROCs within this margin, the one with the higher
#: trustworthiness at k 30 is chosen -- a near tie in the score is otherwise decided by run-to-run noise of
#: the embedding (E24 rerun: densMAP 0.862 vs MDE 0.858, AUROC 0.822 vs 0.831, trustworthiness 0.932 vs 0.956).
MAP_AUC_TIE = 0.02


def choose_map(Mi: pd.DataFrame, auc_tie: float = MAP_AUC_TIE) -> str:
    """The chosen map. Take the best setting of each method; the leader has the best development map score.
    Every method whose held-out known-pair AUROC is within `auc_tie` of the leader's is a near-tie; among
    the leader and its near-ties, the most trustworthy map (trustworthiness_30) is chosen (Einar 2026-12-02:
    "the most trustworthy map among all near-ties")."""
    best = Mi.sort_values("map_score_dev").groupby("method").tail(1).sort_values("map_score_dev", ascending=False)
    lead_auc = float(best.iloc[0]["pair_auc_heldout"])
    near = best[(best["pair_auc_heldout"].astype(float) - lead_auc).abs() <= auc_tie]
    return str(near.sort_values("trustworthiness_30", ascending=False, kind="stable").iloc[0]["map"])


def map_hdbscan(d, name):
    """HDBSCAN on a 2-D map -> partitions in parts/ under the map's name."""
    Y = np.load(os.path.join(d, "maps", name + ".npy")).astype(np.float64)
    made = []
    for mcs in HDB_MAP_MCS:
        nm = f"MAP-{name.replace('__', '--')}__hdbscan_map__k0__r{mcs}__s0"
        path = os.path.join(d, "parts", nm + ".npy")
        if not os.path.exists(path):
            np.save(path, hdbscan_partition(Y, mcs))
        made.append(nm)
    return made


# ============================================================================================ stages
def stage_parts(d, jobs, log=print, inputs=INPUTS, methods=METHODS):
    """Every partition of the grid (seed 0); the TVN identity check when c_tvn is an input."""
    os.makedirs(os.path.join(d, "parts"), exist_ok=True)
    have = set(np.load(os.path.join(d, "inputs.npz")).files)
    run_all(d, graph_tasks(0, [i for i in inputs if i in have], methods), jobs, log)
    if {"a_whitened424", "c_tvn"} <= have:
        from sklearn.neighbors import NearestNeighbors
        Z = np.load(os.path.join(d, "inputs.npz"))
        ia = NearestNeighbors(n_neighbors=11, metric="cosine").fit(Z["a_whitened424"]).kneighbors()[1]
        ic = NearestNeighbors(n_neighbors=11, metric="cosine").fit(Z["c_tvn"]).kneighbors()[1]
        same = float(np.mean([len(set(x) & set(y)) / 10 for x, y in zip(ia[:, :10], ic[:, :10])]))
        json.dump({"tvn_vs_whitened_knn10_overlap": same}, open(os.path.join(d, "tvn_check.json"), "w"))
        log(f"TVN vs whitened: kNN-10 overlap {same:.4f}")


def stage_embed(d, jobs, log=print, inputs=INPUTS):
    """Every map of the grid."""
    os.makedirs(os.path.join(d, "maps"), exist_ok=True)
    have = set(np.load(os.path.join(d, "inputs.npz")).files)
    run_all(d, [("embed", inp, m, p) for inp in inputs if inp in have for m, p in map_grid()], jobs, log)


def stage_score(d, jobs, log=print, baseline=BASELINE, brieflow=BRIEFLOW):
    """Scores of every partition and map; extra seeds for the leaders; the grid table, best maps, results.json."""
    os.makedirs(os.path.join(d, "scores"), exist_ok=True)
    os.makedirs(os.path.join(d, "map_scores"), exist_ok=True)

    def score_many(names):
        names = sorted(set(names))
        if jobs <= 1:
            return [score_part(d, nm) for nm in names]
        try:
            from joblib import Parallel, delayed
        except ImportError as error:  # optional: the parascape-embed environment has it
            raise ImportError("this method needs the optional package joblib (installed with scikit-learn)") from error
        return list(Parallel(n_jobs=jobs, backend="loky")(delayed(score_part)(d, nm) for nm in names))

    parts = [f[:-4] for f in os.listdir(os.path.join(d, "parts")) if f.endswith(".npy") and "__s0" in f
             and not f.startswith("MAP-")]
    log(f"scoring {len(parts)} partitions (seed 0)")
    G = pd.DataFrame(score_many(parts))
    if baseline not in set(G["set"]):
        raise ValueError(f"the baseline set {baseline} is not in the grid")
    base = G.set_index("set").loc[baseline]
    G = combine(G, base)
    # Guard (E24 first pass): the excess co-clustering keeps rising as clusters merge, so the unconstrained top
    # sets are a few giant clusters that halve held-out F1.
    G["eligible"] = (G["largest_share"] <= MAX_LARGEST) & (G["f1_dev"] >= F1_KEEP * base["f1_dev"])
    lead = (list(G.sort_values("combined_dev", ascending=False)["set"].head(LEADERS))
            + list(G[G["eligible"]].sort_values("combined_dev", ascending=False)["set"].head(LEADERS))
            + [baseline] + ([brieflow] if brieflow in set(G["set"]) else []))
    extra = []
    for nm in dict.fromkeys(lead):
        inp, method, k, r, _s = parse(nm)
        for s in SEEDS_EXTRA:
            if method in GRAPH_METHODS:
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
    log(f"unconstrained top (development): {top['set']}  combined dev {top['combined_dev']:.3f}")
    elig = G[G["eligible"]].sort_values("combined_dev", ascending=False)
    win = elig.iloc[0] if len(elig) else G[G["set"] == baseline].iloc[0]
    log(f"winner (development): {win['set']}  combined dev {win['combined_dev']:.3f}  held-out "
        f"{win['combined_heldout_mean']:.3f} +- {win['combined_heldout_sd']:.3f}")
    wpart = np.load(os.path.join(d, "parts", win["set"] + ".npy"))
    G["kind"] = "clustering"
    for i, col in enumerate(("input", "method", "knn_or_min_samples", "resolution_or_param", "seed")):
        G[col] = [parse(s)[i] for s in G["set"]]
    G["chosen"] = G["set"] == win["set"]
    G["unconstrained_top"] = G["set"] == top["set"]
    G["is_current_default"] = G["set"] == baseline
    G["is_brieflow_recipe"] = G["set"] == brieflow
    tables = [G.drop(columns=["base_set"])]
    maps = sorted(f[:-4] for f in os.listdir(os.path.join(d, "maps")) if f.endswith(".npy")) \
        if os.path.isdir(os.path.join(d, "maps")) else []
    best_map_per_method, overall_map = pd.DataFrame(columns=["map", "method"]), None
    if maps:
        log(f"scoring {len(maps)} maps")
        if jobs <= 1:
            Mp = pd.DataFrame([map_scores(d, m, wpart) for m in maps])
        else:
            try:
                from joblib import Parallel, delayed
            except ImportError as error:  # optional: the parascape-embed environment has it
                raise ImportError("this method needs the optional package joblib (installed with scikit-learn)") from error
            Mp = pd.DataFrame(list(Parallel(n_jobs=max(1, jobs // 2), backend="loky")(
                delayed(map_scores)(d, m, wpart) for m in maps)))
        mparts = [x for m in maps for x in map_hdbscan(d, m)]
        Hm = combine(pd.DataFrame(score_many(mparts)), base)
        Mi = Mp.set_index("map")
        if "error" in Mi:
            Mi = Mi[Mi["error"].isna()]
        # some secondary measures are near zero or negative for some maps: compare by percentile rank (1 = best)
        Mi["secondary_score"] = np.mean([Mi[c].rank(pct=True) for c in SECONDARY]
                                        + [(-Mi["stray_share"]).rank(pct=True)], axis=0)
        Mi["map_primary_dev"] = Mi["pair_auc_dev"].rank(pct=True)
        Mi["map_primary_heldout"] = Mi["pair_auc_heldout"].rank(pct=True)
        Mi["map_score_dev"] = (Mi["secondary_score"] + Mi["map_primary_dev"]) / 2
        Mi["is_current_default"] = Mi.index == CURRENT_MAP
        Hm["map"] = Hm["set"].str.split("__").str[0].str[4:].str.replace("--", "__")
        best_h = Hm.sort_values("combined_dev").groupby("map").tail(1).set_index("map")
        Mi = Mi.join(best_h[["set", "combined_dev", "combined_heldout", "f1_heldout", "pairs_heldout",
                             "sets_heldout"]].add_prefix("hdbscan_on_map_"))
        Mi = Mi.reset_index()
        Mi["method"] = Mi["map"].str.split("__").str[1]
        Mi["input"] = Mi["map"].str.split("__").str[0]
        Mi["kind"] = "map"
        Mi["chosen"] = False
        best_map_per_method = Mi.sort_values("map_score_dev").groupby("method").tail(1)
        overall_map = choose_map(Mi)
        Mi.loc[Mi["map"] == overall_map, "chosen"] = True
        Mi["best_of_method"] = Mi["map"].isin(best_map_per_method["map"])
        Hm["kind"] = "clustering on map (HDBSCAN)"
        tables += [Hm.drop(columns=["map"]), Mi]
    grid = pd.concat(tables, ignore_index=True, sort=False)
    lead_cols = ["kind", "set", "map", "input", "method", "knn_or_min_samples", "resolution_or_param", "seed", "chosen",
                 "is_current_default", "is_brieflow_recipe", "combined_dev", "combined_heldout", "combined_heldout_mean",
                 "combined_heldout_sd", "pairs_dev", "sets_dev", "f1_dev", "pairs_heldout", "sets_heldout",
                 "f1_heldout", "f1_heldout_mean", "f1_heldout_sd", "seeds", "clusters", "assigned_share",
                 "largest_share", "size_median", "clusters_15_150", "secondary_score", "map_primary_dev",
                 "map_primary_heldout", "map_score_dev", "pair_auc_dev", "pair_auc_heldout"] + SECONDARY + ["stray_share"]
    lead_cols = [c for c in lead_cols if c in grid]
    grid = grid[lead_cols + [c for c in grid.columns if c not in lead_cols]]
    grid.round(5).to_csv(os.path.join(d, "hyperparameter_grid.csv"), index=False)
    M = pickle.load(open(os.path.join(d, "meta.pkl"), "rb"))
    ids = M["ids"][M["rows"]]
    for _i, r in best_map_per_method.iterrows():
        Y = np.load(os.path.join(d, "maps", r["map"] + ".npy"))
        pd.DataFrame({"gene_id": ids, "x": Y[:, 0], "y": Y[:, 1], "cluster": wpart, "map": r["map"],
                      "cluster_set": win["set"]}).to_csv(os.path.join(d, f"{r['method'].lower()}_best.csv"), index=False)
    pd.DataFrame({"gene_id": ids, "cluster": wpart, "cluster_set": win["set"]}).to_csv(
        os.path.join(d, "chosen_partition.csv"), index=False)
    res = {"winner": win["set"], "baseline": baseline, "brieflow_recipe": brieflow,
           "guard": {"max_largest_share": MAX_LARGEST, "f1_dev_keep": F1_KEEP},
           "unconstrained_top_row": G[G["set"] == top["set"]].iloc[0].to_dict(),
           "winner_row": G[G["set"] == win["set"]].iloc[0].to_dict(),
           "baseline_row": G[G["set"] == baseline].iloc[0].to_dict(),
           "brieflow_row": G[G["set"] == brieflow].iloc[0].to_dict() if (G["set"] == brieflow).any() else None,
           "best_map": overall_map, "best_map_per_method": best_map_per_method["map"].tolist(),
           "top10_dev": G.sort_values("combined_dev", ascending=False).head(10)[
               ["set", "combined_dev", "combined_heldout_mean", "combined_heldout_sd", "pairs_heldout",
                "sets_heldout", "f1_heldout_mean"]].round(4).to_dict("records"),
           "tvn_check": json.load(open(os.path.join(d, "tvn_check.json"))) if os.path.exists(
               os.path.join(d, "tvn_check.json")) else None}
    json.dump(res, open(os.path.join(d, "results.json"), "w"), indent=1, default=str)
    log("score stage done")
    return res


def _mark(d, stage):
    open(os.path.join(d, f"{stage}.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))


def run_grid_search(out_dir: str, jobs: int = 1, methods=APP_METHODS, inputs=INPUTS, maps: bool = False,
                    baseline: str | None = None, log=print) -> dict:
    """Resumable search in a directory whose inputs.npz / meta.pkl exist (`prepare_benchmark` or
    `prepare_from_result`): partitions, maps (when `maps`), scores; each stage marked <stage>.DONE.

    Writes hyperparameter_grid.csv and results.json; returns the results."""
    methods = tuple(methods)
    have = set(np.load(os.path.join(out_dir, "inputs.npz")).files)
    base = baseline or (BASELINE if BASELINE.split("__")[0] in have and "leiden" in methods
                        else key(sorted(have & set(INPUTS))[0], methods[0], 10, (RES_MOD if methods[0] == "leiden"
                                 else RES_CPM if methods[0] == "leiden_cpm" else RES_LOUV)[0], 0))
    if not os.path.exists(os.path.join(out_dir, "parts.DONE")):
        stage_parts(out_dir, jobs, log, inputs, methods)
        _mark(out_dir, "parts")
    if maps and not os.path.exists(os.path.join(out_dir, "embed.DONE")):
        stage_embed(out_dir, jobs, log, inputs)
        _mark(out_dir, "embed")
    if os.path.exists(os.path.join(out_dir, "score.DONE")):
        return json.load(open(os.path.join(out_dir, "results.json")))
    res = stage_score(out_dir, jobs, log, baseline=base)
    _mark(out_dir, "score")
    return res


# ============================================================================================ figure 2
def known_pairs(meta: dict, sets=PAIR_SETS) -> np.ndarray:
    """The union of the known pair sets as unique sorted row pairs."""
    return np.unique(np.sort(np.vstack([meta["pairs"][k] for k in sets if k in meta["pairs"]]), axis=1), axis=0)


def cluster_pair_enrichment(cl: np.ndarray, P: np.ndarray) -> pd.DataFrame:
    """Per cluster: genes, known pairs with both genes inside, pairs expected for random genes of that cluster
    size (pairs x n(n-1) / N(N-1)), and their ratio (enrichment)."""
    N = len(cl)
    same = cl[P[:, 0]] == cl[P[:, 1]]
    out = []
    for k, n in pd.Series(cl).value_counts().sort_index().items():
        obs = int((same & (cl[P[:, 0]] == k)).sum())
        exp = len(P) * n * (n - 1) / (N * (N - 1))
        out.append({"cluster": int(k), "genes": int(n), "pairs_inside": obs, "pairs_expected": exp,
                    "enrichment": obs / exp if exp else np.nan})
    return pd.DataFrame(out).set_index("cluster")


def top_enriched_clusters(S: pd.DataFrame, min_pairs: int = 20, n: int = 8) -> list:
    """The `n` clusters with the highest known-pair enrichment among those with >= `min_pairs` pairs inside."""
    return list(S[S["pairs_inside"] >= min_pairs].sort_values("enrichment", ascending=False).index[:n])


def core_members(X: np.ndarray, cl: np.ndarray, metric: str = "euclidean", k: int = 15) -> np.ndarray:
    """True for genes most of whose `k` nearest neighbours in X are in their own cluster."""
    from sklearn.neighbors import NearestNeighbors
    _d, ind = NearestNeighbors(n_neighbors=k + 1, metric=metric).fit(X).kneighbors(X)
    return (cl[ind[:, 1:]] == cl[:, None]).mean(axis=1) > 0.5


#: abbreviations used when a STRING module is named by its hub's product
MODULE_ABBREVIATIONS = {r"eukaryotic translation initiation factor": "eIF"}


def short_name(value) -> str:
    """A label value as a cluster name: KEGG map numbers dropped, EC classes named, STRING modules by their hub's
    product (shortened), underscores as slashes."""
    import re
    s = re.sub(r"\s*\(tgo\d+\)$", "", str(value)).replace("_", "/")
    if re.fullmatch(r"\d", s):
        return f"EC {s}"
    m = re.match(r"module \d+ \(hub [^:]+: (.*)\)$", s)
    if m:
        prod = m.group(1).strip()
        for long, abbr in MODULE_ABBREVIATIONS.items():
            prod = re.sub(long, abbr, prod, flags=re.I)
        sym = re.search(r"\b([A-Z][A-Za-z]*[A-Z][A-Z0-9]*\d+[A-Za-z]?)$", prod)
        if sym:                                           # "... splicing factor PRP8" -> "PRP8 module"
            return f"{sym.group(1)} module"
        prod = re.sub(r"\s*domain[- ]containing.*$|\s+(protein|prot|family protein)$", "", prod).strip()
        words, out = prod.split(), ""
        for w in words:                                   # whole words only, no ellipsis
            if len(out) + len(w) + 1 > 24:
                break
            out = f"{out} {w}".strip()
        return f"{out or prod} module"
    return s


def cluster_enrichment(cl: np.ndarray, labels: dict, rows=None) -> pd.DataFrame:
    """Every (cluster, label, class) enriched at BH q < 0.05 (`cluster_all.enrichment`, hypergeometric), with
    log10 p from the log survival function so that p values below the float range still rank."""
    from scipy.stats import hypergeom
    y = {n: (np.asarray(v[0] if isinstance(v, tuple) else v, object)[rows] if rows is not None
             else np.asarray(v[0] if isinstance(v, tuple) else v, object)) for n, v in labels.items()}
    cl = np.asarray(cl)
    enr = CA.enrichment(cl, y, shuffles=0)
    logp = []
    for label, cls, genes, n_in in zip(enr["label"], enr["class"], enr["genes"], enr["labelled_in_cluster"]):
        v = y[label]
        lab = (cl >= 0) & pd.notna(v)
        N = int(lab.sum())
        K = int((v[lab].astype(str) == str(cls)).sum())
        logp.append(float(hypergeom.logsf(genes - 1, N, K, n_in) / np.log(10)))
    enr["log10_p"] = logp
    return enr


def cluster_names(cl: np.ndarray, labels: dict, rows=None, enr: pd.DataFrame | None = None) -> dict:
    """{cluster: name} from the most significantly enriched label value (smallest hypergeometric p, by log10 p);
    clusters with no enriched label are 'cluster <k>'."""
    enr = cluster_enrichment(cl, labels, rows) if enr is None else enr
    out = {}
    for k in np.unique(cl[cl >= 0]):
        e = enr[enr["cluster"] == k].sort_values(["log10_p", "fold"], ascending=[True, False])
        out[int(k)] = short_name(e.iloc[0]["class"]) if len(e) else f"cluster {int(k)}"
    return out


def compact_clusters(cl: np.ndarray, profile_core: np.ndarray, map_core: np.ndarray, labels: dict, rows=None,
                     size=(15, 150), min_core: int = 15, enr: pd.DataFrame | None = None) -> pd.DataFrame:
    """Clusters that stay compact on a map: `size` genes, >= `min_core` members core both in the profile and on
    the map, and a significantly enriched label (the most significant one is the cluster's label). One row per
    qualifying cluster, plus rows for clusters passing size and core with no enriched label (`enriched` False)."""
    enr = cluster_enrichment(cl, labels, rows) if enr is None else enr
    sizes = pd.Series(cl[cl >= 0]).value_counts()
    both = profile_core & map_core
    out = []
    for k in sorted(sizes.index):
        n = int(sizes[k])
        nc = int(((cl == k) & both).sum())
        if not (size[0] <= n <= size[1] and nc >= min_core):
            continue
        e = enr[enr["cluster"] == k].sort_values(["log10_p", "fold"], ascending=[True, False])
        row = {"cluster": int(k), "genes": n, "compact_members": nc, "enriched": bool(len(e))}
        if len(e):
            row.update({"label": e.iloc[0]["label"], "value": e.iloc[0]["class"], "p": float(e.iloc[0]["p"]),
                        "q": float(e.iloc[0]["q"]), "log10_p": float(e.iloc[0]["log10_p"])})
        out.append(row)
    return pd.DataFrame(out, columns=["cluster", "genes", "compact_members", "enriched", "label", "value", "p", "q",
                                      "log10_p"])


def figure2_data(d: str, mde_map: str, phate_map: str) -> dict:
    """Everything figure 2 shows, from a finished search directory: chosen clusters on the clustered genes,
    the two maps, core members, known pairs, per-cluster enrichment, names and the compact clusters."""
    m = pickle.load(open(os.path.join(d, "meta.pkl"), "rb"))
    rows = m["rows"]
    res = json.load(open(os.path.join(d, "results.json")))
    cl = np.load(os.path.join(d, "parts", res["winner"] + ".npy"))
    X_mde = np.load(os.path.join(d, "maps", mde_map + ".npy"))
    X_ph = np.load(os.path.join(d, "maps", phate_map + ".npy"))
    E = np.load(os.path.join(d, "inputs.npz"))["a_whitened424"]
    pc = core_members(E, cl, "cosine")
    mc = core_members(X_mde, cl)
    P = known_pairs(m)
    S = cluster_pair_enrichment(cl, P)
    enr = cluster_enrichment(cl, m["labels"], rows)
    return {"meta": m, "rows": rows, "cl": cl, "X_mde": X_mde, "X_phate": X_ph, "profile_core": pc, "map_core": mc,
            "pairs": P, "enrichment": S, "label_enrichment": enr, "names": cluster_names(cl, m["labels"], rows, enr),
            "top": top_enriched_clusters(S),
            "compact": compact_clusters(cl, pc, mc, m["labels"], rows, enr=enr), "winner": res["winner"]}
