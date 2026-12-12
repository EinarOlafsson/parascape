"""Ledger item 136: every learner of the gene-network benchmark on identical splits, and how they are scored.

Learners (each returns out-of-fold probabilities over its training genes and probabilities for its test
genes, on a `gene_graph_dataset.Task`; the out-of-fold ones calibrate it):

* `infer`: the incumbent -- Infer's `stack_all` (`label_benchmark.run_split`: kNN per view, integrated kNN,
  label spreading, gradient boosting, stacked), on the same feature columns the other learners see;
* `lp:<layer>` and `lp:union`: label propagation over one edge layer, or over the union of the allowed
  layers weighted by their measured worth (`edge_layers.WEIGHT`);
* `hgb` / `logreg`: per-label HistGradientBoosting and logistic regression on every allowed column;
  positive-unlabelled labels are fitted by PU bagging (positives against random subsets of the unlabelled
  genes, Mordelet & Vert 2014), the others with balanced class weights;
* `esm_hgb` / `esm_logreg`: the same on ESM-2 and structure columns alone;
* the graph transformer (`gene_graph_model`) writes predictions in the same format.

Scoring (`score`): the certainty of a call is the isotonic map, fitted on the out-of-fold predictions, of a
gene's confidence to the chance of being right (Infer's rule, `label_benchmark.score_split`); the graph
model brings its own temperature-scaled probabilities. Per task: AUPRC (binary: the positive class;
categorical: mean over the classes present in the test genes, one against the rest), ECE (10 bins),
error rate among calls made at certainty >= 0.8 and the coverage of those calls (share of test genes;
binary: calls are positive calls). Every number of the item-136 figure comes from here.
"""
from __future__ import annotations

import os
import pickle

import numpy as np
import pandas as pd

from . import edge_layers as EL
from . import gene_graph_dataset as G

CERTAIN = 0.8
BINS = 10
FAMILY_FOLDS = 5          # `gene_graph_dataset.family_folds` default
PU_BAGS = 10
PU_RATIO = 5          # unlabelled genes drawn per positive in each bag
LP_ALPHA = 0.85
LP_ITER = 30
METHODS_BASE = ("infer", "lp:union", "hgb", "logreg", "esm_hgb", "esm_logreg")


# ============================================================================================ helpers
def classes_of(task: G.Task) -> list:
    """[negative, positive] for binary labels; categorical: training classes, most frequent first."""
    y = task.y[task.train & pd.notna(task.y)]
    if task.kind == "binary":
        neg = [c for c in pd.unique(y) if c != task.positive]
        return [neg[0] if neg else "other", task.positive]
    return list(pd.Series(y).value_counts().index)


def _prior(y, classes):
    p = np.array([(y == c).sum() for c in classes], float) + 1e-3
    return p / p.sum()


def folds_within(gg: G.GeneGraph, train: np.ndarray, n: int = 3, seed: int = 7) -> np.ndarray:
    """Family folds inside a training set (-1 outside it)."""
    return G.inner_folds(gg, train, n, seed)


def with_oof(fit, y, train, test, folds):
    """(out-of-fold P over the training genes, P over the test genes) of `fit(train_mask, test_mask)`."""
    tri = np.flatnonzero(train)
    oof = None
    for f in np.unique(folds[tri]):
        te = np.zeros(len(y), bool)
        te[tri[folds[tri] == f]] = True
        P = fit(train & ~te, te)
        if oof is None:
            oof = np.full((len(tri), P.shape[1]), np.nan)
        oof[folds[tri] == f] = P
    return oof, fit(train, test)


# ============================================================================================ learners
def _design(gg: G.GeneGraph, cols: np.ndarray) -> np.ndarray:
    """Allowed columns plus one missing-value indicator per view (values stay NaN for the trees)."""
    X = gg.X[:, cols]
    views = gg.col_view[cols]
    ind = [np.isnan(X[:, views == v]).any(axis=1) for v in pd.unique(views)]
    return np.hstack([X, np.stack(ind, 1).astype(np.float32)])


def _model(kind: str, seed: int):
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    if kind == "hgb":
        return HistGradientBoostingClassifier(max_iter=150, learning_rate=0.08, max_leaf_nodes=15,
                                              min_samples_leaf=15, l2_regularization=1.0, class_weight="balanced",
                                              early_stopping=False, random_state=seed)
    return make_pipeline(SimpleImputer(strategy="median", keep_empty_features=True), StandardScaler(),
                         LogisticRegression(C=0.05, class_weight="balanced", max_iter=3000))


def tabular(gg: G.GeneGraph, task: G.Task, kind: str, cols=None, seed: int = 0):
    """`hgb` or `logreg` on the allowed columns (or `cols`); PU bagging for positive-unlabelled labels.
    `logreg` is `methods.logistic_proba` -- the same function as Infer's "classifier (logistic)" arm."""
    from . import methods as MT
    classes = classes_of(task)
    X = _design(gg, task.cols if cols is None else (task.cols & cols))
    y = task.y
    pu = task.positive if (task.kind == "binary" and task.pu) else None

    def fit(tr, te):
        if kind == "logreg":
            return MT.logistic_proba(X, y, tr, te, classes, seed=seed, pu_positive=pu)
        if kind == "xgb":
            # every column, missing values native (no indicator columns needed, no fill)
            Xn = gg.X[:, task.cols if cols is None else (task.cols & cols)]
            return MT.xgboost_proba(Xn, y, tr, te, classes, gg.fam, seed=seed, pu_positive=pu,
                                    device=os.environ.get("ML136_XGB_DEVICE", "cpu"))
        idx = np.flatnonzero(tr & pd.notna(y))
        yy = y[idx]
        if pu is not None:
            pos = idx[yy == task.positive]
            unl = idx[yy != task.positive]
            rng = np.random.default_rng(seed)
            P = np.zeros(int(te.sum()))
            for b in range(PU_BAGS):
                u = rng.choice(unl, min(len(unl), PU_RATIO * len(pos)), replace=False)
                ii = np.r_[pos, u]
                m = _model(kind, seed + b).fit(X[ii], (y[ii] == task.positive).astype(int))
                P += m.predict_proba(X[te])[:, 1]
            P /= PU_BAGS
            return np.c_[1 - P, P]
        present = [c for c in classes if (yy == c).sum() >= 2]
        if len(present) < 2:
            return np.tile(_prior(yy, classes), (int(te.sum()), 1))
        keep = np.isin(yy, present)
        m = _model(kind, seed).fit(X[idx[keep]], yy[keep])
        Q = m.predict_proba(X[te])
        P = np.zeros((int(te.sum()), len(classes)))
        for j, c in enumerate(m.classes_):
            P[:, classes.index(c)] = Q[:, j]
        return P

    oof, P = with_oof(fit, y, task.train, task.test, folds_within(gg, task.train, seed=7 + seed))
    return {"oof": oof, "P": P, "classes": classes}


def adjacency(gg: G.GeneGraph, layers, weights=None):
    """Symmetric normalised adjacency D^-1/2 W D^-1/2 of the given layers (sparse)."""
    import scipy.sparse as sp
    n = gg.n
    W = sp.csr_matrix((n, n))
    for layer in layers:
        w = 1.0 if weights is None else float(weights.get(layer, 0.0))
        if w <= 0:
            continue
        a, b, ew = gg.edges[layer]
        ew = np.where(np.isfinite(ew) & (ew > 0), ew, 1.0)
        ew = ew / max(float(np.nanmax(ew)), 1e-12)
        M = sp.csr_matrix((w * ew, (a, b)), shape=(n, n))
        W = W + M + M.T
    W.setdiag(0)
    W.eliminate_zeros()
    d = np.asarray(W.sum(axis=1)).ravel()
    inv = np.where(d > 0, 1 / np.sqrt(np.maximum(d, 1e-12)), 0)
    return sp.diags(inv) @ W @ sp.diags(inv), d > 0


def label_propagation(gg: G.GeneGraph, task: G.Task, layers, weights=None, seed: int = 0):
    """Label spreading (Zhou 2004; alpha 0.85, 30 steps) over the layers; unreached genes keep the prior.
    PU labels seed only the positives (the score ranks, the isotonic map calibrates)."""
    classes = classes_of(task)
    S, linked = adjacency(gg, layers, weights)
    y = task.y

    def fit(tr, te):
        lab = tr & pd.notna(y)
        prior = _prior(y[lab], classes)
        Y0 = np.zeros((gg.n, len(classes)))
        for j, c in enumerate(classes):
            if task.kind == "binary" and task.pu and c != task.positive:
                continue
            Y0[lab & (y == c), j] = 1.0
        F = Y0.copy()
        for _ in range(LP_ITER):
            F = LP_ALPHA * (S @ F) + (1 - LP_ALPHA) * Y0
        F = F[te]
        if task.kind == "binary" and task.pu:
            s = F[:, 1] / max(F[:, 1].max(), 1e-12)
            P = np.c_[1 - s, s]
        else:
            tot = F.sum(axis=1, keepdims=True)
            P = np.where(tot > 1e-12, F / np.maximum(tot, 1e-12), prior)
        P[~linked[te]] = prior if not (task.kind == "binary" and task.pu) else [1, 0]
        return P

    oof, P = with_oof(fit, y, task.train, task.test, folds_within(gg, task.train, seed=7 + seed))
    return {"oof": oof, "P": P, "classes": classes}


def infer(gg: G.GeneGraph, task: G.Task, seed: int = 0):
    """Infer's `stack_all` (`label_benchmark.run_split`) on the allowed columns, views as Infer weights them."""
    from . import cluster_all as CA
    from . import label_benchmark as LB
    classes = classes_of(task)
    blocks = {}
    for v in pd.unique(gg.col_view[task.cols]):
        m = task.cols & (gg.col_view == v)
        blocks[f"view:{v}"] = gg.X[:, m].astype(np.float32)     # make_features reads the part after ":"
    blocks = {v: b for v, b in blocks.items() if (~np.isnan(b).any(axis=1)).sum() >= CA.MIN_GENES}
    D = {"ids": gg.ids, "blocks": blocks, "curated_weights": gg.curated_weights}
    F = LB.make_features(D, list(blocks))
    y = np.asarray(task.y, object)
    res, cl = LB.run_split(F, task.label, y, task.train & pd.notna(y), task.test,
                           folds_within(gg, task.train, seed=7 + seed), per_view_gbm=False)
    oof, P = res["stack_all"]
    order = [cl.index(c) if c in cl else None for c in classes]

    def reorder(A):
        out = np.zeros((A.shape[0], len(classes)))
        for j, k in enumerate(order):
            if k is not None:
                out[:, j] = A[:, k]
        return out
    return {"oof": reorder(oof), "P": reorder(P), "classes": classes}


# ============================================================================================ literature-review arms
#: data types for late fusion: view -> type (label_benchmark.TYPES; RNA-seq against controls its own type)
FUSION_TYPE = {"translation": "ribosome profiling", "protein_abundance": "MS abundance", "modification": "PTM",
               "IP-MS / proximity": "IP-MS / proximity", "crosslinks": "crosslinks", "chromatin": "chromatin",
               "fitness": "CRISPR fitness", "conservation": "conservation", "sequence": "sequence / structure",
               "structure_computed": "sequence / structure", "structure_measured": "sequence / structure",
               "domain": "sequence / structure", "esm": "sequence / structure",
               "secondary_structure": "sequence / structure", "3di": "sequence / structure",
               "rna_contrasts": "RNA-seq"}


def _lr_task(X, task: G.Task, seed: int, classes):
    """`methods.logistic_proba` wrapped as an out-of-fold learner on any design matrix (dense or sparse)."""
    from . import methods as MT
    pu = task.positive if (task.kind == "binary" and task.pu) else None
    return lambda tr, te: MT.logistic_proba(X, task.y, tr, te, classes, seed=seed, pu_positive=pu)


def bias_design(gg: G.GeneGraph, task: G.Task, which: str) -> np.ndarray:
    """Study-bias control features (log1p): 'study' = publications, GO annotations, named product, measured
    columns and views; 'degree' = degree in each edge layer the label may use; 'all' = both."""
    st = gg.study
    cols = []
    if which in ("study", "all"):
        cols += [c for c in st.columns if not c.startswith("degree:")]
    if which in ("degree", "all"):
        cols += [f"degree:{layer}" for layer in task.layers if f"degree:{layer}" in st.columns]
    return np.log1p(st[cols].to_numpy(float))


def correct_and_smooth(gg: G.GeneGraph, task: G.Task, P_all: np.ndarray, train: np.ndarray, classes,
                       alpha1: float = 0.8, alpha2: float = 0.8, steps: int = 50) -> np.ndarray:
    """Correct & Smooth (Huang et al. 2021; OBNB): propagate the training residuals of a base model over the
    weighted union of the label's allowed layers (autoscaled), then propagate the corrected scores with the
    training labels clamped. Returns probabilities for every gene."""
    S, _linked = adjacency(gg, task.layers, EL.WEIGHT)
    y = task.y
    lab = train & pd.notna(y)
    Y = np.zeros_like(P_all)
    for j, c in enumerate(classes):
        Y[lab & (y == c), j] = 1.0
    E0 = np.zeros_like(P_all)
    E0[lab] = Y[lab] - P_all[lab]
    E = E0.copy()
    for _ in range(steps):
        E = (1 - alpha1) * E0 + alpha1 * (S @ E)
    sigma = np.abs(E0[lab]).sum(axis=1).mean() if lab.any() else 0.0
    norm = np.abs(E).sum(axis=1, keepdims=True)
    Z = P_all + np.where(norm > 1e-12, E * sigma / np.maximum(norm, 1e-12), 0.0)
    Z = np.clip(Z, 0, None)
    G0 = Z.copy()
    G0[lab] = Y[lab]
    Gs = G0.copy()
    for _ in range(steps):
        Gs = (1 - alpha2) * G0 + alpha2 * (S @ Gs)
    Gs = np.clip(Gs, 1e-9, None)
    return Gs / Gs.sum(axis=1, keepdims=True)


def late_fusion_fit(gg: G.GeneGraph, task: G.Task, classes, seed: int):
    """Late fusion (Ensemble Integration, Li et al. 2022): one logistic model per data type on the genes that
    type measures; a gene a type does not measure gets no base prediction (the prior) and an indicator; a
    logistic stacker on the bases' inner out-of-fold log-probabilities and the indicators."""
    from sklearn.linear_model import LogisticRegression

    from . import methods as MT
    types = {}
    for v in pd.unique(gg.col_view[task.cols]):
        types.setdefault(FUSION_TYPE.get(v, v), []).append(v)
    blocks = {t: gg.X[:, task.cols & np.isin(gg.col_view, vs)] for t, vs in types.items()}
    covered = {t: ~np.isnan(B_).all(axis=1) for t, B_ in blocks.items()}
    design = {t: MT.logistic_design({t: B_}) for t, B_ in blocks.items()}
    pu = task.positive if (task.kind == "binary" and task.pu) else None
    y = task.y

    def bases(tr, te):
        cols = []
        for t in blocks:
            P = np.tile(_prior(y[tr & pd.notna(y)], classes), (int(te.sum()), 1))
            cov_te = covered[t][te]
            if (tr & covered[t] & pd.notna(y)).sum() >= 10 and cov_te.any():
                sub = np.zeros(len(y), bool)
                sub[np.flatnonzero(te)[cov_te]] = True
                P[cov_te] = MT.logistic_proba(design[t], y, tr & covered[t], sub, classes, seed=seed,
                                              pu_positive=pu)
            cols += [_logp(P), (~cov_te).astype(float)[:, None]]
        return np.hstack(cols)

    def fit(tr, te):
        inner = _fam_folds(gg.fam, 3, 2000 + seed)
        tri = np.flatnonzero(tr & pd.notna(y))
        Z = None
        for k in range(3):
            m_te = np.zeros(len(y), bool)
            m_te[tri[inner[tri] == k]] = True
            Zk = bases(tr & ~m_te, m_te)
            if Z is None:
                Z = np.zeros((len(tri), Zk.shape[1]))
            Z[inner[tri] == k] = Zk
        Zte = bases(tr, te)
        yy = y[tri]
        present = [c for c in classes if (yy == c).sum() >= 2]
        if len(present) < 2:
            return np.tile(_prior(yy, classes), (int(te.sum()), 1))
        keep = np.isin(yy, present)
        m = LogisticRegression(C=0.5, class_weight="balanced", max_iter=3000).fit(Z[keep], yy[keep].astype(str))
        return _align(m.predict_proba(Zte), list(m.classes_), classes)
    return fit


def review_arm(gg: G.GeneGraph, task: G.Task, method: str, seed: int = 0):
    """The literature-review arms (ledger 136): study-bias controls, missing-value variants, edge layers as
    logistic features, Correct & Smooth, late fusion. {} where an arm does not apply to the task."""
    import scipy.sparse as sp

    from . import methods as MT
    classes = classes_of(task)
    folds = folds_within(gg, task.train, seed=7 + seed)
    if method.startswith("bias:"):
        if task.split == "dated-forward":        # publication counts include papers after the window
            return {}
        fit = _lr_task(bias_design(gg, task, method[5:]), task, seed, classes)
    elif method == "logreg_noind":                # imputation without missingness indicators
        fit = _lr_task(gg.X[:, task.cols], task, seed, classes)
    elif method == "ind_only":                    # the missingness indicators alone
        X = _design(gg, task.cols)
        fit = _lr_task(X[:, int(task.cols.sum()):], task, seed, classes)
    elif method in ("lr_adj", "lr_adj_feat"):
        mats = []
        for layer in task.layers:
            Sl, _l = adjacency(gg, [layer])
            mats.append(Sl.tocsr())
        if not mats:
            return {}
        A = sp.hstack(mats).tocsr()
        if method == "lr_adj_feat":
            from sklearn.impute import SimpleImputer
            from sklearn.preprocessing import StandardScaler
            D = _design(gg, task.cols)
            D = StandardScaler().fit_transform(SimpleImputer(strategy="median", keep_empty_features=True)
                                               .fit_transform(D))
            A = sp.hstack([A, sp.csr_matrix(D)]).tocsr()
        fit = _lr_task(A, task, seed, classes)
    elif method == "lr_cs":
        X = _design(gg, task.cols)
        pu = task.positive if (task.kind == "binary" and task.pu) else None

        def fit(tr, te):
            everyone = np.ones(gg.n, bool)
            P_all = MT.logistic_proba(X, task.y, tr, everyone, classes, seed=seed, pu_positive=pu)
            return correct_and_smooth(gg, task, P_all, tr, classes)[te]
    elif method == "late":
        fit = late_fusion_fit(gg, task, classes, seed)
    elif method in ("tagm_only", "tagm_lr", "knn_tl"):
        if task.label not in LOCALISATION_LABELS and not task.label.startswith("dated: localisation"):
            return {}
        if task.split == "dated-forward":        # the hyperLOPIT map was published in 2020, inside the window
            return {}
        Tg = tagm_view(gg)
        if method == "tagm_only":
            fit = _lr_task(np.c_[Tg, np.isnan(Tg).any(axis=1)], task, seed, classes)
        elif method == "tagm_lr":
            fit = _lr_task(np.c_[_design(gg, task.cols), Tg, np.isnan(Tg).any(axis=1)], task, seed, classes)
        else:
            fit = knn_tl(gg, task, classes, seed)
    elif method == "tabpfn":
        from . import methods as MT2
        blocks = {v: gg.X[:, task.cols & (gg.col_view == v)] for v in pd.unique(gg.col_view[task.cols])}
        Z = np.hstack(list(MT2.view_components(blocks, dtype=np.float32).values()))
        pu = task.positive if (task.kind == "binary" and task.pu) else None
        if len(classes) > MT2.TABPFN_MAX["classes"]:
            return {}

        def fit(tr, te):
            return MT2.tabpfn_proba(Z, task.y, tr, te, classes, seed=seed, pu_positive=pu,
                                    device=os.environ.get("ML136_TABPFN_DEVICE", "cpu"))
    elif method == "logreg_nogo":
        if not (task.kind == "binary" and task.pu):
            return {}
        fit = nogo_fit(gg, task, classes, seed)
    elif method in ("esm_knn", "esm_knn_h20"):
        fit = esm_knn(gg, task, classes, method.endswith("h20"))
    else:
        raise KeyError(method)
    oof, P = with_oof(fit, task.y, task.train, task.test, folds)
    return {"oof": oof, "P": P, "classes": classes}


_HOMOLOGS: dict = {}


def esm_knn(gg: G.GeneGraph, task: G.Task, classes, exclude_homologs: bool, k: int = 15):
    """kNN on ESM-2 embeddings (cosine, similarity-weighted votes of the k nearest training genes);
    `exclude_homologs`: a test gene never votes with a training gene it shares >= 20 % identity or an
    orthogroup with (`gene_graph_dataset.homolog_pairs`; Littmann et al. 2021)."""
    import scipy.sparse as sp
    E = gg.X[:, gg.col_view == "esm"].astype(np.float64)
    ok = ~np.isnan(E).any(axis=1)
    En = np.where(ok[:, None], E / np.maximum(np.linalg.norm(np.nan_to_num(E), axis=1, keepdims=True), 1e-12), 0)
    H = None
    if exclude_homologs:
        if "pairs" not in _HOMOLOGS:
            path = os.path.join(G.DEFAULT_OUT, "homolog_pairs.npy")
            _HOMOLOGS["pairs"] = np.load(path) if os.path.exists(path) else G.homolog_pairs(gg)
        pr = _HOMOLOGS["pairs"]
        H = sp.csr_matrix((np.ones(len(pr), bool), (pr[:, 0], pr[:, 1])), shape=(gg.n, gg.n))
    y = task.y

    def fit(tr, te):
        lab = np.flatnonzero(tr & pd.notna(y) & ok)
        prior = _prior(y[tr & pd.notna(y)], classes)
        tei = np.flatnonzero(te)
        P = np.tile(prior, (len(tei), 1))
        if len(lab) < k:
            return P
        S = En[tei] @ En[lab].T
        if H is not None:
            S[H[tei][:, lab].toarray()] = -np.inf
        S[~ok[tei]] = -np.inf
        top = np.argsort(-S, axis=1)[:, :k]
        Y = np.zeros((len(lab), len(classes)))
        for j, c in enumerate(classes):
            Y[y[lab] == c, j] = 1
        for r_ in range(len(tei)):
            s_ = S[r_, top[r_]]
            m = np.isfinite(s_)
            if not ok[tei[r_]] or not m.any():
                continue
            w = np.clip(s_[m], 0, None) + 1e-6
            P[r_] = (w[:, None] * Y[top[r_][m]]).sum(axis=0) / w.sum()
        return P
    return fit


def nogo_negatives(gg: G.GeneGraph, task: G.Task) -> np.ndarray:
    """NoGO-style negatives for a positive-unlabelled label (Youngs et al. 2014): unlabelled genes that are
    annotated with something else (a GO process, a named product or a paper) rather than every unlabelled
    gene -- a gene nobody has looked at is not evidence of anything."""
    st = gg.study
    annotated = ((st["n_go_annotations"] > 0) | (st["named_product"] > 0) | (st["n_publications"] > 0)).to_numpy()
    return annotated & (task.y != task.positive)


def nogo_fit(gg: G.GeneGraph, task: G.Task, classes, seed: int):
    """Logistic regression on positives against NoGO-style negatives only (`nogo_negatives`)."""
    from . import methods as MT
    X = _design(gg, task.cols)
    neg = nogo_negatives(gg, task)
    yy = np.where(task.y == task.positive, task.positive, np.where(neg, classes[0], None)).astype(object)
    return lambda tr, te: MT.logistic_proba(X, yy, tr, te, classes, seed=seed)


def confirmed_negative_scores(gg: G.GeneGraph, table_dirs, labels=("effect on host", "host-facing (papers)",
                              "GO: interaction with host"), truth: str = "host-facing (evidence-backed negatives)",
                              split: str = "held-out") -> pd.DataFrame:
    """Scores of positive-unlabelled host-facing predictions against CONFIRMED negatives: each method's
    held-out predictions for a PU label, read on the held-out genes the evidence-backed label calls (its
    positives against its curated / hyperLOPIT-internal negatives). method, label, seed, genes, auprc, chance."""
    idx = pd.concat([read_preds(d) for d in ([table_dirs] if isinstance(table_dirs, str) else table_dirs)])
    T = np.asarray(gg.labels[truth].y, object)
    pos = gg.labels[truth].positive
    rows = []
    for (m, lab, seed), g in idx[(idx["split"] == split) & idx["label"].isin(labels)].groupby(
            ["method", "label", "seed"]):
        for p in g["path"]:
            r = pickle.load(open(p, "rb"))
            keep = pd.notna(T[r["test_idx"]])
            if keep.sum() < 10:
                continue
            truth_y = T[r["test_idx"]][keep] == pos
            P = r["P"][keep][:, -1]
            from sklearn.metrics import average_precision_score
            rows.append({"method": m, "label": lab, "seed": seed, "genes": int(keep.sum()),
                         "positives": int(truth_y.sum()),
                         "auprc": float(average_precision_score(truth_y, P)) if 0 < truth_y.sum() < len(truth_y)
                         else np.nan, "chance": float(truth_y.mean())})
    return pd.DataFrame(rows)


TAGM_CSV = os.path.join(G.DEFAULT_OUT, "tagm", "tagm_posteriors.csv")
#: labels the localisation module is scored on: places not read from the hyperLOPIT markers themselves
LOCALISATION_LABELS = ("compartment (papers)", "hyperLOPIT niche (copied by orthology)", "host-facing (papers)")


def tagm_view(gg: G.GeneGraph, path: str = TAGM_CSV) -> np.ndarray:
    """The hyperLOPIT view as TAGM-MCMC posteriors (Barylyuk 2020, as published; 26 niches + outlier) per
    gene; genes not in the map, and every hyperLOPIT MARKER gene, are NaN -- markers are kept out of the
    features (literature review item 6), so a marker's own label never reaches a model through its profile."""
    if "tagm" not in _HOMOLOGS:
        t = pd.read_csv(path)
        cols = [c for c in t.columns if c.startswith("tagm:")] + ["outlier"]
        t = t[t["marker"].astype(str) == "unknown"].set_index("protein")[cols]
        _HOMOLOGS["tagm"] = t.reindex(pd.Index(gg.ids).astype(str)).to_numpy(float)
    return _HOMOLOGS["tagm"]


def knn_tl(gg: G.GeneGraph, task: G.Task, classes, seed: int, k: int = 15, grid=(0.0, 0.25, 0.5, 0.75, 1.0)):
    """Breckels et al. 2016 kNN transfer learning: votes of the k nearest training genes in the PRIMARY data
    (TAGM posteriors) and in the AUXILIARY data (every other feature view, per-view components), mixed per
    class as theta_c * primary + (1 - theta_c) * auxiliary; theta chosen per class by coordinate ascent on
    macro-F1 over inner folds of gene families inside the training genes. Genes without hyperLOPIT data
    use the auxiliary votes alone."""
    from . import methods as MT
    Tg = tagm_view(gg)
    A = _design(gg, task.cols)
    from sklearn.decomposition import PCA
    from sklearn.impute import SimpleImputer
    Aa = PCA(n_components=50, random_state=seed).fit_transform(
        SimpleImputer(strategy="median", keep_empty_features=True).fit_transform(A))
    has_p = ~np.isnan(Tg).any(axis=1)
    y = task.y

    def votes(tr, te):
        Vp = MT.knn_votes(Tg, y, tr & has_p, te, classes, k=k)
        Va = MT.knn_votes(Aa, y, tr, te, classes, k=k)
        return Vp, Va, has_p[te]

    def mix(Vp, Va, hp, theta):
        P = np.where(hp[:, None], theta[None, :] * Vp + (1 - theta[None, :]) * Va, Va)
        return P / np.maximum(P.sum(axis=1, keepdims=True), 1e-12)

    def macro_f1(P, yt):
        pred = np.array(classes, object)[P.argmax(axis=1)]
        f = []
        for c in classes:
            tp = ((pred == c) & (yt == c)).sum()
            d = (pred == c).sum() + (yt == c).sum()
            f.append(2 * tp / d if d else 0.0)
        return float(np.mean(f))

    def fit(tr, te):
        inner = _fam_folds(gg.fam, 3, 3000 + seed)
        tri = np.flatnonzero(tr & pd.notna(y))
        parts = []
        for f in range(3):
            m_te = np.zeros(len(y), bool)
            m_te[tri[inner[tri] == f]] = True
            parts.append(votes(tr & ~m_te, m_te) + (y[m_te],))
        theta = np.full(len(classes), 0.5)
        for _round in range(2):
            for j in range(len(classes)):
                best, bt = -1, theta[j]
                for v in grid:
                    th = theta.copy()
                    th[j] = v
                    sc = np.mean([macro_f1(mix(Vp, Va, hp, th), yt) for Vp, Va, hp, yt in parts])
                    if sc > best:
                        best, bt = sc, v
                theta[j] = bt
        Vp, Va, hp = votes(tr, te)
        return mix(Vp, Va, hp, theta)
    return fit


REVIEW_METHODS = ("tagm_only", "tagm_lr", "knn_tl", "logreg_nogo", "esm_knn", "esm_knn_h20", "bias:study", "bias:degree", "bias:all", "logreg_noind", "ind_only", "lr_adj", "lr_adj_feat",
                  "lr_cs", "late")


def run_method(gg: G.GeneGraph, task: G.Task, method: str, seed: int = 0) -> dict:
    """One learner on one task -> {"oof", "P", "classes", "train_idx", "test_idx"}."""
    esm = gg.view_mask(G.ESM_STRUCTURE_VIEWS)
    if method == "infer":
        r = infer(gg, task, seed=seed)
    elif method in ("hgb", "logreg", "xgb"):
        r = tabular(gg, task, method, seed=seed)
    elif method in ("esm_hgb", "esm_logreg"):
        r = tabular(gg, task, method.split("_")[1], cols=esm, seed=seed)
    elif method in REVIEW_METHODS or method == "tabpfn":
        r = review_arm(gg, task, method, seed)
        if not r:
            return {}
    elif method == "lp:union":
        r = label_propagation(gg, task, task.layers, EL.WEIGHT, seed=seed)
    elif method.startswith("lp:"):
        layer = method[3:]
        if layer not in task.layers:
            return {}
        r = label_propagation(gg, task, [layer], seed=seed)
    else:
        raise KeyError(method)
    r["train_idx"] = np.flatnonzero(task.train & pd.notna(task.y))
    r["test_idx"] = np.flatnonzero(task.test & pd.notna(task.y))
    return r


# ============================================================================================ scoring
def ece(conf, right, bins: int = BINS) -> float:
    """Expected calibration error: share-weighted |mean confidence - observed rate| over equal-width bins."""
    conf, right = np.asarray(conf, float), np.asarray(right, float)
    if not len(conf):
        return np.nan
    edges = np.linspace(0, 1, bins + 1)
    k = np.clip(np.digitize(conf, edges[1:-1]), 0, bins - 1)
    e = 0.0
    for b in range(bins):
        m = k == b
        if m.any():
            e += m.mean() * abs(conf[m].mean() - right[m].mean())
    return float(e)


def auprc(P, y, classes, kind) -> float:
    """Binary: average precision of the positive class. Categorical: mean over classes present in `y`."""
    from sklearn.metrics import average_precision_score
    if kind == "binary":
        t = y == classes[-1]
        return float(average_precision_score(t, P[:, -1])) if t.any() and (~t).any() else np.nan
    aps = [average_precision_score(y == c, P[:, j]) for j, c in enumerate(classes) if (y == c).any()]
    return float(np.mean(aps)) if aps else np.nan


def chance_auprc(y, classes, kind) -> float:
    """AUPRC of a random ranking: the positive share (binary) or the mean class share present."""
    if kind == "binary":
        return float((y == classes[-1]).mean())
    sh = [(y == c).mean() for c in classes if (y == c).any()]
    return float(np.mean(sh)) if sh else np.nan


def certainty(r: dict, y_train, kind) -> tuple:
    """(confidence of each test call, call index) after the isotonic map fitted on out-of-fold predictions.
    A result that carries its own calibrated probabilities (`calibrated=True`) is used as it is."""
    from sklearn.isotonic import IsotonicRegression
    classes, P, oof = r["classes"], r["P"], r["oof"]
    if r.get("cert") is not None:                 # its own certainty (graph model v2: isotonic per head)
        call = np.full(len(P), len(classes) - 1) if kind == "binary" else P.argmax(axis=1)
        return np.asarray(r["cert"], float), call
    if kind == "binary":
        raw, call = P[:, -1], np.full(len(P), len(classes) - 1)
        if r.get("calibrated"):
            return raw, call
        ok = ~np.isnan(oof).any(axis=1)
        iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1)
        iso.fit(oof[ok, -1], (y_train[ok] == classes[-1]).astype(float))
        return iso.predict(raw), call
    call = P.argmax(axis=1)
    raw = P.max(axis=1) / np.maximum(P.sum(axis=1), 1e-12)
    if r.get("calibrated"):
        return raw, call
    ok = ~np.isnan(oof).any(axis=1)
    c_tr = oof[ok].max(axis=1) / np.maximum(oof[ok].sum(axis=1), 1e-12)
    right = np.array(classes, object)[oof[ok].argmax(axis=1)] == y_train[ok]
    iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(c_tr, right.astype(float))
    return iso.predict(raw), call


def _align(P, have, classes) -> np.ndarray:
    out = np.zeros((len(P), len(classes)))
    for j, c in enumerate(have):
        if c in classes:
            out[:, classes.index(c)] = P[:, j]
    return out


def score_one(parts: list, y: np.ndarray, kind: str) -> dict:
    """Metrics of one (method, split, label, seed) over its parts (the five family folds are pooled)."""
    classes = parts[0]["classes"]
    Ps, ys, confs, rights = [], [], [], []
    for r in parts:
        yt = y[r["test_idx"]]
        conf, call = certainty(r, y[r["train_idx"]], kind)
        Ps.append(_align(r["P"], r["classes"], classes))
        ys.append(yt)
        confs.append(conf)
        rights.append(np.array(r["classes"], object)[call] == yt)
    P, yt, conf, right = np.vstack(Ps), np.concatenate(ys), np.concatenate(confs), np.concatenate(rights)
    sure = conf >= CERTAIN
    return {"auprc": auprc(P, yt, classes, kind), "chance": chance_auprc(yt, classes, kind),
            "ece": ece(conf, right), "n_test": int(len(yt)),
            "n_certain": int(sure.sum()), "coverage_at_0.8": float(sure.mean()) if len(yt) else np.nan,
            "error_at_0.8": float(1 - right[sure].mean()) if sure.any() else np.nan,
            "positives": int((yt == classes[-1]).sum()) if kind == "binary" else np.nan}


# ============================================================================================ storage
def task_key(method: str, task: G.Task, fold=None, seed: int = 0) -> str:
    s = f"{method}|{task.split}|{task.label}|{'' if fold is None else fold}|{seed}"
    return "".join(ch if ch.isalnum() else "_" for ch in s)[:200]


def family_tasks(task: G.Task) -> list:
    """The five outer folds of a `family` task as held-out style tasks (fold number, task)."""
    out = []
    for f in sorted(set(task.fold[task.fold >= 0])):
        te = task.test & (task.fold == f)
        tr = task.train & (task.fold != f) & (task.fold >= 0)
        out.append((f, G.Task(task.split, task.label, task.y, task.kind, tr, te, task.cols, task.layers, task.pu,
                              task.positive, None, task.type)))
    return out


def run_all(gg: G.GeneGraph, out: str, tasks: list, methods, log=print, seed: int = 0) -> None:
    """Every method on every task; one pickle per (method, task, fold); skips what exists (resumable)."""
    os.makedirs(os.path.join(out, "preds"), exist_ok=True)
    for task in tasks:
        parts = family_tasks(task) if task.split == "family" else [(None, task)]
        for m in methods:
            for f, t in parts:
                p = os.path.join(out, "preds", task_key(m, task, f, seed) + ".pkl")
                if os.path.exists(p):
                    continue
                r = run_method(gg, t, m, seed=seed)
                if not r:
                    continue
                r.update({"method": m, "split": task.split, "label": task.label, "fold": f, "seed": seed,
                          "kind": task.kind, "type": task.type})
                with open(p + ".tmp", "wb") as fh:
                    pickle.dump(r, fh, protocol=4)
                os.replace(p + ".tmp", p)
            log(f"{m} | {task.split} | {task.label}: done")


def read_preds(out: str) -> pd.DataFrame:
    """Index of every stored prediction (method, split, label, fold, seed, path)."""
    rows = []
    d = os.path.join(out, "preds")
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if f.endswith(".pkl"):
            r = pickle.load(open(os.path.join(d, f), "rb"))
            rows.append({k: r.get(k) for k in ("method", "split", "label", "fold", "seed", "kind", "type")}
                        | {"path": os.path.join(d, f)})
    return pd.DataFrame(rows)


def score_table(gg: G.GeneGraph, dirs, label_y: dict | None = None) -> pd.DataFrame:
    """One row per (method, split, label, seed): the metrics of `score_one`. `dirs`: prediction folders."""
    label_y = dict(label_y or {})
    for n, (y, _tr, _te) in G.dated_forward(gg).items():
        label_y.setdefault(n, y)
    idx = pd.concat([read_preds(d) for d in ([dirs] if isinstance(dirs, str) else dirs)], ignore_index=True)
    rows = []
    for (m, s, lab, seed), g in idx.groupby(["method", "split", "label", "seed"], dropna=False):
        if s == "family" and g["fold"].nunique() < FAMILY_FOLDS:
            continue                    # a seed still running: scoring some folds would mix in partial results
        parts = [pickle.load(open(p, "rb")) for p in g["path"]]
        y = label_y.get(lab, gg.labels[lab].y if lab in gg.labels else None)
        if s == "shuffled":
            y = gg.labels[lab].y            # scored against the real labels of the held-out genes
        res = score_one(parts, np.asarray(y, object), parts[0]["kind"])
        rows.append({"method": m, "split": s, "label": lab, "seed": seed, "type": parts[0]["type"],
                     "group": gg.labels[lab].group if lab in gg.labels else "direct", **res})
    return pd.DataFrame(rows)


def kept(table: pd.DataFrame, method: str, incumbent: str = "infer") -> pd.DataFrame:
    """Labels where `method` beats Infer and the shuffled floor beyond its seed spread.

    The rule (Einar, item 136): kept only where the WORST seed's AUPRC is above the incumbent's AUPRC (its
    mean over its seeds) and
    above the best shuffled-label AUPRC of the same method, on every split the label is scored on (the
    family split and the held-out genes; the dated-forward test for the dated labels).
    """
    rows = []
    for lab, g in table[table["method"] == method].groupby("label"):
        # the incumbent's AUPRC: its mean over the seeds it has (Infer varies only through its inner folds)
        inc_t = table[(table["method"] == incumbent) & (table["label"] == lab)]
        inc = inc_t.groupby("split")["auprc"].mean()
        inc_n = inc_t.groupby("split")["seed"].nunique()
        floor = g[g["split"] == "shuffled"]["auprc"].max()
        r = {"label": lab}
        ok, checked = True, 0
        for s in ("family", "held-out", "dated-forward"):
            v = g[g["split"] == s]["auprc"]
            if not len(v):
                continue
            r[f"{s}: worst seed"] = v.min()
            r[f"{s}: mean"] = v.mean()
            r[f"{s}: sd"] = v.std(ddof=1) if len(v) > 1 else np.nan
            r[f"{s}: {incumbent}"] = inc.get(s, np.nan)
            r[f"{s}: {incumbent} seeds"] = int(inc_n.get(s, 0))
            # every split the label is scored on counts; the dated labels have no shuffled arm, their
            # floor is chance (no learner can be below a random ranking on average)
            ok &= bool(v.min() > inc.get(s, np.inf) and v.min() > (floor if np.isfinite(floor) else -1))
            checked += 1
        r["shuffled floor"] = floor
        r["kept"] = ok and checked > 0
        rows.append(r)
    return pd.DataFrame(rows)


# ============================================================================================ summaries
def headline(table: pd.DataFrame, methods=None, splits=("family", "held-out", "dated-forward", "shuffled")) -> pd.DataFrame:
    """Mean over seeds (and sd) of every metric per (method, split, label): the baseline table."""
    t = table if methods is None else table[table["method"].isin(methods)]
    t = t[t["split"].isin(splits)]
    keys = ["method", "split", "label", "type", "group"]
    m = t.groupby(keys)[["auprc", "chance", "ece", "coverage_at_0.8", "error_at_0.8", "n_test"]].mean()
    sd = t.groupby(keys)["auprc"].std(ddof=1).rename("auprc_sd")
    n = t.groupby(keys)["seed"].nunique().rename("seeds")
    return m.join(sd).join(n).reset_index()


def by_type(table: pd.DataFrame) -> pd.DataFrame:
    """Per (method, split, label type): mean AUPRC, mean AUPRC above chance, ECE, error and coverage at 0.8."""
    h = headline(table)
    h["auprc_above_chance"] = h["auprc"] - h["chance"]
    return (h.groupby(["method", "split", "type"])[["auprc", "auprc_above_chance", "ece", "error_at_0.8",
                                                    "coverage_at_0.8"]].mean().reset_index())


def ablations(table: pd.DataFrame, reference: str = "gt", split: str = "held-out") -> pd.DataFrame:
    """Change in AUPRC per label when one edge layer, one feature view or every edge is removed, against the
    full model with the same seeds: one row per (ablation, label, seed); `delta` < 0 = the part helped."""
    ref = table[(table["method"] == reference) & (table["split"] == split)].set_index(["label", "seed"])["auprc"]
    rows = []
    for m, g in table[table["method"].str.startswith(reference + "-") & (table["split"] == split)].groupby("method"):
        for _, r in g.iterrows():
            base = ref.get((r["label"], r["seed"]), np.nan)
            rows.append({"ablation": m[len(reference) + 1:], "label": r["label"], "type": r["type"],
                         "seed": r["seed"], "auprc": r["auprc"], "full": base, "delta": r["auprc"] - base})
    return pd.DataFrame(rows, columns=["ablation", "label", "type", "seed", "auprc", "full", "delta"])


# ============================================================================================ stacking
def pooled(run: str, method: str, split: str, label: str, idx: pd.DataFrame | None = None):
    """(gene indices, P averaged over seeds, classes, fold of each gene) of one method on one split."""
    idx = read_preds(run) if idx is None else idx
    g = idx[(idx["method"] == method) & (idx["split"] == split) & (idx["label"] == label)]
    if g.empty:
        return None
    acc, classes, fold = {}, None, {}
    for p in g["path"]:
        r = pickle.load(open(p, "rb"))
        classes = classes or r["classes"]
        P = _align(r["P"], r["classes"], classes)
        for i, gi in enumerate(r["test_idx"]):
            acc.setdefault(gi, []).append(P[i])
            fold[gi] = -1 if r.get("fold") is None or (isinstance(r.get("fold"), float) and np.isnan(r["fold"])) \
                else int(r["fold"])
    genes = np.array(sorted(acc))
    return genes, np.stack([np.mean(acc[i], axis=0) for i in genes]), classes, np.array([fold[i] for i in genes])


def stack_check(gg: G.GeneGraph, run: str, label: str, parts=("infer", "gt", "hgb", "logreg"),
                idx: pd.DataFrame | None = None) -> dict:
    """Does stacking add, and does EVERY part add? Logistic stacker on the parts' family-split predictions
    (trained on four folds, scored on the fifth). A part adds when the stack without it scores lower.
    When all parts add, the stacker trained on every family prediction is applied to the held-out genes."""
    from sklearn.linear_model import LogisticRegression
    idx = read_preds(run) if idx is None else idx
    lab = gg.labels[label]
    fam = {m: pooled(run, m, "family", label, idx) for m in parts}
    held = {m: pooled(run, m, "held-out", label, idx) for m in parts}
    if any(v is None for v in list(fam.values()) + list(held.values())):
        return {"label": label, "stack": "parts missing"}
    genes = set.intersection(*[set(v[0]) for v in fam.values()])
    genes = np.array(sorted(genes))
    classes = fam[parts[0]][2]

    def Z(src, ms, gs):
        cols = []
        for m in ms:
            gm, P, cl, _f = src[m]
            pos = {g: i for i, g in enumerate(gm)}
            cols.append(_align(P[[pos[g] for g in gs]], cl, classes))
        return np.hstack(cols)

    y = np.asarray(lab.y, object)
    folds = fam[parts[0]][3][np.searchsorted(fam[parts[0]][0], genes)]
    kind = lab.kind

    def oof_auprc(ms):
        X = Z(fam, ms, genes)
        P = np.zeros((len(genes), len(classes)))
        for f in np.unique(folds):
            tr, te = folds != f, folds == f
            m = LogisticRegression(C=0.5, class_weight="balanced", max_iter=3000).fit(X[tr], y[genes[tr]])
            P[te] = _align(m.predict_proba(X[te]), list(m.classes_), classes)
        return auprc(P, y[genes], classes, kind)

    full = oof_auprc(parts)
    alone = {m: auprc(Z(fam, [m], genes), y[genes], classes, kind) for m in parts}
    without = {m: oof_auprc([p for p in parts if p != m]) for m in parts}
    every_part_adds = all(full > without[m] for m in parts) and full > max(alone.values())
    out = {"label": label, "family: stack": full, **{f"family: {m} alone": v for m, v in alone.items()},
           **{f"family: stack without {m}": v for m, v in without.items()}, "every part adds": every_part_adds}
    if every_part_adds:
        hg = np.array(sorted(set.intersection(*[set(v[0]) for v in held.values()])))
        m = LogisticRegression(C=0.5, class_weight="balanced", max_iter=3000).fit(Z(fam, parts, genes), y[genes])
        P = _align(m.predict_proba(Z(held, parts, hg)), list(m.classes_), classes)
        out["held-out: stack"] = auprc(P, y[hg], classes, kind)
    return out


# ============================================================================================ the logistic arm
#: certainty bands, as Infer's label predictions bin them (`label_predictions.BANDS`)
BANDS = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0001)
LOGISTIC_SOURCE = "classifier (logistic)"


def certainty_bins(gg: G.GeneGraph, run: str, method: str = "logreg", split: str = "held-out",
                   labels=None, idx: pd.DataFrame | None = None) -> pd.DataFrame:
    """How often a method's calls were right per certainty band, on one split, pooled over seeds:
    label, band, low, high, calls, right, rate. This is the "how often such calls are right" number the
    page shows beside each call of the logistic arm."""
    idx = read_preds(run) if idx is None else idx
    g = idx[(idx["method"] == method) & (idx["split"] == split)]
    if labels is not None:
        g = g[g["label"].isin(labels)]
    rows = []
    for lab, gl in g.groupby("label"):
        y = np.asarray(gg.labels[lab].y, object)
        conf, right = [], []
        for p in gl["path"]:
            r = pickle.load(open(p, "rb"))
            c, call = certainty(r, y[r["train_idx"]], r["kind"])
            conf.append(c)
            right.append(np.array(r["classes"], object)[call] == y[r["test_idx"]])
        conf, right = np.concatenate(conf), np.concatenate(right)
        for lo, hi in zip(BANDS[:-1], BANDS[1:]):
            m = (conf >= lo) & (conf < hi)
            rows.append({"label": lab, "band": f"{lo:.1f}-{min(hi, 1):.1f}", "low": lo, "high": min(hi, 1.0),
                         "calls": int(m.sum()), "right": int(right[m].sum()),
                         "rate": float(right[m].mean()) if m.any() else np.nan})
    return pd.DataFrame(rows)


def logistic_calls(gg: G.GeneGraph, label: str, folds: int = 5, seed: int = 0) -> pd.DataFrame:
    """The logistic arm's call for EVERY gene on one label: trained on every labelled gene (its own circular
    columns left out, `gene_graph_dataset.allowed`), labelled genes predicted out of fold (gene families kept
    whole), certainty = isotonic map of out-of-fold confidence to being right (Infer's rule).
    Returns gene, label, predicted, certainty, known, source. Binary labels: the call is the positive class
    and the certainty the calibrated chance the gene is positive."""
    from sklearn.isotonic import IsotonicRegression

    from . import methods as MT
    lab = gg.labels[label]
    cols, _layers = G.allowed(gg, label)
    X = _design(gg, cols)
    y = np.asarray(lab.y, object)
    known = pd.notna(y)
    task = G.Task("all", label, y, lab.kind, known, ~known, cols, [], lab.pu, lab.positive, None, lab.type)
    classes = classes_of(task)
    pu = lab.positive if (lab.kind == "binary" and lab.pu) else None
    fold = np.where(known, _family_folds(gg, folds, 136 + seed), -1)
    P = np.zeros((gg.n, len(classes)))
    for f in range(folds):
        te = fold == f
        if te.any():
            P[te] = MT.logistic_proba(X, y, known & ~te, te, classes, seed=seed, pu_positive=pu)
    if (~known).any():
        P[~known] = MT.logistic_proba(X, y, known, ~known, classes, seed=seed, pu_positive=pu)
    if lab.kind == "binary":
        conf = P[:, -1]
        truth = (y[known] == classes[-1]).astype(float)
        pred = np.full(gg.n, classes[-1], object)
    else:
        conf = P.max(axis=1) / np.maximum(P.sum(axis=1), 1e-12)
        pred = np.array(classes, object)[P.argmax(axis=1)]
        truth = (pred[known] == y[known]).astype(float)
    iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(conf[known], truth)
    return pd.DataFrame({"gene": gg.ids, "label": label, "predicted": pred, "certainty": iso.predict(conf),
                         "known": y, "source": LOGISTIC_SOURCE})


def _family_folds(gg: G.GeneGraph, n: int, seed: int) -> np.ndarray:
    from . import infer_benchmark as IB
    return IB.family_folds(gg.fam, n, seed)


# ============================================================================================ nested stacking
#: the base methods of the combined model (ledger 136, Einar 2026-12-11)
STACK_BASES = ("infer", "logreg", "xgb", "hgb", "lp:union", "esm_logreg", "gt2s")
STACK_METHODS = ("stack_avg", "stack_nn", "stack_gate")
STACK_L2 = 1e-2


def missing_views(gg: G.GeneGraph) -> np.ndarray:
    """Per gene, how many feature views it has no measurement in (the gating input)."""
    out = np.zeros(gg.n, int)
    for v in pd.unique(gg.col_view):
        out += np.isnan(gg.X[:, gg.col_view == v]).all(axis=1)
    return out


def _logp(P):
    P = np.clip(np.asarray(P, float), 1e-6, 1.0)
    return np.log(P / P.sum(axis=1, keepdims=True))


def _fit_loglinear(Ls: list, yi: np.ndarray, groups: np.ndarray | None = None, l2: float = STACK_L2):
    """Non-negative log-linear pooling: z_c = sum_m w_m(group) log P_m,c + b_c, softmax; w >= 0, L2 on w.
    Returns (W groups x methods, b)."""
    from scipy.optimize import minimize
    M, (n, C) = len(Ls), Ls[0].shape
    L = np.stack(Ls, 0)                                          # M x n x C
    g = np.zeros(n, int) if groups is None else groups
    G_ = int(g.max()) + 1

    def unpack(th):
        return th[:G_ * M].reshape(G_, M), th[G_ * M:]

    def f(th):
        W, b = unpack(th)
        Wg = W[g]                                                # n x M
        z = np.einsum("nm,mnc->nc", Wg, L) + b
        z -= z.max(axis=1, keepdims=True)
        lse = np.log(np.exp(z).sum(axis=1))
        nll = -(z[np.arange(n), yi] - lse).mean()
        p = np.exp(z - lse[:, None])
        d = p.copy()
        d[np.arange(n), yi] -= 1
        d /= n
        gW = np.zeros((G_, M))
        gm = np.einsum("nc,mnc->nm", d, L)
        for k in range(G_):
            gW[k] = gm[g == k].sum(axis=0)
        gW += 2 * l2 * W
        return nll + l2 * (W ** 2).sum(), np.r_[gW.ravel(), d.sum(axis=0)]

    th0 = np.r_[np.full(G_ * M, 1.0 / M), np.zeros(C)]
    bounds = [(0, None)] * (G_ * M) + [(None, None)] * C
    res = minimize(f, th0, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": 500})
    return unpack(res.x)


def _apply_loglinear(Ls, W, b, groups=None):
    L = np.stack(Ls, 0)
    g = np.zeros(L.shape[1], int) if groups is None else groups
    z = np.einsum("nm,mnc->nc", W[g], L) + b
    z -= z.max(axis=1, keepdims=True)
    P = np.exp(z)
    return P / P.sum(axis=1, keepdims=True)


def _avg_weights(oofs: list, y_tr, classes, kind) -> np.ndarray:
    w = np.array([max(0.0, auprc(P, y_tr, classes, kind) - chance_auprc(y_tr, classes, kind)) for P in oofs])
    w = np.nan_to_num(w)
    return w / w.sum() if w.sum() > 0 else np.full(len(oofs), 1.0 / len(oofs))


def stack_one(parts: dict, y: np.ndarray, kind: str, fam: np.ndarray, missing: np.ndarray, seed: int = 0) -> dict:
    """The three combiners on one task from the base methods' out-of-fold predictions (`parts`: method ->
    stored result with "oof" over its training genes and "P" over its test genes, same genes for every method).
    Each combiner is fitted on the training genes' out-of-fold predictions only; its own out-of-fold output
    (inner folds of gene families) fits an isotonic certainty map, applied to the test genes.
    Returns {combiner: result in the benchmark format, with "weights" (method -> weight)}."""
    from sklearn.isotonic import IsotonicRegression
    methods = [m for m in STACK_BASES if m in parts]
    ref = parts[methods[0]]
    classes, tr, te = ref["classes"], ref["train_idx"], ref["test_idx"]
    oofs = [_align(np.nan_to_num(parts[m]["oof"], nan=1.0 / len(classes)), parts[m]["classes"], classes)
            for m in methods]
    tests = [_align(parts[m]["P"], parts[m]["classes"], classes) for m in methods]
    ytr = y[tr]
    yi = np.array([classes.index(v) if v in classes else -1 for v in ytr])
    ok = yi >= 0
    gate_cut = np.median(missing[tr])
    grp_tr = (missing[tr] > gate_cut).astype(int)
    grp_te = (missing[te] > gate_cut).astype(int)
    inner = np.array(_fam_folds(fam[tr], 3, 1000 + seed))

    def fit_apply(name, fit_idx, A_oofs, A_tests, g_fit, g_app):
        if name == "stack_avg":
            w = _avg_weights([P[fit_idx] for P in A_oofs], ytr[fit_idx], classes, kind)
            return sum(wi * P for wi, P in zip(w, A_tests)), {m: float(x) for m, x in zip(methods, w)}
        L_fit = [_logp(P[fit_idx]) for P in A_oofs]
        W, b = _fit_loglinear(L_fit, yi[fit_idx], g_fit[fit_idx] if name == "stack_gate" else None)
        P = _apply_loglinear([_logp(P) for P in A_tests], W, b, g_app if name == "stack_gate" else None)
        wts = {m: float(W[0, k]) for k, m in enumerate(methods)}
        if name == "stack_gate":
            wts.update({f"{m} (data-poor)": float(W[1, k]) for k, m in enumerate(methods)} if W.shape[0] > 1 else {})
        return P, wts

    out = {}
    for name in STACK_METHODS:
        # meta out-of-fold over the training genes, for the certainty map
        meta_oof = np.zeros((len(tr), len(classes)))
        for k in range(3):
            fit_idx = np.flatnonzero(ok & (inner != k))
            app = inner == k
            Pk, _w = fit_apply(name, fit_idx, oofs, [P[app] for P in oofs], grp_tr, grp_tr[app])
            meta_oof[app] = Pk
        P_te, wts = fit_apply(name, np.flatnonzero(ok), oofs, tests, grp_tr, grp_te)
        if kind == "binary":
            c_tr, r_tr, c_te = meta_oof[:, -1], (ytr == classes[-1]), P_te[:, -1]
        else:
            c_tr, c_te = meta_oof.max(axis=1), P_te.max(axis=1)
            r_tr = np.array(classes, object)[meta_oof.argmax(axis=1)] == ytr
        iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(c_tr[ok], r_tr[ok].astype(float))
        out[name] = {"oof": meta_oof, "P": P_te, "classes": classes, "train_idx": tr, "test_idx": te,
                     "cert": iso.predict(c_te), "weights": wts, "bases": methods}
    return out


def _fam_folds(fam: np.ndarray, n: int, seed: int) -> np.ndarray:
    from . import infer_benchmark as IB
    return IB.family_folds(np.asarray(fam, object), n, seed)


def run_stacks(gg: G.GeneGraph, out: str, log=print, require=STACK_BASES) -> int:
    """Every combiner on every (split, label, fold, seed) where all `require` base methods have predictions;
    resumable (skips stored results). Returns how many tasks were stacked."""
    idx = read_preds(out)
    idx = idx[idx["method"].isin(STACK_BASES)]
    missing = missing_views(gg)
    done = 0
    for (s, lab, fold, seed), g in idx.groupby(["split", "label", "fold", "seed"], dropna=False):
        if not set(require) <= set(g["method"]) or lab not in gg.labels and not str(lab).startswith("dated: "):
            continue
        fold_v = None if (fold is None or (isinstance(fold, float) and np.isnan(fold))) else int(fold)
        t = G.Task(s, lab, np.zeros(1), "", np.zeros(1, bool), np.zeros(1, bool), np.zeros(1, bool), [], False,
                   None)
        keys = {m: os.path.join(out, "preds", task_key(m, t, fold_v, int(seed)) + ".pkl") for m in STACK_METHODS}
        if all(os.path.exists(p) for p in keys.values()):
            continue
        parts = {m: pickle.load(open(p, "rb")) for m, p in zip(g["method"], g["path"])}
        kind = parts["logreg"]["kind"]
        if lab in gg.labels:
            y = np.asarray(gg.labels[lab].y, object)
            if s == "shuffled":
                y = G.shuffle_labels(y, gg.dev, 4242 + int(seed))
                y = np.where(gg.fin, gg.labels[lab].y, y)
        else:
            y = np.asarray(G.dated_forward(gg)[lab][0], object)
        res = stack_one(parts, y, kind, gg.fam, missing, int(seed))
        for m, r in res.items():
            r.update({"method": m, "split": s, "label": lab, "fold": fold_v, "seed": int(seed), "kind": kind,
                      "type": parts["logreg"]["type"]})
            with open(keys[m] + ".tmp", "wb") as fh:
                pickle.dump(r, fh, protocol=4)
            os.replace(keys[m] + ".tmp", keys[m])
        done += 1
    log(f"stacked {done} tasks")
    return done


def kept_vs_best(table: pd.DataFrame, method: str, bases=STACK_BASES) -> pd.DataFrame:
    """The combined model's rule: kept where its WORST seed beats the best single base method's MEAN on every
    split the label is scored on, and the shuffled floor. Names the best single method per split."""
    rows = []
    for lab, g in table[table["method"] == method].groupby("label"):
        b = table[table["method"].isin(bases) & (table["label"] == lab)]
        floor = g[g["split"] == "shuffled"]["auprc"].max()
        r, ok, checked = {"label": lab, "shuffled floor": floor}, True, 0
        for s in ("family", "held-out", "dated-forward"):
            v = g[g["split"] == s]["auprc"]
            bm = b[b["split"] == s].groupby("method")["auprc"].mean()
            if not len(v) or not len(bm):
                continue
            r[f"{s}: stack worst seed"], r[f"{s}: stack mean"] = v.min(), v.mean()
            r[f"{s}: best single"], r[f"{s}: best single mean"] = bm.idxmax(), bm.max()
            ok &= bool(v.min() > bm.max() and v.min() > (floor if np.isfinite(floor) else -1))
            checked += 1
        r["kept"] = ok and checked > 0
        rows.append(r)
    return pd.DataFrame(rows)


def stack_weights(out: str, method: str = "stack_nn", split: str = "held-out") -> pd.DataFrame:
    """Mean meta weight of every base method per label (over seeds) for one combiner and split."""
    idx = read_preds(out)
    g = idx[(idx["method"] == method) & (idx["split"] == split)]
    rows = []
    for _i, r in g.iterrows():
        w = pickle.load(open(r["path"], "rb")).get("weights", {})
        rows += [{"label": r["label"], "seed": r["seed"], "base": k, "weight": v} for k, v in w.items()]
    t = pd.DataFrame(rows)
    return t.groupby(["label", "base"])["weight"].mean().unstack("base") if len(t) else t


# ============================================================================================ item 11: gene map
def mofa_factors(gg: G.GeneGraph, factors: int = 15, seed: int = 0) -> np.ndarray:
    """MOFA+ (Argelaguet et al. 2020; mofapy2) on the feature views as separate views, genes as samples:
    a missing view (or value) is left missing, never imputed. Returns genes x factors."""
    from mofapy2.run.entry_point import entry_point
    views = [v for v in pd.unique(gg.col_view)]
    data = [[np.asarray(gg.X[:, gg.col_view == v], float)] for v in views]
    ent = entry_point()
    ent.set_data_options(scale_views=True)
    ent.set_data_matrix(data, views_names=[str(v) for v in views], groups_names=["genes"])
    ent.set_model_options(factors=factors)
    ent.set_train_options(convergence_mode="medium", seed=seed, verbose=False, quiet=True)
    ent.build()
    ent.run()
    return np.asarray(ent.model.nodes["Z"].getExpectation(), float)


def map_partitions(gg: G.GeneGraph, E_mofa: np.ndarray, seeds=(0, 1, 2, 3, 4)) -> pd.DataFrame:
    """Unsupervised gene map from (a) the imputed, weighted, whitened embedding the map uses (cluster_all.embed
    on the same blocks, Infer's view weights) and (b) MOFA+ factors with missing views left missing; each
    clustered by the same consensus Leiden (cluster_all.consensus_partition). Scored by label recovery
    (infer_benchmark.score_partition: clusters named on development genes, F1 on held-out genes) per seed."""
    from . import cluster_all as CA
    from . import infer_benchmark as IB
    blocks = {f"view:{v}": gg.X[:, gg.col_view == v].astype(np.float32) for v in pd.unique(gg.col_view)}
    blocks = {k: b for k, b in blocks.items() if (~np.isnan(b).any(axis=1)).sum() >= CA.MIN_GENES}
    w = {k: float(gg.curated_weights.get(k.split(":", 1)[1], 0.0)) or 1.0 for k in blocks}
    E_imp, rows = CA.embed(blocks, w)
    labels = {n: (gg.labels[n].y, gg.labels[n].kind) for n in G.training_labels(gg)}
    out = []
    for name, (E, r) in (("imputed embedding (current map)", (E_imp, rows)),
                         ("MOFA+ factors (missing left missing)", (E_mofa, np.arange(gg.n)))):
        for seed in seeds:
            part = CA.consensus_partition(np.asarray(E, float), seed=seed)[0]   # (partition, confidence, cohesion)
            full = np.full(gg.n, -1)
            full[r] = part
            mean_f1, per, largest = IB.score_partition(full, labels, gg.dev, gg.fin)
            out.append({"map": name, "seed": seed, "mean recovery F1": mean_f1, "largest cluster share": largest,
                        "clusters": int(len(set(full[full >= 0]))), "genes clustered": int((full >= 0).sum()),
                        **{f"F1: {k}": v for k, v in per.items()}})
    return pd.DataFrame(out)


# ============================================================================================ review summary
BIAS_CONTROLS = ("bias:study", "bias:degree", "bias:all")


def gain_table(table: pd.DataFrame, labels=None, splits=("family", "held-out", "study-holdout")) -> pd.DataFrame:
    """Per method, label and split: mean AUPRC over seeds, the gain over the best study-bias control
    (Gillis & Pavlidis 2011) and over the shuffled floor (the method's own shuffled run, else the best
    shuffled run of any method for that label). The 'report every method as gain over the controls' table."""
    t = table if labels is None else table[table["label"].isin(labels)]
    m = t[t["split"].isin(splits)].groupby(["method", "label", "split"])["auprc"].mean().rename("auprc")
    ctrl = t[t["method"].isin(BIAS_CONTROLS) & t["split"].isin(splits)].groupby(
        ["label", "split", "method"])["auprc"].mean().groupby(["label", "split"]).max().rename("control")
    sh = t[t["split"] == "shuffled"].groupby(["method", "label"])["auprc"].mean().rename("floor")
    sh_any = t[t["split"] == "shuffled"].groupby("label")["auprc"].max()
    out = m.reset_index().join(ctrl, on=["label", "split"]).join(sh, on=["method", "label"])
    out["floor"] = out["floor"].fillna(out["label"].map(sh_any))
    out["gain over controls"] = out["auprc"] - out["control"]
    out["gain over floor"] = out["auprc"] - out["floor"]
    return out


def method_summary(table: pd.DataFrame, labels, splits=("family", "held-out", "study-holdout")) -> pd.DataFrame:
    """Per method and split, over the given labels: mean AUPRC, mean gain over the study-bias controls and
    over the floor, and the number of labels where the method beats the controls."""
    g = gain_table(table, labels, splits)
    return g.groupby(["method", "split"]).agg(labels=("label", "nunique"), auprc=("auprc", "mean"),
                                               gain_controls=("gain over controls", "mean"),
                                               beats_controls=("gain over controls", lambda x: int((x > 0).sum())),
                                               gain_floor=("gain over floor", "mean")).reset_index()
