#!/usr/bin/env python3
"""Ways of answering a question template other than clustering a UMAP, judged by the same control.

Instruction 47. Until now every claim this program made came out of one procedure: embed a feature
matrix, cluster it, and see whether a held-out label comes back. That is a deliberately conservative
design and it stays. But it has no BASELINE -- "mean F1 0.20" cannot be called good or bad by anyone
-- and it flattens away 302,756 edges that never inform a prediction.

**The unification that makes the comparison honest: every method produces a PARTITION.** For
UMAP + HDBSCAN the partition is the clustering. For a classifier it is the out-of-fold predicted
class. For propagation it is the label whose diffusion score is highest. Once a method has produced
one, everything downstream is unchanged -- `score_recovery` measures it per label, `infer` names the
unlabelled genes in concentrated groups, and `dominant_by_cluster` asks whether the independent
control corroborates them. One question, several methods, one control judging all of them.

**Supervised methods must be scored OUT OF FOLD, and this is the whole difficulty.** A classifier's
partition is derived from the label it is being scored against, so scoring its training predictions
would report memorisation as recovery -- a mistake far easier to make here than in the clustering,
which never sees the label at all. Every supervised partition below is assembled from cross-validated
predictions, each gene classified by a model that never saw it.

The leakage closure matters MORE here, not less. A UMAP blurs a 0.7-associated column; a penalised
regression puts a coefficient on it and a boosted tree splits on it twice.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

#: Folds for every cross-validated method, and the same folds for all of them so two methods on one
#: question are compared on identical splits rather than on their own luck.
FOLDS = 5

#: Below this many labelled genes a class cannot be learned OR scored, matching the floor the
#: clustering path already uses. A class with eight members is fitted by luck.
MIN_CLASS = 15


def _usable(truth: pd.Series, min_class: int = MIN_CLASS):
    """The genes and classes a supervised method may be trained and scored on.

    Rare classes are dropped rather than kept, and this is a real choice: keeping them lets a model
    score well by never predicting them, and the per-label table then shows a row of zeros that reads
    as a failure of the biology rather than of the design.
    """
    values = truth.astype("object").where(truth.notna(), None).to_numpy()
    from .holdout_cv import _known
    known = _known(values)
    counts = pd.Series([str(v) for v in values[known]]).value_counts()
    keep = set(counts[counts >= min_class].index)
    mask = np.array([v is not None and str(v) in keep for v in values], dtype=bool)
    return mask, np.array([str(v) for v in values], dtype=object)


def out_of_fold(X: np.ndarray, truth: pd.Series, model, seed: int = 42,
                folds: int = FOLDS, min_class: int = MIN_CLASS) -> tuple:
    """Cross-validated predictions for the labelled genes, and a full-data model for the rest.

    Returns ``(partition, fitted, classes)``. `partition` carries the out-of-fold predicted class for
    every labelled gene and the full model's prediction for every unlabelled one, as integer codes --
    the same shape a clustering produces, so the scoring path does not know which method made it.

    The unlabelled genes are predicted by a model trained on ALL the labelled ones, which is correct
    and is worth saying plainly: they are the answer, they were never in any fold, and holding a
    fold out of the model that names them would only make that answer worse.
    """
    from sklearn.model_selection import StratifiedKFold
    mask, values = _usable(truth, min_class)
    if mask.sum() < folds * 2:
        return np.full(len(X), -1), None, []
    y = values[mask]
    classes = sorted(set(y))
    if len(classes) < 2:
        return np.full(len(X), -1), None, []
    codes = {c: i for i, c in enumerate(classes)}
    yi = np.array([codes[v] for v in y])
    partition = np.full(len(X), -1)
    splitter = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed)
    index = np.arange(len(X))[mask]
    for train, test in splitter.split(X[mask], yi):
        model.fit(X[mask][train], yi[train])
        partition[index[test]] = model.predict(X[mask][test])
    model.fit(X[mask], yi)
    from .holdout_cv import _known
    rest = ~_known(truth)
    if rest.any():
        partition[rest] = model.predict(X[rest])
    return partition, model, classes


def logistic(X: np.ndarray, truth: pd.Series, seed: int = 42, folds: int = FOLDS,
             C: float = 0.1) -> dict:
    """L1-penalised logistic regression: the baseline this project has never had.

    Chosen as the first alternative method for three reasons, and the third is the one that matters.
    It yields a COEFFICIENT PER COLUMN, so an answer reads "this label is predicted by these six
    measurements" -- something a cluster can never say. It has no cluster-size floor, so labels too
    rare to cluster become answerable. And it is a yardstick: if a penalised linear model recovers a
    label better than the tuned UMAP and its tuned clustering, then the map is a picture rather than
    an inference engine, and everything more elaborate should be judged against this number rather
    than against nothing.

    L1 rather than L2 because the answer wanted is WHICH measurements, not a weight on all 361 of
    them; `class_weight="balanced"` because these labels are wildly unequal and an unweighted fit
    predicts the common class and calls it accuracy.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.multiclass import OneVsRestClassifier
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    # One-vs-rest, stated rather than inherited. `liblinear` used to apply this scheme implicitly for
    # multiclass problems and scikit-learn is removing that -- it warns now and raises in 1.8. Wrapping
    # it keeps the same fit and the same per-class coefficients, which is what makes this method worth
    # having; switching to a multinomial solver instead would silently change every number here.
    model = make_pipeline(
        StandardScaler(),
        OneVsRestClassifier(
            LogisticRegression(penalty="l1", C=C, solver="liblinear", class_weight="balanced",
                               max_iter=2000, random_state=seed)))
    partition, fitted, classes = out_of_fold(X, truth, model, seed=seed, folds=folds)
    return {"partition": partition, "classes": classes, "model": fitted,
            "settings": {"method": "logistic", "penalty": "l1", "C": C, "folds": folds}}


def coefficients(fitted, classes, feature_names) -> pd.DataFrame:
    """Which measurements the model actually used, per class, strongest first.

    The reason a linear baseline earns its place. A cluster says "these genes go together"; this says
    "this label is predicted by these columns, in this direction", which is a sentence a biologist
    can disagree with -- and disagreement is what makes a claim testable.
    """
    if fitted is None:
        return pd.DataFrame()
    clf = fitted[-1] if hasattr(fitted, "__getitem__") else fitted
    if not (hasattr(clf, "coef_") or hasattr(clf, "estimators_")):
        # Not every method has coefficients. A propagator's evidence is the graph, and there is no
        # per-column weight to report -- an empty frame says that, where an exception would claim the
        # method was broken.
        return pd.DataFrame()
    # OneVsRestClassifier keeps a model per class rather than one `coef_`, so the per-class weights
    # are stacked back into the shape the rest of this function expects.
    coef = (np.vstack([np.ravel(e[-1].coef_ if hasattr(e, "__getitem__") else e.coef_)
                       for e in clf.estimators_])
            if hasattr(clf, "estimators_") else np.atleast_2d(clf.coef_))
    rows = []
    for i, weights in enumerate(coef):
        label = classes[i] if len(coef) > 1 else f"{classes[1]} vs {classes[0]}"
        for j in np.argsort(-np.abs(weights))[:20]:
            if weights[j] == 0:
                continue
            rows.append({"label": label, "feature": feature_names[j],
                         "coefficient": float(weights[j])})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- propagation (47.2)
#: How much of each step returns to the seed. 0.5 keeps a walk local enough that a label stays near
#: the genes that carry it; at 0.1 the scores approach the stationary distribution of the graph,
#: which is a statement about node degree rather than about the label.
RESTART = 0.5

#: Power iterations. The walk converges geometrically at this restart, and 30 puts the residual far
#: below the differences the argmax is decided on.
ITERATIONS = 30


def layer_matrix(layer: str, n: int, graph=None):
    """One edge layer as a symmetric, degree-normalised sparse operator.

    Symmetric normalisation (D^-1/2 W D^-1/2) rather than row-stochastic, because a random walk on
    the row-stochastic matrix concentrates on hubs -- and the hubs of the two co-mention layers are
    the genes people write about most. Attention bias is a correctness problem in this project, not a
    cosmetic one, and the normalisation is the first place it gets in.
    """
    import scipy.sparse as sp
    from . import paths
    if graph is None:
        graph = np.load(paths.cache_file("graph.npz"), allow_pickle=True)
    a, b = graph[f"{layer}__a"], graph[f"{layer}__b"]
    # `.files` on an npz, plain membership on a mapping: a test builds one of these by hand, and a
    # loader that only accepts the on-disk shape forces every test through a temporary file.
    keys = getattr(graph, "files", graph)
    w = graph[f"{layer}__w"] if f"{layer}__w" in keys else np.ones(len(a))
    W = sp.coo_matrix((np.asarray(w, dtype=float), (a, b)), shape=(n, n)).tocsr()
    W = W + W.T                                     # the layers are stored once per undirected edge
    degree = np.asarray(W.sum(axis=1)).ravel()
    inv = np.divide(1.0, np.sqrt(degree), out=np.zeros_like(degree), where=degree > 0)
    D = sp.diags(inv)
    return D @ W @ D


def graph_size():
    """How many nodes the shipped graph was built over, or None when there is no graph here.

    Edge endpoints are stored as positions in the node table, which makes them meaningless against
    any other table. This is what lets a caller be told that rather than shown a confident answer
    about the wrong genes.
    """
    import os
    from . import paths
    path = paths.cache_file("graph.npz")
    if not os.path.exists(path):
        return None
    return int(np.load(path, allow_pickle=True)["xyz"].shape[0])


class Propagator:
    """Random walk with restart over one edge layer, wearing a classifier's interface.

    Deliberately shaped like an estimator so it can go through `out_of_fold` unchanged: the honesty
    problem is identical to the classifier's and the solution has to be too. A gene's own seed makes
    its own score enormous, so scoring a gene the walk was seeded from would report the seeding, not
    the biology. Every gene is therefore scored by a walk seeded only from the OTHER folds.

    `X` here is a column of node positions rather than features -- the walk's evidence is the graph,
    not the table -- which is what lets the same cross-validation machinery drive both methods.
    """

    def __init__(self, matrix, restart: float = RESTART, iterations: int = ITERATIONS):
        self.matrix, self.restart, self.iterations = matrix, restart, iterations
        self.scores_ = None

    def fit(self, X, y):
        """Diffuse each class from the genes that carry it, and keep the resulting fields."""
        positions = np.asarray(X).ravel().astype(int)
        classes = sorted(set(int(v) for v in y))
        fields = []
        for c in classes:
            seed = np.zeros(self.matrix.shape[0])
            members = positions[np.asarray(y) == c]
            if len(members):
                seed[members] = 1.0 / len(members)
            p = seed.copy()
            for _ in range(self.iterations):
                p = (1 - self.restart) * (self.matrix @ p) + self.restart * seed
            fields.append(p)
        self.scores_, self.classes_ = np.vstack(fields), np.array(classes)
        return self

    def predict(self, X):
        """The class whose field is highest at each node.

        Nodes with no positive propagated support abstain with code -1. A class
        tie at zero is absence of evidence, not support for the first class.
        """
        positions = np.asarray(X).ravel().astype(int)
        scores = self.scores_[:, positions]
        best = np.argmax(scores, axis=0)
        return np.where(scores[best, np.arange(len(positions))] > 0,
                        self.classes_[best], -1)



def propagation(layer: str, index: np.ndarray, truth: pd.Series, n_nodes: int, seed: int = 42,
                folds: int = FOLDS, graph=None) -> dict:
    """Answer by diffusing the label across one edge layer.

    The reason this is worth having is the constraint it removes. A clustering needs fifteen labelled
    genes inside one cluster before it can say anything, which is why several questions in the
    shipped catalogue return nothing and why a 221-gene control cannot corroborate anything.
    Propagation has no such floor: seeded with the genes that ARE labelled, it scores all 8,140 and
    ranks them.

    One layer, named. The thirteen layers mean thirteen different things and merging them is the
    mistake this project's second design decision exists to prevent -- and two of them are
    attention-biased, so a walk over the merged graph would carry the literature's popularity contest
    into every answer.
    """
    matrix = layer_matrix(layer, n_nodes, graph=graph)
    X = np.asarray(index).reshape(-1, 1)
    partition, fitted, classes = out_of_fold(X, truth, Propagator(matrix), seed=seed, folds=folds)
    return {"partition": partition, "classes": classes, "model": fitted,
            "settings": {"method": f"propagation:{layer}", "restart": RESTART,
                         "iterations": ITERATIONS, "folds": folds}}


# --------------------------------------------------------------------------- boosting (47.4)
def raw_matrix(nodes: pd.DataFrame, columns) -> tuple:
    """The chosen columns as numbers, with missing values LEFT MISSING.

    Every other method in this project goes through `build_matrix`, whose four missing-value policies
    all resolve absence one way or another: impute the median, drop the column, drop the gene, or add
    an indicator. Each is a decision made before the model sees the data, and one of them -- dropping
    genes -- changes WHICH GENES the labels describe, a bug class this project has already been
    bitten by.

    A histogram-boosted tree needs none of that: it learns a split for the missing branch directly,
    so "not measured" becomes evidence rather than a value invented to stand in for it. That is the
    reason this method is here and not a marginal accuracy gain, so the matrix is built raw.
    """
    keep = [c for c in columns if c in nodes.columns
            and pd.api.types.is_numeric_dtype(nodes[c])]
    if not keep:
        return np.zeros((len(nodes), 0)), []
    return nodes[keep].to_numpy(dtype=float), keep


class _DropConstant:
    """Drop columns with fewer than two distinct finite values, measured on the data it is fit to.

    A column with one value cannot produce a split, so this changes no answer -- and since
    scikit-learn 1.9 it cannot even be BINNED: the histogram binner takes a sliding window of two
    over a column's distinct values and raises `window shape cannot be larger than input array
    shape`, which names neither the column nor the cause. NaN does not count as a value, because the
    boosted model treats missingness as a direction at a split rather than as a level.
    """

    def fit(self, X, y=None):
        """Record which columns vary in this matrix."""
        self.keep_ = [j for j in range(X.shape[1])
                      if np.unique(X[np.isfinite(X[:, j]), j]).size > 1]
        self.dropped_ = [j for j in range(X.shape[1]) if j not in self.keep_]
        return self

    def transform(self, X):
        """Take those columns, in order."""
        return X[:, self.keep_]

    def fit_transform(self, X, y=None):
        """Fit and transform in one pass, which is what a pipeline calls."""
        return self.fit(X, y).transform(X)

    def get_params(self, deep=True):
        """No parameters, but a pipeline clones its steps and clone() asks."""
        return {}

    def set_params(self, **_):
        """Likewise, and there is nothing to set."""
        return self


def boosted(X: np.ndarray, truth: pd.Series, seed: int = 42, folds: int = FOLDS,
            max_iter: int = 200) -> dict:
    """Histogram gradient boosting, scored out of fold like every other supervised method here.

    `HistGradientBoostingClassifier` rather than a new dependency: it is already in scikit-learn,
    which this project already requires, and it takes NaN natively. Adding xgboost or lightgbm for
    the same capability would put two gigabytes of wheels behind a method whose whole argument is
    that it needs less preprocessing, not more.
    """
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.pipeline import make_pipeline
    # The constant-column guard is INSIDE the estimator, which is the only place that can be right:
    # a column can be constant within one cross-validation fold and varying in the next, so a filter
    # applied once to the whole matrix does not protect the fold that actually breaks. A pipeline
    # step remembers the columns it kept, so `predict` and permutation importance both still take
    # the full matrix and every score stays aligned with its own column name.
    model = make_pipeline(_DropConstant(),
                          HistGradientBoostingClassifier(max_iter=max_iter, random_state=seed,
                                                         early_stopping=False))
    partition, fitted, classes = out_of_fold(X, truth, model, seed=seed, folds=folds)
    dropped = len(getattr(fitted[0], "dropped_", [])) if fitted is not None else 0
    return {"partition": partition, "classes": classes, "model": fitted,
            "settings": {"method": "boosted", "max_iter": max_iter, "folds": folds,
                         "missing": "native", "constant_features_dropped": int(dropped)}}


def importances(fitted, feature_names, X: np.ndarray = None, truth: pd.Series = None,
                seed: int = 42) -> pd.DataFrame:
    """Which measurements the tree relied on, by permutation rather than by split count.

    Split counts are the cheap answer and a misleading one: a column with many distinct values offers
    more places to split and accumulates a high count without predicting anything. Permutation
    importance asks the question that matters -- how much worse does the model get when this column
    is shuffled -- and is measured on the fitted model rather than read off its structure.
    """
    if fitted is None or X is None or truth is None or not len(feature_names):
        return pd.DataFrame()
    from sklearn.inspection import permutation_importance
    mask, values = _usable(truth)
    if mask.sum() < 20:
        return pd.DataFrame()
    classes = sorted(set(values[mask]))
    codes = {c: i for i, c in enumerate(classes)}
    y = np.array([codes[v] for v in values[mask]])
    out = permutation_importance(fitted, X[mask], y, n_repeats=3, random_state=seed, n_jobs=1)
    table = pd.DataFrame({"feature": list(feature_names), "importance": out.importances_mean,
                          "sd": out.importances_std})
    return table.sort_values("importance", ascending=False).reset_index(drop=True)


# --------------------------------------------------------------------------- multiplex (47.3)
def layer_communities(layer: str, n_nodes: int, resolution: float = 1.0, seed: int = 42,
                      graph=None) -> np.ndarray:
    """Communities of ONE layer, as a partition over all nodes. Unreached nodes get -1.

    Greedy modularity via networkx rather than Leiden: leidenalg and igraph are not installed here
    and neither is worth two more dependencies for a method whose purpose is to be COMPARED against
    the clustering rather than to win. Resolution is exposed because modularity has a resolution
    limit and a single value would silently decide how big a community is allowed to be.
    """
    import networkx as nx
    import scipy.sparse as sp
    matrix = sp.triu(layer_matrix(layer, n_nodes, graph=graph), k=1).tocoo()
    G = nx.Graph()
    G.add_nodes_from(range(n_nodes))
    G.add_weighted_edges_from(zip(matrix.row.tolist(), matrix.col.tolist(), matrix.data.tolist()))
    labels = np.full(n_nodes, -1)
    groups = nx.community.greedy_modularity_communities(G, weight="weight",
                                                        resolution=resolution)
    for i, members in enumerate(groups):
        if len(members) < 2:
            continue                    # a community of one is a node with no community
        labels[list(members)] = i
    # An isolated node joins no community, and saying so is the point: it carries no relational
    # evidence, and the enrichment gate downstream must not treat a bag of isolates as a group.
    degree = np.asarray(layer_matrix(layer, n_nodes, graph=graph).sum(axis=1)).ravel()
    labels[degree == 0] = -1
    return labels


def multiplex_communities(layers, n_nodes: int, resolution: float = 1.0, seed: int = 42,
                          graph=None, min_agreement: float = 0.5, join: str = "components") -> dict:
    """Communities that several layers AGREE on, built as a consensus rather than a merged graph.

    Design decision 2 of this project says the thirteen edge types are not one graph and are never
    merged silently. Summing adjacency matrices would do exactly that, and would let the two
    attention-biased layers -- which reproduce the literature's popularity contest -- pull every
    community toward the well-published genes.

    So each layer is clustered ON ITS OWN, and the consensus is over the resulting PARTITIONS: two
    genes are joined when at least `min_agreement` of the layers that can see them both put them
    together. A merge is then a statement several independent measurements make, and the layers that
    cannot see a pair abstain rather than voting no -- which matters here, because layer sizes span
    four orders of magnitude and `ip_ms` has 64 edges against `compartment`'s 118,712.

    `join` decides how the agreed pairs become groups. ``"components"`` joins every chain of agreed
    pairs, which is exact when agreement is rare and chains everything into one group when two
    layers each agree with a third about different genes -- on a planted table with four layers
    and a 0.5 threshold it put all 480 genes in one component. ``"louvain"`` instead finds
    communities in the agreement graph weighted by how many layers agree, which a chain of single
    agreements cannot merge.
    """
    if join not in ("components", "louvain"):
        raise ValueError("join must be 'components' or 'louvain'")
    import scipy.sparse as sp
    partitions = [layer_communities(L, n_nodes, resolution=resolution, seed=seed, graph=graph)
                  for L in layers]
    if not partitions:
        return {"partition": np.full(n_nodes, -1), "classes": [], "model": None,
                "unsupervised": True, "settings": {"method": "multiplex", "layers": []}}
    together = sp.csr_matrix((n_nodes, n_nodes), dtype=float)
    seen = sp.csr_matrix((n_nodes, n_nodes), dtype=float)
    for labels in partitions:
        for community in np.unique(labels[labels >= 0]):
            members = np.flatnonzero(labels == community)
            if len(members) < 2 or len(members) > n_nodes // 2:
                continue        # a community holding half the graph is a bisection, not a community
            block = sp.csr_matrix((np.ones(len(members)), (members, np.zeros(len(members), int))),
                                  shape=(n_nodes, 1))
            together = together + block @ block.T
        visible = np.flatnonzero(labels >= 0)
        block = sp.csr_matrix((np.ones(len(visible)), (visible, np.zeros(len(visible), int))),
                              shape=(n_nodes, 1))
        seen = seen + block @ block.T
    agreement = together.multiply(seen.power(-1.0))
    agreement.data[np.isnan(agreement.data)] = 0.0
    consensus = (agreement >= min_agreement).astype(float)
    consensus.setdiag(0)
    consensus.eliminate_zeros()
    if join == "louvain":
        import networkx as nx
        weights = sp.triu(agreement.multiply(consensus), k=1).tocoo()
        G = nx.Graph()
        G.add_nodes_from(range(n_nodes))
        G.add_weighted_edges_from(zip(weights.row.tolist(), weights.col.tolist(),
                                      weights.data.tolist()))
        labels = np.arange(n_nodes)
        for i, members in enumerate(nx.community.louvain_communities(
                G, weight="weight", resolution=resolution, seed=seed)):
            labels[list(members)] = n_nodes + i
        n_groups = len(np.unique(labels))
    else:
        n_groups, labels = sp.csgraph.connected_components(consensus, directed=False)
    sizes = pd.Series(labels).value_counts()
    singletons = set(sizes[sizes < 2].index)
    out = np.array([-1 if v in singletons else v for v in labels])
    return {"partition": out, "classes": [], "model": None, "unsupervised": True,
            "settings": {"method": "multiplex", "layers": list(layers), "resolution": resolution,
                         "min_agreement": min_agreement, "groups": int(n_groups),
                         "join": join}}


def classification_recovery(codes, truth, classes):
    """Score fixed class identities on held-out predictions; abstentions are errors.

    Returns the legacy summary/table shape for question template consumers, with an explicit
    score_kind. Class labels are never remapped by looking at evaluation answers.
    """
    from .holdout_cv import ABSTAIN, _known, score_predictions
    codes = np.asarray(codes, dtype=int)
    values = pd.Series(truth, dtype="object")
    eligible = _known(values) & values.astype(str).isin(classes).to_numpy()
    decoded = np.asarray([classes[c] if 0 <= c < len(classes) else ABSTAIN for c in codes])
    summary, per = score_predictions(values[eligible], decoded[eligible], classes)
    per = per.rename(columns={"category": "label", "support": "n_label"})
    per["cluster"] = [classes.index(label) for label in per.label]
    per["n_in_cluster"] = [int(((decoded == label) & eligible & (values.astype(str) == label)).sum())
                           for label in per.label]
    total = per.n_label.sum()
    summary.update(mean_f1=float((per.f1 * per.n_label).sum() / total) if total else 0.0,
                   best_f1=float(per.f1.max()) if len(per) else 0.0,
                   best_label=str(per.loc[per.f1.idxmax(), "label"]) if len(per) else "",
                   n_labels_scored=len(per), n_labels_recovered=int((per.f1 >= .5).sum()),
                   score_kind="out_of_fold_fixed_class_prediction")
    return summary, per


def classification_candidates(codes, truth, gene_ids, classes, validation,
                              min_precision=.3, min_enrichment=2., min_support=15):
    """Attach class-level CV evidence to unknown genes without changing model calls.

    CV class precision describes performance among labelled validation genes; it
    is not a calibrated probability for an individual, potentially shifted gene.
    """
    from .holdout_cv import _known
    columns = ["gene_id", "predicted", "cluster", "cv_class_precision", "cv_class_recall",
               "enrichment", "base_rate", "n_labelled_in_cluster", "evidence_status"]
    known = _known(truth)
    values = pd.Series(truth, dtype="object").astype(str).to_numpy()
    eligible = known & np.isin(values, classes)
    rows = []
    for code, category in enumerate(classes):
        scores = validation[validation.label == category]
        if scores.empty:
            continue
        row = scores.iloc[0]
        prior = float((values[eligible] == category).mean()) if eligible.any() else 0.
        lift = float(row.precision / prior) if prior else 0.
        if row.n_label < min_support or row.precision < min_precision or lift < min_enrichment:
            continue
        for gene in np.asarray(gene_ids)[~known & (np.asarray(codes) == code)]:
            rows.append(dict(gene_id=str(gene), predicted=category, cluster=code,
                             cv_class_precision=float(row.precision), cv_class_recall=float(row.recall),
                             enrichment=lift, base_rate=prior, n_labelled_in_cluster=int(row.n_label),
                             evidence_status="model_prediction_with_class_level_cv_support"))
    return pd.DataFrame(rows, columns=columns)


# --------------------------------------------------------------------------- the benchmarked recipe
#: The clustering default chosen by the Infer benchmark (parascape-paper `infer_benchmark/LOG.md`, E10,
#: 2026-11-25): z-scored columns with no per-view reduction, PCA whitening to 99 % of the variance, a cosine
#: 15-nearest-neighbour graph, and Louvain consensus over several seeds cut at about 300 groups. Against the
#: previous map it kept more held-out CORUM complexes together (+0.07 excess), raised STRING precision and F1,
#: recovered every planted module, and did not make giant clusters. It is a fine-k recipe: at about 100 groups
#: the same chain was worse, so the target is fixed rather than tuned per question.
#: E15 (2026-11-28, 1,200-trial global search over 11 known-biology labels, untouched gene families) changed
#: the graph to 10 neighbours: reverting the chosen strategy to 15 cost 0.03 mean F1 on the untouched genes
#: (0.30 -> 0.27), while resolution and the number of consensus seeds made no difference.
BENCH_K = 300
BENCH_SEEDS = 5
BENCH_KNN = 10
#: E15 view weights. Each column is scaled by the weight of its information category divided by the square root
#: of how many columns that category has here, before whitening; weight 0 leaves the category out when others
#: remain. In E15's unsupervised class recovery, reverting to uniform weights cost 0.06 mean F1. In the app's
#: naming rule (E13w, 2026-11-28, 41 Infer questions paired) they changed neither precision nor coverage
#: (Wilcoxon p 0.43-0.89), so they are kept here but OFF by default (None). Set to E15_VIEW_WEIGHTS to use them.
E15_VIEW_WEIGHTS = {"transcript": 2.0, "translation": 2.0, "interaction": 2.0, "sequence": 1.5,
                    "structure_computed": 1.5, "conservation": 1.0, "chromatin": 0.0,
                    "protein_abundance": 0.0, "fitness": 0.0}
BENCH_VIEW_WEIGHTS = None
_VIEW_ORDER = ("transcript", "translation", "chromatin", "protein_abundance", "modification", "fitness", "place",
               "interaction", "sequence", "structure_computed", "conservation", "strain_variation",
               "lineage", "domain", "host_response", "phenotype")


def view_scale(names, weights=None) -> np.ndarray:
    """Per-column multiplier: category weight / sqrt(columns in that category). Unannotated columns keep 1."""
    from . import information_categories as IC
    weights = (BENCH_VIEW_WEIGHTS or E15_VIEW_WEIGHTS) if weights is None else weights
    cats = []
    for c in names:
        own = IC.categories_of(str(c))
        cats.append(next((v for v in _VIEW_ORDER if v in own), None))
    counts = pd.Series([c for c in cats if c is not None]).value_counts()
    w = {c: weights.get(c, 1.0) for c in counts.index}
    if not any(v > 0 for v in w.values()):
        # A question built only from left-out views (say, fitness alone) keeps them: weight 0 means "less
        # useful than the others", and with no others it would leave nothing to cluster.
        w = {c: 1.0 for c in w}
    return np.array([1.0 if c is None else w[c] / np.sqrt(counts[c]) for c in cats])


def _louvain(graph, resolution: float, seed: int, n: int) -> np.ndarray:
    import networkx as nx
    out = np.empty(n, int)
    for i, members in enumerate(nx.community.louvain_communities(graph, resolution=resolution, seed=seed)):
        out[list(members)] = i
    return out


def naming_f1(partition: np.ndarray, truth, folds: int = 3, seed: int = 42) -> float:
    """Cross-validated F1 of naming genes from their group: groups enriched (hypergeometric, BH q < 0.05) for a
    class among the training genes name that class; macro F1 over classes on the held-out labelled genes.

    The partition is built without labels, so only the CALLS are cross-validated -- which is exactly what the
    choice of group count needs: how well a partition at this granularity names genes it was not told about.
    """
    from scipy.stats import hypergeom
    y = pd.Series(truth).astype("object").where(pd.Series(truth).notna(), None).to_numpy()
    lab = np.flatnonzero(np.array([v is not None for v in y]) & (partition >= 0))
    if len(lab) < 30:
        return float("nan")
    fold = np.random.default_rng(seed).permutation(len(lab)) % folds
    scores = []
    for f in range(folds):
        tr, va = lab[fold != f], lab[fold == f]
        counts = pd.Series(y[tr]).value_counts()
        classes = [c for c, n in counts.items() if n >= 5]
        keys, ps = [], []
        for g in np.unique(partition[tr]):
            m = tr[partition[tr] == g]
            for c in classes:
                x = int((y[m] == c).sum())
                if x:
                    keys.append((g, c)); ps.append(hypergeom.sf(x - 1, len(tr), int(counts[c]), len(m)))
        if not ps:
            scores.append(0.0); continue
        order = np.argsort(ps); q = np.empty(len(ps)); ranked = np.array(ps)[order] * len(ps) / (np.arange(len(ps)) + 1)
        q[order] = np.minimum.accumulate(ranked[::-1])[::-1]
        enriched: dict = {}
        for (g, c), qq in zip(keys, q):
            if qq < 0.05:
                enriched.setdefault(c, set()).add(g)
        f1s = []
        for c in classes:
            truth_c = y[va] == c
            pred_c = np.isin(partition[va], list(enriched.get(c, set())))
            tp = int((truth_c & pred_c).sum())
            p_ = tp / pred_c.sum() if pred_c.sum() else 0.0
            r_ = tp / truth_c.sum() if truth_c.sum() else np.nan
            if np.isfinite(r_):
                f1s.append(2 * p_ * r_ / (p_ + r_) if (p_ + r_) else 0.0)
        scores.append(float(np.mean(f1s)) if f1s else 0.0)
    return float(np.mean(scores))


def benchmarked(X: np.ndarray, seed: int = 42, k_target: int = BENCH_K, seeds: int = BENCH_SEEDS,
                knn: int = BENCH_KNN, truth=None, k_grid=None, names=None) -> dict:
    """The benchmarked partition, with how firmly each group and each gene holds together.

    The consensus is not only a better partition; it is also its own quality measure, and a free one. Across
    the seeds, the share of runs in which two genes land together is their co-association. A group's
    COHESION is the mean co-association of its members (1 = every seed agrees on it), and a gene's
    CONFIDENCE is its mean co-association with the rest of its group. Both ride on every named gene, so a
    call from a group the seeds keep redrawing reads differently from one they all agree on.
    """
    import networkx as nx
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    from sklearn.decomposition import PCA
    from sklearn.neighbors import NearestNeighbors
    X = np.nan_to_num(np.asarray(X, dtype=float))
    n = len(X)
    sd = X.std(axis=0)
    X = (X[:, sd > 0] - X[:, sd > 0].mean(axis=0)) / sd[sd > 0]
    weighted = names is not None and BENCH_VIEW_WEIGHTS is not None
    if weighted:
        w = view_scale([nm for nm, ok in zip(names, sd > 0) if ok])
        X = X[:, w > 0] * w[w > 0]
    settings = {"method": "benchmarked", "k_target": int(k_target), "seeds": int(seeds), "knn": int(knn),
                "view_weights": dict(BENCH_VIEW_WEIGHTS) if weighted else None,
                "source": "Infer benchmark E10 + E15 (parascape-paper infer_benchmark/LOG.md, 2026-11-25, 2026-11-28)"}
    if n < 3 * knn or X.shape[1] < 2:
        return {"partition": np.full(n, -1), "classes": [], "model": None, "unsupervised": True,
                "settings": {**settings, "refused": "too few genes or columns"}, "cohesion": {},
                "confidence": np.full(n, np.nan)}
    Z = PCA(n_components=0.99, whiten=True, random_state=seed).fit_transform(X)
    k = min(knn, n - 1)
    _, ind = NearestNeighbors(n_neighbors=k + 1, metric="cosine").fit(Z).kneighbors(Z)
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from((i, int(j)) for i, row in enumerate(ind) for j in row[1:])
    def consensus(k_want):
        target = int(min(k_want, max(2, n // 10)))
        lo, hi, best = np.log(0.05), np.log(200.0), None
        for _ in range(16):                    # resolution bisected (log scale) to the target group count
            mid = (lo + hi) / 2
            lab = _louvain(G, float(np.exp(mid)), seed, n)
            g = len(np.unique(lab))
            if best is None or abs(g - target) < abs(best[1] - target):
                best = (float(np.exp(mid)), g)
            if abs(g - target) <= 0.05 * target:
                break
            lo, hi = (mid, hi) if g < target else (lo, mid)
        runs = [_louvain(G, best[0], seed + 97 * b, n) for b in range(seeds)]
        C = np.zeros((n, n), dtype=np.float32)
        for lab in runs:
            C += lab[:, None] == lab[None, :]
        C /= len(runs)
        D = 1.0 - C
        np.fill_diagonal(D, 0.0)
        groups = int(np.median([len(np.unique(lab)) for lab in runs]))
        part = fcluster(linkage(squareform(D, checks=False), method="average"), t=max(groups, 2),
                        criterion="maxclust") - 1
        return part, C, best[0]

    if truth is not None:
        # The group count is chosen per question, from the data: the benchmark found no count right for every
        # label (300 suits complexes; a label of a few classes wants far fewer groups). Each candidate is scored
        # by cross-validated naming F1 on the labelled genes; the partitions themselves never see a label.
        n_classes = int(pd.Series(truth).dropna().nunique())
        grid = sorted(set(k_grid or (BENCH_K, 100, 30, max(2 * n_classes, 10))), reverse=True)
        tried = {}
        for k_want in grid:
            part_k, C_k, res_k = consensus(k_want)
            tried[k_want] = (naming_f1(part_k, truth, seed=seed), part_k, C_k, res_k)
        k_best = max(tried, key=lambda k: (np.nan_to_num(tried[k][0], nan=-1), k))
        _f, part, C, resolution = tried[k_best]
        settings["k_tried"] = {int(k): round(float(v[0]), 4) for k, v in tried.items()}
        settings["k_target"] = int(k_best)
    else:
        part, C, resolution = consensus(k_target)
    cohesion, confidence = {}, np.full(n, np.nan)
    for c in np.unique(part):
        m = np.flatnonzero(part == c)
        if len(m) < 2:
            cohesion[int(c)] = np.nan
            continue
        block = C[np.ix_(m, m)]
        per_gene = (block.sum(axis=1) - 1.0) / (len(m) - 1)
        confidence[m] = per_gene
        cohesion[int(c)] = float(per_gene.mean())
    sizes = np.bincount(part)
    settings.update({"resolution": round(resolution, 3), "groups": int(len(sizes)),
                     "whitened_components": int(Z.shape[1]),
                     "largest_group_share": round(float(sizes.max() / n), 4)})
    return {"partition": part, "classes": [], "model": None, "unsupervised": True, "settings": settings,
            "cohesion": cohesion, "confidence": confidence}


# ------------------------------------------------------------------------------------- label transfer
#: E18 of the Infer benchmark (2026-12-01): learning each label directly from the views beat naming
#: unsupervised clusters on untouched gene families (macro F1 0.46 vs 0.29, same information, same
#: split; shuffled labels 0.07, shuffled genes 0.08) and on annotations first published 2024-26
#: (compartments: 0.12 vs 0.04, paired bootstrap CI of the gain 0.03-0.13). The recipe below is the
#: E18 `stack_all` arm: per-view kNN votes, boosting on every view, kNN and label spreading on the
#: integrated embedding, combined per label by a logistic regression fitted on out-of-fold predictions
#: (a learned, per-label weighting of the views), and an isotonic map from confidence to the chance the
#: call is right, fitted out of fold. Orthology-copied annotations are labels, never inputs here.
TRANSFER_K = 15
TRANSFER_VIEW_PCA = 20


def _prior(y, classes):
    return np.array([(y == c).mean() for c in classes])


def knn_votes(X, y, train, test, classes, k=TRANSFER_K, metric="cosine"):
    """Vote shares of the k nearest labelled training genes for each test gene (genes X does not cover, or too
    few training genes, get the training prior). k = 1: a similarity-weighted one-hot (nearest neighbour)."""
    from sklearn.neighbors import NearestNeighbors
    prior = _prior(y[train], classes)
    P = np.tile(prior, (int(test.sum()), 1))
    ok = ~np.isnan(X).any(axis=1)
    tr = np.flatnonzero(train & ok & pd.notna(y))
    te = np.flatnonzero(ok[test])
    if len(tr) <= k or not len(te):
        return P
    dist, ind = NearestNeighbors(n_neighbors=k, metric=metric).fit(X[tr]).kneighbors(X[np.flatnonzero(test)[te]])
    ytr = y[tr][ind]
    if k == 1:
        sim = np.clip(1 - dist[:, 0], 0, 1)[:, None]
        oh = np.stack([(ytr[:, 0] == c) for c in classes], axis=1).astype(float)
        P[te] = sim * oh + (1 - sim) * prior
    else:
        P[te] = np.stack([(ytr == c).mean(axis=1) for c in classes], axis=1)
    return P


_knn_votes = knn_votes


def label_spreading(E, rows, y, train, test, classes):
    """Label spreading (kNN kernel, k 15, alpha 0.5) on the integrated embedding E of genes `rows`; test genes
    outside `rows` keep the training prior."""
    from sklearn.semi_supervised import LabelSpreading
    P = np.tile(_prior(y[train], classes), (int(test.sum()), 1))
    if E is None or len(rows) <= TRANSFER_K:
        return P
    code = {c: i for i, c in enumerate(classes)}
    tr = train[rows] & pd.notna(y[rows])
    lab = np.array([code.get(v, -1) if t else -1 for v, t in zip(y[rows], tr)])
    if len(set(lab) - {-1}) < 2:
        return P
    m = LabelSpreading(kernel="knn", n_neighbors=TRANSFER_K, alpha=0.5, max_iter=60).fit(E, lab)
    full = np.full((len(y), len(classes)), np.nan)
    D = np.zeros((len(rows), len(classes)))
    D[:, m.classes_] = m.label_distributions_
    full[rows] = D
    sub = full[test]
    good = ~np.isnan(sub).any(axis=1) & (sub.sum(axis=1) > 0)
    P[good] = sub[good] / sub[good].sum(axis=1, keepdims=True)
    return P


_spread = label_spreading


def _fit_proba(model, X, y, train, test, classes, min_n):
    P = np.tile(_prior(y[train], classes), (int(test.sum()), 1))
    keep = [c for c in classes if (y[train] == c).sum() >= min_n]
    if len(keep) < 2:
        return P
    tr = train & np.isin(y, keep)
    model.fit(X[tr], y[tr].astype(str))
    pr = model.predict_proba(X[test])
    P[:] = 0.0
    for j, c in enumerate(model.classes_):
        P[:, classes.index(c)] = pr[:, j]
    return P


def boost_proba(X, y, train, test, classes, seed=0):
    """Gradient boosting (balanced, 150 rounds) on X; missing values stay missing."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    m = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.08, max_leaf_nodes=15, min_samples_leaf=15,
                                       l2_regularization=1.0, class_weight="balanced", early_stopping=False,
                                       random_state=seed)
    return _fit_proba(m, X, y, train & ~np.isnan(X).all(axis=1), test, classes, 3)


#: Logistic-regression arm (ledger 136): regularisation, positive-unlabelled bags and unlabelled genes per positive
LOGISTIC_C = 0.05
PU_BAGS = 10
PU_RATIO = 5


def logistic_design(blocks: dict) -> np.ndarray:
    """Every column of the prepared views side by side, plus one "not measured" flag per view (values stay NaN;
    `logistic_proba` imputes inside its pipeline). The input of the logistic-regression arm."""
    cols, flags = [], []
    for B in blocks.values():
        B = np.asarray(B, np.float32)
        cols.append(B)
        flags.append(np.isnan(B).any(axis=1).astype(np.float32)[:, None])
    return np.hstack(cols + flags)


def _logistic(seed: int = 0, sparse: bool = False):
    if sparse:                       # sparse inputs (adjacency rows): no imputation or centring
        from sklearn.linear_model import LogisticRegression
        return LogisticRegression(C=LOGISTIC_C, class_weight="balanced", max_iter=3000)
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    return make_pipeline(SimpleImputer(strategy="median", keep_empty_features=True), StandardScaler(),
                         LogisticRegression(C=LOGISTIC_C, class_weight="balanced", max_iter=3000))


def logistic_proba(X, y, train, test, classes, seed: int = 0, pu_positive=None):
    import scipy.sparse as _sp
    sparse = _sp.issparse(X)
    if sparse:
        X = X.tocsr()
    """Per-label logistic regression (balanced, C 0.05, median-imputed, standardised) -> P over `classes` for
    the test genes. `pu_positive`: the positive class of a positive-unlabelled label, fitted by PU bagging
    (positives against PU_BAGS random draws of PU_RATIO unlabelled genes per positive; Mordelet & Vert 2014).
    One implementation for the Infer arm "classifier (logistic)", the app and the item-136 benchmark."""
    y = np.asarray(y, object)
    idx = np.flatnonzero(np.asarray(train) & pd.notna(y))
    yy = y[idx]
    nte = int(np.asarray(test).sum())
    if pu_positive is not None:
        pos, unl = idx[yy == pu_positive], idx[yy != pu_positive]
        if len(pos) < 2 or len(unl) < 2:
            return np.tile(_prior(yy, classes), (nte, 1))
        rng = np.random.default_rng(seed)
        P = np.zeros(nte)
        for _b in range(PU_BAGS):
            u = rng.choice(unl, min(len(unl), PU_RATIO * len(pos)), replace=False)
            ii = np.r_[pos, u]
            P += _logistic(seed, sparse).fit(X[ii], (y[ii] == pu_positive).astype(int)).predict_proba(X[test])[:, 1]
        P /= PU_BAGS
        out = np.zeros((nte, len(classes)))
        j = classes.index(pu_positive)
        out[:, j] = P
        out[:, 1 - j if len(classes) == 2 else 0] = 1 - P
        return out
    present = [c for c in classes if (yy == c).sum() >= 2]
    if len(present) < 2:
        return np.tile(_prior(yy, classes) + 1e-12, (nte, 1))
    keep = np.isin(yy, present)
    m = _logistic(seed, sparse).fit(X[idx[keep]], yy[keep].astype(str))
    Q = m.predict_proba(X[test])
    P = np.zeros((nte, len(classes)))
    for j, c in enumerate(m.classes_):
        P[:, classes.index(c)] = Q[:, j]
    return P


#: XGBoost arm (ledger 136): the modest grid searched inside the training genes, the round cap and early stopping
XGB_GRID = ({"max_depth": 3, "learning_rate": 0.1}, {"max_depth": 6, "learning_rate": 0.1},
            {"max_depth": 3, "learning_rate": 0.03}, {"max_depth": 6, "learning_rate": 0.03})
XGB_ROUNDS = 600
XGB_EARLY = 30


def _xgb_fit(X, yi, n_class, train_idx, families, seed, device, params=None):
    """(booster params, rounds) chosen on an inner validation fold of whole gene families within `train_idx`,
    then a booster refitted on all of `train_idx` with that many rounds."""
    import xgboost as xgb
    fam = np.asarray(families, object)[train_idx]
    uniq = pd.unique(fam)
    rng = np.random.default_rng(seed)
    val_f = set(rng.choice(uniq, max(1, len(uniq) // 5), replace=False))
    val = np.array([f in val_f for f in fam])
    if val.all() or not val.any() or len(np.unique(yi[train_idx][~val])) < 2:
        val = np.zeros(len(train_idx), bool)
    base = {"tree_method": "hist", "device": device, "subsample": 0.8, "colsample_bytree": 0.5,
            "min_child_weight": 2, "reg_lambda": 1.0, "seed": seed, "nthread": 1,
            "objective": "binary:logistic" if n_class == 2 else "multi:softprob",
            "eval_metric": "logloss" if n_class == 2 else "mlogloss"}
    if n_class > 2:
        base["num_class"] = n_class
    yy = yi[train_idx]
    # balanced weights, as every other arm
    counts = np.bincount(yy, minlength=n_class).astype(float)
    w = (counts.sum() / np.maximum(counts, 1) / n_class)[yy]
    best = (np.inf, None, XGB_ROUNDS // 3)
    if val.any():
        dtr = xgb.DMatrix(X[train_idx][~val], label=yy[~val], weight=w[~val], missing=np.nan)
        dva = xgb.DMatrix(X[train_idx][val], label=yy[val], weight=w[val], missing=np.nan)
        for g in ([params] if params else XGB_GRID):
            b = xgb.train({**base, **g}, dtr, XGB_ROUNDS, evals=[(dva, "val")],
                          early_stopping_rounds=XGB_EARLY, verbose_eval=False)
            score = b.best_score
            if score < best[0]:
                best = (score, g, b.best_iteration + 1)
    g = best[1] or (params or XGB_GRID[0])
    dall = xgb.DMatrix(X[train_idx], label=yy, weight=w, missing=np.nan)
    return xgb.train({**base, **g}, dall, max(10, best[2])), g


_MULTICLASS_OK = {}


def xgboost_multiclass_ok() -> bool:
    """Whether this XGBoost build can fit a multi-class model here, asked once and explicitly.

    The GPU-enabled builds (3.2 and 3.3 at least) call into a CUDA utility for ANY multi-class objective even
    when told ``device="cpu"``, so with no device visible -- ``CUDA_VISIBLE_DEVICES=-1``, as when the GPU is
    given to another job -- a multi-class fit raises ``cudaErrorNoDevice`` while a binary fit is fine. Probed on
    a tiny three-class problem rather than discovered by an exception in the middle of a run; when it is False,
    `xgboost_proba` fits one booster per class instead (one-vs-rest) with the same grid and early stopping."""
    if "ok" in _MULTICLASS_OK:
        return _MULTICLASS_OK["ok"]
    try:
        import xgboost as xgb
        X = np.asarray(np.arange(90, dtype=np.float32)).reshape(30, 3)
        d = xgb.DMatrix(X, label=np.arange(30) % 3, missing=np.nan)
        xgb.train({"objective": "multi:softprob", "num_class": 3, "tree_method": "hist", "device": "cpu",
                   "nthread": 1, "seed": 0}, d, 2)
        _MULTICLASS_OK["ok"] = True
    except Exception as e:
        print(f"xgboost: this build cannot fit a multi-class model without a CUDA device "
              f"({str(e).splitlines()[0][-60:]}); multi-class label types will RAISE, not be skipped", flush=True)
        _MULTICLASS_OK["ok"] = False
    return _MULTICLASS_OK["ok"]


def xgboost_proba(X, y, train, test, classes, families, seed: int = 0, pu_positive=None, device: str = "cpu"):
    """Per-label XGBoost (hist trees, missing values left native, balanced weights): depth and learning rate
    from `XGB_GRID` and the number of rounds by early stopping, both on an inner validation fold of whole gene
    families inside the training genes only. `pu_positive`: PU bagging as `logistic_proba` (the grid is
    searched on the first bag and reused). One implementation for the item-136 benchmark and any app use."""
    import xgboost as xgb
    y = np.asarray(y, object)
    X = np.asarray(X, np.float32)
    idx = np.flatnonzero(np.asarray(train) & pd.notna(y))
    yy = y[idx]
    te = np.flatnonzero(np.asarray(test))
    dte = xgb.DMatrix(X[te], missing=np.nan)
    if pu_positive is not None:
        pos, unl = idx[yy == pu_positive], idx[yy != pu_positive]
        if len(pos) < 2 or len(unl) < 2:
            return np.tile(_prior(yy, classes), (len(te), 1))
        rng = np.random.default_rng(seed)
        P, params = np.zeros(len(te)), None
        yi = (y == pu_positive).astype(int)
        for b in range(PU_BAGS):
            u = rng.choice(unl, min(len(unl), PU_RATIO * len(pos)), replace=False)
            booster, params = _xgb_fit(X, yi, 2, np.r_[pos, u], families, seed + b, device, params)
            P += booster.predict(dte)
        P /= PU_BAGS
        out = np.zeros((len(te), len(classes)))
        j = classes.index(pu_positive)
        out[:, j] = P
        out[:, 1 - j if len(classes) == 2 else 0] = 1 - P
        return out
    present = [c for c in classes if (yy == c).sum() >= 2]
    if len(present) < 2:
        return np.tile(_prior(yy, classes) + 1e-12, (len(te), 1))
    keep = idx[np.isin(yy, present)]
    if len(present) > 2 and not xgboost_multiclass_ok():
        raise RuntimeError(
            f"this XGBoost build ({xgb.__version__}) cannot fit a {len(present)}-class model with no CUDA device "
            "visible; install the CPU build (pip install xgboost-cpu) or make a device visible. The arm is NOT "
            "dropped silently.")
    code = {c: i for i, c in enumerate(present)}
    yi = np.array([code.get(v, -1) for v in y])
    booster, _g = _xgb_fit(X, yi, len(present), keep, families, seed, device)
    Q = booster.predict(dte)
    if len(present) == 2:
        Q = np.c_[1 - Q, Q]
    P = np.zeros((len(te), len(classes)))
    for j, c in enumerate(present):
        P[:, classes.index(c)] = Q[:, j]
    return P


#: TabPFN v2 limits (Hollmann et al. 2025): training samples, features, classes
TABPFN_MAX = {"samples": 10000, "features": 500, "classes": 10}


def tabpfn_proba(X, y, train, test, classes, seed: int = 0, pu_positive=None, device: str = "cpu"):
    """TabPFN v2 (tabpfn 2.0.9, env ml136-tabpfn): a pretrained tabular transformer, no fitting beyond
    conditioning on the training genes; NaN native. Labels with more than 10 classes are not supported
    (TABPFN_MAX) and get None. `pu_positive`: PU bagging as `logistic_proba` (3 bags)."""
    from tabpfn import TabPFNClassifier
    if len(classes) > TABPFN_MAX["classes"] or X.shape[1] > TABPFN_MAX["features"]:
        return None
    y = np.asarray(y, object)
    X = np.asarray(X, np.float32)
    idx = np.flatnonzero(np.asarray(train) & pd.notna(y))
    te = np.flatnonzero(np.asarray(test))
    rng = np.random.default_rng(seed)

    def one(ii, target):
        if len(ii) > TABPFN_MAX["samples"]:
            ii = rng.choice(ii, TABPFN_MAX["samples"], replace=False)
        m = TabPFNClassifier(device=device, random_state=seed, n_estimators=4)
        m.fit(X[ii], target[ii])
        return m.predict_proba(X[te]), list(m.classes_)
    if pu_positive is not None:
        pos, unl = idx[y[idx] == pu_positive], idx[y[idx] != pu_positive]
        P = np.zeros(len(te))
        yi = (y == pu_positive).astype(int)
        for _b in range(3):
            u = rng.choice(unl, min(len(unl), PU_RATIO * len(pos)), replace=False)
            Q, cl = one(np.r_[pos, u], yi)
            P += Q[:, cl.index(1)]
        P /= 3
        out = np.zeros((len(te), len(classes)))
        j = classes.index(pu_positive)
        out[:, j], out[:, 1 - j] = P, 1 - P
        return out
    Q, cl = one(idx, y.astype(str))
    P = np.zeros((len(te), len(classes)))
    for j, c in enumerate(cl):
        if c in classes:
            P[:, classes.index(c)] = Q[:, j]
    return P


def stack_proba(Z, y, train, test, classes):
    """Logistic regression (balanced, C 0.5) on meta features or one-hot columns (the stacker)."""
    from sklearn.linear_model import LogisticRegression
    return _fit_proba(LogisticRegression(C=0.5, class_weight="balanced", max_iter=3000), Z, y, train, test,
                      classes, 2)


_boost = boost_proba
_stacker = stack_proba


def view_components(blocks: dict, n: int = TRANSFER_VIEW_PCA, dtype=float) -> dict:
    """Each prepared view reduced to <= n principal components on the genes it covers (others NaN)."""
    from sklearn.decomposition import PCA
    out = {}
    for v, B in blocks.items():
        B = np.asarray(B, float)
        ok = ~np.isnan(B).any(axis=1)
        k = min(n, B.shape[1], max(int(ok.sum()) - 1, 1))
        Z = np.full((len(B), k), np.nan, dtype=dtype)
        if ok.sum() > k:
            Z[ok] = PCA(n_components=k, random_state=0).fit_transform(B[ok]) if B.shape[1] > k else B[ok]
        out[v] = Z
    return out


def label_transfer(blocks: dict, labels, groups, embedding=None, rows=None, folds: int = FOLDS,
                   seed: int = 0) -> dict:
    """Predict one label for every gene from the prepared views, with a calibrated confidence.

    :param blocks: {view: genes x features}, rows outside a view's coverage NaN (`cluster_all.view_blocks`).
    :param labels: the known label per gene (None/NaN where unknown); the genes that carry one train.
    :param groups: a gene family per gene; out-of-fold predictions keep every family on one side, so a
        paralog never vouches for its copy.
    :param embedding, rows: the integrated embedding and the genes it covers (`cluster_all.embed`); when
        given, kNN and label spreading on it join the stack.
    :returns: {"classes", "proba" (genes x classes, every gene; known genes out of fold), "predicted",
        "confidence" (calibrated chance the predicted label is right), "raw_confidence", "oof_mask",
        "support" ({view: per gene, how many times chance the view's neighbours carry the predicted label;
        NaN where the view does not measure the gene})}.
    """
    from sklearn.isotonic import IsotonicRegression
    y = np.array(pd.Series(labels, dtype=object).where(pd.notna(pd.Series(labels, dtype=object)), None), object)
    n = len(y)
    known = np.array(pd.notna(y), bool)
    counts = pd.Series(y[known]).value_counts()
    classes = [c for c in counts.index if counts[c] >= 2]
    if len(classes) < 2:
        raise ValueError("label transfer needs at least two classes with two or more known genes")
    known &= np.isin(y, classes)
    fam = pd.Series(np.asarray(groups, object)).astype(str).to_numpy()
    uniq = pd.unique(fam[known])
    order = np.random.default_rng(seed).permutation(len(uniq))
    fold_of = {f: i % folds for i, f in zip(range(len(uniq)), uniq[order])}
    fold = np.array([fold_of.get(f, -1) if k else -1 for f, k in zip(fam, known)])
    V = view_components(blocks)
    Xall = np.hstack([V[v] for v in V])
    Efull = None
    if embedding is not None:
        Efull = np.full((n, embedding.shape[1]), np.nan)
        Efull[rows] = embedding

    def bases(train, test):
        out = [_knn_votes(V[v], y, train, test, classes) for v in V]
        out.append(_boost(Xall, y, train, test, classes, seed))
        if Efull is not None:
            out.append(_knn_votes(Efull, y, train, test, classes))
            out.append(_spread(embedding, np.asarray(rows), y, train, test, classes))
        return np.hstack(out)

    everyone = np.ones(n, bool)
    Z = np.zeros((n, 0))
    for f in range(folds):
        te = fold == f
        if not te.any():
            continue
        b = bases(known & ~te, te)
        if Z.shape[1] == 0:
            Z = np.zeros((n, b.shape[1]))
        Z[te] = b
    Z[~known] = bases(known, ~known)
    proba = np.zeros((n, len(classes)))
    for f in range(folds):                                  # the stack, out of fold for the known genes
        te = fold == f
        if te.any():
            proba[te] = _stacker(Z, y, known & ~te, te, classes)
    proba[~known] = _stacker(Z, y, known, ~known & everyone, classes)
    raw = proba.max(axis=1)
    pred = np.array(classes, object)[proba.argmax(axis=1)]
    iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(raw[known], (pred[known] == y[known]))
    # Which kinds of data back each call: the share of a gene's neighbours in each view that carry the
    # predicted label, over that label's share among all known genes (1 = no better than chance; NaN where
    # the view does not measure the gene). Read from the per-view kNN columns the stack itself used.
    nc, at = len(classes), proba.argmax(axis=1)
    base = np.maximum(_prior(y[known], classes), 1e-9)
    support = {}
    for i, v in enumerate(V):
        lift = Z[np.arange(n), i * nc + at] / base[at]
        support[v] = np.where(~np.isnan(V[v]).any(axis=1), lift, np.nan)
    return {"classes": classes, "proba": proba, "predicted": pred, "confidence": iso.predict(raw),
            "raw_confidence": raw, "oof_mask": known, "support": support}
