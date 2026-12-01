"""E18 of the Infer benchmark: supervised label transfer against naming unsupervised clusters.

Einar 2026-12-01 ("improve the method first"). The current method clusters all information and names
each cluster by its most enriched label (cluster_all_select, curated controls: held-out F1 0.294, time
split 0.043). E18 asks whether learning each label directly from the same information does better,
with calibrated confidence, against the baselines a reviewer asks for.

Information: exactly the views of the chosen cluster_all strategy (data 0.0.15.0, RNA-seq against
matched controls + centred, columns measured in >= 20 % of genes); every column circular for ANY
benchmark label is left out (E15 union: place view and lopit columns, cell-cycle columns, each label's
own dataset); lit_* / paper counts / label columns are never features (audited in features.json).

Split: the E7 untouched 20 % of gene families (`fin`) is the test set; choices (decision rule, binary
threshold, calibration) are made on 5-fold family-held-out out-of-fold predictions on development
families (`dev`). No family is on both sides.

Methods per label (each fit on training genes only):
  knn_int       kNN (k 15, cosine) on the integrated whitened embedding the clustering uses;
  lp_int        label spreading on the kNN graph of that embedding (transductive);
  gbm           gradient boosting on every view (PCA <= 20 per view, missing kept missing);
  knn:<view>    kNN on one view; gbm:<view> boosting on one view (single data types);
  stack_views   logistic regression on the per-view kNN votes (a learned, per-label view weighting);
  stack_all     logistic regression on per-view kNN + gbm + knn_int + lp_int;
  stack_all_ortho  stack_all plus the orthology baseline;
Baselines: ortho (labels copied from orthologs: ortholopit niche, KEGG, STRING and CORUM copied by
orthology, the target itself left out; logistic regression on their one-hot), esm_1nn (sequence
nearest neighbour), cluster naming (the current partitions), shuffled labels (training labels permuted,
3 seeds), shuffled genes (feature rows permuted, 3 seeds).

Time split (primary realistic test): literature_findings.parquet (Affinage, data 0.0.15.0) dates each
finding by its paper year. compartment: genes whose first localisation finding is 2024+ are the test
set, trained on genes whose first one is before 2024 (same protocol as cluster_fig_v2 timesplit).
host-facing: genes whose first finding of any kind is 2024+ are the test set (host-facing if a 2024+
host-facing finding names them), trained on genes studied before 2024 with labels from pre-2024
findings only. Arms as above, plus gbm/stack with the place view (hyperLOPIT 2020 measurements are
legitimately available before 2024 for this test).

Stages (each resumable: one npz per task, DONE markers):
  features  ->  tasks (parallel over label x arm)  ->  score  ->  figure

    python scripts/infer_bench/e18_label_transfer.py --out DIR [--stages features,tasks,score,figure] [--jobs N]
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

REL = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0"
CUTOFF = 2024
K = 15
VIEW_PCA = 20
MIN_TRAIN = 3
SEEDS_CTRL = (0, 1, 2)
COVERAGES = (0.10, 0.25, 0.50)
THRESHOLDS = (0.5, 0.6, 0.7, 0.8, 0.9)
FORBIDDEN = ("lit_", "n_papers", "string_", "corum", "kegg", "ortholopit", "compartment", "lopit",
             "cellcycle", "host_facing", "screen_any_phenotype", "ec_number")
ORTHO_LABELS = ("hyperLOPIT niche (copied by orthology)", "KEGG pathway (copied by orthology)",
                "interaction module (STRING, copied by orthology)", "complex (CORUM human, copied by orthology)")
STAGES = ("features", "tasks", "score", "figure")


# ============================================================================================ features
def build_features(out, log):
    """Views of the chosen clustering strategy, the integrated embedding, labels, splits, partitions."""
    import cluster_fig_v2 as CF
    import e0_harness as H
    import e7_inference as E7
    ctx = CF.Ctx(log)
    CA = ctx.CA
    table_views = CA.feature_views(ctx.nodes, ctx.drop, min_cover=ctx.cfg["min_cover"])
    extras = {**ctx.extra, **ctx.ev}
    extras = {v: X for v, X in extras.items() if CA._covered(X) >= CA.MIN_GENES}
    chosen = CA.choose_views(list(table_views) + list(extras), "all")
    w = CA.default_weights(chosen)
    w.update({k: float(v) for k, v in ctx.weights().items() if k in w})
    used = {v: table_views[v] for v in chosen if v in table_views and w[v] > 0}
    used_x = {v: extras[v] for v in chosen if v in extras and w[v] > 0}
    blocks = CA.view_blocks(ctx.nodes, used, used_x)
    E, rows = CA.embed(blocks, w)
    cols = sorted({c for cc in used.values() for c in cc})
    bad = [c for c in cols if any(c.lower().startswith(p) or p in c.lower() for p in FORBIDDEN)]
    if bad:
        raise SystemExit(f"circular or label columns among the features: {bad}")
    # place view kept aside for the time-split arm only (hyperLOPIT 2020 measurements)
    allv = CA.feature_views(ctx.nodes, set(), min_cover=0.0)
    place_cols = [c for c in allv.get("place", []) if c.startswith("lopit") and
                  pd.api.types.is_numeric_dtype(ctx.nodes[c])]
    place = CA.block(ctx.nodes[place_cols].to_numpy(float)) if place_cols else None
    fam = H.families(ctx.nodes13)
    fin = E7.final_split(fam)
    labels = {n: (np.asarray(y, object), kind) for n, (y, kind) in ctx.labels.items()}
    _n, _v, _e, L = H.load()
    import e1_information as E1
    L.update(E1.added_labels(_n))
    ortho = {n: np.asarray(L[n][0], object) for n in ORTHO_LABELS if n in L}
    parts = ctx.final_parts()
    ts = time_labels(ctx.ids)
    feats = {"blocks": {v: b.astype(np.float32) for v, b in blocks.items()}, "weights": w,
             "E": E.astype(np.float32), "rows": rows, "place": place, "ids": ctx.ids, "fam": fam,
             "fin": fin, "labels": labels, "ortho": ortho, "parts": parts, "time": ts}
    pickle.dump(feats, open(os.path.join(out, "features.pkl"), "wb"), protocol=4)
    audit = {"views": {v: (cc if v in used else f"extra view, {blocks[v].shape[1]} features")
                       for v, cc in {**used, **{x: None for x in used_x}}.items()},
             "weights": w, "columns": len(cols), "left_out_circular": sorted(ctx.drop),
             "forbidden_patterns_checked": FORBIDDEN, "place_columns_time_split_arm": place_cols,
             "genes": int(len(ctx.ids)), "embedding_rows": int(len(rows)), "embedding_dims": int(E.shape[1]),
             "dev_genes": int((~fin).sum()), "fin_genes": int(fin.sum()),
             "time_split": {k: {"train": int(np.sum(v[1] & pd.notna(v[0]))), "test": int(np.sum(v[2] & pd.notna(v[0]))),
                                "test_with_family_in_train": int(np.isin(fam[v[2] & pd.notna(v[0])],
                                                                         fam[v[1] & pd.notna(v[0])]).sum())}
                            for k, v in ts.items()}}
    json.dump(audit, open(os.path.join(out, "features.json"), "w"), indent=1, default=str)
    log(f"features: {len(blocks)} views, {len(cols)} table columns, E {E.shape}, place {len(place_cols)} cols")


def time_labels(ids):
    """{name: (labels, train mask, test mask)} for the literature time split."""
    f = pd.read_parquet(f"{REL}/literature_affinage/literature_findings.parquet")
    f = f[f["year"].notna() & f["gene_id"].notna()].copy()
    out = {}
    loc = f[(f["kind"] == "localisation") & f["compartment"].astype(str).str.len().gt(0)
            & ~f["compartment"].astype(str).str.contains(r"\|")]
    first = loc.sort_values("year").drop_duplicates("gene_id")
    counts = first["compartment"].value_counts()
    first = first[first["compartment"].map(counts) >= 5].set_index("gene_id").reindex(ids)
    y = first["compartment"].astype(object).where(first["compartment"].notna(), None).to_numpy()
    yr = first["year"].to_numpy(float)
    out["compartment (papers), time split"] = (y, np.nan_to_num(yr, nan=9999) < CUTOFF,
                                               np.nan_to_num(yr, nan=0) >= CUTOFF)
    firstany = f.groupby("gene_id")["year"].min().reindex(ids).to_numpy(float)
    pre = f[f["year"] < CUTOFF]
    post = f[f["year"] >= CUTOFF]
    hf_pre = set(pre.loc[pre["kind"] == "host_facing", "gene_id"])
    hf_post = set(post.loc[post["kind"] == "host_facing", "gene_id"])
    train = np.nan_to_num(firstany, nan=9999) < CUTOFF
    test = np.nan_to_num(firstany, nan=0) >= CUTOFF
    y = np.full(len(ids), None, object)
    y[train] = np.where(np.isin(ids[train], list(hf_pre)), "host-facing", "not host-facing")
    y[test] = np.where(np.isin(ids[test], list(hf_post)), "host-facing", "not host-facing")
    out["host-facing (papers), time split"] = (y, train, test)
    return out


# ============================================================================================ models
def classes_of(y, train):
    c = pd.Series(y[train & pd.notna(y)]).value_counts()
    return c


def knn_probs(X, y, train, test, classes, k=K, metric="cosine"):
    """Vote shares of the k nearest training genes; genes X does not cover get the training prior."""
    from sklearn.neighbors import NearestNeighbors
    prior = np.array([(y[train] == c).mean() for c in classes])
    P = np.tile(prior, (int(test.sum()), 1))
    ok = ~np.isnan(X).any(axis=1)
    tr = np.flatnonzero(train & ok & pd.notna(y))
    te = np.flatnonzero(ok[test])
    if len(tr) <= k or not len(te):
        return P
    nn = NearestNeighbors(n_neighbors=k, metric=metric).fit(X[tr])
    dist, ind = nn.kneighbors(X[np.flatnonzero(test)[te]])
    ytr = y[tr][ind]
    if k == 1:                                          # nearest neighbour: similarity-weighted one-hot
        sim = np.clip(1 - dist[:, 0], 0, 1)[:, None]
        oh = np.stack([(ytr[:, 0] == c) for c in classes], axis=1).astype(float)
        P[te] = sim * oh + (1 - sim) * prior
    else:
        P[te] = np.stack([(ytr == c).mean(axis=1) for c in classes], axis=1)
    return P


def spread_probs(E, rows, y, train, test, classes):
    from sklearn.semi_supervised import LabelSpreading
    prior = np.array([(y[train] == c).mean() for c in classes])
    P = np.tile(prior, (int(test.sum()), 1))
    code = {c: i for i, c in enumerate(classes)}
    lab = np.full(len(rows), -1)
    tr = train[rows] & pd.notna(y[rows])
    lab[tr] = [code.get(v, -1) for v in y[rows][tr]]
    m = LabelSpreading(kernel="knn", n_neighbors=K, alpha=0.5, max_iter=60).fit(E, lab)
    D = np.zeros((len(rows), len(classes)))
    D[:, m.classes_[m.classes_ >= 0]] = m.label_distributions_[:, m.classes_ >= 0]
    full = np.full((len(y), len(classes)), np.nan)
    full[rows] = D
    sub = full[test]
    good = ~np.isnan(sub).any(axis=1) & (sub.sum(axis=1) > 0)
    P[good] = sub[good] / sub[good].sum(axis=1, keepdims=True)
    return P


def gbm_probs(X, y, train, test, classes, seed=0):
    from sklearn.ensemble import HistGradientBoostingClassifier
    prior = np.array([(y[train] == c).mean() for c in classes])
    tr = train & pd.notna(y) & np.isin(y, classes) & ~np.isnan(X).all(axis=1)
    keep = [c for c in classes if (y[tr] == c).sum() >= MIN_TRAIN]
    P = np.tile(prior, (int(test.sum()), 1)) * 0
    if len(keep) < 2:
        return np.tile(prior, (int(test.sum()), 1))
    tr &= np.isin(y, keep)
    m = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.08, max_leaf_nodes=15, min_samples_leaf=15,
                                       l2_regularization=1.0, class_weight="balanced", early_stopping=False,
                                       random_state=seed)
    m.fit(X[tr], y[tr].astype(str))
    pr = m.predict_proba(X[test])
    for j, c in enumerate(m.classes_):
        P[:, classes.index(c)] = pr[:, j]
    return P


def lr_probs(Z, y, train, test, classes, C=0.5):
    """Logistic regression (balanced) on meta features or one-hot columns."""
    from sklearn.linear_model import LogisticRegression
    prior = np.array([(y[train] == c).mean() for c in classes])
    tr = train & pd.notna(y) & np.isin(y, classes)
    keep = [c for c in classes if (y[tr] == c).sum() >= 2]
    if len(keep) < 2 or Z.shape[1] == 0:
        return np.tile(prior, (int(test.sum()), 1))
    tr &= np.isin(y, keep)
    m = LogisticRegression(C=C, class_weight="balanced", max_iter=3000)
    m.fit(Z[tr], y[tr].astype(str))
    pr = m.predict_proba(Z[test])
    P = np.zeros((int(test.sum()), len(classes)))
    for j, c in enumerate(m.classes_):
        P[:, classes.index(c)] = pr[:, j]
    return P


def view_pca(blocks):
    """Per-view PCA (<= VIEW_PCA components) on covered genes; uncovered genes stay NaN."""
    from sklearn.decomposition import PCA
    out = {}
    for v, B in blocks.items():
        ok = ~np.isnan(B).any(axis=1)
        k = min(VIEW_PCA, B.shape[1], max(int(ok.sum()) - 1, 1))
        Z = np.full((len(B), k), np.nan, np.float32)
        Z[ok] = PCA(n_components=k, random_state=0).fit_transform(B[ok]) if B.shape[1] > k else B[ok]
        out[v] = Z
    return out


def onehot(ortho, skip):
    cols = []
    for n, v in ortho.items():
        if n == skip:
            continue
        s = pd.Series(v).astype(object)
        vc = s.value_counts()
        for c in vc.index[vc >= 5]:
            cols.append((s == c).to_numpy(float))
    return np.stack(cols, axis=1) if cols else np.zeros((len(next(iter(ortho.values()))), 0))


def run_split(F, name, y, train, test, folds, arm, extra_place=False, per_view_gbm=True):
    """Every method on one split: OOF predictions over training genes (family folds) and test predictions.

    Returns {method: (P_oof over train genes, P_test)} and the class list."""
    classes = list(classes_of(y, train).index)
    Vp = F["vpca"]
    Xg = np.hstack([Vp[v] for v in Vp])
    if extra_place and F["place_pca"] is not None:
        Xg = np.hstack([Xg, F["place_pca"]])
    O = F["ortho_oh"].get(name)
    tri = np.flatnonzero(train)
    res = {}

    def both(fn):
        oof = np.full((len(tri), len(classes)), np.nan)
        for f in np.unique(folds[tri]):
            te_m = np.zeros(len(y), bool); te_m[tri[folds[tri] == f]] = True
            tr_m = train & ~te_m
            oof[folds[tri] == f] = fn(tr_m, te_m)
        return oof, fn(train, test)

    res["knn_int"] = both(lambda a, b: knn_probs(F["Efull"], y, a, b, classes))
    res["lp_int"] = both(lambda a, b: spread_probs(F["E"], F["rows"], y, a, b, classes))
    res["gbm"] = both(lambda a, b: gbm_probs(Xg, y, a, b, classes))
    for v in Vp:
        res[f"knn:{v}"] = both(lambda a, b, v=v: knn_probs(Vp[v], y, a, b, classes))
        if per_view_gbm:
            res[f"gbm:{v}"] = both(lambda a, b, v=v: gbm_probs(Vp[v], y, a, b, classes))
    if "esm" in Vp:
        res["esm_1nn"] = both(lambda a, b: knn_probs(F["blocks"]["esm"], y, a, b, classes, k=1))
    if O is not None and O.shape[1]:
        res["ortho"] = both(lambda a, b: lr_probs(O, y, a, b, classes))
    # stacks: meta features = OOF base predictions on training genes, test-fit predictions on test genes
    def stack(keys):
        Ztr = np.hstack([res[k][0] for k in keys])
        Zte = np.hstack([res[k][1] for k in keys])
        Z = np.zeros((len(y), Ztr.shape[1])); Z[tri] = Ztr
        te_idx = np.flatnonzero(test); Z[te_idx] = Zte
        oof = np.full((len(tri), len(classes)), np.nan)
        for f in np.unique(folds[tri]):
            te_m = np.zeros(len(y), bool); te_m[tri[folds[tri] == f]] = True
            oof[folds[tri] == f] = lr_probs(Z, y, train & ~te_m, te_m, classes)
        return oof, lr_probs(Z, y, train, test, classes)
    vk = [f"knn:{v}" for v in Vp]
    res["stack_views"] = stack(vk)
    if per_view_gbm:
        res["stack_views_gbm"] = stack([f"gbm:{v}" for v in Vp])
    res["stack_all"] = stack(vk + ["gbm", "knn_int", "lp_int"])
    if "ortho" in res:
        res["stack_all_ortho"] = stack(vk + ["gbm", "knn_int", "lp_int", "ortho"])
    return res, classes


# ============================================================================================ tasks
def load_features(out):
    F = pickle.load(open(os.path.join(out, "features.pkl"), "rb"))
    n = len(F["ids"])
    Ef = np.full((n, F["E"].shape[1]), np.nan, np.float32)
    Ef[F["rows"]] = F["E"]
    F["Efull"] = Ef
    F["vpca"] = view_pca(F["blocks"])
    F["place_pca"] = view_pca({"place": F["place"]})["place"] if F["place"] is not None else None
    F["ortho_oh"] = {nm: onehot(F["ortho"], nm) for nm in list(F["labels"]) + list(F["time"])}
    return F


def permute_genes(F, seed):
    """A copy of the feature side with gene rows permuted (one permutation for every view)."""
    G = dict(F)
    p = np.random.default_rng(1000 + seed).permutation(len(F["ids"]))
    G["Efull"] = F["Efull"][p]
    G["vpca"] = {v: Z[p] for v, Z in F["vpca"].items()}
    G["blocks"] = {v: B[p] for v, B in F["blocks"].items()}
    G["place_pca"] = None if F["place_pca"] is None else F["place_pca"][p]
    G["ortho_oh"] = {k: O[p] for k, O in F["ortho_oh"].items()}
    rows_mask = np.zeros(len(p), bool); rows_mask[F["rows"]] = True
    inv = np.argsort(p)
    newrows = np.sort(inv[F["rows"]])
    G["rows"] = newrows
    G["E"] = F["Efull"][p][newrows]
    return G


def task_list(F):
    tasks = []
    for name in F["labels"]:
        tasks.append(("label", name, "real", 0))
        for s in SEEDS_CTRL:
            tasks.append(("label", name, "shuffled labels", s))
            tasks.append(("label", name, "shuffled genes", s))
    for name in F["time"]:
        tasks.append(("time", name, "real", 0))
        tasks.append(("time", name, "real + place view", 0))
        for s in SEEDS_CTRL:
            tasks.append(("time", name, "shuffled labels", s))
            tasks.append(("time", name, "shuffled genes", s))
    return tasks


def task_file(out, t):
    safe = "".join(ch if ch.isalnum() else "_" for ch in f"{t[0]}_{t[1]}_{t[2]}_{t[3]}")
    return os.path.join(out, "tasks", safe + ".pkl")


def run_task(out, t):
    path = task_file(out, t)
    if os.path.exists(path):
        return path
    import threadpoolctl
    threadpoolctl.threadpool_limits(1)
    F = load_features_cached(out)
    kind_, name, arm, seed = t
    folds_all = __import__("e0_harness").family_folds(F["fam"], 5, 0)
    if kind_ == "label":
        y, kind = F["labels"][name]
        train, test = ~F["fin"], F["fin"].copy()
        test &= pd.notna(y)
    else:
        y, train, test = F["time"][name]
        kind = "binary" if "host-facing" in name else "categorical"
        train = train & pd.notna(y)
        test = test & pd.notna(y)
    y = np.asarray(y, object).copy()
    G = F
    if arm == "shuffled labels":
        m = train & pd.notna(y)
        y[m] = np.random.default_rng(4242 + seed).permutation(y[m])
    elif arm == "shuffled genes":
        G = permute_genes(F, seed)
    t0 = time.time()
    res, classes = run_split(G, name, y, train, test, folds_all, arm, extra_place=(arm == "real + place view"),
                             per_view_gbm=(arm == "real"))
    pickle.dump({"task": t, "kind": kind, "classes": classes, "res": res,
                 "train_idx": np.flatnonzero(train), "test_idx": np.flatnonzero(test),
                 "seconds": time.time() - t0}, open(path + ".tmp", "wb"), protocol=4)
    os.replace(path + ".tmp", path)
    return path


_FCACHE = {}


def load_features_cached(out):
    if out not in _FCACHE:
        _FCACHE[out] = load_features(out)
    return _FCACHE[out]


def run_tasks(out, jobs, log, only=None):
    os.makedirs(os.path.join(out, "tasks"), exist_ok=True)
    F = pickle.load(open(os.path.join(out, "features.pkl"), "rb"))
    tasks = [t for t in task_list(F) if not os.path.exists(task_file(out, t))]
    if only:
        tasks = [t for t in tasks if t[1] in only and t[2] in ("real",)][:len(only)]
    log(f"tasks: {len(tasks)} to run on {jobs} workers")
    from joblib import Parallel, delayed
    # real arms first (they carry per-view boosting and take longest)
    tasks.sort(key=lambda t: (t[2] != "real", t[0]))
    for i, p in enumerate(Parallel(n_jobs=jobs, backend="loky", return_as="generator_unordered")(
            delayed(run_task)(out, t) for t in tasks)):
        log(f"task {i + 1}/{len(tasks)}: {os.path.basename(p)}")


# ============================================================================================ scoring
def decide(P, classes, kind, rule, thr=None, prior=None):
    """(predicted class index or -1 for no call, confidence of that call). rule "prior": votes divided by
    the training frequency of each class (balanced), then renormalised."""
    if kind == "binary":
        pos = classes.index(classes[-1])                    # minority class in training, as recovery_f1
        conf = P[:, pos]
        return np.where(conf >= thr, pos, -1), conf
    Q = P / np.maximum(prior, 1e-9)[None, :] if rule == "prior" else P
    Q = Q / np.maximum(Q.sum(axis=1, keepdims=True), 1e-12)
    return Q.argmax(axis=1), Q.max(axis=1)


def prf(pred, y, classes, kind):
    """Macro precision, recall, F1 with the recovery_f1 conventions (binary: the minority class only;
    a class absent from the test genes scores F1 0)."""
    cl = [classes[-1]] if kind == "binary" else classes
    Ps, Rs, F1 = [], [], []
    for c in cl:
        j = classes.index(c)
        truth = y == c
        pr = pred == j
        tp = int((truth & pr).sum())
        p = tp / pr.sum() if pr.sum() else 0.0
        r = tp / truth.sum() if truth.sum() else np.nan
        Ps.append(p)
        if np.isfinite(r):
            Rs.append(r)
        F1.append(2 * p * r / (p + r) if (p + r) and np.isfinite(r) else 0.0)
    return float(np.mean(Ps)), float(np.mean(Rs)) if Rs else np.nan, float(np.mean(F1))


def best_threshold(conf, truth):
    best, bt = -1, 0.5
    for t in np.unique(np.quantile(conf, np.linspace(0.5, 0.995, 120))):
        pr = conf >= t
        tp = (pr & truth).sum()
        f = 2 * tp / (pr.sum() + truth.sum()) if (pr.sum() + truth.sum()) else 0
        if f > best:
            best, bt = f, t
    return bt


def coverage_precision(conf, correct, called, kind, n_pos):
    out = {}
    order = np.argsort(-conf, kind="stable")
    for q in COVERAGES:
        n = max(1, int(round(q * (n_pos if kind == "binary" else len(conf)))))
        out[f"precision_at_{int(q * 100)}pct"] = float(correct[order[:n]].mean()) if len(conf) else np.nan
    return out


def iso_fit(conf, correct):
    from sklearn.isotonic import IsotonicRegression
    return IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(conf, correct.astype(float))


def score_task(d, y_all):
    """Rows of per-method scores for one task file."""
    classes, kind = d["classes"], d["kind"]
    tr, te = d["train_idx"], d["test_idx"]
    ytr, yte = y_all[tr], y_all[te]
    rows, calib = [], []
    pos = classes[-1]
    for m, (oof, Pte) in d["res"].items():
        ok = ~np.isnan(oof).any(axis=1) & pd.notna(ytr)
        if kind == "binary":
            thr = best_threshold(oof[ok][:, -1], ytr[ok] == pos)
            rule = f"threshold {thr:.3f}"
            pd_tr, cf_tr = decide(oof[ok], classes, kind, None, thr)
            pd_te, cf_te = decide(Pte, classes, kind, None, thr)
            cor_tr = (ytr[ok] == pos)
            cor_te = (yte == pos)
        else:
            prior = np.array([(ytr == c).mean() for c in classes])
            f_arg = prf(decide(oof[ok], classes, kind, "argmax")[0], ytr[ok], classes, kind)[2]
            f_pri = prf(decide(oof[ok], classes, kind, "prior", prior=prior)[0], ytr[ok], classes, kind)[2]
            rule = "prior" if f_pri > f_arg else "argmax"
            pd_tr, cf_tr = decide(oof[ok], classes, kind, rule, prior=prior)
            pd_te, cf_te = decide(Pte, classes, kind, rule, prior=prior)
            cl = np.array(classes, object)
            cor_tr = cl[pd_tr] == ytr[ok]
            cor_te = cl[pd_te] == yte
        p_d, r_d, f_d = prf(pd_tr, ytr[ok], classes, kind)
        p_t, r_t, f_t = prf(pd_te, yte, classes, kind)
        n_pos = int((yte == pos).sum())
        row = {"method": m, "rule": rule, "dev_f1": f_d, "dev_precision": p_d, "dev_recall": r_d,
               "f1": f_t, "precision": p_t, "recall": r_t, "test_genes": len(te), "classes": len(classes)}
        row.update(coverage_precision(cf_te, cor_te, pd_te >= 0, kind, n_pos))
        # calibration: isotonic map of confidence -> P(correct) fitted on development OOF, applied to test
        iso = iso_fit(cf_tr, cor_tr)
        cal_te = iso.predict(cf_te)
        cal_tr = iso.predict(cf_tr)
        for X in THRESHOLDS:
            for part, cal, cor in (("dev", cal_tr, cor_tr), ("test", cal_te, cor_te)):
                sel = cal >= X
                row[f"{part}_cov_at_{X}"] = float(sel.mean())
                row[f"{part}_prec_at_{X}"] = float(cor[sel].mean()) if sel.any() else np.nan
        bins = np.clip((cal_te * 10).astype(int), 0, 9)
        for b in range(10):
            s = bins == b
            if s.any():
                calib.append({"method": m, "bin": b, "n": int(s.sum()), "mean_calibrated": float(cal_te[s].mean()),
                              "observed": float(cor_te[s].mean())})
        rows.append(row)
    return rows, calib


def cluster_rows(F, name, y, kind, train, test):
    """The current method: clusters enriched (BH q < 0.05, training genes) name their genes."""
    import e11_optimize as E11
    out = []
    for seed, part in F["parts"].items():
        f1 = E11.recovery_f1(part, y, kind, train, test)[0]
        out.append({"method": "cluster naming (current)", "seed": seed, "f1": f1})
    return out


def score_all(out, log):
    F = pickle.load(open(os.path.join(out, "features.pkl"), "rb"))
    rows, cal = [], []
    for t in task_list(F):
        p = task_file(out, t)
        if not os.path.exists(p):
            continue
        d = pickle.load(open(p, "rb"))
        kind_, name, arm, seed = t
        if kind_ == "label":
            y = np.asarray(F["labels"][name][0], object).copy()
        else:
            y = np.asarray(F["time"][name][0], object).copy()
        if arm == "shuffled labels":       # the test labels stay true; only training labels were permuted
            trm = np.zeros(len(y), bool); trm[d["train_idx"]] = True
            m = trm & pd.notna(y)
            yp = y.copy(); yp[m] = np.random.default_rng(4242 + seed).permutation(y[m])
            y = np.where(trm, yp, y)
        r, c = score_task(d, y)
        for x in r:
            x.update({"split": kind_, "label": name, "arm": arm, "seed": seed, "kind": d["kind"]})
        for x in c:
            x.update({"split": kind_, "label": name, "arm": arm, "seed": seed})
        rows += r
        cal += c
    T = pd.DataFrame(rows)
    # current method on the same splits
    C = []
    import e11_optimize as E11
    for name, (y, kind) in F["labels"].items():
        y = np.asarray(y, object)
        for seed, part in F["parts"].items():
            tr, te = ~F["fin"], F["fin"]
            p_, r_, f_ = cluster_prf(part, y, kind, tr, te, E11)
            C.append({"split": "label", "label": name, "arm": "real", "seed": seed, "method": "cluster naming (current)",
                      "f1": f_, "precision": p_, "recall": r_, "kind": kind})
    for name, (y, tr, te) in F["time"].items():
        kind = "binary" if "host-facing" in name else "categorical"
        for seed, part in F["parts"].items():
            p_, r_, f_ = cluster_prf(part, np.asarray(y, object), kind, tr, te, E11)
            C.append({"split": "time", "label": name, "arm": "real", "seed": seed, "method": "cluster naming (current)",
                      "f1": f_, "precision": p_, "recall": r_, "kind": kind})
    T = pd.concat([T, pd.DataFrame(C)], ignore_index=True)
    T.to_csv(os.path.join(out, "scores.csv"), index=False)
    pd.DataFrame(cal).to_csv(os.path.join(out, "reliability.csv"), index=False)
    summarise(out, T, F, log)


def cluster_prf(part, y, kind, train, val, E11):
    """recovery_f1 of the current method, with its precision and recall (same calls)."""
    from scipy.stats import hypergeom
    import e1_information as E1
    tr = train & pd.notna(y) & (part >= 0)
    counts = pd.Series(y[tr]).value_counts()
    classes = [counts.index[-1]] if kind == "binary" else list(counts.index)
    N = int(tr.sum())
    keys, ps = [], []
    for k in np.unique(part[tr]):
        m = tr & (part == k)
        n = int(m.sum())
        for cls in classes:
            x = int((y[m] == cls).sum())
            if x:
                keys.append((k, cls)); ps.append(hypergeom.sf(x - 1, N, int(counts[cls]), n))
    q = E1.bh(np.array(ps)) if ps else np.array([])
    enr = {}
    for (k, cls), qq in zip(keys, q):
        if qq < 0.05:
            enr.setdefault(cls, set()).add(k)
    va = val & pd.notna(y)
    P, R, F = [], [], []
    for cls in classes:
        truth = va & (y == cls)
        pred = va & np.isin(part, list(enr.get(cls, set())))
        tp = int((truth & pred).sum())
        p = tp / pred.sum() if pred.sum() else 0.0
        r = tp / truth.sum() if truth.sum() else np.nan
        P.append(p)
        if np.isfinite(r):
            R.append(r)
        F.append(2 * p * r / (p + r) if (p + r) and np.isfinite(r) else 0.0)
    f_ref = E11.recovery_f1(part, y, kind, train, val)[0]
    assert abs(f_ref - np.mean(F)) < 1e-9, (f_ref, np.mean(F))
    return float(np.mean(P)), float(np.mean(R)) if R else np.nan, float(np.mean(F))


def summarise(out, T, F, log):
    res = {"protocol": __doc__.split("Stages")[0].strip()}
    real = T[T["arm"].isin(["real", "real + place view"])]
    agg = {}
    for split in ("label", "time"):
        R = real[real["split"] == split]
        m = (R.groupby(["arm", "method"])[["f1", "precision", "recall", "dev_f1", "precision_at_10pct",
                                            "precision_at_25pct", "precision_at_50pct"]].mean()
             .reset_index())
        m["key"] = m["arm"] + "|" + m["method"]
        agg[split] = m
        for arm in ("shuffled labels", "shuffled genes"):
            S = T[(T["split"] == split) & (T["arm"] == arm)]
            s = S.groupby("method")[["f1", "precision", "recall"]].mean().reset_index()
            s["key"] = arm + "|" + s["method"]
            s["arm"] = arm
            agg[split] = pd.concat([agg[split], s], ignore_index=True)
    lab = agg["label"].set_index("key")
    dev_best = lab[(lab["arm"] == "real") & lab["dev_f1"].notna()]["dev_f1"].idxmax()
    res["chosen_on_dev"] = dev_best
    res["heldout_families"] = lab.round(4).drop(columns="key", errors="ignore").reset_index().to_dict("records")
    res["time_split"] = agg["time"].round(4).to_dict("records")
    per = real[real["split"] == "label"].pivot_table(index="label", columns="method", values="f1", aggfunc="mean")
    per.round(4).to_csv(os.path.join(out, "per_label_f1.csv"))
    tper = real[real["split"] == "time"].pivot_table(index=["label", "arm"], columns="method", values="f1",
                                                     aggfunc="mean")
    tper.round(4).to_csv(os.path.join(out, "time_split_f1.csv"))
    best = dev_best.split("|", 1)[1]
    B = real[(real["split"] == "label") & (real["method"] == best)]
    cols = [c for c in B.columns if c.startswith(("dev_prec_at_", "test_prec_at_", "dev_cov_at_", "test_cov_at_",
                                                  "precision_at_"))]
    B[["label", "f1", "precision", "recall"] + cols].round(4).to_csv(os.path.join(out, "best_per_label.csv"), index=False)
    res["best_method_per_label"] = B[["label", "f1", "precision", "recall", "precision_at_10pct",
                                      "precision_at_25pct", "precision_at_50pct", "test_prec_at_0.8",
                                      "test_cov_at_0.8"]].round(3).to_dict("records")
    tb = real[(real["split"] == "time") & (real["method"] == best)]
    res["best_method_time_split"] = tb[["label", "arm", "f1", "precision", "recall", "precision_at_10pct",
                                        "precision_at_25pct", "precision_at_50pct", "test_prec_at_0.8",
                                        "test_cov_at_0.8"]].round(3).to_dict("records")
    agg["label"].round(4).to_csv(os.path.join(out, "summary_heldout.csv"), index=False)
    agg["time"].round(4).to_csv(os.path.join(out, "summary_time.csv"), index=False)
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1, default=str)
    log(f"chosen on development families: {dev_best}")


# ============================================================================================ figure
def figure(out, log):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    T = pd.read_csv(os.path.join(out, "scores.csv"))
    res = json.load(open(os.path.join(out, "results.json")))
    best = "stack_all"        # integration without orthology-copied annotations (those are labels)
    show = ["stack_all_ortho", "stack_all", "gbm", "knn_int", "lp_int", "ortho", "esm_1nn", "cluster naming (current)"]
    show = list(dict.fromkeys(show))
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
    plt.rcParams.update({"font.size": 7})
    for ax, split, title in ((axes[0], "label", "Held-out gene families"), (axes[1], "time", "Time split: compartments 2024-26 (48 genes)")):
        T_ = T[~T["label"].astype(str).str.startswith("host-facing (papers), time")]   # 2 positives only
        R = T_[(T_["split"] == split) & (T_["arm"] == "real")]
        vals = [R[R["method"] == m]["f1"].mean() for m in show]
        sh = T_[(T_["split"] == split) & (T_["arm"] == "shuffled labels") & (T_["method"] == best)]["f1"].mean()
        sg = T_[(T_["split"] == split) & (T_["arm"] == "shuffled genes") & (T_["method"] == best)]["f1"].mean()
        names = show + ["shuffled labels", "shuffled genes"]
        vals += [sh, sg]
        colors = ["#8DA0CB", "#4C72B0"] + ["#8DA0CB"] * (len(show) - 3) + ["#DD8452"] + ["#BBBBBB"] * 2
        ax.barh(range(len(names)), vals, color=colors, alpha=0.6, height=0.6)
        ax.set_yticks(range(len(names)), names if split == "label" else [""] * len(names), fontsize=6)
        ax.invert_yaxis()
        ax.set_xlabel("macro F1 (mean over labels)", fontsize=7)
        ax.set_title(title, fontsize=7)
    cov = [10, 25, 50]
    for m, col in ((best, "#4C72B0"), ("ortho", "#55A868"), ("esm_1nn", "#C44E52")):
        R = T[(T["split"] == "label") & (T["arm"] == "real") & (T["method"] == m) & (T["kind"] == "categorical")]
        axes[2].plot(cov, [R[f"precision_at_{c}pct"].mean() for c in cov], "o-", color=col, label=m, ms=3)
    axes[2].set_xlabel("coverage (% of test genes,\nmost confident first)", fontsize=7)
    axes[2].tick_params(labelsize=6)
    axes[2].set_ylabel("precision", fontsize=7)
    axes[2].set_title("Precision vs coverage\n(categorical labels, held-out families)", fontsize=7)
    axes[2].legend(fontsize=6, frameon=False)
    for ax in axes[:2]:
        ax.tick_params(labelsize=6)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("DEVELOPMENT PANEL - E18 supervised label transfer", fontsize=8, color="#C44E52")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"e18_development.{ext}"), dpi=200)
    log("figure written")


# ============================================================================================ main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default=",".join(STAGES))
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--pilot", default="", help="run only the real task of these labels (';'), for timing")
    args = ap.parse_args(argv)
    stages = [s for s in args.stages.split(",") if s]
    unknown = set(stages) - set(STAGES)
    if unknown:
        raise SystemExit(f"unknown stages {sorted(unknown)}; choose from {STAGES}")
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)  # noqa: E731
    for s in stages:
        done = os.path.join(args.out, f"{s}.DONE")
        if os.path.exists(done) and not args.pilot:
            log(f"{s}: done already")
            continue
        if s == "features":
            build_features(args.out, log)
        elif s == "tasks":
            run_tasks(args.out, args.jobs, log, only=[x for x in args.pilot.split(";") if x] or None)
        elif s == "score":
            score_all(args.out, log)
        elif s == "figure":
            figure(args.out, log)
        if not args.pilot:
            open(done, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
