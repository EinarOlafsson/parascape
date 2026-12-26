"""Held-out evaluation of label prediction: every data type alone, all combined, orthology transfer and shuffled
labels, scored on the untouched 20 % of gene families (Infer benchmark E18 / E22; paper figure 1).

One implementation (Einar 2026-12-01): the learners are `methods.knn_votes`, `methods.label_spreading`,
`methods.boost_proba` and `methods.stack_proba` -- the same ones `methods.label_transfer` (the app's "Predict
labels") uses -- so a figure number and an app prediction come from the same code. This module adds what the
benchmark needs around them:

* `run_split`: every learner on one split, out-of-fold predictions over the training genes (family folds) and
  predictions for the test genes; stacks on the out-of-fold votes (`stack_all` = ParaScape);
* `score_split`: the decision rule chosen on development out-of-fold predictions (argmax or prior-balanced;
  binary labels: the F1-best threshold), macro precision / recall / F1 on held-out genes, and an isotonic map
  of confidence to the chance of being right;
* `build_inputs` / `configs` / `make_features`: the data types (`DATA_TYPES`) and RNA-seq representations;
* `run_benchmark`: inputs -> tasks -> scores (resumable, DONE markers) writing f1_per_label_long.csv,
  f1_per_label.csv, summary.csv, confidence_bins_*.csv and results.json;
* `precision_recall`: micro-averaged precision-recall curves, average precision and the compartment
  confusion table from the stored predictions (figure 1 C-E).
"""
from __future__ import annotations

import json
import os
import pickle
import re
import time

import numpy as np
import pandas as pd

from . import infer_benchmark as IB
from . import methods as M

K = M.TRANSFER_K
MIN_TRAIN = 3
#: RNA-seq representations: b centred within study, c against matched controls, d both, m median/MAD
RNA = {"b": ["rna_centred"], "c": ["rna_contrasts"], "d": ["rna_centred", "rna_contrasts"], "m": ["rna_median_mad"]}
RNA_NAMES = {"b": "centred", "c": "vs control", "d": "centred + vs control (current)", "m": "median/MAD"}
#: Study-identity correction arms (Infer benchmark E23, `batch_methods.ARMS`). Only scored when the
#: context built them (`BenchmarkContext(..., extra_rna=True)`); absent otherwise, so the default
#: benchmark is unchanged. Per-sample SCALING arms are deliberately not here: `cluster_all.block`
#: z-scores every column across genes, so housekeeping, upper-quartile, median-of-ratios and TMM are
#: absorbed exactly and cannot differ (`tests/test_batch_methods.py`).
try:  # pragma: no cover - import guard only
    from .batch_methods import ARMS as _E23_ARMS
except Exception:  # pragma: no cover
    _E23_ARMS = {}
RNA.update({k: [v[0]] for k, v in _E23_ARMS.items()})
RNA_NAMES.update({k: v[1] for k, v in _E23_ARMS.items()})
#: E24: typical variation normalisation and median of replicates, scored when the context built their views.
try:  # pragma: no cover - import guard only
    from .batch_methods import TVN_ARMS as _E24_ARMS
except Exception:  # pragma: no cover
    _E24_ARMS = {}
RNA.update({k: list(v[0]) for k, v in _E24_ARMS.items()})
RNA_NAMES.update({k: v[1] for k, v in _E24_ARMS.items()})
#: data type -> (table views, table columns, extra views); RNA-seq is handled through RNA
TYPES = {
    "ribosome profiling": (("translation",), (), ()),
    "MS abundance": (("protein_abundance",), (), ()),
    "PTM": (("modification",), (), ()),
    "IP-MS / proximity": ((), ("n_ipms_partners", "n_proximity_partners", "n_host_targets"), ()),
    "crosslinks": ((), ("n_xlink_partners",), ()),
    "chromatin": (("chromatin",), (), ()),
    "CRISPR fitness screens": (("fitness", "phenotype"), (), ()),
    "conservation": (("conservation",), (), ()),
    "between-strain variation": (("strain_variation",), (), ()),
    "lineage breadth": (("lineage",), (), ()),
    "sequence / structure": (("sequence", "structure_computed", "structure_measured", "domain"), (),
                             ("esm", "secondary_structure", "3di")),
    # The two kinds only P. falciparum has: microarrays (6,972 columns over 150 studies) and
    # published processed gene tables (78 over 4). They are not columns of a gene table and not
    # views of it, so they carry no entry here; `parascape.pf_blocks` supplies the blocks and this
    # entry only makes the kind EXIST, so "all combined" reaches them. For T. gondii both are
    # empty and nothing about the benchmark changes (`tests/test_label_benchmark.py`).
    "microarray": ((), (), ()),
    "published gene tables": ((), (), ()),
}
#: label columns never allowed among the features
FORBIDDEN = ("lit_", "n_papers", "string_", "corum", "kegg", "ortholopit", "compartment", "lopit",
             "cellcycle", "host_facing", "screen_any_phenotype", "ec_number")
BINS = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0001)
SHUFFLE_SEEDS = (0, 1)
# Cross-validation (Einar 2026-12-17, instruction 141): every held-out test is 5-fold, with the
# folds grouped by gene family so a family never sits on both sides of a split.
CV_FOLDS = 5


def cv_parts(seed):
    """Split a task seed into (fold, shuffle index), so one seed names one cv run."""
    return seed % CV_FOLDS, seed // CV_FOLDS


STAGES = ("inputs", "tasks", "score")
#: figure 1: the methods drawn as curves, as (configuration, arm, seed, learner)
PARA_CFG = "all combined | RNA vs control"
CURRENT = "all combined | RNA centred + vs control (current)"
CURVE_METHODS = {"ParaScape": [(PARA_CFG, "real", 0, "stack_all")],
                 "orthology": [(CURRENT, "real", 0, "ortho")],
                 "sequence/structure": [("sequence / structure only", "real", 0, "stack_all")],
                 "RNA-seq alone": [("RNA-seq only | vs control", "real", 0, "stack_all")],
                 "shuffled labels": [(CURRENT, "shuffled labels", 0, "stack_all"),
                                     (CURRENT, "shuffled labels", 1, "stack_all")]}
LABEL_CLASS = {"hyperLOPIT niche": "location", "compartment (papers)": "location",
               "hyperLOPIT niche (copied by orthology)": "location",
               "complex (CORUM human, copied by orthology)": "complexes",
               "enzymatic function (EC class)": "function", "KEGG pathway (copied by orthology)": "function",
               "host-facing (papers)": "host-facing", "effect on host": "host-facing",
               "interaction module (STRING, measured in Toxoplasma)": "interaction modules",
               "interaction module (STRING, copied by orthology)": "interaction modules",
               "cell-cycle phase": "cell-cycle phase"}
#: hyperLOPIT niches grouped into eight compartments (figure 1 E)
COARSE = {"nucleus - chromatin": "nucleus", "nucleus - non-chromatin": "nucleus", "nucleolus": "nucleus",
          "cytosol": "cytosol", "60S ribosome": "cytosol", "40S ribosome": "cytosol", "19S proteasome": "cytosol",
          "20S proteasome": "cytosol", "mitochondrion - membranes": "mitochondrion",
          "mitochondrion - soluble": "mitochondrion", "rhoptries": "apical secretory", "micronemes": "apical secretory",
          "dense granules": "apical secretory", "apical": "apical secretory", "IMC": "pellicle / PM / IMC",
          "PM - integral": "pellicle / PM / IMC", "PM - peripheral": "pellicle / PM / IMC",
          "tubulin cytoskeleton": "pellicle / PM / IMC", "ER": "ER", "Golgi": "Golgi / vesicles",
          "endomembrane vesicles": "Golgi / vesicles", "apicoplast": "apicoplast"}


# ============================================================================================ learners
def classes_of(y, train) -> list:
    """Classes of the labelled training genes, most frequent first."""
    return list(pd.Series(y[train & pd.notna(y)]).value_counts().index)


def view_pca(blocks: dict) -> dict:
    """Each view reduced to <= 20 principal components (float32), uncovered genes NaN (`methods.view_components`)."""
    return M.view_components(blocks, dtype=np.float32)


def onehot(ortho: dict, skip) -> np.ndarray:
    """One-hot columns (classes with >= 5 genes) of the orthology-copied labels, the target `skip` left out."""
    cols = []
    for n, v in ortho.items():
        if n == skip:
            continue
        s = pd.Series(v).astype(object)
        vc = s.value_counts()
        for c in vc.index[vc >= 5]:
            cols.append((s == c).to_numpy(float))
    return np.stack(cols, axis=1) if cols else np.zeros((len(next(iter(ortho.values()))), 0))


def run_split(F: dict, name, y, train, test, folds, extra_place=False, per_view_gbm=True):
    """Every learner on one split.

    :param F: features: "vpca" {view: components}, "Efull"/"E"/"rows" (integrated embedding), optional "blocks"
        {"esm": ...}, "place_pca", "ortho_oh" {label: one-hot}.
    :returns: ({learner: (out-of-fold P over training genes, P over test genes)}, classes)."""
    classes = classes_of(y, train)
    Vp = F["vpca"]
    Xg = np.hstack([Vp[v] for v in Vp])
    if extra_place and F.get("place_pca") is not None:
        Xg = np.hstack([Xg, F["place_pca"]])
    O = F.get("ortho_oh", {}).get(name)
    tri = np.flatnonzero(train)
    res = {}

    def both(fn):
        oof = np.full((len(tri), len(classes)), np.nan)
        for f in np.unique(folds[tri]):
            te_m = np.zeros(len(y), bool)
            te_m[tri[folds[tri] == f]] = True
            oof[folds[tri] == f] = fn(train & ~te_m, te_m)
        return oof, fn(train, test)

    res["knn_int"] = both(lambda a, b: M.knn_votes(F["Efull"], y, a, b, classes))
    res["lp_int"] = both(lambda a, b: M.label_spreading(F["E"], F["rows"], y, a, b, classes))
    res["gbm"] = both(lambda a, b: M.boost_proba(Xg, y, a, b, classes))
    for v in Vp:
        res[f"knn:{v}"] = both(lambda a, b, v=v: M.knn_votes(Vp[v], y, a, b, classes))
        if per_view_gbm:
            res[f"gbm:{v}"] = both(lambda a, b, v=v: M.boost_proba(Vp[v], y, a, b, classes))
    if "esm" in Vp:
        res["esm_1nn"] = both(lambda a, b: M.knn_votes(F["blocks"]["esm"], y, a, b, classes, k=1))
    if O is not None and O.shape[1]:
        res["ortho"] = both(lambda a, b: M.stack_proba(O, y, a, b, classes))

    def stack(keys):
        Ztr = np.hstack([res[k][0] for k in keys])
        Zte = np.hstack([res[k][1] for k in keys])
        Z = np.zeros((len(y), Ztr.shape[1]))
        Z[tri] = Ztr
        Z[np.flatnonzero(test)] = Zte
        oof = np.full((len(tri), len(classes)), np.nan)
        for f in np.unique(folds[tri]):
            te_m = np.zeros(len(y), bool)
            te_m[tri[folds[tri] == f]] = True
            oof[folds[tri] == f] = M.stack_proba(Z, y, train & ~te_m, te_m, classes)
        return oof, M.stack_proba(Z, y, train, test, classes)

    vk = [f"knn:{v}" for v in Vp]
    res["stack_views"] = stack(vk)
    if per_view_gbm:
        res["stack_views_gbm"] = stack([f"gbm:{v}" for v in Vp])
    res["stack_all"] = stack(vk + ["gbm", "knn_int", "lp_int"])
    if "ortho" in res:
        res["stack_all_ortho"] = stack(vk + ["gbm", "knn_int", "lp_int", "ortho"])
    return res, classes


# ============================================================================================ scoring
def decide(P, classes, kind, rule, thr=None, prior=None):
    """(predicted class index, -1 = no call; confidence). Binary: the minority (last) class at >= thr.
    rule "prior": votes divided by the training frequency of each class, renormalised."""
    if kind == "binary":
        conf = P[:, len(classes) - 1]
        return np.where(conf >= thr, len(classes) - 1, -1), conf
    Q = P / np.maximum(prior, 1e-9)[None, :] if rule == "prior" else P
    Q = Q / np.maximum(Q.sum(axis=1, keepdims=True), 1e-12)
    return Q.argmax(axis=1), Q.max(axis=1)


def prf(pred, y, classes, kind):
    """Macro precision, recall, F1 (binary: the minority class only; a class absent from the test genes is
    left out of recall, scores F1 0)."""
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


def best_threshold(conf, truth) -> float:
    """The confidence threshold with the best F1 (quantiles 0.5-0.995 of the confidences)."""
    best, bt = -1, 0.5
    for t in np.unique(np.quantile(conf, np.linspace(0.5, 0.995, 120))):
        pr = conf >= t
        tp = (pr & truth).sum()
        f = 2 * tp / (pr.sum() + truth.sum()) if (pr.sum() + truth.sum()) else 0
        if f > best:
            best, bt = f, t
    return bt


def score_split(d: dict, y) -> dict:
    """{learner: f1, precision, recall, calibrated confidence and correctness per test gene} for one task.

    `d`: {"classes", "kind", "res", "train_idx", "test_idx"}; the decision rule and calibration are fitted on
    the development out-of-fold predictions only."""
    from sklearn.isotonic import IsotonicRegression
    classes, kind = d["classes"], d["kind"]
    tr, te = d["train_idx"], d["test_idx"]
    out = {}
    for m, (oof, P) in d["res"].items():
        ytr, yte = y[tr], y[te]
        ok = ~np.isnan(oof).any(axis=1) & pd.notna(ytr)
        if kind == "binary":
            thr = best_threshold(oof[ok][:, -1], ytr[ok] == classes[-1])
            pidx, _ = decide(P, classes, kind, None, thr)
            c_tr, r_tr = oof[ok][:, -1], ytr[ok] == classes[-1]
            c_te, r_te = P[:, -1], yte == classes[-1]
        else:
            prior = np.array([(ytr == c).mean() for c in classes])
            fa = prf(decide(oof[ok], classes, kind, "argmax")[0], ytr[ok], classes, kind)[2]
            fp = prf(decide(oof[ok], classes, kind, "prior", prior=prior)[0], ytr[ok], classes, kind)[2]
            rule = "prior" if fp > fa else "argmax"
            p_tr, c_tr = decide(oof[ok], classes, kind, rule, prior=prior)
            pidx, c_te = decide(P, classes, kind, rule, prior=prior)
            cl = np.array(classes, object)
            r_tr, r_te = cl[p_tr] == ytr[ok], cl[pidx] == yte
        p, r, f = prf(pidx, yte, classes, kind)
        cal = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(c_tr, r_tr.astype(float)).predict(c_te)
        out[m] = {"f1": f, "precision": p, "recall": r, "cal": cal, "right": r_te,
                  "pred": pidx, "truth": yte}
    return out


# ============================================================================================ inputs
def build_inputs(ctx: "IB.BenchmarkContext", log=print) -> dict:
    """Per-data-type blocks, the RNA-seq representations, labels, families, the held-out split, products."""
    from . import expression_views as EV
    CA = ctx.CA
    views = CA.feature_views(ctx.nodes, ctx.drop, min_cover=ctx.cfg["min_cover"])
    bad = [c for cc in views.values() for c in cc if any(c.lower().startswith(p) or p in c.lower() for p in FORBIDDEN)]
    if bad:
        raise ValueError(f"label-derived columns among the features: {bad}")
    blocks, members = {}, {}
    # Every block records the names of its own columns, not only the RNA ones. Without this the
    # corpus cannot say which study or which experiment a mass-spec, chromatin or fitness column
    # came from, and anything that has to group columns by their source silently degrades to
    # RNA-only (Einar 2026-12-21). Computed views with no experiment behind them (ESM, 3Di,
    # secondary structure) get positional names, which is what they are.
    columns = {}
    #: True where a value was measured, False where block() filled it. Without this nothing can
    #: tell a measurement from an invention, and any test scored against a filled value is scoring
    #: the fill (Einar 2026-12-21).
    measured = {}
    for t, (vs, cols, xs) in TYPES.items():
        names = []
        for v in vs:
            if v in views:
                _X = ctx.nodes[views[v]].to_numpy(float)
                blocks[f"{t}:{v}"] = CA.block(_X)
                measured[f"{t}:{v}"] = CA.measured_mask(_X)
                columns[f"{t}:{v}"] = [str(c) for c in views[v]]
                names.append(f"{t}:{v}")
        if cols:
            have = [c for c in cols if c in ctx.nodes and c not in ctx.drop]
            if have:
                _X = ctx.nodes[have].to_numpy(float)
                blocks[t] = CA.block(_X)
                measured[t] = CA.measured_mask(_X)
                columns[t] = [str(c) for c in have]
                names.append(t)
        for x in xs:
            if x in ctx.extra:
                _X = np.asarray(ctx.extra[x], float)
                blocks[f"{t}:{x}"] = CA.block(_X, extra=True)
                measured[f"{t}:{x}"] = CA.measured_mask(_X, extra=True)
                E = ctx.extra[x]
                columns[f"{t}:{x}"] = ([str(c) for c in E.columns] if hasattr(E, "columns")
                                       else [f"{x}:{i}" for i in range(np.shape(E)[1])])
                names.append(f"{t}:{x}")
        members[t] = [n for n in names if (~np.isnan(blocks[n]).any(axis=1)).sum() >= CA.MIN_GENES]
    rep_name = {"b": "rna_centred", "c": "rna_contrasts", "m": "rna_median_mad"}
    # E23 arms only when the context built them; a missing arm is skipped, not faked.
    rep_name.update({k: v[0] for k, v in _E23_ARMS.items() if k in ctx.reps})
    rep_name.update({v: v for a in _E24_ARMS.values() for v in a[0] if v in ctx.reps})
    for k, nm in rep_name.items():
        frame, scale = ctx.reps[k]
        X = EV.as_view(frame, scale, ctx.ids)
        blocks[nm] = CA.view_blocks(ctx.nodes, {}, {nm: X})[nm]
        measured[nm] = CA.measured_mask(np.asarray(getattr(X, "X", X), float),
                                        extra=not getattr(X, "fill", True))
    fam = IB.families(ctx.nodes13)
    ortho = {n: np.asarray(ctx.all_labels[n][0], object) for n in IB.ORTHO_LABELS if n in ctx.all_labels}
    labels = {n: (np.asarray(y, object), kind) for n, (y, kind) in ctx.labels.items()}
    D = {"ids": ctx.ids, "fam": fam, "fin": IB.final_split(fam),
         "blocks": {k: b.astype(np.float32) for k, b in blocks.items()}, "members": members, "labels": labels,
         "ortho": ortho, "product": ctx.nodes["product"].astype(str).to_numpy() if "product" in ctx.nodes else None,
         "curated_weights": ctx.weights(), "rna_columns": {k: list(ctx.reps[k][0].columns) for k in rep_name},
         # which RUNS each RNA column is the mean of, so every per-run check (strain, species,
         # mycoplasma, stage, knockout, duplicates) can be carried to the column it describes
         "column_runs": ({str(i): str(v) for i, v in ctx.cond["run_accessions"].items()}
                         if getattr(ctx, "cond", None) is not None
                         and "run_accessions" in ctx.cond.columns else {}),
         "block_measured": {k: np.packbits(v, axis=None) for k, v in measured.items()},
         "block_measured_shape": {k: tuple(v.shape) for k, v in measured.items()},
         "block_columns": {**columns,
                           **{nm: [str(c) for c in ctx.reps[k][0].columns] for k, nm in rep_name.items()}},
         "left_out_circular": sorted(ctx.drop)}
    log(f"inputs: {len(blocks)} blocks; missing types {[t for t, m in members.items() if not m]}")
    return D


def configs(D: dict) -> dict:
    """{configuration: block names}: all combined and RNA-seq alone per representation, each data type alone."""
    allt = [n for t in TYPES for n in D["members"].get(t, [])]
    out = {}
    arms = [k for k in ("b", "c", "d", "m") if all(n in D["blocks"] for n in RNA[k])]
    arms += [k for k in (*_E23_ARMS, *_E24_ARMS) if all(n in D["blocks"] for n in RNA[k])]
    for k in arms:
        out[f"all combined | RNA {RNA_NAMES[k]}"] = allt + RNA[k]
        out[f"RNA-seq only | {RNA_NAMES[k]}"] = RNA[k]
    for t in TYPES:
        if D["members"].get(t):
            out[f"{t} only"] = D["members"][t]
    return out


def config_blocks(D: dict, cfg: str) -> list:
    """Block names of a configuration: the benchmark configurations, then the per-gene combinations of
    `evidence_combinations` (figure 1 B)."""
    cfgs = configs(D)
    if cfg in cfgs:
        return cfgs[cfg]
    from . import evidence_combinations as EC
    return {**EC.per_gene_configs(D), **EC.category_configs(D)}[cfg]


def make_features(D: dict, names) -> dict:
    """The learner features of one configuration: per-view components and the integrated embedding."""
    from . import cluster_all as CA
    blocks = {n: D["blocks"][n] for n in names}
    w = {n: float(D["curated_weights"].get(n.split(":")[-1], 0.0)) or 1.0 for n in names}
    E, rows = CA.embed(blocks, w)
    n = len(D["ids"])
    Ef = np.full((n, E.shape[1]), np.nan, np.float32)
    Ef[rows] = E
    vp = view_pca(blocks)
    for k, Z in vp.items():
        if Z.shape[1] == 1:                       # cosine on one column needs a second axis
            vp[k] = np.c_[Z, np.where(np.isnan(Z[:, 0]), np.nan, 1.0)]
    esm = [x for x in names if x.endswith(":esm")]
    return {"ids": D["ids"], "blocks": {"esm": blocks[esm[0]]} if esm else {}, "E": E.astype(np.float32),
            "rows": rows, "Efull": Ef, "vpca": vp, "place_pca": None, "ortho_oh": {}}


# ============================================================================================ tasks
def task_list(D: dict) -> list:
    """Every (configuration, label, arm, seed) task of the benchmark."""
    t = [(c, lab, "real", 0) for c in configs(D) for lab in D["labels"]]
    t += [(CURRENT, lab, "shuffled labels", s) for lab in D["labels"] for s in SHUFFLE_SEEDS]
    return t


def task_file(out, t) -> str:
    """Where one task's predictions are stored."""
    return os.path.join(out, "tasks", "".join(ch if ch.isalnum() else "_" for ch in "_".join(map(str, t))) + ".pkl")


_CACHE: dict = {}


def run_task(out, t) -> str:
    """One (configuration, label, arm, seed): learners fitted on development genes, predictions for held-out."""
    path = task_file(out, t)
    if os.path.exists(path):
        return path
    import threadpoolctl
    threadpoolctl.threadpool_limits(1)
    if _CACHE.get("out") != out:
        _CACHE.clear()
        _CACHE["out"] = out
        _CACHE["D"] = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    D = _CACHE["D"]
    cfg, lab, arm, seed = t
    key = ("F", cfg)
    if key not in _CACHE:
        _CACHE[key] = make_features(D, config_blocks(D, cfg))
    F = dict(_CACHE[key])
    y, kind = D["labels"][lab]
    y = np.asarray(y, object).copy()
    if arm.startswith("cv"):
        # Cross-validation: fold `f` is the test set and every other family trains (Einar
        # 2026-12-17, instruction 141). The stacker needs folds INSIDE the training genes, so it
        # gets a second family partition under another seed.
        f, shuf = cv_parts(seed)
        outer = IB.family_folds(D["fam"], CV_FOLDS, 0)
        test = (outer == f) & pd.notna(y)
        train = outer != f
        folds = IB.family_folds(D["fam"], 5, 1)
        if arm == "cv shuffled labels":
            m = train & pd.notna(y)
            y[m] = np.random.default_rng(4242 + shuf * CV_FOLDS + f).permutation(y[m])
    else:
        train, test = ~D["fin"], D["fin"] & pd.notna(y)
        if arm == "shuffled labels":
            m = train & pd.notna(y)
            y[m] = np.random.default_rng(4242 + seed).permutation(y[m])
        folds = IB.family_folds(D["fam"], 5, 0)
    if cfg == CURRENT and arm in ("real", "cv"):
        F["ortho_oh"] = {lab: onehot(D["ortho"], lab)}
    res, classes = run_split(F, lab, y, train, test, folds, per_view_gbm=False)
    # A cross-validation task keeps EVERY learner, which is what makes the learner and the layering
    # levels of instruction 141 cost one run rather than one run each.
    keep = res if arm.startswith("cv") else {"stack_all": res["stack_all"]}
    if "ortho" in res:
        keep["ortho"] = res["ortho"]
    pickle.dump({"task": t, "kind": kind, "classes": classes, "res": keep, "train_idx": np.flatnonzero(train),
                 "test_idx": np.flatnonzero(test)}, open(path + ".tmp", "wb"))
    os.replace(path + ".tmp", path)
    return path


def run_tasks(out, jobs=1, log=print, tasks=None):
    """Run every task not stored yet (joblib workers when jobs > 1); `tasks` defaults to `task_list`."""
    os.makedirs(os.path.join(out, "tasks"), exist_ok=True)
    D = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    tasks = task_list(D) if tasks is None else tasks
    todo = sorted((t for t in tasks if not os.path.exists(task_file(out, t))), key=lambda t: t[0])
    log(f"tasks: {len(todo)} on {jobs} workers")
    if jobs <= 1:
        for i, t in enumerate(todo):
            run_task(out, t)
        return
    try:
        from joblib import Parallel, delayed
    except ImportError as error:  # optional: the parascape-embed environment has it
        raise ImportError("this method needs the optional package joblib (installed with scikit-learn)") from error
    for i, _p in enumerate(Parallel(n_jobs=jobs, backend="loky", batch_size=4, return_as="generator_unordered")(
            delayed(run_task)(out, t) for t in todo)):
        if (i + 1) % 20 == 0 or i + 1 == len(todo):
            log(f"task {i + 1}/{len(todo)}")


def score_all(out, log=print) -> dict:
    """Score every stored task; write the per-label F1 tables, confidence bins and results.json."""
    D = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    rows, bins = [], []
    for t in task_list(D):
        p = task_file(out, t)
        if not os.path.exists(p):
            continue
        d = pickle.load(open(p, "rb"))
        cfg, lab, arm, seed = t
        y = np.asarray(D["labels"][lab][0], object)
        for m, s in score_split(d, y).items():
            method = "orthology transfer" if m == "ortho" else (cfg if arm == "real" else f"shuffled labels ({cfg})")
            rows.append({"method": method, "label": lab, "kind": d["kind"], "seed": seed, "f1": s["f1"],
                         "precision": s["precision"], "recall": s["recall"], "test_genes": len(d["test_idx"])})
            b = np.digitize(s["cal"], BINS) - 1
            for k in range(len(BINS) - 1):
                sel = b == k
                bins.append({"method": method, "label": lab, "kind": d["kind"], "seed": seed,
                             "bin": f"{BINS[k]:.1f}-{min(BINS[k + 1], 1):.1f}", "genes": int(sel.sum()),
                             "right": int(s["right"][sel].sum()),
                             "mean_confidence": float(s["cal"][sel].mean()) if sel.any() else np.nan})
    T, B = pd.DataFrame(rows), pd.DataFrame(bins)
    T.to_csv(os.path.join(out, "f1_per_label_long.csv"), index=False)
    W = T.groupby(["method", "label"])["f1"].mean().unstack("label")
    W["mean over labels"] = W.mean(axis=1)
    W.sort_values("mean over labels", ascending=False).round(4).to_csv(os.path.join(out, "f1_per_label.csv"))
    S = T.groupby("method")[["f1", "precision", "recall"]].mean().sort_values("f1", ascending=False)
    S.round(4).to_csv(os.path.join(out, "summary.csv"))
    B.to_csv(os.path.join(out, "confidence_bins_long.csv"), index=False)
    P = B[B["kind"] == "categorical"].groupby(["method", "bin"])[["genes", "right"]].sum().reset_index()
    P["precision"] = P["right"] / P["genes"].where(P["genes"] > 0)
    P.round(4).to_csv(os.path.join(out, "confidence_bins_pooled.csv"), index=False)
    norms = {k: S.loc[f"all combined | RNA {v}", "f1"] for k, v in RNA_NAMES.items() if f"all combined | RNA {v}" in S.index}
    alone = {k: S.loc[f"RNA-seq only | {v}", "f1"] for k, v in RNA_NAMES.items() if f"RNA-seq only | {v}" in S.index}
    res = {"normalisation_all_combined": norms, "normalisation_rna_alone": alone,
           "best_normalisation": max(norms, key=norms.get) if norms else None,
           "summary": S.round(4).reset_index().to_dict("records")}
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1, default=str)
    log(f"normalisation (all combined): {norms}; RNA alone: {alone}")
    return res


def run_benchmark(out, jobs=1, stages=STAGES, ctx=None, log=print) -> dict:
    """The held-out label benchmark end to end (resumable: inputs.pkl, one pickle per task, DONE markers)."""
    os.makedirs(out, exist_ok=True)
    for s in stages:
        if s not in STAGES:
            raise ValueError(f"unknown stage {s!r}; choose from {STAGES}")
        done = os.path.join(out, f"{s}.DONE")
        if os.path.exists(done):
            log(f"{s}: done already")
            continue
        if s == "inputs":
            D = build_inputs(ctx or IB.BenchmarkContext(log), log)
            pickle.dump(D, open(os.path.join(out, "inputs.pkl"), "wb"), protocol=4)
        elif s == "tasks":
            run_tasks(out, jobs, log)
        else:
            score_all(out, log)
        open(done, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return json.load(open(os.path.join(out, "results.json"))) if os.path.exists(os.path.join(out, "results.json")) else {}


# ============================================================================================ figure 1 C-E
def coarse_compartment(v) -> str:
    """A hyperLOPIT niche mapped to one of the eight compartments of figure 1 E."""
    return COARSE.get(re.sub(r"\s+\d+$", "", str(v)), str(v))


def _pooled_pairs(d, y, key):
    _oof, P = d["res"][key]
    yte = y[d["test_idx"]]
    cl = d["classes"]
    if d["kind"] == "binary":
        return P[:, -1], (yte == cl[-1])
    return P.ravel(), np.stack([yte == c for c in cl], axis=1).ravel()


def interpolated_pr(scores, truth, points: int = 201):
    """(interpolated precision on a recall grid, the grid, average precision)."""
    from sklearn.metrics import average_precision_score, precision_recall_curve
    p, r, _ = precision_recall_curve(truth, scores)
    grid = np.linspace(0, 1, points)
    pi = np.array([p[r >= g].max() if (r >= g).any() else np.nan for g in grid])
    return pi, grid, float(average_precision_score(truth, scores))


def precision_recall(run_dir, out=None, methods=None) -> tuple:
    """Micro-averaged precision-recall curves on held-out genes (every (gene, class) pair; binary labels the
    positive class), for all labels and per label class; average precision; the compartment confusion table
    (hyperLOPIT niche, ParaScape, held-out genes). Returns (curves, average precision, confusion genes) and
    writes pr_curves.csv, average_precision.csv, compartment_confusion_genes.csv to `out` when given."""
    D = pickle.load(open(os.path.join(run_dir, "inputs.pkl"), "rb"))
    pooled, conf = {}, None
    for m, specs in (methods or CURVE_METHODS).items():
        for cfg, arm, seed, key in specs:
            for lab, (y, _kind) in D["labels"].items():
                d = pickle.load(open(task_file(run_dir, (cfg, lab, arm, seed)), "rb"))
                if key not in d["res"]:
                    continue
                y = np.asarray(y, object)
                s, t = _pooled_pairs(d, y, key)
                pooled.setdefault((m, "all labels"), []).append((s, t))
                pooled.setdefault((m, LABEL_CLASS[lab]), []).append((s, t))
                if m == "ParaScape" and lab == "hyperLOPIT niche":
                    P = d["res"][key][1]
                    cl = [coarse_compartment(c) for c in d["classes"]]
                    names = sorted(set(cl))
                    Q = np.stack([P[:, [i for i, c in enumerate(cl) if c == n]].sum(axis=1) for n in names], axis=1)
                    conf = pd.DataFrame({"gene_id": D["ids"][d["test_idx"]],
                                         "known": [coarse_compartment(v) for v in y[d["test_idx"]]],
                                         "predicted": np.array(names)[Q.argmax(axis=1)]})
    rows, ap = [], []
    for (m, grp), parts in pooled.items():
        s = np.concatenate([a for a, _b in parts])
        t = np.concatenate([b for _a, b in parts]).astype(bool)
        p, r, a = interpolated_pr(s, t)
        rows += [{"method": m, "group": grp, "recall": rr, "precision": pp} for rr, pp in zip(r, p)]
        ap.append({"method": m, "group": grp, "average_precision": a, "pairs": int(len(t)), "positives": int(t.sum())})
    C, A = pd.DataFrame(rows), pd.DataFrame(ap)
    if out:
        os.makedirs(out, exist_ok=True)
        C.to_csv(os.path.join(out, "pr_curves.csv"), index=False)
        A.to_csv(os.path.join(out, "average_precision.csv"), index=False)
        if conf is not None:
            conf.to_csv(os.path.join(out, "compartment_confusion_genes.csv"), index=False)
    return C, A, conf


def confusion_matrix(conf: pd.DataFrame, order=None) -> pd.DataFrame:
    """Row-normalised known x predicted compartment fractions (figure 1 E)."""
    order = order or sorted(set(conf["known"]))
    T = pd.crosstab(conf["known"], conf["predicted"]).reindex(index=order, columns=order, fill_value=0)
    return T.div(T.sum(axis=1).replace(0, np.nan), axis=0)
