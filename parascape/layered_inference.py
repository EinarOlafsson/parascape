"""Three-layer label inference: clustering, supervised models stacked on it, and a consistency check.

Item 137 (Einar 2026-12-13), the paper's inference engine and the content of Figure 3. One implementation for
the app, the CLI and the figure scripts; the figure scripts only plot.

**Layer 1, clustering -- the recall engine.** The `predictiveness` path unchanged: per label type the
all-minus-source embedding (`source_removal.tsv`), Leiden partitions at the nested resolution, and three
per-gene predictors (`LAYER1`): ParaScape weighted views, cluster share and kNN share. It needs no annotation
of the gene it scores, so it reaches genes that carry nothing at all.

**Layer 2, supervised models -- the corrector.** `methods.logistic_proba` and `methods.xgboost_proba` (the
item-136 learners, reused, not reimplemented) on the feature columns of the allowed views, AND on those columns
PLUS layer 1's out-of-fold scores as extra features (`LAYER2_STACKED`). Trained on out-of-fold layer-1
predictions, a layer-2 model can correct layer 1 instead of echoing it, and the stack's coefficients say how
much it leans on it.

**The ensemble.** A logistic stacker (`methods.stack_proba`, balanced, C 0.5) over the out-of-fold scores of the
members, so each member's weight is a fitted coefficient, not a choice. Membership is earned: `member_evidence`
reports per member its held-out AUROC / AUPRC per label category, the categories where it beats every other
member, the Jaccard of its correct held-out calls with each other member's and how many held-out genes only it
gets right; `leave_one_out` drops each member in turn and re-measures the whole ensemble, with the delta and its
spread over the five folds. A member is kept only where dropping it measurably hurts.

**No leakage, two levels only.** Within an outer family fold, every member scores the training rows out of fold
on `N_INNER` inner family folds of those rows, and the held-out rows from a fit on all of the training rows. The
stacker and the stacked learners are trained on the inner out-of-fold values and applied to the held-out values;
a row's layer-1 features never come from a model that saw its label. (The held-out rows' features come from a
fit on more genes than the training rows' do -- the usual stacking mismatch, taken over a third nesting level,
which would double the run again.)

**Layer 3, a consistency check, not a predictor.** `gate` takes any table of hypotheses (gene, label type, label
class, score, estimated precision) -- the calls of layer 1 / 2 / the ensemble, or the functional hypotheses of
`function_from_labels` -- and either passes, abstains on, or rejects each one:

* `contradicts`: the gene already carries a confident label that says otherwise. The ToxoDB reading of
  `annotation_evidence` / `call_checks.novelty`: "likely wrong" (contradicts an experimental annotation) is a
  rejection, "questioned" (contradicts a predicted annotation) an abstention.
* `mutually exclusive`: two confident calls that cannot both hold -- two classes of a single-valued type
  (`data/label_types/layer3_rules.tsv`, kind `single_valued`: one gene has one compartment, one fold class, one
  cell-cycle peak) within `EXCL_MARGIN` of each other, or a pair of classes the table forbids (kind `excludes`).
* `requirement`: the claim has a precondition the gene fails (kind `requires`): a ribosomal-protein call needs a
  ribosomal-protein domain or fold, a proteasome call a proteasome domain. Checked against the gene's InterPro
  domain-family and fold-class labels and its ToxoDB product / GO terms.
* `layers disagree`: layer 1 and layer 2 differ by more than a margin fitted on the training folds only
  (`fit_margin`): the smallest margin at which the held-out calls that disagree by more than it lose at least
  `MARGIN_DROP` of the precision they claim.

Abstention is an output, not a failure, and is counted: `gate_summary` reports passed / abstained / rejected per
layer and per category.

CLI: ``python -m parascape.layered_inference run|gate|tables --inputs ... --labels ... --out ... --tag ...``
(``parascape-layered-inference``). `run` is resumable: one part file per label type under
``<out>/cache_<organism>/<tag>_parts``; ``--workers`` label types at a time.
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

from . import predictiveness as PR
from .infer_benchmark import bh, family_folds

#: layer 1: the clustering predictors of `predictiveness.PREDICTORS` that need no label of the gene they score
LAYER1 = ("weighted views", "cluster share", "kNN share")
#: layer 2: the item-136 learners on the feature columns of the allowed views
LAYER2 = ("logistic", "xgboost")
#: layer 2 again, with layer 1's out-of-fold scores added to those columns (the brief's layer 2)
LAYER2_STACKED = tuple(f"{m} + layer 1" for m in LAYER2)
#: every ensemble member, in the order the stacker's columns are built
MEMBERS = LAYER1 + LAYER2 + LAYER2_STACKED
#: the arms measured per label type: the members, layer 1 as a whole, the ensemble, and the leave-one-out ensembles
LAYER1_ARM, ENSEMBLE = "layer 1 (best)", "ensemble"
#: two single-valued classes closer than this are both abstained on
EXCL_MARGIN = 0.15
#: a margin is fitted only where the disagreeing calls lose at least this much of the precision they claim
MARGIN_DROP = 0.05
#: grid of margins tried by `fit_margin`
MARGIN_GRID = tuple(np.round(np.arange(0.1, 0.95, 0.05), 2))
#: smallest number of held-out calls a margin or a precision estimate may be read from
MIN_CALLS = 10
N_INNER = PR.N_INNER
LAYER3_RULES = os.path.join(PR.DATA, "label_types", "layer3_rules.tsv")
#: the gate's three outcomes
PASS, ABSTAIN, REJECT = "passed", "abstained", "rejected"


def log(*a):
    PR.log(*a)


# ------------------------------------------------------------------------------- layers 1 and 2, per label type
def xgboost_arms_ok(n_classes: int) -> bool:
    """Whether the XGBoost arms can run for a label type of `n_classes` classes, asked explicitly and once.

    Einar 2026-12-14: no label type is silently skipped. `methods.xgboost_multiclass_ok` probes the build; where
    it says no, a multi-class fit RAISES with the reason rather than quietly losing the arm, so this returns True
    whenever XGBoost is importable and lets the run fail loudly if the build is wrong. Run this in an environment
    whose XGBoost can fit on the CPU (`xgboost-cpu`); the GPU builds cannot, with no device visible."""
    try:
        import xgboost  # noqa: F401
    except ImportError:
        return False
    from . import methods as MT
    if n_classes > 2 and not MT.xgboost_multiclass_ok():
        raise RuntimeError(
            f"XGBoost cannot fit a {n_classes}-class model here: this build needs a CUDA device even on the CPU. "
            "Install xgboost-cpu in the run environment. Refusing to drop the arm quietly.")
    return True


def _member_scores(name, ctx, Y, tr, query, res, z_tr=None, z_q=None):
    """Scores (query rows x classes) of one member trained on the labelled rows `tr`.

    Layer-1 members go straight to `predictiveness.predictor_scores`. A layer-2 member is the same call with the
    learner's name; a stacked layer-2 member gets the layer-1 scores appended to the feature columns, `z_tr` for
    the training rows and `z_q` for the query rows (both out of fold, see the module docstring)."""
    if name in LAYER1 or name in LAYER2:
        return PR.predictor_scores(name, ctx, Y, tr, query, res)
    base = name.split(" + ")[0]
    X = ctx["X"]
    Z = np.full((len(X), z_tr.shape[1]), np.nan, np.float32)
    Z[ctx["rws"][tr]] = z_tr[tr]
    Z[np.asarray(query, int)] = z_q
    sub = dict(ctx, X=np.hstack([X, Z]))
    return PR.predictor_scores(base, sub, Y, tr, query, res)


def _z(scores: dict, names) -> np.ndarray:
    """Layer-1 scores of `names` side by side, one block of classes per predictor."""
    return np.hstack([np.asarray(scores[p], np.float32) for p in names])


def _ensemble_scores(Z_tr, y_tr, Z_q, names):
    """The logistic stacker (`methods.stack_proba`) fitted on the out-of-fold member scores of the training rows
    and applied to the query rows. Returns (scores, coefficient table)."""
    from . import methods as MT
    n = len(Z_tr)
    Zf = np.vstack([Z_tr, Z_q])
    tr = np.r_[np.ones(n, bool), np.zeros(len(Z_q), bool)]
    te = ~tr
    y = np.r_[np.asarray(y_tr, object), np.full(len(Z_q), None, object)]
    return np.asarray(MT.stack_proba(np.nan_to_num(Zf, nan=0.0), y, tr, te, list(names)), float)


def agreement(s1, s2) -> np.ndarray:
    """Per row, how far layer 1 and layer 2 agree: 1 - the largest absolute difference over the classes."""
    return 1.0 - np.max(np.abs(np.asarray(s1, float) - np.asarray(s2, float)), axis=1)


def fit_margin(dis, called, right, precision: float, grid=MARGIN_GRID, drop: float = MARGIN_DROP,
               min_calls: int = MIN_CALLS):
    """The abstention margin for calls claiming `precision`, from training-fold rows only.

    `dis` = |layer 1 - layer 2| of the called class, `called` = the rows called at this precision, `right` =
    whether the call was right. Returns the smallest margin in `grid` at which the calls that disagree by more
    than it are right less than `precision - drop` of the time (at least `min_calls` of them), or NaN when no
    margin separates anything -- in which case the gate never abstains on this type for disagreement."""
    dis, right = np.asarray(dis, float)[called], np.asarray(right, bool)[called]
    for m in grid:
        k = dis > m
        if k.sum() >= min_calls and right[k].mean() < precision - drop:
            return float(m)
    return float("nan")


def _fold_metrics(S, Y, fo, arm, extra=None) -> list:
    rows = []
    for f in range(PR.NFOLD):
        m = fo == f
        if not m.any():
            continue
        rows.append(dict(arm=arm, fold=int(f), auroc=PR.auroc(S[m], Y[m]), auprc=PR.auprc(S[m], Y[m])[0],
                         n_heldout=int(m.sum()), **(extra or {})))
    return rows


def type_layers(tgt: dict, known: set, genes, C: dict, fam, precisions=PR.PRECISIONS, seed: int = 0,
                gene_ids=None, open_world: bool = False, P=None, X=None, Cv=None, members=MEMBERS,
                perms: int = 1000, lomo: bool = True):
    """Layers 1 and 2 and the ensemble for one label type (5-fold CV grouped by OrthoMCL family).

    Returns (summary, calls, arms, members, complementarity, leave-one-out) or None when the type is not
    testable here. `calls` holds, per arm, the new genes at calibrated held-out precision >= each `precisions`,
    with the layer-1 and layer-2 scores of the called class and the margin fitted for its fold, so `gate` can
    ask whether the layers agree. `arms` holds the held-out AUROC / AUPRC per arm and fold."""
    open_world = open_world or tgt["kind"] == "pos"
    ts = PR.type_setup(tgt, genes, C, fam, seed, open_world, P, X, Cv)
    if ts is None:
        return None
    rws, Y, names, ctx, choice, fo = (ts[k] for k in ("rws", "Y", "names", "ctx", "choice", "fo"))
    wants_xgb = any(m.split(" + ")[0] == "xgboost" for m in members)
    xgb_ok = wants_xgb and "xgboost" in PR.predictors_for(names) and xgboost_arms_ok(len(names))
    use = [m for m in members
           if (m.split(" + ")[0] in PR.predictors_for(names) or m not in LAYER1 + LAYER2)
           and (m.split(" + ")[0] != "xgboost" or xgb_ok)
           and (m != "weighted views" or Cv)]
    l1 = [m for m in use if m in LAYER1]
    if not l1:
        return None
    fl = ctx["fl"]
    nrow, ncls = Y.shape
    oof = {m: np.zeros((nrow, ncls)) for m in use}
    ens = {ENSEMBLE: np.zeros((nrow, ncls))}
    lomo_oof = {f"{ENSEMBLE} minus {m}": np.zeros((nrow, ncls)) for m in use} if lomo and len(use) > 2 else {}
    inner_choice, margins = {}, {}
    for f in range(PR.NFOLD):
        tr, te = fo != f, fo == f
        tri = np.where(tr)[0]
        inn = family_folds(fl[tri], N_INNER, 100 + seed)
        r = choice[(seed, f)]
        # layer 1, inner out-of-fold over the training rows, then the held-out rows
        z_in = {p: np.zeros((nrow, ncls)) for p in l1}
        inner = {}
        for g in range(N_INNER):
            trg = np.zeros(nrow, bool)
            trg[tri[inn != g]] = True
            teg = tri[inn == g]
            for p in l1:
                z_in[p][teg] = PR.predictor_scores(p, ctx, Y, trg, rws[teg], r)
        for p in l1:
            inner[p] = float(np.nanmean([PR.auroc(z_in[p][tri[inn == g]], Y[tri[inn == g]]) for g in range(N_INNER)]))
            oof[p][te] = PR.predictor_scores(p, ctx, Y, tr, rws[te], r)
        Ztr, Zte = _z(z_in, l1), _z({p: oof[p] for p in l1}, l1)
        # layer 2, same two levels; the stacked arms get the layer-1 blocks as extra columns
        meta_tr = {p: z_in[p][tri] for p in l1}
        meta_te = {p: oof[p][te] for p in l1}
        for m in use:
            if m in LAYER1:
                continue
            iv = []
            for g in range(N_INNER):
                trg = np.zeros(nrow, bool)
                trg[tri[inn != g]] = True
                teg = tri[inn == g]
                s = _member_scores(m, ctx, Y, trg, rws[teg], r, z_tr=Ztr, z_q=Ztr[teg])
                oofi = meta_tr.setdefault(m, np.zeros((len(tri), ncls)))
                oofi[inn == g] = s
                iv.append(PR.auroc(s, Y[teg]))
            inner[m] = float(np.nanmean(iv))
            oof[m][te] = _member_scores(m, ctx, Y, tr, rws[te], r, z_tr=Ztr, z_q=Zte[te])
            meta_te[m] = oof[m][te]
        inner_choice[f] = max(inner, key=lambda p: (inner[p], -use.index(p)))
        # the ensemble and, for each member, the ensemble without it
        yl = PR.label_strings(Y, names)
        Mtr = np.hstack([meta_tr[m] for m in use])
        Mte = np.hstack([meta_te[m] for m in use])
        ens[ENSEMBLE][te] = _ensemble_scores(Mtr, yl[tri], Mte, names)
        for m in lomo_oof:
            drop = m.split(" minus ", 1)[1]
            cols = np.hstack([np.full(ncls, mm != drop) for mm in use])
            lomo_oof[m][te] = _ensemble_scores(Mtr[:, cols], yl[tri], Mte[:, cols], names)
    best_l1 = {}
    S1 = np.zeros((nrow, ncls))
    for f in range(PR.NFOLD):
        p = inner_choice[f] if inner_choice[f] in l1 else l1[0]
        best_l1[f] = p
        S1[fo == f] = oof[p][fo == f]
    arms = {**oof, **ens, **lomo_oof, LAYER1_ARM: S1}
    rows = []
    for a, S in arms.items():
        rows.append(_fold_metrics(S, Y, fo, a))
    A = pd.DataFrame([r for rs in rows for r in rs])
    A["layer"] = A.arm.map(lambda a: 1 if a in LAYER1 or a == LAYER1_ARM else
                           2 if a in LAYER2 + LAYER2_STACKED else 3)
    A["chosen"] = [inner_choice.get(f) == a for a, f in zip(A.arm, A.fold)]
    # layer 2 as a whole: the stacked learner with the better inner AUROC (training rows only), per fold
    l2 = [m for m in use if m in LAYER2_STACKED] or [m for m in use if m in LAYER2]
    S2 = np.zeros((nrow, ncls))
    for f in range(PR.NFOLD):
        S2[fo == f] = oof[inner_choice[f] if inner_choice[f] in l2 else l2[0]][fo == f]
    arms["layer 2 (best)"] = S2
    A = pd.concat([A, pd.DataFrame(_fold_metrics(S2, Y, fo, "layer 2 (best)"))], ignore_index=True)
    A["layer"] = A["layer"].fillna(2)
    callable_ = PR.callable_classes(names)
    gid = np.asarray(genes) if gene_ids is None else np.asarray(gene_ids)[genes]
    # candidates: layer-1 members on all labelled genes, then the layer-2 members and the ensemble over them
    allt = np.ones(nrow, bool)
    if open_world:
        cand = np.array([k for k in np.where(Y[:, -1])[0] if genes[rws[k]] not in known], int)
        cand_rows, cand_genes = cand, gid[rws[cand]]
    else:
        lab = np.zeros(len(genes), bool)
        lab[rws] = True
        unl = np.array([k for k in range(len(genes)) if not lab[k] and genes[k] not in known], int)
        cand_rows, cand_genes = unl, gid[unl]
    q = rws[cand_rows] if open_world else cand_rows
    res = pd.Series([choice[(seed, f)] for f in range(PR.NFOLD)]).mode().iloc[0]
    cz = {}
    if len(q):
        for p in l1:
            cz[p] = PR.predictor_scores(p, ctx, Y, allt, q, res)
    Zc = _z(cz, l1) if len(q) else np.zeros((0, len(l1) * ncls))
    Zoof = _z({p: oof[p] for p in l1}, l1)
    cs = dict(cz)
    for m in use:
        if m in LAYER1 or not len(q):
            continue
        cs[m] = _member_scores(m, ctx, Y, allt, q, res, z_tr=Zoof, z_q=Zc)
    if len(q):
        yl = PR.label_strings(Y, names)
        cs[ENSEMBLE] = _ensemble_scores(np.hstack([oof[m] for m in use]), yl,
                                        np.hstack([cs[m] for m in use]), names)
    cs[LAYER1_ARM] = cs.get(best_l1[0], np.zeros((len(q), ncls)))
    cs["layer 2 (best)"] = cs.get(l2[0], np.zeros((len(q), ncls))) if len(q) else np.zeros((0, ncls))
    report = [a for a in (LAYER1_ARM, *LAYER1, *LAYER2, *LAYER2_STACKED, "layer 2 (best)", ENSEMBLE) if a in arms]
    calls, summ_arm, heldout = [], [], []
    for a in report:
        S = arms[a]
        cal = {j: PR.calibration(S[:, j], Y[:, j]) for j in callable_}
        Eh = np.zeros((nrow, ncls))
        for j in callable_:
            Eh[:, j] = PR.calibrated_precision(S[:, j], *cal[j])
        Sc = cs.get(a)
        E = np.zeros((len(q), ncls))
        if Sc is not None and len(q):
            for j in callable_:
                E[:, j] = PR.calibrated_precision(Sc[:, j], *cal[j])
        stat, p_val, npm = PR.heldout_test(S, Y, fo, perms) if a in (LAYER1_ARM, ENSEMBLE, "layer 2 (best)") \
            else (np.nan, np.nan, 0)
        row = dict(arm=a, heldout_auroc=stat, p_heldout=p_val, n_perms=npm,
                   auroc_mean=float(A[A.arm == a].auroc.mean()), auroc_sd=float(A[A.arm == a].auroc.std(ddof=1)),
                   auprc_mean=float(A[A.arm == a].auprc.mean()), auprc_sd=float(A[A.arm == a].auprc.std(ddof=1)))
        for p in precisions:
            best = E[:, callable_].max(1) if len(q) and callable_ else np.zeros(len(q))
            row[f"new_{p:g}"] = int((best >= p).sum())
            hc = Eh[:, callable_] >= p
            row[f"heldout_calls_{p:g}"] = int(hc.sum())
            row[f"heldout_precision_{p:g}"] = float((hc & Y[:, callable_]).sum() / hc.sum()) if hc.sum() else np.nan
        summ_arm.append(row)
        # the same calls on the HELD-OUT labelled genes, where the truth is known: layer 3's own test set
        if a in (LAYER1_ARM, "layer 2 (best)", ENSEMBLE):
            gidl = gid[rws]
            for k, j in zip(*np.where(Eh[:, :] >= min(precisions))):
                if j not in callable_:
                    continue
                heldout.append(dict(arm=a, gene_id=gidl[k], label_class=names[j], score=float(S[k, j]),
                                    estimated_precision=float(Eh[k, j]),
                                    min_precision_passed=max(p for p in precisions if Eh[k, j] >= p),
                                    layer1_score=float(S1[k, j]), layer2_score=float(S2[k, j]),
                                    fold=int(fo[k]), correct=bool(Y[k, j])))
        # the call table of this arm, with what the gate needs
        for k, j in zip(*np.where(E >= min(precisions))):
            calls.append(dict(arm=a, gene_id=cand_genes[k], label_class=names[j], score=float(Sc[k, j]),
                              estimated_precision=float(E[k, j]),
                              min_precision_passed=max(p for p in precisions if E[k, j] >= p),
                              layer1_score=float(cs[best_l1[0]][k, j]) if best_l1[0] in cs else np.nan,
                              layer2_score=float(cs[l2[0]][k, j]) if l2 and l2[0] in cs else np.nan))
    # the disagreement margin, fitted on the training folds of each outer fold only
    d_held = np.abs(S1 - S2)
    for p in precisions:
        per_fold = []
        for f in range(PR.NFOLD):
            tr = fo != f
            S = arms[ENSEMBLE]
            cal = {j: PR.calibration(S[tr][:, j], Y[tr][:, j]) for j in callable_}
            called = np.zeros((int(tr.sum()), ncls), bool)
            for j in callable_:
                called[:, j] = PR.calibrated_precision(S[tr][:, j], *cal[j]) >= p
            per_fold.append(fit_margin(d_held[tr].ravel(), called.ravel(), Y[tr][:, :].ravel(), p))
        margins[p] = float(np.nanmedian(per_fold)) if np.isfinite(per_fold).any() else float("nan")
    CA = pd.DataFrame(calls, columns=["arm", "gene_id", "label_class", "score", "estimated_precision",
                                      "min_precision_passed", "layer1_score", "layer2_score"])
    for p in precisions:
        CA[f"margin_{p:g}"] = margins[p]
    HC = pd.DataFrame(heldout, columns=["arm", "gene_id", "label_class", "score", "estimated_precision",
                                        "min_precision_passed", "layer1_score", "layer2_score", "fold",
                                        "correct"])
    for p in precisions:
        HC[f"margin_{p:g}"] = margins[p]
    ME, CO = member_evidence(arms, Y, fo, use)
    LO = leave_one_out(arms, Y, fo, use) if lomo_oof else pd.DataFrame()
    summ = dict(kind=tgt["kind"], open_world=open_world, n_labelled_used=len(rws), n_classes=len(names),
                n_candidates=len(cand_genes), resolution=res, members="; ".join(use),
                layer1_used="; ".join(best_l1[f] for f in range(PR.NFOLD)),
                layer2_used="; ".join(l2[:1] * PR.NFOLD),
                chosen="; ".join(inner_choice[f] for f in range(PR.NFOLD)),
                margins="; ".join(f"{p:g}:{margins[p]:.2f}" for p in precisions))
    AR = pd.DataFrame(summ_arm)
    return summ, CA, pd.concat([A, AR.assign(fold=-1)], ignore_index=True), ME, CO, LO, HC


# ---------------------------------------------------------------------------- why each member is in the ensemble
def member_evidence(arms: dict, Y, fo, members) -> tuple:
    """Per member: held-out AUROC / AUPRC with their spread over folds, and the complementarity of its correct
    held-out calls with every other member's (Jaccard, and the genes only it gets right)."""
    rows = []
    top = {}
    for m in members:
        S = arms[m]
        F = pd.DataFrame(_fold_metrics(S, Y, fo, m))
        j = np.argmax(S, axis=1)
        top[m] = Y[np.arange(len(Y)), j]
        rows.append(dict(member=m, auroc_mean=F.auroc.mean(), auroc_sd=F.auroc.std(ddof=1),
                         auprc_mean=F.auprc.mean(), auprc_sd=F.auprc.std(ddof=1),
                         n_correct=int(top[m].sum()), n_heldout=int(len(Y))))
    co = []
    for a in members:
        only = top[a] & ~np.any([top[b] for b in members if b != a], axis=0)
        for b in members:
            if a == b:
                continue
            inter = (top[a] & top[b]).sum()
            union = (top[a] | top[b]).sum()
            co.append(dict(member=a, other=b, jaccard_correct=float(inter / union) if union else np.nan,
                           n_only_a=int((top[a] & ~top[b]).sum()), n_only_this_member=int(only.sum())))
    return pd.DataFrame(rows), pd.DataFrame(co)


def leave_one_out(arms: dict, Y, fo, members) -> pd.DataFrame:
    """Drop each member from the ensemble and re-measure the whole ensemble: the per-fold change in held-out
    AUROC and AUPRC. A member whose removal does not measurably hurt is not earning its place."""
    full = pd.DataFrame(_fold_metrics(arms[ENSEMBLE], Y, fo, ENSEMBLE)).set_index("fold")
    rows = []
    for m in members:
        k = f"{ENSEMBLE} minus {m}"
        if k not in arms:
            continue
        w = pd.DataFrame(_fold_metrics(arms[k], Y, fo, k)).set_index("fold")
        d_roc = (full.auroc - w.auroc).dropna()
        d_prc = (full.auprc - w.auprc).dropna()
        rows.append(dict(member=m, delta_auroc_mean=d_roc.mean(), delta_auroc_sd=d_roc.std(ddof=1),
                         delta_auprc_mean=d_prc.mean(), delta_auprc_sd=d_prc.std(ddof=1),
                         folds_hurt=int((d_roc > 0).sum()), n_folds=int(len(d_roc))))
    return pd.DataFrame(rows)


def membership(LO: pd.DataFrame, ME: pd.DataFrame, CO: pd.DataFrame, min_delta: float = 0.002) -> pd.DataFrame:
    """The membership verdict per member, pooled over label types: its mean held-out AUROC, how often dropping
    it hurt the ensemble, the mean delta and its spread, how many held-out genes only it gets right, and whether
    it is strictly dominated by another member on every category. `kept` = dropping it costs at least
    `min_delta` AUROC on average, or it is the only member right about some genes."""
    g = LO.groupby("member")
    R = pd.DataFrame({"delta_auroc_mean": g.delta_auroc_mean.mean(), "delta_auroc_sd": g.delta_auroc_mean.std(ddof=1),
                      "folds_hurt": g.folds_hurt.sum(), "n_folds": g.n_folds.sum(),
                      "delta_auprc_mean": g.delta_auprc_mean.mean()})
    if len(ME):
        m = ME.groupby("member")
        R = R.join(pd.DataFrame({"auroc_mean": m.auroc_mean.mean(), "auroc_sd": m.auroc_mean.std(ddof=1),
                                 "auprc_mean": m.auprc_mean.mean()}))
    if len(CO):
        R = R.join(CO.groupby("member").n_only_this_member.sum().rename("n_only_this_member"))
        R = R.join(CO.groupby("member").jaccard_correct.mean().rename("jaccard_correct_mean"))
    R["kept"] = (R.delta_auroc_mean >= min_delta) | (R.get("n_only_this_member", 0) > 0)
    R["reason"] = np.where(R.delta_auroc_mean >= min_delta, "dropping it costs held-out AUROC",
                           np.where(R.get("n_only_this_member", 0) > 0, "the only member right about some genes",
                                    "dominated: dropping it changes nothing"))
    return R.reset_index()


def wins(A: pd.DataFrame, categories: dict, metric: str = "auroc") -> pd.DataFrame:
    """Per member and label category: the mean held-out metric and the label types where it beats every other
    member. The measured part of "what does this member contribute that the others do not"."""
    D = A[(A.fold >= 0) & A.arm.isin(MEMBERS)].copy()
    D["category"] = D.type.map(categories)
    per = D.groupby(["category", "type", "arm"])[metric].mean().reset_index()
    best = per.loc[per.groupby(["category", "type"])[metric].idxmax(), ["category", "type", "arm"]]
    best["win"] = True
    per = per.merge(best, on=["category", "type", "arm"], how="left")
    per["win"] = per.win.fillna(False)
    g = per.groupby(["arm", "category"])
    return pd.DataFrame({f"{metric}_mean": g[metric].mean(), f"{metric}_sd": g[metric].std(ddof=1),
                         "n_types": g.size(), "n_types_won": g.win.sum()}).reset_index().rename(
        columns={"arm": "member"})


# ------------------------------------------------------------------------------------- layer 3, the consistency check
def layer3_rules(path: str = LAYER3_RULES) -> pd.DataFrame:
    """The gate's table: per rule the kind (`single_valued`, `excludes`, `requires`), the label type and class it
    applies to, what it forbids or demands, and the reason."""
    R = pd.read_csv(path, sep="\t", keep_default_na=False)
    need = {"kind", "label_type", "label_class", "against", "reason"}
    if not need <= set(R.columns):
        raise ValueError(f"{path}: needs columns {sorted(need)}")
    return R


def gene_terms(labels: pd.DataFrame, annotation=None) -> dict:
    """Per gene, the lower-cased words a `requires` rule may be satisfied by: its InterPro domain-family and
    fold-class labels, and its ToxoDB product, name, GO terms and EC numbers (`annotation_evidence.Evidence`)."""
    terms = {}
    L = labels[labels["type"].isin(["InterPro domain family", "fold class", "multigene family",
                                    "transporter / channel family", "GO process", "EC"])]
    for g, v in zip(L.gene_id.astype(str), L.value.astype(str)):
        terms.setdefault(g, set()).add(v.lower())
    if annotation is not None:
        for g in set(labels.gene_id.astype(str)):
            c = annotation.checkable(g)
            for k in ("product", "gene_name", "go", "ec", "notes"):
                v = c.get(k)
                if isinstance(v, str):
                    terms.setdefault(g, set()).add(v.lower())
                elif isinstance(v, (list, tuple, set)):
                    terms.setdefault(g, set()).update(str(x).lower() for x in v)
    return {g: " | ".join(sorted(v)) for g, v in terms.items()}


#: the rules layer 3 applies by default. Einar 2026-12-13, on the measured effect of each: the mutual-exclusivity
#: rule is RETIRED (it removed 9,108 held-out calls of which only 18 % were wrong, against a base error of 20 %).
#: `requires` is kept here because it is the rule that catches the lactate-dehydrogenase-to-ribosome error; the
#: decision as minuted named only `contradicts` and `margin`, so `--kinds contradicts margin` reproduces that.
GATE_KINDS = ("contradicts", "requires", "margin")
#: every rule the table can express, for the comparison
GATE_KINDS_ALL = ("contradicts", "single_valued", "excludes", "requires", "margin")


def gate(calls: pd.DataFrame, rules: pd.DataFrame, terms: dict | None = None, verdicts: pd.DataFrame | None = None,
         precision: float = 0.8, excl_margin: float = EXCL_MARGIN, kinds=GATE_KINDS) -> pd.DataFrame:
    """Layer 3 over any table of hypotheses: adds `gate` (`PASS` / `ABSTAIN` / `REJECT`) and `gate_reason`.

    `calls` needs gene_id, label_type, label_class, estimated_precision and, for the disagreement rule,
    layer1_score, layer2_score and a margin column. `verdicts` = the ToxoDB reading per (gene, type, class) from
    `call_checks.novelty` (columns gene_id, label_type, label_class, verdict). `terms` = `gene_terms`. Only calls
    at `estimated_precision >= precision` are gated; the rest are left alone (`gate` empty)."""
    C = calls.copy()
    C["gate"], C["gate_reason"] = "", ""
    live = C.estimated_precision >= precision
    C.loc[live, "gate"] = PASS
    if verdicts is not None and len(verdicts) and "contradicts" in kinds:
        V = verdicts.set_index(["gene_id", "label_type", "label_class"]).verdict.to_dict()
        for i in C.index[live]:
            v = V.get((C.at[i, "gene_id"], C.at[i, "label_type"], C.at[i, "label_class"]))
            if v == "likely wrong":
                C.at[i, "gate"], C.at[i, "gate_reason"] = REJECT, "contradicts an experimental annotation"
            elif v == "questioned":
                C.at[i, "gate"], C.at[i, "gate_reason"] = ABSTAIN, "contradicts a predicted annotation"
    single = set(rules.loc[rules.kind == "single_valued", "label_type"]) if "single_valued" in kinds else set()
    for (g, t), d in C[live & C.label_type.isin(single)].groupby(["gene_id", "label_type"]):
        d = d.sort_values("estimated_precision", ascending=False)
        if len(d) > 1 and d.estimated_precision.iloc[0] - d.estimated_precision.iloc[1] < excl_margin:
            for i in d.index[:2]:
                if C.at[i, "gate"] == PASS:
                    C.at[i, "gate"] = ABSTAIN
                    C.at[i, "gate_reason"] = (f"mutually exclusive: two {t} calls within {excl_margin:g} "
                                              f"({'; '.join(d.label_class.iloc[:2])})")
    ex = rules[rules.kind == "excludes"] if "excludes" in kinds else rules.iloc[:0]
    if len(ex):
        held = {(r.gene_id, r.label_type, str(r.label_class)) for r in C[live].itertuples()}
        for r in ex.itertuples():
            for i in C.index[live & (C.label_type == r.label_type) & (C.label_class.astype(str) == str(r.label_class))]:
                other = str(r.against).split("::")
                key = (C.at[i, "gene_id"], other[0], other[-1])
                if key in held and C.at[i, "gate"] == PASS:
                    C.at[i, "gate"] = ABSTAIN
                    C.at[i, "gate_reason"] = f"mutually exclusive: with {r.against} - {r.reason}"
    req = rules[rules.kind == "requires"] if "requires" in kinds else rules.iloc[:0]
    if len(req) and terms is not None:
        for r in req.itertuples():
            sel = live & (C.label_type == r.label_type) & (C.label_class.astype(str).str.contains(
                str(r.label_class), case=False, regex=True))
            for i in C.index[sel]:
                have = terms.get(C.at[i, "gene_id"], "")
                import re as _re
                if not _re.search(str(r.against), have, _re.I):
                    C.at[i, "gate"] = REJECT
                    C.at[i, "gate_reason"] = f"requirement not met: {r.reason} [{r.against}]"
    mcol = f"margin_{precision:g}"
    if "margin" in kinds and mcol in C.columns and {"layer1_score", "layer2_score"} <= set(C.columns):
        d = (C.layer1_score - C.layer2_score).abs()
        bad = live & d.notna() & C[mcol].notna() & (d > C[mcol]) & (C.gate == PASS)
        C.loc[bad, "gate"] = ABSTAIN
        C.loc[bad, "gate_reason"] = "layers 1 and 2 disagree beyond the fitted margin"
    return C


def gate_summary(C: pd.DataFrame, categories: dict | None = None) -> pd.DataFrame:
    """Per layer / arm (and category when given): hypotheses gated, passed, abstained, rejected, and the reasons."""
    D = C[C.gate != ""].copy()
    if categories is not None:
        D["category"] = D.label_type.map(categories)
    keys = [k for k in ("arm", "category") if k in D.columns]
    g = D.groupby(keys) if keys else [((), D)]
    rows = []
    for k, d in (g if keys else g):
        row = dict(zip(keys, k if isinstance(k, tuple) else (k,))) if keys else {}
        row.update(n_gated=len(d), n_passed=int((d.gate == PASS).sum()), n_abstained=int((d.gate == ABSTAIN).sum()),
                   n_rejected=int((d.gate == REJECT).sum()))
        for r, n in d[d.gate != PASS].gate_reason.str.split(":").str[0].value_counts().items():
            row[f"reason: {r}"] = int(n)
        rows.append(row)
    return pd.DataFrame(rows).fillna(0)


def gate_effect(HC: pd.DataFrame, rules: pd.DataFrame, terms: dict | None = None,
                verdicts: pd.DataFrame | None = None, precision: float = 0.8,
                categories: dict | None = None, kinds=GATE_KINDS) -> tuple:
    """Does layer 3 pay for itself? The gate applied to the HELD-OUT calls, where the truth is known: per layer
    (and per category) how many calls were made, how often they were right before the gate, and how often the
    survivors are right. `precision_gain` is what the gate buys; `recall_cost` is the share of calls it gives up.
    Returns (per-layer table, per-rule table)."""
    C = gate(HC, rules, terms, verdicts, precision, kinds=kinds)
    C = C[C.gate != ""]
    cats = categories or dict(zip(PR.label_categories()["type"], PR.label_categories()["category"]))
    C = C.assign(category=C.label_type.map(cats))
    rows = []
    for keys, d in list(C.groupby(["arm"])) + list(C.groupby(["arm", "category"])):
        k = keys if isinstance(keys, tuple) else (keys,)
        row = dict(arm=k[0], category=k[1] if len(k) > 1 else "(all)")
        ok = d[d.gate == PASS]
        row.update(n_calls=len(d), precision_before=float(d.correct.mean()),
                   n_passed=len(ok), precision_after=float(ok.correct.mean()) if len(ok) else np.nan,
                   n_abstained=int((d.gate == ABSTAIN).sum()), n_rejected=int((d.gate == REJECT).sum()),
                   precision_removed=float(d.loc[d.gate != PASS, "correct"].mean())
                   if (d.gate != PASS).any() else np.nan)
        row["precision_gain"] = row["precision_after"] - row["precision_before"]
        row["recall_cost"] = 1 - row["n_passed"] / row["n_calls"] if row["n_calls"] else np.nan
        rows.append(row)
    per_rule = []
    for r, d in C[C.gate != PASS].groupby(C.gate_reason.str.split(":").str[0]):
        per_rule.append(dict(rule=r, n_removed=len(d), share_of_removed_that_were_wrong=float(1 - d.correct.mean()),
                             n_wrong_removed=int((~d.correct).sum()), n_right_removed=int(d.correct.sum())))
    return pd.DataFrame(rows), pd.DataFrame(per_rule)


def clustering_only_reach(R: pd.DataFrame, precision: float = 0.8) -> pd.DataFrame:
    """Where clustering is irreplaceable, measured: per label type, whether a supervised member could be trained
    at all, the calls layer 1 makes at `precision` and the calls layer 2 makes, so the label types that ONLY the
    clustering reaches are named rather than asserted. `n_only_layer1` counts the types where layer 2 makes none."""
    col = f"new_{precision:g}"
    D = R[R.testable.astype(bool)].copy()
    cats = dict(zip(PR.label_categories()["type"], PR.label_categories()["category"]))
    D["category"] = D.type.map(cats)
    piv = D.pivot_table(index=["category", "type", "n_known", "n_labelled_used", "n_classes"], columns="arm",
                        values=col, aggfunc="max").reset_index()
    l1 = LAYER1_ARM if LAYER1_ARM in piv.columns else None
    l2 = "layer 2 (best)" if "layer 2 (best)" in piv.columns else None
    piv["layer1_calls"] = piv[l1] if l1 else 0
    piv["layer2_calls"] = piv[l2] if l2 else 0
    mem = D.drop_duplicates("type").set_index("type")["members"]
    piv["supervised_member"] = [any(m in str(mem.get(t, "")) for m in LAYER2 + LAYER2_STACKED) for t in piv.type]
    piv["only_layer1"] = (piv.layer1_calls > 0) & (piv.layer2_calls == 0)
    return piv


# ------------------------------------------------------------------------------------------------- the driver
_W = {}


def _part(t):
    """One label type of `run` (module level so worker processes can run it); cached as a part file."""
    w = _W
    tag = PR.part_path(w["part"], t)
    if os.path.exists(tag):
        return tag
    t0 = time.time()
    d = PR.type_inputs(w, t, "weighted views" in w["members"])
    r = type_layers(w["T"][t], w["known"][t], d["genes"], d["C"], w["fam"], w["precisions"], w["seed"], w["ids"],
                    t in PR.OPEN_WORLD, P=d["P"], X=d["X"], Cv=d["Cv"], members=w["members"], perms=w["perms"],
                    lomo=w["lomo"])
    pd.to_pickle(r, tag)
    with open(os.path.join(os.path.dirname(tag), "runtime.tsv"), "a") as fh:
        fh.write(f"{t}\t{time.time() - t0:.1f}\t{0 if r is None else r[0]['n_classes']}\t"
                 f"{0 if r is None else r[0]['n_labelled_used']}\t{'' if r is None else r[0]['members']}\n")
    log("layers", t, "not testable" if r is None else
        {a: int(v) for a, v in zip(r[2].query("fold == -1").arm, r[2].query("fold == -1")["new_0.8"])}
        if "new_0.8" in r[2].columns else "")
    return tag


def run(inputs, labels, gene_graph, out, organism="tg", perms=1000, precisions=PR.PRECISIONS,
        removal=PR.SOURCE_REMOVAL, seed: int = 0, members=MEMBERS, workers: int = 1, tag: str = "layers",
        existing_only: bool = False, families=None, lomo: bool = True, shard: str = ""):
    """Layers 1 and 2 and the ensemble over every label type of an organism. Writes
    <tag>_<org>_summary.csv (per label type and arm: held-out AUROC / AUPRC, the permutation test, calls and
    held-out precision at each demanded precision), _calls.csv (every arm's new calls with the layer scores and
    the fitted margin), _arms.csv (per arm and fold), _members.csv, _complementarity.csv, _lomo.csv and
    _membership.csv (the keep / drop verdict per member). Resumable: one part per label type."""
    w = PR.calls_context(inputs, labels, gene_graph, out, organism, removal, seed, families)
    T, REM, views, ids, known = (w[k] for k in ("T", "REM", "views", "ids", "known"))
    part = os.path.join(w["cache"], f"{tag}_parts")
    os.makedirs(part, exist_ok=True)
    _W.update(w, part=part, precisions=precisions, members=tuple(members), perms=perms, lomo=lomo)
    types = list(T)
    if shard:                       # "i/n": this process computes every n-th label type, so several 8 GB scopes
        i, n = (int(x) for x in shard.split("/"))   # share the work instead of each redoing the whole list
        order = types[i::n] + [t for t in types if t not in types[i::n]]
        types = order              # its own share first, then the rest as a backstop for a scope that dies
    if existing_only:
        types = [t for t in types if os.path.exists(PR.part_path(part, t))]
        tag = f"{tag}_partial"
        tags = [PR.part_path(part, t) for t in types]
    elif workers > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(workers) as pool:
            tags = pool.map(_part, types, chunksize=1)
    else:
        tags = [_part(t) for t in types]
    summ, cl, ar, me, co, lo, hc = [], [], [], [], [], [], []
    for t, f in zip(types, tags):
        vs = [v for v in views if v not in PR.removed_views(REM, t)]
        base = dict(type=t, n_known=len(known[t]), embedding=PR.embedding_name(vs, views),
                    removed_views=" ".join(PR.removed_views(REM, t)))
        r = pd.read_pickle(f)
        if r is None:
            summ.append(base | dict(testable=False))
            continue
        s, c, a, m, x, l = r[:6]
        if len(r) > 6 and len(r[6]):
            hc.append(r[6].assign(label_type=t))
        A = a[a.fold == -1].drop(columns=["fold"])
        for _, row in A.iterrows():
            summ.append(base | dict(testable=True) | s | row.to_dict())
        cl.append(c.assign(label_type=t))
        ar.append(a.assign(type=t))
        me.append(m.assign(type=t))
        co.append(x.assign(type=t))
        lo.append(l.assign(type=t))
    R = pd.DataFrame(summ)
    R.insert(0, "organism", organism)
    for a in pd.unique(R.get("arm", pd.Series(dtype=object)).dropna()):
        m = (R.arm == a) & R.p_heldout.notna()
        R.loc[m, "q_heldout"] = bh(R.loc[m, "p_heldout"].values)
    R["significant"] = R.get("q_heldout", np.nan) < 0.05
    R.to_csv(os.path.join(out, f"{tag}_{organism}_summary.csv"), index=False)
    CL = pd.concat(cl) if cl else pd.DataFrame()
    CL.to_csv(os.path.join(out, f"{tag}_{organism}_calls.csv"), index=False)
    AR = pd.concat(ar) if ar else pd.DataFrame()
    AR.to_csv(os.path.join(out, f"{tag}_{organism}_arms.csv"), index=False)
    HC = pd.concat(hc) if hc else pd.DataFrame()
    HC.to_csv(os.path.join(out, f"{tag}_{organism}_heldout_calls.csv"), index=False)
    log("held-out calls for the gate:", len(HC), "from", HC.label_type.nunique() if len(HC) else 0, "label types")
    ME = pd.concat(me) if me else pd.DataFrame()
    CO = pd.concat(co) if co else pd.DataFrame()
    LO = pd.concat(lo) if lo else pd.DataFrame()
    ME.to_csv(os.path.join(out, f"{tag}_{organism}_members.csv"), index=False)
    CO.to_csv(os.path.join(out, f"{tag}_{organism}_complementarity.csv"), index=False)
    LO.to_csv(os.path.join(out, f"{tag}_{organism}_lomo.csv"), index=False)
    if len(LO):
        membership(LO, ME, CO).to_csv(os.path.join(out, f"{tag}_{organism}_membership.csv"), index=False)
    if len(AR):
        cats = dict(zip(PR.label_categories()["type"], PR.label_categories()["category"]))
        wins(AR, cats).to_csv(os.path.join(out, f"{tag}_{organism}_member_wins.csv"), index=False)
    return R, CL, AR


def category_table(R: pd.DataFrame, metric: str = "auroc", categories: dict | None = None) -> pd.DataFrame:
    """Figure 3's first panel: per label category and arm, the mean held-out metric over the category's testable
    label types with its spread, and the calls each arm makes."""
    cats = categories or dict(zip(PR.label_categories()["type"], PR.label_categories()["category"]))
    D = R[R.testable.astype(bool)].copy()
    D["category"] = D.type.map(cats)
    g = D.groupby(["category", "arm"])
    out = pd.DataFrame({f"{metric}_mean": g[f"{metric}_mean"].mean(), f"{metric}_sd": g[f"{metric}_mean"].std(ddof=1),
                        "n_types": g.size()})
    for c in [c for c in D.columns if c.startswith("new_") or c.startswith("heldout_precision_")]:
        out[c] = g[c].sum() if c.startswith("new_") else g[c].mean()
    return out.reset_index()


def engine_table(R: pd.DataFrame, precision: float = 0.8) -> pd.DataFrame:
    """The engine comparison of Figure 3: one row per arm over all testable label types -- the mean held-out
    AUROC and AUPRC, how many calls the arm makes at `precision` and how many of those are new (the gene had no
    label of that type), the mean calibrated precision of those calls, and on how many types the arm beat the
    shuffled-label null after Benjamini-Hochberg."""
    D = R[R.testable.astype(bool)].copy()
    g = D.groupby("arm")
    cols = {"n_types": g.type.nunique(), "auroc_mean": g.auroc_mean.mean(), "auroc_sd": g.auroc_mean.std(ddof=1),
            "auprc_mean": g.auprc_mean.mean(), "auprc_sd": g.auprc_mean.std(ddof=1),
            f"calls_{precision}": g[f"heldout_calls_{precision}"].sum(),
            f"new_{precision}": g[f"new_{precision}"].sum(),
            f"precision_{precision}": g[f"heldout_precision_{precision}"].mean()}
    if "significant" in D.columns:
        cols["n_types_significant"] = g.significant.sum()
    return pd.DataFrame(cols).reset_index().sort_values("auroc_mean", ascending=False).reset_index(drop=True)


def layer_deltas(CL: pd.DataFrame, precision: float = 0.8, layers=(LAYER1_ARM, "layer 2 (best)", ENSEMBLE)) -> pd.DataFrame:
    """How many calls each layer adds to and removes from the one before it, at `precision`: the (gene, type,
    class) sets of consecutive arms."""
    S = {a: set(map(tuple, CL.loc[(CL.arm == a) & (CL.estimated_precision >= precision),
                                  ["gene_id", "label_type", "label_class"]].itertuples(index=False, name=None)))
         for a in layers if (CL.arm == a).any()}
    rows, prev = [], None
    for a in layers:
        if a not in S:
            continue
        rows.append(dict(arm=a, n_calls=len(S[a]),
                         n_added=len(S[a] - S[prev]) if prev else len(S[a]),
                         n_removed=len(S[prev] - S[a]) if prev else 0,
                         n_kept=len(S[a] & S[prev]) if prev else len(S[a]), previous=prev or ""))
        prev = a
    return pd.DataFrame(rows)


def agreement_bands(CL: pd.DataFrame, arm: str = ENSEMBLE, bands=(0.0, 0.1, 0.2, 0.4, 1.0)) -> pd.DataFrame:
    """Is the agreement of layers 1 and 2 a confidence signal? Calls of one arm binned by |layer 1 - layer 2|
    with the precision they claim in each bin."""
    D = CL[(CL.arm == arm) & CL.layer1_score.notna() & CL.layer2_score.notna()].copy()
    D["disagreement"] = (D.layer1_score - D.layer2_score).abs()
    D["band"] = pd.cut(D.disagreement, list(bands), include_lowest=True)
    g = D.groupby("band", observed=True)
    return pd.DataFrame({"n_calls": g.size(), "estimated_precision_mean": g.estimated_precision.mean(),
                         "estimated_precision_sd": g.estimated_precision.std(ddof=1)}).reset_index()


def call_verdicts(CL: pd.DataFrame, inputs, labels, gene_graph, out, organism="tg",
                  removal=PR.SOURCE_REMOVAL, families=None, precision: float = 0.8, E=None) -> pd.DataFrame | None:
    """The ToxoDB reading of every distinct hypothesis in `CL` (`call_checks.novelty`, the same check as the Fig 2B
    novelty table), so layer 3 can reject a call the annotation already contradicts. One row per (gene, label
    type, label class), whichever arm proposed it."""
    if E is None:
        return None
    from . import call_checks as CC
    w = PR.calls_context(inputs, labels, gene_graph, out, organism, removal, 0, families)
    G = CL[CL.estimated_precision >= precision].drop_duplicates(["gene_id", "label_type", "label_class"])
    G = G[["gene_id", "label_type", "label_class", "estimated_precision"]]
    N = CC.novelty(G, w["T"], w["ids"], E, precision)
    return N[["gene_id", "label_type", "label_class", "verdict", "verdict_source", "novelty_layer", "product",
              "gene_name"]]


# --------------------------------------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="parascape-layered-inference", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="layers 1 and 2 and the ensemble over every label type")
    g = sub.add_parser("gate", help="layer 3 over the calls of a finished run")
    t = sub.add_parser("tables", help="the Figure 3 tables from a finished run")
    h = sub.add_parser("h2h", help="the layer-2 head-to-head: which model on which input corrects layer 1")
    for p in (r, g, t, h):
        p.add_argument("--inputs", required=True)
        p.add_argument("--labels", required=True)
        p.add_argument("--gene-graph", default=None)
        p.add_argument("--out", required=True)
        p.add_argument("--organism", default="tg")
        p.add_argument("--tag", default="layers")
        p.add_argument("--removal", default=PR.SOURCE_REMOVAL)
        p.add_argument("--families", default=None)
    r.add_argument("--workers", type=int, default=1)
    r.add_argument("--perms", type=int, default=1000)
    r.add_argument("--seed", type=int, default=0)
    r.add_argument("--members", nargs="*", default=list(MEMBERS))
    r.add_argument("--existing-only", action="store_true")
    r.add_argument("--no-lomo", action="store_true")
    r.add_argument("--shard", default="", help='"i/n": take every n-th label type first, for several scopes')
    for p in (g, t):
        p.add_argument("--precision", type=float, default=0.8)
    g.add_argument("--rules", default=LAYER3_RULES)
    g.add_argument("--novelty", default=None, help="novelty CSV of call_checks (the ToxoDB verdicts)")
    g.add_argument("--kinds", nargs="*", default=list(GATE_KINDS), choices=list(GATE_KINDS_ALL),
                   help="which layer-3 rules to apply")
    h.add_argument("--stage", default="cache", choices=("cache", "controls", "graph", "table"))
    h.add_argument("--types", nargs="*", default=None)
    h.add_argument("--seeds", nargs="*", type=int, default=list(PR.SEEDS))
    h.add_argument("--models", nargs="*", default=["logistic", "xgboost"])
    h.add_argument("--variants", nargs="*", default=list(H2H_VARIANTS))
    h.add_argument("--summary", default=None, help="a predictiveness calls summary CSV, to pick the label types")
    h.add_argument("--per-category", type=int, default=H2H_PER_CATEGORY)
    h.add_argument("--device", default="cuda")
    h.add_argument("--workers", type=int, default=1)
    h.add_argument("--gt-batch", type=int, default=GT_BATCH,
                   help="label types per graph-transformer fit (GPU memory)")
    h.add_argument("--suffix", default="", help="added to the output file name, so types can run side by side")
    a = ap.parse_args(argv)
    if a.cmd == "h2h":
        h2h(a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.stage, a.types, tuple(a.seeds), a.removal,
            a.families, a.summary, a.device, a.workers, tuple(a.models), tuple(a.variants), a.per_category,
            a.suffix, a.gt_batch)
        return 0
    if a.cmd == "run":
        run(a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.perms, PR.PRECISIONS, a.removal, a.seed,
            tuple(a.members), a.workers, a.tag, a.existing_only, a.families, not a.no_lomo, a.shard)
        return 0
    CL = pd.read_csv(os.path.join(a.out, f"{a.tag}_{a.organism}_calls.csv"))
    R = pd.read_csv(os.path.join(a.out, f"{a.tag}_{a.organism}_summary.csv"))
    if a.cmd == "gate":
        L = pd.read_parquet(a.labels)
        E = None
        try:
            from .annotation_evidence import Evidence
            E = Evidence()
        except Exception as e:                                   # no annotation table: the word rules still run
            log("gate: no annotation table", e)
        V = (pd.read_csv(a.novelty) if a.novelty and os.path.exists(a.novelty)
             else call_verdicts(CL, a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.removal, a.families,
                                a.precision, E))
        if V is not None:
            V.to_csv(os.path.join(a.out, f"{a.tag}_{a.organism}_verdicts.csv"), index=False)
        terms = gene_terms(L, E)
        C = gate(CL, layer3_rules(a.rules), terms, V, a.precision, kinds=tuple(a.kinds))
        C.to_csv(os.path.join(a.out, f"{a.tag}_{a.organism}_gated.csv"), index=False)
        cats = dict(zip(PR.label_categories()["type"], PR.label_categories()["category"]))
        gate_summary(C, cats).to_csv(os.path.join(a.out, f"{a.tag}_{a.organism}_gate_summary.csv"), index=False)
        hp = os.path.join(a.out, f"{a.tag}_{a.organism}_heldout_calls.csv")
        if os.path.exists(hp):                      # the gate measured where the answer is known
            HC = pd.read_csv(hp)
            GE, PRu = gate_effect(HC, layer3_rules(a.rules), terms, None, a.precision, cats,
                                  kinds=tuple(a.kinds))
            GE.to_csv(os.path.join(a.out, f"{a.tag}_{a.organism}_gate_effect.csv"), index=False)
            PRu.to_csv(os.path.join(a.out, f"{a.tag}_{a.organism}_gate_rules.csv"), index=False)
        clustering_only_reach(R, a.precision).to_csv(
            os.path.join(a.out, f"{a.tag}_{a.organism}_clustering_reach.csv"), index=False)
        return 0
    for name, D in (("engine", engine_table(R, a.precision)),
                    ("category_auroc", category_table(R, "auroc")), ("category_auprc", category_table(R, "auprc")),
                    ("layer_deltas", layer_deltas(CL, a.precision)), ("agreement", agreement_bands(CL))):
        D.to_csv(os.path.join(a.out, f"{a.tag}_{a.organism}_{name}.csv"), index=False)
    return 0




# ================================================================ layer 2 decided by experiment (Einar 2026-12-13)
#: the three input variants of the head-to-head: what a layer-2 model is allowed to see. Only the graph
#: transformer can use the typed edge layers, so for the logistic and XGBoost controls "views + network" means
#: the feature columns alone -- that is the point of the controls: a gain the graph model does not share with
#: them is the graph's, a gain they share is only the clustering scores or the columns.
H2H_VARIANTS = ("clustering only", "views + network", "clustering + views + network")
#: the models compared on every variant; "graph transformer" needs torch_geometric (env toxonet)
H2H_MODELS = ("logistic", "xgboost", "graph transformer")
#: at most this many label types per category enter the head-to-head (run time; the widest types first)
H2H_PER_CATEGORY = 2


def select_types(R: pd.DataFrame, per_category: int = H2H_PER_CATEGORY, categories: dict | None = None,
                 max_classes: int | None = None) -> list:
    """The label types of the head-to-head: per category the `per_category` testable types with the most known
    genes, so every category is represented without running all 43."""
    cats = categories or dict(zip(PR.label_categories()["type"], PR.label_categories()["category"]))
    D = R[R.testable.astype(bool)].drop_duplicates("type").copy()
    D["category"] = D.type.map(cats)
    out = []
    for _c, d in D.groupby("category"):
        out += list(d.sort_values("n_known", ascending=False).type.head(per_category))
    return out


#: predictiveness view -> the gene-graph feature views and typed edge layers built from the same data, so a
#: label type that may not use a view may not use them either (`source_removal.tsv` carried into the gene graph)
VIEW_MAP = {
    "transcript": (("rna_contrasts",), ("coexpression",)),
    "translation": (("translation",), ("cotranslation",)),
    "chromatin": (("chromatin",), ()),
    "protein_abundance": (("protein_abundance",), ()),
    "fitness": (("fitness",), ("cofitness",)),
    "place": ((), ("compartment",)),
    "interaction": (("IP-MS / proximity", "crosslinks"), ("ip_ms", "xlms", "unwritten_interaction",
                                                          "structural_hole")),
    "sequence": (("sequence",), ()),
    "structure_computed": (("structure_computed", "structure_measured"), ("struct",)),
    "conservation": (("conservation",), ("orthogroup",)),
    "esm": (("esm",), ()),
    "secondary_structure": (("secondary_structure",), ()),
    "3di": (("3di",), ("struct",)),
    "domain": (("domain",), ("domain",)),
}


def gg_removal(removed_views, gg) -> tuple:
    """(allowed-column mask, edge layers to drop) in the gene graph for a label type whose `removed_views` are
    taken out of the predictiveness embedding. Conservative: a gene-graph view or layer built from the same data
    goes too, and the literature layers go with any paper-read label type."""
    bad_v, bad_l = set(), set()
    for v in removed_views:
        vs, ls = VIEW_MAP.get(v, ((v,), ()))
        bad_v |= set(vs)
        bad_l |= set(ls)
    return ~np.isin(gg.col_view, list(bad_v)), sorted(bad_l)


def layer1_cache(w: dict, t: str, seed: int, path: str, gg_ids, members=LAYER1):
    """Layer 1's out-of-fold scores for one label type and seed, on the gene-graph gene order, so a layer-2
    model in another environment can read them. Writes an npz with: `fold` (outer family fold per gene, -1 when
    the gene carries no label of the type), `y` (class index per gene, -1 unlabelled), `Z` (fold x gene x
    member-block, the scores a model may use for that fold: training genes from the inner folds, held-out genes
    from a fit on all the training genes), `inner` (inner AUROC per fold and member), `names`, `members`."""
    if os.path.exists(path):
        return path
    d = PR.type_inputs(w, t, "weighted views" in members)
    genes, C, P, X, Cv = d["genes"], d["C"], d["P"], d["X"], d["Cv"]
    ts = PR.type_setup(w["T"][t], genes, C, w["fam"], seed, t in PR.OPEN_WORLD, P, X, Cv)
    if ts is None:
        np.savez_compressed(path, testable=np.array(False), label_type=np.array(t, object),
                            seed=np.array(seed))
        return path
    rws, Y, names, ctx, choice, fo = (ts[k] for k in ("rws", "Y", "names", "ctx", "choice", "fo"))
    use = [m for m in members if m != "weighted views" or Cv]
    nrow, ncls = Y.shape
    pos = {g: i for i, g in enumerate(np.asarray(gg_ids, str))}
    gidx = np.array([pos.get(str(w["ids"][genes[r]]), -1) for r in rws], int)
    n = len(gg_ids)
    Z = np.zeros((PR.NFOLD, n, len(use) * ncls), np.float16)
    inner = np.full((PR.NFOLD, len(use)), np.nan)
    for f in range(PR.NFOLD):
        tr, te = fo != f, fo == f
        tri = np.where(tr)[0]
        inn = family_folds(ctx["fl"][tri], N_INNER, 100 + seed)
        r = choice[(seed, f)]
        zin = {p: np.zeros((nrow, ncls)) for p in use}
        for g in range(N_INNER):
            trg = np.zeros(nrow, bool)
            trg[tri[inn != g]] = True
            teg = tri[inn == g]
            for p in use:
                zin[p][teg] = PR.predictor_scores(p, ctx, Y, trg, rws[teg], r)
        for i, p in enumerate(use):
            inner[f, i] = float(np.nanmean([PR.auroc(zin[p][tri[inn == g]], Y[tri[inn == g]])
                                            for g in range(N_INNER)]))
            zin[p][te] = PR.predictor_scores(p, ctx, Y, tr, rws[te], r)
            # genes with no label of the type: scored by a model trained on this fold's training genes
            other = np.setdiff1d(np.arange(len(genes)), rws)
            s_other = PR.predictor_scores(p, ctx, Y, tr, other, r)
            ok = gidx >= 0
            Z[f, gidx[ok], i * ncls:(i + 1) * ncls] = zin[p][ok]
            og = np.array([pos.get(str(w["ids"][genes[k]]), -1) for k in other], int)
            m = og >= 0
            Z[f, og[m], i * ncls:(i + 1) * ncls] = s_other[m]
    yc = np.full(n, -1, np.int64)
    fold = np.full(n, -1, np.int64)
    ok = gidx >= 0
    yc[gidx[ok]] = np.array([names.index(s) for s in PR.label_strings(Y, names)[ok]])
    fold[gidx[ok]] = fo[ok]
    np.savez_compressed(path, testable=np.array(True), fold=fold, y=yc, Z=Z, inner=inner,
                        names=np.array(names, object), members=np.array(use, object),
                        gene_id=np.asarray(gg_ids, str),
                        removed_views=np.array(PR.removed_views(w["REM"], t), object),
                        label_type=np.array(t, object), seed=np.array(seed))
    return path


def h2h_columns(variant: str) -> tuple:
    """(use the data / network columns, use the layer-1 columns) of one input variant."""
    if variant == "clustering only":
        return False, True
    if variant == "views + network":
        return True, False
    return True, True


def fixes_and_breaks(P, y, ref, classes) -> dict:
    """What a layer-2 model does to layer 1's held-out mistakes: of the genes layer 1 gets wrong, the share the
    model gets right (fixes); of the genes layer 1 gets right, the share the model gets wrong (breaks)."""
    top = np.argmax(P, axis=1)
    rtop = np.argmax(ref, axis=1)
    right, rright = top == y, rtop == y
    wrong = ~rright
    return dict(n_heldout=int(len(y)), n_layer1_wrong=int(wrong.sum()), n_layer1_right=int(rright.sum()),
                n_fixed=int((wrong & right).sum()), n_broken=int((rright & ~right).sum()),
                fix_rate=float((wrong & right).sum() / wrong.sum()) if wrong.sum() else np.nan,
                break_rate=float((rright & ~right).sum() / rright.sum()) if rright.sum() else np.nan,
                accuracy=float(right.mean()), accuracy_layer1=float(rright.mean()))


def best_layer1(cache: dict, fold: int) -> np.ndarray:
    """Layer 1's own held-out scores for one fold: the member with the best inner AUROC on that fold's training
    genes (so the reference is chosen without the held-out labels)."""
    mem = list(cache["members"])
    ncls = len(cache["names"])
    i = int(np.nanargmax(cache["inner"][fold])) if np.isfinite(cache["inner"][fold]).any() else 0
    return np.asarray(cache["Z"][fold][:, i * ncls:(i + 1) * ncls], np.float32), mem[i]


def _augmented(gg, cache: dict, fold: int, use_data: bool, use_layer1: bool, allowed_cols):
    """(X, column view per column, allowed-column mask) of one input variant for one fold: the gene-graph
    columns this label may use, the layer-1 blocks of that fold, or both."""
    n = gg.n
    blocks, views, names = [], [], []
    if use_data:
        blocks.append(gg.X)
        views.append(gg.col_view)
        names.append(gg.col_name)
    if use_layer1:
        Z = np.asarray(cache["Z"][fold], np.float32)
        blocks.append(Z)
        views.append(np.full(Z.shape[1], "layer1"))
        names.append(np.array([f"layer1__{m}__{c}" for m in cache["members"] for c in cache["names"]], object))
    X = np.hstack(blocks) if blocks else np.zeros((n, 0), np.float32)
    cv = np.concatenate(views) if views else np.array([], object)
    cn = np.concatenate(names) if names else np.array([], object)
    ok = np.concatenate([allowed_cols if use_data else np.array([], bool),
                         np.ones(X.shape[1] - (gg.X.shape[1] if use_data else 0), bool)])
    return X.astype(np.float32), cv, cn, ok


def h2h_controls(gg, caches: dict, models=("logistic", "xgboost"), variants=H2H_VARIANTS, seeds=PR.SEEDS,
                 log=log) -> pd.DataFrame:
    """Logistic regression and XGBoost on every input variant, on the same outer folds as layer 1. The cheap
    controls that say whether a gain comes from the graph or merely from having clustering scores as features."""
    from . import methods as MT
    from .gene_graph_dataset import allowed as _allowed
    rows = []
    for (t, seed), c in caches.items():
        if seed not in seeds or not bool(c["testable"]):
            continue
        names = list(c["names"])
        y = np.where(c["y"] >= 0, np.array(names + ["?"], object)[c["y"]], None)
        fold = c["fold"]
        acols, _dl = gg_removal(list(c["removed_views"]) if "removed_views" in c else [], gg)
        for v in variants:
            ud, ul = h2h_columns(v)
            for f in range(PR.NFOLD):
                te = fold == f
                tr = (fold >= 0) & ~te
                if te.sum() < MIN_CALLS or len(np.unique(c["y"][tr])) < 2:
                    continue
                X, cv, cn, ok = _augmented(gg, c, f, ud, ul, acols)
                Xa = X[:, ok]
                ref, _m = best_layer1(c, f)
                for m in models:
                    if m == "logistic":
                        P = MT.logistic_proba(Xa, y, tr, te, names, seed=seed)
                    else:
                        try:
                            P = MT.xgboost_proba(Xa, y, tr, te, names, gg.fam, seed=seed)
                        except ImportError:
                            continue
                    P = np.asarray(P, float)
                    Yb = np.zeros((int(te.sum()), len(names)), bool)
                    Yb[np.arange(int(te.sum())), c["y"][te]] = True
                    rows.append(dict(type=t, seed=seed, variant=v, model=m, fold=f,
                                     auroc=PR.auroc(P, Yb), auprc=PR.auprc(P, Yb)[0],
                                     **fixes_and_breaks(P, c["y"][te], ref[te], names)))
                log("h2h", t, seed, v, f, "done")
    return pd.DataFrame(rows)


#: label types per graph-transformer fit; all 16 at once needs more than 24 GB of GPU memory
GT_BATCH = 4


def h2h_graph(gg, caches: dict, variants=H2H_VARIANTS, seeds=PR.SEEDS, cfg=None, device: str = "cuda",
              log=log, batch: int = GT_BATCH) -> pd.DataFrame:
    """The item-136 graph transformer (`gene_graph_model.fit_predict`, reused) on every input variant: one
    multi-task fit per variant, seed and outer fold over all the head-to-head label types at once. In variant
    "clustering only" the data columns are blanked and only the layer-1 blocks remain; the typed edge layers are
    the network, so that variant keeps them (a graph model with no node features is not the question)."""
    from . import gene_graph_dataset as G
    from . import gene_graph_model as GM
    cfg = {**GM.V2, **(cfg or {})}
    rows = []
    types = sorted({t for t, _s in caches if bool(caches[(t, _s)]["testable"])})
    groups = [types[i:i + batch] for i in range(0, len(types), batch)]
    for seed, grp in [(s, g) for s in seeds for g in groups]:
        cs = {t: caches[(t, seed)] for t in grp if (t, seed) in caches and bool(caches[(t, seed)]["testable"])}
        if not cs:
            continue
        for v in variants:
            ud, ul = h2h_columns(v)
            for f in range(PR.NFOLD):
                X = [gg.X] if ud else []
                cv = [gg.col_view] if ud else []
                cn = [gg.col_name] if ud else []
                cy = [gg.col_year] if ud else []
                span = {}
                for t, c in cs.items():
                    if not ul:
                        continue
                    Z = np.asarray(c["Z"][f], np.float32)
                    span[t] = (sum(b.shape[1] for b in X), Z.shape[1])
                    X.append(Z)
                    cv.append(np.full(Z.shape[1], f"layer1 {t}"))
                    cn.append(np.array([f"layer1__{t}__{m}__{cl}" for m in c["members"] for cl in c["names"]],
                                       object))
                    cy.append(np.zeros(Z.shape[1]))
                if not X:
                    continue
                Xf = np.hstack(X).astype(np.float32)
                g2 = G.GeneGraph(ids=gg.ids, fam=gg.fam, fin=gg.fin, X=Xf, col_view=np.concatenate(cv),
                                 col_name=np.concatenate(cn), col_year=np.concatenate(cy), edges=gg.edges,
                                 layer_year=gg.layer_year, labels={}, curated_weights=gg.curated_weights)
                tasks = []
                for t, c in cs.items():
                    names = list(c["names"])
                    y = np.where(c["y"] >= 0, np.array(names + ["?"], object)[c["y"]], None)
                    te = c["fold"] == f
                    tr = (c["fold"] >= 0) & ~te
                    if te.sum() < MIN_CALLS or len(np.unique(c["y"][tr])) < 2:
                        continue
                    acols, drop_l = gg_removal(list(c["removed_views"]) if "removed_views" in c else [], gg)
                    cols = np.zeros(Xf.shape[1], bool)
                    if ud:
                        cols[:gg.X.shape[1]] = acols
                    if ul and t in span:
                        s0, w = span[t]
                        cols[s0:s0 + w] = True       # a label sees only its OWN layer-1 block
                    tasks.append(G.Task(
                        split="family", label=t, y=y, kind="categorical", train=tr, test=te, cols=cols,
                        layers=sorted(set(gg.edges) - set(G.circular_layers(t)) - set(GM.V2_DROP_LAYERS)
                                      - set(drop_l)),
                        pu=False, positive=None, fold=c["fold"], type=t))
                if not tasks:
                    continue
                out = GM.fit_predict(g2, tasks, seed=seed, device=device, cfg=cfg, log=log)
                for task in tasks:
                    c = cs[task.label]
                    names = list(c["names"])
                    r = out[task.label]
                    P = np.asarray(r["P_all"], float)[task.test]
                    idx = [names.index(x) for x in r["classes"]]
                    Q = np.zeros((len(P), len(names)))
                    Q[:, idx] = P
                    yte = c["y"][task.test]
                    Yb = np.zeros((len(yte), len(names)), bool)
                    Yb[np.arange(len(yte)), yte] = True
                    ref, _m = best_layer1(c, f)
                    rows.append(dict(type=task.label, seed=seed, variant=v, model="graph transformer", fold=f,
                                     auroc=PR.auroc(Q, Yb), auprc=PR.auprc(Q, Yb)[0],
                                     **fixes_and_breaks(Q, yte, ref[task.test], names)))
                log("h2h graph", seed, v, f, "done")
    return pd.DataFrame(rows)


def h2h_layer1(caches: dict, seeds=PR.SEEDS) -> pd.DataFrame:
    """Layer 1 alone on the same folds, as the line every layer-2 model has to beat."""
    rows = []
    for (t, seed), c in caches.items():
        if seed not in seeds or not bool(c["testable"]):
            continue
        names = list(c["names"])
        for f in range(PR.NFOLD):
            te = c["fold"] == f
            if te.sum() < MIN_CALLS:
                continue
            ref, m = best_layer1(c, f)
            yte = c["y"][te]
            Yb = np.zeros((len(yte), len(names)), bool)
            Yb[np.arange(len(yte)), yte] = True
            rows.append(dict(type=t, seed=seed, variant="layer 1", model=f"layer 1 ({m})", fold=f,
                             auroc=PR.auroc(ref[te], Yb), auprc=PR.auprc(ref[te], Yb)[0],
                             **fixes_and_breaks(ref[te], yte, ref[te], names)))
    return pd.DataFrame(rows)


def h2h_table(H: pd.DataFrame, categories: dict | None = None, metric: str = "auroc") -> pd.DataFrame:
    """The head-to-head table: per label category, model and input variant, the held-out metric with its spread
    over folds and seeds, and what the model does to layer 1's mistakes (fixes, breaks, and their difference)."""
    cats = categories or dict(zip(PR.label_categories()["type"], PR.label_categories()["category"]))
    D = H.copy()
    D["category"] = D.type.map(cats)
    g = D.groupby(["category", "model", "variant"])
    out = pd.DataFrame({f"{metric}_mean": g[metric].mean(), f"{metric}_sd": g[metric].std(ddof=1),
                        "auprc_mean": g.auprc.mean(), "auprc_sd": g.auprc.std(ddof=1),
                        "n_types": g.type.nunique(), "n_runs": g.size(),
                        "n_layer1_wrong": g.n_layer1_wrong.sum(), "n_fixed": g.n_fixed.sum(),
                        "n_broken": g.n_broken.sum(), "fix_rate_mean": g.fix_rate.mean(),
                        "fix_rate_sd": g.fix_rate.std(ddof=1), "break_rate_mean": g.break_rate.mean(),
                        "break_rate_sd": g.break_rate.std(ddof=1),
                        "accuracy_mean": g.accuracy.mean(), "accuracy_layer1_mean": g.accuracy_layer1.mean()})
    out["net_fixed"] = out.n_fixed - out.n_broken
    out["corrects_layer1"] = out.net_fixed > 0
    return out.reset_index()


def h2h_recommendation(T: pd.DataFrame, metric: str = "auroc") -> pd.DataFrame:
    """Per model and variant, pooled over categories: the mean held-out metric, how many categories it leads,
    and whether it fixes more of layer 1's mistakes than it breaks. The evidence for the layer-2 choice."""
    lead = T.loc[T.groupby("category")[f"{metric}_mean"].idxmax(), ["category", "model", "variant"]]
    lead["leads"] = True
    D = T.merge(lead, on=["category", "model", "variant"], how="left")
    D["leads"] = D.leads.fillna(False)
    g = D.groupby(["model", "variant"])
    R = pd.DataFrame({f"{metric}_mean": g[f"{metric}_mean"].mean(), f"{metric}_sd": g[f"{metric}_mean"].std(ddof=1),
                      "auprc_mean": g.auprc_mean.mean(), "n_categories": g.size(),
                      "n_categories_led": g.leads.sum(), "n_fixed": g.n_fixed.sum(), "n_broken": g.n_broken.sum(),
                      "n_categories_correcting": g.corrects_layer1.sum()}).reset_index()
    R["net_fixed"] = R.n_fixed - R.n_broken
    return R.sort_values(f"{metric}_mean", ascending=False)


def load_caches(d: str, types=None, seeds=PR.SEEDS) -> dict:
    """{(label type, seed): the npz of `layer1_cache`} already written under `d`."""
    out = {}
    for fn in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if not fn.endswith(".npz") or not fn.startswith("layer1__"):
            continue
        z = dict(np.load(os.path.join(d, fn), allow_pickle=True))
        t, sd = str(z["label_type"]), int(z["seed"])
        if (types and t not in types) or sd not in seeds:
            continue
        out[(t, sd)] = z
    return out


def cache_name(t: str, seed: int) -> str:
    """A file name per label type and seed; the type itself is stored inside the npz, so the slug may be lossy."""
    slug = "".join(c if c.isalnum() else "_" for c in t).strip("_")
    return f"layer1__{slug}__seed{seed}.npz"


def h2h(inputs, labels, gene_graph, out, organism="tg", stage="cache", types=None, seeds=PR.SEEDS,
        removal=PR.SOURCE_REMOVAL, families=None, summary=None, device="cuda", workers: int = 1,
        models=("logistic", "xgboost"), variants=H2H_VARIANTS, per_category: int = H2H_PER_CATEGORY,
        suffix: str = "", gt_batch: int = GT_BATCH):
    """The layer-2 head-to-head (Einar 2026-12-13): which model, on which input, should correct layer 1.

    Stages, so the clustering (env with leidenalg) and the graph transformer (env with torch_geometric) can run
    apart: `cache` writes layer 1's out-of-fold scores per label type and seed; `controls` runs logistic
    regression and XGBoost on the three input variants; `graph` runs the item-136 graph transformer on the same
    three; `table` writes the comparison and the recommendation."""
    d = os.path.join(out, f"h2h_{organism}")
    os.makedirs(d, exist_ok=True)
    from . import gene_graph_dataset as G
    if types is None:
        R = pd.read_csv(summary) if summary else None
        types = select_types(R, per_category) if R is not None else None
    if stage == "cache":
        w = PR.calls_context(inputs, labels, gene_graph, out, organism, removal, 0, families)
        gg_ids = G.load(gene_graph).ids
        todo = [(t, s) for t in (types or list(w["T"])) for s in seeds]
        _H2H.update(w=w, d=d, gg_ids=gg_ids)
        if workers > 1:
            import multiprocessing as mp
            with mp.get_context("fork").Pool(workers) as pool:
                pool.map(_cache_part, todo, chunksize=1)
        else:
            for job in todo:
                _cache_part(job)
        return d
    gg = G.load(gene_graph)
    caches = load_caches(d, types, seeds)
    if stage == "controls":
        H = pd.concat([h2h_layer1(caches, seeds), h2h_controls(gg, caches, models, variants, seeds)],
                      ignore_index=True)
        H.to_csv(os.path.join(out, f"h2h_{organism}_controls{suffix}.csv"), index=False)
        return H
    if stage == "graph":
        H = h2h_graph(gg, caches, variants, seeds, device=device, batch=gt_batch)
        H.to_csv(os.path.join(out, f"h2h_{organism}_graph{suffix}.csv"), index=False)
        return H
    import glob
    parts = [pd.read_csv(f) for k in ("controls", "graph")
             for f in sorted(glob.glob(os.path.join(out, f"h2h_{organism}_{k}*.csv")))]
    H = pd.concat(parts, ignore_index=True)
    H.to_csv(os.path.join(out, f"h2h_{organism}_all.csv"), index=False)
    T = h2h_table(H)
    T.to_csv(os.path.join(out, f"h2h_{organism}_table.csv"), index=False)
    h2h_recommendation(T).to_csv(os.path.join(out, f"h2h_{organism}_recommendation.csv"), index=False)
    return T


_H2H = {}


def _cache_part(job):
    t, seed = job
    h = _H2H
    try:
        return layer1_cache(h["w"], t, seed, os.path.join(h["d"], cache_name(t, seed)), h["gg_ids"])
    except Exception as e:                                   # one label type must not stop the sweep
        log("layer1_cache failed", t, seed, repr(e))
        return None


if __name__ == "__main__":
    sys.exit(main())
