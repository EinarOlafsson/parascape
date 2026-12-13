"""Checks of the new calls of `predictiveness.calls` (paper Fig 2B; item 137, Einar 2026-12-12).

* **Coverage** (`coverage`): share of genes with a label per category before and after the calls. Label types that
  cover every gene are left out (with them "before" is 100 %), and so are "no" results (`NO_CALL`: not responsive,
  no stage bias ...), which are never called either. The same for the genes whose product is "hypothetical protein".
* **Calibration** (`calibration_check`, `reliability_table`): is a call made at estimated precision >= p right that often? Fully nested:
  for each outer fold the predictor, its scores AND the score -> precision curve come from the training genes only
  (curve from inner family folds); the held-out fold is then called with that curve and compared with its labels.
  `calls` itself fits one curve on the pooled held-out scores, so its own per-fold precisions are not independent.
* **Novelty** (`novelty`): each call against the ToxoDB product, name, GO, EC and user comments of the gene
  (`annotation_evidence`, `inference_findings.annotation_verdict`), then orthologues, domains, databases, papers.
* **Dark genome** (`dark_genes`, `dark_lighting`): the genes ToxoDB calls "hypothetical protein" and the labels
  they gain, per category and per gene (Fig 2B).
* **Gene map** (`label_status`): per gene and category, none / known / new, for the category maps on the Fig 1E UMAP.
* **Novelty summary** (`novelty_summary`): per category, the calls stated nowhere, recoverable elsewhere, already in
  ToxoDB (experimental / inferred) or contradicting it.
* **Drivers** (`call_drivers`): per category and data type, the mean drop in log-odds when the called gene loses that
  data type (`view_support`); significance by labels shuffled among the training genes and the model refitted.
* **Yield** (`yield_table`): new genes per category at each demanded precision, from the five fold models of the
  nested calibration, with the precision those calls reach on the held-out fold.
* **Examples** (`examples`): the best calls the annotation does not already state (not drawn as a figure).

CLI: ``python -m parascape.call_checks coverage|map|dark|calibration|novelty|drivers|examples --inputs ... --labels ... --out ... --tag ...``
(after `predictiveness calls` with the same arguments).
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

from . import predictiveness as PR
from .infer_benchmark import family_folds

#: label type -> label kind of `inference_findings.label_terms`; other types are matched by the words of the class
KINDS = {"compartment": "compartment", "host-facing": "host-facing", "secreted / exported": "host-facing",
         "complex": "complex", "pathway": "pathway", "GO process": "pathway", "interaction module": "interaction module",
         "EC": "enzyme class"}
#: types whose classes are measurements: an annotation does not state them, so "new" only means "not measured"
MEASUREMENT = {"fitness in vitro", "fitness in vivo", "life-cycle requirement (PlasmoGEM)", "condition-specific fitness",
               "synthetic-lethal partner", "intrinsically disordered", "abundance class", "mRNA stability",
               "translation efficiency", "stage-specific", "cell-cycle phase", "RNA-binding / m6A", "physical partner",
               "PTM", "palmitoylated", "imaging phenotype", "calcium-responsive", "fold class",
               "chromatin state at the gene", "antisense / alternative transcription", "differentiation regulator",
               "kinase / phosphatase substrate"}


def load_calls(out: str, tag: str, organism: str) -> tuple:
    R = pd.read_csv(os.path.join(out, f"{tag}_{organism}_summary.csv"))
    return R, pd.read_csv(os.path.join(out, f"{tag}_{organism}_genes.csv"))


def categories_of(types) -> dict:
    c = PR.label_categories()
    return {t: k for t, k in zip(c["type"], c["category"]) if t in set(types)}


def significant_types(R: pd.DataFrame) -> list:
    """Testable, significant label types that have unlabelled genes: the types that contribute new genes."""
    return list(R["type"][R.testable.astype(bool) & R.significant.fillna(False).astype(bool) & (R.n_candidates > 0)])


# --------------------------------------------------------------------------------------------- coverage
def label_masks(T: dict, known: dict, ids, R: pd.DataFrame, GL: pd.DataFrame, p: float = 0.8) -> tuple:
    """({category: genes with a label before}, {category: ... after the calls at >= p}, label types left out), with an
    "any category" entry. Left out: types covering every gene. "No" results (`NO_CALL`) are not labels."""
    ids = np.asarray(ids, str); n = len(ids); pos = {g: i for i, g in enumerate(ids)}
    left_out = [t for t in T if len(known[t]) >= n]
    cat = categories_of(T)
    G = GL[(GL.estimated_precision >= p) & GL.label_type.isin(set(significant_types(R)))]
    before, after = {}, {}
    for t in T:
        if t in left_out:
            continue
        no = {i for i, c in T[t]["sets"].items() if set(c) <= PR.NO_CALL}
        b = np.zeros(n, bool); b[list(set(known[t]) - no)] = True
        a = b.copy(); a[[pos[g] for g in G.gene_id[G.label_type == t]]] = True
        for k in (cat[t], "any category"):
            before[k] = before.get(k, np.zeros(n, bool)) | b
            after[k] = after.get(k, np.zeros(n, bool)) | a
    return before, after, left_out


def label_status(T: dict, known: dict, ids, R: pd.DataFrame, GL: pd.DataFrame, p: float = 0.8) -> pd.DataFrame:
    """genes x categories: "known" (a label before), "new" (only a call at >= p) or "none" (`label_masks`)."""
    before, after, _ = label_masks(T, known, ids, R, GL, p)
    return pd.DataFrame({k: np.where(before[k], "known", np.where(after[k], "new", "none")) for k in before},
                        index=pd.Index(np.asarray(ids, str), name="gene_id"))


def coverage(T: dict, known: dict, ids, R: pd.DataFrame, GL: pd.DataFrame, subset=None, p: float = 0.8) -> tuple:
    """(per category + "any category" rows, label types left out). `known` = {type: gene indices with a label};
    `subset` = {name: bool per gene} groups of genes to report besides all genes."""
    n = len(ids)
    before, after, left_out = label_masks(T, known, ids, R, GL, p)
    cat = categories_of(T)
    groups = {"all genes": np.ones(n, bool)} | dict(subset or {})
    rows = []
    for g, m in groups.items():
        for k in before:
            rows.append(dict(genes=g, n_genes=int(m.sum()), category=k, n_before=int((before[k] & m).sum()),
                             n_after=int((after[k] & m).sum()), before_pct=100 * float(before[k][m].mean()),
                             after_pct=100 * float(after[k][m].mean()),
                             types="; ".join(t for t in T if t not in left_out and k in (cat[t], "any category"))))
    return pd.DataFrame(rows), left_out


# --------------------------------------------------------------------------------------------- dark genome
#: ToxoDB product descriptions of a gene nobody has characterised (the "dark" genes of Fig 2B)
DARK_PRODUCTS = ("hypothetical protein", "hypothetical protein, conserved")


def dark_genes(products: dict, ids) -> np.ndarray:
    """True for genes whose ToxoDB product description is exactly one of `DARK_PRODUCTS` (case ignored)."""
    return np.array([str(products.get(g, "")).strip().lower() in DARK_PRODUCTS for g in ids])


def dark_lighting(T: dict, known: dict, ids, R: pd.DataFrame, GL: pd.DataFrame, dark, levels=(0.8, 0.9)) -> tuple:
    """How the dark genes gain labels. Returns (per category, per gene).
    Per category: dark genes with a label before, gaining their first label of the category at >= each level (and
    not at the stricter one: `new_<p>_only`), and still without one. Per gene (dark genes only): status per category
    at the loosest level and the number of categories gained at each level. Same label rules as `label_masks`."""
    ids = np.asarray(ids, str); dark = np.asarray(dark, bool); lv = sorted(levels)
    M = {p: label_masks(T, known, ids, R, GL, p) for p in lv}
    before = M[lv[0]][0]; cats = [k for k in before if k != "any category"]
    rows = []
    for k in cats + ["any category"]:
        b = before[k] & dark
        new = {p: M[p][1][k] & dark & ~b for p in lv}
        row = dict(category=k, n_dark=int(dark.sum()), known_before=int(b.sum()))
        for i, p in enumerate(lv):
            row[f"new_{p:g}"] = int(new[p].sum())
            row[f"new_{p:g}_only"] = int((new[p] & ~new[lv[i + 1]]).sum()) if i + 1 < len(lv) else int(new[p].sum())
        row["none_after"] = int((dark & ~b & ~new[lv[0]]).sum())
        rows.append(row)
    G = pd.DataFrame({k: np.where(before[k], "known", np.where(M[lv[0]][1][k], "new", "none"))[dark] for k in cats},
                     index=pd.Index(ids[dark], name="gene_id"))
    for p in lv:
        G[f"categories_gained_{p:g}"] = sum((M[p][1][k] & ~before[k])[dark].astype(int) for k in cats)
    return pd.DataFrame(rows), G


# --------------------------------------------------------------------------------------------- calibration
def candidates(ts: dict, genes, known: set, open_world: bool) -> np.ndarray:
    """Embedding indices of the genes that could be called new (as in `type_calls`)."""
    if open_world:
        return np.array([ts["rws"][k] for k in np.where(ts["Y"][:, -1])[0] if genes[ts["rws"][k]] not in known], int)
    lab = np.zeros(len(genes), bool); lab[ts["rws"]] = True
    return np.array([k for k in range(len(genes)) if not lab[k] and genes[k] not in known], int)


def nested_calls(ts: dict, chosen: list, seed: int = 0, cand=None, open_world: bool = False, lo: float = 0.7) -> tuple:
    """(held-out, candidates). Held-out: every (held-out gene, class) of one label type with the precision estimated
    WITHOUT its fold and whether the gene carries the class (fold, row, label_class, estimated, correct).
    Candidates (`cand`, embedding indices): the estimate each fold model gives them (fold, gene, label_class,
    estimated >= `lo`); members-only types score a candidate only in the fold that holds it out."""
    Y, rws, names, ctx, fo = ts["Y"], ts["rws"], ts["names"], ts["ctx"], ts["fo"]
    cols = PR.callable_classes(names); out, cnd = [], []
    cand = np.zeros(0, int) if cand is None else np.asarray(cand, int)
    rowpos = {r: k for k, r in enumerate(rws)}
    for f in range(PR.NFOLD):
        tr, te = fo != f, fo == f
        tri = np.where(tr)[0]; inn = family_folds(ctx["fl"][tri], PR.N_INNER, 100 + seed)
        r = ts["choice"][(seed, f)]; name = chosen[f]
        I = np.zeros((len(tri), Y.shape[1]))
        for g in range(PR.N_INNER):
            trg = np.zeros(len(Y), bool); trg[tri[inn != g]] = True
            I[inn == g] = PR.predictor_scores(name, ctx, Y, trg, rws[tri[inn == g]], r)
        S = PR.predictor_scores(name, ctx, Y, tr, rws[te], r)
        cf = cand[[fo[rowpos[c]] == f for c in cand]] if open_world else cand
        Sc = PR.predictor_scores(name, ctx, Y, tr, cf, r) if len(cf) else np.zeros((0, Y.shape[1]))
        for j in cols:
            cal = PR.calibration(I[:, j], Y[tri, j])
            out.append(pd.DataFrame(dict(fold=f, row=np.where(te)[0], label_class=names[j],
                                         estimated=PR.calibrated_precision(S[:, j], *cal), correct=Y[te, j])))
            e = PR.calibrated_precision(Sc[:, j], *cal)
            cnd.append(pd.DataFrame(dict(fold=f, gene=cf[e >= lo], label_class=names[j], estimated=e[e >= lo])))
    return pd.concat(out, ignore_index=True), pd.concat(cnd, ignore_index=True)
# (`calibration_table` uses fixed levels and the band just above each level; `reliability_table` a fine grid.)


_W = {}
#: held-out calls kept by the calibration check (reliability curves start at 0.6)
HELD_OUT_FROM = 0.5
#: reliability curve: grid of demanded confidence, calls needed for a point, and for a fold value
GRID = tuple(np.round(np.arange(0.60, 0.981, 0.01), 2))
MIN_CALLS, MIN_FOLD_CALLS = 10, 5


def reliability_table(N: pd.DataFrame, by: str, grid=GRID, min_calls: int = MIN_CALLS,
                      min_fold_calls: int = MIN_FOLD_CALLS) -> pd.DataFrame:
    """Reliability curve per group: for each demanded confidence x of `grid`, the held-out calls whose estimated
    precision (fitted without their fold, `nested_calls`) is >= x, and the share of them that is right; pooled over
    the 5 folds, plus each fold's value (when it has >= `min_fold_calls` calls) and their range. `supported` is False
    beyond the highest x with >= `min_calls` pooled calls (the curve stops there)."""
    rows = []
    for k, d in N.groupby(by):
        for x in grid:
            c = d[d.estimated >= x - 1e-9]
            f = c.groupby("fold").correct.agg(["mean", "size"])
            fv = f["mean"][f["size"] >= min_fold_calls]
            rows.append({by: k, "confidence": x, "n_calls": len(c), "observed": c.correct.mean() if len(c) else np.nan,
                         "fold_min": fv.min() if len(fv) else np.nan, "fold_max": fv.max() if len(fv) else np.nan,
                         "n_folds": len(fv), **{f"fold_{i}": f["mean"].get(i, np.nan) for i in range(PR.NFOLD)},
                         **{f"n_fold_{i}": int(f["size"].get(i, 0)) for i in range(PR.NFOLD)}})
    R = pd.DataFrame(rows)
    R["supported"] = R.n_calls >= min_calls
    return R


def _calibration_part(t):
    w = _W; tag = PR.part_path(w["part"], t)
    if not os.path.exists(tag):
        d = PR.type_inputs(w, t)
        ts = PR.type_setup(w["T"][t], d["genes"], d["C"], w["fam"], w["seed"], t in PR.OPEN_WORLD, d["P"], d["X"], d["Cv"])
        ow = t in PR.OPEN_WORLD or w["T"][t]["kind"] == "pos"
        N, K = nested_calls(ts, w["chosen"][t], w["seed"], candidates(ts, d["genes"], w["known"][t], ow), ow)
        K["gene_id"] = w["ids"][d["genes"][K.gene.to_numpy(int)]]
        pd.to_pickle((N[N.estimated >= HELD_OUT_FROM].reset_index(drop=True), K.drop(columns="gene")), tag)
        PR.log("calibration", t)
    return tag


def calibration_table(N: pd.DataFrame, by: str, precisions=PR.PRECISIONS) -> pd.DataFrame:
    """Per group, level p and fold: n calls at estimated precision >= p, their observed precision and mean estimate;
    the same for the band p <= estimate < next level (`band_*`)."""
    rows = []; lv = sorted(precisions)
    for (k, f), d in N.groupby([by, "fold"]):
        for i, p in enumerate(lv):
            c = d[d.estimated >= p]; hi = lv[i + 1] if i + 1 < len(lv) else np.inf
            b = c[c.estimated < hi]
            rows.append({by: k, "fold": int(f), "level": p, "n_calls": len(c), "estimated_mean": c.estimated.mean(),
                         "observed": c.correct.mean(), "band_n": len(b), "band_observed": b.correct.mean()})
    return pd.DataFrame(rows)


def calibration_check(w: dict, R: pd.DataFrame, out: str, tag: str, organism: str, workers: int = 1) -> pd.DataFrame:
    """`nested_calls` for every contributing label type (resumable parts); writes <tag>_<org>_calibration.csv (category,
    fold, level) and <tag>_<org>_calibration_types.csv. A fold is the same fold index of each type's own family split."""
    types = significant_types(R)
    part = os.path.join(w["cache"], f"{tag}_calibration_parts"); os.makedirs(part, exist_ok=True)
    U = R.set_index("type").predictor_used
    _W.update(w, part=part, chosen={t: U[t].split("; ") for t in types})
    if workers > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(workers) as pool:
            tags = pool.map(_calibration_part, types, chunksize=1)
    else:
        tags = [_calibration_part(t) for t in types]
    cat = categories_of(types); parts = [pd.read_pickle(f) for f in tags]
    N = pd.concat([p[0].assign(type=t, category=cat[t]) for t, p in zip(types, parts)], ignore_index=True)
    K = pd.concat([p[1].assign(type=t, category=cat[t]) for t, p in zip(types, parts)], ignore_index=True)
    C = calibration_table(N, "category")
    C.to_csv(os.path.join(out, f"{tag}_{organism}_calibration.csv"), index=False)
    calibration_table(N, "type").to_csv(os.path.join(out, f"{tag}_{organism}_calibration_types.csv"), index=False)
    reliability_table(N, "category").to_csv(os.path.join(out, f"{tag}_{organism}_reliability.csv"), index=False)
    reliability_table(N, "type").to_csv(os.path.join(out, f"{tag}_{organism}_reliability_types.csv"), index=False)
    ow = {t: t in PR.OPEN_WORLD or w["T"][t]["kind"] == "pos" for t in types}
    yield_table(K, C, ow).to_csv(os.path.join(out, f"{tag}_{organism}_yield.csv"), index=False)
    return C


def yield_table(K: pd.DataFrame, C: pd.DataFrame, open_world: dict, precisions=PR.PRECISIONS) -> pd.DataFrame:
    """Per category, fold model and level: new genes (union over its types) and the precision the calls at that
    level reach on held-out genes (pooled over folds, from `calibration_table`). Members-only types score each
    candidate once (the fold that holds it out), so they add the same genes to every fold."""
    rows = []
    for c, d in K.groupby("category"):
        once = d[d.type.map(open_world)]
        q = C[C.category == c]
        for p in precisions:
            qq = q[q.level == p]
            obs = (qq.observed * qq.n_calls).sum() / qq.n_calls.sum() if qq.n_calls.sum() else np.nan
            for f in range(PR.NFOLD):
                g = set(d.gene_id[(~d.type.map(open_world)) & (d.fold == f) & (d.estimated >= p)])
                g |= set(once.gene_id[once.estimated >= p])
                rows.append(dict(category=c, level=p, fold=f, new_genes=len(g), observed_precision=obs))
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------------- novelty + examples
def novelty(GL: pd.DataFrame, T: dict, ids, E, p: float = 0.8) -> pd.DataFrame:
    """Calls at estimated precision >= p with the ToxoDB verdict (`annotation_verdict`) and the first wider check
    that already reaches them (`novelty_layer`). `E` = `annotation_evidence.Evidence`."""
    from . import inference_findings as IF
    ids = np.asarray(ids, str); G = GL[GL.estimated_precision >= p]
    bg = [x for x in E.product.values() if isinstance(x, str)]; rows = []
    for (t, c), d in G.groupby(["label_type", "label_class"]):
        kind = KINDS.get(t, t)
        mem = [ids[i] for i, s in T[t]["sets"].items() if c in s]
        mw = IF.specific_words([E.product.get(g) for g in mem], bg) if t in KINDS else ()
        mw = tuple(mw) + ((str(c).lower(),) if t in ("multigene family", "InterPro domain family") else ())
        for g in d.gene_id:
            if t in MEASUREMENT:
                v, src = "not stated by annotations", ""
                layer, why = "measurement", ""
            else:
                v, _, src = E.verdict(kind, c, g, mw)
                layer, why = IF.novelty_layer(v, E.orthology(kind, c, g, member_words=mw),
                                              E.domains_check(kind, c, g, mem, mw), E.database(kind, c, g, mw),
                                              E.literature(kind, c, g, mw))
            rows.append(dict(label_type=t, label_class=c, gene_id=g, verdict=v, verdict_source=src, novelty_layer=layer,
                             layer_reason=why, product=E.product.get(g), gene_name=E.gene_name.get(g)))
    return G.merge(pd.DataFrame(rows), on=["label_type", "label_class", "gene_id"])


#: how a call stands, from `novelty` (worst news first)
NOVELTY_GROUPS = ("contradicts an experimental annotation", "contradicts a predicted annotation",
                  "in ToxoDB, experimental", "in ToxoDB, predicted", "recoverable elsewhere", "stated nowhere",
                  "measured label, not checkable")


def novelty_group(verdict: str, layer: str) -> str:
    return {"likely wrong": NOVELTY_GROUPS[0], "questioned": NOVELTY_GROUPS[1], "validated": NOVELTY_GROUPS[2],
            "supported": NOVELTY_GROUPS[3]}.get(verdict) or (
        NOVELTY_GROUPS[6] if layer == "measurement" else NOVELTY_GROUPS[5] if layer == "not found anywhere"
        else NOVELTY_GROUPS[4])


def novelty_summary(N: pd.DataFrame) -> pd.DataFrame:
    """Per category: number of calls (gene, label) in each of `NOVELTY_GROUPS`."""
    D = N.assign(category=N.label_type.map(categories_of(N.label_type)),
                 group=[novelty_group(v, l) for v, l in zip(N.verdict, N.novelty_layer)])
    return D.groupby(["category", "group"]).size().unstack(fill_value=0).reindex(columns=list(NOVELTY_GROUPS),
                                                                                 fill_value=0).reset_index()


def view_support(ts: dict, name: str, tr, query, j: int, col_view, res=None) -> pd.DataFrame:
    """query genes x views: how much each data type adds to the score of class j. Weighted views: its weighted cluster
    share above the training share of the class. Learners: the drop of the log-odds of the score when the gene loses
    that data type (its columns set to missing, the model refitted once with the blanked copies as unlabelled rows;
    log-odds because a score near 1 barely moves on the probability scale). Cluster / kNN share: none."""
    ctx, Y = ts["ctx"], ts["Y"]; query = np.asarray(query, int)
    j = np.broadcast_to(np.asarray(j, int), query.shape); ii = np.arange(len(query))
    if name == "weighted views":
        prior = Y[tr].mean(0)[j]; fit = PR._fit_views(ctx, Y, tr)
        return pd.DataFrame({v: s[ii, j] - fit[v][2] * prior for v, s in PR.view_shares(ctx, Y, tr, query, fit).items()})
    if name not in ("logistic", "xgboost"):
        return pd.DataFrame(index=range(len(query)))
    views = list(pd.unique(col_view)); n = len(ctx["P"]); m = len(query)
    blocks = [ctx["X"][query]]                                        # pseudo-genes: the query without one view each
    for v in views:
        B = ctx["X"][query].copy(); B[:, col_view == v] = np.nan; blocks.append(B)
    extra = len(blocks) * m
    big = dict(ctx, X=np.vstack([ctx["X"]] + blocks), P=np.zeros((n + extra, 1)),
               y=np.r_[ctx["y"], np.full(extra, None, object)], fam=np.r_[ctx["fam"], np.full(extra, "query", object)])
    s = PR.predictor_scores(name, big, Y, tr, np.arange(n, n + extra), res).reshape(len(blocks), m, -1)[:, ii, j]
    lo = np.log(np.clip(s, 1e-6, 1 - 1e-6) / (1 - np.clip(s, 1e-6, 1 - 1e-6)))
    return pd.DataFrame({v: lo[0] - lo[i + 1] for i, v in enumerate(views)})


def _shuffled(ts: dict, rng) -> dict:
    """The same label type with its labels permuted among the labelled rows (data and folds unchanged)."""
    Y = ts["Y"][rng.permutation(len(ts["Y"]))]
    y = np.full(len(ts["ctx"]["y"]), None, object); y[ts["rws"]] = PR.label_strings(Y, ts["names"])
    return dict(ts, Y=Y, ctx=dict(ts["ctx"], y=y))


def type_drivers(ts: dict, calls: pd.DataFrame, chosen: list, use: str, res, col_view, open_world: bool,
                 perms: int = 20, seed: int = 7) -> tuple:
    """(per-call contributions, null means perms x views) for the calls (embedding gene index `q`, class `j`) of one
    label type. The calls are explained by the model that made them: the predictor chosen most often, trained on all
    labelled genes, or, for members-only types, the fold model that held the gene out. Null: labels permuted among
    the labelled rows, the same model refitted, the same calls explained (mean contribution per data type)."""
    rowpos = {r: k for k, r in enumerate(ts["rws"])}

    def explain(t):
        parts = []
        if open_world:
            fold = np.array([t["fo"][rowpos[q]] for q in calls.q])
            for f in range(PR.NFOLD):
                m = fold == f
                if m.any():
                    parts.append(view_support(t, chosen[f], t["fo"] != f, calls.q[m], calls.j[m], col_view,
                                              t["choice"][(0, f)]).set_index(calls.index[m]))
        else:
            parts.append(view_support(t, use, np.ones(len(t["Y"]), bool), calls.q, calls.j, col_view, res)
                         .set_index(calls.index))
        return pd.concat(parts).reindex(calls.index)
    obs = explain(ts)
    if obs.shape[1] == 0:
        return obs, np.zeros((0, 0))
    rng = np.random.default_rng(seed)
    null = np.array([explain(_shuffled(ts, rng)).reindex(columns=obs.columns).mean().to_numpy() for _ in range(perms)])
    return obs, null


def drivers_table(parts: list, perms: int) -> pd.DataFrame:
    """Per category and data type: mean contribution over the calls of its types (each call once), and the
    shuffled-label test: the category null of permutation k is the call-weighted mean of the types' null k; one-sided
    p from the Gaussian fitted to the null means (with `perms` permutations an empirical p cannot go below
    1 / (perms + 1)); Benjamini-Hochberg across all cells."""
    from .infer_benchmark import bh
    rows = []
    for c in dict.fromkeys(p["category"] for p in parts):
        P = [p for p in parts if p["category"] == c and p["obs"].shape[1]]
        n_all = sum(p["n"] for p in parts if p["category"] == c)
        views = sorted(set().union(*[p["obs"].columns for p in P])) if P else []
        for v in views:
            have = [p for p in P if v in p["obs"].columns]
            n = sum(p["n"] for p in have)
            o = sum(p["obs"][v].sum() for p in have) / n
            nl = sum(p["null"][:, list(p["obs"].columns).index(v)] * p["n"] for p in have) / n
            from scipy.stats import norm
            z = (o - nl.mean()) / max(nl.std(ddof=1), 1e-12)
            rows.append(dict(category=c, view=v, contribution=o, null_mean=nl.mean(), null_sd=nl.std(ddof=1), z=z,
                             p=float(norm.sf(z)), n_calls=n, n_calls_category=n_all, n_perms=perms))
    D = pd.DataFrame(rows)
    if len(D):
        D["q"] = bh(D.p.values); D["significant"] = D.q < 0.05
    return D


def call_drivers(w: dict, R: pd.DataFrame, GL: pd.DataFrame, out: str, tag: str, organism: str, p: float = 0.8,
                 perms: int = 20, workers: int = 1) -> pd.DataFrame:
    """`type_drivers` for every contributing label type (resumable parts) -> <tag>_<org>_drivers.csv (category x
    data type) and <tag>_<org>_drivers_calls.csv (per call). Calls by cluster or kNN share have no per-data-type
    attribution and are counted as such (n_calls < n_calls_category)."""
    types = [t for t in significant_types(R) if ((GL.label_type == t) & (GL.estimated_precision >= p)).any()]
    part = os.path.join(w["cache"], f"{tag}_drivers_parts"); os.makedirs(part, exist_ok=True)
    _W.update(w, part=part, R=R.set_index("type"), GL=GL, p=p, perms=perms)
    if workers > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(workers) as pool:
            tags = pool.map(_drivers_part, types, chunksize=1)
    else:
        tags = [_drivers_part(t) for t in types]
    cat = categories_of(types); parts = []
    for t, f in zip(types, tags):
        obs, null, calls = pd.read_pickle(f)
        parts.append(dict(category=cat[t], type=t, obs=obs.dropna(how="all"), null=null, n=len(calls)))
    D = drivers_table(parts, perms)
    D.to_csv(os.path.join(out, f"{tag}_{organism}_drivers.csv"), index=False)
    pd.concat([pa["obs"].assign(type=pa["type"], category=pa["category"]) for pa in parts if pa["obs"].shape[1]]
              ).to_csv(os.path.join(out, f"{tag}_{organism}_drivers_calls.csv"))
    return D


def _drivers_part(t):
    w = _W; tag = PR.part_path(w["part"], t)
    if os.path.exists(tag):
        return tag
    d = PR.type_inputs(w, t); S = w["R"].loc[t]
    ow = t in PR.OPEN_WORLD or w["T"][t]["kind"] == "pos"
    ts = PR.type_setup(w["T"][t], d["genes"], d["C"], w["fam"], w["seed"], ow, d["P"], d["X"], d["Cv"])
    pos = {g: k for k, g in enumerate(w["ids"][d["genes"]])}
    G = w["GL"][(w["GL"].label_type == t) & (w["GL"].estimated_precision >= w["p"])]
    calls = pd.DataFrame(dict(q=[pos[g] for g in G.gene_id], j=[ts["names"].index(c) for c in G.label_class]),
                         index=pd.Index(G.gene_id.to_numpy() + " | " + G.label_class.astype(str).to_numpy(), name="call"))
    obs, null = type_drivers(ts, calls, S["predictor_used"].split("; "), S["predictor_candidates"], S["resolution"],
                             d["col_view"], ow, w["perms"])
    pd.to_pickle((obs, null, calls), tag)
    PR.log("drivers", t, len(calls))
    return tag


def pick_examples(N: pd.DataFrame, per_category: int = 2) -> pd.DataFrame:
    """Best calls not already stated by the annotation: verdict "new" first by how little reaches them elsewhere
    ("not found anywhere" before the recoverable layers, measurements last), then estimated precision, then score;
    one per label type, `per_category` per category. Fixed rule, no hand picking."""
    from .inference_findings import NOVELTY_LAYERS
    rank = {k: -i for i, k in enumerate(NOVELTY_LAYERS)} | {"measurement": 1}
    D = N[N.verdict.isin(["new", "not stated by annotations"])].copy()
    D["category"] = D.label_type.map(categories_of(D.label_type)); D["_r"] = D.novelty_layer.map(rank)
    D = D.sort_values(["category", "_r", "estimated_precision", "score", "gene_id"], ascending=[True, True, False, False, True])
    D = D.drop_duplicates(["category", "label_type"]).drop_duplicates("gene_id")
    return D.groupby("category", sort=False).head(per_category).drop(columns="_r").reset_index(drop=True)


def examples(w: dict, R: pd.DataFrame, GL: pd.DataFrame, E, p: float = 0.8, per_category: int = 2) -> tuple:
    """(example calls with their strongest data types, every checked call at >= p)."""
    N = novelty(GL[GL.label_type.isin(significant_types(R))], w["T"], w["ids"], E, p)
    X = pick_examples(N, per_category); S = R.set_index("type"); pos = {g: i for i, g in enumerate(w["ids"])}
    rows = []
    for x in X.itertuples():
        t = x.label_type; d = PR.type_inputs(w, t)
        ts = PR.type_setup(w["T"][t], d["genes"], d["C"], w["fam"], w["seed"], t in PR.OPEN_WORLD, d["P"], d["X"], d["Cv"])
        q = int(np.where(d["genes"] == pos[x.gene_id])[0][0]); open_ = bool(S.loc[t, "open_world"])
        if open_:                                                      # scored out of fold
            f = int(ts["fo"][np.where(ts["rws"] == q)[0][0]]); tr = ts["fo"] != f
            name = S.loc[t, "predictor_used"].split("; ")[f]; res = ts["choice"][(w["seed"], f)]
        else:
            tr = np.ones(len(ts["Y"]), bool); name = S.loc[t, "predictor_candidates"]; res = S.loc[t, "resolution"]
        j = ts["names"].index(x.label_class)
        again = float(PR.predictor_scores(name, ts["ctx"], ts["Y"], tr, [q], res)[0, j])
        V = view_support(ts, name, tr, [q], j, d["col_view"], res)
        top = V.iloc[0].sort_values(ascending=False) if V.shape[1] else pd.Series(dtype=float)
        top = top[top > 0]
        rows.append(dict(predictor=name, score_again=again, top_views=" ".join(top.index[:2]),
                         view_support=" ".join(f"{v}:{s:.3f}" for v, s in top.items())))
    return pd.concat([X, pd.DataFrame(rows)], axis=1), N


# --------------------------------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m parascape.call_checks", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["coverage", "map", "dark", "calibration", "novelty", "drivers", "examples"])
    ap.add_argument("--inputs", required=True); ap.add_argument("--labels", required=True)
    ap.add_argument("--gene-graph", default=None); ap.add_argument("--out", required=True)
    ap.add_argument("--organism", default="tg"); ap.add_argument("--tag", default="calls")
    ap.add_argument("--removal", default=PR.SOURCE_REMOVAL); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--families", default=None, help="gene_id, family table for the CV folds")
    ap.add_argument("--level", type=float, default=0.8)
    ap.add_argument("--perms", type=int, default=20)
    a = ap.parse_args(argv)
    R, GL = load_calls(a.out, a.tag, a.organism)
    w = PR.calls_context(a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.removal, families=a.families)
    base = os.path.join(a.out, f"{a.tag}_{a.organism}_")
    if a.cmd == "calibration":
        calibration_check(w, R, a.out, a.tag, a.organism, a.workers)
        return 0
    if a.cmd == "map":
        label_status(w["T"], w["known"], w["ids"], R, GL, a.level).to_csv(base + "label_status.csv")
        return 0
    if a.cmd == "drivers":
        call_drivers(w, R, GL, a.out, a.tag, a.organism, a.level, a.perms, a.workers)
        return 0
    from .annotation_evidence import Evidence
    if a.organism != "tg":
        raise SystemExit("coverage of hypothetical proteins and novelty read the ToxoDB export: T. gondii only")
    E = Evidence()
    if a.cmd == "dark":
        C, G = dark_lighting(w["T"], w["known"], w["ids"], R, GL, dark_genes(E.product, w["ids"]))
        C.to_csv(base + "dark.csv", index=False); G.to_csv(base + "dark_genes.csv")
        return 0
    if a.cmd == "coverage":
        hyp = np.array(["hypothetical protein" in str(E.product.get(g)).lower() for g in w["ids"]])
        C, left = coverage(w["T"], w["known"], w["ids"], R, GL, {"hypothetical proteins": hyp}, a.level)
        C.assign(left_out="; ".join(left)).to_csv(base + "coverage.csv", index=False)
    elif a.cmd == "novelty":
        N = novelty(GL[GL.label_type.isin(significant_types(R))], w["T"], w["ids"], E, a.level)
        N.to_csv(base + "novelty.csv", index=False)
        novelty_summary(N).to_csv(base + "novelty_summary.csv", index=False)
    else:
        X, N = examples(w, R, GL, E, a.level)
        X.to_csv(base + "examples.csv", index=False); N.to_csv(base + "novelty.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
