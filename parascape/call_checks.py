"""Checks of the new calls of `predictiveness.calls` (paper Fig 2B; item 137, Einar 2026-12-12).

* **Coverage** (`coverage`): share of genes with a label per category before and after the calls. Label types that
  cover every gene are left out (with them "before" is 100 %), and so are "no" results (`NO_CALL`: not responsive,
  no stage bias ...), which are never called either. The same for the genes whose product is "hypothetical protein".
* **Calibration** (`calibration_check`): is a call made at estimated precision >= p right that often? Fully nested:
  for each outer fold the predictor, its scores AND the score -> precision curve come from the training genes only
  (curve from inner family folds); the held-out fold is then called with that curve and compared with its labels.
  `calls` itself fits one curve on the pooled held-out scores, so its own per-fold precisions are not independent.
* **Novelty** (`novelty`): each call against the ToxoDB product, name, GO, EC and user comments of the gene
  (`annotation_evidence`, `inference_findings.annotation_verdict`), then orthologues, domains, databases, papers.
* **Examples** (`examples`): the best calls the annotation does not already state, with the data types behind them
  (`view_support`).

CLI: ``python -m parascape.call_checks coverage|calibration|examples --inputs ... --labels ... --out ... --tag ...``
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
def coverage(T: dict, known: dict, ids, R: pd.DataFrame, GL: pd.DataFrame, subset=None, p: float = 0.8) -> tuple:
    """(per category + "any category" rows, label types left out). `known` = {type: gene indices with a label};
    `subset` = {name: bool per gene} groups of genes to report besides all genes."""
    ids = np.asarray(ids, str); n = len(ids); pos = {g: i for i, g in enumerate(ids)}
    left_out = [t for t in T if len(known[t]) >= n]
    cat = categories_of(T)
    sig = set(significant_types(R))
    groups = {"all genes": np.ones(n, bool)} | dict(subset or {})
    G = GL[(GL.estimated_precision >= p) & GL.label_type.isin(sig)]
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
    rows = []
    for g, m in groups.items():
        for k in before:
            rows.append(dict(genes=g, n_genes=int(m.sum()), category=k, n_before=int((before[k] & m).sum()),
                             n_after=int((after[k] & m).sum()), before_pct=100 * float(before[k][m].mean()),
                             after_pct=100 * float(after[k][m].mean()),
                             types="; ".join(t for t in T if t not in left_out and k in (cat[t], "any category"))))
    return pd.DataFrame(rows), left_out


# --------------------------------------------------------------------------------------------- calibration
def nested_calls(ts: dict, chosen: list, seed: int = 0) -> pd.DataFrame:
    """Every (held-out gene, class) of one label type with the precision estimated WITHOUT its fold, and whether the
    gene carries the class. Columns: fold, row, label_class, estimated, correct."""
    Y, rws, names, ctx, fo = ts["Y"], ts["rws"], ts["names"], ts["ctx"], ts["fo"]
    cols = PR.callable_classes(names); out = []
    for f in range(PR.NFOLD):
        tr, te = fo != f, fo == f
        tri = np.where(tr)[0]; inn = family_folds(ctx["fl"][tri], PR.N_INNER, 100 + seed)
        r = ts["choice"][(seed, f)]; name = chosen[f]
        I = np.zeros((len(tri), Y.shape[1]))
        for g in range(PR.N_INNER):
            trg = np.zeros(len(Y), bool); trg[tri[inn != g]] = True
            I[inn == g] = PR.predictor_scores(name, ctx, Y, trg, rws[tri[inn == g]], r)
        S = PR.predictor_scores(name, ctx, Y, tr, rws[te], r)
        for j in cols:
            est = PR.calibrated_precision(S[:, j], *PR.calibration(I[:, j], Y[tri, j]))
            out.append(pd.DataFrame(dict(fold=f, row=np.where(te)[0], label_class=names[j], estimated=est,
                                         correct=Y[te, j])))
    return pd.concat(out, ignore_index=True)


_W = {}


def _calibration_part(t):
    w = _W; tag = PR.part_path(w["part"], t)
    if not os.path.exists(tag):
        d = PR.type_inputs(w, t)
        ts = PR.type_setup(w["T"][t], d["genes"], d["C"], w["fam"], w["seed"], t in PR.OPEN_WORLD, d["P"], d["X"], d["Cv"])
        N = nested_calls(ts, w["chosen"][t], w["seed"])
        pd.to_pickle(N[N.estimated >= min(PR.PRECISIONS)].reset_index(drop=True), tag)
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
    cat = categories_of(types)
    N = pd.concat([pd.read_pickle(f).assign(type=t, category=cat[t]) for t, f in zip(types, tags)], ignore_index=True)
    C = calibration_table(N, "category")
    C.to_csv(os.path.join(out, f"{tag}_{organism}_calibration.csv"), index=False)
    calibration_table(N, "type").to_csv(os.path.join(out, f"{tag}_{organism}_calibration_types.csv"), index=False)
    return C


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


def view_support(ts: dict, name: str, tr, query, j: int, col_view, res=None) -> pd.DataFrame:
    """query genes x views: how much each data type adds to the score of class j. Weighted views: its weighted cluster
    share above the training share of the class. Learners: the drop of the log-odds of the score when the gene loses
    that data type (its columns set to missing, the model refitted once with the blanked copies as unlabelled rows;
    log-odds because a score near 1 barely moves on the probability scale). Cluster / kNN share: none."""
    ctx, Y = ts["ctx"], ts["Y"]; query = np.asarray(query, int)
    if name == "weighted views":
        prior = Y[tr][:, j].mean(); fit = PR._fit_views(ctx, Y, tr)
        return pd.DataFrame({v: s[:, j] - fit[v][2] * prior for v, s in PR.view_shares(ctx, Y, tr, query, fit).items()})
    if name not in ("logistic", "xgboost"):
        return pd.DataFrame(index=range(len(query)))
    views = list(pd.unique(col_view)); n = len(ctx["P"]); m = len(query)
    blocks = [ctx["X"][query]]                                        # pseudo-genes: the query without one view each
    for v in views:
        B = ctx["X"][query].copy(); B[:, col_view == v] = np.nan; blocks.append(B)
    extra = len(blocks) * m
    big = dict(ctx, X=np.vstack([ctx["X"]] + blocks), P=np.zeros((n + extra, 1)),
               y=np.r_[ctx["y"], np.full(extra, None, object)], fam=np.r_[ctx["fam"], np.full(extra, "query", object)])
    s = PR.predictor_scores(name, big, Y, tr, np.arange(n, n + extra), res)[:, j].reshape(len(blocks), m)
    lo = np.log(np.clip(s, 1e-6, 1 - 1e-6) / (1 - np.clip(s, 1e-6, 1 - 1e-6)))
    return pd.DataFrame({v: lo[0] - lo[i + 1] for i, v in enumerate(views)})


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
    ap.add_argument("cmd", choices=["coverage", "calibration", "examples"])
    ap.add_argument("--inputs", required=True); ap.add_argument("--labels", required=True)
    ap.add_argument("--gene-graph", default=None); ap.add_argument("--out", required=True)
    ap.add_argument("--organism", default="tg"); ap.add_argument("--tag", default="calls")
    ap.add_argument("--removal", default=PR.SOURCE_REMOVAL); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--families", default=None, help="gene_id, family table for the CV folds")
    ap.add_argument("--level", type=float, default=0.8)
    a = ap.parse_args(argv)
    R, GL = load_calls(a.out, a.tag, a.organism)
    w = PR.calls_context(a.inputs, a.labels, a.gene_graph, a.out, a.organism, a.removal, families=a.families)
    base = os.path.join(a.out, f"{a.tag}_{a.organism}_")
    if a.cmd == "calibration":
        calibration_check(w, R, a.out, a.tag, a.organism, a.workers)
        return 0
    from .annotation_evidence import Evidence
    if a.organism != "tg":
        raise SystemExit("coverage of hypothetical proteins and novelty read the ToxoDB export: T. gondii only")
    E = Evidence()
    if a.cmd == "coverage":
        hyp = np.array(["hypothetical protein" in str(E.product.get(g)).lower() for g in w["ids"]])
        C, left = coverage(w["T"], w["known"], w["ids"], R, GL, {"hypothetical proteins": hyp}, a.level)
        C.assign(left_out="; ".join(left)).to_csv(base + "coverage.csv", index=False)
    else:
        X, N = examples(w, R, GL, E, a.level)
        X.to_csv(base + "examples.csv", index=False); N.to_csv(base + "novelty.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
