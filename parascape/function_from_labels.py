"""What a gene does, inferred from which of its labels meet (item 137, Einar 2026-12-13).

A single label rarely says what a protein is for. "In the Golgi" is true of two hundred proteins; "has a major
facilitator domain" of fifty; but a gene that is newly called to the Golgi AND carries a transporter domain AND
has a physical partner in a known complex is making a much narrower claim than any of the three alone. This
module learns which COMBINATIONS of labels predict a functional statement, on the genes whose function is
already known, and then reads those combinations off the genes whose function is not.

**The labels of a gene** are its known labels (`data/label_types/<space>_label_types.parquet`, the catalogue
behind Fig 1) plus the new calls of `parascape.predictiveness` at the figure's precision floor, each kept as a
binary indicator `type=value`. Pairs of indicators are features in their own right, so a combination can be
learnt, and the model is a sparse (L1) logistic regression over indicators and their pairs, which means every
prediction can name the handful of labels that produced it.

**The functional statements** are the things one would want to say about a protein and which are held outside
the label catalogue: KEGG pathway membership, an orthology-copied complex, the enzyme class of its EC number,
and the secreted-effector class of its product.

**Circularity** is handled as everywhere else in ParaScape (`data/label_types/source_removal.tsv`):

* a label of the same type as the target is never a feature;
* a label whose source views produced the target is never a feature;
* two labels that come from the same views are one piece of evidence, so they are never paired into a
  combination, and `pathway_gaps.label_intersection` counts them once.

**Calibration** is 5-fold cross-validation grouped by OrthoMCL family; the reported confidence of a hypothesis
is the held-out precision of predictions at or above its score, taken as the minimum over stricter thresholds so
it cannot flatter itself. Shuffled targets are the significance test only, Benjamini-Hochberg over the
statements.

CLI: ``parascape-function-from-labels --out DIR --calls FILE [--space tg] [--min-precision 0.8]``.
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd

from .infer_benchmark import release_dir
from .pathway_gaps import MIN_PRECISION, removed_views

LABEL_TYPES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "label_types")
KEGG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "interaction_labels",
                    "kegg_pathway_label.tsv")
#: a statement is only learnable with this many genes carrying it
MIN_TARGET = 15
#: an indicator is only a feature if this many genes carry it
MIN_FEATURE = 15
#: a pair of indicators is only a feature if this many genes carry both
MIN_PAIR = 8
#: how many shuffles of the target the significance test uses
N_SHUFFLE = 10
#: how many single indicators are offered for pairing (the most frequent ones)
TOP_FOR_PAIRS = 50
#: which label type each kind of statement would be circular with
TARGET_SOURCE_TYPE = {"pathway": "pathway", "complex": "physical partner", "enzyme class": "EC number",
                      "effector class": "host-facing"}
#: the one fast experiment per kind of statement
LAB_TESTS = {
    "pathway": "conditional knockdown and rescue with the pathway's product or its downstream metabolite",
    "complex": "endogenous tag and immunoprecipitation-mass spectrometry against the named partners",
    "enzyme class": "recombinant protein and an in vitro assay for that reaction class",
    "effector class": "endogenous HA tag for secretion past the parasite, then knockout and an HFF growth assay",
}


# ------------------------------------------------------------------------------------------- the labels
def known_labels(space: str = "tg") -> pd.DataFrame:
    """The label catalogue as (gene_id, type, value) -- the labels a gene already had."""
    d = pd.read_parquet(os.path.join(LABEL_TYPES, f"{space}_label_types.parquet"),
                        columns=["gene_id", "type", "value"])
    d = d[~d["value"].astype(str).str.lower().isin(("no", "nan", "none", "unknown", "unassigned", ""))]
    return d.assign(gene_id=d["gene_id"].astype(str))


def new_labels(calls: pd.DataFrame, min_precision: float = MIN_PRECISION) -> pd.DataFrame:
    """The new calls as (gene_id, type, value), at the figure's precision floor."""
    c = calls[calls["min_precision_passed"].astype(float) >= min_precision]
    return pd.DataFrame(dict(gene_id=c["gene_id"].astype(str), type=c["label_type"].astype(str),
                             value=c["label_class"].astype(str)))


def indicator_matrix(labels: pd.DataFrame, genes) -> tuple:
    """(genes x indicators bool array, indicator names, the label type of each indicator)."""
    genes = pd.Index(pd.Series(genes).astype(str))
    labels = labels[labels["gene_id"].isin(set(genes))]
    name = labels["type"].astype(str) + "=" + labels["value"].astype(str)
    counts = name.value_counts()
    keep = set(counts.index[counts >= MIN_FEATURE])
    labels = labels.assign(name=name)[name.isin(keep)]
    cols = sorted(keep)
    ix = {c: i for i, c in enumerate(cols)}
    gi = {g: i for i, g in enumerate(genes)}
    X = np.zeros((len(genes), len(cols)), bool)
    for g, n in zip(labels["gene_id"], labels["name"]):
        X[gi[g], ix[n]] = True
    return X, cols, [c.split("=", 1)[0] for c in cols]


# ------------------------------------------------------------------------------------------- the targets
def targets(space: str = "tg", release: str | None = None) -> pd.DataFrame:
    """The functional statements to learn, as (gene_id, kind, statement)."""
    rel = release or release_dir()
    N = pd.read_parquet(os.path.join(rel, "nodes.parquet"), columns=["gene_id", "product", "ec_number"])
    N["gene_id"] = N["gene_id"].astype(str)
    out = []
    if os.path.exists(KEGG):
        k = pd.read_csv(KEGG, sep="\t")
        out.append(pd.DataFrame(dict(gene_id=k["gene_id"].astype(str), kind="pathway",
                                     statement=k["label"].astype(str))))
    il = os.path.join(rel, "interaction_labels", "interaction_labels.parquet")
    if os.path.exists(il):
        c = pd.read_parquet(il).reset_index()
        col = next((x for x in c.columns if "CORUM" in x), None)
        if col:
            v = c[["gene_id", col]].dropna()
            out.append(pd.DataFrame(dict(gene_id=v["gene_id"].astype(str), kind="complex",
                                         statement=v[col].astype(str))))
    ec = N["ec_number"].astype(str).str.extract(r"(\d+\.\d+)")[0]
    v = N.loc[ec.notna(), "gene_id"]
    out.append(pd.DataFrame(dict(gene_id=v, kind="enzyme class", statement="EC " + ec[ec.notna()])))
    fam = N["product"].astype(str).str.extract(r"\b(GRA|ROP|RON|MIC)\s?\d+")[0]
    v = N.loc[fam.notna(), "gene_id"]
    out.append(pd.DataFrame(dict(gene_id=v, kind="effector class", statement=fam[fam.notna()] + " protein")))
    T = pd.concat(out, ignore_index=True).drop_duplicates()
    n = T.groupby(["kind", "statement"])["gene_id"].transform("size")
    return T[n >= MIN_TARGET].reset_index(drop=True)


# ------------------------------------------------------------------------------------------- the features
def allowed_features(cols, types, kind: str, removal=None) -> np.ndarray:
    """Which indicators a statement of this kind may use (see the module doc on circularity)."""
    removal = removed_views() if removal is None else removal
    forbidden_type = TARGET_SOURCE_TYPE.get(kind, "")
    target_views = removal.get(forbidden_type, set())
    ok = []
    for t in types:
        views = removal.get(t, set())
        ok.append(t != forbidden_type and not (views and target_views and views & target_views))
    return np.array(ok, bool)


def pair_features(X: np.ndarray, cols, types, use: np.ndarray, removal=None) -> tuple:
    """(the pair columns, their names) -- combinations of two indicators that are not the same evidence."""
    removal = removed_views() if removal is None else removal
    idx = np.where(use)[0]
    order = idx[np.argsort(-X[:, idx].sum(axis=0))][:TOP_FOR_PAIRS]
    P, names = [], []
    for a in range(len(order)):
        for b in range(a + 1, len(order)):
            i, j = order[a], order[b]
            va, vb = removal.get(types[i], set()), removal.get(types[j], set())
            if va and vb and (va & vb):
                continue                      # the same measurements twice, not a combination
            v = X[:, i] & X[:, j]
            if v.sum() >= MIN_PAIR:
                P.append(v)
                names.append(cols[i] + " + " + cols[j])
    return (np.array(P).T if P else np.zeros((X.shape[0], 0), bool)), names


# ------------------------------------------------------------------------------------------- the model
def _folds(genes, families, k: int = 5, seed: int = 0) -> np.ndarray:
    fam = np.array([families.get(str(g), "self:" + str(g)) for g in genes])
    uniq = pd.unique(fam)
    rng = np.random.default_rng(seed)
    assign = {u: i % k for i, u in enumerate(rng.permutation(uniq))}
    return np.array([assign[f] for f in fam])


def _fit_predict(X, y, fold, C: float = 0.3) -> np.ndarray:
    """Held-out scores of an L1 logistic regression, one fold at a time."""
    from sklearn.linear_model import LogisticRegression
    s = np.zeros(len(y))
    for f in np.unique(fold):
        tr, te = fold != f, fold == f
        if y[tr].sum() < 3 or (~y[tr]).sum() < 3:
            continue
        m = LogisticRegression(l1_ratio=1.0, C=C, solver="liblinear", max_iter=300, tol=1e-3)
        m.fit(X[tr], y[tr])
        s[te] = m.predict_proba(X[te])[:, 1]
    return s


def calibrate(score: np.ndarray, y: np.ndarray, levels=(0.95, 0.9, 0.85, 0.8, 0.75, 0.7), min_n: int = 10):
    """{level: the score at which held-out precision reaches it}, conservative over stricter levels."""
    o = np.argsort(-score)
    hit = np.cumsum(y[o]) / np.arange(1, len(y) + 1)
    out, best = {}, 1.0
    for lv in levels:
        ok = np.where((hit >= lv) & (np.arange(1, len(y) + 1) >= min_n))[0]
        thr = float(score[o][ok.max()]) if len(ok) else np.nan
        best = min(best, lv)
        out[lv] = thr
    return out


def learn(X, cols, y: np.ndarray, fold: np.ndarray, n_shuffle: int = N_SHUFFLE, seed: int = 0) -> dict:
    """Held-out scores for one statement, its calibration, the weights, and the shuffled-target p value."""
    s = _fit_predict(X, y, fold)
    ap = float(np.mean(s[y])) - float(np.mean(s[~y])) if y.any() and (~y).any() else np.nan
    rng = np.random.default_rng(seed)
    null = []
    for _ in range(n_shuffle):
        yy = rng.permutation(y)
        ss = _fit_predict(X, yy, fold)
        null.append(float(np.mean(ss[yy])) - float(np.mean(ss[~yy])))
    p = (np.sum(np.array(null) >= ap) + 1) / (n_shuffle + 1)
    from sklearn.linear_model import LogisticRegression
    m = LogisticRegression(l1_ratio=1.0, C=0.3, solver="liblinear", max_iter=300, tol=1e-3).fit(X, y)
    w = m.coef_[0]
    return dict(score=s, separation=ap, p=float(p), weights=w,
                calibration=calibrate(s, y), top=[cols[i] for i in np.argsort(-w)[:8] if w[i] > 0])


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    from .pathway_gaps import benjamini_hochberg as bh
    return bh(p)


# ------------------------------------------------------------------------------------------- the run
def run(calls: pd.DataFrame, space: str = "tg", release: str | None = None, min_precision=MIN_PRECISION,
        n_shuffle: int = N_SHUFFLE, seed: int = 0) -> tuple:
    """(one row per statement, one row per gene and hypothesis)."""
    rel = release or release_dir()
    N = pd.read_parquet(os.path.join(rel, "nodes.parquet"), columns=["gene_id", "orthogroup", "product"])
    N["gene_id"] = N["gene_id"].astype(str)
    genes = N["gene_id"].to_numpy()
    families = dict(zip(N["gene_id"], N["orthogroup"].astype(str)))
    product = dict(zip(N["gene_id"], N["product"].astype(str)))
    labels = pd.concat([known_labels(space), new_labels(calls, min_precision)], ignore_index=True)
    is_new = np.r_[np.zeros(len(known_labels(space)), bool), np.ones(len(new_labels(calls, min_precision)), bool)]
    labels = labels.assign(is_new=is_new)
    X, cols, types = indicator_matrix(labels, genes)
    newset = {f"{t}={v}" for t, v in zip(labels.loc[labels.is_new, "type"], labels.loc[labels.is_new, "value"])}
    removal = removed_views()
    T = targets(space, rel)
    fold = _folds(genes, families, seed=seed)
    gi = {g: i for i, g in enumerate(genes)}
    rows, hyp = [], []
    import time
    t0 = time.time()
    for (kind, stmt), d in T.groupby(["kind", "statement"]):
        y = np.zeros(len(genes), bool)
        for g in d["gene_id"]:
            if g in gi:
                y[gi[g]] = True
        if y.sum() < MIN_TARGET:
            continue
        use = allowed_features(cols, types, kind, removal)
        Xp, pnames = pair_features(X, cols, types, use, removal)
        from scipy import sparse
        XX = sparse.csr_matrix(np.hstack([X[:, use], Xp]).astype(np.float64))
        names = [c for c, u in zip(cols, use) if u] + pnames
        r = learn(XX, names, y, fold, n_shuffle=n_shuffle, seed=seed)
        rows.append(dict(kind=kind, statement=stmt, n_genes=int(y.sum()), n_features=XX.shape[1],
                         separation=r["separation"], p=r["p"],
                         threshold=r["calibration"].get(0.8),
                         labels=" ; ".join(r["top"][:5]) if r["top"] else ""))
        print(f"  {kind} / {stmt}: {int(y.sum())} genes, {XX.shape[1]} features, "
              f"separation {r['separation']:.3f}, p {r['p']:.3f} ({time.time() - t0:.0f} s)", flush=True)
        thr = r["calibration"].get(0.8)
        if thr == thr:
            W = r["weights"]
            for i in np.where((r["score"] >= thr) & ~y)[0]:
                active = [names[j] for j in XX[i].indices if W[j] > 0]
                hyp.append(dict(gene_id=genes[i], product=product.get(genes[i], ""), kind=kind,
                                statement=stmt, score=float(r["score"][i]), confidence=0.8,
                                n_new_labels=sum(1 for a in active for part in a.split(" + ")
                                                 if part in newset),
                                labels=" ; ".join(active[:6]), lab_test=LAB_TESTS.get(kind, "")))
    S = pd.DataFrame(rows)
    if not S.empty:
        S["q"] = benjamini_hochberg(S["p"].to_numpy(float))
    H = pd.DataFrame(hyp)
    if not H.empty:
        H = H.sort_values(["n_new_labels", "score"], ascending=False).reset_index(drop=True)
    return S, H


def write_tables(outdir: str, calls_path: str, space: str = "tg", release: str | None = None,
                 min_precision: float = MIN_PRECISION, n_shuffle: int = N_SHUFFLE):
    os.makedirs(outdir, exist_ok=True)
    S, H = run(pd.read_csv(calls_path), space, release, min_precision, n_shuffle)
    S.to_csv(os.path.join(outdir, f"function_statements_{space}.csv"), index=False)
    H.to_csv(os.path.join(outdir, f"function_hypotheses_{space}.csv"), index=False)
    return S, H


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--space", default="tg")
    ap.add_argument("--release")
    ap.add_argument("--min-precision", type=float, default=MIN_PRECISION)
    ap.add_argument("--shuffles", type=int, default=N_SHUFFLE)
    a = ap.parse_args(argv)
    S, H = write_tables(a.out, a.calls, a.space, a.release, a.min_precision, a.shuffles)
    sig = S[S["q"] < 0.05] if not S.empty else S
    print(f"statements {len(S)} ({len(sig)} at q < 0.05), hypotheses at >= 0.8: {len(H)} on "
          f"{H.gene_id.nunique() if len(H) else 0} genes")


if __name__ == "__main__":
    main()
