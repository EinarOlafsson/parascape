"""E21 of the Infer benchmark: a larger dated forward test, with every feature dated.

Einar 2026-12-01 ("larger dated test set"). E19/E20 had about 48 genes per forward window. E21 builds
a forward test from every dated claim of the literature corpus and removes, per window, every feature
published at or after the window start.

Claims. Affinage literature findings (data 0.0.15.0, `literature_affinage/literature_findings.parquet`;
every finding has a PMID and a publication year and is mapped to a gene). `claims.parquet` and
`claim_recipes.parquet` are ParaScape's own model outputs (no PMID, no year) and are NOT used.
Classes:
  localisation   finding kind "localisation", single compartment, mapped onto 9 coarse classes
                 (`e20_coarse_forward.COARSE`, stated in results.json); a gene's label is the
                 compartment of its first-dated finding (ties: the most frequent that year);
  host-facing    finding kind "host_facing" (positive) against genes with findings but none
                 host-facing (negative);
  required       finding kind "phenotype", read by fixed phrases (`REQUIRED`, `DISPENSABLE`, stated in
                 results.json): "required" if a phenotype finding reports a defect, "dispensable" if
                 its findings report none; findings matching neither are left out.
  Activity and complex findings are free text without a class vocabulary (complex membership is a
  pair question, E16), so they are not classes here.

Windows Y in 2018, 2020, 2022, 2024. Per class: training labels come only from findings dated < Y,
on genes with such a finding; test genes are those whose FIRST finding of that class is dated >= Y
(host-facing / required negatives: first finding of any kind >= Y); a gene with any earlier finding of
the class is never a test gene.

Features per window: the E18 information (curated cluster_all strategy) minus every table column whose
dataset was published in year >= Y (dataset PMID -> PubMed year), minus every RNA-seq study first
public >= Y (ENA first_public of the study; condition columns "study|condition"); sequence-computed
views (ESM, secondary structure, 3Di, sequence / structure_computed / conservation / domain columns)
are kept, being computed from the genome; a column whose dataset has no PMID and is not
genome-computed is dropped in every window. lit_* / claim / label columns are never features. The
removed columns and studies are listed per window (`removed.json`).

Arms per class and window: stack_all (E18), gbm, knn_int, ortho (orthology-copied annotations),
esm_1nn. Held-out families: the same class built from ALL findings, trained on development families
and tested on the untouched 20 % (E7 split), full features. Calibration: isotonic on training
out-of-fold predictions (E20: c+a not uniformly better). Scored: precision at 10/25/50 % coverage
(binary: of the number of test positives, ranked by score) and at calibrated confidence >= 0.8
(observed precision, coverage), 95 % bootstrap CIs (2000).

    python scripts/infer_bench/e21_dated_forward.py --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import re
import sys
import time
import urllib.request

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import e18_label_transfer as E18  # noqa: E402
from e20_coarse_forward import COARSE  # noqa: E402

WINDOWS = (2018, 2020, 2022, 2024)
METHODS = ("stack_all", "gbm", "knn_int", "ortho", "esm_1nn")
GENOME_VIEWS = {"sequence", "structure_computed", "conservation", "domain"}
DESIGN = f"{E18.REL}/rnaseq/sample_design.tsv"
REQUIRED = (r"\brequired\b|\bessential\b|\bnecessary\b|defect|impair|reduc|abolish|block|lethal|attenuat|"
            r"fail|lose|loss of (growth|replication|invasion|virulence|motility|egress)|decreas|unable|arrest|"
            r"not viable|cannot")
DISPENSABLE = (r"not (required|essential|necessary|needed)|dispensable|no (detectable |significant |obvious |"
               r"apparent |measurable )?(effect|defect|phenotype|change|difference)|did not (affect|alter|change)|"
               r"does not (affect|alter|change)|without (affecting|any)|unaffected|normal(ly)? (growth|replicat)")
COVS = (0.10, 0.25, 0.50)
BOOT = 2000


# ============================================================================================ dates
def _get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "parascape-benchmark"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode()


def pubmed_years(pmids, cache):
    have = json.load(open(cache)) if os.path.exists(cache) else {}
    todo = sorted({str(p) for p in pmids if p and str(p) not in have})
    for i in range(0, len(todo), 150):
        js = json.loads(_get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json"
                             f"&tool=parascape-benchmark&id={','.join(todo[i:i + 150])}"))
        for p in todo[i:i + 150]:
            d = js.get("result", {}).get(p, {})
            m = re.match(r"(\d{4})", d.get("pubdate", "") or d.get("epubdate", ""))
            have[p] = int(m.group(1)) if m else None
        time.sleep(0.5)
    json.dump(have, open(cache, "w"))
    return have


def ena_years(accessions, cache):
    have = json.load(open(cache)) if os.path.exists(cache) else {}
    todo = sorted({a for a in accessions if a and a not in have})
    for i in range(0, len(todo), 40):
        q = " OR ".join(f"study_accession={a}" for a in todo[i:i + 40])
        url = ("https://www.ebi.ac.uk/ena/portal/api/search?result=study&fields=study_accession,first_public"
               "&format=tsv&query=" + urllib.request.quote(q))
        for line in _get(url).splitlines()[1:]:
            acc, fp = (line.split("\t") + [""])[:2]
            have[acc] = int(fp[:4]) if fp[:4].isdigit() else None
        for a in todo[i:i + 40]:
            have.setdefault(a, None)
        time.sleep(0.5)
    json.dump(have, open(cache, "w"))
    return have


# ============================================================================================ features
def build(out, log):
    """Columns with their year, RNA columns with their study year, and the E18 inputs (pickled)."""
    import cluster_fig_v2 as CF
    import e0_harness as H
    import e7_inference as E7
    from parascape import datasets as DS
    ctx = CF.Ctx(log)
    CA = ctx.CA
    table_views = CA.feature_views(ctx.nodes, ctx.drop, min_cover=ctx.cfg["min_cover"])
    w = CA.default_weights(list(table_views) + list(ctx.extra) + list(ctx.ev))
    w.update({k: float(v) for k, v in ctx.weights().items() if k in w})
    used = {v: c for v, c in table_views.items() if w.get(v, 0) > 0}
    col_pmid = {}
    for cols in used.values():
        for c in cols:
            try:
                d = DS.provenance(c)
                col_pmid[c] = str(d.pmid) if d is not None and d.pmid else None
            except Exception:
                col_pmid[c] = None
    years = pubmed_years([p for p in col_pmid.values() if p], os.path.join(out, "pubmed_years.json"))
    col_year = {c: (years.get(p) if p else None) for c, p in col_pmid.items()}
    design = pd.read_csv(DESIGN, sep="\t", usecols=["study", "study_accession"]).drop_duplicates("study")
    acc = dict(zip(design["study"].astype(str), design["study_accession"].astype(str)))
    ena = ena_years(list(acc.values()), os.path.join(out, "ena_years.json"))
    key = {"rna_centred": "b", "rna_contrasts": "c"}
    rna = {}
    for v in ctx.ev:
        frame, scale = ctx.reps[key[v]]
        studies = [c.split("|")[0] for c in frame.columns]
        miss = sorted({s for s in studies if s not in acc})
        if miss:
            raise SystemExit(f"RNA columns whose study is not in the design: {miss[:5]}")
        rna[v] = {"frame": frame.reindex(pd.Index(ctx.ids)).to_numpy(np.float32),
                  "scale": None if scale is None else np.asarray(scale, float),
                  "study": studies, "year": [ena.get(acc[s]) for s in studies]}
    fam = H.families(ctx.nodes13)
    _n, _v, _e, L = H.load()
    import e1_information as E1
    L.update(E1.added_labels(_n))
    ortho = {n: np.asarray(L[n][0], object) for n in E18.ORTHO_LABELS if n in L}
    D = {"ids": ctx.ids, "fam": fam, "fin": E7.final_split(fam), "used": used, "col_year": col_year,
         "col_pmid": col_pmid, "extra": {v: ctx.extra[v] for v in ctx.extra if w.get(v, 0) > 0},
         "rna": rna, "weights": w, "nodes": ctx.nodes[[c for cc in used.values() for c in cc]].copy(),
         "ortho": ortho}
    pickle.dump(D, open(os.path.join(out, "inputs.pkl"), "wb"), protocol=4)
    log(f"inputs: {sum(len(c) for c in used.values())} table columns, RNA views {list(rna)}, "
        f"{sum(y is None for y in col_year.values())} columns without a dataset year")


def window_features(D, Y):
    """The E18-shaped feature dict for window Y (Y None = everything) and what was removed."""
    from parascape import cluster_all as CA
    removed = {"columns": [], "rna_studies": []}
    views = {}
    for v, cols in D["used"].items():
        keep = []
        for c in cols:
            y = D["col_year"].get(c)
            if Y is not None and ((y is None and v not in GENOME_VIEWS) or (y is not None and y >= Y)):
                removed["columns"].append({"column": c, "view": v, "dataset_year": y, "pmid": D["col_pmid"].get(c)})
            else:
                keep.append(c)
        if keep:
            views[v] = keep
    extras = dict(D["extra"])
    for v, R in D["rna"].items():
        yrs = np.array([np.nan if y is None else y for y in R["year"]], float)
        keep = np.ones(len(yrs), bool) if Y is None else (np.nan_to_num(yrs, nan=9999) < Y)
        if Y is not None:
            removed["rna_studies"] += sorted({(s, None if np.isnan(y) else int(y)) for s, y, k in
                                              zip(R["study"], yrs, keep) if not k})
        if keep.sum() >= 2:
            extras[v] = CA.ExtraView(R["frame"][:, keep], None if R["scale"] is None else R["scale"][keep], True)
    blocks = CA.view_blocks(D["nodes"], views, extras)
    blocks = {v: b for v, b in blocks.items() if (~np.isnan(b).any(axis=1)).sum() >= CA.MIN_GENES}
    E, rows = CA.embed(blocks, D["weights"])
    n = len(D["ids"])
    Ef = np.full((n, E.shape[1]), np.nan, np.float32)
    Ef[rows] = E
    F = {"ids": D["ids"], "fam": D["fam"], "blocks": blocks, "E": E.astype(np.float32), "rows": rows, "Efull": Ef,
         "vpca": E18.view_pca(blocks), "place_pca": None, "ortho": D["ortho"]}
    removed["rna_studies"] = sorted(set(removed["rna_studies"]), key=lambda t: (t[1] or 0, t[0]))
    return F, removed


# ============================================================================================ labels
def findings():
    f = pd.read_parquet(f"{E18.REL}/literature_affinage/literature_findings.parquet")
    return f[f["year"].notna() & f["gene_id"].notna() & f["pmid"].notna()].copy()


def phenotype_call(text):
    t = str(text).lower()
    if re.search(DISPENSABLE, t):
        return "dispensable"
    if re.search(REQUIRED, t):
        return "required"
    return None


def class_labels(f, ids, Y):
    """{class: (y, train, test, kind)} for window Y (Y None: every finding, no test mask)."""
    idx = pd.Index(ids)
    out = {}
    first_any = f.groupby("gene_id")["year"].min().reindex(idx).to_numpy(float)
    fa = np.nan_to_num(first_any, nan=9999)
    # localisation
    loc = f[(f["kind"] == "localisation") & f["compartment"].astype(str).str.len().gt(0)
            & ~f["compartment"].astype(str).str.contains(r"\|")].copy()
    loc["coarse"] = loc["compartment"].map(COARSE)
    loc = loc[loc["coarse"].notna()]

    def first_label(g):
        yr = g["year"].min()
        return g.loc[g["year"] == yr, "coarse"].value_counts().index[0], yr
    lab = loc.groupby("gene_id").apply(first_label)
    yl = pd.Series([v[0] for v in lab], index=lab.index).reindex(idx)
    ry = np.nan_to_num(pd.Series([v[1] for v in lab], index=lab.index).reindex(idx).to_numpy(float), nan=9999)
    y = yl.astype(object).where(yl.notna(), None).to_numpy()
    if Y is None:
        out["localisation (9 coarse)"] = (y, pd.notna(y), None, "categorical")
    else:
        out["localisation (9 coarse)"] = (y, pd.notna(y) & (ry < Y), pd.notna(y) & (ry >= Y) & (ry < 9999),
                                          "categorical")
    # host-facing
    fh = np.nan_to_num(f[f["kind"] == "host_facing"].groupby("gene_id")["year"].min().reindex(idx).to_numpy(float),
                       nan=9999)
    out["host-facing"] = binary(fa, fh, Y, "host-facing", "not host-facing")
    # required (phenotype)
    ph = f[f["kind"] == "phenotype"].copy()
    ph["call"] = ph["finding"].map(phenotype_call)
    ph = ph[ph["call"].notna()]
    fp_any = np.nan_to_num(ph.groupby("gene_id")["year"].min().reindex(idx).to_numpy(float), nan=9999)
    req = ph[ph["call"] == "required"].groupby("gene_id")["year"].min().reindex(idx).to_numpy(float)
    fr = np.nan_to_num(req, nan=9999)
    y = np.full(len(idx), None, object)
    if Y is None:
        has = fp_any < 9999
        y[has] = np.where(fr[has] < 9999, "required", "dispensable")
        out["required (phenotype)"] = (y, has, None, "binary")
    else:
        train = fp_any < Y
        test = fp_any >= Y
        test &= fp_any < 9999
        y[train] = np.where(fr[train] < Y, "required", "dispensable")
        y[test] = np.where(fr[test] < 9999, "required", "dispensable")
        out["required (phenotype)"] = (y, train, test, "binary")
    return out


def binary(fa, fpos, Y, pos, neg):
    y = np.full(len(fa), None, object)
    if Y is None:
        has = fa < 9999
        y[has] = np.where(fpos[has] < 9999, pos, neg)
        return y, has, None, "binary"
    test = ((fpos >= Y) & (fpos < 9999)) | ((fa >= Y) & (fa < 9999) & (fpos == 9999))
    train = (fa < Y) & ~test
    y[train] = np.where(fpos[train] < Y, pos, neg)
    y[test] = np.where(fpos[test] < 9999, pos, neg)
    return y, train, test, "binary"


# ============================================================================================ scoring
def score(P, oof, y, tr, te, classes, kind):
    """{method metrics} with isotonic calibration from the training out-of-fold predictions."""
    ok = ~np.isnan(oof).any(axis=1) & pd.notna(y[tr])
    ytr, yte = y[tr][ok], y[te]
    if kind == "binary":
        pos = classes[-1]
        c_tr, r_tr = oof[ok][:, -1], ytr == pos
        c_te, r_te = P[:, -1], yte == pos
        n_rank = int(r_te.sum())
    else:
        prior = np.array([(ytr == c).mean() for c in classes])
        fa = E18.prf(E18.decide(oof[ok], classes, kind, "argmax")[0], ytr, classes, kind)[2]
        fp = E18.prf(E18.decide(oof[ok], classes, kind, "prior", prior=prior)[0], ytr, classes, kind)[2]
        rule = "prior" if fp > fa else "argmax"
        p_tr, c_tr = E18.decide(oof[ok], classes, kind, rule, prior=prior)
        p_te, c_te = E18.decide(P, classes, kind, rule, prior=prior)
        cl = np.array(classes, object)
        r_tr, r_te = cl[p_tr] == ytr, cl[p_te] == yte
        n_rank = len(yte)
    from sklearn.isotonic import IsotonicRegression
    s = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(c_tr, r_tr.astype(float)).predict(c_te)

    def m(si, ri, nr):
        o = {}
        order = np.argsort(-si, kind="stable")
        for q in COVS:
            k = max(1, int(round(q * nr)))
            o[f"p{int(q * 100)}"] = float(ri[order[:k]].mean())
        hi = si >= 0.8
        o["p_conf80"] = float(ri[hi].mean()) if hi.any() else np.nan
        o["cov_conf80"] = float(hi.mean())
        o["n_conf80"] = int(hi.sum())
        return o
    out = m(s, r_te, n_rank)
    rng = np.random.default_rng(0)
    acc = {k: [] for k in ("p10", "p25", "p50", "p_conf80")}
    for _ in range(BOOT):
        i = rng.integers(0, len(s), len(s))
        nr = int(r_te[i].sum()) if kind == "binary" else len(i)
        if nr == 0:
            continue
        b = m(s[i], r_te[i], nr)
        for k in acc:
            acc[k].append(b[k])
    for k, v in acc.items():
        v = np.array(v, float)
        out[f"{k}_lo"], out[f"{k}_hi"] = ((float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5)))
                                          if np.isfinite(v).any() else (np.nan, np.nan))
    out.update({"test_genes": int(len(yte)), "test_positives": int(r_te.sum()) if kind == "binary" else None,
                "base_rate": float(r_te.mean()) if kind == "binary" else float(pd.Series(yte).value_counts(normalize=True).max())})
    return out


def run(out, log):
    import e0_harness as H
    D = pickle.load(open(os.path.join(out, "inputs.pkl"), "rb"))
    f = findings()
    folds = H.family_folds(D["fam"], 5, 0)
    rows, removed_all, sizes = [], {}, []
    for Y in (None,) + WINDOWS:
        wname = "held-out families" if Y is None else f"forward from {Y}"
        F, removed = window_features(D, Y)
        removed_all[wname] = {"columns": len(removed["columns"]), "rna_studies": len(removed["rna_studies"]),
                              "detail": removed}
        labels = class_labels(f, D["ids"], Y)
        for cname, (y, train, test, kind) in labels.items():
            if Y is None:
                train, test = train & ~D["fin"], train & D["fin"]
            sizes.append({"window": wname, "class": cname, "train": int(train.sum()), "test": int(test.sum()),
                          "test_positives": int((y[test] == ("host-facing" if cname == "host-facing" else "required")).sum())
                          if kind == "binary" else None})
            path = os.path.join(out, "".join(ch if ch.isalnum() else "_" for ch in f"{wname}_{cname}") + ".pkl")
            if os.path.exists(path):
                d = pickle.load(open(path, "rb"))
            else:
                F["ortho_oh"] = {cname: E18.onehot(D["ortho"], None)}
                res, classes = E18.run_split(F, cname, np.asarray(y, object), train, test, folds, "real",
                                             per_view_gbm=False)
                d = {"res": {m: res[m] for m in METHODS if m in res}, "classes": classes,
                     "tr": np.flatnonzero(train), "te": np.flatnonzero(test)}
                pickle.dump(d, open(path, "wb"))
            for m, (oof, P) in d["res"].items():
                r = score(P, oof, np.asarray(y, object), d["tr"], d["te"], d["classes"], kind)
                r.update({"window": wname, "class": cname, "method": m, "train_genes": len(d["tr"])})
                rows.append(r)
            log(f"{wname} | {cname}: train {train.sum()}, test {test.sum()}")
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "forward_scores.csv"), index=False)
    json.dump(removed_all, open(os.path.join(out, "removed.json"), "w"), indent=1, default=str)
    keep = ["window", "class", "method", "train_genes", "test_genes", "test_positives", "base_rate", "p10", "p10_lo",
            "p10_hi", "p25", "p25_lo", "p25_hi", "p50", "p50_lo", "p50_hi", "p_conf80", "p_conf80_lo", "p_conf80_hi",
            "cov_conf80", "n_conf80"]
    json.dump({"protocol": __doc__.split("    python")[0].strip(), "coarse_mapping": COARSE,
               "phenotype_phrases": {"required": REQUIRED, "dispensable": DISPENSABLE}, "sizes": sizes,
               "removed_per_window": {k: {"columns": v["columns"], "rna_studies": v["rna_studies"]}
                                      for k, v in removed_all.items()},
               "rows": T[T["method"] == "stack_all"][keep].round(3).to_dict("records")},
              open(os.path.join(out, "results.json"), "w"), indent=1, default=str)
    figure(out, T)


def figure(out, T):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7})
    classes = list(dict.fromkeys(T["class"]))
    fig, axes = plt.subplots(1, len(classes), figsize=(7.2, 2.6), sharey=True)
    wins = ["held-out families"] + [f"forward from {y}" for y in WINDOWS]
    for ax, c in zip(np.atleast_1d(axes), classes):
        for j, (m, col) in enumerate((("stack_all", "#4C72B0"), ("ortho", "#55A868"), ("esm_1nn", "#C44E52"))):
            S = T[(T["class"] == c) & (T["method"] == m)].set_index("window").reindex(wins)
            x = np.arange(len(wins)) + (j - 1) * 0.2
            ax.errorbar(x, S["p25"], yerr=[(S["p25"] - S["p25_lo"]).clip(lower=0), (S["p25_hi"] - S["p25"]).clip(lower=0)], fmt="o", color=col,
                        ms=3, lw=0.8, capsize=0, label=m)
            if m == "stack_all":
                ax.plot(x, S["p_conf80"], "x", color=col, ms=4, label="stack_all, conf >= 0.8")
        ax.set_xticks(range(len(wins)), ["held-out"] + [str(y) for y in WINDOWS], fontsize=6)
        ax.set_title(c, fontsize=7)
        ax.set_ylim(0, 1.05)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=6)
    np.atleast_1d(axes)[0].set_ylabel("precision at 25 % coverage (95 % CI)", fontsize=7)
    np.atleast_1d(axes)[0].legend(fontsize=5, frameon=False, loc="lower left")
    fig.suptitle("DEVELOPMENT PANEL - E21 dated forward test", fontsize=8, color="#C44E52")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"e21_development.{ext}"), dpi=200)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    import threadpoolctl
    threadpoolctl.threadpool_limits(int(os.environ.get("OMP_NUM_THREADS", "1")))
    if not os.path.exists(os.path.join(args.out, "inputs.DONE")):
        build(args.out, log)
        open(os.path.join(args.out, "inputs.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    run(args.out, log)
    open(os.path.join(args.out, "ALL.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
