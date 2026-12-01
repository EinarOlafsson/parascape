"""E19 of the Infer benchmark: why calibration fails forward in time, and what fixes it.

Einar 2026-12-01: fix forward-in-time before any figures. E18's stacked label transfer ranks
compartments first published 2024-26 better than every baseline, but its calibration (fitted out of
fold on pre-2024 genes) is optimistic: confidence >= 0.7 covered 2 % of genes and precision at 25 %
coverage was 0.33.

Two forward tests on the literature compartment label (Affinage findings, first localisation finding
per gene, classes with >= 5 first findings, as E18):
  T2024  train on genes first localised before 2024, test on those first localised 2024-26;
  T2022  train before 2022, test 2022-23 (genes first localised 2024+ are left out of both).

1. Diagnosis (`diagnosis.csv`, `class_mix.csv`): training, test and pseudo-test genes compared on data
   coverage (views and table columns measured), expression (expr_max), family size and orthology
   (P. falciparum / C. parvum ortholog, paralogs), literature before the cutoff, compartment mix (total
   variation distance), and hyperLOPIT status (confident / assigned not confident / not measured);
   accuracy of the uncorrected model per coverage stratum, training out of fold vs test.
2. Remedies, every one fitted on pre-cutoff data only:
   base   isotonic map of confidence fitted on training out-of-fold predictions (E18);
   a      coverage-aware calibration: logistic regression of "right" on logit confidence, views covered
          and share of table columns measured (training out of fold);
   b      label-shift correction (Saerens EM): class priors re-estimated from the UNLABELLED test
          predictions, starting from the model's implied training prior (mean out-of-fold probability,
          the stack being class-balanced); no test label is read;
   c      pseudo-time calibration: the model retrained on genes first localised before year P and
          applied to those first localised P..cutoff-1 (P = 75th percentile of training years), the
          isotonic map (c) or the coverage-aware model (c+a) fitted on that shifted set;
   d      abstention: genes with fewer views covered than t are reported "insufficient data"; t chosen on
          the pseudo-time set (best precision at 25 % coverage), applied with base and with c+a.
   Scored on the test genes: precision at 10/25/50 % of test genes (most confident first; abstained
   genes are never called), macro F1, expected calibration error, and at calibrated confidence >= 0.7 /
   0.8 the claimed vs observed precision and the coverage. 95 % CIs from 2000 bootstrap resamples.

Base model: E18 `stack_all` (features from the E18 run, the same information).

    python scripts/infer_bench/e19_forward_time.py --e18 E18_RUN_DIR --out DIR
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
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
import e18_label_transfer as E18  # noqa: E402

NODES15 = f"{E18.REL}/nodes.parquet"
SPLITS = {"T2024": (2024, 2027), "T2022": (2022, 2024)}
METHOD = "stack_all"
COVS = (0.10, 0.25, 0.50)
BOOT = 2000


# ============================================================================================ data
def first_localisation(ids):
    f = pd.read_parquet(f"{E18.REL}/literature_affinage/literature_findings.parquet")
    f = f[f["year"].notna() & f["gene_id"].notna()]
    loc = f[(f["kind"] == "localisation") & f["compartment"].astype(str).str.len().gt(0)
            & ~f["compartment"].astype(str).str.contains(r"\|")]
    first = loc.sort_values("year").drop_duplicates("gene_id")
    counts = first["compartment"].value_counts()
    first = first[first["compartment"].map(counts) >= 5].set_index("gene_id").reindex(ids)
    y = first["compartment"].astype(object).where(first["compartment"].notna(), None).to_numpy()
    return y, first["year"].to_numpy(float), f


def gene_table(F, f_all):
    """Per-gene descriptors for the diagnosis."""
    ids = F["ids"]
    n = pd.read_parquet(NODES15).set_index("gene_id").reindex(ids)
    audit = json.load(open(os.path.join(F["_dir"], "features.json")))
    cols = sorted({c for v in audit["views"].values() if isinstance(v, list) for c in v})
    t = pd.DataFrame(index=ids)
    t["views_covered"] = np.sum([~np.isnan(B).any(axis=1) for B in F["blocks"].values()], axis=0)
    t["views_total"] = len(F["blocks"])
    t["table_columns_measured"] = n[cols].notna().mean(axis=1).to_numpy()
    t["expr_max"] = n["expr_max"].to_numpy(float)
    og = n["orthogroup"].astype(str)
    bad = og.isin(["", "nan", "None"])
    size = og.map(og[~bad].value_counts()).where(~bad, 1).astype(float)
    t["family_size"] = size.to_numpy()
    t["has_paralog"] = (size > 1).to_numpy()
    t["pf_ortholog"] = n["has_pf_ortholog"].fillna(0).astype(bool).to_numpy()
    t["cp_ortholog"] = n["has_cp_ortholog"].fillna(0).astype(bool).to_numpy()
    t["papers_total"] = (n["n_papers_focal"].fillna(0) + n["n_papers_substantive"].fillna(0)
                         + n["n_papers_incidental"].fillna(0)).to_numpy()
    lm = n["lopit_map"] if "lopit_map" in n else pd.Series(np.nan, index=n.index)
    conf = n["lopit_confident"].fillna(0).astype(int)
    st = np.where(lm.isna() | lm.astype(str).str.lower().isin(["unknown", "nan", ""]), "not measured / unassigned",
                  np.where(conf == 1, "confident", "assigned, not confident"))
    t["hyperlopit_status"] = st
    return t


def prior_findings(f_all, ids, cutoff):
    c = f_all[f_all["year"] < cutoff].groupby("gene_id")["pmid"].nunique()
    return c.reindex(ids).fillna(0).to_numpy()


# ============================================================================================ model
def fit(F, y, train, test, folds):
    res, classes = E18.run_split(F, "compartment, forward", y, train, test, folds, "real", per_view_gbm=False)
    return res[METHOD], classes


def predict(P, classes, prior, rule):
    pred, conf = E18.decide(P, classes, "categorical", rule, prior=prior)
    return np.array(classes, object)[pred], conf


def choose_rule(oof, ytr, classes, prior):
    ok = ~np.isnan(oof).any(axis=1)
    fa = E18.prf(E18.decide(oof[ok], classes, "categorical", "argmax")[0], ytr[ok], classes, "categorical")[2]
    fp = E18.prf(E18.decide(oof[ok], classes, "categorical", "prior", prior=prior)[0], ytr[ok], classes,
                 "categorical")[2]
    return "prior" if fp > fa else "argmax"


def saerens(P, prior, iters=200, tol=1e-6):
    """EM re-estimate of the class priors of an unlabelled set; returns adjusted probabilities."""
    q = prior.copy()
    for _ in range(iters):
        A = P * (q / np.maximum(prior, 1e-9))[None, :]
        A /= np.maximum(A.sum(axis=1, keepdims=True), 1e-12)
        q_new = A.mean(axis=0)
        if np.abs(q_new - q).max() < tol:
            q = q_new
            break
        q = q_new
    return A, q


def logit(p):
    p = np.clip(p, 1e-4, 1 - 1e-4)
    return np.log(p / (1 - p))


def cov_feats(conf, g):
    return np.c_[logit(conf), g["views_covered"].to_numpy(float), g["table_columns_measured"].to_numpy(float)]


def iso(conf, right):
    from sklearn.isotonic import IsotonicRegression
    return IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(conf, right.astype(float))


def cov_lr(X, right):
    from sklearn.linear_model import LogisticRegression
    return LogisticRegression(C=1.0, max_iter=2000).fit(X, right.astype(int))


# ============================================================================================ scoring
def metrics(score, right, called, pred, ytrue, classes):
    """Precision at coverage (of all test genes), ECE, claimed vs observed at >= 0.7 / 0.8, macro F1."""
    n = len(score)
    s = np.where(called, score, -np.inf)
    order = np.argsort(-s, kind="stable")
    out = {}
    for q in COVS:
        k = max(1, int(round(q * n)))
        out[f"precision_at_{int(q * 100)}pct"] = float(right[order[:k]].mean()) if called.sum() >= k else np.nan
    bins = np.clip((score * 10).astype(int), 0, 9)
    e = 0.0
    for b in range(10):
        m = called & (bins == b)
        if m.any():
            e += m.sum() / max(called.sum(), 1) * abs(score[m].mean() - right[m].mean())
    out["ece"] = float(e)
    for X in (0.7, 0.8):
        m = called & (score >= X)
        out[f"coverage_at_{X}"] = float(m.mean())
        out[f"claimed_at_{X}"] = float(score[m].mean()) if m.any() else np.nan
        out[f"observed_at_{X}"] = float(right[m].mean()) if m.any() else np.nan
    pidx = np.array([classes.index(p) if c else -1 for p, c in zip(pred, called)])
    out["macro_f1"] = E18.prf(pidx, ytrue, classes, "categorical")[2]
    out["called"] = float(called.mean())
    return out


def boot(score, right, called, pred, ytrue, classes, seed=0):
    rng = np.random.default_rng(seed)
    keys = [f"precision_at_{int(q * 100)}pct" for q in COVS] + ["ece", "macro_f1"]
    vals = {k: [] for k in keys}
    n = len(score)
    for _ in range(BOOT):
        i = rng.integers(0, n, n)
        m = metrics(score[i], right[i], called[i], pred[i], ytrue[i], classes)
        for k in keys:
            vals[k].append(m[k])
    return {f"{k}_ci": [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))] for k, v in vals.items()}


# ============================================================================================ run
def run_split(F, g, y, yr, f_all, name, lo, hi, out, log):
    path = os.path.join(out, f"{name}.pkl")
    if os.path.exists(path):
        return pickle.load(open(path, "rb"))
    import e0_harness as H
    folds = H.family_folds(F["fam"], 5, 0)
    lab = pd.notna(y)
    yrn = np.nan_to_num(yr, nan=9999)
    train = lab & (yrn < lo)
    test = lab & (yrn >= lo) & (yrn < hi)
    P_year = float(np.floor(np.percentile(yr[train], 75)))
    ptrain = train & (yrn < P_year)
    ptest = train & (yrn >= P_year)
    log(f"{name}: train {train.sum()}, test {test.sum()}, pseudo split at {P_year:.0f} "
        f"({ptrain.sum()} / {ptest.sum()})")
    (oof, Pte), classes = fit(F, y, train, test, folds)
    (_o2, Pps), classes_p = fit(F, y, ptrain, ptest, folds)
    d = {"name": name, "lo": lo, "hi": hi, "pseudo_year": P_year, "train": np.flatnonzero(train),
         "test": np.flatnonzero(test), "ptrain": np.flatnonzero(ptrain), "ptest": np.flatnonzero(ptest),
         "oof": oof, "Pte": Pte, "classes": classes, "Pps": Pps, "classes_p": classes_p}
    pickle.dump(d, open(path, "wb"))
    return d


def evaluate(d, F, g, y, f_all, log):
    classes, cp = d["classes"], d["classes_p"]
    tr, te, pte = d["train"], d["test"], d["ptest"]
    ytr, yte, yps = y[tr], y[te], y[pte]
    prior = np.array([(ytr == c).mean() for c in classes])
    rule = choose_rule(d["oof"], ytr, classes, prior)
    ok = ~np.isnan(d["oof"]).any(axis=1)
    p_tr, c_tr = predict(d["oof"][ok], classes, prior, rule)
    r_tr = p_tr == ytr[ok]
    gtr = g.iloc[tr[ok]]
    p_te, c_te = predict(d["Pte"], classes, prior, rule)
    r_te = p_te == yte
    gte = g.iloc[te]
    prior_p = np.array([(y[d["ptrain"]] == c).mean() for c in cp])
    p_ps, c_ps = predict(d["Pps"], cp, prior_p, rule)
    r_ps = p_ps == yps
    gps = g.iloc[pte]
    arms = {}
    allcalled = np.ones(len(te), bool)
    base = iso(c_tr, r_tr)
    arms["base (isotonic, training OOF)"] = (base.predict(c_te), p_te, allcalled)
    arms["raw confidence"] = (c_te, p_te, allcalled)
    a = cov_lr(cov_feats(c_tr, gtr), r_tr)
    arms["a coverage-aware"] = (a.predict_proba(cov_feats(c_te, gte))[:, 1], p_te, allcalled)
    # the stack is trained class-balanced, so its implied prior is the mean OOF probability, not the class shares
    implied = d["oof"][ok].mean(axis=0)
    A, q_imp = saerens(d["Pte"], implied)
    q = q_imp / np.maximum(implied, 1e-9) * prior            # the re-estimated target class shares
    q = q / q.sum()
    p_b, c_b = predict(A, classes, prior, "argmax")
    arms["b label shift (EM)"] = (base.predict(c_b), p_b, allcalled)
    ci = iso(c_ps, r_ps)
    arms["c pseudo-time isotonic"] = (ci.predict(c_te), p_te, allcalled)
    ca = cov_lr(cov_feats(c_ps, gps), r_ps) if len(set(r_ps)) > 1 else a
    s_ca = ca.predict_proba(cov_feats(c_te, gte))[:, 1]
    arms["c+a pseudo-time coverage-aware"] = (s_ca, p_te, allcalled)
    s_bca = ca.predict_proba(cov_feats(c_b, gte))[:, 1]
    arms["b+c+a"] = (s_bca, p_b, allcalled)
    # abstention threshold chosen on the pseudo-time set
    s_ps_ca = ca.predict_proba(cov_feats(c_ps, gps))[:, 1]
    best_t, best = 0, -1
    for t in range(0, int(g["views_total"].iloc[0]) + 1):
        keep = gps["views_covered"].to_numpy() >= t
        if keep.mean() < 0.3:
            break
        m = metrics(np.where(keep, s_ps_ca, 0), r_ps, keep, p_ps, yps, cp)["precision_at_25pct"]
        if np.isfinite(m) and m > best + 1e-9:
            best, best_t = m, t
    keep_te = gte["views_covered"].to_numpy() >= best_t
    arms[f"d abstain < {best_t} views (base)"] = (base.predict(c_te), p_te, keep_te)
    arms[f"d abstain < {best_t} views (c+a)"] = (s_ca, p_te, keep_te)
    rows = []
    for nm, (s, p, called) in arms.items():
        right = p == yte
        m = metrics(s, right, called, p, yte, classes)
        m.update(boot(s, right, called, p, yte, classes))
        m.update({"split": d["name"], "arm": nm, "test_genes": int(len(te))})
        rows.append(m)
    # diagnosis
    diag = []
    pf = prior_findings(f_all, F["ids"], d["lo"])
    for grp, idx in (("train", tr), ("pseudo-test", pte), ("test", te)):
        G = g.iloc[idx]
        diag.append({"split": d["name"], "group": grp, "genes": len(idx),
                     "views_covered_mean": G["views_covered"].mean(),
                     "views_covered_le_half_share": float((G["views_covered"] <= G["views_total"] / 2).mean()),
                     "table_columns_measured_mean": G["table_columns_measured"].mean(),
                     "expr_max_median": G["expr_max"].median(),
                     "family_size_mean": G["family_size"].mean(), "has_paralog_share": G["has_paralog"].mean(),
                     "pf_ortholog_share": G["pf_ortholog"].mean(), "cp_ortholog_share": G["cp_ortholog"].mean(),
                     "findings_before_cutoff_median": float(np.median(pf[idx])),
                     "findings_before_cutoff_zero_share": float((pf[idx] == 0).mean()),
                     "papers_total_median": G["papers_total"].median(),
                     **{f"hyperlopit_{k}": float((G["hyperlopit_status"] == k).mean())
                        for k in ("confident", "assigned, not confident", "not measured / unassigned")}})
    mix_tr = pd.Series(ytr).value_counts(normalize=True)
    mix_te = pd.Series(yte).value_counts(normalize=True)
    mix = pd.concat([mix_tr.rename("train"), mix_te.rename("test")], axis=1).fillna(0)
    mix["em_estimate"] = pd.Series(q, index=classes).reindex(mix.index).fillna(0)
    tv = 0.5 * float((mix["train"] - mix["test"]).abs().sum())
    tv_em = 0.5 * float((mix["em_estimate"] - mix["test"]).abs().sum())
    mix["split"] = d["name"]
    # accuracy by coverage stratum: training OOF vs test (does coverage explain the gap?)
    strat = []
    for grp, G, r, c in (("train OOF", gtr, r_tr, c_tr), ("pseudo-test", gps, r_ps, c_ps), ("test", gte, r_te, c_te)):
        bins = pd.cut(G["views_covered"], [-1, 7, 10, 12, 99], labels=["<=7", "8-10", "11-12", ">=13"])
        for b in bins.cat.categories:
            m = (bins == b).to_numpy()
            if m.any():
                strat.append({"split": d["name"], "group": grp, "views_covered": b, "genes": int(m.sum()),
                              "accuracy": float(r[m].mean()), "mean_raw_confidence": float(c[m].mean())})
    extra = {"split": d["name"], "rule": rule, "abstain_threshold_views": best_t, "pseudo_year": d["pseudo_year"],
             "tv_distance_train_test": tv, "tv_distance_em_test": tv_em,
             "train_oof_accuracy": float(r_tr.mean()), "pseudo_test_accuracy": float(r_ps.mean()),
             "test_accuracy": float(r_te.mean()), "test_mean_raw_confidence": float(c_te.mean()),
             "train_oof_mean_raw_confidence": float(c_tr.mean())}
    return rows, diag, mix.reset_index(names="compartment"), strat, extra


def figure(out, R, S):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7})
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
    for ax, split in zip(axes[:2], SPLITS):
        T = R[R["split"] == split]
        for arm, col in (("base (isotonic, training OOF)", "#999999"), ("c+a pseudo-time coverage-aware", "#4C72B0"),
                         ("b+c+a", "#55A868")):
            r = T[T["arm"] == arm]
            if r.empty:
                continue
            r = r.iloc[0]
            ys = [r[f"precision_at_{int(q * 100)}pct"] for q in COVS]
            lo = [r[f"precision_at_{int(q * 100)}pct_ci"][0] for q in COVS]
            hi = [r[f"precision_at_{int(q * 100)}pct_ci"][1] for q in COVS]
            x = [10, 25, 50]
            ax.plot(x, ys, "o-", color=col, label=arm, ms=3)
            ax.fill_between(x, lo, hi, color=col, alpha=0.15, lw=0)
        ax.set_title(f"{split}: {int(T['test_genes'].iloc[0])} test genes", fontsize=7)
        ax.set_xlabel("coverage (% of test genes)", fontsize=7)
        ax.set_ylabel("precision", fontsize=7)
        ax.set_ylim(0, 1)
        ax.tick_params(labelsize=6)
    axes[0].legend(fontsize=5, frameon=False)
    s = S[S["split"] == "T2024"]
    for grp, col in (("train OOF", "#999999"), ("pseudo-test", "#8DA0CB"), ("test", "#C44E52")):
        r = s[s["group"] == grp]
        axes[2].plot(r["views_covered"].astype(str), r["accuracy"], "o-", color=col, label=grp, ms=3)
    axes[2].set_title("T2024: accuracy by data coverage", fontsize=7)
    axes[2].set_xlabel("views measured (of 14)", fontsize=7)
    axes[2].set_ylabel("accuracy", fontsize=7)
    axes[2].legend(fontsize=6, frameon=False)
    axes[2].tick_params(labelsize=6)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("DEVELOPMENT PANEL - E19 forward-in-time calibration", fontsize=8, color="#C44E52")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"e19_development.{ext}"), dpi=200)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--e18", required=True, help="the E18 run directory (features.pkl, features.json)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    import threadpoolctl
    threadpoolctl.threadpool_limits(int(os.environ.get("OMP_NUM_THREADS", "1")))
    F = E18.load_features(args.e18)
    F["_dir"] = args.e18
    y, yr, f_all = first_localisation(F["ids"])
    g = gene_table(F, f_all)
    rows, diag, mixes, strat, extras = [], [], [], [], []
    for name, (lo, hi) in SPLITS.items():
        d = run_split(F, g, y, yr, f_all, name, lo, hi, args.out, log)
        open(os.path.join(args.out, f"{name}.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
        r, dg, mx, st, ex = evaluate(d, F, g, y, f_all, log)
        rows += r; diag += dg; mixes.append(mx); strat += st; extras.append(ex)
    R = pd.DataFrame(rows)
    S = pd.DataFrame(strat)
    R.to_csv(os.path.join(args.out, "remedies.csv"), index=False)
    pd.DataFrame(diag).round(4).to_csv(os.path.join(args.out, "diagnosis.csv"), index=False)
    pd.concat(mixes).round(4).to_csv(os.path.join(args.out, "class_mix.csv"), index=False)
    S.round(4).to_csv(os.path.join(args.out, "accuracy_by_coverage.csv"), index=False)
    keep = ["split", "arm", "test_genes", "called", "precision_at_10pct", "precision_at_25pct", "precision_at_50pct",
            "precision_at_25pct_ci", "ece", "claimed_at_0.7", "observed_at_0.7", "coverage_at_0.7", "macro_f1"]
    json.dump({"protocol": __doc__.split("    python")[0].strip(), "splits": extras,
               "remedies": R[keep].round(3).to_dict("records"), "diagnosis": diag},
              open(os.path.join(args.out, "results.json"), "w"), indent=1, default=str)
    figure(args.out, R, S)
    open(os.path.join(args.out, "ALL.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
