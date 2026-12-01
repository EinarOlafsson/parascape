"""E20 of the Infer benchmark: forward-in-time on coarse classes, and per-label calibration.

Einar 2026-12-01, after E19 (the 22-class literature compartment is hard in every period; calibration
holds, the class mix shifts). Three questions:

1. Do high-confidence calls hold on later annotations when the classes are coarse? The literature
   compartments are mapped onto the hyperLOPIT niche classes (`COARSE`, stated in results.json):
   nucleus (chromatin + non-chromatin), cytosol, mitochondrion (membranes + soluble), apical secretory
   (rhoptries, micronemes, dense granules, apical, conoid), pellicle / PM / IMC (IMC, PM integral and
   peripheral, basal complex, tubulin cytoskeleton), ER, Golgi / vesicles (Golgi, endomembrane
   vesicles), apicoplast, and PV / PVM / cyst wall (no hyperLOPIT counterpart: parasite-made, outside
   the parasite). Forward splits as E19: T2024 (train first localisation < 2024, test 2024-26) and
   T2022 (train < 2022, test 2022-23).
2. Per-label calibration. base = isotonic map fitted on training out-of-fold predictions (E18);
   c+a = coverage-aware logistic calibration (logit confidence, views covered, share of table columns
   measured) fitted on a pseudo-time split (model retrained before year P, applied to genes first
   annotated P..cutoff-1, P = 75th percentile of training years). Labels without dates have no
   pseudo-time split; for them, on held-out families, c+a reduces to the coverage-aware model fitted
   on training out-of-fold predictions (a). Reported per label: precision at 10/25/50 % coverage
   (binary labels: of the number of test positives, ranked by score), and at calibrated confidence
   >= 0.8 the observed precision and coverage; 95 % bootstrap CIs (2000 resamples).
3. Other dated labels. host-facing (papers): test = genes whose first host-facing finding falls in the
   window (positives) or first studied in the window without one (negatives); trained on findings
   before the window. Run only if the test holds >= 8 positives. Undatable here: hyperLOPIT niche (one
   2020 snapshot), EC class, cell-cycle phase, STRING / CORUM / KEGG / ortholog-niche labels, effect on
   host, phenotype scores (single releases or screens); GO terms and product names (no dated ToxoDB
   release history is available: VEuPathDB release downloads are gone since release 71).

Base model: E18 stack_all on the E18 features.

    python scripts/infer_bench/e20_coarse_forward.py --e18 E18_RUN_DIR --out DIR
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
import e19_forward_time as E19  # noqa: E402

COARSE = {"nucleus - chromatin": "nucleus", "nucleus - non-chromatin": "nucleus", "cytosol": "cytosol",
          "mitochondrion - membranes": "mitochondrion", "mitochondrion - soluble": "mitochondrion",
          "rhoptries": "apical secretory", "micronemes": "apical secretory", "dense granules": "apical secretory",
          "apical": "apical secretory", "conoid": "apical secretory", "IMC": "pellicle / PM / IMC",
          "PM - integral": "pellicle / PM / IMC", "PM - peripheral": "pellicle / PM / IMC",
          "basal complex": "pellicle / PM / IMC", "tubulin cytoskeleton": "pellicle / PM / IMC", "ER": "ER",
          "Golgi": "Golgi / vesicles", "endomembrane vesicles": "Golgi / vesicles", "apicoplast": "apicoplast",
          "PVM": "PV / PVM / cyst wall", "PV lumen": "PV / PVM / cyst wall", "cyst wall": "PV / PVM / cyst wall"}
SPLITS = E19.SPLITS
MIN_POS = 8
COVS = (0.10, 0.25, 0.50)
BOOT = 2000


# ============================================================================================ labels
def dated_labels(ids):
    """{label: function(lo, hi) -> (y, train, test)} for every dated label."""
    y_fine, yr, f = E19.first_localisation(ids)
    unmapped = sorted(set(pd.Series(y_fine).dropna()) - set(COARSE))
    if unmapped:
        raise SystemExit(f"compartments without a coarse class: {unmapped}")
    y_coarse = np.array([COARSE.get(v) if v is not None else None for v in y_fine], object)
    yrn = np.nan_to_num(yr, nan=9999)

    def loc(y):
        def split(lo, hi):
            lab = pd.notna(y)
            return y, lab & (yrn < lo), lab & (yrn >= lo) & (yrn < hi)
        return split

    first_any = f.groupby("gene_id")["year"].min().reindex(ids).to_numpy(float)
    first_hf = f[f["kind"] == "host_facing"].groupby("gene_id")["year"].min().reindex(ids).to_numpy(float)
    fa, fh = np.nan_to_num(first_any, nan=9999), np.nan_to_num(first_hf, nan=9999)

    def hf(lo, hi):
        y = np.full(len(ids), None, object)
        pos_test = (fh >= lo) & (fh < hi)
        neg_test = (fa >= lo) & (fa < hi) & ~((fh >= lo) & (fh < hi))
        test = pos_test | (neg_test & (fh >= hi))
        train = (fa < lo) & ~test
        y[train] = np.where(fh[train] < lo, "host-facing", "not host-facing")
        y[test] = np.where(pos_test[test], "host-facing", "not host-facing")
        return y, train, test

    return {"compartment, fine (22 classes)": (loc(y_fine), "categorical"),
            "compartment, coarse (9 classes)": (loc(y_coarse), "categorical"),
            "host-facing (papers)": (hf, "binary")}, yr, f


# ============================================================================================ scoring
def right_and_conf(P, y, classes, kind, prior, rule):
    """(right, confidence, predicted index): categorical = the argmax call; binary = p(positive)."""
    if kind == "binary":
        pos = len(classes) - 1
        return y == classes[pos], P[:, pos], np.full(len(y), pos)
    pidx, conf = E18.decide(P, classes, kind, rule, prior=prior)
    return np.array(classes, object)[pidx] == y, conf, pidx


def score_metrics(score, right, kind, n_pos):
    order = np.argsort(-score, kind="stable")
    out = {}
    n = len(score)
    for q in COVS:
        k = max(1, int(round(q * (n_pos if kind == "binary" else n))))
        out[f"precision_at_{int(q * 100)}pct"] = float(right[order[:k]].mean())
    m = score >= 0.8
    out["precision_at_conf_0.8"] = float(right[m].mean()) if m.any() else np.nan
    out["coverage_at_conf_0.8"] = float(m.mean())
    return out


def with_ci(score, right, kind, n_pos, seed=0):
    out = score_metrics(score, right, kind, n_pos)
    rng = np.random.default_rng(seed)
    keys = list(out)
    vals = {k: [] for k in keys}
    for _ in range(BOOT):
        i = rng.integers(0, len(score), len(score))
        npb = int(right[i].sum()) if kind == "binary" else n_pos
        if kind == "binary" and npb == 0:
            continue
        m = score_metrics(score[i], right[i], kind, npb)
        for k in keys:
            vals[k].append(m[k])
    for k in keys:
        v = np.array(vals[k], float)
        out[f"{k}_ci"] = [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))] if np.isfinite(v).any() \
            else [np.nan, np.nan]
    return out


def calibrators(c_tr, r_tr, g_tr, c_ps=None, r_ps=None, g_ps=None):
    base = E19.iso(c_tr, r_tr)
    if c_ps is not None and len(set(r_ps)) > 1:
        ca = E19.cov_lr(E19.cov_feats(c_ps, g_ps), r_ps)
        ca_src = "pseudo-time"
    else:
        ca = E19.cov_lr(E19.cov_feats(c_tr, g_tr), r_tr)
        ca_src = "training out of fold (no dates)"
    return base, ca, ca_src


def arm_rows(meta, c_tr, r_tr, g_tr, c_te, r_te, g_te, kind, n_pos, c_ps=None, r_ps=None, g_ps=None):
    base, ca, src = calibrators(c_tr, r_tr, g_tr, c_ps, r_ps, g_ps)
    rows = []
    for arm, s in (("base", base.predict(c_te)), ("c+a", ca.predict_proba(E19.cov_feats(c_te, g_te))[:, 1])):
        r = with_ci(s, r_te, kind, n_pos)
        r.update(meta)
        r.update({"calibration": arm, "c+a fitted on": src if arm == "c+a" else "training out of fold",
                  "test_genes": int(len(r_te)), "test_positives_or_right": int(r_te.sum())})
        rows.append(r)
    return rows


# ============================================================================================ runs
def heldout_rows(F, g, e18_dir, log):
    rows = []
    for name, (y, kind) in F["labels"].items():
        t = ("label", name, "real", 0)
        d = pickle.load(open(E18.task_file(e18_dir, t), "rb"))
        y = np.asarray(y, object)
        classes = d["classes"]
        oof, Pte = d["res"]["stack_all"]
        tr, te = d["train_idx"], d["test_idx"]
        ok = ~np.isnan(oof).any(axis=1) & pd.notna(y[tr])
        ytr = y[tr][ok]
        prior = np.array([(ytr == c).mean() for c in classes])
        rule = E19.choose_rule(oof[ok], ytr, classes, prior) if kind != "binary" else None
        r_tr, c_tr, _ = right_and_conf(oof[ok], ytr, classes, kind, prior, rule)
        r_te, c_te, _ = right_and_conf(Pte, y[te], classes, kind, prior, rule)
        n_pos = int((y[te] == classes[-1]).sum())
        rows += arm_rows({"test": "held-out families", "label": name, "kind": kind}, c_tr, r_tr, g.iloc[tr[ok]],
                         c_te, r_te, g.iloc[te], kind, n_pos)
        log(f"held-out: {name}")
    return rows


def forward(F, g, labels, yr, out, log):
    import e0_harness as H
    folds = H.family_folds(F["fam"], 5, 0)
    rows, sizes = [], []
    for name, (fn, kind) in labels.items():
        for split, (lo, hi) in SPLITS.items():
            y, train, test = fn(lo, hi)
            y = np.asarray(y, object)
            n_pos = int((y[test] == "host-facing").sum()) if kind == "binary" else int(test.sum())
            sizes.append({"label": name, "split": split, "train": int(train.sum()), "test": int(test.sum()),
                          "test_positives": n_pos if kind == "binary" else None})
            if kind == "binary" and n_pos < MIN_POS:
                log(f"forward {name} {split}: {n_pos} positives, not scored")
                continue
            ytr_years = yr[train] if kind != "binary" else None
            P_year = float(np.floor(np.nanpercentile(ytr_years if ytr_years is not None and np.isfinite(ytr_years).any()
                                                     else [lo - 3], 75)))
            if kind == "binary":
                P_year = float(lo - 3)
            yp, ptrain, ptest = fn(P_year, lo)
            yp = np.asarray(yp, object)
            path = os.path.join(out, "".join(ch if ch.isalnum() else "_" for ch in f"{name}_{split}") + ".pkl")
            if os.path.exists(path):
                d = pickle.load(open(path, "rb"))
            else:
                res, classes = E18.run_split(F, name, y, train, test, folds, "real", per_view_gbm=False)
                resp, classes_p = E18.run_split(F, name, yp, ptrain, ptest, folds, "real", per_view_gbm=False)
                d = {"oof": res["stack_all"][0], "Pte": res["stack_all"][1], "classes": classes,
                     "Pps": resp["stack_all"][1], "classes_p": classes_p, "train": np.flatnonzero(train),
                     "test": np.flatnonzero(test), "ptrain": np.flatnonzero(ptrain), "ptest": np.flatnonzero(ptest),
                     "P_year": P_year}
                pickle.dump(d, open(path, "wb"))
            classes, cp = d["classes"], d["classes_p"]
            tr, te, pte = d["train"], d["test"], d["ptest"]
            ok = ~np.isnan(d["oof"]).any(axis=1)
            ytr = y[tr][ok]
            prior = np.array([(ytr == c).mean() for c in classes])
            rule = E19.choose_rule(d["oof"][ok], ytr, classes, prior) if kind != "binary" else None
            r_tr, c_tr, _ = right_and_conf(d["oof"][ok], ytr, classes, kind, prior, rule)
            r_te, c_te, _ = right_and_conf(d["Pte"], y[te], classes, kind, prior, rule)
            prior_p = np.array([(yp[d["ptrain"]] == c).mean() for c in cp])
            r_ps, c_ps, _ = right_and_conf(d["Pps"], yp[pte], cp, kind, prior_p, rule)
            rows += arm_rows({"test": f"forward {split}", "label": name, "kind": kind, "pseudo_year": d["P_year"]},
                             c_tr, r_tr, g.iloc[tr[ok]], c_te, r_te, g.iloc[te], kind, n_pos,
                             c_ps, r_ps, g.iloc[pte])
            log(f"forward {name} {split}: train {len(tr)}, test {len(te)}, pseudo {P_year:.0f}")
    return rows, sizes


def figure(out, T):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7})
    tests = ["held-out families", "forward T2024", "forward T2022"]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    for ax, test in zip(axes, tests):
        S = T[(T["test"] == test) & (T["calibration"] == "c+a")]
        if test == "held-out families":
            S = S[S["label"].isin(["hyperLOPIT niche", "compartment (papers)", "enzymatic function (EC class)",
                                   "cell-cycle phase"])]
        else:
            S = S[S["label"].str.startswith("compartment")]
        for i, (_, r) in enumerate(S.iterrows()):
            ys = [r[f"precision_at_{int(q * 100)}pct"] for q in COVS]
            lo = [r[f"precision_at_{int(q * 100)}pct_ci"][0] for q in COVS]
            hi = [r[f"precision_at_{int(q * 100)}pct_ci"][1] for q in COVS]
            col = ["#4C72B0", "#C44E52", "#55A868", "#8172B2"][i % 4]
            ax.plot([10, 25, 50], ys, "o-", color=col, ms=3, label=f"{r['label']} (n={r['test_genes']})")
            ax.fill_between([10, 25, 50], lo, hi, color=col, alpha=0.12, lw=0)
        ax.set_title(test, fontsize=7)
        ax.set_xlabel("coverage (% of test genes)", fontsize=7)
        ax.set_ylim(0, 1.02)
        ax.legend(fontsize=5, frameon=False, loc="lower left")
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=6)
    axes[0].set_ylabel("precision (c+a calibration)", fontsize=7)
    fig.suptitle("DEVELOPMENT PANEL - E20 coarse classes forward in time", fontsize=8, color="#C44E52")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"e20_development.{ext}"), dpi=200)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--e18", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    import threadpoolctl
    threadpoolctl.threadpool_limits(int(os.environ.get("OMP_NUM_THREADS", "1")))
    F = E18.load_features(args.e18)
    F["_dir"] = args.e18
    labels, yr, f_all = dated_labels(F["ids"])
    g = E19.gene_table(F, f_all)
    rows = heldout_rows(F, g, args.e18, log)
    fr, sizes = forward(F, g, labels, yr, args.out, log)
    T = pd.DataFrame(rows + fr)
    T.to_csv(os.path.join(args.out, "per_label_calibration.csv"), index=False)
    # c+a against base, everywhere
    cmp = []
    for (test, label), G in T.groupby(["test", "label"]):
        b = G[G["calibration"] == "base"].iloc[0]
        c = G[G["calibration"] == "c+a"].iloc[0]
        for k in [f"precision_at_{int(q * 100)}pct" for q in COVS] + ["precision_at_conf_0.8"]:
            cmp.append({"test": test, "label": label, "metric": k, "base": b[k], "c+a": c[k],
                        "c+a minus base": c[k] - b[k] if np.isfinite(b[k]) and np.isfinite(c[k]) else np.nan})
    C = pd.DataFrame(cmp)
    C.to_csv(os.path.join(args.out, "ca_vs_base.csv"), index=False)
    worse = C[C["c+a minus base"] < -0.05]
    keep = ["test", "label", "calibration", "test_genes", "precision_at_10pct", "precision_at_25pct",
            "precision_at_50pct", "precision_at_10pct_ci", "precision_at_25pct_ci", "precision_at_50pct_ci",
            "precision_at_conf_0.8", "precision_at_conf_0.8_ci", "coverage_at_conf_0.8"]
    json.dump({"protocol": __doc__.split("    python")[0].strip(), "coarse_mapping": COARSE, "forward_sizes": sizes,
               "ca_worse_than_base_by_more_than_0.05": worse.round(3).to_dict("records"),
               "ca_mean_gain": C.groupby("metric")["c+a minus base"].mean().round(4).to_dict(),
               "rows": T[keep].round(3).to_dict("records")},
              open(os.path.join(args.out, "results.json"), "w"), indent=1, default=str)
    figure(args.out, T)
    open(os.path.join(args.out, "ALL.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
