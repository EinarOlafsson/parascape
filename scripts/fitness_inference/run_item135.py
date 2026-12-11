"""Item 135: gene function from the fitness screens -- the run (thin: every number is `parascape.fitness_inference`).

Stages, each resumable (a `<stage>.DONE` marker in OUT; a finished stage is skipped):
  matrix    every registered screen as gene x condition (Tg; Pf with berghei via 1:1 orthologues), coverage
  pairs     co-fitness v1 (7 screens) and v2 (all genome-wide conditions) under each normalisation, scored on
            known pairs against shuffled genes; the normalisation is chosen on the complex / pathway pairs
  edges     the v2 co-fitness layer, and its worth (hide a label, vote it back) next to the shipped v1 layer
  classify  kNN over co-fitness, logistic regression, gradient-boosted trees vs current Infer, held-out families,
            shuffled-label floor
  dated     the E21 dated-forward windows with every fitness column published in or after the window removed
  attrib    permutation importance of the conditions for every label a fitness learner predicts above the floor

    python scripts/fitness_inference/run_item135.py --out DIR [--stages matrix,pairs,...]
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
from parascape import edge_layers as EL  # noqa: E402
from parascape import fitness_inference as FI  # noqa: E402
from parascape import infer_benchmark as IB  # noqa: E402

RELEASE = "/media/carruthers/mnt1/parascape_data/stage-0.0.16.0"
ORTHOMCL = "/media/carruthers/mnt2/parascape/labels/raw/groups_OrthoMCL-6.21.txt.gz"
E22 = "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run/inputs.pkl"
E26 = "/media/carruthers/mnt2/parascape/infer_bench/E26_fig1_crosslinks_2026_12_03/run/tasks"
E21 = "/media/carruthers/mnt2/parascape/infer_bench/E21_2026_12_01/run"
INFER_CFG = {"Infer (all data)": "all_combined___RNA_vs_control", "Infer (fitness view)": "CRISPR_fitness_screens_only"}
METHODS = ("knn", "logistic", "trees")
#: scored next to the methods, never chosen: the library-selection leak of the targeted screens
CHECKS = ("trees_targeted",)
SHUFFLE_SEEDS = (0, 1, 2)
STAGES = ("matrix", "pairs", "edges", "classify", "dated", "attrib")
POSITIVE_SETS = ("CORUM, copied by orthology", "KEGG same pathway")
ALL_POSITIVE = ("CORUM, copied by orthology", "KEGG same pathway", "STRING, measured in Toxoplasma",
                "crosslink (XL-MS, measured)", "IP-MS bait-prey", "same hyperLOPIT niche")


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def safe(s):
    return "".join(ch if ch.isalnum() else "_" for ch in s)


# ============================================================================================ matrix
def stage_matrix(out):
    nodes = pd.read_parquet(os.path.join(RELEASE, "nodes.parquet"))
    X, meta = FI.tg_matrix(nodes)
    pfn = pd.read_parquet(os.path.join(RELEASE, "pf_nodes.parquet"))
    pg = pd.read_csv(os.path.join(RELEASE, "deposit_plasmogem_phenotypes.tsv"), sep="\t")
    mapping = FI.berghei_to_falciparum(ORTHOMCL)
    Y, pmeta = FI.pf_matrix(pfn, pg, mapping)
    # The mapping's check: the source consortium's own pairing (pb_transferred_growth_rate, already on the
    # falciparum table) against the blood-stage value carried over our 1:1 orthologues.
    chk = pd.DataFrame({"own": pd.to_numeric(pfn["pb_transferred_growth_rate"], errors="coerce").to_numpy(),
                        "ours": Y.get("pgem_blood_value", pd.Series(np.nan, index=Y.index)).to_numpy()}).dropna()
    X.to_parquet(os.path.join(out, "tg_matrix.parquet"))
    Y.to_parquet(os.path.join(out, "pf_matrix.parquet"))
    pd.concat([meta, pmeta]).to_csv(os.path.join(out, "conditions.tsv"), sep="\t", index=False)
    cov = {"Tg": FI.coverage(X[[c for c in X.columns]], meta), "Pf": FI.coverage(Y, pmeta),
           "pb_to_pf_one_to_one_orthologues": len(mapping),
           "plasmogem_genes_mapped": int(pg["gene_id"].astype(str).isin(mapping).sum()),
           "plasmogem_genes": int(len(pg)),
           "mapping_check_spearman_vs_source_pairing": float(chk.corr(method="spearman").iloc[0, 1]) if len(chk) > 10 else None,
           "mapping_check_genes": int(len(chk))}
    json.dump(cov, open(os.path.join(out, "coverage.json"), "w"), indent=1)
    log(json.dumps(cov, indent=1))


def load_matrix(out):
    X = pd.read_parquet(os.path.join(out, "tg_matrix.parquet"))
    meta = pd.read_csv(os.path.join(out, "conditions.tsv"), sep="\t")
    return X, meta


# ============================================================================================ pairs
def known_pairs(nodes, E):
    idx = {g: i for i, g in enumerate(nodes["gene_id"].astype(str))}
    P = IB.pair_sets(idx)
    g = np.load(os.path.join(RELEASE, "graph.npz"), allow_pickle=True)
    ip = np.r_[np.c_[g["ip_ms__a"], g["ip_ms__b"]], np.c_[g["pulldown_reprocessed__a"], g["pulldown_reprocessed__b"]]]
    P["IP-MS bait-prey"] = np.unique(np.sort(ip.astype(int), axis=1), axis=0)
    P["KEGG same pathway"] = FI.pairs_from_labels(np.asarray(E["labels"]["KEGG pathway (copied by orthology)"][0], object))
    niche = np.asarray(E["labels"]["hyperLOPIT niche"][0], object)
    P["same hyperLOPIT niche"] = FI.pairs_from_labels(niche)
    P["NEGATIVE: different hyperLOPIT niche"] = FI.pairs_across_labels(niche, 20000)
    return P


def profiles(X, cols, rows):
    Z = FI.robust_scale(X[list(cols)]).to_numpy(float)[rows]
    return FI.impute(Z)


def stage_pairs(out):
    X, _meta = load_matrix(out)
    nodes = pd.read_parquet(os.path.join(RELEASE, "nodes.parquet"))
    E = pickle.load(open(E22, "rb"))
    core = FI.core_columns(X)
    v1 = list(FI.V1_COLUMNS)
    g1 = np.isfinite(X[v1].to_numpy(float)).all(axis=1)          # v1 as built: complete rows only
    g2 = FI.profile_genes(X, core)
    rows = np.flatnonzero(g1 & g2)                                   # one gene universe for both
    log(f"pairs: v1 {g1.sum()} genes / {len(v1)} conditions; v2 {g2.sum()} genes / {len(core)} conditions; "
        f"common universe {len(rows)}")
    P = {k: FI.restrict(v, rows) for k, v in known_pairs(nodes, E).items()}
    tabs = []
    for version, cols in (("v1 (7 screens)", v1), ("v2 (all genome-wide screens)", core)):
        Z = profiles(X, cols, rows)
        for m in FI.methods_for(len(cols)):
            C = FI.correlation(FI.normalise(Z, m))
            t = FI.pair_benchmark(C, P, n_shuffle=10, neg_ratio=100)
            t.insert(0, "normalisation", m)
            t.insert(0, "version", version)
            t["conditions"] = len(cols)
            t["genes"] = len(rows)
            tabs.append(t)
            folds = {r["pair_set"][:22]: round(float(r.get("fold_above_0.01", np.nan)), 2) for _, r in t.iterrows()}
            log(f"  {version} {m}: fold over shuffled at top 1 %: {folds}")
    T = pd.concat(tabs, ignore_index=True)
    T.to_csv(os.path.join(out, "pairs.tsv"), sep="\t", index=False)
    choice = {}
    for version in T["version"].unique():
        choice[version] = FI.choose_normalisation(T[T["version"] == version], POSITIVE_SETS)
    best = {v: T[(T["version"] == v) & (T["normalisation"] == choice[v])] for v in choice}
    score = {v: float(np.mean(np.log2(b[b["pair_set"].isin(POSITIVE_SETS)]["fold_above_0.01"]))) for v, b in best.items()}
    json.dump({"core_conditions": core, "v1_conditions": v1, "common_genes": int(len(rows)),
               "chosen": choice, "mean_log2_fold_top1pct_complex_pathway": score,
               "v2_beats_v1": bool(score["v2 (all genome-wide screens)"] > score["v1 (7 screens)"]),
               "rule": "normalisation with the highest mean log2 fold over shuffled genes at the top 1 % of pairs, "
                       "over CORUM (copied by orthology) and KEGG same-pathway pairs"},
              open(os.path.join(out, "pairs_choice.json"), "w"), indent=1)
    log(f"pairs: chosen {choice}; scores {score}")
    # Pf: the same scoring on the falciparum matrix (few, mostly orthology-carried conditions)
    Y = pd.read_parquet(os.path.join(out, "pf_matrix.parquet"))
    pcore = FI.core_columns(Y, cover=0.2)
    prow = np.flatnonzero(FI.profile_genes(Y, pcore))
    pfn = pd.read_parquet(os.path.join(RELEASE, "pf_nodes.parquet"))
    pg = np.load(os.path.join(RELEASE, "pf_graph.npz"), allow_pickle=True)
    phys = np.r_[np.c_[pg["xlms__a"], pg["xlms__b"]], np.c_[pg["ip_ms__a"], pg["ip_ms__b"]]].astype(int)
    loc = pfn["lopit_pf_location"].astype(object).where(pfn["lopit_pf_location"].notna()).to_numpy(object)
    PP = {"Pf crosslink + IP-MS": np.unique(np.sort(phys, axis=1), axis=0),
          "Pf same hyperLOPIT location": FI.pairs_from_labels(loc),
          "NEGATIVE: Pf different hyperLOPIT location": FI.pairs_across_labels(loc, 20000)}
    PP = {k: FI.restrict(v, prow) for k, v in PP.items()}
    Zp = profiles(Y, pcore, prow)
    ptabs = []
    for m in FI.methods_for(len(pcore)):
        t = FI.pair_benchmark(FI.correlation(FI.normalise(Zp, m)), PP, n_shuffle=10)
        t.insert(0, "normalisation", m)
        t["conditions"] = len(pcore)
        t["genes"] = len(prow)
        ptabs.append(t)
    pd.concat(ptabs).to_csv(os.path.join(out, "pairs_pf.tsv"), sep="\t", index=False)


# ============================================================================================ edges
def stage_edges(out):
    X, _ = load_matrix(out)
    nodes = pd.read_parquet(os.path.join(RELEASE, "nodes.parquet"))
    E = pickle.load(open(E22, "rb"))
    ch = json.load(open(os.path.join(out, "pairs_choice.json")))
    T = pd.read_csv(os.path.join(out, "pairs.tsv"), sep="\t")
    norm = ch["chosen"]["v2 (all genome-wide screens)"]
    core = ch["core_conditions"]
    rows = np.flatnonzero(FI.profile_genes(X, core))                 # the layer covers every gene with a profile
    C = FI.correlation(FI.normalise(profiles(X, core, rows), norm))
    t = T[(T["version"] == "v2 (all genome-wide screens)") & (T["normalisation"] == norm)
          & T["pair_set"].isin(POSITIVE_SETS)]
    qs = [0.001, 0.01, 0.05]
    q = max(qs, key=lambda q: float(np.mean(np.log2(t[f"fold_above_{q:g}"]))))
    thr = float(np.quantile(C[np.triu_indices(len(C), 1)], 1 - q))
    a, b, w = FI.cofitness_edges(C, rows, thr, kmax=25)
    np.savez(os.path.join(out, "cofitness_v2_edges.npz"), a=a, b=b, w=w)
    g = np.load(os.path.join(RELEASE, "graph.npz"), allow_pickle=True)
    v1 = (g["cofitness__a"], g["cofitness__b"])
    n = len(nodes)
    targets = {"compartment (compartment_best)": nodes["compartment_best"].astype(str).str.strip().str.lower().to_numpy(object)}
    for lab in ("complex (CORUM human, copied by orthology)", "KEGG pathway (copied by orthology)", "hyperLOPIT niche"):
        targets[lab] = np.asarray(E["labels"][lab][0], object)
    rows_out = []
    for tname, labels in targets.items():
        known = pd.notna(labels) & ~pd.Series(labels).astype(str).str.lower().isin(["unassigned", "nan", "", "none"]).to_numpy()
        for layer, (la, lb) in (("cofitness v1 (shipped)", v1), ("cofitness v2", (a, b))):
            r = EL.recover_lift(la, lb, labels, known, n)
            rows_out.append({"label": tname, "layer": layer, **r})
    W = pd.DataFrame(rows_out)
    W.to_csv(os.path.join(out, "layer_worth.tsv"), sep="\t", index=False)
    json.dump({"normalisation": norm, "threshold_quantile": q, "threshold_r": thr, "kmax": 25,
               "edges": int(len(a)), "genes_with_profile": int(len(rows)), "conditions": core},
              open(os.path.join(out, "edges.json"), "w"), indent=1)
    log(W.to_string())


# ============================================================================================ classify
def features(X, meta, rows_mask, drop_datasets=(), norm="raw", core=None):
    """The three feature sets over every node-table row (genes without a profile: NaN)."""
    cond = meta[meta["role"] == "condition"].set_index("condition")
    usable = [c for c in X.columns if np.isfinite(X[c]).sum() >= FI.MIN_CONDITION_GENES
              and cond.loc[c, "dataset"] not in drop_datasets]
    core = [c for c in (core or FI.core_columns(X)) if c in usable]
    S = FI.robust_scale(X[usable])
    n = len(X)
    rows = np.flatnonzero(rows_mask)
    scaled = np.full((n, len(core)), np.nan)
    scaled[rows] = FI.impute(S[core].to_numpy(float)[rows])
    corrected = np.full((n, len(core)), np.nan)
    corrected[rows] = FI.normalise(scaled[rows], norm)
    targeted = S.to_numpy(float).copy()
    targeted[~rows_mask] = np.nan
    allc = S[core].to_numpy(float).copy()
    allc[~rows_mask] = np.nan
    return {"corrected": corrected, "scaled": scaled, "all": allc, "targeted": targeted}, core, usable


def infer_predictions(label, ids):
    """{Infer arm: (test row indices, classes, P)} from the E26 benchmark run (same E22 inputs and split)."""
    out = {}
    for arm, cfg in INFER_CFG.items():
        p = os.path.join(E26, f"{cfg}_{safe(label)}_real_0.pkl")
        if os.path.exists(p):
            d = pickle.load(open(p, "rb"))
            out[arm] = (np.asarray(d["test_idx"]), list(d["classes"]), d["res"]["stack_all"][1])
    return out


def run_label(out, label, X, meta, E, norm, core, fam, fin, folds):
    path = os.path.join(out, "classify", safe(label) + ".pkl")
    if os.path.exists(path):
        return pickle.load(open(path, "rb"))
    y_all, kind = E["labels"][label]
    y_all = np.asarray(y_all, object)
    prof = FI.profile_genes(X, core)
    drop = FI.label_sources(label)
    F, core_used, usable = features(X, meta, prof, drop, norm, core)
    lab = pd.notna(y_all) & prof
    train, test = lab & ~fin, lab & fin
    classes = [c for c in pd.unique(y_all[train]) if (y_all[train] == c).sum() >= 5]
    if kind == "binary":
        pos = "host-facing" if "host-facing" in classes else sorted(classes)[-1]
        classes = [c for c in classes if c != pos] + [pos]
    else:
        classes = sorted(map(str, classes))
    keep = np.isin(y_all, classes)
    train, test = train & keep, test & keep
    infer = infer_predictions(label, E["ids"])
    # One test set for every method: held-out genes with a profile that Infer also scored.
    common = test.copy()
    for arm, (ti, _cl, _P) in infer.items():
        m = np.zeros(len(y_all), bool)
        m[ti] = True
        common &= m
    res = {"label": label, "kind": kind, "classes": classes, "evidence": FI.label_evidence(label),
           "excluded_datasets": drop, "n_train": int(train.sum()), "n_test": int(common.sum()),
           "conditions_core": core_used, "conditions_all": usable, "methods": {}, "floor": {}}
    tr_idx, te_idx = np.flatnonzero(train), np.flatnonzero(common)
    # logistic C chosen on development out-of-fold AUPRC
    best_c, best_v = 0.1, -1
    for Cv in (0.01, 0.1, 1.0):
        oof, _ = FI.oof_and_test("logistic", F, y_all, train, common, folds, classes, C=Cv)
        ok = ~np.isnan(oof).any(axis=1)
        v = FI.macro_auprc(oof[ok], y_all[tr_idx][ok], classes, kind)[0]
        if np.isfinite(v) and v > best_v:
            best_c, best_v = Cv, v
    res["logistic_C"] = best_c
    for m in METHODS + CHECKS:
        kw = {"C": best_c} if m == "logistic" else {}
        oof, P = FI.oof_and_test(m, F, y_all, train, common, folds, classes, **kw)
        ev = FI.evaluate(P, oof, y_all, tr_idx, te_idx, classes, kind)
        ok = ~np.isnan(oof).any(axis=1)
        ev["family_cv_auprc"] = FI.macro_auprc(oof[ok], y_all[tr_idx][ok], classes, kind)[0]
        ev["ci"] = FI.bootstrap_auprc(P, y_all[te_idx], classes, kind, fam[te_idx])
        ev["P"] = P
        res["methods"][m] = ev
        floors = []
        for s in SHUFFLE_SEEDS:
            ys = y_all.copy()
            ys[tr_idx] = np.random.default_rng(1000 + s).permutation(ys[tr_idx])
            _oof, Ps = FI.oof_and_test(m, F, ys, train, common, folds, classes, **kw) if m == "knn" else \
                (None, FI.classify(m, F, ys, train, common, classes, **kw))
            floors.append(FI.macro_auprc(Ps, y_all[te_idx], classes, kind)[0])
        res["floor"][m] = floors
        log(f"  {label} | {m}: AUPRC {ev['auprc']:.3f} (CI {ev['ci'][0]:.3f}-{ev['ci'][1]:.3f}); "
            f"floor {np.nanmean(floors):.3f}; prevalence {ev['prevalence']:.3f}")
    for arm, (ti, cl, P) in infer.items():
        pos = {g: i for i, g in enumerate(ti)}
        Pm = np.zeros((len(te_idx), len(classes)))
        for j, c in enumerate(classes):
            if c in cl:
                Pm[:, j] = P[[pos[i] for i in te_idx], cl.index(c)]
        au = FI.macro_auprc(Pm, y_all[te_idx], classes, kind)[0]
        res["methods"][arm] = {"auprc": au, "ci": FI.bootstrap_auprc(Pm, y_all[te_idx], classes, kind, fam[te_idx]),
                               "P": Pm}
        log(f"  {label} | {arm}: AUPRC {au:.3f}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pickle.dump(res, open(path, "wb"))
    return res


def stage_classify(out):
    X, meta = load_matrix(out)
    E = pickle.load(open(E22, "rb"))
    ch = json.load(open(os.path.join(out, "pairs_choice.json")))
    norm = ch["chosen"]["v2 (all genome-wide screens)"]
    core = ch["core_conditions"]
    fam, fin = np.asarray(E["fam"]), np.asarray(E["fin"], bool)
    folds = IB.family_folds(fam, 5, 0)
    rows, bins = [], []
    for label in E["labels"]:
        r = run_label(out, label, X, meta, E, norm, core, fam, fin, folds)
        for m, ev in r["methods"].items():
            fl = r["floor"].get(m)
            rows.append({"label": label, "evidence": r["evidence"], "kind": r["kind"], "method": m,
                         "n_train": r["n_train"], "n_test": r["n_test"], "classes": len(r["classes"]),
                         "auprc": ev["auprc"], "ci_low": ev["ci"][0], "ci_high": ev["ci"][1],
                         "prevalence": ev.get("prevalence", np.nan), "family_cv_auprc": ev.get("family_cv_auprc", np.nan),
                         "ece": ev.get("ece", np.nan), "floor_mean": float(np.nanmean(fl)) if fl else np.nan,
                         "floor_max": float(np.nanmax(fl)) if fl else np.nan,
                         "above_floor": FI.above_floor(ev["auprc"], fl, ev["ci"][0]) if fl else None,
                         "excluded_datasets": ";".join(r["excluded_datasets"])})
            for b in ev.get("bins", []):
                bins.append({"label": label, "method": m, **b})
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "classify.tsv"), sep="\t", index=False)
    pd.DataFrame(bins).to_csv(os.path.join(out, "certainty_bins.tsv"), sep="\t", index=False)
    log(T[["label", "method", "auprc", "floor_mean", "prevalence", "above_floor"]].to_string())


# ============================================================================================ dated forward
def stage_dated(out):
    sys.path.insert(0, os.path.join(ROOT, "scripts", "infer_bench"))
    import e21_dated_forward as E21S  # the windows and labels of E21, not re-implemented
    X, meta = load_matrix(out)
    D = pickle.load(open(os.path.join(E21, "inputs.pkl"), "rb"))
    ch = json.load(open(os.path.join(out, "pairs_choice.json")))
    norm, core = ch["chosen"]["v2 (all genome-wide screens)"], ch["core_conditions"]
    X = X.reindex(D["ids"])
    cond = meta[meta["role"] == "condition"].copy()
    pm = sorted({str(p).split(".")[0] for p in cond["pmid"].dropna()})
    years = E21S.pubmed_years(pm, os.path.join(out, "pubmed_years.json"))
    cond["year"] = cond["pmid"].map(lambda p: years.get(str(p).split(".")[0]) if pd.notna(p) else None)
    f = E21S.findings()
    fam = np.asarray(D["fam"])
    folds = IB.family_folds(fam, 5, 0)
    rows = []
    for Y in E21S.WINDOWS:
        # every column whose dataset was published in or after the window (or has no date) is removed
        late = set(cond.loc[cond["year"].isna() | (cond["year"].astype(float) >= Y), "dataset"])
        labels = E21S.class_labels(f, D["ids"], Y)
        prof = FI.profile_genes(X, [c for c in core if cond.set_index("condition").loc[c, "dataset"] not in late])
        F, core_used, usable = features(X, meta, prof, tuple(late), norm, core)
        for cname, (y, train, test, kind) in labels.items():
            y = np.asarray(y, object)
            ip = os.path.join(E21, safe(f"forward from {Y}_{cname}") + ".pkl")
            d = pickle.load(open(ip, "rb")) if os.path.exists(ip) else None
            classes = list(d["classes"]) if d else sorted(pd.unique(y[train & pd.notna(y)]))
            tr = train & prof & np.isin(y, classes)
            te = test & prof & np.isin(y, classes)
            if d is not None:
                m = np.zeros(len(y), bool)
                m[d["te"]] = True
                te &= m
            if te.sum() < 5 or tr.sum() < 10:
                continue
            te_idx = np.flatnonzero(te)
            for meth in METHODS:
                P = FI.classify(meth, F, y, tr, te, classes)
                ys = y.copy()
                ys[np.flatnonzero(tr)] = np.random.default_rng(7).permutation(ys[np.flatnonzero(tr)])
                Ps = FI.classify(meth, F, ys, tr, te, classes)
                rows.append({"window": Y, "class": cname, "method": meth, "train": int(tr.sum()), "test": int(te.sum()),
                             "conditions": len(usable), "removed_datasets": len(late),
                             "auprc": FI.macro_auprc(P, y[te_idx], classes, kind)[0],
                             "floor": FI.macro_auprc(Ps, y[te_idx], classes, kind)[0],
                             "prevalence": FI.macro_auprc(P, y[te_idx], classes, kind)[1]})
            if d is not None:
                pos = {g: i for i, g in enumerate(d["te"])}
                Pi = d["res"]["stack_all"][1][[pos[i] for i in te_idx]]
                rows.append({"window": Y, "class": cname, "method": "Infer (all data)", "train": int(tr.sum()),
                             "test": int(te.sum()), "auprc": FI.macro_auprc(Pi, y[te_idx], classes, kind)[0]})
            log(f"dated {Y} {cname}: train {tr.sum()} test {te.sum()}")
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "dated_forward.tsv"), sep="\t", index=False)
    log(T.to_string())


# ============================================================================================ attribution
def stage_attrib(out):
    X, meta = load_matrix(out)
    E = pickle.load(open(E22, "rb"))
    ch = json.load(open(os.path.join(out, "pairs_choice.json")))
    norm, core = ch["chosen"]["v2 (all genome-wide screens)"], ch["core_conditions"]
    T = pd.read_csv(os.path.join(out, "classify.tsv"), sep="\t")
    fin = np.asarray(E["fin"], bool)
    tabs = []
    for label in E["labels"]:
        r = pickle.load(open(os.path.join(out, "classify", safe(label) + ".pkl"), "rb"))
        y = np.asarray(E["labels"][label][0], object)
        prof = FI.profile_genes(X, core)
        F, core_used, usable = features(X, meta, prof, r["excluded_datasets"], norm, core)
        lab = pd.notna(y) & prof & np.isin(y, r["classes"])
        train, test = lab & ~fin, lab & fin
        for m, cols in (("logistic", core_used), ("trees", core_used)):
            kw = {"C": r["logistic_C"]} if m == "logistic" else {}
            t = FI.permutation_importance(m, F, y, train, test, r["classes"], r["kind"], cols, **kw)
            t.insert(0, "method", m)
            t.insert(0, "label", label)
            t["above_floor"] = bool(T[(T["label"] == label) & (T["method"] == m)]["above_floor"].iloc[0])
            tabs.append(t)
        log(f"attrib {label}")
    A = pd.concat(tabs, ignore_index=True)
    ds = meta.set_index("condition")["dataset"]
    A["dataset"] = A["condition"].map(ds)
    A.to_csv(os.path.join(out, "attribution.tsv"), sep="\t", index=False)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default=",".join(STAGES))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    stages = a.stages.split(",")
    unknown = set(stages) - set(STAGES)
    if unknown:
        raise SystemExit(f"unknown stages {sorted(unknown)}")
    for s in STAGES:
        if s not in stages:
            continue
        mark = os.path.join(a.out, f"{s}.DONE")
        if os.path.exists(mark):
            log(f"{s}: done already")
            continue
        log(f"=== {s}")
        globals()[f"stage_{s}"](a.out)
        open(mark, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    if all(os.path.exists(os.path.join(a.out, f"{s}.DONE")) for s in STAGES):
        open(os.path.join(a.out, "ALL.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
