"""Data for paper figure 6: pathways expanded genome-wide and tracked across RNA-seq conditions.

Every number comes from ParaScape package functions (parascape.pathway_atlas, methods.label_transfer,
expression_views, cluster_all.block); this script only wires inputs to them and writes files.

Stages (each resumable, each writes <stage>.DONE in --out):
  inputs    snapshot RNA-seq runs -> QC -> condition means -> contrasts against the curated study controls
            (expression_views); main effects of the factorial drug study (pathway_atlas.factorial_effects);
            release RNA-seq representations for the leave-study-out rebuilds (checked equal to the clustering's)
  expand    methods.label_transfer of the ten pathways + "other function" on the clustering's views and
            embedding (cluster_fig_v14) -> known / added members, held-out precision, cluster support
  lso       the same label transfer with the RNA-seq columns of one fold of studies left out and no embedding
            (one fold per call: --fold F; resumable per fold)
  atlas     pathway scores per contrast for known and added members against expression-matched random sets
  validate  tracking (known vs added, leave-study-out) and the expected perturbations
  novelty   added members against the ToxoDB annotation (separate, cheap; re-run when the package classifier
            changes)

    PARASCAPE_DECISIONS=... python -I fig6_compute.py --out DIR --stages inputs,expand,lso,atlas,validate
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import re
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import pathway_atlas as PA  # noqa: E402

SNAP = os.environ.get("PARASCAPE_SNAPSHOT", "/nas_mnt/carruthers/Einar/parascape_omics/app_snapshots/current")
REL = os.environ.get("PARASCAPE_BENCH_RELEASE", "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0")
DECISIONS = os.environ.get("PARASCAPE_DECISIONS",
                           "/media/carruthers/mnt2/parascape/controls_curation/contrast_reference_decisions_curated.tsv")
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/cluster_result.pkl"
E22 = "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run/inputs.pkl"
RUNS_ANNOTATED = "/media/carruthers/mnt2/parascape/confounders_fig_prov/data/runs_annotated.csv"
DATA = os.path.join(ROOT, "parascape", "data")
K_FOLDS = 5
NULL_DRAWS = 10_000                     # P floor below the threshold of a call (tests/test_null_resolution.py)
LSO_NULL_DRAWS = 10_000
#: studies holding the expected perturbations (dealt to different folds)
TEST_STUDIES = ("PRJEB95133", "PRJNA1111515", "GSE280122", "GSE158231", "GSE132248", "GSE223819", "GSE200962",
                "GSE245775", "GSE243207")


def stamp(out, stage):
    open(os.path.join(out, f"{stage}.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))


def done(out, stage):
    return os.path.exists(os.path.join(out, f"{stage}.DONE"))


def load_cluster():
    d = pickle.load(open(V14, "rb"))
    return d["res"], np.asarray(d["ids"], object)


def labels(ids):
    """(training labels, seed table, other-function mask) in node order."""
    seeds = PA.seed_members()
    idt = pd.read_csv(os.path.join(DATA, "toxodb_identity.tsv"), sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    d = os.path.join(DATA, "interaction_labels")
    link = pd.read_csv(os.path.join(d, "kegg_link_pathway_tgo.tsv"), sep="\t", header=None, names=["ncbi", "path"])
    m = pd.read_csv(os.path.join(d, "kegg_ncbi_to_tgme49.tsv"), sep="\t", dtype=str)
    link["ncbi"] = link["ncbi"].str.replace("tgo:", "", regex=False)
    kegg = set(link.merge(m, left_on="ncbi", right_on="ncbi_gene")["gene_id"].dropna())
    names = pd.Series(ids).map(idt["gene_name"]).to_numpy(object)
    prods = pd.Series(ids).map(idt["product"]).to_numpy(object)
    other = PA.other_function(ids, names, prods, kegg, set(seeds["gene_id"]))
    return PA.training_labels(ids, seeds, other), seeds, other


def families(ids):
    D = pickle.load(open(E22, "rb"))
    fmap = dict(zip(D["ids"], D["fam"]))
    return np.array([fmap.get(g, g) for g in ids], object)


# ============================================================================================ inputs
def stage_inputs(out, log):
    from parascape import confounders as CF
    from parascape import expression_views as EV
    dec = EV._read(DECISIONS)
    # ---- the atlas: snapshot
    M, R = EV.load_runs(SNAP, log=log)
    R = EV.qc(M, R)
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond)
    keep = gf.index[gf["keep"]]
    ctl = EV.control_columns(cond, dec, EV._read(os.path.join(SNAP, "sample_design.tsv")))
    rows, cols = [], []
    for s, controls in ctl.items():
        for c in cond.index[cond["study"] == s]:
            if c in controls:
                continue
            ref = EV.matched_control(c, controls, cond)
            cols.append((C.loc[keep, c] - C.loc[keep, ref].mean(axis=1)).rename(c))
            rows.append({"column": c, "study": s, "condition": cond.loc[c, "condition"], "kind": "vs control",
                         "control": ";".join(cond.loc[ref, "condition"].astype(str)), "runs": int(cond.loc[c, "runs"])})
    # ---- factorial drug study: main effects on the passing runs
    fs = PA.FACTORIAL["study"]
    runs = R.index[R["pass"] & (R["study"] == fs)]
    dz = pd.DataFrame(index=runs, columns=list(PA.FACTORIAL["letters"]), dtype=float)
    for r in runs:
        d1 = PA.parse_letter_design([R.loc[r, "condition"]])
        if len(d1):
            dz.loc[r] = d1.iloc[0].to_numpy()
    dz = dz.dropna().astype(int)
    coef, se = PA.factorial_effects(M.loc[keep, list(dz.index)], dz)
    json.dump({"runs": int(len(dz)), "per_factor_present": dz.sum().to_dict(),
               "all_absent_runs": int((dz.sum(axis=1) == 0).sum())}, open(os.path.join(out, "factorial.json"), "w"))
    for L_, name in PA.FACTORIAL["names"].items():
        c = f"{fs}|{name} (main effect)"
        cols.append(coef[L_].rename(c))
        rows.append({"column": c, "study": fs, "condition": name, "kind": "main effect", "control": "factorial",
                     "runs": int(dz[L_].sum())})
    se.to_parquet(os.path.join(out, "factorial_se.parquet"))
    L = pd.concat(cols, axis=1).astype(np.float32)
    T = pd.DataFrame(rows).set_index("column")
    ann = pd.read_csv(RUNS_ANNOTATED).set_index("run")
    ca = CF.condition_annotation(ann, R, cond)
    T["life_stage"] = [ca["life_stage"].get(c) if c in ca.index else np.nan for c in T.index]
    T.loc[T["kind"] == "main effect", "life_stage"] = "tachyzoite"
    cat = catalogue_flags()
    T["group"] = [PA.contrast_group(s, c, ls, cat.get(s)) for s, c, ls in zip(T["study"], T["condition"],
                                                                                T["life_stage"])]
    L.to_parquet(os.path.join(out, "contrasts.parquet"))
    T.to_csv(os.path.join(out, "contrast_table.csv"))
    pd.DataFrame({"mean_log2_tpm": C.loc[keep].mean(axis=1)}).to_csv(os.path.join(out, "expression.csv"))
    log(f"atlas: {L.shape[1]} contrasts over {L.shape[0]} genes, {T['study'].nunique()} studies; "
        f"groups {T['group'].value_counts().to_dict()}")
    del M, C
    # ---- the release representations the clustering used (for the leave-study-out rebuilds)
    rna = os.path.join(REL, "rnaseq")
    M, R = EV.load_runs(rna, log=log)
    R = EV.qc(M, R)
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond)
    ctl = EV.control_columns(cond, dec, EV._read(os.path.join(rna, "sample_design.tsv")))
    reps = EV.representations(M, R, C, cond, gf.index[gf["keep"]], ctl)
    res, ids = load_cluster()
    from parascape import cluster_all as CA
    check = {}
    for key, view in (("b", "rna_centred"), ("c", "rna_contrasts")):
        frame, scale = reps[key]
        frame.astype(np.float32).to_parquet(os.path.join(out, f"release_rep_{key}.parquet"))
        np.save(os.path.join(out, f"release_rep_{key}_scale.npy"), np.asarray(scale, float))
        ev = EV.as_view(frame, scale, ids)
        B = CA.block(ev.X, extra=False, scale=ev.scale)
        A = np.asarray(res.blocks[view])
        same = A.shape == B.shape and np.allclose(np.nan_to_num(A), np.nan_to_num(B), atol=1e-4)
        check[view] = {"columns": int(B.shape[1]), "clustering_columns": int(A.shape[1]), "identical": bool(same)}
    json.dump(check, open(os.path.join(out, "release_rep_check.json"), "w"), indent=1)
    log(f"release representations vs clustering blocks: {check}")
    stamp(out, "inputs")


def catalogue_flags() -> dict:
    c = pd.read_csv(os.path.join(DATA, "omics_catalogue.tsv"), sep="\t")
    d = pd.read_csv(os.path.join(SNAP, "sample_design.tsv"), sep="\t", low_memory=False,
                    usecols=["study", "study_accession", "secondary_study_accession", "project"])
    alias = {}
    for _, r in d.drop_duplicates("study").iterrows():
        for k in (r["study"], r["study_accession"], r["secondary_study_accession"], r["project"]):
            alias[str(k)] = r["study"]
    c["snap"] = c["accession"].astype(str).map(alias)
    c = c.dropna(subset=["snap"]).drop_duplicates("snap").set_index("snap")
    flags = ["drug or compound", "stage or differentiation", "gene perturbation"]
    return {s: {f: bool(r[f]) for f in flags} | {"title": r["title"]} for s, r in c.iterrows()}


# ============================================================================================ expand
def transfer(blocks, y, fam, embedding=None, rows=None):
    from parascape import methods as ME
    return ME.label_transfer(blocks, y, fam, embedding=embedding, rows=rows, seed=0)


def save_transfer(T, ids, path):
    P = pd.DataFrame(np.asarray(T["proba"], np.float32), columns=[str(c) for c in T["classes"]])
    P.insert(0, "gene_id", ids)
    P["predicted"] = np.asarray(T["predicted"], object).astype(str)
    P["confidence"] = np.asarray(T["confidence"], float)
    P["oof"] = np.asarray(T["oof_mask"], bool)
    P.to_parquet(path, index=False)


def read_transfer(path):
    P = pd.read_parquet(path)
    classes = [c for c in P.columns if c not in ("gene_id", "predicted", "confidence", "oof")]
    return {"classes": classes, "proba": P[classes].to_numpy(float), "predicted": P["predicted"].to_numpy(object),
            "confidence": P["confidence"].to_numpy(float), "oof_mask": P["oof"].to_numpy(bool)}


def stage_expand(out, log):
    res, ids = load_cluster()
    y, seeds, other = labels(ids)
    fam = families(ids)
    log(f"training: {pd.Series(y).value_counts().to_dict()}")
    path = os.path.join(out, "transfer_main.parquet")
    if not os.path.exists(path):
        t0 = time.time()
        save_transfer(transfer(res.blocks, y, fam, res.embedding, res.rows), ids, path)
        log(f"label transfer {time.time() - t0:.0f}s")
    T = read_transfer(path)
    E = PA.expand(T, ids, y, res.partition)
    E.to_csv(os.path.join(out, "members_main.csv"), index=False)
    PA.held_out_precision(T, y, thresholds=(0.3, 0.5, 0.7, 0.8, 0.9)).to_csv(
        os.path.join(out, "held_out_precision.csv"), index=False)
    log(E.groupby(["pathway", "status"]).size().unstack(fill_value=0).to_string())
    stamp(out, "expand")


def fold_map(out):
    T = pd.read_csv(os.path.join(out, "contrast_table.csv"), index_col=0)
    import pyarrow.parquet as pq
    rel_cols = pq.read_schema(os.path.join(out, "release_rep_b.parquet")).names
    studies = set(T["study"]) | {c.split("|", 1)[0] for c in rel_cols if "|" in c}
    return PA.study_folds(studies, K_FOLDS, seed=0, spread=TEST_STUDIES)


def stage_lso(out, log, fold):
    path = os.path.join(out, f"transfer_lso_{fold}.parquet")
    if os.path.exists(path):
        log(f"fold {fold}: done already")
        return
    from parascape import cluster_all as CA
    from parascape import expression_views as EV
    res, ids = load_cluster()
    y, _s, _o = labels(ids)
    fam = families(ids)
    fm = fold_map(out)
    leave = {s for s, f in fm.items() if f == fold}
    blocks = dict(res.blocks)
    for key, view in (("b", "rna_centred"), ("c", "rna_contrasts")):
        frame = pd.read_parquet(os.path.join(out, f"release_rep_{key}.parquet"))
        scale = np.load(os.path.join(out, f"release_rep_{key}_scale.npy"))
        f2, s2 = PA.drop_studies(frame, scale, leave)
        ev = EV.as_view(f2, s2, ids)
        blocks[view] = CA.block(ev.X, extra=False, scale=ev.scale)
        log(f"fold {fold}: {view} {frame.shape[1]} -> {f2.shape[1]} columns")
    t0 = time.time()
    T = transfer(blocks, y, fam)
    save_transfer(T, ids, path)
    json.dump(sorted(leave), open(os.path.join(out, f"lso_{fold}_studies.json"), "w"))
    log(f"fold {fold}: {len(leave)} studies left out, label transfer {time.time() - t0:.0f}s")


# ============================================================================================ atlas
def atlas_inputs(out):
    L = pd.read_parquet(os.path.join(out, "contrasts.parquet"))
    T = pd.read_csv(os.path.join(out, "contrast_table.csv"), index_col=0).loc[L.columns]
    expr = pd.read_csv(os.path.join(out, "expression.csv"), index_col=0)["mean_log2_tpm"].reindex(L.index)
    return L, T, expr


def stage_atlas(out, log):
    L, T, expr = atlas_inputs(out)
    cat = catalogue_flags()
    T["group"] = [PA.contrast_group(s, c, ls, cat.get(s)) for s, c, ls in zip(T["study"], T["condition"],
                                                                                T["life_stage"])]
    T["title"] = [cat.get(s, {}).get("title") for s in T["study"]]
    T.to_csv(os.path.join(out, "contrast_table.csv"))
    X = PA.expected_perturbations(T)
    X.to_csv(os.path.join(out, "expected_perturbations.csv"), index=False)
    log(f"groups {T['group'].value_counts().to_dict()}; expected perturbation contrasts {len(X)} "
        f"({X.groupby('pathway').size().to_dict()})")
    E = pd.read_csv(os.path.join(out, "members_main.csv"))
    gpos = {g: i for i, g in enumerate(L.index)}
    Lv = L.to_numpy(float)
    rows = []
    for p in PA.PATHWAYS:
        allm = [gpos[g] for g in E.loc[E["pathway"] == p, "gene_id"] if g in gpos]
        for status in ("known", "added"):
            idx = [gpos[g] for g in E.loc[(E["pathway"] == p) & (E["status"] == status), "gene_id"] if g in gpos]
            if len(idx) < 2:
                continue
            null = PA.matched_null(expr.to_numpy(float), idx, draws=NULL_DRAWS, seed=0, exclude=allm)
            S = PA.set_scores(Lv, idx, null)
            S.insert(0, "contrast", L.columns)
            S.insert(1, "pathway", p)
            S.insert(2, "set", status)
            S["genes"] = len(idx)
            rows.append(S)
        log(f"atlas {p}")
    A = pd.concat(rows, ignore_index=True)
    A["q"] = PA.bh(A["P"].to_numpy())
    A.to_csv(os.path.join(out, "atlas.csv"), index=False)
    stamp(out, "atlas")


# ============================================================================================ validate
def stage_validate(out, log):
    L, T, expr = atlas_inputs(out)
    res, ids = load_cluster()
    y, _s, _o = labels(ids)
    fm = fold_map(out)
    gpos = {g: i for i, g in enumerate(L.index)}
    Lv = L.to_numpy(float)
    e = expr.to_numpy(float)
    folds = {f: PA.expand(read_transfer(os.path.join(out, f"transfer_lso_{f}.parquet")), ids, y, res.partition)
             for f in range(K_FOLDS)}
    pd.concat([F.assign(fold=f) for f, F in folds.items()]).to_csv(os.path.join(out, "members_lso.csv"), index=False)
    col_fold = np.array([fm.get(s, -1) for s in T["study"]])
    track, resp, null_rows = [], [], []
    for p in PA.PATHWAYS:
        known = [gpos[g] for g in folds[0].loc[(folds[0]["pathway"] == p) & (folds[0]["status"] == "known"),
                                                  "gene_id"] if g in gpos]
        if len(known) < 2:
            continue
        ks = np.nanmean(Lv[known], axis=0)
        kn = PA.matched_null(e, known, draws=LSO_NULL_DRAWS, seed=1)
        kz = PA.set_scores(Lv, known, kn)["z"].to_numpy()
        a_mean = np.full(L.shape[1], np.nan)
        a_z = np.full(L.shape[1], np.nan)
        a_null = np.full((LSO_NULL_DRAWS, L.shape[1]), np.nan)
        n_added = {}
        for f, F in folds.items():
            cols = np.flatnonzero(col_fold == f)
            idx = [gpos[g] for g in F.loc[(F["pathway"] == p) & (F["status"] == "added"), "gene_id"] if g in gpos]
            n_added[f] = len(idx)
            if len(idx) < 2 or not len(cols):
                continue
            null = PA.matched_null(e, idx, draws=LSO_NULL_DRAWS, seed=2 + f, exclude=known)
            S = PA.set_scores(Lv[:, cols], idx, null)
            a_mean[cols], a_z[cols] = S["mean_lfc"].to_numpy(), S["z"].to_numpy()
            a_null[:, cols] = np.stack([np.nanmean(Lv[d][:, cols], axis=0) for d in null])
        t = PA.tracking(ks, a_mean, a_null)
        nr = t.pop("null")
        track.append({"pathway": p, "known": len(known), **{f"added_fold{f}": n for f, n in n_added.items()}, **t})
        null_rows.append(pd.DataFrame({"pathway": p, "draw": np.arange(len(nr)), "rho": nr}))
        for j, c in enumerate(L.columns):
            if np.isfinite(a_z[j]):
                resp.append({"contrast": c, "pathway": p, "known_z": kz[j], "added_z": a_z[j],
                             "known_mean_lfc": ks[j], "added_mean_lfc": a_mean[j], "fold": int(col_fold[j]),
                             "agreement": PA.same_direction(kz[j], a_z[j])})
        log(f"tracking {p}: {track[-1]}")
    pd.DataFrame(track).to_csv(os.path.join(out, "tracking_lso.csv"), index=False)
    pd.concat(null_rows).to_csv(os.path.join(out, "tracking_lso_null.csv"), index=False)
    pd.DataFrame(resp).to_csv(os.path.join(out, "response_lso.csv"), index=False)
    stamp(out, "validate")


# ============================================================================================ novelty
def annotation_tables():
    d = os.path.join(DATA, "toxodb_annotation")
    rd = lambda f: pd.read_csv(os.path.join(d, f), sep="\t", dtype=str, quoting=3)  # noqa: E731
    A = rd("gene_annotation.tsv.gz").drop_duplicates("Gene ID").set_index("Gene ID")
    PR = rd("products.tsv.gz")
    UC = rd("user_comments.tsv.gz")
    GO = rd("go_terms.tsv.gz")
    GO = GO[GO["Is Not"].fillna("") == ""]
    return (A, {g: list(zip(x["Product"], x["Evidence Code"], x["Assigned By"])) for g, x in PR.groupby("Gene ID")},
            {g: list(zip(x["Ontology"], x["GO Term Name"], x["Evidence Code"])) for g, x in GO.groupby("Gene ID")},
            {g: list(zip(x["Headline"], x["PubMed ID(s)"])) for g, x in UC.groupby("Gene ID")})


def classify_members(E, seeds, tables):
    """verdict, basis, source and the ToxoDB product / name of every row of a members table."""
    from parascape import inference_findings as IF
    A, pr_by, go_by, uc_by = tables
    bg = [p for p in A["Product Description"] if isinstance(p, str)]
    words = {p: list(IF.specific_words(seeds.loc[seeds["pathway"] == p, "product"].tolist(), bg))
             for p in PA.PATHWAYS}
    out = []
    for _, r in E.iterrows():
        g = r["gene_id"]
        name = A["Gene Name or Symbol"].get(g)
        v = PA.pathway_verdict(r["pathway"], pr_by.get(g, []), name, go_by.get(g, []), uc_by.get(g, []),
                               words[r["pathway"]]) if r["status"] == "added" else ("known", "", "")
        out.append({"verdict": v[0], "verdict_basis": v[1], "verdict_source": v[2],
                    "toxodb_product": A["Product Description"].get(g), "toxodb_name": name})
    return pd.concat([E.reset_index(drop=True), pd.DataFrame(out)], axis=1)


def stage_novelty(out, log):
    tables = annotation_tables()
    seeds = PA.seed_members()
    for f in ("members_main.csv", "members_lso.csv"):
        path = os.path.join(out, f)
        if not os.path.exists(path):
            continue
        E = pd.read_csv(path)
        E = classify_members(E.drop(columns=[c for c in E.columns if c.startswith(("verdict", "toxodb_"))]),
                             seeds, tables)
        E.to_csv(path, index=False)
        if f == "members_main.csv":
            log(E[E["status"] == "added"].groupby(["pathway", "verdict"]).size().unstack(fill_value=0).to_string())
    stamp(out, "novelty")


# ============================================================================================ networks
#: pathway networks shown with the response to their defining perturbation (study, condition pattern, label)
NETWORKS = (("ETC / OXPHOS", "PRJEB95133", "^atovaquone$", "atovaquone"),
            ("glycolysis", "GSE132248", "bradyzoite", "bradyzoites vs tachyzoites"))


def stage_networks(out, log):
    """Known members plus the members added by the rebuild that left the defining study out; kNN edges in the
    integrated map (pathway_atlas.knn_edges); each node's log2 fold change under the perturbation."""
    L, T, _e = atlas_inputs(out)
    res, ids = load_cluster()
    fm = fold_map(out)
    M = pd.read_csv(os.path.join(out, "members_lso.csv"))
    pos = {g: i for i, g in enumerate(ids)}
    nodes, edges = [], []
    for p, study, pat, label in NETWORKS:
        f = fm[study]
        F = M[(M["fold"] == f) & (M["pathway"] == p)]
        cols = T.index[(T["study"] == study) & T["condition"].astype(str).str.contains(pat, regex=True)]
        lfc = L[cols].mean(axis=1)
        idx = [pos[g] for g in F["gene_id"]]
        E = PA.knn_edges(idx, res.embedding, res.rows, k=3)
        nodes.append(pd.DataFrame({"network": p, "gene_id": F["gene_id"].to_numpy(), "status": F["status"].to_numpy(),
                                   "verdict": F.get("verdict", pd.Series([""] * len(F))).to_numpy(),
                                   "toxodb_name": F.get("toxodb_name", pd.Series([""] * len(F))).to_numpy(),
                                   "lfc": lfc.reindex(F["gene_id"]).to_numpy(), "fold": f, "perturbation": label,
                                   "contrasts": len(cols)}))
        edges.append(pd.DataFrame({"network": p, "a": ids[E["a"].astype(int)], "b": ids[E["b"].astype(int)],
                                   "similarity": E["similarity"]}))
        log(f"network {p}: {len(F)} genes ({(F['status'] == 'added').sum()} added, fold {f}), {len(E)} edges, "
            f"{len(cols)} contrasts of {study}")
    pd.concat(nodes).to_csv(os.path.join(out, "network_nodes.csv"), index=False)
    pd.concat(edges).to_csv(os.path.join(out, "network_edges.csv"), index=False)
    stamp(out, "networks")


# ============================================================================================ panels
#: expected drug-pathway pairs drawn per gene (panel D): (short label, study, condition pattern, pathway)
DRUG_PAIRS = (("ATQ", "PRJEB95133", "^atovaquone$", "ETC / OXPHOS"),
              ("OLI", "PRJEB95133", "^oligomycin$", "ETC / OXPHOS"),
              ("BDQ", "PRJNA951079", "^BDQ$", "ETC / OXPHOS"),
              ("TCS", "PRJEB95133", "^triclosan$", "apicoplast FASII"),
              ("PYR", "PRJEB95133", "^pyrimethamine$", "folate / shikimate"),
              ("DFO", "PRJEB83013", "^DFO$", "haem synthesis"))
#: stage contrasts drawn per gene for glycolysis (panel F)
STAGE_PAIRS = (("brady 48h", "GSE132248", "bradyzoite"), ("pH8.2", "PRJNA819218", "^Pru_\\d_pH8.2$"),
               ("stress WT", "GSE132238", "^WT_stress"), ("pH8.2 48h", "GSE208647", "pH8.2"),
               ("pH8.2 \u0394bfd1", "PRJNA819218", "bfd1_\\d_pH8.2$"))
#: glycolytic isoforms named in the legend of panel F
SHUFFLED_DRAWS = 20
ISOFORMS = {"TGME49_232350": "LDH1", "TGME49_291040": "LDH2", "TGME49_268850": "ENO2", "TGME49_268860": "ENO1"}


def stage_panels(out, log):
    """Tidy tables for the figure panels: precision-recall curves, per-gene responses to the expected drugs
    and to stage conversion, the added-vs-known scores per contrast, and the atlas column order."""
    res, ids = load_cluster()
    y, _s, _o = labels(ids)
    T_main = read_transfer(os.path.join(out, "transfer_main.parquet"))
    PR = PA.precision_recall(T_main, y, pathways=["ETC / OXPHOS", "glycolysis"])
    PR.to_csv(os.path.join(out, "precision_recall.csv"), index=False)
    log(PR.groupby("set").size().to_dict())
    L, T, _e = atlas_inputs(out)
    M = pd.read_csv(os.path.join(out, "members_lso.csv"))
    fm = fold_map(out)

    def members_of(pathway, fold):
        F = M[(M["fold"] == fold) & (M["pathway"] == pathway)]
        return {"known": F.loc[F["status"] == "known", "gene_id"].tolist(),
                "added": F.loc[F["status"] == "added", "gene_id"].tolist()}
    rows = []
    for short, study, pat, p in DRUG_PAIRS:
        cs = [c for c in T.index if T.loc[c, "study"] == study
              and re.search(pat, str(T.loc[c, "condition"]))]
        if not cs:
            continue
        R = PA.gene_responses(L, cs, members_of(p, fm[study]))
        rows.append(R.assign(panel="drug", contrast_label=short, pathway=p, study=study, contrasts=len(cs)))
        log(f"drug {short} ({p}): {R.groupby('set').size().to_dict()}")
    for short, study, pat in STAGE_PAIRS:
        cs = [c for c in T.index if T.loc[c, "study"] == study
              and re.search(pat, str(T.loc[c, "condition"]))]
        if not cs:
            continue
        R = PA.gene_responses(L, cs, members_of("glycolysis", fm[study]))
        rows.append(R.assign(panel="stage", contrast_label=short, pathway="glycolysis", study=study,
                             contrasts=len(cs)))
        log(f"stage {short}: {R.groupby('set').size().to_dict()}")
    G = pd.concat(rows, ignore_index=True)
    G["isoform"] = G["gene_id"].map(ISOFORMS)
    G.to_csv(os.path.join(out, "gene_responses.csv.gz"), index=False)
    # panel E reference: shuffled gene sets scored in the data's own units, against the known-member score
    expr = pd.read_csv(os.path.join(out, "expression.csv"), index_col=0)["mean_log2_tpm"].reindex(L.index)
    A = pd.read_csv(os.path.join(out, "atlas.csv"))
    Zk = A[A["set"] == "known"].pivot(index="contrast", columns="pathway", values="z")
    R = pd.read_csv(os.path.join(out, "response_lso.csv"))
    gpos = {g: i for i, g in enumerate(L.index)}
    Lv = L.to_numpy(float)
    ref = []
    for p in pd.unique(R["pathway"]):
        n_added = int(R[R["pathway"] == p].shape[0] and
                      M[(M["pathway"] == p) & (M["status"] == "added")].groupby("fold").size().median())
        known = [gpos[g] for g in M.loc[(M["fold"] == 0) & (M["pathway"] == p) & (M["status"] == "known"),
                                        "gene_id"] if g in gpos]
        if n_added < 2 or len(known) < 2:
            continue
        draws = PA.matched_null(expr.to_numpy(float), known[:n_added], draws=SHUFFLED_DRAWS, seed=7,
                                exclude=known)
        for d in draws:
            S = PA.set_scores(Lv, d, PA.matched_null(expr.to_numpy(float), d, draws=100, seed=8, exclude=known))
            ref.append(pd.DataFrame({"pathway": p, "contrast": L.columns, "known_z": Zk[p].reindex(L.columns).to_numpy(),
                                     "shuffled_z": S["z"].to_numpy()}))
    pd.concat(ref, ignore_index=True).to_csv(os.path.join(out, "scatter_reference.csv.gz"), index=False)
    log(f"scatter reference: {SHUFFLED_DRAWS} shuffled sets per pathway")

    # the atlas column order that puts each expected hit on the diagonal
    X = pd.read_csv(os.path.join(out, "expected_perturbations.csv"))
    order = PA.expectation_order(list(PA.PATHWAYS), T, X)
    pd.DataFrame({"contrast": order}).to_csv(os.path.join(out, "atlas_column_order.csv"), index=False)
    stamp(out, "panels")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", required=True)
    ap.add_argument("--fold", type=int, default=None)
    args = ap.parse_args(argv)
    stages = [s for s in args.stages.split(",") if s]
    bad = set(stages) - {"inputs", "expand", "lso", "atlas", "validate", "novelty", "networks", "panels"}
    if bad:
        raise SystemExit(f"unknown stages {sorted(bad)}")
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)  # noqa: E731
    for st in stages:
        if st == "lso":
            for f in ([args.fold] if args.fold is not None else range(K_FOLDS)):
                stage_lso(args.out, log, f)
            if all(os.path.exists(os.path.join(args.out, f"transfer_lso_{f}.parquet")) for f in range(K_FOLDS)):
                stamp(args.out, "lso")
            continue
        if done(args.out, st):
            log(f"{st}: done already")
            continue
        {"inputs": stage_inputs, "expand": stage_expand, "atlas": stage_atlas,
         "validate": stage_validate, "novelty": stage_novelty, "networks": stage_networks, "panels": stage_panels}[st](args.out, log)
    return 0


if __name__ == "__main__":
    sys.exit(main())
