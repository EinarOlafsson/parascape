"""The six tier-1 checks from the meta-study survey, computed. Every number from a ParaScape module.

Einar, 2026-12-03, from `/media/carruthers/mnt2/parascape/metastudy_survey.md` part 4, tier 1. Each check
closes one attack a reviewer of a no-new-experiments paper will make, and each one reads data this repository
already produced -- nothing here recomputes a model.

  1 reliability        `independent_checks.calibration_summary` + `inference_findings.reliability_curve`
                       and `crossfit_correct`: the calibrated probability against the share right, per label
                       class, with the raw model score beside it as the uncalibrated competitor.
  2 label overlap      `independent_checks.label_overlap`: per label class, how far the annotation a call is
                       checked against could have produced the label the call was trained on.
  3 proximity          `independent_checks.compartment_consistency`, `consistency_by_side`,
                       `consistency_null`, `eligible_studies`: measured pairs scored against the compartment
                       calls, three ways, with the pair set's ceiling and a size-matched shuffle.
  4 coverage           `independent_checks.coverage_vs_reliability`: calls surviving each certainty cutoff
                       against how often a held-out known gene at that cutoff was right.
  5 suspect            `independent_checks.suspect_annotation` / `suspect_split`: of the calls that
                       contradict an existing annotation, how many contradict one that is itself suspect.
  6 withheld           `cluster_validation.withheld_structure` over `heldout_pair_recall` rows: crosslinked
                       co-complex members recovered by a map built with no interaction column at all.

    PARASCAPE_CACHE=... python -I tier1_checks.py --out DIR [--checks 1,2,3,4,5,6]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import cluster_validation as CV  # noqa: E402
from parascape import independent_checks as IC  # noqa: E402
from parascape import inference_findings as IF  # noqa: E402
from parascape.infer_benchmark import release_dir  # noqa: E402

#: the certainty-stage outputs and the call tables of the paper figures
FIGS = "/media/carruthers/mnt2/parascape/paper_figs_v16/data"
#: ToxoDB annotation snapshot (the same one the novelty stage read)
ANNOTATION = os.path.join(ROOT, "parascape", "data", "toxodb_annotation")
#: IP-MS and proximity-labelling bait-prey pairs, prey z >= 2 over the condition controls
IPMS = "/media/carruthers/mnt2/parascape/ms_enrichment/pairs.parquet"
#: the experiment type of every PRIDE project (instruction 104 curation)
CURATED = os.path.join(ROOT, "parascape", "data", "ms_uniform", "ms_curated_projects.tsv")
#: the Figure 2 clustering, for the gene order the saved partitions are indexed by
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
#: the pair-recall rows of a map rebuilt WITHOUT any interaction column (3 seeds, 2026-12-01)
STRATA = "/media/carruthers/mnt2/parascape/cluster_fig_v11/data/ipms_strata.csv"
#: the confidence at which a call is reported in the paper
MIN_CONF = 0.8
#: the label classes of the certainty stage, in figure order
CALL_LABELS = ("hyperLOPIT niche", "complex (CORUM human, copied by orthology)",
               "KEGG pathway (copied by orthology)", "interaction module (STRING, measured in Toxoplasma)",
               "interaction module (STRING, copied by orthology)", "enzymatic function (EC class)",
               "host-facing (papers)", "compartment (papers)")


def _runs(i: int, seed="real"):
    return np.load(os.path.join(FIGS, "certainty_runs", f"{i}_{seed}.npz"), allow_pickle=False)


# ------------------------------------------------------------------ 1  the reliability diagram

def check1(out, log):
    """Per label class: the calibrated probability of being right against the share of held-out known genes
    that were right, the raw model score's curve beside it, and the expected calibration error of each."""
    rel, summ = [], []
    for i, lab in enumerate(CALL_LABELS):
        R = _runs(i)
        oof = R["oof"]
        right = R["predicted"][oof] == R["y"][oof]
        raw = R["raw"][oof]
        cal = IF.crossfit_correct(raw, right, R["predicted"][oof])
        for name, p in (("calibrated", cal), ("raw model score", raw)):
            rel.append(IF.reliability_curve(p, right).assign(label=lab, score=name))
        nright = None
        N = _runs(i, 10_000)                                   # the negative control permutation
        noof = N["oof"]
        nright = N["predicted"][noof] == N["y"][noof]
        ncal = IF.crossfit_correct(N["raw"][noof], nright, N["predicted"][noof])
        rel.append(IF.reliability_curve(ncal, nright).assign(label=lab, score="shuffled labels"))
        T = IC.calibration_summary(right, cal, raw).assign(label=lab)
        summ.append(T)
        log(f"{lab}: ECE calibrated {T.loc[0, 'ece']:.4f} vs raw {T.loc[1, 'ece']:.4f}, "
            f"AUC {T.loc[0, 'auc']:.3f}, {int(T.loc[0, 'genes'])} held-out genes")
    REL = pd.concat(rel, ignore_index=True)
    S = pd.concat(summ, ignore_index=True)
    # pooled over every class, which is the number the figure prints as a token
    P = []
    for i, lab in enumerate(CALL_LABELS):
        R = _runs(i)
        oof = R["oof"]
        right = R["predicted"][oof] == R["y"][oof]
        P.append(pd.DataFrame({"right": right, "raw": R["raw"][oof],
                               "cal": IF.crossfit_correct(R["raw"][oof], right, R["predicted"][oof])}))
    P = pd.concat(P, ignore_index=True)
    A = IC.calibration_summary(P["right"], P["cal"], P["raw"]).assign(label="all classes pooled")
    S = pd.concat([A, S], ignore_index=True)
    for name, col in (("calibrated", "cal"), ("raw model score", "raw")):
        REL = pd.concat([REL, IF.reliability_curve(P[col], P["right"]).assign(
            label="all classes pooled", score=name)], ignore_index=True)
    NP = pd.concat([pd.DataFrame({"right": (N["predicted"][N["oof"]] == N["y"][N["oof"]])}).assign(
        cal=IF.crossfit_correct(N["raw"][N["oof"]], N["predicted"][N["oof"]] == N["y"][N["oof"]],
                                N["predicted"][N["oof"]]))
        for N in (_runs(i, 10_000) for i in range(len(CALL_LABELS)))], ignore_index=True)
    REL = pd.concat([REL, IF.reliability_curve(NP["cal"], NP["right"]).assign(
        label="all classes pooled", score="shuffled labels")], ignore_index=True)
    REL.to_csv(os.path.join(out, "check1_reliability.csv"), index=False)
    S.to_csv(os.path.join(out, "check1_calibration.csv"), index=False)
    log("pooled: " + S[S["label"] == "all classes pooled"].round(4).to_string(index=False))
    return {"pooled": S[S["label"] == "all classes pooled"].round(5).to_dict("records")}


# ------------------------------------------------------------------ 2  the label overlap

def check2(out, log):
    """Per label class: the training-label source, the source of the annotation that checks it, the gene
    overlap and the route overlap."""
    A = pd.read_csv(os.path.join(FIGS, "all_calls.csv.gz"), low_memory=False)
    known = A.loc[A["known"].notna(), ["label", "gene_id"]]
    C = pd.read_csv(os.path.join(FIGS, "confident_calls_scored.csv"), low_memory=False)
    C = C[C["new_call"] & (C["verdict"] != "new")]             # the calls an annotation actually checked
    T = IC.label_overlap(known, C[["label", "gene_id", "verdict_basis"]])
    T.to_csv(os.path.join(out, "check2_label_overlap.csv"), index=False)
    log(T[["label", "training_route", "training_genes", "checked_calls", "genes_in_both", "route_overlap",
           "independent_in_kind"]].to_string(index=False))
    tot, same = int(T["checked_calls"].sum()), int((T["route_overlap"] * T["checked_calls"]).sum())
    both = int(T["genes_in_both"].sum())
    log(f"overall: {both} of {tot} checked calls land on a gene that also trains the class "
        f"({both / tot:.3%}); {same} of {tot} are checked through the training route ({same / tot:.1%})")
    return {"checked_calls": tot, "genes_in_both": both, "gene_overlap": both / tot,
            "same_route": same, "route_overlap": same / tot,
            "independent_classes": sorted(T.loc[T["independent_in_kind"], "label"]),
            "not_independent": sorted(T.loc[~T["independent_in_kind"], "label"])}


# ------------------------------------------------------------------ 3  the proximity consistency check

def _assignment(A, lab, min_conf):
    H = A[A["label"] == lab].set_index("gene_id")
    a = H["known"].fillna(H["predicted"].where(H["confidence"] >= min_conf)).dropna()
    return a, set(H.index[H["known"].notna()])


def check3(out, log, shuffles=200):
    """Measured pairs scored against the hyperLOPIT compartment assignments: the three-way split per pair
    set, per side, against the shuffled null, with the eligible studies written down."""
    A = pd.read_csv(os.path.join(FIGS, "all_calls.csv.gz"), low_memory=False)
    assign, known = _assignment(A, "hyperLOPIT niche", MIN_CONF)
    cur = pd.read_csv(CURATED, sep="\t").set_index("project")["experiment_type"].to_dict()
    P = pd.read_parquet(IPMS).rename(columns={"bait": "gene_a", "prey": "gene_b"})
    P = P[P["gene_a"] != P["gene_b"]].sort_values("z", ascending=False).drop_duplicates(["gene_a", "gene_b"])
    P["experiment_type"] = P["project"].map(cur).fillna("unknown")
    E = IC.eligible_studies(P, "project", a="gene_a", b="gene_b")
    E["experiment_type"] = E["project"].map(cur)
    E.to_csv(os.path.join(out, "check3_studies.csv"), index=False)
    log(f"IP-MS / proximity studies: {len(E)}, eligible under the {IC.MAX_STUDY_GENES}-gene rule "
        f"{int(E['eligible'].sum())}, largest {int(E['genes'].max())} genes")
    P = P[P["project"].isin(set(E.loc[E["eligible"], "project"]))]
    X = pd.read_parquet(os.path.join(release_dir(), "crosslink_models.parquet"))
    # a PVM proximity column IS in the matrix, so pairs touching the PVM-facing set are flagged, not dropped
    pvm = set()
    pvmf = os.path.join(release_dir(), "pvm_proximity.tsv")
    if os.path.exists(pvmf):
        V = pd.read_csv(pvmf, sep="\t")
        col = next((c for c in V.columns if "gene" in c.lower()), V.columns[0])
        pvm = set(V[col].astype(str))
    sets = {"crosslinks (XL-MS, StarPath)": X,
            "IP-MS / proximity bait-prey": P[P["experiment_type"] != "proximity_labelling"],
            "proximity labelling bait-prey": P[P["experiment_type"] == "proximity_labelling"]}
    scored, split, nulls = [], [], []
    for name, Q in sets.items():
        Q = Q[Q["gene_a"].isin(assign.index) & Q["gene_b"].isin(assign.index)].copy()
        if not len(Q):
            log(f"{name}: no pair has a compartment on both sides")
            continue
        Q["side"] = [IC.pair_side(x, y, known) for x, y in zip(Q["gene_a"], Q["gene_b"])]
        Q["touches_pvm_proximity_set"] = [bool({x, y} & pvm) for x, y in zip(Q["gene_a"], Q["gene_b"])]
        S = IC.compartment_consistency(Q, assign, a="gene_a", b="gene_b",
                                       extra=("side", "project", "experiment_type", "n_crosslinks",
                                              "local_fdr", "z", "touches_pvm_proximity_set"))
        scored.append(S.assign(pair_set=name))
        split.append(IC.consistency_split(S).assign(pair_set=name, side="all"))
        split.append(IC.consistency_by_side(S).assign(pair_set=name))
        nulls.append(IC.consistency_null(S, assign, shuffles=shuffles).assign(pair_set=name))
        T = IC.consistency_split(S).set_index("verdict")
        B = IC.consistency_by_side(S)
        B = B[B["verdict"] == "consistent (same or adjacent)"].set_index("side")
        log(f"{name}: {int(T.loc['same compartment', 'of'])} pairs, "
            f"same {T.loc['same compartment', 'share']:.1%}, adjacent "
            f"{T.loc['adjacent and compatible', 'share']:.1%}, consistent "
            f"{T.loc['consistent (same or adjacent)', 'share']:.1%}; "
            + ", ".join(f"{s} {B.loc[s, 'share']:.1%} (n={int(B.loc[s, 'of'])})" for s in B.index))
        # the same pairs with the PVM-proximity genes removed, so the one compartment column from a
        # proximity experiment cannot be carrying the result
        if S["touches_pvm_proximity_set"].any():
            K = S[~S["touches_pvm_proximity_set"]]
            split.append(IC.consistency_split(K).assign(pair_set=name, side="PVM proximity set removed"))
    SC = pd.concat(scored, ignore_index=True)
    SP = pd.concat(split, ignore_index=True)
    NU = pd.concat(nulls, ignore_index=True)
    SC.to_csv(os.path.join(out, "check3_scored_pairs.csv.gz"), index=False)
    SP.to_csv(os.path.join(out, "check3_split.csv"), index=False)
    NU.to_csv(os.path.join(out, "check3_null.csv"), index=False)
    pd.DataFrame([{"compartment_a": a, "compartment_b": b, "reason": w}
                  for (a, b), w in sorted(IC.ADJACENT.items())]).to_csv(
        os.path.join(out, "check3_adjacency_table.csv"), index=False)
    H = SP[(SP["pair_set"] == "crosslinks (XL-MS, StarPath)") & (SP["side"] == "tests a call")]
    return {"headline": H.round(4).to_dict("records"),
            "null": NU[NU["pair_set"] == "crosslinks (XL-MS, StarPath)"].round(4).to_dict("records"),
            "studies": int(len(E)), "eligible_studies": int(E["eligible"].sum()),
            "largest_study_genes": int(E["genes"].max()), "adjacency_edges": len(IC.ADJACENT)}


# ------------------------------------------------------------------ 4  coverage against certainty

def check4(out, log):
    """How many calls survive each certainty cutoff, against how often a held-out known gene at that cutoff
    turned out right -- per label class and pooled."""
    C = pd.read_csv(os.path.join(FIGS, "call_certainty.csv"), dtype={"predicted": str})
    rows, pooled = [], []
    for i, lab in enumerate(CALL_LABELS):
        R = _runs(i)
        oof = R["oof"]
        right = R["predicted"][oof] == R["y"][oof]
        cal = IF.crossfit_correct(R["raw"][oof], right, R["predicted"][oof])
        spec = IF.label_specificity(np.where(R["y"] == "", None, R["y"]), R["predicted"][oof])
        chance = spec.loc[R["predicted"][oof], "label_share_labelled"].to_numpy(float)
        kc = IF.chance_corrected(cal, chance)                  # the known genes' certainty, same definition
        cc = C.loc[C["label"] == lab, "certainty"].to_numpy(float)
        T = IC.coverage_vs_reliability(cc, kc, right)
        rows.append(T.assign(label=lab))
        pooled.append(pd.DataFrame({"certainty": kc, "right": right}))
        log(f"{lab}: {int(T.loc[0, 'calls'])} calls; at certainty 0.9 "
            f"{int(T.loc[T['cutoff'] == 0.9, 'calls'].iloc[0])} calls "
            f"({T.loc[T['cutoff'] == 0.9, 'coverage'].iloc[0]:.1%}) and precision "
            f"{T.loc[T['cutoff'] == 0.9, 'precision'].iloc[0]:.3f}")
    PO = pd.concat(pooled, ignore_index=True)
    allc = IC.coverage_vs_reliability(C["certainty"], PO["certainty"], PO["right"]).assign(label="all classes")
    T = pd.concat([allc] + rows, ignore_index=True)
    T.to_csv(os.path.join(out, "check4_coverage.csv"), index=False)
    log("pooled:\n" + allc.round(4).to_string(index=False))
    return {"pooled": allc.round(4).to_dict("records")}


# ------------------------------------------------------------------ 5  conflicts as a positive control

def check5(out, log):
    """Of the calls that contradict an existing ToxoDB annotation, how many contradict one that is itself
    independently suspect."""
    PR = pd.read_csv(os.path.join(ANNOTATION, "products.tsv.gz"), sep="\t", dtype=str, quoting=3)
    pr_by = {g: list(zip(d["Product"], d["Evidence Code"], d["Assigned By"])) for g, d in PR.groupby("Gene ID")}
    GO = pd.read_csv(os.path.join(ANNOTATION, "go_terms.tsv.gz"), sep="\t", dtype=str, quoting=3)
    GO = GO[GO["Is Not"].fillna("") == ""]
    go_by = {g: list(zip(d["Ontology"], d["GO Term Name"], d["Evidence Code"])) for g, d in GO.groupby("Gene ID")}
    UC = pd.read_csv(os.path.join(ANNOTATION, "user_comments.tsv.gz"), sep="\t", dtype=str, quoting=3)
    uc_by = {g: list(zip(d["Headline"], d["PubMed ID(s)"])) for g, d in UC.groupby("Gene ID")}
    C = pd.read_csv(os.path.join(FIGS, "confident_calls_scored.csv"), low_memory=False)
    C = C[C["new_call"] & C["verdict"].isin(("questioned", "likely wrong"))].copy()
    cls, why = [], []
    for g in C["gene_id"]:
        c, w = IC.suspect_annotation(g, pr_by.get(g, []), go_by.get(g, []), uc_by.get(g, []))
        cls.append(c)
        why.append(w)
    C["suspect_class"], C["suspect_reason"] = cls, why
    keep = ["gene_id", "gene_name", "label", "predicted", "confidence", "toxodb_product", "verdict",
            "verdict_basis", "verdict_source", "suspect_class", "suspect_reason"]
    C[keep].to_csv(os.path.join(out, "check5_conflicts.csv"), index=False)
    res = {}
    for name, sub in (("questioned (computational annotation)", C[C["verdict"] == "questioned"]),
                      ("likely wrong (experimental annotation)", C[C["verdict"] == "likely wrong"]),
                      ("all conflicts", C)):
        T = IC.suspect_split(sub).assign(conflict_set=name)
        res[name] = T
        s = T.set_index("class")
        log(f"{name}: {len(sub)} conflicts; known to be wrong "
            f"{int(s.loc['known to be wrong (paper or referenced comment)', 'conflicts'])} "
            f"({s.loc['known to be wrong (paper or referenced comment)', 'share']:.1%}); never measured "
            f"{int(s.loc['never measured on this gene (any class above)', 'conflicts'])} "
            f"({s.loc['never measured on this gene (any class above)', 'share']:.1%}, 95 % CI "
            f"{s.loc['never measured on this gene (any class above)', 'lo']:.1%}-"
            f"{s.loc['never measured on this gene (any class above)', 'hi']:.1%})")
    S = pd.concat(res.values(), ignore_index=True)
    S.to_csv(os.path.join(out, "check5_split.csv"), index=False)
    log(C.groupby(["verdict", "suspect_class"]).size().to_string())
    return {"questioned": int(len(C[C["verdict"] == "questioned"])),
            "likely_wrong": int(len(C[C["verdict"] == "likely wrong"])),
            "split": S.round(4).to_dict("records"),
            "by_class": {f"{v} | {c}": int(k) for (v, c), k
                         in C.groupby(["verdict", "suspect_class"]).size().items()}}


# ------------------------------------------------------------------ 6  structure the model was never given

def check6(out, log, strata=STRATA):
    """Crosslinked co-complex members recovered by a map built with every interaction column removed."""
    T = pd.read_csv(strata)
    T["null"] = "genes shuffled, cluster sizes kept"
    # the stricter null: random pairs between the same genes, on the same partitions
    parts = os.path.join(os.path.dirname(strata), "partitions_without_interaction.npz")
    ids = np.asarray(pd.read_pickle(os.path.join(V14, "cluster_result.pkl"))["ids"], object) \
        if os.path.exists(os.path.join(V14, "cluster_result.pkl")) else None
    if os.path.exists(parts) and ids is not None:
        Z = np.load(parts, allow_pickle=False)
        X = pd.read_parquet(os.path.join(release_dir(), "crosslink_models.parquet"))
        P = CV.pair_index(ids, X)
        rng = np.random.default_rng(3)
        rows = []
        for k in sorted(Z.files):
            part = Z[k]
            if len(part) != len(ids):
                log(f"{k}: partition of {len(part)} genes, map of {len(ids)} -- skipped")
                continue
            rows.append({"seed": int(k.replace("seed", "")), "pairs": "crosslinks",
                         "null": "same genes, random partners", **CV.pair_recall_same_genes(part, P, rng)})
        if rows:
            T = pd.concat([T, pd.DataFrame(rows)], ignore_index=True)
            log("stricter null:\n" + pd.DataFrame(rows).round(3).to_string(index=False))
    G = pd.concat([CV.withheld_structure(d).assign(null=n) for n, d in T.groupby("null")],
                  ignore_index=True)
    G.to_csv(os.path.join(out, "check6_withheld_structure.csv"), index=False)
    T.to_csv(os.path.join(out, "check6_pair_recall_per_seed.csv"), index=False)
    log(G.round(3).to_string(index=False))
    H = G[G["pairs"] == "crosslinks"]
    return {"rows": G.round(4).to_dict("records"),
            "headline": H.round(4).to_dict("records")}


CHECKS = {"1": check1, "2": check2, "3": check3, "4": check4, "5": check5, "6": check6}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--checks", default="1,2,3,4,5,6")
    ap.add_argument("--shuffles", type=int, default=200, help="check 3: compartment shuffles for the null")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    nums = {}
    for k in args.checks.split(","):
        k = k.strip()
        log(f"\n================ check {k}")
        nums[k] = CHECKS[k](args.out, log, **({"shuffles": args.shuffles} if k == "3" else {}))
    path = os.path.join(args.out, "tier1_numbers.json")
    old = {}
    if os.path.exists(path):
        try:                                               # a half-written file from an interrupted run
            old = json.load(open(path))
        except json.JSONDecodeError as e:
            log(f"{path} is not readable JSON ({e}); starting a fresh one")
    old.update(nums)
    json.dump(old, open(path, "w"), indent=1, default=str)
    log(f"\nwrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
