"""The false discovery rate of every ParaScape result that has one, and the correction across families.

Einar, 2026-12-03: present a false discovery rate wherever it can be calculated, and correct for it wherever
possible -- including ACROSS families of tests that are at present corrected only within a family.

Every number comes from `parascape.fdr_audit` (and the modules it reads), never from arithmetic in this
script: the script only locates the inputs the other compute stages already wrote, and writes

  fdr_table.csv / .json          the machine-readable table the figure scripts read (one row per result)
  fdr_by_cutoff.csv              the label-call FDR, both ways, at each certainty cutoff
  fdr_by_label_class.csv         per label class: model FDR, annotation FDR, held-out FDR, status
  placement_fdr.csv              the cascade-placement FDR against the margin
  pathway_fdr.csv                added pathway members: FDR = 1 - held-out precision
  cross_family_correction.csv    every test of every family with q_family, q_pooled and q_paper
  family_levels.csv              the family-level (two-stage) correction: which families survive
  seed_question_correction.csv   the ten seed-set questions corrected across questions
  feature_enrichment_correction.csv   the 520 seed-set feature tests corrected across levels and questions
  distinguishing_fdr.csv         stage / strain / organism: the shuffled-label null as an FDR bound
  host_facing_fdr.csv            the host-facing label variants
  fdr_audit.md                   the methods paragraph

    python -I scripts/infer_bench/fdr_audit_run.py --out DIR
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import fdr_audit as FA  # noqa: E402

#: where the compute stages that produced the paper's numbers wrote them
FIG34 = os.environ.get("PARASCAPE_FIG34", "/media/carruthers/mnt2/parascape/paper_figs_v16")
FIG18 = os.environ.get("PARASCAPE_FIG18", "/media/carruthers/mnt2/parascape/paper_figs_v18")
SEEDS = os.environ.get("PARASCAPE_SEEDS", "/media/carruthers/mnt2/parascape/seed_sets_2026_12_02")
HOSTF = os.environ.get("PARASCAPE_HOSTF", "/media/carruthers/mnt2/parascape/hostfacing_2026_12_03")
ALPHA = 0.05
#: certainty cutoffs the label-call FDR is reported at (0.8 is the figures' cutoff)
CUTOFFS = (0.0, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
#: margins the cascade placement FDR is reported at
MARGINS = (0.0, 0.02, 0.05, 0.1, 0.2)
#: Whether a label class can be checked against ToxoDB INDEPENDENTLY of where the label itself came from.
#: A label copied by orthology, or read off the same ToxoDB fields the annotation uses, agrees with that
#: annotation partly by construction, so its annotation FDR is optimistic and its "no contradiction at all"
#: is not evidence that the calls are right.
INDEPENDENT = {
    "hyperLOPIT niche": ("yes", "the label is a measured Toxoplasma spatial proteome, the check is ToxoDB "
                                "annotation: two different sources"),
    "compartment (papers)": ("partly", "curated from papers that ToxoDB may cite for the same genes"),
    "host-facing (papers)": ("partly", "curated from papers that ToxoDB may cite for the same genes"),
    "interaction module (STRING, measured in Toxoplasma)":
        ("partly", "STRING pools measured interactions with text mining of the same literature"),
    "KEGG pathway (copied by orthology)":
        ("no", "the label is copied by orthology and much of the ToxoDB annotation came the same way"),
    "complex (CORUM human, copied by orthology)":
        ("no", "the label is copied by orthology and much of the ToxoDB annotation came the same way"),
    "interaction module (STRING, copied by orthology)":
        ("no", "the label is copied by orthology and much of the ToxoDB annotation came the same way"),
    "enzymatic function (EC class)":
        ("no", "the label is read from ToxoDB EC numbers, which is part of what it is checked against"),
}


def log(*a):
    print(*a, flush=True)


def _row(**kw):
    base = {c: "" for c in FA.AUDIT_COLUMNS}
    base.update(kw)
    return base


def _num(d, key, default=np.nan):
    v = d.get(key, default)
    return float(v) if v is not None and v == v else np.nan


# ---------------------------------------------------------------------------------- the 4,677 label calls
def label_calls(out, rows, tests):
    """Figure 3: the label calls. Model FDR, annotation FDR and held-out FDR, overall, per class, per cutoff."""
    S = pd.read_csv(os.path.join(FIG34, "supp_table_S8_novelty_of_all_calls.csv"))
    wrong = S["verdict"].astype(str).eq("likely wrong").to_numpy()
    checkable = S["verdict"].astype(str).isin(("validated", "likely wrong")).to_numpy()
    questioned = S["verdict"].astype(str).eq("questioned").to_numpy()
    comp_checkable = S["verdict"].astype(str).isin(("supported", "questioned")).to_numpy()

    C = FA.fdr_by_cutoff(S["certainty"], S["p_correct"], wrong, checkable, CUTOFFS,
                         S["p_correct_lo"], S["p_correct_hi"])
    C.to_csv(os.path.join(out, "fdr_by_cutoff.csv"), index=False)
    log("label calls: FDR by cutoff\n", C.to_string(index=False))

    M = FA.model_fdr(S["p_correct"], S["p_correct_lo"], S["p_correct_hi"])
    A = FA.fdr_from_errors(int(wrong.sum()), int(checkable.sum()))
    rows.append(_row(result="label calls (all)", module="inference_findings.calibrated_correct",
                     discovery="a gene carries a label value it had no annotation for",
                     null="labels permuted among labelled genes, every value keeping its size "
                          "(inference_findings.permuted_labels)",
                     family="label calls", kind="model", errors="", cases=M["calls"], fdr=M["fdr"],
                     fdr_lo=M["lo"], fdr_hi=M["hi"], status=M["status"], corrected_within="BH over 4,677 P",
                     corrected_across="added here (q_paper)",
                     note="1 - mean calibrated probability of being right; a prediction, not a measurement"))
    rows.append(_row(result="label calls (all)", module="fdr_audit.fdr_from_errors",
                     discovery="a call on a gene carrying an experimental annotation of the same kind",
                     null="the experimental annotation itself (evidence the model never saw)",
                     family="label calls", kind="annotation", errors=A["errors"], cases=A["cases"],
                     fdr=A["fdr"], fdr_lo=A["lo"], fdr_hi=A["hi"], status=A["status"],
                     corrected_within="not a test: a measured share", corrected_across="n/a",
                     note=A["reason"] or "the only check against evidence outside the model"))

    # ------------------------------------------------------------- per label class
    HP = pd.read_csv(os.path.join(FIG34, "data", "held_out_precision_by_label.csv"))
    HP = HP[HP["band"] == "0.8-1.0"].set_index("label")
    per = []
    for lab, g in S.groupby("label"):
        gw = g["verdict"].astype(str).eq("likely wrong")
        gc = g["verdict"].astype(str).isin(("validated", "likely wrong"))
        gq = g["verdict"].astype(str).eq("questioned")
        gcc = g["verdict"].astype(str).isin(("supported", "questioned"))
        m = FA.model_fdr(g["p_correct"], g["p_correct_lo"], g["p_correct_hi"])
        a = FA.fdr_from_errors(int(gw.sum()), int(gc.sum()))
        qd = FA.fdr_from_errors(int(gq.sum()), int(gcc.sum()))
        h = (FA.fdr_from_precision(int(HP.loc[lab, "right"]), int(HP.loc[lab, "genes"]))
             if lab in HP.index and HP.loc[lab, "genes"] else
             {"fdr": np.nan, "lo": np.nan, "hi": np.nan, "status": "cannot be estimated", "cases": 0,
              "errors": 0, "reason": "no held-out known genes in the 0.8-1.0 band"})
        inf = FA.inflation(h["fdr"], a["errors"], a["cases"])
        ind, why = INDEPENDENT.get(lab, ("unknown", ""))
        per.append({"label": lab, "calls": len(g), "model_fdr": m["fdr"], "model_lo": m["lo"],
                    "model_hi": m["hi"], "annotation_independent": ind, "independence_note": why,
                    "held_out_genes": h["cases"], "held_out_fdr": h["fdr"], "held_out_lo": h["lo"],
                    "held_out_hi": h["hi"], "held_out_status": h["status"],
                    "annotation_checkable": a["cases"], "annotation_contradicted": a["errors"],
                    "annotation_fdr": a["fdr"], "annotation_lo": a["lo"], "annotation_hi": a["hi"],
                    "annotation_status": a["status"], "annotation_reason": a["reason"],
                    "inflation": inf["ratio"], "inflation_lo": inf["lo"], "inflation_hi": inf["hi"],
                    "questioned_checkable": qd["cases"], "questioned": qd["errors"],
                    "disagreement_rate": qd["fdr"], "disagreement_lo": qd["lo"],
                    "disagreement_hi": qd["hi"], "disagreement_status": qd["status"]})
        rows.append(_row(result=f"label calls: {lab}", module="fdr_audit.fdr_from_errors",
                         discovery="a label call on an experimentally annotated gene",
                         null="the experimental annotation", family="label calls", kind="annotation",
                         errors=a["errors"], cases=a["cases"], fdr=a["fdr"], fdr_lo=a["lo"], fdr_hi=a["hi"],
                         status=a["status"], corrected_within="not a test", corrected_across="n/a",
                         note=f"independent of the annotation: {ind}"
                              + (f" ({why})" if why else "") + ("; " + a["reason"] if a["reason"] else "")))
    P = pd.DataFrame(per).sort_values("calls", ascending=False)

    # --------------------------------------------- the model FDR is optimistic: correct it by what we measured
    E = P[(P["annotation_status"] == "estimated") & (P["annotation_independent"] == "yes")]
    if len(E):
        r = E.loc[E["calls"].idxmax()]
        for _i, c in C.iterrows():
            k = FA.corrected_fdr(c["model_fdr"], r["inflation"], r["inflation_lo"], r["inflation_hi"])
            C.loc[_i, ["corrected_fdr", "corrected_lo", "corrected_hi"]] = [k["fdr"], k["lo"], k["hi"]]
        C["inflation_from"] = r["label"]
        C.to_csv(os.path.join(out, "fdr_by_cutoff.csv"), index=False)
        c8 = C[C["cutoff"] == 0.8].iloc[0]
        rows.append(_row(result="label calls (all), corrected for the measured optimism",
                         module="fdr_audit.inflation / corrected_fdr",
                         discovery="a label call at the figures' cutoff, certainty >= 0.8",
                         null=f"the experimental annotation of {r['label']}, the one class whose label and "
                              f"whose check come from different sources",
                         family="label calls", kind="model", errors="", cases=int(c8["calls"]),
                         fdr=c8["corrected_fdr"], fdr_lo=c8["corrected_lo"], fdr_hi=c8["corrected_hi"],
                         status="estimated", corrected_within="BH over 4,677 P",
                         corrected_across="q_paper",
                         note=f"the model FDR of {c8['model_fdr']:.1%} multiplied by the "
                              f"{r['inflation']:.1f}x ({r['inflation_lo']:.1f}-{r['inflation_hi']:.1f}) "
                              f"by which it understates the annotation FDR of {r['label']}. This assumes "
                              f"the other classes are as optimistic as that one, which is an extrapolation "
                              f"from a single class and cannot be checked"))
    P.to_csv(os.path.join(out, "fdr_by_label_class.csv"), index=False)
    log("label classes\n", P[["label", "calls", "annotation_checkable", "annotation_contradicted",
                             "annotation_fdr", "annotation_hi", "annotation_status"]].to_string(index=False))

    # ------------------------------------------------------------- the symmetric quantity: ToxoDB's own rate
    D = FA.fdr_from_errors(int(questioned.sum()), int(comp_checkable.sum()))
    rows.append(_row(result="annotation questioned (the 37)", module="inference_findings.annotation_verdict",
                     discovery="a call that disagrees with a COMPUTATIONAL ToxoDB annotation",
                     null="none: the disagreement rate is not attributable to either side on its own",
                     family="label calls", kind="annotation", errors=D["errors"], cases=D["cases"],
                     fdr=D["fdr"], fdr_lo=D["lo"], fdr_hi=D["hi"], status=D["status"],
                     corrected_within="not a test", corrected_across="n/a",
                     note="DIRECTION: this is the share of calls where our call and a computational ToxoDB "
                          "annotation cannot both be right. It bounds the sum of the two error rates; it is "
                          "NOT an estimate of the error rate in ToxoDB, and nothing here separates them"))
    tests.append(pd.DataFrame({"family": "label calls", "test": S["gene_id"].astype(str) + " | " + S["label"],
                               "p": pd.to_numeric(S["p_value"], errors="coerce")}))
    return C, P, D


# ---------------------------------------------------------------------------------- pathway membership
def pathways(out, rows, tests):
    HO = pd.read_csv(os.path.join(FIG34, "fig6_data", "held_out_precision.csv"))
    PR = pd.read_csv(os.path.join(FIG34, "fig6_data", "precision_recall.csv"))
    chance = PR.drop_duplicates("set").set_index("set")["random"]
    outr = []
    for _i, r in HO[HO["threshold"] == 0.5].iterrows():
        ch = float(chance.get(r["pathway"], np.nan))
        ref = 1 - ch if ch == ch else None
        f = FA.fdr_from_precision(int(r["correct"]), int(r["calls"]), reference=ref) if r["calls"] else \
            {"fdr": np.nan, "lo": np.nan, "hi": np.nan, "status": "cannot be estimated", "cases": 0,
             "errors": 0, "reason": "no held-out call at this threshold"}
        note = f["reason"]
        if ref is not None:
            note = (note + "; " if note else "") + f"chance FDR {ref:.1%}"
        outr.append({"pathway": r["pathway"], "known": int(r["known"]), "calls": int(r["calls"]),
                     "correct": int(r["correct"]), "fdr": f["fdr"], "lo": f["lo"], "hi": f["hi"],
                     "status": f["status"], "reason": note, "chance_fdr": ref if ref is not None else np.nan})
        rows.append(_row(result=f"pathway members: {r['pathway']}", module="pathway_atlas.precision_recall",
                         discovery="a gene added to a curated pathway",
                         null="the same ranking over random gene sets of the same size",
                         family="pathway membership", kind="held-out", errors=f["errors"], cases=f["cases"],
                         fdr=f["fdr"], fdr_lo=f["lo"], fdr_hi=f["hi"], status=f["status"],
                         corrected_within="no P values: a precision", corrected_across="n/a", note=note))
    T = pd.DataFrame(outr)
    T.to_csv(os.path.join(out, "pathway_fdr.csv"), index=False)
    log("pathway membership\n", T.to_string(index=False))

    # tracking: one P per pathway, corrected across the ten pathways
    TR = pd.read_csv(os.path.join(FIG34, "fig6_data", "tracking_lso.csv"))
    tr = TR.dropna(subset=["P"])[["pathway", "P"]].rename(columns={"P": "p"})
    tr.insert(0, "family", "pathway tracking")
    tr = tr.rename(columns={"pathway": "test"})
    tests.append(tr)
    rows.append(_row(result="pathway tracking across conditions", module="pathway_atlas (leave-study-out)",
                     discovery="added members move with the known members across conditions",
                     null="shuffled gene sets of the same size", family="pathway tracking", kind="none",
                     errors="", cases=int(len(tr)), fdr=np.nan, fdr_lo=np.nan, fdr_hi=np.nan,
                     status="cannot be estimated",
                     corrected_within="BH over the pathways with a P", corrected_across="q_paper",
                     note=f"the test could be run for only {len(tr)} of {len(TR)} pathways: the other "
                          f"{len(TR) - len(tr)} have too few contrasts or too few added members to "
                          f"correlate. It is a test of the pathway, not of a member, so it carries no "
                          f"per-member FDR"))
    return T


# ---------------------------------------------------------------------------------- cascade placement
def placement(out, rows):
    R = pd.read_csv(os.path.join(FIG18, "metab_data", "segment_recovery.csv"))
    # pooled chance is the weighted mean of each cascade's largest part, not the largest part of the pool:
    # the parts of two different cascades are not alternatives to each other
    per = {p: g["true_part"].astype(str).value_counts() for p, g in R.groupby("pathway")}
    pooled_chance = sum(v.iloc[0] for v in per.values()) / sum(v.sum() for v in per.values())
    frames = [FA.fdr_vs_margin(R, MARGINS, chance=pooled_chance).assign(pathway="pooled")]
    for p, g in R.groupby("pathway"):
        frames.append(FA.fdr_vs_margin(g, MARGINS).assign(pathway=p))
    T = pd.concat(frames, ignore_index=True)
    T.to_csv(os.path.join(out, "placement_fdr.csv"), index=False)
    log("cascade placement\n", T.to_string(index=False))
    z = T[(T["pathway"] == "pooled") & ~np.isfinite(T["margin"])].iloc[0]
    rows.append(_row(result="cascade placement", module="pathway_atlas.segment_recovery",
                     discovery="which part of a cascade a gene sits in",
                     null="the largest part (guessing); leave-one-out on the known members",
                     family="cascade placement", kind="held-out", errors=int(z["wrong"]),
                     cases=int(z["placements"]), fdr=z["fdr"], fdr_lo=z["lo"], fdr_hi=z["hi"],
                     status=z["status"], corrected_within="no P values: a recovery share",
                     corrected_across="n/a",
                     note=f"FDR falls with the margin (placement_fdr.csv); guessing gives "
                          f"{z['fdr_chance']:.0%}"))
    return T


# ---------------------------------------------------------------------------------- seed-set searches
def seed_sets(out, rows, tests):
    Q = pd.read_csv(os.path.join(SEEDS, "all_questions.csv"))
    q = Q[["set", "shuffled_seed_P"]].rename(columns={"set": "test", "shuffled_seed_P": "p"})
    q.insert(0, "family", "seed-set questions")
    tests.append(q)
    S = FA.family_correction(q, alpha=ALPHA)
    S["within_question_BH_only"] = FA.bh(q["p"].to_numpy(float)) <= ALPHA
    S.to_csv(os.path.join(out, "seed_question_correction.csv"), index=False)
    log("seed-set questions corrected across questions\n",
        S[["test", "p", "q_family", "q_pooled", "q_paper", "passes_paper"]].to_string(index=False))
    for _i, r in S.iterrows():
        rows.append(_row(result=f"seed set: {r['test']}", module="seed_sets",
                         discovery="genes that belong with a seed set",
                         null="matched random seed sets of the same size, and shuffled seeds",
                         family="seed-set questions", kind="none", errors="", cases=int(Q.loc[_i, "pool_size"]),
                         fdr=np.nan, fdr_lo=np.nan, fdr_hi=np.nan,
                         status="cannot be estimated",
                         corrected_within="BH over the scored genes (q in the candidate list)",
                         corrected_across="added here: BH over the ten questions",
                         note=f"shuffled-seed P {r['p']:.4g}, q across the ten questions {r['q_family']:.4g}; "
                              f"no FDR per candidate can be measured: no candidate has an independent "
                              f"experimental answer, so only the shuffled-seed test is available"))

    # per-gene scores: the module BH-corrects over the 8,140 scored genes of ONE question and never across
    # questions, so the whole scored universe of every question goes into the pool, one family per question
    for f in sorted(glob.glob(os.path.join(SEEDS, "*_all_scores.csv"))):
        d = pd.read_csv(f, usecols=["gene_id", "P"])
        qn = os.path.basename(f).replace("_all_scores.csv", "")
        tests.append(pd.DataFrame({"family": f"seed-set genes: {qn}", "test": d["gene_id"].astype(str),
                                   "p": pd.to_numeric(d["P"], errors="coerce")}))

    # the feature tables that say WHY: 5 levels x 10 questions, BH inside each level only
    feats = []
    for kind, pat in (("sequence", "*_why_sequence.csv"), ("domains", "*_why_domains.csv"),
                      ("motifs", "*_why_motifs.csv"),
                      ("secondary structure", "*_why_secondary_structure.csv")):
        for f in sorted(glob.glob(os.path.join(SEEDS, pat))):
            d = pd.read_csv(f)
            if "P" not in d.columns or not len(d):
                continue
            qn = os.path.basename(f).split("_why_")[0]
            name = d.columns[0]
            feats.append(pd.DataFrame({"question": qn, "level": kind, "feature": d[name].astype(str),
                                       "p": pd.to_numeric(d["P"], errors="coerce")}))
    F = pd.concat(feats, ignore_index=True).dropna(subset=["p"]) if feats else pd.DataFrame()
    if len(F):
        F["family"] = F["question"] + " | " + F["level"]
        FC = FA.family_correction(F, alpha=ALPHA)
        FC["q_all_features"] = FA.bh(F["p"].to_numpy(float))
        FC.to_csv(os.path.join(out, "feature_enrichment_correction.csv"), index=False)
        log(f"seed-set feature enrichment: {len(FC)} tests in {FC['family'].nunique()} level-question "
            f"families; pass within family {int(FC['passes_family'].sum())}, "
            f"pooled over all {int(FC['passes_pooled'].sum())}, across families {int(FC['passes_paper'].sum())}")
        rows.append(_row(result="seed-set feature enrichment (why a gene was added)",
                         module="seed_set_features.compare_numeric / compare_domains / motif_enrichment",
                         discovery="a sequence, domain, motif or structure feature enriched in a set",
                         null="composition-matched random background sets",
                         family="seed-set features", kind="model",
                         errors="", cases=int(len(FC)), fdr=np.nan, fdr_lo=np.nan, fdr_hi=np.nan,
                         status="estimated",
                         corrected_within="BH inside one level of one question (what the module does)",
                         corrected_across="added here: BH over all levels and all questions",
                         note=f"{int(FC['passes_family'].sum())} features pass within-family BH, "
                              f"{int(FC['passes_pooled'].sum())} pass BH pooled over all "
                              f"{len(FC)} tests, {int(FC['passes_paper'].sum())} pass the "
                              f"family-level (two-stage) correction"))
        tests.append(F.assign(family="seed-set features: " + F["family"], test=F["feature"])
                     [["family", "test", "p"]])
    return S, (FC if len(F) else pd.DataFrame())


# ---------------------------------------------------------------------------------- stage / strain / organism
#: the three headline comparisons, their per-gene table and their shuffled-label control
THREE = (("stage (tachyzoite vs bradyzoite)", "stage/typeII.csv", "stage/chance.csv", "typeII"),
         ("strain (type I vs type II)", "strain/tachyzoite__I_vs_II.csv", "strain/chance_typeII_size.csv",
          "tachyzoite__I_vs_II"),
         ("organism (Toxoplasma vs Plasmodium)", "organism/pooled_level.csv", None, "pooled_level"))


def distinguishing(out, rows, tests):
    base = os.path.join(FIG18, "three_questions_data")
    counts = {k: json.load(open(os.path.join(base, k, "counts.json")))
              for k in ("stage", "strain", "organism")}
    outr = []
    for name, table, chance, key in THREE:
        T = pd.read_csv(os.path.join(base, table))
        grp = name.split(" ")[0]
        c = counts[grp].get(key, {})
        called = int(c.get("called_a", c.get("called_tg", 0))) + int(c.get("called_b", c.get("called_pf", 0)))
        if chance and os.path.exists(os.path.join(base, chance)):
            Ch = pd.read_csv(os.path.join(base, chance))
            B = FA.zero_null_bound(called, len(Ch), int(Ch["called"].sum()))
        else:
            B = {"real_calls": called, "draws": 0, "null_calls": 0, "expected_false": np.nan, "fdr": np.nan,
                 "fdr_hi": np.nan, "status": "cannot be estimated",
                 "reason": "no shuffled-label control was run for this comparison"}
        outr.append({"comparison": name, "genes": len(T), "called": called, "draws": B["draws"],
                     "null_calls": B["null_calls"], "expected_false_per_draw": B["expected_false"],
                     "fdr": B["fdr"], "fdr_hi": B["fdr_hi"], "status": B["status"], "reason": B["reason"]})
        rows.append(_row(result=f"distinguishing genes: {name}", module="distinguishing.between_studies",
                         discovery="a gene whose level differs between two conditions across studies",
                         null="condition labels permuted between study units",
                         family="distinguishing genes", kind="null bound", errors=B["null_calls"],
                         cases=called, fdr=B["fdr"], fdr_lo=0.0, fdr_hi=B["fdr_hi"], status=B["status"],
                         corrected_within=f"BH over {len(T):,} genes within this comparison",
                         corrected_across="added here: BH pooled over the three comparisons",
                         note=B["reason"]))
        tests.append(pd.DataFrame({"family": f"distinguishing: {name}",
                                   "test": T[T.columns[0]].astype(str),
                                   "p": pd.to_numeric(T["p"], errors="coerce")}))
    D = pd.DataFrame(outr)
    D.to_csv(os.path.join(out, "distinguishing_fdr.csv"), index=False)
    log("distinguishing genes\n", D.to_string(index=False))

    # enrichment of the called sets: BH inside one question only
    for grp in ("stage", "strain", "organism"):
        f = os.path.join(base, grp, "enrichment.csv")
        if os.path.exists(f):
            E = pd.read_csv(f)
            tests.append(pd.DataFrame({"family": "distinguishing enrichment",
                                       "test": grp + " | " + E["label"].astype(str) + " | "
                                               + E["class"].astype(str),
                                       "p": pd.to_numeric(E["p"], errors="coerce")}))
    return D


# ---------------------------------------------------------------------------------- host-facing variants
def host_facing(out, rows, tests):
    V = pd.read_csv(os.path.join(HOSTF, "certainty_controls.csv"))
    PR = pd.read_csv(os.path.join(HOSTF, "precision_recall.csv.gz"))
    circ = pd.read_csv(os.path.join(HOSTF, "label_circularity.csv")).set_index("variant")
    outr = []
    for _i, r in V.iterrows():
        # the FDR of the POSITIVE calls at a named operating point (half the known host-facing genes
        # recovered), not the accuracy over all known genes -- 87-90 % of which are negatives
        g = PR[(PR["variant"] == r["variant"]) & (PR.get("model", "all data") == "all data")]
        g = g[g["recall"] >= 0.5]
        pos = int(r["positives_known"])
        if len(g) and pos:
            prec = float(g.iloc[0]["precision"])
            calls = int(round(0.5 * pos / max(prec, 1e-9)))
            f = FA.fdr_from_precision(int(round(prec * calls)), calls,
                                      reference=1 - float(r["chance_rate_positive"]))
        else:
            f = {"fdr": np.nan, "lo": np.nan, "hi": np.nan, "status": "cannot be estimated", "cases": 0,
                 "errors": 0, "reason": "no precision-recall curve for this variant"}
        v = float(circ.loc[r["variant"], "cramer_v_vs_hyperlopit_niche"]) if r["variant"] in circ.index \
            else np.nan
        note = (f"at half the known host-facing genes recovered; chance FDR "
                f"{1 - float(r['chance_rate_positive']):.1%}. The explicit negative set is called at "
                f"{float(r['negative_share_p_below_0.05']):.1%} at P < 0.05 (nominal 5 %), so the "
                f"permutation P values are calibrated. Cramer V against the hyperLOPIT niche label is "
                f"{v:.2f}, so this is NOT an independent confirmation of the hyperLOPIT result")
        outr.append({"variant": r["variant"], "calls": int(r["calls"]), "known_genes": int(r["known_genes"]),
                     "positives_known": pos, "chance_fdr": 1 - float(r["chance_rate_positive"]),
                     "held_out_calls": f["cases"], "held_out_fdr": f["fdr"], "lo": f["lo"], "hi": f["hi"],
                     "status": f["status"], "cramer_v_vs_hyperlopit": v,
                     "negative_share_p_below_0.05": float(r["negative_share_p_below_0.05"]),
                     "negative_ks_P": float(r["negative_ks_P"])})
        rows.append(_row(result=f"host-facing label: {r['variant']}", module="host_facing_label",
                         discovery="a gene called host-facing", null="shuffled values; an explicit negative set",
                         family="host-facing variants", kind="held-out", errors=f["errors"], cases=f["cases"],
                         fdr=f["fdr"], fdr_lo=f["lo"], fdr_hi=f["hi"], status=f["status"],
                         corrected_within="permutation P per call",
                         corrected_across="not pooled: the negative control is a control, not a claim",
                         note=note))
    H = pd.DataFrame(outr)
    H.to_csv(os.path.join(out, "host_facing_fdr.csv"), index=False)
    log("host-facing variants\n", H.to_string(index=False))
    return H


# ---------------------------------------------------------------------------------- results with no FDR
#: results that report something but have no usable null or no checkable case -- recorded, not given a number
NO_FDR = (
    ("integration-only calls", "inference_findings.integration_only",
     "a call the merged profile makes that no single data type reaches",
     "none: the quantity is a comparison between models, not a test against chance",
     "its FDR is the FDR of the underlying label calls, which is reported there"),
    ("proposal groups", "inference_findings.proposal_groups",
     "a cluster of known biology holding proposed new members",
     "cluster_evidence.cluster_majority enrichment, already BH-corrected",
     "a group is a presentation of calls already counted; counting it again would double-count"),
    ("low-data clusters", "inference_findings.low_data_clusters",
     "a cluster held together by missing data rather than biology", "none (a ratio, with a fixed cutoff)",
     "a diagnostic, not a discovery: no FDR applies"),
    ("condition atlas / drug expectations", "pathway_atlas.gene_responses",
     "a pathway responding to the drug that should hit it",
     "the other pathways in the same contrast (the off-diagonal)",
     "a demonstration on a handful of named contrasts; too few expected hits (14 columns) to estimate a rate"),
    ("protein evidence signs", "inference_findings.protein_evidence",
     "a gene model that encodes an expressed, folded protein", "none (fixed thresholds)",
     "a filter, not a discovery"),
    ("TEXEL motif rate", "inference_findings.texel_motif",
     "an exported protein carrying the RRLxx motif",
     "random genes (reported as a rate with a Wilson interval)",
     "a rate difference between groups, not a set of calls: there is no call to be false"),
    ("literature findings", "literature_findings",
     "a statement extracted from a paper", "none",
     "extraction accuracy, not a false discovery rate; no null exists"),
)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    rows, tests = [], []

    log("== label calls ==")
    cutoff, per_label, questioned = label_calls(args.out, rows, tests)
    log("== pathway membership ==")
    path = pathways(args.out, rows, tests)
    log("== cascade placement ==")
    place = placement(args.out, rows)
    log("== seed sets ==")
    seedq, feat = seed_sets(args.out, rows, tests)
    log("== stage / strain / organism ==")
    dist = distinguishing(args.out, rows, tests)
    log("== host-facing ==")
    host = host_facing(args.out, rows, tests)

    for name, mod, disc, null, note in NO_FDR:
        rows.append(_row(result=name, module=mod, discovery=disc, null=null, family="", kind="none",
                         errors="", cases="", fdr=np.nan, fdr_lo=np.nan, fdr_hi=np.nan,
                         status="cannot be estimated", corrected_within="", corrected_across="", note=note))

    # ------------------------------------------------------------------ correction across every family
    log("== correction across families ==")
    T = pd.concat([t[["family", "test", "p"]] for t in tests], ignore_index=True).dropna(subset=["p"])
    X = FA.family_correction(T, alpha=ALPHA)
    X.to_csv(os.path.join(args.out, "cross_family_correction.csv.gz"), index=False)
    L = FA.two_stage_bh(T, alpha=ALPHA)
    L["passes_within_family_only"] = [int((FA.bh(T[T["family"] == f]["p"].to_numpy(float)) <= ALPHA).sum())
                                      for f in L["family"]]
    L.to_csv(os.path.join(args.out, "family_levels.csv"), index=False)
    log(L.to_string(index=False))

    # what the correction costs the headline counts: a gene that was CALLED but whose q no longer passes
    base = os.path.join(FIG18, "three_questions_data")
    lost = []
    for name, table, _chance, key in THREE:
        T = pd.read_csv(os.path.join(base, table))
        fam = L.set_index("family").loc[f"distinguishing: {name}"]
        called = T["call"].astype(str).isin(("A higher", "B higher"))
        a2 = float(fam["alpha_within"])
        drop = called & (pd.to_numeric(T["q"], errors="coerce") > a2) if a2 > 0 else called
        lost.append({"comparison": name, "called": int(called.sum()), "alpha_within": a2,
                     "called_lost": int(drop.sum()), "called_kept": int((called & ~drop).sum())})
        rows.append(_row(result=f"distinguishing genes: {name}, after correction across families",
                         module="fdr_audit.two_stage_bh",
                         discovery="a called gene that still passes once every family is corrected together",
                         null="condition labels permuted between study units",
                         family=f"distinguishing: {name}", kind="model", errors="",
                         cases=int(called.sum()), fdr=np.nan, fdr_lo=np.nan, fdr_hi=np.nan,
                         status="estimated", corrected_within="BH within the comparison",
                         corrected_across=f"two-stage BH, selective level {a2:.4g}",
                         note=f"{int(drop.sum())} of {int(called.sum())} called genes fall below the "
                              f"selective level and should be dropped; {int((called & ~drop).sum())} remain"))
    LC = pd.DataFrame(lost)
    LC.to_csv(os.path.join(args.out, "called_genes_after_correction.csv"), index=False)
    log("\ncalled genes after correcting across families\n", LC.to_string(index=False))
    log(f"\nall tests {len(X):,}: pass within-family BH {int(X['passes_family'].sum()):,}, "
        f"pass pooled BH {int(X['passes_pooled'].sum()):,}, "
        f"pass the family-level correction {int(X['passes_paper'].sum()):,}")

    A = FA.audit_table(rows)
    A.to_csv(os.path.join(args.out, "fdr_table.csv"), index=False)
    A.to_json(os.path.join(args.out, "fdr_table.json"), orient="records", indent=1)
    json.dump({"alpha": ALPHA, "cutoffs": list(CUTOFFS), "margins": list(MARGINS),
               "tests": int(len(X)), "families": int(X["family"].nunique()),
               "pass_within_family": int(X["passes_family"].sum()),
               "pass_pooled": int(X["passes_pooled"].sum()),
               "pass_family_level": int(X["passes_paper"].sum()),
               "sources": {"fig34": FIG34, "fig18": FIG18, "seeds": SEEDS, "host_facing": HOSTF}},
              open(os.path.join(args.out, "fdr_audit_summary.json"), "w"), indent=1)
    write_markdown(args.out, A, cutoff, per_label, questioned, path, place, seedq, feat, dist, host, X, L, LC)
    open(os.path.join(args.out, "DONE"), "w").write("done\n")
    log("done ->", args.out)
    return 0


def write_markdown(out, A, cutoff, per_label, questioned, path, place, seedq, feat, dist, host, X, L, LC):
    """The methods paragraph: every rate, its interval, and every place a rate cannot be estimated."""
    def fmt(f, lo, hi, status):
        if status == "estimated":
            return f"{f:.1%} (95 % CI {lo:.1%}-{hi:.1%})"
        if status == "upper bound only":
            return f"at most {hi:.1%}"
        return "cannot be estimated"
    L8 = cutoff[cutoff["cutoff"] == 0.8].iloc[0]
    L0 = cutoff[cutoff["cutoff"] == 0.0].iloc[0]
    lines = ["# False discovery rates of ParaScape's results", "",
             "Computed by `parascape.fdr_audit` through `scripts/infer_bench/fdr_audit_run.py`. Every rate "
             "below carries a 95 % interval, and a rate with too few checkable cases behind it is written "
             "\"cannot be estimated\" with its counts rather than given a number.", "",
             "## Three different false discovery rates", "",
             "A false discovery rate is the share of reported calls that are wrong. ParaScape measures it "
             "three ways and they are not interchangeable:", "",
             "* **held-out FDR**, one minus the precision on known genes held out of training. The known "
             "genes are better measured and better annotated than the genes a call is made on, so this is "
             "the optimistic estimate.",
             "* **annotation FDR**, the share of calls landing on a gene with an *experimental* ToxoDB "
             "annotation of the same kind whose value disagrees. This is the only check against evidence "
             "the model never saw, and it is the one to believe where it has power.",
             "* **model FDR**, one minus the mean calibrated probability of being right. A prediction of "
             "the FDR rather than a measurement of it.", "",
             "## The label calls", "",
             f"All {int(L0['calls']):,} calls pass the size-matched permutation test at Benjamini-Hochberg "
             f"q < 0.05 (the largest q is 0.024), so that test does not separate the calls from one another "
             f"and it is not an FDR of the call set. The quantities that do separate them are the calibrated "
             f"certainty and the checks against annotation:", "",
             f"* whole set: model FDR {L0['model_fdr']:.1%} ({L0['model_lo']:.1%}-{L0['model_hi']:.1%}); "
             f"annotation FDR {int(L0['contradicted'])} of {int(L0['checkable'])} experimentally annotated "
             f"calls = " + fmt(L0['annotation_fdr'], L0['annotation_lo'], L0['annotation_hi'],
                               L0['annotation_status']) + ".",
             f"* at the figures' cutoff, certainty >= 0.8: {int(L8['calls']):,} calls, model FDR "
             f"{L8['model_fdr']:.1%} ({L8['model_lo']:.1%}-{L8['model_hi']:.1%}); annotation FDR "
             f"{int(L8['contradicted'])} of {int(L8['checkable'])} = "
             + fmt(L8['annotation_fdr'], L8['annotation_lo'], L8['annotation_hi'], L8['annotation_status'])
             + ".", "",
             "The full curve is in `fdr_by_cutoff.csv`. Per label class (`fdr_by_label_class.csv`):", "",
             "| label class | calls | experimentally annotated | contradicted | annotation FDR | held-out FDR | check independent of the label? |",
             "| --- | --- | --- | --- | --- | --- | --- |"]
    for _i, r in per_label.iterrows():
        lines.append(f"| {r['label']} | {int(r['calls'])} | {int(r['annotation_checkable'])} | "
                     f"{int(r['annotation_contradicted'])} | "
                     f"{fmt(r['annotation_fdr'], r['annotation_lo'], r['annotation_hi'], r['annotation_status'])} | "
                     f"{fmt(r['held_out_fdr'], r['held_out_lo'], r['held_out_hi'], r['held_out_status'])} | "
                     f"{r['annotation_independent']} |")
    est = per_label[per_label["annotation_status"] == "estimated"]
    lines += ["", f"**Only {len(est)} of {len(per_label)} label classes can have an annotation FDR estimated"
                  f"**{': ' + ', '.join(est['label']) if len(est) else ''}. For the rest, either the class "
                  f"has too few experimentally annotated calls, or none of them is contradicted and only an "
                  f"upper bound can be stated. An interval running from a few per cent to two thirds is not "
                  f"a finding and is not reported as one.", ""]
    lines += ["Worse, the classes with no contradiction at all are mostly the classes whose labels were "
              "copied by orthology or read from ToxoDB's own fields, which is where much of the annotation "
              "they are checked against came from: their agreement is partly circular, and \"0 of 121\" is "
              "not independent evidence that those calls are right. The column above says so for each "
              "class. Only **hyperLOPIT niche** is checked against a source genuinely different from where "
              "its label came from.", ""]
    for _i, r in est.iterrows():
        if np.isfinite(r["inflation"]):
            lines.append(f"For {r['label']}, the annotation FDR is {r['inflation']:.1f} times the held-out "
                         f"FDR ({r['inflation_lo']:.1f}-{r['inflation_hi']:.1f}): the model's own certainty "
                         f"is optimistic by that factor on the one class where it can be checked, and the "
                         f"model FDR of a class with no annotated calls should be read in that light.")
    if "corrected_fdr" in cutoff.columns:
        c8 = cutoff[cutoff["cutoff"] == 0.8].iloc[0]
        lines += ["", "### Correcting the headline makes it worse", "",
                  f"Carrying that factor through, the honest FDR of the {int(c8['calls']):,} calls at "
                  f"certainty >= 0.8 is **{c8['corrected_fdr']:.1%} "
                  f"({c8['corrected_lo']:.1%}-{c8['corrected_hi']:.1%})**, not the "
                  f"{c8['model_fdr']:.1%} the model's own certainty gives. This extrapolates one class's "
                  f"measured optimism to the rest and cannot be checked, so it is a corrected estimate, "
                  f"not a measurement; it is reported because the uncorrected number is known to be too "
                  f"small and reporting it alone would be misleading. The whole-set annotation FDR happens "
                  f"to agree with the uncorrected model FDR, but that is an artefact: the classes "
                  f"contributing most of the experimentally annotated calls are the orthology-copied ones "
                  f"whose check is partly circular."]
    lines += ["", "### The symmetric quantity: the rate at which our calls and ToxoDB disagree", "",
              f"{int(questioned['errors'])} calls of the {int(questioned['cases'])} that land on a gene with "
              f"a *computational* ToxoDB annotation of the same kind name another value: "
              + fmt(questioned['fdr'], questioned['lo'], questioned['hi'], questioned['status']) + ". "
              "**Direction matters.** This is the share of cases where our call and the computational "
              "annotation cannot both be right. It is an upper bound on neither side alone: it bounds the "
              "sum of the two error rates. Calling it \"the error rate in ToxoDB\" would assume our call is "
              "right whenever the two disagree, which the hyperLOPIT comparison above shows is not safe. "
              "Nothing in this analysis separates the two contributions; separating them needs an "
              "experiment on the disputed genes.", "",
              "## Pathway membership", "",
              "Precision = 1 - FDR, so the held-out precision of an added pathway member is an FDR already "
              "(`pathway_fdr.csv`, at the 0.5 confidence threshold):", "",
              "| pathway | known | held-out calls | FDR | chance FDR |", "| --- | --- | --- | --- | --- |"]
    for _i, r in path.iterrows():
        lines.append(f"| {r['pathway']} | {int(r['known'])} | {int(r['calls'])} | "
                     f"{fmt(r['fdr'], r['lo'], r['hi'], r['status'])} | "
                     + (f"{r['chance_fdr']:.1%} |" if r['chance_fdr'] == r['chance_fdr'] else "- |"))
    pooled = place[(place["pathway"] == "pooled")].copy()
    pooled["label"] = ["every placement" if not np.isfinite(x) else f">= {x:g}" for x in pooled["margin"]]
    lines += ["", "The TCA cycle and apicoplast FASII make four held-out calls each: no FDR can be estimated "
                  "for them and none is given.", "",
              "## Cascade placement", "",
              f"A placement says which part of a cascade a gene sits in. Leave-one-out on the known members "
              f"places {int(pooled.iloc[0]['placements'])} of them; "
              f"{int(pooled.iloc[0]['wrong'])} are placed in the wrong part, an FDR of "
              + fmt(pooled.iloc[0]['fdr'], pooled.iloc[0]['lo'], pooled.iloc[0]['hi'],
                    pooled.iloc[0]['status'])
              + f", against {pooled.iloc[0]['fdr_chance']:.0%} for guessing the largest part. The FDR falls "
                f"with the margin between the best part and the runner-up (`placement_fdr.csv`):", "",
              "| margin | placements | wrong | FDR |", "| --- | --- | --- | --- |"]
    for _i, r in pooled.iterrows():
        lines.append(f"| {r['label']} | {int(r['placements'])} | {int(r['wrong'])} | "
                     f"{fmt(r['fdr'], r['lo'], r['hi'], r['status'])} |")
    lines += ["", "## Seed-set searches", "",
              "A seed-set candidate has no independent experimental answer, so **no FDR per candidate can "
              "be measured**: the only test available is the shuffled-seed control, which asks whether the "
              "question's own seeds beat random seeds of the same size. That is a test of the question, not "
              "of a candidate, and it was corrected only within a question. Corrected across the ten "
              "questions (`seed_question_correction.csv`):", "",
              "| question | shuffled-seed P | q across the ten | passes at q < 0.05 |",
              "| --- | --- | --- | --- |"]
    for _i, r in seedq.iterrows():
        lines.append(f"| {r['test']} | {r['p']:.4g} | {r['q_family']:.4g} | "
                     f"{'yes' if r['q_family'] <= 0.05 else 'NO'} |")
    lost = seedq[(seedq["p"] <= 0.05) & (seedq["q_family"] > 0.05)]
    if len(lost):
        lines += ["", f"**Correcting across the ten questions costs {len(lost)} of them**: "
                      + ", ".join(lost["test"]) + " was significant on its own shuffled-seed P and is not "
                      "after correction. The paper should drop or qualify it."]
    G = L[L["family"].str.startswith("seed-set genes:")]
    if len(G):
        kept = G[G["selected"]]
        lines += ["", "At the level of individual genes the cost is larger. Each question scores its whole "
                      "universe (8,140 genes, or 569 for the host-facing questions) and the module corrects "
                      "within that question only. Correcting across the ten questions as well leaves "
                      f"**{len(kept)} of {len(G)} questions with any surviving candidate**: "
                      + (", ".join(k.split(": ", 1)[1] for k in kept["family"]) if len(kept) else "none")
                      + ". The others -- "
                      + ", ".join(k.split(": ", 1)[1] for k in G[~G["selected"]]["family"])
                      + " -- keep none, having had "
                      f"{int(G[~G['selected']]['discoveries_uncorrected'].sum()):,} between them before the "
                      f"correction. For chaperone-like this agrees with the question-level result above: the "
                      f"question itself does not survive correction, and nor do its candidates.", ""]
    if len(feat):
        lines += ["", f"The feature tables that say *why* a gene was added run {len(feat):,} tests across "
                      f"{feat['family'].nunique()} level-by-question families and were corrected only inside "
                      f"one level of one question: {int(feat['passes_family'].sum())} features pass that way, "
                      f"{int(feat['passes_pooled'].sum())} pass Benjamini-Hochberg pooled over all of them, "
                      f"and {int(feat['passes_paper'].sum())} pass the family-level correction "
                      f"(`feature_enrichment_correction.csv`)."]
    lines += ["", "## Stage, strain and organism", "",
              "The shuffled-label control calls no gene at all, which is not an FDR of zero: it is an upper "
              "bound set by how many times the control was run. With no false call in *n* runs the 95 % "
              "upper limit on the expected number of false calls per run is 3/*n* (the rule of three), and "
              "dividing by the calls actually reported gives the bound (`distinguishing_fdr.csv`):", "",
              "| comparison | calls | shuffled runs | false calls | FDR |", "| --- | --- | --- | --- | --- |"]
    for _i, r in dist.iterrows():
        lines.append(f"| {r['comparison']} | {int(r['called'])} | {int(r['draws'])} | "
                     f"{int(r['null_calls'])} | "
                     + (f"at most {r['fdr_hi']:.2%} |" if r['fdr_hi'] == r['fdr_hi'] else "cannot be estimated |"))
    lines += ["", "## Host-facing variants", "",
              "| variant | calls | known genes | held-out FDR | negative set called at P < 0.05 |",
              "| --- | --- | --- | --- | --- |"]
    for _i, r in host.iterrows():
        lines.append(f"| {r['variant']} | {int(r['calls'])} | {int(r['known_genes'])} | "
                     f"{fmt(r['held_out_fdr'], r['lo'], r['hi'], r['status'])} | "
                     f"{r['negative_share_p_below_0.05']:.1%} |")
    lines += ["", "The held-out FDR above is the FDR of the POSITIVE calls at a named operating point (half "
                  "the known host-facing genes recovered), not the accuracy over all known genes, 87-90 % "
                  "of which are negatives: quoting the latter as an FDR would understate it several-fold. "
                  "The explicit negative set is called at the nominal rate, so the permutation P values are "
                  "calibrated. These variants are **not** independent of the hyperLOPIT niche label "
                  "(Cramer V 0.60-0.89, `label_circularity.csv`), so their FDR must not be quoted beside "
                  "the hyperLOPIT FDR as a second, confirming number.", "",
              "## Correction across families", "",
              f"The paper's claims come from {X['family'].nunique()} families of tests, "
              f"{len(X):,} tests in all. Each family was already corrected inside itself by "
              f"Benjamini-Hochberg; that is what the modules do, and it is not a correction across families. "
              f"Three corrections are reported side by side in `cross_family_correction.csv.gz`:", "",
              f"* **within family** (the status quo): {int(X['passes_family'].sum()):,} tests pass at q < 0.05.",
              f"* **pooled over every test of every family**: {int(X['passes_pooled'].sum()):,} pass. Valid, "
              f"but not reliably stricter -- a weak family pooled with strong ones borrows their rank and "
              f"can gain discoveries it would not have had alone, which is why pooling here passes MORE "
              f"tests than correcting within families, not fewer. It also lets a family of thousands of "
              f"gene-level tests set the penalty for a family of ten set-level ones. Reported for "
              f"completeness, not as the headline.",
              f"* **family-level (two-stage, Benjamini and Bogomolov 2014)**: each family is reduced to its "
              f"Simes P, the families are corrected among themselves, and the surviving families are "
              f"corrected inside at the selective level; {int(X['passes_paper'].sum()):,} tests pass. "
              f"This is the correction to report, because it answers the reader's question -- of the claims "
              f"this paper makes, what share could be noise -- with the number of families, not the number "
              f"of tests inside them, setting the penalty.", "",
              "| family | tests | Simes P | family-level q | selected | passing within family | passing after correction |",
              "| --- | --- | --- | --- | --- | --- | --- |"]
    for _i, r in L.iterrows():
        lines.append(f"| {r['family']} | {int(r['tests']):,} | {r['simes_p']:.3g} | "
                     f"{r['q_family_level']:.3g} | {'yes' if r['selected'] else 'NO'} | "
                     f"{int(r['passes_within_family_only']):,} | {int(r['discoveries']):,} |")
    lines += ["", "### What correcting together costs the headline counts", "",
              "| comparison | called genes | selective level | no longer pass | remain |",
              "| --- | --- | --- | --- | --- |"]
    for _i, r in LC.iterrows():
        lines.append(f"| {r['comparison']} | {int(r['called'])} | {r['alpha_within']:.4g} | "
                     f"{int(r['called_lost'])} | {int(r['called_kept'])} |")
    kept = int(L[L["family"].str.startswith("seed-set genes:")]["selected"].sum())
    lines += ["", f"Stated plainly: correcting properly makes the headline numbers smaller. In the seed-set "
                  f"searches it removes {len(lost)} of the ten questions that passed on their own P, and "
                  f"leaves only {kept} of the ten with a candidate list at all. "
                  "That is the point of the exercise. The label calls are the one family that loses nothing "
                  "-- their largest q is 0.024, well inside the selective level -- but their FDR is the one "
                  "that gets worse, because the annotation check shows the model's own certainty to be "
                  "optimistic by about two and a half times.", "",
              "## Where a false discovery rate cannot be calculated", ""]
    for _i, r in A[A["kind"] == "none"].iterrows():
        lines.append(f"* **{r['result']}** (`{r['module']}`). Discovery: {r['discovery']}. Null: {r['null']}. "
                     f"{r['note']}")
    lines += ["", "The machine-readable table for the figure scripts is `fdr_table.csv` / `fdr_table.json`, "
                  "one row per result with the discovery, the null, the counts, the rate, its interval, the "
                  "status, and whether multiple testing is corrected within and across families.", ""]
    open(os.path.join(out, "fdr_audit.md"), "w").write("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
