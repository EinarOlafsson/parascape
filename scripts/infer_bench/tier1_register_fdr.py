"""Register the tier-1 checks in the FDR audit table, and say what the new family costs.

Einar's rule: every new rate goes into the FDR audit table, and the correction runs ACROSS families, so
adding tests changes the family count and the family-level penalty. This script does both and writes the
result into the tier-1 folder -- it does NOT overwrite the audit folder, which another run owns; it writes
`fdr_table_with_tier1.csv` beside the rows it adds, so the next `fdr_audit_run.py` can pick them up.

Two of the six checks produce a genuinely new measured error rate:

  compartment calls vs measured crosslinked pairs    a call that puts a crosslinked protein in a compartment
                                                     its partner cannot touch is an error (`ADJACENT` names
                                                     what "cannot touch" means), scored only on the pairs
                                                     with at least one predicted compartment
  compartment calls vs measured bait-prey pairs      the same, on IP-MS and proximity-labelling pairs from
                                                     studies of at most 500 genes

Both are one new family, "compartment calls vs measured pairs". The other four checks are not new rates:
the reliability diagram and the coverage curve are properties of a rate already in the table, the label
overlap is a qualifier on how far any of these rates is independent, and the withheld-structure recall is a
recall, not an error rate. They are registered as context rows with no FDR, which is what the table's
"cannot be estimated" status is for.

    python -I tier1_register_fdr.py [--tier1 DIR] [--audit DIR]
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
from parascape import fdr_audit as FA  # noqa: E402

TIER1 = "/media/carruthers/mnt2/parascape/tier1_2026_12_03"
AUDIT = "/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03"
#: the new family these rates belong to
FAMILY = "compartment calls vs measured pairs"
ALPHA = 0.05
#: pair sets, as the split file names them, and the short name used in the table
SETS = {"crosslinks (XL-MS, StarPath)": "crosslinked pairs (XL-MS)",
        "IP-MS / proximity bait-prey": "IP-MS bait-prey pairs",
        "proximity labelling bait-prey": "proximity-labelling bait-prey pairs"}


def binom_p(k: int, n: int, p0: float) -> float:
    """One-sided binomial P that `k` of `n` consistent pairs could come from a `p0` null (the shuffled
    compartments). The null is a measured share, so this is the test the new family contributes."""
    from scipy.stats import binomtest
    if not n or not np.isfinite(p0):
        return np.nan
    return float(binomtest(int(k), int(n), min(max(p0, 1e-12), 1 - 1e-12), alternative="greater").pvalue)


def rows(tier1: str, log) -> tuple:
    S = pd.read_csv(os.path.join(tier1, "data", "check3_split.csv"))
    N = pd.read_csv(os.path.join(tier1, "data", "check3_null.csv"))
    SU = pd.read_csv(os.path.join(tier1, "data", "check5_split.csv"))
    O = pd.read_csv(os.path.join(tier1, "data", "check2_label_overlap.csv"))
    C = pd.read_csv(os.path.join(tier1, "data", "check1_calibration.csv"))
    W = pd.read_csv(os.path.join(tier1, "data", "check6_withheld_structure.csv"))
    out, tests = [], []
    for key, name in SETS.items():
        d = S[(S["pair_set"] == key) & (S["side"] == "tests a call")].set_index("verdict")
        if not len(d):
            continue
        n = int(d.loc["incompatible", "of"])
        k = int(d.loc["incompatible", "pairs"])
        c = S[(S["pair_set"] == key) & (S["side"] == "both known")
              & (S["verdict"] == "consistent (same or adjacent)")]["share"]
        ceil = float(c.iloc[0]) if len(c) else np.nan
        nl = N[(N["pair_set"] == key) & (N["verdict"] == "consistent (same or adjacent)")]
        null = float(nl["null_mean"].iloc[0]) if len(nl) else np.nan
        r = FA.fdr_from_errors(k, n, reference=1 - null)
        out.append({"result": f"compartment calls: {name}", "module": "independent_checks."
                    "compartment_consistency / consistency_by_side",
                    "discovery": "a compartment call on a gene measured to touch another protein",
                    "null": "the same pairs with the compartment values shuffled among the genes that "
                            "carry one, every compartment keeping its size "
                            "(independent_checks.consistency_null, 500 shuffles)",
                    "family": FAMILY, "kind": "annotation", "errors": k, "cases": n, "fdr": r["fdr"],
                    "fdr_lo": r["lo"], "fdr_hi": r["hi"], "status": r["status"],
                    "corrected_within": f"BH over the {len(SETS)} pair sets", "corrected_across": "added here",
                    "note": f"incompatible pairs of the pairs with at least one PREDICTED compartment; the "
                            f"same pair set between two KNOWN hyperLOPIT markers is {100 * (1 - ceil):.1f} % "
                            f"incompatible, which is this pair set's ceiling; shuffled null "
                            f"{100 * (1 - null):.1f} % incompatible"})
        tests.append({"family": FAMILY, "test": name,
                      "p": binom_p(n - k, n, null)})
    # --- context rows: real results, but not error rates
    pooled = C[C["label"] == "all classes pooled"].set_index("score")
    out.append({"result": "label calls (all): is the stated certainty calibrated?",
                "module": "independent_checks.calibration_summary / inference_findings.reliability_curve",
                "discovery": "the probability of being right that each call is reported with",
                "null": "the same model with the labels shuffled among the labelled genes",
                "family": "label calls", "kind": "model", "errors": "",
                "cases": int(pooled.loc["calibrated", "genes"]), "fdr": "", "fdr_lo": "", "fdr_hi": "",
                "status": "cannot be estimated", "corrected_within": "not a test", "corrected_across": "",
                "note": f"expected calibration error {100 * pooled.loc['calibrated', 'ece']:.1f} % "
                        f"(uncalibrated model score {100 * pooled.loc['raw model score', 'ece']:.1f} %); mean "
                        f"stated {100 * pooled.loc['calibrated', 'mean_predicted']:.1f} % against "
                        f"{100 * pooled.loc['calibrated', 'observed']:.1f} % observed on held-out known "
                        f"genes. A property of the model FDR above, not a second rate"})
    n_ind = int(O["independent_in_kind"].sum())
    tot = int(O["checked_calls"].sum())
    same = int((O["route_overlap"] * O["checked_calls"]).sum())
    out.append({"result": "annotation FDR: how independent is the annotation that checks a call?",
                "module": "independent_checks.label_overlap",
                "discovery": "the ToxoDB annotation each checked call is compared with",
                "null": "", "family": "label calls", "kind": "annotation", "errors": "", "cases": tot,
                "fdr": "", "fdr_lo": "", "fdr_hi": "", "status": "cannot be estimated",
                "corrected_within": "not a test", "corrected_across": "",
                "note": f"0 of {tot} checked calls land on a gene that also trains its class (calls are made "
                        f"only on unlabelled genes); {same} of {tot} ({100 * same / tot:.0f} %) are checked "
                        f"through the route that produced the training label, so their annotation FDR is "
                        f"optimistic. Independent in kind: {n_ind} of {len(O)} label classes "
                        f"({', '.join(O.loc[O['independent_in_kind'], 'label'])})"})
    q = SU[(SU["conflict_set"] == "questioned (computational annotation)")].set_index("class")
    out.append({"result": "annotation questioned (the 37): is the annotation itself sound?",
                "module": "independent_checks.suspect_annotation / suspect_split",
                "discovery": "the existing annotation a call contradicts",
                "null": "", "family": "label calls", "kind": "annotation",
                "errors": int(q.loc["never measured on this gene (any class above)", "conflicts"]),
                "cases": int(q.loc["never measured on this gene (any class above)", "of"]),
                "fdr": q.loc["never measured on this gene (any class above)", "share"],
                "fdr_lo": q.loc["never measured on this gene (any class above)", "lo"],
                "fdr_hi": q.loc["never measured on this gene (any class above)", "hi"],
                "status": "estimated", "corrected_within": "not a test: a measured share",
                "corrected_across": "",
                "note": f"a decomposition of the 37, NOT a second rate: "
                        f"{int(q.loc['known to be wrong (paper or referenced comment)', 'conflicts'])} of 37 "
                        f"contradict an annotation a paper or a referenced curator comment already says is "
                        f"wrong; {int(q.loc['automatic transfer only', 'conflicts'])} contradict one carrying "
                        f"no measured evidence code at all. The 37 still bound the SUM of our error rate and "
                        f"the annotation's, and this does not separate them"})
    xl = W[(W["pairs"] == "crosslinks") & (W["null"] == "same genes, random partners")]
    if len(xl):
        x = xl.iloc[0]
        out.append({"result": "crosslinked pairs recovered by a map built without interaction data",
                    "module": "cluster_validation.withheld_structure / pair_recall_same_genes",
                    "discovery": "two crosslinked proteins landing in one module",
                    "null": "random pairs between the same genes on the same partition "
                            "(cluster_validation.pair_recall_same_genes, 30 draws per seed)",
                    "family": "", "kind": "none", "errors": "", "cases": int(x["n"]), "fdr": "",
                    "fdr_lo": "", "fdr_hi": "", "status": "cannot be estimated",
                    "corrected_within": "not a test: a recall", "corrected_across": "",
                    "note": f"{x['kept_pct']:.1f} % of {int(x['n'])} crosslinked pairs share a module "
                            f"({x['kept_pct_min']:.1f}-{x['kept_pct_max']:.1f} % over 3 seeds) against "
                            f"{x['null_pct']:.1f} % for random pairs between the same genes, with "
                            f"{x['withheld']} removed from the gene table first. A recall, not an error "
                            f"rate, so it carries no FDR"})
    return pd.DataFrame(out), pd.DataFrame(tests)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tier1", default=TIER1)
    ap.add_argument("--audit", default=AUDIT)
    args = ap.parse_args(argv)
    log = lambda m: print(m, flush=True)  # noqa: E731
    new, tests = rows(args.tier1, log)
    A = FA.audit_table(new.to_dict("records"))
    A.to_csv(os.path.join(args.tier1, "fdr_rows_tier1.csv"), index=False)
    log("new rows:\n" + A[["result", "family", "errors", "cases", "fdr", "status"]].to_string(index=False))
    old = pd.read_csv(os.path.join(args.audit, "fdr_table.csv"))
    merged = pd.concat([old[~old["result"].isin(set(A["result"]))], A], ignore_index=True)
    merged.to_csv(os.path.join(args.tier1, "fdr_table_with_tier1.csv"), index=False)
    log(f"\nfdr_table: {len(old)} rows -> {len(merged)} with the tier-1 rows")
    # --- what the new family costs: the family-level correction, before and after
    X = pd.read_csv(os.path.join(args.audit, "cross_family_correction.csv.gz"))
    tests = tests.dropna(subset=["p"])
    before = FA.two_stage_bh(X[["family", "test", "p"]], alpha=ALPHA)
    after = FA.two_stage_bh(pd.concat([X[["family", "test", "p"]], tests], ignore_index=True), alpha=ALPHA)
    cmp = before[["family", "tests", "simes_p", "q_family_level", "selected", "discoveries"]].merge(
        after[["family", "q_family_level", "selected", "discoveries"]], on="family",
        suffixes=("_before", "_after"), how="outer")
    cmp.to_csv(os.path.join(args.tier1, "family_levels_with_tier1.csv"), index=False)
    moved = cmp[(cmp["selected_before"].fillna(False) != cmp["selected_after"].fillna(False))
                | (cmp["discoveries_before"].fillna(0) != cmp["discoveries_after"].fillna(0))]
    log(f"families {before['family'].nunique()} -> {after['family'].nunique()}; "
        f"discoveries {int(before['discoveries'].sum()):,} -> {int(after['discoveries'].sum()):,}")
    log("families whose verdict or count changed:\n"
        + (moved.to_string(index=False) if len(moved) else "  none"))
    nf = after[after["family"] == FAMILY]
    if len(nf):
        log(f"\nthe new family: Simes P {nf['simes_p'].iloc[0]:.3g}, family-level q "
            f"{nf['q_family_level'].iloc[0]:.3g}, selected {bool(nf['selected'].iloc[0])}, "
            f"{int(nf['discoveries'].iloc[0])} of {int(nf['tests'].iloc[0])} pair sets pass")
    json.dump({"rows_added": len(A), "families_before": int(before["family"].nunique()),
               "families_after": int(after["family"].nunique()),
               "discoveries_before": int(before["discoveries"].sum()),
               "discoveries_after": int(after["discoveries"].sum()),
               "changed_families": moved["family"].tolist(),
               "new_family": nf.round(6).to_dict("records")},
              open(os.path.join(args.tier1, "fdr_registration.json"), "w"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
