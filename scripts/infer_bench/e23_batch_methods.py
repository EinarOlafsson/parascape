"""E23: can study identity be normalised away without taking the biology with it?

Einar 2026-12-03: "have we tried ways to reduce this identity explains 64.5 % of variance ... should we
not test out a few methods and use whatever reduces identity based variance, so optimize for as low
identity based variance as possible by testing an array of methods?"

Two answers are settled before this script runs and are recorded here so the result is read correctly.

* **Per-sample scaling is already absorbed.** `cluster_all.block` z-scores every column across genes,
  so housekeeping-gene normalisation, upper quartile, DESeq median-of-ratios and edgeR TMM -- all
  per-column affine -- change nothing downstream, exactly (`tests/test_batch_methods.py`). They are
  not benchmarked because they cannot differ, not because they were not considered.
* **Lowest study variance is the wrong objective.** Only 31 of 133 passing studies hold a matched
  internal control, so for the rest the stage, strain or treatment contrast IS a between-study
  difference. Representation b (z-score within study) already shows the consequence: study variance
  3.6e-12, the lowest obtainable, and the WORST held-out label recovery of four (E22).

So each arm reports study variance AND held-out label recovery, and the arm that wins is the one with
the best recovery -- study variance is a diagnostic, not the target.

Arms (RNA-seq representation, everything else in the E18/E22 label-transfer model held fixed):
  a2    condition means, equal study weight (the geometry the others are built on)
  b     z-scored within study                              } already benchmarked, carried as references
  c     against the matched control                        }
  d     b + c, the current default                         }
  m     median/MAD within study, Brieflow-style            }
  q     quantile normalised across all conditions                                        NEW
  qs    quantile normalised within each study                                            NEW
  cb0   ComBat, no covariates -- the control arm: it must lose if the confounding is real NEW
  cbL   ComBat protecting parasite lineage (I / II / III)                                 NEW
  rbeL  limma removeBatchEffect, lineage design kept                                      NEW

Stage can NOT be protected: it is recorded for 16.3 % of runs in 36 inconsistent strings, several of
them host-side ("fetus", "trophozoite"). Lineage is recoverable for the share this script reports.

    python scripts/infer_bench/e23_batch_methods.py --out DIR [--quick] [--jobs N]

--quick stops after the representations and their study variance, which is minutes rather than hours.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

ROOT = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0"
RNA = os.path.join(ROOT, "rnaseq")

#: name -> (view name in the model, one-line description for the summary)
NEW_ARMS = {
    "q": ("rna_quantile", "quantile normalised across all conditions"),
    "qs": ("rna_quantile_study", "quantile normalised within each study"),
    "cb0": ("rna_combat_nodesign", "ComBat, no covariates (control arm)"),
    "cbL": ("rna_combat_lineage", "ComBat protecting parasite lineage"),
    "rbeL": ("rna_rbe_lineage", "removeBatchEffect, lineage design kept"),
}
REFERENCE_ARMS = ("a2", "b", "c", "m")


def build_representations(log):
    """Every arm as a (genes x columns) frame plus its per-column scale, on one shared geometry."""
    from parascape import batch_methods as BM
    from parascape import expression_views as EV

    M, R = EV.load_runs(RNA, genes=None, log=log)
    R = EV.qc(M, R)
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond)
    genes = gf.index[gf["keep"]]
    dec = EV._read(os.path.join(ROOT, "contrast_reference_decisions.tsv"))
    des = EV._read(os.path.join(RNA, "sample_design.tsv"))
    controls = EV.control_columns(cond, dec, des)
    reps = EV.representations(M, R, C, cond, genes, controls)

    base = C.loc[genes]
    design = BM.design_from_samples(des, cond, R[R["pass"]])
    cov = {c: float(design[c].sum()) for c in design.columns}
    log(f"lineage design: {len(design.columns)} columns, conditions per lineage {cov}, "
        f"{100.0 * (design.sum(axis=1) > 0).mean():.1f}% of conditions placed")

    out = {k: reps[k] for k in REFERENCE_ARMS if k in reps}
    scale = EV._study_scale(base.columns, cond)
    log("quantile across all conditions")
    out["q"] = (BM.quantile_normalise(base), scale)
    log("quantile within study")
    out["qs"] = (BM.quantile_within_study(base, cond), scale)
    log("ComBat, no design")
    out["cb0"] = (BM.combat(base, cond["study"], None), scale)
    log("ComBat, lineage design")
    out["cbL"] = (BM.combat(base, cond["study"], design), scale)
    log("removeBatchEffect, lineage design")
    out["rbeL"] = (BM.remove_batch_effect(base, cond["study"], design), scale)
    return out, cond, design, genes


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--quick", action="store_true", help="representations and study variance only")
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()

    def log(m):
        print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)

    from parascape import expression_views as EV

    reps, cond, design, genes = build_representations(log)
    rows = []
    for name, (frame, _scale) in reps.items():
        sv = EV.study_variance(frame, cond)
        rows.append({"arm": name, "columns": frame.shape[1], "genes": frame.shape[0],
                     "study_variance": sv,
                     "description": NEW_ARMS.get(name, ("", "reference (already benchmarked)"))[1]})
        log(f"{name:5s} columns {frame.shape[1]:5d}  study variance {sv:.4g}")
    summary = pd.DataFrame(rows).sort_values("study_variance")
    summary.to_csv(os.path.join(args.out, "study_variance.csv"), index=False)
    meta = {"conditions": int(len(cond)), "genes": int(len(genes)),
            "lineage_columns": list(design.columns),
            "lineage_conditions": {c: int(design[c].sum()) for c in design.columns},
            "conditions_with_lineage": int((design.sum(axis=1) > 0).sum()) if design.shape[1] else 0}
    with open(os.path.join(args.out, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    print(summary.to_string(index=False), flush=True)
    open(os.path.join(args.out, "quick.DONE"), "w").close()
    if args.quick:
        log("quick pass done; held-out scoring not run")
        return 0

    # ---------------------------------------------------------------- held-out label recovery
    # Same stages, same model, same split as E22 -- only the RNA-seq arm differs
    # (`label_benchmark`, one implementation). `extra_rna=True` builds the E23 arms in the context.
    from parascape import infer_benchmark as IB
    from parascape import label_benchmark as LB
    import pickle

    for stage, fn in (("inputs", lambda: pickle.dump(
                            LB.build_inputs(IB.BenchmarkContext(log, extra_rna=True), log),
                            open(os.path.join(args.out, "inputs.pkl"), "wb"), protocol=4)),
                      ("tasks", lambda: LB.run_tasks(args.out, args.jobs, log)),
                      ("score", lambda: LB.score_all(args.out, log))):
        done = os.path.join(args.out, f"{stage}.DONE")
        if os.path.exists(done):
            log(f"{stage}: done already")
            continue
        fn()
        open(done, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))

    res = pd.read_csv(os.path.join(args.out, "summary.csv"))
    sv = summary.set_index("arm")["study_variance"]
    name_to_arm = {f"all combined | RNA {LB.RNA_NAMES[k]}": k for k in LB.RNA_NAMES}
    res["arm"] = res["method"].map(name_to_arm)
    joined = res.dropna(subset=["arm"]).assign(study_variance=lambda t: t["arm"].map(sv))
    joined = joined.sort_values("f1", ascending=False)
    joined.to_csv(os.path.join(args.out, "arm_vs_study_variance.csv"), index=False)
    print("\nheld-out label recovery against study variance (all data combined):", flush=True)
    print(joined[["arm", "method", "study_variance", "f1", "precision", "recall"]].to_string(index=False),
          flush=True)
    r = joined.dropna(subset=["study_variance"])
    if len(r) > 2:
        rho = r[["study_variance", "f1"]].corr(method="spearman").iloc[0, 1]
        print(f"\nSpearman(study variance, held-out F1) = {rho:.3f} over {len(r)} arms", flush=True)
    open(os.path.join(args.out, "ALL.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
