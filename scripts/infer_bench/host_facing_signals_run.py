"""Score the other candidate signals for host-facing on the `secretory` label, the same way as the rest.

Einar, 2026-12-03: "are there no other ways we could try to detect host facing from this data?"

`host_facing_label` left the answer that once secretion is held constant -- the `secretory` variant, 81
positives against the 43 hard negatives -- nothing in the package separates exported proteins from secreted
ones: AUC 0.677 against a chance rate of 0.653. `parascape.host_facing_signals` builds seven candidate
signals the Figure 2 strategy never gave the model, and this script scores them with nothing else changed:

  univariate   the nine directional hypotheses named in advance, each one-sided and corrected over the
               nine, and how many of the nine came out the predicted way against a joint permutation null;
               then every feature on its own -- one AUC, a bootstrap interval and a permutation P,
               with no model in between
  transfers    methods.label_transfer per signal, gene families held out, on the same embedding-free blocks;
               plus the existing views as the baseline arm, the combination of the new signals, and all data
               with the new signals added
  score        AUC and average precision against the chance rate, with a bootstrap interval and a
               permutation P from re-running the whole transfer on permuted labels
  circularity  Cramer's V of every new feature against the hyperLOPIT niche: is this location again?
  fdr          rows for the FDR audit table, in its format, as a new family

Each stage is resumable and writes its own files and DONE marker into --out.

    python -I host_facing_signals_run.py --out DIR [--stages all] [--perms 50] [--jobs 4]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import fdr_audit as FA  # noqa: E402
from parascape import host_facing_label as HF  # noqa: E402
from parascape import host_facing_signals as HS  # noqa: E402
from parascape import inference_findings as IF  # noqa: E402
from parascape import literature_findings as LF  # noqa: E402
from parascape import methods as ME  # noqa: E402
from parascape.infer_benchmark import cache_dir, release_dir  # noqa: E402

V14 = os.environ.get("PARASCAPE_V14", "/media/carruthers/mnt2/parascape/cluster_fig_v14/data")
E22 = os.environ.get("PARASCAPE_E22", "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run")
SS = os.environ.get("PARASCAPE_SS", "/media/carruthers/mnt2/parascape/structure_seqs")
#: the label that asks the question that matters: among secretory proteins, which reach the host
VARIANT = "secretory"
# The published numbers for all data on `secretory` (hostfacing_2026_12_03/variant_summary.csv), kept apart
# because they are three different quantities and only the first two are about telling exported from not.
#: positive-class AUC of all data: never reported there; measured here and stated so (chance 0.5)
BEAT_AUC = 0.7505
#: average precision of all data, as published (chance = the share of positives, 0.6532)
BEAT_AP = 0.8338325022162139
#: the published `variant_summary.auc_positive`, which is the AUC of the calibrated confidence for telling a
#: right call from a wrong one -- a calibration measure, not the discrimination of the label
BEAT_PUBLISHED = 0.6770736253494873
_CTX: dict = {}


def _inputs(log):
    """The clustering, the gene table, the `secretory` label, the families, and the candidate signals."""
    d = pickle.load(open(os.path.join(V14, "cluster_result.pkl"), "rb"))
    res, ids = d["res"], np.asarray(d["ids"], object)
    nodes = pd.read_parquet(os.path.join(release_dir(), "nodes.parquet")).set_index("gene_id").reindex(ids)
    lit = LF.labels(log=lambda *_a: None)
    prov = HF.provenance(os.path.join(cache_dir(), "information_map"), lit)
    y = HF.label(ids, prov, VARIANT, lit)
    D22 = pickle.load(open(os.path.join(E22, "inputs.pkl"), "rb"))
    fmap = dict(zip(D22["ids"], D22["fam"]))
    del D22
    fam = np.array([fmap.get(g, g) for g in ids], object)
    ssp = os.path.join(SS, "secondary_structure.parquet")
    ss = pd.read_parquet(ssp) if os.path.exists(ssp) else None
    panels = {"transcript": list(res.views.get("transcript", [])),
              "protein_abundance": list(res.views.get("protein_abundance", [])),
              "translation": list(res.views.get("translation", []))}
    feats = HS.build(nodes, ss=ss, panels=panels)
    # the new signals must not reach for a column the label is partly read from
    for name, F in feats.items():
        bad = sorted(set(F.columns) & set(HS.LABEL_DEFINING))
        if bad:
            raise KeyError(f"signal {name} uses label-defining columns {bad}")
    k = pd.Series(y, dtype=object).notna()
    log(f"{len(ids):,} genes; {VARIANT}: {int(k.sum())} labelled, "
        f"{int((pd.Series(y, dtype=object) == HF.POSITIVE).sum())} positive")
    for name, F in feats.items():
        log(f"  {name}: {F.shape[1]} features, {int(F.loc[k.to_numpy()].notna().any(axis=1).sum())}"
            f"/{int(k.sum())} labelled genes covered")
    return res, ids, nodes, lit, prov, y, fam, feats


def _blocks(feats: dict, res) -> dict:
    """{arm: ({view: block}, whether the integrated embedding joins the stack)}.

    Two baselines, because they do not agree. The published host-facing number (AUC 0.677) comes from the
    full pipeline: the views, the integrated embedding, kNN on it and label spreading. The same views
    WITHOUT the embedding reach more on this label, so a new signal is judged against the pipeline it is run
    in, and both baselines are reported.
    """
    new, dropped = HS.prepare(feats)
    arms = {k: ({k: v}, False) for k, v in new.items()}
    arms["new signals combined"] = (dict(new), False)
    arms["all data (views only)"] = (dict(res.blocks), False)
    arms["all data (published: views, embedding and spreading)"] = (dict(res.blocks), True)
    arms["all data + new signals (views only)"] = ({**dict(res.blocks), **new}, False)
    arms["all data + new signals (published pipeline)"] = ({**dict(res.blocks), **new}, True)
    return arms, dropped


def _transfer(task):
    """One transfer run, saved to <dir>/<arm>_<seed>.npz; skipped when the file is there."""
    arm, seed, path = task
    if os.path.exists(path):
        return path
    c = _CTX
    y = c["y"] if seed is None else IF.permuted_labels(c["y"], seed=seed)
    blocks, embed = c["arms"][arm]
    extra = dict(embedding=c["embedding"], rows=c["rows"]) if embed else {}
    T = ME.label_transfer(blocks, y, c["fam"], seed=0, **extra)
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, proba=np.asarray(T["proba"], np.float32),
                        classes=np.array([str(x) for x in T["classes"]]),
                        oof=np.asarray(T["oof_mask"], bool),
                        predicted=np.array([str(x) for x in T["predicted"]]),
                        raw=np.asarray(T["raw_confidence"], float),
                        confidence=np.asarray(T["confidence"], float),
                        y=np.array(["" if v is None or (isinstance(v, float) and v != v) else str(v)
                                    for v in y]))
    os.replace(tmp, path)
    return path


def _slug(name: str) -> str:
    return name.replace(" ", "_").replace("+", "plus").replace("(", "").replace(")", "")


def _run_pool(tasks, fn, jobs, log):
    todo = [t for t in tasks if not os.path.exists(t[2])]
    log(f"{len(tasks)} runs, {len(todo)} to do, {jobs} processes")
    if not todo:
        return
    if jobs <= 1:
        for i, t in enumerate(todo, 1):
            log(f"  {i}/{len(todo)} {os.path.basename(fn(t))}")
        return
    import multiprocessing as mp
    with mp.get_context("fork").Pool(jobs) as pool:
        for i, p in enumerate(pool.imap_unordered(fn, todo), 1):
            log(f"  {i}/{len(todo)} {os.path.basename(p)}")


def univariate(args, log, feats, y, niche, prov):
    """The first pass: the nine named hypotheses, then every feature, and the circularity check on each."""
    pre = os.path.join(args.out, "prespecified.csv")
    if os.path.exists(pre):
        P = pd.read_csv(pre)
    else:
        P = HS.prespecified(feats, y, perms=args.uperms * 4, boot=args.boot)
        P.to_csv(pre, index=False)
    log("the nine named hypotheses, one-sided, corrected over the nine:")
    log(P[["signal", "feature", "expected", "n", "auc_as_predicted", "auc_lo", "auc_hi", "p_one_sided",
           "q_nine", "note"]].to_string(index=False))
    agree = os.path.join(args.out, "direction_agreement.csv")
    if os.path.exists(agree):
        A = pd.read_csv(agree)
    else:
        A = pd.DataFrame([HS.direction_agreement(feats, y, perms=args.uperms * 4)])
        A.to_csv(agree, index=False)
    log(f"predictions as predicted: {int(A['as_predicted'][0])} of {int(A['of'][0])}, "
        f"P {A['p_count'][0]:.4g} (the null median is {A['null_median_count'][0]:.1f}); mean oriented AUC "
        f"{A['mean_auc_as_predicted'][0]:.3f}, P {A['p_mean_auc'][0]:.4g}")
    uni = os.path.join(args.out, "univariate.csv")
    if os.path.exists(uni):
        log(f"{uni} is there already; the per-feature pass is not repeated")
        U = pd.read_csv(uni)
    else:
        U = HS.univariate(feats, y, perms=args.uperms, boot=args.boot)
        U.to_csv(uni, index=False)
    C = HS.niche_agreement(feats, niche, labelled=y)
    C.to_csv(os.path.join(args.out, "feature_circularity.csv"), index=False)
    HS.coverage(feats, y).to_csv(os.path.join(args.out, "feature_coverage.csv"), index=False)
    HS.host_evidence_overlap(prov).to_csv(os.path.join(args.out, "host_evidence_overlap.csv"), index=False)
    M = U.merge(C, on=["signal", "feature"], how="left")
    M.to_csv(os.path.join(args.out, "univariate_with_circularity.csv"), index=False)
    log("best features by permutation P:")
    log(M.head(12)[["signal", "feature", "n", "auc", "auc_lo", "auc_hi", "auc_oriented", "direction",
                    "p_value", "q_all", "cramer_v_vs_hyperlopit_niche"]].to_string(index=False))
    open(os.path.join(args.out, "univariate.DONE"), "w").write("ok\n")


def transfers(args, log, arms, y, fam, res):
    run = os.path.join(args.out, "transfers")
    os.makedirs(run, exist_ok=True)
    _CTX.update(arms=arms, y=y, fam=fam, embedding=res.embedding, rows=np.asarray(res.rows))
    seeds = [None] + list(range(1, args.perms + 1))
    tasks = [(a, s, os.path.join(run, f"{_slug(a)}_{'real' if s is None else s}.npz"))
             for s in seeds for a in arms]
    _run_pool(tasks, _transfer, args.jobs, log)
    open(os.path.join(args.out, "transfers.DONE"), "w").write("ok\n")


def _metrics(Z):
    """The three numbers one transfer run carries, kept apart because they answer different questions.

    `auc_positive` and `average_precision` measure DISCRIMINATION: how well the positive-class score sorts
    exported proteins from the rest. Chance for the first is 0.5 and for the second the share of positives.
    `auc_confidence_vs_correct` measures CALIBRATION: how well the calibrated confidence tells a right call
    from a wrong one -- this is the quantity the published `variant_summary.auc_positive` holds, despite the
    column name, because `host_facing_rebuild.score` computes it as
    `calibration_error(crossfit_correct(...), right)["auc"]`. It is reproduced here so the two tables can be
    read against each other.
    """
    cls = [str(c) for c in Z["classes"]]
    oof = Z["oof"]
    s = Z["proba"][:, cls.index(HF.POSITIVE)].astype(float)[oof]
    pos = Z["y"][oof] == HF.POSITIVE
    pred = np.array([str(v) for v in Z["predicted"]])[oof]
    right = pred == Z["y"][oof]
    cf = IF.crossfit_correct(np.asarray(Z["raw"], float)[oof], right, pred)
    return {"score": s, "positive": pos, "auc_positive": HS._auc(s, pos),
            "average_precision": HS.average_precision(s, pos),
            "held_out_right": float(right.mean()),
            "auc_confidence_vs_correct": IF.calibration_error(cf, right)["auc"]}


def score(args, log, arms, y, niche):
    """Discrimination and calibration per arm, each with a bootstrap interval and a permutation P."""
    run = os.path.join(args.out, "transfers")
    rows, curves, circ = [], [], []
    for a in arms:
        path = os.path.join(run, f"{_slug(a)}_real.npz")
        if not os.path.exists(path):
            log(f"{a}: no real run yet")
            continue
        Z = np.load(path, allow_pickle=False)
        cls = [str(c) for c in Z["classes"]]
        oof = Z["oof"]
        M = _metrics(Z)
        s, pos = M["score"], M["positive"]
        st = HS.auc_interval(s, pos, boot=args.boot)
        ap = M["average_precision"]
        null, null_ap, null_cal = [], [], []
        for seed in range(1, args.perms + 1):
            p = os.path.join(run, f"{_slug(a)}_{seed}.npz")
            if not os.path.exists(p):
                continue
            N = _metrics(np.load(p, allow_pickle=False))
            null.append(N["auc_positive"])
            null_ap.append(N["average_precision"])
            null_cal.append(N["auc_confidence_vs_correct"])
        null, null_ap = np.array(null, float), np.array(null_ap, float)
        null_cal = np.array(null_cal, float)
        p_of = lambda v, n: (float((np.nansum(n >= v) + 1) / (np.isfinite(n).sum() + 1))  # noqa: E731
                             if len(n) and v == v else np.nan)
        pv = p_of(st["auc"], null)
        rows.append({"arm": a, "definition": HS.SIGNALS.get(a, ""), **st, "average_precision": ap,
                     "chance_rate": float(pos.mean()), "chance_auc": 0.5,
                     "held_out_right": M["held_out_right"],
                     "auc_confidence_vs_correct": M["auc_confidence_vs_correct"],
                     "beats_all_data_auc_positive": bool(st["auc"] > BEAT_AUC),
                     "all_data_auc_positive": BEAT_AUC, "all_data_average_precision": BEAT_AP,
                     "published_all_data_calibration_auc": BEAT_PUBLISHED,
                     "permutations": int(np.isfinite(null).sum()),
                     "null_auc_median": float(np.nanmedian(null)) if len(null) else np.nan,
                     "null_auc_p95": float(np.nanpercentile(null, 95)) if len(null) else np.nan,
                     "null_ap_median": float(np.nanmedian(null_ap)) if len(null_ap) else np.nan,
                     "null_calibration_auc_median": (float(np.nanmedian(null_cal)) if len(null_cal)
                                                     else np.nan),
                     "p_value": pv, "p_value_average_precision": p_of(ap, null_ap),
                     "p_value_calibration": p_of(M["auc_confidence_vs_correct"], null_cal)})
        pred = np.array([str(v) for v in Z["predicted"]])[oof]
        called = pred == HF.POSITIVE
        rows[-1]["positive_calls_held_out"] = int(called.sum())
        rows[-1]["positive_calls_right"] = int((pos & called).sum())
        curves.append(IF.pr_curve(s, pos).assign(arm=a))
        t = HS._tertiles(np.where(oof, Z["proba"][:, cls.index(HF.POSITIVE)].astype(float), np.nan))
        nn = pd.Series(niche, dtype=object).reset_index(drop=True)
        circ.append({"arm": a, "cramer_v_score_vs_hyperlopit_niche": HF.cramer_v(t, nn),
                     "labelled_with_a_niche": int((t.notna() & nn.notna()).sum())})
        log(f"{a}: n {st['n']}, AUC {st['auc']:.3f} [{st['auc_lo']:.3f}, {st['auc_hi']:.3f}] (chance 0.5), "
            f"AP {ap:.3f} (chance {pos.mean():.3f}), P {pv:.3g}; calibration AUC "
            f"{M['auc_confidence_vs_correct']:.3f}; "
            f"{'beats' if st['auc'] > BEAT_AUC else 'does not beat'} all data ({BEAT_AUC:.3f})")
    T = pd.DataFrame(rows)
    if len(T):
        T["q_value"] = IF.bh_q(T["p_value"])
    T.to_csv(os.path.join(args.out, "arm_summary.csv"), index=False)
    pd.DataFrame(circ).to_csv(os.path.join(args.out, "arm_circularity.csv"), index=False)
    if curves:
        pd.concat(curves, ignore_index=True).to_csv(os.path.join(args.out, "precision_recall.csv.gz"),
                                                    index=False)
    open(os.path.join(args.out, "score.DONE"), "w").write("ok\n")


def fdr(args, log):
    """The FDR audit rows for the new tests, in the audit table's own format, as one new family."""
    path = os.path.join(args.out, "arm_summary.csv")
    T = pd.read_csv(path)
    circ = pd.read_csv(os.path.join(args.out, "arm_circularity.csv")).set_index("arm")
    rows = []
    for _i, r in T.iterrows():
        # the held-out FDR of this arm: of the genes it called host-facing out of fold, the share that are
        # not, against the share a model that knew nothing would get wrong (1 - the share of positives)
        h = FA.fdr_from_precision(int(r["positive_calls_right"]), int(r["positive_calls_held_out"]),
                                  reference=1.0 - float(r["chance_rate"]))
        note = (f"positive-class AUC {r['auc']:.3f} [{r['auc_lo']:.3f}, {r['auc_hi']:.3f}] against chance "
                f"0.5, average precision {r['average_precision']:.3f} against the share of positives "
                f"{r['chance_rate']:.3f}; all data on this label reaches {BEAT_AUC:.3f}. Cramer V of the "
                f"score against the hyperLOPIT niche "
                f"{circ['cramer_v_score_vs_hyperlopit_niche'].get(r['arm'], float('nan')):.2f}.")
        rows.append({"result": f"host-facing signal: {r['arm']}",
                     "module": "host_facing_signals.univariate / methods.label_transfer",
                     "discovery": "a secretory protein reaches the host (the `secretory` label)",
                     "null": "the label permuted among the labelled genes, the whole transfer re-run",
                     # every row carries the same kind of rate -- the precision of the calls this arm makes
                     # on labelled genes it never saw -- whatever its permutation P says about the arm
                     "family": "host-facing signals", "kind": "held-out",
                     "errors": int(r["positive_calls_held_out"] - r["positive_calls_right"]),
                     "cases": int(r["positive_calls_held_out"]),
                     "fdr": h["fdr"], "fdr_lo": h["lo"], "fdr_hi": h["hi"],
                     "status": h["status"],
                     "corrected_within": f"BH over {len(T)} arms",
                     "corrected_across": "added here (q_paper)",
                     "note": note + (f" Permutation P {r['p_value']:.3g} over {int(r['permutations'])} "
                                     f"label permutations of the whole transfer, BH q {r['q_value']:.3g} "
                                     f"over the {len(T)} arms."
                                     + ("" if r["p_value"] < 0.05 else
                                        " The permutation null is not excluded, so the rate below is the "
                                        "precision of calls the model should not be trusted to make."))})
    A = FA.audit_table(rows)
    A.to_csv(os.path.join(args.out, "fdr_rows.csv"), index=False)
    json.dump(A.to_dict("records"), open(os.path.join(args.out, "fdr_rows.json"), "w"), indent=1,
              default=str)
    log(f"{len(A)} FDR rows for the family 'host-facing signals'")
    _recount(args, log, T)
    open(os.path.join(args.out, "fdr.DONE"), "w").write("ok\n")


def _recount(args, log, T):
    """What adding this family does to the correction across families, and the appended audit table.

    The published audit corrects across families by Benjamini-Hochberg over one representative P per family
    (its Simes P), so the NUMBER of families sets the penalty. Two new families -- the single features and
    the model arms -- raise that number, and every other family's family-level q moves with it. This writes
    the before-and-after table rather than editing the published one in place.
    """
    levels = os.path.join(args.audit, "family_levels.csv")
    if not os.path.exists(levels):
        log(f"{levels} missing; the cross-family recount is left out")
        return
    L = pd.read_csv(levels)
    U = pd.read_csv(os.path.join(args.out, "univariate.csv"))
    add = [{"family": "host-facing signals: model arms", "tests": int(len(T)),
            "simes_p": FA.simes_p(T["p_value"].to_numpy(float))},
           {"family": "host-facing signals: single features", "tests": int(len(U)),
            "simes_p": FA.simes_p(U["p_value"].to_numpy(float))}]
    N = pd.concat([L[["family", "tests", "simes_p"]], pd.DataFrame(add)], ignore_index=True)
    N["q_family_level_recounted"] = IF.bh_q(N["simes_p"].to_numpy(float))
    N = N.merge(L[["family", "q_family_level"]], on="family", how="left")
    N["families_before"] = len(L)
    N["families_after"] = len(N)
    N["selected_recounted"] = N["q_family_level_recounted"] < 0.05
    N.to_csv(os.path.join(args.out, "family_recount.csv"), index=False)
    table = os.path.join(args.audit, "fdr_table.csv")
    if os.path.exists(table):
        old = pd.read_csv(table)
        A = pd.read_csv(os.path.join(args.out, "fdr_rows.csv"))
        keep = old[~old["result"].astype(str).str.startswith("host-facing signal:")]
        FA.audit_table(pd.concat([keep, A], ignore_index=True).to_dict("records")).to_csv(
            os.path.join(args.out, "fdr_table_with_signals.csv"), index=False)
        log(f"audit table {len(old)} -> {len(keep) + len(A)} rows "
            f"(written beside this run, not over the published one)")
    for _i, r in N.tail(2).iterrows():
        log(f"new family {r['family']}: {int(r['tests'])} tests, Simes P {r['simes_p']:.3g}, "
            f"family-level q {r['q_family_level_recounted']:.3g}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="all",
                    choices=["all", "univariate", "transfers", "score", "fdr"])
    ap.add_argument("--perms", type=int, default=50, help="label permutations per arm")
    ap.add_argument("--uperms", type=int, default=2000, help="label permutations per single feature")
    ap.add_argument("--boot", type=int, default=2000, help="bootstrap resamples of an AUC")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--audit", default="/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03",
                    help="the published FDR audit, for the cross-family recount")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    res, ids, nodes, lit, prov, y, fam, feats = _inputs(log)
    v = pd.read_parquet(os.path.join(cache_dir(), "information_map", "values.parquet"))
    niche = v["compartment_hyperlopit"].reindex(pd.Index(ids).astype(str)).to_numpy(object)
    arms, dropped = _blocks(feats, res)
    dropped.to_csv(os.path.join(args.out, "features_dropped.csv"), index=False)
    want = ("univariate", "transfers", "score", "fdr") if args.stages == "all" else (args.stages,)
    if "univariate" in want:
        univariate(args, log, feats, y, niche, prov)
    if "transfers" in want:
        transfers(args, log, arms, y, fam, res)
    if "score" in want:
        score(args, log, arms, y, niche)
    if "fdr" in want:
        fdr(args, log)
    open(os.path.join(args.out, "DONE"), "w").write("ok\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
