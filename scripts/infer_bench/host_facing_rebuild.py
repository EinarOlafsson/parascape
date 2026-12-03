"""Rebuild the host-facing label with a proper negative set and score it on the same machinery.

Einar, 2026-12-03. The host-facing label of the Infer benchmark is "a paper reports host-facing" against
"a paper exists and reports nothing": the negative class is absence of a report, so it is full of
unrecognised positives and the calls reached a median calibrated chance of being right of 0.57 against
0.92-0.97 for every other label. `parascape.host_facing_label` defines the label properly and draws the
negatives from evidence (Einar's 2026-11-04 review of 140 published claims, the curated gold negatives,
and Barylyuk 2020 hyperLOPIT markers of niches inside the parasite). This script scores four variants of
the label with nothing else changed:

  clustering        the Figure 2 result (cluster_fig_v14/data/cluster_result.pkl)
  label calls       methods.label_transfer on the same views and embedding, gene families held out
  certainty         inference_findings: calibrated_correct / crossfit_correct, size_matched_p against
                    labels permuted among the labelled genes, BH q, chance_corrected certainty
  data types        the same transfer with one data type at a time (inference_findings.type_blocks),
                    to test whether host-facing is still read almost entirely from sequence

Stages, each resumable and each writing its own files into --out:

  transfers   one label_transfer per (variant, seed) into transfers/, skipped when present
  score       the certainty table, the reliability and control tables, the precision-recall curves
  types       one transfer per (variant, data type) and the per-type precision-recall summary
  numbers     figure_4_host_facing_numbers.csv/json: every host-facing number Figure 4 shows

    python -I host_facing_rebuild.py --out DIR [--stages all] [--jobs 4] [--perms 20]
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
from parascape import host_facing_label as HF  # noqa: E402
from parascape import inference_findings as IF  # noqa: E402
from parascape import literature_findings as LF  # noqa: E402
from parascape import methods as ME  # noqa: E402
from parascape.infer_benchmark import cache_dir, release_dir  # noqa: E402

V14 = os.environ.get("PARASCAPE_V14", "/media/carruthers/mnt2/parascape/cluster_fig_v14/data")
E22 = os.environ.get("PARASCAPE_E22", "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run")
#: mass-spectrometry columns: a measured value means the protein was detected (low-data clusters)
MS_PREFIXES = ("proteome_log2", "oocyst_itraq", "msu_", "protein_ibaq_log2")
NEG_SEED = 10_000
MIN_NULL = 200
#: a call is a confident prediction of the positive class on a gene that carries no label
MIN_CONF = 0.8
#: the certainty cutoff the figures report
MIN_CERTAINTY = 0.8
VARIANTS = tuple(HF.VARIANTS)

_CTX: dict = {}


def _ap(score, positive) -> float:
    """Average precision of a score for the positive class, as Figure 4F reports it."""
    from sklearn.metrics import average_precision_score
    s = np.asarray(score, float)
    y = np.asarray(positive, bool)
    ok = ~np.isnan(s)
    if not ok.any() or not y[ok].any() or y[ok].all():
        return float("nan")
    return float(average_precision_score(y[ok], s[ok]))


def _inputs(log):
    """The clustering, the gene ids, the families, the four labels and the provenance tables."""
    d = pickle.load(open(os.path.join(V14, "cluster_result.pkl"), "rb"))
    res, ids = d["res"], np.asarray(d["ids"], object)
    nodes = pd.read_parquet(os.path.join(release_dir(), "nodes.parquet")).set_index("gene_id").reindex(ids)
    lit = LF.labels(log=lambda *_a: None)
    prov = HF.provenance(os.path.join(cache_dir(), "information_map"), lit)
    labels = {v: y for v, (y, _k, _c) in HF.all_labels(ids, prov, lit).items()}
    D22 = pickle.load(open(os.path.join(E22, "inputs.pkl"), "rb"))
    fmap = dict(zip(D22["ids"], D22["fam"]))
    del D22
    fam = np.array([fmap.get(g, g) for g in ids], object)
    log(f"{len(ids):,} genes, {len(res.blocks)} views, {len(labels)} label variants")
    for v, y in labels.items():
        s = pd.Series(y, dtype=object)
        log(f"  {v}: {s.notna().sum()} labelled, {int((s == HF.POSITIVE).sum())} positive")
    return res, ids, nodes, lit, prov, labels, fam


def _transfer(task):
    """One transfer run, saved to <dir>/<variant>_<seed>.npz; skipped when the file is there."""
    variant, seed, path = task
    if os.path.exists(path):
        return path
    c = _CTX
    y = c["labels"][variant] if seed is None else IF.permuted_labels(c["labels"][variant], seed=seed)
    res = c["res"]
    T = ME.label_transfer(res.blocks, y, c["fam"], embedding=res.embedding, rows=res.rows, seed=0)
    tmp = path + ".tmp.npz"
    np.savez_compressed(
        tmp, proba=np.asarray(T["proba"], np.float32), classes=np.array([str(x) for x in T["classes"]]),
        oof=np.asarray(T["oof_mask"], bool), predicted=np.array([str(x) for x in T["predicted"]]),
        raw=np.asarray(T["raw_confidence"], float), confidence=np.asarray(T["confidence"], float),
        y=np.array(["" if v is None or (isinstance(v, float) and v != v) else str(v) for v in y]))
    os.replace(tmp, path)
    return path


def _type_transfer(task):
    """One transfer run on a single data type, saved to <dir>/<variant>__<type>.npz."""
    variant, tname, path = task
    if os.path.exists(path):
        return path
    c = _CTX
    T = ME.label_transfer(c["type_blocks"][tname], c["labels"][variant], c["fam"], seed=0)
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, proba=np.asarray(T["proba"], np.float32),
                        classes=np.array([str(x) for x in T["classes"]]), oof=np.asarray(T["oof_mask"], bool),
                        predicted=np.array([str(x) for x in T["predicted"]]),
                        raw=np.asarray(T["raw_confidence"], float))
    os.replace(tmp, path)
    return path


def _run_pool(tasks, fn, jobs, log):
    todo = [t for t in tasks if not os.path.exists(t[2])]
    log(f"{len(tasks)} runs, {len(todo)} to do, {jobs} processes")
    if not todo:
        return
    import multiprocessing as mp
    if jobs <= 1:
        for k, t in enumerate(todo, 1):
            log(f"  {k}/{len(todo)} {os.path.basename(fn(t))}")
        return
    with mp.get_context("fork").Pool(jobs) as pool:
        for k, p in enumerate(pool.imap_unordered(fn, todo), 1):
            log(f"  {k}/{len(todo)} {os.path.basename(p)}")


def transfers(args, log, res, labels, fam):
    run = os.path.join(args.out, "transfers")
    os.makedirs(run, exist_ok=True)
    _CTX.update(res=res, labels=labels, fam=fam)
    seeds = [None] + list(range(1, args.perms + 1)) + [NEG_SEED]
    tasks = [(v, s, os.path.join(run, f"{v}_{'real' if s is None else s}.npz"))
             for s in seeds for v in VARIANTS]
    _run_pool(tasks, _transfer, args.jobs, log)
    open(os.path.join(args.out, "transfers.DONE"), "w").write("ok\n")


def _scored_mask(nodes, part):
    """Genes in a cluster whose protein evidence is not too thin (the Figure 3/4 rule)."""
    PE = IF.protein_evidence(nodes, [c for c in nodes.columns if c.startswith(MS_PREFIXES)])
    LD = IF.low_data_clusters(part, PE["signs"].to_numpy())
    low = set(LD.index[LD["low_data"]])
    return (part >= 0) & ~np.isin(part, list(low)), sorted(low)


def score(args, log, res, ids, nodes, labels, part):
    """The certainty of every new positive call, the reliability of the known genes, the controls, and
    the precision-recall curve of the out-of-fold positive score."""
    run = os.path.join(args.out, "transfers")
    load = lambda v, s: np.load(os.path.join(run, f"{v}_{s}.npz"), allow_pickle=False)  # noqa: E731
    scored, low = _scored_mask(nodes, part)
    log(f"low-data clusters {low}; {int(scored.sum()):,} genes scored")
    n = len(ids)
    out, rel, ctl, pr, summ = [], [], [], [], []
    for v in VARIANTS:
        R = load(v, "real")
        cls = [str(c) for c in R["classes"]]
        P, oof, pred, raw, ystr = R["proba"], R["oof"], R["predicted"], R["raw"], R["y"]
        col = {c: j for j, c in enumerate(cls)}
        right = pred[oof] == ystr[oof]
        pcol = P[:, col[HF.POSITIVE]].astype(float)
        # the honest recovery curve: the out-of-fold positive-class probability of the labelled genes
        curve = IF.pr_curve(pcol[oof], ystr[oof] == HF.POSITIVE)
        ap = _ap(pcol[oof], ystr[oof] == HF.POSITIVE)
        base = float(np.mean(ystr[oof] == HF.POSITIVE))
        pr.append(curve.assign(variant=v, model="all data"))
        # calls: unlabelled, in a scored cluster, predicted positive with confidence >= MIN_CONF
        unknown = ystr == ""
        call = unknown & scored & (pred == HF.POSITIVE) & (np.asarray(R["confidence"], float) >= MIN_CONF)
        g = np.flatnonzero(call)
        vv = np.array([HF.POSITIVE] * len(g), object)
        cal = IF.calibrated_correct(raw[oof], right, pred[oof], pcol[g], vv, boot=args.boot, seed=0)
        per = []
        for s_ in list(range(1, args.perms + 1)) + [NEG_SEED]:
            Z = load(v, s_)
            zc = {str(c): j for j, c in enumerate(Z["classes"])}
            top = np.asarray(Z["predicted"])
            per.append({c: (Z["proba"][~Z["oof"] & scored & (top == c), zc[c]],
                            Z["proba"][Z["oof"] & (top == c), zc[c]],
                            Z["proba"][~Z["oof"] & scored, zc[c]]) for c in cls})

        def pools(use, per=per, cls=cls):
            u = {c: np.concatenate([per[k][c][0] for k in use]) for c in cls}
            kn = {c: np.concatenate([per[k][c][1] for k in use]) for c in cls}
            al = {c: np.concatenate([per[k][c][2] for k in use]) for c in cls}
            fb = {c for c in cls if len(u[c]) < MIN_NULL}
            u.update({c: al[c] for c in fb})
            kn.update({c: al[c] for c in cls if len(kn[c]) < MIN_NULL})
            return u, kn, fb
        null_u, null_k, fallback = pools(range(args.perms))
        p = IF.size_matched_p(pcol[g], vv, null_u)
        spec = IF.label_specificity(labels[v], vv, n_scored=n)
        chance = spec.loc[vv, "label_share_labelled"].to_numpy(float)
        cert = IF.chance_corrected(cal["p_correct"].to_numpy(), chance)
        out.append(pd.DataFrame({
            "gene_id": ids[g], "variant": v, "predicted": vv, "cluster": part[g],
            "confidence": np.asarray(R["confidence"], float)[g], "stacked_probability": pcol[g],
            "p_correct": cal["p_correct"].to_numpy(), "p_correct_lo": cal["p_correct_lo"].to_numpy(),
            "p_correct_hi": cal["p_correct_hi"].to_numpy(), "p_correct_class": cal["p_class"].to_numpy(),
            "p_value": p, "label_members": spec.loc[vv, "members"].to_numpy(int),
            "label_chance_rate": chance, "certainty": cert}))
        cf = IF.crossfit_correct(raw[oof], right, pred[oof])
        for kind, pp in (("p_correct", cf), ("confidence", np.asarray(R["confidence"], float)[oof])):
            rel.append(IF.reliability_curve(pp, right).assign(variant=v, control="real", score=kind))
        err = IF.calibration_error(cf, right)
        kp = IF.size_matched_p(raw[oof], pred[oof], null_k)
        Ng = load(v, NEG_SEED)
        nyo = Ng["y"][Ng["oof"]]
        nright = Ng["predicted"][Ng["oof"]] == nyo
        ncf = IF.crossfit_correct(Ng["raw"][Ng["oof"]], nright, Ng["predicted"][Ng["oof"]])
        rel.append(IF.reliability_curve(ncf, nright).assign(variant=v, control="shuffled", score="p_correct"))
        nu = ~Ng["oof"] & scored
        neg_p = []
        for k_ in range(len(per)):
            Zk = load(v, NEG_SEED if k_ == len(per) - 1 else k_ + 1)
            zu = ~Zk["oof"] & scored
            zp = np.asarray(Zk["predicted"])[zu]
            zcol = {str(c): j for j, c in enumerate(Zk["classes"])}
            neg_p.append(IF.size_matched_p(Zk["proba"][zu, [zcol[x] for x in zp]].astype(float), zp,
                                           pools([j for j in range(len(per)) if j != k_])[0]))
        np_ = np.concatenate(neg_p)
        ks = IF.ks_uniform(np_)
        fp = pd.Series(Ng["predicted"][Ng["oof"]]).value_counts(normalize=True)
        ft = pd.Series(nyo).value_counts(normalize=True)
        ctl.append({"variant": v, "calls": len(g), "known_genes": int(oof.sum()),
                    "positives_known": int((ystr[oof] == HF.POSITIVE).sum()),
                    "chance_rate_positive": base, "held_out_right": float(right.mean()),
                    "average_precision": ap, "auc_positive": err["auc"], "brier": err["brier"],
                    "ece": err["ece"], "perms": args.perms, "values_null_fallback": len(fallback),
                    "positive_median_p_right": float(np.nanmedian(kp[right])),
                    "positive_share_p_below_0.05_right": float(np.nanmean(kp[right] < 0.05)),
                    "negative_calls": ks["n"], "negative_ks": ks["ks"], "negative_ks_P": ks["P"],
                    "negative_share_p_below_0.05": float(np.nanmean(np_ < 0.05)),
                    "negative_held_out_right": float(nright.mean()),
                    "negative_mean_p_correct_known": float(np.nanmean(ncf))})
        summ.append({"variant": v, "calls": len(g),
                     "median_p_correct": float(np.nanmedian(cal["p_correct"])) if len(g) else np.nan,
                     "median_certainty": float(np.nanmedian(cert)) if len(g) else np.nan,
                     "calls_certainty_ge_0.8": int(np.nansum(cert >= MIN_CERTAINTY)),
                     "chance_rate": float(np.nanmedian(chance)) if len(g) else np.nan,
                     "average_precision": ap, "auc_positive": err["auc"]})
        log(f"{v}: {len(g)} calls, median p_correct "
            f"{np.nanmedian(cal['p_correct']) if len(g) else float('nan'):.3f}, median certainty "
            f"{np.nanmedian(cert) if len(g) else float('nan'):.3f}, certainty>=0.8 "
            f"{int(np.nansum(cert >= MIN_CERTAINTY))}; AP {ap:.3f} vs chance {base:.3f}; "
            f"AUC {err['auc']:.3f}; negative KS P {ks['P']:.3g}")
    O = pd.concat(out, ignore_index=True)
    O["q_value"] = IF.bh_q(O["p_value"])
    O.to_csv(os.path.join(args.out, "call_certainty.csv"), index=False)
    pd.concat(rel, ignore_index=True).to_csv(os.path.join(args.out, "certainty_reliability.csv"), index=False)
    pd.DataFrame(ctl).to_csv(os.path.join(args.out, "certainty_controls.csv"), index=False)
    pd.concat(pr, ignore_index=True).to_csv(os.path.join(args.out, "precision_recall.csv.gz"), index=False)
    pd.DataFrame(summ).to_csv(os.path.join(args.out, "variant_summary.csv"), index=False)
    open(os.path.join(args.out, "score.DONE"), "w").write("ok\n")


def types(args, log, res, ids, labels, fam):
    """The same transfer with one kind of data at a time: is host-facing still read from sequence alone?"""
    run = os.path.join(args.out, "type_transfers")
    os.makedirs(run, exist_ok=True)
    TB = IF.type_blocks(res.blocks)
    _CTX.update(labels=labels, fam=fam, type_blocks=TB)
    tasks = [(v, t, os.path.join(run, f"{v}__{t.replace(' ', '_').replace('/', '-')}.npz"))
             for v in VARIANTS for t in TB]
    _run_pool(tasks, _type_transfer, args.jobs, log)
    rows, curves = [], []
    for v in VARIANTS:
        y = pd.Series(labels[v], dtype=object)
        for t in TB:
            path = os.path.join(run, f"{v}__{t.replace(' ', '_').replace('/', '-')}.npz")
            Z = np.load(path, allow_pickle=False)
            cls = [str(c) for c in Z["classes"]]
            oof = Z["oof"]
            s = Z["proba"][:, cls.index(HF.POSITIVE)].astype(float)[oof]
            pos = (y[oof].astype(str) == HF.POSITIVE).to_numpy()
            curve = IF.pr_curve(s, pos)
            ap = _ap(s, pos)
            err = IF.calibration_error(s, pos)
            rows.append({"variant": v, "data_type": t, "known_genes": int(oof.sum()),
                         "chance_rate": float(pos.mean()), "average_precision": ap,
                         "auc_positive": err["auc"]})
            curves.append(curve.assign(variant=v, model=t))
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(args.out, "data_type_recovery.csv"), index=False)
    pd.concat(curves, ignore_index=True).to_csv(os.path.join(args.out, "precision_recall_by_type.csv.gz"),
                                                index=False)
    for v in VARIANTS:
        log(f"{v}:\n" + T[T["variant"] == v].sort_values("auc_positive", ascending=False).to_string(index=False))
    open(os.path.join(args.out, "types.DONE"), "w").write("ok\n")


def numbers(args, log, ids, lit, prov, labels, niche):
    """Every host-facing number Figure 4 shows, in one machine-readable table (Einar 2026-12-01: a figure
    number is the output of a ParaScape module)."""
    comp = HF.composition(ids, prov, lit)
    circ = HF.label_circularity(ids, prov, niche, lit)
    rows = [{"section": "definition", "variant": "", "name": "host_facing_definition", "value": HF.DEFINITION},
            {"section": "definition", "variant": "", "name": "definition_source", "value": HF.DEFINITION_SOURCE}]
    for _i, r in comp.iterrows():
        for k in ("genes_labelled", "positives", "negatives", "positive_share", "chance_rate_positive",
                  "chance_rate_majority"):
            rows.append({"section": "label composition", "variant": r["variant"], "name": k, "value": r[k]})
        rows.append({"section": "label composition", "variant": r["variant"], "name": "definition",
                     "value": r["definition"]})
    for _i, r in circ.iterrows():
        for k in ("cramer_v_vs_hyperlopit_niche", "genes_with_both", "share_of_labelled_with_a_niche"):
            rows.append({"section": "label circularity", "variant": r["variant"], "name": k, "value": r[k]})
    for name, t in (("negative sources", HF.negative_sources(prov)), ("positive sources",
                                                                      HF.positive_sources(prov))):
        for _i, r in t.iterrows():
            rows.append({"section": name, "variant": "",
                         "name": f"{r['kind']}{' / ' + r['niche'] if r.get('niche') else ''}",
                         "value": int(r["genes"])})
    for path, section in (("variant_summary.csv", "prediction"), ("certainty_controls.csv", "controls"),
                          ("data_type_recovery.csv", "data types")):
        full = os.path.join(args.out, path)
        if not os.path.exists(full):
            log(f"{path} missing; {section} left out of the numbers")
            continue
        t = pd.read_csv(full)
        for _i, r in t.iterrows():
            key = f"{r['data_type']}: " if "data_type" in t.columns else ""
            for k in t.columns:
                if k in ("variant", "data_type"):
                    continue
                rows.append({"section": section, "variant": r["variant"], "name": key + k, "value": r[k]})
    N = pd.DataFrame(rows)
    N.to_csv(os.path.join(args.out, "figure_4_host_facing_numbers.csv"), index=False)
    json.dump(N.to_dict("records"), open(os.path.join(args.out, "figure_4_host_facing_numbers.json"), "w"),
              indent=1, default=str)
    comp.to_csv(os.path.join(args.out, "label_composition.csv"), index=False)
    circ.to_csv(os.path.join(args.out, "label_circularity.csv"), index=False)
    HF.negative_sources(prov).to_csv(os.path.join(args.out, "negative_set.csv"), index=False)
    HF.positive_sources(prov).to_csv(os.path.join(args.out, "positive_set.csv"), index=False)
    prov.to_csv(os.path.join(args.out, "host_facing_provenance.csv"), index=False)
    HF.niche_table().to_csv(os.path.join(args.out, "niche_verdicts.csv"), index=False)
    log(f"{len(N)} numbers written")
    open(os.path.join(args.out, "numbers.DONE"), "w").write("ok\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="all", choices=["all", "transfers", "score", "types", "numbers"])
    ap.add_argument("--perms", type=int, default=20, help="label permutations per variant")
    ap.add_argument("--jobs", type=int, default=1, help="transfer runs in parallel")
    ap.add_argument("--boot", type=int, default=200, help="bootstrap resamples of the calibration")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    res, ids, nodes, lit, prov, labels, fam = _inputs(log)
    part = np.asarray(res.partition)
    want = ("transfers", "score", "types", "numbers") if args.stages == "all" else (args.stages,)
    if "transfers" in want:
        transfers(args, log, res, labels, fam)
    if "score" in want:
        score(args, log, res, ids, nodes, labels, part)
    if "types" in want:
        types(args, log, res, ids, labels, fam)
    if "numbers" in want:
        v = pd.read_parquet(os.path.join(cache_dir(), "information_map", "values.parquet"))
        niche = v["compartment_hyperlopit"].reindex(pd.Index(ids).astype(str)).to_numpy(object)
        numbers(args, log, ids, lit, prov, labels, niche)
    open(os.path.join(args.out, "DONE"), "w").write("ok\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
