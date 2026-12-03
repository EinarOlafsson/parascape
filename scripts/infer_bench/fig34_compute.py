"""Data for paper figures 3 and 4 (inference): every number from ParaScape package functions.

  clustering, map     the Figure 2 clustering (cluster_all.cluster_all, package default Leiden-CPM 0.005, k 15;
                      cluster_fig_v14/data/cluster_result.pkl) and the map cluster_search.choose_map chose
  label calls         methods.label_transfer for each label class (all labelled genes train, gene families
                      held out across folds; calibrated confidence)
  trust               label_predictions.held_out_precision (known genes, out of fold, per confidence band)
  independent lines   inference_findings: partner_evidence (crosslinks, IP-MS / pull-downs, Foldseek structural
                      neighbours), attribute_evidence (Plasmodium orthologue location, spatial proteome),
                      word_evidence (Plasmodium orthologue product name); combine_p; empirical_q;
                      shuffled_values (null)
  low-data clusters   inference_findings.views_measured, low_data_clusters
  host evidence       inference_findings.texel_motif, rate_with_ci; nodes: signal peptide, PVM proximity
                      labelling, host transcriptional response (CRISPR effector screen), host IP-MS partners
  metabolism          Result.enrichment (cluster x KEGG pathway / EC class), cluster_evidence.set_best_share

    python -I fig34_compute.py --out DIR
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
from parascape import cluster_evidence as CE  # noqa: E402
from parascape import inference_findings as IF  # noqa: E402
from parascape import label_predictions as LP  # noqa: E402
from parascape import methods as ME  # noqa: E402
from parascape.infer_benchmark import release_dir  # noqa: E402

V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"
E24 = os.environ.get("PARASCAPE_E24_RUN", "/media/carruthers/mnt2/parascape/infer_bench/E24_v14_2026_12_02/run")
E22 = "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run"
IPMS = "/media/carruthers/mnt2/parascape/ms_enrichment/pairs.parquet"
DATA = os.path.join(ROOT, "parascape", "data")
#: label classes read for new calls (cell-cycle phase is read from its own time series, so it is left out;
#: "effect on host" is known for every gene; the orthology-copied hyperLOPIT label may use Plasmodium LOPIT)
CALL_LABELS = ("hyperLOPIT niche", "complex (CORUM human, copied by orthology)", "KEGG pathway (copied by orthology)",
               "interaction module (STRING, measured in Toxoplasma)",
               "interaction module (STRING, copied by orthology)", "enzymatic function (EC class)",
               "host-facing (papers)", "compartment (papers)")
#: binary labels: the value that is a call (the other value is "not")
POSITIVE = {"host-facing (papers)": "host-facing"}
#: mass-spectrometry columns: a measured value means the protein was detected
MS_PREFIXES = ("proteome_log2", "oocyst_itraq", "msu_", "protein_ibaq_log2")
Q_MAX = 0.05
LINES = ("crosslinks", "co-purification", "structure", "Plasmodium location", "Plasmodium name")
MIN_CONF = 0.8
#: ToxoDB gene annotation snapshot (product, gene name, EC numbers; GO terms with evidence codes), fetched
#: 2026-12-02 from the ToxoDB WDK service (GenesByTaxon, Toxoplasma gondii ME49; attributesTabular and the
#: GOTerms table) with an authenticated session
ANNOTATION = os.path.join(DATA, "toxodb_annotation")
#: label class -> label kind (novelty rules, figures)
KINDS = {"hyperLOPIT niche": "compartment", "compartment (papers)": "compartment",
         "complex (CORUM human, copied by orthology)": "complex", "KEGG pathway (copied by orthology)": "pathway",
         "interaction module (STRING, measured in Toxoplasma)": "interaction module",
         "interaction module (STRING, copied by orthology)": "interaction module",
         "enzymatic function (EC class)": "enzyme class", "host-facing (papers)": "host-facing"}


def novelty(args, log, res, ids, pos, part, labels, known_pairs):
    """Stage "novelty": classify every confident call on an unlabelled gene by what the current ToxoDB
    annotation already says (inference_findings.novelty_class), then redo the integration-only calls and the
    proposal groups per novelty class. Reads the outputs of the main stage in --out."""
    rel = release_dir()
    A = pd.read_csv(os.path.join(args.annotation, "gene_annotation.tsv.gz"), sep="\t", dtype=str, quoting=3).drop_duplicates("Gene ID")
    A = A.set_index("Gene ID")
    PR = pd.read_csv(os.path.join(args.annotation, "products.tsv.gz"), sep="\t", dtype=str, quoting=3)
    pr_by = {g: list(zip(d["Product"], d["Evidence Code"], d["Assigned By"])) for g, d in PR.groupby("Gene ID")}
    UC = pd.read_csv(os.path.join(args.annotation, "user_comments.tsv.gz"), sep="\t", dtype=str, quoting=3)
    uc_by = {g: list(zip(d["Headline"], d["PubMed ID(s)"])) for g, d in UC.groupby("Gene ID")}
    GO = pd.read_csv(os.path.join(args.annotation, "go_terms.tsv.gz"), sep="\t", dtype=str, quoting=3)
    GO = GO[GO["Is Not"].fillna("") == ""]
    go_by = {g: list(zip(d["Ontology"], d["GO Term Name"], d["Evidence Code"])) for g, d in GO.groupby("Gene ID")}
    nodes = pd.read_parquet(os.path.join(rel, "nodes.parquet")).set_index("gene_id").reindex(ids)
    papers = (nodes["lit_n_localisation"].fillna(0) + nodes["lit_n_phenotype"].fillna(0)).to_numpy()
    prod = A["Product Description"].reindex(ids).to_numpy(object)
    name = A["Gene Name or Symbol"].reindex(ids).to_numpy(object)
    ec = (A["EC numbers"].fillna("N/A") + ";" + A["EC numbers from OrthoMCL"].fillna("N/A")).reindex(ids).to_numpy(object)
    bg = [p for p in prod if isinstance(p, str)]
    C = pd.read_csv(os.path.join(args.out, "confident_calls_scored.csv"), low_memory=False)
    words = {}
    cls, why, ver, vbasis, vsrc = [], [], [], [], []
    for _, r in C.iterrows():
        key = (r["label"], str(r["predicted"]))
        if key not in words:
            y = labels[r["label"]]
            mem = np.flatnonzero(np.array([str(v) == key[1] for v in y]))
            words[key] = IF.specific_words(prod[mem], bg)
        g = pos[r["gene_id"]]
        c, w = IF.novelty_class(KINDS[r["label"]], r["predicted"], prod[g], name[g], go_by.get(r["gene_id"], []),
                                ec[g], int(papers[g]), words[key])
        cls.append(c)
        why.append(w)
        v = IF.annotation_verdict(KINDS[r["label"]], r["predicted"], pr_by.get(r["gene_id"], []), name[g],
                                  go_by.get(r["gene_id"], []), uc_by.get(r["gene_id"], []), ec[g], words[key])
        ver.append(v[0])
        vbasis.append(v[1])
        vsrc.append(v[2])
    C["novelty"], C["novelty_reason"] = cls, why
    C["verdict"], C["verdict_basis"], C["verdict_source"] = ver, vbasis, vsrc
    C["toxodb_product"] = [prod[pos[g]] for g in C["gene_id"]]
    C["toxodb_name"] = [name[pos[g]] for g in C["gene_id"]]
    C["poorly_annotated"] = [IF.poorly_annotated(prod[pos[g]], name[pos[g]]) for g in C["gene_id"]]
    poor = set(C.loc[C["poorly_annotated"], "gene_id"])
    C["new_call"] = C["known"].isna() & ~C["low_data"].astype(bool) & (C["confidence"] >= MIN_CONF)
    tcols = [c for c in C.columns if c.startswith("conf ")]
    C["integration_only"] = C["new_call"] & IF.integration_only(C["conf_all"], C[tcols])
    C.to_csv(os.path.join(args.out, "confident_calls_scored.csv"), index=False)
    S = C[C["new_call"]].groupby(["label", "verdict"]).size().unstack(fill_value=0).reindex(columns=list(IF.VERDICTS),
                                                                                           fill_value=0)
    S["integration_only_new"] = C[C["integration_only"] & (C["verdict"] == "new")].groupby("label").size()
    S["integration_only_supported"] = C[C["integration_only"] & (C["verdict"] == "supported")].groupby("label").size()
    S = S.fillna(0).astype(int)
    S["error_rate_vs_experimental"] = S["likely wrong"] / (S["likely wrong"] + S["validated"]).replace(0, np.nan)
    S["questioned_rate_vs_computational"] = S["questioned"] / (S["questioned"] + S["supported"]).replace(0, np.nan)
    S.to_csv(os.path.join(args.out, "verdict_counts.csv"))
    log(f"verdict per label:\n{S.to_string()}")
    groups, edges = [], []
    scopes = (("new|integration_only", C["integration_only"] & (C["verdict"] == "new")),
              ("supported|integration_only", C["integration_only"] & (C["verdict"] == "supported")),
              ("new|confident", C["new_call"] & (C["verdict"] == "new")),
              ("all|confident", C["new_call"]))
    for scope, mask in scopes:
        for lab in CALL_LABELS:
            sel = C[mask & (C["label"] == lab)]
            if not len(sel):
                continue
            prop = pd.DataFrame({"gene": [pos[g] for g in sel["gene_id"]], "value": sel["predicted"].astype(str)})
            G = IF.proposal_groups(part, labels[lab], prop)
            for _, g in G.iterrows():
                gid = f"{scope}|{lab}|{g['cluster']}|{g['value']}"
                groups.append({"group": gid, "scope": scope, "label": lab, "cluster": g["cluster"], "value": g["value"],
                               "known": g["known"], "proposed": g["proposed"], "enrichment": g["enrichment"],
                               "proposed_poorly_annotated": int(sum(x in poor for x in ids[g["proposed_genes"]])),
                               "known_genes": ";".join(ids[g["known_genes"]]),
                               "proposed_genes": ";".join(ids[g["proposed_genes"]])})
                E = IF.group_edges(list(g["known_genes"]) + list(g["proposed_genes"]), res.embedding, res.rows, k=4,
                                   pairs=known_pairs)
                edges.append(E.assign(group=gid, a=ids[E["a"].to_numpy(int)], b=ids[E["b"].to_numpy(int)]))
    pd.DataFrame(groups).to_csv(os.path.join(args.out, "proposal_groups.csv"), index=False)
    pd.concat(edges).to_csv(os.path.join(args.out, "proposal_edges.csv.gz"), index=False)
    log(f"groups: {pd.DataFrame(groups)['scope'].value_counts().to_dict()}")


#: stage "certainty": label permutations per class for the size-preserving null, and the seed of the
#: extra permutation read as if it were real (the negative control)
CERT_PERMS = 20
NEG_SEED = 10_000
#: fewest null calls of a value before its null falls back to every gene's probability of it
MIN_NULL = 200
_CTX = {}


def _transfer_run(task):
    """One label_transfer run (real labels when seed is None, else labels permuted among known genes), saved
    to <dir>/<label index>_<seed>.npz; skipped when present (the stage is resumable)."""
    i, seed, path = task
    if os.path.exists(path):
        return path
    c = _CTX
    lab = CALL_LABELS[i]
    y = c["labels"][lab] if seed is None else IF.permuted_labels(c["labels"][lab], seed=seed)
    res = c["res"]
    T = ME.label_transfer(res.blocks, y, c["fam"], embedding=res.embedding, rows=res.rows, seed=0)
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, proba=np.asarray(T["proba"], np.float32), classes=np.array([str(x) for x in T["classes"]]),
                        oof=np.asarray(T["oof_mask"], bool), predicted=np.array([str(x) for x in T["predicted"]]),
                        raw=np.asarray(T["raw_confidence"], float), confidence=np.asarray(T["confidence"], float),
                        y=np.array(["" if v is None or (isinstance(v, float) and v != v) else str(v) for v in y]))
    os.replace(tmp, path)
    return path


def certainty(args, log, res, ids, part, labels, fam):
    """Stage "certainty" (Einar 2026-12-02): a certainty for every call of the supplementary table S8.

    Per label class: the real transfer and `--perms` reruns with the labels permuted among known genes
    (inference_findings.permuted_labels), plus one more permutation read as if it were real (negative control).
      p_correct    inference_findings.calibrated_correct on the held-out known genes of the class (class curve,
                   shrunk per-value offset, bootstrap 95 % interval)
      p_value      inference_findings.size_matched_p: the call's stacked probability of its value against the
                   probabilities unlabelled genes reached for the same value under permuted labels
      q_value      Benjamini-Hochberg over every call of every class
      specificity  inference_findings.label_specificity; certainty = chance_corrected(p_correct, chance rate)
    Controls: known genes held out (their true value's P against the known genes' null), the negative-control
    permutation's calls (P should be uniform, p_correct near the chance rate)."""
    import multiprocessing as mp
    run_dir = os.path.join(args.out, "certainty_runs")
    os.makedirs(run_dir, exist_ok=True)
    _CTX.update(res=res, labels=labels, fam=fam)
    seeds = [None] + list(range(1, args.perms + 1)) + [NEG_SEED]
    tasks = [(i, s, os.path.join(run_dir, f"{i}_{'real' if s is None else s}.npz"))
             for s in seeds for i in range(len(CALL_LABELS))]
    todo = [t for t in tasks if not os.path.exists(t[2])]
    log(f"certainty: {len(tasks)} transfer runs, {len(todo)} to do, {args.jobs} processes")
    if todo:
        with mp.get_context("fork").Pool(args.jobs) as pool:
            for k, p in enumerate(pool.imap_unordered(_transfer_run, todo), 1):
                log(f"  {k}/{len(todo)} {os.path.basename(p)}")
    n = len(ids)
    pos = {g: i for i, g in enumerate(ids)}
    low = set(json.load(open(os.path.join(args.out, "summary.json")))["low_data_clusters"])
    scored = (part >= 0) & ~np.isin(part, list(low))
    C = pd.read_csv(os.path.join(args.out, "confident_calls_scored.csv"), low_memory=False)
    C = C[C["new_call"]].reset_index(drop=True)
    A = pd.read_csv(os.path.join(args.out, "all_calls.csv.gz"), low_memory=False)
    load = lambda i, s: np.load(os.path.join(run_dir, f"{i}_{s}.npz"), allow_pickle=False)  # noqa: E731
    out, rel, ctl, pdist = [], [], [], []
    for i, lab in enumerate(CALL_LABELS):
        R = load(i, "real")
        cls = list(R["classes"])
        P, oof, pred, raw, ystr = R["proba"], R["oof"], R["predicted"], R["raw"], R["y"]
        a = A[A["label"] == lab].set_index("gene_id").reindex(ids)
        same = float(np.mean(a["predicted"].astype(str).to_numpy() == pred))
        dconf = float(np.nanmax(np.abs(a["confidence"].to_numpy(float) - R["confidence"])))
        log(f"{lab}: rerun agrees with the table on {same:.4f} of predictions, max confidence change {dconf:.2g}")
        right = pred[oof] == ystr[oof]
        sel = C["label"] == lab
        g = np.array([pos[x] for x in C.loc[sel, "gene_id"]], int)
        v = C.loc[sel, "predicted"].astype(str).to_numpy()
        colv = {c: j for j, c in enumerate(cls)}
        cal = IF.calibrated_correct(raw[oof], right, pred[oof], P[g, [colv[x] for x in v]].astype(float), v,
                                    boot=args.boot, seed=0)
        # A call is the gene's top value, so it is compared with the null runs' CALLS of the same value: the
        # stacked probability of value c on every gene whose top value was c under permuted labels (a giant
        # value is the top value of many genes by chance and reaches high probabilities; it gets no credit).
        # Values called fewer than MIN_NULL times under the null fall back to every gene's probability of c.
        per = []                                               # per permutation: {value: (unknown calls, known calls, all unknown)}
        for s_ in list(range(1, args.perms + 1)) + [NEG_SEED]:
            Z = load(i, s_)
            zc = {c: j for j, c in enumerate(Z["classes"])}        # same classes; ties in size may reorder
            assert set(zc) == set(cls)
            top = np.asarray(Z["predicted"])
            per.append({c: (Z["proba"][~Z["oof"] & scored & (top == c), zc[c]],
                            Z["proba"][Z["oof"] & (top == c), zc[c]],
                            Z["proba"][~Z["oof"] & scored, zc[c]]) for c in cls})

        def pools(use):
            u = {c: np.concatenate([per[k][c][0] for k in use]) for c in cls}
            kn = {c: np.concatenate([per[k][c][1] for k in use]) for c in cls}
            al = {c: np.concatenate([per[k][c][2] for k in use]) for c in cls}
            fb = {c for c in cls if len(u[c]) < MIN_NULL}
            u.update({c: al[c] for c in fb})
            kn.update({c: al[c] for c in cls if len(kn[c]) < MIN_NULL})
            return u, kn, fb
        null_u, null_k, fallback = pools(range(args.perms))
        col = {c: j for j, c in enumerate(cls)}
        score = P[g, [col[x] for x in v]].astype(float)
        p = IF.size_matched_p(score, v, null_u)
        spec = IF.label_specificity(labels[lab], v, n_scored=n)
        chance = spec.loc[v, "label_share_labelled"].to_numpy(float)
        out.append(pd.DataFrame({
            "gene_id": C.loc[sel, "gene_id"].to_numpy(), "label": lab, "predicted": v, "stacked_probability": score,
            "p_correct": cal["p_correct"].to_numpy(), "p_correct_lo": cal["p_correct_lo"].to_numpy(),
            "p_correct_hi": cal["p_correct_hi"].to_numpy(), "p_correct_class": cal["p_class"].to_numpy(),
            "p_value": p, "label_members": spec.loc[v, "members"].to_numpy(int),
            "label_share_genome": spec.loc[v, "label_share_genome"].to_numpy(float),
            "label_information_bits": spec.loc[v, "label_information_bits"].to_numpy(float),
            "label_chance_rate": chance, "certainty": IF.chance_corrected(cal["p_correct"].to_numpy(), chance)}))
        # reliability (known genes, each fold calibrated on the others) and the calibration of `confidence`
        cf = IF.crossfit_correct(raw[oof], right, pred[oof])
        for kind, pp in (("p_correct", cf), ("confidence", R["confidence"][oof])):
            rel.append(IF.reliability_curve(pp, right).assign(label=lab, control="real", score=kind))
        err = IF.calibration_error(cf, right)
        # positive control: known genes held out, their TRUE value's probability against the known null
        kv = pred[oof]
        kp = IF.size_matched_p(raw[oof], kv, null_k)
        # negative control: one more permutation read as if real
        Ng = load(i, NEG_SEED)
        nyo = Ng["y"][Ng["oof"]]
        nright = Ng["predicted"][Ng["oof"]] == nyo
        ncf = IF.crossfit_correct(Ng["raw"][Ng["oof"]], nright, Ng["predicted"][Ng["oof"]])
        rel.append(IF.reliability_curve(ncf, nright).assign(label=lab, control="shuffled", score="p_correct"))
        nu = ~Ng["oof"] & scored
        npred = Ng["predicted"][nu]
        neg_p = []                                             # each permutation read as real against the others
        for k_ in range(len(per)):
            Zk = load(i, NEG_SEED if k_ == len(per) - 1 else k_ + 1)
            zu = ~Zk["oof"] & scored
            zp = np.asarray(Zk["predicted"])[zu]
            zcol = {c: j for j, c in enumerate(Zk["classes"])}
            pu = pools([j for j in range(len(per)) if j != k_])[0]
            neg_p.append(IF.size_matched_p(Zk["proba"][zu, [zcol[x] for x in zp]].astype(float), zp, pu))
        np_ = np.concatenate(neg_p)
        ncal = IF.calibrated_correct(Ng["raw"][Ng["oof"]], nright, Ng["predicted"][Ng["oof"]], Ng["raw"][nu], npred,
                                     boot=0)
        fp = pd.Series(Ng["predicted"][Ng["oof"]]).value_counts(normalize=True)
        ft = pd.Series(nyo).value_counts(normalize=True)
        neg_chance = float(sum(fp.get(c, 0) * ft.get(c, 0) for c in cls))
        ks = IF.ks_uniform(np_)
        ctl.append({"label": lab, "calls": int(sel.sum()), "known_genes": int(oof.sum()), "values": len(cls),
                    "rerun_same_prediction": same, "rerun_max_confidence_change": dconf,
                    "perms": args.perms, "null_scores_per_value": int(len(next(iter(null_u.values())))),
                    "brier": err["brier"], "ece": err["ece"], "auc": err["auc"],
                    "held_out_right": float(right.mean()),
                    "positive_median_p_right": float(np.nanmedian(kp[right])),
                    "positive_share_p_below_0.05_right": float(np.nanmean(kp[right] < 0.05)),
                    "positive_share_q_below_0.05_right": float(np.nanmean(IF.bh_q(kp)[right] < 0.05)),
                    "positive_share_p_below_0.05_wrong": float(np.nanmean(kp[~right] < 0.05)),
                    "values_null_fallback": len(fallback),
                    "positive_median_p_correct_right": float(np.nanmedian(cf[right])) if right.any() else np.nan,
                    "positive_median_p_correct_wrong": float(np.nanmedian(cf[~right])) if (~right).any() else np.nan,
                    "negative_calls": ks["n"], "negative_ks": ks["ks"], "negative_ks_P": ks["P"],
                    "negative_share_p_below_0.05": float(np.nanmean(np_ < 0.05)),
                    "negative_share_p_below_0.01": float(np.nanmean(np_ < 0.01)),
                    "negative_held_out_right": float(nright.mean()), "negative_chance_rate": neg_chance,
                    "negative_mean_p_correct_known": float(np.nanmean(ncf)),
                    "negative_mean_p_correct_calls": float(np.nanmean(ncal["p_correct"]))})
        pdist += [pd.DataFrame({"label": lab, "control": "calls", "p": p}),
                  pd.DataFrame({"label": lab, "control": "held-out known", "p": kp[right]}),
                  pd.DataFrame({"label": lab, "control": "shuffled", "p": np_})]
        log(f"  {lab}: median p_correct {np.median(cal['p_correct']):.3f}; calls P<0.05 {np.mean(p < 0.05):.3f}; "
            f"positive (right) P<0.05 {np.nanmean(kp[right] < 0.05):.3f}; negative KS P {ks['P']:.3g}, held-out right "
            f"{nright.mean():.3f} vs chance {neg_chance:.3f}, mean p_correct {np.nanmean(ncf):.3f}")
    O = pd.concat(out, ignore_index=True)
    O["q_value"] = IF.bh_q(O["p_value"])
    O.to_csv(os.path.join(args.out, "call_certainty.csv"), index=False)
    pd.concat(rel, ignore_index=True).to_csv(os.path.join(args.out, "certainty_reliability.csv"), index=False)
    pd.DataFrame(ctl).to_csv(os.path.join(args.out, "certainty_controls.csv"), index=False)
    pd.concat(pdist, ignore_index=True).to_csv(os.path.join(args.out, "certainty_p_distributions.csv.gz"), index=False)
    log(O.groupby("label").agg(n=("p_correct", "size"), median_p_correct=("p_correct", "median"),
                               q_below_005=("q_value", lambda q: int((q < 0.05).sum())),
                               median_certainty=("certainty", "median")).to_string())


def measurements(args, log, res, ids):
    """How much data backs every (gene, data type) cell of the confidence heatmaps: the number of values
    actually measured (inference_findings.type_measurements). The circle-cell heatmaps of figures 3 and 4
    read their circle sizes from this file."""
    nodes = pd.read_parquet(os.path.join(release_dir(), "nodes.parquet")).set_index("gene_id").reindex(ids)
    TM = IF.type_measurements(nodes, res.views, res.blocks)
    TM.round(0).astype(int).reset_index().to_csv(os.path.join(args.out, "type_measurements.csv.gz"), index=False)
    log("measurements per gene and data type: median " + ", ".join(f"{c} {TM[c].median():.0f}" for c in TM.columns))
    return TM


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="all", choices=["all", "novelty", "certainty", "measurements"])
    ap.add_argument("--perms", type=int, default=CERT_PERMS, help="certainty: label permutations per class")
    ap.add_argument("--jobs", type=int, default=1, help="certainty: transfer runs in parallel")
    ap.add_argument("--boot", type=int, default=200, help="certainty: bootstrap resamples of the calibration")
    ap.add_argument("--annotation", default=ANNOTATION)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    d = pickle.load(open(os.path.join(V14, "cluster_result.pkl"), "rb"))
    res, ids = d["res"], np.asarray(d["ids"], object)
    n = len(ids)
    pos = {g: i for i, g in enumerate(ids)}
    part = np.asarray(res.partition)
    if args.stages == "measurements":
        measurements(args, log, res, ids)
        return 0
    meta = pickle.load(open(os.path.join(E24, "meta.pkl"), "rb"))
    m2n = np.array([pos.get(g, -1) for g in meta["ids"]])

    def to_nodes(arr, fill=None):
        out = np.full(n, fill, dtype=object)
        ok = m2n >= 0
        out[m2n[ok]] = np.asarray(arr, object)[ok]
        return out
    labels = {k: to_nodes(np.asarray(v[0], object)) for k, v in meta["labels"].items()}
    hyp = to_nodes(meta["hyp"], False).astype(bool)
    erow = meta["rows"]
    xl = np.c_[m2n[erow[meta["pairs"]["crosslink (XL-MS, measured)"][:, 0]]],
               m2n[erow[meta["pairs"]["crosslink (XL-MS, measured)"][:, 1]]]]
    xl = xl[(xl >= 0).all(axis=1)]
    if args.stages == "certainty":
        D22 = pickle.load(open(os.path.join(E22, "inputs.pkl"), "rb"))
        fmap = dict(zip(D22["ids"], D22["fam"]))
        del D22
        certainty(args, log, res, ids, part, labels, np.array([fmap.get(g, g) for g in ids], object))
        return 0
    if args.stages == "novelty":
        sp = meta["pairs"]["STRING, measured in Toxoplasma"]
        st = np.c_[m2n[erow[sp[:, 0]]], m2n[erow[sp[:, 1]]]]
        novelty(args, log, res, ids, pos, part, labels, {"crosslinks": xl, "STRING": st[(st >= 0).all(axis=1)]})
        return 0

    rel = release_dir()
    nodes = pd.read_parquet(os.path.join(rel, "nodes.parquet")).set_index("gene_id").reindex(ids)
    idt = pd.read_csv(os.path.join(DATA, "toxodb_identity.tsv"), sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    prod = pd.Series(ids).map(idt["product"]).to_numpy(object)
    gname = pd.Series(ids).map(idt["gene_name"]).to_numpy(object)
    z = np.load(os.path.join(rel, "graph.npz"), allow_pickle=False)
    gid = z["gene_ids"].astype(str)
    g2n = np.array([pos.get(g, -1) for g in gid])

    def layer(name):
        a, b = g2n[z[f"{name}__a"]], g2n[z[f"{name}__b"]]
        P = np.c_[a, b]
        return P[(P >= 0).all(axis=1) & (P[:, 0] != P[:, 1])]
    ipms = pd.read_parquet(IPMS)
    ip = np.array([(pos[a], pos[b]) for a, b in zip(ipms["bait"], ipms["prey"]) if a in pos and b in pos and a != b])
    copur = np.unique(np.sort(np.vstack([ip, layer("ip_ms"), layer("pulldown_reprocessed")]), axis=1), axis=0)
    struct = layer("struct")
    pairsets = {"crosslinks": xl, "co-purification": copur, "structure": struct}
    pd.concat([pd.DataFrame({"gene_a": ids[P[:, 0]], "gene_b": ids[P[:, 1]], "kind": k}) for k, P in pairsets.items()]
              ).to_csv(os.path.join(args.out, "evidence_pairs.csv.gz"), index=False)
    log(f"pairs: crosslinks {len(xl)}, co-purification {len(copur)}, structure {len(struct)}")

    pf = pd.read_parquet(os.path.join(rel, "pf_nodes.parquet"))
    pfid = pd.read_csv(os.path.join(DATA, "plasmodb_identity.tsv"), sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    pf_prod = pf["gene_id"].map(pfid["product"]).fillna(pf.get("product")).to_numpy(object)
    pf_loc = pf["lopit_pf_location"].to_numpy(object)
    oi = IF.orthologue_index(nodes["orthogroup"].to_numpy(object), pf["orthogroup"].to_numpy(object))

    def first(vals, idx):
        for j in idx:
            v = vals[j]
            if isinstance(v, str) and v and "hypothetical" not in v.lower() and "unknown" not in v.lower():
                return v
        return None
    tg_pf_loc = np.array([first(pf_loc, oi.get(i, [])) for i in range(n)], object)
    tg_pf_prod = np.array([first(pf_prod, oi.get(i, [])) for i in range(n)], object)
    tg_pf_ids = np.array([";".join(pf["gene_id"].iloc[oi[i]]) if i in oi else "" for i in range(n)], object)
    has_loc = np.array([isinstance(v, str) for v in tg_pf_loc])
    has_pfp = np.array([isinstance(v, str) for v in tg_pf_prod])
    bg_prod = [p for p in prod if isinstance(p, str)]
    bg_pf = list(tg_pf_prod[has_pfp])

    D22 = pickle.load(open(os.path.join(E22, "inputs.pkl"), "rb"))
    fmap = dict(zip(D22["ids"], D22["fam"]))
    fam = np.array([fmap.get(g, g) for g in ids], object)

    # ------------------------------------------------------------------ low-data clusters
    PE = IF.protein_evidence(nodes, [c for c in nodes.columns if c.startswith(MS_PREFIXES)])
    meas = PE["signs"].to_numpy()
    LD = IF.low_data_clusters(part, meas)
    PE.assign(cluster=part).reset_index().to_csv(os.path.join(args.out, "protein_evidence.csv"), index=False)
    LD.to_csv(os.path.join(args.out, "cluster_data_coverage.csv"))
    measurements(args, log, res, ids)
    low = set(LD.index[LD["low_data"]])
    pd.DataFrame({"gene_id": ids, "cluster": part, "protein_signs": meas, "uncharacterised": hyp}).to_csv(
        os.path.join(args.out, "genes.csv"), index=False)
    log(f"low-data clusters: {sorted(low)}; {LD.loc[sorted(low)].to_dict('index') if low else ''}")

    # ------------------------------------------------------------------ label calls
    calls = []
    trust = []
    words_by = {}
    TB = IF.type_blocks(res.blocks)
    typeconf = []
    for lab in CALL_LABELS:
        y = labels[lab]
        T = ME.label_transfer(res.blocks, y, fam, embedding=res.embedding, rows=res.rows, seed=0)
        conf = np.asarray(T["confidence"], float)
        pred = np.asarray(T["predicted"], object)
        known = np.array([pd.notna(v) for v in y])
        binary = lab in POSITIVE
        P = np.asarray(T["proba"])
        cls = list(T["classes"])
        tr = pd.DataFrame({"label": lab, "known": y, "predicted": pred, "confidence": conf})
        if lab in ("hyperLOPIT niche", "KEGG pathway (copied by orthology)", "enzymatic function (EC class)"):
            pd.DataFrame(P, columns=[str(c) for c in cls]).assign(gene_id=ids, known=y, oof=T["oof_mask"]).to_parquet(
                os.path.join(args.out, f"proba_{lab.split()[0]}.parquet"), index=False)
        trust.append(tr)
        # the same call read by models trained on one data type each (integration test, figure 3A)
        tc = {"gene_id": ids, "label": lab, "predicted": pred, "confidence": conf,
              "conf_all": IF.value_confidence(T["proba"], T["classes"], y, T["oof_mask"], pred)}
        for tname, tb in TB.items():
            Tt = ME.label_transfer(tb, y, fam, seed=0)
            tc[f"conf {tname}"] = IF.value_confidence(Tt["proba"], Tt["classes"], y, Tt["oof_mask"], pred)
        typeconf.append(pd.DataFrame(tc))
        log(f"  {lab}: single-type models done")
        if binary:                                           # a binary label: the call is "True"
            tcls = POSITIVE[lab]
            score = P[:, cls.index(tcls)]
            pd.DataFrame({"gene_id": ids, "label": lab, "known": y, "score": score, "confidence": conf,
                          "predicted": pred}).to_csv(os.path.join(args.out, f"binary_scores_{lab.split()[0].replace('-', '_')}_{lab.split()[1].strip('()')}.csv"), index=False)
        for v in pd.unique(pred[~known]):
            if binary and str(v) != POSITIVE[lab]:
                continue
            mem = np.flatnonzero(np.array([str(a) == str(v) for a in y]) & known)
            if len(mem) < 3:
                continue
            w_tg = IF.specific_words(prod[mem], bg_prod)
            w_pf = IF.specific_words(tg_pf_prod[mem], bg_pf)
            words_by[(lab, str(v))] = {"tg": w_tg, "pf": w_pf}
            cand = np.flatnonzero(~known & (pred == v) & (conf >= MIN_CONF) & (part >= 0))
            for g in cand:
                row = {"gene_id": ids[g], "gene_name": gname[g], "product": prod[g], "label": lab,
                       "predicted": str(v), "confidence": conf[g], "known": None, "cluster": int(part[g]),
                       "uncharacterised": bool(hyp[g]), "low_data": int(part[g]) in low,
                       "named_by_product": bool(IF.names_label(prod[g], w_tg)), "members": len(mem),
                       "pf_orthologues": tg_pf_ids[g], "pf_product": tg_pf_prod[g], "pf_location": tg_pf_loc[g]}
                for name, PS in pairsets.items():
                    e = IF.partner_evidence(g, mem, PS, n)
                    row[f"partners {name}"] = e["partners"]
                    row[f"observed {name}"] = e["observed"]
                    row[f"expected {name}"] = e["expected"]
                    row[f"P {name}"] = e["P"] if e["partners"] else np.nan
                    row[f"hit {name}"] = ";".join(ids[e["hit"]])
                a = IF.attribute_evidence(tg_pf_loc[g], tg_pf_loc[mem], tg_pf_loc[has_loc])
                row.update({"share Plasmodium location": a["share"], "background Plasmodium location": a["background"],
                            "P Plasmodium location": a["P"]})
                w = IF.word_evidence(tg_pf_prod[g], w_pf, bg_pf)
                row.update({"words Plasmodium name": ",".join(w["words"]), "P Plasmodium name": w["P"]})
                calls.append(row)
        log(f"{lab}: {int((~known & (conf >= MIN_CONF)).sum())} confident calls on unlabelled genes")
    TC = pd.concat(typeconf)
    TC.to_csv(os.path.join(args.out, "type_confidence.csv.gz"), index=False)
    C = pd.DataFrame(calls)
    C.to_csv(os.path.join(args.out, "confident_calls.csv"), index=False)
    TR = pd.concat(trust)
    LP.held_out_precision(TR).to_csv(os.path.join(args.out, "held_out_precision.csv"), index=False)
    LP.held_out_precision(TR, by_label=True).to_csv(os.path.join(args.out, "held_out_precision_by_label.csv"), index=False)
    TR.assign(gene_id=np.tile(ids, len(CALL_LABELS))).to_csv(os.path.join(args.out, "all_calls.csv.gz"), index=False)

    pcols = [f"P {k}" for k in LINES]
    Cn = C.copy()
    Cn["combined_P"] = [IF.combine_p(r) for r in Cn[pcols].to_numpy()]
    Cn["lines_supporting"] = (Cn[pcols] < 0.05).sum(axis=1)
    Cn["new_confident"] = Cn["known"].isna() & ~Cn["named_by_product"] & ~Cn["low_data"]
    Cn.to_csv(os.path.join(args.out, "confident_calls_scored.csv"), index=False)

    # ------------------------------------------------------------------ null: the same calls, shuffled labels
    N = Cn[Cn["new_confident"]].reset_index(drop=True)
    nulls = []
    for s in range(5):
        sv = IF.shuffled_values(N["predicted"].to_numpy(object), N["label"].to_numpy(object), seed=s)
        for i, r in N.iterrows():
            lab, v, g = r["label"], sv[i], pos[r["gene_id"]]
            y = labels[lab]
            mem = np.flatnonzero(np.array([str(a) == str(v) for a in y]))
            ps = []
            for name, PS in pairsets.items():
                e = IF.partner_evidence(g, mem, PS, n)
                ps.append(e["P"] if e["partners"] else np.nan)
            ps.append(IF.attribute_evidence(tg_pf_loc[g], tg_pf_loc[mem], tg_pf_loc[has_loc])["P"])
            wp = words_by.get((lab, str(v)), {}).get("pf") or IF.specific_words(tg_pf_prod[mem], bg_pf)
            ps.append(IF.word_evidence(tg_pf_prod[g], wp, bg_pf)["P"])
            nulls.append({"seed": s, "gene_id": r["gene_id"], "label": lab, "shuffled_value": v,
                          **{f"P {k}": p for k, p in zip(LINES, ps)}, "combined_P": IF.combine_p(ps),
                          "lines_supporting": int(sum(p < 0.05 for p in ps if p == p))})
    NU = pd.DataFrame(nulls)
    NU.to_csv(os.path.join(args.out, "null_shuffled_calls.csv"), index=False)
    Cn["q"] = np.nan
    Cn["q_shuffled"] = np.nan
    for lab in N["label"].unique():                        # BH within each label class; and against its null
        m = (Cn["label"] == lab) & Cn["new_confident"]
        Cn.loc[m, "q"] = IF.bh_q(Cn.loc[m, "combined_P"])
        Cn.loc[m, "q_shuffled"] = IF.empirical_q(Cn.loc[m, "combined_P"], NU.loc[NU["label"] == lab, "combined_P"])
    Cn["finding"] = Cn["new_confident"] & (Cn["q"] <= Q_MAX) & (Cn["lines_supporting"] > 0)
    Cn.to_csv(os.path.join(args.out, "confident_calls_scored.csv"), index=False)
    Fd = Cn[Cn["finding"]].sort_values(["combined_P", "confidence"], ascending=[True, False])
    Fd.to_csv(os.path.join(args.out, "findings.csv"), index=False)
    log(f"findings (q <= {Q_MAX}): {Fd['label'].value_counts().to_dict()}")
    log(f"null: {len(NU)} shuffled calls; supported {np.mean(NU['lines_supporting'] > 0):.3f} vs real "
        f"{np.mean(N['lines_supporting'] > 0):.3f}")

    # ------------------------------------------------------------------ integration-only calls and groups
    tcols = [c for c in TC.columns if c.startswith("conf ")]
    Cn = Cn.merge(TC.drop(columns=["confidence"]), on=["gene_id", "label", "predicted"], how="left")
    Cn["best_single"] = Cn[tcols].max(axis=1)
    Cn["integration_only"] = Cn["new_confident"] & IF.integration_only(Cn["conf_all"], Cn[tcols])
    Cn.to_csv(os.path.join(args.out, "confident_calls_scored.csv"), index=False)
    log(f"integration-only calls: {Cn[Cn['integration_only']]['label'].value_counts().to_dict()}")
    known_pairs = {"crosslinks": xl, "STRING": np.c_[m2n[erow[meta["pairs"]["STRING, measured in Toxoplasma"][:, 0]]],
                                                     m2n[erow[meta["pairs"]["STRING, measured in Toxoplasma"][:, 1]]]]}
    known_pairs = {k: P[(P >= 0).all(axis=1)] for k, P in known_pairs.items()}
    groups, edges = [], []
    for scope, mask in (("integration_only", Cn["integration_only"]), ("confident", Cn["new_confident"])):
        for lab in CALL_LABELS:
            sel = Cn[mask & (Cn["label"] == lab)]
            if not len(sel):
                continue
            prop = pd.DataFrame({"gene": [pos[g] for g in sel["gene_id"]], "value": sel["predicted"].astype(str)})
            G = IF.proposal_groups(part, labels[lab], prop)
            for _, g in G.iterrows():
                gid = f"{scope}|{lab}|{g['cluster']}|{g['value']}"
                groups.append({"group": gid, "scope": scope, "label": lab, "cluster": g["cluster"], "value": g["value"],
                               "known": g["known"], "proposed": g["proposed"], "enrichment": g["enrichment"],
                               "known_genes": ";".join(ids[g["known_genes"]]),
                               "proposed_genes": ";".join(ids[g["proposed_genes"]])})
                E = IF.group_edges(list(g["known_genes"]) + list(g["proposed_genes"]), res.embedding, res.rows, k=4,
                                   pairs=known_pairs)
                edges.append(E.assign(group=gid, a=ids[E["a"].to_numpy(int)], b=ids[E["b"].to_numpy(int)]))
    pd.DataFrame(groups).to_csv(os.path.join(args.out, "proposal_groups.csv"), index=False)
    pd.concat(edges).to_csv(os.path.join(args.out, "proposal_edges.csv.gz"), index=False)
    log(f"groups: {len(groups)}")

    # ------------------------------------------------------------------ host evidence (figure 4B)
    seq = nodes["sequence"].to_numpy(object)
    sp = nodes["has_signal_peptide"].fillna(0).to_numpy(float) > 0
    texel = np.array([IF.texel_motif(s) for s in seq])
    pvm = nodes["pvm_proximity_positive"].to_numpy(float)
    htx = nodes["hosttx_padj"].to_numpy(float)
    hb = pd.read_parquet(os.path.join(rel, "host_bridges.parquet"))
    host_ip = np.isin(ids, hb["gene_id"].unique())
    pf_exp = pf["is_exported"].fillna(False).to_numpy(bool)
    tg_pf_exp = np.array([any(pf_exp[j] for j in oi.get(i, [])) if i in oi else np.nan for i in range(n)], object)
    H = pd.DataFrame({"gene_id": ids, "cluster": part, "signal_peptide": sp, "texel": texel,
                      "pvm_proximity": pvm, "host_response_padj": htx, "host_ip_partners": host_ip,
                      "pf_exported": tg_pf_exp, "pf_location": tg_pf_loc, "uncharacterised": hyp})
    H.to_csv(os.path.join(args.out, "host_evidence.csv"), index=False)
    yh = labels["host-facing (papers)"]
    hc = Cn[(Cn["label"] == "host-facing (papers)") & Cn["new_confident"]]["gene_id"]
    flags = pd.DataFrame({"signal peptide": sp, "TEXEL motif": texel,
                          "PVM proximity": np.where(np.isnan(pvm), np.nan, pvm > 0),
                          "host response": np.where(np.isnan(htx), np.nan, htx < 0.05),
                          "host protein partners": host_ip,
                          "exported in Plasmodium": pd.to_numeric(pd.Series(tg_pf_exp), errors="coerce").to_numpy()})
    groups = {"random genes": part >= 0, "known host-facing": np.array([v == "host-facing" for v in yh]),
              "new candidates": np.isin(ids, hc)}
    IF.group_rates(flags, groups).to_csv(os.path.join(args.out, "host_evidence_rates.csv"), index=False)

    # ------------------------------------------------------------------ metabolism (figure 4A)
    sets = {}
    for lab, kind in (("KEGG pathway (copied by orthology)", "pathway"), ("enzymatic function (EC class)", "EC")):
        y = labels[lab]
        for v in pd.Series(y[pd.notna(y)]).unique():
            idx = np.flatnonzero(y == v)
            if len(idx) >= 5:
                sets[f"{kind}|{v}"] = idx
    S = CE.set_best_share(part, sets, shuffles=50, seed=0)
    S.to_csv(os.path.join(args.out, "metabolic_set_best_share.csv"), index=False)
    res.enrichment.to_csv(os.path.join(args.out, "cluster_enrichment.csv"), index=False)
    json.dump({"min_confidence": MIN_CONF, "q_max": Q_MAX, "labels": CALL_LABELS, "lines": LINES, "low_data_clusters": sorted(map(int, low)),
               "pairs": {k: int(len(v)) for k, v in pairsets.items()}},
              open(os.path.join(args.out, "summary.json"), "w"), indent=1)
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
