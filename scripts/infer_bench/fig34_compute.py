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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    d = pickle.load(open(os.path.join(V14, "cluster_result.pkl"), "rb"))
    res, ids = d["res"], np.asarray(d["ids"], object)
    n = len(ids)
    pos = {g: i for i, g in enumerate(ids)}
    part = np.asarray(res.partition)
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
    low = set(LD.index[LD["low_data"]])
    pd.DataFrame({"gene_id": ids, "cluster": part, "protein_signs": meas, "uncharacterised": hyp}).to_csv(
        os.path.join(args.out, "genes.csv"), index=False)
    log(f"low-data clusters: {sorted(low)}; {LD.loc[sorted(low)].to_dict('index') if low else ''}")

    # ------------------------------------------------------------------ label calls
    calls = []
    trust = []
    words_by = {}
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
