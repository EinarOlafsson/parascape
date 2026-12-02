"""Data for paper figures 2 and 3, version 14: every number from ParaScape package functions.

As version 13, plus: the map is the one `cluster_search.choose_map` chose in the search directory (results.json
best_map; Einar 2026-12-02: the most trustworthy map among all near-ties), and cluster names are computed
(`cluster_search.cluster_names` from the most enriched known label; `cluster_evidence.cluster_theme_name` from
the members for clusters with no enriched label).

  clustering        cluster_all.cluster_all with the package default (Leiden-CPM 0.005, k 15, whitened; E24),
                    on the chosen strategy's views and weights (cluster_fig_v2.Ctx); Result: partition,
                    embedding, blocks, enrichment, drivers
  evidence          cluster_evidence: pair ranks in the profile (known vs random), pair enrichment per cluster,
                    best-cluster share of known sets vs shuffled, held-out partner recall vs shuffled
  label transfer    methods.label_transfer for hyperLOPIT niche and CORUM complex (all labelled genes train;
                    family-held-out folds), then cluster_evidence.agreeing_calls and partner_support
Known pairs (crosslinks, STRING measured, CORUM copied), labels, families and the held-out split are the E24
inputs (infer_bench/E24_2026_12_01/run/meta.pkl, e24_inputs.py); IP-MS pairs from ms_enrichment/pairs.parquet.

    PARASCAPE_CACHE=... PARASCAPE_DECISIONS=... PARASCAPE_SELECT=... python v13_compute.py --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
from parascape import cluster_evidence as CE  # noqa: E402
from parascape import methods as ME  # noqa: E402

E24 = os.environ.get("PARASCAPE_E24_RUN", "/media/carruthers/mnt2/parascape/infer_bench/E24_v14_2026_12_02/run")
IDENTITY = os.path.join(os.path.dirname(os.path.dirname(HERE)), "parascape", "data", "toxodb_identity.tsv")
E22 = "/media/carruthers/mnt2/parascape/infer_bench/E22_2026_12_01/run"
IPMS = "/media/carruthers/mnt2/parascape/ms_enrichment/pairs.parquet"
PAIR_SETS = ("crosslink (XL-MS, measured)", "STRING, measured in Toxoplasma", "CORUM, copied by orthology")
SET_LABELS = {"complex (CORUM human, copied by orthology)": "complex", "hyperLOPIT niche": "compartment",
              "KEGG pathway (copied by orthology)": "pathway"}


def base(v):
    return re.sub(r"\s+\d+$", "", str(v))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="cluster,evidence,transfer,names")
    args = ap.parse_args(argv)
    st = set(s for s in args.stages.split(",") if s)
    if st - {"cluster", "evidence", "transfer", "names"}:
        raise SystemExit(f"unknown stages {st}")
    os.makedirs(args.out, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    meta = pickle.load(open(os.path.join(E24, "meta.pkl"), "rb"))
    res_path = os.path.join(args.out, "cluster_result.pkl")
    if "cluster" in st or not os.path.exists(res_path):
        from parascape.infer_benchmark import BenchmarkContext
        ctx = BenchmarkContext(log)
        res = ctx.run(0, read=True)
        ids = ctx.ids
        pickle.dump({"res": res, "ids": ids}, open(res_path, "wb"), protocol=4)
    else:
        d = pickle.load(open(res_path, "rb"))
        res, ids = d["res"], d["ids"]
    part = np.asarray(res.partition)
    pos = {g: i for i, g in enumerate(ids)}
    # E24 arrays (meta ids) -> node order
    mid = meta["ids"]
    m2n = np.array([pos.get(g, -1) for g in mid])
    def to_nodes(arr, fill=None):
        out = np.full(len(ids), fill, dtype=object)
        ok = m2n >= 0
        out[m2n[ok]] = np.asarray(arr, object)[ok]
        return out
    labels = {k: to_nodes(np.asarray(v[0], object)) for k, v in meta["labels"].items()}
    heldout = to_nodes(meta["fin"], False).astype(bool)
    hyp = to_nodes(meta["hyp"], False).astype(bool)
    erow = meta["rows"]                                          # meta pair indices index these genes
    pairs = {k: np.c_[m2n[erow[P[:, 0]]], m2n[erow[P[:, 1]]]] for k, P in meta["pairs"].items()}
    w24 = pd.read_csv(os.path.join(E24, "chosen_partition.csv"))
    from sklearn.metrics import adjusted_rand_score
    p24 = np.full(len(ids), -1)
    p24[[pos[g] for g in w24["gene_id"]]] = w24["cluster"].to_numpy()
    both = (p24 >= 0) & (part >= 0)
    summary = {"genes": int(len(ids)), "clustered": int((part >= 0).sum()), "clusters": int(part.max() + 1),
               "ari_vs_search_winner": float(adjusted_rand_score(p24[both], part[both])), "settings": res.settings}
    log(f"clustering: {summary}")
    pd.DataFrame({"gene_id": ids, "cluster": part, "heldout": heldout, "uncharacterised": hyp}).to_csv(
        os.path.join(args.out, "genes.csv"), index=False)
    res.table.to_csv(os.path.join(args.out, "cluster_table.csv"), index=False)
    res.enrichment.to_csv(os.path.join(args.out, "cluster_enrichment.csv"), index=False)
    res.drivers.to_csv(os.path.join(args.out, "cluster_drivers.csv"), index=False)

    if "evidence" in st:
        # pair ranks in the integrated profile (rows of the embedding)
        rpos = {int(r): i for i, r in enumerate(res.rows)}
        curves = []
        grid = np.unique(np.round(np.logspace(0, np.log10(len(res.rows) - 1), 60)).astype(int))
        for name in PAIR_SETS:
            P = pairs[name]
            P = np.array([(rpos[a], rpos[b]) for a, b in P if a in rpos and b in rpos and a != b])
            rk = CE.pair_ranks(res.embedding, P)
            rr = CE.pair_ranks(res.embedding, CE.random_pairs(len(res.rows), min(len(P), 20000), seed=1))
            for g, a, b in zip(grid, CE.rank_curve(rk, grid), CE.rank_curve(rr, grid)):
                curves.append({"pairs": name, "rank": int(g), "known": float(a), "random": float(b), "n": int(len(P))})
            log(f"ranks {name}: {len(P)} pairs, median rank {np.median(rk):.0f}")
        pd.DataFrame(curves).to_csv(os.path.join(args.out, "pair_rank_curves.csv"), index=False)
        allP = np.unique(np.sort(np.vstack([pairs[k] for k in PAIR_SETS]), axis=1), axis=0)
        allP = allP[(allP >= 0).all(axis=1)]
        CE.pair_enrichment(part, allP).to_csv(os.path.join(args.out, "pair_enrichment.csv"))
        sets = {}
        for lab, kind in SET_LABELS.items():
            y = labels[lab]
            for v in pd.Series(y[pd.notna(y)]).unique():
                idx = np.flatnonzero(y == v)
                if len(idx) >= 5:
                    sets[f"{kind}|{v}"] = idx
        S = CE.set_best_share(part, sets, shuffles=50, seed=0)
        S["kind"] = S["set"].str.split("|").str[0]
        S["name"] = S["set"].str.split("|", n=1).str[1]
        S.to_csv(os.path.join(args.out, "set_best_share.csv"), index=False)
        rows = []
        for name in PAIR_SETS:
            P = pairs[name]
            P = P[(P >= 0).all(axis=1)]
            rows.append({"pairs": name, **CE.heldout_partner_recall(part, P, heldout, shuffles=50, seed=0)})
        pd.DataFrame(rows).to_csv(os.path.join(args.out, "heldout_partner_recall.csv"), index=False)
        json.dump(summary, open(os.path.join(args.out, "summary.json"), "w"), indent=1, default=str)

    if "transfer" in st:
        D22 = pickle.load(open(os.path.join(E22, "inputs.pkl"), "rb"))            # gene families (E7)
        fmap = dict(zip(D22["ids"], D22["fam"]))
        fam = np.array([fmap.get(g, g) for g in ids], object)
        ipms = pd.read_parquet(IPMS)
        ipP = np.array([(pos[a], pos[b]) for a, b in zip(ipms["bait"], ipms["prey"]) if a in pos and b in pos and a != b])
        out = []
        for lab in ("hyperLOPIT niche", "complex (CORUM human, copied by orthology)"):
            y = labels[lab]
            T = ME.label_transfer(res.blocks, y, fam, embedding=res.embedding, rows=res.rows, seed=0)
            Mv = CE.cluster_majority(part, y)
            same = (lambda a, b: base(a) == base(b)) if lab == "hyperLOPIT niche" else None
            ok = CE.agreeing_calls(part, T["predicted"], T["confidence"], y, Mv["value"].to_dict(), 0.5, same)
            df = pd.DataFrame({"gene_id": ids, "label": lab, "known": y, "predicted": T["predicted"],
                               "confidence": T["confidence"], "cluster": part, "uncharacterised": hyp,
                               "agrees": ok})
            if lab != "hyperLOPIT niche":
                members = {}
                for g in np.flatnonzero(ok):
                    members[int(g)] = np.flatnonzero(y == T["predicted"][g])
                sup = CE.partner_support(np.flatnonzero(ok), members, {"crosslinks": pairs[PAIR_SETS[0]], "IP-MS": ipP})
                df = df.merge(sup.assign(gene_id=ids[sup["gene"].to_numpy()]).drop(columns="gene") if len(sup) else
                              pd.DataFrame(columns=["gene_id", "crosslinks", "IP-MS"]), on="gene_id", how="left")
            out.append(df)
            Mv.assign(label=lab).to_csv(os.path.join(args.out, f"cluster_value_{'niche' if 'LOPIT' in lab else 'complex'}.csv"))
            log(f"label transfer {lab}: {int(ok.sum())} agreeing calls")
        pd.concat(out).to_csv(os.path.join(args.out, "label_calls.csv"), index=False)
    if "names" in st:
        from parascape import cluster_search as CS
        R = json.load(open(os.path.join(E24, "results.json")))
        best = R["best_map"]                                       # cluster_search.choose_map
        Y = np.load(os.path.join(E24, "maps", best + ".npy"))
        mrows = mid[erow]
        pd.DataFrame({"gene_id": mrows, "x": Y[:, 0], "y": Y[:, 1], "map": best}).to_csv(
            os.path.join(args.out, "map.csv"), index=False)
        known_names = CS.cluster_names(part, labels)
        idt = pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")
        prod = pd.Series(ids).map(idt["product"]).to_numpy()
        tab = res.table.set_index("cluster")
        rows = []
        for k, nm in known_names.items():
            m = part == k
            by = "known label"
            if nm == f"cluster {k}":
                drv = [re.sub(r"\s*\([\d.]+x\)$", "", x.strip()) for x in str(tab.loc[k, "driven by"]).split(",")
                       if x.strip()] if k in tab.index else []
                nm, by = CE.cluster_theme_name(prod[m], hyp[m], drv), "members"
            rows.append({"cluster": int(k), "name": nm, "named_by": by, "genes": int(m.sum()),
                         "uncharacterised_share": float(hyp[m].mean())})
        N = pd.DataFrame(rows)
        dup = N["name"].duplicated(keep=False)                    # same name twice: a unique form with the size
        N["unique_name"] = N["name"]
        N.loc[dup, "unique_name"] = N.loc[dup].apply(lambda r: f"{r['name']}, {r['genes']} genes", axis=1)
        N.to_csv(os.path.join(args.out, "names.csv"), index=False)
        summary.update({"map": best, "map_rule": "cluster_search.choose_map"})
        json.dump(summary, open(os.path.join(args.out, "summary.json"), "w"), indent=1, default=str)
        log(f"map {best}; names: {N['named_by'].value_counts().to_dict()}")
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
