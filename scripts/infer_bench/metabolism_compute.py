"""Data for the metabolism figure: what ParaScape adds to a pathway, and WHERE in the cascade it sits.

The membership half is already computed (`fig6_compute.py` -> `paper_figs_v16/fig6_data`): known and added
members, held-out precision-recall, the leave-study-out tracking and the per-gene drug and stage responses.
Nothing here recomputes any of that. What is new is the PLACEMENT question, and every number of it comes
from ParaScape package functions:

  * `pathway_atlas.segment_of` -- the part of the cascade each KNOWN member anchors, from its ToxoDB product;
  * `pathway_atlas.member_similarity` / `place_in_cascade` -- which part each ADDED member sits closest to in
    the integrated map, with the margin to the runner-up;
  * `pathway_atlas.segment_recovery` / `placement_confidence` -- the same rule run leave-one-out on the known
    members, which is what turns a margin into a confidence;
  * `pathway_atlas.pathway_confidence` -- the calibrated chance of membership of each of the ten pathways,
    for the confidence heatmaps beside the networks;
  * `seed_set_features.order_members` -- upstream or downstream from domain logic, recorded physical links
    and expression timing, and where the data cannot order two members.

Resumable: each stage writes <stage>.DONE in --out and is skipped when it is there.

    PARASCAPE_CACHE=... python -I metabolism_compute.py --out DIR [--stages confidence,placement,order]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import pathway_atlas as PA  # noqa: E402

#: the membership half, computed by fig6_compute.py; read only
FIG6 = os.environ.get("PARASCAPE_FIG6_DATA", "/media/carruthers/mnt2/parascape/paper_figs_v16/fig6_data")
V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/cluster_result.pkl"
DATA = os.path.join(ROOT, "parascape", "data")
#: the pathways that gained members and have parts a reader would recognise
PLACED = ("ETC / OXPHOS", "glycolysis")


def stamp(out, stage):
    open(os.path.join(out, f"{stage}.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))


def done(out, stage):
    return os.path.exists(os.path.join(out, f"{stage}.DONE"))


def load_cluster():
    d = pickle.load(open(V14, "rb"))
    return d["res"], np.asarray(d["ids"], object)


def labels(ids):
    """The training labels in node order, exactly as fig6_compute builds them."""
    seeds = PA.seed_members()
    idt = pd.read_csv(os.path.join(DATA, "toxodb_identity.tsv"), sep="\t").drop_duplicates(
        "gene_id").set_index("gene_id")
    d = os.path.join(DATA, "interaction_labels")
    link = pd.read_csv(os.path.join(d, "kegg_link_pathway_tgo.tsv"), sep="\t", header=None,
                       names=["ncbi", "path"])
    m = pd.read_csv(os.path.join(d, "kegg_ncbi_to_tgme49.tsv"), sep="\t", dtype=str)
    link["ncbi"] = link["ncbi"].str.replace("tgo:", "", regex=False)
    kegg = set(link.merge(m, left_on="ncbi", right_on="ncbi_gene")["gene_id"].dropna())
    names = pd.Series(ids).map(idt["gene_name"]).to_numpy(object)
    prods = pd.Series(ids).map(idt["product"]).to_numpy(object)
    other = PA.other_function(ids, names, prods, kegg, set(seeds["gene_id"]))
    return PA.training_labels(ids, seeds, other), idt


def read_transfer(path):
    P = pd.read_parquet(path)
    classes = [c for c in P.columns if c not in ("gene_id", "predicted", "confidence", "oof")]
    return {"classes": classes, "proba": P[classes].to_numpy(float),
            "oof_mask": P["oof"].to_numpy(bool)}, P["gene_id"].to_numpy(object)


# ============================================================================================ stages
def stage_confidence(out, log):
    """Calibrated confidence of membership of every pathway, for each member drawn in the figure."""
    T, ids = read_transfer(os.path.join(FIG6, "transfer_main.parquet"))
    y, _idt = labels(ids)
    C = PA.pathway_confidence(T["proba"], T["classes"], y, T["oof_mask"])
    F = pd.DataFrame(C, columns=list(PA.PATHWAYS))
    F.insert(0, "gene_id", ids)
    F.to_csv(os.path.join(out, "pathway_confidence.csv.gz"), index=False)
    log(f"confidence matrix {F.shape[0]} genes x {len(PA.PATHWAYS)} pathways")
    stamp(out, "confidence")


def stage_placement(out, log):
    """Where each added member sits in the cascade, and how far the rule can be trusted there."""
    res, ids = load_cluster()
    pos = {g: i for i, g in enumerate(ids)}
    M = pd.read_csv(os.path.join(FIG6, "members_main.csv"))
    idt = pd.read_csv(os.path.join(DATA, "toxodb_identity.tsv"), sep="\t").drop_duplicates(
        "gene_id").set_index("gene_id")
    place, recov, segs = [], [], []
    for p in PLACED:
        order = [n for n, _pat in PA.CASCADE_SEGMENTS[p]]
        sub = M[M["pathway"] == p]
        known = sub.loc[sub["status"] == "known", "gene_id"].astype(str).tolist()
        added = sub.loc[sub["status"] == "added", "gene_id"].astype(str).tolist()
        kprod = idt["product"].reindex(known).to_numpy(object)
        seg = PA.segment_of(p, kprod)
        segs.append(pd.DataFrame({"pathway": p, "gene_id": known, "product": kprod, "part": seg}))

        ki = [pos[g] for g in known]
        ai = [pos[g] for g in added]
        Skk = PA.member_similarity(ki, ki, res.embedding, res.rows)
        R = PA.segment_recovery(Skk, seg, order=order)
        R.insert(0, "pathway", p)
        R["gene_id"] = [known[i] for i in R["gene"]]
        recov.append(R)

        Sak = PA.member_similarity(ai, ki, res.embedding, res.rows)
        T = PA.place_in_cascade(Sak, seg, genes=added, order=order)
        T.insert(0, "pathway", p)
        T["confidence"] = PA.placement_confidence(R, T["margin"].to_numpy(float))
        T = T.merge(sub[["gene_id", "verdict", "confidence"]].rename(
            columns={"confidence": "membership_confidence"}), on="gene_id", how="left")
        T["product"] = idt["product"].reindex(T["gene_id"]).to_numpy(object)
        T["toxodb_name"] = idt["gene_name"].reindex(T["gene_id"]).to_numpy(object)
        place.append(T)
        log(f"{p}: {len(known)} known in {len(set(seg)) - (1 if '' in set(seg) else 0)} parts, "
            f"{len(added)} added placed; leave-one-out recovery {R['correct'].mean():.2f}")
    pd.concat(place, ignore_index=True).to_csv(os.path.join(out, "placement.csv"), index=False)
    pd.concat(recov, ignore_index=True).to_csv(os.path.join(out, "segment_recovery.csv"), index=False)
    pd.concat(segs, ignore_index=True).to_csv(os.path.join(out, "known_member_parts.csv"), index=False)
    stamp(out, "placement")


def stage_order(out, log):
    """Upstream or downstream, from `seed_set_features.order_members`: domain logic, recorded physical
    partners and expression timing, with the pairs the data cannot order said out loud."""
    from parascape import seed_set_features as SF
    from parascape.paths import data_dir
    folder = data_dir()
    D = SF.load_features(folder, log=log)
    timing = pd.read_parquet(os.path.join(folder, "nodes.parquet"),
                             columns=["gene_id", "cellcycle_pseudotime"]).drop_duplicates("gene_id")
    timing = pd.Series(timing["cellcycle_pseudotime"].to_numpy(float),
                       index=timing["gene_id"].astype(str)).dropna()
    M = pd.read_csv(os.path.join(FIG6, "members_main.csv"))
    rows = []
    for p in PLACED:
        sub = M[M["pathway"] == p]
        status = dict(zip(sub["gene_id"].astype(str), sub["status"]))
        T = SF.order_members(D, list(status), status=status, timing=timing)
        T.insert(0, "pathway", p)
        rows.append(T)
        log(f"{p}: {T['readings'].iloc[0]} readings, " +
            ", ".join(f"{k} {v}" for k, v in T["placed"].value_counts().items()))
    O = pd.concat(rows, ignore_index=True)
    O.to_csv(os.path.join(out, "order_members.csv"), index=False)
    # the pairs the data cannot tell apart: same verdict, same evidence, same votes
    pairs = []
    for (p, placed, why), g in O.groupby(["pathway", "placed", "why"]):
        if len(g) > 1:
            pairs.append({"pathway": p, "placed": placed, "why": why, "genes": ";".join(g["gene_id"]),
                          "n": len(g)})
    pd.DataFrame(pairs).to_csv(os.path.join(out, "pairs_not_ordered.csv"), index=False)
    stamp(out, "order")


STAGES = {"confidence": stage_confidence, "placement": stage_placement, "order": stage_order}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default=",".join(STAGES))
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    logfile = open(os.path.join(args.out, "compute.log"), "a")

    def log(*a):
        print(*a, flush=True)
        print(*a, file=logfile, flush=True)
    log(f"--- {time.strftime('%Y-%m-%d %H:%M:%S')} stages={args.stages}")
    for s in args.stages.split(","):
        s = s.strip()
        if not s:
            continue
        if done(args.out, s):
            log(f"{s}: already done")
            continue
        t0 = time.time()
        STAGES[s](args.out, log)
        log(f"{s}: {time.time() - t0:.0f}s")
    json.dump({"fig6_data": FIG6, "cluster": V14, "when": time.strftime("%Y-%m-%d %H:%M:%S")},
              open(os.path.join(args.out, "inputs.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
