"""Paper figure 5 data: module rewiring between strain types, life stages and organisms (thin caller of
`parascape.rewiring`). Resumable stages with DONE markers:

  inputs     condition means, condition table and gene filter of the Toxoplasma and P. falciparum snapshots
             (rewiring.condition_table -> expression_views + confounders.condition_annotation)
  compare    every comparison: observed draws and study-label permutations (rewiring.run_comparison)
  summary    per comparison: set, gene and clustering tables (rewiring.summarise, moving_genes)

    PARASCAPE_CACHE=... python scripts/infer_bench/fig5_rewiring.py --out DIR --stages inputs,compare,summary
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
from parascape import rewiring as RW  # noqa: E402

OMICS = "/nas_mnt/carruthers/Einar/parascape_omics"
TG_SNAP = f"{OMICS}/app_snapshots/current"
PF_SNAP = f"{OMICS}/app_snapshots_pf/current"
RUNS_ANNOTATED = "/media/carruthers/mnt2/parascape/confounders_fig_prov/data/runs_annotated.csv"
STAGE = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0"
MODULES = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data"

#: comparison -> (level, condition A, condition B); conditions are (column, value) filters on the condition table,
#: all on tachyzoites for strains (stage held fixed) and all on type II for stages (strain held fixed), except
#: merozoites (too few type II studies) and the organism level (tachyzoites of every strain vs P. falciparum).
COMPARISONS = {
    "strain_I_vs_II": ("strain", {"strain_type": "type I", "life_stage": "tachyzoite"},
                       {"strain_type": "type II", "life_stage": "tachyzoite"}),
    "strain_I_vs_III": ("strain", {"strain_type": "type I", "life_stage": "tachyzoite"},
                        {"strain_type": "type III", "life_stage": "tachyzoite"}),
    "strain_II_vs_III": ("strain", {"strain_type": "type II", "life_stage": "tachyzoite"},
                         {"strain_type": "type III", "life_stage": "tachyzoite"}),
    "stage_tachy_vs_brady": ("stage", {"strain_type": "type II", "life_stage": "tachyzoite"},
                             {"strain_type": "type II", "life_stage": "bradyzoite"}),
    # sensitivity: every strain (type I tachyzoites rarely differentiate spontaneously; type II ones do)
    "stage_tachy_vs_brady_all": ("stage", {"life_stage": "tachyzoite"}, {"life_stage": "bradyzoite"}),
    "stage_tachy_vs_mero": ("stage", {"life_stage": "tachyzoite"}, {"life_stage": "merozoite"}),
    "stage_brady_vs_mero": ("stage", {"life_stage": "bradyzoite"}, {"life_stage": "merozoite"}),
    "organism_tg_vs_pf": ("organism", {"organism": "Toxoplasma", "life_stage": "tachyzoite"},
                          {"organism": "Plasmodium"}),
}


def log(m):
    print(f"{time.strftime('%H:%M:%S')} {m}", flush=True)


def stage_inputs(out):
    d = os.path.join(out, "inputs")
    os.makedirs(d, exist_ok=True)
    ann = pd.read_csv(RUNS_ANNOTATED).set_index("run")
    C, cond, gf = RW.condition_table(TG_SNAP, ann, log=log)
    C.astype(np.float32).to_parquet(os.path.join(d, "tg_conditions.parquet"))
    cond.to_csv(os.path.join(d, "tg_condition_table.csv"))
    gf.to_csv(os.path.join(d, "tg_gene_filter.csv"))
    Cp, condp, gfp = RW.condition_table(PF_SNAP, None, reference="Pf3D7_host", gene_prefix="PF3D7_", log=log)
    Cp.astype(np.float32).to_parquet(os.path.join(d, "pf_conditions.parquet"))
    condp.to_csv(os.path.join(d, "pf_condition_table.csv"))
    gfp.to_csv(os.path.join(d, "pf_gene_filter.csv"))
    log(f"inputs: Toxoplasma {C.shape} ({int(gf['keep'].sum())} genes kept), P. falciparum {Cp.shape} "
        f"({int(gfp['keep'].sum())} kept)")
    open(os.path.join(d, "DONE"), "w").write("done\n")


def load_inputs(out):
    d = os.path.join(out, "inputs")
    C = pd.read_parquet(os.path.join(d, "tg_conditions.parquet"))
    cond = pd.read_csv(os.path.join(d, "tg_condition_table.csv"), index_col=0)
    gf = pd.read_csv(os.path.join(d, "tg_gene_filter.csv"), index_col=0)
    Cp = pd.read_parquet(os.path.join(d, "pf_conditions.parquet"))
    condp = pd.read_csv(os.path.join(d, "pf_condition_table.csv"), index_col=0)
    gfp = pd.read_csv(os.path.join(d, "pf_gene_filter.csv"), index_col=0)
    return C, cond, gf, Cp, condp, gfp


def organism_inputs(C, cond, gf, Cp, condp, gfp):
    """Both organisms on Toxoplasma gene ids of the 1:1 orthologues kept in both gene filters."""
    tg = pd.read_parquet(os.path.join(STAGE, "nodes.parquet"), columns=["gene_id", "orthogroup"])
    pf = pd.read_parquet(os.path.join(STAGE, "pf_nodes.parquet"), columns=["gene_id", "orthogroup"])
    P = RW.orthologue_pairs(tg, pf)
    keep_tg = set(gf.index[gf["keep"]].astype(str))
    keep_pf = set(gfp.index[gfp["keep"]].astype(str))
    P = P[P["tg"].isin(keep_tg) & P["pf"].isin(keep_pf)]
    Cpf = Cp.reindex(P["pf"].to_numpy())
    Cpf.index = P["tg"].to_numpy()
    Cpf.columns = ["PF:" + c for c in Cpf.columns]
    both = pd.concat([C.reindex(P["tg"].to_numpy()), Cpf], axis=1)
    c1 = cond.assign(organism="Toxoplasma")
    c2 = condp.assign(organism="Plasmodium")
    c2.index = ["PF:" + i for i in c2.index]
    c2["study"] = "PF:" + c2["study"].astype(str)
    return both, pd.concat([c1, c2]), pd.Index(P["tg"].to_numpy()), P


def mask(cond, flt):
    m = np.ones(len(cond), bool)
    for k, v in flt.items():
        m &= (cond[k].astype(str) == v).to_numpy() if k in cond else False
    return m


def setup(out):
    C, cond, gf, Cp, condp, gfp = load_inputs(out)
    nodes = pd.read_parquet(os.path.join(STAGE, "nodes.parquet"))
    mod = pd.read_csv(os.path.join(MODULES, "genes.csv")).set_index("gene_id")["cluster"]
    tg_genes = pd.Index(gf.index[gf["keep"]].astype(str))
    return C, cond, gf, Cp, condp, gfp, nodes, mod, tg_genes


def stage_compare(out, which, subsamples, permutations, jobs, consensus, pilot=False):
    C, cond, gf, Cp, condp, gfp, nodes, mod, tg_genes = setup(out)
    counts = {}
    for name, (level, fa, fb) in COMPARISONS.items():
        if which and name not in which:
            continue
        if level == "organism":
            Cx, condx, genes, P = organism_inputs(C, cond, gf, Cp, condp, gfp)
        else:
            Cx, condx, genes = C, cond, tg_genes
        ga = RW.condition_groups(condx, mask(condx, fa))
        gb = RW.condition_groups(condx, mask(condx, fb))
        n = min(len(ga), len(gb))
        counts[name] = {"level": level, "studies_a": len(ga), "studies_b": len(gb), "n": n, "genes": len(genes),
                        "columns_a": int(sum(map(len, ga.values()))), "columns_b": int(sum(map(len, gb.values())))}
        log(f"{name}: studies {len(ga)} vs {len(gb)} -> n {n}, genes {len(genes)}")
        if n < 2:
            counts[name]["skipped"] = "fewer than 2 studies"
            continue
        controls = RW.control_sets(nodes, genes)
        d = os.path.join(out, "compare", name)
        if os.path.exists(os.path.join(d, "DONE")):
            continue
        t = time.time()
        RW.run_comparison(d, Cx, ga, gb, genes, controls, mod, n=n,
                          subsamples=2 if pilot else subsamples, permutations=2 if pilot else permutations,
                          consensus=consensus, jobs=jobs, log=log)
        log(f"{name}: done in {time.time() - t:.0f} s")
    path = os.path.join(out, f"study_counts{'_pilot' if pilot else ''}.json")
    old = json.load(open(path)) if os.path.exists(path) else {}
    old.update(counts)
    json.dump({k: old[k] for k in COMPARISONS if k in old}, open(path, "w"), indent=1)
    if not pilot and not which:
        open(os.path.join(out, "compare.DONE"), "w").write("done\n")


def stage_summary(out):
    nodes = pd.read_parquet(os.path.join(STAGE, "nodes.parquet"), columns=["gene_id", "product"])
    idt = pd.read_csv(os.path.join(os.path.dirname(os.path.dirname(HERE)), "parascape", "data",
                                   "toxodb_identity.tsv"), sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    names = pd.read_csv(os.path.join(MODULES, "names.csv")).set_index("cluster")["unique_name"].to_dict()
    C, cond, gf, Cp, condp, gfp = load_inputs(out)
    sd = os.path.join(out, "summary")
    os.makedirs(sd, exist_ok=True)
    allsets, allgenes, agree, moving = [], [], [], []
    for name, (level, _fa, _fb) in COMPARISONS.items():
        d = os.path.join(out, "compare", name)
        if not os.path.exists(os.path.join(d, "DONE")):
            continue
        s = RW.summarise(d)
        S = s["sets"].assign(comparison=name, level=level)
        S["name"] = [names.get(int(x), f"module {x}") if k == "module" else x for k, x in zip(S["kind"], S["set"])]
        allsets.append(S)
        G = s["genes"].assign(comparison=name, level=level)
        G["gene_name"] = G["gene_id"].map(idt["gene_name"]).replace("N/A", np.nan)
        G["product"] = G["gene_id"].map(idt["product"])
        G["module_a"] = G["best_module_a"].map(lambda k: names.get(int(k), ""))
        G["module_b"] = G["best_module_b"].map(lambda k: names.get(int(k), ""))
        allgenes.append(G)
        agree.append(s["agreement"].assign(comparison=name, level=level, n=s["meta"]["n"]))
        # every set's per-draw conservation (for the control and module panels)
        rows = []
        for j, (kind, x) in enumerate(s["meta"]["sets"]):
            idx = np.asarray(s["meta"]["set_rows"][j], int)
            for kind_d, Cd, Dd in (("observed", s["draw_conservation_obs"], s["draw_density_change_obs"]),
                                   ("shuffled", s["draw_conservation_null"], s["draw_density_change_null"])):
                for i, v in enumerate(np.nanmean(Cd[:, idx], axis=1)):
                    rows.append({"comparison": name, "kind": kind, "set": x, "draw": kind_d, "i": i,
                                 "conservation": float(v), "density_change": float(Dd[i, j])})
        for kind_d, Cd in (("observed", s["draw_conservation_obs"]), ("shuffled", s["draw_conservation_null"])):
            for i, v in enumerate(np.nanmean(Cd, axis=1)):
                rows.append({"comparison": name, "kind": "all", "set": "all genes", "draw": kind_d, "i": i,
                             "conservation": float(v)})
        pd.DataFrame(rows).to_csv(os.path.join(sd, f"draws_{name}.csv"), index=False)
        dr = s["draws"]
        if dr["ami_obs"] is not None:
            pd.DataFrame({"comparison": name, "draw": ["observed"] * len(dr["ami_obs"]) + ["shuffled"] * len(dr["ami_null"]),
                          "ami": np.concatenate([dr["ami_obs"][:, 0], dr["ami_null"][:, 0]])}).to_csv(
                os.path.join(sd, f"ami_{name}.csv"), index=False)
        # moving genes of the most rewired modules
        Sm = S[S["kind"] == "module"].assign(_a=lambda t: t["z_density_change"].abs()).sort_values(
            "_a", ascending=False).drop(columns="_a")
        for _, r in Sm.head(5).iterrows():
            M = RW.moving_genes(s, names, ("module", int(r["set"])), top=0)
            M = M.assign(comparison=name, level=level, module=r["name"])
            M["gene_name"] = M["gene_id"].map(idt["gene_name"]).replace("N/A", np.nan)
            M["product"] = M["gene_id"].map(idt["product"])
            moving.append(M)
        # the module whose within-module co-expression changes most (largest |z|, significant or not; its q is
        # reported): co-expression of its members over all studies of each condition, for drawing
        top = Sm.head(1)
        if len(top):
            r = top.iloc[0]
            _lv, fa, fb = COMPARISONS[name]
            if level == "organism":
                Cx, condx, _g, _P = organism_inputs(C, cond, gf, Cp, condp, gfp)
            else:
                Cx, condx = C, cond
            j = [tuple(x) for x in s["meta"]["sets"]].index(("module", int(r["set"])))
            members = np.asarray(s["meta"]["genes"])[np.asarray(s["meta"]["set_rows"][j], int)]
            RA, RB = RW.set_coexpression(Cx, s["meta"]["groups_a"], s["meta"]["groups_b"], members)
            from scipy.cluster.hierarchy import leaves_list, linkage
            from scipy.spatial.distance import squareform
            D = 1 - RA.astype(float)
            np.fill_diagonal(D, 0)
            order = leaves_list(linkage(squareform(np.clip(D, 0, 2), checks=False), "average"))
            Gm = s["genes"].set_index("gene_id").loc[members]
            np.savez_compressed(os.path.join(sd, f"heatmap_{name}.npz"), members=members[order],
                                RA=RA[np.ix_(order, order)], RB=RB[np.ix_(order, order)],
                                moves=(Gm["best_module_a"] != Gm["best_module_b"]).to_numpy()[order],
                                z=Gm["z_rewiring"].to_numpy()[order], module=int(r["set"]), name=str(r["name"]))
    pd.concat(allsets).to_csv(os.path.join(sd, "sets.csv"), index=False)
    pd.concat(allgenes).to_csv(os.path.join(sd, "genes.csv"), index=False)
    pd.concat(agree).to_csv(os.path.join(sd, "agreement.csv"), index=False)
    if moving:
        pd.concat(moving).to_csv(os.path.join(sd, "moving_genes.csv"), index=False)
    open(os.path.join(sd, "DONE"), "w").write("done\n")
    log("summary done")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="inputs,compare,summary")
    ap.add_argument("--only", default="", help="comma-separated comparison names (default all)")
    ap.add_argument("--subsamples", type=int, default=20)
    ap.add_argument("--permutations", type=int, default=100)
    ap.add_argument("--consensus", type=int, default=3)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--pilot", action="store_true")
    a = ap.parse_args(argv)
    st = [s for s in a.stages.split(",") if s]
    if set(st) - {"inputs", "compare", "summary"}:
        raise SystemExit(f"unknown stages {st}")
    which = [w for w in a.only.split(",") if w]
    if set(which) - set(COMPARISONS):
        raise SystemExit(f"unknown comparisons {set(which) - set(COMPARISONS)}")
    os.makedirs(a.out, exist_ok=True)
    if "inputs" in st and not os.path.exists(os.path.join(a.out, "inputs", "DONE")):
        stage_inputs(a.out)
    if "compare" in st:
        stage_compare(a.out, which, a.subsamples, a.permutations, a.jobs, a.consensus, pilot=a.pilot)
    if "summary" in st:
        stage_summary(a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
