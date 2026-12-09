"""The ParaScape paper figures for Plasmodium falciparum 3D7 (instruction 131): the computations.

Einar 2026-12-09: "Please generate the same figures as you have made for toxo for plasmodium". This is a thin
caller: every number comes from a ParaScape module (`cluster_all`, `cluster_stability`, `methods.label_transfer`,
`known_sets`, `cluster_validation`, `pathway_atlas`, `seed_sets`, `distinguishing`, `aggregate_corpus`,
`fdr_audit`); the only things decided here are which P. falciparum data stand in for which T. gondii input, and
they are written down below and in the legends.

Frozen data `pf1209` (--work/frozen): the gene table data-2026-11-18-slots/pf_nodes.parquet (5,720 genes x 168
columns), pf_graph.npz (known pairs: XL-MS, IP-MS), and the tier-1 views of build_pf_tier1_views.py built
2026-12-08 19:26 (RNA-seq condition means centred within study, 99 columns / 13 studies; 6,972 array samples /
150 studies; 78 published table columns; 37 MS re-search projects), copied into the work folder with SHA256SUMS.

The profile is cluster_all with the P. falciparum page defaults (build_pf_site_data.tier1_views: RNA runs in place
of the published expression columns, arrays / tables at NEW_VIEW_WEIGHT, MS at weight 0) and every column a label
below is read from left out, so no label is its own input (LABEL_SOURCES + export_pred_tier).

Stages (each writes into --work/out/<stage>, resumable):
  profile    cluster_all (5-seed) -> profile.pkl {"res", "ids"} (embedding, blocks, settings)
  stability  consensus_partition at 5/20/100/200/500 seeds, 5 disjoint seed sets each -> runs/*.npz
  partition  the chosen consensus (500 seeds, base 0) as the paper partition -> partition.npz, profile_c500.pkl
  transfer   label_transfer per label, shuffled-label control, each view alone (3 labels)
  known      known pairs and known sets in the clusters (vs gene shuffles)
  metab      the ten Toxoplasma pathways copied to P. falciparum by OrthoMCL group, transferred genome-wide
  seeds      four seed-set questions (PTEX, Maurer's clefts, AMA1-RON junction, RH5-CyRPA-RIPR), 10,000 draws
  stage      asexual blood stage against gametocyte across GPL15130 microarray studies (distinguishing)
  corpus     coverage, dark genome, reproducibility ceiling, effective dimensionality, transcript -> protein

    python -I scripts/plasmodium/pf_paper.py --work DIR --stage NAME
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import pickle
import re
import sys
import time

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from parascape import cluster_all as CA  # noqa: E402

DATA = "/media/carruthers/mnt1/parascape_data/data-2026-11-18-slots"
NODES = os.path.join(DATA, "pf_nodes.parquet")
GRAPH = os.path.join(DATA, "pf_graph.npz")
IDENTITY = os.path.join(DATA, "plasmodb_identity.tsv")
TG_NODES = "/media/carruthers/mnt2/parascape/paper_rerun_2026_12_06/release/nodes.parquet"
RESOLUTION, KNN = 0.005, 15
SIZES = (5, 20, 100, 200, 500)
CHOSEN = 500
EXCLUDE = ("lopit_pf_svm_score", "pb_transferred_growth_rate", "pb_transfer_confidence",
           "pb_transferred_liver_log2fc", "n_tm", "export_pred_tier")

#: the 24 schizont hyperLOPIT niches (Chisholm et al. 2026) read as 12 compartments; written here once
COARSE = {"nucleus 1": "nucleus", "nucleus 2": "nucleus", "nucleus - histones": "nucleus",
          "cytosol": "cytosol", "nucleo-cytoplasm": "cytosol", "ribosomes": "ribosome / eIF3", "eIF3": "ribosome / eIF3",
          "20s proteasome": "proteasome", "19s proteasome": "proteasome", "mitochondrion": "mitochondrion",
          "apicoplast": "apicoplast", "ER 1": "ER", "ER 2": "ER", "transport vesicles": "vesicles",
          "rhoptries": "apical organelles", "micronemes 1": "apical organelles", "micronemes 2": "apical organelles",
          "plasma membrane 1": "PM / IMC", "plasma membrane 2": "PM / IMC", "inner membrane complex": "PM / IMC",
          "erythrocyte membrane": "host cell", "Maurer's cleft": "host cell", "PVM": "host cell",
          "mitotic apparatus": "mitotic apparatus"}

#: seed-set questions: genes with published experimental support (names checked against plasmodb_identity at run)
QUESTIONS = {
    "PTEX translocon": {"PF3D7_1471100": "EXP2", "PF3D7_1436300": "PTEX150", "PF3D7_1116800": "HSP101",
                        "PF3D7_1105600": "PTEX88"},
    "Maurer's clefts": {"PF3D7_0501300": "SBP1", "PF3D7_1370300": "MAHRP1", "PF3D7_0935900": "REX1",
                        "PF3D7_0202200": "PTP1"},
    "AMA1-RON junction": {"PF3D7_1133400": "AMA1", "PF3D7_1452000": "RON2", "PF3D7_1116000": "RON4",
                          "PF3D7_0817700": "RON5"},
    "RH5-CyRPA-RIPR": {"PF3D7_0424100": "RH5", "PF3D7_0423800": "CyRPA", "PF3D7_0323400": "RIPR"},
}
#: stage controls: published gametocyte markers (expected higher in gametocytes) and asexual markers
GAMETOCYTE_CONTROLS = {"PF3D7_0406200": "Pfs16", "PF3D7_1031000": "Pfs25", "PF3D7_1346700": "Pfs48/45",
                       "PF3D7_0209000": "Pfs230", "PF3D7_1302100": "Pfg27", "PF3D7_1346800": "Pfs47",
                       "PF3D7_1250100": "Pfg377", "PF3D7_1216500": "MDV1", "PF3D7_0936600": "GEXP5"}
ASEXUAL_CONTROLS = {"PF3D7_0930300": "MSP1", "PF3D7_1133400": "AMA1", "PF3D7_0202000": "KAHRP",
                    "PF3D7_0731500": "EBA175"}
STAGE_PLATFORM = "GPL15130"
GAM = re.compile(r"gametocyt", re.I)
ASEX = re.compile(r"\b(ring|rings|trophozoites?|schizonts?|asexual|merozoites?|idc|intraerythrocytic)\b|"
                  r"\b\d+\s*(h|hr|hrs|hpi|hours)\b", re.I)
OTHER_STAGE = re.compile(r"sporozoit|ookinet|oocyst|liver|mosquito|midgut", re.I)


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def frozen(work):
    return os.path.join(work, "frozen", "views")


def outdir(work, stage):
    d = os.path.join(work, "out", stage)
    os.makedirs(d, exist_ok=True)
    return d


def nodes_ids():
    nodes = pd.read_parquet(NODES)
    return nodes, nodes["gene_id"].astype(str).to_numpy()


def identity():
    return pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")


def load_profile(work, chosen=True):
    p = os.path.join(work, "out", "partition", "profile_c500.pkl") if chosen else \
        os.path.join(work, "out", "profile", "profile.pkl")
    return pickle.load(open(p, "rb"))


def full_partition(work, ids):
    z = np.load(os.path.join(work, "out", "partition", "partition.npz"))
    return z["full"]


# ================================================================================================= profile
def stage_profile(work):
    import build_pf_site_data as PF
    nodes, ids = nodes_ids()
    extras, weights, ncols, man, _card = PF.tier1_views(ids, frozen(work))
    r = CA.cluster_all(nodes, extras=extras, weights=weights, expression=(), labels={}, shuffles=0,
                       exclude=EXCLUDE, method="leiden_cpm", resolution=RESOLUTION, knn=KNN, consensus=5, log=log)
    o = outdir(work, "profile")
    pickle.dump({"res": r, "ids": ids}, open(os.path.join(o, "profile.pkl"), "wb"))
    used = {v: (len(c) or ncols.get(v, 0)) for v, c in r.views.items()}
    json.dump({"genes": int(len(ids)), "clustered": int(len(r.rows)), "components": int(r.embedding.shape[1]),
               "views": used, "weights": {k: float(v) for k, v in r.weights.items()},
               "settings": {k: (v if isinstance(v, (int, float, str)) else str(v)) for k, v in r.settings.items()},
               "manifest": man, "excluded_columns": list(EXCLUDE)},
              open(os.path.join(o, "profile.json"), "w"), indent=1, default=str)
    log(f"profile: {len(r.rows)} genes clustered, {r.embedding.shape[1]} components, blocks {list(r.blocks)}")


# ================================================================================================= stability
def stage_stability(work, sizes=SIZES):
    d = load_profile(work, chosen=False)
    r = d["res"]
    o = outdir(work, "stability")
    os.makedirs(os.path.join(o, "runs"), exist_ok=True)
    for n in sizes:
        bases = [0, 20_000, 40_000, 60_000, 80_000] if n <= 100 else [0, 100_000, 200_000, 300_000, 400_000]
        for b in bases:
            f = os.path.join(o, "runs", f"c{n}_b{b}.npz")
            if os.path.exists(f):
                continue
            t = time.time()
            part, _c, _h = CA.consensus_partition(r.embedding, knn=KNN, resolution=RESOLUTION, consensus=n, seed=b,
                                                  method="leiden_cpm")
            np.savez(f, partition=part, rows=np.asarray(r.rows), seconds=time.time() - t, consensus=n, base=b)
            log(f"consensus {n} base {b}: {len(np.unique(part[part >= 0]))} clusters, {time.time() - t:.0f} s")
    from parascape import cluster_stability as CS
    rows, per = [], {}
    for n in sizes:
        R = sorted((int(np.load(f)["base"]), np.load(f)["partition"], float(np.load(f)["seconds"]))
                   for f in glob.glob(os.path.join(o, "runs", f"c{n}_b*.npz")))
        s = CS.summary([p for _b, p, _s in R])
        per[n] = {k: (np.asarray(v).tolist() if isinstance(v, (list, np.ndarray)) else v) for k, v in s.items()}
        per[n]["seconds"] = [t for _b, _p, t in R]
        rows.append({"consensus seeds": n, "runs": s["runs"], "pairwise ARI mean": round(s["ari_mean"], 3),
                     "ARI min": round(s["ari_min"], 3), "ARI max": round(s["ari_max"], 3),
                     "genes with stable partners (%)": round(100 * s["stable_share_mean"], 1),
                     "clusters per run (mean)": round(float(np.mean(s["clusters"])), 1),
                     "reproducible clusters (mean)": round(float(np.mean(s["reproducible"])), 1),
                     "seconds per clustering (mean)": round(float(np.mean(per[n]["seconds"])), 1)})
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(o, "stability_table.csv"), index=False)
    json.dump({str(k): v for k, v in per.items()}, open(os.path.join(o, "stability.json"), "w"), indent=1, default=float)
    log("\n" + T.to_string(index=False))


# ================================================================================================= partition
def stage_partition(work):
    nodes, ids = nodes_ids()
    d = load_profile(work, chosen=False)
    r = d["res"]
    z = np.load(os.path.join(work, "out", "stability", "runs", f"c{CHOSEN}_b0.npz"))
    part = z["partition"]
    full = np.full(len(ids), -1)
    full[np.asarray(r.rows, int)] = part
    full[nodes["length"].isna().to_numpy()] = -1          # non-coding genes get no cluster (as on the Pf page)
    r.partition = full
    o = outdir(work, "partition")
    np.savez(os.path.join(o, "partition.npz"), full=full, ids=ids)
    pickle.dump({"res": r, "ids": ids}, open(os.path.join(o, "profile_c500.pkl"), "wb"))
    on = full[full >= 0]
    json.dump({"consensus": CHOSEN, "genes_clustered": int(len(on)), "clusters": int(len(np.unique(on))),
               "largest_share": float(np.bincount(on).max() / len(on))},
              open(os.path.join(o, "partition.json"), "w"), indent=1)
    log(f"partition: {len(on)} genes, {len(np.unique(on))} clusters")


# ================================================================================================= labels
def labels(nodes) -> dict:
    """{name: (per-gene label or None)} -- only what existing columns say (as on the P. falciparum page)."""
    protein = nodes["length"].notna().to_numpy()
    lop = nodes["lopit_pf_location"].map(lambda v: COARSE.get(v) if isinstance(v, str) else None).to_numpy(object)
    tier = nodes["export_pred_tier"].map(lambda t: None if pd.isna(t) else ("exported" if t >= 1 else "not exported"))
    pb = nodes["pb_transferred_phenotype"].map(lambda x: x if x in ("Essential", "Dispensable", "Slow") else None)
    ec = nodes["ec_number"].map(lambda x: f"EC {str(x)[0]}" if isinstance(x, str) and x[:1].isdigit() else None)
    sp = nodes["has_signal_peptide"].map(lambda b: "signal peptide" if bool(b) else "none")
    tm = nodes["n_tm"].map(lambda n: None if pd.isna(n) else ("0" if n == 0 else "1" if n == 1 else "2+"))
    out = {"hyperLOPIT compartment": lop, "export (ExportPred)": tier.to_numpy(object),
           "blood-stage essentiality (P. berghei orthologue)": pb.to_numpy(object),
           "enzyme class (EC)": ec.to_numpy(object), "signal peptide": sp.to_numpy(object),
           "transmembrane helices": tm.to_numpy(object)}
    for k, v in out.items():
        v = np.array([x if isinstance(x, str) else None for x in v], object)
        v[~protein] = None
        out[k] = v
    return out


def families(nodes):
    og = nodes["orthogroup"].astype(object)
    return np.array([o if isinstance(o, str) and o else g for o, g in zip(og, nodes["gene_id"])], object)


def score_transfer(t, y):
    """OOF accuracy and macro F1 on known genes; precision by calibrated-confidence bin."""
    from sklearn.metrics import f1_score
    oof = np.asarray(t["oof_mask"], bool)
    yk, pk = np.asarray(y, object)[oof], np.asarray(t["predicted"], object)[oof]
    conf = np.asarray(t["confidence"], float)[oof]
    bins = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0001)
    cal = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (conf >= lo) & (conf < hi)
        cal.append({"lo": lo, "hi": min(hi, 1.0), "calls": int(m.sum()),
                    "precision": float((yk[m] == pk[m]).mean()) if m.sum() else np.nan,
                    "mean_confidence": float(conf[m].mean()) if m.sum() else np.nan})
    return {"known": int(oof.sum()), "accuracy": float((yk == pk).mean()),
            "macro_f1": float(f1_score(yk.astype(str), pk.astype(str), average="macro")),
            "classes": [str(c) for c in t["classes"]], "calibration": cal}


def stage_transfer(work):
    from parascape import methods as ME
    nodes, ids = nodes_ids()
    d = load_profile(work)
    r = d["res"]
    L = labels(nodes)
    fam = families(nodes)
    o = outdir(work, "transfer")
    summary = {}
    rng = np.random.default_rng(0)
    for name, y in L.items():
        f = os.path.join(o, f"{re.sub('[^a-z0-9]+', '_', name.lower())}.pkl")
        if os.path.exists(f):
            res = pickle.load(open(f, "rb"))
        else:
            t0 = time.time()
            t = ME.label_transfer(r.blocks, y, fam, embedding=r.embedding, rows=r.rows)
            ys = y.copy()
            k = np.flatnonzero(pd.notna(ys))
            ys[k] = rng.permutation(ys[k])
            s = ME.label_transfer(r.blocks, ys, fam, embedding=r.embedding, rows=r.rows)
            res = {"real": t, "shuffled": s, "y": y, "y_shuffled": ys, "seconds": time.time() - t0}
            pickle.dump(res, open(f, "wb"))
            log(f"transfer {name}: {time.time() - t0:.0f} s")
        sr, ss = score_transfer(res["real"], res["y"]), score_transfer(res["shuffled"], res["y_shuffled"])
        t = res["real"]
        unk = pd.isna(res["y"]) & nodes["length"].notna().to_numpy()
        conf = np.asarray(t["confidence"], float)
        pred = np.asarray(t["predicted"], object)
        prop = pd.Series(pred[unk & (conf >= 0.7)]).value_counts().to_dict()
        known = pd.Series(res["y"][pd.notna(res["y"])]).value_counts().to_dict()
        summary[name] = {"real": sr, "shuffled": ss, "known_per_class": known, "proposed_per_class_conf07": prop,
                         "unlabelled_protein_genes": int(unk.sum())}
        if name == "hyperLOPIT compartment":
            oof = np.asarray(t["oof_mask"], bool)
            cm = pd.crosstab(pd.Series(res["y"][oof], name="known"), pd.Series(pred[oof], name="predicted"))
            cm.to_csv(os.path.join(o, "compartment_confusion.csv"))
            pd.DataFrame({"gene_id": ids, "known": res["y"], "predicted": pred, "confidence": conf}).to_csv(
                os.path.join(o, "compartment_calls.csv"), index=False)
        if name == "export (ExportPred)":
            pd.DataFrame({"gene_id": ids, "known": res["y"], "predicted": pred, "confidence": conf}).to_csv(
                os.path.join(o, "export_calls.csv"), index=False)
    json.dump(summary, open(os.path.join(o, "transfer.json"), "w"), indent=1, default=float)
    # each view alone, against all combined, for three labels
    per = []
    for name in ("hyperLOPIT compartment", "blood-stage essentiality (P. berghei orthologue)", "export (ExportPred)"):
        y = L[name]
        for v, B in r.blocks.items():
            f = os.path.join(o, f"alone_{re.sub('[^a-z0-9]+', '_', name.lower())[:20]}_{v}.json")
            if not os.path.exists(f):
                covered = int((~np.isnan(B).all(axis=1)).sum())
                try:
                    t = ME.label_transfer({v: B}, y, fam)
                    sc = score_transfer(t, y)
                    rec = {"label": name, "view": v, "covered": covered, "accuracy": sc["accuracy"],
                           "macro_f1": sc["macro_f1"], "known": sc["known"]}
                except Exception as e:      # a view too thin to train on is reported, not dropped
                    rec = {"label": name, "view": v, "covered": covered, "accuracy": np.nan, "macro_f1": np.nan,
                           "known": 0, "error": str(e)}
                json.dump(rec, open(f, "w"), default=float)
                log(f"alone {name} / {v}: F1 {rec['macro_f1']}")
            per.append(json.load(open(f)))
        per.append({"label": name, "view": "ParaScape (all combined)", "accuracy": summary[name]["real"]["accuracy"],
                    "macro_f1": summary[name]["real"]["macro_f1"], "known": summary[name]["real"]["known"]})
        per.append({"label": name, "view": "shuffled labels", "accuracy": summary[name]["shuffled"]["accuracy"],
                    "macro_f1": summary[name]["shuffled"]["macro_f1"], "known": summary[name]["shuffled"]["known"]})
    pd.DataFrame(per).to_csv(os.path.join(o, "per_view.csv"), index=False)
    # held-out FDR of the compartment calls (fdr_audit): 1 - precision at confidence >= 0.7 on known genes
    from parascape import fdr_audit as FA
    t = pickle.load(open(os.path.join(o, "hyperlopit_compartment.pkl"), "rb"))
    oof = np.asarray(t["real"]["oof_mask"], bool)
    c = np.asarray(t["real"]["confidence"], float)
    m = oof & (c >= 0.7)
    ok = (np.asarray(t["real"]["predicted"], object) == t["y"])[m]
    fd = FA.fdr_from_precision(int(ok.sum()), int(m.sum()))
    json.dump({"compartment_conf07": fd, "calls": int(m.sum()), "correct": int(ok.sum())},
              open(os.path.join(o, "fdr.json"), "w"), indent=1, default=float)
    log(f"FDR compartment >= 0.7: {fd}")


# ================================================================================================= known pairs / sets
def stage_known(work):
    from parascape import cluster_validation as CV
    from parascape import known_sets as KS
    nodes, ids = nodes_ids()
    part = full_partition(work, ids)
    g = np.load(GRAPH, allow_pickle=True)
    gids = np.asarray(g["gene_ids"]).astype(str)
    o = outdir(work, "known")
    rng = np.random.default_rng(0)
    rows = []
    for layer, name in (("xlms", "crosslinks (XL-MS)"), ("ip_ms", "IP-MS pairs")):
        a, b = g[f"{layer}__a"], g[f"{layer}__b"]
        P = CV.pair_index(ids, pd.DataFrame({"gene_a": gids[a], "gene_b": gids[b]}))
        rows.append({"pairs": name, **CV.pair_recall_vs_null(part, P, rng, shuffles=1000),
                     **{f"same_genes_{k}": v for k, v in CV.pair_recall_same_genes(part, P, rng, draws=1000).items()}})
    cx = nodes[["gene_id", "complex_id"]].dropna()
    pp = [(x, y) for _c, gg in cx.groupby("complex_id") for i, x in enumerate(gg.gene_id) for y in list(gg.gene_id)[i + 1:]]
    P = CV.pair_index(ids, pd.DataFrame(pp, columns=["gene_a", "gene_b"]))
    rows.append({"pairs": "complex members", **CV.pair_recall_vs_null(part, P, rng, shuffles=1000),
                 **{f"same_genes_{k}": v for k, v in CV.pair_recall_same_genes(part, P, rng, draws=1000).items()}})
    pd.DataFrame(rows).to_csv(os.path.join(o, "pair_recall.csv"), index=False)
    # known sets: hyperLOPIT niches (fine), complexes, the ortholog-copied pathways
    sets = {}
    for v, gg in nodes.groupby("lopit_pf_location").groups.items():
        sets[f"niche: {v}"] = np.asarray([nodes.index.get_loc(i) for i in gg])
    for v, gg in nodes.dropna(subset=["complex_id"]).groupby("complex_id").groups.items():
        sets[f"complex: {v}"] = np.asarray([nodes.index.get_loc(i) for i in gg])
    pw = pathway_members(nodes)
    for p, gg in pw.groupby("pathway"):
        sets[f"pathway: {p}"] = np.flatnonzero(np.isin(ids, gg.gene_id))
    sets = {k: v for k, v in sets.items() if len(v) >= 3}
    T = pd.DataFrame(KS.control_scores(part, sets, n_null=50, seed=0))
    T["kind"] = T["control"].str.split(":").str[0]
    T.to_csv(os.path.join(o, "known_sets.csv"), index=False)
    # enrichment of known pairs inside clusters
    log(pd.DataFrame(rows).to_string())
    log(T.groupby("kind")[["kept_together", "null", "ratio"]].median().to_string())


# ================================================================================================= metabolism
def pathway_members(nodes) -> pd.DataFrame:
    """The ten curated Toxoplasma pathways copied to P. falciparum genes of the same OrthoMCL group."""
    from parascape import pathway_atlas as PA
    seeds = PA.seed_members()
    tg = pd.read_parquet(TG_NODES, columns=["gene_id", "orthogroup"]).set_index("gene_id")["orthogroup"]
    seeds = seeds.assign(orthogroup=seeds["gene_id"].map(tg)).dropna(subset=["orthogroup"])
    pf = nodes[["gene_id", "orthogroup"]].dropna()
    m = seeds[["pathway", "orthogroup", "gene_id"]].rename(columns={"gene_id": "tg_gene"}).merge(pf, on="orthogroup")
    return m.drop_duplicates(["gene_id", "pathway"])


def stage_metab(work):
    from parascape import methods as ME
    from parascape import pathway_atlas as PA
    nodes, ids = nodes_ids()
    d = load_profile(work)
    r = d["res"]
    part = full_partition(work, ids)
    o = outdir(work, "metab")
    pw = pathway_members(nodes)
    pw.to_csv(os.path.join(o, "pf_pathway_members_by_orthology.csv"), index=False)
    ident = identity().reindex(ids)
    names = ident["gene_name"].fillna("").astype(str).to_numpy()
    names = np.array(["" if n.startswith("PF3D7") or n == "N/A" else n for n in names], object)
    prod = nodes["product"].astype(str).to_numpy()
    other = PA.other_function(ids, names, prod, set(), set(pw.gene_id))
    y = PA.training_labels(ids, pw[["gene_id", "pathway"]], other)
    t = ME.label_transfer(r.blocks, y, families(nodes), embedding=r.embedding, rows=r.rows)
    pickle.dump({"transfer": t, "y": y}, open(os.path.join(o, "transfer.pkl"), "wb"))
    E = PA.expand(t, ids, y, part)
    E["product"] = E["gene_id"].map(dict(zip(ids, prod)))
    E.to_csv(os.path.join(o, "members.csv"), index=False)
    PR = PA.precision_recall(t, y)
    PR.to_csv(os.path.join(o, "precision_recall.csv"), index=False)
    H = PA.held_out_precision(t, y)
    H.to_csv(os.path.join(o, "held_out_precision.csv"), index=False)
    from parascape import fdr_audit as FA
    rows = []
    for p, g in H[H.threshold == 0.5].groupby("pathway"):
        c, n = int(g.correct.iloc[0]), int(g.calls.iloc[0])
        rows.append({"pathway": p, "calls": n, "correct": c, **FA.fdr_from_precision(c, n)})
    pd.DataFrame(rows).to_csv(os.path.join(o, "fdr.csv"), index=False)
    log(E.groupby(["pathway", "status"]).size().unstack(fill_value=0).to_string())
    log(H.to_string())


# ================================================================================================= seed sets
def stage_seeds(work, draws=10_000, only=None):
    from parascape import seed_sets as SS
    from parascape import methods as ME
    nodes, ids = nodes_ids()
    d = load_profile(work)
    r = d["res"]
    o = outdir(work, "seeds")
    ident = identity()
    views = dict(ME.view_components(r.blocks))
    E = np.full((len(ids), r.embedding.shape[1]), np.nan)
    E[np.asarray(r.rows, int)] = r.embedding
    views["all information together"] = E
    tab = pd.DataFrame({"gene_id": ids, "product": nodes["product"].astype(str).to_numpy(),
                        "lopit_unified": nodes["lopit_pf_location"].to_numpy(object),
                        "has_signal_peptide": nodes["has_signal_peptide"].fillna(False).astype(bool).to_numpy(),
                        "n_ipms_partners": nodes["n_ip_ms_partners"].fillna(0).to_numpy(float)}).set_index("gene_id",
                                                                                                         drop=False)
    inp = SS.Inputs(ids=ids, views=views, weights={k: float(r.weights.get(k, 1.0)) or 0.0 for k in views} | {
        "all information together": 1.0}, nodes=tab, host_edges=None, sequences=None,
        label_calls=pd.DataFrame(columns=["gene", "label", "predicted", "confidence", "known"]))
    # views at weight 0 (MS amounts, fitness) carry no weight here either; the integrated profile counts once
    inp.weights = {k: v for k, v in inp.weights.items()}
    checks = []
    for q, seeds in QUESTIONS.items():
        if only and q not in only:
            continue
        for g, nm in seeds.items():
            checks.append({"question": q, "gene_id": g, "expected": nm,
                           "plasmodb_name": str(ident["gene_name"].get(g, "")), "in_universe": g in set(ids)})
        stem = re.sub("[^a-z0-9]+", "_", q.lower())
        if os.path.exists(os.path.join(o, f"{stem}.done")):
            continue
        t0 = time.time()
        res = SS.rank_candidates(list(seeds), q, inp, evidence=("behaviour", "location"), n=30, draws=draws,
                                 seed=0, log=log)
        SS.write(res, o, stem)
        pickle.dump(res, open(os.path.join(o, f"{stem}.pkl"), "wb"))
        open(os.path.join(o, f"{stem}.done"), "w").write(f"{time.time() - t0:.0f} s\n")
        log(f"seed set {q}: {time.time() - t0:.0f} s\n{res.summary()}")
    pd.DataFrame(checks).to_csv(os.path.join(o, "seed_identity_check.csv"), index=False)


# ================================================================================================= stage
def array_stage_table(work) -> pd.DataFrame:
    """Every frozen microarray column with its study, platform and stage by the written keyword rule."""
    folder = os.path.join(work, "frozen", "array_samples")
    summ = pd.read_csv(os.path.join(folder, "summary.tsv"), sep="\t").set_index("accession")
    rows = []
    for f in sorted(glob.glob(os.path.join(folder, "*_samples.tsv"))):
        s = os.path.basename(f)[:-len("_samples.tsv")]
        S = pd.read_csv(f, sep="\t", dtype=str).fillna("")
        for _i, x in S.iterrows():
            text = f"{x.get('sample_title', '')} {x.get('characteristics', '')}"
            stage = ("gametocyte" if GAM.search(text) else
                     "other" if OTHER_STAGE.search(text) else "asexual" if ASEX.search(text) else "")
            rows.append({"column": f"{s}|{x['column']}", "study": s, "platform": str(summ["platform"].get(s, "")),
                         "stage": stage, "text": text[:200]})
    return pd.DataFrame(rows).set_index("column")


def stage_stage(work, permutations=10_000, repeats=20):
    from parascape import distinguishing as DI
    o = outdir(work, "stage")
    # The arrays VIEW is centred on each gene within study (for clustering), so it cannot compare studies. The
    # comparison reads the per-study matrices as deposited (pf_arrays.py), GPL15130 only, and only the studies
    # whose values are log2 ratios against the common reference pool (study median of all values within +-1);
    # the studies with log intensities on the same platform are a different quantity and are left out.
    frames, kinds = [], []
    for f in sorted(glob.glob(os.path.join(work, "frozen", "array_raw", "*.parquet"))):
        st = os.path.basename(f)[:-8]
        X = pd.read_parquet(f)
        med = float(np.nanmedian(X.to_numpy(float)))
        ratio = abs(med) <= 1.0
        kinds.append({"study": st, "median_value": med, "log_ratio_vs_reference": ratio})
        if ratio:
            frames.append(X.rename(columns=lambda c: f"{st}|{c}"))
    pd.DataFrame(kinds).to_csv(os.path.join(o, "array_value_kind.csv"), index=False)
    A = pd.concat(frames, axis=1)
    tab = array_stage_table(work)
    tab.to_csv(os.path.join(o, "array_stage_assignment.csv"))
    cond = tab.reindex(A.columns).dropna(subset=["study"])
    cond = cond[(cond.platform == STAGE_PLATFORM) & cond.stage.isin(["asexual", "gametocyte"])]
    C = A[cond.index]
    genes = C.index[C.notna().mean(axis=1) >= 0.9]
    mask_a = (cond.stage == "asexual").to_numpy()
    mask_b = (cond.stage == "gametocyte").to_numpy()
    T, U = DI.compare(C, cond, mask_a, mask_b, genes, permutations=permutations, seed=0)
    T.to_csv(os.path.join(o, "asexual_vs_gametocyte.csv"))
    U.to_csv(os.path.join(o, "units.csv"))
    ctl = DI.control_rows(T, {**GAMETOCYTE_CONTROLS, **ASEXUAL_CONTROLS})
    ctl.to_csv(os.path.join(o, "controls.csv"))
    nb = int((U.group == "B").sum())
    try:
        N = DI.label_null(C, cond, mask_a, nb, genes, repeats=repeats, permutations=1000, seed=0)
        N.to_csv(os.path.join(o, "label_null.csv"), index=False)
    except ValueError as e:
        json.dump({"label_null": str(e)}, open(os.path.join(o, "label_null_skipped.json"), "w"))
    log(f"stage: units {U.group.value_counts().to_dict()}, calls {T['call'].value_counts().to_dict()}")
    log(ctl.to_string())


# ================================================================================================= corpus
def stage_corpus(work):
    from parascape import aggregate_corpus as AC
    nodes, ids = nodes_ids()
    o = outdir(work, "corpus")
    cov = AC.coverage(nodes, "Pf")
    cov.to_csv(os.path.join(o, "coverage.csv"), index=False)
    AC.countable(nodes, "Pf").to_csv(os.path.join(o, "columns.csv"), index=False)
    per = AC.measurements_per_gene(nodes, AC.GENE_SPECIFIC, "Pf")
    dark = AC.dark_genes(nodes, AC.GENE_SPECIFIC, "Pf")
    pubs = nodes.set_index("gene_id")["n_publications"].fillna(0)
    per.rename("gene_specific_kinds").to_frame().assign(n_publications=pubs.reindex(per.index)).to_csv(
        os.path.join(o, "per_gene.csv"))
    # reproducibility ceiling: RNA-seq condition means (log2 TPM + 1), MS re-search projects
    R = pd.read_parquet(os.path.join(frozen(work), "rna_conditions.parquet"))
    st = pd.Series([c.split("|", 1)[0] for c in R.columns], index=R.columns)
    M = pd.read_parquet(os.path.join(frozen(work), "ms.parquet"))
    sm = pd.Series(M.columns, index=M.columns)
    ag = []
    for name, X, s in (("transcript (RNA-seq)", R, st), ("protein (MS)", M, sm)):
        for within in (True, False):
            a = AC.agreement(X, s, within=within)
            ag.append(a.assign(quantity=name, pairing="within study" if within else "between studies"))
    AG = pd.concat(ag, ignore_index=True)
    AG.to_csv(os.path.join(o, "agreement.csv"), index=False)
    rel = {"transcript": AC.reliability(R, st), "protein_abundance": AC.reliability(M, sm),
           "translation": {"rho": np.nan, "reason": "one ribosome-profiling study (one laboratory): no between-study pair"}}
    # dimensionality of the expression programme: RNA-seq conditions, and GPL15130 arrays
    dims = {}
    Rf = R.dropna()
    dims["RNA-seq conditions"] = AC.effective_dimensionality(Rf, n_shuffle=10)
    A = pd.read_parquet(os.path.join(frozen(work), "arrays.parquet"))
    tab = array_stage_table(work).reindex(A.columns)
    Ag = A[tab.index[tab.platform == STAGE_PLATFORM]].dropna()
    dims[f"{STAGE_PLATFORM} microarrays"] = AC.effective_dimensionality(Ag, n_shuffle=10)
    json.dump({k: {kk: (np.asarray(vv).tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in v.items()}
               for k, v in dims.items()}, open(os.path.join(o, "dimensionality.json"), "w"), default=float)
    # transcript -> ribosome -> protein (schizont: Caro et al. ribosome profiling; protein = mean over MS projects)
    tr = nodes.set_index("gene_id")["riboseq_mrna_schizont"]
    rb = nodes.set_index("gene_id")["riboseq_rpf_schizont"]
    pr = M.mean(axis=1)
    cas = AC.cascade(tr, rb, pr.reindex(tr.index), {k: v["rho"] for k, v in rel.items()})
    cas.to_csv(os.path.join(o, "cascade.csv"), index=False)
    out = {"coverage": cov.to_dict("records"), "dark_genes": int(len(dark)), "genome": int(len(nodes)),
           "dark_with_publication": int((pubs.reindex(dark) > 0).sum()),
           "published_genes": int((pubs > 0).sum()),
           "published_without_gene_specific": int(((pubs > 0) & (per.reindex(pubs.index) == 0)).sum()),
           "per_gene_counts": per.value_counts().sort_index().to_dict(), "reliability": rel,
           "agreement_medians": AG.groupby(["quantity", "pairing"]).spearman.median().unstack().to_dict(),
           "dimensionality": {k: {kk: v[kk] for kk in ("genes", "samples", "pc50", "pc90", "participation",
                                                       "null_pc50", "null_pc90", "null_participation")}
                              for k, v in dims.items()},
           "cascade": cas.to_dict("records")}
    json.dump(out, open(os.path.join(o, "corpus.json"), "w"), indent=1, default=float)
    log(json.dumps({k: out[k] for k in ("dark_genes", "dark_with_publication", "reliability")}, default=float))
    log(cas.to_string())


def stage_map(work):
    """The gene map: UMAP of the first 50 whitened components with the Toxoplasma paper map setting
    (30 neighbours, minimum distance 0.1, cosine, seed 0)."""
    import umap
    nodes, ids = nodes_ids()
    r = load_profile(work)["res"]
    E = np.asarray(r.embedding, float)[:, :50]
    Y = umap.UMAP(n_components=2, n_neighbors=30, min_dist=0.1, metric="cosine", random_state=0).fit_transform(E)
    xy = np.full((len(ids), 2), np.nan)
    xy[np.asarray(r.rows, int)] = Y
    np.savez(os.path.join(outdir(work, "map"), "map.npz"), xy=xy, ids=ids)
    log(f"map: {len(Y)} genes")


STAGES = {"map": stage_map, "profile": stage_profile, "stability": stage_stability, "partition": stage_partition,
          "transfer": stage_transfer, "known": stage_known, "metab": stage_metab, "seeds": stage_seeds,
          "stage": stage_stage, "corpus": stage_corpus}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", required=True)
    ap.add_argument("--stage", required=True, choices=list(STAGES))
    ap.add_argument("--draws", type=int, default=10_000)
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args(argv)
    if a.stage == "seeds":
        stage_seeds(a.work, draws=a.draws, only=a.only)
    else:
        STAGES[a.stage](a.work)
    return 0


if __name__ == "__main__":
    sys.exit(main())
