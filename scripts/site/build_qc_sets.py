"""Precomputed QC-exclusion sets of the network page (instruction 129): for every combination of the View > Data
quality exclusions (`parascape.qc_exclusion`), the default clustering and map recomputed with the flagged
RNA-seq runs left out of the RNA views (other data types unchanged; a study left under the passing-run
minimum drops out by the usual rule, `expression_views.qc`).

Same recipe as the page default (cluster figure v14, `scripts/infer_bench/v14_compute.py`):
  clustering   `infer_benchmark.BenchmarkContext(exclude_runs=...).run(0, read=True)` = `cluster_all.cluster_all`
               with the chosen strategy (Leiden-CPM 0.005, k 15, whitened, seed 0) but a consensus of
               TG_CONSENSUS (500) seeds, as the paper clustering since 2026-12-10 (p1208c500; 5 seeds agree
               between re-runs at ARI 0.74 only, so the 5-seed grid of 2026-12-08 mostly showed seed noise).
               The '' set is then the 500-seed all-samples baseline: it is shipped (qc_sets/none), every alias
               of '' points at it, and `ari_vs_all_samples` compares each set with it (`ari_vs_default` is
               against the 5-seed page default clustering, for reference). `--consensus 5` reproduces the
               page default exactly (the input check).
  map          `cluster_search.profile_inputs` of the weighted blocks -> d_top50 -> `cluster_search.embed_map`
               UMAP (n_neighbors 30, min_dist 0.1), the map `cluster_search.choose_map` chose (nodes x / y)
  names        as v14: `cluster_search.cluster_names` (E24 labels), else `cluster_evidence.cluster_theme_name`
  inference    in the browser from the clustering (site_inference.js), as for every clustering on the page

Stages (each a separate process so the chain can cap and pace them):
  plan   --organism tg --out DIR            run list of the RNA snapshot + flags + key -> canonical key (aliases)
  one    --organism tg --out DIR --key K    one combination -> DIR/<slug>/{clustering,map}.json.gz + stats.json
  index  --organism tg --out DIR            DIR/index.json (the page format of 129; aliases share files)

Files follow the KEY FORMAT in instructions/open/129: index at assets/sealed/qc_sets/index.json, paths
relative to assets/sealed.
"""
from __future__ import annotations

import argparse
import datetime
import gzip
import json
import os
import pickle
import re
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

#: the environment the page default (paper clustering, cluster_fig_v14 / E24) was computed in
#: (redraw_2026_12_05/env_paper.sh; package defaults give 8,064 genes and ARI 0.41 -- the item-101 TRAP)
PAPER_ENV = {"PARASCAPE_CACHE": "/media/carruthers/mnt1/parascape_data/data-0.0.13.1-hostslots",
             "PARASCAPE_SELECT": "/media/carruthers/mnt2/parascape/infer_bench/cluster_all_select_curated_2026_12_01",
             "PARASCAPE_DECISIONS": "/media/carruthers/mnt2/parascape/controls_curation/"
                                    "contrast_reference_decisions_curated.tsv"}
for _k, _v in PAPER_ENV.items():
    os.environ.setdefault(_k, _v)

from parascape import qc_exclusion as Q  # noqa: E402

V14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14"
E24 = "/media/carruthers/mnt2/parascape/infer_bench/E24_v14_2026_12_02/run"
#: the page default clustering and map (assets/sealed paths) that a set changing nothing points at
#: Einar 2026-12-31: the map is drawn on the same profile as the clustering, which is now every weighted
#: column with no PCA (`live_compute.DEFAULT_FEATURE_STEP`), not the first 50 components (`d_top50`) the
#: first published build used.
DEFAULT_FILES = ("clusterings/parascape.json.gz",
                 "maps/e_features__UMAP__n_neighbors30_min_dist0.1.json.gz")
MAP = ("e_features", "UMAP", {"n_neighbors": 30, "min_dist": 0.1})
IDENTITY = os.path.join(ROOT, "parascape", "data", "toxodb_identity.tsv")
#: seeds of the T. gondii consensus (2026-12-10: 500 as the paper clustering p1208c500)
TG_CONSENSUS = 500
#: the T. gondii page default clustering; since 2026-12-10 (Einar) it IS the 500-seed '' set of this grid
#: (scripts/site/build_site_inference.py --update-default), so '' and its aliases keep the default map and the
#: index records the check (none == page default, ARI 1.0)
TG_PAGE_DEFAULT = "/media/carruthers/mnt3/claude/site-src/protected/parascape-network/assets/sealed/" + DEFAULT_FILES[0]


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def snapshot_runs() -> tuple:
    """(log2 TPM genes x runs, run table) of the release RNA snapshot (the runs the RNA views are built from)."""
    from parascape import expression_views as EV
    from parascape import infer_benchmark as IB
    return EV.load_runs(os.path.join(IB.release_dir(), "rnaseq"), log=log)


def stage_plan(out: str, organism: str) -> dict:
    from parascape import expression_views as EV
    M, R = snapshot_runs()
    table = Q.read_table(organism=organism)
    flags = Q.flags_for(R["run"].astype(str), table)
    memo = {}

    def passing(ex):
        """The runs still passing the RNA run QC (the only runs the RNA views read) without `ex`."""
        if ex not in memo:
            R2 = R[~R["run"].astype(str).isin(ex)]
            q = EV.qc(M[list(R2.index)], R2)
            memo[ex] = frozenset(q.index[q["pass"]])
        return memo[ex]
    can = Q.canonical(flags, effect=passing)
    plan = {"organism": organism, "lowconf_threshold": Q.LOWCONF_THRESHOLD, "runs": int(len(R)),
            "studies": int(R["study"].nunique()), "table_rows": len(table),
            "flag_counts": {n: sum(1 for f in flags.values() if n in f) for n in Q.NAMES},
            "alias_rule": "same RNA runs passing QC as a smaller combination (BenchmarkContext reads only those)",
            "canonical": can, "compute": sorted(set(can.values()), key=lambda k: (k.count("+") + bool(k), k)),
            "flags": {r: sorted(f) for r, f in flags.items() if f},
            "study_of": dict(zip(R["run"].astype(str), R["study"].astype(str)))}
    json.dump(plan, open(os.path.join(out, "plan.json"), "w"), indent=0)
    log(f"{plan['runs']} runs, flags {plan['flag_counts']}; {len(plan['compute'])} of {len(can)} combinations to compute")
    return plan


def map_xy(Y: np.ndarray, at: np.ndarray, n: int) -> tuple:
    """A 2-D map placed into the page gene order, rescaled to 0-1000 as build_site_inference.grid_maps does."""
    ok = np.isfinite(Y).all(axis=1)
    lo, span = Y[ok].min(axis=0), max(float(np.ptp(Y[ok], axis=0).max()), 1e-12)
    Y = (Y - lo) / span * 1000.0
    x, y = [None] * n, [None] * n
    for j, i in enumerate(at):
        if i >= 0 and np.isfinite(Y[j]).all():
            x[i], y[i] = round(float(Y[j, 0]), 3), round(float(Y[j, 1]), 3)
    return x, y


def align_to_default(Y: np.ndarray, genes: list) -> tuple:
    """The map rotated / reflected / scaled / shifted onto the page default map (E24 best map) over the genes
    both place (orthogonal Procrustes), so switching sets on the page does not flip or spin the picture.
    UMAP is not bit-reproducible across machines / library builds (rerunning the E24 input itself gives a
    Procrustes disparity of 0.35), so the alignment is part of the recipe. Returns (aligned map, disparity)."""
    from scipy.linalg import orthogonal_procrustes
    meta = pickle.load(open(os.path.join(E24, "meta.pkl"), "rb"))
    best = json.load(open(os.path.join(E24, "results.json")))["best_map"]
    R0 = np.load(os.path.join(E24, "maps", best + ".npy")).astype(float)
    ref = dict(zip([str(g) for g in np.asarray(meta["ids"])[np.asarray(meta["rows"])]], R0))
    j = [i for i, g in enumerate(genes) if g in ref and np.isfinite(Y[i]).all()]
    A, B = Y[j], np.array([ref[genes[i]] for i in j])
    ma, mb = A.mean(0), B.mean(0)
    A0, B0 = A - ma, B - mb
    na, nb = np.linalg.norm(A0), np.linalg.norm(B0)
    Rm, sc = orthogonal_procrustes(A0 / na, B0 / nb)
    disparity = float(((A0 / na @ Rm * sc - B0 / nb) ** 2).sum())
    return (Y - ma) / na @ Rm * sc * nb + mb, round(disparity, 4)


def cluster_names(part, ids, res) -> dict:
    """v14 naming: most enriched known label (E24 labels), else a theme from the members."""
    from parascape import cluster_evidence as CE
    from parascape import cluster_search as CS
    meta = pickle.load(open(os.path.join(E24, "meta.pkl"), "rb"))
    pos = {g: i for i, g in enumerate(ids)}
    m2n = np.array([pos.get(g, -1) for g in meta["ids"]])

    def to_nodes(arr, fill=None):
        o = np.full(len(ids), fill, dtype=object)
        ok = m2n >= 0
        o[m2n[ok]] = np.asarray(arr, object)[ok]
        return o
    labels = {k: to_nodes(np.asarray(v[0], object)) for k, v in meta["labels"].items()}
    hyp = to_nodes(meta["hyp"], False).astype(bool)
    known = CS.cluster_names(part, labels)
    idt = pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    prod = pd.Series(ids).map(idt["product"]).to_numpy()
    tab = res.table.set_index("cluster")
    rows = []
    for k, nm in known.items():
        m = part == k
        if nm == f"cluster {k}":
            drv = [re.sub(r"\s*\([\d.]+x\)$", "", x.strip()) for x in str(tab.loc[k, "driven by"]).split(",")
                   if x.strip()] if k in tab.index else []
            nm = CE.cluster_theme_name(prod[m], hyp[m], drv)
        rows.append({"cluster": int(k), "name": nm, "genes": int(m.sum())})
    N = pd.DataFrame(rows)
    dup = N["name"].duplicated(keep=False)
    N["unique_name"] = N["name"]
    N.loc[dup, "unique_name"] = N.loc[dup].apply(lambda r: f"{r['name']}, {r['genes']} genes", axis=1)
    return {str(int(c)): n for c, n in zip(N["cluster"], N["unique_name"])}


def default_partition(ids) -> np.ndarray:
    g = pd.read_csv(os.path.join(V14, "data", "genes.csv")).set_index("gene_id")["cluster"]
    return g.reindex(ids).fillna(-1).astype(int).to_numpy()


def stage_one(out: str, organism: str, k: str, consensus: int = TG_CONSENSUS) -> dict:
    from sklearn.metrics import adjusted_rand_score
    from parascape import cluster_search as CS
    from parascape.infer_benchmark import BenchmarkContext
    plan = json.load(open(os.path.join(out, "plan.json")))
    active = Q.parse_key(k)
    flags = {r: set(f) for r, f in plan["flags"].items()}
    gone = sorted(Q.excluded(flags, active))
    log(f"key '{k}': {len(gone)} runs to exclude")
    t0 = time.time()
    ctx = BenchmarkContext(log, exclude_runs=gone)
    _ca = ctx.CA.cluster_all
    ctx.CA.cluster_all = lambda *a_, **k_: _ca(*a_, **{**k_, "consensus": consensus})
    try:
        res = ctx.run(0, read=True)
    finally:
        ctx.CA.cluster_all = _ca
    ids = [str(g) for g in ctx.ids]
    part = np.asarray(res.partition)
    log(f"clustered {int((part >= 0).sum())} genes in {int(part.max() + 1)} clusters ({time.time() - t0:.0f} s)")
    # the map: the v14 recipe on this profile
    X, rows = CS.weighted_blocks(res.blocks, res.weights)
    if not np.array_equal(np.asarray(rows), np.asarray(res.rows)):
        raise AssertionError("weighted blocks cover other genes than the clustering")
    inputs, _evr = CS.profile_inputs(X, np.asarray(res.embedding))
    Y = CS.embed_map(inputs[MAP[0]].astype(np.float64), MAP[1], MAP[2])
    Y, disparity = align_to_default(np.asarray(Y, float), [ids[i] for i in res.rows])
    x, y = map_xy(Y, np.asarray(res.rows), len(ids))
    log(f"map done ({time.time() - t0:.0f} s)")
    names = cluster_names(part, ids, res)
    sl = Q.slug(k)
    d = os.path.join(out, sl)
    os.makedirs(d, exist_ok=True)
    meta = {"id": f"qc-{sl}", "name": "ParaScape clusters" + (f", QC exclusions: {k}" if k else ""),
            "input": "ParaScape", "algorithm": "ParaScape", "input_name": "ParaScape", "algorithm_name": "ParaScape",
            "setting": f"paper settings, {consensus}-seed consensus"
                       + (", flagged RNA-seq runs excluded" if k else ""),
            "settings": f"the paper clustering recipe (Leiden-CPM 0.005, 15 neighbours, every column, no PCA; "
                        f"{consensus}-seed consensus) with the "
                        "RNA-seq runs carrying the "
                        f"active Data quality flags left out ({k or 'none'})", "default": False, "qc_key": k}
    with gzip.open(os.path.join(d, "clustering.json.gz"), "wt") as fh:
        json.dump({"meta": meta, "cl": part.tolist(), "names": names}, fh, separators=(",", ":"))
    mmeta = {"id": f"qc-{sl}", "input": MAP[0], "input_name": "every column (no PCA)", "method": MAP[1],
             "setting": "neighbours 30, min. distance 0.1", "qc_key": k}
    with gzip.open(os.path.join(d, "map.json.gz"), "wt") as fh:
        json.dump({"meta": mmeta, "x": x, "y": y}, fh, separators=(",", ":"))
    # what was excluded and what it changed
    base = default_partition(ids)
    both = (base >= 0) & (part >= 0)
    study_of = plan["study_of"]
    passing = set(ctx.R.loc[ctx.R["pass"], "study"])
    all_studies = set(study_of.values())
    sizes = pd.Series(part[part >= 0]).value_counts()
    st = {"key": k, "consensus": consensus, "runs_excluded": len(gone),
          "studies_touched": len({study_of[r] for r in gone if r in study_of}),
          "studies_fully_excluded": len({s for s in all_studies
                                         if all(r in set(gone) for r, ss in study_of.items() if ss == s)}),
          "rna_studies_passing": len(passing), "rna_runs_passing": int(ctx.R["pass"].sum()),
          "rna_conditions": int(len(ctx.cond)), "genes_clustered": int((part >= 0).sum()),
          "clusters": int(sizes.size), "largest": round(float(sizes.max() / max(1, (part >= 0).sum())), 3),
          "ari_vs_default": round(float(adjusted_rand_score(base[both], part[both])), 4),
          "genes_compared": int(both.sum()), "map_procrustes_disparity_vs_default": disparity, "seconds": round(time.time() - t0)}
    json.dump(st, open(os.path.join(d, "stats.json"), "w"), indent=1)
    log(json.dumps(st))
    return st


def _ari_files(base_part: np.ndarray, path: str) -> float:
    """ARI of a set's clustering against the all-samples set over the genes both cluster."""
    from sklearn.metrics import adjusted_rand_score
    p = np.asarray(json.load(gzip.open(path, "rt"))["cl"])
    both = (base_part >= 0) & (p >= 0)
    return round(float(adjusted_rand_score(base_part[both], p[both])), 4)


def stage_index(out: str, organism: str, include_none: bool) -> dict:
    plan = json.load(open(os.path.join(out, "plan.json")))
    base = None
    if os.path.exists(os.path.join(out, "none", "stats.json")):
        base = json.load(open(os.path.join(out, "none", "stats.json")))
    base_part, page_check = None, None
    if organism == "tg" and os.path.exists(os.path.join(out, "none", "clustering.json.gz")):
        base_part = np.asarray(json.load(gzip.open(os.path.join(out, "none", "clustering.json.gz"), "rt"))["cl"])
        include_none = include_none or (base or {}).get("consensus", 5) != 5
        if os.path.exists(TG_PAGE_DEFAULT):
            page = np.asarray(json.load(gzip.open(TG_PAGE_DEFAULT, "rt"))["cl"])
            page_check = {"page_default": DEFAULT_FILES[0], "none_equals_page_default": bool(np.array_equal(page, base_part)),
                          "ari_none_vs_page_default": _ari_files(page, os.path.join(out, "none", "clustering.json.gz"))}
    flags = {r: set(f) for r, f in plan["flags"].items()}
    by_study = {}
    for r, st_ in plan["study_of"].items():
        by_study.setdefault(st_, []).append(r)
    sets, missing = {}, []
    for k, c in plan["canonical"].items():
        sp = os.path.join(out, Q.slug(c), "stats.json")
        if not os.path.exists(sp):
            missing.append(k)
            continue
        if k == "" and not include_none:
            continue                              # the page default is this set
        st = json.load(open(sp))
        if c == "" and organism == "tg" and page_check and page_check["none_equals_page_default"]:
            # the page default IS this set (2026-12-10): ship it, keep the default map so nothing moves
            files = {"clustering": "qc_sets/none/clustering.json.gz", "map": DEFAULT_FILES[1]}
        elif c == "" and organism == "tg" and st.get("consensus", 5) != 5:
            # the 500-seed all-samples set differs from the 5-seed page default: ship it, aliases point at it
            files = {"clustering": "qc_sets/none/clustering.json.gz", "map": "qc_sets/none/map.json.gz"}
        elif c == "":                               # changes nothing the clustering reads: the page default files
            files = ({"clustering": DEFAULT_FILES[0], "map": DEFAULT_FILES[1]} if organism == "tg" else
                     # the Pf page keeps its default map in nodes.json only: the recomputed '' set is shipped
                     {"clustering": "qc_sets/none/clustering.json.gz", "map": "qc_sets/none/map.json.gz"})
        else:
            files = {"clustering": f"qc_sets/{Q.slug(c)}/clustering.json.gz", "map": f"qc_sets/{Q.slug(c)}/map.json.gz"}
        gone = Q.excluded(flags, Q.parse_key(k))           # this key's own runs (an alias may exclude more)
        studies = {plan["study_of"][r] for r in gone}
        full = {s for s in studies if all(r in gone for r in by_study[s])}
        e = {**files,
             "samples_excluded": len(gone), "studies_excluded": len(full), "studies_touched": len(studies),
             "rna_runs_passing": st["rna_runs_passing"], "rna_studies_passing": st["rna_studies_passing"],
             "genes_clustered": st["genes_clustered"], "clusters": st["clusters"],
             "ari_vs_default": st["ari_vs_default"]}
        if organism == "tg" and base_part is not None:
            e["ari_vs_all_samples"] = _ari_files(base_part, os.path.join(out, Q.slug(c), "clustering.json.gz"))
            if page_check:                         # against the CURRENT page default, not the one stats.json saw
                e["ari_vs_default"] = _ari_files(page, os.path.join(out, Q.slug(c), "clustering.json.gz"))
        if c != k:
            e["alias_of"] = c
        sets[k] = e
    idx = {"lowconf_threshold": plan["lowconf_threshold"], "built": datetime.date.today().isoformat(),
           "organism": organism, "names": list(Q.NAMES), "descriptions": Q.DESCRIPTION,
           "rna_runs": plan["runs"], "rna_studies": plan["studies"], "flag_counts": plan["flag_counts"],
           "recipe": PF_RECIPE if organism == "pf" else "cluster figure v14 default (Leiden-CPM 0.005, k 15, whitened, "
                     f"consensus {(base or {}).get('consensus', 5)}, seed 0; map UMAP "
                     "30 neighbours, min. distance 0.1 on the first 50 PCs), flagged RNA-seq runs left out of the "
                     "RNA views; other data types unchanged",
           "consensus": None if base is None else base.get("consensus", 5),
           "baseline_check": page_check or (None if base is None else {"ari_vs_default": base["ari_vs_default"]}),
           "not_built": missing, "sets": sets}
    json.dump(idx, open(os.path.join(out, "index.json"), "w"), separators=(",", ":"))
    log(f"index: {len(sets)} sets ({sum(1 for e in sets.values() if 'alias_of' in e)} aliases), "
        f"{len(missing)} not built")
    return idx


# ============================================================================ P. falciparum (2026-12-08 refresh)
# The Pf page default (scripts/plasmodium/build_pf_site_data.py): cluster_all at resolution 0.005 with a
# 100-seed consensus on the tier-1 views (build_pf_tier1_views.py), RNA-seq as representation "b" (condition
# means centred within study) or "c"; main map = 2-D UMAP of the whitened profile (maps_new). Here the runs of
# views/rna_runs.* carrying an active flag are dropped, the run QC and the RNA views are rebuilt exactly as
# build_pf_tier1_views._rna_views does (into a private copy of the views folder; the other views are links), and
# the page recipe is re-run.
PF_CONSENSUS = 100
PF_RESOLUTION = 0.005
PF_RECIPE = ("Pf page default (build_pf_site_data.py: cluster_all Leiden-CPM 0.005, k 15, 100-seed consensus on the "
             "tier-1 views; map 2-D UMAP of the whitened profile, Procrustes-aligned onto the page map), flagged "
             "RNA-seq runs left out before the run QC; arrays, tables and the other views unchanged")


def _pf_modules():
    import importlib
    PV = importlib.import_module("scripts.plasmodium.build_pf_tier1_views")
    PS = importlib.import_module("scripts.plasmodium.build_pf_site_data")
    return PV, PS


def _pf_runs(views: str) -> tuple:
    from parascape import expression_views as EV
    M = pd.read_parquet(os.path.join(views, "rna_runs.parquet"))
    R = pd.read_csv(os.path.join(views, "rna_runs.tsv"), sep="\t", index_col=0)
    R = R[["run", "study", "condition", "title", "read_count", "parasite_reads", "parasite_rate", "host_share"]]
    return M, R, EV


def pf_plan(out: str, organism: str) -> dict:
    _PV, PS = _pf_modules()
    M, R, EV = _pf_runs(PS.VIEWS)
    table = Q.read_table(organism="pf")
    flags = Q.flags_for(R["run"].astype(str), table)
    memo = {}

    def passing(ex):
        if ex not in memo:
            R2 = R[~R["run"].astype(str).isin(ex)]
            q = EV.qc(M[list(R2.index)], R2)
            memo[ex] = frozenset(q.index[q["pass"]])
        return memo[ex]
    can = Q.canonical(flags, effect=passing)
    plan = {"organism": organism, "lowconf_threshold": Q.LOWCONF_THRESHOLD, "runs": int(len(R)),
            "studies": int(R["study"].nunique()), "table_rows": len(table), "views": PS.VIEWS,
            "flag_counts": {n: sum(1 for f in flags.values() if n in f) for n in Q.NAMES},
            "alias_rule": "same RNA runs passing QC as a smaller combination (the RNA views read only those)",
            "canonical": can, "compute": sorted(set(can.values()), key=lambda k: (k.count("+") + bool(k), k)),
            "flags": {r: sorted(f) for r, f in flags.items() if f},
            "study_of": dict(zip(R["run"].astype(str), R["study"].astype(str)))}
    json.dump(plan, open(os.path.join(out, "plan.json"), "w"), indent=0)
    log(f"{plan['runs']} runs, flags {plan['flag_counts']}; {len(plan['compute'])} of {len(can)} combinations to compute")
    return plan


def _align_to(Y: np.ndarray, R0: np.ndarray) -> tuple:
    """Orthogonal Procrustes of Y onto R0 over the rows both place (NaN elsewhere). Returns (aligned, disparity)."""
    from scipy.linalg import orthogonal_procrustes
    j = np.isfinite(Y).all(axis=1) & np.isfinite(R0).all(axis=1)
    A, B = Y[j], R0[j]
    ma, mb = A.mean(0), B.mean(0)
    na, nb = np.linalg.norm(A - ma), np.linalg.norm(B - mb)
    Rm, sc = orthogonal_procrustes((A - ma) / na, (B - mb) / nb)
    disparity = float((((A - ma) / na @ Rm * sc - (B - mb) / nb) ** 2).sum())
    return (Y - ma) / na @ Rm * sc * nb + mb, round(disparity, 4)


def pf_one(out: str, organism: str, k: str) -> dict:
    import shutil
    import tempfile
    from sklearn.metrics import adjusted_rand_score
    from parascape import cluster_all as CA
    PV, PS = _pf_modules()
    plan = json.load(open(os.path.join(out, "plan.json")))
    active = Q.parse_key(k)
    flags = {r: set(f) for r, f in plan["flags"].items()}
    gone = set(Q.excluded(flags, active))
    log(f"key '{k}': {len(gone)} runs to exclude")
    t0 = time.time()
    M, R, EV = _pf_runs(PS.VIEWS)
    R = R[~R["run"].astype(str).isin(gone)]
    M = M[list(R.index)]
    R = EV.qc(M, R)
    tmp = tempfile.mkdtemp(prefix="qcsets_pf_", dir=out)
    try:
        for f in os.listdir(PS.VIEWS):
            if not f.startswith("rna_"):
                os.symlink(os.path.join(PS.VIEWS, f), os.path.join(tmp, f))
        info = PV._rna_views(tmp, M, R)
        nodes = pd.read_parquet(PS.NODES)
        g = np.load(PS.GRAPH, allow_pickle=True)
        genes = np.asarray(g["gene_ids"]).astype(str)
        _rows, values = PS.labels(nodes)
        extras, weights, _ncols, _man, _card = PS.tier1_views(genes, tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    r = CA.cluster_all(nodes, extras=extras, weights=weights, expression=(), labels={}, shuffles=0,
                       exclude=PS.LABEL_SOURCES, method="leiden_cpm", resolution=PF_RESOLUTION,
                       consensus=PF_CONSENSUS, log=log)
    cl = np.asarray(r.partition, int).copy()
    cl[nodes["length"].isna().to_numpy()] = -1
    log(f"clustered {int((cl >= 0).sum())} genes in {int(cl.max() + 1)} clusters ({time.time() - t0:.0f} s)")
    emb = np.zeros((len(genes), r.embedding.shape[1]))
    emb[np.asarray(r.rows)] = r.embedding
    m1, _m2, _lmeta, rec = PS.maps_new(emb, np.asarray(r.rows), g)
    site = json.load(gzip.open(PF_SITE_NODES, "rt"))["cols"]
    R0 = np.array([[np.nan if a is None else a, np.nan if b is None else b] for a, b in zip(site["x"], site["y"])], float)
    m1, disparity = _align_to(np.asarray(m1, float), R0)
    placed = np.flatnonzero(np.isfinite(m1).all(axis=1))
    x, y = map_xy(m1[placed], placed, len(genes))
    names = PS.cluster_names(cl, values)
    sl = Q.slug(k)
    d = os.path.join(out, sl)
    os.makedirs(d, exist_ok=True)
    meta = {"id": f"qc-{sl}", "name": "ParaScape clusters" + (f", QC exclusions: {k}" if k else ""),
            "input": "ParaScape", "algorithm": "ParaScape", "input_name": "ParaScape", "algorithm_name": "ParaScape",
            "setting": f"ParaScape default: Leiden CPM, 15 neighbours, resolution {PF_RESOLUTION}"
                       + (", flagged RNA-seq runs excluded" if k else ""),
            "settings": f"the page default recipe ({PF_CONSENSUS}-seed consensus) with the RNA-seq runs carrying the "
                        f"active Data quality flags left out ({k or 'none'})", "default": False, "qc_key": k}
    with gzip.open(os.path.join(d, "clustering.json.gz"), "wt") as fh:
        json.dump({"meta": meta, "cl": cl.tolist(), "names": names}, fh, separators=(",", ":"))
    with gzip.open(os.path.join(d, "map.json.gz"), "wt") as fh:
        json.dump({"meta": {"id": f"qc-{sl}", "input": "ParaScape", "input_name": "whitened cluster_all profile",
                            "method": "UMAP", "setting": f"neighbours {rec['n_neighbors']}, min. distance {rec['min_dist']}",
                            "qc_key": k}, "x": x, "y": y}, fh, separators=(",", ":"))
    base_doc = json.load(gzip.open(PF_DEFAULT_CLUSTERING, "rt"))
    base = np.asarray(base_doc["cl"], int)
    both = (base >= 0) & (cl >= 0)
    study_of = plan["study_of"]
    sizes = pd.Series(cl[cl >= 0]).value_counts()
    st = {"key": k, "runs_excluded": len(gone), "studies_touched": len({study_of[q] for q in gone if q in study_of}),
          "studies_fully_excluded": len({s_ for s_ in set(study_of.values())
                                         if all(q in gone for q, ss in study_of.items() if ss == s_)}),
          "rna_studies_passing": info["studies_pass"], "rna_runs_passing": info["runs_pass"],
          "rna_conditions": info["conditions"], "genes_clustered": int((cl >= 0).sum()),
          "clusters": int(sizes.size), "largest": round(float(sizes.max() / max(1, (cl >= 0).sum())), 3),
          "ari_vs_default": round(float(adjusted_rand_score(base[both], cl[both])), 4),
          "genes_compared": int(both.sum()), "map_procrustes_disparity_vs_default": disparity,
          "seconds": round(time.time() - t0)}
    json.dump(st, open(os.path.join(d, "stats.json"), "w"), indent=1)
    log(json.dumps(st))
    return st


PF_SEALED = "/media/carruthers/mnt3/claude/site-src/protected/parascape-network-pf/assets/sealed"
PF_SITE_NODES = os.path.join(PF_SEALED, "nodes.json.gz")
PF_DEFAULT_CLUSTERING = os.path.join(PF_SEALED, "clusterings", "parascape.json.gz")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("stage", choices=("plan", "one", "index"))
    ap.add_argument("--organism", choices=("tg", "pf"), required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--key", default=None)
    ap.add_argument("--include-none", action="store_true", help="also list the '' set (the page default)")
    ap.add_argument("--consensus", type=int, default=TG_CONSENSUS,
                    help="T. gondii consensus seeds (one stage; 5 = the page default, the input check)")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    if a.stage == "plan":
        (stage_plan if a.organism == "tg" else pf_plan)(a.out, a.organism)
    elif a.stage == "one":
        if a.key is None:
            raise SystemExit("one needs --key")
        if a.organism == "tg":
            stage_one(a.out, a.organism, a.key, a.consensus)
        else:
            pf_one(a.out, a.organism, a.key)
    else:
        stage_index(a.out, a.organism, a.include_none)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
