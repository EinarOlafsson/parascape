"""Clusterings and maps for curated subsets of data types (the site tick boxes "which data went into it").

Each subset is the paper pipeline (`infer_benchmark.BenchmarkContext` views and weights, `cluster_all`
embedding and consensus partition, `cluster_search.profile_inputs` / `embed_map` map) with every view outside
the subset given weight 0. Per subset: Leiden-CPM at resolutions 0.0025, 0.005, 0.01 (15 neighbours,
whitened, 5-seed consensus, seed 0 - the package default apart from the resolution) and one UMAP
(cosine, 30 neighbours, min. distance 0.1) of the first 50 principal components.

The 9 site views are groups of the benchmark views (`GROUPS`); a view the paper strategy weights 0
(chromatin, fitness) keeps weight 0 unless --zero-view-weight is given.

Output (gene order of the release nodes table, -1 / null = not placed):
  OUT/clusterings/<id>.json.gz, OUT/maps/<id>.json.gz, OUT/{clusterings,maps}/index.json, OUT/report.json
Restart-safe: files that exist are kept.

    sched run --prio P3 --ram R --threads T -- python scripts/site/build_view_subsets.py --out DIR [--only all]
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
PAPER = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/genes.csv"
RESOLUTIONS = (0.0025, 0.005, 0.01)
VIEWS = ("transcript", "translation", "chromatin", "protein_abundance", "fitness", "interaction", "sequence",
         "structure_computed", "conservation")
#: site view -> the benchmark blocks it stands for
GROUPS = {"transcript": ("transcript", "rna_centred", "rna_contrasts", "rna_samples", "rna_conditions",
          "arrays", "tables"),
          "translation": ("translation",), "chromatin": ("chromatin",),
          "protein_abundance": ("protein_abundance", "modification", "ms_abundance"),
          "fitness": ("fitness", "phenotype", "host_response"), "interaction": ("interaction",),
          "sequence": ("sequence", "esm", "secondary_structure", "domain"),
          "structure_computed": ("structure_computed", "structure_measured", "3di"),
          "conservation": ("conservation", "strain_variation", "lineage", "place")}
GROUPED = {"expression": ("transcript", "translation"), "regulation": ("transcript", "chromatin"),
           "protein": ("protein_abundance", "interaction"),
           "genome": ("sequence", "structure_computed", "conservation")}


def subsets() -> list:
    """[(slug, display name, views)] - all, each alone, all but one, four groups; duplicates dropped."""
    out = [("all", "all", VIEWS)]
    out += [(f"{v}-only", f"{v.replace('_', ' ')} only", (v,)) for v in VIEWS]
    out += [(f"all-but-{v}", f"all but {v.replace('_', ' ')}", tuple(x for x in VIEWS if x != v)) for v in VIEWS]
    out += [(g, g, vs) for g, vs in GROUPED.items()]
    seen, res = set(), []
    for s in out:
        if frozenset(s[2]) not in seen:
            seen.add(frozenset(s[2]))
            res.append(s)
    return res


def dump(path, obj):
    tmp = path + ".tmp"
    with gzip.open(tmp, "wt") as fh:
        json.dump(obj, fh, separators=(",", ":"))
    os.replace(tmp, path)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default=None, help="comma list of subset slugs")
    ap.add_argument("--zero-view-weight", type=float, default=0.0,
                    help="weight for a ticked view the paper strategy weights 0 (chromatin, fitness)")
    a = ap.parse_args(argv)
    log = lambda m: print(time.strftime("%H:%M:%S"), m, flush=True)  # noqa: E731
    for d in ("clusterings", "maps"):
        os.makedirs(os.path.join(a.out, d), exist_ok=True)
    plan = [s for s in subsets() if not a.only or s[0] in a.only.split(",")]

    def ids_of(slug, r):
        return f"views-{slug}__cpm{r}", f"views-{slug}"
    todo = [s for s in plan if not all(os.path.exists(os.path.join(a.out, "clusterings", ids_of(s[0], r)[0] + ".json.gz"))
                                       for r in RESOLUTIONS)
            or not os.path.exists(os.path.join(a.out, "maps", ids_of(s[0], 0)[1] + ".json.gz"))]
    report_path = os.path.join(a.out, "report.json")
    report = json.load(open(report_path)) if os.path.exists(report_path) else {}
    if todo:
        from parascape import cluster_all as CA
        from parascape import cluster_search as CS
        from parascape.infer_benchmark import BenchmarkContext
        ctx = BenchmarkContext(log)
        extras = dict(ctx.extra)
        extras.update(ctx.ev)
        paper_w = ctx.weights()
        _u, _ue, w_all, blocks, _E, _rows = CA._prepare(ctx.nodes, "all", paper_w, extras, ctx.drop, (),
                                                         ctx.cfg["min_cover"], log)
        ids = ctx.ids
        log(f"blocks: {sorted(blocks)}")
        cache = {}
        for slug, name, views in todo:
            t0 = time.time()
            keep = {b for v in views for b in GROUPS[v]}
            w = {}
            for b in blocks:
                if b in keep:
                    w[b] = w_all.get(b, 0.0) or (a.zero_view_weight if b in ("chromatin", "fitness") else 0.0)
                else:
                    w[b] = 0.0
            key = tuple(sorted((b, x) for b, x in w.items() if x > 0))
            try:
                if not key:
                    raise ValueError("every ticked view has weight 0 in the paper strategy")
                if key not in cache:
                    E, rows = CA.embed(blocks, w)
                    if len(rows) < 200:
                        raise ValueError(f"only {len(rows)} genes covered")
                    X, rows2 = CS.weighted_blocks(blocks, w)
                    assert (rows == rows2).all()
                    inputs, _ = CS.profile_inputs(X, E)
                    Y = CS.embed_map(inputs["d_top50"], "UMAP", {"n_neighbors": 30, "min_dist": 0.1})
                    parts = {}
                    for r in RESOLUTIONS:
                        p, _c, _h = CA.consensus_partition(E, 15, r, CA.E15_CONSENSUS, 0, "leiden_cpm")
                        full = np.full(len(ids), -1, int)
                        full[rows] = p
                        parts[r] = full
                    cache[key] = (rows, Y, parts)
                rows, Y, parts = cache[key]
            except Exception as error:  # noqa: BLE001 - recorded, the others go on
                report[slug] = {"status": "failed", "views": list(views), "error": f"{type(error).__name__}: {error}"}
                log(f"{slug}: FAILED {error}")
                json.dump(report, open(report_path, "w"), indent=1)
                continue
            clusters = {}
            for r in RESOLUTIONS:
                cid, mid = ids_of(slug, r)
                cl = parts[r]
                meta = {"id": cid, "name": f"{name}, Leiden (CPM), 15 neighbours, resolution {r}",
                        "views": list(views), "subset": name, "input": "ParaScape", "algorithm": "ParaScape",
                        "input_name": "PCA 99 %, whitened", "algorithm_name": "Leiden (CPM)",
                        "setting": f"15 neighbours, resolution {r}", "res": r, "default": False}
                dump(os.path.join(a.out, "clusterings", cid + ".json.gz"), {"meta": meta, "cl": cl.tolist(), "names": {}})
                clusters[str(r)] = int(len(np.unique(cl[cl >= 0])))
            lo = Y.min(axis=0)
            Z = (Y - lo) / max(float(np.ptp(Y, axis=0).max()), 1e-12) * 1000.0
            x, y = [None] * len(ids), [None] * len(ids)
            for j, i in enumerate(rows):
                x[i], y[i] = round(float(Z[j, 0]), 3), round(float(Z[j, 1]), 3)
            mmeta = {"id": mid, "views": list(views), "subset": name, "input": "ParaScape", "method": "UMAP",
                     "setting": "30 neighbours, first 50 PCs"}
            dump(os.path.join(a.out, "maps", mid + ".json.gz"), {"meta": mmeta, "x": x, "y": y})
            report[slug] = {"status": "done", "views": list(views), "genes_placed": int(len(rows)),
                            "clusters": clusters, "seconds": round(time.time() - t0, 1)}
            log(f"{slug}: {report[slug]}")
            json.dump(report, open(report_path, "w"), indent=1)
            if slug == "all":
                from sklearn.metrics import adjusted_rand_score
                pap = pd.read_csv(PAPER).set_index("gene_id")["cluster"]
                mine = pd.Series(parts[0.005], index=ids)
                both = (pap.reindex(ids).fillna(-1).to_numpy() >= 0) & (parts[0.005] >= 0)
                report["ari_all_vs_paper"] = float(adjusted_rand_score(pap.reindex(ids).to_numpy()[both], parts[0.005][both]))
                report["ari_genes_compared"] = int(both.sum())
                log(f"ARI all@0.005 vs paper: {report['ari_all_vs_paper']}")
                json.dump(report, open(report_path, "w"), indent=1)
    # indexes from the files on disk
    ci, mi = [], []
    for slug, _n, _v in subsets():
        for r in RESOLUTIONS:
            p = os.path.join(a.out, "clusterings", ids_of(slug, r)[0] + ".json.gz")
            if os.path.exists(p):
                d = json.load(gzip.open(p, "rt"))
                cl = np.asarray(d["cl"])
                ci.append({**d["meta"], "clusters": int(len(np.unique(cl[cl >= 0]))), "clustered": int((cl >= 0).sum())})
        p = os.path.join(a.out, "maps", ids_of(slug, 0)[1] + ".json.gz")
        if os.path.exists(p):
            mi.append(json.load(gzip.open(p, "rt"))["meta"])
    json.dump(ci, open(os.path.join(a.out, "clusterings", "index.json"), "w"), separators=(",", ":"))
    json.dump(mi, open(os.path.join(a.out, "maps", "index.json"), "w"), separators=(",", ":"))
    log(f"indexes: {len(ci)} clusterings, {len(mi)} maps")
    return 0


if __name__ == "__main__":
    sys.exit(main())
