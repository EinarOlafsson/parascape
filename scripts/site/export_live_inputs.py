"""Export the study-level inputs of the paper clustering profile for live compute (`parascape.live_compute`).

The paper profile is `infer_benchmark.BenchmarkContext` -> `cluster_all.cluster_all` (via `_prepare`): table views
(node-table columns that pass `feature_views` with the circular columns left out) and extra views (ESM-2, secondary
structure, 3Di, the RNA-seq run representations). This script writes, for every view the paper profile prepared,
the RAW genes x columns values (before `cluster_all.block`), how that view is prepared (table / extra, fill, per-column
scale), the paper weight, and for every column the study it comes from, so a live request can rebuild the same
profile with views or studies removed.

Study of a column: table columns -> the `parascape.datasets` registry entry that produced the column (its key; the
accession and name are kept for display); RNA-seq run columns ("study|condition") -> the study accession before the
bar; ESM-2 / secondary structure / 3Di -> the view name (computed from the sequence and predicted structure).

Output (default /media/carruthers/mnt2/parascape/live_inputs/):
  manifest.json   views (order, mode, fill, weight, columns), paper spec, release, source commit, checks
  genes.parquet   gene_id in the order of the release nodes.parquet (the order of every result)
  columns.parquet view, column, study, study_name, accession, scale
  blocks.npz      one float32 genes x columns matrix per view (raw values, NaN = not measured)
  gene_counts.parquet   (item 124) the n of every gene (`expression_views.gene_stats`): studies, runs and
                  conditions expressing it, share measured, sd, tau; every quantified gene and every node gene
  rna_all_genes.npz     (item 124) the RNA-seq run views for EVERY gene, not only the genes the default gene
                  thresholds keep, so `live_compute` can apply the thresholds a user sets. Optional files: the
                  Space upload (deploy_compute_space.INPUT_FILES) leaves them out, and blocks.npz is unchanged.

Check: every view rebuilt with `cluster_all.view_blocks` from the export equals the paper `Result.blocks`, and the
whitened profile equals `Result.embedding` (written to manifest.json "checks").

Run (heavy, loads the RNA-seq runs): sched run --prio P3 --ram 32 --threads 4 -- \
    ~/anaconda3/envs/starplast/bin/python scripts/site/export_live_inputs.py --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))

PAPER_RESULT = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/cluster_result.pkl"
#: 2026-12-10 (Einar): the page default is the same profile clustered as a 500-seed consensus (the paper's seed count
#: since p1208c500; scripts/site/build_qc_sets.py '' set). The consensus only changes the partition, so the blocks /
#: embedding checks still read PAPER_RESULT; paper_settings records the 500-seed partition of the page default.
#: PAPER_SPEC keeps consensus 5 (the QUICK re-cluster, seconds); live_compute's EXACT re-cluster (500 seeds,
#: ~7 min) with nothing removed reproduces the page default itself.
PAGE_DEFAULT_CONSENSUS = 500
#: the environment of the page default clustering (= scripts/site/build_qc_sets.py PAPER_ENV)
PAGE_ENV = {"PARASCAPE_CACHE": "/media/carruthers/mnt1/parascape_data/data-0.0.13.1-hostslots",
            "PARASCAPE_SELECT": "/media/carruthers/mnt2/parascape/infer_bench/cluster_all_select_curated_2026_12_01",
            "PARASCAPE_DECISIONS": "/media/carruthers/mnt2/parascape/controls_curation/"
                                   "contrast_reference_decisions_curated.tsv"}
PAPER_DEFAULT_CLUSTERING = "/media/carruthers/mnt2/parascape/qc_sets/tg500/none/clustering.json.gz"
DEFAULT_OUT = "/media/carruthers/mnt2/parascape/live_inputs"
#: the paper map (cluster_fig_v14 provenance: E24 v14 best_map d_top50__UMAP__n_neighbors30_min_dist0.1)
PAPER_SPEC = {"views": "all", "exclude_studies": [], "feature_step": "a_whitened424", "algorithm": "leiden_cpm",
              "k": 15, "resolution": 0.005, "consensus": 5, "seed": 0, "map_method": "UMAP",
              "map_params": {"n_neighbors": 30, "min_dist": 0.1}, "map_feature_step": "d_top50", "knn": 10}


def rna_all_genes(ctx, used_extra, cols, ids, mats, checks, log) -> tuple:
    """({RNA view: genes x columns for every gene}, {"stats": gene_stats, "report": filter_report of the
    default}) and a check per view that the default-kept rows equal the exported block."""
    from parascape import expression_views as EV
    from parascape.infer_benchmark import decisions_file, release_dir
    rna = [v for v in used_extra if v.startswith("rna_") and v in ("rna_centred", "rna_contrasts")]
    if not rna:
        return {}, {}
    st = EV.gene_stats(ctx.C, ctx.cond, ctx.M, ctx.R)
    gf = EV.apply_thresholds(st)
    keep = gf["keep"].reindex(pd.Index(ids)).fillna(False).astype(bool).to_numpy()
    stats = st.reindex(st.index.union(pd.Index(ids)))
    stats.index.name = "gene_id"
    for c in EV.GENE_STATS_COLUMNS:
        if c.startswith("n_") or c == "measured_share":
            stats[c] = stats[c].fillna(0)
    stats["in_nodes"] = stats.index.isin(ids)
    root = os.path.join(release_dir(), "rnaseq")
    ctl = EV.control_columns(ctx.cond, EV._read(decisions_file()), EV._read(os.path.join(root, "sample_design.tsv")))
    log("RNA-seq views for every gene (item 124)")
    reps = EV.representations(ctx.M, ctx.R, ctx.C, ctx.cond, ctx.C.index, ctl)
    out = {}
    for v in rna:
        names = list(cols.loc[cols["view"] == v, "column"])
        A = reps[{"rna_centred": "b", "rna_contrasts": "c"}[v]][0].reindex(index=pd.Index(ids), columns=names)
        A = A.to_numpy(np.float32)
        checks[f"rna_all_genes_{v}"] = bool(np.allclose(A[keep], mats[v][keep], equal_nan=True, atol=1e-5)
                                            and np.isnan(mats[v][~keep]).all())
        out[v] = A
    return out, {"stats": stats, "report": EV.filter_report(gf)}


def choice_columns(ids, exported_views, DS, organisms, CA) -> tuple:
    """({view: genes x columns}, column table) of EVERY uniform MS re-search project and chromatin column
    (item 125), over the export's genes, in the exported views their columns belong to."""
    from parascape import chromatin_genes as CG, column_choices as CC, ms_genes as MG
    frames = []
    for path in (os.path.join(CC.ms_root(), MG.TABLE_ALL), os.path.join(CG.HERE, CG.TABLE_ALL)):
        if os.path.exists(path):
            frames.append(pd.read_parquet(path).set_index("gene_id"))
    if not frames:
        return {}, None
    full = pd.concat(frames, axis=1)
    full.index = full.index.astype(str)
    full = full.reindex(pd.Index(ids).astype(str))
    rows, mats = [], {}
    for c in full.columns:
        v = CA._view_of(c)
        if v not in exported_views:
            continue
        d = DS.provenance(c, organisms.TOXOPLASMA) or DS.provenance(c)
        rows.append({"view": v, "column": c, "study": d.key if d else f"column:{c}",
                     "study_name": d.name if d else c, "accession": (d.accession or "") if d else "",
                     "scale": np.nan})
    cols = pd.DataFrame(rows)
    if cols.empty:
        return {}, None
    for v, g in cols.groupby("view", sort=False):
        mats[v] = full[list(g["column"])].to_numpy(np.float32)
    cols = pd.concat([cols[cols.view == v] for v in mats], ignore_index=True)
    return mats, cols


def paper_settings(res) -> dict:
    """The settings of the paper result, with the consensus, clusters and genes of the 500-seed page default."""
    import gzip
    out = {k: v for k, v in res.settings.items() if k != "source"}
    if os.path.exists(PAPER_DEFAULT_CLUSTERING):
        cl = np.asarray(json.load(gzip.open(PAPER_DEFAULT_CLUSTERING, "rt"))["cl"])
        out.update(consensus=PAGE_DEFAULT_CONSENSUS, live_consensus=PAPER_SPEC["consensus"], clusters=int(len(np.unique(cl[cl >= 0]))),
                   genes_clustered=int((cl >= 0).sum()), default_clustering=PAPER_DEFAULT_CLUSTERING)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--paper-result", default=PAPER_RESULT)
    # Einar 2026-12-05 "Export current data": the app computes on today's data; the paper result stays frozen
    # and the manifest records where the export differs from it. --require-paper restores the strict check.
    ap.add_argument("--require-paper", action="store_true")
    # 2026-12-10 (Einar: quick + exact re-cluster): the exact re-cluster must reproduce the page default, so the
    # export is made from the PAGE inputs (build_qc_sets.PAPER_ENV, the environment the page default clustering
    # was computed in) unless --current-data asks for today's release data as on 2026-12-05
    ap.add_argument("--current-data", action="store_true",
                    help="export the current release data instead of the page inputs (then nothing reproduces the "
                         "page default)")
    args = ap.parse_args(argv)
    if not args.current_data:
        for k, v in PAGE_ENV.items():
            os.environ.setdefault(k, v)
    os.makedirs(args.out, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    t0 = time.time()
    from parascape import cluster_all as CA
    from parascape import datasets as DS
    from parascape import organisms
    from parascape.infer_benchmark import BenchmarkContext, release_dir
    ctx = BenchmarkContext(log)
    weights = ctx.weights()
    extras = {**ctx.extra, **ctx.ev}
    # the views and weights exactly as cluster_all._prepare settles them (expression=() as ctx.run passes)
    used, used_extra, w, blocks, E, rows = CA._prepare(ctx.nodes, "all", weights, extras, ctx.drop, (),
                                                       ctx.cfg["min_cover"], log)
    ids = ctx.ids
    mats, colrows, views = {}, [], []
    for v, cols in used.items():
        mats[v] = ctx.nodes[cols].to_numpy(np.float32)
        for c in cols:
            d = DS.provenance(c, organisms.TOXOPLASMA) or DS.provenance(c)
            colrows.append({"view": v, "column": c, "study": d.key if d else f"column:{c}",
                            "study_name": d.name if d else c, "accession": (d.accession or "") if d else "",
                            "scale": np.nan})
        views.append({"name": v, "mode": "table", "fill": True, "weight": float(w.get(v, 0.0)), "columns": len(cols)})
    for v, X in used_extra.items():
        A, scale, fill = CA._unpack(X)
        mats[v] = np.asarray(A, np.float32)
        if v.startswith("rna_"):
            frame = {"rna_centred": "b", "rna_contrasts": "c"}[v]
            names = [str(c) for c in ctx.reps[frame][0].columns]
            studies = [c.split("|", 1)[0] for c in names]
            snames = [f"RNA-seq {s}" for s in studies]
            acc = studies
        else:
            names = [f"{v}_{j}" for j in range(A.shape[1])]
            studies = [f"computed:{v}"] * A.shape[1]
            snames = [CA.VIEW_NAMES.get(v, v)] * A.shape[1]
            acc = [""] * A.shape[1]
        if len(names) != A.shape[1]:
            raise AssertionError(f"{v}: {len(names)} names for {A.shape[1]} columns")
        sc = np.full(A.shape[1], np.nan) if scale is None else np.asarray(scale, float)
        colrows += [{"view": v, "column": n, "study": s, "study_name": sn, "accession": a, "scale": float(x)}
                    for n, s, sn, a, x in zip(names, studies, snames, acc, sc)]
        views.append({"name": v, "mode": "extra", "fill": bool(fill), "weight": float(w.get(v, 0.0)),
                      "columns": int(A.shape[1]), "scaled": scale is not None})
    cols = pd.DataFrame(colrows)
    # checks against the paper result
    checks = {}
    paper = pickle.load(open(args.paper_result, "rb"))
    res, pids = paper["res"], np.asarray(paper["ids"]).astype(str)
    checks["gene_order_matches_paper"] = bool(np.array_equal(pids, ids))
    for v in res.blocks:
        # a block whose shape changed since the paper result (new columns, item 125) is recorded False, not a crash
        checks[f"block_{v}"] = bool(v in blocks and np.shape(blocks[v]) == np.shape(res.blocks[v])
                                    and np.allclose(blocks[v], res.blocks[v], equal_nan=True, atol=1e-5))
    checks["embedding"] = bool(E.shape == res.embedding.shape and
                               np.allclose(np.abs(E), np.abs(res.embedding), atol=1e-3))
    checks["rows"] = bool(np.array_equal(rows, res.rows))
    log(f"checks: {checks}")
    drift = sorted(k for k, ok in checks.items() if not ok)
    if drift and args.require_paper:
        raise SystemExit("export does not reproduce the paper profile")
    if drift:
        log(f"exporting current data; differs from the frozen paper result in: {drift}")
    # item 124: the n of every gene and the RNA-seq views for every gene (the thresholds a user sets)
    # (optional: a failure here never stops the export the Space needs)
    extra_checks: dict = {}
    try:
        rna_all, gene_filter = rna_all_genes(ctx, used_extra, cols, ids, mats, extra_checks, log)
    except Exception as error:                     # noqa: BLE001
        log(f"item 124 files not written: {error}")
        rna_all, gene_filter = {}, {}
    if not all(extra_checks.values()):
        log(f"item 124 files not written: {extra_checks}")
        rna_all = {}
    np.savez_compressed(os.path.join(args.out, "blocks.npz"), **mats)
    # item 125: every MS re-search project and chromatin column, by view, so the app can take other ones
    # (optional, like the item 124 files: a failure never stops the export the Space needs)
    try:
        cmats, ccols = choice_columns(ids, set(mats), DS, organisms, CA)
        if ccols is not None:
            np.savez_compressed(os.path.join(args.out, "choice_columns.npz"), **cmats)
            ccols.to_parquet(os.path.join(args.out, "choice_columns.parquet"), index=False)
            log(f"choice_columns: {len(ccols)} columns in {sorted(cmats)}")
    except Exception as error:                     # noqa: BLE001
        log(f"item 125 choice_columns not written: {error}")
    if rna_all:
        np.savez_compressed(os.path.join(args.out, "rna_all_genes.npz"), **rna_all)
        gene_filter["stats"].reset_index().to_parquet(os.path.join(args.out, "gene_counts.parquet"), index=False)
    pd.DataFrame({"gene_id": ids}).to_parquet(os.path.join(args.out, "genes.parquet"), index=False)
    cols.to_parquet(os.path.join(args.out, "columns.parquet"), index=False)
    try:
        commit = subprocess.run(["git", "-C", HERE, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:
        commit = ""
    manifest = {"format": 1, "created": time.strftime("%Y-%m-%d %H:%M"), "release": release_dir(),
                "source_commit": commit, "strategy": ctx.cfg, "min_genes": CA.MIN_GENES,
                "genes": int(len(ids)), "views": views, "studies": int(cols["study"].nunique()),
                "paper_spec": PAPER_SPEC, "paper_result": args.paper_result,
                "paper_settings": paper_settings(res), "checks": checks, "matches_paper": not drift, "differs_from_paper": drift,
                "gene_filter": gene_filter.get("report") if rna_all else None, "gene_filter_checks": extra_checks}
    json.dump(manifest, open(os.path.join(args.out, "manifest.json"), "w"), indent=1, default=str)
    size = sum(os.path.getsize(os.path.join(args.out, f)) for f in ("blocks.npz", "genes.parquet", "columns.parquet",
                                                                    "manifest.json"))
    log(f"wrote {args.out}: {len(views)} views, {len(cols)} columns, {cols['study'].nunique()} studies, "
        f"{size / 1e6:.1f} MB, {time.time() - t0:.0f} s")
    open(os.path.join(args.out, "DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
