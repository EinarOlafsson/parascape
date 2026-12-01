"""Normalise to control, or use samples as is? Expression representations for clustering all information.

Einar 2026-11-30. The RNA-seq snapshot (parascape/expression_views.py: QC, gene filter, condition means,
equal study weight) as clustering views, benchmarked on known biology with the E15 strategy:

  current  the published per-study expression columns of the gene table (what all-information uses now);
  a        log2(TPM + 1) of every passing run, as is;
  a2       condition means, every study weighted equally;
  b        condition means z-scored within each study (study identity removed), equal study weight;
  c        log2 fold change of each condition against its matched control, equal study weight;
  d        b and c as two views.

Each representation is clustered alone ("RNA alone") and as the RNA view of all information (the table
transcript columns replaced by it; "current" keeps them), seeds 0-1. Columns circular for any label are
left out of every arm, as in E15 (union over the 11 labels). Read-outs, on the untouched gene families of
the E7 final split unless stated:
  * E15 mean class-recovery F1 over the 11 labels, and per label;
  * pair precision / recall / F1 for CORUM complexes, KEGG pathways and hyperLOPIT niches (pairs of
    untouched genes; co-clustered = called), each minus the same on the partition shuffled over genes;
  * largest-cluster share and share of genes in tiny clusters (< 5 genes);
  * positive controls (all genes): within-set pairs kept together, against the size-matched null;
  * study identity: median share of a gene variance explained by study (per representation), and the
    median share of a cluster separation carried by its single strongest study (RNA alone);
  * shuffled control: the labels permuted (F1) and the genes permuted (pairs, controls).

    PARASCAPE_CACHE=.../data-0.0.13.1-hostslots python scripts/infer_bench/cluster_all_normalisation.py --out DIR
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
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

NODES15 = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
RNA = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/rnaseq"
DECISIONS = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/contrast_reference_decisions.tsv"
REPS = ("current", "a", "a2", "b", "c", "d")
VIEW = {"a": ["rna_samples"], "a2": ["rna_conditions"], "b": ["rna_centred"], "c": ["rna_contrasts"],
        "d": ["rna_centred", "rna_contrasts"]}
KEY = {"a": "a", "a2": "a2", "b": "b", "c": "c"}


# ------------------------------------------------------------------------------------------- positive controls
def positive_controls(nodes: pd.DataFrame) -> dict:
    """{name: gene indices} of the sets that must cluster together (annotation, never features)."""
    prod = nodes["product"].astype(str).str.lower()
    niche = nodes["lopit_unified"].astype(str)
    kegg = pd.read_csv(os.path.join(os.path.dirname(os.path.dirname(HERE)), "parascape", "data",
                                    "interaction_labels", "kegg_pathway_label.tsv"), sep="\t")
    kegg = kegg.set_index("gene_id")["label"].reindex(nodes["gene_id"].astype(str)).astype(str).to_numpy()
    ribo = prod.str.contains("ribosomal protein")
    sets = {
        "cytoplasmic ribosome": (kegg == "Ribosome (tgo03010)") & ~niche.isin(["apicoplast", "mitochondrion"]).to_numpy(),
        "proteasome": kegg == "Proteasome (tgo03050)",
        "IMC and glideosome": prod.str.contains(r"inner membrane complex|\bimc\d*\b|glideosome|gliding|gap4[05]|gap50|"
                                                r"myosin a\b|mlc1", regex=True).to_numpy(),
        "rhoptry": prod.str.contains(r"rhoptry|\brop\d+|\bron\d+", regex=True).to_numpy(),
        "microneme": prod.str.contains(r"microneme|\bmic\d+", regex=True).to_numpy(),
        "apicoplast ribosome": (ribo & (niche == "apicoplast")).to_numpy(),
        "mitochondrial ribosome": (ribo & (niche == "mitochondrion")).to_numpy(),
    }
    out = {k: np.flatnonzero(v) for k, v in sets.items() if np.sum(v) >= 5}
    if "cellcycle_phase" in nodes:
        for ph in ("G1a", "G1b", "S", "M", "C"):
            m = np.flatnonzero(nodes["cellcycle_phase"].astype(str).to_numpy() == ph)
            if len(m) >= 5:
                out[f"cell-cycle {ph}"] = m
    return out


def kept_together(part, idx):
    m = idx[part[idx] >= 0]
    if len(m) < 2:
        return np.nan
    c = np.bincount(part[m])
    return float((c * (c - 1)).sum() / (len(m) * (len(m) - 1)))


def permute(part, rng):
    out = part.copy()
    on = part >= 0
    out[on] = rng.permutation(part[on])
    return out


def control_scores(part, sets, n_null=30, seed=0):
    rng = np.random.default_rng(seed)
    nulls = [permute(part, rng) for _ in range(n_null)]
    rows = []
    for name, idx in sets.items():
        real = kept_together(part, idx)
        null = float(np.nanmean([kept_together(p, idx) for p in nulls]))
        sh = kept_together(nulls[0], idx)
        rows.append({"control": name, "genes": int(len(idx)), "kept_together": real, "null": null,
                     "ratio": real / null if null > 0 else np.nan, "shuffled_genes": sh,
                     "shuffled_ratio": sh / null if null > 0 else np.nan})
    return rows


# ------------------------------------------------------------------------------------------- pair metrics
def pair_metrics(part, y, keep):
    """Pair precision, recall, F1 of 'same cluster' for 'same class', over labelled genes in `keep`."""
    idx = np.flatnonzero(keep & pd.notna(y) & (part >= 0))
    if len(idx) < 10:
        return np.nan, np.nan, np.nan
    yc = pd.factorize(pd.Series(y[idx]).astype(str))[0]
    pc = part[idx]
    tab = pd.crosstab(pc, yc).to_numpy()
    same_both = float((tab * (tab - 1)).sum() / 2)
    cl = np.bincount(pc)
    co = float((cl * (cl - 1)).sum() / 2)
    yy = np.bincount(yc)
    sm = float((yy * (yy - 1)).sum() / 2)
    p = same_both / co if co else np.nan
    r = same_both / sm if sm else np.nan
    f = 2 * p * r / (p + r) if p and r and (p + r) else 0.0
    return p, r, f


def study_dominance(part, frame: pd.DataFrame, scale, cond_study: pd.Series, gene_rows):
    """Median over clusters of the share of a cluster separation carried by its strongest study, and the
    share that study would carry if every column counted alike (its share of the weighted columns)."""
    X = frame.reindex(gene_rows).to_numpy(float)
    X = (X - np.nanmean(X, axis=0)) / np.where(np.nanstd(X, axis=0) > 0, np.nanstd(X, axis=0), 1)
    X = np.nan_to_num(X) * (scale if scale is not None else 1.0)
    st = cond_study.reindex(frame.columns).to_numpy()
    studies, code = np.unique(st.astype(str), return_inverse=True)
    w2 = (np.ones(X.shape[1]) * (scale if scale is not None else 1.0)) ** 2
    expected = np.bincount(code, weights=w2) / w2.sum()
    tops, exp = [], []
    for c in np.unique(part[part >= 0]):
        m = part == c
        if m.sum() < 5:
            continue
        d2 = (X[m].mean(axis=0) - X[~m & (part >= 0)].mean(axis=0)) ** 2
        per = np.bincount(code, weights=d2, minlength=len(studies))
        if per.sum() <= 0:
            continue
        j = int(per.argmax())
        tops.append(per[j] / per.sum())
        exp.append(expected[j])
    return float(np.median(tops)) if tops else np.nan, float(np.median(exp)) if exp else np.nan


# ------------------------------------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, default=2)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    import e15_global_search as E15
    import e0_harness as H
    import e1_information as E1
    from parascape import cluster_all as CA
    from parascape import expression_views as EV
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    nodes13, views13, extra, labels, D, dev, fin, folds, vn = E15.setup(False)
    _n, _v, _e, L = H.load()
    L.update(E1.added_labels(_n))
    nodes = pd.read_parquet(NODES15)
    ids = nodes["gene_id"].astype(str).to_numpy()
    assert (ids == nodes13["gene_id"].astype(str).to_numpy()).all()
    drop = set()
    allviews = CA.feature_views(nodes)
    for name in E15.LABELS:
        drop |= set(H.IM.exclusions(L[name][2], allviews))
    log(f"{len(drop)} circular columns left out")

    # ---- expression: QC, filters, representations
    M, R = EV.load_runs(RNA, log=log)
    R = EV.qc(M, R)
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond)
    ctl = EV.control_columns(cond, EV._read(DECISIONS), EV._read(os.path.join(RNA, "sample_design.tsv")))
    reps = EV.representations(M, R, C, cond, gf.index[gf["keep"]], ctl)
    R.to_csv(os.path.join(args.out, "qc_runs.csv"))
    gf.to_csv(os.path.join(args.out, "qc_genes.csv"))
    cond.to_csv(os.path.join(args.out, "conditions.csv"))
    json.dump({s: v for s, v in ctl.items()}, open(os.path.join(args.out, "controls.json"), "w"), indent=1)
    runs_study = R["study"]
    cond_study = pd.concat([cond["study"], runs_study[~runs_study.index.isin(cond.index)]])
    names = {"a": "rna_samples", "a2": "rna_conditions", "b": "rna_centred", "c": "rna_contrasts"}
    ev = {names[k]: EV.as_view(f, s, ids) for k, (f, s) in reps.items()}
    stats = {"runs": int(len(R)), "runs_pass": int(R["pass"].sum()), "studies": int(R["study"].nunique()),
             "studies_pass": int(R.loc[R["pass"], "study"].nunique()), "conditions": int(len(cond)),
             "genes_kept": int(gf["keep"].sum()), "studies_with_control": len(ctl),
             "columns": {k: int(f.shape[1]) for k, (f, s) in reps.items()},
             "study_variance": {k: EV.study_variance(f, cond_study.to_frame("study")) for k, (f, s) in reps.items()}}
    tcols = [c for c in nodes.columns if c in allviews.get("transcript", [])]
    stats["study_variance"]["current"] = np.nan
    json.dump(stats, open(os.path.join(args.out, "expression_stats.json"), "w"), indent=1, default=float)
    log(f"expression: {stats}")
    del M

    sets = positive_controls(nodes)
    plabels = {"CORUM complex": labels["complex (CORUM human, copied by orthology)"][0],
               "KEGG pathway": labels["KEGG pathway (copied by orthology)"][0],
               "hyperLOPIT niche": labels["hyperLOPIT niche"][0]}
    path = os.path.join(args.out, "results.parquet")
    rows = pd.read_parquet(path).to_dict("records") if os.path.exists(path) else []
    done = {(r["representation"], r["setting"], r["seed"]) for r in rows}
    ctrl_rows = []
    cpath = os.path.join(args.out, "controls.parquet")
    if os.path.exists(cpath):
        ctrl_rows = pd.read_parquet(cpath).to_dict("records")
    for seed in range(args.seeds):
        for rep in REPS:
            for setting in ("RNA alone", "all information"):
                if (rep, setting, seed) in done:
                    continue
                extras = dict(extra)
                if rep != "current":
                    extras.update({v: ev[v] for v in VIEW[rep]})
                w = {"transcript": 2.0 if rep == "current" else 0.0}
                w.update({v: 2.0 for v in VIEW.get(rep, [])})
                if setting == "RNA alone":
                    chosen = ["transcript"] if rep == "current" else VIEW[rep]
                else:
                    chosen = "all"
                t = time.time()
                w.update({k: 1.0 for k in ("modification", "domain", "structure_measured", "host_response",
                                           "phenotype", "place")})
                r = CA.cluster_all(nodes, views=chosen, weights=w, extras=extras, exclude=drop, labels={}, seed=seed,
                                   min_cover=0.0, expression=())
                part = r.partition
                m, per, largest = E15.score(part, labels, dev, fin)
                on = part[part >= 0]
                sizes = np.bincount(on)
                row = {"representation": rep, "setting": setting, "seed": seed, "mean_f1": m,
                       "largest": largest, "clusters": int(len(sizes)), "clustered": int(len(on)),
                       "tiny_share": float(sizes[sizes < 5].sum() / max(len(on), 1)),
                       "seconds": round(time.time() - t), **{f"f1:{k}": v for k, v in per.items()}}
                rng = np.random.default_rng(100 + seed)
                sh = permute(part, rng)
                for lab, y in plabels.items():
                    p, rc, f = pair_metrics(part, y, fin)
                    ps, rs, fs = pair_metrics(sh, y, fin)
                    row.update({f"{lab}:precision": p, f"{lab}:recall": rc, f"{lab}:f1": f,
                                f"{lab}:precision_shuffled": ps, f"{lab}:recall_shuffled": rs, f"{lab}:f1_shuffled": fs})
                shl = {}
                for i, (name, (y, kind)) in enumerate(labels.items()):
                    yy = y.copy()
                    ok = pd.notna(yy)
                    yy[ok] = np.random.default_rng(7000 + i + 31 * seed).permutation(yy[ok])
                    shl[name] = (yy, kind)
                row["mean_f1_shuffled_labels"] = E15.score(part, shl, dev, fin)[0]
                if setting == "RNA alone" and rep in ("a", "a2", "b", "c"):
                    f_, s_ = reps[rep]
                    row["study_top_share"], row["study_top_expected"] = study_dominance(
                        part, f_, s_, cond_study, pd.Index(ids))
                if rep == "d" and setting == "RNA alone":
                    f_, s_ = reps["b"]
                    row["study_top_share"], row["study_top_expected"] = study_dominance(
                        part, f_, s_, cond_study, pd.Index(ids))
                for cr in control_scores(part, sets, seed=seed):
                    ctrl_rows.append({"representation": rep, "setting": setting, "seed": seed, **cr})
                rows.append(row)
                pd.DataFrame(rows).to_parquet(path, index=False)
                pd.DataFrame(ctrl_rows).to_parquet(cpath, index=False)
                if rep in ("b", "d", "current") and setting == "all information" and seed == 0:
                    np.save(os.path.join(args.out, f"partition_{rep}_all.npy"), part)
                log(f"{rep:8s} {setting:16s} seed {seed}: F1 {m:.4f} (shuffled labels {row['mean_f1_shuffled_labels']:.4f})"
                    f" largest {largest:.3f} tiny {row['tiny_share']:.3f} clusters {len(sizes)} ({row['seconds']}s)")
    T = pd.DataFrame(rows)
    summ = T.groupby(["setting", "representation"]).mean(numeric_only=True)
    summ.to_csv(os.path.join(args.out, "summary.csv"))
    pd.DataFrame(ctrl_rows).groupby(["setting", "representation", "control"]).mean(numeric_only=True).to_csv(
        os.path.join(args.out, "controls_summary.csv"))
    print(summ[["mean_f1", "mean_f1_shuffled_labels", "largest", "tiny_share", "clusters"]].round(4).to_string())
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
