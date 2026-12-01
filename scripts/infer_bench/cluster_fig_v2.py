"""Computations behind the clustering paper figures, version 2 (Einar review, 2026-12-01).

Figure 1 "Normalised ParaScape data recover known biology", figure 2 "What each data type contributes,
and what is new", and a development figure. The strategy is the one chosen on development genes by
cluster_all_select.py (columns measured in >= 20 % of genes, untested kinds at 0.5, RNA-seq against
matched controls); columns circular for any benchmark label are left out, as in E15. Stages, each
written once and marked DONE so a rerun resumes (data in OUT/data):

  sets        coarse positive-control sets kept together over the size-matched null (final, seeds 0-2);
  leaveout    leave one data type out: F1 per label on untouched families, against leaving out the same
              number of random weighted columns (5 draws);
  heldout     clustering without the IP-MS / proximity / crosslink columns, then crosslink, IP-MS and
              BioID pairs kept together against the null;
  timesplit   compartments first reported in a paper from 2024 on, named from clusters called by
              compartments reported up to 2023;
  cellcycle   the cell-cycle axis (two leading components of the synchronised time course) regressed out
              of every column before clustering;
  newknowledge  clusters ranked by known-member enrichment and by uncharacterised members; candidates;
  runumap     run-level UMAPs before (log TPM of runs) and after (contrasts), and per-gene study R^2.

    PARASCAPE_CACHE=.../data-0.0.13.1-hostslots python scripts/infer_bench/cluster_fig_v2.py --out DIR [--stages a,b]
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
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

REL = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0"
NODES15 = f"{REL}/nodes.parquet"
RNA = f"{REL}/rnaseq"
SELECT = os.environ.get("PARASCAPE_SELECT", "/media/carruthers/mnt2/parascape/infer_bench/cluster_all_select_2026_11_30")
DECISIONS = os.environ.get("PARASCAPE_DECISIONS", f"{REL}/contrast_reference_decisions.tsv")
VALIDATE = "/media/carruthers/mnt2/parascape/infer_bench/cluster_all_2026_11_30"
LABELS_DIR = "/media/carruthers/mnt2/parascape/labels/interaction_2026_11_25"
STAGES = ("f1", "sets", "leaveout", "heldout", "timesplit", "cellcycle", "newknowledge", "runumap")
NEW_KINDS = ("modification", "domain", "structure_measured", "host_response", "phenotype", "place")
#: data types for leave-one-out, as (table views, table columns, extra views)
DATA_TYPES = {
    "RNA-seq": (("transcript",), (), ("rna_contrasts", "rna_centred")),
    "ribosome profiling": (("translation",), (), ()),
    "MS abundance": (("protein_abundance",), (), ()),
    "PTM": (("modification",), (), ()),
    "IP-MS / proximity": ((), ("n_ipms_partners", "n_proximity_partners", "n_host_targets"), ()),
    "crosslinks": ((), ("n_xlink_partners",), ()),
    "chromatin": (("chromatin",), (), ()),
    "fitness screens": (("fitness", "phenotype"), (), ()),
    "sequence / structure": (("sequence", "structure_computed", "structure_measured", "domain"), (),
                             ("esm", "secondary_structure", "3di")),
    "conservation": (("conservation",), (), ()),
}


class Ctx:
    """Everything the stages share: labels, split, the views and the chosen strategy."""

    def __init__(self, log):
        import e15_global_search as E15
        import e0_harness as H
        import e1_information as E1
        from parascape import cluster_all as CA
        from parascape import expression_views as EV
        self.E15, self.CA, self.EV, self.log = E15, CA, EV, log
        self.nodes13, self.views13, self.extra, self.labels, self.D, self.dev, self.fin, self.folds, _vn = E15.setup(False)
        _n, _v, _e, L = H.load()
        L.update(E1.added_labels(_n))
        self.nodes = pd.read_parquet(NODES15)
        self.ids = self.nodes["gene_id"].astype(str).to_numpy()
        self.drop = set()
        allviews = CA.feature_views(self.nodes, min_cover=0.0)
        for name in E15.LABELS:
            self.drop |= set(H.IM.exclusions(L[name][2], allviews))
        M, R = EV.load_runs(RNA, log=log)
        self.R = EV.qc(M, R)
        self.C, self.cond = EV.condition_means(M, self.R)
        self.gf = EV.gene_filter(self.C, self.cond)
        ctl = EV.control_columns(self.cond, EV._read(DECISIONS),
                                 EV._read(os.path.join(RNA, "sample_design.tsv")))
        self.reps = EV.representations(M, self.R, self.C, self.cond, self.gf.index[self.gf["keep"]], ctl)
        self.M = M
        self.cfg = json.load(open(os.path.join(SELECT, "final.json")))["chosen"]
        views = {"current": [], "b": ["rna_centred"], "c": ["rna_contrasts"], "d": ["rna_centred", "rna_contrasts"]}
        key = {"rna_centred": "b", "rna_contrasts": "c"}
        self.ev = {v: EV.as_view(*self.reps[key[v]], self.ids) for v in views[self.cfg["rna"]]}

    def weights(self):
        w = {k: self.cfg["new_kinds"] for k in NEW_KINDS}
        w["protein_abundance"] = self.cfg["protein"]
        w["transcript"] = 2.0 if self.cfg["rna"] == "current" else 0.0
        w.update({v: 2.0 for v in self.ev})
        return w

    def run(self, seed=0, drop_cols=(), extra_keep=None, nodes=None, ev=None, extra=None, read=False):
        """The chosen strategy. extra_keep: {extra view: boolean mask of kept features, or False}."""
        extras = dict(self.extra if extra is None else extra)
        extras.update(self.ev if ev is None else ev)
        for v, keep in (extra_keep or {}).items():
            if v not in extras:
                continue
            if keep is False or (hasattr(keep, "sum") and keep.sum() == 0):
                extras.pop(v)
                continue
            X = extras[v]
            A, scale, fill = self.CA._unpack(X)
            extras[v] = self.CA.ExtraView(A[:, keep], None if scale is None else np.asarray(scale)[keep], fill) \
                if fill or scale is not None else A[:, keep]
        return self.CA.cluster_all(self.nodes if nodes is None else nodes, weights=self.weights(), extras=extras,
                                   exclude=self.drop | set(drop_cols), min_cover=self.cfg["min_cover"],
                                   labels=None if read else {}, seed=seed, expression=())

    def final_parts(self):
        z = np.load(os.path.join(SELECT, "partitions.npz"), allow_pickle=True)
        key = json.dumps(self.cfg, sort_keys=True)
        return {int(k.rsplit("|", 1)[1]): z[k] for k in z.files if k.startswith(key + "|")}

    def used_columns(self):
        """[(view, column or feature index)] of every column with weight > 0 in the chosen strategy."""
        w = self.weights()
        views = self.CA.feature_views(self.nodes, self.drop, min_cover=self.cfg["min_cover"])
        out = [(v, c) for v, cols in views.items() if w.get(v, self.CA.default_weights([v])[v]) > 0 for c in cols]
        for v, X in {**self.extra, **self.ev}.items():
            if w.get(v, self.CA.default_weights([v])[v]) > 0:
                A, _s, _f = self.CA._unpack(X)
                out += [(v, j) for j in range(A.shape[1])]
        return out


# --------------------------------------------------------------------------------------------- sets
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


def coarse_sets(nodes) -> dict:
    """Coarse multi-member sets that must cluster together (annotation only, never features)."""
    prod = nodes["product"].astype(str).str.lower()
    niche = nodes["lopit_unified"].fillna("").astype(str)
    kegg = pd.read_csv(os.path.join(ROOT, "parascape", "data", "interaction_labels", "kegg_pathway_label.tsv"),
                       sep="\t").drop_duplicates("gene_id").set_index("gene_id")["label"]
    kegg = kegg.reindex(nodes["gene_id"].astype(str)).astype(str).to_numpy()
    ribo = prod.str.contains("ribosomal protein").to_numpy()
    sets = {"ribosome": (kegg == "Ribosome (tgo03010)") & ~niche.isin(["apicoplast", "mitochondrion"]).to_numpy(),
            "proteasome": kegg == "Proteasome (tgo03050)",
            "spliceosome": kegg == "Spliceosome (tgo03040)",
            "OXPHOS": kegg == "Oxidative phosphorylation (tgo00190)",
            "IMC": prod.str.contains(r"inner membrane complex|\bimc\d*\b|glideosome|gap4[05]|gap50", regex=True).to_numpy(),
            "rhoptry": prod.str.contains(r"rhoptry|\brop\d+|\bron\d+", regex=True).to_numpy(),
            "microneme": prod.str.contains(r"microneme|\bmic\d+", regex=True).to_numpy(),
            "dense granule": prod.str.contains(r"dense granule|\bgra\d+", regex=True).to_numpy(),
            "mito. ribosome": ribo & (niche == "mitochondrion").to_numpy()}
    out = {k: np.flatnonzero(v) for k, v in sets.items() if np.sum(v) >= 5}
    for comp in sorted(niche.unique()):
        if comp not in ("nan", "None", ""):
            m = np.flatnonzero(niche.to_numpy() == comp)
            if len(m) >= 5:
                out[f"LOPIT: {comp}"] = m
    # StarPath crosslink modules: Louvain communities of the crosslink graph, 4-40 genes
    import networkx as nx
    x = pd.read_parquet(f"{REL}/crosslink_models.parquet")
    pos = {g: i for i, g in enumerate(nodes["gene_id"].astype(str))}
    G = nx.Graph()
    G.add_edges_from((pos[a], pos[b]) for a, b in zip(x.gene_a, x.gene_b) if a in pos and b in pos and a != b)
    mods = [sorted(c) for c in nx.community.louvain_communities(G, seed=0) if 4 <= len(c) <= 40]
    for i, c in enumerate(sorted(mods, key=len, reverse=True)[:8]):
        out[f"XL-MS module {i + 1}"] = np.array(c)
    return out


def set_scores(part, sets, n_null=50, seed=0):
    rng = np.random.default_rng(seed)
    nulls = [permute(part, rng) for _ in range(n_null)]
    rows = []
    for name, idx in sets.items():
        real = kept_together(part, idx)
        nv = np.array([kept_together(p, idx) for p in nulls])
        mu = float(np.nanmean(nv))
        rows.append({"set": name, "genes": int(len(idx)), "kept": real, "null_mean": mu,
                     "enrichment": real / mu if mu > 0 else np.nan,
                     "null_lo": float(np.nanpercentile(nv, 2.5) / mu) if mu > 0 else np.nan,
                     "null_hi": float(np.nanpercentile(nv, 97.5) / mu) if mu > 0 else np.nan})
    return rows


def stage_sets(ctx, out):
    sets = coarse_sets(ctx.nodes)
    json.dump({k: [str(ctx.ids[i]) for i in v] for k, v in sets.items()}, open(os.path.join(out, "sets.json"), "w"))
    rows = []
    for seed, part in ctx.final_parts().items():
        rows += [{"seed": seed, **r} for r in set_scores(part, sets, seed=seed)]
    z = np.load(os.path.join(VALIDATE, "partitions.npz"), allow_pickle=True)
    for k in z.files:
        if k.startswith("E15 chosen|"):
            rows += [{"seed": int(k.rsplit("|", 1)[1]), "method": "E15", **r} for r in set_scores(z[k], sets)]
    T = pd.DataFrame(rows)
    T["method"] = T.get("method", pd.Series(index=T.index, dtype=object)).fillna("final")
    T.to_csv(os.path.join(out, "sets.csv"), index=False)


# --------------------------------------------------------------------------------------------- f1
def stage_f1(ctx, out):
    """Class recovery F1 per label on untouched families: final (3 seeds), E15 (3 seeds), shuffled labels."""
    rows = []
    for seed, part in ctx.final_parts().items():
        _m, per, _l = ctx.E15.score(part, ctx.labels, ctx.dev, ctx.fin)
        rows += [{"arm": "chosen", "seed": seed, "label": k, "f1": v} for k, v in per.items()]
        for b in range(2):
            sh = {}
            for i, (name, (y, kind)) in enumerate(ctx.labels.items()):
                yy = y.copy()
                ok = pd.notna(yy)
                yy[ok] = np.random.default_rng(9000 + 31 * b + i + 101 * seed).permutation(yy[ok])
                sh[name] = (yy, kind)
            _m, per, _l = ctx.E15.score(part, sh, ctx.dev, ctx.fin)
            rows += [{"arm": "shuffled", "seed": 10 * seed + b, "label": k, "f1": v} for k, v in per.items()]
    z = np.load(os.path.join(VALIDATE, "partitions.npz"), allow_pickle=True)
    for k in z.files:
        if k.startswith("E15 chosen|"):
            _m, per, _l = ctx.E15.score(z[k], ctx.labels, ctx.dev, ctx.fin)
            rows += [{"arm": "E15 chosen", "seed": int(k.rsplit("|", 1)[1]), "label": a, "f1": v} for a, v in per.items()]
    pd.DataFrame(rows).to_csv(os.path.join(out, "f1_validation_data.csv"), index=False)


# --------------------------------------------------------------------------------------------- leave out
def stage_leaveout(ctx, out):
    path = os.path.join(out, "leaveout.parquet")
    rows = pd.read_parquet(path).to_dict("records") if os.path.exists(path) else []
    done = {(r["arm"], r["draw"], r["seed"]) for r in rows}
    used = ctx.used_columns()
    views = ctx.CA.feature_views(ctx.nodes, ctx.drop, min_cover=ctx.cfg["min_cover"])
    w = ctx.weights()

    def columns_of(spec):
        tv, tc, xv = spec
        cols = [(v, c) for v in tv for c in views.get(v, []) if w.get(v, ctx.CA.default_weights([v])[v]) > 0]
        cols += [(v, c) for v, cs in views.items() for c in cs if c in tc]
        cols += [(v, j) for v, j in used if v in xv]
        return cols

    def score(arm, draw, seed, removed):
        drop_cols = {c for v, c in removed if not isinstance(c, (int, np.integer))}
        keep = {}
        for v, j in removed:
            if isinstance(j, (int, np.integer)):
                A, _s, _f = ctx.CA._unpack({**ctx.extra, **ctx.ev}[v])
                keep.setdefault(v, np.ones(A.shape[1], bool))[j] = False
        part = ctx.run(seed, drop_cols=drop_cols, extra_keep=keep).partition
        m, per, largest = ctx.E15.score(part, ctx.labels, ctx.dev, ctx.fin)
        rows.append({"arm": arm, "draw": draw, "seed": seed, "columns": len(removed), "mean_f1": m,
                     **{f"f1:{k}": v for k, v in per.items()}})
        pd.DataFrame(rows).to_parquet(path, index=False)
        ctx.log(f"leaveout {arm} draw {draw} seed {seed}: {len(removed)} columns, F1 {m:.4f}")
        return part

    for seed in (0, 1):
        if ("full", -1, seed) not in done:
            score("full", -1, seed, [])
    for name, spec in DATA_TYPES.items():
        cols = columns_of(spec)
        for seed in (0, 1):
            if (name, -1, seed) not in done:
                score(name, -1, seed, cols)
        for d in range(5):
            if (f"null:{name}", d, 0) in done or not cols:
                continue
            rng = np.random.default_rng(1000 + 17 * d + len(cols))
            pick = [used[i] for i in rng.choice(len(used), min(len(cols), len(used) - 1), replace=False)]
            score(f"null:{name}", d, 0, pick)
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "leaveout.csv"), index=False)
    pd.DataFrame([{"data type": n, "columns": len(columns_of(s)),
                   "weighted": int(any(w.get(v, 1) > 0 for v in s[0]) or bool(s[1]) or bool(s[2]))}
                  for n, s in DATA_TYPES.items()]).to_csv(os.path.join(out, "data_type_columns.csv"), index=False)


# --------------------------------------------------------------------------------------------- held-out pairs
def pair_index(ids, frame, a="gene_a", b="gene_b"):
    pos = {g: i for i, g in enumerate(ids)}
    P = np.array([(pos[x], pos[y]) for x, y in zip(frame[a], frame[b]) if x in pos and y in pos and x != y])
    return np.unique(np.sort(P, axis=1), axis=0)


def pair_recall(part, P):
    ok = (part[P[:, 0]] >= 0) & (part[P[:, 1]] >= 0)
    P = P[ok]
    return float(np.mean(part[P[:, 0]] == part[P[:, 1]])), len(P)


def stage_heldout(ctx, out):
    p = pd.read_parquet(f"{REL}/information_map/pairs.parquet")
    kind = p["reference"].str.extract(r"\((\w+);")[0]
    sets = {"crosslinks": pair_index(ctx.ids, pd.read_parquet(f"{REL}/crosslink_models.parquet")),
            "IP-MS": pair_index(ctx.ids, p[kind == "IPMS"]),
            "BioID": pair_index(ctx.ids, p[kind == "BioID"])}
    inter = ["n_ipms_partners", "n_proximity_partners", "n_host_targets", "n_xlink_partners", "n_pulldown_partners",
             "n_crosslink_partners"]
    rows = []
    rng = np.random.default_rng(3)
    for seed in range(3):
        for arm, part in (("final", ctx.final_parts()[seed]),
                          ("without interaction columns", ctx.run(seed, drop_cols=inter).partition)):
            for name, P in sets.items():
                r, n = pair_recall(part, P)
                null = np.mean([pair_recall(permute(part, rng), P)[0] for _ in range(30)])
                rows.append({"arm": arm, "seed": seed, "pairs": name, "n": n, "kept_pct": 100 * r,
                             "null_pct": 100 * null, "excess_points": 100 * (r - null), "ratio": r / null})
            ctx.log(f"heldout {arm} seed {seed}")
    pd.DataFrame(rows).to_csv(os.path.join(out, "heldout_pairs.csv"), index=False)


# --------------------------------------------------------------------------------------------- time split
def stage_timesplit(ctx, out, cutoff=2024):
    f = pd.read_parquet(f"{REL}/literature_affinage/literature_findings.parquet")
    f = f[(f["kind"] == "localisation") & f["compartment"].astype(str).str.len().gt(0)
          & ~f["compartment"].astype(str).str.contains(r"\|")]
    first = f.sort_values("year").drop_duplicates("gene_id")
    counts = first["compartment"].value_counts()
    first = first[first["compartment"].map(counts) >= 5]
    first = first.set_index("gene_id").reindex(ctx.ids)
    y = first["compartment"].astype(object).where(first["compartment"].notna(), None).to_numpy()
    yr = first["year"].to_numpy(float)
    train = np.nan_to_num(yr, nan=9999) < cutoff
    val = np.nan_to_num(yr, nan=0) >= cutoff
    from e11_optimize import recovery_f1
    rows = []
    for seed, part in ctx.final_parts().items():
        rows.append({"arm": "final", "seed": seed, "f1": recovery_f1(part, y, "categorical", train, val)[0]})
        for b in range(3):
            ys = y.copy()
            ok = pd.notna(ys)
            ys[ok] = np.random.default_rng(50 + b + 7 * seed).permutation(ys[ok])
            rows.append({"arm": "shuffled", "seed": seed * 10 + b,
                         "f1": recovery_f1(part, ys, "categorical", train, val)[0]})
    z = np.load(os.path.join(VALIDATE, "partitions.npz"), allow_pickle=True)
    for k in z.files:
        if k.startswith("E15 chosen|"):
            rows.append({"arm": "E15", "seed": int(k.rsplit("|", 1)[1]),
                         "f1": recovery_f1(z[k], y, "categorical", train, val)[0]})
    T = pd.DataFrame(rows)
    T["train_genes"], T["test_genes"], T["cutoff"] = int((train & pd.notna(y)).sum()), int((val & pd.notna(y)).sum()), cutoff
    T.to_csv(os.path.join(out, "timesplit.csv"), index=False)


# --------------------------------------------------------------------------------------------- cell cycle
def stage_cellcycle(ctx, out):
    cc = [c for c in ctx.nodes.columns if c.startswith("cellcycle19092_")]
    X = ctx.nodes[cc].to_numpy(float)
    ok = ~np.isnan(X).any(axis=1)
    from sklearn.decomposition import PCA
    Z = np.full((len(X), 2), np.nan)
    Xc = X[ok] - X[ok].mean(axis=0)
    Z[ok] = PCA(n_components=2, random_state=0).fit_transform(Xc / np.where(Xc.std(0) > 0, Xc.std(0), 1))

    def residual(A):
        A = np.array(A, float)
        out_ = A.copy()
        for j in range(A.shape[1]):
            m = ok & ~np.isnan(A[:, j])
            if m.sum() < 30:
                continue
            D_ = np.c_[np.ones(m.sum()), Z[m]]
            beta, *_ = np.linalg.lstsq(D_, A[m, j], rcond=None)
            out_[m, j] = A[m, j] - D_[:, 1:] @ beta[1:]
        return out_
    nodes = ctx.nodes.copy()
    views = ctx.CA.feature_views(nodes, ctx.drop, min_cover=ctx.cfg["min_cover"])
    cols = [c for cs in views.values() for c in cs]
    nodes[cols] = residual(nodes[cols].to_numpy(float))
    extra = {}
    for v, A in ctx.extra.items():
        extra[v] = residual(A)
    ev = {}
    for v, X in ctx.ev.items():
        A, scale, fill = ctx.CA._unpack(X)
        ev[v] = ctx.CA.ExtraView(residual(A).astype(np.float32), scale, fill)
    sets = coarse_sets(ctx.nodes)
    for ph in ("G1a", "G1b", "S", "M", "C"):
        m = np.flatnonzero(ctx.nodes["cellcycle_phase"].astype(str).to_numpy() == ph)
        if len(m) >= 5:
            sets[f"cell cycle {ph}"] = m
    rows, srows = [], []
    finals = ctx.final_parts()
    for seed in range(3):
        for arm, part in (("final", finals[seed]),
                          ("cell cycle removed", ctx.run(seed, nodes=nodes, extra=extra, ev=ev).partition)):
            m, per, _l = ctx.E15.score(part, ctx.labels, ctx.dev, ctx.fin)
            rows.append({"arm": arm, "seed": seed, "mean_f1": m, **{f"f1:{k}": v for k, v in per.items()}})
            srows += [{"arm": arm, "seed": seed, **r} for r in set_scores(part, sets, seed=seed)]
            ctx.log(f"cellcycle {arm} seed {seed}: F1 {m:.4f}")
    pd.DataFrame(rows).to_csv(os.path.join(out, "cellcycle_f1.csv"), index=False)
    pd.DataFrame(srows).to_csv(os.path.join(out, "cellcycle_sets.csv"), index=False)


# --------------------------------------------------------------------------------------------- new knowledge
UNCHARACTERISED = r"hypothetical|uncharacteri|unknown function|domain[- ]containing protein$"


def stage_newknowledge(ctx, out):
    res = ctx.run(0, read=True)
    import pickle
    pickle.dump(res, open(os.path.join(out, "final_seed0.pkl"), "wb"))
    nodes, CA = ctx.nodes, ctx.CA
    part = res.partition
    prod = nodes["product"].astype(str)
    lit = pd.to_numeric(nodes.get("lit_n_papers", pd.Series(0, index=nodes.index)), errors="coerce").fillna(0)
    unchar = prod.str.lower().str.contains(UNCHARACTERISED, regex=True).to_numpy() & (lit.to_numpy() == 0)
    labels = CA.known_labels(nodes)
    e = res.enrichment[res.enrichment["fold_vs_shuffled"] >= CA.KNOWN_FOR_MIN]
    rows = []
    for c in np.unique(part[part >= 0]):
        mem = np.flatnonzero(part == c)
        g = e[e["cluster"] == c]
        if not len(g):
            continue
        top = g.sort_values("q").iloc[0]
        y = labels[top["label"]]
        known = mem[np.asarray([str(v) == str(top["class"]) for v in y[mem]])]
        rows.append({"cluster": int(c), "genes": len(mem), "label": top["label"], "class": top["class"],
                     "known": len(known), "fold_vs_shuffled": float(top["fold_vs_shuffled"]), "q": float(top["q"]),
                     "uncharacterised": int(unchar[mem].sum()),
                     "cohesion": float(res.table.set_index("cluster").loc[c, "cohesion"])})
    T = pd.DataFrame(rows)
    T["other"] = T["genes"] - T["known"] - T["uncharacterised"]
    eligible = (T["known"] >= 3) & (T["uncharacterised"] >= 2)
    T["rank_enrichment"] = T["fold_vs_shuffled"].rank(ascending=False)
    T["rank_unknown"] = T["uncharacterised"].rank(ascending=False)
    T["score"] = np.where(eligible, T["rank_enrichment"] + T["rank_unknown"], np.inf)
    T = T.sort_values(["score", "fold_vs_shuffled"]).reset_index(drop=True)
    T["rank"] = np.where(np.isfinite(T["score"]), np.arange(1, len(T) + 1), np.nan)
    T.to_csv(os.path.join(out, "clusters_ranked.csv"), index=False)
    top = T[np.isfinite(T["score"])].head(10)
    genes = [g for c in top["cluster"] for g in np.flatnonzero((part == c) & unchar)]
    ev = CA.gene_evidence(res, genes)
    ev = ev[ev["toward_cluster"] >= 0.3].assign(s=lambda d: d["toward_cluster"] * d["cluster_vs_random"])
    best = {g: "; ".join(f"{CA.VIEW_NAMES.get(v, v)} ({t:.2f})" for v, t in zip(d["view"].head(4), d["toward_cluster"].head(4)))
            for g, d in ev.sort_values("s", ascending=False).groupby("gene")}
    niche = nodes["lopit_unified"].fillna("").astype(str)
    U = pd.DataFrame([{"cluster": int(part[g]), "cluster_label": top.set_index("cluster").loc[part[g], "class"],
                       "gene_id": ctx.ids[g], "product": prod.iloc[g], "confidence": round(float(res.confidence[g]), 3),
                       "pulled_toward_cluster_by": best.get(g, ""), "hyperLOPIT": niche.iloc[g]} for g in genes])
    U = U.sort_values(["cluster", "confidence"], ascending=[True, False])
    U.to_csv(os.path.join(out, "uncharacterised_candidates.csv"), index=False)
    res.table.to_csv(os.path.join(out, "final_cluster_table.csv"), index=False)
    res.enrichment.to_csv(os.path.join(out, "final_enrichment.csv"), index=False)


# --------------------------------------------------------------------------------------------- run-level UMAP
def stage_runumap(ctx, out):
    import umap
    from sklearn.decomposition import PCA
    R = ctx.R[ctx.R["pass"]]
    keep = ctx.gf.index[ctx.gf["keep"]]
    X = ctx.M.loc[keep, R.index].to_numpy(float).T
    X = X - X.mean(axis=0)
    P = PCA(n_components=30, random_state=0).fit_transform(X)
    U = umap.UMAP(n_neighbors=15, min_dist=0.2, random_state=0).fit_transform(P)
    pd.DataFrame({"column": R.index, "study": R["study"].to_numpy(), "u1": U[:, 0], "u2": U[:, 1],
                  "stage": "runs, log TPM"}).to_csv(os.path.join(out, "runumap_before.csv"), index=False)
    F, _s = ctx.reps["c"]
    Y = np.nan_to_num(F.to_numpy(float)).T
    P2 = PCA(n_components=min(30, Y.shape[0] - 1), random_state=0).fit_transform(Y - Y.mean(axis=0))
    U2 = umap.UMAP(n_neighbors=min(15, Y.shape[0] - 1), min_dist=0.2, random_state=0).fit_transform(P2)
    st = ctx.cond.loc[F.columns, "study"].to_numpy()
    pd.DataFrame({"column": F.columns, "study": st, "u1": U2[:, 0], "u2": U2[:, 1],
                  "stage": "contrasts"}).to_csv(os.path.join(out, "runumap_after.csv"), index=False)

    def r2(frame, study):
        A = frame.to_numpy(float)
        mu = np.nanmean(A, axis=1, keepdims=True)
        tot = np.nansum((A - mu) ** 2, axis=1)
        btw = np.zeros(len(A))
        for s in np.unique(study):
            m = study == s
            sub = A[:, m]
            n = (~np.isnan(sub)).sum(axis=1)
            btw += n * (np.nan_to_num(np.nanmean(sub, axis=1)) - mu[:, 0]) ** 2
        return btw / np.where(tot > 0, tot, np.nan)
    rows = pd.DataFrame({"gene_id": keep,
                         "raw_runs": r2(ctx.M.loc[keep, R.index], R["study"].to_numpy()),
                         "conditions": r2(ctx.C.loc[keep], ctx.cond["study"].to_numpy()),
                         "centred": r2(ctx.reps["b"][0].reindex(keep), ctx.cond.loc[ctx.reps["b"][0].columns, "study"].to_numpy()),
                         "contrasts": r2(F.reindex(keep), st)})
    rows.to_csv(os.path.join(out, "study_r2.csv"), index=False)
    # Pairs of contrast columns from one study against pairs from different studies: are contrasts
    # alike because they share a study (a batch) or because they share a perturbation?
    Cc = np.corrcoef(np.nan_to_num(F.to_numpy(float)).T)
    iu = np.triu_indices(len(st), 1)
    same = st[iu[0]] == st[iu[1]]
    pd.DataFrame({"same_study": same, "r": Cc[iu]}).to_csv(os.path.join(out, "contrast_pair_r.csv"), index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default=",".join(STAGES))
    args = ap.parse_args(argv)
    data = os.path.join(args.out, "data")
    os.makedirs(data, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    stages = [s for s in args.stages.split(",") if s]
    unknown = set(stages) - set(STAGES)
    if unknown:
        raise SystemExit(f"unknown stages: {', '.join(sorted(unknown))}")
    todo = [s for s in stages if not os.path.exists(os.path.join(data, f"{s}.DONE"))]
    if not todo:
        log("all stages done")
        return 0
    ctx = Ctx(log)
    for s in todo:
        log(f"stage {s}")
        globals()[f"stage_{s}"](ctx, data)
        open(os.path.join(data, f"{s}.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
        log(f"stage {s} done")
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
