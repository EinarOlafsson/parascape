"""Module rewiring between conditions: strain types, life stages and organisms (paper figure 5; Einar, 2026-12-02).

The question: which co-expression modules change between Toxoplasma strain types (I, II, III), between life
stages (tachyzoite, bradyzoite, merozoite) and between Toxoplasma and Plasmodium falciparum?

Co-expression per condition
    The RNA-seq condition means of the snapshot (`expression_views`: QC, replicate runs collapsed) are split by
    condition (`confounders` annotation: strain type, life stage). Within a condition, each study's columns are
    z-scored per gene (the "centred within study" representation, `expression_views`), so only within-study
    variation counts, and each study is weighted 1/sqrt(its columns). A study counts in a condition when it has
    at least two columns there. Gene-gene co-expression is the Pearson correlation over those columns. The gene
    universe is fixed once per comparison and is the same in both conditions (memory: a downstream choice must
    not change the universe).

Equal study numbers
    Each replicate draws the same number of studies (n, the smaller condition's count unless set) from each
    condition, so a condition with more studies does not look more coherent.

Rewiring, per gene and per gene set
    * conservation of a gene: Pearson correlation between its co-expression row in condition A and in B
      (co-expression conservation, Stuart et al. 2003; Crow and Gillis); rewiring is its loss;
    * density of a set (a control complex or a ParaScape module): mean within-set correlation in A and in B
      (WGCNA module preservation, Langfelder et al. 2011);
    * kept together: share of the set's gene pairs in one cluster of each condition's own clustering
      (`known_sets.kept_together`; clustering `cluster_all.consensus_partition`, the package default);
    * agreement of the two clusterings: adjusted mutual information.

Null (study labels permuted)
    The 2n drawn studies are pooled and split at random into two groups of n, and every statistic is recomputed.
    This is the rewiring expected from study-to-study noise alone at this number of studies; every observed value
    is read against it (z score, empirical p, Benjamini-Hochberg q).

Controls
    STABLE: housekeeping complexes (cytoplasmic ribosome, proteasome, CCT chaperonin) should keep their
    co-expression; EXPECTED-TO-CHANGE: bradyzoite markers (BAG1, LDH2, ENO1, SRS9, BSR4 ...) and the SRS family
    between tachyzoites and bradyzoites.

Everything is resumable: each replicate is one .npz in the comparison folder; summarise() reads them.
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

#: literature bradyzoite markers (ToxoDB gene names): BAG1, LDH2, ENO1, SRS9, BSR4, SAG2C, SAG2D, MCP4, BPK1,
#: CST1, CST10, BRP1, AP2IX-9
BRADYZOITE_MARKERS = {
    "TGME49_259020": "BAG1", "TGME49_291040": "LDH2", "TGME49_268860": "ENO1", "TGME49_320190": "SRS9",
    "TGME49_320180": "BSR4", "TGME49_207160": "SAG2C", "TGME49_207150": "SAG2D", "TGME49_208730": "MCP4",
    "TGME49_253330": "BPK1", "TGME49_264660": "CST1", "TGME49_312330": "CST10", "TGME49_314250": "BRP1",
    "TGME49_306620": "AP2IX-9",
}
STABLE = ("cytoplasmic ribosome", "proteasome", "CCT chaperonin")
CHANGING = ("bradyzoite markers", "SRS family")
MIN_COLUMNS = 2          # columns a study needs inside one condition to be centred there
MIN_STUDIES = 3          # conditions with fewer studies are reported, not compared


# ============================================================================================ inputs
def condition_table(snapshot: str, runs_annotation: pd.DataFrame, reference: str | None = None,
                    gene_prefix: str | None = None, log=None) -> tuple:
    """(condition means genes x columns, condition table with study / strain_type / life_stage, gene filter).

    `runs_annotation`: the `confounders.annotate_snapshot` run table (index run); None for a snapshot without one
    (Plasmodium). `reference`: the quantification build (default the Toxoplasma competitive build)."""
    from . import confounders as CF
    from . import expression_views as EV
    M, R = EV.load_runs(snapshot, log=log, reference=reference or EV.REFERENCE)
    if gene_prefix:
        M = M.loc[M.index.astype(str).str.startswith(gene_prefix)]
    R = EV.qc(M, R)
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond)
    if runs_annotation is not None:
        ann = CF.condition_annotation(runs_annotation, R, cond)
        cond = cond.join(ann.drop(columns=["study"], errors="ignore"))
    return C, cond, gf


def condition_groups(cond: pd.DataFrame, mask, min_columns: int = MIN_COLUMNS) -> dict:
    """{study: [columns]} of the condition `mask` (boolean over cond rows); studies with < min_columns left out."""
    sub = cond[np.asarray(mask, bool)]
    out = {}
    for s, g in sub.groupby("study"):
        if len(g) >= min_columns:
            out[str(s)] = list(g.index)
    return out


def orthologue_pairs(tg_nodes: pd.DataFrame, pf_nodes: pd.DataFrame) -> pd.DataFrame:
    """1:1 orthologues (an orthogroup with exactly one gene in each organism): columns tg, pf."""
    a = tg_nodes[["gene_id", "orthogroup"]].dropna()
    b = pf_nodes[["gene_id", "orthogroup"]].dropna()
    a = a[a["orthogroup"].map(a["orthogroup"].value_counts()) == 1]
    b = b[b["orthogroup"].map(b["orthogroup"].value_counts()) == 1]
    j = a.merge(b, on="orthogroup", suffixes=("_tg", "_pf"))
    return pd.DataFrame({"tg": j["gene_id_tg"].astype(str).to_numpy(), "pf": j["gene_id_pf"].astype(str).to_numpy()})


def control_sets(nodes: pd.DataFrame, genes) -> dict:
    """{name: gene ids within `genes`} for the stable and the expected-to-change controls (sets with >= 3 genes)."""
    from . import known_sets as KS
    genes = pd.Index(pd.Index(genes).astype(str))
    pos = KS.positive_controls(nodes.reset_index(drop=True))
    ids = nodes["gene_id"].astype(str).to_numpy()
    prod = nodes["product"].astype(str)
    sets = {k: ids[v] for k, v in pos.items() if k in ("cytoplasmic ribosome", "proteasome")}
    sets["CCT chaperonin"] = ids[prod.str.contains(r"t[- ]complex protein|t complex chaperonin|tcp-1|cct chaperonin", case=False,
                                                         regex=True).to_numpy()]
    sets["bradyzoite markers"] = np.array(list(BRADYZOITE_MARKERS))
    sets["SRS family"] = ids[prod.str.contains(r"SAG-related sequence|\bSRS\d", regex=True).to_numpy()]
    out = {}
    for k, v in sets.items():
        v = [g for g in v if g in genes]
        if len(v) >= 3:
            out[k] = np.array(sorted(set(v)))
    return out


# ============================================================================================ co-expression
def centred_profile(C: pd.DataFrame, groups: dict, genes) -> np.ndarray:
    """genes x columns (float32): each study's columns z-scored per gene, scaled 1/sqrt(columns); NaN -> 0."""
    X = C.reindex(pd.Index(genes)).to_numpy(np.float64) if not isinstance(C, np.ndarray) else C
    blocks = []
    col_index = {c: i for i, c in enumerate(C.columns)} if not isinstance(C, np.ndarray) else None
    for _s, cols in groups.items():
        idx = [col_index[c] for c in cols] if col_index is not None else cols
        B = X[:, idx]
        mu = np.nanmean(B, axis=1, keepdims=True)
        sd = np.nanstd(B, axis=1, ddof=1, keepdims=True)
        with np.errstate(invalid="ignore", divide="ignore"):
            Z = (B - mu) / np.where(sd > 0, sd, np.nan)
        blocks.append(np.nan_to_num(Z, nan=0.0) / np.sqrt(len(idx)))
    return np.concatenate(blocks, axis=1).astype(np.float32)


def coexpression(Z: np.ndarray) -> np.ndarray:
    """Gene x gene Pearson correlation over the columns of a centred profile (float32; genes with no variation 0).
    Rows of a centred profile have mean 0 within every study, so the cosine of rows is the correlation."""
    Z = Z - Z.mean(axis=1, keepdims=True)
    n = np.linalg.norm(Z, axis=1, keepdims=True)
    U = np.divide(Z, n, out=np.zeros_like(Z), where=n > 0)
    return (U @ U.T).astype(np.float32)


def conservation(RA: np.ndarray, RB: np.ndarray, chunk: int = 1024) -> np.ndarray:
    """Per gene: Pearson correlation of its co-expression with all other genes in A and in B (self left out).
    NaN for a gene without variation in either condition. Computed in row chunks (float64 within a chunk)."""
    n = RA.shape[0]
    m = n - 1
    r = np.full(n, np.nan)
    for s in range(0, n, chunk):
        e = min(n, s + chunk)
        A = RA[s:e].astype(np.float64)
        B = RB[s:e].astype(np.float64)
        k = np.arange(e - s)
        A[k, s + k] = 0.0
        B[k, s + k] = 0.0
        sa, sb = A.sum(axis=1) / m, B.sum(axis=1) / m
        cov = np.einsum("ij,ij->i", A, B) - m * sa * sb
        va = np.einsum("ij,ij->i", A, A) - m * sa * sa
        vb = np.einsum("ij,ij->i", B, B) - m * sb * sb
        with np.errstate(invalid="ignore", divide="ignore"):
            rr = cov / np.sqrt(va * vb)
        rr[(va <= 1e-12) | (vb <= 1e-12)] = np.nan
        r[s:e] = rr
    return r


def set_density(R: np.ndarray, sets: list) -> np.ndarray:
    """Mean within-set correlation (pairs of distinct genes) for each set of row indices."""
    out = np.full(len(sets), np.nan)
    for i, idx in enumerate(sets):
        idx = np.asarray(idx, int)
        if len(idx) < 2:
            continue
        S = R[np.ix_(idx, idx)].astype(np.float64)
        out[i] = (S.sum() - np.trace(S)) / (len(idx) * (len(idx) - 1))
    return out


def module_affinity(R: np.ndarray, part: np.ndarray) -> np.ndarray:
    """genes x modules: mean correlation of each gene with the members of each module (itself left out);
    genes with part < 0 belong to no module. Modules are 0..K-1."""
    part = np.asarray(part)
    K = int(part.max()) + 1 if (part >= 0).any() else 0
    H = np.zeros((len(part), K), np.float32)
    on = part >= 0
    H[np.flatnonzero(on), part[on]] = 1.0
    S = R @ H
    cnt = H.sum(axis=0)[None, :] - H                 # members other than the gene itself
    S = S - H * np.diag(R)[:, None]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(cnt > 0, S / cnt, np.nan).astype(np.float32)


def cluster_profile(Z: np.ndarray, consensus: int = 3, seed: int = 0, resolution: float | None = None) -> np.ndarray:
    """The package default clustering (`cluster_all.consensus_partition`: cosine kNN graph, Leiden-CPM) of a
    centred profile; genes without variation are -1."""
    from . import cluster_all as CA
    part = np.full(len(Z), -1, int)
    ok = np.linalg.norm(Z, axis=1) > 0
    p, _conf, _coh = CA.consensus_partition(Z[ok], consensus=consensus, seed=seed, resolution=resolution)
    part[ok] = p
    return part


#: the Leiden-CPM resolutions tried (cluster_search.RES_CPM) and the largest-cluster cap (cluster_search.MAX_LARGEST)
RESOLUTIONS = (0.005, 0.01, 0.02, 0.05, 0.1, 0.2)
MAX_LARGEST = 0.10


def choose_resolution(profiles, resolutions=RESOLUTIONS, max_largest: float = MAX_LARGEST, consensus: int = 1,
                      seed: int = 0) -> tuple:
    """The smallest Leiden-CPM resolution at which no profile's largest cluster exceeds `max_largest` of its genes
    (the E24 rule of the package default, applied per comparison: the package default 0.005 was tuned on all data
    and gives giant clusters on small gene sets). Returns (resolution, table of the tries)."""
    rows = []
    for r in resolutions:
        shares = []
        for Z in profiles:
            p = cluster_profile(Z, consensus, seed, resolution=r)
            p = p[p >= 0]
            shares.append(float(np.bincount(p).max() / len(p)))
        rows.append({"resolution": r, "largest_share": max(shares)})
        if max(shares) <= max_largest:
            return r, pd.DataFrame(rows)
    return resolutions[-1], pd.DataFrame(rows)


def ami(a: np.ndarray, b: np.ndarray) -> float:
    """Adjusted mutual information of two partitions over the genes clustered in both."""
    from sklearn.metrics import adjusted_mutual_info_score
    m = (np.asarray(a) >= 0) & (np.asarray(b) >= 0)
    return float(adjusted_mutual_info_score(np.asarray(a)[m], np.asarray(b)[m]))


# ============================================================================================ replicates
def draw(groups_a: dict, groups_b: dict, n: int, rng, permute: bool) -> tuple:
    """n study blocks from each condition; permute=True pools the 2n blocks and splits them at random (null)."""
    ka = list(rng.choice(sorted(groups_a), size=n, replace=False))
    kb = list(rng.choice(sorted(groups_b), size=n, replace=False))
    blocks = [("A", k) for k in ka] + [("B", k) for k in kb]
    if permute:
        order = rng.permutation(len(blocks))
        blocks = [blocks[i] for i in order]
    ga = {f"{c}:{k}": (groups_a if c == "A" else groups_b)[k] for c, k in blocks[:n]}
    gb = {f"{c}:{k}": (groups_a if c == "A" else groups_b)[k] for c, k in blocks[n:]}
    return ga, gb


def replicate(X: np.ndarray, col_index: dict, ga: dict, gb: dict, sets: list, module_part: np.ndarray,
              cluster: bool = True, consensus: int = 3, seed: int = 0, resolution: float | None = None) -> dict:
    """Every rewiring statistic for one draw: X genes x all columns (universe rows), ga / gb {block: columns}."""
    ZA = centred_profile(X, {k: [col_index[c] for c in v] for k, v in ga.items()}, None)
    ZB = centred_profile(X, {k: [col_index[c] for c in v] for k, v in gb.items()}, None)
    RA, RB = coexpression(ZA), coexpression(ZB)
    out = {"conservation": conservation(RA, RB).astype(np.float32),
           "density_a": set_density(RA, sets), "density_b": set_density(RB, sets),
           "affinity_a": module_affinity(RA, module_part).astype(np.float16),
           "affinity_b": module_affinity(RB, module_part).astype(np.float16)}
    del RA, RB
    if cluster:
        from . import known_sets as KS
        pa = cluster_profile(ZA, consensus, seed, resolution)
        pb = cluster_profile(ZB, consensus, seed, resolution)
        out.update({"part_a": pa.astype(np.int32), "part_b": pb.astype(np.int32), "ami": np.array([ami(pa, pb)]),
                    "kept_a": np.array([KS.kept_together(pa, s) for s in sets]),
                    "kept_b": np.array([KS.kept_together(pb, s) for s in sets])})
    return out


def _sets_rows(genes: pd.Index, named: dict, module_part: np.ndarray) -> tuple:
    names, rows = [], []
    for k, v in named.items():
        idx = genes.get_indexer(pd.Index(v).astype(str))
        idx = idx[idx >= 0]
        if len(idx) >= 3:
            names.append(("control", k))
            rows.append(idx)
    for m in np.unique(module_part[module_part >= 0]):
        idx = np.flatnonzero(module_part == m)
        if len(idx) >= 5:
            names.append(("module", int(m)))
            rows.append(idx)
    return names, rows


def run_comparison(out_dir: str, C: pd.DataFrame, groups_a: dict, groups_b: dict, genes, controls: dict,
                   modules: pd.Series, n: int | None = None, subsamples: int = 20, permutations: int = 100,
                   seed: int = 0, consensus: int = 3, jobs: int = 1, cluster: bool = True, log=None) -> dict:
    """Observed draws and permuted draws of one comparison, one .npz per replicate (resumable), plus meta.json.

    `modules`: ParaScape module per gene id (reference modules, -1 none). Returns the meta dict."""
    log = log or (lambda *_a: None)
    os.makedirs(out_dir, exist_ok=True)
    genes = pd.Index(pd.Index(genes).astype(str))
    n = int(n or min(len(groups_a), len(groups_b)))
    if n < 1 or n > min(len(groups_a), len(groups_b)):
        raise ValueError(f"n={n} studies per condition, have {len(groups_a)} and {len(groups_b)}")
    module_part = modules.reindex(genes).fillna(-1).astype(int).to_numpy()
    names, rows = _sets_rows(genes, controls, module_part)
    cols = sorted({c for g in (groups_a, groups_b) for v in g.values() for c in v})
    X = C.reindex(index=genes, columns=cols).to_numpy(np.float64)
    col_index = {c: i for i, c in enumerate(cols)}
    resolution, tries = None, None
    if cluster:
        res_path = os.path.join(out_dir, "resolution.json")
        if os.path.exists(res_path):
            resolution = json.load(open(res_path))["resolution"]
        else:
            full = [centred_profile(X, {k: [col_index[c] for c in v] for k, v in g.items()}, None)
                    for g in (groups_a, groups_b)]
            resolution, tries = choose_resolution(full)
            json.dump({"resolution": resolution, "tries": tries.to_dict("records")}, open(res_path, "w"))
            log(f"{os.path.basename(out_dir)}: Leiden-CPM resolution {resolution}")
    meta = {"genes": list(genes), "resolution": resolution, "sets": [[a, b] for a, b in names], "set_rows": [list(map(int, r)) for r in rows],
            "n": n, "studies_a": len(groups_a), "studies_b": len(groups_b), "subsamples": subsamples,
            "permutations": permutations, "seed": seed, "consensus": consensus, "cluster": cluster,
            "groups_a": groups_a, "groups_b": groups_b}
    json.dump(meta, open(os.path.join(out_dir, "meta.json"), "w"))
    tasks = [("obs", i) for i in range(subsamples)] + [("null", i) for i in range(permutations)]

    def one(kind, i):
        path = os.path.join(out_dir, f"{kind}_{i:04d}.npz")
        if os.path.exists(path):
            return path
        rng = np.random.default_rng([seed, 0 if kind == "obs" else 1, i])
        ga, gb = draw(groups_a, groups_b, n, rng, permute=(kind == "null"))
        res = replicate(X, col_index, ga, gb, rows, module_part, cluster=cluster, consensus=consensus,
                        resolution=resolution,
                        seed=seed + i)
        tmp = path + ".tmp.npz"
        np.savez_compressed(tmp, **res, blocks_a=np.array(sorted(ga)), blocks_b=np.array(sorted(gb)))
        os.replace(tmp, path)
        return path

    try:                                     # parallel draws when joblib is there (optional), else one by one
        from joblib import Parallel, delayed
    except ImportError:
        jobs = 1
    if jobs > 1:
        Parallel(n_jobs=jobs, backend="loky")(delayed(one)(k, i) for k, i in tasks)
    else:
        for j, (k, i) in enumerate(tasks):
            one(k, i)
            if j % 10 == 0:
                log(f"{os.path.basename(out_dir)}: {j + 1}/{len(tasks)}")
    open(os.path.join(out_dir, "DONE"), "w").write("done\n")
    return meta


# ============================================================================================ summaries
def bh(p) -> np.ndarray:
    """Benjamini-Hochberg q values (NaN kept)."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        v = p[ok]
        o = np.argsort(v)
        r = v[o] * len(v) / np.arange(1, len(v) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty_like(v)
        out[o] = np.minimum(r, 1.0)
        q[ok] = out
    return q


def _load(out_dir: str, kind: str) -> list:
    files = sorted(f for f in os.listdir(out_dir) if f.startswith(kind + "_") and f.endswith(".npz")
                   and ".tmp" not in f)
    return [dict(np.load(os.path.join(out_dir, f))) for f in files]


def _emp_p(obs: float, null: np.ndarray, greater: bool) -> float:
    null = null[np.isfinite(null)]
    if not np.isfinite(obs) or not len(null):
        return np.nan
    k = (null >= obs).sum() if greater else (null <= obs).sum()
    return float((k + 1) / (len(null) + 1))


def summarise(out_dir: str) -> dict:
    """Tables of one comparison: per set (controls and modules), per gene, and the clustering agreement.

    Per set: density in A and B (observed means over draws), |density change| and its null, mean conservation of
    the members and its null, kept together in each condition's clustering, z = (observed - null mean) / null SD
    for the density change (larger = rewired) and for conservation (lower = rewired, sign flipped so that larger
    = rewired), empirical one-sided p and BH q over modules, and p_norm / q_norm (one-sided normal from the
    conservation z; the empirical p cannot go below 1 / (permutations + 1)). Per gene: conservation, null mean /
    SD, rewiring z, p, q, p_norm, q_norm, and the module it is most co-expressed with in each condition."""
    meta = json.load(open(os.path.join(out_dir, "meta.json")))
    obs, null = _load(out_dir, "obs"), _load(out_dir, "null")
    genes = pd.Index(meta["genes"])
    names = [tuple(x) for x in meta["sets"]]
    rows = [np.asarray(r, int) for r in meta["set_rows"]]

    def stack(L, key):
        return np.stack([d[key].astype(np.float64) for d in L]) if L and key in L[0] else None

    cO, cN = stack(obs, "conservation"), stack(null, "conservation")
    dO = stack(obs, "density_a") - stack(obs, "density_b")
    dN = stack(null, "density_a") - stack(null, "density_b")
    out_rows = []
    for j, ((kind, name), idx) in enumerate(zip(names, rows)):
        mc_o = np.nanmean(cO[:, idx], axis=1)            # per draw: members' mean conservation
        mc_n = np.nanmean(cN[:, idx], axis=1)
        dchg_o, dchg_n = np.abs(dO[:, j]), np.abs(dN[:, j])
        r = {"kind": kind, "set": name, "genes": int(len(idx)),
             "density_a": float(np.nanmean(stack(obs, "density_a")[:, j])),
             "density_b": float(np.nanmean(stack(obs, "density_b")[:, j])),
             "density_change": float(np.nanmean(dO[:, j])),
             "abs_density_change": float(np.nanmean(dchg_o)),
             "abs_density_change_null": float(np.nanmean(dchg_n)),
             "abs_density_change_null_sd": float(np.nanstd(dchg_n, ddof=1)),
             "conservation": float(np.nanmean(mc_o)), "conservation_null": float(np.nanmean(mc_n)),
             "conservation_null_sd": float(np.nanstd(mc_n, ddof=1))}
        r["z_density"] = (r["abs_density_change"] - r["abs_density_change_null"]) / r["abs_density_change_null_sd"]
        # signed change of within-set co-expression, B - A, against the same difference under shuffled studies
        dn = -dN[:, j]
        r["density_change_b_minus_a"] = float(np.nanmean(-dO[:, j]))
        r["density_change_null"] = float(np.nanmean(dn))
        r["density_change_null_sd"] = float(np.nanstd(dn, ddof=1))
        r["z_density_change"] = (r["density_change_b_minus_a"] - r["density_change_null"]) / r["density_change_null_sd"]
        r["z_conservation"] = (r["conservation_null"] - r["conservation"]) / r["conservation_null_sd"]
        r["p_density"] = _emp_p(r["abs_density_change"], dchg_n, greater=True)
        r["p_conservation"] = _emp_p(r["conservation"], mc_n, greater=False)
        if "kept_a" in obs[0]:
            ka, kb = stack(obs, "kept_a")[:, j], stack(obs, "kept_b")[:, j]
            kn = np.abs(stack(null, "kept_a")[:, j] - stack(null, "kept_b")[:, j])
            r.update({"kept_a": float(np.nanmean(ka)), "kept_b": float(np.nanmean(kb)),
                      "abs_kept_change": float(np.nanmean(np.abs(ka - kb))),
                      "abs_kept_change_null": float(np.nanmean(kn))})
        out_rows.append(r)
    S = pd.DataFrame(out_rows)
    from scipy.stats import norm
    S["p_norm"] = norm.sf(S["z_conservation"])          # one-sided, from the null mean and SD
    S["p_norm_density"] = 2 * norm.sf(np.abs(S["z_density_change"]))     # two-sided
    mod = S["kind"] == "module"
    for c in ("p_density", "p_conservation", "p_norm", "p_norm_density"):
        S["q" + c[1:]] = np.nan
        S.loc[mod, "q" + c[1:]] = bh(S.loc[mod, c])
    # per gene
    g_obs = np.nanmean(cO, axis=0)
    g_mu, g_sd = np.nanmean(cN, axis=0), np.nanstd(cN, axis=0, ddof=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        gz = (g_mu - g_obs) / g_sd
    gp = np.array([_emp_p(o, cN[:, i], greater=False) for i, o in enumerate(g_obs)])
    aA = np.nanmean(np.stack([d["affinity_a"].astype(np.float32) for d in obs]), axis=0)
    aB = np.nanmean(np.stack([d["affinity_b"].astype(np.float32) for d in obs]), axis=0)

    def best(a):
        b = np.full(len(a), -1)
        ok = np.isfinite(a).any(axis=1)
        b[ok] = np.nanargmax(a[ok], axis=1)
        return b
    gpn = norm.sf(gz)
    G = pd.DataFrame({"gene_id": genes, "conservation": g_obs, "conservation_null": g_mu,
                      "conservation_null_sd": g_sd, "z_rewiring": gz, "p": gp, "q": bh(gp),
                      "p_norm": gpn, "q_norm": bh(gpn),
                      "best_module_a": best(aA), "best_module_b": best(aB)})
    A = pd.DataFrame({"ami_observed": [float(np.nanmean(stack(obs, "ami")))] if "ami" in obs[0] else [np.nan],
                      "ami_null": [float(np.nanmean(stack(null, "ami")))] if "ami" in null[0] else [np.nan]})
    if "ami" in obs[0]:
        A["ami_null_sd"] = float(np.nanstd(stack(null, "ami"), ddof=1))
        A["p"] = _emp_p(float(np.nanmean(stack(obs, "ami"))), stack(null, "ami")[:, 0], greater=False)
    draws = {"ami_obs": stack(obs, "ami"), "ami_null": stack(null, "ami")}
    return {"sets": S, "genes": G, "agreement": A, "meta": meta, "affinity_a": aA, "affinity_b": aB,
            "draw_conservation_obs": cO, "draw_conservation_null": cN, "draws": draws,
            "draw_density_change_obs": -dO, "draw_density_change_null": -dN}


def set_coexpression(C: pd.DataFrame, groups_a: dict, groups_b: dict, members) -> tuple:
    """Co-expression among `members` (gene ids) over ALL studies of each condition: (R_A, R_B), members x members.
    For drawing one module; the statistics come from the equal-size draws of `run_comparison`."""
    members = pd.Index(members).astype(str)
    ZA = centred_profile(C, groups_a, members)
    ZB = centred_profile(C, groups_b, members)
    return coexpression(ZA), coexpression(ZB)


def set_draws(out_dir: str, set_name: str, summary: dict | None = None) -> pd.DataFrame:
    """Per draw (observed and null): the set's members' mean conservation and |density change| (for plots)."""
    s = summary or summarise(out_dir)
    meta = s["meta"]
    names = [tuple(x)[1] for x in meta["sets"]]
    j = names.index(set_name)
    idx = np.asarray(meta["set_rows"][j], int)
    rows = []
    for kind, C in (("observed", s["draw_conservation_obs"]), ("shuffled", s["draw_conservation_null"])):
        for v in np.nanmean(C[:, idx], axis=1):
            rows.append({"set": set_name, "draw": kind, "conservation": float(v)})
    return pd.DataFrame(rows)


def moving_genes(summary: dict, module_names: dict, set_kind_name, top: int = 15, q_max: float = 0.05) -> pd.DataFrame:
    """Members of one module that rewire most (by gene z), with the module each is most co-expressed with in
    condition A and in condition B (`module_names` {module: name})."""
    meta = summary["meta"]
    names = [tuple(x) for x in meta["sets"]]
    j = names.index(tuple(set_kind_name))
    idx = np.asarray(meta["set_rows"][j], int)
    G = summary["genes"].iloc[idx].copy()
    G["module_a"] = G["best_module_a"].map(lambda k: module_names.get(int(k), f"module {k}"))
    G["module_b"] = G["best_module_b"].map(lambda k: module_names.get(int(k), f"module {k}"))
    G["moves"] = G["best_module_a"] != G["best_module_b"]
    G = G.sort_values("z_rewiring", ascending=False)
    return G.head(top) if top else G


def module_names(part: np.ndarray, labels: dict, products, uncharacterised, drivers: dict | None = None) -> dict:
    """{module: name}: the most enriched known label (`cluster_search.cluster_names`), else
    `cluster_evidence.cluster_theme_name` from the members' products."""
    from . import cluster_evidence as CE
    from . import cluster_search as CS
    known = CS.cluster_names(np.asarray(part), labels)
    out = {}
    prods = np.asarray(products, object)
    unch = np.asarray(uncharacterised, bool)
    for k, nm in known.items():
        if nm == f"cluster {k}":
            m = np.asarray(part) == k
            nm = CE.cluster_theme_name(prods[m], unch[m], (drivers or {}).get(k, ()))
        out[int(k)] = nm
    return out
