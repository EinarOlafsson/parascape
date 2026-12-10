"""Co-clustering across all clusterings, with a permutation null.

One clustering can put a gene just outside the cluster its neighbours fall in (GRA8 is a known
host-facing protein whose closest profiles are host-facing, yet the paper clustering leaves it
outside the host-facing cluster). This module asks the question across every clustering at once:
how often does gene g share its cluster with the known members of a label category S, and is that
more than a random gene set of the same size would?

Definitions (one gene g, one category S = the known members of one label value that are clustered
in at least one clustering):

- per clustering c where g is clustered, ``share_c = (members of S other than g in g's cluster)
  / (|S| - [g in S])``; clusterings where g is unclustered (-1) contribute nothing, and
  ``coverage`` counts the clusterings where g is clustered;
- ``observed`` = mean of share_c over the covered clusterings;
- null: B random gene sets R of size |S| drawn from the genes clustered in at least one clustering;
  every clustering uses the SAME R (the clusterings are correlated, this keeps that), and g's own
  membership of R is handled exactly as for S (removed from the numerator and the denominator);
- ``null_mean``/``null_sd`` of the B null means, ``fold = observed / null_mean``, empirical
  ``p = (1 + #{null >= observed}) / (B + 1)`` and the Benjamini-Hochberg ``q`` across the genes
  (with coverage > 0) within the category.

A gene that sits in a huge cluster gets a high share for any set, and so a high null: size alone
is not called.

Computation: the co-clustering count matrix ``C[g, h]`` (number of clusterings where g and h share
a cluster; ``C[g, g]`` = coverage) is built once from a sparse gene x cluster incidence matrix. For
an indicator matrix X of B gene sets, ``C @ X`` gives, per gene and set, the summed count over all
clusterings, so every gene and every permutation in a block is one float32 matrix product (exact:
the sums stay below 2**24).
"""
from __future__ import annotations

import datetime as _dt
import gzip
import json
import os
import re
import zlib
from pathlib import Path

import numpy as np

from parascape.cluster_view import _bh

DEFAULT_B0 = 1000          # shuffles every gene gets
DEFAULT_BMAX = 200_000     # cap for the sequential continuation
DEFAULT_H = 50             # Besag-Clifford stop: exceedances seen
DEFAULT_ROUNDS = (1_000, 4_000, 16_000, 64_000, 200_000)  # checkpoint boundaries
BLOCK = 500                # shuffles per seeded block (shared by all genes)
DEFAULT_SEED = 20261204
MIN_MEMBERS = 10


# ---------------------------------------------------------------- inputs

def load_clusterings(directory) -> tuple[list[dict], np.ndarray]:
    """Read every ``*.json.gz`` clustering in *directory*; returns (metas, genes x clusterings int32)."""
    files = sorted(Path(directory).glob("*.json.gz"))
    metas, cols = [], []
    for f in files:
        with gzip.open(f, "rt") as fh:
            d = json.load(fh)
        metas.append(dict(d.get("meta") or {}, file=f.name))
        cols.append(np.asarray(d["cl"], np.int32))
    return metas, np.stack(cols, axis=1)


def label_key(name: str) -> str:
    """A label name reduced to lowercase letters, digits and underscores."""
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")


# ---------------------------------------------------------------- core

def cocluster_matrix(cl: np.ndarray, chunk: int = 100) -> np.ndarray:
    """Dense float32 (genes x genes) count of clusterings in which two genes share a cluster.

    cl: genes x clusterings, -1 = unclustered. The diagonal is each gene's coverage.
    """
    from scipy import sparse
    cl = np.asarray(cl)
    n, k = cl.shape
    C = np.zeros((n, n), np.float32)
    for s in range(0, k, chunk):
        part = cl[:, s:s + chunk]
        rows, cols, off = [], [], 0
        for j in range(part.shape[1]):
            c = part[:, j]
            ok = np.flatnonzero(c >= 0)
            ids, pos = np.unique(c[ok], return_inverse=True)
            rows.append(ok)
            cols.append(pos + off)
            off += len(ids)
        if not off:
            continue
        r = np.concatenate(rows)
        M = sparse.csr_matrix((np.ones(len(r), np.float32), (r, np.concatenate(cols))), shape=(n, off))
        C += (M @ M.T).toarray()
    return C


def _shares(Y: np.ndarray, X: np.ndarray, cov: np.ndarray, m: int) -> np.ndarray:
    """Mean share per gene (rows) and set (columns) from summed counts Y = C @ X."""
    self_in = X  # 1 where the gene is itself in the set
    num = Y - cov[:, None] * self_in
    den = cov[:, None] * (m - self_in)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    out[cov == 0] = np.nan
    return out


def _random_sets(seq: np.random.SeedSequence, b: int, eligible: np.ndarray, m: int) -> np.ndarray:
    """b random gene sets of size m (rows of gene indices), reproducible from *seq*."""
    rng = np.random.default_rng(seq)
    ne = len(eligible)
    if m * m < ne:  # small sets: draw indices, redraw the rows that repeat a gene (cheap, exact)
        pick = rng.integers(0, ne, (b, m))
        while True:
            srt = np.sort(pick, 1)
            bad = np.flatnonzero((srt[:, 1:] == srt[:, :-1]).any(1))
            if not len(bad):
                break
            pick[bad] = rng.integers(0, ne, (len(bad), m))
    else:
        pick = np.argpartition(rng.random((b, ne)), m - 1, axis=1)[:, :m]
    return eligible[pick]


def category_test(C: np.ndarray, members: np.ndarray, eligible: np.ndarray, *, b0: int = DEFAULT_B0,
                  b_max: int = DEFAULT_BMAX, h: int = DEFAULT_H, rounds=DEFAULT_ROUNDS, seed=0,
                  block: int = BLOCK, state: dict | None = None, checkpoint=None) -> dict:
    """Observed share, adaptive permutation null and BH q for every gene against one gene set.

    C: co-clustering matrix (float32); members: gene indices of S (all eligible); eligible: gene
    indices random sets are drawn from. Shuffle j is the same random set for every gene; shuffles
    come in fixed blocks of *block*, each seeded by (seed, block number), so any gene's sequence
    is reproducible whatever the round boundaries or restarts.

    Sequential rule: every gene gets the first *b0* shuffles. A gene with fewer than *h*
    exceedances (null >= observed) then continues, shuffle by shuffle, until it has seen *h*
    exceedances (Besag-Clifford stop, p = h / n) or *b_max* shuffles (p = (1 + e) / (b_max + 1)).
    Genes that already had >= h exceedances at b0 keep p = (1 + e) / (b0 + 1). The null mean/sd
    use all shuffles each gene received (>= b0). *rounds* are the checkpoint boundaries;
    *checkpoint(state)* is called after each, and *state* resumes from one.
    """
    n = C.shape[0]
    cov = np.diag(C).astype(np.float64)
    members = np.unique(np.asarray(members, np.int64))
    eligible = np.asarray(eligible, np.int64)
    m = len(members)
    base = [int(v) for v in np.atleast_1d(seed)]
    if block <= 0 or b0 % block or any(r % block for r in rounds) or b_max % block:
        raise ValueError("b0, rounds and b_max must be multiples of block")
    x = np.zeros((n, 1), np.float32)
    x[members, 0] = 1
    obs = _shares((C @ x).astype(np.float64), x.astype(np.float64), cov, m)[:, 0]
    thr = obs - 1e-12
    if state is None:
        state = {"done": 0, "n": np.zeros(n, np.int64), "e": np.zeros(n, np.int64),
                 "s1": np.zeros(n), "s2": np.zeros(n), "stopped": cov == 0}
    st = state
    bounds = sorted({b0, *[r for r in rounds if b0 < r < b_max], b_max})
    for end in bounds:
        if st["done"] >= end:
            continue
        while st["done"] < end:
            j = st["done"] // block
            active = np.flatnonzero(~st["stopped"])
            if not len(active):
                st["done"] = b_max
                break
            R = _random_sets(np.random.SeedSequence(base + [j]), block, eligible, m)
            X = np.zeros((n, block), np.float32)
            X[R, np.arange(block)[:, None]] = 1
            Xa = X[active].astype(np.float64)
            Ca = C if len(active) == n else C[active]
            if len(active) * block * m <= 2e7:  # few genes left: gather the set columns, no full product
                Y = Ca[:, R].sum(2, dtype=np.float64)
            else:
                Y = (Ca @ X).astype(np.float64)
            nul = _shares(Y, Xa, cov[active], m)
            exc = nul >= thr[active, None]
            if st["done"] < b0:  # the first b0 shuffles go to everyone
                use = np.ones_like(exc)
            else:  # Besag-Clifford: stop at the shuffle that brings the h-th exceedance
                cum = st["e"][active, None] + np.cumsum(exc, 1)
                hit = cum >= h
                first = np.where(hit.any(1), hit.argmax(1), block - 1)
                use = np.arange(block)[None, :] <= first[:, None]
            st["n"][active] += use.sum(1)
            st["e"][active] += (exc & use).sum(1)
            st["s1"][active] += np.where(use, nul, 0.0).sum(1)
            st["s2"][active] += np.where(use, nul * nul, 0.0).sum(1)
            st["done"] += block
            if st["done"] >= b0:
                st["stopped"] |= (st["e"] >= h) | (st["n"] >= b_max)
        if checkpoint is not None:
            checkpoint(st)
    nn = np.maximum(st["n"], 1).astype(float)
    mean = st["s1"] / nn
    sd = np.sqrt(np.maximum(st["s2"] / nn - mean * mean, 0.0))
    e, ns = st["e"], st["n"]
    p = np.where(ns <= b0, (1.0 + e) / (ns + 1.0), np.where(e >= h, h / nn, (1.0 + e) / (ns + 1.0)))
    ok = cov > 0
    for a in (p, mean, sd):
        a[~ok] = np.nan
    q = np.full(n, np.nan)
    q[ok] = _bh(p[ok])
    with np.errstate(invalid="ignore", divide="ignore"):
        fold = np.where(mean > 0, obs / mean, np.nan)
        z = np.where(sd > 0, (obs - mean) / sd, np.nan)
    return {"observed": obs, "null_mean": mean, "null_sd": sd, "fold": fold, "z": z, "p": p, "q": q,
            "coverage": cov.astype(np.int64), "size": m, "shuffles": ns.copy(), "exceed": e.copy()}


def _seed_for(seed: int, label: str, value: int) -> list:
    return [int(seed), zlib.crc32(label.encode()), int(value)]


# ---------------------------------------------------------------- output encoding

def _bp(a) -> list:
    """Shares as integer basis points (1/10000), -1 for missing."""
    a = np.asarray(a, float)
    return np.where(np.isfinite(a), np.rint(a * 1e4), -1).astype(np.int64).tolist()


def _centi(a) -> list:
    a = np.asarray(a, float)
    return np.where(np.isfinite(a), np.rint(np.minimum(a, 3e2) * 100), -1).astype(np.int64).tolist()


def _mlog(a) -> list:
    """-log10 as hundredths (p=0.001 -> 300), -1 for missing."""
    a = np.asarray(a, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        v = np.where(np.isfinite(a) & (a > 0), np.rint(-np.log10(a) * 100), -1)
    return v.astype(np.int64).tolist()


def top_calls(results: list[dict], values: list[int], q_max: float = 0.05, top: int = 5) -> dict:
    """Per gene index the top categories by fold among q <= q_max:
    [value, obs_bp, null_bp, fold*100, q, p, shuffles]."""
    out: dict[int, list] = {}
    for v, r in zip(values, results):
        hit = np.flatnonzero(np.nan_to_num(r["q"], nan=2.0) <= q_max)
        for g in hit:
            out.setdefault(int(g), []).append(
                [int(v), int(round(r["observed"][g] * 1e4)), int(round(r["null_mean"][g] * 1e4)),
                 int(round(min(r["fold"][g], 300.0) * 100)), float(f"{r['q'][g]:.3g}"),
                 float(f"{r['p'][g]:.3g}"), int(r["shuffles"][g])])
    for g in out:
        out[g] = sorted(out[g], key=lambda t: -t[3])[:top]
    return {str(g): out[g] for g in sorted(out)}


# ---------------------------------------------------------------- driver

def run_label(C: np.ndarray, label: dict, out_dir: Path, eligible: np.ndarray, *, b0: int = DEFAULT_B0,
              b_max: int = DEFAULT_BMAX, h: int = DEFAULT_H, rounds=DEFAULT_ROUNDS, block: int = BLOCK,
              seed: int = DEFAULT_SEED, min_members: int = MIN_MEMBERS, n_clusterings: int = 0,
              log=print) -> Path:
    """Test every category of *label* with >= min_members eligible known members; write one file.

    Restart-safe: each category checkpoints after every round to ``_parts/<key>/<value>.state.npz``,
    finished categories are kept in ``_parts/<key>/<value>.npz``, and a label file that already exists
    with the same settings is skipped.
    """
    settings = {"b0": b0, "b_max": b_max, "h": h, "rounds": list(rounds), "block": block, "seed": seed}
    key = label_key(label["name"])
    out = out_dir / f"{key}.json.gz"
    if out.exists():
        try:
            with gzip.open(out, "rt") as fh:
                old = json.load(fh)
            if old.get("settings") == settings:
                log(f"{key}: done already")
                return out
        except Exception:  # noqa: BLE001 - unreadable partial file, recompute
            pass
    known = np.asarray(label["known"], np.int64)
    elig_mask = np.zeros(len(known), bool)
    elig_mask[eligible] = True
    parts = out_dir / "_parts" / key
    parts.mkdir(parents=True, exist_ok=True)
    values, results, sizes = [], [], []
    for v, name in enumerate(label["values"]):
        mem = np.flatnonzero((known == v) & elig_mask)
        if len(mem) < min_members:
            continue
        pf = parts / f"{v}.npz"
        sf = parts / f"{v}.state.npz"
        tag = json.dumps(settings, sort_keys=True)
        r = None
        if pf.exists():
            z = np.load(pf)
            if str(z["settings"]) == tag:
                r = {k: z[k] for k in z.files if k != "settings"}
                r["size"] = int(r["size"])
        if r is None:
            t0 = _dt.datetime.now()
            state = None
            if sf.exists():
                z = np.load(sf)
                if str(z["settings"]) == tag:
                    state = {k: z[k] for k in ("n", "e", "s1", "s2", "stopped")}
                    state["done"] = int(z["done"])

            def _ckpt(st, sf=sf, tag=tag):
                tmp = sf.with_name(sf.name + ".tmp.npz")
                np.savez(tmp, settings=tag, **st)
                os.replace(tmp, sf)

            r = category_test(C, mem, eligible, b0=b0, b_max=b_max, h=h, rounds=rounds, block=block,
                              seed=_seed_for(seed, label["name"], v), state=state, checkpoint=_ckpt)
            tmp = pf.with_name(pf.name + ".tmp.npz")
            np.savez(tmp, settings=tag, **r)
            os.replace(tmp, pf)
            sf.unlink(missing_ok=True)
            log(f"{key} [{v}] {name}: |S|={len(mem)} shuffles={int(r['shuffles'].sum())} "
                f"max={int(r['shuffles'].max())} {(_dt.datetime.now() - t0).total_seconds():.1f}s")
        values.append(v)
        results.append(r)
        sizes.append(len(mem))
    display = label.get("display") or label["values"]
    doc = {
        "label": label["name"], "key": key, "short": label.get("short", label["name"]),
        "settings": settings, "clusterings": n_clusterings, "min_members": min_members,
        "encoding": {"observed_bp/null_bp/null_sd_bp": "share x 10000 (-1 = gene never clustered)",
                     "fold_c": "fold x 100 (capped at 300x)", "mlog10p_c/mlog10q_c": "-log10 x 100",
                     "shuffles/exceed": "shuffles used and null >= observed count per gene",
                     "top": "gene index -> [value, observed_bp, null_bp, fold_c, q, p, shuffles], q <= 0.05, "
                            "best fold first"},
        "categories": [{"value": v, "name": label["values"][v], "display": display[v], "members": s,
                        "observed_bp": _bp(r["observed"]), "null_bp": _bp(r["null_mean"]),
                        "null_sd_bp": _bp(r["null_sd"]), "fold_c": _centi(r["fold"]),
                        "mlog10p_c": _mlog(r["p"]), "mlog10q_c": _mlog(r["q"]),
                        "shuffles": np.asarray(r["shuffles"]).tolist(), "exceed": np.asarray(r["exceed"]).tolist()}
                       for v, s, r in zip(values, sizes, results)],
        "top": top_calls(results, values),
    }
    tmp = out.with_suffix(".tmp")
    with gzip.open(tmp, "wt") as fh:
        json.dump(doc, fh, separators=(",", ":"))
    os.replace(tmp, out)
    log(f"{key}: {len(values)} categories -> {out}")
    return out


def main(argv=None) -> int:
    """Command line: build the co-clustering matrices for every clustering and label set."""
    import argparse
    import time
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    base = Path("/media/carruthers/mnt2/parascape/network_browser")
    ap.add_argument("--clusterings", type=Path, default=base / "inference_v2" / "clusterings")
    ap.add_argument("--labels", type=Path, default=base / "inference_v2" / "labels.json")
    ap.add_argument("--nodes", type=Path, default=Path("/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"))
    ap.add_argument("--out", type=Path, default=base / "cocluster")
    ap.add_argument("--b0", type=int, default=DEFAULT_B0)
    ap.add_argument("--b-max", type=int, default=DEFAULT_BMAX)
    ap.add_argument("--h", type=int, default=DEFAULT_H)
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED)
    ap.add_argument("--min-members", type=int, default=MIN_MEMBERS)
    ap.add_argument("--only", nargs="*", help="label names or keys to run (default: all)")
    a = ap.parse_args(argv)  # unknown arguments are an error
    t0 = time.time()
    a.out.mkdir(parents=True, exist_ok=True)
    metas, cl = load_clusterings(a.clusterings)
    with open(a.labels) as fh:
        labels = json.load(fh)["labels"]
    import pandas as pd
    genes = pd.read_parquet(a.nodes, columns=["gene_id"])["gene_id"].astype(str).tolist()
    if len(genes) != cl.shape[0]:
        raise SystemExit(f"gene count mismatch: nodes {len(genes)} vs clusterings {cl.shape[0]}")
    C = cocluster_matrix(cl)
    cov = np.diag(C).astype(np.int64)
    eligible = np.flatnonzero(cov > 0)
    print(f"{cl.shape[1]} clusterings, {len(eligible)} of {len(genes)} genes clustered at least once; "
          f"matrix {time.time() - t0:.0f}s", flush=True)
    timings = {}
    # host-facing first: it is the label that prompted the measure
    labels = sorted(labels, key=lambda l: 0 if "host-facing" in l["name"] else 1)
    rounds = tuple(r for r in DEFAULT_ROUNDS if a.b0 < r < a.b_max)
    for lab in labels:
        if a.only and lab["name"] not in a.only and label_key(lab["name"]) not in a.only:
            continue
        t1 = time.time()
        run_label(C, lab, a.out, eligible, b0=a.b0, b_max=a.b_max, h=a.h, rounds=rounds,
                  seed=a.seed, min_members=a.min_members,
                  n_clusterings=cl.shape[1], log=lambda s: print(s, flush=True))
        timings[label_key(lab["name"])] = round(time.time() - t1, 1)
    idx = {"labels": [{"name": l["name"], "key": label_key(l["name"]), "file": f"{label_key(l['name'])}.json.gz"}
                      for l in labels if (a.out / f"{label_key(l['name'])}.json.gz").exists()],
           "settings": {"b0": a.b0, "b_max": a.b_max, "h": a.h, "rounds": list(rounds), "block": BLOCK,
                        "seed": a.seed},
           "clusterings": cl.shape[1], "min_members": a.min_members,
           "date": _dt.date.today().isoformat(), "genes": genes, "coverage": cov.tolist(),
           "clustering_files": [m["file"] for m in metas], "timings_s": timings,
           "runtime_s": round(time.time() - t0, 1),
           "definition": __doc__}
    with open(a.out / "index.json", "w") as fh:
        json.dump(idx, fh, separators=(",", ":"))
    if not a.only:
        (a.out / "DONE").write_text(_dt.datetime.now().isoformat() + "\n")
    print(f"done in {time.time() - t0:.0f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
