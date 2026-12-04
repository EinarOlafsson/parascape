"""The computation behind the "Clusters" view: a round layout of the clusters, their enrichment for
the values of a label, and the layers a reader builds from that enrichment (Einar, 2026-12-04).

The browser form is ``parascape/web/cluster_view.js``; it must give the same answers, and
``tests/test_cluster_view.py`` runs node on both and compares them. Any change goes into BOTH files.

**Layout** (:func:`round_grid_layout`). Every cluster is a disc whose area is proportional to its
number of genes: all genes sit on the anchor points of one hexagonal lattice (spacing 1), and a disc
holds exactly as many anchors as it has genes. The discs are packed round the largest one, which is
at the centre; the others follow in order of size (ties by cluster id), each put where it touches
two discs already placed, does not overlap any, and lies nearest the centre (ties: the first such
place in a fixed order). Inside a disc the genes keep the arrangement they have on the map:

* the anchors are the n lattice points nearest the disc centre (a shell that is only partly needed
  gives evenly spaced points, by angle);
* genes and anchors are matched by a balanced k-d split: both sets are sorted along the axis on
  which the anchors are wider (x on a tie), the lower half of the genes goes to the lower half of the
  anchors, and each half is split again the same way, down to one gene and one anchor.

So genes left of, above or nearer the middle of their cluster on the map stay so in the disc, and the
map orientation is kept (no rotation). The map is spread to fill the disc evenly: this is a rank
match, not a least-squares fit, so a stretched cluster is made round.

*Why not an optimal assignment (Hungarian / scipy linear_sum_assignment)?* It would have to give the
same answer in Python and in the browser. Two different solvers agree only when the optimum is
unique, and a 546-gene cluster costs ~1e8 steps per cluster in JavaScript. The k-d match uses only
sorting with exact tie-breaks (coordinate, other coordinate, gene index / anchor order) and the
operations IEEE 754 rounds identically in every language (+, -, *, /, sqrt); the angle that orders a
partly needed shell is a "diamond angle" (dy / (|dx| + |dy|), shifted per quadrant, monotone in the
true angle) rather than atan2, whose last bit differs between libm and V8, and lattice distances
are integers (i^2 + ij + j^2). The output is therefore bit-identical in both languages, and costs
O(n log^2 n). On a uniform disc of 200 genes the rank correlation of within-cluster distances, map
vs layout, is about 0.94.

**Enrichment** (:func:`enrichment`). For cluster c and value v: n_c clustered genes, k_c of them with
a known value, a of those with value v. K = all known clustered genes, K_v those with value v.
fold = (a / k_c) / (K_v / K); p = P(X >= a), X ~ Hypergeometric(K, K_v, k_c) (scipy here, a
log-factorial sum in JS, equal to 1e-9); Benjamini-Hochberg q over the tests of the label (pairs
with k_c > 0 and K_v > 0; the others get fold 0, p 1, q 1); confidence = 1 - q.
"""
from __future__ import annotations

import math

import numpy as np

SQ3H = 0.8660254037844386          # sqrt(3) / 2, the row height of the hexagonal lattice
GAP = 1.0                          # empty space between two discs, in lattice spacings
FOLD_EDGES = -3.0 + 0.5 * np.arange(17)        # log2 fold, -3 .. 5
CONF_EDGES = np.arange(21) / 20.0              # confidence, 0 .. 1


# ---------------------------------------------------------------- layout

def _pangle(dx, dy):
    """Diamond angle in [0, 4): monotone in atan2(dy, dx) taken in [0, 2 pi); (0, 0) -> 0."""
    dx = np.asarray(dx, float)
    dy = np.asarray(dy, float)
    s = np.abs(dx) + np.abs(dy)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = np.where(s > 0, dy / np.where(s > 0, s, 1.0), 0.0)
    return np.where(dx < 0, 2.0 - p, np.where(dy < 0, 4.0 + p, p))


def _anchors(n: int):
    """The n hexagonal-lattice points nearest the origin: (x, y, largest squared lattice distance)."""
    L = int(math.isqrt(n)) + 4
    jj, ii = np.meshgrid(np.arange(-L, L + 1), np.arange(-L, L + 1), indexing="ij")
    i = ii.ravel()
    j = jj.ravel()                                   # enumeration: j outer, i inner
    norm = i * i + i * j + j * j                     # exact: squared distance in lattice units
    x = i + j * 0.5
    y = j * SQ3H
    ang = _pangle(x, y)
    order = np.lexsort((np.arange(len(i)), ang, norm))
    norm_s = norm[order]
    N = norm_s[n - 1]
    inner = order[norm_s < N]
    shell = order[norm_s == N]                       # in angle order
    r = n - len(inner)
    m = len(shell)
    pick = shell[[(k * m) // r for k in range(r)]]   # a partly needed shell: evenly spaced by angle
    sel = np.concatenate([inner, pick])
    return x[sel], y[sel], int(N)


def _kd_match(gx, gy, gi, ax, ay, ai, out):
    """Balanced k-d matching: split anchors and genes at the same rank along the anchors' longer axis."""
    n = len(gi)
    if n == 1:
        out[gi[0]] = ai[0]
        return
    ex = ax.max() - ax.min()
    ey = ay.max() - ay.min()
    if ey > ex:
        go = np.lexsort((gi, gx, gy))
        ao = np.lexsort((ai, ax, ay))
    else:
        go = np.lexsort((gi, gy, gx))
        ao = np.lexsort((ai, ay, ax))
    h = n // 2
    for sl in (slice(0, h), slice(h, n)):
        g = go[sl]
        a = ao[sl]
        _kd_match(gx[g], gy[g], gi[g], ax[a], ay[a], ai[a], out)


def _place_in_disc(idx: np.ndarray, x: np.ndarray, y: np.ndarray):
    """Anchor offsets (u, v) for the genes idx (ascending) with map positions x, y; and the disc radius."""
    n = len(idx)
    ax, ay, N = _anchors(n)
    out = {}
    _kd_match(x, y, idx, ax, ay, np.arange(n), out)
    a = np.array([out[g] for g in idx])
    R = max(math.sqrt(n * SQ3H / math.pi), math.sqrt(float(N)))
    return ax[a], ay[a], R


def _pack(P: np.ndarray):
    """Centres for discs of padded radii P (already in placing order): largest first at the origin."""
    k = len(P)
    cx = np.zeros(k)
    cy = np.zeros(k)
    for t in range(1, k):
        r = P[t]
        if t == 1:
            cx[1] = P[0] + r
            continue
        I, J = np.triu_indices(t, 1)
        da = P[I] + r
        db = P[J] + r
        ex = cx[J] - cx[I]
        ey = cy[J] - cy[I]
        d = np.sqrt(ex * ex + ey * ey)
        ok = (d > 0) & (d <= da + db) & (d >= np.abs(da - db))
        ds = np.where(ok, d, 1.0)
        a = (da * da - db * db + d * d) / (2 * ds)
        h2 = da * da - a * a
        ok &= h2 >= 0
        hh = np.sqrt(np.where(ok, h2, 0.0))
        ux = ex / ds
        uy = ey / ds
        bx = cx[I] + a * ux
        by = cy[I] + a * uy
        # candidates in order: pair 0 (+), pair 0 (-), pair 1 (+), ...
        qx = np.stack([bx - hh * uy, bx + hh * uy], 1).ravel()
        qy = np.stack([by + hh * ux, by - hh * ux], 1).ravel()
        qok = np.repeat(ok, 2)
        ddx = qx[:, None] - cx[None, :t]
        ddy = qy[:, None] - cy[None, :t]
        rr = r + P[:t]
        free = ((ddx * ddx + ddy * ddy) >= (rr * rr * (1 - 1e-9))[None, :]).all(1)
        good = qok & free
        if good.any():
            dist = np.where(good, qx * qx + qy * qy, np.inf)
            b = int(np.argmin(dist))
            cx[t], cy[t] = qx[b], qy[b]
        else:                                   # never expected; keeps the function total
            ext = np.max(np.sqrt(cx[:t] * cx[:t] + cy[:t] * cy[:t]) + P[:t])
            cx[t], cy[t] = ext + r, 0.0
    return cx, cy


def round_grid_layout(cl, x, y) -> dict:
    """Per-gene positions (u, v) of the Clusters view (NaN for unclustered or unmapped genes).

    Returns ``{"u", "v", "ids", "n", "cx", "cy", "r"}``: ids are the cluster ids with at least one
    mapped gene, ascending, with their gene counts n, disc centres (cx, cy) and disc radii r.
    """
    cl = np.asarray(cl, int)
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    G = len(cl)
    u = np.full(G, np.nan)
    v = np.full(G, np.nan)
    use = (cl >= 0) & np.isfinite(x) & np.isfinite(y)
    ids = np.unique(cl[use])
    out = {"u": u, "v": v, "ids": ids, "n": np.zeros(len(ids), int), "cx": np.zeros(len(ids)),
           "cy": np.zeros(len(ids)), "r": np.zeros(len(ids))}
    if not len(ids):
        return out
    members, offs = [], []
    for c_i, c in enumerate(ids):
        idx = np.flatnonzero(use & (cl == c))
        uu, vv, R = _place_in_disc(idx, x[idx], y[idx])
        members.append(idx)
        offs.append((uu, vv))
        out["n"][c_i] = len(idx)
        out["r"][c_i] = R
    order = np.lexsort((ids, -out["n"]))
    cx, cy = _pack(out["r"][order] + 0.5 + GAP / 2)
    out["cx"][order] = cx
    out["cy"][order] = cy
    for c_i, idx in enumerate(members):
        u[idx] = out["cx"][c_i] + offs[c_i][0]
        v[idx] = out["cy"][c_i] + offs[c_i][1]
    return out


# ---------------------------------------------------------------- enrichment

def _bh(p: np.ndarray) -> np.ndarray:
    m = len(p)
    if not m:
        return p.copy()
    o = np.argsort(p, kind="stable")
    q = p[o] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[o] = np.minimum(q, 1.0)
    return out


def enrichment(cl, known, nv: int) -> dict:
    """Enrichment of every cluster for every value of a label.

    known: value index per gene (-1 unknown), nv: number of values. Returns arrays shaped
    (clusters x values): ``a``, ``fold``, ``p``, ``q``, ``conf``; per cluster ``ids``, ``n`` (clustered
    genes), ``k`` (known members); per value ``Kv``; and ``K``.
    """
    from scipy.stats import hypergeom
    cl = np.asarray(cl, int)
    known = np.asarray(known, int)
    ids = np.unique(cl[cl >= 0])
    C = len(ids)
    pos = np.searchsorted(ids, cl)
    inc = cl >= 0
    n = np.bincount(pos[inc], minlength=C)
    kn = inc & (known >= 0) & (known < nv)
    k = np.bincount(pos[kn], minlength=C)
    a = np.zeros((C, nv), int)
    np.add.at(a, (pos[kn], known[kn]), 1)
    Kv = a.sum(0)
    K = int(k.sum())
    tested = (k[:, None] > 0) & (Kv[None, :] > 0)
    fold = np.zeros((C, nv))
    p = np.ones((C, nv))
    q = np.ones((C, nv))
    if tested.any():
        kk = np.broadcast_to(k[:, None], (C, nv))
        KK = np.broadcast_to(Kv[None, :], (C, nv))
        fold[tested] = (a[tested] / kk[tested]) / (KK[tested] / K)
        p[tested] = np.clip(hypergeom.sf(a[tested] - 1, K, KK[tested], kk[tested]), 0.0, 1.0)
        q[tested] = _bh(p[tested])
    return {"ids": ids, "n": n, "k": k, "Kv": Kv, "K": K, "a": a, "fold": fold, "p": p, "q": q,
            "conf": 1.0 - q}


def _passing(enr: dict, v: int, min_fold: float, min_conf: float, min_known: int) -> np.ndarray:
    return (enr["fold"][:, v] >= min_fold) & (enr["conf"][:, v] >= min_conf) & (enr["k"] >= min_known)


def layer(cl, enr: dict, v: int, min_fold: float, min_conf: float, min_known: int = 3) -> np.ndarray:
    """Gene indices (ascending) of the clusters enriched for value v at these thresholds."""
    cl = np.asarray(cl, int)
    ok = enr["ids"][_passing(enr, v, min_fold, min_conf, min_known)]
    return np.flatnonzero(np.isin(cl, ok) & (cl >= 0))


def combine(layers_plus, layers_minus=()) -> np.ndarray:
    """Genes in every plus layer and in no minus layer, ascending (empty when there is no plus layer)."""
    layers_plus = list(layers_plus)
    if not layers_plus:
        return np.zeros(0, int)
    s = np.asarray(layers_plus[0], int)
    for L in layers_plus[1:]:
        s = np.intersect1d(s, np.asarray(L, int))
    for L in layers_minus:
        s = np.setdiff1d(s, np.asarray(L, int))
    return np.unique(s).astype(int)


def enriched_categories(enr: dict, min_fold: float, min_conf: float, min_known: int = 3) -> dict:
    """Per value: the number of clusters passing, and the best fold among them (0 when none pass)."""
    nv = enr["fold"].shape[1]
    count = np.zeros(nv, int)
    best = np.zeros(nv)
    for v in range(nv):
        ok = _passing(enr, v, min_fold, min_conf, min_known)
        count[v] = int(ok.sum())
        if count[v]:
            best[v] = float(enr["fold"][ok, v].max())
    return {"count": count, "best_fold": best}


def _bin(vals: np.ndarray, edges: np.ndarray) -> np.ndarray:
    nb = len(edges) - 1
    vals = np.clip(vals, edges[0], edges[-1])
    b = np.searchsorted(edges, vals, side="right") - 1
    return np.bincount(np.clip(b, 0, nb - 1), minlength=nb)


def histograms(enr: dict, v: int, fold_edges=FOLD_EDGES, conf_edges=CONF_EDGES) -> dict:
    """Counts of log2 fold and of confidence over the tested clusters (k_c > 0) for value v.

    Values beyond the outer edges go to the outer bins (a fold of 0 to the first); a bin holds
    edges[b] <= x < edges[b + 1], the last bin also its right edge."""
    fold_edges = np.asarray(fold_edges, float)
    conf_edges = np.asarray(conf_edges, float)
    t = enr["k"] > 0
    f = enr["fold"][t, v]
    with np.errstate(divide="ignore"):
        lf = np.where(f > 0, np.log2(np.where(f > 0, f, 1.0)), -np.inf)
    return {"fold": _bin(lf, fold_edges), "conf": _bin(enr["conf"][t, v], conf_edges),
            "fold_edges": fold_edges, "conf_edges": conf_edges}
