"""Label inference from a clustering, with a calibrated confidence, for the ParaScape network page.

Einar, 2026-12-04: for every clustering the page offers, every cluster is mapped to every label of the
catalogue; a gene without a known value is given its cluster's value, with a confidence, so the page can
show the known members (filled) and the inferred ones (a ring, its arc the confidence).

**The call.** For one label and one clustering: among a cluster's members with a KNOWN value, the share
holding each value. A gene without a known value gets the cluster's most frequent value (`top`), when
at least `min_known` members of its cluster are known. Genes outside every cluster (-1) get no call.

**The confidence is calibrated, not the raw share.** Each known gene is hidden in turn and called from
the other known members of its cluster (leave-one-out); an isotonic curve is fitted from the share to
"the call was right" over those hidden genes, per label and clustering. A confidence of 0.7 therefore
means that about 70 % of calls made at that share were right on hidden known genes. A label with fewer
than `min_calibration` hidden-gene calls gets no inference at all, rather than an uncalibrated number.

**Positive-only labels** (one value, e.g. host-facing from papers): members without the value are
unlabelled, not negative. The share is then positives / all cluster members, the hidden-gene check runs
over every clustered gene (positive or not), and a gene is called only when its cluster's share is at
least `enrich` times the label's base rate. The confidence is the calibrated probability of being
positive, conservative because unlabelled positives count as wrong.
"""
from __future__ import annotations

import numpy as np


def _iso(x: np.ndarray, y: np.ndarray):
    from sklearn.isotonic import IsotonicRegression
    return IsotonicRegression(y_min=0.0, y_max=1.0, increasing=True, out_of_bounds="clip").fit(x, y)


def infer_label(cl: np.ndarray, values: np.ndarray, min_known: int = 3, min_calibration: int = 20,
                enrich: float = 3.0) -> dict:
    """One label from one clustering.

    cl: int cluster per gene (-1 = unclustered). values: object per gene, None = unknown.
    Returns {"values": [names], "known": int index per gene (-1), "inf": int index per gene (-1),
             "conf": float per gene (nan), "calibration": {...}}.
    """
    cl = np.asarray(cl).astype(int)
    v = np.asarray(values, dtype=object)
    has = np.array([x is not None and x == x and str(x) != "" for x in v])
    names, counts = np.unique(v[has].astype(str), return_counts=True)
    order = np.argsort(-counts, kind="stable")
    names = names[order].tolist()
    idx = {n: i for i, n in enumerate(names)}
    known = np.full(len(v), -1, int)
    known[has] = [idx[str(x)] for x in v[has]]
    n, nv = len(v), len(names)
    inf = np.full(n, -1, int)
    conf = np.full(n, np.nan)
    out = {"values": names, "known": known, "inf": inf, "conf": conf,
           "calibration": {"hidden_calls": 0, "hidden_right": 0, "status": "no inference"}}
    if nv == 0:
        return out
    ids = np.unique(cl[cl >= 0])
    if ids.size == 0:
        return out
    pos = {c: i for i, c in enumerate(ids)}
    ci = np.array([pos.get(c, -1) for c in cl])
    if nv == 1:
        return _positive_only(ci, known, len(ids), out, min_calibration, enrich)
    C = np.zeros((len(ids), nv), int)
    np.add.at(C, (ci[(ci >= 0) & has], known[(ci >= 0) & has]), 1)
    tot = C.sum(1)
    # hidden-gene (leave-one-out) calls for every known, clustered gene
    g = np.flatnonzero((ci >= 0) & has)
    Cl = C[ci[g]].copy()
    Cl[np.arange(len(g)), known[g]] -= 1
    tl = tot[ci[g]] - 1
    ok = tl >= min_known
    share = Cl[ok].max(1) / tl[ok]
    right = (Cl[ok].argmax(1) == known[g][ok]).astype(float)
    out["calibration"].update(hidden_calls=int(ok.sum()), hidden_right=int(right.sum()))
    if ok.sum() < min_calibration:
        out["calibration"]["status"] = f"fewer than {min_calibration} hidden-gene calls"
        return out
    iso = _iso(share, right)
    u = np.flatnonzero((ci >= 0) & ~has)
    u = u[tot[ci[u]] >= min_known]
    if u.size:
        Cu = C[ci[u]]
        inf[u] = Cu.argmax(1)
        conf[u] = iso.predict(Cu.max(1) / tot[ci[u]])
    out["calibration"].update(status="calibrated", base_accuracy=float(right.mean()))
    return out


def _positive_only(ci, known, nclu, out, min_calibration, enrich):
    pos = (known == 0).astype(int)
    inc = ci >= 0
    P = np.bincount(ci[inc], weights=pos[inc], minlength=nclu)
    N = np.bincount(ci[inc], minlength=nclu).astype(float)
    g = np.flatnonzero(inc)
    denom = N[ci[g]] - 1
    keep = denom > 0
    share = (P[ci[g]] - pos[g])[keep] / denom[keep]
    right = pos[g][keep].astype(float)
    out["calibration"].update(hidden_calls=int(keep.sum()), hidden_right=int(right.sum()))
    if right.sum() < min_calibration:
        out["calibration"]["status"] = f"fewer than {min_calibration} known positives in clusters"
        return out
    base = right.mean()
    iso = _iso(share, right)
    u = np.flatnonzero(inc & (known < 0))
    s_u = P[ci[u]] / N[ci[u]]
    call = s_u >= enrich * base
    if call.any():                       # sklearn refuses to predict on no samples
        out["inf"][u[call]] = 0
        out["conf"][u[call]] = iso.predict(s_u[call])
    out["calibration"].update(status="calibrated (positive-only)", base_rate=float(base))
    return out


def infer_all(cl: np.ndarray, labels: dict, **kw) -> dict:
    """{label: infer_label(...)} for every label in `labels` ({name: values per gene})."""
    return {name: infer_label(cl, v, **kw) for name, v in labels.items()}


def compact(res: dict) -> dict:
    """The page form of one label's inference: inferred index and confidence (0-100) per gene."""
    inf = res["inf"].tolist()
    conf = [(-1 if not np.isfinite(c) else int(round(100 * c))) for c in res["conf"]]
    return {"i": inf, "c": conf, "cal": res["calibration"]}
