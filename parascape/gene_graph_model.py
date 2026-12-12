"""Ledger item 136: a multi-task graph transformer over the T. gondii gene network.

Einar 2026-12-11: "I want to test using a graph transformer to learn the toxoplasma gene network so it can
do inference". One model learns every direct-evidence label at once (`gene_graph_dataset.training_labels`)
from the gene network (`gene_graph_dataset.GeneGraph`):

* node input: every feature view (ESM-2 is one of them) through its own linear encoder, plus a "not
  measured" flag per view; a view a gene lacks contributes only its flag (missingness is information,
  never imputed as a value);
* typed edges: the edge layers as relation types. Each layer gets a learned edge-type embedding that,
  with the layer's edge weight, enters the attention of a TransformerConv layer (Shi et al. 2021), so
  attention is relation-specific; three such layers with residuals, layer norm and a feed-forward block
  (the GraphGPS local block without the global one);
* circularity: labels are grouped by what they may use (`gene_graph_dataset.circularity_groups`); each
  group gets its own pass of the SHARED trunk with its forbidden edge layers removed and forbidden
  columns blanked, and only its heads read that pass. A layer or column built from a label never feeds
  that label's head, and the parameters are still shared across all tasks;
* heads: a softmax per categorical label (compartment, cell-cycle phase, EC class, modules) with
  class-balanced cross-entropy; binary labels by weighted binary cross-entropy, and positive-unlabelled
  labels by the non-negative PU risk (nnPU, Kiryo et al. 2017; class prior = the labelled positive share);
* training: early stopping on a validation fold of gene families inside the training genes; then one
  temperature per head fitted on that fold (Guo et al. 2017), so the returned probabilities are calibrated.

PyTorch and PyTorch Geometric are imported inside the functions; the `toxonet` conda environment has both.
`fit_predict` returns results in the format of `gene_graph_benchmark.run_method` (with `calibrated=True`).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import gene_graph_dataset as G

DEFAULTS = dict(hidden=128, view_dim=32, layers=3, heads=4, edge_dim=16, dropout=0.3, lr=1e-3,
                weight_decay=1e-4, max_epochs=400, patience=40, val_fold=0, val_folds=5,
                global_attention=False, per_head_stop=False, isotonic=False)
#: v2 (ledger 136, 2026-12-11): a GraphGPS global-attention block beside every local layer, early stopping per
#: head, isotonic certainty per head on the validation fold, and no `compartment` layer (its ablation helped).
V2 = dict(global_attention=True, per_head_stop=True, isotonic=True, max_epochs=500)
V2_DROP_LAYERS = ("compartment",)


def _prep(gg: G.GeneGraph, col_keep: np.ndarray):
    """Per-view (values with NaN -> 0, missing flag); views with no kept columns are dropped."""
    views = []
    for v in pd.unique(gg.col_view):
        m = (gg.col_view == v) & col_keep
        if not m.any():
            continue
        A = gg.X[:, m].astype(np.float32)
        miss = np.isnan(A).all(axis=1)
        A = np.nan_to_num(A, nan=0.0)
        mu = A[~miss].mean(0) if (~miss).any() else 0
        sd = A[~miss].std(0) + 1e-6 if (~miss).any() else 1
        A = np.where(miss[:, None], 0.0, (A - mu) / sd).astype(np.float32)
        A = np.clip(A, -8, 8)
        views.append((v, A, miss.astype(np.float32), m))
    return views


def build_model(views, n_types: int, heads_spec: dict, cfg: dict):
    import torch
    import torch.nn as nn
    from torch_geometric.nn import TransformerConv

    class Net(nn.Module):
        def __init__(self):
            super().__init__()
            d = cfg["hidden"]
            self.enc = nn.ModuleList([nn.Linear(A.shape[1], cfg["view_dim"]) for _v, A, _m, _c in views])
            self.flag = nn.Parameter(torch.zeros(len(views), cfg["view_dim"]))
            self.inp = nn.Sequential(nn.Linear(len(views) * cfg["view_dim"] + len(views), d), nn.GELU(),
                                     nn.Dropout(cfg["dropout"]))
            self.etype = nn.Embedding(n_types, cfg["edge_dim"] - 1)
            self.convs = nn.ModuleList([TransformerConv(d, d // cfg["heads"], heads=cfg["heads"],
                                                        edge_dim=cfg["edge_dim"], dropout=cfg["dropout"],
                                                        beta=True) for _ in range(cfg["layers"])])
            self.norm1 = nn.ModuleList([nn.LayerNorm(d) for _ in range(cfg["layers"])])
            self.ffn = nn.ModuleList([nn.Sequential(nn.Linear(d, 2 * d), nn.GELU(), nn.Dropout(cfg["dropout"]),
                                                    nn.Linear(2 * d, d)) for _ in range(cfg["layers"])])
            self.norm2 = nn.ModuleList([nn.LayerNorm(d) for _ in range(cfg["layers"])])
            self.heads = nn.ModuleDict({k: nn.Linear(d, n) for k, n in heads_spec.items()})
            self.drop = nn.Dropout(cfg["dropout"])
            if cfg["global_attention"]:
                # GraphGPS (Rampasek et al. 2022): global self-attention over every gene beside the local
                # message passing, summed before the feed-forward block
                self.qkv = nn.ModuleList([nn.Linear(d, 3 * d) for _ in range(cfg["layers"])])
                self.gout = nn.ModuleList([nn.Linear(d, d) for _ in range(cfg["layers"])])
                self.gnorm = nn.ModuleList([nn.LayerNorm(d) for _ in range(cfg["layers"])])

        def forward(self, xs, flags, view_on, edge_index, edge_type, edge_w):
            parts = []
            for i, enc in enumerate(self.enc):
                h = enc(xs[i]) * (1 - flags[:, i:i + 1]) + self.flag[i] * flags[:, i:i + 1]
                parts.append(h * view_on[i])
            h = self.inp(torch.cat(parts + [flags * view_on[None, :]], dim=1))
            ea = torch.cat([self.etype(edge_type), edge_w[:, None]], dim=1)
            for i, (conv, n1, ff, n2) in enumerate(zip(self.convs, self.norm1, self.ffn, self.norm2)):
                local = n1(h + self.drop(conv(h, edge_index, ea)))
                if cfg["global_attention"]:
                    nh = cfg["heads"]
                    q, k, v = self.qkv[i](h).view(1, -1, 3, nh, h.shape[1] // nh).permute(2, 0, 3, 1, 4)
                    g = torch.nn.functional.scaled_dot_product_attention(
                        q, k, v, dropout_p=cfg["dropout"] if self.training else 0.0)
                    g = self.gout[i](g.permute(0, 2, 1, 3).reshape(h.shape[0], h.shape[1]))
                    local = local + self.gnorm[i](h + self.drop(g))
                h = n2(local + self.drop(ff(local)))
            return h

    return Net()


def _edges(gg: G.GeneGraph, layers, type_of):
    a, b, t, w = [], [], [], []
    for layer in layers:
        ea, eb, ew = gg.edges[layer]
        ew = np.where(np.isfinite(ew) & (ew > 0), ew, 1.0).astype(np.float32)
        ew = ew / max(float(ew.max()), 1e-12) if len(ew) else ew
        a += [ea, eb]
        b += [eb, ea]
        t += [np.full(2 * len(ea), type_of[layer])]
        w += [ew, ew]
    if not a:
        return np.zeros((2, 0), np.int64), np.zeros(0, np.int64), np.zeros(0, np.float32)
    return (np.vstack([np.concatenate(a), np.concatenate(b)]).astype(np.int64), np.concatenate(t).astype(np.int64),
            np.concatenate(w).astype(np.float32))


def fit_predict(gg: G.GeneGraph, tasks: list, seed: int = 0, device: str = "cuda", cfg: dict | None = None,
                drop_layers=(), drop_views=(), log=print) -> dict:
    """Train one multi-task model on `tasks` (same split, different labels) and predict their test genes.

    :param tasks: `gene_graph_dataset.Task`s sharing one split (their train / test masks may differ by
        label; a gene is used for a label only where that label's mask says so).
    :param drop_layers / drop_views: ablations (removed for every label).
    :returns: {label: result dict in the `gene_graph_benchmark` format, calibrated=True}.
    """
    import torch
    import torch.nn.functional as F
    cfg = {**DEFAULTS, **(cfg or {})}
    torch.manual_seed(seed)
    np.random.seed(seed)
    dev = torch.device(device if torch.cuda.is_available() else "cpu")
    col_keep = ~np.isin(gg.col_view, list(drop_views))
    views = _prep(gg, col_keep)
    vidx = {v: i for i, (v, *_r) in enumerate(views)}
    xs = [torch.tensor(A, device=dev) for _v, A, _m, _c in views]
    flags = torch.tensor(np.stack([m for _v, _A, m, _c in views], 1), device=dev)
    all_layers = sorted(gg.edges)
    type_of = {k: i for i, k in enumerate(all_layers)}

    # circularity groups: one trunk pass each, with its forbidden layers removed and columns blanked
    groups = {}
    for t in tasks:
        bad_cols = tuple(sorted(set(gg.col_name[~t.cols])))
        layers = tuple(sorted(set(t.layers) - set(drop_layers)))
        groups.setdefault((bad_cols, layers), []).append(t)
    passes = []
    for (bad_cols, layers), ts in groups.items():
        xg = xs
        if bad_cols:
            xg = []
            for (v, A, _m, cm) in views:
                names = gg.col_name[cm]
                keep = torch.tensor(~np.isin(names, bad_cols), device=dev, dtype=torch.float32)
                xg.append(xs[vidx[v]] * keep[None, :])
        ei, et, ew = _edges(gg, layers, type_of)
        passes.append((xg, torch.tensor(ei, device=dev), torch.tensor(et, device=dev), torch.tensor(ew, device=dev),
                       ts))

    # heads, targets, train / validation genes per label
    heads_spec, info = {}, {}
    for i, t in enumerate(tasks):
        classes = classes_of_task(t)
        key = f"h{i}"
        heads_spec[key] = len(classes) if t.kind == "categorical" else 1
        lab = t.train & pd.notna(t.y)
        vf = G.inner_folds(gg, lab, cfg["val_folds"], 1000 + seed)
        val = lab & (vf == cfg["val_fold"])
        trn = lab & ~val
        yi = np.full(gg.n, -1, np.int64)
        for j, c in enumerate(classes):
            yi[(t.y == c) & pd.notna(t.y)] = j
        info[t.label] = dict(key=key, classes=classes, trn=torch.tensor(np.flatnonzero(trn), device=dev),
                             val=torch.tensor(np.flatnonzero(val), device=dev),
                             test=np.flatnonzero(t.test & pd.notna(t.y)), y=torch.tensor(yi, device=dev),
                             task=t, train_idx=np.flatnonzero(lab))
        if t.kind == "categorical":
            cnt = np.bincount(yi[trn], minlength=len(classes)).astype(np.float32)
            wcls = np.where(cnt > 0, cnt.sum() / np.maximum(cnt, 1) / len(classes), 0.0)
            info[t.label]["w"] = torch.tensor(wcls, device=dev)
        else:
            pos = float((yi[trn] == 1).sum())
            info[t.label]["prior"] = pos / max(1.0, float(trn.sum()))
            info[t.label]["pos_weight"] = torch.tensor((trn.sum() - pos) / max(pos, 1.0), device=dev)

    view_on = torch.ones(len(views), device=dev)
    model = build_model(views, len(all_layers), heads_spec, cfg).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=cfg["lr"], weight_decay=cfg["weight_decay"])

    def logits_all(train: bool):
        model.train(train)
        out = {}
        for xg, ei, et, ew, ts in passes:
            h = model(xg, flags, view_on, ei, et, ew)
            for t in ts:
                out[t.label] = model.heads[info[t.label]["key"]](h)
        return out

    def loss_of(z, inf, idx):
        y = inf["y"][idx]
        if inf["task"].kind == "categorical":
            return F.cross_entropy(z[idx], y, weight=inf["w"])
        s = z[idx, 0]
        if not inf["task"].pu:
            return F.binary_cross_entropy_with_logits(s, y.float(), pos_weight=inf["pos_weight"])
        # nnPU (Kiryo 2017): positives vs unlabelled, prior = labelled positive share
        p, u = s[y == 1], s[y != 1]
        pi = inf["prior"]
        if len(p) == 0 or len(u) == 0:
            return s.sum() * 0
        r_pos = F.softplus(-p).mean()
        r_pos_as_neg = F.softplus(p).mean()
        r_unl_as_neg = F.softplus(u).mean()
        neg = r_unl_as_neg - pi * r_pos_as_neg
        return pi * r_pos + torch.clamp(neg, min=0)

    best, best_state, wait, epoch = np.inf, None, 0, 0
    # per-head early stopping: each head keeps its logits from its own best validation epoch, and training
    # ends when every head has gone `patience` epochs without improving
    hb = {lab: np.inf for lab in info}
    hwait = {lab: 0 for lab in info}
    hz = {}
    for epoch in range(cfg["max_epochs"]):
        opt.zero_grad()
        z = logits_all(True)
        loss = sum(loss_of(z[lab], inf, inf["trn"]) for lab, inf in info.items() if len(inf["trn"]))
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        with torch.no_grad():
            z = logits_all(False)
            per = {lab: loss_of(z[lab], inf, inf["val"]).item() for lab, inf in info.items() if len(inf["val"])}
            vl = float(sum(per.values()))
        if cfg["per_head_stop"]:
            for lab in info:
                if lab not in per or per[lab] < hb[lab] - 1e-4:
                    hb[lab], hwait[lab] = per.get(lab, hb[lab]), 0
                    hz[lab] = z[lab].detach().clone()
                else:
                    hwait[lab] += 1
            if all(w >= cfg["patience"] for w in hwait.values()):
                break
            continue
        if vl < best - 1e-4:
            best, wait = vl, 0
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            wait += 1
            if wait >= cfg["patience"]:
                break
    if cfg["per_head_stop"]:
        z = hz
        best = float(sum(v for v in hb.values() if np.isfinite(v)))
    else:
        model.load_state_dict(best_state)
        with torch.no_grad():
            z = logits_all(False)
    out = {}
    for lab, inf in info.items():
        zz = z[lab].detach()
        if not torch.isfinite(zz).all():           # a head that diverged: its calls are uniform, and said so
            log(f"graph transformer: non-finite logits for {lab}; replaced by 0 (uniform)")
            zz = torch.nan_to_num(zz, nan=0.0, posinf=0.0, neginf=0.0)
        T = _temperature(zz, inf)
        if inf["task"].kind == "categorical":
            P = torch.softmax(zz / T, dim=1).cpu().numpy()
        else:
            p = torch.sigmoid(zz[:, 0] / T).cpu().numpy()
            P = np.c_[1 - p, p]
        r = {"oof": None, "P": P[inf["test"]], "classes": inf["classes"], "calibrated": True,
             "train_idx": inf["train_idx"], "test_idx": inf["test"], "temperature": float(T),
             "epochs": epoch + 1, "val_loss": best, "P_all": P.astype(np.float32)}
        if cfg["isotonic"]:
            cert_all = _isotonic_certainty(P, inf)
            r["cert"] = cert_all[inf["test"]]
            r["cert_all"] = cert_all.astype(np.float32)
        out[lab] = r
    log(f"graph transformer: {len(tasks)} labels, {len(passes)} circularity passes, {epoch + 1} epochs, "
        f"validation loss {best:.3f}")
    return out


def _isotonic_certainty(P: np.ndarray, inf) -> np.ndarray:
    """Certainty of each gene's call from an isotonic map fitted on the validation fold (Infer's rule):
    categorical -- top-class probability -> chance the top class is right; binary -- P(positive) -> chance
    the gene is positive. Falls back to the temperature-scaled probability when the fold is too small."""
    from sklearn.isotonic import IsotonicRegression
    P = np.nan_to_num(P, nan=1.0 / P.shape[1])
    val = inf["val"].cpu().numpy()
    y = inf["y"].cpu().numpy()
    if inf["task"].kind == "categorical":
        conf, right = P.max(axis=1), (P.argmax(axis=1) == y)
    else:
        conf, right = P[:, 1], (y == 1)
    if len(val) < 10 or len(np.unique(right[val])) < 2:
        return conf
    iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(conf[val], right[val].astype(float))
    return iso.predict(conf)


def _temperature(z, inf) -> float:
    """One temperature per head minimising the validation negative log-likelihood (Guo 2017)."""
    import torch
    import torch.nn.functional as F
    idx = inf["val"]
    if len(idx) < 5:
        return 1.0
    y = inf["y"][idx]
    zz = z[idx]
    logt = torch.zeros(1, device=z.device, requires_grad=True)
    opt = torch.optim.LBFGS([logt], lr=0.1, max_iter=100)

    def closure():
        opt.zero_grad()
        T = torch.exp(logt)
        if inf["task"].kind == "categorical":
            loss = F.cross_entropy(zz / T, y)
        else:
            loss = F.binary_cross_entropy_with_logits(zz[:, 0] / T, (y == 1).float())
        loss.backward()
        return loss
    opt.step(closure)
    t = float(torch.exp(logt).clamp(0.05, 20).item())
    return t if np.isfinite(t) else 1.0


def classes_of_task(t: G.Task) -> list:
    """Same class order as `gene_graph_benchmark.classes_of` (kept here to avoid importing sklearn code)."""
    y = t.y[t.train & pd.notna(t.y)]
    if t.kind == "binary":
        neg = [c for c in pd.unique(y) if c != t.positive]
        return [neg[0] if neg else "other", t.positive]
    return list(pd.Series(y).value_counts().index)
