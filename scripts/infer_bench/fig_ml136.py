"""Ledger item 136 figure: the graph transformer against Infer and the baselines, ablations, calibration.

Plots only. Every number comes from `parascape.gene_graph_benchmark` (score_table -> scores.csv written by
`ml136_run.py score`, then `headline`, `ablations`, `kept` here). Run in the spacr env:

    python scripts/infer_bench/fig_ml136.py --run /media/carruthers/mnt2/parascape/ml136/run \
        --out /media/carruthers/mnt3/claude/parascape-paper/ml_inference --version v1
"""
from __future__ import annotations

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import spacr_figstyle as sfs  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

from parascape import gene_graph_benchmark as B  # noqa: E402

METHODS = [("shuffled", "gt", "shuffled labels (ref.)"), ("infer", None, "Infer (incumbent)"),
           ("lp:union", None, "label propagation, weighted union"), ("hgb", None, "boosted trees"),
           ("logreg", None, "logistic regression"), ("esm_logreg", None, "ESM-2 / structure only"),
           ("gt", None, "graph transformer")]
SHORT = {"shuffled labels (ref.)": "shuffled", "Infer (incumbent)": "Infer", "label propagation, weighted union": "LP",
         "boosted trees": "HGB", "logistic regression": "LR", "ESM-2 / structure only": "ESM", "graph transformer": "GT"}
SPLITS = [("family", "families"), ("held-out", "held-out")]
FONT_DIR = os.path.expanduser("~/.local/share/fonts")


def short_label(s: str) -> str:
    return (s.replace("interaction module (STRING, measured in Toxoplasma)", "STRING module (measured)")
             .replace("interaction module (STRING, copied by orthology)", "STRING module (orthology)")
             .replace("complex (CORUM human, copied by orthology)", "CORUM complex (orthology)")
             .replace("hyperLOPIT niche (copied by orthology)", "hyperLOPIT niche (orthology)")
             .replace("KEGG pathway (copied by orthology)", "KEGG pathway (orthology)")
             .replace("enzymatic function (EC class)", "EC class")
             .replace("host-facing (evidence-backed negatives)", "host-facing (evidence negatives)")
             .replace("dated: localisation (9 coarse)", "dated: localisation")
             .replace("GO: interaction with host", "GO: host interaction"))


def matrix(T: pd.DataFrame, split: str, labels: list, methods=None) -> np.ndarray:
    methods = methods or METHODS
    M = np.full((len(labels), len(methods)), np.nan)
    for j, (m, src, _name) in enumerate(methods):
        if m == "shuffled":
            sub = T[(T["method"] == src) & (T["split"] == "shuffled")]
        else:
            sub = T[(T["method"] == m) & (T["split"] == split)]
        v = sub.groupby("label")["auprc"].mean()
        M[:, j] = [v.get(lab, np.nan) for lab in labels]
    return M


def draw(run: str, out: str, version: str) -> None:
    T = pd.read_csv(os.path.join(run, "scores.csv"))
    K = B.kept(T, "gt")
    A = B.ablations(T)
    H = B.headline(T)
    order_type = ["location", "host-facing", "function", "complex / module", "cell-cycle phase", "phenotype"]
    lab = T[(T["split"] == "held-out") & (T["method"] == "gt")][["label", "type", "group"]].drop_duplicates()
    lab["o"] = lab["type"].map({t: i for i, t in enumerate(order_type)})
    direct = lab[lab["group"] == "direct"].sort_values(["o", "label"])["label"].tolist()
    ortho = lab[lab["group"] == "orthology"].sort_values(["o", "label"])["label"].tolist()
    rows = direct + ortho

    from matplotlib import font_manager
    for fn in ("OpenSans-Regular.ttf", "OpenSans-Light.ttf", "OpenSans-SemiBold.ttf", "OpenSans-Bold.ttf"):
        path = os.path.join(FONT_DIR, fn)
        try:
            font_manager.fontManager.addfont(path)
        except (OSError, RuntimeError):      # missing or not a font file: Open Sans falls back
            pass
    sfs.apply_style()
    W, Hh = 7.2, 11.4
    fig = sfs.figure(W, Hh)
    cell = 0.30
    nr = len(rows)
    top = Hh - 1.0
    bottom_a = top - cell * nr
    # A: held-out AUPRC, labels x methods
    M = matrix(T, "held-out", rows)
    axA = sfs.heatmap_axes(fig, 2.3, bottom_a, len(METHODS), nr, cell_in=cell)
    axA.imshow(M, cmap="Blues", norm=Normalize(0, 1), alpha=sfs.ALPHA, aspect="auto")
    for i in range(nr):
        best = np.nanargmax(M[i, 1:]) + 1 if np.isfinite(M[i, 1:]).any() else -1
        for j in range(len(METHODS)):
            if np.isfinite(M[i, j]):
                axA.text(j, i, f"{M[i, j]:.2f}".lstrip("0") if M[i, j] < 1 else "1.0", ha="center",
                         va="center", fontsize=8, fontweight="bold" if j == best else "light",
                         color="white" if M[i, j] > 0.7 else "black")
    axA.set_xticks(range(len(METHODS)))
    axA.set_xticklabels([SHORT[n] for *_r, n in METHODS], rotation=90)
    axA.get_xticklabels()[0].set_color(sfs.CONTROL)
    axA.xaxis.set_ticks_position("top")
    axA.set_yticks(range(nr))
    axA.set_yticklabels([short_label(r) for r in rows])
    axA.axhline(len(direct) - 0.5, color="black", lw=0.8)
    sfs.panel_letter(fig, axA, "A", dx_in=2.25)

    # B: graph transformer minus Infer, per split; "kept" marks the labels that pass the rule
    D = np.full((nr, len(SPLITS)), np.nan)
    for j, (sp, _n) in enumerate(SPLITS):
        g = T[(T["method"] == "gt") & (T["split"] == sp)].groupby("label")["auprc"].mean()
        i_ = T[(T["method"] == "infer") & (T["split"] == sp)].groupby("label")["auprc"].mean()
        D[:, j] = [g.get(r, np.nan) - i_.get(r, np.nan) for r in rows]
    left_b = 2.3 + cell * len(METHODS) + 0.3
    axB = sfs.heatmap_axes(fig, left_b, bottom_a, len(SPLITS), nr, cell_in=cell)
    lim = 0.3
    axB.imshow(D, cmap=sfs.diverging_cmap(), norm=sfs.centred_norm(-lim, 0, lim), alpha=sfs.ALPHA, aspect="auto")
    kept = set(K.loc[K["kept"], "label"])
    for i in range(nr):
        for j in range(len(SPLITS)):
            if np.isfinite(D[i, j]):
                axB.text(j, i, f"{D[i, j]:+.2f}".replace("0.", "."), ha="center", va="center", fontsize=8)
    axB.set_xticks(range(len(SPLITS)))
    axB.set_xticklabels([n for _s, n in SPLITS], rotation=90)
    axB.xaxis.set_ticks_position("top")
    axB.set_yticks(range(nr))
    axB.set_yticklabels(["kept" if r in kept else "" for r in rows], color=sfs.BLUE)
    axB.yaxis.set_ticks_position("right")
    axB.axhline(len(direct) - 0.5, color="black", lw=0.8)
    sfs.panel_letter(fig, axB, "B", dx_in=0.15)

    # dated-forward labels: graph transformer and Infer (written under B; numbers from the table)
    dated_rows = sorted(r for r in T["label"].unique() if r.startswith("dated: "))
    for k, r in enumerate(dated_rows):
        g = T[(T["method"] == "gt") & (T["label"] == r)]["auprc"]
        i_ = T[(T["method"] == "infer") & (T["label"] == r)]["auprc"].mean()
        fig.text(2.3 / W, (bottom_a - 0.22 - 0.17 * k) / Hh,
                 f"dated-forward (2020), {short_label(r)[7:]}: GT {g.mean():.2f} (sd {g.std(ddof=1):.2f}), "
                 f"Infer {i_:.2f}", fontsize=8)

    # C / D: ablations, mean change in held-out AUPRC over the direct labels, one point per seed
    Ad = A[A["label"].isin(direct)]
    per_seed = Ad.groupby(["ablation", "seed"])["delta"].mean().reset_index()
    allv = per_seed["delta"].to_numpy()
    lo, hi = np.floor(min(allv.min(), -0.02) * 50) / 50, np.ceil(max(allv.max(), 0.02) * 50) / 50
    row_h = 1.3
    y2 = bottom_a - 2.0
    y3 = y2 - row_h - 1.35
    for (letter, ybase, pick, colour) in (("C", y2, lambda a: not a.startswith("no-view"), sfs.NAVY),
                                         ("D", y3, lambda a: a.startswith("no-view"), sfs.TEAL)):
        sub = per_seed[per_seed["ablation"].map(pick)]
        order = sub.groupby("ablation")["delta"].mean().sort_values().index.tolist()
        data = [sub[sub["ablation"] == a]["delta"].to_numpy() for a in order]
        ax = sfs.cond_axes(fig, 0.75, ybase, len(order), row_h)
        ax.set_ylim(lo, hi)
        sfs.cond_plot(ax, data, colors=[colour] * len(order))
        ax.axhline(0, color="black", lw=0.6, ls=":", alpha=0.6)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels([(a.split(":", 1)[-1] if ":" in a else "every layer").replace("_", " ") for a in order],
                           rotation=90)
        ax.set_ylabel("change in AUPRC")
        sfs.panel_letter(fig, ax, letter)

    # E / F: error rate and coverage of calls at certainty >= 0.8 per method (held-out, direct labels)
    Hd = H[(H["split"] == "held-out") & H["label"].isin(direct)]
    ms = [m for m, _s, _n in METHODS[1:]]
    names = [SHORT[n] for _m, _s, n in METHODS[1:]]
    for letter, ybase, col, ylab in (("E", y2, "error_at_0.8", "error rate of calls"),
                                     ("F", y3, "coverage_at_0.8", "share of genes called")):
        vals = [Hd[Hd["method"] == m][col].dropna().to_numpy() for m in ms]
        ax = sfs.cond_axes(fig, W - 0.35 - sfs.SLOT_IN * len(ms), ybase, len(ms), row_h)
        ax.set_ylim(0, 1)
        sfs.cond_plot(ax, vals, colors=[sfs.CONTROL] + [sfs.LIGHTBLUE] * (len(ms) - 2) + [sfs.BLUE], control=0)
        ax.set_xticks(range(len(ms)))
        ax.set_xticklabels(names, rotation=90)
        ax.set_ylabel(ylab)
        sfs.panel_letter(fig, ax, letter)

    os.makedirs(out, exist_ok=True)
    stem = os.path.join(out, f"ml_inference_{version}")
    probs = sfs.check_figure(fig)
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".svg")
    # source data
    H.to_csv(stem + "_source_headline.csv", index=False)
    A.to_csv(stem + "_source_ablations.csv", index=False)
    K.to_csv(stem + "_source_kept.csv", index=False)
    B.by_type(T).to_csv(stem + "_source_by_type.csv", index=False)
    print("check_figure:", probs)


METHODS_V2 = [("shuffled", "gt2", "shuffled labels (ref.)"), ("infer", None, "Infer (incumbent)"),
              ("lp:union", None, "label propagation, weighted union"), ("hgb", None, "boosted trees"),
              ("logreg", None, "logistic regression"), ("esm_logreg", None, "ESM-2 / structure only"),
              ("gt", None, "graph transformer"), ("gt2", None, "graph transformer v2")]
SHORT["graph transformer v2"] = "GT2"


def pooled_calls(T: pd.DataFrame, methods, labels, split: str = "held-out") -> pd.DataFrame:
    """Calls at certainty >= 0.8 pooled over labels and seeds: calls, wrong, error rate, coverage (from the
    module's per-task `n_certain`, `error_at_0.8`, `n_test`)."""
    t = T[(T["split"] == split) & T["label"].isin(labels) & T["method"].isin(methods)].copy()
    t["wrong"] = t["n_certain"] * t["error_at_0.8"].fillna(0)
    g = t.groupby("method")[["n_certain", "wrong", "n_test"]].sum()
    g["error"] = g["wrong"] / g["n_certain"].clip(lower=1)
    g["coverage"] = g["n_certain"] / g["n_test"]
    return g.reindex(methods).reset_index()


def draw_v2(run: str, out: str, version: str) -> None:
    """v2: graph transformer v2 and the seeded keep rule for the logistic arm."""
    T = pd.read_csv(os.path.join(run, "scores.csv"))
    K2, KL = B.kept(T, "gt2"), B.kept(T, "logreg")
    A = B.ablations(T, reference="gt2")
    H = B.headline(T)
    order_type = ["location", "host-facing", "function", "complex / module", "cell-cycle phase", "phenotype"]
    lab = T[(T["split"] == "held-out") & (T["method"] == "gt2")][["label", "type", "group"]].drop_duplicates()
    lab["o"] = lab["type"].map({t: i for i, t in enumerate(order_type)})
    direct = lab[lab["group"] == "direct"].sort_values(["o", "label"])["label"].tolist()
    ortho = lab[lab["group"] == "orthology"].sort_values(["o", "label"])["label"].tolist()
    rows = direct + ortho
    from matplotlib import font_manager
    for fn in ("OpenSans-Regular.ttf", "OpenSans-Light.ttf", "OpenSans-SemiBold.ttf", "OpenSans-Bold.ttf"):
        try:
            font_manager.fontManager.addfont(os.path.join(FONT_DIR, fn))
        except (OSError, RuntimeError):
            pass
    sfs.apply_style()
    W, Hh = 7.2, 8.9
    fig = sfs.figure(W, Hh)
    cell, nr = 0.30, len(rows)
    top = Hh - 1.0
    bottom_a = top - cell * nr
    M = matrix(T, "held-out", rows, METHODS_V2)
    axA = sfs.heatmap_axes(fig, 2.3, bottom_a, len(METHODS_V2), nr, cell_in=cell)
    axA.imshow(M, cmap="Blues", norm=Normalize(0, 1), alpha=sfs.ALPHA, aspect="auto")
    for i in range(nr):
        best = np.nanargmax(M[i, 1:]) + 1 if np.isfinite(M[i, 1:]).any() else -1
        for j in range(len(METHODS_V2)):
            if np.isfinite(M[i, j]):
                axA.text(j, i, f"{M[i, j]:.2f}".lstrip("0") if M[i, j] < 1 else "1.0", ha="center", va="center",
                         fontsize=8, fontweight="bold" if j == best else "light",
                         color="white" if M[i, j] > 0.7 else "black")
    axA.set_xticks(range(len(METHODS_V2)))
    axA.set_xticklabels([SHORT[n] for *_r, n in METHODS_V2], rotation=90)
    axA.get_xticklabels()[0].set_color(sfs.CONTROL)
    axA.xaxis.set_ticks_position("top")
    axA.set_yticks(range(nr))
    axA.set_yticklabels([short_label(r) for r in rows])
    axA.axhline(len(direct) - 0.5, color="black", lw=0.8)
    sfs.panel_letter(fig, axA, "A", dx_in=2.25)

    # B: GT2 and LR minus Infer per split (mean over 5 seeds); markers = passes the keep rule
    cols = [("gt2", "family"), ("gt2", "held-out"), ("logreg", "family"), ("logreg", "held-out")]
    D = np.full((nr, len(cols)), np.nan)
    for j, (m, sp) in enumerate(cols):
        g = T[(T["method"] == m) & (T["split"] == sp)].groupby("label")["auprc"].mean()
        i_ = T[(T["method"] == "infer") & (T["split"] == sp)].groupby("label")["auprc"].mean()
        D[:, j] = [g.get(r, np.nan) - i_.get(r, np.nan) for r in rows]
    left_b = 2.3 + cell * len(METHODS_V2) + 0.3
    axB = sfs.heatmap_axes(fig, left_b, bottom_a, len(cols), nr, cell_in=cell)
    axB.imshow(D, cmap=sfs.diverging_cmap(), norm=sfs.centred_norm(-0.3, 0, 0.3), alpha=sfs.ALPHA, aspect="auto")
    for i in range(nr):
        for j in range(len(cols)):
            if np.isfinite(D[i, j]):
                axB.text(j, i, f"{D[i, j]:+.2f}".replace("0.", "."), ha="center", va="center", fontsize=8)
    axB.set_xticks(range(len(cols)))
    axB.set_xticklabels([f"{'GT2' if m == 'gt2' else 'LR'} {'families' if sp == 'family' else 'held-out'}"
                         for m, sp in cols], rotation=90)
    axB.xaxis.set_ticks_position("top")
    k2, kl = set(K2.loc[K2["kept"], "label"]), set(KL.loc[KL["kept"], "label"])
    axB.set_yticks(range(nr))
    axB.set_yticklabels([" + ".join(x for x, s_ in (("GT2", k2), ("LR", kl)) if r in s_) for r in rows],
                        color=sfs.BLUE)
    axB.yaxis.set_ticks_position("right")
    axB.axhline(len(direct) - 0.5, color="black", lw=0.8)
    axB.axvline(1.5, color="black", lw=0.8)
    sfs.panel_letter(fig, axB, "B", dx_in=0.15)
    for k, r in enumerate(sorted(x for x in T["label"].unique() if x.startswith("dated: "))):
        g = T[(T["method"] == "gt2") & (T["label"] == r)]["auprc"]
        lr = T[(T["method"] == "logreg") & (T["label"] == r)]["auprc"]
        i_ = T[(T["method"] == "infer") & (T["label"] == r)]["auprc"]
        fig.text(2.3 / W, (bottom_a - 0.22 - 0.17 * k) / Hh,
                 f"dated-forward (2020), {short_label(r)[7:]}: GT2 {g.mean():.2f} (sd {g.std(ddof=1):.2f}), "
                 f"LR {lr.mean():.2f}, Infer {i_.mean():.2f}", fontsize=8)

    # C: GT2 ablations; D / E: calls at certainty >= 0.8 pooled over the direct labels and seeds
    row_h = 1.3
    y2 = bottom_a - 2.25
    Ad = A[A["label"].isin(direct)]
    per_seed = Ad.groupby(["ablation", "seed"])["delta"].mean().reset_index()
    order = per_seed.groupby("ablation")["delta"].mean().sort_values().index.tolist()
    data = [per_seed[per_seed["ablation"] == a]["delta"].to_numpy() for a in order]
    if not order:                                   # ablations not run yet: an empty slot keeps the layout
        order, data = ["(not run)"], [np.zeros(0)]
    axC = sfs.cond_axes(fig, 0.75, y2, len(order), row_h)
    allv = np.concatenate(data + [np.zeros(1)])
    axC.set_ylim(np.floor(min(allv.min(), -0.02) * 50) / 50, np.ceil(max(allv.max(), 0.02) * 50) / 50)
    sfs.cond_plot(axC, data, colors=[sfs.NAVY] * len(order))
    axC.axhline(0, color="black", lw=0.6, ls=":", alpha=0.6)
    axC.set_xticks(range(len(order)))
    axC.set_xticklabels([a.replace("no-", "no ").replace("cofitness", "co-fitness v2") for a in order], rotation=90)
    axC.set_ylabel("change in AUPRC")
    sfs.panel_letter(fig, axC, "C")
    ms = [m for m, _s, _n in METHODS_V2[1:]]
    names = [SHORT[n] for _m, _s, n in METHODS_V2[1:]]
    P = pooled_calls(T, ms, direct)
    x0 = 0.75 + sfs.SLOT_IN * len(order) + 0.95
    for k, (letter, col, ylab) in enumerate((("D", "error", "error rate of calls"),
                                             ("E", "coverage", "share of genes called"))):
        ax = sfs.cond_axes(fig, x0 + k * (sfs.SLOT_IN * len(ms) + 0.8), y2, len(ms), row_h)
        ax.set_ylim(0, 0.3 if col == "error" else 0.1)
        sfs.cond_plot(ax, [np.array([v]) for v in P[col].to_numpy()],
                      colors=[sfs.CONTROL] + [sfs.LIGHTBLUE] * (len(ms) - 3) + [sfs.BLUE, sfs.BLUE], control=0,
                      points=False)
        ax.set_xticks(range(len(ms)))
        ax.set_xticklabels(names, rotation=90)
        ax.set_ylabel(ylab)
        sfs.panel_letter(fig, ax, letter)

    os.makedirs(out, exist_ok=True)
    stem = os.path.join(out, f"ml_inference_{version}")
    probs = sfs.check_figure(fig)
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".svg")
    T.to_csv(stem + "_source_scores.csv", index=False)
    H.to_csv(stem + "_source_headline.csv", index=False)
    A.to_csv(stem + "_source_ablations.csv", index=False)
    pd.concat([K2.assign(method="gt2"), KL.assign(method="logreg")]).to_csv(stem + "_source_kept.csv", index=False)
    P.to_csv(stem + "_source_pooled_calls.csv", index=False)
    B.by_type(T).to_csv(stem + "_source_by_type.csv", index=False)
    print("check_figure:", probs)


SHORT.update({"XGBoost": "XGB", "graph transformer (stack base)": "GT2s", "combined (stack)": "stack"})


def draw_v3(run: str, out: str, version: str) -> None:
    """v3: the XGBoost arm and the nested-CV combined model (best of three combiners) against every single method."""
    T = pd.read_csv(os.path.join(run, "scores.csv"))
    stacks = [m for m in B.STACK_METHODS if m in set(T["method"])]
    held = T[(T["split"] == "held-out") & T["group"].eq("direct")]
    best_stack = held[held["method"].isin(stacks)].groupby("method")["auprc"].mean().idxmax() if stacks else None
    methods = [("shuffled", best_stack or "gt2", "shuffled labels (ref.)"), ("infer", None, "Infer (incumbent)"),
               ("lp:union", None, "label propagation, weighted union"), ("hgb", None, "boosted trees"),
               ("logreg", None, "logistic regression"), ("xgb", None, "XGBoost"),
               ("esm_logreg", None, "ESM-2 / structure only"), ("gt2s", None, "graph transformer (stack base)")]
    if best_stack:
        methods.append((best_stack, None, "combined (stack)"))
    KS = B.kept_vs_best(T, best_stack) if best_stack else pd.DataFrame(columns=["label", "kept"])
    H = B.headline(T)
    lab = held[held["method"] == "logreg"][["label", "type"]].drop_duplicates()
    order_type = ["location", "host-facing", "function", "complex / module", "cell-cycle phase", "phenotype"]
    lab["o"] = lab["type"].map({t: i for i, t in enumerate(order_type)})
    rows = lab.sort_values(["o", "label"])["label"].tolist()
    from matplotlib import font_manager
    for fn in ("OpenSans-Regular.ttf", "OpenSans-Light.ttf", "OpenSans-SemiBold.ttf", "OpenSans-Bold.ttf"):
        try:
            font_manager.fontManager.addfont(os.path.join(FONT_DIR, fn))
        except (OSError, RuntimeError):
            pass
    sfs.apply_style()
    W, Hh = 7.2, 9.6
    fig = sfs.figure(W, Hh)
    cell, nr = 0.30, len(rows)
    top = Hh - 1.0
    bottom_a = top - cell * nr
    M = matrix(T, "held-out", rows, methods)
    axA = sfs.heatmap_axes(fig, 2.3, bottom_a, len(methods), nr, cell_in=cell)
    axA.imshow(M, cmap="Blues", norm=Normalize(0, 1), alpha=sfs.ALPHA, aspect="auto")
    for i in range(nr):
        best = np.nanargmax(M[i, 1:]) + 1 if np.isfinite(M[i, 1:]).any() else -1
        for j in range(len(methods)):
            if np.isfinite(M[i, j]):
                axA.text(j, i, f"{M[i, j]:.2f}".lstrip("0") if M[i, j] < 1 else "1.0", ha="center", va="center",
                         fontsize=8, fontweight="bold" if j == best else "light",
                         color="white" if M[i, j] > 0.7 else "black")
    axA.set_xticks(range(len(methods)))
    axA.set_xticklabels([SHORT[n] for *_r, n in methods], rotation=90)
    axA.get_xticklabels()[0].set_color(sfs.CONTROL)
    axA.xaxis.set_ticks_position("top")
    axA.set_yticks(range(nr))
    axA.set_yticklabels([short_label(r) for r in rows])
    sfs.panel_letter(fig, axA, "A", dx_in=2.25)
    # B: stack minus the best single method (its mean), family split and held-out genes; "kept" = passes
    cols = ["family", "held-out"]
    D = np.full((nr, 2), np.nan)
    for j, sp in enumerate(cols):
        st = T[(T["method"] == best_stack) & (T["split"] == sp)].groupby("label")["auprc"].mean()
        bs = T[T["method"].isin(B.STACK_BASES) & (T["split"] == sp)].groupby(["label", "method"])["auprc"].mean()
        bs = bs.groupby("label").max()
        D[:, j] = [st.get(r, np.nan) - bs.get(r, np.nan) for r in rows]
    left_b = 2.3 + cell * len(methods) + 0.3
    axB = sfs.heatmap_axes(fig, left_b, bottom_a, 2, nr, cell_in=cell)
    axB.imshow(D, cmap=sfs.diverging_cmap(), norm=sfs.centred_norm(-0.15, 0, 0.15), alpha=sfs.ALPHA, aspect="auto")
    for i in range(nr):
        for j in range(2):
            if np.isfinite(D[i, j]):
                axB.text(j, i, f"{D[i, j]:+.2f}".replace("0.", "."), ha="center", va="center", fontsize=8)
    axB.set_xticks([0, 1])
    axB.set_xticklabels(["families", "held-out"], rotation=90)
    axB.xaxis.set_ticks_position("top")
    kept = set(KS.loc[KS["kept"].astype(bool), "label"]) if len(KS) else set()
    axB.set_yticks(range(nr))
    axB.set_yticklabels(["kept" if r in kept else "" for r in rows], color=sfs.BLUE)
    axB.yaxis.set_ticks_position("right")
    sfs.panel_letter(fig, axB, "B", dx_in=0.15)
    # C: the combiner's weights per label (held-out, mean over seeds)
    Wt = B.stack_weights(run, best_stack, "held-out") if best_stack else pd.DataFrame()
    y2 = bottom_a - 2.45
    if len(Wt):
        bases = [b for b in B.STACK_BASES if b in Wt.columns]
        Wm = Wt.reindex(rows)[bases].to_numpy(float)
        Wm = Wm / np.nansum(Wm, axis=1, keepdims=True).clip(1e-9)
        axC = sfs.heatmap_axes(fig, 2.3, y2 - cell * nr + 1.3, len(bases), nr, cell_in=cell)
        axC.imshow(Wm, cmap="Blues", norm=Normalize(0, 1), alpha=sfs.ALPHA, aspect="auto")
        for i in range(nr):
            for j in range(len(bases)):
                if np.isfinite(Wm[i, j]) and Wm[i, j] >= 0.005:
                    axC.text(j, i, f"{Wm[i, j]:.2f}".lstrip("0"), ha="center", va="center", fontsize=8)
        names = {"infer": "Infer", "logreg": "LR", "xgb": "XGB", "hgb": "HGB", "lp:union": "LP",
                 "esm_logreg": "ESM", "gt2s": "GT2s"}
        axC.set_xticks(range(len(bases)))
        axC.set_xticklabels([names[b] for b in bases], rotation=90)
        axC.set_yticks(range(nr))
        axC.set_yticklabels([short_label(r) for r in rows])
        sfs.panel_letter(fig, axC, "C", dx_in=2.25)
        yD = y2 - cell * nr + 1.3
    else:
        yD = y2
    # D: calls at certainty >= 0.8 pooled over the direct labels and seeds
    ms = [m for m, _s, _n in methods[1:]]
    names_d = [SHORT[n] for _m, _s, n in methods[1:]]
    direct = held["label"].unique().tolist()
    P = pooled_calls(T, ms, direct)
    x0 = 2.3 + cell * 7 + 1.2
    for k, (letter, col, ylab) in enumerate((("D", "error", "error rate of calls"),
                                             ("E", "coverage", "share of genes called"))):
        ax = sfs.cond_axes(fig, x0, yD + (cell * nr - 2 * 1.2 - 1.0) / 2 + (1 - k) * (1.2 + 1.0) - 0.0, len(ms), 1.2)
        ax.set_ylim(0, 0.3 if col == "error" else 0.1)
        cl = [sfs.CONTROL] + [sfs.LIGHTBLUE] * (len(ms) - 2) + [sfs.BLUE]
        sfs.cond_plot(ax, [np.array([v]) for v in P[col].to_numpy()], colors=cl, control=0, points=False)
        ax.set_xticks(range(len(ms)))
        ax.set_xticklabels(names_d, rotation=90)
        ax.set_ylabel(ylab)
        sfs.panel_letter(fig, ax, letter)
    os.makedirs(out, exist_ok=True)
    stem = os.path.join(out, f"ml_inference_{version}")
    probs = sfs.check_figure(fig)
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".svg")
    T.to_csv(stem + "_source_scores.csv", index=False)
    H.to_csv(stem + "_source_headline.csv", index=False)
    KS.assign(method=best_stack).to_csv(stem + "_source_kept_stack.csv", index=False)
    if len(Wt):
        Wt.to_csv(stem + "_source_stack_weights.csv")
    P.to_csv(stem + "_source_pooled_calls.csv", index=False)
    print("check_figure:", probs, "stack:", best_stack)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", default="v1")
    a = ap.parse_args(argv)
    fn = draw_v3 if a.version >= "v3" else draw_v2 if a.version >= "v2" else draw
    fn(a.run, a.out, a.version)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
