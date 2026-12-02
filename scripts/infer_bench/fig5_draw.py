"""Paper figure 5: module rewiring between strain types, life stages and organisms (Einar, 2026-12-02).

Plots only: every number comes from fig5_rewiring.py (parascape.rewiring) in <data>/summary.

    python fig5_draw.py --data DIR --out DIR
"""
from __future__ import annotations

import argparse
import json
import re
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.expanduser("~/.claude/skills/spacr-graphs"))
import spacr_figstyle as sfs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

MAIN = {"strain": "strain_I_vs_II", "stage": "stage_tachy_vs_brady", "organism": "organism_tg_vs_pf"}
COND = {"strain_I_vs_II": ("type I", "type II"), "strain_I_vs_III": ("type I", "type III"),
        "strain_II_vs_III": ("type II", "type III"), "stage_tachy_vs_brady": ("tachyzoite", "bradyzoite"),
        "stage_tachy_vs_brady_all": ("tachyzoite", "bradyzoite"),
        "stage_tachy_vs_mero": ("tachyzoite", "merozoite"), "stage_brady_vs_mero": ("bradyzoite", "merozoite"),
        "organism_tg_vs_pf": ("T. gondii", "P. falciparum")}
TICK = {"strain_I_vs_II": "I vs II", "strain_I_vs_III": "I vs III", "strain_II_vs_III": "II vs III",
        "stage_tachy_vs_brady": "T vs B (II)", "stage_tachy_vs_brady_all": "T vs B (all)", "stage_tachy_vs_mero": "T vs M", "stage_brady_vs_mero": "B vs M",
        "organism_tg_vs_pf": "Tg vs Pf"}
TITLE = {"strain": "Strain type (tachyzoites)", "stage": "Life stage (type II)",
         "organism": "Organism (1:1 orthologues)"}
LEVEL_COLOUR = {"strain": sfs.BLUE, "stage": sfs.TEAL, "organism": sfs.NAVY}
CONTROLS = [("cytoplasmic ribosome", "ribosome"), ("proteasome", "proteasome"), ("CCT chaperonin", "CCT"),
            ("bradyzoite markers", "bradyzoite"), ("SRS family", "SRS family")]
GREY = sfs.CONTROL
PLURAL = {"tachyzoite": "tachyzoites", "bradyzoite": "bradyzoites", "merozoite": "merozoites"}


def div_cmap():
    return LinearSegmentedColormap.from_list("rw", ["#7A2E62", sfs.MAGENTA, "#FFFFFF", sfs.LIGHTBLUE, sfs.NAVY])


def load(data):
    sd = os.path.join(data, "summary")
    S = pd.read_csv(os.path.join(sd, "sets.csv"))
    G = pd.read_csv(os.path.join(sd, "genes.csv"))
    counts = json.load(open(os.path.join(data, "study_counts.json")))
    draws = {c: pd.read_csv(os.path.join(sd, f"draws_{c}.csv")) for c in COND
             if os.path.exists(os.path.join(sd, f"draws_{c}.csv"))}
    ami = {c: pd.read_csv(os.path.join(sd, f"ami_{c}.csv")) for c in COND
           if os.path.exists(os.path.join(sd, f"ami_{c}.csv"))}
    heat = {c: dict(np.load(os.path.join(sd, f"heatmap_{c}.npz"), allow_pickle=True)) for c in COND
            if os.path.exists(os.path.join(sd, f"heatmap_{c}.npz"))}
    return S, G, counts, draws, ami, heat


def wrap(s, n=34):
    words, lines, cur = str(s).split(), [], ""
    for w in words:
        if len(cur) + len(w) + 1 > n and cur:
            lines.append(cur)
            cur = w
        else:
            cur = f"{cur} {w}".strip()
    lines.append(cur)
    return "\n".join(lines)


def draw(data, out):
    sfs.apply_style()
    S, G, counts, draws, ami, heat = load(data)
    rng = np.random.default_rng(0)
    W, H = 8.0, 10.7
    fig = sfs.figure(W, H)
    left, gap = 0.62, 0.22
    numbers = {"study_counts": counts}

    # ---------------------------------------------------------------- A: controls vs the shuffled-study null
    hA, topA = 1.35, H - 0.35
    axesA = []
    x0 = left
    lo, hi = 0.0, 0.0
    for level, comp in MAIN.items():
        d = draws.get(comp)
        vals = []
        for key, _short in CONTROLS:
            for kind in ("shuffled", "observed"):
                v = d[(d["kind"] == "control") & (d["set"] == key) & (d["draw"] == kind)]["density_change"].to_numpy() \
                    if d is not None else np.array([])
                vals.append(v)
                if len(v):
                    lo, hi = min(lo, np.nanmin(v)), max(hi, np.nanmax(v))
        axesA.append((level, comp, vals))
    pad = 0.06 * (hi - lo)
    ylim = (lo - pad, hi + pad)
    for i, (level, comp, vals) in enumerate(axesA):
        ax = sfs.cond_axes(fig, x0, topA - hA, len(vals), hA)
        ax.set_ylim(*ylim)
        cols = [GREY if j % 2 == 0 else LEVEL_COLOUR[level] for j in range(len(vals))]
        data_ = [v if len(v) else np.array([np.nan]) for v in vals]
        ax.axhline(0, **sfs.REFLINE, zorder=0)
        sfs.cond_plot(ax, data_, colors=cols, kind="box", rng=rng)
        for j, v in enumerate(vals):
            if not len(v) or not np.isfinite(v).any():
                ax.text(j, ylim[0] + 0.5 * (ylim[1] - ylim[0]), "n/a", rotation=90, ha="center", va="center",
                        color=GREY, fontsize=sfs.SMALL_PT)
        ax.set_xticks([2 * k + 0.5 for k in range(len(CONTROLS))])
        ax.set_xticklabels([s for _k, s in CONTROLS], rotation=40, ha="right", rotation_mode="anchor")
        ax.set_title(TITLE[level], fontsize=sfs.FONT_PT, pad=3)
        if i == 0:
            ax.set_ylabel("Change in co-expression\nwithin the set (\u0394r)", labelpad=2)
            sfs.panel_letter(fig, ax, "A")
        else:
            ax.set_yticklabels([])
        for k in range(1, len(CONTROLS)):
            ax.axvline(2 * k - 0.5, color="#E0E0E0", lw=0.5, zorder=0)
        x0 += len(vals) * sfs.SLOT_IN + gap
        rows = S[(S["comparison"] == comp) & (S["kind"] == "control")]
        numbers.setdefault("controls", {})[comp] = rows[["set", "genes", "density_a", "density_b",
                                                         "density_change_b_minus_a", "density_change_null",
                                                         "z_density_change", "p_norm_density", "conservation",
                                                         "conservation_null", "z_conservation"]].to_dict("records")
    leg = [Patch(color=GREY, alpha=sfs.ALPHA, lw=0, label="studies shuffled between conditions")] + \
          [Patch(color=LEVEL_COLOUR[lv], alpha=sfs.ALPHA, lw=0, label=f"observed, {TITLE[lv].split(' (')[0].lower()}")
           for lv in MAIN]
    fig.legend(handles=leg, loc="upper left", bbox_to_anchor=(left / W - 0.01, (topA - hA - 0.62) / H), frameon=False,
               fontsize=sfs.SMALL_PT, handlelength=1.0, ncol=4, columnspacing=1.2)

    # ---------------------------------------------------------------- B: module co-expression in A vs B
    sq = 1.6
    topB = topA - hA - 1.05
    axB = []
    xb = left
    for i, (level, comp) in enumerate(MAIN.items()):
        ax = sfs.square_axes(fig, xb, topB - sq, sq)
        M = S[(S["comparison"] == comp) & (S["kind"] == "module")]
        a, b = COND[comp]
        rew = (M["q_norm"] < 0.05).to_numpy()              # members' co-expression neighbourhoods rewired
        size = 4 + 26 * np.sqrt(M["genes"].to_numpy() / 550.0)
        ax.scatter(M["density_a"][~rew], M["density_b"][~rew], s=size[~rew], color=sfs.BACKGROUND, alpha=sfs.ALPHA,
                   lw=0, zorder=2)
        ax.scatter(M["density_a"][rew], M["density_b"][rew], s=size[rew], color=LEVEL_COLOUR[level],
                   alpha=sfs.ALPHA, lw=0, zorder=3)
        h = heat.get(comp)
        if h is not None:
            r = M[M["set"].astype(int) == int(h["module"])]
            ax.scatter(r["density_a"], r["density_b"], s=60, facecolor="none", edgecolor="black", lw=0.8, zorder=4)
        lim_lo = min(M["density_a"].min(), M["density_b"].min())
        lim_hi = max(M["density_a"].max(), M["density_b"].max())
        p = 0.08 * (lim_hi - lim_lo)
        lims = (lim_lo - p, lim_hi + p)
        ax.plot(lims, lims, **sfs.REFLINE, zorder=1)
        ax.set_xlim(*lims)
        ax.set_ylim(*lims)
        ax.set_xlabel(f"Co-expression in {PLURAL.get(a, a)} (r)", labelpad=2)
        ax.set_ylabel(f"Co-expression in {PLURAL.get(b, b)} (r)", labelpad=2)
        if i == 0:
            sfs.panel_letter(fig, ax, "B")
        axB.append(ax)
        xb += sq + 0.65
        numbers.setdefault("modules", {})[comp] = {"modules": int(len(M)), "rewired_q05": int(rew.sum())}
    legB = [Line2D([], [], ls="", marker="o", ms=5, color=sfs.BACKGROUND, alpha=sfs.ALPHA, label="module, not rewired"),
            tuple(Line2D([], [], ls="", marker="o", ms=5, color=LEVEL_COLOUR[lv], alpha=sfs.ALPHA) for lv in MAIN),
            Line2D([], [], ls="", marker="o", ms=7, mfc="none", mec="black", label="shown in C"),
            Line2D([], [], **{**sfs.REFLINE, "lw": 0.8}, label="equal co-expression")]
    from matplotlib.legend_handler import HandlerTuple
    fig.legend(handles=legB, labels=["neighbourhood kept", "neighbourhood rewired (q < 0.05)", "shown in C", "equal"],
               loc="upper left", bbox_to_anchor=(left / W - 0.01, (topB - sq - 0.5) / H), frameon=False,
               fontsize=sfs.SMALL_PT, handlelength=2.2, ncol=4, columnspacing=1.2, handler_map={tuple: HandlerTuple(ndivide=None)})

    # ---------------------------------------------------------------- C: the most rewired module per level
    topC = topB - sq - 1.15
    xc = left
    cmap = div_cmap()
    norm = TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)
    last = None
    for i, (level, comp) in enumerate(MAIN.items()):
        ax = sfs.free_axes(fig, xc, topC - sq, sq, sq, kind="other")
        h = heat.get(comp)
        a, b = COND[comp]
        if h is None:
            ax.text(0.5, 0.5, "none rewired", ha="center", va="center", color=GREY, transform=ax.transAxes)
            ax.set_axis_off()
        else:
            RA, RB = h["RA"], h["RB"]
            n = len(RA)
            Mx = np.where(np.tril(np.ones((n, n), bool), -1), RA, np.nan)
            Mx = np.where(np.triu(np.ones((n, n), bool), 1), RB, Mx)
            last = ax.imshow(Mx, cmap=cmap, norm=norm, interpolation="nearest", alpha=sfs.ALPHA)
            ax.set_xticks([])
            ax.set_yticks([])
            for s_ in ax.spines.values():
                s_.set_visible(False)
            ax.set_title(wrap(re.sub(r",\s*\d+ genes$", "", str(h["name"]))), fontsize=sfs.FONT_PT, pad=3)
            ax.set_ylabel(f"{a} (below diagonal)", labelpad=2)
            ax.set_xlabel(f"{b} (above diagonal)", labelpad=2)
            numbers.setdefault("heatmaps", {})[comp] = {"module": str(h["name"]), "genes": int(n),
                                                        "moving": int(np.sum(h["moves"]))}
        if i == 0:
            sfs.panel_letter(fig, ax, "C")
        xc += sq + 0.65
    if last is not None:
        cax = fig.add_axes([(xc - 0.55) / W, (topC - sq + 0.15) / H, 0.09 / W, (sq - 0.3) / H])
        cb = fig.colorbar(last, cax=cax)
        cb.set_label("Pearson r", labelpad=2)
        cb.set_ticks([-1, 0, 1])
        cb.outline.set_linewidth(0.4)

    # ---------------------------------------------------------------- D, E: strength per comparison; F: per gene
    topD = topC - sq - 0.62
    hD = 1.0
    comps = [c for c in COND if c in ami]
    lv_of = {c: ("strain" if c.startswith("strain") else "stage" if c.startswith("stage") else "organism")
             for c in comps}
    for j, (metric, ylab, letter) in enumerate([("ami", "Module agreement\n(AMI)", "D"),
                                               ("cons", "Conservation,\nall genes (r)", "E")]):
        vals, cols = [], []
        for c in comps:
            if metric == "ami":
                a = ami[c]
                vals += [a[a["draw"] == "shuffled"]["ami"].to_numpy(), a[a["draw"] == "observed"]["ami"].to_numpy()]
            else:
                d = draws[c]
                d = d[d["set"] == "all genes"]
                vals += [d[d["draw"] == "shuffled"]["conservation"].to_numpy(),
                         d[d["draw"] == "observed"]["conservation"].to_numpy()]
            cols += [GREY, LEVEL_COLOUR[lv_of[c]]]
        ax = sfs.cond_axes(fig, left, topD - hD - j * (hD + 0.32), len(vals), hD)
        allv = np.concatenate([v[np.isfinite(v)] for v in vals if len(v)])
        lo_, hi_ = np.nanmin(allv), np.nanmax(allv)
        pd_ = 0.06 * (hi_ - lo_)
        ax.set_ylim(lo_ - pd_, hi_ + pd_)
        sfs.cond_plot(ax, vals, colors=cols, kind="box", many="box", rng=rng, points=True)
        ax.set_xticks([2 * k + 0.5 for k in range(len(comps))])
        if j == 1:
            ax.set_xticklabels([TICK[c] for c in comps], rotation=40, ha="right", rotation_mode="anchor")
        else:
            ax.set_xticklabels([])
        ax.set_ylabel(ylab, labelpad=2)
        for k in range(1, len(comps)):
            ax.axvline(2 * k - 0.5, color="#E0E0E0", lw=0.5, zorder=0)
        sfs.panel_letter(fig, ax, letter)
        wD = len(vals) * sfs.SLOT_IN
    # F: per-gene change of the co-expression neighbourhood (z against shuffled studies), main comparisons
    sF = 2 * hD + 0.32
    axF = sfs.square_axes(fig, left + wD + 0.95, topD - sF, sF)
    edges = np.linspace(-4, 8, 25)
    from scipy.stats import norm as _norm
    ref = np.diff(_norm.cdf(edges)) * 100
    axF.stairs(ref, edges, fill=True, color=GREY, alpha=sfs.ALPHA, lw=0, label="no change")
    for level, comp in MAIN.items():
        z = G[G["comparison"] == comp]["z_rewiring"].to_numpy()
        z = np.clip(z[np.isfinite(z)], edges[0], edges[-1] - 1e-6)
        h, _ = np.histogram(z, edges)
        axF.stairs(100 * h / h.sum(), edges, fill=False, color=LEVEL_COLOUR[level], lw=sfs.DATA_LW, alpha=sfs.ALPHA,
                   label=TITLE[level].split(" (")[0])
    axF.set_xlim(edges[0], edges[-1])
    axF.set_ylim(0, 1.08 * axF.get_ylim()[1])
    axF.set_xticks([-4, 0, 4, 8])
    axF.set_xlabel("Neighbourhood change (z score)", labelpad=2)
    axF.set_ylabel("Genes (%)", labelpad=2)
    axF.legend(loc="center right", bbox_to_anchor=(1.0, 0.62), frameon=False, fontsize=sfs.SMALL_PT,
               handlelength=1.2)
    sfs.panel_letter(fig, axF, "F")
    numbers["agreement"] = pd.read_csv(os.path.join(data, "summary", "agreement.csv")).to_dict("records")
    numbers["genes_rewired_q05"] = {c: int((G[G["comparison"] == c]["q_norm"] < 0.05).sum()) for c in comps}

    tables(data, out, S, counts)
    probs = sfs.check_figure(fig)
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(out, f"fig5.{ext}"), dpi=300)
    json.dump(numbers, open(os.path.join(out, "fig5_numbers.json"), "w"), indent=1, default=float)
    json.dump(probs, open(os.path.join(out, "fig5_check.json"), "w"), indent=1, default=str)
    print("check_figure:", probs if probs else "no problems")
    return numbers


def tables(data, out, S, counts):
    """Supplementary tables (CSV): study counts, every set and module per comparison, moving genes."""
    os.makedirs(out, exist_ok=True)
    rows = []
    for c, v in counts.items():
        a, b = COND[c]
        rows.append({"comparison": c, "condition_a": a, "condition_b": b, "studies_a": v["studies_a"],
                     "studies_b": v["studies_b"], "studies_per_draw": v["n"], "columns_a": v["columns_a"],
                     "columns_b": v["columns_b"], "genes": v["genes"], "note": v.get("skipped", "")})
    pd.DataFrame(rows).to_csv(os.path.join(out, "fig5_table_S1_study_counts.csv"), index=False)
    cols = ["comparison", "level", "kind", "name", "genes", "density_a", "density_b", "density_change_b_minus_a",
            "density_change_null", "density_change_null_sd", "z_density_change", "p_norm_density", "q_norm_density",
            "conservation", "conservation_null", "z_conservation", "q_norm", "kept_a", "kept_b"]
    T = S[[c for c in cols if c in S]].copy()
    T["condition_a"] = T["comparison"].map(lambda c: COND[c][0])
    T["condition_b"] = T["comparison"].map(lambda c: COND[c][1])
    T.sort_values(["comparison", "kind", "q_norm_density"]).to_csv(
        os.path.join(out, "fig5_table_S2_sets_and_modules.csv"), index=False)
    mv = os.path.join(data, "summary", "moving_genes.csv")
    if os.path.exists(mv):
        M = pd.read_csv(mv)
        keep = ["comparison", "level", "module", "gene_id", "gene_name", "product", "conservation",
                "conservation_null", "z_rewiring", "q_norm", "module_a", "module_b", "moves"]
        M = M[[c for c in keep if c in M]].rename(columns={"module_a": "most_coexpressed_module_in_a",
                                                           "module_b": "most_coexpressed_module_in_b"})
        M.to_csv(os.path.join(out, "fig5_table_S3_rewired_module_genes.csv"), index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    draw(a.data, a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
