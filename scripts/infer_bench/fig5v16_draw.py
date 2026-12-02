"""Paper figure 5 (v16): genes that distinguish strain types, life stages and organisms across studies.

Plots only: every number comes from fig5_distinguishing.py (parascape.distinguishing) in --data.

    python fig5v16_draw.py --data DIR --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.expanduser("~/.claude/skills/spacr-graphs"))
import spacr_figstyle as sfs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from parascape import distinguishing as DG  # noqa: E402

MAIN = {"strain": "strain_I_vs_II", "stage": "stage_tachy_vs_brady", "organism": "organism_tg_vs_pf"}
COND = {"strain_I_vs_II": ("type I", "type II"), "stage_tachy_vs_brady": ("tachyzoite", "bradyzoite"),
        "organism_tg_vs_pf": ("T. gondii", "P. falciparum")}
SHORT = {"strain_I_vs_II": ("I", "II"), "stage_tachy_vs_brady": ("T", "B"), "organism_tg_vs_pf": ("Tg", "Pf")}
TITLE = {"strain": "Type I vs type II", "stage": "Tachyzoite vs bradyzoite", "organism": "T. gondii vs P. falciparum"}
UP_B, UP_A, GREY = sfs.BLUE, sfs.MAGENTA, sfs.CONTROL
CONTROL_GENES = ["BAG1", "LDH2", "ENO1", "SRS44", "MAG1", "LDH1", "ENO2", "SAG1"]
IDENTITY = os.path.join(os.path.dirname(os.path.dirname(HERE)), "parascape", "data", "toxodb_identity.tsv")
GENES14 = "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/genes.csv"
TERM_SHORT = {"apical_secretory": "apical secretory", "pellicle_PM_IMC": "pellicle / IMC", "ribosome_RNP": "ribosome",
              "40S ribosomal subunit, cytoplasmic": "40S ribosome", "60S ribosomal subunit, cytoplasmic": "60S ribosome",
              "Toxoplasmosis": "toxoplasmosis (KEGG)", "Motor proteins": "motor proteins", "PVM": "PV membrane"}


def short_term(c, label=""):
    if "KEGG" in str(label) and str(c).startswith("Ribosome"):
        return "ribosome (KEGG)"
    c = re.sub(r"\s*\(tgo\d+\)$", "", str(c))
    return TERM_SHORT.get(c, c.replace("_", " "))[:22]


def load(data):
    T = {c: DG.read_table(os.path.join(data, "compare", f"{c}.csv")) for c in MAIN.values()}
    E = pd.read_csv(os.path.join(data, "read", "enrichment.csv"))
    N = pd.read_csv(os.path.join(data, "read", "network_edges.csv"))
    H = pd.read_csv(os.path.join(data, "read", "housekeeping.csv"))
    counts = json.load(open(os.path.join(data, "study_counts.json")))
    return T, E, N, H, counts


def draw(data, out):
    sfs.apply_style()
    T, E, N, H, counts = load(data)
    idt = pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    unch = pd.read_csv(GENES14).set_index("gene_id")["uncharacterised"]
    rng = np.random.default_rng(0)
    W, H_ = 8.0, 8.3
    fig = sfs.figure(W, H_)
    left = 0.62
    numbers = {"study_counts": counts}

    # ---------------------------------------------------------------- A: marker genes, bradyzoite / tachyzoite
    top1, h1 = H_ - 0.3, 1.75
    St = T["stage_tachy_vs_brady"]
    byname = {v: k for k, v in {**DG.BRADYZOITE_CONTROLS, **DG.TACHYZOITE_CONTROLS}.items()}
    rows = St.reindex([byname[n] for n in CONTROL_GENES])
    eff = rows["effect"].to_numpy()
    ci = 1.96 * np.abs(eff / rows["t"].to_numpy())
    axA = sfs.cond_axes(fig, left, top1 - h1, len(CONTROL_GENES), h1)
    for i, (e, c, call) in enumerate(zip(eff, ci, rows["call"])):
        col = UP_B if e > 0 else UP_A
        axA.bar(i, e, sfs.BAR_FRAC, color=col if call else "white", edgecolor=col, lw=0.8, alpha=sfs.ALPHA)
        axA.plot([i, i], [e - c, e + c], color="black", lw=0.8)
    axA.axhline(0, color="black", lw=0.6)
    axA.set_xticks(range(len(CONTROL_GENES)))
    axA.set_xticklabels(CONTROL_GENES, rotation=90)
    axA.set_xlim(-0.5, len(CONTROL_GENES) - 0.5)
    lo, hi = np.min(eff - ci), np.max(eff + ci)
    axA.set_ylim(lo - 0.08 * (hi - lo), hi + 0.08 * (hi - lo))
    axA.set_ylabel("log2 fold change (B / T)", labelpad=2)
    sfs.panel_letter(fig, axA, "A")
    numbers["markers"] = rows.assign(name=CONTROL_GENES)[["name", "effect", "q", "consistency", "call"]
                                                         + (["paired_effect", "paired_q"] if "paired_effect" in rows else [])
                                                         ].to_dict("records")

    # ---------------------------------------------------------------- B: housekeeping complexes vs all genes
    house_ids = {}
    from parascape import rewiring as RW
    nodes = pd.read_parquet(os.path.join("/media/carruthers/mnt1/parascape_data/stage-0.0.15.0", "nodes.parquet"))
    sets = RW.control_sets(nodes, nodes["gene_id"].astype(str))
    hk = np.concatenate([sets[k] for k in RW.STABLE if k in sets])
    vals, cols = [], []
    for level, c in MAIN.items():
        t = T[c]
        vals += [t["effect"].to_numpy(), t.reindex([g for g in hk if g in t.index])["effect"].to_numpy()]
        cols += [GREY, sfs.TEAL]
    xB = left + len(CONTROL_GENES) * sfs.SLOT_IN + 0.75
    axB = sfs.cond_axes(fig, xB, top1 - h1, len(vals), h1)
    allv = np.concatenate(vals)
    lo, hi = np.nanpercentile(allv, 0.5), np.nanpercentile(allv, 99.5)
    axB.set_ylim(lo - 0.3, hi + 0.3)
    sfs.cond_plot(axB, vals, colors=cols, kind="box", many="box", rng=rng, points=False)
    axB.axhline(0, **sfs.REFLINE, zorder=0)
    axB.set_xticks([2 * k + 0.5 for k in range(3)])
    axB.set_xticklabels([f"{SHORT[c][1]} / {SHORT[c][0]}" for c in MAIN.values()], rotation=90)
    axB.set_ylabel("log2 fold change", labelpad=2)
    sfs.panel_letter(fig, axB, "B")
    numbers["housekeeping"] = H[H["comparison"].isin(MAIN.values())].to_dict("records")

    # ---------------------------------------------------------------- C: enrichment dot plot
    Em = E[E["comparison"].isin(MAIN.values())].copy()
    Em["term"] = [short_term(c, l) for c, l in zip(Em["class"], Em["label"])]
    Em["col"] = Em["comparison"].map({c: i for i, c in enumerate(MAIN.values())}) * 2 + \
        (Em["direction"] == "B higher").astype(int)
    Em["mlog"] = -np.log10(Em["q"].clip(lower=1e-30))
    terms = Em.sort_values("mlog", ascending=False).drop_duplicates("term")["term"].head(10).tolist()
    Em = Em[Em["term"].isin(terms)]
    cell = 0.18
    xC = xB + len(vals) * sfs.SLOT_IN + 1.55
    axC = fig.add_axes([xC / W, (top1 - cell * len(terms)) / H_, 6 * sfs.SLOT_IN / W, cell * len(terms) / H_])
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("ygb", plt.get_cmap("YlGnBu")(np.linspace(0.2, 1, 256)))
    vmax = 20
    sc = axC.scatter(Em["col"], [terms.index(t) for t in Em["term"]], s=6 + 50 * np.sqrt(Em["genes"] / 100),
                     c=Em["mlog"].clip(upper=vmax), cmap=cmap, vmin=0, vmax=vmax, alpha=sfs.ALPHA, lw=0)
    axC.set_xlim(-0.5, 5.5)
    axC.set_ylim(len(terms) - 0.5, -0.5)
    axC.set_yticks(range(len(terms)))
    axC.set_yticklabels(terms)
    axC.set_xticks(range(6))
    axC.set_xticklabels([f"{SHORT[c][k]} up" for c in MAIN.values() for k in (0, 1)], rotation=90)
    for k in (1.5, 3.5):
        axC.axvline(k, color="#E0E0E0", lw=0.5, zorder=0)
    cax = fig.add_axes([(xC + 6 * sfs.SLOT_IN + 0.1) / W, (top1 - cell * len(terms)) / H_, 0.08 / W,
                        min(1.2, cell * len(terms)) / H_])
    cb = fig.colorbar(sc, cax=cax)
    cb.set_label("-log10 q", labelpad=2)
    cb.outline.set_linewidth(0.4)
    sfs.panel_letter(fig, axC, "C", dx_in=1.55)
    numbers["enrichment"] = Em[["comparison", "direction", "label", "class", "genes", "fold", "q"]].to_dict("records")

    # ---------------------------------------------------------------- D: volcano plots
    sq = 1.75
    top2 = top1 - h1 - 0.85
    x = left
    for i, (level, c) in enumerate(MAIN.items()):
        ax = sfs.square_axes(fig, x, top2 - sq, sq)
        t = T[c]
        y = -np.log10(t["q"].clip(lower=1e-6))
        rest = t["call"] == ""
        ax.scatter(t["effect"][rest], y[rest], s=sfs.SMALL_POINT_S, color=sfs.BACKGROUND, alpha=sfs.ALPHA, lw=0)
        for d, col in (("B higher", UP_B), ("A higher", UP_A)):
            m = t["call"] == d
            ax.scatter(t["effect"][m], y[m], s=sfs.SMALL_POINT_S * 2, color=col, alpha=sfs.ALPHA, lw=0)
        a, b = SHORT[c]
        ax.set_xlabel(f"log2 fold change ({b} / {a})", labelpad=2)
        ax.set_ylabel("-log10 q" if i == 0 else "", labelpad=2)
        ax.set_ylim(0, 6.3)
        ax.set_title(TITLE[level], fontsize=sfs.FONT_PT, pad=3)
        if i == 0:
            sfs.panel_letter(fig, ax, "D")
        x += sq + 0.7
        numbers.setdefault("calls", {})[c] = {"A higher": int((t["call"] == "A higher").sum()),
                                              "B higher": int((t["call"] == "B higher").sum()), "genes": int(len(t))}

    # ---------------------------------------------------------------- E: gene networks
    import networkx as nx
    sn = 2.25
    top3 = top2 - sq - 0.75
    x = left - 0.35
    for i, (level, c) in enumerate(MAIN.items()):
        ax = sfs.free_axes(fig, x, top3 - sn, sn, sn, kind="other")
        t = T[c]
        Ec = N[N["comparison"] == c]
        g = nx.Graph()
        for _, r in Ec.iterrows():
            g.add_edge(r["a"], r["b"], kind=r["kind"])
        g.remove_nodes_from([n for n in list(g.nodes) if n not in t.index])
        pos = nx.spring_layout(g, seed=0, k=0.35) if len(g) else {}
        for a_, b_, d in g.edges(data=True):
            ax.plot([pos[a_][0], pos[b_][0]], [pos[a_][1], pos[b_][1]],
                    color="black" if d["kind"] == "interaction" else "#BBBBBB",
                    lw=0.9 if d["kind"] == "interaction" else 0.5, alpha=sfs.ALPHA, zorder=1)
        for n in g.nodes:
            r = t.loc[n]
            col = UP_B if r["call"] == "B higher" else UP_A
            size = 8 + 6 * min(r["confidence"], 6)
            u = bool(unch.get(n, False))
            ax.scatter(*pos[n], s=size, color="white" if u else col, edgecolor=col, lw=1.0, alpha=sfs.ALPHA,
                       zorder=2)
        ax.margins(0.08)
        named = [(n, idt["gene_name"].get(n)) for n in sorted(g.nodes, key=lambda n: -t.loc[n, "confidence"])]
        place_labels(fig, ax, [(pos[n], nm) for n, nm in named if isinstance(nm, str) and nm != "N/A"])
        ax.set_title(TITLE[level], fontsize=sfs.FONT_PT, pad=2)
        ax.set_xticks([])
        ax.set_yticks([])
        for s_ in ax.spines.values():
            s_.set_visible(False)
        if i == 0:
            sfs.panel_letter(fig, ax, "E", dx_in=0.05)
        numbers.setdefault("networks", {})[c] = {"genes": g.number_of_nodes(), "edges": g.number_of_edges(),
                                                 "named": int(sum(isinstance(idt["gene_name"].get(n), str)
                                                                  and idt["gene_name"].get(n) != "N/A" for n in g)),
                                                 "uncharacterised": int(sum(bool(unch.get(n, False)) for n in g))}
        x += sn + 0.32
    leg = [Line2D([], [], ls="", marker="o", ms=5, color=UP_B, alpha=sfs.ALPHA, label="higher in II, B or Pf"),
           Line2D([], [], ls="", marker="o", ms=5, color=UP_A, alpha=sfs.ALPHA, label="higher in I, T or Tg"),
           Line2D([], [], ls="", marker="o", ms=5, mfc="white", mec="black", label="uncharacterised"),
           Line2D([], [], color="#BBBBBB", lw=0.8, label="similar in ParaScape"),
           Line2D([], [], color="black", lw=0.9, label="measured interaction")]
    fig.legend(handles=leg, loc="upper left", bbox_to_anchor=(left / W - 0.02, (top3 - sn - 0.02) / H_), ncol=5,
               frameon=False, fontsize=sfs.SMALL_PT, handlelength=1.2, columnspacing=1.0)

    tables(data, out, T, idt, unch)
    probs = sfs.check_figure(fig)
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(out, f"fig5.{ext}"), dpi=300)
    json.dump(numbers, open(os.path.join(out, "fig5_numbers.json"), "w"), indent=1, default=str)
    json.dump(probs, open(os.path.join(out, "fig5_check.json"), "w"), indent=1, default=str)
    print("check_figure:", probs if probs else "no problems")


def place_labels(fig, ax, items, step=0.05):
    """Gene-name labels next to their nodes, each moved to the first nearby spot that does not overlap a label
    already placed (greedy, most confident gene first); a label that finds no free spot is left out."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    placed = []
    offs = [(0, 1), (0, -1.6), (1.2, 0), (-1.2, 0), (1, 1), (-1, 1), (1, -1.6), (-1, -1.6), (0, 2), (0, -2.6)]
    for (x, y), nm in items:
        for dx, dy in offs:
            txt = ax.text(x + dx * step, y + dy * step * 0.6, nm, ha="center", va="bottom", fontsize=sfs.SMALL_PT,
                          zorder=3)
            bb = txt.get_window_extent(r).expanded(1.05, 1.1)
            if not any(bb.overlaps(o) for o in placed):
                placed.append(bb)
                break
            txt.remove()


def tables(data, out, T, idt, unch):
    """Supplementary CSV tables: study counts; every called gene per comparison; enrichment."""
    os.makedirs(out, exist_ok=True)
    counts = json.load(open(os.path.join(data, "study_counts.json")))
    pd.DataFrame([{"comparison": k, **v} for k, v in counts.items()]).to_csv(
        os.path.join(out, "fig5_table_S1_study_counts.csv"), index=False)
    rows = []
    for c in json.load(open(os.path.join(data, "study_counts.json"))):
        p = os.path.join(data, "compare", f"{c}.csv")
        if not os.path.exists(p):
            continue
        t = DG.read_table(p)
        t = t[t["call"] != ""].copy()
        t["comparison"] = c
        rows.append(t)
    A = pd.concat(rows).reset_index().rename(columns={"index": "gene_id", "gene": "gene_id"})
    A["gene_name"] = A["gene_id"].map(idt["gene_name"]).replace("N/A", np.nan)
    A["product"] = A["gene_id"].map(idt["product"])
    A["uncharacterised"] = A["gene_id"].map(unch)
    A.sort_values(["comparison", "call", "confidence"], ascending=[True, True, False]).to_csv(
        os.path.join(out, "fig5_table_S2_distinguishing_genes.csv"), index=False)
    pd.read_csv(os.path.join(data, "read", "enrichment.csv")).to_csv(
        os.path.join(out, "fig5_table_S3_enrichment.csv"), index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    draw(a.data, a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
