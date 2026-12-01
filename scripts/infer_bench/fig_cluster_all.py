"""Figure: clustering all information keeps known biology together and points at new members (Einar 2026-11-30).

ParaScape versions of spaCR software paper figure 2 G, H, J and K, for the all-information clustering
(`parascape/cluster_all.py`) against the earlier strategies, from the runs of `cluster_all_validate.py`:

  G  known complexes and STRING pairs kept in one cluster, in percentage points above a size-matched
     random-cluster null (cluster labels permuted among the clustered genes), per method; points = seeds;
  H  EFAAR-style recall: the share of known pairs whose profile cosine similarity lies beyond the 5th or
     95th percentile of random gene pairs, per method and pair set;
  J  UMAP of the all-information profile coloured by which method keeps each gene's known pairs together,
     with the four clusters of K boxed and enlarged (known pairs drawn as edges);
  K  the four clusters as networks: dark = annotated to the shared label, teal = other members (candidates).

G and H are scored on the untouched gene families of the E7 final split (no strategy was chosen on them).
Also writes the candidate table (teal genes of every named cluster with their evidence).

    python scripts/infer_bench/fig_cluster_all.py --runs DIR [--out /media/carruthers/mnt2/parascape/cluster_all_fig]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import re
import sys
import textwrap

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
sys.path.insert(0, "/home/carruthers/.claude/skills/spacr-graphs")
import spacr_figstyle as sfs  # noqa: E402

OPEN_SANS = "/media/carruthers/mnt3/spacr-tutorial-baseline-20261001-6d8def47/web/fonts/OpenSans-Regular.ttf"
if os.path.exists(OPEN_SANS) and open(OPEN_SANS, "rb").read(4) == b"\x00\x01\x00\x00":                       # the WS has no Open Sans installed; the helper looks on Home
    from matplotlib import font_manager
    font_manager.fontManager.addfont(OPEN_SANS)

LABELS_DIR = "/media/carruthers/mnt2/parascape/labels/interaction_2026_11_25"
NODES15 = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
CROSSLINKS = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/crosslink_models.parquet"
IDENTITY = os.path.join(ROOT, "parascape", "data", "toxodb_identity.tsv")
OUT = "/media/carruthers/mnt2/parascape/cluster_all_fig"
ALL = "all information, with new data"
REDRAW = False
ARMS = [("shuffled", "shuffled", sfs.CONTROL), ("E8 reference", "old map", sfs.BLUE),
        ("E10 default", "E10", sfs.LIGHTBLUE), ("E15 chosen", "E15", sfs.MAGENTA), (ALL, "all info.", sfs.TEAL)]
BOX = [sfs.AMBER, sfs.MAGENTA, "black", sfs.NAVY]
NAME_ORDER = ("KEGG pathway (copied by orthology)", "complex (CORUM human, copied by orthology)",
              "interaction module (STRING, measured in Toxoplasma)", "interaction module (STRING, copied by orthology)",
              "hyperLOPIT niche", "enzymatic function (EC class)", "cell-cycle phase", "compartment (papers)",
              "hyperLOPIT niche (copied by orthology)", "host-facing (papers)")


# ----------------------------------------------------------------------------------------- inputs
def pair_sets(gene_ids):
    pos = {g: i for i, g in enumerate(gene_ids)}

    def idx(t, a="gene_a", b="gene_b"):
        P = np.array([(pos[x], pos[y]) for x, y in zip(t[a], t[b]) if x in pos and y in pos and x != y])
        P = np.sort(P, axis=1)
        return np.unique(P, axis=0)
    out = {"CORUM": idx(pd.read_parquet(os.path.join(LABELS_DIR, "pairs_corum_copied_by_orthology.parquet"))),
           "STRING meas.": idx(pd.read_parquet(os.path.join(LABELS_DIR, "pairs_string_measured_in_toxoplasma.parquet"))),
           "STRING orth.": idx(pd.read_parquet(os.path.join(LABELS_DIR, "pairs_string_copied_by_orthology.parquet"))),
           "crosslinks": idx(pd.read_parquet(CROSSLINKS))}
    cx = pd.read_parquet(os.path.join(LABELS_DIR, "corum_complexes_mapped.parquet"))
    complexes = {r.complex_name: np.array([pos[g] for g in r.toxo_genes if g in pos]) for r in cx.itertuples()}
    return out, complexes


def untouched(nodes):
    import e0_harness as H
    import e7_inference as E7
    return E7.final_split(H.families(nodes))


# ----------------------------------------------------------------------------------------- G
def recall_complex(part, complexes, keep):
    hits, n = 0, 0
    for m in complexes.values():
        m = m[keep[m] & (part[m] >= 0)]
        if len(m) < 3:
            continue
        n += 1
        hits += np.bincount(part[m]).max() >= len(m) / 2
    return 100 * hits / n if n else np.nan, n


def recall_pairs(part, P, keep):
    P = P[keep[P[:, 0]] & keep[P[:, 1]] & (part[P[:, 0]] >= 0) & (part[P[:, 1]] >= 0)]
    return (100 * float(np.mean(part[P[:, 0]] == part[P[:, 1]])) if len(P) else np.nan), len(P)


def permuted(part, rng):
    out = part.copy()
    on = part >= 0
    out[on] = rng.permutation(part[on])
    return out


def panel_g_data(parts, pairs, complexes, keep, n_null=50):
    rows = []
    rng = np.random.default_rng(11)
    for (arm, seed), part in parts.items():
        for group, f in (("complexes", lambda p: recall_complex(p, complexes, keep)),
                         ("STRING pairs", lambda p: recall_pairs(p, pairs["STRING meas."], keep))):
            real, n = f(part)
            null = np.mean([f(permuted(part, rng))[0] for _ in range(n_null)])
            rows.append({"group": group, "arm": arm, "seed": seed, "recalled_pct": real, "null_pct": null,
                         "excess_points": real - null, "n": n})
            if arm == ALL:                          # shuffled-gene control: one more permutation, against the same null
                sh, _ = f(permuted(part, rng))
                rows.append({"group": group, "arm": "shuffled", "seed": seed, "recalled_pct": sh, "null_pct": null,
                             "excess_points": sh - null, "n": n})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------- H
def efaar(E, rows, P, keep, rng, n_random=200000):
    """Share (%) of known pairs whose cosine lies beyond the 5th / 95th percentile of random pairs."""
    pos = np.full(keep.shape[0], -1)
    pos[rows] = np.arange(len(rows))
    U = E / np.maximum(np.linalg.norm(E, axis=1, keepdims=True), 1e-12)
    ok = (pos[P[:, 0]] >= 0) & (pos[P[:, 1]] >= 0) & keep[P[:, 0]] & keep[P[:, 1]]
    Q = pos[P[ok]]
    if not len(Q):
        return np.nan, 0
    a, b = rng.integers(0, len(U), n_random), rng.integers(0, len(U), n_random)
    r = np.einsum("ij,ij->i", U[a[a != b]], U[b[a != b]])
    lo, hi = np.percentile(r, [5, 95])
    s = np.einsum("ij,ij->i", U[Q[:, 0]], U[Q[:, 1]])
    return 100 * float(np.mean((s < lo) | (s > hi))), int(len(Q))


def panel_h_data(emb, allres, pairs, keep):
    rng = np.random.default_rng(5)
    profiles = {name: (emb[f"{name}|E"], emb[f"{name}|rows"]) for name in ("E8 reference", "E10 default", "E15 chosen")}
    profiles[ALL] = (allres.embedding, allres.rows)
    common = set(profiles[ALL][1])
    for _E, rws in profiles.values():
        common &= set(rws)
    common = np.zeros(len(keep), bool) | np.isin(np.arange(len(keep)), list(common))
    rows = []
    for group, P in pairs.items():
        for name, (E, rws) in profiles.items():
            v, n = efaar(E, rws, P, keep & common, rng)
            rows.append({"group": group, "arm": name, "recalled_pct": v, "n_pairs": n})
        E, rws = profiles[ALL]
        vals = [efaar(E[rng.permutation(len(E))], rws, P, keep & common, rng)[0] for _ in range(3)]
        rows.append({"group": group, "arm": "shuffled", "recalled_pct": float(np.mean(vals)), "n_pairs": n,
                     "shuffle_seeds": 3})
    return pd.DataFrame(rows)


def draw_bars(fig, ax, df, groups, value, ylabel, points_col=None, ref0=False):
    data, cols, ctrl, ticks = [], [], [], []
    for g in groups:
        for arm, short, colour in ARMS:
            v = df[(df["group"] == g) & (df["arm"] == arm)][value].to_numpy(float)
            data.append(v)
            cols.append(colour)
            ticks.append(short)
            if arm == "shuffled":
                ctrl.append(len(data) - 1)
    top = max(np.nanmax(np.concatenate([d for d in data if len(d)])), 1)
    lo = min(0, np.nanmin(np.concatenate([d for d in data if len(d)])))
    ax.set_ylim(lo - 0.08 * (top - lo) if lo < 0 else 0, top * 1.12)
    sfs.cond_plot(ax, data, colors=cols, control=ctrl)
    if ref0:
        ax.axhline(0, **sfs.REFLINE)
    ax.set_xticks(range(len(ticks)))
    ax.set_xticklabels(ticks, rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", pad=4)
    ax.set_ylabel(ylabel)
    k = len(ARMS)
    for i, g in enumerate(groups):
        sfs.group_line(ax, i * k, i * k + k - 1, g, y_axes=-0.42)


# ----------------------------------------------------------------------------------------- J / K
def cluster_names(res):
    """{cluster: (name, label, class)}: the first enriched class in NAME_ORDER, shortened."""
    out = {}
    e = res.enrichment
    for c, g in e.groupby("cluster"):
        g = g.assign(o=g["label"].map({n: i for i, n in enumerate(NAME_ORDER)}).fillna(99)).sort_values(["o", "q"])
        r = g.iloc[0]
        name = str(r["class"])
        name = re.sub(r"\s*\(tgo\d+\)", "", name)
        m = re.match(r"module \d+ \(hub [^:]+: (.*)\)", name)
        if m:
            name = re.sub(r",? putative", "", m.group(1)) + " module"
        name = name.split(" (")[0].replace("_", " ")
        out[int(c)] = (name, r["label"], r["class"])
    return out


def size_capped(part, cap):
    """The partition with every cluster larger than `cap` genes set to -1: the old map has clusters of
    up to a quarter of all genes, which keep any pair together; a pair counts as found only in a cluster
    no larger than the largest cluster of the method it is compared with (spaCR figure 2J size matching)."""
    out = part.copy()
    on = part >= 0
    sizes = np.bincount(part[on])
    big = np.flatnonzero(sizes > cap)
    out[np.isin(part, big)] = -1
    return out


def pick_clusters(res, part_old, pairs_known, names, k=4):
    a, b = pairs_known[:, 0], pairs_known[:, 1]
    p = res.partition
    part_old = size_capped(part_old, np.bincount(p[p >= 0]).max())
    same_all = (p[a] == p[b]) & (p[a] >= 0)
    same_old = (part_old[a] == part_old[b]) & (part_old[a] >= 0)
    rows = []
    for c, (name, _l, _cls) in names.items():
        m = same_all & (p[a] == c)
        rows.append({"cluster": c, "name": name, "known_pairs": int(m.sum()), "only_all": int((m & ~same_old).sum()),
                     "genes": int((p == c).sum())})
    t = pd.DataFrame(rows).sort_values(["only_all", "known_pairs"], ascending=False)
    t = t[(t["genes"] >= 6) & (t["genes"] <= 200)].drop_duplicates("name")
    return t.head(k)


def gene_classes(p_all, p_old, P):
    """J classes per gene, by the clusters that hold its known pairs (spaCR figure 2J rule)."""
    a, b = P[:, 0], P[:, 1]
    p_old = size_capped(p_old, np.bincount(p_all[p_all >= 0]).max())
    fa = (p_all[a] == p_all[b]) & (p_all[a] >= 0)
    fo = (p_old[a] == p_old[b]) & (p_old[a] >= 0)
    cls = np.full(len(p_all), "other", dtype=object)
    only_all, only_old, both = set(), set(), set()
    for c in np.unique(p_all[p_all >= 0]):
        m = fa & (p_all[a] == c)
        if m.sum() >= 3:
            (only_all if (m & ~fo).sum() > m.sum() / 2 else both).add(c)
    old_only_clusters = set()
    for c in np.unique(p_old[p_old >= 0]):
        m = fo & (p_old[a] == c)
        if m.sum() >= 3 and (m & ~fa).sum() > m.sum() / 2:
            old_only_clusters.add(c)
    for i in range(len(p_all)):
        if p_all[i] in only_all:
            cls[i] = "all information"
        elif p_old[i] in old_only_clusters:
            cls[i] = "old map"
        elif p_all[i] in both:
            cls[i] = "both"
    return cls


CLASS_COLOUR = {"old map": sfs.BLUE, "all information": sfs.TEAL, "both": sfs.NAVY, "other": sfs.BACKGROUND}


def network(ax, members, annotated, conf, P, names, colour_box):
    import networkx as nx
    ms = set(members)
    edges = [(int(x), int(y)) for x, y in P if x in ms and y in ms]
    deg = pd.Series(0, index=list(members))
    for x, y in edges:
        deg[x] += 1
        deg[y] += 1
    ann = [g for g in members if g in annotated]
    ann = sorted(ann, key=lambda g: (-deg[g], -np.nan_to_num(conf[g])))[:7]
    new = [g for g in members if g not in annotated]
    new = sorted(new, key=lambda g: (-deg[g], -np.nan_to_num(conf[g])))[:4]
    nodes = ann + new
    G = nx.Graph()
    G.add_nodes_from(nodes)
    G.add_edges_from([(x, y) for x, y in edges if x in G and y in G])
    # The largest connected part on a ring; every other part (and genes with no known pair) in a column
    # to the right, so no node sits inside the ring.
    comps = sorted(nx.connected_components(G), key=len, reverse=True)
    main = [g for g in nodes if g in comps[0]] if comps and len(comps[0]) >= 3 else []
    rest = [g for g in nodes if g not in main]
    pos = {}
    cx = -0.45 if rest else 0.0
    for i, g in enumerate(main):
        a = np.pi / 2 - 2 * np.pi * i / len(main)
        pos[g] = (cx + 0.95 * np.cos(a), 0.95 * np.sin(a))
    for i, g in enumerate(rest):
        pos[g] = (1.15 if main else 0.0, 1.0 - 2.0 * i / max(len(rest) - 1, 1) if len(rest) > 1 else 0.0)
    for x, y in G.edges:
        ax.plot([pos[x][0], pos[y][0]], [pos[x][1], pos[y][1]], color=sfs.CONTROL, lw=0.6, alpha=sfs.ALPHA, zorder=1)
    for g in nodes:
        ax.scatter(*pos[g], s=22, color=sfs.NAVY if g in annotated else sfs.TEAL, alpha=sfs.ALPHA, lw=0, zorder=2)
        x, y = pos[g]
        if g in main:
            dx, dy = x - cx, y
            ha = "left" if dx > 0.15 else ("right" if dx < -0.15 else "center")
            ax.text(cx + dx * 1.17, dy * 1.17, names[g], ha=ha, va="center", fontsize=sfs.SMALL_PT)
        else:
            ax.text(x + 0.12, y, names[g], ha="left", va="center", fontsize=sfs.SMALL_PT)
    ax.set_xlim(-2.1, 2.1)
    ax.set_ylim(-1.45, 1.45)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(colour_box)
    return nodes, G.number_of_edges()


# ----------------------------------------------------------------------------------------- strategy panels
REP_SHORT = {"current": "table", "a": "runs", "a2": "conditions", "b": "centred", "c": "vs control", "d": "centred+ctrl"}
REP_ORDER = ("current", "a", "a2", "b", "c", "d")


def rep_colour(rep, chosen_rep):
    return sfs.TEAL if rep == chosen_rep else sfs.NAVY


def panel_normalisation(fig, ax, T, chosen_rep):
    data, cols, ticks, ctrl = [], [], [], []
    for setting in ("RNA alone", "all information"):
        t = T[T["setting"] == setting]
        data.append(t["mean_f1_shuffled_labels"].to_numpy(float))
        cols.append(sfs.CONTROL); ticks.append("shuffled"); ctrl.append(len(data) - 1)
        for rep in REP_ORDER:
            data.append(t.loc[t["representation"] == rep, "mean_f1"].to_numpy(float))
            cols.append(rep_colour(rep, chosen_rep)); ticks.append(REP_SHORT[rep])
    top = max(np.nanmax(np.concatenate(data)), 0.05)
    ax.set_ylim(0, top * 1.15)
    sfs.cond_plot(ax, data, colors=cols, control=ctrl)
    ax.set_xticks(range(len(ticks)))
    ax.set_xticklabels(ticks, rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", pad=4)
    ax.set_ylabel("F1")
    k = len(REP_ORDER) + 1
    sfs.group_line(ax, 0, k - 1, "RNA-seq alone", y_axes=-0.62)
    sfs.group_line(ax, k, 2 * k - 1, "all information", y_axes=-0.62)


def panel_controls(fig, ax, cax, Cs, chosen_rep):
    t = Cs[Cs["setting"] == "all information"].groupby(["representation", "control"])[["ratio", "shuffled_ratio"]].mean()
    controls = list(dict.fromkeys(Cs["control"]))
    rows = ["shuffled genes"] + [REP_SHORT[r] for r in REP_ORDER]
    V = np.full((len(rows), len(controls)), np.nan)
    for j, c in enumerate(controls):
        V[0, j] = np.log2(max(t.loc[(chosen_rep, c), "shuffled_ratio"], 1e-3))
        for i, r in enumerate(REP_ORDER):
            if (r, c) in t.index:
                V[i + 1, j] = np.log2(max(t.loc[(r, c), "ratio"], 1e-3))
    hi = float(np.nanmax(np.abs(V)))
    im = ax.imshow(V, cmap=sfs.diverging_cmap(), norm=sfs.centred_norm(-hi, 0.0, hi), aspect="equal", alpha=sfs.ALPHA)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows)
    ax.set_xticks(range(len(controls)))
    ax.set_xticklabels([c.replace("cell-cycle ", "") for c in controls], rotation=45, ha="right",
                       rotation_mode="anchor")
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("kept together over null (log2)")
    cb.outline.set_visible(False)
    return V, rows, controls


def panel_study(fig, ax1, ax2, stats, T):
    reps = ["a", "a2", "b", "c"]
    v = [100 * stats["study_variance"].get(r, np.nan) for r in reps]
    ax1.set_ylim(0, 100)
    sfs.cond_plot(ax1, [[x] for x in v], colors=[sfs.NAVY] * 4, kind="bar")
    ax1.set_xticks(range(4)); ax1.set_xticklabels([REP_SHORT[r] for r in reps], rotation=45, ha="right",
                                                  rotation_mode="anchor")
    ax1.set_ylabel("Study variance (%)")
    t = T[(T["setting"] == "RNA alone")].groupby("representation")[["study_top_share", "study_top_expected"]].mean()
    vals = [100 * t.loc[r, "study_top_share"] if r in t.index else np.nan for r in reps]
    exp = [100 * t.loc[r, "study_top_expected"] if r in t.index else np.nan for r in reps]
    ax2.set_ylim(0, 100)
    sfs.cond_plot(ax2, [[x] for x in vals], colors=[sfs.NAVY] * 4, kind="bar")
    for i, e in enumerate(exp):
        ax2.plot([i - 0.3, i + 0.3], [e, e], color="black", lw=sfs.MEDIAN_LW)
    ax2.set_xticks(range(4)); ax2.set_xticklabels([REP_SHORT[r] for r in reps], rotation=45, ha="right",
                                                  rotation_mode="anchor")
    ax2.set_ylabel("Top study (%)")
    return v, vals, exp


def qc_figure(norm_dir, out):
    """Supplementary: where the run, study and gene filters cut (the thresholds of expression_views)."""
    from parascape import expression_views as EV
    R = pd.read_csv(os.path.join(norm_dir, "qc_runs.csv"), index_col=0)
    G = pd.read_csv(os.path.join(norm_dir, "qc_genes.csv"), index_col=0)
    fig = sfs.figure(7.4, 2.35)
    axes = [sfs.square_axes(fig, 0.5 + i * 1.82, 0.55, 1.35) for i in range(4)]
    x = np.log10(R["parasite_reads"].clip(lower=1))
    axes[0].hist(x, bins=40, color=sfs.NAVY, alpha=sfs.ALPHA)
    axes[0].axvline(np.log10(EV.MIN_PARASITE_READS), **sfs.REFLINE)
    axes[0].set_xlabel("Parasite reads per run (log10)"); axes[0].set_ylabel("Runs")
    r = R["replicate_r"].dropna().clip(lower=0)
    axes[1].hist(r, bins=40, color=sfs.NAVY, alpha=sfs.ALPHA)
    axes[1].axvline(EV.MIN_REPLICATE_R, **sfs.REFLINE)
    axes[1].set_xlabel("Replicate correlation (Spearman)"); axes[1].set_ylabel("Runs")
    ok = R["pass_depth"] & R["pass_replicate"]
    n = ok.groupby(R["study"]).sum()
    axes[2].hist(n.clip(upper=40), bins=np.arange(0, 42, 1), color=sfs.NAVY, alpha=sfs.ALPHA)
    axes[2].axvline(EV.MIN_STUDY_RUNS - 0.5, **sfs.REFLINE)
    axes[2].set_xlabel("Passing runs per study"); axes[2].set_ylabel("Studies")
    axes[3].hist(G["studies_expressed"], bins=40, color=sfs.NAVY, alpha=sfs.ALPHA)
    axes[3].axvline(EV.MIN_GENE_STUDIES - 0.5, **sfs.REFLINE)
    axes[3].set_xlabel("Studies with TPM >= 1"); axes[3].set_ylabel("Genes")
    for a, L in zip(axes, "ABCD"):
        sfs.panel_letter(fig, a, L)
    from matplotlib.lines import Line2D
    fig.legend([Line2D([], [], **sfs.REFLINE)], ["threshold"], loc="upper right", frameon=False)
    print("QC check_figure:", sfs.check_figure(fig))
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(out, f"figure_cluster_all_qc.{ext}"), dpi=300)
    pd.DataFrame({"rule": ["parasite reads per run >=", "replicate correlation >=", "passing runs per study >=",
                           "studies with TPM >= 1 per gene >="],
                  "threshold": [EV.MIN_PARASITE_READS, EV.MIN_REPLICATE_R, EV.MIN_STUDY_RUNS, EV.MIN_GENE_STUDIES],
                  "kept": [int(R["pass_depth"].sum()), int(R["pass_replicate"].sum()), int((n >= EV.MIN_STUDY_RUNS).sum()),
                           int(G["keep"].sum())],
                  "of": [len(R), len(R), len(n), len(G)]}).to_csv(os.path.join(out, "qc_thresholds.csv"), index=False)


def f1_figure(runs_dir, select_dir, parts, out):
    """Validation: class recovery F1 per label on untouched families, E15 against all information (first
    default and chosen strategy), with the shuffled-label control on the chosen partition."""
    fpath = os.path.join(out, "f1_validation_data.csv")
    if REDRAW and os.path.exists(fpath):
        return _f1_draw(pd.read_csv(fpath), out)
    import e15_global_search as E15
    _n, _v, _e, labels, _D, dev, fin, _f, _vn = E15.setup(False)
    res = json.load(open(os.path.join(runs_dir, "results.json")))["arms"]
    fin_sel = json.load(open(os.path.join(select_dir, "final.json")))
    chosen = fin_sel["top"][0]
    rows = []
    for arm, seeds in (("E15 chosen", res["E15 chosen"]), ("first default", res[ALL])):
        for sd, v in seeds.items():
            rows += [{"arm": arm, "seed": int(sd), "label": k, "f1": x} for k, x in v["per_label"].items()]
    for g in chosen["seeds"]:
        rows += [{"arm": "chosen", "seed": g["seed"], "label": k, "f1": x} for k, x in g["per_label"].items()]
    for b in range(5):
        sh = {}
        for i, (name, (y, kind)) in enumerate(labels.items()):
            yy = y.copy()
            ok = pd.notna(yy)
            yy[ok] = np.random.default_rng(9000 + 31 * b + i).permutation(yy[ok])
            sh[name] = (yy, kind)
        _m, per, _l = E15.score(parts[(ALL, 0)], sh, dev, fin)
        rows += [{"arm": "shuffled", "seed": b, "label": k, "f1": x} for k, x in per.items()]
    F = pd.DataFrame(rows)
    F.to_csv(fpath, index=False)
    return _f1_draw(F, out)


def _f1_draw(F, out):
    short = {"host-facing (papers)": "host-facing", "effect on host": "host effect", "hyperLOPIT niche": "hyperLOPIT",
             "compartment (papers)": "compartment", "enzymatic function (EC class)": "EC class",
             "cell-cycle phase": "cell cycle", "interaction module (STRING, measured in Toxoplasma)": "STRING meas.",
             "interaction module (STRING, copied by orthology)": "STRING orth.",
             "complex (CORUM human, copied by orthology)": "CORUM", "KEGG pathway (copied by orthology)": "KEGG",
             "hyperLOPIT niche (copied by orthology)": "LOPIT orth."}
    arms = [("shuffled", "shuffled labels", sfs.CONTROL), ("E15 chosen", "E15", sfs.MAGENTA),
            ("first default", "all info. (first)", sfs.LIGHTBLUE), ("chosen", "all info. (chosen)", sfs.TEAL)]
    labs = list(short) + ["mean"]
    mean = F.groupby(["arm", "seed"])["f1"].mean().reset_index().assign(label="mean")
    F2 = pd.concat([F, mean])
    fig = sfs.figure(6.0, 4.1)
    halves = [labs[:6], labs[6:]]
    axes = []
    for r, part_labs in enumerate(halves):
        ax = sfs.cond_axes(fig, 0.5, 2.3 - r * 1.95, len(part_labs) * len(arms), 1.3)
        data, cols, ctrl = [], [], []
        for lb in part_labs:
            for arm, _nm, colour in arms:
                data.append(F2[(F2["arm"] == arm) & (F2["label"] == lb)]["f1"].to_numpy(float))
                cols.append(colour)
                if arm == "shuffled":
                    ctrl.append(len(data) - 1)
        ax.set_ylim(0, 0.75)
        sfs.cond_plot(ax, data, colors=cols, control=ctrl)
        ax.set_xticks([])
        ax.set_ylabel("F1")
        for i, lb in enumerate(part_labs):
            sfs.group_line(ax, i * len(arms), i * len(arms) + len(arms) - 1, short.get(lb, lb), y_axes=-0.06)
        axes.append(ax)
    from matplotlib.patches import Patch
    fig.legend([Patch(color=c, alpha=sfs.ALPHA, lw=0) for _a, _n, c in arms], [n for _a, n, _c in arms],
               loc="upper center", ncol=4, frameon=False)
    print("F1 check_figure:", sfs.check_figure(fig))
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(out, f"figure_cluster_all_f1_validation.{ext}"), dpi=300)
    return F2.groupby(["arm", "label"])["f1"].agg(["mean", "std"]).reset_index()


# ----------------------------------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--runs", required=True, help="cluster_all_validate.py output (E8, E10, E15 arms)")
    ap.add_argument("--select", required=True, help="cluster_all_select.py output (the chosen strategy)")
    ap.add_argument("--norm", required=True, help="cluster_all_normalisation.py output")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--redraw", action="store_true", help="draw from the panel data already written")
    args = ap.parse_args(argv)
    global REDRAW
    REDRAW = args.redraw
    os.makedirs(args.out, exist_ok=True)
    sfs.apply_style()
    nodes = pd.read_parquet(NODES15)
    ids = nodes["gene_id"].astype(str).to_numpy()
    z = np.load(os.path.join(args.runs, "partitions.npz"), allow_pickle=True)
    assert (z["gene_id"] == ids).all()
    parts = {}
    for k in z.files:
        if "|" in k:
            a, s_ = k.rsplit("|", 1)
            if a in ("E8 reference", "E10 default", "E15 chosen"):
                parts[(a, int(s_))] = z[k]
    final = json.load(open(os.path.join(args.select, "final.json")))
    key = json.dumps(final["chosen"], sort_keys=True)
    zs = np.load(os.path.join(args.select, "partitions.npz"), allow_pickle=True)
    for k in zs.files:
        if k.startswith(key + "|"):
            parts[(ALL, int(k.rsplit("|", 1)[1]))] = zs[k]
    emb = np.load(os.path.join(args.runs, "embeddings_seed0.npz"))
    res = pickle.load(open(os.path.join(args.select, "chosen_seed0.pkl"), "rb"))
    chosen_rep = final["chosen"]["rna"]
    if not len(res.enrichment):                     # a run kept without its reading: read it here
        CA0 = __import__("parascape.cluster_all", fromlist=["x"])
        res.enrichment = CA0.enrichment(res.partition, CA0.known_labels(nodes))
    T = pd.read_parquet(os.path.join(args.norm, "results.parquet"))
    Cs = pd.read_parquet(os.path.join(args.norm, "controls.parquet"))
    stats = json.load(open(os.path.join(args.norm, "expression_stats.json")))
    pairs, complexes = pair_sets(ids)
    keep = untouched(nodes)
    ident = pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")
    gname = ident["gene_name"].reindex(ids).fillna("").astype(str).replace({"N/A": "", "nan": ""})
    names = np.where(gname.to_numpy() == "", [g.replace("TGME49_", "") for g in ids], gname.to_numpy())

    gpath, hpath = os.path.join(args.out, "panel_c_complexes_data.csv"), os.path.join(args.out, "panel_d_pair_recall_data.csv")
    if args.redraw and os.path.exists(gpath) and os.path.exists(hpath):   # redraw from the stored panel data
        G, Hd = pd.read_csv(gpath), pd.read_csv(hpath)
    else:
        G = panel_g_data(parts, pairs, complexes, keep)
        Hd = panel_h_data(emb, res, pairs, keep)
    G.to_csv(os.path.join(args.out, "panel_c_complexes_data.csv"), index=False)
    Hd.to_csv(os.path.join(args.out, "panel_d_pair_recall_data.csv"), index=False)
    T.to_csv(os.path.join(args.out, "panel_a_normalisation_data.csv"), index=False)
    Cs.to_csv(os.path.join(args.out, "panel_b_positive_controls_data.csv"), index=False)

    known = np.unique(np.vstack([pairs["CORUM"], pairs["STRING meas."]]), axis=0)
    p_all, p_old = res.partition, parts[("E8 reference", 0)]
    cnames = cluster_names(res)
    chosen = pick_clusters(res, p_old, known, cnames)
    cls = gene_classes(p_all, p_old, known)
    upath = os.path.join(args.out, "panel_e_umap_data.csv")
    if args.redraw and os.path.exists(upath):
        xy = pd.read_csv(upath)[["umap1", "umap2"]].to_numpy(float)
    else:
        import umap
        U = umap.UMAP(n_neighbors=15, min_dist=0.1, metric="cosine", random_state=0).fit_transform(res.embedding)
        xy = np.full((len(ids), 2), np.nan)
        xy[res.rows] = U
    pd.DataFrame({"gene_id": ids, "umap1": xy[:, 0], "umap2": xy[:, 1], "class": cls, "cluster": p_all,
                  "confidence": res.confidence}).to_csv(os.path.join(args.out, "panel_e_umap_data.csv"), index=False)

    CA = __import__("parascape.cluster_all", fromlist=["x"])
    labels = CA.known_labels(nodes)
    member_rows = []
    for c, (nm, lab, klass) in cnames.items():
        mem = np.flatnonzero(p_all == c)
        y = labels.get(lab)
        ann = set(mem[np.asarray([str(v) == str(klass) for v in y[mem]])]) if y is not None else set()
        member_rows += [(c, g, g in ann) for g in mem]
    teal = [g for c, g, a in member_rows if not a]
    ev = CA.gene_evidence(res, teal)
    ev = ev[ev["toward_cluster"] >= 0.3].assign(score=lambda d: d["toward_cluster"] * d["cluster_vs_random"])
    top = {g: "; ".join(f"{CA.VIEW_NAMES.get(v, v)} ({t:.2f})" for v, t in zip(d["view"].head(3), d["toward_cluster"].head(3)))
           for g, d in ev.sort_values("score", ascending=False).groupby("gene")}
    niche = labels.get("hyperLOPIT niche")
    cand = pd.DataFrame([{"cluster": c, "cluster_name": cnames[c][0], "named_by": cnames[c][1], "gene_id": ids[g],
                          "gene_name": gname.iloc[g] if gname.iloc[g] not in ("N/A", "nan") else "",
                          "product": ident["product"].get(ids[g], ""), "confidence": round(float(res.confidence[g]), 3),
                          "pulled_toward_cluster_by": top.get(g, ""),
                          "hyperLOPIT_niche": niche[g] if niche is not None and niche[g] is not None else "",
                          "in_panel_g": c in set(chosen["cluster"])} for c, g, a in member_rows if not a])
    cand = cand.sort_values(["in_panel_g", "cluster", "confidence"], ascending=[False, True, False])
    cand["rank_in_cluster"] = cand.groupby("cluster").cumcount() + 1
    cand.to_csv(os.path.join(args.out, "candidate_new_members.csv"), index=False)

    # ------------------------------------------------------------------ the figure
    fig = sfs.figure(7.7, 10.9)
    aax = sfs.cond_axes(fig, 0.5, 8.75, 2 * (len(REP_ORDER) + 1), 1.35)
    panel_normalisation(fig, aax, T, chosen_rep)
    sfs.panel_letter(fig, aax, "A")
    bax = sfs.free_axes(fig, 4.75, 8.75, 12 * 0.2, 7 * 0.2, kind="other")
    cax = sfs.free_axes(fig, 4.75 + 12 * 0.2 + 0.1, 8.75, 0.08, 7 * 0.2, kind="other")
    V, vrows, vcols = panel_controls(fig, bax, cax, Cs, chosen_rep)
    pd.DataFrame(V, index=vrows, columns=vcols).to_csv(os.path.join(args.out, "panel_b_heatmap_log2.csv"))
    sfs.panel_letter(fig, bax, "B", dx_in=1.0)
    gax = sfs.cond_axes(fig, 0.5, 6.0, 2 * len(ARMS), 1.35)
    draw_bars(fig, gax, G, ["complexes", "STRING pairs"], "excess_points", "Recalled above null (points)", ref0=True)
    sfs.panel_letter(fig, gax, "C")
    hax = sfs.cond_axes(fig, 3.15, 6.0, 4 * len(ARMS), 1.35)
    draw_bars(fig, hax, Hd, list(pairs), "recalled_pct", "Recalled (%)")
    hax.axhline(10, **sfs.REFLINE)
    sfs.panel_letter(fig, hax, "D")
    # E: UMAP and insets
    jax = sfs.square_axes(fig, 0.5, 2.55, 2.55)
    order = ["other", "both", "old map", "all information"]
    for k in order:
        m = (cls == k) & np.isfinite(xy[:, 0])
        jax.scatter(xy[m, 0], xy[m, 1], s=1.0 if k == "other" else 1.8, color=CLASS_COLOUR[k], alpha=sfs.ALPHA,
                    lw=0, rasterized=True, label=k)
    lo_, hi_ = np.nanpercentile(xy, 0.5, axis=0), np.nanpercentile(xy, 99.5, axis=0)
    pad_ = 0.04 * (hi_ - lo_)
    jax.set_xlim(lo_[0] - pad_[0], hi_[0] + pad_[0]); jax.set_ylim(lo_[1] - pad_[1], hi_[1] + pad_[1])
    jax.set_xticks([]); jax.set_yticks([])
    jax.set_xlabel("UMAP 1"); jax.set_ylabel("UMAP 2")
    h, l = jax.get_legend_handles_labels()
    jax.legend(h[::-1], l[::-1], loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=4, markerscale=3,
               handletextpad=0.1, columnspacing=0.6)
    sfs.panel_letter(fig, jax, "E")
    from matplotlib.patches import Rectangle
    for i, (c, nm) in enumerate(zip(chosen["cluster"], chosen["name"])):
        mem = np.flatnonzero((p_all == c) & np.isfinite(xy[:, 0]))
        # the box holds the densest part of the cluster: the 70 % of members nearest its median
        med = np.nanmedian(xy[mem], axis=0)
        dist = np.linalg.norm(xy[mem] - med, axis=1)
        core = mem[dist <= np.quantile(dist, 0.7)]
        lo, hi = np.nanmin(xy[core], axis=0), np.nanmax(xy[core], axis=0)
        cx, cy = (lo + hi) / 2
        w, hgt = max(hi[0] - lo[0], 0.5) * 1.15, max(hi[1] - lo[1], 0.4) * 1.15
        bx = (cx - w / 2, cy - hgt / 2)
        jax.add_patch(Rectangle(bx, w, hgt, fill=False, lw=0.6, ec=BOX[i], zorder=4))
        col, row = i % 2, i // 2
        iax = sfs.free_axes(fig, 3.35 + col * 1.5, 3.95 - row * 1.4, 1.3, 0.95, kind="other")
        inside = np.flatnonzero((xy[:, 0] >= bx[0]) & (xy[:, 0] <= bx[0] + w) & (xy[:, 1] >= bx[1])
                                & (xy[:, 1] <= bx[1] + hgt))
        for k in order:
            m = inside[cls[inside] == k]
            iax.scatter(xy[m, 0], xy[m, 1], s=3, color=CLASS_COLOUR[k], alpha=sfs.ALPHA, lw=0, zorder=2)
        ms = set(mem) & set(inside)                 # edges between members inside the box only
        for x, y in known:
            if x in ms and y in ms:
                iax.plot([xy[x, 0], xy[y, 0]], [xy[x, 1], xy[y, 1]], color=BOX[i], lw=0.4, alpha=sfs.ALPHA, zorder=1)
        iax.set_xlim(bx[0], bx[0] + w); iax.set_ylim(bx[1], bx[1] + hgt)
        iax.set_xticks([]); iax.set_yticks([])
        for sp in iax.spines.values():
            sp.set_color(BOX[i])
        iax.set_title("\n".join(textwrap.wrap(nm, 22)[:2]), fontsize=sfs.FONT_PT, loc="left")
    # F: study identity
    f1 = sfs.cond_axes(fig, 6.65, 4.05, 4, 0.8)
    f2 = sfs.cond_axes(fig, 6.65, 2.7, 4, 0.8)
    sv = panel_study(fig, f1, f2, stats, T)
    sfs.panel_letter(fig, f1, "F", dx_in=0.5, dy_in=0.02)
    # G: networks
    knet = []
    for i, (c, nm) in enumerate(zip(chosen["cluster"], chosen["name"])):
        kax = sfs.free_axes(fig, 0.15 + i * 1.88, 0.35, 1.75, 1.25, kind="other")
        _n, lab, klass = cnames[c]
        mem = np.flatnonzero(p_all == c)
        y = labels.get(lab)
        ann = set(mem[np.asarray([str(v) == str(klass) for v in y[mem]])]) if y is not None else set()
        shown, ne = network(kax, mem, ann, res.confidence, known, names, BOX[i])
        kax.set_title("\n".join(textwrap.wrap(nm, 26)[:2]), fontsize=sfs.FONT_PT)
        knet.append({"cluster": c, "name": nm, "named_by": lab, "class": klass, "genes_in_cluster": len(mem),
                     "annotated_in_cluster": len(ann), "known_pairs_in_cluster": int(chosen.iloc[i]["known_pairs"]),
                     "known_pairs_only_all_information": int(chosen.iloc[i]["only_all"]),
                     "shown": ";".join(ids[g] for g in shown),
                     "shown_annotated": ";".join(ids[g] for g in shown if g in ann), "edges_drawn": ne})
        if i == 0:
            sfs.panel_letter(fig, kax, "G", dx_in=0.12)
    pd.DataFrame(knet).to_csv(os.path.join(args.out, "panel_g_networks_data.csv"), index=False)
    from matplotlib.lines import Line2D
    fig.legend([Line2D([], [], marker="o", ls="", color=sfs.NAVY, alpha=sfs.ALPHA, ms=4),
                Line2D([], [], marker="o", ls="", color=sfs.TEAL, alpha=sfs.ALPHA, ms=4),
                Line2D([], [], **sfs.REFLINE)],
               ["annotated to the shared label", "other members (candidates)", "reference (C: null; D: 10 %)"],
               loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3, frameon=False)
    fig.text(0.99, 0.997, "PRELIMINARY", ha="right", va="top", fontsize=sfs.SMALL_PT, color=sfs.CONTROL)
    print("check_figure:", sfs.check_figure(fig))
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(args.out, f"figure_cluster_all.{ext}"), dpi=300)
    qc_figure(args.norm, args.out)
    f1 = f1_figure(args.runs, args.select, parts, args.out)
    f1.to_csv(os.path.join(args.out, "f1_validation_summary.csv"), index=False)
    summary = {"chosen": final["chosen"], "panel_c": G.groupby(["group", "arm"])["excess_points"].agg(["mean", "std"]).round(2).reset_index().to_dict("records"),
               "panel_d": Hd.round(2).to_dict("records"), "panel_g": knet,
               "study_variance_pct": sv[0], "cluster_top_study_pct": sv[1], "expected_top_study_pct": sv[2]}
    json.dump(summary, open(os.path.join(args.out, "figure_numbers.json"), "w"), indent=1, default=float)
    print(json.dumps(summary, indent=1, default=float)[:4000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
