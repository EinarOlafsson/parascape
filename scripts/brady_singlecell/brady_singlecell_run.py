"""Everything the bradyzoite single-cell figure is drawn from, computed by ParaScape modules.

The figure asks one question: do the bradyzoite states a tissue cyst holds, and the drug responses
that reach them, survive being re-clustered by ParaScape instead of by hand?

Three families of clusters of the SAME 15,177 cells are carried through side by side, so that no
side can be scored by a kinder rule than the other:

* ``paper``      the ten regions M1-M9 and G10 of the bradyzoite manuscript (the old clustering);
* ``parascape``  the six consensus clusters ParaScape chose on the same input (the new clustering),
                 read from ``results_v150f_parascape/cells_parascape.tsv``;
* ``published``  the groups A-E of Ulu and colleagues, which are the external reference both
                 clusterings are scored against and are never renamed.

What is computed here, and by which module:

* ``parascape.cluster_axis.markers_one_vs_rest`` -- the marker genes of every cluster of all three
  families, from the cells, by one rule;
* ``parascape.cluster_axis.test_clusters_against_axis`` -- for every cluster and every treatment,
  whether the treatment moves that cluster's markers more than random genes matched to them one by
  one on expression; with the detection limit and the "not measured" answer the module enforces;
* ``parascape.cluster_validation.partition_label_agreement`` -- pair precision, pair recall, pair
  F1, class precision/recall/F1 by majority label, the largest cluster share and the count of tiny
  clusters, for each clustering against each reference labelling, with shuffled clusters as the
  control.

The treatment axes themselves are read through the bradyzoite project's own loader
(``notebooks/external_cell_maps.drug_axes``), which opens the deposited files of the six published
drug studies and the in vivo CRISPR screen and residualises the alkaline induction axis out of each,
exactly as the bradyzoite manuscript quotes them. That loader is LEGACY: it reads and reshapes
deposits, it computes no result, and every statistic below is the module's.

Resumable: each output file is written once and skipped if present; ``RUN.DONE`` appears when all
of them exist.

    OMP_NUM_THREADS=1 ~/anaconda3/envs/toxo-sc/bin/python -I brady_singlecell_run.py --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
BRADY = "/media/carruthers/mnt3/claude/brady_metabolic_classes"
PARA = f"{BRADY}/results_v150f_parascape"
RES = f"{BRADY}/results_v150f"
H5AD = f"{BRADY}/data/processed/v150f_clustered.h5ad"

#: The chosen map is the one `cluster_search.choose_map` picked, never one picked by eye.
MAP_SELECTION = f"{PARA}/maps_choice/map_selection_v3.json"

#: Region order on every axis: grouped by the published group each region overlaps most, which is
#: the order the bradyzoite figures use.
PAPER_ORDER = ["M5", "M8", "M3", "M4", "M7", "M1", "M2", "M6", "M9", "G10"]
PUBLISHED_ORDER = ["A", "B", "C", "D", "E"]

#: What each treatment is, in the words of the study it comes from.
TREATMENTS = [
    ("BKI1708_rna", "BKI-1708, transcriptome"),
    ("BKI1708_protein", "BKI-1708, proteome"),
    ("Compound1_ME49", "Compound 1, ME49"),
    ("Compound1_GT1", "Compound 1, GT1"),
    ("Compound1_CTGara", "Compound 1, CTGara"),
    ("lumefantrine", "lumefantrine"),
    ("pyrimethamine", "pyrimethamine"),
    ("invivo_fitness_GSE229548", "fitness in a mouse"),
]

N_NULL = 2000
SEED = 20261203
SHUFFLES = 30


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------------------------- the cells
def cells_and_matrix():
    """The clustered cells of the bradyzoite analysis, with all three clusterings on each cell."""
    import scanpy as sc

    A = sc.read_h5ad(H5AD)
    P = pd.read_csv(f"{PARA}/cells_parascape.tsv", sep="\t").set_index("cell")
    missing = [c for c in A.obs_names if c not in P.index]
    if missing:
        raise SystemExit(f"{len(missing)} clustered cells carry no ParaScape cluster")
    P = P.loc[A.obs_names]
    X = np.asarray(A.X.todense(), dtype=np.float32)
    frame = pd.DataFrame({
        "cell": list(A.obs_names),
        "capture": P["capture"].to_numpy(),
        "paper": A.obs["cluster"].astype(str).to_numpy(),
        "parascape": P["parascape"].astype(str).to_numpy(),
        "published": A.obs["published_subtype"].astype(str).to_numpy(),
        "marker_group": P["mk"].astype(str).to_numpy(),
        "half": P["half"].to_numpy(),
    })
    for column in ("published", "marker_group"):
        frame[column] = frame[column].replace({"unknown": np.nan, "nan": np.nan, "None": np.nan})
    log(f"cells {X.shape[0]:,}  genes {X.shape[1]:,}  "
        f"paper {frame.paper.nunique()}  ParaScape {frame.parascape.nunique()}")
    return frame, X, [str(g) for g in A.var_names]


def chosen_map(frame) -> pd.DataFrame:
    """The two-dimensional map `choose_map` picked, one row per cell, with every label on it."""
    selection = json.load(open(MAP_SELECTION))
    name = selection["chosen_map"]
    order = pd.read_csv(f"{PARA}/maps_choice/cells.tsv", sep="\t")["cell"].to_numpy()
    xy = np.load(f"{PARA}/maps_choice/maps/{name}.npy")
    if len(order) != len(xy):
        raise SystemExit("the map and the cell order disagree")
    M = pd.DataFrame({"cell": order, "x": xy[:, 0], "y": xy[:, 1]})
    M = M.merge(frame, on="cell", how="inner")
    M.attrs["map"] = name
    log(f"map {name}: {len(M):,} cells")
    return M, selection


# ------------------------------------------------------------------- markers, by one rule for all
def all_markers(frame, X, genes, out: str) -> dict:
    """Marker sets for every cluster of all three families, from the cells, by one module call."""
    path = f"{out}/markers.tsv"
    if os.path.exists(path):
        T = pd.read_csv(path, sep="\t")
        sets = {}
        for (family, cluster), t in T[T.is_marker].groupby(["family", "cluster"]):
            sets.setdefault(family, {})[cluster] = list(t.sort_values("rank_sum_z",
                                                                      ascending=False).gene_id)
        for family in ("paper", "parascape", "published"):
            for cluster in sorted(set(T[T.family == family].cluster)):
                sets.setdefault(family, {}).setdefault(cluster, [])
        log(f"markers: read {path}")
        return sets
    from parascape import cluster_axis as CA

    sets, tables = {}, []
    for family in ("paper", "parascape", "published"):
        keep = frame[family].notna().to_numpy()
        got, table = CA.markers_one_vs_rest(X[keep], genes, frame[family].to_numpy()[keep])
        table.insert(0, "family", family)
        tables.append(table)
        sets[family] = got
        log(f"markers {family}: " + ", ".join(f"{k} {len(v)}" for k, v in sorted(got.items())))
    pd.concat(tables, ignore_index=True).to_csv(path, sep="\t", index=False)
    return sets


# ---------------------------------------------------------------------------- the drug mapping
def drug_mapping(sets: dict, expression: pd.Series, out: str) -> pd.DataFrame:
    """Every cluster of every family against every treatment, by the axis module."""
    path = f"{out}/drug_by_cluster_module.tsv"
    if os.path.exists(path):
        log(f"drug mapping: read {path}")
        return pd.read_csv(path, sep="\t")
    sys.path.insert(0, f"{BRADY}/notebooks")
    import external_cell_maps as ECM                                   # legacy loader only

    from parascape import cluster_axis as CA

    alkaline = ECM.alkaline_axis()
    axes = {k: ECM.residualise(v, alkaline) for k, v in ECM.drug_axes(RES).items()}
    screen = pd.read_csv(f"{RES}/druggability_with_invivo_metabolism_screen.tsv", sep="\t",
                         index_col=0)
    s = screen[screen.in_vivo_wild_type_mice.notna() & screen.in_vitro_passage_vs_library.notna()]
    y = s.in_vivo_wild_type_mice.to_numpy(float)
    x = s.in_vitro_passage_vs_library.to_numpy(float)
    axes["invivo_fitness_GSE229548"] = pd.Series(y - np.polyval(np.polyfit(x, y, 1), x),
                                                 index=s.index.astype(str))
    rows = []
    for treatment, label in TREATMENTS:
        axis = axes[treatment]
        for family, got in sets.items():
            for direction, absolute in (("size of the move", True), ("direction", False)):
                r = CA.test_clusters_against_axis(got, axis, expression, axis_name=label,
                                                  n_null=N_NULL, seed=SEED, absolute=absolute)
                t = r.table.reset_index().rename(columns={"index": "cluster"})
                t.insert(0, "family", family)
                t.insert(1, "treatment", treatment)
                t.insert(2, "treatment_label", label)
                t.insert(3, "effect_kind", direction)
                t["genes_in_axis"] = r.n_genes_in_axis
                t["n_null"] = r.n_null
                rows.append(t)
                # Log INSIDE the effect-kind loop. It used to sit outside it, so every line
                # reported the direction result while claiming to summarise the treatment, and
                # "pyrimethamine reaches no cluster" was read off those lines and repeated. The
                # table was always right; only the log, and the sentences taken from it, were not.
                log(f"{label} x {family} ({direction}): {r.summary()}")
    T = pd.concat(rows, ignore_index=True)
    T.to_csv(path, sep="\t", index=False)
    return T


# ---------------------------------------------------------------- old clustering versus new one
def agreement(frame, out: str) -> pd.DataFrame:
    """Each clustering against each reference labelling, with shuffled clusters as the control."""
    path = f"{out}/agreement.tsv"
    if os.path.exists(path):
        log(f"agreement: read {path}")
        return pd.read_csv(path, sep="\t")
    from parascape import cluster_validation as CV

    rows = []
    for which, reference in (("published groups A-E", "published"),
                             ("published marker groups", "marker_group")):
        for family in ("paper", "parascape"):
            codes = pd.Categorical(frame[family]).codes
            for half in ("held-out cells", "all cells"):
                keep = (frame["half"] == "held").to_numpy() if half == "held-out cells" \
                    else np.ones(len(frame), bool)
                r = CV.partition_label_agreement(codes[keep], frame[reference].to_numpy()[keep],
                                                 shuffles=SHUFFLES, seed=SEED)
                per = r.pop("per_class_f1")
                rows.append({"reference": which, "clustering": family, "cells": half, **r,
                             **{f"f1 {k}": v for k, v in per.items()}})
                log(f"{family} vs {which} ({half}): pair precision "
                    f"{r['pair_precision']:.3f}, pair recall {r['pair_recall']:.3f}, "
                    f"class F1 {r['class_f1']:.3f}, largest {r['largest_share']:.3f}")
    T = pd.DataFrame(rows)
    T.to_csv(path, sep="\t", index=False)
    return T


def crosswalk(frame, out: str) -> pd.DataFrame:
    """How the cells of each old region are distributed over the new clusters."""
    path = f"{out}/crosswalk.tsv"
    if os.path.exists(path):
        return pd.read_csv(path, sep="\t")
    T = (frame.groupby(["paper", "parascape"]).size().rename("cells").reset_index())
    T["share_of_region"] = T["cells"] / T.groupby("paper")["cells"].transform("sum")
    T["share_of_cluster"] = T["cells"] / T.groupby("parascape")["cells"].transform("sum")
    T.to_csv(path, sep="\t", index=False)
    return T


def sizes(frame, out: str) -> pd.DataFrame:
    """Cluster sizes of both clusterings, in cells, which is where the largest share comes from."""
    path = f"{out}/cluster_sizes.tsv"
    if os.path.exists(path):
        return pd.read_csv(path, sep="\t")
    rows = []
    for family in ("paper", "parascape"):
        counts = frame[family].value_counts()
        for cluster, n in counts.items():
            rows.append({"clustering": family, "cluster": cluster, "cells": int(n),
                         "share": float(n / counts.sum())})
    T = pd.DataFrame(rows)
    T.to_csv(path, sep="\t", index=False)
    return T


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", default="/media/carruthers/mnt2/parascape/brady_sc_2026_12_03")
    args = p.parse_args()
    out = args.out
    os.makedirs(out, exist_ok=True)
    sys.path.insert(0, ROOT)

    frame, X, genes = cells_and_matrix()
    M, selection = chosen_map(frame)
    if not os.path.exists(f"{out}/map_cells.tsv"):
        M.to_csv(f"{out}/map_cells.tsv", sep="\t", index=False)
        json.dump({"chosen_map": selection["chosen_map"], "rule": selection["rule"],
                   "n_cells": int(len(M)), "n_genes": int(len(genes))},
                  open(f"{out}/map_choice.json", "w"), indent=1)
    sets = all_markers(frame, X, genes, out)
    crosswalk(frame, out)
    sizes(frame, out)
    agreement(frame, out)
    expression = pd.Series(X.mean(0), index=genes, name="mean_expression")
    if not os.path.exists(f"{out}/mean_expression.tsv"):
        expression.to_csv(f"{out}/mean_expression.tsv", sep="\t")
    del X
    drug_mapping(sets, expression, out)
    open(f"{out}/RUN.DONE", "w").write("done\n")
    log("RUN.DONE")


if __name__ == "__main__":
    main()
