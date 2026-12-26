"""The P. falciparum corpus in the shape the paper figures read, so figures 2, 3 and 5 run on it.

Figures 2, 3 and 5 of the ParaScape paper all read ONE object: the battery inputs that
`label_benchmark.build_inputs` writes for T. gondii (`settings/baseline/inputs.pkl`) -- gene ids,
gene families, a dict of prepared genes x columns blocks keyed by DATA KIND, the label axes, the
orthology-copied labels and the product names. Einar 2026-12-26: "do figures 2 and 3 exactly, but
on plasmodium". The figures therefore need the same object for P. falciparum, not new panels.

Before this, both P. falciparum figures predicted from `data/pf_nodes.parquet` alone: 126
measurement columns of generic aggregates with no per-study structure, so there was nothing for a
design sweep to sweep and the accuracy was poor. This module builds the same structure from the
SAME two sources the P. falciparum network page already uses, through the same code:

* `data/pf_nodes.parquet`, grouped into views by `cluster_all.feature_views` -- the one
  implementation that also groups the T. gondii table -- and then named by DATA KIND with exactly
  the `label_benchmark.TYPES` names, so a block of one kind carries one name in both parasites.
* the tier-1 store views built by `scripts/plasmodium/build_pf_tier1_views.py`
  (arrays.parquet 6,972 columns over 150 studies, rna_b 99 over 13, tables 78 over 4, ms 37 over
  37), loaded by `build_pf_site_data.tier1_views` so the per-study scale of 1/sqrt(columns of its
  study) that the views ship is the scale the blocks carry, as in T. gondii.
* the sequence and structure features of `scripts/plasmodium/build_pf_esm.py` and
  `build_pf_structure_sequences.py` (ESM-2, secondary structure, the 3Di alphabet).

Nothing is invented: a kind T. gondii has and P. falciparum has not is LEFT OUT and named in
`missing_kinds()`, and a label axis with no P. falciparum counterpart is named in
`AXIS_COUNTERPART` with the reason, which comes from `label_types.ONE_ORGANISM` where that records
one.

    from parascape import pf_blocks
    D = pf_blocks.build_inputs()                     # the same dict shape as the T. gondii battery
    pf_blocks.write_inputs("/media/carruthers/mnt1/pf_battery")   # settings/baseline/inputs.pkl
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))

#: the tier-1 store views (`scripts/plasmodium/build_pf_tier1_views.py`)
VIEWS_DIR = os.environ.get("PARASCAPE_PF_VIEWS",
                           "/media/carruthers/mnt2/parascape/plasmodium/site_build/views")
#: the P. falciparum gene table
NODES = os.path.join(HERE, "data", "pf_nodes.parquet")
#: the P. falciparum ESM-2 features and predicted-fold sequences (`build_pf_esm.py`)
ESM = os.environ.get("PARASCAPE_PF_ESM", "/media/carruthers/mnt2/parascape/fig1_pf/pf_esm_features.parquet")
STRUCTURE_DIR = os.environ.get("PARASCAPE_PF_STRUCTURE_SEQS",
                               "/media/carruthers/mnt2/parascape/fig1_pf/structure_seqs")

#: Columns a label is read from: kept out of the features so a label is never its own input
#: (`build_pf_site_data.LABEL_SOURCES`, plus the columns the axes below are cut from).
LABEL_SOURCES = ("lopit_pf_svm_score", "pb_transferred_growth_rate", "pb_transfer_confidence",
                 "pb_transferred_liver_log2fc", "n_tm", "idc_peak_hour", "idc_cycling_amplitude",
                 "complex_id", "complex_size", "export_pred_tier", "stage_margin_derived")

#: view of the gene table -> the DATA KIND it belongs to, inverted from `label_benchmark.TYPES` so
#: a P. falciparum block and a T. gondii block of one kind carry one name.
KIND_OF_VIEW = {"translation": "ribosome profiling", "protein_abundance": "MS abundance",
                "modification": "PTM", "chromatin": "chromatin", "fitness": "CRISPR fitness screens",
                "phenotype": "CRISPR fitness screens", "conservation": "conservation",
                "strain_variation": "between-strain variation", "lineage": "lineage breadth",
                "sequence": "sequence / structure", "structure_computed": "sequence / structure",
                "structure_measured": "sequence / structure", "domain": "sequence / structure",
                "interaction": "IP-MS / proximity", "host_response": "host response",
                # `transcript` is the published per-stage expression. T. gondii leaves it out of the
                # battery blocks (`label_benchmark.TYPES` has no transcript entry; the RNA-seq runs
                # replace it at weight 0), and here it is also the SOURCE of the life-cycle-stage
                # axis, so including it would let that axis predict itself.
                "transcript": None,
                # the hyperLOPIT support score is the source of the compartment axis
                "place": None}
#: the extra (non-column) sequence and structure features, as in T. gondii
EXTRA_KIND = {"esm": "sequence / structure", "secondary_structure": "sequence / structure",
              "3di": "sequence / structure"}
#: tier-1 store view -> (block name, data kind). `rna_centred` and `rna_contrasts` carry the T.
#: gondii names, so `CATEGORIES["RNA-seq"] = ("rna_",)` of the figure-2 sweeps catches them
#: unchanged. Microarrays and published gene tables are the two kinds the T. gondii corpus does not
#: have; they are named for what they are and never folded into RNA-seq.
TIER1_BLOCK = {"rna_contrasts": ("rna_contrasts", "RNA-seq"),
               "rna_centred": ("rna_centred", "RNA-seq"),
               "arrays": ("microarray:arrays", "microarray"),
               "tables": ("published gene tables:tables", "published gene tables"),
               "ms_abundance": ("MS abundance:ms_uniform", "MS abundance")}

#: T. gondii label axis -> (P. falciparum axis, why it is absent when there is none). The reasons
#: of the absent ones are `label_types.ONE_ORGANISM[PF]`; nothing is dropped silently.
AXIS_COUNTERPART = {
    "hyperLOPIT niche": ("hyperLOPIT niche", ""),
    "hyperLOPIT niche (copied by orthology)": (None, "no orthology-copied hyperLOPIT for P. falciparum: "
                                                     "the Pf hyperLOPIT IS the measured axis"),
    "compartment (papers)": ("compartment (papers)", ""),
    "enzymatic function (EC class)": ("enzymatic function (EC class)", ""),
    "cell-cycle phase": ("peak hour in the 48-h blood cycle", ""),
    "effect on host": ("exported to the host cell", ""),
    "host-facing (papers)": (None, "no P. falciparum host-facing literature label; the measured "
                                   "counterpart is the exportome axis"),
    "complex (CORUM human, copied by orthology)": ("crosslinking-MS complex", ""),
    "KEGG pathway (copied by orthology)": (None, "no KEGG pfa table (label_types.ONE_ORGANISM)"),
    "interaction module (STRING, measured in Toxoplasma)": (None, "no STRING Pf modules "
                                                                  "(label_types.ONE_ORGANISM)"),
    "interaction module (STRING, copied by orthology)": (None, "no STRING Pf modules "
                                                               "(label_types.ONE_ORGANISM)"),
}
#: P. falciparum axes with no T. gondii counterpart, kept because they are what this parasite has.
PF_ONLY_AXES = ("life-cycle stage", "knockout fitness (P. berghei, copied by orthology)")
#: smallest class an axis keeps, as the T. gondii literature labels (`infer_benchmark.MIN_CLASS`)
MIN_CLASS = 10


def _big_enough(s: pd.Series, floor: int = MIN_CLASS) -> pd.Series:
    """Classes carried by fewer than `floor` genes dropped, not scored on a handful."""
    counts = s.value_counts()
    return s.where(s.map(counts).fillna(0) >= floor)


def label_axes(nodes: pd.DataFrame) -> dict:
    """{axis: (values, kind)} of P. falciparum, in the shape the battery inputs carry.

    Every axis is cut from `pf_nodes.parquet` by the same rule `label_types.build_pf` uses, so the
    figures and the label catalogue never disagree about what an axis means."""
    ix = nodes.index
    g = lambda c: nodes[c] if c in nodes else pd.Series(np.nan, index=ix)  # noqa: E731
    out: dict = {}

    loc = g("lopit_pf_location").astype(object)
    loc = loc.where(loc.fillna("").astype(str).str.strip().ne(""))
    out["hyperLOPIT niche"] = (_big_enough(loc).to_numpy(object), "categorical")

    ec = g("ec_number").fillna("").astype(str).str.extract(r"^(\d)")[0]
    out["enzymatic function (EC class)"] = (ec.where(ec.notna()).to_numpy(object), "categorical")

    # the 48-h intraerythrocytic cycle in 8-h windows: the P. falciparum cell-cycle phase
    hr = pd.to_numeric(g("idc_peak_hour"), errors="coerce")
    win = hr.map(lambda h: "%d-%d h" % (int(min(h, 47.99) // 8) * 8, int(min(h, 47.99) // 8) * 8 + 8)
                 if pd.notna(h) else np.nan)
    out["peak hour in the 48-h blood cycle"] = (win.astype(object).to_numpy(object), "categorical")

    # the counterpart of "effect on host": a protein the parasite sends into the erythrocyte
    exp = g("is_exported").map(lambda x: x is True or str(x).lower() == "true")
    out["exported to the host cell"] = (np.where(exp.to_numpy(bool), "exported", "other").astype(object),
                                        "binary")

    cx = pd.to_numeric(g("complex_id"), errors="coerce")
    out["crosslinking-MS complex"] = (cx.map(lambda x: "complex %d" % int(x) if pd.notna(x) else np.nan)
                                      .astype(object).to_numpy(object), "categorical")

    st = g("stage_enriched_derived").astype(object)
    st = st.where(st.fillna("").astype(str).str.strip().ne(""))
    out["life-cycle stage"] = (_big_enough(st).to_numpy(object), "categorical")

    ko = g("pb_transferred_phenotype").astype(object)
    ko = ko.where(ko.fillna("").astype(str).str.strip().ne(""))
    out["knockout fitness (P. berghei, copied by orthology)"] = (_big_enough(ko).to_numpy(object),
                                                                 "categorical")

    comp = g("compartment").astype(object) if "compartment" in nodes else pd.Series(np.nan, index=ix)
    comp = comp.where(comp.fillna("").astype(str).str.strip().ne(""))
    if comp.notna().sum() >= MIN_CLASS:
        out["compartment (papers)"] = (_big_enough(comp).to_numpy(object), "categorical")

    return {k: v for k, v in out.items() if pd.notna(np.asarray(v[0], object)).sum() >= MIN_CLASS}


def missing_axes() -> dict:
    """{T. gondii axis: why P. falciparum has none}, for the figures to print and record."""
    return {k: why for k, (pf, why) in AXIS_COUNTERPART.items() if pf is None}


def tier1_blocks(ids: np.ndarray, views_dir: str = VIEWS_DIR) -> tuple:
    """({block: ExtraView}, {block: kind}, {block: columns}) of the tier-1 store views.

    Loaded by `build_pf_site_data.tier1_views`, so the per-study scale, the choice between the
    contrast and the centred RNA representation and the gene order are the page's, not a copy."""
    import sys
    root = os.path.dirname(HERE)
    if root not in sys.path:
        sys.path.insert(0, root)
    try:   # the build scripts ship with the checkout, not with the installed package
        from scripts.plasmodium import build_pf_site_data as PF
        from scripts.plasmodium import export_pf_live_inputs as EX
    except ImportError as exc:
        raise RuntimeError("the P. falciparum tier-1 views are read by scripts/plasmodium/"
                           "build_pf_site_data.py, which is in the checkout and not in an "
                           "installed parascape; run this from a checkout") from exc
    extras, _weights, _ncols, _man, _card = PF.tier1_views(np.asarray(ids, str), views_dir)
    names = EX.tier1_names(views_dir)
    out, kinds, cols = {}, {}, {}
    for view, X in extras.items():
        if view not in TIER1_BLOCK:
            continue
        name, kind = TIER1_BLOCK[view]
        if X.X.shape[1] == 0:
            continue
        out[name], kinds[name] = X, kind
        cols[name] = [str(c) for c in names.get(view, [])] or ["%s_%03d" % (view, i)
                                                               for i in range(X.X.shape[1])]
    return out, kinds, cols


def extra_features(ids: np.ndarray, esm: str = ESM, structure_dir: str = STRUCTURE_DIR) -> dict:
    """{esm, secondary_structure, 3di}: the P. falciparum features, through the T. gondii reader.

    `cluster_all.extra_views` reads the T. gondii ESM parquet by a fixed path, so the P. falciparum
    one is read here and the other two come from the same function pointed at the P. falciparum
    structure directory. A file that is not there leaves its view out, quietly, as in T. gondii."""
    from . import cluster_all as CA
    out = dict(CA.extra_views(ids, which=("secondary_structure", "3di"), structure_dir=structure_dir))
    if os.path.exists(esm):
        e = pd.read_parquet(esm)
        if "gene_id" in e.columns:
            e = e.set_index("gene_id")
        out["esm"] = e.reindex(pd.Index(pd.Series(ids).astype(str))).to_numpy(float)
    return out


def build_inputs(views_dir: str = VIEWS_DIR, nodes_path: str = NODES, esm: str = ESM,
                 structure_dir: str = STRUCTURE_DIR, min_cover: float | None = None,
                 log=print) -> dict:
    """The P. falciparum corpus in the shape `label_benchmark.build_inputs` returns for T. gondii.

    Keys: ids, fam, fin, blocks, members, labels, ortho, product, curated_weights, rna_columns,
    left_out_circular -- plus `kinds` (block -> data kind) and `missing_kinds`, which the T. gondii
    object does not need because nothing is missing there."""
    from . import cluster_all as CA
    from . import infer_benchmark as IB
    from . import label_benchmark as LB

    nodes = pd.read_parquet(nodes_path)
    nodes.index = nodes["gene_id"].astype(str)
    ids = nodes["gene_id"].astype(str).to_numpy()

    drop = set(LABEL_SOURCES)
    views = CA.feature_views(nodes, drop, min_cover=min_cover)
    bad = [c for cc in views.values() for c in cc
           if any(str(c).lower().startswith(p) or p in str(c).lower() for p in LB.FORBIDDEN)]
    if bad:
        raise ValueError("label-derived columns among the features: %s" % bad)

    blocks, kinds, members = {}, {}, {}
    for view, cols in views.items():
        if view not in KIND_OF_VIEW:
            log("view %r has no data kind and is left out" % view)
            continue
        kind = KIND_OF_VIEW[view]
        if kind is None:
            drop.update(str(c) for c in cols)
            log("view %r is a label source and is left out (%d columns)" % (view, len(cols)))
            continue
        name = "%s:%s" % (kind, view)
        blocks[name] = CA.block(nodes[cols].to_numpy(float))
        kinds[name] = kind

    for view, X in extra_features(ids, esm, structure_dir).items():
        kind = EXTRA_KIND[view]
        name = "%s:%s" % (kind, view)
        blocks[name] = CA.block(np.asarray(X, float), extra=True)
        kinds[name] = kind

    t1, t1_kinds, t1_names = tier1_blocks(ids, views_dir)
    for name, X in t1.items():
        A, scale, fill = CA._unpack(X)
        blocks[name] = CA.block(A, extra=not fill, scale=scale)
        kinds[name] = t1_kinds[name]

    for name in list(blocks):
        blocks[name] = blocks[name].astype(np.float32)
    # every T. gondii data kind gets an entry, EMPTY where P. falciparum has none, so
    # `label_benchmark.configs` and everything built on it run on this object unchanged and a
    # missing kind shows as an empty arm instead of a KeyError.
    for kind in sorted(set(kinds.values()) | set(LB.TYPES)):
        names = [n for n, k in kinds.items() if k == kind]
        members[kind] = [n for n in names
                         if (~np.isnan(blocks[n]).any(axis=1)).sum() >= CA.MIN_GENES]

    fam = IB.families(nodes)
    labels = label_axes(nodes)
    # the orthology-copied axes P. falciparum carries: the P. berghei knockout call is the only one
    ortho = {n: np.asarray(labels[n][0], object)
             for n in ("knockout fitness (P. berghei, copied by orthology)",) if n in labels}
    # {RNA arm: the column names of its block}, keyed by the arm letters `label_benchmark.RNA`
    # uses, because the column filters of the figure-2 chain (`cols:dedup95` and the rest) read it
    # as names and not as a count.
    rna_cols = {arm: t1_names.get(name, [])
                for arm, name in (("b", "rna_centred"), ("c", "rna_contrasts")) if name in blocks}
    D = {"ids": ids, "fam": fam, "fin": IB.final_split(fam), "blocks": blocks, "members": members,
         "labels": labels, "ortho": ortho,
         "product": nodes["product"].astype(str).to_numpy() if "product" in nodes else None,
         # the E15 weights for the views E15 tested, `NEW_VIEW_WEIGHT` for the rest, and the
         # transcript weight for the RNA views -- the same weights the P. falciparum network page
         # clusters on (`build_pf_site_data.tier1_views`), keyed by the suffix the readers look up
         "curated_weights": {**CA.default_weights([n.split(":")[-1] for n in blocks]),
                             **{n: CA.E15_WEIGHTS["transcript"]
                                for n in ("rna_centred", "rna_contrasts") if n in blocks}},
         "rna_columns": rna_cols, "left_out_circular": sorted(drop),
         "kinds": kinds, "missing_kinds": missing_kinds(members), "missing_axes": missing_axes(),
         "parasite": "plasmodium"}
    log("pf inputs: %d genes, %d blocks, %d columns, %d label axes; kinds missing: %s"
        % (len(ids), len(blocks), sum(b.shape[1] for b in blocks.values()), len(labels),
           ", ".join(D["missing_kinds"]) or "none"))
    return D


def missing_kinds(members: dict | None = None) -> dict:
    """{T. gondii data kind: why P. falciparum has none}. Never a silent drop."""
    have = set(members or ())
    why = {"crosslinks": "the P. falciparum crosslink partners are edges of pf_graph, not a gene-table column",
           "between-strain variation": "the Pf6 field variation columns group under conservation, not a "
                                       "strain-variation view",
           "lineage breadth": "no lineage-breadth columns in the P. falciparum gene table",
           "chromatin": "the chromatin-proximity columns group under the interaction view, not chromatin"}
    return {k: v for k, v in why.items() if k not in have or not (members or {}).get(k)}


def write_inputs(out: str, setting: str = "baseline", **kw) -> str:
    """Write the inputs where the battery and the figures look for them: <out>/settings/<s>/inputs.pkl."""
    import pickle
    d = os.path.join(out, "settings", setting)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "inputs.pkl")
    pickle.dump(build_inputs(**kw), open(path, "wb"), protocol=4)
    return path


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], allow_abbrev=False)
    ap.add_argument("--out", required=True, help="battery directory to write settings/<name>/inputs.pkl under")
    ap.add_argument("--views", default=VIEWS_DIR)
    ap.add_argument("--nodes", default=NODES)
    ap.add_argument("--esm", default=ESM)
    ap.add_argument("--structure-seqs", default=STRUCTURE_DIR)
    ap.add_argument("--setting", default="baseline")
    a = ap.parse_args(argv)
    print("-> %s" % write_inputs(a.out, a.setting, views_dir=a.views, nodes_path=a.nodes, esm=a.esm,
                                 structure_dir=a.structure_seqs), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
