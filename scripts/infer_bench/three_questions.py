"""Three questions, answered separately: life-cycle stage, strain type, organism (Einar, 2026-12-03).

The old figure 5 answered all three in one figure and was confusing. Each question now gets its own run, its
own controls and its own comparison with the published literature. Thin caller of `parascape.distinguishing`
and `parascape.confounders`; no number is computed here.

Resumable stages, each with a DONE marker:

  stage     tachyzoite vs bradyzoite (type II; every strain as a sensitivity run), literature check, novelty,
            enrichment, and the chance level from relabelled tachyzoite studies
  strain    type I vs II, I vs III, II vs III and II vs (I and III), with the chance level at the type III
            number of studies
  organism  T. gondii tachyzoite vs P. falciparum: pooled, then stratified by P. falciparum stage (the
            composition control), on median-centred levels and again on within-organism percentile ranks
            (so the answer does not rest on a level comparison), with TOST equivalence for conservation

    python scripts/infer_bench/three_questions.py --inputs DIR --out DIR --stages stage,strain,organism
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
from parascape import cluster_all as CA  # noqa: E402
from parascape import confounders as CF  # noqa: E402
from parascape import distinguishing as DG  # noqa: E402
from parascape import rewiring as RW  # noqa: E402
import fig5_rewiring as F5  # noqa: E402

PF_SNAP = F5.PF_SNAP
IDENTITY = os.path.join(os.path.dirname(os.path.dirname(HERE)), "parascape", "data", "toxodb_identity.tsv")
#: P. falciparum strata compared with the Toxoplasma tachyzoite. The three asexual intraerythrocytic stages
#: are the counterpart a parasitologist would use (Bozdech 2003); the gametocyte is a sexual stage and is kept
#: out of the agreement test, reported beside it.
PF_ASEXUAL = ("ring", "trophozoite", "schizont")
PF_STRATA = PF_ASEXUAL + ("gametocyte",)
LABEL_KEEP = ("hyperLOPIT niche", "KEGG pathway (copied by orthology)", "host-facing (papers)",
              "complex (CORUM human, copied by orthology)", "compartment (papers)")


def log(m):
    print(f"{time.strftime('%H:%M:%S')} {m}", flush=True)


def identity_table() -> pd.DataFrame:
    return pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")


def labels_and_ids():
    nodes = pd.read_parquet(os.path.join(F5.STAGE, "nodes.parquet"))
    ids = nodes["gene_id"].astype(str)
    labels = {k: v for k, v in CA.known_labels(nodes).items() if k in LABEL_KEEP}
    return nodes, ids, labels, DG.uncharacterised(nodes)


def write(T: pd.DataFrame, path: str):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    T.to_csv(path)


def unit_values(C, cond, fa, fb, genes, ids, path):
    """The per-study unit values of a few named genes, so a figure can show the studies behind a call."""
    M, U = DG.units(C, cond, F5.mask(cond, fa), F5.mask(cond, fb), genes)
    keep = [g for g in ids if g in M.index]
    V = M.loc[keep].T.join(U[["study", "group"]])
    V.to_csv(path)
    return V


def run_pair(C, cond, fa, fb, genes, path, permutations, label=""):
    """One comparison, cached on `path`. Returns (table, counts) or (None, counts) when too few studies."""
    ma, mb = F5.mask(cond, fa), F5.mask(cond, fb)
    sa, sb = cond[ma]["study"].nunique(), cond[mb]["study"].nunique()
    counts = {"studies_a": int(sa), "studies_b": int(sb), "columns_a": int(ma.sum()), "columns_b": int(mb.sum()),
              "paired_studies": int(len(set(cond[ma]["study"]) & set(cond[mb]["study"]))), "genes": int(len(genes))}
    if min(sa, sb) < DG.MIN_STUDIES:
        counts["skipped"] = f"fewer than {DG.MIN_STUDIES} studies"
        log(f"{label}: skipped ({sa} vs {sb} studies)")
        return None, counts
    if os.path.exists(path):
        T = DG.read_table(path)
    else:
        T, U = DG.compare(C, cond, ma, mb, genes, permutations=permutations)
        write(T, path)
        U.to_csv(path.replace(".csv", "_units.csv"))
    counts["called_before_correction"] = int((T["call"] != "").sum())
    T = DG.corrected(T)                       # across every family of tests in the paper, not only this one
    counts["called_a"] = int((T["call"] == "A higher").sum())
    counts["called_b"] = int((T["call"] == "B higher").sum())
    counts["selective_alpha"] = DG.SELECTIVE_ALPHA
    log(f"{label}: {sa} vs {sb} studies, called {counts['called_a']} A / {counts['called_b']} B "
        f"(of {counts['called_before_correction']} before the correction across families)")
    return T, counts


# ==================================================================================== question 1: stage
def stage_stage(inputs, out, permutations, repeats):
    C, cond, gf, *_ = F5.load_inputs(inputs)
    genes = pd.Index(gf.index[gf["keep"]].astype(str))
    nodes, ids, labels, unstudied = labels_and_ids()
    idt = identity_table()
    d = os.path.join(out, "stage")
    counts, tables = {}, {}
    pairs = {
        "typeII": ({"strain_type": "type II", "life_stage": "tachyzoite"},
                   {"strain_type": "type II", "life_stage": "bradyzoite"}),
        "all_strains": ({"life_stage": "tachyzoite"}, {"life_stage": "bradyzoite"}),
    }
    for name, (fa, fb) in pairs.items():
        T, c = run_pair(C, cond, fa, fb, genes, os.path.join(d, f"{name}.csv"), permutations, f"stage/{name}")
        counts[name] = c
        if T is not None:
            tables[name] = T
    main = tables["typeII"]
    unit_values(C, cond, *pairs["typeII"], genes, list(DG.STAGE_LITERATURE), os.path.join(d, "unit_values.csv"))
    # literature: every published marker, what was expected, what came out
    lit = DG.literature_check(main, DG.STAGE_LITERATURE, "bradyzoite", "tachyzoite")
    lit.to_csv(os.path.join(d, "literature.csv"), index=False)
    # agreement between the type II run and the every-strain run
    both = DG.stratum_agreement({k: v for k, v in tables.items()}, pooled=main)
    both.to_csv(os.path.join(d, "strain_sensitivity.csv"))
    # novelty of the called genes
    nov = DG.novelty(main, idt, DG.STAGE_LITERATURE, unstudied)
    nov.to_csv(os.path.join(d, "called_genes.csv"))
    # enrichment of each side
    DG.enrichment(main, labels, ids).to_csv(os.path.join(d, "enrichment.csv"), index=False)
    # controls: housekeeping sets must not move
    house = {k: v for k, v in RW.control_sets(nodes, ids).items() if k in RW.STABLE}
    DG.set_summary(main, house).to_csv(os.path.join(d, "housekeeping.csv"), index=False)
    # chance level: relabel tachyzoite studies, same sizes
    npath = os.path.join(d, "chance.csv")
    if not os.path.exists(npath):
        N = DG.label_null(C, cond, F5.mask(cond, {"life_stage": "tachyzoite"}),
                          counts["typeII"]["studies_b"], genes, repeats=repeats, permutations=200)
        N.to_csv(npath, index=False)
        log(f"stage chance: median {N['called'].median():.0f} calls over {repeats} relabellings")
    json.dump(counts, open(os.path.join(d, "counts.json"), "w"), indent=1)
    open(os.path.join(out, "stage.DONE"), "w").write("done\n")


# =================================================================================== question 2: strain
def stage_strain(inputs, out, permutations, repeats):
    """Type I vs II is the only contrast with enough studies on the strict filter. Type III is carried through
    on a relaxed filter (a culture whose metadata names no stage counts as a tachyzoite culture), which is the
    only way it reaches three studies at all, and its answer is read against the chance level at that size."""
    C, cond, gf, *_ = F5.load_inputs(inputs)
    genes = pd.Index(gf.index[gf["keep"]].astype(str))
    nodes, ids, labels, unstudied = labels_and_ids()
    idt = identity_table()
    d = os.path.join(out, "strain")
    strict = (cond["life_stage"].astype(str) == "tachyzoite").to_numpy()
    relaxed = strict | cond["life_stage"].isna().to_numpy()
    conds = {}
    for tag, m in (("tachyzoite", strict), ("tachyzoite_or_unknown", relaxed)):
        c = cond.copy()
        c["lineage_stage"] = np.where(m, "tachyzoite culture", "other")
        conds[tag] = c
    LIN = {"I": "type I", "II": "type II", "III": "type III"}
    counts, tables = {}, {}
    for tag, c in conds.items():
        for a, b in (("I", "II"), ("I", "III"), ("II", "III")):
            name = f"{tag}__{a}_vs_{b}"
            fa = {"strain_type": LIN[a], "lineage_stage": "tachyzoite culture"}
            fb = {"strain_type": LIN[b], "lineage_stage": "tachyzoite culture"}
            T, cc = run_pair(C, c, fa, fb, genes, os.path.join(d, f"{name}.csv"), permutations, f"strain/{name}")
            cc["filter"] = tag
            counts[name] = cc
            if T is not None:
                tables[name] = T
        # type II against the other two lineages together
        mb = F5.mask(c, {"strain_type": LIN["II"], "lineage_stage": "tachyzoite culture"})
        ma = (c["strain_type"].astype(str).isin([LIN["I"], LIN["III"]]).to_numpy()
              & (c["lineage_stage"] == "tachyzoite culture").to_numpy())
        name = f"{tag}__II_vs_I_and_III"
        path = os.path.join(d, f"{name}.csv")
        sa, sb = c[ma]["study"].nunique(), c[mb]["study"].nunique()
        rec = {"studies_a": int(sa), "studies_b": int(sb), "columns_a": int(ma.sum()), "columns_b": int(mb.sum()),
               "genes": int(len(genes)), "filter": tag}
        if not os.path.exists(path):
            T, U = DG.compare(C, c, ma, mb, genes, permutations=permutations)
            write(T, path)
            U.to_csv(path.replace(".csv", "_units.csv"))
        tables[name] = DG.corrected(DG.read_table(path))
        rec["called_a"] = int((tables[name]["call"] == "A higher").sum())
        rec["called_b"] = int((tables[name]["call"] == "B higher").sum())
        counts[name] = rec
        log(f"strain/{name}: {sa} vs {sb} studies, called {rec['called_a']} / {rec['called_b']}")

    main = tables["tachyzoite__I_vs_II"]
    c = conds["tachyzoite_or_unknown"]
    rows = []
    for lin in ("type I", "type II", "type III"):
        m = F5.mask(c, {"strain_type": lin, "lineage_stage": "tachyzoite culture"})
        other = (c["lineage_stage"] == "tachyzoite culture").to_numpy() & ~m
        M, U = DG.units(C, c, other, m, genes)
        V = M.loc[[g for g in DG.STRAIN_LITERATURE if g in M.index]].T.join(U[["study", "group"]])
        rows.append(V[V["group"] == "B"].assign(lineage=lin))
    pd.concat(rows).to_csv(os.path.join(d, "unit_values.csv"))
    DG.literature_check(main, DG.STRAIN_LITERATURE, "type II", "type I").to_csv(
        os.path.join(d, "literature.csv"), index=False)
    for name in ("tachyzoite_or_unknown__I_vs_III", "tachyzoite_or_unknown__II_vs_III"):
        if name in tables:
            DG.literature_check(tables[name], DG.STRAIN_LITERATURE, "type III",
                                "type I" if "I_vs" in name else "type II").to_csv(
                os.path.join(d, f"literature_{name}.csv"), index=False)
    DG.novelty(main, idt, DG.STRAIN_LITERATURE, unstudied).to_csv(os.path.join(d, "called_genes.csv"))
    DG.enrichment(main, labels, ids).to_csv(os.path.join(d, "enrichment.csv"), index=False)
    house = {k: v for k, v in RW.control_sets(nodes, ids).items() if k in RW.STABLE}
    DG.set_summary(main, house).to_csv(os.path.join(d, "housekeeping.csv"), index=False)
    # agreement of the two filters, so the relaxation can be judged
    DG.stratum_agreement({"tachyzoite only": tables["tachyzoite__I_vs_II"],
                          "tachyzoite or unknown": tables["tachyzoite_or_unknown__I_vs_II"]}).to_csv(
        os.path.join(d, "filter_sensitivity.csv"))
    # the type III question is a power question: what does this pipeline call with that many type I studies?
    for tag, n_b in (("typeIII_size", counts["tachyzoite_or_unknown__I_vs_III"].get("studies_b", 0)),
                     ("typeII_size", counts["tachyzoite__I_vs_II"].get("studies_b", 0))):
        npath = os.path.join(d, f"chance_{tag}.csv")
        if os.path.exists(npath) or not n_b:
            continue
        N = DG.label_null(C, conds["tachyzoite_or_unknown"],
                          F5.mask(conds["tachyzoite_or_unknown"],
                                  {"strain_type": "type I", "lineage_stage": "tachyzoite culture"}),
                          int(n_b), genes, repeats=repeats, permutations=200)
        N.to_csv(npath, index=False)
        log(f"strain chance at n_b={n_b}: median {N['called'].median():.0f}, max {N['called'].max()} calls")
    json.dump(counts, open(os.path.join(d, "counts.json"), "w"), indent=1)
    open(os.path.join(out, "strain.DONE"), "w").write("done\n")


# ================================================================================= question 3: organism
def pf_stage_column(condp: pd.DataFrame) -> pd.Series:
    """The P. falciparum stage of every condition column, from the condition name and the BioSample attributes."""
    design = pd.read_csv(os.path.join(PF_SNAP, "sample_design.tsv"), sep="\t")
    meta = json.load(open(os.path.join(PF_SNAP, "sample_metadata.json")))
    return CF.plasmodium_condition_stage(condp, design, meta)


def stage_organism(inputs, out, permutations, repeats):
    C, cond, gf, Cp, condp, gfp = F5.load_inputs(inputs)
    nodes, ids, labels, unstudied = labels_and_ids()
    idt = identity_table()
    d = os.path.join(out, "organism")
    os.makedirs(d, exist_ok=True)

    pf_stage = pf_stage_column(condp)
    pf_stage.rename("pf_stage").to_csv(os.path.join(d, "pf_condition_stage.csv"))
    species = pd.Series({k: (v.get("attributes", {}) or {}).get("organism")
                         for k, v in json.load(open(os.path.join(PF_SNAP, "sample_metadata.json"))).items()})
    pd.DataFrame({"n": species.value_counts()}).to_csv(os.path.join(d, "pf_species.csv"))

    Cx, condx, genes, P = F5.organism_inputs(C, cond, gf, Cp, condp, gfp)
    P.to_csv(os.path.join(d, "orthologues.csv"), index=False)
    condx = condx.copy()
    condx["pf_stage"] = [pf_stage.get(c[3:], None) if str(c).startswith("PF:") else None for c in condx.index]
    condx.to_csv(os.path.join(d, "condition_table.csv"))
    ma = (condx["organism"].astype(str) == "Toxoplasma").to_numpy() & (condx["life_stage"].astype(str) == "tachyzoite").to_numpy()
    pf = (condx["organism"].astype(str) == "Plasmodium").to_numpy()
    strata = {s: pf & (condx["pf_stage"].astype(str) == s).to_numpy() for s in PF_STRATA}
    comp = pd.DataFrame({"stratum": list(strata) + ["unknown stage", "all P. falciparum"],
                         "columns": [int(m.sum()) for m in strata.values()]
                                    + [int((pf & condx["pf_stage"].isna().to_numpy()).sum()), int(pf.sum())],
                         "studies": [int(condx[m]["study"].nunique()) for m in strata.values()]
                                    + [int(condx[pf & condx["pf_stage"].isna().to_numpy()]["study"].nunique()),
                                       int(condx[pf]["study"].nunique())]})
    comp.to_csv(os.path.join(d, "composition.csv"), index=False)
    log("P. falciparum composition:\n" + comp.to_string(index=False))

    counts = {"toxoplasma_studies": int(condx[ma]["study"].nunique()), "orthologues": int(len(genes))}
    out_tables, agreement = {}, {}
    #: a gene counts as different when it moves at least this much: one log2 of level, or ten percentile points
    MIN = {"level": DG.MIN_LFC, "rank": 10.0}
    for rep, X in (("level", Cx), ("rank", DG.rank_profile(Cx, genes))):
        path = os.path.join(d, f"pooled_{rep}.csv")
        if not os.path.exists(path):
            T, U = DG.compare(X, condx, ma, pf, genes, permutations=permutations, min_lfc=MIN[rep])
            write(T, path)
            U.to_csv(path.replace(".csv", "_units.csv"))
        T = DG.corrected(DG.read_table(path))
        T = DG.equivalence(T, delta=MIN[rep])
        T.to_csv(path)
        out_tables[rep] = T
        counts[f"pooled_{rep}"] = {"called_tg": int((T["call"] == "A higher").sum()),
                                   "called_pf": int((T["call"] == "B higher").sum()),
                                   "same": int((T["verdict"] == "same").sum()),
                                   "undetermined": int((T["verdict"] == "undetermined").sum())}
        log(f"organism pooled ({rep}): {counts[f'pooled_{rep}']}")
        # the composition control, on the same representation
        sd = os.path.join(d, f"strata_{rep}")
        os.makedirs(sd, exist_ok=True)
        tabs = {}
        rows = []
        for s, mb in strata.items():
            sp = os.path.join(sd, f"{s}.csv")
            sb = condx[mb]["study"].nunique()
            rec = {"stratum": s, "studies": int(sb), "columns": int(mb.sum()), "tested": bool(sb >= DG.MIN_STUDIES)}
            if rec["tested"]:
                if not os.path.exists(sp):
                    Ts, _ = DG.compare(X, condx, ma, mb, genes, permutations=permutations, min_lfc=MIN[rep])
                    write(Ts, sp)
                tabs[s] = DG.corrected(DG.read_table(sp))
                rec["called"] = int((tabs[s]["call"] != "").sum())
            rows.append(rec)
        pd.DataFrame(rows).to_csv(os.path.join(d, f"strata_{rep}_counts.csv"), index=False)
        A = DG.stratum_agreement({k: v for k, v in tabs.items() if k in PF_ASEXUAL}, pooled=T)
        if "gametocyte" in tabs:
            A["call_gametocyte"] = tabs["gametocyte"]["call"].reindex(A.index)
            A["effect_gametocyte"] = tabs["gametocyte"]["effect"].reindex(A.index)
        A.to_csv(os.path.join(d, f"agreement_{rep}.csv"))
        counts[f"strata_{rep}"] = {k: int(v) for k, v in A["support"].value_counts().items()}
        log(f"organism strata ({rep}): {counts[f'strata_{rep}']}")
        agreement[rep] = A
        # the null that makes a conserved share mean anything: orthologues paired at random
        Mu, Uu = DG.units(X, condx, ma, pf, genes)
        o, n = DG.pairing_null(Mu, Uu, MIN[rep], repeats=100)
        pd.concat([o, n]).to_csv(os.path.join(d, f"pairing_null_{rep}.csv"), index=False)
        counts[f"pairing_{rep}"] = {"observed_within_delta": float(o["share_within_delta"].iloc[0]),
                                    "random_within_delta": float(n["share_within_delta"].median()),
                                    "observed_median_abs": float(o["median_abs_effect"].iloc[0]),
                                    "random_median_abs": float(n["median_abs_effect"].median())}
        log(f"organism pairing null ({rep}): {counts[f'pairing_{rep}']}")

    # the shuffled-label control this comparison was missing: the second organism rebuilt out of the first,
    # with the stage stratification carried across, so the control is no easier than the real comparison
    for rep, X in (("level", Cx), ("rank", DG.rank_profile(Cx, genes))):
        npath = os.path.join(d, f"chance_{rep}.csv")
        if os.path.exists(npath):
            continue
        N = DG.mapped_label_null(X, condx, ma, condx[pf], stratum_col="pf_stage", strata=PF_ASEXUAL,
                                 genes=genes, repeats=repeats, permutations=200, min_lfc=MIN[rep])
        N.to_csv(npath, index=False)
        log(f"organism chance ({rep}): pooled median {N['called'].median():.0f}, max {N['called'].max()}; "
            f"every stratum median {N.get('every_stratum', pd.Series([np.nan])).median():.0f}")

    # controls: housekeeping sets at the organism level, and the ribosome in particular
    house = RW.control_sets(nodes, genes)
    for rep, T in out_tables.items():
        DG.set_summary(T, house).assign(representation=rep).to_csv(
            os.path.join(d, f"housekeeping_{rep}.csv"), index=False)
    # enrichment and novelty on the rank representation (the one that does not rest on levels)
    DG.enrichment(out_tables["rank"], labels, ids).to_csv(os.path.join(d, "enrichment.csv"), index=False)
    DG.novelty(out_tables["rank"], idt, {}, unstudied).to_csv(os.path.join(d, "called_genes.csv"))
    # which literature processes come out conserved and which diverged
    proc = []
    for kind, groups in (("conserved in the literature", DG.CONSERVED_PROCESSES),
                         ("diverged in the literature", DG.DIVERGED_PROCESSES)):
        for pname, keys in groups.items():
            prod = idt["product"].reindex(genes).astype(str)
            name = idt["gene_name"].reindex(genes).astype(str)
            hit = np.zeros(len(genes), bool)
            for k in keys:
                hit |= prod.str.contains(k, case=False, regex=False).to_numpy()
                hit |= name.str.contains(k, case=False, regex=False).to_numpy()
            sel = pd.Index(genes)[hit]
            if len(sel) < 3:
                proc.append({"process": pname, "expected": kind, "genes": int(len(sel)), "note": "too few orthologues"})
                continue
            for rep, T in out_tables.items():
                s = T.reindex(sel)
                sup = agreement[rep]["support"].reindex(sel).value_counts()
                proc.append({"process": pname, "expected": kind, "representation": rep, "genes": int(len(sel)),
                             "same": int((s["verdict"] == "same").sum()),
                             "different": int((s["verdict"] == "different").sum()),
                             "undetermined": int((s["verdict"] == "undetermined").sum()),
                             "every_stratum": int(sup.get("every stratum", 0)),
                             "some_strata": int(sup.get("some strata", 0)),
                             "no_stratum": int(sup.get("none", 0)),
                             "median_effect": float(s["effect"].median())})
    pd.DataFrame(proc).to_csv(os.path.join(d, "processes.csv"), index=False)
    json.dump(counts, open(os.path.join(d, "counts.json"), "w"), indent=1)
    open(os.path.join(out, "organism.DONE"), "w").write("done\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--inputs", required=True, help="folder holding inputs/ (fig5_rewiring.py stage inputs)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--stages", default="stage,strain,organism")
    ap.add_argument("--permutations", type=int, default=DG.PERMUTATIONS)
    ap.add_argument("--repeats", type=int, default=20, help="relabellings for the chance level")
    a = ap.parse_args(argv)
    st = [s for s in a.stages.split(",") if s]
    unknown = set(st) - {"stage", "strain", "organism"}
    if unknown:
        raise SystemExit(f"unknown stages {sorted(unknown)}")
    os.makedirs(a.out, exist_ok=True)
    if "stage" in st:
        stage_stage(a.inputs, a.out, a.permutations, a.repeats)
    if "strain" in st:
        stage_strain(a.inputs, a.out, a.permutations, a.repeats)
    if "organism" in st:
        stage_organism(a.inputs, a.out, a.permutations, a.repeats)
    return 0


if __name__ == "__main__":
    sys.exit(main())
