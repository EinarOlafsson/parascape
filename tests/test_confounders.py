"""The confounder supplement computations (parascape.confounders, parascape.known_sets) on small synthetic data."""
import gzip
import json
import os

import numpy as np
import pandas as pd
import pytest

from parascape import confounders as CF
from parascape import known_sets as KS


# ----------------------------------------------------------------------------------------- text parsers
def test_strain_type_one_type_only():
    assert CF.strain_type("RH delta ku80 tachyzoites") == "type I"
    assert CF.strain_type("ME49 bradyzoites") == "type II"
    assert CF.strain_type("VEG strain") == "type III"
    assert CF.strain_type("cross of RH and ME49") is None      # two types named -> unknown
    assert CF.strain_type("no strain here") is None


def test_life_stage_host_and_library():
    assert CF.life_stage("alkaline pH 8.1 bradyzoite") == "bradyzoite"
    assert CF.life_stage("cat intestine merozoites") == "merozoite"
    assert CF.life_stage("tachyzoites in HFF") == "tachyzoite"
    assert CF.life_stage("nothing") is None
    assert CF.host_cell("infected HFF monolayers") == "fibroblast"
    assert CF.host_cell("THP-1 macrophages") == "macrophage / monocyte"
    assert CF.host_species("human foreskin fibroblasts") == "human"
    assert CF.host_species("human and mouse cells") is None
    assert CF.library_prep("TruSeq Stranded mRNA poly(A)", "") == "poly(A) selected"
    assert CF.library_prep("Ribo-Zero rRNA depletion", "") == "rRNA depleted"
    assert CF.library_prep("", "Inverse rRNA") == "rRNA depleted"
    assert CF.platform("Illumina NovaSeq 6000") == "NovaSeq"
    assert CF.platform("Illumina HiSeq 2500") == "HiSeq 2000/2500"
    assert CF.platform("") is None


def test_hours_and_read_length():
    assert CF.hours("24 hpi") == 24.0
    assert CF.hours("day 3") == 72.0
    assert CF.hours("30 min") == 0.5
    assert CF.hours("6h and 24h") is None
    assert CF.read_length_bin(50.0) == "<= 50 bp"
    assert CF.read_length_bin(150.0) == "101-150 bp"
    assert CF.read_length_bin(np.nan) is None


# ----------------------------------------------------------------------------------------- readers
def test_series_text_and_salmon_report(tmp_path):
    d = tmp_path / "series" / "GSE1"
    d.mkdir(parents=True)
    with gzip.open(d / "GSE1_series_matrix.txt.gz", "wt") as fh:
        fh.write('!Series_title\t"A study"\n!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
                 '!Sample_title\t"RH 24h"\t"ME49 48h"\n!series_matrix_table_begin\n')
    t = CF.series_text(str(tmp_path / "series"))
    assert t["GSM1"]["!Sample_title"] == "RH 24h" and "A study" in t["GSM2"]["series"]
    run = tmp_path / "runs" / "S1" / "R1" / "salmon_ME49_host" / "aux_info"
    run.mkdir(parents=True)
    (run / "meta_info.json").write_text(json.dumps({"percent_mapped": 80.0, "num_processed": 10}))
    (run.parent / "lib_format_counts.json").write_text(json.dumps({"strand_mapping_bias": 0.05}))
    r = CF.salmon_report("S1", "R1", "ME49_host", str(tmp_path / "runs"))
    assert r["mapping_rate"] == 80.0 and r["strand_bias"] == 0.05
    assert CF.salmon_report("S1", "nope", "ME49_host", str(tmp_path / "runs")) == {}


def test_annotate_runs_reads_and_infers_tachyzoites(tmp_path):
    design = pd.DataFrame({"run_accession": ["R1", "R2"], "study": ["S1", "S1"], "sample_title": ["RH HFF 24h", "RH HFF 48h"],
                           "condition_group": ["a", "b"], "attributes_json": ["{}", "{}"], "scientific_name": ["", ""],
                           "sample_alias": ["GSM1", "GSM2"], "instrument_model": ["Illumina NovaSeq 6000"] * 2,
                           "library_layout": ["PAIRED", "SINGLE"], "read_count": ["1000000", "2000000"],
                           "study_accession": ["PRJ1", "PRJ1"]})
    ena = pd.DataFrame({"read_count": ["1000000", "2000000"], "base_count": ["300000000", "400000000"],
                        "library_construction_protocol": ["polyA", "polyA"], "study_title": ["", ""],
                        "experiment_title": ["", ""], "library_selection": ["", ""]}, index=["R1", "R2"])
    A = CF.annotate_runs(design, ena, {}, {}, runs_root=str(tmp_path))
    assert list(A["strain_type"]) == ["type I", "type I"]
    assert list(A["host_cell"]) == ["fibroblast", "fibroblast"]
    assert list(A["life_stage"]) == ["tachyzoite", "tachyzoite"]        # culture, no conversion cue
    assert A.loc["R1", "read_length"] == "101-150 bp" and A.loc["R2", "read_length"] == "> 150 bp"
    assert A.loc["R1", "hours"] == 24.0 and A.loc["R1", "library_prep"] == "poly(A) selected"
    assert A.loc["R1", "stranded"] is None


# ----------------------------------------------------------------------------------------- variance
def test_adj_r2_categorical_and_numeric():
    rng = np.random.default_rng(0)
    x = np.repeat(["a", "b", "c"], 10)
    A = rng.normal(size=(2, 30))
    A[0] += np.repeat([0, 5, 10], 10)                 # gene 0 driven by x, gene 1 noise
    r = CF.adj_r2(A, x, "cat")
    assert r[0] > 0.9 and r[1] < 0.3
    v = np.linspace(0, 1, 30)
    B = np.vstack([3 * v + rng.normal(scale=0.01, size=30), rng.normal(size=30)])
    r = CF.adj_r2(B, v, "num")
    assert r[0] > 0.99 and r[1] < 0.3
    assert np.isnan(CF.adj_r2(A, np.array(["a"] * 3 + [None] * 27, object), "cat")).all()
    # a level seen once is dropped, not scored
    y = np.array(["a"] * 15 + ["b"] * 14 + ["z"], object)
    assert np.isfinite(CF.adj_r2(A, y, "cat")).all()


def test_condition_annotation_and_housekeeping():
    R = pd.DataFrame({"run": ["r1", "r2", "r3", "r4"], "study": ["S1", "S1", "S2", "S2"],
                      "condition": ["c", "c", "d", "d"], "pass": [True, True, True, True],
                      "parasite_rate": [0.5, 0.7, 0.2, 0.2]}).set_index("run", drop=False)
    R.index.name = None
    ann = pd.DataFrame({"study": ["S1"] * 2 + ["S2"] * 2, "strain_type": ["type I", "type I", "type I", "type II"],
                        "log_depth": [6.0, 7.0, 6.0, 6.0]}, index=["r1", "r2", "r3", "r4"])
    for key, _n, kind in CF.CONFOUNDERS:
        if key not in ann and key not in ("study", "parasite_share"):
            ann[key] = None if kind == "cat" else np.nan
    cond = pd.DataFrame({"study": ["S1", "S2"]}, index=["S1|c", "S2|d"])
    C = CF.condition_annotation(ann, R, cond)
    assert C.loc["S1|c", "strain_type"] == "type I" and pd.isna(C.loc["S2|d", "strain_type"])   # runs disagree
    assert C.loc["S1|c", "log_depth"] == 6.5 and abs(C.loc["S1|c", "parasite_share"] - 0.6) < 1e-12
    M = pd.DataFrame(np.log2(np.array([[100, 100, 100, 100], [20, 20, 1000, 1000], [50, 50, 60, 60]]) + 1.0),
                     index=["g1", "g2", "g3"], columns=["r1", "r2", "r3", "r4"])
    hk = CF.housekeeping_genes(M, R, n=1)
    assert hk.index[0] == "g1" and bool(hk.loc["g1", "housekeeping"]) and not bool(hk.loc["g3", "housekeeping"])
    Mh = CF.housekeeping_rescaled(M, R, ["g1"])
    assert np.allclose(Mh.loc["g1"], Mh.loc["g1"].iloc[0])


def test_variance_table_study_effect_and_both():
    rng = np.random.default_rng(1)
    cols = [f"S{s}|c{c}" for s in range(4) for c in range(4)]
    study = [c.split("|")[0] for c in cols]
    cond = pd.DataFrame({"study": study}, index=cols)
    genes = [f"g{i}" for i in range(50)]
    effect = np.repeat(rng.normal(scale=4, size=4), 4)
    measured = pd.DataFrame(rng.normal(size=(50, 16)) + effect, index=genes, columns=cols)
    centred = measured.T.groupby(study).transform(lambda x: (x - x.mean()) / x.std()).T
    cann = pd.DataFrame({k: (study if k == "study" else [None] * 16 if kind == "cat" else [np.nan] * 16)
                         for k, _n, kind in CF.CONFOUNDERS}, index=cols)
    frames = {"measured": measured, "centred": centred, "control": centred.copy(), "housekeeping": measured.copy()}
    T, per = CF.variance_table(frames, cann, cond)
    t = T.set_index(["representation", "confounder"])["median_r2"]
    assert t[("measured", "study")] > 0.5 and t[("centred", "study")] < 0.05
    assert t[("measured", "shuffled_study")] < t[("measured", "study")]
    assert ("both", "study") in t.index and per[("both", "study")].shape == (50,)


def test_cell_variance_regresses_phase():
    rng = np.random.default_rng(2)
    n = 200
    phase = np.repeat(["G1", "S"], n // 2)
    shift = (phase == "S").astype(float)
    cols = [f"p{i}" for i in range(6)] + [f"g{i}" for i in range(30)]
    X = rng.normal(size=(n, len(cols))) + 5
    X[:, :6] += 4 * shift[:, None]                      # phase marker genes
    X[:, 6:16] += 3 * shift[:, None]                    # other genes following the phase
    X = pd.DataFrame(X, columns=cols)
    obs = pd.DataFrame({"cell_cycle": phase, "read_sum": rng.integers(1000, 5000, n),
                        "percent_mapped": rng.uniform(50, 90, n)})
    res, ev, used = CF.cell_variance(X, obs, {"S": [f"p{i}" for i in range(6)]}, top_genes=20)
    assert used == {f"p{i}" for i in range(6)} and len(ev) == 20
    before = np.nanmedian(res[("measured", "cell_cycle")].loc[[f"g{i}" for i in range(10)]])
    after = np.nanmedian(res[("cellcycle_regressed", "cell_cycle")].loc[[f"g{i}" for i in range(10)]])
    assert before > 0.5 and after < 0.1


# ----------------------------------------------------------------------------------------- known sets
def test_known_sets_scores():
    part = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2, -1])
    assert KS.kept_together(part, np.array([0, 1, 2])) == 1.0
    assert KS.kept_together(part, np.array([0, 3, 6])) == 0.0
    assert np.isnan(KS.kept_together(part, np.array([0, 9])))
    p = KS.permute(part, np.random.default_rng(0))
    assert (p == -1).sum() == 1 and sorted(p[p >= 0]) == sorted(part[part >= 0])
    rows = KS.control_scores(part, {"tight": np.array([0, 1, 2])}, n_null=20)
    assert rows[0]["ratio"] > 1 and rows[0]["genes"] == 3


def test_positive_controls(tmp_path, monkeypatch):
    kegg = tmp_path / "kegg.tsv"
    pd.DataFrame({"gene_id": [f"g{i}" for i in range(6)], "label": ["Proteasome (tgo03050)"] * 6}).to_csv(
        kegg, sep="\t", index=False)
    monkeypatch.setattr(KS, "KEGG_LABELS", str(kegg))
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(12)],
                          "product": ["x"] * 6 + ["rhoptry protein ROP5"] * 5 + ["y"],
                          "lopit_unified": ["cytosol"] * 12, "cellcycle_phase": ["S"] * 5 + [None] * 7})
    s = KS.positive_controls(nodes)
    assert list(s["proteasome"]) == list(range(6)) and list(s["rhoptry"]) == list(range(6, 11))
    assert "cell-cycle S" in s and "microneme" not in s


def test_known_biology_resumes(monkeypatch):
    from parascape import cluster_all as CA
    calls = []

    class R:
        partition = np.array([0, 0, 1, 1, 2, 2])

    def fake(nodes, **kw):
        calls.append(kw["views"])
        return R()
    monkeypatch.setattr(CA, "cluster_all", fake)
    monkeypatch.setattr(KS, "positive_controls", lambda nodes: {"a": np.array([0, 1]), "cell-cycle S": np.array([2, 3])})
    nodes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(6)]})
    F = pd.DataFrame(np.arange(12.0).reshape(6, 2), index=nodes["gene_id"], columns=["S1|a", "S1|b"])
    frames = {k: F for k in ("measured", "centred", "control", "housekeeping")}
    scales = {k: [1.0, 1.0] for k in frames}
    done = [{"representation": "measured", "seed": 0, "control": "a"}]
    rows = CF.known_biology(nodes, frames, scales, seeds=1, rows=done)
    assert len(calls) == len(CF.BIOLOGY_VIEWS) - 1                   # measured seed 0 resumed
    assert {r["control"] for r in rows} == {"a"}                     # cell-cycle sets left out


# ----------------------------------------------------------------------------------------- figure numbers
def test_figure_tables():
    reps = [k for k, _n in CF.REPS]
    V = pd.DataFrame([{"representation": r, "confounder": k, "median_r2": (0.5 if k == "study" else 0.1) *
                       (1 if r == "measured" else 0.2 if r == "centred" else 0.5), "columns": 10, "studies": 3,
                       "levels": 2} for r in reps for k, _n, _k in CF.CONFOUNDERS])
    PG = pd.DataFrame({f"{r}:{k}": [0.1, 0.2] for r in reps for k, _n, _k in CF.CONFOUNDERS})
    SV = pd.DataFrame([{"dataset": d, "representation": r, "confounder": k, "median_r2": 0.2, "cells": 5}
                       for d in CF.SC_DATASETS for r, _n in CF.SC_REPS for k, _n2 in CF.SC_CONF])
    SPG = pd.DataFrame({f"{d}|{r}|cell_cycle": [0.3, 0.4] for d in CF.SC_DATASETS for r, _n in CF.SC_REPS})
    BIO = pd.DataFrame([{"control": "proteasome", "representation": r, "seed": s, "ratio": 2.0 + s,
                         "shuffled_ratio": 1.0} for r in reps for s in (0, 1)])
    ann = pd.DataFrame({"study": ["S1", "S2"], "strain_type": ["type I", None]})
    LB = pd.DataFrame([{"method": m, "label": f"L{i}", "seed": 0, "f1": 0.1 * i} for _k, m, _n in CF.NORM_E
                       for i in range(3)])
    T = CF.figure_tables(V, PG, SV, SPG, BIO, ann, LB)
    assert T["A"].loc["Study", "As measured"] == pytest.approx(50.0)
    assert T["B_biggest"][0] == "Study" and T["B_best"][0] == ("Study", "Centred within study")
    assert T["D"].loc["proteasome", "As measured"] == 2.5 and T["D"].loc["proteasome", "Shuffled genes (ref.)"] == 1.0
    assert T["coverage"].set_index("confounder").loc["Parasite strain type", "runs_annotated"] == 1
    assert T["E_stats"]["Median/MAD"] == pytest.approx((0.1, 0.1, 3))
    assert set(T["C"]["representation"]) == {n for _r, n in CF.SC_REPS}


# ------------------------------------------------- P. falciparum stages (Einar, 2026-12-03, organism figure)
def test_plasmodium_stage_reads_the_asexual_cycle():
    assert CF.plasmodium_stage("Pf_troph_un_rep2") == "trophozoite"
    assert CF.plasmodium_stage("NF54, Schizonts, rep3") == "schizont"
    assert CF.plasmodium_stage("Rings _WT") == "ring"
    assert CF.plasmodium_stage("RNA-seq of Plasmodium blood stages: SZ Rep3") == "schizont"


def test_plasmodium_stage_keeps_sexual_stages_apart():
    assert CF.plasmodium_stage("Mature gametocytes WT") == "gametocyte"
    assert CF.plasmodium_stage("day 2 gametocytes") == "gametocyte"


def test_asexual_is_not_read_as_sexual():
    """"Asexual stages" contains "sexual stage"; it must not become a gametocyte."""
    assert CF.plasmodium_stage("Asexual stages") is None
    assert CF.plasmodium_stage("P.falciparum_3D7_RNAseq_5hpi | Asexual stages") == "ring"


def test_hours_post_invasion_follow_the_published_boundaries():
    assert CF.plasmodium_stage("3D7, 12h") == "ring"
    assert CF.plasmodium_stage("3D7, 24h") == "trophozoite"
    assert CF.plasmodium_stage("3D7, 46h") == "schizont"


def test_a_condition_takes_its_study_stage_only_when_the_study_names_one():
    import pandas as pd
    cond = pd.DataFrame({"study": ["S1", "S1", "S2"]},
                        index=["S1|untreated", "S1|treated", "S2|Pf_ring_un"])
    design = pd.DataFrame({"run_accession": ["r1", "r2", "r3"], "study": ["S1", "S1", "S2"],
                           "sample_accession": ["a1", "a2", "a3"],
                           "sample_title": ["x", "y", "z"], "condition_group": ["untreated", "treated", "u"]})
    meta = {"a1": {"attributes": {"stage": "trophozoite"}}, "a2": {"attributes": {"stage": "trophozoite"}},
            "a3": {"attributes": {}}}
    s = CF.plasmodium_condition_stage(cond, design, meta)
    assert s["S1|untreated"] == "trophozoite" and s["S1|treated"] == "trophozoite"
    assert s["S2|Pf_ring_un"] == "ring"


def test_a_study_that_mixes_stages_leaves_an_unnamed_condition_unknown():
    import pandas as pd
    cond = pd.DataFrame({"study": ["S1"]}, index=["S1|untreated"])
    design = pd.DataFrame({"run_accession": ["r1", "r2"], "study": ["S1", "S1"],
                           "sample_accession": ["a1", "a2"], "sample_title": ["x", "y"],
                           "condition_group": ["c1", "c2"]})
    meta = {"a1": {"attributes": {"stage": "ring"}}, "a2": {"attributes": {"stage": "schizont"}}}
    assert pd.isna(CF.plasmodium_condition_stage(cond, design, meta)["S1|untreated"])
