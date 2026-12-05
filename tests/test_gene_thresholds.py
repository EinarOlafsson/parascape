"""Item 124: every gene keeps its n; the gene thresholds of the RNA-seq clustering input are parameters
(`expression_views.gene_stats` / `apply_thresholds` / `filter_report`, `cluster_all(gene_thresholds=)`,
`live_compute` spec keys, the app count `label_map.gene_threshold_count`)."""
import inspect
import os

import numpy as np
import pandas as pd
import pytest

from parascape import expression_views as EV
from parascape import label_map as LM
from parascape import live_compute as LC

from test_live_compute import synthetic


def runs_and_conditions(n_genes=300, studies=6, conds=3, reps=2, seed=0):
    """M (log2 TPM + 1, genes x runs), R (run table, all passing), C (condition means), cond."""
    rng = np.random.default_rng(seed)
    cols, rows = [], []
    for s in range(studies):
        for c in range(conds):
            for r in range(reps):
                cols.append(f"S{s}|run{s}{c}{r}")
                rows.append({"study": f"S{s}", "condition": f"c{c}", "pass": True})
    M = pd.DataFrame(rng.gamma(1.0, 1.5, (n_genes, len(cols))), index=[f"G{i}" for i in range(n_genes)],
                     columns=cols)
    M.iloc[:5] = 0.0                                     # never expressed
    M.iloc[5:10] = 0.0
    M.iloc[5:10, :2] = 6.0                               # one study, one condition only
    M.iloc[10:20] = 1.2                                  # flat everywhere
    R = pd.DataFrame(rows, index=cols)
    C, cond = EV.condition_means(M, R)
    return M, R, C, cond


def old_rule(C, cond):
    """The gene filter before item 124 (commit d0ec4df5), to show the default is unchanged."""
    expressed = (C >= np.log2(EV.EXPRESSED_TPM + 1)).T.groupby(cond["study"]).any().sum(axis=0)
    measured = C.notna().mean(axis=1)
    sd = C.std(axis=1)
    return (expressed >= EV.MIN_GENE_STUDIES) & (measured >= 0.5) & (sd > sd.quantile(EV.FLAT_QUANTILE))


@pytest.fixture(scope="module")
def inp():
    return synthetic()


@pytest.fixture(scope="module")
def data():
    return runs_and_conditions()


def test_gene_stats_counts(data):
    M, R, C, cond = data
    st = EV.gene_stats(C, cond, M, R)
    assert set(EV.GENE_STATS_COLUMNS) <= set(st.columns) and len(st) == len(C)
    assert (st.loc["G0", ["n_studies_expressed", "n_runs_expressed", "n_conditions_expressed"]] == 0).all()
    # one study, two runs (one condition) above TPM 1
    assert st.loc["G5", "n_studies_expressed"] == 1 and st.loc["G5", "n_runs_expressed"] == 2
    assert st.loc["G5", "n_conditions_expressed"] == 1 and st.loc["G5", "tau"] > 0.9
    assert st.loc["G5", "n_studies"] == 6 and st.loc["G5", "measured_share"] == 1.0
    assert st.loc["G10", "sd"] == pytest.approx(0.0)
    assert EV.gene_stats(C, cond)["n_runs_expressed"].isna().all()     # no runs given: unknown, not 0


def test_defaults_keep_the_same_genes(data):
    M, R, C, cond = data
    gf = EV.gene_filter(C, cond)
    assert gf["keep"].equals(old_rule(C, cond).rename("keep"))
    assert (gf["studies_expressed"] == gf["n_studies_expressed"]).all()
    assert gf["keep"].equals(EV.gene_filter(C, cond, M=M, R=R)["keep"])
    assert EV.MIN_GENE_RUNS == 0


def test_thresholds_are_parameters(data):
    M, R, C, cond = data
    default = EV.gene_filter(C, cond)
    loose = EV.gene_filter(C, cond, min_studies=1, flat_quantile=0)
    assert loose["keep"].sum() > default["keep"].sum() and (loose["keep"] | ~default["keep"]).all()
    assert loose.loc["G5", "keep"] and not default.loc["G5", "keep"] and not loose.loc["G0", "keep"]
    assert loose.loc["G10", "keep"]                                   # flatness rule off
    strict = EV.gene_filter(C, cond, min_runs=10_000, M=M, R=R)
    assert strict["keep"].sum() == 0
    with pytest.raises(ValueError, match="runs"):
        EV.gene_filter(C, cond, min_runs=2)                           # the runs rule needs the runs
    for f in (EV.build,):
        assert {"min_studies", "min_runs", "flat_quantile", "report"} <= set(inspect.signature(f).parameters)


def test_filter_report(data):
    _M, _R, C, cond = data
    gf = EV.gene_filter(C, cond)
    rep = EV.filter_report(gf)
    assert rep["genes"] == len(C) and rep["kept"] + rep["removed"] == len(C)
    assert rep["kept"] == int(gf["keep"].sum())
    assert rep["fail"]["studies"] == int((gf["n_studies_expressed"] < 3).sum()) and rep["fail"]["runs"] == 0
    assert rep["thresholds"] == {"min_studies": 3, "min_runs": 0, "flat_quantile": 0.05, "specific_tau": None}
    assert EV.filter_report(EV.gene_filter(C, cond, min_studies=1), min_studies=1)["thresholds"]["min_studies"] == 1


def test_cluster_all_takes_and_reports_thresholds():
    from parascape import cluster_all as CA
    p = inspect.signature(CA.cluster_all).parameters
    assert "gene_thresholds" in p and p["gene_thresholds"].default is None
    assert {"gene_thresholds", "report"} <= set(inspect.signature(CA._prepare).parameters)


def test_saved_stats_round_trip(data, tmp_path):
    M, R, C, cond = data
    st = EV.gene_stats(C, cond, M, R)
    st.to_csv(tmp_path / EV.GENE_STATS_FILE, sep="\t")
    back = EV.load_gene_stats(str(tmp_path))
    assert back is not None and back.index[0] == "G0" and len(back) == len(st)
    assert EV.apply_thresholds(back)["keep"].equals(EV.apply_thresholds(st)["keep"])
    assert EV.load_gene_stats(str(tmp_path / "none")) is None


def test_app_count_over_node_genes(data):
    M, R, C, cond = data
    st = EV.gene_stats(C, cond, M, R)
    kept, total = LM.gene_threshold_count(st)
    assert (kept, total) == (int(EV.apply_thresholds(st)["keep"].sum()), len(st))
    st["in_nodes"] = [i % 2 == 0 for i in range(len(st))]
    kept2, total2 = LM.gene_threshold_count(st, min_studies=1, flat_quantile=0)
    assert total2 == len(st) // 2 and kept2 > 0


# ------------------------------------------------------------------------- live compute (app + web service)
def with_counts(inp: LC.LiveInputs, seed=1) -> LC.LiveInputs:
    """`inp` plus per-gene counts (every 4th gene expressed in one study only) and RNA rows for every gene."""
    n = len(inp.genes)
    rng = np.random.default_rng(seed)
    st = pd.DataFrame({"n_studies_expressed": np.where(np.arange(n) % 4 == 0, 1, 5),
                       "n_runs_expressed": 10, "n_conditions_expressed": 3, "n_studies": 5, "n_conditions": 9,
                       "measured_share": 1.0, "sd": rng.random(n) + 0.1, "tau": 0.2}, index=pd.Index(inp.genes))
    keep = EV.apply_thresholds(st)["keep"].to_numpy()
    full = inp.mats["rna_contrasts"].copy()
    mats = dict(inp.mats)
    mats["rna_contrasts"] = full.copy()
    mats["rna_contrasts"][~keep] = np.nan                 # the export: default-kept genes only
    return LC.LiveInputs(inp.genes, inp.views, mats, inp.columns, inp.manifest, "v", st, {"rna_contrasts": full})


def test_live_spec_thresholds(inp):
    full = with_counts(inp)
    assert LC.validate({"min_studies": 3, "flat_quantile": 0.05, "min_runs": 0}, full) == LC.validate({}, full)
    s = LC.validate({"min_studies": 1, "flat_quantile": 0}, full)
    assert s["min_studies"] == 1 and s["flat_quantile"] == 0.0 and "min_runs" not in s
    assert LC.spec_key(s) != LC.spec_key(LC.validate({}, full))
    with pytest.raises(LC.SpecError, match="between"):
        LC.validate({"flat_quantile": 0.9}, full)
    with pytest.raises(LC.SpecError, match="per-gene counts"):
        LC.validate({"min_studies": 1}, inp)                          # an export without the counts
    assert LC.validate({"min_studies": 3}, inp) == LC.validate({}, inp)


def test_live_profile_applies_thresholds(inp):
    full = with_counts(inp)
    base = LC.validate({"algorithm": "leiden", "k": 10, "resolution": 0.5, "consensus": 1, "knn": 0}, full)
    b0 = LC.profile(base, full)[0]["rna_contrasts"]
    n = len(full.genes)
    covered = lambda b: int((~np.isnan(b).any(axis=1)).sum())  # noqa: E731
    assert covered(b0) == int(EV.apply_thresholds(full.gene_stats)["keep"].sum()) < n
    loose = LC.validate({**base, "min_studies": 1, "flat_quantile": 0}, full)
    assert covered(LC.profile(loose, full)[0]["rna_contrasts"]) == n
    r = LC.compute(loose, full)
    assert r["meta"]["rna_gene_filter"]["kept_of_genes"] == [n, n]
    assert r["meta"]["rna_gene_filter"]["thresholds"]["min_studies"] == 1
    r0 = LC.compute(base, full)
    assert r0["meta"]["rna_gene_filter"]["kept_of_genes"][0] == covered(b0)
    assert LC.compute(base, inp)["meta"]["rna_gene_filter"] is None


def test_load_inputs_reads_the_optional_files(inp, tmp_path):
    import json
    full = with_counts(inp)
    d = tmp_path
    json.dump({"views": full.views, "source_commit": "t"}, open(d / "manifest.json", "w"))
    pd.DataFrame({"gene_id": full.genes}).to_parquet(d / "genes.parquet")
    full.columns.to_parquet(d / "columns.parquet")
    np.savez(d / "blocks.npz", **full.mats)
    v0 = LC.inputs_version(str(d))
    assert LC.load_inputs(str(d)).gene_stats is None
    full.gene_stats.rename_axis("gene_id").reset_index().to_parquet(d / "gene_counts.parquet")
    np.savez(d / "rna_all_genes.npz", **full.rna_all)
    back = LC.load_inputs(str(d))
    assert back.version != v0 and back.gene_stats is not None and "rna_contrasts" in back.rna_all
    assert LM.gene_threshold_count(LM.gene_stats(str(d)))[1] == len(full.genes)


def test_site_builder_has_the_counts():
    here = os.path.join(os.path.dirname(__file__), "..", "scripts", "build_network_site_data.py")
    text = open(here).read()
    assert "n_studies_expressed" in text and "n_runs_expressed" in text
