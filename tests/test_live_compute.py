"""Live compute for the web page (`parascape.live_compute`): strict spec, the package pipeline, and the paper partition."""
import os

import numpy as np
import pandas as pd
import pytest

from parascape import live_compute as LC

EXPORT = os.environ.get("PARASCAPE_LIVE_INPUTS", "/media/carruthers/mnt2/parascape/live_inputs")
PAPER_GENES = os.environ.get("PARASCAPE_LIVE_PAPER_GENES",
                             "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/genes.csv")


def synthetic(n=240, seed=0) -> LC.LiveInputs:
    """Three groups of genes in two table views (two studies) and one scaled extra view (two studies)."""
    rng = np.random.default_rng(seed)
    g = np.repeat([0, 1, 2], n // 3)
    centre = rng.normal(0, 3, (3, 30))
    def view(cols, lo):
        return (centre[g][:, lo:lo + cols] + rng.normal(0, 1, (n, cols))).astype(np.float32)
    mats = {"translation": view(8, 0), "sequence": view(6, 8), "rna_contrasts": view(10, 14)}
    mats["translation"][rng.random((n, 8)) < 0.1] = np.nan
    rows = ([{"view": "translation", "column": f"t{j}", "study": "S1" if j < 4 else "S2", "scale": np.nan}
             for j in range(8)]
            + [{"view": "sequence", "column": f"s{j}", "study": "computed:sequence", "scale": np.nan} for j in range(6)]
            + [{"view": "rna_contrasts", "column": f"R{j // 5}|c{j}", "study": f"R{j // 5}", "scale": 1 / np.sqrt(5)}
               for j in range(10)])
    cols = pd.DataFrame(rows).assign(study_name=lambda d: d["study"], accession="")
    views = [{"name": "translation", "mode": "table", "fill": True, "weight": 2.0},
             {"name": "sequence", "mode": "table", "fill": True, "weight": 1.5},
             {"name": "rna_contrasts", "mode": "extra", "fill": True, "weight": 2.0}]
    return LC.LiveInputs(np.array([f"G{i}" for i in range(n)]), views, mats, cols, {"source_commit": "test"})


@pytest.fixture(scope="module")
def inp():
    return synthetic()


@pytest.mark.parametrize("spec, words", [
    ({"bogus": 1}, "unknown or inapplicable keys"),
    ({"algorithm": "kmeans"}, "unknown algorithm"),
    ({"algorithm": "hdbscan", "k": 10}, "inapplicable"),
    ({"views": ["translation", "nope"]}, "unknown views"),
    ({"views": []}, "non-empty"),
    ({"exclude_studies": ["S9"]}, "unknown studies"),
    ({"k": 1}, "between"),
    ({"k": 10.5}, "whole number"),
    ({"resolution": "high"}, "must be a number"),
    ({"knn": 51}, "between"),
    ({"map_method": "tSNE"}, "unknown map_method"),
    ({"map_method": "UMAP", "map_params": {"perplexity": 30}}, "unknown map_params"),
    ({"map_method": "UMAP", "map_params": {"min_dist": 2}}, "between"),
    ({"feature_step": "c_tvn"}, "unknown feature_step"),
    ({"weights": {"translation": 9}}, "between"),
    ({"weights": {"nope": 1}}, "unknown views"),
])
def test_spec_is_strict(inp, spec, words):
    with pytest.raises(LC.SpecError, match=words):
        LC.validate(spec, inp)


def test_defaults_are_the_paper_settings(inp):
    s = LC.validate({}, inp)
    # the figure-2 stepwise answer (Einar 2026-12-26), not the first published network, on the profile
    # the current defaults build: every column, no PCA (Einar 2026-12-31)
    assert (s["algorithm"], s["k"], s["resolution"], s["consensus"], s["feature_step"]) == \
        ("leiden", 30, 0.2, 5, "e_features")
    assert s["map_feature_step"] == "e_features" == LC.DEFAULT_FEATURE_STEP
    assert LC.spec_key(s) == LC.spec_key(LC.validate({"k": 30}, inp))


def test_compute_recovers_groups_and_shapes(inp):
    from sklearn.metrics import adjusted_rand_score
    truth = np.repeat([0, 1, 2], 80)
    r = LC.compute({"algorithm": "leiden", "k": 10, "resolution": 0.5, "consensus": 2, "knn": 5, "feature_step": "b_pca99",
                    "map_method": "none"}, inp)
    part = np.asarray(r["partition"])
    assert len(part) == len(inp.genes) and (part >= 0).all()
    assert adjusted_rand_score(truth, part) > 0.9
    assert r["map"] is None and all(len(k) == 5 for k in r["knn"])
    # neighbours are other genes, mostly of the same group, similarity falls with rank
    for i, nb in enumerate(r["knn"][:20]):
        idx = [a for a, _s in nb]
        sims = [s for _a, s in nb]
        assert i not in idx and sims == sorted(sims, reverse=True)
        assert np.mean(truth[idx] == truth[i]) >= 0.8
    assert r["meta"]["genes_placed"] == len(part) and r["meta"]["clusters"] == len(set(part))


def test_excluding_studies_and_views(inp):
    r = LC.compute({"views": ["translation", "transcript"], "exclude_studies": ["S1"], "algorithm": "hdbscan",
                    "min_cluster_size": 10, "knn": 0}, inp)
    used = r["meta"]["views_used"]
    assert set(used) == {"translation", "rna_contrasts"} and used["translation"]["columns"] == 4
    with pytest.raises(LC.SpecError, match="no information left"):
        LC.compute({"views": ["translation"], "weights": {"translation": 0}, "knn": 0}, inp)


def test_map_rescaled(inp):
    if "UMAP" not in LC.available_map_methods():
        pytest.skip("umap-learn is not installed")
    r = LC.compute({"algorithm": "louvain", "k": 10, "resolution": 1.0, "consensus": 1, "knn": 0,
                    "map_method": "UMAP", "map_params": {"n_neighbors": 15, "min_dist": 0.1}}, inp)
    x, y = np.array(r["map"]["x"], float), np.array(r["map"]["y"], float)
    assert x.min() >= 0 and max(x.max(), y.max()) <= 1000.0 + 1e-6
    assert np.isclose(max(x.max() - x.min(), y.max() - y.min()), 1000.0, atol=0.1)


def test_paper_partition_reproduced():
    """The first published settings on every view reproduce the published clusters (cluster_fig_v14 genes.csv).

    Against PUBLISHED_V1_SPEC, not PAPER_SPEC: the page default moved to the figure-2 answer on
    2026-12-26, so the frozen partition is reproduced by the settings it was built with."""
    if not os.path.exists(os.path.join(EXPORT, "manifest.json")):
        pytest.skip(f"the live-inputs export is not here ({EXPORT}); it is private data on Hugging Face")
    if not os.path.exists(PAPER_GENES):
        pytest.skip(f"the paper partition is not here ({PAPER_GENES})")
    from sklearn.metrics import adjusted_rand_score
    inputs = LC.load_inputs(EXPORT)
    if inputs.manifest.get("matches_paper") is False:
        # Einar 2026-12-05 "Export current data": the app computes on today's data; the export then says
        # where it differs from the frozen paper result, and only an export that matches it can reproduce it
        pytest.skip(f"the export is of current data, not the paper data (differs in "
                    f"{', '.join(inputs.manifest.get('differs_from_paper') or [])})")
    spec = {**LC.PUBLISHED_V1_SPEC, "map_method": "none", "map_params": {}, "knn": 0}
    spec.pop("map_feature_step")
    r = LC.compute(spec, inputs)
    paper = pd.read_csv(PAPER_GENES).set_index("gene_id")["cluster"].reindex(inputs.genes).to_numpy()
    part = np.asarray(r["partition"])
    assert np.array_equal(part < 0, paper < 0)
    assert adjusted_rand_score(paper[paper >= 0], part[paper >= 0]) >= 0.99


def test_cache_key_is_canonical_and_versioned(inp):
    a = LC.validate({"views": ["sequence", "translation"], "exclude_studies": ["S2", "S1"], "resolution": 0.2}, inp)
    b = LC.validate({"exclude_studies": ["S1", "S2"], "views": ["translation", "sequence"], "resolution": 0.20,
                     "k": 30.0}, inp)
    assert LC.spec_key(a, "v1") == LC.spec_key(b, "v1") != LC.spec_key(a, "v2")
    assert LC.spec_key(a, "v1") != LC.spec_key(LC.validate({"resolution": 0.25}, inp), "v1")


def test_cached_compute_loads_instead_of_recomputing(inp, tmp_path, monkeypatch):
    disk = LC.DirCache(str(tmp_path))
    cache = LC.LRUCache(2, backing=disk)
    spec = {"algorithm": "louvain", "k": 10, "resolution": 1.0, "consensus": 1, "knn": 3}
    blob, hit = LC.cached_compute(spec, inp, cache)
    assert not hit
    calls = []
    monkeypatch.setattr(LC, "compute", lambda *a, **k: calls.append(1))
    blob2, hit2 = LC.cached_compute(dict(reversed(list(spec.items()))), inp, LC.LRUCache(2, backing=disk))
    assert hit2 and blob2 == blob and not calls
    r = LC.decode_result(blob)
    assert len(r["partition"]) == len(inp.genes)
    index = (tmp_path / "index.jsonl").read_text().splitlines()
    assert len(index) == 1 and r["meta"]["cache_key"] in index[0]
    with pytest.raises(ValueError):
        disk.get("../../etc/passwd")


def test_cancel_stops_between_steps_and_stores_nothing(inp, tmp_path):
    """The desktop app stops a run it no longer wants: `cancel` is checked before every step, and a
    cancelled `cached_compute` leaves the cache empty."""
    asked = []

    def cancel():
        asked.append(1)
        return len(asked) >= 2                     # let the profile run, stop before the clustering
    disk = LC.DirCache(str(tmp_path))
    with pytest.raises(LC.Cancelled, match="clustering"):
        LC.cached_compute({"algorithm": "leiden", "k": 10, "resolution": 0.5, "consensus": 1, "knn": 0}, inp, disk,
                          cancel=cancel)
    assert not os.listdir(tmp_path / "results")
    r = LC.compute({"algorithm": "leiden", "k": 10, "resolution": 0.5, "consensus": 1, "knn": 0}, inp,
                   cancel=lambda: False)
    assert len(r["partition"]) == len(inp.genes)


def test_site_view_ticks_give_the_spec():
    """The nine tick boxes: the default ticks are the paper spec ("all"), a paper-weight-0 kind enters at
    weight 1, an unticked kind leaves its views out, and an explicit weight wins."""
    views = [{"name": "transcript", "weight": 2.0}, {"name": "rna_contrasts", "weight": 2.0},
             {"name": "chromatin", "weight": 0.0}, {"name": "fitness", "weight": 0.0},
             {"name": "sequence", "weight": 1.5}, {"name": "esm", "weight": 1.0}]
    assert LC.default_site_views(views) == ["transcript", "sequence"]
    assert LC.site_view_spec(["transcript", "sequence"], views) == {"views": "all", "weights": {}}
    s = LC.site_view_spec(["transcript", "sequence", "chromatin"], views)
    assert s["views"] == ["transcript", "rna_contrasts", "chromatin", "sequence", "esm"]
    assert s["weights"] == {"chromatin": 1.0}
    s = LC.site_view_spec(["sequence"], views, weights={"esm": 3.0})
    assert s == {"views": ["sequence", "esm"], "weights": {"esm": 3.0}}
    assert LC.site_view_spec(["transcript", "sequence"], views, weights={"esm": 2.5})["weights"] == {"esm": 2.5}
    with pytest.raises(LC.SpecError):
        LC.site_view_spec([], views)


def test_infomap_is_offered_only_where_installed(inp):
    """Infomap is a spec algorithm everywhere, but runs only where its library is installed; elsewhere the
    request is refused with the list of what is available."""
    import importlib.util
    s = LC.validate({"algorithm": "infomap"}, inp)
    assert (s["k"], s["resolution"]) == (15, 1.0)
    if importlib.util.find_spec("infomap") is None:
        assert "infomap" not in LC.available_algorithms()
        with pytest.raises(LC.SpecError, match="not installed"):
            LC.compute({"algorithm": "infomap", "knn": 0}, inp)
    else:
        part = np.asarray(LC.compute({"algorithm": "infomap", "consensus": 1, "knn": 0}, inp)["partition"])
        assert (part >= 0).all()


def test_ms_and_chromatin_choices_swap_the_columns_of_their_view():
    """Item 125: the export carries every chromatin column; a choice takes other ones, the default none."""
    from parascape import chromatin_genes as CG
    ctl = CG.control_table()
    if ctl.empty:
        pytest.skip("no chromatin control table shipped")
    base = synthetic()
    n = len(base.genes)
    rng = np.random.default_rng(1)
    built = list(ctl["column"])
    default = [c for c in built if c in set(CG.columns())]
    every = rng.normal(size=(n, len(built))).astype(np.float32)
    mats = dict(base.mats, chromatin=every[:, [built.index(c) for c in default]])
    cols = pd.concat([base.columns, pd.DataFrame({"view": "chromatin", "column": default, "study": "C",
                                                  "scale": np.nan, "study_name": "C", "accession": ""})],
                     ignore_index=True)
    views = base.views + [{"name": "chromatin", "mode": "table", "fill": True, "weight": 1.0}]
    choice_cols = pd.DataFrame({"view": "chromatin", "column": built, "study": "C", "study_name": "C",
                                "accession": "", "scale": np.nan})
    inp = LC.LiveInputs(base.genes, views, mats, cols, {"source_commit": "test"},
                        choice_mats={"chromatin": every}, choice_columns=choice_cols)
    assert "chromatin_statuses" not in LC.validate({"chromatin_statuses": list(CG.KEPT)}, inp)
    spec = LC.validate({"chromatin_statuses": ["pass", "weak", "unsigned", "fail"], "knn": 0}, inp)
    *_, ncols = LC.profile(spec, inp)
    assert ncols["chromatin"] == len(built)
    *_, ncols = LC.profile(LC.validate({"knn": 0}, inp), inp)
    assert ncols["chromatin"] == len(default)
    with pytest.raises(LC.SpecError, match="no choice_columns"):
        LC.validate({"ms_min_genes": 5}, base)


# ------------------------------------------------------------------ quick and exact re-cluster (Einar 2026-12-10)
@pytest.mark.parametrize("consensus", [0, 11, 499, 501, 5000, 500.5, True])
def test_seed_count_is_capped_except_the_exact_setting(inp, consensus):
    """Only 1-10 seed runs, or exactly EXACT_CONSENSUS (the page default): no arbitrary large seed counts."""
    with pytest.raises(LC.SpecError):
        LC.validate({"consensus": consensus}, inp)


@pytest.mark.parametrize("consensus", [1, LC.QUICK_CONSENSUS, LC.MAX_CONSENSUS, LC.EXACT_CONSENSUS])
def test_seed_counts_accepted(inp, consensus):
    assert LC.validate({"consensus": consensus}, inp)["consensus"] == consensus


def test_quick_is_the_default_and_exact_is_the_page_default_seed_count(inp):
    assert LC.validate({}, inp)["consensus"] == LC.QUICK_CONSENSUS == 5
    assert LC.EXACT_CONSENSUS == 500


@pytest.mark.parametrize("spec, label", [
    ({"algorithm": "leiden_cpm", "consensus": 5}, "quick re-cluster (5 seeds)"),
    ({"algorithm": "leiden_cpm", "consensus": 500}, "exact re-cluster (500 seeds)"),
    ({"algorithm": "leiden_cpm", "consensus": 3}, "re-cluster (3 seeds)"),
    ({"algorithm": "leiden_cpm", "consensus": 1}, "re-cluster (1 seed)"),
    ({"algorithm": "hdbscan", "min_cluster_size": 20}, "re-cluster"),
])
def test_run_label(spec, label):
    assert LC.run_label(spec) == label


def test_result_carries_the_label_and_consensus_reports_progress(inp):
    lines = []
    r = LC.compute({"consensus": 10, "map_method": "none", "knn": 0}, inp, log=lines.append)
    assert r["meta"]["run_label"] == "re-cluster (10 seeds)"
    runs = [x for x in lines if "seed run" in x]
    assert runs and runs[-1].startswith("step 2 of 4: clustering, seed run 10 of 10 (100 %)")


def test_a_long_consensus_stops_between_seed_runs(inp):
    """Cancel is checked after every seed run, not only between the four steps."""
    seen = []

    def cancel():
        seen.append(1)
        return len(seen) > 3                          # profile + clustering checks pass, then two seed runs
    with pytest.raises(LC.Cancelled):
        LC.compute({"consensus": LC.EXACT_CONSENSUS, "map_method": "none", "knn": 0}, inp, cancel=cancel)
    assert len(seen) < 10


def test_on_run_does_not_change_the_partition():
    from parascape import cluster_all as CA
    E = synthetic().mats["translation"]
    E = np.nan_to_num(E)
    calls = []
    a = CA.consensus_partition(E, 10, 0.05, 4, 0, "leiden_cpm")[0]
    b = CA.consensus_partition(E, 10, 0.05, 4, 0, "leiden_cpm", on_run=lambda d, t: calls.append((d, t)))[0]
    assert np.array_equal(a, b) and calls == [(1, 4), (2, 4), (3, 4), (4, 4)]


EXACT_DEFAULT = os.environ.get("PARASCAPE_LIVE_DEFAULT_CLUSTERING",
                               "/media/carruthers/mnt2/parascape/qc_sets/tg500/none/clustering.json.gz")


@pytest.mark.skipif(os.environ.get("PARASCAPE_RUN_EXACT") != "1",
                    reason="the exact re-cluster takes ~7 min; set PARASCAPE_RUN_EXACT=1")
def test_exact_recluster_reproduces_the_page_default():
    """The exact setting with nothing left out reproduces the 500-seed page default clustering (ARI 1.0)."""
    import gzip
    import json
    from sklearn.metrics import adjusted_rand_score
    if not os.path.exists(os.path.join(EXPORT, "manifest.json")) or not os.path.exists(EXACT_DEFAULT):
        pytest.skip("the export or the page default clustering is not here")
    inputs = LC.load_inputs(EXPORT)
    if inputs.manifest.get("matches_paper") is False:
        pytest.skip("the export is of current data, not the page inputs")
    spec = {**LC.PAPER_SPEC, "consensus": LC.EXACT_CONSENSUS, "map_method": "none", "map_params": {}, "knn": 0}
    spec.pop("map_feature_step")
    part = np.asarray(LC.compute(spec, inputs)["partition"])
    default = np.asarray(json.load(gzip.open(EXACT_DEFAULT, "rt"))["cl"])
    assert np.array_equal(part < 0, default < 0)
    assert adjusted_rand_score(default[default >= 0], part[default >= 0]) == 1.0
