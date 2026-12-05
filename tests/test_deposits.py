"""The 2026-09 deposits: the derivations say what they mean, and the merge cannot lose anything.

Planted tables first, because a derivation that cannot be shown to get a known answer right is not
evidence about a real one. Then the shipped tables: every column the audit added is there, in the
units its registry entry claims, and the three facts the audit turned on stay true -- the in vivo
scores are Giuliano's, the serum differential is a new axis rather than fibroblast fitness again,
and the genome-wide decay column is not the old 412-gene one.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from parascape import deposits as D  # noqa: E402


def test_rhoptry_gene_evidence_survives_ambiguous_or_unmapped_protein_projection(tmp_path, monkeypatch):
    """A strong ambiguous gene hit is preserved as gene evidence, never assigned to a protein."""
    path = tmp_path.joinpath(*D.K562)
    path.parent.mkdir(parents=True)
    raw = pd.DataFrame({"Gene": ["AMBIGUOUS", "UNMAPPED", "UNIQUE"],
        "Combined Rhoptry Score": [20., -3., 1.], "greenN|beta": [2., -.3, .1],
        "greenN|wald-fdr": [.001, .2, .8]})
    raw.to_excel(path, sheet_name="Rhoptry discharge MAgECK-MLE", index=False)
    monkeypatch.setattr(D, "_index", lambda *args, **kwargs: {"by_symbol": {"UNIQUE": "P11111"}})
    evidence = D.k562_rhoptry_evidence(str(tmp_path))
    assert evidence.source_row.tolist() == [2, 3, 4]
    assert evidence.source_gene_symbol.tolist() == raw.Gene.tolist()
    assert evidence.gene_symbol.tolist() == raw.Gene.tolist()
    for field, source in [("rhoptry_discharge_score", "Combined Rhoptry Score"),
                          ("rhoptry_discharge_beta", "greenN|beta"), ("rhoptry_discharge_fdr", "greenN|wald-fdr")]:
        assert evidence[field].tolist() == raw[source].tolist()
    projected = D.k562_rhoptry_screen(str(tmp_path))
    assert projected.host_id.tolist() == ["P11111"]
    assert projected.rhoptry_discharge_score.tolist() == [1.]
    pd.testing.assert_frame_equal(D.k562_rhoptry_evidence(str(tmp_path)), evidence)


# --------------------------------------------------------------------------- the statistics
def test_moderated_t_finds_a_planted_difference_and_not_a_planted_null():
    rng = np.random.default_rng(0)
    Y = rng.normal(size=(400, 6))
    Y[:50, 3:] += 3.0                                  # fifty genes really do differ
    X = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1]]).astype(float)
    coef, _t, p, info = D.moderated_t(Y, X, [0, 1])
    assert coef[:50].mean() > 2.5 and abs(coef[50:].mean()) < 0.3
    q = D.bh(p)
    # Three replicates against three is not much power: a three-sigma difference is found in about
    # three quarters of the planted genes, and expecting more would be expecting the method to beat
    # its own design. What matters is that the false discoveries stay near the rate asked for.
    assert (q[:50] < 0.05).mean() > 0.6
    assert (q[50:] < 0.05).mean() < 0.05
    assert info["df_residual"] == 4 and info["df_prior"] > 0


def test_squeezing_the_variance_is_what_makes_three_replicates_usable():
    """A gene whose three values happen to agree must not be declared certain.

    The point of the moderated test: one gene given an artificially tiny spread should not outrank
    genes with a much larger difference, which an ordinary t-test would let it do.
    """
    from scipy import stats
    rng = np.random.default_rng(1)
    Y = rng.normal(size=(200, 6))
    Y[:20, 3:] += 2.0                                       # real, ordinary spread
    Y[20] = [0, 0, 0, 0.2, 0.2, 0.2]                        # tiny difference, tiny spread
    X = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1]]).astype(float)
    _c, t_mod, _p, _i = D.moderated_t(Y, X, [0, 1])
    t_plain = stats.ttest_ind(Y[:, :3], Y[:, 3:], axis=1).statistic
    assert abs(t_plain[20]) > np.abs(t_plain[:20]).max()     # the plain test is fooled
    assert abs(t_mod[20]) < np.abs(t_mod[:20]).max()         # the moderated one is not


def test_bh_keeps_nan_and_is_monotone():
    q = D.bh([0.001, 0.02, np.nan, 0.5])
    assert np.isnan(q[2]) and q[0] <= q[1] <= q[3] and q[3] <= 1.0


# --------------------------------------------------------------------------- the merge
def _table(n=40):
    return pd.DataFrame({"gene_id": [f"TGME49_{200000 + 10 * i}" for i in range(n)]})


def test_a_whole_locus_beats_the_halves_gt1_splits(tmp_path, monkeypatch):
    """TGGT1_224540 and TGGT1_224540A/B all resolve to one ME49 gene; the whole one wins.

    Averaging all three moved one gene's in vivo score from -3.99 to +0.20 once. The A/B halves are
    different gene models, not replicates of the whole, so the accession that IS the gene is taken
    and the halves are used only where nothing else reaches that gene.
    """
    frame = pd.DataFrame({"gene_id": ["TGGT1_224540", "TGGT1_224540A", "TGGT1_224540B",
                                      "TGGT1_300000A", "TGGT1_300000B"],
                          "value": [-4.0, 0.3, 4.3, 1.0, 3.0]})
    frame.to_csv(tmp_path / "deposit_planted.tsv", sep="\t", index=False)
    monkeypatch.setattr(D, "DEPOSITS", (D.Deposit("planted", "Tg", lambda root: frame),))
    monkeypatch.setattr(D, "table_path",
                        lambda base, key: str(tmp_path / f"deposit_{key}.tsv"))
    ids = ["TGME49_224540", "TGME49_300000"]
    out = D.parasite_columns(str(tmp_path), "Tg", ids,
                             resolve=lambda a: "TGME49_" + a.split("_")[1].rstrip("AB"),
                             log=lambda *a: None)
    assert out["value"].iloc[0] == -4.0                 # the whole locus, not the mean of three
    assert out["value"].iloc[1] == 2.0                  # halves only: their mean is all there is


def test_a_column_that_would_lose_values_is_refused(tmp_path, monkeypatch):
    import scripts.add_deposits as A
    nodes = _table()
    nodes["value"] = 1.0
    path = tmp_path / "nodes.parquet"
    nodes.to_parquet(path, index=False)
    thin = pd.DataFrame({"gene_id": nodes["gene_id"][:5], "value": 2.0})
    monkeypatch.setattr(D, "DEPOSITS", (D.Deposit("planted", "Tg", lambda root: thin),))
    monkeypatch.setattr(D, "_read", lambda base, key: thin)
    said = []
    assert A.merge_parasite(str(path), "Tg", str(tmp_path), log=said.append) == 2
    assert any("REFUSED" in line for line in said)
    assert pd.read_parquet(path)["value"].notna().sum() == len(nodes)   # untouched


def test_an_empty_column_is_refused_rather_than_written(tmp_path, monkeypatch):
    """A column of nothing flips a slot to filled and adds a feature nobody measured."""
    import scripts.add_deposits as A
    nodes = _table()
    nodes.to_parquet(tmp_path / "nodes.parquet", index=False)
    empty = pd.DataFrame({"gene_id": ["TGME49_999999"], "value": [1.0]})
    monkeypatch.setattr(D, "DEPOSITS", (D.Deposit("planted", "Tg", lambda root: empty),))
    monkeypatch.setattr(D, "_read", lambda base, key: empty)
    assert A.merge_parasite(str(tmp_path / "nodes.parquet"), "Tg", str(tmp_path),
                            log=lambda *a: None) == 2


def test_a_missing_deposit_leaves_what_is_shipped_alone(tmp_path):
    """A machine without the raw files must not erase what a machine with them derived."""
    written = D.derive_all(str(tmp_path / "nothing-here"), str(tmp_path), log=lambda *a: None)
    assert written == {}


def test_every_registered_deposit_is_in_the_dataset_registry():
    from parascape import datasets
    keys = {d.key for d in datasets.REGISTRY}
    assert {d.key for d in D.DEPOSITS} <= keys


def test_every_deposit_column_is_claimed_by_its_registry_entry():
    from parascape import datasets
    for dep in D.DEPOSITS:
        frame = D._read(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), dep.key)
        if frame.empty:
            continue
        declared = set(datasets.get(dep.key).columns)
        produced = set(frame.columns) - {"gene_id", "host_id", "host_name"}
        assert produced <= declared, (dep.key, produced - declared)


# --------------------------------------------------------------------------- the shipped tables
@pytest.fixture(scope="module")
def tg():
    from parascape import paths
    return pd.read_parquet(paths.cache_file("nodes.parquet"))


@pytest.fixture(scope="module")
def pf():
    from parascape import paths
    return pd.read_parquet(paths.cache_file("pf_nodes.parquet"))


@pytest.fixture(scope="module")
def hosts():
    from parascape import paths
    from parascape import host
    return pd.concat(host.shipped_tables().values(), ignore_index=True)


def test_the_new_in_vivo_tissues_are_there_and_agree_with_the_four_that_were(tg):
    """Heart and brain come from the same sheet as the four already shipped, so they must behave
    like them -- correlated, since a gene that cannot survive anywhere cannot survive here."""
    for c in ("fit_invivo_heart", "fit_invivo_brain"):
        assert tg[c].notna().sum() > 7000
    both = tg[["fit_invivo_PE", "fit_invivo_heart"]].dropna()
    assert both.corr(method="spearman").iloc[0, 1] > 0.3


def test_the_serum_differential_is_a_new_axis_and_the_arms_are_not(tg):
    """Fitness in either serum IS fibroblast fitness again; the difference between them is not."""
    from scipy import stats

    def rho(a, b):
        d = tg[[a, b]].dropna()
        return abs(stats.spearmanr(d[a], d[b]).correlation)
    assert rho("fit_lipid_rich_p8", "fit_invitro_hff") > 0.7
    assert rho("fit_serum_differential_p8", "fit_invitro_hff") < 0.3


def test_ribosomal_proteins_are_needed_in_every_fitness_screen_that_was_added(tg):
    """The direction check. A screen whose sign is inverted looks like data and ranks genes
    backwards; ribosomal proteins are the class that cannot be dispensable."""
    product = tg["product"].fillna("")
    ribosomal = (product.str.contains("ribosomal protein", case=False)
                 & ~product.str.contains("mitochondrial|apicoplast|kinase|methyltransferase",
                                         case=False))
    for c in ("fit_lipid_rich_p8", "fit_lipid_limited_p8", "fit_complete_medium_2025",
              "fit_no_glucose", "fit_no_glutamine"):
        assert tg.loc[ribosomal, c].median() < tg.loc[~ribosomal, c].median() - 0.5, c


def test_the_genome_wide_decay_column_is_not_the_old_412_gene_one(tg):
    """Two measurements in different units that do not agree: kept apart, never averaged."""
    from scipy import stats
    new, old = "mrna_log2_remaining_4h_actinomycin", "mrna_remaining_5h_actinomycin"
    assert tg[new].notna().sum() > 5000 and tg[old].notna().sum() < 500
    d = tg[[new, old]].dropna()
    assert len(d) > 200 and abs(stats.spearmanr(d[new], d[old]).correlation) < 0.2


def test_stable_transcripts_and_high_efficiency_land_where_biology_says(tg):
    product = tg["product"].fillna("")
    ribosomal = (product.str.contains("ribosomal protein", case=False)
                 & ~product.str.contains("mitochondrial|apicoplast|kinase", case=False))
    assert tg.loc[ribosomal, "mrna_log2_remaining_4h_actinomycin"].median() > \
        tg.loc[~ribosomal, "mrna_log2_remaining_4h_actinomycin"].median()
    te = tg[["te302107_tachy_r1", "te302107_tachy_r2"]].mean(axis=1)
    assert te[ribosomal].median() > te[~ribosomal].median()


def test_the_two_new_translation_efficiency_replicates_agree_better_than_the_old_ones(tg):
    """The reason this study was taken: it is the most reproducible TE in the organism."""
    from scipy import stats
    d = tg[["te302107_tachy_r1", "te302107_tachy_r2"]].dropna()
    assert stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1]).correlation > 0.95


def test_upstream_start_codons_go_with_low_translation_efficiency(tg):
    """The 5' UTR columns are sequence features, and this is the relationship that makes them
    features of translation rather than noise."""
    from scipy import stats
    te = tg.filter(regex=r"^te\d").mean(axis=1)
    d = pd.DataFrame({"u": tg["utr5_n_uaugs"], "te": te}).dropna()
    assert stats.spearmanr(d["u"], d["te"]).correlation < -0.3


def test_the_bradyzoite_subtypes_are_all_bradyzoites_and_differ_from_one_another(tg):
    groups = [f"bzsub_{g}_expr" for g in "ABCDE"]
    percentile = tg[groups].rank(pct=True)
    for gene in ("TGME49_259020", "TGME49_291040"):            # BAG1, LDH2
        row = percentile[tg["gene_id"] == gene]
        assert (row.to_numpy() > 0.9).all(), gene
    sag1 = percentile[tg["gene_id"] == "TGME49_233460"]         # SAG1, a tachyzoite antigen
    assert (sag1.to_numpy() < 0.5).all()
    # Five columns, not one column copied five times: the subtypes differ, which is the finding.
    values = tg[groups].dropna()
    assert (values.nunique(axis=1) > 1).mean() > 0.5
    off_diagonal = values.corr(method="spearman").to_numpy()[np.triu_indices(5, 1)]
    assert off_diagonal.max() < 0.999


def test_a_bait_that_never_saw_a_protein_leaves_its_flag_missing(tg):
    """Absence of detection is not a non-hit: only a protein the bait tested can be called."""
    for bait in ("apicoplast", "mitochondrion", "er"):
        seen = tg[f"surface_{bait}_log2fc"].notna()
        flagged = tg[f"surface_{bait}_stringent"].notna()
        assert (flagged == seen).all(), bait


def test_iron_depletion_moves_the_protein_and_the_transcript_together(tg):
    from scipy import stats
    d = tg[["iron_depletion_protein_log2fc", "iron_depletion_rna_log2fc"]].dropna()
    assert len(d) > 2000
    assert stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1]).correlation > 0.2


def test_the_plasmodium_melting_points_behave_like_melting_points(pf):
    """Complexes melt together; chaperones are labile and glycolysis is stable."""
    tm = pf.set_index("gene_id")["melting_temperature_tm"].dropna()
    assert 2000 < len(tm) and 45 < tm.median() < 62
    product = pf.set_index("gene_id")["product"].reindex(tm.index).fillna("")
    hsp = product.str.contains("heat shock protein 70|heat shock protein 90", case=False)
    glyco = product.str.contains("glyceraldehyde-3-phosphate|enolase|pyruvate kinase", case=False)
    assert tm[hsp].median() < tm[glyco].median()


def test_fertility_is_sex_specific_and_the_known_genes_prove_it(pf):
    """HAP2 fails in males only. A column that lost the distinction would fail here."""
    d = pf.set_index("gene_id")
    hap2 = d.loc["PF3D7_1014200"]                              # HAP2/GCS1
    assert hap2["fertility_male"] < -2 and hap2["fertility_female"] > -1


def test_the_host_screen_recovers_the_pathway_its_paper_is_about(hosts):
    """SLC35A2 first of 20,010, and the glycosylation genes the paper excludes are not hits."""
    h = hosts.dropna(subset=["rhoptry_discharge_score"]).set_index("host_name")
    ranks = h["rhoptry_discharge_score"].rank(ascending=False)
    assert ranks.get("SLC35A2", 1e9) <= 5
    panel = [g for g in ("SLC35A2", "RFT1", "DPAGT1", "GFPT1", "MGAT1", "MGAT2") if g in ranks]
    assert np.median([ranks[g] for g in panel]) < 0.1 * len(ranks)
    for absent in ("B4GALT1", "FUT8", "ST6GAL1"):
        if absent in ranks:
            assert ranks[absent] > 0.1 * len(ranks), absent


def test_the_host_table_kept_every_protein_it_had_and_its_names(hosts):
    assert len(hosts) > 36000
    assert hosts["host_id"].is_unique
    # Per table, not over the concatenation. The human and mouse tables key on reviewed UniProt
    # accessions and nearly every one carries a symbol; the Anopheles table added on 2026-11-13 keys
    # on AGAP gene ids, and the Ensembl AgamP4 build names 1,838 of its 12,574 genes. Averaging the
    # three would report 78 per cent and describe none of them -- and would let a real loss of human
    # symbols hide behind the mosquito's.
    from parascape import host
    named = {code: table["host_name"].notna().mean() for code, table in host.shipped_tables().items()}
    assert named["Hs"] > 0.9 and named["Mm"] > 0.9
    assert 0.1 < named["Ag"] < 0.2


# --------------------------------------------------------------------------- leakage
def test_the_new_columns_are_grouped_with_what_they_restate(tg, pf):
    from parascape import search
    # Fitness in either serum, and the complete-medium arm of the carbon screen, ARE the fibroblast
    # screen measured again.
    banned = search.excluded_for(tg, "fit_invitro_hff")
    assert {"fit_lipid_rich_p8", "fit_lipid_limited_p8", "fit_complete_medium_2025"} <= banned
    # Its differential is a different quantity and is not swept up with them.
    assert "fit_serum_differential_p8" not in banned
    # One perturbation read two ways.
    assert "iron_depletion_rna_log2fc" in search.excluded_for(
        tg, "iron_depletion_protein_log2fc")
    # The arms of the carbon screen and the contrast between them share their replicates.
    assert {"fit_no_glutamine", "fit_glucose_dependence"} <= search.excluded_for(
        tg, "fit_no_glucose")
    # One screen, two sexes.
    assert "fertility_male" in search.excluded_for(pf, "fertility_female")
    # The spread of a fit goes with the value it describes.
    assert "melting_temperature_sd" in search.excluded_for(pf, "melting_temperature_tm")


def test_holding_out_a_new_target_never_leaves_the_target_itself_behind(tg, pf):
    from parascape import search
    for nodes, targets in ((tg, ("fit_glucose_dependence", "bzsub_A_expr", "utr5_n_uaugs",
                                 "surface_er_log2fc", "iron_depletion_protein_log2fc")),
                           (pf, ("melting_temperature_tm", "fertility_female"))):
        for target in targets:
            assert target in search.excluded_for(nodes, target), target


# --------------------------------------------------------------------------- the third wave
def test_the_plasmodium_chromatin_baits_reproduce_the_paper_and_separate(pf):
    """The two euchromatin counts are the paper's own, and the baits must tell the two chromatin
    states apart.

    Separation is judged on the proteins whose location is not in doubt, not on a threshold for how
    much the hit lists may overlap: 26 of about 85 proteins are called by both the HP1 and the
    H3K27ac bait, which is neither obviously wrong -- boundary proteins and abundant nuclear
    proteins are reached by any nuclear bait -- nor something this project can adjudicate. What it
    can check is that the four proteins whose chromatin state is settled land on the right side.
    """
    counts = {c: int(pf[c].sum()) for c in pf.columns if c.startswith("chromprox_")
              and c.endswith("_hit")}
    assert counts["chromprox_h3k27ac_hit"] == 99
    assert counts["chromprox_h3k4me3_hit"] == 48
    d = pf.set_index("gene_id")
    for gene in ("PF3D7_1220900", "PF3D7_1008000"):        # HP1 itself, and HDA2
        assert d.loc[gene, "chromprox_hp1_hit"] == 1, gene
        assert d.loc[gene, "chromprox_h3k27ac_hit"] == 0, gene
    for gene in ("PF3D7_1033700", "PF3D7_0823300"):        # BDP1 and GCN5, active chromatin
        assert d.loc[gene, "chromprox_h3k27ac_hit"] == 1, gene
        assert d.loc[gene, "chromprox_hp1_hit"] == 0, gene


def test_a_chromatin_bait_that_missed_a_protein_calls_nothing_about_it(pf):
    for bait in ("hp1", "h3k27ac", "h3k4me3", "centromere"):
        seen = pf[f"chromprox_{bait}_log2fc"].notna()
        assert (pf[f"chromprox_{bait}_hit"].notna() == seen).all(), bait


def test_target_engagement_ships_its_denominator(pf):
    """A protein hit twice out of five assays is not the evidence of twice out of 25."""
    both = pf[["engaged_n_compounds_tested", "engaged_n_compounds_hit"]].dropna()
    assert (both["engaged_n_compounds_hit"] <= both["engaged_n_compounds_tested"]).all()
    assert both["engaged_n_compounds_tested"].max() <= 25


def test_the_gametocyte_translatome_is_the_papers_705(pf):
    assert int(pf["gametocyte_newly_made"].sum()) == 705


def test_febrile_phosphorylation_favours_exported_proteins(pf):
    """The response is specific, not a global heat wobble: the proteins whose phosphorylation rises
    are the ones the parasite sends into the host cell."""
    rising = pf["febrile_phospho_n_sites_up"] > 0
    quantified = pf["febrile_phospho_max_abs_log2fc"].notna()
    exported = pf["is_exported"].fillna(False).astype(bool) if "is_exported" in pf else None
    if exported is None:
        pytest.skip("no export call in this table")
    assert exported[rising].mean() > 3 * exported[quantified].mean()


def test_m6a_stoichiometry_is_a_fraction_and_only_where_there_are_sites(pf):
    stoich = pf["m6a_canonical_stoichiometry"].dropna()
    assert ((stoich >= 0) & (stoich <= 1)).all()
    assert (pf.loc[stoich.index, "m6a_n_canonical_sites"] > 0).all()


def test_the_latency_classifier_is_two_hundred_genes(pf):
    assert int(pf["latency_classifier_member"].sum()) == 200


def test_every_berghei_transfer_is_held_out_together(pf):
    """The audit's finding: the blood-stage transfer predicted the transmission transfer at 0.58,
    nine robust standard deviations out, because both are the same berghei library."""
    from parascape import search
    for target in ("pb_transferred_phenotype", "fertility_female"):
        banned = search.excluded_for(pf, target)
        assert {"pb_transferred_phenotype", "pb_transferred_growth_rate", "fertility_female",
                "fertility_male"} <= banned, target


def test_withdrawing_a_nutrient_is_held_out_with_fibroblast_fitness(tg):
    """0.76 predictability: same library and cells with one nutrient removed is not an independent
    measurement of essentiality. The contrast between the arms is, and stays out."""
    from parascape import search
    banned = search.excluded_for(tg, "fit_invitro_hff")
    assert {"fit_no_glucose", "fit_no_glutamine"} <= banned
    assert "fit_glucose_dependence" not in banned
    assert "fit_serum_differential_p8" not in banned


# --------------------------------------------------------------------------- the fourth wave
def test_a_label_two_rows_disagree_about_is_dropped_rather_than_voted_on(tmp_path, monkeypatch):
    """A compartment has no mean. Where two accessions resolve to one gene, the label survives only
    if they agree -- otherwise the gene gets no label, which is what every other absence looks like.

    The numeric columns of the same deposit keep averaging, so this is a rule about labels and not a
    new rule about rows.
    """
    frame = pd.DataFrame({"gene_id": ["TGGT1_310000", "TGGT1_310000A", "TGGT1_320000A",
                                      "TGGT1_320000B", "TGGT1_330000A", "TGGT1_330000B"],
                          "label": ["nucleus", "cytosol", "rhoptries", "rhoptries",
                                    "cytosol", "apicoplast"],
                          "score": [1.0, 0.0, 2.0, 4.0, 1.0, 3.0]})
    frame.to_csv(tmp_path / "deposit_planted.tsv", sep="\t", index=False)
    monkeypatch.setattr(D, "DEPOSITS", (D.Deposit("planted", "Tg", lambda root: frame),))
    monkeypatch.setattr(D, "table_path", lambda base, key: str(tmp_path / f"deposit_{key}.tsv"))
    out = D.parasite_columns(str(tmp_path), "Tg",
                             ["TGME49_310000", "TGME49_320000", "TGME49_330000"],
                             resolve=lambda a: "TGME49_" + a.split("_")[1].rstrip("AB"),
                             log=lambda *a: None)
    # The whole locus beats its half, so the label is the whole locus's and nothing is averaged.
    assert out["label"].iloc[0] == "nucleus" and out["score"].iloc[0] == 1.0
    # Two halves that agree keep the label; their numbers still average.
    assert out["label"].iloc[1] == "rhoptries" and out["score"].iloc[1] == 3.0
    # Two halves that disagree get no label at all, and still get the mean of their numbers.
    assert pd.isna(out["label"].iloc[2]) and out["score"].iloc[2] == 2.0


def test_the_spatial_proteome_reproduces_the_paper_and_puts_the_markers_where_they_belong(pf):
    """3,000 proteins mapped, 1,646 classified, 24 niches -- and then the proteins whose location
    nobody disputes have to be in the right one, or the join is wrong however well the counts agree.
    """
    assert int(pf["lopit_pf_svm_score"].notna().sum()) == 3000
    assert int(pf["lopit_pf_location"].notna().sum()) == 1646
    assert pf["lopit_pf_location"].nunique() == 24
    where = pf.set_index("gene_id")["lopit_pf_location"]
    for gene, niche in (("PF3D7_0105200", "rhoptries"),        # RAP1
                        ("PF3D7_1370300", "Maurer's cleft"),   # MAHRP1
                        ("PF3D7_0208500", "apicoplast"),       # ACP
                        ("PF3D7_1471100", "PVM"),              # EXP2
                        ("PF3D7_1116800", "PVM"),              # HSP101
                        ("PF3D7_1462800", "cytosol")):         # GAPDH
        assert where.get(gene) == niche, gene


def test_a_protein_the_classifier_could_not_place_has_no_label_rather_than_unknown(pf):
    """`unknown` is 1,354 of the deposit's 3,000 rows. Shipped as a label it would be a 25th
    compartment and every count of localized proteins would include it."""
    labels = set(pf["lopit_pf_location"].dropna().astype(str))
    assert not {"unknown", "Unknown", "nan", "unassigned"} & labels


def test_field_variation_is_not_the_laboratory_strain_snp_ratio_again(pf):
    """The slot was empty while `snp_` was full, and that was right: PlasmoDB's counts are over
    laboratory strains. If the field columns were a copy of them the slot would still be empty."""
    from scipy import stats
    both = pf[["field_pnps_adj", "snp_nonsyn_syn_ratio"]].dropna()
    assert len(both) > 4000
    rho = abs(stats.spearmanr(both["field_pnps_adj"], both["snp_nonsyn_syn_ratio"]).correlation)
    assert 0.1 < rho < 0.6, rho


def test_the_synthesis_and_decay_rates_carry_the_signs_they_must(pf):
    """Transcription makes transcripts and decay removes them. 19 of 4,420 decay values are
    positive in the deposit, which is noise in a fitted rate, so the test allows a few."""
    rate = pf["transcription_rate_4tu"].dropna()
    decay = pf["mrna_decay_rate_4tu"].dropna()
    assert len(rate) > 4000 and len(decay) > 4000
    assert (rate > 0).all()
    assert (decay < 0).mean() > 0.99


def test_the_decay_rate_is_a_flux_and_says_so_by_tracking_abundance(pf):
    """Transcripts per minute, not a fraction remaining: an abundant transcript loses more of them.

    This is why the Plasmodium RNA-stability slot's policy is `separate` from the Toxoplasma
    actinomycin columns rather than `average` -- the two are different units, and averaging them
    would produce a number in neither.
    """
    from scipy import stats
    frame = pf[["mrna_decay_rate_4tu", "expr_asexual_blood"]].dropna()
    rho = stats.spearmanr(frame["mrna_decay_rate_4tu"].abs(),
                          frame["expr_asexual_blood"]).correlation
    assert rho > 0.2, rho


def test_hsp90_dependence_is_the_papers_rule_applied_not_its_list_copied(pf):
    """Every protein the column calls dependent must satisfy the rule in both arms, and the count
    must be the paper's 131 less the seven protein groups that name more than one gene."""
    dependent = pf[pf["hsp90_dependent"] == 1]
    assert len(dependent) == 124
    assert (dependent["hsp90_inhibition_ga_log2fc"] < -0.5).all()
    assert (dependent["hsp90_inhibition_xl_log2fc"] < -0.5).all()
    # And the flag is a flag: the merge must never write a fraction from two protein groups.
    assert set(pf["hsp90_dependent"].dropna().unique()) <= {0.0, 1.0}


def test_the_blood_stage_proteome_is_an_abundance_and_not_a_stage_share(pf):
    """The slot stayed empty for years because the only candidate summed to a constant across the
    cycle. An abundance must not: it must spread over orders of magnitude and rank the ribosome
    high.
    """
    abundance = pf["proteome_blood_log2"].dropna()
    assert len(abundance) > 3000
    assert abundance.max() - abundance.min() > 8
    ribosomal = pf["product"].fillna("").str.contains("ribosomal protein", case=False)
    assert pf.loc[ribosomal, "proteome_blood_log2"].median() > abundance.median()


def test_rna_dependence_reproduces_the_paper_and_its_classes(pf):
    """898 of 3,671 at the deposit's own q-values, RNA helicases enriched, and the proteasome -- a
    big complex that needs no RNA -- not called at all."""
    assert int((pf["rna_dependent"] == 1).sum()) == 898
    assert int(pf["rna_dependent"].notna().sum()) == 3671
    product = pf["product"].fillna("")
    dependent = pf["rna_dependent"] == 1
    helicase = product.str.contains("helicase", case=False) & pf["rna_dependent"].notna()
    proteasome = (product.str.contains("proteasome subunit", case=False)
                  & pf["rna_dependent"].notna())
    assert (dependent & helicase).sum() / helicase.sum() > dependent[
        pf["rna_dependent"].notna()].mean()
    assert int((dependent & proteasome).sum()) == 0


def test_the_committed_proteome_carries_its_marker_and_the_merozoite_proteins(pf):
    """MSRP1 being up proves only that the sort worked -- it is what the sort was on. MSP1 and MSP2
    are the paper's finding and are the check."""
    frame = pf.set_index("gene_id")
    assert frame.loc["PF3D7_1335000", "committed_vs_asexual_log2fc"] > 1.5      # MSRP1
    assert frame.loc["PF3D7_1335000", "committed_vs_asexual_fdr"] < 0.01
    for gene in ("PF3D7_0930300", "PF3D7_0206800"):                            # MSP1, MSP2
        assert frame.loc[gene, "committed_vs_asexual_log2fc"] > 0.3, gene
        assert frame.loc[gene, "committed_vs_asexual_fdr"] < 0.05, gene


def test_the_resistome_names_the_known_resistance_genes_and_the_counts_do_not(pf):
    """Two columns, two claims. The paper's classification puts the canonical targets on top; the
    raw selection counts put AP2-G there, because losing gametocyte production is cheap in a flask.
    Shipping only the counts would have called AP2-G the parasite's leading resistance gene.
    """
    frame = pf.set_index("gene_id")
    called = frame["resistance_target_compounds"].dropna().sort_values(ascending=False)
    assert {"PF3D7_1211900", "PF3D7_0523000", "PF3D7_0709700"} <= set(called.index[:5])
    assert "PF3D7_1222600" not in called.index                       # AP2-G is not called
    counts = frame["resistance_selection_compounds"].dropna().sort_values(ascending=False)
    assert counts.index[0] == "PF3D7_1222600"                        # but it leads the counts
    # Atovaquone's gene is in the deposit under a pre-2010 mitochondrial name and must survive it.
    assert frame.loc["PF3D7_MIT02300", "resistance_target_compounds"] >= 3


def test_a_gene_no_compound_selected_has_no_count_rather_than_a_zero(pf):
    """118 compounds are not a test of 5,720 genes, so absence here is absence of evidence. The
    R-DeeP flag makes the opposite choice for the opposite reason, and both are in the map."""
    assert int(pf["resistance_selection_clones"].notna().sum()) < 1000
    assert (pf["resistance_selection_clones"].dropna() > 0).all()
    assert int(pf["rna_dependent"].notna().sum()) == 3671
    assert int((pf["rna_dependent"] == 0).sum()) == 3671 - 898


def test_the_fourth_wave_columns_are_grouped_with_what_they_restate(pf):
    from parascape import search
    # A label and the classifier's confidence in that label.
    assert "lopit_pf_svm_score" in search.excluded_for(pf, "lopit_pf_location")
    # The hit call is a function of the two responses it is thresholded from.
    banned = search.excluded_for(pf, "hsp90_dependent")
    assert {"hsp90_inhibition_ga_log2fc", "hsp90_inhibition_xl_log2fc"} <= banned
    assert "hsp90_dependent" in search.excluded_for(pf, "hsp90_inhibition_ga_log2fc")
    # One model, two rates.
    assert "transcription_rate_4tu" in search.excluded_for(pf, "mrna_decay_rate_4tu")
    # Two papers reading the same field isolates.
    assert "pf6_field_dnds" in search.excluded_for(pf, "field_pnps_adj")
    # But the laboratory-strain counts are a different population and stay available.
    assert "snp_nonsyn_syn_ratio" not in search.excluded_for(pf, "field_pnps_adj")
    # One resistome.
    assert "resistance_selection_compounds" in search.excluded_for(pf,
                                                                   "resistance_target_compounds")
    # A flag and its q-value; a contrast and its FDR.
    assert "rna_dependence_qvalue" in search.excluded_for(pf, "rna_dependent")
    assert "committed_vs_asexual_fdr" in search.excluded_for(pf, "committed_vs_asexual_log2fc")


def test_every_fourth_wave_target_holds_itself_out(pf):
    from parascape import search
    for target in ("lopit_pf_location", "proteome_blood_log2", "hsp90_dependent", "rna_dependent",
                   "mrna_decay_rate_4tu", "transcription_rate_4tu", "field_pnps_adj",
                   "dnds_laverania", "resistance_target_compounds",
                   "committed_vs_asexual_log2fc"):
        assert target in search.excluded_for(pf, target), target


# --------------------------------------------------------------------------- parasite density
@pytest.fixture(scope="module")
def density():
    """The derived deposit table as shipped: GT1 accessions, before the identity layer."""
    return D._read(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "crispr_parasite_density")


def test_the_density_screen_reproduces_the_papers_numbers(density):
    """Giuliano et al., Cell 2026: the arms agree at r = 0.995, 31 density-inhibited mutants, 12 of
    them four-fold at adjusted p < 1e-4. All three are recomputed from the shipped table."""
    d = density.set_index("gene_id")
    arms = d[["fit_density_low", "fit_density_high"]].dropna()
    assert round(float(np.corrcoef(arms.iloc[:, 0], arms.iloc[:, 1])[0, 1]), 3) == 0.995
    assert int(d["fit_density_dim"].sum()) == 31
    significant = (d["fit_density_dependence_log10padj"] > -np.log10(0.05)) & \
        (d["fit_density_dependence"] < 0)
    assert int(significant.sum()) == 32 and int(d.loc[significant, "fit_density_dim"].sum()) == 31
    confident = (d["fit_density_dependence"] <= -2) & (d["fit_density_dependence_log10padj"] > 4)
    assert int(confident.sum()) == 12 and d.loc[confident, "fit_density_dim"].eq(1).all()


def test_nad_synthesis_is_what_high_density_needs(density):
    """The paper's coherent signature: NMNAT and NAD synthetase are the two most density-dependent
    genes; NAPRT trends the same way on a single clone and so has no p and no call."""
    d = density.set_index("gene_id")
    top = d["fit_density_dependence"].nsmallest(2).index
    assert set(top) == {"TGGT1_305840", "TGGT1_269800"}              # NMNAT, NAD synthetase
    assert d.loc["TGGT1_202900", "fit_density_dim"] == 1            # TgPRO
    naprt = d.loc["TGGT1_208530"]
    assert naprt["fit_density_dependence"] < -2
    assert np.isnan(naprt["fit_density_dependence_log10padj"]) and naprt["fit_density_dim"] == 0


def test_the_density_arms_are_fibroblast_fitness_and_the_contrast_is_not(tg):
    from scipy import stats

    def rho(a, b):
        d = tg[[a, b]].dropna()
        return stats.spearmanr(d[a], d[b]).correlation
    for arm in ("fit_density_low", "fit_density_high"):
        assert tg[arm].notna().sum() > 7000
        assert rho(arm, "fit_invitro_hff") > 0.6
    assert abs(rho("fit_density_dependence", "fit_invitro_hff")) < 0.2
    product = tg["product"].fillna("")
    ribosomal = (product.str.contains("ribosomal protein", case=False)
                 & ~product.str.contains("mitochondrial|apicoplast|kinase|methyltransferase",
                                         case=False))
    for arm in ("fit_density_low", "fit_density_high"):
        assert tg.loc[ribosomal, arm].median() < tg.loc[~ribosomal, arm].median() - 0.5, arm


def test_the_density_columns_are_held_out_with_what_they_restate(tg):
    """Left out of the fibroblast family, the density slot predicted held-out fibroblast fitness at
    0.72, the best of any slot (instruction 56). The contrast is a different quantity."""
    from parascape import search
    banned = search.excluded_for(tg, "fit_invitro_hff")
    assert {"fit_density_low", "fit_density_high"} <= banned
    assert "fit_density_dependence" not in banned
    own = search.excluded_for(tg, "fit_density_dependence")
    assert {"fit_density_dependence", "fit_density_low", "fit_density_high",
            "fit_density_dependence_log10padj", "fit_density_dim"} <= own


# ---------------------------------------------------------------- item 125: below-floor genes kept with evidence
def _decay_root(tmp_path):
    rng = np.random.default_rng(3)
    cols = [f"cWT_vehicle_REP{i}" for i in (1, 2, 3)] + [f"cWT_ActD_REP{i}" for i in (1, 2, 3)] + \
           [f"other_{i}" for i in range(6)]
    n = 300
    level = np.r_[rng.uniform(20, 2000, n - 40), rng.uniform(1, 9, 40)]   # 40 genes under the floor of 10
    counts = np.round(level[:, None] * rng.lognormal(0, 0.2, (n, len(cols)))) + 1
    d = pd.DataFrame(counts, columns=cols)
    d.insert(0, "Gene_ID", [f"TGME49_{i:06d}" for i in range(n)])
    folder = tmp_path.joinpath(*D.GSE329845[:-1])
    folder.mkdir(parents=True)
    d.to_csv(folder / D.GSE329845[-1], index=False, compression="gzip")
    return str(tmp_path)


def test_decay_keeps_every_gene_with_its_floor_and_the_default_is_unchanged(tmp_path):
    root = _decay_root(tmp_path)
    default = D.mrna_decay_329845(root)
    every = D.mrna_decay_329845(root, all_genes=True)
    assert len(every) == 300 and every["mrna_decay_pass_floor"].sum() == len(default)
    passed = every[every["mrna_decay_pass_floor"]].reset_index(drop=True)
    np.testing.assert_allclose(passed["mrna_log2_remaining_4h_actinomycin"],
                               default["mrna_log2_remaining_4h_actinomycin"], rtol=0, atol=1e-12)
    assert list(passed["gene_id"]) == list(default["gene_id"])
    lower = D.mrna_decay_329845(root, min_vehicle=0)
    assert len(lower) == 300


def test_hff_keeps_every_gene_and_its_passing_rows_match_the_default(tmp_path, monkeypatch):
    rng = np.random.default_rng(4)
    n = 200
    cols = [f"Control_{i}" for i in range(3)] + [f"WTinf_{i}" for i in range(3)] + [f"KO245740_{i}" for i in range(3)]
    level = np.r_[rng.uniform(2, 200, n - 30), rng.uniform(0, 0.9, 30)]
    d = pd.DataFrame(level[:, None] * rng.lognormal(0, 0.3, (n, 9)), columns=cols)
    d.insert(0, "gene_name", [f"G{i}" for i in range(n)])
    d.insert(0, "gene_id", [f"ENSG{i:011d}" for i in range(n)])
    folder = tmp_path.joinpath(*D.HFF[:-1])
    folder.mkdir(parents=True)
    d.to_csv(folder / D.HFF[-1], sep="\t", index=False, compression="gzip")
    monkeypatch.setattr(D, "_index", lambda root, species, symbols=False:
                        {f"ENSG{i:011d}": f"P{i:05d}" for i in range(n)})
    default = D.hff_tg_infection(str(tmp_path)).set_index("host_id")
    every = D.hff_tg_infection(str(tmp_path), all_genes=True).set_index("host_id")
    assert len(every) == n and int(every["hff_tg_infection_pass_floor"].sum()) == len(default)
    passed = every[every["hff_tg_infection_pass_floor"]].reindex(default.index)
    np.testing.assert_allclose(passed["hff_tg_infection_log2fc"], default["hff_tg_infection_log2fc"], atol=1e-12)
    np.testing.assert_allclose(passed["hff_tg_infection_padj"], default["hff_tg_infection_padj"], atol=1e-12)
    assert every.loc[~every["hff_tg_infection_pass_floor"], "hff_tg_infection_padj"].isna().all()


def test_derive_all_writes_the_every_gene_table_beside_the_default(tmp_path):
    root = _decay_root(tmp_path)
    (tmp_path / "parascape" / "data").mkdir(parents=True)
    D.derive_all(root, str(tmp_path), keys={"mrna_decay_gse329845"}, log=lambda *a: None)
    default = pd.read_csv(D.table_path(str(tmp_path), "mrna_decay_gse329845"), sep="\t")
    every = D.all_genes_table(str(tmp_path), "mrna_decay_gse329845")
    assert list(default.columns) == ["gene_id", "mrna_log2_remaining_4h_actinomycin"]
    assert len(every) > len(default) and "mrna_decay_pass_floor" in every
