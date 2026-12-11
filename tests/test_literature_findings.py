"""The literature findings (free Affinage run, 2026-11-24): what ships and how it is used."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from parascape import datasets, literature_findings as L  # noqa: E402


def test_the_shipped_tables_load_and_match_the_registry():
    t = L.labels(log=lambda *_: None)
    assert len(t) > 500 and t.index.is_unique
    assert tuple(t.columns) == L.COLUMNS + L.CONTEXT_COLUMNS == datasets.get("literature_affinage").columns
    assert t.index.str.startswith("TGME49_").all()


def test_the_plasmodium_arm_ships_the_same_columns_for_its_own_genes():
    """The second arm (2026-12-10): one implementation, two folders, the same columns."""
    t = L.labels(log=lambda *_: None, organism="Pf")
    assert len(t) > 500 and t.index.is_unique
    assert tuple(t.columns) == L.COLUMNS + L.CONTEXT_COLUMNS == datasets.get("literature_affinage_pf").columns
    assert t.index.str.startswith("PF3D7_").all()
    # The two arms are separate tables and must stay so: the compartment vocabularies are different maps.
    assert not set(t.index) & set(L.labels(log=lambda *_: None).index)


def test_every_finding_carries_the_context_it_was_measured_in():
    """Item 134: a label without its species, strain and stage quietly claims to hold everywhere."""
    for organism in ("Tg", "Pf"):
        f = L.findings(organism=organism)
        for field in ("species", "strain", "stage", "evidence_type"):
            assert f[field].astype(str).str.strip().ne("").all(), (organism, field)
        assert set(f.evidence_type) <= {"direct", "orthology", "unspecified"}
    # Item 134, 2026-12-11: the strain comes from the paper's deposits or Methods (or its abstract), and
    # every value says where it came from; a strain with no source is never written.
    for organism in ("Tg", "Pf"):
        f = L.findings(organism=organism)
        named = f[f.strain != "unspecified"]
        assert len(named) > 0.3 * len(f), organism
        assert named.strain_source.ne("unspecified").all() and named.strain_rule.ne("unspecified").all()
        assert (f[f.strain == "unspecified"].strain_source == "unspecified").all()
    # Toxoplasma: only the reference strain is direct; another strain is orthology; no strain, unspecified.
    tg = L.findings(organism="Tg")
    assert (tg[tg.evidence_type == "direct"].strain == "ME49").all()
    assert (tg[tg.strain == "unspecified"].evidence_type == "unspecified").all()
    assert (tg[tg.strain.isin(["RH", "PRU", "VEG", "GT1"])].evidence_type == "orthology").all()
    # Every strain separate (Einar, 2026-12-11): only 3D7 is direct on the falciparum arm.
    pf = L.findings(organism="Pf")
    # (a falciparum sequence carried in another species, or a finding the abstract gives for two species,
    # keeps the species rule.)
    direct = pf[pf.evidence_type == "direct"]
    assert (direct.strain.eq("3D7") | direct.species.str.contains("expressing|;")).all()
    assert (pf[pf.strain.isin(["NF54", "Dd2", "HB3"])].evidence_type == "orthology").all()
    assert (pf[pf.species == "P. berghei"].evidence_type == "orthology").all()


def test_a_label_rests_on_the_direct_findings_when_the_gene_has_any():
    """An orthologue measurement is a claim about the orthologue, so it never outvotes a direct one."""
    for organism in ("Tg", "Pf"):
        t = L.labels(log=lambda *_: None, organism=organism)
        assert ((t.lit_evidence_type == "direct") == (t.lit_n_direct > 0)).all(), organism
        transferred = t[t.lit_evidence_type == "orthology"]
        assert (transferred.lit_n_direct == 0).all() and (transferred.lit_n_orthology > 0).all()


def test_contexts_are_kept_apart_rather_than_merged():
    c = L.contexts(organism="Pf")
    assert len(c) > len(L.labels(log=lambda *_: None, organism="Pf"))
    assert not c.duplicated(["gene_id", "species", "strain", "stage"]).any()
    # A gene whose contexts disagree keeps both answers; this is the case item 134 exists for.
    placed = c[c.lit_compartment.ne("")]
    assert placed.groupby("gene_id").lit_compartment.nunique().max() > 1


def test_findings_read_from_one_shared_abstract_are_one_finding_with_two_papers():
    """Two PubMed records can carry the same abstract; counting both would inflate the evidence."""
    f = L.findings(organism="Pf")
    for first, second in (("41256475", "41309594"), ("41415367", "42144948")):
        rows = f[f.pmids.str.contains(first) | f.pmids.str.contains(second)]
        assert len(rows) and rows.pmids.eq(f"{first};{second}").all()
        assert rows.pmid.nunique() == 1


def test_labels_rest_only_on_established_findings_whose_protein_the_abstract_names():
    f = L.findings()
    used = f[(f.status == "established") & f.named_in_abstract]
    t = L.labels(log=lambda *_: None)
    with_place = t.index[t.lit_compartment != ""]
    placed = set(used[(used.compartment != "") & (used.method_tier <= 2)].gene_id)
    assert set(with_place) <= placed
    host = set(t.index[t.lit_host_facing])
    assert host <= set(used[used.kind == "host_facing"].gene_id)


def test_every_finding_cites_a_paper_and_partner_ids_are_genes():
    f = L.findings()
    assert f.pmid.str.fullmatch(r"\d+").all()
    assert f.source_group.eq(L.SOURCE_GROUP).all()
    p = L.pairs()
    assert (p.a < p.b).all() and p.a.str.startswith("TGME49_").all() and p.b.str.startswith("TGME49_").all()


def test_resolve_maps_old_ids_and_keeps_one_row_per_gene():
    t = L.labels(log=lambda *_: None, resolve=lambda g: "TGME49_000000" if g.endswith("0") else g)
    assert t.index.is_unique


def test_a_missing_table_leaves_the_columns_out(tmp_path):
    assert L.labels(log=lambda *_: None, root=str(tmp_path)).empty
    assert L.findings(root=str(tmp_path)).empty


def test_each_label_carries_both_axes_of_confidence():
    """Method tier (how strong the experiment) and papers (how much evidence), per label (Affinage)."""
    t = pd.read_parquet(os.path.join(L.HERE, "literature_gene_labels.parquet"))
    placed = t[t["lit_compartment"] != ""]
    assert placed["lit_compartment_tier"].isin([1, 2]).all(), "a place rests on imaging or stronger"
    assert (placed["lit_compartment_papers"] >= 1).all()
    hf = t[t["lit_host_facing"]]
    assert hf["lit_host_facing_tier"].notna().all() and (hf["lit_host_facing_papers"] >= 1).all()


def test_a_transferred_label_records_the_species_it_came_from_and_how_far_that_is():
    """Einar, 2026-12-10: "the closer the species is the more weight the orthology has"."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "stage3_tables", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                      "scripts", "literature_affinage", "stage3_tables.py"))
    S3 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(S3)
    # The order itself: own subgenus, other primate parasites, rodent parasites, outside the genus.
    assert S3.distance_class("P. reichenowi", "pf") == S3.SUBGENUS
    assert S3.distance_class("P. vivax", "pf") == S3.PRIMATE
    assert S3.distance_class("P. berghei", "pf") == S3.RODENT
    assert S3.distance_class("T. gondii", "pf") == S3.OUTSIDE
    assert S3.distance_class("P. falciparum", "pf") == S3.SAME
    # A species nobody classed is the most cautious case, never the most favourable one.
    assert S3.distance_class("some unnamed parasite", "pf") == S3.UNKNOWN_DISTANCE
    weights = [S3.ORTHOLOGY_WEIGHT[c] for c in (S3.SAME, S3.SUBGENUS, S3.PRIMATE, S3.RODENT, S3.OUTSIDE)]
    assert weights == sorted(weights, reverse=True) and weights[0] == 1.0

    f = L.findings(organism="Pf")
    assert (f[f.evidence_type == "direct"].orthology_weight == 1).all()
    assert (f[f.evidence_type == "orthology"].orthology_weight < 1).all()
    # A falciparum sequence carried in a rodent parasite is a measurement of the falciparum protein.
    transgenic = f[f.species.str.contains("expressing P. falciparum")]
    assert len(transgenic) and (transgenic.evidence_type == "direct").all()


def test_toxoplasma_strains_are_ranked_by_lineage_and_closer_than_any_other_species():
    """Einar, 2026-12-11: cross-strain is orthology, but strains of the same species rank closest."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "stage3_tables", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                      "scripts", "literature_affinage", "stage3_tables.py"))
    S3 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(S3)
    assert S3.strain_class(["ME49"]) == S3.SAME_STRAIN
    assert S3.strain_class(["PRU"]) == S3.SAME_LINEAGE
    assert S3.strain_class(["RH"]) == S3.OTHER_LINEAGE
    assert S3.strain_class(["VEG"]) == S3.OTHER_LINEAGE
    # A set takes its farthest member, and no strain is the cautious class.
    assert S3.strain_class(["ME49", "RH"]) == S3.OTHER_LINEAGE
    assert S3.strain_class([]) == S3.STRAIN_UNKNOWN
    w = S3.ORTHOLOGY_WEIGHT
    assert w[S3.SAME_STRAIN] > w[S3.SAME_LINEAGE] > w[S3.OTHER_LINEAGE] > w[S3.SUBGENUS]
    # The falciparum lines: 3D7 the reference, NF54 its parent, then every other line.
    assert S3.pf_strain_class(["3D7"]) == S3.PF_SAME_STRAIN
    assert S3.pf_strain_class(["NF54"]) == S3.PF_PARENT
    assert S3.pf_strain_class(["3D7", "Dd2"]) == S3.PF_OTHER_LINE
    assert w[S3.PF_SAME_STRAIN] > w[S3.PF_PARENT] > w[S3.PF_OTHER_LINE] > w[S3.SUBGENUS]


def test_the_context_patterns_skip_search_databases_and_keep_derivatives():
    """A proteomics deposit searches "ME49" whatever it grew; RHΔku80 is RH."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "stage4_context_extract", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                               "scripts", "literature_affinage", "stage4_context_extract.py"))
    X = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(X)
    names = lambda text, org="toxo": [n for n, _, _ in X.strain_mentions(text, org)]  # noqa: E731
    assert names("RHΔku80 parasites were grown in HFF") == ["RH"]
    assert names("PruΔku80Δhxgprt tachyzoites") == ["PRU"]
    assert names("searched against the ToxoDB ME49 protein database") == []
    assert names("against the T. gondii GT1 genome (release 68)") == []
    assert names("TGME49_227280") == []
    # Short names need the parasite in view; Plasmodium names are not read in Toxoplasma text.
    assert names("the CTG codon") == [] and names("type III CTG strain") == ["CTG"]
    assert names("PfRH5 binds basigin") == []
    assert names("3D7 and Dd2 parasites", "pf") == ["3D7", "Dd2"]
    assert names("P. berghei ANKA", "pf") == ["ANKA"]


def test_the_weight_is_recorded_and_applied_nowhere():
    """It is a record, not a default: the benchmark decides what a transferred label is worth."""
    import subprocess
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    hits = subprocess.run(["git", "grep", "-l", "lit_orthology_weight", "--", "parascape/*.py"],
                          cwd=root, capture_output=True, text=True).stdout.split()
    # The loader that ships the column and the registry that declares it, and no consumer: nothing
    # multiplies a score, a vote or a probability by it until the benchmark says what it is worth.
    assert sorted(hits) == ["parascape/datasets.py", "parascape/literature_findings.py"], hits
