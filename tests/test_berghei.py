"""The *P. berghei* arm (ledger 138): the orthologue bridge, the PlasmoGEM labels, the comparison."""
from __future__ import annotations

import gzip

import numpy as np
import pandas as pd

from parascape import berghei as B
from parascape import computational_validation as CV
from parascape import literature_findings as LF
from parascape import organisms
from parascape import plasmogem_labels as PG

GROUPS = ["OG6_1: pber|PBANKA_000100 tgon|TGME49_200100 pfal|PF3D7_0100100",
          "OG6_2: pber|PBANKA_000200 pber|PBANKA_000300 tgon|TGME49_200200",
          "OG6_3: tgon|TGME49_200300 pfal|PF3D7_0100300",
          "OG6_4: pber|PBANKA_000400 pyoe|PY17X_000400"]


def _groups_file(tmp_path, gzipped: bool = False):
    path = tmp_path / ("groups.txt.gz" if gzipped else "groups.txt")
    text = "\n".join(GROUPS) + "\n"
    if gzipped:
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path.write_text(text)
    return str(path)


def _nodes():
    return pd.DataFrame({"gene_id": ["TGME49_200100", "TGME49_200200", "TGME49_200300"],
                         "orthogroup": ["OG6_1", "OG6_2", "OG6_3"]})


def test_orthogroups_read_one_species_and_can_be_held_to_its_id_form(tmp_path):
    g = B.orthogroups(_groups_file(tmp_path), "pber", prefix="PBANKA_")
    assert set(g["gene_id"]) == {"PBANKA_000100", "PBANKA_000200", "PBANKA_000300", "PBANKA_000400"}
    assert B.orthogroups(_groups_file(tmp_path, gzipped=True), "pber", prefix="PBANKA_").equals(g)
    assert list(B.orthogroups(_groups_file(tmp_path), "pyoe")["gene_id"]) == ["PY17X_000400"]


def test_bridge_marks_one_to_one_and_records_the_item_134_class(tmp_path):
    b = B.bridge(_groups_file(tmp_path), _nodes(), "Tg")
    one = b[b["one_to_one"]]
    assert list(one["pb"]) == ["PBANKA_000100"] and list(one["gene_id"]) == ["TGME49_200100"]
    # two berghei paralogues in OG6_2: a pair, but not one-to-one, and its weight is divided
    many = b[~b["one_to_one"]]
    assert set(many["pb"]) == {"PBANKA_000200", "PBANKA_000300"}
    assert np.allclose(many["weight"], 0.2 / 2) and np.allclose(one["weight"], 0.2)
    assert set(b["distance_class"]) == {"outside Plasmodium"}
    # the falciparum side crosses a shorter distance, and says so
    assert B.DISTANCE["Pf"] == ("rodent-infecting Plasmodium", 0.4)
    pf = B.bridge(_groups_file(tmp_path), pd.DataFrame({"gene_id": ["PF3D7_0100100"], "orthogroup": ["OG6_1"]}), "Pf")
    assert np.allclose(pf["weight"], 0.4) and set(pf["distance_class"]) == {"rodent-infecting Plasmodium"}


def test_literature_arms_include_the_rodent_folder():
    assert organisms.BERGHEI in LF.ROOTS and LF.ROOTS[organisms.BERGHEI].endswith("literature_affinage_pb")


def test_the_rodent_stage_places_join_the_shared_vocabulary():
    assert CV.same_place("sporozoite surface", "PM - integral")
    assert CV.same_place("hepatocyte PVM (liver-stage PVM)", "dense granules")
    assert CV.same_place("hepatocyte cytosol", "host cytosol")
    assert CV.same_place("subpellicular microtubules", "tubulin cytoskeleton")
    # an organelle of the ookinete alone agrees with itself and with nothing else
    assert CV.same_place("crystalloid", "micropyle or crystalloid of the ookinete")
    assert not CV.same_place("crystalloid", "apicoplast")


# ------------------------------------------------------------------------------- PlasmoGEM labels
def _deposit():
    return pd.DataFrame({"gene_id": ["PBANKA_000100", "PBANKA_000200", "PBANKA_000300", "PBANKA_000400"],
                         "pgem_blood_value": ["0.1", "0.7", "1.0", "0.5"],
                         "pgem_blood_sd": ["0.02", "0.05", "0.03", "0.04"],
                         "pgem_blood_call": ["Essential", "Slow", "Dispensable", "Insufficient data"],
                         "pgem_liver_value": ["-3.0", None, "0.1", None],
                         "pgem_liver_sd": ["0.3", None, "0.2", None],
                         "pgem_liver_call": ["Reduced", None, "Not reduced", "No power"]})


def test_the_three_classes_and_what_is_left_unlabelled():
    native = PG.long_native(_deposit())
    blood = native[native["step"].eq("blood")].set_index("gene_id")
    assert blood.at["PBANKA_000100", "phenotype"] == PG.ESSENTIAL
    assert blood.at["PBANKA_000200", "phenotype"] == PG.SLOW
    assert blood.at["PBANKA_000300", "phenotype"] == PG.DISPENSABLE
    # the screen declining to answer is kept as a row with no class, never as "dispensable"
    assert pd.isna(blood.at["PBANKA_000400", "phenotype"])
    assert blood.at["PBANKA_000400", "call"] == "Insufficient data"
    liver = native[native["step"].eq("liver")].set_index("gene_id")
    assert liver.at["PBANKA_000100", "phenotype"] == PG.ESSENTIAL      # "Reduced" at a later step
    assert liver.at["PBANKA_000300", "phenotype"] == PG.DISPENSABLE
    assert pd.isna(liver.at["PBANKA_000400", "phenotype"]) and liver.at["PBANKA_000400", "call"] == "No power"
    assert set(native["evidence_type"]) == {"direct"} and set(native["orthology_weight"]) == {1.0}


def test_transfer_uses_one_to_one_orthologues_only_and_keeps_the_source_gene(tmp_path):
    native = PG.long_native(_deposit())
    bridge = B.bridge(_groups_file(tmp_path), _nodes(), "Tg")
    t = PG.transfer(native, bridge, "Tg", *B.DISTANCE["Tg"])
    assert set(t["gene_id"]) == {"TGME49_200100"}                      # the paralogue group transfers nothing
    assert set(t["source_gene_id"]) == {"PBANKA_000100"}
    assert set(t["evidence_type"]) == {"orthology"} and set(t["orthology_weight"]) == {0.2}
    assert set(t["phylo_distance"]) == {"outside Plasmodium"}


def test_labels_are_one_column_per_step_and_never_fill_an_unanswered_screen(tmp_path):
    native = PG.long_native(_deposit())
    path = tmp_path / "labels.parquet"
    native.to_parquet(path, index=False)
    wide = PG.labels("Pb", str(path), log=lambda *_: None)
    assert PG.column("blood") in wide and PG.column("liver") in wide
    assert wide.at["PBANKA_000100", PG.column("blood")] == PG.ESSENTIAL
    assert "PBANKA_000400" not in wide.index                           # nothing but unanswered rows
    assert pd.isna(wide.at["PBANKA_000200", PG.column("liver")])
    assert PG.read(str(tmp_path / "missing.parquet")).empty


def test_every_plasmogem_step_has_a_label_catalogue_entry():
    from parascape import label_catalogue as LC
    for step in PG.STEPS:
        entry = LC.ENTRIES[PG.label_name(step.key)]
        assert entry["evidence"] == LC.COPIED and entry["sources"] == (step.dataset,)


# ------------------------------------------------------------------------------- the comparison
def test_compare_places_scores_against_the_shuffled_labels_of_the_same_genes():
    pairs = pd.DataFrame({"pb": ["p1", "p2", "p3", "p4"],
                          "gene_id": ["t1", "t2", "t3", "t4"], "one_to_one": True, "weight": 0.2})
    pb_places = pd.DataFrame({"gene_id": ["p1", "p2", "p3", "p4"],
                              "place": ["ER 1", "nucleus 1", "apicoplast", "rhoptries"],
                              "contexts": 1, "weight": [1.0, 0.95, 0.9, 0.9]})
    calls = pd.DataFrame({"gene_id": ["t1", "t2", "t3", "t4"], "label": "hyperLOPIT niche",
                          "value": ["ER", "nucleus - chromatin", "apicoplast", "micronemes"],
                          "status": "established"})
    t = B.compare_places(calls, pb_places, pairs, shuffles=50).iloc[0]
    assert t["n"] == 4 and t["right"] == 3 and np.isclose(t["share"], 0.75)
    assert t["shuffled"] < t["share"] and 0 <= t["lo"] <= t["share"] <= t["hi"] <= 1
    assert 0 < t["mean_weight"] <= 1


def test_fitness_concordance_reports_dispersion_and_a_shuffled_baseline():
    pairs = pd.DataFrame({"pb": [f"p{i}" for i in range(8)], "gene_id": [f"t{i}" for i in range(8)],
                          "one_to_one": True, "weight": 0.2})
    plasmogem = pd.DataFrame({"space": "Pb", "gene_id": [f"p{i}" for i in range(8)], "step": "blood",
                              "phenotype": ["essential"] * 4 + ["dispensable"] * 4})
    fitness = pd.DataFrame({"gene_id": [f"t{i}" for i in range(8)],
                            "fit_invitro_hff": [-4.0, -3.5, -3.0, -1.0, 0.1, -0.5, 0.3, -2.5]})
    per_class, conc = B.fitness_concordance(fitness, plasmogem, pairs, shuffles=50)
    assert set(per_class["plasmogem_class"]) == {"essential", "dispensable"}
    assert per_class["sd"].notna().all() and (per_class["q1"] <= per_class["median"]).all()
    row = conc.iloc[0]
    assert row["genes"] == 8 and row["both_required"] == 3 and row["berghei_only"] == 1
    assert row["share"] > row["shuffled"] and row["required_below"] == B.REQUIRED_BELOW
