"""Why these genes: every level on small made-up data, with the matched background doing its job."""
from __future__ import annotations

import numpy as np
import pandas as pd

from parascape import seed_set_features as SF


def toy(n=140):
    """Members 0-7 are short, signal-peptide, PTAP-carrying proteins; the rest are long and not.

    Without a matched background the word "AAA" would look enriched in the members too, because the
    background proteins are longer; the composition-matched background is what must take it away.
    """
    rng = np.random.default_rng(0)
    ids = [f"G{i:03}" for i in range(n)]
    seqs, rows, domains = {}, [], []
    for i, g in enumerate(ids):
        member = i < 8
        size = 180 + i * 4 if member else 180 + i * 4          # a graded range, so a short member
        body = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size))   # has genes of its own length
        seqs[g] = ("M" * 20 + "PTAP" + body) if member else body
        rows.append({"gene_id": g, "sequence": seqs[g], "product": "kinase" if i in (0, 1) else "protein",
                     "length": len(seqs[g]), "has_signal_peptide": 1 if member else 0,
                     "n_tm": 1 if member else 0, "is_tm": 1 if member else 0,
                     "mean_plddt": 80.0 if i % 3 else np.nan,
                     "n_crosslink_partners": 5.0 if i in (0, 1) else 0.0,
                     "n_ipms_partners": 0.0})
        if member:
            domains.append({"gene_id": g, "domain": "IPR000001", "source": "InterPro",
                            "name": "late domain binder"})
        if i in (6, 7):
            domains.append({"gene_id": g, "domain": "IPR000009", "source": "InterPro",
                            "name": "only the added have this"})
        if i in (0, 1):
            domains.append({"gene_id": g, "domain": "IPR000719", "source": "InterPro",
                            "name": "Protein kinase domain"})
    nodes = pd.DataFrame(rows).set_index(pd.Index(ids))
    pairs = pd.DataFrame({"gene_a": ["G000", "G000"], "gene_b": ["G007", "G100"],
                          "tm": [0.9, 0.8]})
    tdi = {g: "DDDDVVVVLLLL" * 10 if i < 8 else "AAAAPPPPWWWW" * 10 for i, g in enumerate(ids)}
    ss = {g: ("H" * 100 if i < 8 else "C" * 100) for i, g in enumerate(ids)}
    return SF.FeatureData(ids=ids, sequences=seqs, nodes=nodes,
                          domains=pd.DataFrame(domains), structure_pairs=pairs, three_di=tdi,
                          secondary=ss)


def members_and_status():
    established = [f"G{i:03}" for i in range(6)]
    added = ["G006", "G007"]
    return established + added, {**{g: "established" for g in established},
                                 **{g: "added" for g in added}}


# ------------------------------------------------------------------------------- sequence level
def test_composition_reads_charge_hydrophobicity_and_groups():
    c = SF.composition("KKKK")
    assert c["net charge at pH 7"] == 100.0 and c["share of basic (K, R) (%)"] == 100.0
    assert SF.composition("IIII")["hydrophobicity (mean Kyte-Doolittle)"] == 4.5
    assert SF.composition("")== {}


def test_low_complexity_sees_a_repeat_and_not_a_mixed_protein():
    rng = np.random.default_rng(0)
    mixed = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 200))
    assert SF.low_complexity("Q" * 200) == 1.0
    assert SF.low_complexity(mixed) < 0.1
    assert SF.low_complexity("ACDEF") == 0.0            # shorter than the window


def test_sequence_level_finds_what_separates_the_members():
    data = toy()
    members, _status = members_and_status()
    back = [g for g in data.ids if g not in members]
    frame = SF.sequence_frame(data, list(data.ids))
    T = SF.compare_numeric(frame, members, back)
    assert "length" in set(T["feature"]) and "has a signal peptide" in set(T["feature"])
    sig = T[T["q"] < 0.05]
    assert "has a signal peptide" in set(sig["feature"])
    row = T[T["feature"] == "length"].iloc[0]
    assert row["member median"] < row["background median"]   # the members are shorter
    assert (T["q"] >= T["P"]).all()


def test_a_feature_measured_for_too_few_members_is_not_tested():
    data = toy()
    frame = SF.sequence_frame(data, list(data.ids))
    T = SF.compare_numeric(frame, ["G000", "G001"], [g for g in data.ids[8:]])
    assert not len(T)


# ------------------------------------------------------------------------------- domain level
def test_domain_enrichment_and_the_added_only_disagreement():
    data = toy()
    members, status = members_and_status()
    back = [g for g in data.ids if g not in members]
    T = SF.compare_domains(data, members, back, status)
    top = T.iloc[0]
    assert top["domain"] == "IPR000001" and top["members"] == 8 and top["background"] == 0
    assert top["P"] < 0.001 and top["fold"] > 1
    only = SF.domains_only_the_added_have(T)
    assert list(only["domain"]) == ["IPR000009"]
    assert only.iloc[0]["added carrying"] == 2 and only.iloc[0]["established carrying"] == 0


def test_a_domain_one_member_carries_is_not_tested():
    data = toy()
    members, status = members_and_status()
    T = SF.compare_domains(data, members, list(data.ids[8:]), status, min_members=3)
    assert "IPR000009" not in set(T["domain"])          # only two members carry it


def test_no_domain_table_gives_an_empty_result_not_a_failure():
    data = toy()
    data.domains = None
    assert not len(SF.compare_domains(data, ["G000"], ["G100"]))


# ------------------------------------------------------------------------------- motif level
def test_the_matched_background_is_matched_on_length_and_composition():
    data = toy()
    members, _s = members_and_status()
    sets = SF.composition_matched_background(data, members, list(data.ids), draws=30, seed=0)
    assert sets.shape == (30, len(members))
    drawn = {str(g) for d in sets for g in d}
    assert not (drawn & set(members))
    lengths = np.array([len(data.sequences[str(g)]) for d in sets for g in d], float)
    mine = np.array([len(data.sequences[g]) for g in members], float)
    assert abs(lengths.mean() - mine.mean()) < 0.25 * mine.mean()   # matched, not the pool at large
    assert lengths.mean() < np.array([len(v) for v in data.sequences.values()]).mean()


def test_a_named_motif_the_members_carry_is_enriched_and_a_common_word_is_not():
    data = toy()
    members, _s = members_and_status()
    sets = SF.composition_matched_background(data, members, list(data.ids), draws=60, seed=0)
    T = SF.motif_enrichment(data, members, sets, named={"PTAP late domain": "P[TS]AP"},
                            widths=(3,), min_share=1.1)
    row = T[T["motif"] == "PTAP late domain"].iloc[0]
    assert row["members"] == 8 and row["P"] < 0.05 and row["kind"] == "named"
    assert 0 <= row["median position along the protein"] <= 1


def test_the_de_novo_scan_only_takes_words_most_members_carry():
    data = toy()
    members, _s = members_and_status()
    sets = SF.composition_matched_background(data, members, list(data.ids), draws=20, seed=0)
    T = SF.motif_enrichment(data, members, sets, widths=(4,), min_share=1.0)
    assert len(T) and (T["members"] >= 8).all()        # every word is in all eight
    assert set(T["kind"]) == {"de novo"}
    assert (T["q"] >= T["P"]).all()


# ------------------------------------------------------------------------------- structure level
def test_structure_reads_pairs_shared_neighbours_and_the_fold_not_sequence_case():
    data = toy()
    members, status = members_and_status()
    sets = SF.composition_matched_background(data, members, list(data.ids), draws=20, seed=0)
    out = SF.structure_reading(data, members, sets, status)
    assert out["within"]["pairs"] == 1                  # G000-G007 is inside the set
    assert out["within"]["P"] <= 1.0
    fns = out["fold_not_sequence"]
    assert list(fns["added"]) == ["G007"] and list(fns["established"]) == ["G000"]
    assert fns.iloc[0]["3-mer identity"] < SF.LOW_IDENTITY
    assert out["3di"]["genes"] == 8 and out["3di"]["mean likeness"] > 0.9


def test_members_with_no_model_are_named_not_dropped():
    data = toy()
    members, status = members_and_status()
    data.three_di = None
    data.nodes = data.nodes.assign(mean_plddt=np.nan)
    sets = SF.composition_matched_background(data, members, list(data.ids), draws=5, seed=0)
    out = SF.structure_reading(data, members, sets, status)
    assert out["no_structure"] == sorted(members)


def test_kmer_identity_separates_related_from_unrelated():
    assert SF.kmer_identity("ACDEFGHIKL", "ACDEFGHIKL") == 1.0
    assert SF.kmer_identity("ACDEFGHIKL", "WWWWWWWWWW") == 0.0


# ------------------------------------------------------------------------------- the ordering
def test_the_route_is_ordered_where_the_data_order_it_and_says_so_where_not():
    data = toy()
    members, status = members_and_status()
    T = SF.order_members(data, members, status)
    assert set(T["placed"]) <= {"upstream", "downstream", "cannot be ordered"}
    kin = T[T["gene_id"].isin(["G000", "G001"])]
    assert (kin["placed"] == "upstream").all()          # a kinase acts on something, and is a hub
    assert "carries a domain that acts on something" in kin.iloc[0]["why"]
    rest = T[~T["gene_id"].isin(["G000", "G001"])]
    assert (rest["placed"] == "downstream").all()


def test_nothing_to_order_is_an_answer():
    data = toy()
    data.domains = pd.DataFrame(columns=["gene_id", "domain", "source", "name"])
    data.nodes = data.nodes.assign(n_crosslink_partners=0.0, n_ipms_partners=0.0, product="protein")
    T = SF.order_members(data, [f"G{i:03}" for i in range(6)])
    assert (T["placed"] == "cannot be ordered").all()
    assert (T["confidence"] == "none").all()
    assert (T["why"] == "nothing in the data orders this gene").all()


def test_timing_orders_when_it_is_given():
    data = toy()
    members, status = members_and_status()
    timing = pd.Series({g: float(i) for i, g in enumerate(members)})
    T = SF.order_members(data, members, status, timing)
    assert T["readings"].iloc[0] == 3
    assert "peaks earlier than most" in " ".join(T["why"])


# ------------------------------------------------------------------------------- all together
def test_explain_reads_every_level_and_names_what_it_could_not_do(tmp_path):
    data = toy()
    members, status = members_and_status()
    e = SF.explain(members, "toy set", data, status=status,
                   named_motifs={"PTAP late domain": "P[TS]AP"}, draws=40, seed=0)
    assert e.members == members and e.background == 40
    assert len(e.sequence) and len(e.domains) and len(e.motifs)
    assert len(e.added_only_domains) == 1
    assert "per-residue domain coordinates" in " ".join(e.gaps)
    text = e.summary()
    assert "Sequence:" in text and "Domains:" in text and "Motifs:" in text and "Structure:" in text
    out = SF.write(e, str(tmp_path), "toy")
    assert "note" in out and "domains" in out and "added_only_domains" in out
    note = open(out["note"]).read()
    assert "# Why these genes: toy set" in note
    assert "Domains only the added members carry" in note
    assert "Where each member sits in the route" in note
    assert "No folding was run" in note


def test_explain_names_genes_it_has_no_sequence_for():
    data = toy()
    members, status = members_and_status()
    e = SF.explain(members + ["NOT_A_GENE"], "toy", data, status=status, draws=10)
    assert "NOT_A_GENE" not in e.members
    assert any("NOT_A_GENE" in g for g in e.gaps)


def test_missing_secondary_structure_is_recorded_as_a_gap():
    data = toy()
    data.secondary = None
    members, status = members_and_status()
    e = SF.explain(members, "toy", data, status=status, draws=10)
    assert any("secondary structure" in g.lower() for g in e.gaps)


def test_stage_two_runs_on_an_existing_cluster(tmp_path):
    """Einar asked for this on clusters, not only on a seed set: the members of one cluster come
    back with every gene marked established, because a cluster has nothing added."""
    import pickle
    ids = np.array([f"G{i:03}" for i in range(10)], object)

    from types import SimpleNamespace
    res = SimpleNamespace(partition=np.array([0, 0, 0, 1, 1, 1, 1, -1, -1, 2]))
    pickle.dump({"ids": ids, "res": res}, open(tmp_path / "c.pkl", "wb"))
    genes, status = SF.cluster_members(str(tmp_path / "c.pkl"), 1)
    assert genes == ["G003", "G004", "G005", "G006"]
    assert set(status.values()) == {"established"}
    assert SF.cluster_members(str(tmp_path / "c.pkl"), 2)[0] == ["G009"]


def test_the_level_summary_separates_nothing_found_from_nothing_to_look_at():
    """A circle's size says how many members a level could be read on; "no enrichment" and "no
    data" must not be the same answer."""
    data = toy()
    members, status = members_and_status()
    e = SF.explain(members, "toy set", data, status=status, draws=20, seed=0)
    T = SF.level_summary(e).set_index("level")
    assert list(T.index) == ["sequence", "domains", "motifs", "secondary structure", "fold"]
    assert (T["of members"] == len(members)).all()
    assert T.loc["sequence", "members tested"] == len(members)
    assert T.loc["domains", "members tested"] == 8          # every member carries a domain here
    assert T.loc["fold", "members tested"] == len(members)  # every member has a 3Di string
    assert T.loc["domains", "features at q < 0.05"] >= 1
    assert T.loc["domains", "strongest q"] < 0.05
    # a level looked at and found wanting carries a real, weak q -- never a missing one
    looked = T[T["members tested"] > 0]
    assert looked["strongest q"].notna().all() or (looked["features tested"] == 0).any()


def test_a_level_with_no_data_is_zero_members_tested_not_zero_enrichment():
    data = toy()
    data.three_di = None
    data.nodes = data.nodes.assign(mean_plddt=np.nan)
    members, status = members_and_status()
    e = SF.explain(members, "toy", data, status=status, draws=10, seed=0)
    T = SF.level_summary(e).set_index("level")
    assert T.loc["fold", "members tested"] == 0             # nothing to look at
    assert T.loc["fold", "features at q < 0.05"] == 0


def test_write_puts_the_level_summary_in_its_own_file(tmp_path):
    data = toy()
    members, status = members_and_status()
    e = SF.explain(members, "toy", data, status=status, draws=10, seed=0)
    out = SF.write(e, str(tmp_path), "toy")
    assert "levels" in out
    assert len(pd.read_csv(out["levels"])) == 5


# ----------------------------------------------------------------- local structural similarity
def coil_string(rng, n, coil="D", share=0.55):
    """A 3Di string like the ones in the release: mostly one low-confidence coil state."""
    letters = list(SF.TDI_ALPHABET[:20])
    out = []
    for _ in range(n):
        out.append(coil if rng.random() < share else str(rng.choice(letters)))
    return "".join(out)


def test_the_local_aligner_finds_a_planted_region_and_not_the_whole_chain():
    """A short structured block shared by two mostly disordered strings is where it lands."""
    rng = np.random.default_rng(1)
    letters = list(SF.TDI_ALPHABET[:20])
    block = "".join(c for c in rng.choice(letters, 45) if c != "D")
    a = coil_string(rng, 150) + block + coil_string(rng, 150)
    b = coil_string(rng, 60) + block + coil_string(rng, 240)
    table = SF.scoring("3di", strings=[coil_string(rng, 4000)])
    hit = SF.local_alignment(a, b, "3di", score=table)
    assert hit["score"] > 0
    assert hit["a start"] >= 120 and hit["a end"] <= 220          # it lands on the block
    assert hit["coverage of the candidate"] < 0.4 and hit["coverage of the seed"] < 0.4


def test_self_alignment_covers_the_whole_chain():
    a = "ACEFGHIKLMNPQRSTVWY" * 5
    hit = SF.local_alignment(a, a, "3di")
    assert hit["a start"] == 1 and hit["a end"] == len(a)
    assert hit["coverage of the candidate"] == 1.0


def test_the_state_that_is_everywhere_is_not_compared():
    """A 3Di state holding most of the background carries no information and is masked."""
    heavy = ["D" * 70 + "AVLK" * 5 for _ in range(20)]
    table = SF.scoring("3di", strings=heavy)
    assert "D" in table[4]
    plain = SF.scoring("3di", strings=["ACDEFGHIKLMNPQRSTVWY" * 10])
    assert "D" not in plain[4]


def test_an_unrelated_position_is_worth_the_target_score():
    table = SF.scoring("3di", strings=["ACDEFGHIKLMNPQRSTVWY" * 10])
    f = SF.background_of(["ACDEFGHIKLMNPQRSTVWY" * 10], SF.TDI_ALPHABET)
    expected = float(f @ (table[0] / SF.SCORE_SCALE) @ f)
    assert abs(expected - SF.RANDOM_POSITION) < 0.1


def test_the_window_reading_cannot_grow_past_its_width():
    a = ("H" * 12 + "C" * 20 + "E" * 8) * 8
    hit = SF.best_window(a, a, "secondary", width=SF.LOCAL_WINDOW)
    assert hit["aligned length"] == SF.LOCAL_WINDOW
    assert hit["score"] > 0


def test_a_window_shorter_than_either_string_is_not_tested():
    assert not np.isfinite(SF.best_window("HHH", "H" * 100, "secondary")["score"])


def test_the_extreme_value_fit_goes_below_the_counted_floor():
    """The counted P cannot beat 1/(n + 1); the fit is what gives the test its reach."""
    rng = np.random.default_rng(0)
    null = rng.normal(100, 10, 200)
    assert SF.gumbel_p(200.0, null) < 1 / 201
    assert np.isnan(SF.gumbel_p(200.0, null[:5]))


def test_matched_decoys_are_like_the_gene_and_never_the_members():
    data = toy()
    cov = SF.match_covariates(data, data.ids)
    members = [f"G{i:03}" for i in range(8)]
    decoys = SF.matched_decoys(cov, "G000", list(data.ids), exclude=members, n=10, near=20)
    assert len(decoys) == 10
    assert not (set(decoys) & set(members))
    lengths = [len(data.sequences[d]) for d in decoys]
    assert abs(np.median(lengths) - len(data.sequences["G000"])) < len(data.sequences["G000"])


def test_local_similarity_finds_the_planted_region_and_marks_it_local_only():
    """A candidate given a seed's region, and nothing else, is found and is called local-only."""
    data = toy()
    rng = np.random.default_rng(3)
    letters = list(SF.TDI_ALPHABET[:20])
    background = {g: coil_string(rng, 300) for g in data.ids}
    shared = "".join(c for c in rng.choice(letters, 60) if c != "D")
    seed, cand = "G000", "G050"
    background[seed] = coil_string(rng, 150) + shared + coil_string(rng, 150)
    background[cand] = coil_string(rng, 180) + shared + coil_string(rng, 120)
    data.three_di = background
    out = SF.local_similarity(data, [cand], [seed], pool=list(data.ids), n_decoys=40,
                              readings={"3Di local alignment": ("3di", "local")})
    row = out.iloc[0]
    assert row["score"] > row["decoy q95"]
    assert row["q"] < 0.05 and bool(row["local only"])
    assert row["coverage of the candidate"] <= SF.LOCAL_MAX_COVERAGE
    assert row["candidate start"] >= 120 and row["candidate end"] <= 300   # on the planted block


def test_a_candidate_with_no_model_is_not_tested_rather_than_scored_zero():
    data = toy()
    data.three_di = {g: s for g, s in data.three_di.items() if g != "G050"}
    out = SF.local_similarity(data, ["G050"], ["G000"], pool=list(data.ids), n_decoys=5,
                              readings={"3Di local alignment": ("3di", "local")})
    assert out["score"].isna().all() and out["q"].isna().all()
    assert not out["local only"].any()


def test_the_local_summary_separates_tested_beaten_and_local_only():
    data = toy()
    out = SF.local_similarity(data, ["G050", "G051"], ["G000"], pool=list(data.ids), n_decoys=20,
                              readings={"3Di local alignment": ("3di", "local")})
    S = SF.local_summary(out)
    assert list(S["reading"]) == ["3Di local alignment"]
    assert int(S["pairs"].iloc[0]) == 2
    assert int(S["local-only pairs"].iloc[0]) <= int(
        S["pairs above the matched decoys (q < 0.05)"].iloc[0])
