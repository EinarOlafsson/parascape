"""Functional tests of parascape.pathway_gaps: a step is assigned by an EC number or by a product name and the two
are told apart, a step whose enzyme has no location counts as not yet staffed until a call places it, a candidate
needs the call and a fold and a domain together, the active-site answer never passes silently, and the structural
transfer is scored against shuffled step labels."""
import numpy as np
import pandas as pd

from parascape import pathway_gaps as PG


def _steps():
    """Two tiny pathways: one assigned step, one whose gene has no location, one with no gene at all."""
    rows = [
        dict(pathway="toy", step_order=1, step="first", gene_name="AAA", reaction="a -> b", ec="1.1.1.1",
             compartment="apicoplast", product_pattern="alpha enzyme", domain_pattern="Alpha domain",
             active_site_motif="Y..[ASGV]K", active_site_note="tyrosine-lysine dyad"),
        dict(pathway="toy", step_order=2, step="second", gene_name="BBB", reaction="b -> c", ec="2.2.2.2",
             compartment="apicoplast", product_pattern="beta enzyme", domain_pattern="Beta domain",
             active_site_motif="", active_site_note="no diagnostic motif"),
        dict(pathway="toy", step_order=3, step="third", gene_name="CCC", reaction="c -> d", ec="3.3.3.3",
             compartment="apicoplast", product_pattern="gamma enzyme", domain_pattern="Gamma domain",
             active_site_motif="C..C..C", active_site_note="cluster cysteines"),
    ]
    return pd.DataFrame(rows)


def _nodes():
    return pd.DataFrame([
        dict(gene_id="TG_A", product="alpha enzyme", ec_number="1.1.1.1", interpro_id="IPR1",
             interpro_desc="Alpha domain", pfam_id="PF1", orthogroup="OG1", compartment_best="apicoplast",
             has_signal_peptide=False, n_tm=0),
        dict(gene_id="TG_B", product="beta enzyme, putative", ec_number="N/A", interpro_id="IPR2",
             interpro_desc="Beta domain", pfam_id="PF2", orthogroup="OG2", compartment_best="unassigned",
             has_signal_peptide=False, n_tm=0),
        dict(gene_id="TG_C", product="hypothetical protein", ec_number="N/A", interpro_id="IPR3",
             interpro_desc="Gamma domain", pfam_id="PF3", orthogroup="OG3", compartment_best="unassigned",
             has_signal_peptide=False, n_tm=0),
        dict(gene_id="TG_D", product="hypothetical protein", ec_number="N/A", interpro_id="IPR9",
             interpro_desc="Unrelated domain", pfam_id="PF9", orthogroup="OG4", compartment_best="unassigned",
             has_signal_peptide=False, n_tm=0),
    ])


def _pf_nodes():
    return pd.DataFrame([dict(gene_id="PF_C", product="gamma enzyme", ec_number="3.3.3.3",
                              ec_number_orthology="3.3.3.3", interpro_ids="IPR3")])


def _calls(*genes, label_type="compartment", label_class="apicoplast"):
    return pd.DataFrame([dict(gene_id=g, label_type=label_type, label_class=label_class, score=0.9 - 0.01 * i,
                              estimated_precision=0.85, min_precision_passed=0.8)
                         for i, g in enumerate(genes)])


def test_an_ec_number_and_a_product_name_are_different_assignments():
    T = PG.step_table(_nodes(), _steps())
    assert list(T.assigned) == [True, True, False]
    assert list(T.assigned_by) == ["EC", "product", ""]
    assert T.loc[0, "known_genes"] == "TG_A" and T.loc[1, "known_genes"] == "TG_B"


def test_a_step_whose_enzyme_has_no_location_is_not_staffed_until_a_call_places_it():
    T = PG.step_table(_nodes(), _steps())
    bare = PG.placement(T, _calls("TG_X"), _nodes())
    assert list(bare.placement) == ["in compartment", "unplaced", "missing"]
    with_call = PG.placement(T, _calls("TG_B"), _nodes())
    assert with_call.loc[1, "placement"] == "placed by ParaScape"
    assert with_call.loc[1, "placement_gene"] == "TG_B"


def test_a_call_below_the_precision_floor_does_not_place_a_step():
    low = _calls("TG_B").assign(min_precision_passed=0.75)
    assert PG.placement(PG.step_table(_nodes(), _steps()), low, _nodes()).loc[1, "placement"] == "unplaced"


def test_a_candidate_needs_the_call_the_fold_and_the_domain_together():
    N, P = _nodes(), _pf_nodes()
    pairs = pd.DataFrame([dict(query="TG_C", target="PF_C", tm=0.72, fident=0.21),
                          dict(query="TG_D", target="PF_C", tm=0.80, fident=0.3)])
    pairs = PG.pair_index(pd.concat([pairs, pairs.rename(columns={"query": "target", "target": "query"})]))
    comps = (None, None, {"TG_C": "MCAACAACM", "TG_D": "MMMM"})
    kw = dict(pf_nodes=P, pairs=pairs, compositions=comps, proteins=comps[2], pathways=("toy",))
    T = PG.placement(PG.step_table(N, _steps()), _calls("TG_C", "TG_D"), N)

    both = PG.candidates_for_gaps(_calls("TG_C", "TG_D"), N, table=T, **kw)
    assert list(both.gene_id) == ["TG_C"], "TG_D has the fold but no domain of the family"
    assert both.loc[0, "foldseek_tm"] == 0.72 and both.loc[0, "domain_shared_with_reference"]

    no_call = PG.candidates_for_gaps(_calls("TG_D"), N, table=T, **kw)
    assert no_call.empty, "without a compartment call there is no candidate"

    far = dict(kw, pairs=PG.pair_index(pd.DataFrame([dict(query="TG_C", target="PF_C", tm=0.2, fident=0.1)])))
    assert PG.candidates_for_gaps(_calls("TG_C"), N, table=T, **far).empty, "TM below the same-fold threshold"


def test_the_active_site_answer_is_never_a_silent_pass():
    assert PG.active_site("", "no diagnostic motif", "MYAAGKM") == "not defined"
    assert PG.active_site("Y..[ASGV]K", "dyad", "MYAAGKM") == "present"
    assert PG.active_site("Y..[ASGV]K", "dyad", "MMMMMMM") == "absent"
    assert PG.active_site("Y..[ASGV]K", "dyad", None) == "no sequence"


def test_the_translation_stops_at_the_first_stop_codon():
    assert PG.translate("ATGGCTTGTTAAATGGCT") == "MAC"


def test_a_candidate_the_annotation_already_names_is_not_novel():
    class Ev:
        nodes = {"product": {"TG_C": "gamma enzyme like protein"}}
        interpro_desc = {"TG_C": "Gamma domain"}
        ortholopit = {}

        def __class_getitem__(cls, k):
            return {}
    C = pd.DataFrame([dict(gene_id="TG_C", gene_name="CCC", product_pattern="gamma enzyme", ec="3.3.3.3"),
                      dict(gene_id="TG_D", gene_name="DDD", product_pattern="delta enzyme", ec="4.4.4.4")])
    out = PG.add_novelty(C, evidence=Ev())
    assert not out.loc[0, "novel"] and "gamma" in out.loc[0, "annotation_says"]
    assert out.loc[1, "novel"], "a gene the annotation says nothing about stays novel"
    assert "protein" not in PG.claim_words(C.iloc[0]), "wording too general to count is dropped"


def test_the_structural_transfer_is_scored_against_shuffled_step_labels():
    N = pd.DataFrame([dict(gene_id=f"TG_{i}", product=("alpha enzyme" if i < 5 else "beta enzyme"),
                           ec_number="1.1.1.1" if i < 5 else "2.2.2.2", interpro_id="IPR1",
                           interpro_desc="Alpha domain" if i < 5 else "Beta domain", pfam_id="PF1",
                           orthogroup=f"OG{i}", compartment_best="apicoplast", has_signal_peptide=False, n_tm=0)
                      for i in range(10)])
    rows = []
    for i in range(10):                                   # within-step folds are close, across-step folds are not
        for j in range(10):
            if i != j:
                rows.append(dict(query=f"TG_{i}", target=f"TG_{j}",
                                 tm=0.9 if (i < 5) == (j < 5) else 0.2, fident=0.3))
    V = PG.validate_structural_transfer(N, pairs=PG.pair_index(pd.DataFrame(rows)), pathways=("toy",),
                                       table=_steps(), n_shuffle=50)
    assert V.loc[0, "accuracy"] == 1.0 and V.loc[0, "null_mean"] < 1.0 and V.loc[0, "q"] < 0.1


def test_benjamini_hochberg_keeps_the_order_and_leaves_gaps_alone():
    q = PG.benjamini_hochberg(np.array([0.001, 0.02, np.nan, 0.5]))
    assert np.isnan(q[2]) and q[0] < q[1] < q[3] and (q[~np.isnan(q)] <= 1).all()


def test_two_calls_from_the_same_views_count_as_one():
    calls = pd.DataFrame([
        dict(gene_id="TG_A", label_type="compartment", label_class="Golgi", score=0.95,
             estimated_precision=0.9, min_precision_passed=0.8),
        dict(gene_id="TG_A", label_type="fold class", label_class="f1", score=0.9,
             estimated_precision=0.9, min_precision_passed=0.8),
        dict(gene_id="TG_A", label_type="InterPro domain family", label_class="PF1", score=0.85,
             estimated_precision=0.9, min_precision_passed=0.8),
        dict(gene_id="TG_A", label_type="physical partner", label_class="p1", score=0.84,
             estimated_precision=0.9, min_precision_passed=0.8),
        dict(gene_id="TG_B", label_type="compartment", label_class="Golgi", score=0.95,
             estimated_precision=0.9, min_precision_passed=0.75),
    ])
    removal = {"compartment": {"place"}, "fold class": {"sequence", "3di"},
               "InterPro domain family": {"sequence", "3di"}, "physical partner": {"interaction"}}
    I = PG.label_intersection(calls, removal=removal).set_index("gene_id")
    assert "TG_B" not in I.index, "a call below the precision floor is not counted"
    r = I.loc["TG_A"]
    assert r.n_labels == 4 and r.n_independent == 3, "the two sequence/3Di calls are one piece of evidence"
    assert r.n_kinds == 3 and r.kinds == "location;family;complex"


def test_a_gene_the_papers_already_call_host_facing_is_not_a_new_call():
    class Ev:
        nodes = {"product": {"TG_S": "subtilisin SUB1", "TG_N": "hypothetical protein",
                             "TG_L": "hypothetical protein"}}
        interpro_desc = {}
        ortholopit = {}
        lit_compartment = {"TG_L": "Golgi"}
        lit_host_facing = {"TG_H": True}
    C = pd.DataFrame([dict(gene_id="TG_S", label_class="host-facing", gene_name="", product_pattern=""),
                      dict(gene_id="TG_H", label_class="host-facing", gene_name="", product_pattern=""),
                      dict(gene_id="TG_N", label_class="host-facing", gene_name="", product_pattern=""),
                      dict(gene_id="TG_L", label_class="Golgi", compartment="Golgi", gene_name="",
                           product_pattern="")])
    out = PG.add_novelty(C, evidence=Ev()).set_index("gene_id")
    assert not out.loc["TG_S", "novel"], "a product that already names a secreted family is not new"
    assert not out.loc["TG_H", "novel"], "the literature corpus already says host-facing"
    assert not out.loc["TG_L", "novel"], "the papers already put it in that compartment"
    assert out.loc["TG_N", "novel"], "a gene nothing says anything about stays new"


def _toy_graph():
    """20 genes; 0-7 are the members and sit on each other's neighbour lists, 8 is the candidate."""
    nn = np.array([[(i + 1) % 8, (i + 2) % 8, (i + 3) % 8] for i in range(8)]
                  + [[0, 1, 2]]                                    # 8: three member neighbours
                  + [[10, 11, 12]] * 11)                           # 9-19: nothing to do with the set
    index = {f"g{i}": i for i in range(20)}
    return nn, index


def test_the_support_of_a_candidate_is_measured_against_chance():
    nn, index = _toy_graph()
    r = PG.neighbour_support(nn, index, [f"g{i}" for i in range(8)], "g8", 20)
    assert r["k"] == 3 and r["n_member_neighbours"] == 3 and r["n_members"] == 8
    assert r["expected"] < 1.3 and r["p"] < 0.06
    far = PG.neighbour_support(nn, index, [f"g{i}" for i in range(8)], "g15", 20)
    assert far["n_member_neighbours"] == 0 and far["p"] > 0.5


def test_the_panel_network_draws_every_member_and_every_edge_between_them():
    nn, index = _toy_graph()
    mem, cand, edges = PG.panel_network(nn, index, [f"g{i}" for i in range(8)], ["g8"])
    assert cand == ["g8"] and mem == [f"g{i}" for i in range(8)], "every known member is drawn"
    assert all(a in set(mem + cand) and b in set(mem + cand) for a, b in edges), "no edge leaves the set"
    assert ("g0", "g8") in edges and not any("g15" in e for e in edges)
    assert len(edges) >= 12, "the member core is connected, not a handful of stragglers"


def test_a_link_counts_in_either_direction():
    nn, index = _toy_graph()
    back = PG.reverse_index(nn)
    assert PG.symmetric_neighbours(nn, 0, back) >= {1, 2, 3, 5, 6, 7, 8}, "g8 lists g0, so g0 is linked to g8"
    r = PG.neighbour_support(nn, index, [f"g{i}" for i in range(8)], "g8", 20, back)
    assert r["n_member_neighbours"] == 3


def test_a_set_too_large_to_read_falls_back_to_its_largest_component():
    nn, index = _toy_graph()
    members = [f"g{i}" for i in range(8)] + ["g15", "g16"]          # the last two touch nothing in the set
    mem, _c, _e = PG.panel_network(nn, index, members, ["g8"], largest_component=5)
    assert set(mem) == {f"g{i}" for i in range(8)} and "g15" not in mem


def test_the_layout_is_by_the_graph_and_nothing_collides():
    edges = [(i, (i + 1) % 10) for i in range(10)] + [(20 + i, 20 + (i + 1) % 10) for i in range(10)]
    pos = PG.spring_layout(30, edges, min_gap=0.08)
    assert pos.shape == (30, 2) and np.abs(pos).max() <= 1.0 + 1e-9
    d = [np.hypot(*(pos[i] - pos[j])) for i in range(30) for j in range(i + 1, 30)]
    assert min(d) >= 0.079, "no two nodes sit on top of one another"
    one = pos[:10].mean(axis=0); two = pos[20:30].mean(axis=0)
    inner = np.mean([np.hypot(*(pos[i] - one)) for i in range(10)])
    assert np.hypot(*(one - two)) > inner, "two linked groups separate, so the layout follows the edges"
    assert np.allclose(pos, PG.spring_layout(30, edges, min_gap=0.08)), "same seed, same picture"


def test_candidates_are_chosen_by_linkage_not_by_structure():
    nn, index = _toy_graph()
    members = [f"g{i}" for i in range(8)]
    d = PG.linked_candidates(nn, index, members, 20, PG.reverse_index(nn), min_links=3, max_q=0.5)
    assert list(d.gene_id) == ["g8"], "the gene linked to three members is the candidate"
    assert d.loc[0, "n_links"] == 3 and d.loc[0, "expected"] < 1.5
    none = PG.linked_candidates(nn, index, members, 20, PG.reverse_index(nn), min_links=4, max_q=0.5)
    assert none.empty, "a set with nothing linked enough yields no candidate at all"


def test_a_link_is_scored_in_the_view_the_genes_really_share(tmp_path):
    """Two genes alike in one view and unlike in another: only the first view scores."""
    rng = np.random.default_rng(0)
    n = 300
    a = rng.normal(0, 1, (n, 4))
    shared = a.copy()
    shared[1] = shared[0] + 0.01                       # genes 0 and 1 are near-identical in view "alike"
    other = rng.normal(0, 1, (n, 4))
    other[1] = -other[0]                               # and opposed in view "unlike"
    views = {"alike": (shared, np.ones(n, bool)), "unlike": (other, np.ones(n, bool))}
    index = {f"g{i}": i for i in range(n)}
    d = PG.link_view_support(views, index, [("g0", "g1")] * 12, n_null=500).set_index("view")
    assert d.loc["alike", "z"] > 2 and d.loc["unlike", "z"] < 0


def test_a_view_without_enough_usable_pairs_returns_no_value():
    n = 50
    X = np.zeros((n, 3))
    views = {"thin": (X, np.zeros(n, bool))}
    index = {f"g{i}": i for i in range(n)}
    d = PG.link_view_support(views, index, [("g0", "g1")] * 12, n_null=50)
    assert np.isnan(d.loc[0, "z"]) and d.loc[0, "n_pairs"] == 0
