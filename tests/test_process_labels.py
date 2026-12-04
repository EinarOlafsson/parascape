"""GO process labels: propagation to ancestors, the evidence split, no double counting, the summary rule."""
import os

import pandas as pd
import pytest

from parascape import label_catalogue as LC
from parascape import process_labels as P

OBO = "/media/carruthers/mnt2/parascape/go_process/go-basic.obo"

# synthetic BP graph:   root <- A (process "alpha") <- A1 <- A1x ;  A1 part_of B ("beta");  C ("gamma") <- C1
SYN_OBO = """format-version: 1.2
data-version: releases/test

[Term]
id: GO:0000001
name: root
namespace: biological_process

[Term]
id: GO:0000010
name: alpha
namespace: biological_process
is_a: GO:0000001 ! root

[Term]
id: GO:0000011
name: alpha one
namespace: biological_process
alt_id: GO:0000099
is_a: GO:0000010 ! alpha
relationship: part_of GO:0000020 ! beta

[Term]
id: GO:0000012
name: alpha one x
namespace: biological_process
is_a: GO:0000011 ! alpha one

[Term]
id: GO:0000020
name: beta
namespace: biological_process
is_a: GO:0000001 ! root

[Term]
id: GO:0000030
name: gamma
namespace: biological_process
is_a: GO:0000001 ! root

[Term]
id: GO:0000031
name: gamma one
namespace: biological_process
is_a: GO:0000030 ! gamma

[Term]
id: GO:0000040
name: obsolete old gamma
namespace: biological_process
is_obsolete: true
replaced_by: GO:0000031

[Term]
id: GO:0005000
name: some component
namespace: cellular_component
is_a: GO:0000001 ! root
"""
TERMS = {"alpha": ("GO:0000010",), "beta": ("GO:0000020",), "gamma": ("GO:0000030",)}


@pytest.fixture
def go(tmp_path):
    p = tmp_path / "t.obo"
    p.write_text(SYN_OBO)
    return P.read_obo(str(p))


def ann(rows):
    return pd.DataFrame(rows, columns=["gene_id", "go_id", "evidence_code", "reference", "source"])


def test_obo_parse_redirects_and_namespace(go):
    assert go.version == "releases/test"
    assert "GO:0005000" not in go.names                      # other namespace dropped
    assert go.primary("GO:0000099") == "GO:0000011"          # alt_id
    assert go.primary("GO:0000040") == "GO:0000031"          # obsolete -> replaced_by
    assert go.primary("GO:9999999") is None
    assert go.ancestors("GO:0000012") == {"GO:0000012", "GO:0000011", "GO:0000010", "GO:0000020", "GO:0000001"}


def test_propagation_through_is_a_and_part_of(go):
    p = P.process_pairs(ann([("g1", "GO:0000012", "IMP", "PMID:123", "x")]), go, TERMS)
    assert set(p["process"]) == {"alpha", "beta"}            # is_a to alpha, part_of to beta
    assert set(p["go_id"]) == {"GO:0000012"} and set(p["pmid"]) == {"123"}
    p = P.process_pairs(ann([("g1", "GO:0000040", "IEA", "GO_REF:0000002", "x")]), go, TERMS)
    assert list(p["process"]) == ["gamma"]                   # obsolete id followed


def test_evidence_split_and_no_double_counting(go):
    a = ann([("g1", "GO:0000010", "IDA", "PMID:1", "s"),     # g1 alpha: experimental
             ("g1", "GO:0000011", "IEA", None, "s"),         # g1 alpha+beta electronic: alpha already experimental
             ("g2", "GO:0000031", "ISS", None, "s"),         # g2 gamma by similarity only
             ("g3", "GO:0000031", "TAS", None, "s"),         # excluded code: neither label
             ("g4", "GO:0000010", "HMP", None, "s")])
    ev, orth = P.split_evidence(P.process_pairs(a, go, TERMS))
    assert set(zip(ev.gene_id, ev.process)) == {("g1", "alpha"), ("g4", "alpha")}
    assert set(zip(orth.gene_id, orth.process)) == {("g1", "beta"), ("g2", "gamma")}
    assert not set(zip(ev.gene_id, ev.process)) & set(zip(orth.gene_id, orth.process))
    assert "g3" not in set(ev.gene_id) | set(orth.gene_id)


def test_summary_takes_the_least_common_process_then_list_order():
    long = pd.DataFrame({"gene_id": ["a", "a", "b", "c", "c", "d"],
                         "process": ["alpha", "beta", "alpha", "beta", "gamma", "alpha"]})
    s = P.summary(long, ["a", "b", "c", "d", "e"], order=["alpha", "beta", "gamma"]).set_index("gene_id")["value"]
    # alpha 3 genes, beta 2, gamma 1
    assert s["a"] == "beta" and s["b"] == "alpha" and s["c"] == "gamma" and s["d"] == "alpha"
    assert s["e"] is None
    tie = pd.DataFrame({"gene_id": ["a", "a"], "process": ["gamma", "beta"]})
    assert P.summary(tie, ["a"], order=["alpha", "beta", "gamma"])["value"][0] == "beta"


def test_build_restricts_to_genes_and_counts(go):
    a = ann([("g1", "GO:0000012", "IMP", "PMID:5", "s"), ("g2", "GO:0000031", "IEA", None, "s"),
             ("zz", "GO:0000031", "IDA", None, "s")])
    r = P.build(a, go, ["g1", "g2", "g3"], TERMS)
    s, long, c = r["evidence"]
    assert list(s["value"]) == ["alpha", None, None]           # alpha and beta both 1 gene: list order wins
    assert c["genes_with_any"] == 1 and c["summary"]["None"] == 2 and "zz" not in set(long.gene_id)
    assert r["orthology"][2]["membership"]["gamma"] == 1


def test_codes_are_disjoint_and_catalogue_entries_exist():
    assert not set(P.EXPERIMENTAL_CODES) & set(P.ORTHOLOGY_CODES)
    assert not set(P.EXCLUDED_CODES) & (set(P.EXPERIMENTAL_CODES) | set(P.ORTHOLOGY_CODES))
    assert LC.ENTRIES[P.EVIDENCE_NAME]["evidence"] == LC.OBSERVED
    assert LC.ENTRIES[P.ORTHOLOGY_NAME]["evidence"] == LC.COPIED


@pytest.mark.skipif(not os.path.exists(OBO), reason="go-basic.obo not downloaded")
def test_process_terms_are_current_bp_terms():
    go = P.read_obo(OBO)
    for proc, ids in P.PROCESS_TERMS.items():
        for i in ids:
            assert i in go.names, (proc, i)                  # present, biological_process, not obsolete
