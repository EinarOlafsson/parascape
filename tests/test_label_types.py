"""Label types of item 139: the builders' rules, the categories, source datasets and the circularity exclusions."""
import gzip
import os

import numpy as np
import pandas as pd
import pytest

from parascape import infer_benchmark as IB
from parascape import label_catalogue as LC
from parascape import label_types as T


def test_categories_rename_direct_and_merge_papers():
    assert T.category("direct") == T.category("observed") == "experimental"
    assert T.category("read from papers") == "experimental"
    assert T.category("copied by orthology") == T.category("read from papers, another species") == "orthology"
    assert LC.category(LC.COMPUTED) == "computational"
    assert set(LC.CATEGORY) == set(LC.EVIDENCE)


def test_class_helpers_first_match_and_several():
    ix = pd.Index(list("abcd"))
    v = T._cls(ix, [([True, True, False, False], "x"), ([False, True, True, False], "y")])
    assert list(v.fillna("-")) == ["x", "x", "y", "-"]
    c = T._combine(ix, {"p": [True, True, False, False], "q": [False, True, True, False]}, "both")
    assert list(c.fillna("-")) == ["p", "both", "q", "-"]
    f = T._fold_vs_median(pd.Series([0.0, 0.0, 2.0, -2.0, np.nan], index=list("abcde")), "hi", "lo", "mid")
    assert list(f.fillna("-")) == ["mid", "mid", "hi", "lo", "-"]


def test_translate_and_sequence_motifs():
    assert T.translate("ATGAAATAA") == "MK"
    seq = "M" + "A" * 20 + "RRLAE" + "K" * 50
    assert T.motif_after_sp(seq, True, r"RRL..")
    assert not T.motif_after_sp(seq, False, r"RRL..")          # needs a signal peptide
    assert not T.motif_after_sp("RRLAE" + "K" * 50, True, r"RRL..")   # outside the 10-120 window
    gpi = "M" * 60 + "S" + "LLLLAAVVIIFFLLAAVVIILL"
    assert T.gpi_heuristic(gpi, True, 0) and not T.gpi_heuristic(gpi, False, 0)


def test_interpro_family_takes_the_most_specific_family_with_enough_genes():
    ids = pd.Series(["PF1;PF2"] * 3 + ["PF1"] * 10 + ["PF3"], index=[f"g{i}" for i in range(14)])
    b = T.interpro_family(ids, T.TG, ("interpro",), min_genes=3)
    assert b.values["g0"] == "PF2" and b.values["g5"] == "PF1" and pd.isna(b.values["g13"])
    assert b.evidence == T.COMPUTATIONAL and "pfam_id" in b.computed_from


def test_fold_class_drops_small_communities():
    ids = np.array([f"g{i}" for i in range(9)])
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)] + [(7, 8)]   # a 5-clique and a pair
    a, b = [p[0] for p in pairs], [p[1] for p in pairs]
    v = T.fold_class(ids, a, b, T.PF, ("pf_foldseek_struct",), min_genes=5).values
    assert set(v.index) == {"g0", "g1", "g2", "g3", "g4"} and v.nunique() == 1


def test_lineage_calls_from_orthomcl(tmp_path, monkeypatch):
    with gzip.open(tmp_path / "genomeSummary_OrthoMCL-6.21.txt.gz", "wt") as f:
        f.write("NAME\tTHREE_LETTER_ABBREV\tCORE_PERIPHERAL\tRESOURCE_NAME\tRESOURCE_URL\n"
                "Toxoplasma gondii ME49\ttgon\tP\tToxoDB\tu\nEimeria tenella\teten\tP\tToxoDB\tu\n"
                "Plasmodium falciparum 3D7\tpfal\tP\tPlasmoDB\tu\nChromera velia\tcvel\tP\tCryptoDB\tu\n"
                "Homo sapiens\thsap\tP\tOrthoMCL\tu\n")
    with gzip.open(tmp_path / "groups_OrthoMCL-6.21.txt.gz", "wt") as f:
        f.write("OG6_1: tgon|a\nOG6_2: tgon|b eten|x\nOG6_3: tgon|c pfal|y\nOG6_4: tgon|d cvel|z\nOG6_5: tgon|e hsap|h\n")
    monkeypatch.setattr(T, "ORTHOMCL_DIR", str(tmp_path))
    n = pd.DataFrame({"orthogroup": ["OG6_1", "OG6_2", "OG6_3", "OG6_4", "OG6_5", "OG6r_9"]}, index=list("abcdef"))
    v = T.lineage(n, T.TG).values
    assert list(v) == ["Toxoplasma-only", "coccidia-only", "apicomplexan-only", "beyond Apicomplexa",
                       "beyond Apicomplexa", "Toxoplasma-only"]


def test_type_counts_sum_to_the_universe():
    ix = pd.Index(list("abcde"))
    L = [T.Built("t", "e", T.EXPERIMENTAL, "dataset", ("x",), "r", pd.Series(["1", "1", None, None, None], index=ix), "s"),
         T.Built("t", "o", T.ORTHOLOGY, "dataset", ("x",), "r", pd.Series([None, "1", "1", None, None], index=ix), "s")]
    c = T.type_counts(T.membership(L, ix)).set_index("type").loc["t"]
    assert (c["experimental"], c["orthology"], c["several"], c["unlabelled"]) == (1, 1, 1, 2)
    assert c[["experimental", "orthology", "computational", "several", "unlabelled"]].sum() == 5


@pytest.fixture(scope="module")
def built():
    try:
        return {sp: (T.nodes(sp), T.build(sp)) for sp in (T.TG, T.PF)}
    except FileNotFoundError as e:       # a checkout without the shipped data tables
        pytest.skip(str(e))


def test_every_label_has_source_datasets_context_and_a_category(built):
    from parascape import datasets as DS
    for sp, (n, labels) in built.items():
        assert labels
        for b in labels:
            src = T.source_datasets(b, sp)
            assert src, b.name
            for k in src:
                DS.get(k)                      # every source is a registry key
            assert b.evidence in T.CATEGORIES, b.name
            assert b.species and b.strain and b.stage, b.name
            assert set(b.values.dropna().index) <= set(n.index.astype(str)) | set(n.index), b.name


def test_computational_labels_declare_what_they_were_computed_from(built):
    for sp, (_n, labels) in built.items():
        for b in labels:
            if b.evidence == T.COMPUTATIONAL:
                assert b.computed_from, b.name


def test_a_labels_own_source_columns_are_excluded(built):
    """The circularity rule: every node column produced by a source dataset of the label is left out, both by
    `label_types.excluded_columns` and by `infer_benchmark.exclusions`."""
    from parascape import datasets as DS
    for sp, (n, labels) in built.items():
        org = T.GRAPH_ORGANISM[sp]
        views = {"all": list(n.columns)}
        for b in labels:
            src = set(T.source_datasets(b, sp))
            own = {c for c in n.columns if (d := DS.provenance(c, org)) is not None and d.key in src}
            assert own <= set(T.excluded_columns(b, sp, n.columns)), b.name
            if sp == T.TG:                   # infer_benchmark runs on the Toxoplasma table
                assert own <= IB.exclusions([], views, T.source_datasets(b, sp)), b.name


def test_examples_of_the_rule():
    """Einar's examples: a stage label loses the stage RNA-seq, hyperLOPIT the LOPIT columns, PTM the phospho."""
    views = {"v": ["expr_tachy", "expr_cyst", "lopit_map", "has_phospho", "n_phosphosites", "fit_invitro_hff"]}
    assert {"expr_tachy", "expr_cyst"} <= IB.exclusions([], views, ("gse108740",))
    assert "lopit_map" in IB.exclusions([], views, LC.source_datasets("hyperLOPIT niche"))
    assert {"has_phospho", "n_phosphosites"} <= IB.exclusions([], views, ("phosphosites",))
    assert "fit_invitro_hff" not in IB.exclusions([], views, ("phosphosites",))


def test_catalogue_entries_carry_source_datasets_and_their_columns_are_excluded():
    from parascape import datasets as DS
    n = pd.read_parquet(os.path.join(T.DATA, "nodes.parquet"), columns=None) if os.path.exists(
        os.path.join(T.DATA, "nodes.parquet")) else None
    for name in LC.ENTRIES:
        src = LC.source_datasets(name)
        assert src, name
        if n is None:
            continue
        own = {c for c in n.columns if (d := DS.provenance(c, "Tg")) is not None and d.key in set(src)}
        assert own <= IB.exclusions([], {"all": list(n.columns)}, src), name


def test_catalogue_table_shows_category_sources_and_unlabelled(built):
    n, labels = built[T.PF]
    c = T.catalogue(labels, len(n), T.PF, n.columns)
    for col in ("evidence_category", "source_datasets", "genes_labelled", "genes_unlabelled"):
        assert col in c.columns
    assert (c["genes_labelled"] + c["genes_unlabelled"] == len(n)).all()
    assert (c["source_datasets"].str.len() > 0).all()
