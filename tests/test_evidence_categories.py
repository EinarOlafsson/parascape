"""The seven data categories and their 127 combinations (supplementary UpSet, E25)."""
import itertools

from parascape import evidence_combinations as EC
from parascape import label_benchmark as LB


def _inputs():
    """Inputs holding one block per per-gene type, plus the ESM extra view."""
    members = {t: [f"{t}:v"] for t in set(LB.TYPES) | set(EC.PER_GENE) if t != "RNA-seq"}
    members["sequence / structure"] = ["sequence / structure:v", "sequence / structure:esm"]
    blocks = {b: None for bs in members.values() for b in bs}
    blocks.update({b: None for b in LB.RNA[EC.RNA_KEY]})
    return {"members": members, "blocks": blocks, "labels": {"a label": None}}


def test_esm_is_its_own_category_and_leaves_sequence_structure():
    cb = EC.category_blocks(_inputs())
    assert cb["ESM"] == ["sequence / structure:esm"]
    assert "sequence / structure:esm" not in cb["sequence / structure"]
    assert "conservation:v" in cb["sequence / structure"]


def test_every_combination_is_scored_once():
    D = _inputs()
    cfgs = EC.category_configs(D)
    n = len(EC.category_blocks(D))
    assert n == 7 and len(cfgs) == 2 ** n - 1
    assert len({frozenset(c.replace("categories: ", "").split(" + ")) for c in cfgs}) == len(cfgs)


def test_names_are_order_independent_and_resolvable():
    D = _inputs()
    cats = list(EC.category_blocks(D))
    for c in itertools.combinations(cats, 3):
        name = EC.category_name(c)
        assert EC.category_name(reversed(list(c))) == name
        assert LB.config_blocks(D, name) == EC.category_configs(D)[name]


def test_single_category_blocks_match_the_types():
    D = _inputs()
    assert LB.config_blocks(D, EC.category_name(["RNA"])) == \
        list(LB.RNA[EC.RNA_KEY]) + ["ribosome profiling:v"]
    assert LB.config_blocks(D, EC.category_name(["chromatin"])) == ["chromatin:v"]
