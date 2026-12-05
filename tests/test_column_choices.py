"""Item 125: the MS projects and chromatin columns a clustering takes are a choice of use."""
import os

import numpy as np
import pandas as pd
import pytest

from parascape import chromatin_genes as CG
from parascape import column_choices as CC
from parascape import ms_genes as MG

SHIPPED = os.path.exists(os.path.join(CC.ms_root(), MG.TABLE_ALL)) and \
    os.path.exists(os.path.join(CG.HERE, CG.TABLE_ALL))


def test_a_choice_equal_to_the_defaults_is_empty_and_bad_values_are_refused():
    assert CC.choose({"ms_min_genes": MG.MIN_GENES, "chromatin_statuses": list(CG.KEPT)}) == {}
    assert CC.choose({"ms_min_genes": 50}) == {"ms_min_genes": 50}
    with pytest.raises(ValueError):
        CC.choose({"ms_min_gene": 50})
    with pytest.raises(ValueError):
        CC.choose({"chromatin_statuses": ["good"]})
    with pytest.raises(ValueError):
        CC.choose({"ms_abundance_only": "yes"})


@pytest.mark.skipif(not SHIPPED, reason="full MS / chromatin tables not shipped")
def test_the_default_choice_is_the_node_table_columns():
    ms, ch = CC.columns()
    shipped_ms = [c for c in pd.read_parquet(os.path.join(CC.ms_root(), MG.TABLE)).columns if c != "gene_id"]
    assert sorted(ms) == sorted(shipped_ms)
    assert sorted(ch) == sorted(CG.columns())


@pytest.mark.skipif(not SHIPPED, reason="full MS / chromatin tables not shipped")
def test_looser_choices_take_more_and_apply_swaps_the_columns():
    d, x = CC.count(), CC.count({"ms_min_genes": 0, "ms_min_rho": -1.0, "ms_abundance_only": False,
                                 "chromatin_statuses": list(CC.STATUSES)})
    assert x["ms_projects"] > d["ms_projects"] and x["chromatin_columns"] > d["chromatin_columns"]
    genes = pd.read_parquet(os.path.join(CG.HERE, CG.TABLE))["gene_id"].astype(str)
    nodes = pd.DataFrame({"gene_id": genes, "other": np.arange(len(genes), dtype=float)})
    for c in CG.columns():
        nodes[c] = 0.0
    out = CC.apply(nodes, {"chromatin_statuses": ["pass"]})
    ctl = CG.control_table()
    assert set(c for c in out.columns if c in set(ctl["column"])) == set(ctl.loc[ctl.status == "pass", "column"])
    assert "other" in out and CC.apply(nodes, {}) is nodes
