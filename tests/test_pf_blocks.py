"""The P. falciparum blocks adapter: the shape figures 2, 3 and 5 read, and no silent drop."""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

from parascape import pf_blocks as PB

VIEWS = PB.VIEWS_DIR
HAVE_VIEWS = os.path.exists(os.path.join(VIEWS, "arrays.parquet"))
HAVE_NODES = os.path.exists(PB.NODES)
#: the keys the T. gondii battery inputs carry, which the figures read by name
BATTERY_KEYS = ("ids", "fam", "fin", "blocks", "members", "labels", "ortho", "product",
                "curated_weights", "rna_columns", "left_out_circular")


def _nodes():
    n = pd.read_parquet(PB.NODES)
    n.index = n["gene_id"].astype(str)
    return n


@pytest.mark.skipif(not HAVE_NODES, reason="pf_nodes.parquet not installed")
def test_label_axes_are_shaped_like_the_battery_labels():
    """Every axis is (values, kind) over all genes, as `label_benchmark` labels are."""
    n = _nodes()
    axes = PB.label_axes(n)
    assert axes, "no P. falciparum label axis was built"
    for name, value in axes.items():
        y, kind = value
        assert kind in ("categorical", "binary", "continuous"), name
        assert len(y) == len(n), name
        assert pd.notna(np.asarray(y, object)).sum() >= PB.MIN_CLASS, name


@pytest.mark.skipif(not HAVE_NODES, reason="pf_nodes.parquet not installed")
def test_the_axes_the_figures_need_are_there():
    """The counterparts of the T. gondii axes the paper figures use."""
    axes = PB.label_axes(_nodes())
    for name in ("hyperLOPIT niche", "enzymatic function (EC class)",
                 "peak hour in the 48-h blood cycle", "exported to the host cell"):
        assert name in axes, name


def test_every_toxoplasma_axis_is_either_mapped_or_explained():
    """A T. gondii axis without a P. falciparum counterpart carries a reason; never a silent drop."""
    for tg, (pf, why) in PB.AXIS_COUNTERPART.items():
        assert pf or why, tg
        assert not (pf and why), tg
    assert PB.missing_axes(), "the absent axes are not being recorded"
    assert all(PB.missing_axes().values())


@pytest.mark.skipif(not HAVE_NODES, reason="pf_nodes.parquet not installed")
def test_mapped_axes_are_actually_built():
    """Every axis `AXIS_COUNTERPART` promises exists, so the map and the builder cannot drift."""
    axes = PB.label_axes(_nodes())
    promised = {pf for pf, _why in PB.AXIS_COUNTERPART.values() if pf}
    assert promised - set(axes) <= {"compartment (papers)"}, promised - set(axes)
    for name in PB.PF_ONLY_AXES:
        assert name in axes, name


def test_kind_names_are_the_toxoplasma_kind_names():
    """A block of one data kind carries one name in both parasites (Einar 2026-12-26)."""
    from parascape import label_benchmark as LB
    kinds = {k for k in PB.KIND_OF_VIEW.values() if k} | set(PB.EXTRA_KIND.values())
    kinds |= {kind for _name, kind in PB.TIER1_BLOCK.values()}
    # RNA-seq is `infer_benchmark.DATA_TYPES`, not `TYPES`: T. gondii handles it through RNA /
    # RNA_NAMES, so its blocks are named `rna_centred` / `rna_contrasts` and those names are kept.
    known = set(LB.TYPES) | {"RNA-seq", "microarray", "published gene tables", "host response"}
    unknown = kinds - known
    assert not unknown, unknown


def test_rna_blocks_keep_the_toxoplasma_names():
    """`rna_centred` / `rna_contrasts` keep their names, so the figure-2 RNA category catches them."""
    assert PB.TIER1_BLOCK["rna_centred"][0] == "rna_centred"
    assert PB.TIER1_BLOCK["rna_contrasts"][0] == "rna_contrasts"


def test_missing_kinds_are_named():
    """Each T. gondii data kind P. falciparum has not comes back with a reason."""
    missing = PB.missing_kinds({})
    assert "crosslinks" in missing
    assert all(missing.values())


@pytest.mark.skipif(not (HAVE_VIEWS and HAVE_NODES), reason="the tier-1 views are not built")
@pytest.mark.slow
def test_build_inputs_matches_the_battery_shape():
    """The whole object: the keys the figures read, blocks over all genes, a family per gene."""
    D = PB.build_inputs(views_dir=VIEWS, log=lambda *_a: None)
    for key in BATTERY_KEYS:
        assert key in D, key
    n = len(D["ids"])
    assert n > 1000
    assert len(D["fam"]) == n and len(D["fin"]) == n
    assert D["blocks"], "no blocks"
    for name, b in D["blocks"].items():
        assert b.shape[0] == n, name
        assert b.dtype == np.float32, name
        assert b.shape[1] > 0, name
    # the corpus is the order of the T. gondii one, not the 126-column table the figures used before
    assert sum(b.shape[1] for b in D["blocks"].values()) > 5000
    assert "rna_centred" in D["blocks"] or "rna_contrasts" in D["blocks"]
    assert set(D["kinds"]) == set(D["blocks"])
    # a label is never its own input
    assert "place" not in {n.split(":")[-1] for n in D["blocks"]}
    assert all(not str(c).startswith("expr_") or c in D["left_out_circular"]
               for c in ("expr_ring", "expr_schizont"))
