"""The selective correction level must come from the audit, and must not be able to go stale.

The defect this guards against: `distinguishing.SELECTIVE_FAMILIES` recorded 52 families and 40
selected while the audit's own `family_levels.csv` already held 62 and 42. Nothing failed. Every
corrected count in the paper was computed at alpha = 0.038462 instead of 0.033871 -- 12 % too
generous -- for as long as nobody re-derived it by hand. A constant that encodes the result of a
computation has to be checked against that computation, or it is a guess with a confident name.
"""
from __future__ import annotations

import json
import os

import pandas as pd
import pytest

from parascape import distinguishing as DG

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(DG.__file__))),
                    "parascape", "data")
RECORD = os.path.join(DATA, "selective_correction.json")
LEVELS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "selective_correction_family_levels.csv")


@pytest.fixture(scope="module")
def record():
    with open(RECORD) as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def levels():
    return pd.read_csv(LEVELS)


def test_the_constants_come_from_the_committed_audit(record):
    assert DG.SELECTIVE_FAMILIES == record["families"]
    assert DG.SELECTIVE_SELECTED == record["selected"]
    assert DG.SELECTIVE_LEVEL == record["level"]


def test_the_record_matches_the_family_table_it_was_derived_from(levels, record):
    """The JSON is a summary of the CSV; if the CSV is regenerated and the JSON is not, fail here."""
    assert record["families"] == len(levels)
    assert record["selected"] == int(levels["selected"].sum())


def test_alpha_is_the_two_stage_formula_and_not_something_typed_in(record):
    want = record["level"] * record["selected"] / record["families"]
    assert DG.SELECTIVE_ALPHA == pytest.approx(want, rel=1e-12)
    assert DG.SELECTIVE_ALPHA == pytest.approx(record["alpha_within"], rel=1e-9)


def test_alpha_agrees_with_every_selected_family_in_the_audit(levels):
    """`alpha_within` is written per row by the audit; all selected rows must carry the same level."""
    sel = levels[levels["selected"]]
    assert len(sel) > 0
    assert sel["alpha_within"].nunique() == 1
    assert float(sel["alpha_within"].iloc[0]) == pytest.approx(DG.SELECTIVE_ALPHA, rel=1e-9)
    assert (levels.loc[~levels["selected"], "alpha_within"] == 0).all()


def test_the_stale_value_is_not_in_use():
    """The specific wrong number, named so a revert is caught rather than merely a drift."""
    stale = 0.05 * 40 / 52
    assert DG.SELECTIVE_ALPHA != pytest.approx(stale, rel=1e-9)
    assert DG.SELECTIVE_ALPHA < stale, "the corrected level must be STRICTER than the stale one"


def test_correction_blanks_calls_above_the_selective_level():
    """`corrected` keeps every gene and only blanks `call`, so nothing is lost by the correction."""
    T = pd.DataFrame({"gene_id": list("abcd"),
                      "q": [0.001, 0.030, 0.035, 0.200],
                      "call": ["A higher"] * 4})
    out = DG.corrected(T)
    assert len(out) == len(T)
    assert list(out["gene_id"]) == list(T["gene_id"])
    # 0.030 is below 0.033871 and survives; 0.035 is above it and does not
    assert list(out["call"]) == ["A higher", "A higher", "", ""]


def test_a_call_between_the_stale_and_the_true_level_is_now_rejected():
    """The 12 % of calls this defect let through: q between 0.033871 and 0.038462."""
    T = pd.DataFrame({"gene_id": ["x"], "q": [0.036], "call": ["B higher"]})
    assert DG.corrected(T)["call"].iloc[0] == "", "a call the stale level accepted must now be dropped"
