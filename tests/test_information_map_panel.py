"""The information-map panel shows observed facts, and an unmeasured trait reads as unmeasured.

The failure these tests exist to prevent is not a crash: it is a gene with no recorded host-facing experiment
appearing to have been shown NOT to face the host. So the assertions are about wording and colour as much as
about structure -- "not measured" rather than "no", a measured negative distinguishable from an empty cell, and
the banner stating that no predicted value is present while that is still true of the release.

Headless: conftest pins QT_QPA_PLATFORM=offscreen.
"""
import pandas as pd
import pytest
from PySide6 import QtWidgets

from parascape import information_map as IM

GENES = ['TGME49_000001', 'TGME49_000002', 'TGME49_000003']
CONTROLS = (QtWidgets.QAbstractButton, QtWidgets.QLineEdit, QtWidgets.QComboBox, QtWidgets.QSpinBox,
            QtWidgets.QDoubleSpinBox, QtWidgets.QListWidget, QtWidgets.QTableWidget)


def _ours(widget) -> bool:
    """Whether this widget is a control the panel put there, rather than one Qt supplies.

    Excluded: the text field inside a spin or combo box (part of that control, which carries the tooltip),
    a table's corner button and a tab bar's scroll arrows -- Qt builds those, so they are not ours to explain.
    """
    parent = widget.parent()
    if isinstance(parent, (QtWidgets.QAbstractSpinBox, QtWidgets.QComboBox)):
        return False
    if isinstance(widget, QtWidgets.QAbstractButton) and isinstance(parent, (QtWidgets.QAbstractScrollArea,
                                                                            QtWidgets.QTabBar)):
        return False
    return isinstance(widget, CONTROLS)


def _rows(*items):
    return [dict(zip(IM.EVIDENCE_COLUMNS, item)) for item in items]


@pytest.fixture
def release(tmp_path, monkeypatch):
    """A tiny published release on disk: gene 1 has facts of both tiers, gene 3 no tier-1 conclusion at all.

    The module's repository root is pointed at the temporary directory as well, so a table missing from this
    release is reported missing instead of being found in the checkout's own `results/`.
    """
    monkeypatch.setattr(IM, '_REPO', tmp_path)
    evidence = _rows(
        ('TGME49_000001', 'host_facing', 'yes', 0.95, 'observed-direct', 'PMID:1', 'curated host interactions'),
        ('TGME49_000001', 'compartment_hyperlopit', 'dense granules', 0.90, 'observed-curated', 'PMID:2', 'hyperLOPIT'),
        ('TGME49_000002', 'host_facing', 'no', 0.90, 'observed-curated', 'PMID:3', 'gold negatives'))
    pairs = pd.DataFrame([('TGME49_000001', 'TGME49_000002', 'parasite', 0.97, 'observed-direct', 'XL-MS 1'),
                          ('TGME49_000001', 'STAT6', 'host', 0.90, 'observed-curated', 'PMID:4')],
                         columns=IM.PAIR_COLUMNS)
    values, probability, source = IM.build(evidence, GENES, pairs=pairs)
    values.to_parquet(tmp_path / 'values.parquet')
    probability.to_parquet(tmp_path / 'probability.parquet')
    source.to_parquet(tmp_path / 'source.parquet')
    IM.evidence_frame(evidence).to_parquet(tmp_path / 'evidence.parquet')
    pairs.to_parquet(tmp_path / 'pairs.parquet')
    # Tier-2 measurement tables, written into the release directory so the repository's own are not used.
    pd.DataFrame({'n_tm': [0, 2, 1], 'has_signal_peptide': [True, False, False]},
                 index=pd.Index(GENES, name='gene_id')).to_parquet(tmp_path / 'sequence_traits.parquet')
    pd.DataFrame({'dom_IPR000008': [True, False, False], 'n_interpro_domains': [1, 0, 0]},
                 index=pd.Index(GENES, name='gene_id')).to_parquet(tmp_path / 'domain_traits.parquet')
    return tmp_path


# --------------------------------------------------------------------------- the loader
def test_the_loader_returns_what_exists_and_names_what_is_absent(release):
    (release / 'pairs.parquet').unlink()
    (release / 'domain_traits.parquet').unlink()
    published = IM.load_published(release)
    assert not published.values.empty and published.pairs.empty
    assert any('pairs.parquet' in m for m in published.missing)
    assert any('domain' in m for m in published.missing)
    # And the rest is still usable: the panel opens on a partial release.
    assert published.gene_facts('TGME49_000001').shape[0] >= 2


def test_an_absent_release_is_reported_rather_than_raised(tmp_path):
    published = IM.load_published(tmp_path / 'nothing here')
    assert published.values.empty and published.missing and 'Looked at' in published.missing[0]
    assert published.summary() == 'No published information map was found.'


def test_the_catalogue_separates_conclusions_from_measurements(release):
    published = IM.load_published(release)
    assert 'host_facing' in published.columns(1) and 'compartment_hyperlopit' in published.columns(1)
    assert {'n_tm', 'dom_IPR000008'} <= set(published.columns(2))


def test_no_cell_of_the_published_release_is_a_prediction(release):
    published = IM.load_published(release)
    assert published.predicted_cells().empty
    assert 'observed fact' in published.banner() and '90' in published.banner()


def test_a_filled_cell_would_turn_the_banner_round(release):
    """The banner is measured, not asserted: a release with a filled cell must say so."""
    source = pd.read_parquet(release / 'source.parquet')
    source.loc['TGME49_000003', 'host_facing'] = 'filled:gbt@v1'
    source.to_parquet(release / 'source.parquet')
    published = IM.load_published(release)
    assert len(published.predicted_cells()) == 1
    assert 'predicted' in published.banner()


def test_the_shipped_release_loads_if_it_is_present():
    """The real release, when the repository holds it: genes to show, and every predicted cell a FILL.

    Since 2026-11-08 the release holds its first filled cells (instruction 72): each sits in a `filled_` column
    described as filled, carries a `filled:` source and its calibrated probability, and observed columns hold
    no predicted cell."""
    published = IM.load_published()
    if published.values.empty:
        pytest.skip('no published information map in this checkout')
    assert len(published.genes) > 1000 and 'host_facing' in published.columns(1)
    predicted = published.predicted_cells()
    assert predicted['column'].str.startswith('filled_').all()
    assert predicted['source_tier'].str.startswith('filled:').all()
    described = published.catalogue.set_index('column')['description']
    assert all(described[c].startswith('FILLED') for c in set(predicted['column']))
    assert all(0 <= published.probability.at[g, c] <= 1 for g, c in zip(predicted['gene_id'], predicted['column']))
    if len(predicted):
        assert 'predicted' in published.banner()


