"""More genes like these, in the real window: the Infer module ranks candidates for your own genes."""
import os

import numpy as np
import pandas as pd
import pytest
from PySide6 import QtWidgets

from parascape import seed_sets as SS


@pytest.fixture(scope="module")
def window(tmp_path_factory):
    os.environ.setdefault("XDG_CONFIG_HOME", str(tmp_path_factory.mktemp("config")))
    from parascape import app as A
    qapp = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    try:
        win = A.Window(species="Toxoplasma gondii")
    except Exception as error:                      # pragma: no cover - needs a GL context
        pytest.skip(f"cannot create the window offscreen: {error}")
    yield win
    from parascape.map_module import wait_for_projections
    wait_for_projections()
    win.close()
    qapp.processEvents()


def _panel(window):
    shell = getattr(window, "infer_module", None)
    if shell is None:
        pytest.skip("no Infer module in this window")
    return shell.module.seed_sets


def _inputs(window, n=90):
    """A small universe over the window own genes: 0-4 share a corner, with location and edges."""
    ids = list(window.nodes["gene_id"].astype(str).to_numpy()[:n])
    rng = np.random.default_rng(0)
    A = rng.normal(size=(n, 6))
    A[:5] += 8.0
    nodes = pd.DataFrame({
        "gene_id": ids, "product": [f"product {i}" for i in range(n)],
        "compartment": ["dense granules"] * 8 + ["cytosol"] * (n - 8),
        "has_signal_peptide": [1] * 8 + [0] * (n - 8),
        "lit_host_facing": [True] * 8 + [None] * (n - 8),
        "n_ipms_partners": rng.integers(0, 4, n).astype(float),
    }).set_index(pd.Index(ids))
    edges = pd.DataFrame({"gene_id": ids[:4], "host_id": ["Q99816"] * 3 + ["Q8WUM4"],
                          "host_name": ["TSG101"] * 3 + ["ALIX"]})
    seqs = {g: "M" * 30 + ("PTAP" if i < 6 else "AAAA") + "A" * 50 for i, g in enumerate(ids)}
    return SS.Inputs(ids=ids, views={"A": A}, nodes=nodes, host_edges=edges, sequences=seqs)


# ------------------------------------------------------------------------------- the mould
def test_the_infer_module_offers_more_genes_like_these_in_the_mould_order(window):
    panel = _panel(window)
    shell = panel.shell
    assert "More genes like these" in shell.settings_groups
    assert "More genes like these: method" in shell.settings_groups
    names = list(shell.sections)
    assert names.index("Genes like yours") < names.index("How far to trust the list") < names.index("Actions")
    assert "Find more genes like these" in shell.actions and "Save the list…" in shell.actions
    # the method group starts folded; the result sections do not
    assert not shell.settings_groups["More genes like these: method"].is_expanded()
    assert shell.settings_groups["More genes like these"].is_expanded()
    # new names shadow nothing the module or the window already had
    assert shell.module.seed_sets is panel and not hasattr(window, "seed_sets")
    assert shell.module.label_predict is not panel


def test_every_control_has_a_tooltip_and_a_sensible_default(window):
    panel = _panel(window)
    for control in (panel.set_name, panel.curated, panel.require, panel.label_confidence, panel.host,
                    panel.motifs, panel.how_many, panel.draws, panel.control_draws, panel.table,
                    panel.trust):
        assert control.toolTip(), control
    assert panel.how_many.currentData() == 20
    assert panel.label_confidence.value() == SS.MIN_LABEL_CONFIDENCE
    assert panel.draws.value() == SS.NULL_DRAWS


def test_the_trust_section_explains_the_two_checks_before_any_run(window):
    panel = _panel(window)
    text = panel.trust.toPlainText()
    assert "hidden in turn" in text and "random gene sets" in text
    assert "Choose your genes" in panel.note.text()


def test_running_without_genes_says_so_instead_of_failing(window):
    panel = _panel(window)
    panel.module._set_mine([], "")
    panel.run()
    assert panel.result is None


# ------------------------------------------------------------------------------- the reading
def test_the_table_the_line_and_the_checks_read_a_finished_ranking(window):
    panel = _panel(window)
    inputs = _inputs(window)
    panel.inputs = inputs
    seeds = list(inputs.ids[:3])
    result = SS.rank_candidates(seeds, "my set", inputs, motifs=SS.MOTIFS, n=10, draws=40,
                               control_draws=15)
    panel.done(result)
    assert panel.table.rowCount() == 10
    assert panel.table.item(0, 1).text() in set(inputs.ids[3:5])      # the rest of the corner
    note = panel.note.text()
    assert "my set" in note and "Candidates, not findings" in note
    text = panel.trust.toPlainText()
    assert "hidden and looked for again" in text
    assert "Random seed sets matched" in text
    assert "never raises a score" not in text                          # no required label was asked
    assert not panel.shell.sections["Genes like yours"].shut


def test_a_required_label_is_reported_as_a_filter(window):
    panel = _panel(window)
    inputs = _inputs(window)
    panel.inputs = inputs
    result = SS.rank_candidates(list(inputs.ids[:3]), "host set", inputs,
                                require_labels=("host-facing",), n=5, draws=20, control_draws=0)
    panel.done(result)
    assert result.pool_size == 8
    text = panel.trust.toPlainText()
    assert "What the required labels left" in text and "never raises a score" in text
    assert "8 of 90 genes could be candidates" in panel.note.text()


def test_a_shortlist_from_two_genes_says_it_is_a_shortlist(window):
    panel = _panel(window)
    inputs = _inputs(window)
    panel.inputs = inputs
    panel.done(SS.rank_candidates(list(inputs.ids[:2]), "thin", inputs, n=5, draws=20,
                                  control_draws=0))
    assert "shortlist to test, not a finding" in panel.note.text()


def test_the_motif_field_keeps_the_named_motifs(window):
    panel = _panel(window)
    panel.motifs.setText("; ".join(SS.MOTIFS.values()) + "; AAA")
    spec = panel.motif_spec()
    assert set(SS.MOTIFS) <= set(spec) and spec["AAA"] == "AAA"
    assert spec["YPXnL late domain"] == "YP[A-Z]{1,3}L"       # a comma inside a pattern survives
    panel.motifs.setText("")


def test_unknown_host_proteins_are_said_out_loud_not_dropped(window):
    panel = _panel(window)
    panel.host.setText("TSG101, NOT_A_PROTEIN")
    assert panel._host_targets() == SS.host_accessions(["TSG101"])
    panel.host.setText("")


def test_a_curated_set_fills_your_genes_and_the_options(window):
    panel = _panel(window)
    i = panel.curated.findData("host-escrt")
    if i < 0:
        pytest.skip("the curated seed sets are not shipped here")
    panel.curated.setCurrentIndex(i)
    assert panel.set_name.text() == "host-escrt"
    assert panel.require.text() == "host-facing"
    assert "TSG101" in panel.host.text()
    assert len(panel.module.mine) == 4
    assert panel.module.field.text().startswith("TGME49_")
    panel.curated.setCurrentIndex(0)


def test_saving_the_list_writes_every_table_and_the_note(window, tmp_path):
    panel = _panel(window)
    inputs = _inputs(window)
    panel.inputs = inputs
    panel.done(SS.rank_candidates(list(inputs.ids[:3]), "my set", inputs, n=5, draws=20,
                                  control_draws=0))
    folder = panel.export(str(tmp_path))
    assert folder == str(tmp_path)
    assert {"my_set_candidates.csv", "my_set_summary.md"} <= set(os.listdir(folder))
