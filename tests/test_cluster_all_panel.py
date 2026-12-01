"""Cluster all information in the real window: the Infer module holds its controls and results."""
import numpy as np
import pandas as pd
import pytest
from PySide6 import QtWidgets

from parascape import cluster_all as CA


@pytest.fixture(scope="module")
def window(tmp_path_factory):
    import os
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
    return shell.module.cluster_all


def _fake_result(n):
    part = np.r_[np.zeros(30, int), np.ones(20, int), np.full(n - 50, -1)]
    table = pd.DataFrame({"cluster": [0, 1], "genes": [30, 20], "cohesion": [0.9, 0.6],
                          "known for": ["nucleus (hyperLOPIT niche): 12 of 15, 3.0x shuffled", "nothing enriched"],
                          "driven by": ["RNA levels (4.0x)", "partners (2.0x)"]})
    enr = pd.DataFrame([{"cluster": 0, "label": "hyperLOPIT niche", "class": "nucleus", "genes": 12,
                         "labelled_in_cluster": 15, "fold": 4.0, "fold_vs_shuffled": 3.0, "p": 1e-6, "q": 1e-5}])
    drv = pd.DataFrame([{"cluster": 0, "view": "transcript", "covered": 30, "separation": 1.0, "vs_random": 4.0},
                        {"cluster": 0, "view": "interaction", "covered": 25, "separation": 0.3, "vs_random": 1.2},
                        {"cluster": 1, "view": "interaction", "covered": 20, "separation": 0.5, "vs_random": 2.0}])
    return CA.Result(part, np.where(part >= 0, 0.8, np.nan), table, enr, drv, {"transcript": ["x"]},
                     {"transcript": 2.0, "interaction": 2.0},
                     {"clusters": 2, "genes_clustered": 50, "labels_among_inputs": ["cell-cycle phase"]})


def test_the_infer_module_offers_cluster_all_information(window):
    panel = _panel(window)
    shell = panel.shell
    assert "Cluster all information" in shell.settings_groups
    assert "Clusters of all information" in shell.sections
    assert "What drives this cluster" in shell.sections
    assert "Cluster all information" in shell.actions
    names = list(shell.sections)
    assert names.index("Clusters of all information") < names.index("Actions")
    assert not panel.kinds.is_expanded(), "the weights start folded"
    assert panel.expression() == tuple(CA.DEFAULT_EXPRESSION)
    assert panel.rna.count() == 4


def test_the_choice_drives_the_tick_boxes_and_ticking_makes_it_custom(window):
    panel = _panel(window)
    panel.choice.setCurrentIndex(panel.choice.findData("relevant"))
    assert not panel.boxes["place"].isChecked() and panel.boxes["transcript"].isChecked()
    assert panel.views() == "relevant"
    panel.boxes["place"].setChecked(True)
    assert panel.choice.currentData() == "custom"
    assert "place" in panel.views() and "fitness" not in panel.views()
    panel.choice.setCurrentIndex(panel.choice.findData("all"))
    assert all(b.isChecked() for b in panel.boxes.values())
    assert panel.chosen_weights()["transcript"] == 2.0 and panel.chosen_weights()["place"] == CA.NEW_VIEW_WEIGHT


def test_a_result_fills_the_table_colours_the_map_and_reads_a_cluster(window):
    panel = _panel(window)
    panel.done(_fake_result(window.n))
    assert panel.table.rowCount() == 2
    assert panel.table.item(0, 0).text() == "0", "clusters listed from the largest"
    assert panel.shell.sections["The answer"].shut and not panel.shell.sections["Clusters of all information"].shut
    assert window.category_box.currentText().startswith("clustering: all information")
    assert window.color_mode == "clusters"
    text = panel.reading.toPlainText()
    assert "Cluster 0" in text and "RNA levels" in text and "nucleus" in text
    assert "Partly circular" in panel.note.text()
    panel.show_cluster(1)
    assert "Not enriched for any known label" in panel.reading.toPlainText()
