"""Predict labels in the real window: the Infer module lists each kind of label for your genes, with trust."""
import numpy as np
import pandas as pd
import pytest
from PySide6 import QtCore, QtWidgets

from parascape import label_predictions as LP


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
    return shell.module.label_predict


def _fake(window):
    """Predictions for the first 50 real genes, two kinds of label; the first 10 carry a known location."""
    ids = window.nodes["gene_id"].astype(str).to_numpy()[:50]
    rng = np.random.default_rng(0)
    rows = []
    for i, g in enumerate(ids):
        rows.append({"gene": g, "label": "hyperLOPIT niche", "predicted": "nucleus" if i % 2 else "apicoplast",
                     "confidence": float(rng.uniform()), "known": ("nucleus" if i < 10 else None),
                     "supported_by": "RNA levels 3.1x, partners 2.0x"})
        rows.append({"gene": g, "label": "host-facing (papers)", "predicted": "not host-facing",
                     "confidence": 0.9, "known": None, "supported_by": ""})
    return pd.DataFrame(rows)


def test_the_infer_module_offers_predict_labels_in_the_mould_order(window):
    panel = _panel(window)
    shell = panel.shell
    assert "Predict labels" in shell.settings_groups
    names = list(shell.sections)
    assert names.index("Predicted labels") < names.index("How far to trust the predictions") < names.index("Actions")
    assert "Predict labels" in shell.actions and "Save the predictions as a table…" in shell.actions
    assert panel.threshold.value() == 0.0 and panel.scope.currentData() == "yours"
    # new names do not shadow anything the module or the window already had
    assert shell.module.label_predict is panel and not hasattr(window, "label_predict")
    assert shell.module.cluster_all is not panel
    # before any prediction, the trust section already says what a confidence means
    assert "about 9 in 10" in panel.trust.toPlainText() or "9 times in 10" in panel.trust.toPlainText()


def test_predictions_for_your_genes_with_trust_filters_and_export(window, tmp_path):
    panel = _panel(window)
    module = panel.module
    table = _fake(window)
    panel.done(table)
    assert panel.label_choice.count() == 3
    assert not panel.shell.sections["Predicted labels"].shut
    # every gene, when you have chosen none
    module._set_mine([], "")
    assert panel.model.rowCount() == 100
    # your genes: typed into the module field
    first, second = table["gene"].iloc[0], table["gene"].iloc[2]
    module.field.setText(f"{first}, {second}")
    module._typed()
    assert set(panel.shown["gene"]) == {first, second} and len(panel.shown) == 4
    note = panel.note.text()
    assert first in note and "probably" in note and "Predictions, not findings" in note
    # label class and confidence filters
    panel.label_choice.setCurrentIndex(panel.label_choice.findData("hyperLOPIT niche"))
    assert set(panel.shown["label class"]) == {"hyperLOPIT niche"}
    panel.scope.setCurrentIndex(panel.scope.findData("all"))
    panel.threshold.setValue(0.8)
    assert (panel.shown["confidence"] >= 0.8).all() and len(panel.shown) < 50
    words = panel.shown["how far to trust it"].unique().tolist()
    assert words == ["about 9 in 10 right"]
    # the trust section: benchmark bands and the same check on this data
    text = panel.trust.toPlainText()
    assert "91%" in text and "same check on this data" in text and "hyperLOPIT niche" in text
    assert "always guessing the commonest label" in text
    # export what is shown, every column
    path = panel.export(str(tmp_path / "p.csv"))
    out = pd.read_csv(path)
    assert list(out.columns) == LP.COLUMNS and len(out) == len(panel.shown)
    # sorting the view and keeping a prediction as a claim
    panel.view.sortByColumn(LP.COLUMNS.index("confidence"), QtCore.Qt.SortOrder.AscendingOrder)
    assert panel.model.frame["confidence"].is_monotonic_increasing
    panel.view.selectRow(0)
    assert panel.keep_selected() == 1
    from parascape import kept_claims as KC
    assert (KC.claims()["method"] == "infer:label transfer").any()
    panel.threshold.setValue(0.0)
    panel.scope.setCurrentIndex(panel.scope.findData("yours"))
    panel.label_choice.setCurrentIndex(0)
