"""Function-class precedence, domain summary and structural naming on synthetic rows."""
from __future__ import annotations

import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from parascape import gene_class_labels as g


def cls(product="", desc="", ec=""):
    return g.classify_function(product, desc, ec)


def test_function_precedence():
    assert cls("ROP18 kinase", "Protein kinase domain", "2.7.11.1 (kinase)") == "rhoptry/microneme/dense-granule secreted"
    assert cls("MIC2", "", "") == "rhoptry/microneme/dense-granule secreted"
    assert cls("hypothetical protein", "Protein kinase domain", "2.7.11.1 (x)") == "kinase"
    assert cls("pyruvate kinase", "Pyruvate kinase", "2.7.1.40 (Pyruvate kinase)") == "metabolic enzyme"
    assert cls("PP2C protein phosphatase", "", "") == "phosphatase"
    assert cls("E3 ubiquitin ligase with peptidase", "", "") == "ubiquitin system"
    assert cls("subtilisin SUB1", "", "3.4.21.62 (x)") == "protease/peptidase"
    assert cls("heat shock protein 70", "", "") == "chaperone/heat shock"
    assert cls("AP2 domain transcription factor AP2IX-9", "", "") == "transcription factor/AP2"
    assert cls("RNA recognition motif-containing protein", "", "") == "RNA-binding"
    assert cls("ABC transporter", "", "") == "transporter/channel"
    assert cls("alpha tubulin", "", "") == "cytoskeleton/motor"
    assert cls("40S ribosomal protein S3", "", "") == "translation"
    assert cls("dehydrogenase", "", "1.1.1.1 (alcohol dehydrogenase)") == "metabolic enzyme"
    assert cls("SAG-related thing", "Some domain", "") in ("other", "rhoptry/microneme/dense-granule secreted")
    assert cls("hypothetical protein", "", "") == "unknown"
    assert cls(None, None, None) == "unknown"


def _nodes():
    rows = [(f"G{i}", "IPR1;IPR2", "Fam A;Fam B", "PF1") for i in range(6)]       # IPR1/IPR2 in 6 genes
    rows += [("G6", "IPR2;IPR3", "Fam B;Fam C", ""), ("G7", "IPR9", "Rare", ""), ("G8", "", "", "")]
    return pd.DataFrame(rows, columns=["gene_id", "interpro_id", "interpro_desc", "pfam_id"])


def test_domain_summary():
    n = _nodes()
    long = g.domain_long(n)
    assert {"gene_id", "domain_id", "domain_name"} <= set(long.columns)
    s = g.domain_summary(n).set_index("gene_id")["value"]
    assert s["G0"] == "Fam B" and s["G6"] == "Fam B"   # IPR2 (7 genes) beats IPR1 (6)
    assert s["G7"] == "other domain" and s["G8"] is None


def test_structural_naming_and_small():
    n = pd.DataFrame({"gene_id": [f"G{i}" for i in range(8)],
                      "interpro_desc": ["Kinase domain"] * 5 + ["", "", ""], "product": [""] * 8})
    cl = pd.DataFrame({"rep": ["G0"] * 5 + ["G5"] * 2 + ["G7"], "member": [f"G{i}" for i in range(8)]})
    out = g.structural_labels(n, cl, {"G0": 90.0, "G1": 40.0}).set_index("gene_id")
    assert out.at["G0", "value"].startswith("kinase")
    assert out.at["G5", "value"] == "singleton/small" and out.at["G7", "value"] == "singleton/small"
    assert bool(out.at["G1", "low_plddt"]) and not bool(out.at["G0", "low_plddt"])


def test_stage_none():
    n = pd.DataFrame({"gene_id": ["a", "b"], "stage_enriched_derived": ["oocyst", None],
                      "stage_margin_derived": [1.2, None]})
    out = g.stage_labels(n)
    assert out["value"].tolist() == ["oocyst", None]
