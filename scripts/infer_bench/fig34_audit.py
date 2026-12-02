"""Novelty audit of earlier candidate lists (Einar 2026-12-02): every candidate of figure 3 v14 (secretory
compartments, Table S2) and v15 (findings, host-facing calls) classified by inference_findings.novelty_class
against the current ToxoDB annotation snapshot, and checked for the integration-only criterion of v16.

    python -I fig34_audit.py
"""
from __future__ import annotations

import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from parascape import inference_findings as IF  # noqa: E402

V16 = "/media/carruthers/mnt2/parascape/paper_figs_v16"
ANN = os.path.join(os.path.dirname(os.path.dirname(HERE)), "parascape", "data", "toxodb_annotation")
LISTS = {"v14 secretory (Table S2)": ("/media/carruthers/mnt2/parascape/cluster_fig_v14/supp_table_S2_secretory_candidates.csv",
                                      "hyperLOPIT niche", "predicted"),
         "v15 findings (Table S5)": ("/media/carruthers/mnt2/parascape/paper_figs_v15/supp_table_S5_new_findings.csv", None, "predicted"),
         "v15 host-facing (Table S7)": ("/media/carruthers/mnt2/parascape/paper_figs_v15/supp_table_S7_host_facing_candidates.csv",
                                        "host-facing (papers)", "predicted")}
KINDS = {"hyperLOPIT niche": "compartment", "compartment (papers)": "compartment",
         "complex (CORUM human, copied by orthology)": "complex", "KEGG pathway (copied by orthology)": "pathway",
         "interaction module (STRING, measured in Toxoplasma)": "interaction module",
         "interaction module (STRING, copied by orthology)": "interaction module",
         "enzymatic function (EC class)": "enzyme class", "host-facing (papers)": "host-facing"}


def main() -> int:
    rd = lambda f: pd.read_csv(os.path.join(ANN, f), sep="\t", dtype=str, quoting=3)  # noqa: E731
    A = rd("gene_annotation.tsv.gz").drop_duplicates("Gene ID").set_index("Gene ID")
    GO = rd("go_terms.tsv.gz")
    GO = GO[GO["Is Not"].fillna("") == ""]
    go_by = {g: list(zip(d["Ontology"], d["GO Term Name"], d["Evidence Code"])) for g, d in GO.groupby("Gene ID")}
    PR = rd("products.tsv.gz")
    pr_by = {g: list(zip(d["Product"], d["Evidence Code"], d["Assigned By"])) for g, d in PR.groupby("Gene ID")}
    UC = rd("user_comments.tsv.gz")
    uc_by = {g: list(zip(d["Headline"], d["PubMed ID(s)"])) for g, d in UC.groupby("Gene ID")}
    C = pd.read_csv(os.path.join(V16, "data", "confident_calls_scored.csv"), low_memory=False)
    io = C.set_index(["gene_id", "label"])["integration_only"].to_dict()
    known = C.set_index(["gene_id", "label", "predicted"])["verdict"].to_dict()
    rows = []
    for name, (path, lab, col) in LISTS.items():
        T = pd.read_csv(path, low_memory=False)
        for _, r in T.iterrows():
            label = lab or r["label"]
            g = r["gene_id"]
            ec = f"{A['EC numbers'].get(g, 'N/A')};{A['EC numbers from OrthoMCL'].get(g, 'N/A')}"
            v = known.get((g, label, r[col]))
            src = "main stage"
            if v is None:
                v = IF.annotation_verdict(KINDS[label], r[col], pr_by.get(g, []), A["Gene Name or Symbol"].get(g),
                                          go_by.get(g, []), uc_by.get(g, []), ec)[0]
                src = "audit"
            rows.append({"list": name, "gene_id": g, "label": label, "predicted": r[col], "verdict": v, "from": src,
                         "toxodb_product": A["Product Description"].get(g),
                         "integration_only": bool(io.get((g, label), False))})
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(V16, "audit_earlier_candidates.csv"), index=False)
    S = R.groupby(["list", "verdict"]).size().unstack(fill_value=0)
    S["new and integration-only"] = R[(R["verdict"] == "new") & R["integration_only"]].groupby("list").size()
    print(S.fillna(0).astype(int).to_string())
    print(R[R["gene_id"].isin(["TGME49_201390", "TGME49_217820"])][["list", "gene_id", "label", "verdict"]].to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
