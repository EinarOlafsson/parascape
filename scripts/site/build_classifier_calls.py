"""The logistic-regression arm of Infer for the network page: `classifier.json` (ledger 136, 2026-12-11).

Writes only. The calls come from `parascape.gene_graph_benchmark.logistic_calls` (`methods.logistic_proba`, the
learner the benchmark scored) and "how often such calls are right" from `gene_graph_benchmark.certainty_bins`
(held-out genes, every seed). Only the labels where the arm passed the keep rule (`kept_all_methods.csv`,
method logreg, from `gene_graph_benchmark.kept`) are written; the page shows them in the gene card's
Inference section as the evidence source "classifier (logistic)".

    python scripts/site/build_classifier_calls.py --run /media/carruthers/mnt2/parascape/ml136/run \
        --sealed SITE/protected/parascape-network/assets/sealed
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from parascape import gene_graph_benchmark as B  # noqa: E402
from parascape import gene_graph_dataset as G  # noqa: E402


#: Labels every gene has one value of (a place, a cell-cycle phase). A membership label (KEGG pathway, CORUM
#: complex) is held by a minority of genes, and its certainty -- the chance the call is right FOR A MEMBER --
#: says nothing about a gene outside every pathway, so the page would show a confident pathway for a gene that
#: has none (checked on the rendered card, 2026-12-11). Those labels are not written even when they pass.
EVERY_GENE_HAS_ONE = ("hyperLOPIT niche", "compartment (papers)", "cell-cycle phase",
                      "hyperLOPIT niche (copied by orthology)")


def build(run: str, sealed: str, bundle: str, write_to: str | None = None) -> dict:
    gg = G.load(bundle)
    K = pd.read_csv(os.path.join(run, "kept_all_methods.csv"))
    kept = K[(K["method"] == "logreg") & K["kept"]]["label"].tolist()
    page = json.load(open(os.path.join(sealed, "labels.json")))
    page_labels = {x["name"] for x in page["labels"]}
    kept = [lab for lab in kept if lab in gg.labels and lab in page_labels and lab in EVERY_GENE_HAS_ONE]
    # gene order of the page: its gene table (assets/nodes.json, next to the sealed folder)
    nodes = json.load(open(os.path.join(os.path.dirname(os.path.normpath(sealed)), "nodes.json")))
    genes = [str(g) for g in nodes["cols"]["ids"]]
    if len(genes) != page["genes"]:
        raise ValueError(f"nodes.json has {len(genes)} genes, labels.json {page['genes']}")
    bins = B.certainty_bins(gg, run, "logreg", "held-out", kept)
    out = {"source": B.LOGISTIC_SOURCE,
           "how": ("per-label logistic regression on every data type (parascape.methods.logistic_proba); a "
                   "known gene's call is made with its gene family held out; certainty = isotonic map of "
                   "out-of-fold confidence to being right; 'right' = how often calls in that certainty band "
                   "were right on the 1,626 held-out genes over 5 seeds (ledger 136)"),
           "labels": []}
    for lab in kept:
        c = B.logistic_calls(gg, lab).set_index("gene").reindex(genes)
        classes = sorted(pd.unique(c["predicted"].dropna().astype(str)))
        index = {v: i for i, v in enumerate(classes)}
        b = bins[bins["label"] == lab]
        out["labels"].append({
            "name": lab, "classes": classes,
            "i": [index.get(str(v), -1) if pd.notna(v) else -1 for v in c["predicted"]],
            "c": [int(round(100 * float(x))) if pd.notna(x) else -1 for x in c["certainty"]],
            "bins": [{"low": float(r.low), "high": float(r.high), "calls": int(r.calls), "right": int(r.right)}
                     for r in b.itertuples()]})
    os.makedirs(write_to or sealed, exist_ok=True)
    with open(os.path.join(write_to or sealed, "classifier.json"), "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    return {"labels": kept, "genes": len(genes)}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--sealed", required=True)
    ap.add_argument("--bundle", default=os.path.join(G.DEFAULT_OUT, "gene_graph.npz"))
    ap.add_argument("--write-to", default=None, help="folder for classifier.json (default: the sealed folder)")
    a = ap.parse_args(argv)
    print(build(a.run, a.sealed, a.bundle, a.write_to))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
