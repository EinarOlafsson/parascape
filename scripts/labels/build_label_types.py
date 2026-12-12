"""Build the label-type tables of ledger item 139 for T. gondii and P. falciparum.

Rules live in `parascape.label_types`; nothing is decided here. Writes, per organism (`tg_`, `pf_`), into
`parascape/data/label_types/`:

* `<sp>_label_types.parquet` -- long table, one row per labelled gene and label (value, category, provenance,
  species, strain, stage);
* `<sp>_label_catalogue.tsv` -- one row per label: type, evidence_category, provenance, context, rule,
  source_datasets, genes_labelled, genes_unlabelled, classes;
* `<sp>_circularity.tsv` -- per label, its source datasets and every feature column a model must not see;
* `<sp>_type_counts.tsv` -- per label type, genes labelled by exactly one category, by several, unlabelled.

The Tg counts also fold in the gene-graph labels (item 136; `--gene-graph`), so a type such as compartment
counts hyperLOPIT, papers and orthoLOPIT once.

    python -I scripts/labels/build_label_types.py [--gene-graph PATH]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from parascape import label_types as T  # noqa: E402

GG = "/media/carruthers/mnt2/parascape/ml136/gene_graph.npz"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gene-graph", default=GG, help="item-136 gene graph holding the Tg labels already built")
    ap.add_argument("--out", default=T.OUT_DIR)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    summary = {}
    for sp in (T.TG, T.PF):
        n = T.nodes(sp)
        labels = T.build(sp)
        if sp == T.TG:
            if not os.path.exists(a.gene_graph):
                raise SystemExit(f"no gene graph at {a.gene_graph}; pass --gene-graph")
            from parascape import gene_graph_dataset as D
            labels = T.from_gene_graph(D.load(a.gene_graph)) + labels
        p = sp.lower()
        T.long_table(labels).to_parquet(os.path.join(a.out, f"{p}_label_types.parquet"), index=False)
        T.catalogue(labels, len(n), sp, n.columns).to_csv(os.path.join(a.out, f"{p}_label_catalogue.tsv"),
                                                           sep="\t", index=False)
        T.circularity(labels, sp, n.columns).to_csv(os.path.join(a.out, f"{p}_circularity.tsv"), sep="\t", index=False)
        c = T.type_counts(T.membership(labels, n.index))
        c.insert(1, "universe", len(n))
        c.to_csv(os.path.join(a.out, f"{p}_type_counts.tsv"), sep="\t", index=False)
        summary[sp] = {"universe": len(n), "labels": len(labels), "types": len(c),
                       "labelled_per_type": dict(zip(c["type"], c["labelled"].astype(int)))}
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
