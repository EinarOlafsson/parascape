"""Build the PlasmoGEM life-cycle labels and their orthologue transfers (ledger item 138, step 2).

Reads the PlasmoGEM deposit already in the release (`parascape/data/deposit_plasmogem_phenotypes.tsv`,
fetched by `scripts/fetch_plasmogem_phenotypes.py` from the database public API) and the OrthoMCL 6.21
groups file, and writes the long label table
`parascape/data/plasmogem_labels/plasmogem_lifecycle_labels.parquet`: one row per gene AND
life-cycle step for the native *P. berghei* genes and for their one-to-one Toxoplasma and
*P. falciparum* orthologues. The rules are in `parascape.plasmogem_labels`; nothing is decided here.

    python -I scripts/labels/build_plasmogem_labels.py [--groups PATH]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from parascape import berghei as B  # noqa: E402
from parascape import plasmogem_labels as PG  # noqa: E402

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DEPOSIT = os.path.join(REPO, "parascape", "data", "deposit_plasmogem_phenotypes.tsv")
NODES = {"Tg": os.path.join(REPO, "parascape", "data", "nodes.parquet"),
         "Pf": os.path.join(REPO, "parascape", "data", "pf_nodes.parquet")}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--groups", default=B.default_groups_path(), help="OrthoMCL 6.21 groups file")
    ap.add_argument("--out", default=PG.TABLE)
    a = ap.parse_args(argv)
    if not a.groups or not os.path.exists(a.groups):
        raise SystemExit("no OrthoMCL groups file; pass --groups")
    deposit = pd.read_csv(DEPOSIT, sep="\t", dtype=str)
    native = PG.long_native(deposit)
    parts, summary = [native], {"Pb": {"genes": int(native.gene_id.nunique()), "rows": len(native)}}
    for space in ("Tg", "Pf"):
        nodes = pd.read_parquet(NODES[space], columns=["gene_id", "orthogroup"])
        bridge = B.bridge(a.groups, nodes, space)
        distance, weight = B.DISTANCE[space]
        t = PG.transfer(native, bridge, space, distance, weight)
        parts.append(t)
        summary[space] = {"genes": int(t.gene_id.nunique()), "rows": len(t),
                          "one_to_one_pairs": int(bridge.one_to_one.sum()),
                          "distance_class": distance, "weight": weight}
    out = pd.concat(parts, ignore_index=True)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    out.to_parquet(a.out, index=False)
    summary["labelled_rows_by_class"] = out.phenotype.value_counts(dropna=True).to_dict()
    summary["unlabelled_rows"] = int(out.phenotype.isna().sum())
    summary["by_step"] = {s.key: int(out[out.step.eq(s.key) & out.phenotype.notna() & out.space.eq("Pb")].shape[0])
                          for s in PG.STEPS}
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
