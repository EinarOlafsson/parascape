"""The hyperLOPIT column a *P. berghei* gene can be compared against, for `compare_hyperlopit.py`.

*P. berghei* has no hyperLOPIT map. The nearest is the *P. falciparum* schizont map (Chisholm et al.
2026), which the rodent reading rules already borrow their compartment names from, so the agreement
check of the other two arms is run here against that map carried onto the ONE-TO-ONE orthologue
(OrthoMCL 6.21; `stage5_orthologues_pb.py` writes the pairs). The result is a claim about the
orthologue on BOTH sides, which is why it is a check of the reading and not a label anywhere.

    python -I make_pb_lopit_nodes.py OUT.parquet [--groups PATH]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from parascape import berghei as B  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out")
    ap.add_argument("--groups", default=B.default_groups_path())
    a = ap.parse_args(argv)
    pf = pd.read_parquet(REPO / "parascape/data/pf_nodes.parquet",
                         columns=["gene_id", "orthogroup", "lopit_pf_location"])
    bridge = B.bridge(a.groups, pf[["gene_id", "orthogroup"]], "Pf")
    one = bridge[bridge["one_to_one"]][["pb", "gene_id"]]
    m = one.merge(pf[["gene_id", "lopit_pf_location"]], on="gene_id")
    out = m[["pb", "lopit_pf_location"]].rename(columns={"pb": "gene_id"})
    out.to_parquet(a.out, index=False)
    placed = out["lopit_pf_location"].notna() & out["lopit_pf_location"].astype(str).ne("unassigned")
    print(f"{len(out):,} berghei genes with a one-to-one falciparum orthologue, "
          f"{int(placed.sum()):,} of them placed by the falciparum map -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
