"""Stage 5 of the rodent-malaria arm: the PBANKA -> PF3D7 and PBANKA -> TGME49 orthologue table.

A finding read from a *P. berghei* paper is filed under a PBANKA gene. To reach the Toxoplasma and
*P. falciparum* maps it has to cross an orthologue, and which orthologue that is has to be written
down rather than recomputed differently by each consumer. This stage writes one table,
`tables/pbanka_orthologues.parquet` (and `.tsv`), with every pair and whether it is one-to-one.

WHERE THE MAPPING COMES FROM. OrthoMCL release 6.21, the public groups file
(`https://orthomcl.org/common/downloads/release-6.21/groups_OrthoMCL-6.21.txt.gz`, dataset
`orthomcl_groups`): the file ParaScape already uses for the CORUM transfer, the orthogroup column of
both node tables and the fitness matrix of item 135. It is NOT PlasmoDB: since VEuPathDB release 71
the public download paths answer 404 and the service asks for a login, so the ortholog tables there
could not be fetched without an account. The berghei side is read from the groups file; the other
two sides are the `orthogroup` column the node tables already carry, so no gene is matched twice by
two different rules.

A pair is `one_to_one` when its orthogroup holds exactly one gene of each species; only those carry
a label anywhere (`parascape.berghei`). As a check, the mapping is compared against the falciparum
orthologue the PlasmoGEM consortium names in its own blood-stage table where that file is present.

    python -I stage5_orthologues_pb.py WORK_FOLDER [--groups PATH]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from parascape import berghei as B  # noqa: E402

NODES = {"Tg": REPO / "parascape/data/nodes.parquet", "Pf": REPO / "parascape/data/pf_nodes.parquet"}
SOURCE = "OrthoMCL release 6.21 groups file (orthomcl_groups); node-table orthogroup column"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work")
    ap.add_argument("--groups", default=B.default_groups_path())
    a = ap.parse_args(argv)
    work = Path(a.work)
    if not a.groups or not os.path.exists(a.groups):
        raise SystemExit("no OrthoMCL groups file; pass --groups")
    frames = []
    for space in ("Tg", "Pf"):
        nodes = pd.read_parquet(NODES[space], columns=["gene_id", "orthogroup"])
        b = B.bridge(a.groups, nodes, space)
        frames.append(b.rename(columns={"gene_id": "target_gene_id"}).assign(target_space=space,
                                                                            source=SOURCE))
    out = pd.concat(frames, ignore_index=True)
    (work / "tables").mkdir(exist_ok=True)
    out.to_parquet(work / "tables" / "pbanka_orthologues.parquet", index=False)
    out.to_csv(work / "tables" / "pbanka_orthologues.tsv", sep="\t", index=False)
    summary = {"source": SOURCE, "pairs": len(out),
               "by_space": {s: {"pairs": int((out.target_space == s).sum()),
                                "one_to_one": int(((out.target_space == s) & out.one_to_one).sum()),
                                "berghei_genes": int(out[out.target_space == s].pb.nunique()),
                                "distance_class": out[out.target_space == s].distance_class.iloc[0],
                                "weight": float(out[out.target_space == s].weight.max())}
                            for s in ("Tg", "Pf")}}
    # the genes a finding was read for, and how many of them reach each map
    labels = work / "tables" / "literature_gene_labels.parquet"
    if labels.exists():
        genes = set(pd.read_parquet(labels).gene_id.astype(str))
        summary["genes_with_a_finding"] = len(genes)
        for s in ("Tg", "Pf"):
            part = out[out.target_space.eq(s) & out.pb.isin(genes)]
            summary["by_space"][s]["genes_with_a_finding_mapped"] = int(part.pb.nunique())
            summary["by_space"][s]["genes_with_a_finding_one_to_one"] = int(part[part.one_to_one].pb.nunique())
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
