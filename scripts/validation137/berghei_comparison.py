"""Ledger 138 step 3: Toxoplasma calls against *P. berghei*, beside the same check against *P. falciparum*.

Einar, 2026-12-12: "why do you compare to p.f. Most studies are on berghei right?" So the cross-species
validation of item 137 is run a second time with the rodent parasite as the other species, and both
are reported in one table so the figure can put them side by side.

Two scores, each against the same comparison with the other species labels shuffled among the same
genes. Every number comes from `parascape.berghei`; this file only loads and writes.

1. Toxoplasma place calls (hyperLOPIT niche, and the compartment its own papers show) against the
   compartment the other species single-gene literature shows for the ONE-TO-ONE orthologue.
2. The Toxoplasma CRISPR fitness score against the PlasmoGEM blood-stage class of the one-to-one
   *P. berghei* orthologue, as the fitness distribution per class and as the concordance of the two
   required calls.

    python -I berghei_comparison.py --out OUT [--groups PATH]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import berghei as B  # noqa: E402
from parascape import computational_validation as CV  # noqa: E402
from parascape import plasmogem_labels as PG  # noqa: E402

#: The frozen paper release the item-137 validation scores (calls and certainty of the same run).
C = "/media/carruthers/mnt2/parascape/candidate_c500_2026_12_08"
#: The literature arms. The rodent tables are read from the work folder until the release build holds
#: them; `--lit-pb` points elsewhere once they ship in `parascape/data/literature_affinage_pb/`.
LIT_PB = os.path.join(ROOT, "parascape/data/literature_affinage_pb")
LIT_PB_WORK = "/media/carruthers/mnt2/parascape/affinage_pb/tables"
LIT_PF = os.path.join(ROOT, "parascape/data/literature_affinage_pf")
PLACE_LABELS = ("hyperLOPIT niche", "compartment (papers)")
FITNESS = "fit_invitro_hff"


def load_calls() -> pd.DataFrame:
    d = os.path.join(C, "paper_figs_v16/data")
    calls = CV.paper_calls(pd.read_csv(os.path.join(d, "all_calls.csv.gz")),
                           pd.read_csv(os.path.join(d, "call_certainty.csv")))
    return calls[calls["label"].isin(PLACE_LABELS)]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    ap.add_argument("--groups", default=B.default_groups_path())
    ap.add_argument("--lit-pb", default=LIT_PB if os.path.exists(LIT_PB) else LIT_PB_WORK)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    calls = load_calls()
    tg = pd.read_parquet(os.path.join(ROOT, "parascape/data/nodes.parquet"),
                         columns=["gene_id", "orthogroup", FITNESS])
    pf = pd.read_parquet(os.path.join(ROOT, "parascape/data/pf_nodes.parquet"),
                         columns=["gene_id", "orthogroup"])

    # 1. places, both species, same rule
    pb_bridge = B.bridge(a.groups, tg[["gene_id", "orthogroup"]], "Tg")
    pb_places = B.berghei_places(pd.read_parquet(os.path.join(a.lit_pb, "literature_gene_contexts.parquet")))
    pf_places = B.berghei_places(pd.read_parquet(os.path.join(LIT_PF, "literature_gene_contexts.parquet")))
    pf_pairs = CV.orthology_pairs(tg[["gene_id", "orthogroup"]], pf).rename(columns={"tg": "gene_id"})
    rows = []
    for species, places, pairs, col in (("P. berghei", pb_places, pb_bridge, "pb"),
                                        ("P. falciparum", pf_places, pf_pairs, "pf")):
        # Both pairings are reported: the one-to-one orthologues, which is the claim a reader can
        # check gene by gene, and every orthologue of the group, which tests more calls at the cost
        # of a label that may belong to a paralogue. Neither is chosen here.
        for one_to_one in (True, False):
            t = B.compare_places(calls, places, pairs, one_to_one=one_to_one, source_col=col)
            if len(t):
                rows.append(t.assign(other_species=species,
                                     orthologues="one-to-one" if one_to_one else "all in the orthogroup",
                                     distance_class="outside Plasmodium"))
    P = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    P.to_csv(os.path.join(a.out, "places_vs_other_species.csv"), index=False)

    # 2. fitness against the PlasmoGEM blood-stage class
    long = PG.read()
    per_class, conc = B.fitness_concordance(tg[["gene_id", FITNESS]], long, pb_bridge, column=FITNESS)
    per_class.to_csv(os.path.join(a.out, "fitness_by_plasmogem_class.csv"), index=False)
    conc.to_csv(os.path.join(a.out, "fitness_concordance.csv"), index=False)

    summary = {"calls_scored": int(len(calls)),
               "pb_one_to_one_with_toxo": int(pb_bridge["one_to_one"].sum()),
               "pb_genes_with_a_literature_compartment": int(len(pb_places)),
               "pf_genes_with_a_literature_compartment": int(len(pf_places)),
               "places": P.to_dict("records"), "fitness_per_class": per_class.to_dict("records"),
               "fitness_concordance": conc.to_dict("records")}
    json.dump(summary, open(os.path.join(a.out, "summary.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
