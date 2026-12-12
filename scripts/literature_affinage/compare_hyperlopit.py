"""Agreement of the literature compartment with hyperLOPIT, for genes that both place.

A secreted destination counts as its organelle of origin (PV lumen and PVM from dense granules, host
cytosol and host nucleus from rhoptries or dense granules), and the numbered hyperLOPIT sub-clusters
("rhoptries 1", "ER 2") as their organelle. Writes `tables/compartment_vs_hyperlopit.tsv` in the work
folder and prints the rate.

Two things the first version did not do:

- **Both organisms.** `pf` compares against the *P. falciparum* schizont hyperLOPIT map
  (`lopit_pf_location` of `pf_nodes.parquet`, Chisholm 2026), whose niches are the schizont's: it
  has no food vacuole, no Golgi and no dense granules, so a paper placing a protein there cannot
  agree with it and that is a property of the map, not a disagreement about the protein.
- **Per distance class.** Einar, 2026-12-10: "the closer the species is the more weight the
  orthology has". The last block of the output is the first check of that claim: the agreement of the
  orthology-transferred compartments, split by how far the species they were measured in sits from
  the reference (`phylo_distance` of the context table). It is computed on the CONTEXT rows rather
  than the per-gene labels, because a gene measured both here and elsewhere has an orthology context
  but a direct label, and those contexts are most of the evidence there is to check.
- **Per context** (item 134, 2026-12-11): the same agreement on the context rows grouped by
  distance class (every evidence type, so the reference strain is a row of its own), by strain and by
  stage, each group beside its own shuffled baseline; written to
  `tables/compartment_vs_hyperlopit_by_context.tsv` (groups of 5 rows or more are printed).
- **A baseline.** An agreement rate means nothing without the rate the same comparison gives when
  the labels are shuffled: with a handful of large niches, guessing agrees often. The shuffled rate
  is computed over the same genes (`SHUFFLES` permutations, fixed seed) and printed beside the real
  one, and the rates are reported for `direct` and `orthology` rows separately, because a label
  transferred from another species is a weaker claim about this one.

    python compare_hyperlopit.py WORK_FOLDER NODES_PARQUET [toxo|pf|pb]

The rodent arm takes a node table of PBANKA genes carrying `lopit_pf_location` of their one-to-one
*P. falciparum* orthologue (`scripts/literature_affinage/make_pb_lopit_nodes.py`), because
*P. berghei* has no hyperLOPIT map.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

#: How many label shuffles the baseline averages over, and the seed that fixes them.
SHUFFLES, SEED = 200, 0

ORIGIN = {"PV lumen": {"dense granules"}, "PVM": {"dense granules", "rhoptries"},
          "host cytosol": {"dense granules", "rhoptries"}, "host nucleus": {"dense granules", "rhoptries"},
          "cyst wall": {"dense granules"}, "conoid": {"apical"}, "apical annuli": {"IMC", "apical"},
          "basal complex": {"IMC"}}

#: The same rule for the *falciparum* schizont map. An exported protein is found by hyperLOPIT where it
#: ends up (the erythrocyte membrane or a Maurer cleft), so a paper naming the knob, the red-cell surface
#: or the host cytosol agrees with those niches; a vesicular secretory organelle the schizont map has no
#: niche of its own for (dense granules, exonemes, osmiophilic bodies, the Golgi) falls in with transport
#: vesicles. The food vacuole has no counterpart at all and is left to disagree.
ORIGIN_PF = {"knob": {"erythrocyte membrane", "Maurer's cleft"},
             "erythrocyte surface": {"erythrocyte membrane", "Maurer's cleft"},
             "host erythrocyte cytosol": {"erythrocyte membrane", "Maurer's cleft"},
             "PV lumen": {"PVM"},
             "dense granules": {"transport vesicles"}, "exonemes": {"transport vesicles"},
             "osmiophilic bodies": {"transport vesicles"}, "Golgi": {"transport vesicles"},
             "apical (unspecified)": {"rhoptries", "micronemes"},
             "nucleolus": {"nucleus", "nucleo-cytoplasm"},
             "cytostome": {"plasma membrane"}}

#: The rodent-malaria arm has no map of its own: the nearest is the *P. falciparum* schizont map,
#: reached through the one-to-one orthologue (`scripts/literature_affinage/stage5_orthologues_pb.py`
#: writes the pairs). So the falciparum rules apply, plus the places a BLOOD-STAGE map can have no
#: niche for: the liver stage and the mosquito stages. A liver-stage protein found at the hepatocyte
#: vacuole membrane is the same kind of claim as a blood-stage one at the PVM, and the sporozoite
#: surface is that stage's plasma membrane; the ookinete crystalloid and micropyle have no
#: counterpart at all and are left to disagree, as the food vacuole is on the falciparum arm.
ORIGIN_PB = dict(ORIGIN_PF)
ORIGIN_PB.update({"hepatocyte PVM": {"PVM"}, "hepatocyte PVM (liver-stage PVM)": {"PVM"},
                  "hepatocyte cytosol": {"erythrocyte membrane", "Maurer's cleft"},
                  "sporozoite surface": {"plasma membrane"},
                  "subpellicular microtubules": {"inner membrane complex"},
                  "apical complex of the sporozoite or ookinete": {"rhoptries", "micronemes"}})

ORIGIN_BY_ORGANISM = {"toxo": ORIGIN, "pf": ORIGIN_PF, "pb": ORIGIN_PB}


def coarse(label: str) -> str:
    """'rhoptries 1' -> 'rhoptries'."""
    return re.sub(r"\s+\d+$", "", str(label)).strip()


def options(lit: str) -> list:
    """The compartments a literature label offers: a tie is written "a | b" and counts if either agrees."""
    return [part.strip() for part in str(lit).split(" | ") if part.strip()]


def agrees(lit: str, lopit: str, organism: str = "toxo") -> bool:
    """Whether a literature compartment and a hyperLOPIT one name the same place.

    The *falciparum* reading rules have the readers write `nucleus 1`, `ER 1` or `micronemes 1` when the
    abstract shows the organelle without resolving which cluster of the map it is, so on that arm the
    number is dropped from BOTH sides. On the Toxoplasma arm only the map carries numbers.
    """
    lopit = coarse(lopit)
    origin = ORIGIN_BY_ORGANISM[organism]
    for one in options(lit):
        if organism == "pf":
            one = coarse(one)
        if one.lower() == lopit.lower() or lopit in origin.get(one, set()):
            return True
    return False


#: The organelle each fraction belongs to. Imaging rarely tells chromatin from the rest of the nucleus,
#: or the matrix from the membranes, so the organelle level is the fair comparison for a paper.
ORGANELLE = {"nucleus - chromatin": "nucleus", "nucleus - non-chromatin": "nucleus", "nucleolus": "nucleus",
             "mitochondrion - membranes": "mitochondrion", "mitochondrion - soluble": "mitochondrion",
             "PM - integral": "plasma membrane", "PM - peripheral": "plasma membrane",
             "40S ribosome": "cytosol", "60S ribosome": "cytosol", "19S proteasome": "cytosol",
             "20S proteasome": "cytosol"}

#: The same table for the *falciparum* map. Its niches ARE fractions: "nucleus 1" and "nucleus 2" are two
#: clusters of one nucleus (the trailing number is already dropped by `coarse`), and the ribosome, eIF3 and
#: proteasome niches are cytosolic machines, which is what a paper saying "cytosol" means. `nucleo-cytoplasm`
#: is a niche that spans both compartments, so it is its own organelle and agrees with neither on its own.
ORGANELLE_PF = {"nucleus - histones": "nucleus", "nucleolus": "nucleus",
                "ribosomes": "cytosol", "eIF3": "cytosol",
                "19s proteasome": "cytosol", "20s proteasome": "cytosol",
                "19S proteasome": "cytosol", "20S proteasome": "cytosol",
                "knob": "erythrocyte membrane", "erythrocyte surface": "erythrocyte membrane"}

ORGANELLE_BY_ORGANISM = {"toxo": ORGANELLE, "pf": ORGANELLE_PF, "pb": ORGANELLE_PF}


def same_organelle(lit: str, lopit: str, organism: str = "toxo") -> bool:
    """Agreement at the organelle level: fractions of one organelle count as one place."""
    if agrees(lit, lopit, organism):
        return True
    table = ORGANELLE_BY_ORGANISM[organism]
    b = table.get(coarse(lopit), coarse(lopit))
    for one in options(lit):
        a = table.get(one, coarse(one) if organism == "pf" else one)
        if a.lower() == b.lower():
            return True
    return False


def shuffled_rate(lit, lopit, organism: str, shuffles: int = SHUFFLES, seed: int = SEED) -> dict:
    """The agreement the same comparison gives when the paper labels are shuffled between the genes."""
    lit, lopit = np.asarray(lit, dtype=object), np.asarray(lopit, dtype=object)
    if not len(lit):
        return {"agree": None, "same_organelle": None}
    rng = np.random.default_rng(seed)
    a, o = [], []
    for _ in range(shuffles):
        mixed = rng.permutation(lit)
        a.append(np.mean([agrees(x, y, organism) for x, y in zip(mixed, lopit)]))
        o.append(np.mean([same_organelle(x, y, organism) for x, y in zip(mixed, lopit)]))
    return {"agree": round(100 * float(np.mean(a)), 1), "same_organelle": round(100 * float(np.mean(o)), 1)}


def by_distance(work: Path, nodes: pd.DataFrame, organism: str) -> dict:
    """Agreement of the transferred compartments per distance class, with how many rows each has."""
    path = work / "tables" / "literature_gene_contexts.parquet"
    if not path.exists():
        return {}
    c = pd.read_parquet(path)
    if "phylo_distance" not in c or "evidence_type" not in c:
        return {}
    c = c[c["evidence_type"].eq("orthology") & c["lit_compartment"].astype(str).ne("")]
    t = c.merge(nodes, on="gene_id", how="left")
    t = t[t["hyperlopit"].notna()]
    out = {}
    for distance, part in t.groupby("phylo_distance"):
        same = [same_organelle(a, b, organism) for a, b in zip(part["lit_compartment"], part["hyperlopit"])]
        out[str(distance)] = {"contexts": len(part), "genes": int(part["gene_id"].nunique()),
                              "weight": float(part["orthology_weight"].iloc[0]),
                              "same_organelle": int(sum(same)),
                              "same_organelle_percent": round(100 * sum(same) / len(part), 1)}
    return out


def context_agreement(contexts: pd.DataFrame, nodes: pd.DataFrame, organism: str, by: str,
                      shuffles: int = SHUFFLES) -> pd.DataFrame:
    """Organelle-level agreement of the CONTEXT rows (one per gene, species, strain and stage), grouped by `by`.

    Item 134, 2026-12-11: once each finding carries the strain and stage its paper used, the question is
    whether the paper labels agree with the map equally in every context -- in the reference strain
    and in another, in one lineage and another, in the tachyzoite and the bradyzoite. Each group is
    reported beside the same comparison with its labels shuffled among its own genes (`shuffles`
    permutations, fixed seed), because a group of a few large compartments agrees often by chance.
    `nodes` has `gene_id` and `hyperlopit`.
    """
    c = contexts[contexts["lit_compartment"].astype(str).ne("")]
    t = c.merge(nodes, on="gene_id", how="inner")
    t = t[t["hyperlopit"].notna() & t["hyperlopit"].astype(str).ne("unassigned")]
    rows = []
    for value, part in t.groupby(by, dropna=False):
        same = [same_organelle(a, b, organism) for a, b in zip(part["lit_compartment"], part["hyperlopit"])]
        null = shuffled_rate(part["lit_compartment"].to_numpy(), part["hyperlopit"].to_numpy(), organism,
                             shuffles=shuffles)
        rows.append({by: value, "contexts": len(part), "genes": int(part["gene_id"].nunique()),
                     "same_organelle": int(sum(same)),
                     "same_organelle_percent": round(100 * sum(same) / len(part), 1),
                     "same_organelle_percent_shuffled": null["same_organelle"],
                     "orthology_weight": float(part["orthology_weight"].max()) if "orthology_weight" in part else None})
    return pd.DataFrame(rows)


def _by_context(work: Path, nodes: pd.DataFrame, organism: str) -> dict:
    """`context_agreement` by distance class (all evidence types), by strain and by stage; also written as TSV."""
    path = work / "tables" / "literature_gene_contexts.parquet"
    if not path.exists():
        return {}
    c = pd.read_parquet(path)
    out, frames = {}, []
    for by in ("phylo_distance", "strain", "stage"):
        if by not in c:
            continue
        a = context_agreement(c, nodes, organism, by)
        frames.append(a.rename(columns={by: "value"}).assign(grouped_by=by))
        out[by] = {str(r["value"] if "value" in r else r[by]): {k: r[k] for k in ("contexts", "same_organelle_percent",
                                                                                 "same_organelle_percent_shuffled")}
                   for r in a.rename(columns={by: "value"}).to_dict("records") if r["contexts"] >= 5}
    if frames:
        pd.concat(frames).to_csv(work / "tables" / "compartment_vs_hyperlopit_by_context.tsv", sep="\t", index=False)
    return out


def main(argv=None) -> int:
    """Compare and write the table."""
    args = sys.argv[1:] if argv is None else argv
    if not 2 <= len(args) <= 3:
        raise SystemExit(__doc__)
    work = Path(args[0])
    organism = args[2] if len(args) > 2 else "toxo"
    # Each arm keeps its own hyperLOPIT column: `compartment` is the Barylyuk Toxoplasma map,
    # `lopit_pf_location` the falciparum schizont map.
    column = "compartment" if organism == "toxo" else "lopit_pf_location"
    # the pb arm uses the falciparum map's column too, carried onto PBANKA ids before this is called
    nodes = pd.read_parquet(args[1], columns=["gene_id", column])
    labels = pd.read_parquet(work / "tables" / "literature_gene_labels.parquet")
    keep = ["gene_id", "lit_compartment"] + [c for c in ("lit_evidence_type",) if c in labels]
    t = labels[labels["lit_compartment"].astype(str).ne("")][keep].merge(
        nodes.rename(columns={column: "hyperlopit"}), on="gene_id", how="left")
    t["hyperlopit"] = t["hyperlopit"].fillna("unassigned").astype(str)
    if "lit_evidence_type" not in t:
        t["lit_evidence_type"] = "direct"
    both = t[t["hyperlopit"].ne("unassigned")].copy()
    both["agree"] = [agrees(a, b, organism) for a, b in zip(both["lit_compartment"], both["hyperlopit"])]
    both["same_organelle"] = [same_organelle(a, b, organism)
                              for a, b in zip(both["lit_compartment"], both["hyperlopit"])]
    t = t.merge(both[["gene_id", "agree", "same_organelle"]], on="gene_id", how="left")
    t.to_csv(work / "tables" / "compartment_vs_hyperlopit.tsv", sep="\t", index=False)
    off = both[~both["same_organelle"]]
    pairs = (off.assign(h=off["hyperlopit"].map(coarse)).groupby(["lit_compartment", "h"]).size()
             .sort_values(ascending=False).head(8))

    def rates(part: pd.DataFrame) -> dict:
        """The two agreement rates of one group of genes, each beside its shuffled baseline."""
        if not len(part):
            return {"genes": 0}
        null = shuffled_rate(part["lit_compartment"].to_numpy(), part["hyperlopit"].to_numpy(), organism)
        return {"genes": len(part),
                "agree": int(part["agree"].sum()),
                "agree_percent": round(100 * part["agree"].mean(), 1),
                "agree_percent_shuffled": null["agree"],
                "same_organelle": int(part["same_organelle"].sum()),
                "same_organelle_percent": round(100 * part["same_organelle"].mean(), 1),
                "same_organelle_percent_shuffled": null["same_organelle"]}

    out = {"organism": organism, "hyperlopit_column": column,
           "placed_by_papers": len(t), "both_place": len(both),
           **rates(both),
           # Reported apart, not pooled: a compartment measured on another species' orthologue is a
           # weaker claim about this gene, and pooling it would hide how much weaker.
           "by_evidence": {kind: rates(part) for kind, part in both.groupby("lit_evidence_type")},
           "orthology_by_distance": by_distance(
               work, nodes.rename(columns={column: "hyperlopit"}), organism),
           "by_context": _by_context(work, nodes.rename(columns={column: "hyperlopit"}), organism),
           "papers_only": int((t["hyperlopit"] == "unassigned").sum()),
           "commonest_disagreements": {f"{a} | {b}": int(n) for (a, b), n in pairs.items()}}
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
