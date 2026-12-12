"""PlasmoGEM knockout phenotypes across the malaria life cycle, as labels (ledger item 138).

Einar, 2026-12-12: "why do you compare to p.f. Most studies are on berghei right?" *P. berghei* is
where malaria reverse genetics is done, and PlasmoGEM is that work at genome scale: barcoded
knockout vectors scored through the blood stage (Bushell et al., Cell 2017), the mosquito and the
liver (Stanway et al., Cell 2019), gametocyte development (Russell et al., Cell Host Microbe 2023)
and single-sex fertility (Sayers et al., Cell Systems 2024). The measurements are already in
ParaScape as the *P. berghei* columns of `deposit_plasmogem_phenotypes.tsv` (datasets
`pb_plasmogem_*`). This module turns them into LABELS -- one three-class call per life-cycle step --
and carries them onto the *T. gondii* and *P. falciparum* orthologues.

## The three classes, and what is deliberately not labelled

- `essential`: the knockout cannot be made, or the step is measurably lost (the blood-stage class
  `Essential`; `Reduced` at any later step);
- `slow`: the knockout lives but grows measurably slower. Only the blood stage measures a rate, so
  only the blood stage has this class;
- `dispensable`: the gene can be lost with no measured cost at that step (`Dispensable`, or
  `Not reduced`).

`Insufficient data`, `No power` and `No data` are the screen declining to answer, and they are left
UNLABELLED. Reading "no power" as "not reduced" would turn the limit of a screen into a biological
claim, and for the mosquito and liver steps that is a third to a half of the genes measured. The
verbatim call is kept beside the class so a reader can see which it was.

The blood-stage class `Fast` (two genes, which grow faster without the gene) is labelled
`dispensable`: the gene can be lost. Its verbatim call says what else was seen.

## Orthology, and what a transferred label claims

A phenotype measured in *P. berghei* is a claim about the berghei gene. Carried onto a Toxoplasma or
a falciparum gene it is a claim about the ORTHOLOGUE, which is why every transferred row keeps
`evidence_type = "orthology"`, the species it was measured in, the item-134 ordered distance class
of that species from the target and its weight -- `rodent-infecting Plasmodium` (0.4) for
*P. falciparum* and `outside Plasmodium` (0.2) for *T. gondii*, the same classes
`scripts/literature_affinage/stage3_tables.py` and `parascape.fitness_inference` record. The weight
is recorded and applied nowhere, as everywhere else since item 134: what it is worth is for a
benchmark to measure.

Only ONE-TO-ONE orthologues carry a label (`parascape.berghei.bridge`). A group with paralogues on
either side names no single orthologue, and taking the first would be a guess dressed as a mapping.

The long table (`data/plasmogem_labels/plasmogem_lifecycle_labels.parquet`, written by
`scripts/labels/build_plasmogem_labels.py`) has one row per gene AND life-cycle step, for all three
spaces: the native *P. berghei* rows (`space = "Pb"`, `evidence_type = "direct"`) and the
transferred ones. `labels(space)` reshapes it into one column per step for the node table and the
label catalogue.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import pandas as pd

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
ROOT = os.path.join(DATA, "plasmogem_labels")
TABLE = os.path.join(ROOT, "plasmogem_lifecycle_labels.parquet")

ESSENTIAL, SLOW, DISPENSABLE = "essential", "slow", "dispensable"

#: What a verbatim PlasmoGEM call becomes. A call missing from here is left unlabelled on purpose
#: (`Insufficient data`, `No power`, `No data`): the screen could not answer.
CLASS_OF = {"Essential": ESSENTIAL, "Slow": SLOW, "Dispensable": DISPENSABLE, "Fast": DISPENSABLE,
            "Reduced": ESSENTIAL, "Not reduced": DISPENSABLE}


@dataclass(frozen=True)
class Step:
    """One life-cycle step PlasmoGEM scores: its columns in the deposit and the dataset it comes from."""
    key: str                # label suffix, e.g. "blood"
    column: str             # the verbatim call column of the deposit
    dataset: str            # the registered dataset the measurement belongs to
    display: str            # the step as the catalogue names it
    measures: str           # what the screen measured, in plain words


#: The eight PlasmoGEM conditions, in life-cycle order (item 135 counts the same eight).
STEPS = (
    Step("blood", "pgem_blood_call", "pb_plasmogem_blood", "blood stage",
         "relative growth of the knockout through asexual blood-stage replication"),
    Step("male_gametocyte", "pgem_male_gametocyte_call", "pb_plasmogem_gametocyte",
         "male gametocytes", "male gametocyte abundance, by a sex-specific reporter"),
    Step("female_gametocyte", "pgem_female_gametocyte_call", "pb_plasmogem_gametocyte",
         "female gametocytes", "female gametocyte abundance, by a sex-specific reporter"),
    Step("male_fertility", "pgem_male_fertility_call", "pb_plasmogem_fertility", "male fertility",
         "oocysts fathered by a male-only mutagenised line crossed to wild-type females"),
    Step("female_fertility", "pgem_female_fertility_call", "pb_plasmogem_fertility",
         "female fertility",
         "oocysts mothered by a female-only mutagenised line crossed to wild-type males"),
    Step("oocyst", "pgem_oocyst_call", "pb_plasmogem_transmission", "midgut oocyst",
         "blood stage to midgut oocyst in the mosquito"),
    Step("sporozoite", "pgem_sporozoite_call", "pb_plasmogem_transmission", "salivary sporozoite",
         "oocyst to salivary-gland sporozoite"),
    Step("liver", "pgem_liver_call", "pb_plasmogem_transmission", "liver stage",
         "sporozoite to liver-stage parasite in the hepatocyte"),
)
STEP_OF = {s.key: s for s in STEPS}

#: The label column of each step, and the name the catalogue and the benchmark use for it.
def column(step: str) -> str:
    """`pgem_label_blood` for the blood step."""
    return f"pgem_label_{step}"


def label_name(step: str) -> str:
    """The catalogue name of one step's label."""
    return f"knockout phenotype, {STEP_OF[step].display} (PlasmoGEM P. berghei, copied by orthology)"


def long_native(deposit: pd.DataFrame) -> pd.DataFrame:
    """One row per *P. berghei* gene AND step, from the PlasmoGEM deposit table.

    `deposit` is `data/deposit_plasmogem_phenotypes.tsv`. Rows the screen could not answer for keep
    their verbatim call with `phenotype` empty, so a reader can tell "not measured" (absent) from
    "measured, no power to say" (present, unlabelled)."""
    rows = []
    for s in STEPS:
        if s.column not in deposit:
            continue
        value_col = s.column.replace("_call", "_value")
        sd_col = s.column.replace("_call", "_sd")
        part = deposit[deposit[s.column].notna() & deposit[s.column].astype(str).str.strip().ne("")]
        call = part[s.column].astype(str).str.strip()
        nan = pd.Series(float("nan"), index=part.index)
        rows.append(pd.DataFrame({
            "space": "Pb", "gene_id": part["gene_id"].astype(str).to_numpy(),
            "source_gene_id": part["gene_id"].astype(str).to_numpy(), "step": s.key,
            "dataset": s.dataset, "call": call.to_numpy(),
            "phenotype": call.map(CLASS_OF).to_numpy(),
            "value": pd.to_numeric(part[value_col], errors="coerce").to_numpy()
            if value_col in part else nan.to_numpy(),
            "sd": pd.to_numeric(part[sd_col], errors="coerce").to_numpy()
            if sd_col in part else nan.to_numpy(),
            "evidence_type": "direct", "source_species": "P. berghei",
            "phylo_distance": "same species", "orthology_weight": 1.0}))
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    return out


def transfer(native: pd.DataFrame, bridge: pd.DataFrame, space: str, distance_class: str,
             weight: float) -> pd.DataFrame:
    """The native rows carried onto one space through its one-to-one orthologue bridge.

    `bridge` is `parascape.berghei.bridge` output (pb, gene_id, one_to_one, orthogroup, ...); only
    one-to-one rows are used. The transferred row keeps the berghei gene it came from in
    `source_gene_id` and the item-134 class and weight of the distance it crossed."""
    b = bridge[bridge["one_to_one"].astype(bool)][["pb", "gene_id"]].drop_duplicates()
    m = native[native["space"].eq("Pb")].merge(b, left_on="gene_id", right_on="pb",
                                               suffixes=("_pb", ""))
    if m.empty:
        return native.iloc[:0]
    out = m.drop(columns=["pb", "gene_id_pb"], errors="ignore").copy()
    out["space"] = space
    out["evidence_type"] = "orthology"
    out["phylo_distance"] = distance_class
    out["orthology_weight"] = float(weight)
    return out[native.columns]


def read(path: str = TABLE) -> pd.DataFrame:
    """The long table, or an empty frame when the release does not hold it."""
    return pd.read_parquet(path) if os.path.exists(path) else pd.DataFrame()


def labels(space: str = "Tg", path: str = TABLE, log=print) -> pd.DataFrame:
    """One column per life-cycle step for one space, indexed by gene id.

    A gene the screen could not answer for is NaN, never `dispensable` (see the module docstring)."""
    t = read(path)
    if t.empty:
        log(f"PlasmoGEM labels: no table at {path}; columns left out")
        return pd.DataFrame()
    t = t[t["space"].eq(space) & t["phenotype"].notna() & t["phenotype"].astype(str).ne("")]
    if t.empty:
        log(f"PlasmoGEM labels: nothing for space {space}")
        return pd.DataFrame()
    wide = t.pivot_table(index="gene_id", columns="step", values="phenotype", aggfunc="first")
    wide = wide.rename(columns={s.key: column(s.key) for s in STEPS})
    wide = wide.reindex(columns=[column(s.key) for s in STEPS if column(s.key) in wide.columns])
    log(f"PlasmoGEM labels ({space}): {len(wide):,} genes, "
        + ", ".join(f"{c.replace('pgem_label_', '')} {int(wide[c].notna().sum()):,}" for c in wide.columns))
    return wide
