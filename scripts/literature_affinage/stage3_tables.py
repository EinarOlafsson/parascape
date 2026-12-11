"""Stage 3 of the free Toxoplasma Affinage run: findings into ParaScape tables, no model.

Inputs: the work folder, with batches/, findings/ and exclusions.tsv, and the audit rules in
audit.py. Outputs in <work>/tables/:

- `literature_findings.parquet`: one row per admitted finding, with pmid, year and journal.
  Kept out: findings failing A1, A3 or A4, and rows in exclusions.tsv. A partner id that is
  not on that paper's gene list (A2) is dropped from the ids and kept as a name. A finding
  whose protein the abstract does not name (A7: often a family member named only as a family)
  is kept with `named_in_abstract = False` and is not used for the labels or the pairs.
- `literature_gene_labels.parquet`: one row per gene:
  - `lit_compartment`: the compartment named by the most tier 1-2 established findings
    (ties joined with " | ");
  - `lit_host_facing`: true when an established host_facing finding exists;
  - counts per kind; `lit_n_papers`; `lit_first_year` and `lit_last_year`.
- `literature_partner_pairs.parquet`: gene pairs from established partner and complex
  findings, with the papers and the best method tier.
- `literature_doubts.parquet`: every reader doubt, a to-do list for the gene matching in
  `parascape.literature`.
- `literature_gene_contexts.parquet`: one row per gene AND context (species, strain, stage),
  with that context's own compartment and host-facing call. Contexts are never merged
  (Einar, 2026-12-10): the same gene with different results in different species, strains or
  stages keeps a row each, and a disagreement between contexts is a disagreement between
  contexts, not an error.

Every finding carries its context and an `evidence_type`:

- `direct`: measured in the reference species, any laboratory strain of it. For Plasmodium the
  reference is *P. falciparum* and 3D7, NF54, Dd2, D10, K1 and the rest are lab lines of that
  species, so they are direct and the strain stays in its own column. A *falciparum* sequence
  expressed in another Plasmodium (a transgenic complementation line) is direct too: the protein
  measured is the *falciparum* protein.
- `orthology`: measured on another species' orthologue (*P. berghei*, *yoelii*, *knowlesi*,
  *vivax*, *chabaudi*, *reichenowi*, *T. gondii*, …), or on another species' sequence carried in
  a *falciparum* line. Einar, 2026-12-10: "treat cross species and cross strain labels as a type
  of orthology", so these are their own provenance group in the circularity and benchmark tables
  (`parascape.label_catalogue`, evidence `ORTHOLOGY_PAPERS`), never mixed with direct ones.
- `unspecified`: the abstract does not say which species, and nothing is guessed.

Toxoplasma findings record no strain, so their strain is `unspecified` and they are `direct`.

Beside the evidence type, three columns say WHERE a transferred label came from and how far that is
(Einar, 2026-12-10: "the closer the species is the more weight the orthology has"):
`source_species`, `phylo_distance` (ordered classes, see `DISTANCE_CLASSES`: published absolute
divergence times disagree too much to put one in a table) and `orthology_weight`, which falls with
distance and is 1 for a direct row. The weight is RECORDED and is applied nowhere by default: what
it should be is for the benchmark to decide, and the first check of whether closer species really do
agree more is the hyperLOPIT agreement per distance class in `compare_hyperlopit.py`.

Duplicate abstracts: a few PubMed records share one abstract (41256475 / 41309594 and
41415367 / 42144948 in the Plasmodium corpus). The same gene, kind and finding read from both is
ONE finding; both pmids are kept in `pmids`, so neither paper is lost and the paper count is not
inflated.

Provenance for the circularity table: these are observed labels with source group
`literature_affinage`. A feature built from the same papers (literature co-mention,
attention depth) is excluded when scoring these labels.
"""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import audit as A  # noqa: E402

SOURCE_GROUP = "literature_affinage"
#: Kinds of finding that show where a protein is: imaging or fractionation, and secretion to the PV,
#: the PVM or the host cell.
PLACE_KINDS = ("localisation", "host_facing")

#: The reference species of each arm: a finding measured in it is `direct`.
REFERENCE_SPECIES = {"toxo": "T. gondii", "pf": "P. falciparum"}

#: Context fields written as "" or absent by a reader. "unspecified" is said out loud rather than
#: left blank, so a reader of the table cannot mistake an unrecorded strain for a stated one.
UNSPECIFIED = "unspecified"

DIRECT, ORTHOLOGY = "direct", "orthology"

#: How far the species a finding was measured in sits from the reference species, as ORDERED CLASSES
#: and not as a time (Einar, 2026-12-10: "the closer the species is the more weight the orthology
#: has"). Classes rather than millions of years on purpose: the published absolute estimates disagree
#: by more than an order of magnitude and depend on the calibration -- the whole-genome study of the
#: Laverania puts their common ancestor at 0.7-1.2 Mya and the *falciparum* lineage in humans at
#: 40-60 kya (Otto et al., Nat Microbiol 2018), while mitochondrial clocks under other calibrations
#: give a *falciparum* / *reichenowi* split near 5-6 Mya ("Genome sequences reveal divergence times of
#: malaria parasite lineages", PMID 21118608). Writing one of those numbers into the table would be
#: asserting a date the field does not agree on, so the ORDER is taken from the phylogeny of those
#: same papers and nothing else is claimed.
#:
#: The order for *P. falciparum*: its own subgenus first (Laverania: *reichenowi*, *praefalciparum*,
#: *gaboni*), then the other primate-infecting Plasmodium (*vivax*, *knowlesi*, *cynomolgi*,
#: *malariae*, *ovale*), then the rodent parasites (*berghei*, *yoelii*, *chabaudi*), then anything
#: outside the genus (*T. gondii*).
SAME, SUBGENUS, PRIMATE, RODENT, OUTSIDE, UNKNOWN_DISTANCE = (
    "same species", "same subgenus (Laverania)", "other primate-infecting Plasmodium",
    "rodent-infecting Plasmodium", "outside Plasmodium", "unknown")

#: The classes, in order, per arm. A species not named here falls to `UNKNOWN_DISTANCE`, which is
#: treated as the most cautious case and never as the most favourable one.
DISTANCE_CLASSES = {
    "pf": ((SUBGENUS, ("reichenowi", "praefalciparum", "gaboni", "billcollinsi", "adleri", "blacklocki")),
           (PRIMATE, ("vivax", "knowlesi", "cynomolgi", "malariae", "ovale", "coatneyi", "inui",
                      "fragile", "simiovale", "brasilianum", "simium", "gonderi")),
           (RODENT, ("berghei", "yoelii", "chabaudi", "vinckei")),
           # Kept so an avian or reptilian Plasmodium is not silently filed with the rodent ones.
           (OUTSIDE, ("gallinaceum", "relictum", "juxtanucleare", "gondii", "neospora",
                      "hammondia", "eimeria", "sarcocystis", "cryptosporidium", "babesia", "theileria")),),
    # The Toxoplasma corpus is T. gondii throughout, so these classes have never been used; they are
    # declared so that a cross-species finding, if one is ever read, is classed rather than guessed.
    "toxo": ((SUBGENUS, ("hammondia", "neospora")),
             (PRIMATE, ("besnoitia", "cystoisospora", "sarcocystis")),
             (RODENT, ()),
             (OUTSIDE, ("eimeria", "cryptosporidium", "plasmodium", "falciparum", "berghei",
                        "babesia", "theileria")),),
}

#: The weight each class carries, recorded and used NOWHERE by default (Einar, 2026-12-10: record it,
#: the benchmark decides). The steps are equal because nothing published justifies unequal ones: this
#: is an ordering, not a calibration, and a consumer that needs a calibrated weight should fit one
#: against held-out agreement rather than read these numbers as such.
ORTHOLOGY_WEIGHT = {SAME: 1.0, SUBGENUS: 0.8, PRIMATE: 0.6, RODENT: 0.4, OUTSIDE: 0.2,
                    UNKNOWN_DISTANCE: 0.2}


def distance_class(species: str, organism: str) -> str:
    """The ordered distance class of the species a finding was measured in."""
    reference = REFERENCE_SPECIES[organism]
    text = str(species or "").lower()
    if not text or text == UNSPECIFIED:
        return UNKNOWN_DISTANCE
    if reference.lower() in text:
        return SAME
    for name, members in DISTANCE_CLASSES[organism]:
        if any(m in text for m in members):
            return name
    return UNKNOWN_DISTANCE

#: Pairs of PubMed records that carry the SAME abstract. The same gene, kind and finding read from
#: both is one finding with two sources.
DUPLICATE_ABSTRACTS = (("41256475", "41309594"), ("41415367", "42144948"))


def context(r: dict, organism: str) -> dict:
    """Species, strain, stage and evidence type of one finding.

    A reader wrote the species as the abstract gave it, so the field holds a few compound values
    ("P. falciparum; P. berghei", a transgenic line, a strain name written in the species field).
    They are read here, once, rather than left for every consumer to parse.
    """
    reference = REFERENCE_SPECIES[organism]
    raw = str(r.get("species") or "").strip()
    strain = str(r.get("strain") or "").strip() or UNSPECIFIED
    stage = str(r.get("stage") or "").strip() or UNSPECIFIED
    if not raw:
        # The Toxoplasma readers never wrote a species: the whole corpus is T. gondii.
        species, evidence = (reference, DIRECT) if organism == "toxo" else (UNSPECIFIED, "unspecified")
    elif raw.lower() in {"3d7", "nf54"}:
        # A strain written in the species field: still the reference species.
        species, evidence = reference, DIRECT
        strain = raw if strain == UNSPECIFIED else strain
    elif "species not stated" in raw.lower():
        species, evidence = UNSPECIFIED, "unspecified"
    else:
        species = raw
        # A transgenic line is named "<host species> (expressing <source species> <gene>)". What was
        # measured is the SOURCE protein, so that decides the evidence type, not the line it ran in.
        source = raw.split("expressing", 1)[1] if "expressing" in raw else raw
        evidence = DIRECT if reference.lower() in source.lower() else ORTHOLOGY
    # The species the LABEL came from, which for a transgenic line is the source of the sequence and
    # not the parasite it was grown in: that is the species whose protein was measured.
    measured = species
    if "expressing" in raw:
        tail = raw.split("expressing", 1)[1].strip(" )")
        measured = reference if reference.lower() in tail.lower() else tail
    distance = SAME if evidence == DIRECT else distance_class(measured, organism)
    return {"species": species, "strain": strain, "stage": stage, "evidence_type": evidence,
            "source_species": measured, "phylo_distance": distance,
            "orthology_weight": ORTHOLOGY_WEIGHT[distance]}


def deduplicate(F: pd.DataFrame) -> pd.DataFrame:
    """One row per finding read from a shared abstract, keeping both pmids in `pmids`."""
    F = F.copy()
    F["pmids"] = F["pmid"]
    for first, second in DUPLICATE_ABSTRACTS:
        both = F[F.pmid.isin((first, second))]
        for (gene, kind, finding), g in both.groupby(["gene_id", "kind", "finding"]):
            if g.pmid.nunique() < 2:
                continue
            keep = g.index[0]
            F.loc[keep, "pmids"] = ";".join(sorted(set(g.pmid)))
            F = F.drop(index=[i for i in g.index if i != keep])
    return F


def load(work: Path, organism: str = "toxo") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Admitted findings and all doubts."""
    papers = {}
    # A paper read in both passes keeps the union of its gene lists.
    for b in (sorted((work / "batches").glob("batch_*.json"))
              + sorted((work / "batches").glob("supp_*.json"))
              + sorted((work / "batches").glob("inc_*.json"))):
        for p in json.load(open(b)):
            if p["pmid"] in papers:
                have = {g["gene_id"] for g in papers[p["pmid"]]["genes"]}
                papers[p["pmid"]]["genes"] += [g for g in p["genes"] if g["gene_id"] not in have]
            else:
                papers[p["pmid"]] = {**p, "genes": list(p["genes"])}
    checks = A.audit(work, organism)
    excl = pd.read_csv(work / "exclusions.tsv", sep="\t", dtype=str) if (work / "exclusions.tsv").exists() \
        else pd.DataFrame(columns=["pmid", "gene_id"])
    excluded = set(zip(excl.pmid, excl.gene_id))
    rows, doubts = [], []
    for f in A.findings_files(work):
        fails = checks[checks.batch == f.stem].set_index("line").fails.to_dict()
        for i, line in enumerate(open(f)):
            if not line.strip():
                continue
            r = json.loads(line)
            why = fails.get(i, "")
            if any(rule in why for rule in ("A1", "A3", "A4")) or (str(r["pmid"]), r["gene_id"]) in excluded:
                continue
            listed = {g["gene_id"]: g for g in papers[str(r["pmid"])]["genes"]}
            ids = [g for g in r.get("partner_gene_ids") or [] if g in listed]
            names = list(r.get("partner_names") or []) + [g for g in r.get("partner_gene_ids") or [] if g not in listed]
            p = papers[str(r["pmid"])]
            rows.append({**r, "pmid": str(r["pmid"]), "status": A.status_of(r),
                         "partner_gene_ids": ids, "partner_names": names,
                         "named_in_abstract": "A7" not in why,
                         "year": int(str(p["year"])[:4]) if str(p["year"])[:4].isdigit() else None,
                         "journal": p["journal"], "batch": f.stem, "source_group": SOURCE_GROUP,
                         **context(r, organism)})
        d = f.with_suffix(".doubts.jsonl")
        if d.exists():
            doubts += [{**json.loads(l), "batch": f.stem} for l in open(d) if l.strip()]
    F = pd.DataFrame(rows)
    # The reader's own `st` key is gone by here (normalised in `load`), and the duplicate abstracts
    # are collapsed before anything counts papers or findings.
    return deduplicate(F) if len(F) else F, pd.DataFrame(doubts)


def _place_and_host(g: pd.DataFrame) -> dict:
    """The compartment and host-facing call of one group of established findings."""
    # A place comes only from a finding that shows a place. Readers also wrote a compartment
    # beside knockout phenotypes and enzyme assays (CRK2 "cytosol" from a tet-off growth defect),
    # and the first version took those as localisation evidence (fixed 2026-11-24).
    shown = g[g.kind.isin(PLACE_KINDS)]
    comp = Counter(c for c, t in zip(shown.compartment, shown.method_tier) if c and t <= 2)
    top = max(comp.values()) if comp else 0
    label = " | ".join(sorted(c for c, n in comp.items() if n == top))
    place = shown[shown.compartment.isin(label.split(" | ")) & (shown.method_tier <= 2)]
    hf = g[g.kind == "host_facing"]
    return {"lit_compartment": label,
            "lit_host_facing": bool(len(hf)),
            "lit_n_papers": int(g.pmid.nunique()),
            "lit_first_year": g.year.min(), "lit_last_year": g.year.max(),
            # Two-axis confidence (DESIGN.md, Affinage benchmark changes): the strongest kind of
            # experiment behind a label (method tier, 1 strongest) and how many papers support it.
            "lit_compartment_tier": int(place.method_tier.min()) if len(place) else None,
            "lit_compartment_papers": int(place.pmid.nunique()),
            "lit_host_facing_tier": int(hf.method_tier.min()) if len(hf) else None,
            "lit_host_facing_papers": int(hf.pmid.nunique())}


def gene_contexts(F: pd.DataFrame) -> pd.DataFrame:
    """One row per gene AND context: species, strain, stage, with that context's own labels.

    Einar, 2026-12-10: contexts are never merged. A gene localised to one place in the schizont and
    another in the gametocyte, or in *falciparum* and in *berghei*, has a row for each, and the gene
    card and the information slots show them side by side rather than picking a winner.
    """
    est = F[(F.status == "established") & F.named_in_abstract]
    rows = []
    for (gene, species, strain, stage, evidence), g in est.groupby(
            ["gene_id", "species", "strain", "stage", "evidence_type"], dropna=False):
        rows.append({"gene_id": gene, "species": species, "strain": strain, "stage": stage,
                     "evidence_type": evidence,
                     # One context is one species, so its distance and weight are single values.
                     "source_species": " | ".join(sorted(set(g.source_species))),
                     "phylo_distance": " | ".join(sorted(set(g.phylo_distance))),
                     "orthology_weight": float(g.orthology_weight.max()),
                     "lit_n_findings": len(g), **_place_and_host(g)})
    cols = ["gene_id", "species", "strain", "stage", "evidence_type", "lit_n_findings"]
    return pd.DataFrame(rows, columns=cols + [c for c in _place_and_host(est.head(0)) if c not in cols]
                        ) if not rows else pd.DataFrame(rows)


def gene_labels(F: pd.DataFrame) -> pd.DataFrame:
    """Observed labels per gene from established findings.

    One row per gene, for the gene table and the benchmark, which need one value per gene. It is
    built from the DIRECT findings when the gene has any (the reference species and its lab
    strains), and from the orthology-transferred ones only when nothing was measured directly;
    `lit_evidence_type` says which, so a transferred label is never read as a measurement of this
    species. The per-context values are in `gene_contexts`.
    """
    est = F[(F.status == "established") & F.named_in_abstract]
    out = []
    for gene, all_g in est.groupby("gene_id"):
        direct = all_g[all_g.evidence_type == DIRECT]
        g = direct if len(direct) else all_g
        evidence = DIRECT if len(direct) else (ORTHOLOGY if (all_g.evidence_type == ORTHOLOGY).any()
                                              else "unspecified")
        row = {"gene_id": gene, **_place_and_host(g), "lit_evidence_type": evidence,
               "lit_n_direct": int((all_g.evidence_type == DIRECT).sum()),
               "lit_n_orthology": int((all_g.evidence_type == ORTHOLOGY).sum()),
               "lit_species": " | ".join(sorted(set(g.species))),
               "lit_strains": " | ".join(sorted(set(g.strain))),
               "lit_stages": " | ".join(sorted(set(g.stage))),
               "lit_n_contexts": int(all_g.groupby(["species", "strain", "stage"], dropna=False).ngroups),
               # The species the label rests on, and how far the CLOSEST of them sits from the
               # reference. The weight is recorded, never applied here (Einar, 2026-12-10).
               "lit_source_species": " | ".join(sorted(set(g.source_species))),
               "lit_phylo_distance": min(g.phylo_distance, key=lambda c: -ORTHOLOGY_WEIGHT[c]),
               "lit_orthology_weight": float(g.orthology_weight.max())}
        for k in A.KINDS:
            row[f"lit_n_{k}"] = int((g.kind == k).sum())
        out.append(row)
    return pd.DataFrame(out)


def partner_pairs(F: pd.DataFrame) -> pd.DataFrame:
    """Unordered gene pairs from established partner and complex findings."""
    rows = []
    for r in F[(F.status == "established") & F.named_in_abstract & F.kind.isin(["partner", "complex"])].itertuples():
        for p in r.partner_gene_ids:
            if p != r.gene_id:
                a, b = sorted((r.gene_id, p))
                rows.append({"a": a, "b": b, "pmid": r.pmid, "tier": r.method_tier, "kind": r.kind})
    if not rows:
        return pd.DataFrame(columns=["a", "b", "papers", "best_tier", "kinds"])
    P = pd.DataFrame(rows)
    return (P.groupby(["a", "b"]).agg(papers=("pmid", lambda s: ";".join(sorted(set(s)))),
                                      best_tier=("tier", "min"), kinds=("kind", lambda s: ";".join(sorted(set(s)))))
            .reset_index())


def main(argv=None) -> int:
    """Write the five tables and print their sizes."""
    args = sys.argv[1:] if argv is None else argv
    if not 1 <= len(args) <= 2:
        raise SystemExit("usage: stage3_tables.py WORK_FOLDER [toxo|pf]")
    work = Path(args[0]); organism = args[1] if len(args) > 1 else "toxo"
    out = work / "tables"; out.mkdir(exist_ok=True)
    F, D = load(work, organism)
    L, P, C = gene_labels(F), partner_pairs(F), gene_contexts(F)
    F.to_parquet(out / "literature_findings.parquet", index=False)
    L.to_parquet(out / "literature_gene_labels.parquet", index=False)
    P.to_parquet(out / "literature_partner_pairs.parquet", index=False)
    D.to_parquet(out / "literature_doubts.parquet", index=False)
    C.to_parquet(out / "literature_gene_contexts.parquet", index=False)
    papers = {p for row in F.pmids for p in str(row).split(";")}
    print(json.dumps({"findings": len(F), "genes": int(F.gene_id.nunique()), "papers": len(papers),
                      "genes_with_compartment": int((L.lit_compartment != "").sum()),
                      "host_facing_genes": int(L.lit_host_facing.sum()), "partner_pairs": len(P),
                      "doubts": len(D), "gene_contexts": len(C),
                      "by_kind": F.kind.value_counts().to_dict(),
                      "findings_by_evidence": F.evidence_type.value_counts().to_dict(),
                      "genes_by_evidence": L.lit_evidence_type.value_counts().to_dict(),
                      "not_named_in_abstract": int((~F.named_in_abstract).sum()),
                      "strain_unspecified": int((F.strain == UNSPECIFIED).sum()),
                      "stage_unspecified": int((F.stage == UNSPECIFIED).sum()),
                      "findings_by_distance": F.phylo_distance.value_counts().to_dict(),
                      "genes_by_distance": L.lit_phylo_distance.value_counts().to_dict()}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
