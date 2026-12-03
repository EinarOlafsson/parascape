"""Checks of ParaScape's calls against evidence the model never read.

Einar, 2026-12-03, after the survey of 28 comparable meta-studies
(`/media/carruthers/mnt2/parascape/metastudy_survey.md`): the survey's tier-1 list is six checks that other
compendia print and we do not. Five of them are one question each, and all five ask the same thing in a
different way -- *does a call stand up against something the model was not shown?* They live here together so
that the independence argument is written once, in one place, and every figure reads it from here.

  calibration_summary    does the stated probability of being right match the share that turn out right, and
                         is the calibrated probability better at it than the raw model score? (survey steal 2,
                         Wainberg 10.1038/s41588-021-00840-z; the raw score is the uncalibrated competitor)
  label_overlap          how much of the evidence a call is CHECKED against could have produced the label the
                         call was TRAINED on, per label class, as a share (survey steal 1, AraNet v2
                         10.1093/nar/gku1053, which prints "418 of 335,641 pairs, ~0.3 %"). A check that runs
                         through the same route as the training label grades the method with its own answer
                         sheet; this function says, per class, whether it does.
  compartment_consistency  measured bait-prey pairs scored against our compartment calls, split into the same
                         compartment, an adjacent compartment an interaction can cross, and an incompatible
                         pair (survey steal 4, MitoCarta3.0 10.1093/nar/gkaa1011, which reports 98 % = 69 %
                         identical + 28 % adjacent over 11,569 pairs). `ADJACENT` is the adjacency table,
                         written down with a reason per edge, because the three-way split means nothing
                         without it; `consistency_by_side` keeps the pair set's own ceiling (its pairs of
                         two KNOWN markers) beside the pairs that test a prediction.
  coverage_vs_reliability  how many calls survive each certainty cutoff, beside how often a call at that
                         cutoff turns out right (survey steal 5, Bushell PlasmoGEM Cell 2017 Fig 1F)
  suspect_annotation     for a call that contradicts an existing annotation, whether that annotation is
                         independently suspect (survey steal 6, Xue eLife 2020 Fig 2-figure supplement 1f,
                         "discordant genes which are known to be misannotated highlighted in orange")

The sixth tier-1 check -- does structure the model was never given come back out of the clustering? -- is
`cluster_validation.heldout_pair_recall` and `withheld_structure`, because it is a question about a partition
and belongs with the other partition scores.

**What the model was and was not shown.** Two of these checks only work because of a property of the evidence
matrix that is easy to lose track of: the matrix carries interaction evidence as per-gene COUNTS
(`n_ipms_partners`, `n_proximity_partners`, `n_xlink_partners`, `n_pulldown_partners`,
`n_crosslink_partners`, `n_ipms_studies`) and never as the identity of the partner. So "who binds whom" is
outside the model, and a check that uses partner identity is a check against unseen evidence. The one
exception is `pvm_proximity_positive`, a single binary column from PVM proximity labelling, which IS
compartment information from a proximity experiment; `compartment_consistency` therefore reports the PVM
pairs separately so that column cannot quietly carry the result.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .inference_findings import GO_COMPUTATIONAL, GO_EXPERIMENTAL
from .inference_findings import calibration_error, rate_with_ci


# ============================================================ steal 2: is the certainty calibrated at all

def calibration_summary(right, calibrated, raw=None) -> pd.DataFrame:
    """The calibration statistic of the calibrated probability, and of the raw model score beside it.

    Wainberg's framing from the survey: a calibration statistic is cheap and it only persuades next to an
    uncalibrated competitor's curve. Our uncalibrated competitor is our own raw score, which is the fairest
    one available: same model, same genes, same held-out split, calibration the only difference.

    :param right: per held-out known gene, whether the predicted value was the true one.
    :param calibrated: the calibrated probability of being right (`inference_findings.crossfit_correct`).
    :param raw: the model's own top-class score for the same genes, or None to report the calibrated row only.
    :returns: one row per score with genes, brier, ece, auc, mean_predicted, observed and `gap`
        (mean predicted minus observed -- positive means the score promises more than it delivers).
        The AUC is the same for a score and any increasing function of it, so a difference in `ece` with an
        unchanged `auc` is the whole point: calibration moves the numbers onto the right scale without
        changing the ranking.
    """
    rows = []
    for name, p in (("calibrated", calibrated), ("raw model score", raw)):
        if p is None:
            continue
        p = np.asarray(p, float)
        y = np.asarray(right, bool)
        ok = ~np.isnan(p)
        e = calibration_error(p, y)
        rows.append({"score": name, "genes": int(ok.sum()), "brier": e["brier"], "ece": e["ece"],
                     "auc": e["auc"], "mean_predicted": float(p[ok].mean()) if ok.any() else np.nan,
                     "observed": float(y[ok].mean()) if ok.any() else np.nan})
    T = pd.DataFrame(rows)
    if len(T):
        T["gap"] = T["mean_predicted"] - T["observed"]
    return T


# ============================================================ steal 1: training label vs validation label

#: Per label class: where the TRAINING label came from, where the evidence it is CHECKED against comes from,
#: and whether the two are different in kind. AraNet v2 chose a validation label type different in kind from
#: the training type and excluded the evidence code that would have let co-expression grade itself; this table
#: is the same declaration for ParaScape, and it is deliberately blunt about the three classes where the
#: declaration fails.
#:
#: `route` is how a value got onto a gene: "measured in Toxoplasma", "copied by orthology", "curated from
#: papers" or "automatic transfer" (InterPro/ARBA/UniProt rules, ToxoDB evidence code IEA and the IS* codes).
#: `independent` is True only when the checking route cannot produce the training value.
LABEL_SOURCES = {
    "hyperLOPIT niche": {
        "training_source": "Barylyuk hyperLOPIT, 718 marker proteins (Cell Host Microbe 2020)",
        "training_route": "measured in Toxoplasma",
        "check_source": "ToxoDB cellular-component GO terms and product names",
        "check_route": "mixed: experimental codes (IDA/EXP/IPI/IMP) and automatic transfer (IEA)",
        "independent": True,
        "why": "an experimental GO localisation is a microscopy or fractionation result from a paper, not the "
               "hyperLOPIT gradient the labels come from",
    },
    "compartment (papers)": {
        "training_source": "localisations curated from Toxoplasma papers",
        "training_route": "curated from papers",
        "check_source": "ToxoDB cellular-component GO terms, product names and user comments",
        "check_route": "mixed: experimental codes and automatic transfer",
        "independent": False,
        "why": "the curated label and the ToxoDB annotation can both be readings of the same paper, so an "
               "agreement here is not a second observation",
    },
    "enzymatic function (EC class)": {
        "training_source": "ToxoDB EC numbers",
        "training_route": "automatic transfer",
        "check_source": "ToxoDB EC numbers and product names",
        "check_route": "automatic transfer",
        "independent": False,
        "why": "THE SAME ToxoDB FIELD is the label and the check: a call is compared with the very annotation "
               "it was trained to reproduce, so this class cannot be validated this way at all",
    },
    "KEGG pathway (copied by orthology)": {
        "training_source": "KEGG pathways copied onto Toxoplasma genes by orthology",
        "training_route": "copied by orthology",
        "check_source": "ToxoDB product names and GO terms",
        "check_route": "automatic transfer",
        "independent": False,
        "why": "both sides are an orthologue's annotation carried across: the product name is assigned from "
               "the same orthology that assigned the pathway",
    },
    "complex (CORUM human, copied by orthology)": {
        "training_source": "CORUM human complexes copied onto Toxoplasma genes by orthology",
        "training_route": "copied by orthology",
        "check_source": "ToxoDB product names and GO terms",
        "check_route": "automatic transfer",
        "independent": False,
        "why": "as for KEGG: the complex and the product name reach the gene by the same orthology",
    },
    "interaction module (STRING, measured in Toxoplasma)": {
        "training_source": "STRING v12 Toxoplasma network, modules of the measured channels",
        "training_route": "measured in Toxoplasma",
        "check_source": "ToxoDB product names and GO terms",
        "check_route": "automatic transfer",
        "independent": True,
        "why": "a STRING module is a graph community, not an annotation; but STRING's Toxoplasma channels "
               "include text mining over the same papers ToxoDB curates, so the independence is partial",
    },
    "interaction module (STRING, copied by orthology)": {
        "training_source": "STRING modules copied onto Toxoplasma genes by orthology",
        "training_route": "copied by orthology",
        "check_source": "ToxoDB product names and GO terms",
        "check_route": "automatic transfer",
        "independent": False,
        "why": "orthology on both sides",
    },
    "host-facing (papers)": {
        "training_source": "host-facing proteins named in Toxoplasma papers",
        "training_route": "curated from papers",
        "check_source": "ToxoDB cellular-component GO terms (an intracellular-only compartment contradicts)",
        "check_route": "mixed: experimental codes and automatic transfer",
        "independent": True,
        "why": "the check reads a compartment, not a host-facing claim, so it is a different kind of "
               "statement; it can only ever contradict, never confirm",
    },
}

#: ToxoDB evidence codes read as "this value could have been produced by copying an orthologue's annotation",
#: which is the route most of our orthology-copied labels take. AraNet v2's equivalent move was dropping IEP
#: so co-expression could not grade itself.
TRANSFER_CODES = frozenset(GO_COMPUTATIONAL)
#: Codes read as a measurement on a Toxoplasma gene.
MEASURED_CODES = frozenset(GO_EXPERIMENTAL)


def evidence_route(code) -> str:
    """"measured in Toxoplasma", "automatic transfer" or "unknown" for one ToxoDB evidence code."""
    c = str(code).upper().strip()
    if c in MEASURED_CODES:
        return "measured in Toxoplasma"
    if c in TRANSFER_CODES:
        return "automatic transfer"
    return "unknown"


#: `annotation_verdict`'s basis, as a route: it has already read the evidence code and decided.
BASIS_ROUTE = {"experimental": "measured in Toxoplasma", "computational": "automatic transfer"}


def label_overlap(known: pd.Series, checks: pd.DataFrame, sources: dict | None = None,
                  label: str = "label", gene: str = "gene_id", code: str = "evidence_code",
                  basis: str = "verdict_basis") -> pd.DataFrame:
    """Per label class, how far the evidence a call is checked against is independent of the training label.

    AraNet v2 prints one overlap number ("418 of 335,641 pairs, ~0.3 %") and names the evidence code it
    dropped. ParaScape's calls are made on genes with no label of that class, so the GENE overlap is zero by
    construction and saying so is worth little on its own; the number that carries weight is the ROUTE
    overlap -- the share of the checked calls whose checking annotation reached the gene by the same route as
    the training labels. That share is what a reviewer means by circularity.

    :param known: the known label per (gene, class) as a long Series indexed by (class, gene), or any frame
        with `label` and `gene` columns plus a non-null known value. Only the (class, gene) pairs matter.
    :param checks: one row per checked call: `label`, `gene`, and the route the checking annotation took,
        given either as `code` (a ToxoDB evidence code) or as `basis` ("experimental" / "computational", the
        basis `inference_findings.annotation_verdict` already decided from that code). `code` wins where
        both are present.
    :param sources: the declaration table, `LABEL_SOURCES` by default.
    :returns: one row per label class with training_genes, checked_calls, genes_in_both, gene_overlap,
        checked_by_measurement, checked_by_transfer, route_overlap (the share of checked calls whose check
        took the training route), independent_in_kind and why.
    """
    sources = LABEL_SOURCES if sources is None else sources
    K = known if isinstance(known, pd.DataFrame) else known.reset_index()
    K.columns = [label, gene] + list(K.columns[2:])
    rows = []
    for lab, spec in sources.items():
        kg = set(K.loc[K[label] == lab, gene])
        C = checks[checks[label] == lab]
        if not len(C):
            route = pd.Series([], dtype=object)
        elif code in C.columns:
            route = C[code].map(evidence_route)
        elif basis in C.columns:
            route = C[basis].map(lambda b: BASIS_ROUTE.get(str(b), "unknown"))
        else:
            raise KeyError(f"checks needs a {code!r} or a {basis!r} column")
        meas = int((route == "measured in Toxoplasma").sum())
        tran = int((route == "automatic transfer").sum())
        n = len(C)
        same = tran if spec["training_route"] == "copied by orthology" else 0
        if spec["training_route"] == "automatic transfer":
            same = n                                        # the label IS the field the check reads
        both = len(kg & set(C[gene]))
        rows.append({"label": lab, "training_route": spec["training_route"],
                     "check_route": spec["check_route"], "training_genes": len(kg), "checked_calls": n,
                     "genes_in_both": both, "gene_overlap": (both / n) if n else np.nan,
                     "checked_by_measurement": meas, "checked_by_transfer": tran,
                     "route_overlap": (same / n) if n else np.nan,
                     "independent_in_kind": bool(spec["independent"]), "why": spec["why"]})
    return pd.DataFrame(rows)


# ============================================================ steal 4: compartments against measured pairs

#: The compartment a hyperLOPIT niche or a curated compartment value belongs to, once the gradient's
#: sub-clusters are merged. hyperLOPIT resolves "rhoptries 1" and "rhoptries 2", "ER 1" and "ER 2" and so on;
#: those are positions in the gradient, not different places in the cell, so a pair that lands in both is the
#: SAME compartment and not an adjacent one.
COMPARTMENT_OF = {
    "nucleus - chromatin": "nucleus", "nucleus - non-chromatin": "nucleus", "nucleolus": "nucleolus",
    "cytosol": "cytosol", "60S ribosome": "ribosome", "40S ribosome": "ribosome",
    "19S proteasome": "proteasome", "20S proteasome": "proteasome",
    "mitochondrion - membranes": "mitochondrion", "mitochondrion - soluble": "mitochondrion",
    "rhoptries": "rhoptries", "rhoptries 1": "rhoptries", "rhoptries 2": "rhoptries",
    "micronemes": "micronemes", "dense granules": "dense granules",
    "apical": "apical complex", "apical 1": "apical complex", "apical 2": "apical complex",
    "IMC": "IMC", "PM - integral": "plasma membrane", "PM - peripheral": "plasma membrane",
    "PM - peripheral 1": "plasma membrane", "PM - peripheral 2": "plasma membrane",
    "tubulin cytoskeleton": "tubulin cytoskeleton", "ER": "ER", "ER 1": "ER", "ER 2": "ER",
    "Golgi": "Golgi", "endomembrane vesicles": "endomembrane vesicles", "apicoplast": "apicoplast",
    "PVM": "PVM", "PV lumen": "PV lumen", "host cytosol": "host cytosol",
}

#: THE ADJACENCY TABLE. A measured interaction between two proteins placed in different compartments is
#: counted "adjacent and compatible" only for a pair listed here, and the reason is the route or the
#: structure that puts the two proteins in contact. Everything not listed is counted INCOMPATIBLE, including
#: the survey's own example (a nucleus protein and an apicoplast protein).
#:
#: Three rules decided which edges went in, and they are deliberately strict, because a generous table turns
#: this check into an echo:
#:   1. a shared trafficking route the cargo really passes through (ER -> Golgi -> vesicles -> the secretory
#:      organelles; apicoplast proteins route through the ER);
#:   2. two parts of one physical structure (the pellicle: IMC, plasma membrane, tubulin cytoskeleton,
#:      apical complex; the nucleus and the nucleolus; the ribosome, proteasome and nucleus against the
#:      cytosol they sit in and exchange with);
#:   3. a secretion destination the protein is known to reach (dense granules -> PV lumen -> PVM -> host
#:      cytosol; rhoptries -> PVM).
#: `cytosol` is NOT made adjacent to every soluble compartment: cytosol against a mitochondrial, apicoplast,
#: ER or PV lumen protein is counted incompatible, even though import happens there, because allowing it
#: would make almost any pair compatible.
ADJACENT = {
    ("ER", "Golgi"): "the secretory route: cargo passes ER to Golgi",
    ("Golgi", "endomembrane vesicles"): "vesicles bud from the Golgi",
    ("endomembrane vesicles", "dense granules"): "dense granules mature from post-Golgi vesicles",
    ("endomembrane vesicles", "rhoptries"): "rhoptries mature from post-Golgi vesicles",
    ("endomembrane vesicles", "micronemes"): "micronemes mature from post-Golgi vesicles",
    ("ER", "apicoplast"): "apicoplast proteins are routed through the ER",
    ("IMC", "plasma membrane"): "the pellicle: the IMC lies directly beneath the plasma membrane",
    ("IMC", "tubulin cytoskeleton"): "the subpellicular microtubules are anchored on the IMC",
    ("plasma membrane", "tubulin cytoskeleton"): "the pellicle is one layered structure",
    ("apical complex", "tubulin cytoskeleton"): "the conoid is a tubulin structure",
    ("apical complex", "IMC"): "the apical cap is the apical end of the IMC",
    ("apical complex", "micronemes"): "micronemes dock at the apical complex to secrete",
    ("apical complex", "rhoptries"): "rhoptries discharge through the apical complex",
    ("micronemes", "rhoptries"): "both discharge in sequence at the apical end during invasion",
    ("nucleus", "nucleolus"): "the nucleolus is a nuclear body",
    ("nucleus", "cytosol"): "nucleocytoplasmic shuttling through the pore",
    ("cytosol", "ribosome"): "the ribosome is a cytosolic particle",
    ("cytosol", "proteasome"): "the proteasome is a cytosolic particle",
    ("cytosol", "plasma membrane"): "a peripheral membrane protein faces the cytosol",
    ("cytosol", "IMC"): "the IMC's cytosolic face",
    ("ribosome", "ER"): "co-translational translocation at the ER membrane",
    ("dense granules", "PV lumen"): "dense granule cargo is secreted into the vacuole lumen",
    ("dense granules", "PVM"): "dense granule proteins insert into or cross the vacuole membrane",
    ("PV lumen", "PVM"): "the lumen meets its membrane",
    ("rhoptries", "PVM"): "rhoptry proteins decorate the nascent vacuole membrane",
    ("PVM", "host cytosol"): "the vacuole membrane is the interface with the host cytosol",
    ("dense granules", "host cytosol"): "MYR-translocated dense granule effectors reach the host cytosol",
}


def _edge(a: str, b: str) -> tuple:
    return (a, b) if a <= b else (b, a)


#: `ADJACENT` with both orderings, so a lookup needs no sorting.
ADJACENCY = {_edge(a, b): why for (a, b), why in ADJACENT.items()}
#: The three verdicts, in the order MitoCarta reports them.
VERDICTS = ("same compartment", "adjacent and compatible", "incompatible")


def pair_verdict(a, b, compartments: dict | None = None) -> tuple:
    """(verdict, reason) for one measured pair of compartment assignments.

    `a` and `b` are label values (hyperLOPIT niches or curated compartments). Either being missing gives
    ("not scored", "no compartment call"), which is counted and reported but kept out of the three-way split.
    """
    M = COMPARTMENT_OF if compartments is None else compartments
    ca, cb = M.get(str(a)), M.get(str(b))
    if ca is None or cb is None:
        return "not scored", "no compartment call"
    if ca == cb:
        return "same compartment", f"both {ca}"
    why = ADJACENCY.get(_edge(ca, cb))
    if why:
        return "adjacent and compatible", why
    return "incompatible", f"{ca} and {cb} are not adjacent"


def compartment_consistency(pairs: pd.DataFrame, assignment: pd.Series, a: str = "bait", b: str = "prey",
                            compartments: dict | None = None, extra=()) -> pd.DataFrame:
    """Score measured pairs against compartment assignments, one row per pair.

    :param pairs: measured bait-prey or crosslinked pairs, columns `a` and `b` plus anything to carry through
        (`project`, `study_genes`, `kind`); the extra columns named in `extra` are copied onto the result.
    :param assignment: compartment value per gene (the known label where the gene has one, otherwise the
        call). Genes missing from it score "not scored".
    :returns: gene_a, gene_b, value_a, value_b, verdict, reason and the carried columns.
    """
    A = assignment
    out = []
    for _, r in pairs.iterrows():
        va, vb = A.get(r[a]), A.get(r[b])
        v, why = pair_verdict(va, vb, compartments)
        row = {"gene_a": r[a], "gene_b": r[b], "value_a": va, "value_b": vb, "verdict": v, "reason": why}
        row.update({c: r[c] for c in extra if c in pairs.columns})
        out.append(row)
    return pd.DataFrame(out)


def consistency_split(scored: pd.DataFrame, verdict: str = "verdict") -> pd.DataFrame:
    """The three-way split of `compartment_consistency`, each share with its Wilson 95 % interval, plus the
    "consistent" row MitoCarta reports (same compartment or adjacent, 98 % = 69 % + 28 % for them).
    The denominator is the pairs that could be scored; pairs with no call on one side are reported as
    `not scored` with the same denominator as the pairs table, so nothing is quietly dropped."""
    S = scored[scored[verdict] != "not scored"]
    n = len(S)
    rows = []
    for v in VERDICTS:
        k = int((S[verdict] == v).sum())
        r, lo, hi = rate_with_ci(k, n)
        rows.append({"verdict": v, "pairs": k, "of": n, "share": r, "lo": lo, "hi": hi})
    k = int(S[verdict].isin(VERDICTS[:2]).sum())
    r, lo, hi = rate_with_ci(k, n)
    rows.append({"verdict": "consistent (same or adjacent)", "pairs": k, "of": n, "share": r, "lo": lo,
                 "hi": hi})
    rows.append({"verdict": "not scored", "pairs": int((scored[verdict] == "not scored").sum()),
                 "of": len(scored), "share": np.nan, "lo": np.nan, "hi": np.nan})
    return pd.DataFrame(rows)


#: Which side of a measured pair our model actually supplied. "both known" pairs test the LABEL SOURCE and
#: not ParaScape, and they are the ceiling of the pair set: a pair set whose two marker proteins only agree
#: half the time cannot show a prediction agreeing more often than that. Reporting the ceiling beside the
#: result is what stops the headline being read as our accuracy.
SIDES = ("both known", "one called", "both called")


def pair_side(a, b, known) -> str:
    """Which of `SIDES` a pair falls in, from the set of genes that carry a known label of the class."""
    k = (a in known) + (b in known)
    return SIDES[0] if k == 2 else (SIDES[1] if k == 1 else SIDES[2])


def consistency_by_side(scored: pd.DataFrame, verdict: str = "verdict", side: str = "side") -> pd.DataFrame:
    """`consistency_split` per `SIDES` group, plus a "tests a call" row pooling the pairs with at least one
    predicted compartment -- the pairs that say anything about ParaScape -- and the "both known" row kept
    beside it as the pair set's ceiling."""
    out = []
    for s in SIDES:
        S = scored[scored[side] == s]
        if not len(S):
            continue
        out.append(consistency_split(S, verdict).assign(side=s))
    S = scored[scored[side].isin(SIDES[1:])]
    if len(S):
        out.append(consistency_split(S, verdict).assign(side="tests a call"))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def consistency_null(scored: pd.DataFrame, assignment: pd.Series, shuffles: int = 200, seed: int = 0,
                     compartments: dict | None = None) -> pd.DataFrame:
    """The same three-way split when the compartment values are shuffled among the genes that carry one.

    Without this the split says nothing: an adjacency table with 27 edges over 19 compartments makes some
    share of random pairs "compatible" by itself, and that share is the number the measured split has to
    beat. The shuffle keeps every compartment's size, so a compartment with many genes keeps its weight.
    """
    rng = np.random.default_rng(seed)
    genes = np.asarray(assignment.index, object)
    vals = np.asarray(assignment.to_numpy(), object)
    P = scored[["gene_a", "gene_b"]].to_numpy(object)
    rows = []
    for _ in range(int(shuffles)):
        M = dict(zip(genes, rng.permutation(vals)))
        c = {v: 0 for v in VERDICTS}
        n = 0
        for ga, gb in P:
            v, _ = pair_verdict(M.get(ga), M.get(gb), compartments)
            if v == "not scored":
                continue
            c[v] += 1
            n += 1
        rows.append({**{v: (c[v] / n if n else np.nan) for v in VERDICTS}, "pairs": n})
    N = pd.DataFrame(rows)
    N["consistent (same or adjacent)"] = N[list(VERDICTS[:2])].sum(axis=1)
    cols = list(VERDICTS) + ["consistent (same or adjacent)"]
    return pd.DataFrame({"verdict": cols, "null_mean": [N[c].mean() for c in cols],
                         "null_lo": [N[c].quantile(0.025) for c in cols],
                         "null_hi": [N[c].quantile(0.975) for c in cols],
                         "shuffles": int(shuffles)})


#: A measured interaction dataset bigger than this many genes is not counted. Einar's rule: above it an
#: enrichment experiment is reporting what is abundant in the lysate rather than what the bait binds, and a
#: consistency check on those pairs would score protein abundance.
MAX_STUDY_GENES = 500


def eligible_studies(pairs: pd.DataFrame, study: str = "project", max_genes: int = MAX_STUDY_GENES,
                     a: str = "bait", b: str = "prey") -> pd.DataFrame:
    """Per study: the genes it contributes and whether it is small enough to count (`MAX_STUDY_GENES`)."""
    rows = []
    for s, d in pairs.groupby(study):
        g = set(d[a]) | set(d[b])
        rows.append({study: s, "pairs": len(d), "genes": len(g), "eligible": len(g) <= int(max_genes)})
    return pd.DataFrame(rows).sort_values("genes", ascending=False).reset_index(drop=True)


# ============================================================ steal 5: coverage against certainty

def coverage_vs_reliability(call_certainty, known_certainty, right, cutoffs=(0.0, 0.5, 0.6, 0.7, 0.8, 0.9,
                                                                            0.95, 0.99)) -> pd.DataFrame:
    """At each certainty cutoff: how many calls survive, and how often a held-out known gene at that cutoff
    turned out right.

    Bushell's PlasmoGEM Fig 1F plots the share of genes with a measurement at a given confidence limit beside
    the reproducibility of independent duplicates at that limit. This is the same pair of curves for a
    per-call certainty: coverage on one axis, measured precision on the other, so a reader can read off what
    a cutoff costs and what it buys.

    :param call_certainty: the certainty of every reported call.
    :param known_certainty, right: the same certainty for held-out known genes, and whether each was right.
    :returns: cutoff, calls, coverage (share of the calls surviving), known genes at the cutoff, observed
        precision with its Wilson 95 % interval, and the implied FDR (1 - precision).
    """
    c = np.asarray(call_certainty, float)
    k = np.asarray(known_certainty, float)
    y = np.asarray(right, bool)
    n0 = int(np.isfinite(c).sum())
    rows = []
    for t in cutoffs:
        m = np.isfinite(c) & (c >= t)
        mk = np.isfinite(k) & (k >= t)
        p, lo, hi = rate_with_ci(int(y[mk].sum()), int(mk.sum()))
        rows.append({"cutoff": float(t), "calls": int(m.sum()), "coverage": (int(m.sum()) / n0) if n0 else np.nan,
                     "known_genes": int(mk.sum()), "precision": p, "precision_lo": lo, "precision_hi": hi,
                     "fdr": 1 - p if np.isfinite(p) else np.nan})
    return pd.DataFrame(rows)


# ============================================================ steal 6: is the annotation we contradict sound?

#: Why an existing annotation that one of our calls contradicts may itself be wrong, most decisive first.
#: A conflict falls in the first class that applies. These are classes of EVIDENCE about the annotation, not
#: claims that our call is right: the conflicting pairs bound the SUM of our error rate and the annotation's,
#: and nothing here separates the two (`fdr_audit`, row "annotation questioned (the 37)").
SUSPECT_CLASSES = ("published correction", "disputed in a user comment", "automatic transfer only",
                   "hedged product name", "no reason to doubt it")
#: The two classes where something OUTSIDE the annotation record says the annotation is wrong: a paper has
#: corrected it, or a curator has filed a referenced comment against it. These are Xue's "known to be
#: misannotated" and they are the only ones that may be called that. "automatic transfer only" and "hedged
#: product name" say the annotation was never measured and never confident -- weaker, and a long way from
#: known wrong -- so `suspect_split` reports the two tiers separately and never pools them into one claim.
STRONG_SUSPECT = SUSPECT_CLASSES[:2]

#: Annotations a Toxoplasma paper has corrected, as {gene: (what ToxoDB says, what the paper says, the
#: source)}. Nothing goes in here without a reference; it is a curated list and it is short on purpose.
PUBLISHED_CORRECTIONS = {
    "TGME49_304630": ("THO complex subunit 2", "TgATG2, an autophagy protein",
                      "Carruthers lab, TgATG2 characterisation"),
}


def suspect_annotation(gene, products=(), go=(), comments=(), corrections: dict | None = None) -> tuple:
    """Whether the existing annotation a call contradicts is independently suspect.

    Xue et al. coloured their discordant genes and highlighted in orange the ones already known to be
    misannotated. This is that judgement, made from the annotation record itself so it can be run over every
    conflict rather than the two everyone remembers.

    :param gene: the gene identifier, looked up in `corrections` (`PUBLISHED_CORRECTIONS` by default).
    :param products: (product, evidence code, assigned by) rows, as `inference_findings.annotation_verdict`
        takes them.
    :param go: (ontology, term name, evidence code) rows.
    :param comments: (headline, PubMed IDs) rows.
    :returns: (class, reason), the class one of `SUSPECT_CLASSES`.
    """
    corr = PUBLISHED_CORRECTIONS if corrections is None else corrections
    if gene in corr:
        says, truth, src = corr[gene]
        return "published correction", f"ToxoDB says {says!r}; {src} identifies it as {truth}"
    for h, pm in comments:
        if isinstance(h, str) and h.strip() and isinstance(pm, str) and pm.strip() not in ("", "N/A", "nan"):
            return "disputed in a user comment", f"user comment with PubMed {pm.strip()}: {h.strip()[:120]}"
    codes = [str(c).upper() for _p, c, _b in products] + [str(c).upper() for _o, _n, c in go]
    codes = [c for c in codes if c and c != "NAN"]
    if codes and not any(c in MEASURED_CODES for c in codes):
        return "automatic transfer only", ("every code is automatic transfer (" + ", ".join(sorted(set(codes)))
                                           + "): nothing was measured on this gene")
    text = " ".join(str(p) for p, _c, _b in products if isinstance(p, str))
    if _hedged(text):
        return "hedged product name", f"the product name is hedged: {text.strip()[:120]!r}"
    return "no reason to doubt it", ""


#: Words a ToxoDB product name uses when the assignment is a guess from a domain match.
HEDGES = ("putative", "probable", "predicted", "-like", "possible", "related")


def _hedged(text) -> bool:
    t = str(text).lower()
    return any(h in t for h in HEDGES)


def suspect_split(rows: pd.DataFrame, cls: str = "suspect_class") -> pd.DataFrame:
    """The split of the conflicting calls over `SUSPECT_CLASSES`, each share with its Wilson 95 % interval,
    then two summary rows: "known to be wrong" (`STRONG_SUSPECT` -- a paper or a referenced curator comment
    says so) and "never measured on this gene" (everything but the last class). The second is not a claim
    that the annotation is wrong, only that nothing was measured to support it."""
    n = len(rows)
    out = []
    for c in SUSPECT_CLASSES:
        k = int((rows[cls] == c).sum())
        r, lo, hi = rate_with_ci(k, n)
        out.append({"class": c, "conflicts": k, "of": n, "share": r, "lo": lo, "hi": hi})
    for name, keep in (("known to be wrong (paper or referenced comment)", STRONG_SUSPECT),
                       ("never measured on this gene (any class above)", SUSPECT_CLASSES[:-1])):
        k = int(rows[cls].isin(keep).sum())
        r, lo, hi = rate_with_ci(k, n)
        out.append({"class": name, "conflicts": k, "of": n, "share": r, "lo": lo, "hi": hi})
    return pd.DataFrame(out)
