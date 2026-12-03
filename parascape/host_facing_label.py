"""The host-facing label: what it means, which genes are positive, which are negative, and why.

Einar, 2026-12-03: the host-facing label used by the Infer benchmark is broken and has to be rebuilt
before Figure 4 is finalised. Of the 4,677 label calls that carry a certainty, the 185 host-facing
calls had a median calibrated chance of being right of 0.57, against 0.92-0.97 for every other label
class, and only 10 survived certainty >= 0.8.

**What was wrong.** `infer_benchmark.literature_labels` builds "host-facing (papers)" as

    positive  a single-gene paper reports a host-facing finding            (72 genes)
    negative  a single-gene paper exists and reports no such finding      (679 genes)

The negative class is therefore *absence of a report*, not evidence that the protein stays inside the
parasite. A silent abstract is the commonest state of a studied gene, so the negative class is full of
unrecognised positives and the measured precision of the positive class can never rise much above the
share of real negatives in it. The sister label "effect on host" (`infer_benchmark.information_labels`)
is worse: it calls every unlabelled gene "other", a positive-unlabelled label with no negatives at all.

**What this module does.** A properly defined negative class already exists and was being thrown away.
The information map's `host_facing` flag holds 65 positives *and* 520 negatives, each with its own
evidence row and reference (`information_map.evidence`). The negatives are of three kinds:

  curated review      Einar's 2026-11-04 review of 140 published claims: dense granule and PV proteins
                      with a published localisation or a PVM proximity hit that he judged NOT to reach
                      the host. These are the hard negatives -- secretory, PV-resident, not exported.
  gold negative       the curated `hostfacing_goldsets.json` negatives (ASP5, TgSORTLR, TgCPL, ...):
                      proteins of the secretory route whose published localisation stops inside the
                      parasite or in the PV.
  hyperLOPIT marker   Barylyuk 2020 curated marker proteins of a niche that lies inside the parasite
                      plasma membrane and is not on the route to the vacuole (cytosol, nucleus,
                      nucleolus, mitochondrion, apicoplast, ribosome, proteasome, IMC, tubulin
                      cytoskeleton) or is a resident compartment of the secretory route (ER, Golgi).

Markers of the niches that *do* deliver protein past the parasite surface -- dense granules, rhoptries,
micronemes, the apical complex, endomembrane vesicles -- and of the parasite plasma membrane are NOT
negatives: residence there is compatible with reaching the host, and whether a given one does is the
very question. `NICHE_VERDICT` records that judgement per niche, with its reason.

**Variants.** `VARIANTS` names four labels so the figures can state which one they used:

  papers        the current label (72 positive / 679 paper-studied-and-silent) -- the baseline
  evidence      the information map flag: evidence-backed negatives only (65 / 520)
  union         `evidence` plus the literature positives on genes the map says nothing about
  secretory     positives against the curated and gold negatives ALONE (no hyperLOPIT markers): the
                hard question, "among proteins of the secretory route, which ones reach the host?"

`secretory` is the one that answers the biology. `evidence` and `union` mix in negatives drawn from a
different part of the cell, so a model can separate them on "is this protein secreted at all", which
sequence answers on its own; `label_circularity` measures how far each variant is a restatement of the
hyperLOPIT niche (the mistake that sank the first "effect on host" label, Cramer V 0.99).
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

#: What the label claims, written out. Quoted in the label catalogue and the figure legends.
DEFINITION = (
    "Host-facing: the protein, or a cleaved part of it, is found beyond the parasite plasma membrane "
    "facing the host -- at the parasitophorous vacuole membrane (PVM), in the host cytosol, host "
    "nucleus, host plasma membrane or a host organelle, at the moving junction, or in the PV lumen when "
    "it is exported further or engages a host factor. Residence in a dense granule, a rhoptry, a "
    "microneme or the PV lumen is NOT enough, and neither is a host phenotype without a localisation "
    "beyond the parasite surface. Not host-facing: the protein is shown to reside inside the parasite "
    "plasma membrane, or it travels the secretory route and its published localisation stops at the "
    "parasite surface, in the vacuole or in the vacuole membrane without reaching the host.")

#: Where the definition comes from: the review that wrote it and the artifact Einar decided it on.
DEFINITION_SOURCE = ("results/host_facing_truth_candidates_2026_11_04/README.md (definition), "
                     "results/host_facing_truth_2026_11_04 (Einar's review of 140 published claims, "
                     "2026-11-04)")

POSITIVE = "host-facing"
NEGATIVE = "not host-facing"

#: Each Barylyuk 2020 hyperLOPIT marker niche: whether residence there settles the question, and why.
#: "inside" -- inside the parasite plasma membrane, off the route to the vacuole: a negative.
#: "secretory resident" -- a resident compartment of the secretory route, not a delivery organelle: a
#: negative, but one that depends on the marker really being a resident rather than a protein in transit.
#: "delivers" -- an organelle whose contents are discharged past the parasite surface: NOT a negative.
#: "surface" -- the parasite plasma membrane: its outer face meets the vacuole, so it is left unlabelled.
NICHE_VERDICT = {
    "cytosol": ("inside", "parasite cytosol"),
    "nucleus - chromatin": ("inside", "parasite nucleus"),
    "nucleus - non-chromatin": ("inside", "parasite nucleus"),
    "nucleolus": ("inside", "parasite nucleolus"),
    "mitochondrion - membranes": ("inside", "parasite mitochondrion"),
    "mitochondrion - soluble": ("inside", "parasite mitochondrion"),
    "apicoplast": ("inside", "apicoplast, a parasite organelle"),
    "40S ribosome": ("inside", "parasite ribosome"),
    "60S ribosome": ("inside", "parasite ribosome"),
    "19S proteasome": ("inside", "parasite proteasome"),
    "20S proteasome": ("inside", "parasite proteasome"),
    "IMC": ("inside", "inner membrane complex, under the parasite plasma membrane"),
    "tubulin cytoskeleton": ("inside", "parasite cytoskeleton"),
    "ER 1": ("secretory resident", "endoplasmic reticulum, a resident compartment of the secretory route"),
    "ER 2": ("secretory resident", "endoplasmic reticulum, a resident compartment of the secretory route"),
    "Golgi": ("secretory resident", "Golgi, a resident compartment of the secretory route"),
    "dense granules": ("delivers", "dense granules discharge into the vacuole and past the PVM"),
    "rhoptries 1": ("delivers", "rhoptries inject into the host cell"),
    "rhoptries 2": ("delivers", "rhoptries inject into the host cell"),
    "micronemes": ("delivers", "micronemes discharge at the parasite surface and the host membrane"),
    "apical 1": ("delivers", "apical complex, the discharge site"),
    "apical 2": ("delivers", "apical complex, the discharge site"),
    "endomembrane vesicles": ("delivers", "vesicles of the route to the vacuole"),
    "PM - integral": ("surface", "parasite plasma membrane: its outer face meets the vacuole"),
    "PM - peripheral 1": ("surface", "parasite plasma membrane: its outer face meets the vacuole"),
    "PM - peripheral 2": ("surface", "parasite plasma membrane: its outer face meets the vacuole"),
}

#: Verdicts that make a hyperLOPIT marker a negative.
NEGATIVE_VERDICTS = ("inside", "secretory resident")

#: How an evidence row's `dataset` string is read back into the kind of evidence it is.
_KINDS = (
    ("Barylyuk 2020 hyperLOPIT marker of ", "hyperLOPIT marker"),
    ("Einar review ", "curated review"),
    ("hostfacing_goldsets.json gold_negative", "gold negative"),
    ("hostfacing_goldsets.json", "gold positive"),
    ("pvm_proximity", "PVM proximity labelling"),
    ("host_interactions.parquet", "published host-protein interaction"),
    ("QuickGO/GOA experimental", "experimental GO host-cell component"),
    ("deposit:parascape/data/deposit_host_k562_rhoptry_screen", "host rhoptry-injection screen"),
)


def source_kind(dataset) -> str:
    """The kind of evidence an information-map `dataset` string records ("" when it is not recognised)."""
    text = str(dataset)
    for prefix, kind in _KINDS:
        if text.startswith(prefix):
            return kind
    return ""


def source_niche(dataset) -> str:
    """The hyperLOPIT niche a marker row names, or "" for any other row."""
    text = str(dataset)
    prefix = "Barylyuk 2020 hyperLOPIT marker of "
    if not text.startswith(prefix):
        return ""
    return text[len(prefix):].split(" (a compartment")[0].strip()


def evidence(root: str) -> pd.DataFrame:
    """The `host_facing` rows of a published information map, with `kind` and `niche` read back.

    :param root: an information-map directory (holding `evidence.parquet`).
    """
    path = os.path.join(root, "evidence.parquet")
    e = pd.read_parquet(path)
    e = e[e["trait"].astype(str) == "host_facing"].copy()
    e["kind"] = [source_kind(d) for d in e["dataset"]]
    e["niche"] = [source_niche(d) for d in e["dataset"]]
    e["flag"] = e["value"].astype(str).str.lower().map({"yes": True, "no": False})
    return e.reset_index(drop=True)


def niche_table() -> pd.DataFrame:
    """`NICHE_VERDICT` as a table: niche, verdict, reason, whether it may supply negatives."""
    return pd.DataFrame([{"niche": n, "verdict": v, "reason": r, "negative": v in NEGATIVE_VERDICTS}
                         for n, (v, r) in NICHE_VERDICT.items()]).sort_values(["verdict", "niche"],
                                                                             ignore_index=True)


def unknown_niches(ev: pd.DataFrame) -> list:
    """Niches in the evidence that `NICHE_VERDICT` does not judge: a release that adds one must be read."""
    seen = {n for n in ev["niche"] if n}
    return sorted(seen - set(NICHE_VERDICT))


def provenance(root: str, lit: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per gene with a host-facing call, saying what the call is and what settles it.

    The call follows the information map: the strongest evidence wins (highest probability, then source
    tier), exactly as `information_map.build` resolves the flag, so this table and the map agree. Genes
    whose only evidence is residence in a niche that delivers protein past the parasite surface, or in
    the parasite plasma membrane, get no call.

    :param root: an information-map directory.
    :param lit: `literature_findings.labels` output (indexed by gene), for the `lit_host_facing` column.
    :returns: gene_id, call, probability, source_tier, kind, niche, reference, dataset, and the flags
        `from_map`, `lit_positive`, `hard_negative` (a negative from curated review or a gold set).
    """
    ev = evidence(root)
    bad = unknown_niches(ev)
    if bad:
        raise KeyError(f"hyperLOPIT niches with no verdict in NICHE_VERDICT: {bad}")
    usable = ev["flag"].notna() & ((ev["niche"] == "") | ev["niche"].map(
        lambda n: NICHE_VERDICT.get(n, ("", ""))[0] in NEGATIVE_VERDICTS).fillna(False))
    ev = ev[usable].copy()
    rank = {"observed-direct": 0, "observed-curated": 1, "observed-proximity": 2}
    ev["_rank"] = ev["source_tier"].map(rank).fillna(len(rank))
    best = (ev.sort_values(["gene_id", "probability", "_rank", "value"], ascending=[True, False, True, True])
            .drop_duplicates("gene_id"))
    out = pd.DataFrame({
        "gene_id": best["gene_id"].astype(str).to_numpy(),
        "call": np.where(best["flag"].to_numpy(bool), POSITIVE, NEGATIVE),
        "probability": best["probability"].to_numpy(float),
        "source_tier": best["source_tier"].astype(str).to_numpy(),
        "kind": best["kind"].astype(str).to_numpy(),
        "niche": best["niche"].astype(str).to_numpy(),
        "reference": best["reference"].astype(str).to_numpy(),
        "dataset": best["dataset"].astype(str).to_numpy()})
    out["from_map"] = True
    out["hard_negative"] = (out["call"] == NEGATIVE) & out["kind"].isin(["curated review", "gold negative"])
    out["lit_positive"] = False
    if lit is not None and len(lit) and "lit_host_facing" in lit:
        pos = set(pd.Index(lit.index[lit["lit_host_facing"].astype(bool)]).astype(str))
        out["lit_positive"] = out["gene_id"].isin(pos)
        extra = sorted(pos - set(out["gene_id"]))
        if extra:
            add = pd.DataFrame({"gene_id": extra, "call": POSITIVE, "probability": np.nan,
                                "source_tier": "read from papers", "kind": "single-gene paper", "niche": "",
                                "reference": "", "dataset": "literature_affinage", "from_map": False,
                                "hard_negative": False, "lit_positive": True})
            out = pd.concat([out, add], ignore_index=True)
    return out.sort_values("gene_id", ignore_index=True)


#: The labels this module can build. Each: what it is for, and how its two classes are drawn.
VARIANTS = {
    "papers": "the current label: a paper reports host-facing, against a paper that reports nothing",
    "evidence": "the information map flag: evidence-backed negatives only",
    "union": "the map flag plus literature positives on genes the map says nothing about",
    "secretory": "positives against the curated and gold negatives alone (no hyperLOPIT markers)",
}


def papers_label(gene_ids, lit: pd.DataFrame) -> np.ndarray:
    """The CURRENT label, rebuilt here so the baseline is read from one place: a literature host-facing
    finding is positive, and any other gene a paper studied is negative."""
    t = lit.reindex(pd.Index(gene_ids).astype(str))
    studied = pd.to_numeric(t.get("lit_n_papers"), errors="coerce").fillna(0) > 0
    hf = t["lit_host_facing"].fillna(False).astype(bool)
    return np.where(hf, POSITIVE, np.where(studied, NEGATIVE, None)).astype(object)


def label(gene_ids, prov: pd.DataFrame, variant: str, lit: pd.DataFrame | None = None) -> np.ndarray:
    """The per-gene label of one variant, None where the gene carries no call.

    :param gene_ids: the genes of the node table, in its order.
    :param prov: `provenance` output.
    :param variant: a key of `VARIANTS`.
    """
    if variant not in VARIANTS:
        raise KeyError(f"unknown host-facing label variant {variant!r}; choose from {sorted(VARIANTS)}")
    ids = pd.Index(gene_ids).astype(str)
    if variant == "papers":
        if lit is None:
            raise ValueError("the 'papers' variant needs the literature labels")
        return papers_label(ids, lit)
    rows = prov
    if variant == "evidence":
        rows = rows[rows["from_map"]]
    elif variant == "secretory":
        rows = rows[(rows["call"] == POSITIVE) | rows["hard_negative"]]
    m = rows.drop_duplicates("gene_id").set_index("gene_id")["call"].reindex(ids)
    return np.array([None if pd.isna(x) else str(x) for x in m], object)


def all_labels(gene_ids, prov: pd.DataFrame, lit: pd.DataFrame | None = None,
               variants=tuple(VARIANTS)) -> dict:
    """{variant: (per-gene label, "binary", the columns the label is defined by)} for the benchmark.

    The target columns are the assays the label is near a restatement of, for
    `infer_benchmark.exclusions` to drop from every view: PVM proximity labelling, the host-transcription
    effector screen, organelle-surface proximity labelling, the per-gene counts those assays feed
    (`n_host_targets`, `n_proximity_partners`), and -- for every variant that draws a negative from a
    hyperLOPIT marker -- the whole place view and every lopit column.

    They are what the label DECLARES, not what a given run happened to use. The Figure 2 strategy has no
    place view and no lopit column, so for that run only the two interaction counts are at issue, and they
    sit in the `interaction` view; a run that keeps them should report the `interaction partners` arm of
    `inference_findings.type_blocks` beside the integrated score, so the reader can see how much of the
    prediction rests on evidence that is nearly the conclusion.
    """
    out = {}
    for v in variants:
        cols = ["pvm_proximity", "hosttx_effectors", "organelle_surface_turboid", "n_host_targets",
                "n_proximity_partners"]
        if v in ("evidence", "union"):
            cols.append("__place__")
        out[v] = (label(gene_ids, prov, v, lit), "binary", cols)
    return out


def composition(gene_ids, prov: pd.DataFrame, lit: pd.DataFrame | None = None,
                variants=tuple(VARIANTS)) -> pd.DataFrame:
    """Per variant: genes labelled, positives, negatives, the positive share, and the chance rate of the
    positive class (its share among labelled genes -- what `inference_findings.chance_corrected` divides
    out, so a label cannot look good by being mostly one value)."""
    rows = []
    for v in variants:
        y = pd.Series(label(gene_ids, prov, v, lit), dtype=object)
        k = y[y.notna()].astype(str)
        p, n = int((k == POSITIVE).sum()), int((k == NEGATIVE).sum())
        rows.append({"variant": v, "definition": VARIANTS[v], "genes_labelled": len(k),
                     "positives": p, "negatives": n,
                     "positive_share": p / len(k) if len(k) else np.nan,
                     "chance_rate_positive": p / len(k) if len(k) else np.nan,
                     "chance_rate_majority": max(p, n) / len(k) if len(k) else np.nan})
    return pd.DataFrame(rows)


def negative_sources(prov: pd.DataFrame) -> pd.DataFrame:
    """Where the negatives come from: one row per kind and niche, with its gene count and a reason."""
    n = prov[prov["call"] == NEGATIVE]
    g = n.groupby(["kind", "niche"], dropna=False).agg(genes=("gene_id", "nunique"),
                                                       references=("reference", "nunique")).reset_index()
    g["reason"] = [NICHE_VERDICT.get(x, ("", "published localisation stops short of the host"))[1] or
                   "published localisation stops short of the host" for x in g["niche"]]
    g["hard_negative"] = g["kind"].isin(["curated review", "gold negative"])
    return g.sort_values(["hard_negative", "kind", "niche"], ascending=[False, True, True], ignore_index=True)


def positive_sources(prov: pd.DataFrame) -> pd.DataFrame:
    """Where the positives come from: one row per kind, with its gene count."""
    p = prov[prov["call"] == POSITIVE]
    return (p.groupby("kind").agg(genes=("gene_id", "nunique"), references=("reference", "nunique"))
            .reset_index().sort_values("genes", ascending=False, ignore_index=True))


def cramer_v(a, b) -> float:
    """Cramer's V between two categorical arrays, over the genes that carry both (NaN when either is
    constant). Einar 2026-11-04: the first host-facing label reached 0.99 against the hyperLOPIT niche,
    which made every association with localisation circular -- so every variant is measured this way."""
    from scipy.stats import chi2_contingency
    x = pd.Series(a, dtype=object)
    y = pd.Series(b, dtype=object)
    k = x.notna() & y.notna()
    if k.sum() < 2:
        return float("nan")
    T = pd.crosstab(x[k].astype(str), y[k].astype(str))
    if min(T.shape) < 2:
        return float("nan")
    chi2 = chi2_contingency(T, correction=False)[0]
    return float(np.sqrt(chi2 / (T.to_numpy().sum() * (min(T.shape) - 1))))


def label_circularity(gene_ids, prov: pd.DataFrame, niche, lit: pd.DataFrame | None = None,
                      variants=tuple(VARIANTS)) -> pd.DataFrame:
    """Per variant, how far the label is a restatement of the hyperLOPIT niche: Cramer's V, the genes
    both cover, and the share of the label's genes that carry a curated niche."""
    rows = []
    nn = pd.Series(niche, dtype=object)
    for v in variants:
        y = pd.Series(label(gene_ids, prov, v, lit), dtype=object)
        both = int((y.notna() & nn.notna()).sum())
        rows.append({"variant": v, "cramer_v_vs_hyperlopit_niche": cramer_v(y, nn),
                     "genes_with_both": both,
                     "share_of_labelled_with_a_niche": both / max(int(y.notna().sum()), 1)})
    return pd.DataFrame(rows)
