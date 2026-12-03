"""What a parasite cannot lose, in three species, each measured in its own screen (2026-12-03).

The organism comparison of :mod:`parascape.distinguishing` is an EXPRESSION comparison, and its Plasmodium
side is one species. This module asks the other cross-species question -- which genes a parasite cannot
lose -- on data that already exists for three species, each in its own identifiers and its own screen,
with nothing carried across by orthology except the pairing itself:

    Toxoplasma gondii      `fit_invitro_hff`, CRISPR knockout fitness in human fibroblasts (Sidik 2016)
    Plasmodium falciparum  `piggybac_mis`, piggyBac insertion saturation in erythrocyte culture (Zhang 2018)
    Plasmodium berghei     `plasmogem_growth_rate`, barcoded knockout growth in mice (Bushell 2017)

**Three confounders, which a reader must carry into every number below.** A three-way agreement here is
not purely biological.

1. **Assay.** CRISPR knockout, transposon insertion saturation and barcoded knockout vectors measure
   "needed" in three different ways. A CRISPR score is depletion of guides against a library; a
   mutagenesis index is how many insertions a coding sequence tolerated; a relative growth rate is how a
   clean knockout grew against controls. They disagree for reasons that have nothing to do with the
   parasite -- guide efficiency, insertion-site bias, vector quality.
2. **Setting.** Human fibroblast culture, human erythrocyte culture and a mouse infection. A gene needed
   only in vivo is dispensable in culture and essential in a mouse. Any between-species difference found
   here is confounded with the setting it was measured in, and this module cannot separate the two.
3. **Threshold.** Each screen calls essentiality at its own cut: Toxoplasma at a phenotype score of
   ``TG_ESSENTIAL`` (the screen's convention, already used elsewhere in this package), P. berghei by the
   published class in its own table, and P. falciparum at a cut this module DERIVES from the shape of the
   mutagenesis-index distribution (`mis_split`), because the paper's own cut could not be verified from
   the sources available here. The rank analysis below needs no threshold and is the primary result; the
   call concordance is the secondary one.

**Pairing.** Toxoplasma to P. falciparum through the OrthoMCL group both node tables carry
(`bridges.orthology_links`), restricted to groups holding exactly one gene on each side, so a paralogous
family cannot contribute many pairs. P. berghei to P. falciparum through the ortholog Bushell Table S1
names, which is one to one with no collisions. Toxoplasma to P. berghei is therefore TRANSITIVE through
P. falciparum, and is labelled as such: it is not an independent ortholog assignment.

**Null.** Agreement between orthologs means nothing without the agreement between random pairs of the same
two distributions, so every comparison is reported against `distinguishing.pairing_null`, the same matched
random-pairing baseline the organism figure uses.

**What this cannot answer, and must not be read as answering.** The two malaria parasites agree with each
other no more than Toxoplasma agrees with P. berghei. That is a QUESTION, not a finding, and a caller
reporting it has to carry the alternatives: the setting (the Toxoplasma and berghei screens measure growth
after a clean knockout, the falciparum screen measures insertion recovery, so two of the three are closer
to each other in what they measure than to the third), the assay, which here is inseparable from the
setting, and the pairing -- Toxoplasma to P. berghei is transitive through P. falciparum and runs only
through one-to-one orthogroups, a smaller and more conserved set of genes, which would raise its agreement
on its own. Biology is the last of four explanations, not the first. Separating them needs the same assay
in two species, or one species measured in two settings; neither exists here.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import distinguishing as D

#: Toxoplasma CRISPR phenotype score at or below which the screen calls a gene fitness-conferring.
#: Sidik 2016's own convention, and the cut `question_registry` already uses for these columns.
TG_ESSENTIAL = -2.0
#: The P. berghei classes, as PlasmoGEM publishes them. 'Slow' is neither, and 'Insufficient data' is the
#: screen declining to answer: both are excluded from a concordance rather than pushed to a side.
PB_ESSENTIAL, PB_DISPENSABLE = ("Essential",), ("Dispensable",)
#: The three species, with the column each one's essentiality is measured in and its direction. `sign` is
#: +1 when a HIGH value means more essential, so every score can be ranked the same way round.
SPECIES = {
    "Tg": dict(species="Toxoplasma gondii", column="fit_invitro_hff", sign=-1.0,
               assay="CRISPR knockout fitness (guide depletion)", setting="human fibroblast culture",
               citation="Sidik SM et al., A genome-wide CRISPR screen in Toxoplasma identifies essential "
                        "apicomplexan genes. Cell 2016;166:1423-1435"),
    "Pf": dict(species="Plasmodium falciparum", column="piggybac_mis", sign=-1.0,
               assay="piggyBac insertion saturation (mutagenesis index)",
               setting="human erythrocyte culture",
               citation="Zhang M et al., Uncovering the essential genes of the human malaria parasite "
                        "Plasmodium falciparum by saturation mutagenesis. Science 2018;360:eaap7847"),
    "Pb": dict(species="Plasmodium berghei", column="plasmogem_growth_rate", sign=-1.0,
               assay="barcoded knockout relative growth rate", setting="mouse blood infection",
               citation="Bushell E et al., Functional profiling of a Plasmodium genome reveals an "
                        "abundance of essential genes. Cell 2017;170:260-272"),
}
#: Rank points within which two species are said to agree about a gene. 100 points is the whole range, so
#: 20 is "the same fifth of the genome"; the null says how often random pairs manage that.
DELTA = 20.0


# =============================================================================== pairing
def one_to_one_orthologs(links: pd.DataFrame | None = None) -> pd.DataFrame:
    """Toxoplasma <-> P. falciparum pairs whose orthogroup holds exactly one gene on each side.

    Built from `bridges.orthology_links`, which is this package's one implementation of that join, rather
    than from a second reading of the node tables. Groups with a paralog on either side are dropped whole:
    an expanded family would otherwise contribute as many pairs as it has members and dominate the
    agreement, and there would be no single ortholog whose essentiality to compare.
    """
    if links is None:
        from . import bridges
        links = bridges.orthology_links()
    if links.empty:
        return pd.DataFrame(columns=["orthogroup", "Tg", "Pf"])
    pairs = pd.DataFrame({"orthogroup": links["context"].astype(str),
                          "Tg": links["source_id"].astype(str), "Pf": links["target_id"].astype(str)})
    size = pairs.groupby("orthogroup").agg(tg=("Tg", "nunique"), pf=("Pf", "nunique"))
    single = size[(size.tg == 1) & (size.pf == 1)].index
    return pairs[pairs.orthogroup.isin(single)].drop_duplicates().reset_index(drop=True)


def berghei_falciparum_pairs(pb_nodes: pd.DataFrame) -> pd.DataFrame:
    """P. berghei <-> P. falciparum pairs from the ortholog named in the berghei table.

    One falciparum identifier per berghei gene; a row naming several, or none, is dropped rather than
    resolved here. The count of falciparum genes named twice is returned on the frame's `attrs` so a
    caller can report that the assignment really is one to one instead of assuming it.
    """
    ortho = pb_nodes["pf_ortholog"].astype("string")
    first = ortho.str.split(r"[;,\s]+").str[0]
    ok = first.notna() & first.fillna("").str.match(r"PF3D7_")
    pairs = pd.DataFrame({"Pb": pb_nodes.loc[ok, "gene_id"].astype(str), "Pf": first[ok].astype(str)})
    pairs = pairs.drop_duplicates().reset_index(drop=True)
    counts = pairs.Pf.value_counts()
    pairs.attrs["falciparum_genes_named_twice"] = int((counts > 1).sum())
    pairs.attrs["several_names_dropped"] = int((ortho.notna() & ~ok).sum())
    return pairs


# =============================================================================== scores
def mis_split(values, grid: int = 200) -> float:
    """A cut between the two modes of the mutagenesis-index distribution, derived from the data.

    The distribution is bimodal -- genes that tolerated insertions and genes that did not -- and the cut is
    taken at the emptiest point of a Gaussian kernel density between the two modes. Derived here and
    labelled as such: the paper's own cut could not be verified from the sources available, and inventing
    a published number would be worse than deriving one and saying so.
    """
    from scipy.stats import gaussian_kde
    x = np.asarray(pd.to_numeric(pd.Series(values), errors="coerce").dropna(), float)
    if len(x) < 100:
        raise ValueError("too few values to find a split")
    kde = gaussian_kde(x)
    xs = np.linspace(float(np.quantile(x, 0.02)), float(np.quantile(x, 0.98)), grid)
    density = kde(xs)
    peaks = [i for i in range(1, len(xs) - 1) if density[i] >= density[i - 1] and density[i] > density[i + 1]]
    if len(peaks) < 2:
        raise ValueError("the distribution does not show two modes; no split to take")
    low, high = peaks[0], peaks[-1]
    between = slice(low, high + 1)
    return float(xs[between][int(np.argmin(density[between]))])


def calls(table: pd.DataFrame, mis_cut: float) -> pd.DataFrame:
    """Each species' own essentiality call, by its own screen's cut, as "essential"/"dispensable"/"".

    An empty string means the screen did not place the gene: no measurement, a 'Slow' or 'Insufficient
    data' class, or -- for the two continuous screens -- nothing, since a cut places every measured gene.
    Keeping the third state is the point; a gene the screen could not call is not a dispensable gene.
    """
    out = table.copy()
    tg = pd.to_numeric(out.get("Tg_value"), errors="coerce")
    out["Tg_call"] = np.where(tg.isna(), "", np.where(tg <= TG_ESSENTIAL, "essential", "dispensable"))
    pf = pd.to_numeric(out.get("Pf_value"), errors="coerce")
    out["Pf_call"] = np.where(pf.isna(), "", np.where(pf <= mis_cut, "essential", "dispensable"))
    cls = out.get("Pb_class", pd.Series("", index=out.index)).astype("string").fillna("")
    out["Pb_call"] = np.where(cls.isin(PB_ESSENTIAL), "essential",
                              np.where(cls.isin(PB_DISPENSABLE), "dispensable", ""))
    return out


def table(tg_nodes: pd.DataFrame, pf_nodes: pd.DataFrame, pb_nodes: pd.DataFrame) -> pd.DataFrame:
    """One row per falciparum gene, with whichever of the three species' measurements it pairs to.

    P. falciparum is the hub because both ortholog assignments reach it: Toxoplasma through the shared
    OrthoMCL group, P. berghei through the ortholog its own table names. Ranks are percentiles WITHIN each
    species over the genes that species measured in this table, oriented so that a high rank means more
    likely essential, which is what makes three incomparable units comparable at all (and no more than
    comparable: a rank says nothing about how much).
    """
    tg_pairs, pb_pairs = one_to_one_orthologs(), berghei_falciparum_pairs(pb_nodes)
    rows = pd.DataFrame({"Pf": sorted(set(tg_pairs.Pf) | set(pb_pairs.Pf))})
    rows = rows.merge(tg_pairs[["Pf", "Tg", "orthogroup"]], on="Pf", how="left")
    rows = rows.merge(pb_pairs[["Pf", "Pb"]], on="Pf", how="left")
    tg = tg_nodes.set_index("gene_id")
    pf = pf_nodes.set_index("gene_id")
    pb = pb_nodes.set_index("gene_id")
    rows["Tg_value"] = rows.Tg.map(tg[SPECIES["Tg"]["column"]])
    rows["Pf_value"] = rows.Pf.map(pf[SPECIES["Pf"]["column"]])
    rows["Pb_value"] = rows.Pb.map(pb[SPECIES["Pb"]["column"]])
    rows["Pb_class"] = rows.Pb.map(pb["plasmogem_phenotype"]).astype("string")
    rows["Pb_confidence"] = rows.Pb.map(pb["plasmogem_confidence"])
    rows["product"] = rows.Pf.map(pf["product"]) if "product" in pf else ""
    for code, meta in SPECIES.items():
        value = pd.to_numeric(rows[f"{code}_value"], errors="coerce") * meta["sign"]
        rows[f"{code}_rank"] = value.rank(pct=True) * 100.0
    return rows


# =============================================================================== agreement
def agreement(rows: pd.DataFrame, a: str, b: str, delta: float = DELTA,
              repeats: int = 200, seed: int = 0) -> dict:
    """How far two species' essentiality ranks agree on their orthologs, against random pairing.

    `distinguishing.pairing_null` does the work, with one unit per species: it returns the observed median
    absolute rank difference and the share of pairs within `delta`, and the same two numbers for `repeats`
    random re-pairings of the same two distributions. The empirical p is the share of re-pairings that
    agreed at least as well as the orthologs did, so the floor is 1/(repeats + 1) and is reported as such.
    Spearman correlation is added because a reader will ask for it, and the AUC of one species' rank
    separating the other's own essentiality call, which is the quantity the WP6 benchmark reported.
    """
    from scipy.stats import spearmanr
    from sklearn.metrics import roc_auc_score
    both = rows.dropna(subset=[f"{a}_rank", f"{b}_rank"])
    if len(both) < 50:
        return dict(a=a, b=b, pairs=len(both), status="too few orthologs with both measurements")
    M = pd.DataFrame({f"unit_{a}": both[f"{a}_rank"].to_numpy(float),
                      f"unit_{b}": both[f"{b}_rank"].to_numpy(float)}, index=both.index)
    U = pd.DataFrame({"group": ["A", "B"]}, index=[f"unit_{a}", f"unit_{b}"])
    observed, null = D.pairing_null(M, U, delta=delta, repeats=repeats, seed=seed)
    obs_share = float(observed.share_within_delta.iloc[0])
    obs_gap = float(observed.median_abs_effect.iloc[0])
    null_share = null.share_within_delta.to_numpy(float)
    null_gap = null.median_abs_effect.to_numpy(float)
    rho = spearmanr(both[f"{a}_rank"], both[f"{b}_rank"])
    out = dict(a=a, b=b, pairs=int(len(both)), delta=delta,
               share_within_delta=round(obs_share, 4),
               null_share_within_delta=round(float(null_share.mean()), 4),
               null_share_sd=round(float(null_share.std(ddof=1)), 4),
               enrichment_over_random_pairing=round(obs_share / float(null_share.mean()), 3),
               median_rank_gap=round(obs_gap, 2), null_median_rank_gap=round(float(null_gap.mean()), 2),
               p_empirical=float((int((null_share >= obs_share).sum()) + 1) / (repeats + 1)),
               permutations=repeats, spearman_rho=round(float(rho.statistic), 3),
               spearman_p=float(rho.pvalue), status="estimated")
    for score, call in ((a, b), (b, a)):
        placed = both[both[f"{call}_call"].isin(["essential", "dispensable"])] if f"{call}_call" in both else both.iloc[:0]
        if len(placed) >= 50 and placed[f"{call}_call"].nunique() == 2:
            y = (placed[f"{call}_call"] == "essential").astype(int)
            out[f"auc_{score}_rank_predicts_{call}_call"] = round(
                float(roc_auc_score(y, placed[f"{score}_rank"])), 3)
    return out


def concordance(rows: pd.DataFrame, a: str, b: str) -> dict:
    """The two screens' own calls against each other: the 2x2, its odds ratio and a Fisher exact p.

    Only genes BOTH screens placed are counted. The counts matter more than the p here: with thousands of
    pairs, a p says only that the two screens are not independent, which nobody doubts.
    """
    from scipy.stats import fisher_exact
    both = rows[rows[f"{a}_call"].isin(["essential", "dispensable"])
                & rows[f"{b}_call"].isin(["essential", "dispensable"])]
    if both.empty:
        return dict(a=a, b=b, pairs=0, status="no gene both screens placed")
    ee = int(((both[f"{a}_call"] == "essential") & (both[f"{b}_call"] == "essential")).sum())
    ed = int(((both[f"{a}_call"] == "essential") & (both[f"{b}_call"] == "dispensable")).sum())
    de = int(((both[f"{a}_call"] == "dispensable") & (both[f"{b}_call"] == "essential")).sum())
    dd = int(((both[f"{a}_call"] == "dispensable") & (both[f"{b}_call"] == "dispensable")).sum())
    odds, p = fisher_exact([[ee, ed], [de, dd]])
    return dict(a=a, b=b, pairs=int(len(both)), essential_in_both=ee, dispensable_in_both=dd,
                essential_in_a_only=ed, essential_in_b_only=de,
                agreement=round((ee + dd) / len(both), 4),
                essential_share_a=round((ee + ed) / len(both), 4),
                essential_share_b=round((ee + de) / len(both), 4),
                odds_ratio=round(float(odds), 2), fisher_p=float(p), status="estimated")


def cut_sensitivity(rows: pd.DataFrame, cuts, pairs=(("Tg", "Pf"), ("Pf", "Pb"))) -> pd.DataFrame:
    """The call concordance recomputed at several P. falciparum cuts, because that cut was derived here.

    The mutagenesis index is bimodal with a BROAD flat trough -- about 2,085 genes below 0.2, about 2,018
    above 0.9, and roughly a thousand spread across the middle -- so any single cut inside the trough is
    arbitrary, and a result that moved with it would be a result about the cut. The rank analysis in
    `agreement` needs no cut at all and is the primary result; this says how much the secondary one moves.
    """
    out = []
    for cut in cuts:
        placed = calls(rows, float(cut))
        for a, b in pairs:
            c = concordance(placed, a, b)
            if c.get("status") != "estimated":
                continue
            out.append(dict(falciparum_cut=float(cut), a=a, b=b, pairs=c["pairs"],
                            agreement=c["agreement"], odds_ratio=c["odds_ratio"],
                            essential_share_Pf=c["essential_share_b"] if b == "Pf" else c["essential_share_a"],
                            essential_in_both=c["essential_in_both"]))
    return pd.DataFrame(out)


def disagreements(rows: pd.DataFrame, a: str, b: str, margin: float = 0.0,
                  confidence: float = 0.0) -> pd.DataFrame:
    """Genes one screen calls essential and the other dispensable, with how far each call sits from its cut.

    `margin` keeps only genes whose continuous score is at least that far from its own screen's cut, and
    `confidence` only berghei rows at or above that confidence score, so a caller can ask how many
    disagreements survive when the borderline cases are removed. That is a sensitivity analysis, not a
    false discovery rate: see `rates` for why a pairing null cannot give an FDR for a disagreement.
    """
    out = rows[(rows[f"{a}_call"].isin(["essential", "dispensable"]))
               & (rows[f"{b}_call"].isin(["essential", "dispensable"]))
               & (rows[f"{a}_call"] != rows[f"{b}_call"])].copy()
    if margin > 0:
        for code in (a, b):
            cut = {"Tg": TG_ESSENTIAL}.get(code, rows.attrs.get(f"{code}_cut"))
            if cut is not None and f"{code}_value" in out:
                value = pd.to_numeric(out[f"{code}_value"], errors="coerce")
                out = out[(value - float(cut)).abs() >= margin]
    if confidence > 0 and "Pb_confidence" in out and "Pb" in (a, b):
        out = out[pd.to_numeric(out.Pb_confidence, errors="coerce").fillna(0) >= confidence]
    keep = [c for c in ["Pf", "Tg", "Pb", "product", f"{a}_call", f"{b}_call", f"{a}_value", f"{b}_value",
                        f"{a}_rank", f"{b}_rank", "Pb_class", "Pb_confidence"] if c in out]
    return out[keep].sort_values(f"{a}_rank", ascending=False).reset_index(drop=True)


#: Term groups to count in a disagreement, declared in advance rather than read off the top of the list.
#: These are the processes the cross-species literature already argues about -- the organelles and the
#: metabolic pathways whose requirement is known to depend on the stage and the medium -- plus two
#: housekeeping groups that should NOT come out enriched in either direction and so act as a control.
DISAGREEMENT_TERMS = {
    "mitochondrion and respiration": ("mitochond", "cytochrome", "ubiquinol", "atp synthase",
                                      "oxoglutarate", "succinate", "nadh dehydrogenase"),
    "apicoplast": ("apicoplast", "plastid"),
    "fatty acid synthesis": ("acyl carrier", "fatty acid", "malonyl", "enoyl", "ketoacyl"),
    "cofactor synthesis": ("pantothen", "coenzyme a", "fad synthetase", "riboflavin", "thiamine",
                           "lipoate", "biotin", "folate"),
    "cytoplasmic ribosome (control)": ("ribosomal protein", "ribosome"),
    "proteasome (control)": ("proteasome",),
}


def direction_terms(rows: pd.DataFrame, a: str, b: str) -> pd.DataFrame:
    """For each declared term group: how often it appears among the genes only one species needs.

    Three sets are counted on the genes both screens placed -- essential in `a` only, essential in `b`
    only, and the genes the two screens agree about -- and each direction is tested against the agreeing
    set with a Fisher exact test. This is descriptive evidence about WHAT disagrees, inside the one test
    family this module registers; it is not a claim that the difference is biological, since an
    essentiality difference between two species is confounded with the assay and with the setting, and a
    transposon screen recovering few insertions in a gene is not the same evidence as a clean knockout
    growing normally. The two housekeeping groups are the control: a term group that comes out enriched in
    both directions, or one that enriches the ribosome, is measuring the screens and not the parasites.
    """
    from scipy.stats import fisher_exact
    placed = rows[rows[f"{a}_call"].isin(["essential", "dispensable"])
                  & rows[f"{b}_call"].isin(["essential", "dispensable"])].copy()
    product = placed.get("product", pd.Series("", index=placed.index)).fillna("").astype(str).str.lower()
    only_a = ((placed[f"{a}_call"] == "essential") & (placed[f"{b}_call"] == "dispensable")).to_numpy()
    only_b = ((placed[f"{a}_call"] == "dispensable") & (placed[f"{b}_call"] == "essential")).to_numpy()
    same = (placed[f"{a}_call"] == placed[f"{b}_call"]).to_numpy()
    out = []
    for group, terms in DISAGREEMENT_TERMS.items():
        hit = np.zeros(len(placed), bool)
        for term in terms:
            hit |= product.str.contains(term, regex=False).to_numpy()
        row = {"a": a, "b": b, "terms": group, "genes_with_these_terms": int(hit.sum())}
        # generic column names, so the three comparisons stack into one frame a figure can read
        for side, mask in (("essential_in_a_only", only_a), ("essential_in_b_only", only_b)):
            inside, outside = int((hit & mask).sum()), int((hit & same).sum())
            row[side] = inside
            row[f"{side}_share"] = round(inside / max(int(mask.sum()), 1), 4)
            _odds, p = fisher_exact([[inside, int(mask.sum()) - inside],
                                     [outside, int(same.sum()) - outside]])
            row[f"{side}_p"] = float(p)
        row["in_the_agreeing_genes"] = int((hit & same).sum())
        row["agreeing_share"] = round(int((hit & same).sum()) / max(int(same.sum()), 1), 4)
        out.append(row)
    T = pd.DataFrame(out)
    for side in ("essential_in_a_only_p", "essential_in_b_only_p"):
        T[side.replace("_p", "_q")] = D.bh(T[side].to_numpy(float))
    return T


# =============================================================================== rates
def rates(comparisons: list, concordances: list) -> list:
    """Rows for `fdr_audit.audit_table`: what has a null here, and what honestly does not.

    A conserved-core call -- essential in both species -- has a null: matched random pairing says how often
    two unrelated genes land in the same fifth of their genomes, so the share of agreements that random
    pairing would have produced bounds the share of the calls that mean nothing. A LINEAGE-SPECIFIC call --
    essential in one species, dispensable in the other -- has no such null, and the reason is structural:
    random pairing produces MORE disagreement than orthologs do, so a disagreement can never be
    distinguished from chance by that comparison. Its row says "cannot be estimated" and names what would
    be needed instead (a repeat of the same screen in the same species, which none of the three publishes
    per gene), because a number there would be an invented one.
    """
    rows = []
    for c in comparisons:
        if c.get("status") != "estimated":
            continue
        a, b = c["a"], c["b"]
        false_share = min(1.0, c["null_share_within_delta"] / c["share_within_delta"])
        rows.append(dict(
            result=f"essentiality agreement, {a} vs {b} (ranks within {c['delta']:.0f} points)",
            module="essentiality_across_species.agreement",
            discovery="two orthologs sit in the same part of their own species' essentiality ranking",
            null="matched random pairing of the same two distributions "
                 "(distinguishing.pairing_null, 200 re-pairings)",
            family="cross-species essentiality", kind="null bound",
            errors="", cases=c["pairs"], fdr=round(false_share, 4), fdr_lo="", fdr_hi="",
            status="estimated", corrected_within=f"empirical p from {c['permutations']} re-pairings",
            corrected_across="added here (q_paper)",
            note=f"share agreeing {c['share_within_delta']:.3f} against {c['null_share_within_delta']:.3f} "
                 f"under random pairing ({c['enrichment_over_random_pairing']}x, p = "
                 f"{c['p_empirical']:.4f}, floor 1/{c['permutations'] + 1}); Spearman rho "
                 f"{c['spearman_rho']}. Confounded with assay, setting and threshold: see the module "
                 f"docstring. {'Transitive pairing through P. falciparum.' if {a, b} == {'Tg', 'Pb'} else ''}"))
    for c in concordances:
        if c.get("status") != "estimated":
            continue
        a, b = c["a"], c["b"]
        rows.append(dict(
            result=f"lineage-specific essentiality, {a} vs {b}",
            module="essentiality_across_species.disagreements",
            discovery="a gene its own screen calls essential in one species and dispensable in the other",
            null="none available: random pairing produces more disagreement than orthologs do, so it "
                 "cannot bound this call; a technical replicate of each screen would be needed",
            family="cross-species essentiality", kind="none",
            errors="", cases=c["essential_in_a_only"] + c["essential_in_b_only"], fdr="", fdr_lo="",
            fdr_hi="", status="cannot be estimated", corrected_within="not a test: a measured count",
            corrected_across="",
            note=f"{c['essential_in_a_only']} essential in {a} only and {c['essential_in_b_only']} in {b} "
                 f"only, of {c['pairs']} genes both screens placed ({c['agreement']:.3f} agree). A "
                 f"difference between species is confounded with the setting it was measured in "
                 f"({SPECIES[a]['setting']} against {SPECIES[b]['setting']}) and with the assay; the "
                 f"count is reported, no biological claim is made from it here"))
    return rows
