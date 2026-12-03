"""What a parasite cannot lose, in three species, as a notebook (route B of the organism comparison).

Toxoplasma CRISPR fitness, P. falciparum piggyBac insertion saturation and P. berghei PlasmoGEM knockout
growth, each on its own identifiers in its own screen, paired by orthology and read against the matched
random-pairing null the organism figure uses. Every number comes from
`parascape.essentiality_across_species`; this script only runs it and records the output.

It draws no figure. The organism figure belongs to another piece of work; the tables here are what it can
read.

    python scripts/build_essentiality_across_species_notebook.py
"""
from __future__ import annotations

import datetime as _dt
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from notebook_runner import ExecutedNotebook  # noqa: E402

DATE = "2026_12_03"
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, "results", f"essentiality_across_species_{DATE}")
NB = os.path.join(REPO, "notebooks", f"essentiality_across_species_{DATE}.ipynb")
#: The P. berghei node table, from the pack built the same day (the space is distributed as a pack, so it
#: is not in the wheel; the build directory is where it exists in this checkout).
PB = os.path.join(REPO, "results", f"berghei_space_{DATE}", "build", "pb_gene_nodes.parquet")


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    sys.path.insert(0, REPO)
    nb = ExecutedNotebook("What a parasite cannot lose, in three species",
                          namespace={"REPO": REPO, "OUT": OUT, "PB": PB})
    nb.md("**The question.** Which genes a parasite cannot lose, in three species, each measured in its "
          "own screen and its own identifiers rather than carried across by orthology.",
          "**Three confounders, in every reading of every number below.** Assay: CRISPR knockout against "
          "insertion saturation against barcoded knockout vectors. Setting: human fibroblast culture "
          "against human erythrocyte culture against a mouse infection -- so a between-species difference "
          "is confounded with where it was measured, and this analysis cannot separate the two. "
          "Threshold: each screen calls essentiality at its own cut, and the P. falciparum cut is derived "
          "here from the shape of its distribution because the paper's own cut could not be verified.",
          "**Pairing.** Toxoplasma to P. falciparum by shared OrthoMCL group, one gene each side; "
          "P. berghei to P. falciparum by the ortholog its own table names. Toxoplasma to P. berghei is "
          "transitive through P. falciparum and is labelled as such.",
          f"Built {_dt.date.today().isoformat()}.")
    nb.code("import json, os, numpy as np, pandas as pd",
            "from parascape import essentiality_across_species as E, fdr_audit, organisms as O",
            "tg = pd.read_parquet(O.nodes_path('Tg'), columns=['gene_id', 'orthogroup', 'fit_invitro_hff', 'product'])",
            "pf = pd.read_parquet(O.nodes_path('Pf'), columns=['gene_id', 'orthogroup', 'piggybac_mis', 'product'])",
            "pb = pd.read_parquet(PB)",
            "pd.DataFrame([dict(code=c, species=m['species'], column=m['column'], assay=m['assay'],",
            "                   setting=m['setting']) for c, m in E.SPECIES.items()]).set_index('code')")
    nb.md("## 1 · The pairs, and how many genes each screen measured")
    nb.code("tg_pairs = E.one_to_one_orthologs()",
            "pb_pairs = E.berghei_falciparum_pairs(pb)",
            "pairing = dict(tg_pf_one_to_one_pairs=len(tg_pairs), orthogroups=int(tg_pairs.orthogroup.nunique()),",
            "               pb_pf_pairs=len(pb_pairs), falciparum_genes_named_twice=pb_pairs.attrs['falciparum_genes_named_twice'],",
            "               berghei_rows_naming_several_or_none=pb_pairs.attrs['several_names_dropped'])",
            "rows = E.table(tg, pf, pb)",
            "cut = E.mis_split(pf.piggybac_mis)",
            "rows = E.calls(rows, cut)",
            "rows.attrs['Pf_cut'] = cut",
            "measured = {c: int(rows[f'{c}_value'].notna().sum()) for c in E.SPECIES}",
            "placed = {c: int((rows[f'{c}_call'] != '').sum()) for c in E.SPECIES}",
            "three = int((rows[[f'{c}_value' for c in E.SPECIES]].notna().all(axis=1)).sum())",
            "pairing.update(rows=len(rows), measured=measured, placed=placed, genes_measured_in_all_three=three,",
            "               falciparum_cut_derived_here=round(float(cut), 4),",
            "               toxoplasma_cut=E.TG_ESSENTIAL, berghei_cut='the published class')",
            "print(json.dumps(pairing, indent=1))",
            "rows.to_parquet(os.path.join(OUT, 'three_species_essentiality.parquet'), index=False)",
            "rows.head(5)")
    nb.md("## 2 · Agreement between orthologs, against matched random pairing",
          "`distinguishing.pairing_null` with one unit per species: the share of orthologous pairs whose "
          "essentiality ranks sit within 20 points of each other, against the same share for 200 random "
          "re-pairings of the same two distributions. A rank is a percentile within the species, so no "
          "threshold enters here. The empirical p cannot go below 1/201.")
    nb.code("PAIRS = (('Tg', 'Pf'), ('Pf', 'Pb'), ('Tg', 'Pb'))",
            "comparisons = [E.agreement(rows, a, b) for a, b in PAIRS]",
            "A = pd.DataFrame(comparisons).set_index(['a', 'b'])",
            "A.to_csv(os.path.join(OUT, 'agreement.csv'))",
            "A[[c for c in A.columns if c not in ('status', 'delta', 'permutations')]]")
    nb.md("### An open question, not a result",
          "The two malaria parasites agree with each other no more than Toxoplasma agrees with "
          "P. berghei, across a far older divergence. This is posed as a question. Four explanations fit "
          "the same numbers and nothing here separates them: the setting (two of the three screens score "
          "growth after a clean knockout and the third scores insertion recovery, so two are closer to "
          "each other in what they measure than to the third); the assay, which here is inseparable from "
          "the setting; the pairing, since Toxoplasma to P. berghei is transitive through P. falciparum "
          "and runs only through one-to-one orthogroups, a smaller and more conserved set of genes, which "
          "would raise its agreement on its own; and only then biology. Separating them needs the same "
          "assay in two species, or one species in two settings, and neither exists here.")
    nb.md("## 3 · The two screens' own calls against each other",
          "Each screen's own cut, counted only on genes both screens placed. 'Slow' and 'Insufficient "
          "data' are not a side: a gene the screen could not call is left out rather than counted as "
          "dispensable.")
    nb.code("concordances = [E.concordance(rows, a, b) for a, b in PAIRS]",
            "C = pd.DataFrame(concordances).set_index(['a', 'b'])",
            "C.to_csv(os.path.join(OUT, 'concordance.csv'))",
            "C")
    nb.md("## 4 · What disagrees, and whether it survives the borderline cases being removed",
          "A gene essential in one species and dispensable in another is the more interesting result, and "
          "the more fragile one. The counts are repeated with the borderline calls removed: at least 0.5 "
          "away from the continuous cut on both sides, and a berghei confidence of at least 2. This is a "
          "sensitivity analysis, not a false discovery rate -- see section 5 for why a pairing null "
          "cannot give one here. A difference between species is also confounded with the setting each "
          "screen used, so what is reported is the count and the genes, not a biological claim.")
    nb.code("sensitivity, examples = [], {}",
            "for a, b in PAIRS:",
            "    d = E.disagreements(rows, a, b)",
            "    strict = E.disagreements(rows, a, b, margin=0.5, confidence=2.0)",
            "    sensitivity.append(dict(a=a, b=b, disagreements=len(d), after_borderline_removed=len(strict),",
            "                            essential_in_a_only=int((d[f'{a}_call'] == 'essential').sum()),",
            "                            essential_in_b_only=int((d[f'{b}_call'] == 'essential').sum())))",
            "    d.to_csv(os.path.join(OUT, f'disagreements_{a}_{b}.csv'), index=False)",
            "    examples[f'{a}_{b}'] = strict.head(10)",
            "S = pd.DataFrame(sensitivity).set_index(['a', 'b'])",
            "S.to_csv(os.path.join(OUT, 'disagreement_sensitivity.csv'))",
            "S")
    nb.code("ex = examples['Pf_Pb']",
            "ex[[c for c in ('Pf', 'Pb', 'product', 'Pf_call', 'Pb_call', 'Pf_value', 'Pb_value', 'Pb_confidence') if c in ex]]")
    nb.md("### Does the derived P. falciparum cut matter?",
          "The mutagenesis index is bimodal with a broad flat trough, so any single cut inside it is "
          "arbitrary. The concordance is recomputed at the derived cut and at two others spanning the "
          "trough. The rank analysis of section 2 uses no cut at all.")
    nb.code("K = E.cut_sensitivity(rows, (0.2, 0.4, cut, 0.8))",
            "K.to_csv(os.path.join(OUT, 'cut_sensitivity.csv'), index=False)",
            "K.pivot_table(index='falciparum_cut', columns=['a', 'b'], values='agreement')")
    nb.md("### What kind of gene disagrees",
          "Term groups declared in advance (`DISAGREEMENT_TERMS`): the organelles and metabolic pathways "
          "the cross-species literature already argues about, plus the ribosome and the proteasome as "
          "controls that should enrich in neither direction. Each direction is tested against the genes "
          "the two screens agree about. This says what disagrees; it is not a biological claim, because "
          "an essentiality difference between two species is confounded with the assay and the setting, "
          "and few recovered transposon insertions are not the same evidence as a knockout growing well.")
    nb.code("terms = {}",
            "for a, b in (('Pf', 'Pb'), ('Tg', 'Pb'), ('Tg', 'Pf')):",
            "    T = E.direction_terms(rows, a, b)",
            "    terms[f'{a}_{b}'] = T",
            "TT = pd.concat(terms.values(), ignore_index=True)",
            "TT.to_csv(os.path.join(OUT, 'disagreement_terms.csv'), index=False)",
            "TT[[c for c in TT.columns if not c.endswith('_p')]]")
    nb.md("## 5 · The rates, in the audit's own format",
          "The agreement rows carry a null bound: the share of agreements that random pairing would have "
          "produced. The lineage-specific rows carry no rate, and say why -- random pairing produces more "
          "disagreement than orthologs do, so it cannot bound a disagreement, and none of the three "
          "screens publishes a per-gene technical replicate that could. Correction runs across families, "
          "so this adds one family (`cross-species essentiality`) to the audit's count.")
    nb.code("audit = fdr_audit.audit_table(E.rates(comparisons, concordances))",
            "audit.to_csv(os.path.join(OUT, 'fdr_rows.csv'), index=False)",
            "json.dump(dict(pairing=pairing, agreement=comparisons, concordance=concordances,",
            "               sensitivity=sensitivity, falciparum_cut_derived_here=float(cut),",
            "               cut_sensitivity=K.to_dict('records'), disagreement_terms=TT.to_dict('records')),",
            "          open(os.path.join(OUT, 'summary.json'), 'w'), indent=1)",
            "audit[['result', 'family', 'kind', 'cases', 'fdr', 'status']]")
    nb.write(NB)


if __name__ == "__main__":
    main()
