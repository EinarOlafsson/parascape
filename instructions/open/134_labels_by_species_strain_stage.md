# 134 Labels carry species, strain and life-cycle stage (gene maps and information slots)
Einar 2026-12-10: "for the gene maps and information slots, strain and lifecycle stage should be taken into account. And for Plasmodium, so should species. For example it is possible that a gene for one Plasmodium species has one function, or localization, etc. And the same gene might have another label in another Plasmodium species."
UNDERSTOOD AS: every label / slot value / literature finding records its context (species for Plasmodium with the orthologue mapping kept explicit, strain, stage); gene maps, gene card, information slots, Infer and the benchmarks keep contexts separate (shown per context, filterable, never silently merged); a disagreement between contexts is reported as such, not as a conflict or error.
STATE 2026-12-10: literature run 132 readers now record species/strain/stage on every finding and keep other-Plasmodium-species findings as findings (READER_PROMPT update); Pf batches 000-011 were read before this and need a cheap pass to (a) move other-species doubts into findings with species, (b) fill strain/stage from the abstracts.
- [ ] audit where labels are stored today and which already carry strain/stage/species (slots, label catalogue 103, sample facts 126, Pf pages)
- [ ] schema: context columns on every label table; orthologue mapping for non-falciparum species
- [ ] gene card / information slots: per-context display
- [ ] gene maps: context filter (species/strain/stage) on the network pages and app
- [ ] Infer / benchmarks: train and score within context; cross-context disagreement as its own output
- [ ] literature 132: context fields loaded; re-pass of Pf batches 000-011

Einar 2026-12-10 (later): "You can treat cross species and cross strain labels as a type of orthology."
UNDERSTOOD AS: a label measured in another Plasmodium species or another strain is applied to the reference gene as evidence type "orthology transfer" (same group as labels copied by orthology), separate from labels measured in that species/strain directly; the source species/strain/stage stay recorded. Literature tables (132): findings whose species/strain differ from the reference (P. falciparum 3D7 / T. gondii ME49-type reference strain set) are tagged evidence_type=orthology.
- [ ] evidence_type column (direct | orthology) on label and literature tables; circularity/benchmark tables treat orthology-transferred labels as their own provenance group

Einar 2026-12-10 (later): "Here the closer the species is the more weight the orthology has."
UNDERSTOOD AS: each orthology-transferred label gets a weight that falls with evolutionary distance between the source species/strain and the reference (Plasmodium: Laverania (P. reichenowi, P. praefalciparum) closest to P. falciparum, then primate parasites (P. vivax, knowlesi, cynomolgi), then rodent parasites (P. berghei, yoelii, chabaudi); Toxo strains by lineage/haplogroup distance to the reference). Weights come from a published phylogeny / divergence estimate (cited), recorded per label; inference and the gene card use them; the benchmarks test whether the weighting improves accuracy (positive/negative controls) before it is the default.
- [ ] distance table (species and strain) with source; weight function; benchmark of weighted vs unweighted
