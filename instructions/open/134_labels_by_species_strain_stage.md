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
