# 107 As many biological labels as possible in the label catalogue
Einar 2026-12-04: "dont forget to add as many biological labels as possible to the label catalog"; "proteins in different pathways like oxidative phosphorylation or autophagy, or exocytosis — by evidence and by orthology (separate)"; motifs "cover as many as possible: ESCRT (PTAP/PSAP …), FFAT and so on"; "Life cycle stage, Type (I, II, III + atypical), Motif, 2D domain, 3D domain, Function (kinase, chaperone …), copied labels also by tertiary-structure orthology".
STATE 2026-12-04 — built: hyperLOPIT, hyperLOPIT by orthology, compartment (papers), host-facing (papers), cell-cycle phase, EC class, STRING measured / by orthology, CORUM by orthology, KEGG by orthology, life-cycle stage, function class, sequence domain (InterPro), strain-biased expression, presence across strains, motifs (360 ELM + apicomplexan classes; dataset only). Queued/running: structural domain (Foldseek, sched 5923), divergent allele (sched 5922), GO process by evidence / by orthology (agent).
TO ADD (each with evidence type kept separate: observed / copied by orthology / read from papers):
- GO molecular function and GO cellular component, by evidence and by orthology (same machinery as GO process)
- Essentiality class ONLY where a screen's authors made the call (the screen scores themselves are features, not labels)
- PTM presence: phosphorylation, palmitoylation, ubiquitination, acetylation, m6A on the transcript where measured
- Protein complexes measured in Toxoplasma (crosslinking MS, IP-MS bait groups)
- Conservation class (eukaryote-wide / apicomplexan / coccidian / Toxoplasma-specific) from orthology profiles
- Gene family (OrthoMCL / named families: SRS, ROPK, AP2, TgPKs …)
- Membrane topology class (SP, TM, GPI, SP+TM) and intrinsic disorder class (pLDDT bins)
- Expression timing (cell-cycle peak cluster) and stage specificity
- Effect on host (host transcription screen), host-facing (papers) extended (see 112)
- Plasmodium ortholog location (Pf LOPIT) and essentiality (PlasmoGEM, by orthology)
- Structure-based copies: hyperLOPIT / CORUM / KEGG / STRING transferred through Foldseek structural matches (separate from sequence orthology)
- Motif as a selectable label on the page and in the app (pick a class; positive-only)
DONE WHEN: every label has a catalogue entry (evidence type, sources with PMID), a parquet + sidecar, appears in labels.json, the page and the app, and its inference is calibrated.

Einar 2026-12-04: "isnt this [ESCRT recruitment screen hits] a feature in parascape not a label?" -- yes: measurements
(screen coefficients, fitness scores, expression values) are FEATURES (profile columns, gene card, colour gradient);
labels are categorical targets the inference predicts and the benchmarks score. The ESCRT screen stays a feature
(see 110); fitness scores stay features; derived categories (stage specificity, timing) are labels only as
categories, with their numbers kept as features.

Einar 2026-12-04: approved the label list ("that looks good!"): existing 12 labels; to add GO process / function / component by evidence and by orthology, host-facing extended with sub-types, complexes measured in T. gondii, gene family, author-called essentiality, Plasmodium-ortholog location and essentiality, structure-based copies, structural domain, motif. Topology, disorder, conservation class, expression timing, stage specificity and effect on host are features, not labels.

Einar 2026-12-04: "make sure to clearly mark what is from 3Di (3D structure based annotation with foldseek) and what is from protein sequence (2D structure based annotation), and what is from DNA orthology (alignment on the DNA level for example)". -> every label carries a ROUTE: measured / papers / protein sequence (OrthoMCL, InterPro, motifs, sequence-based GO) / 3D structure (Foldseek 3Di) / DNA level (synteny, genome alignment); shown in the label name, the legend source box and the app.

Einar 2026-12-04: "make sure to clearly mark what is from 3Di (3D structure based annotation with foldseek) and what is from protein sequence (2D …), and what is from DNA orthology". DONE: route field in labels.json + Colour-by grouped by route on the page (site-src 316014e). Also agreed: measurements (e.g. the ESCRT screen) are features, not labels.
