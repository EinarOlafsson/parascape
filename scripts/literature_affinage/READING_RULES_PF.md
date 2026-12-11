# Reading rules: the free *Plasmodium falciparum* Affinage run, Stage 1

The Toxoplasma rules (`READING_RULES.md`), with this organism's compartments, stages and identifier forms. You read each abstract ONCE and record findings for each listed ParaScape gene that the paper names. Everything not restated here is unchanged.

## What counts as a finding

Keep a finding ONLY if THIS paper reports a direct experiment establishing it for THIS gene product.

**Admit:**
- **Localisation** by imaging (IFA, an endogenous tag, immuno-EM, expansion microscopy) or by fractionation.
- **Partners** by co-IP, pulldown, BioID or TurboID, cross-linking, yeast two-hybrid, or reconstitution. If a partner is named, put its ParaScape gene id in `partner_gene_ids` when it is one of the listed genes; otherwise give its name in `partner_names`.
- **Complexes** shown biochemically or structurally.
- **Activity**: an enzymatic activity from an in-vitro assay or active-site mutagenesis, or a molecular function shown directly (binding, transport, phosphorylation of a named substrate).
- **Phenotype of loss or depletion**: knockout, knockdown, the conditional systems this field uses (glmS ribozyme, DiCre/loxP, TetR-DOZI/aptamer, knocksideways, FKBP destabilisation domain, PTEX/HSP101 conditional lines), or a mutant. The phenotype must be measured; name the step affected (invasion, egress, growth, intra-erythrocytic development, gametocytogenesis, gametocyte-to-ookinete transition, mosquito transmission, liver-stage development, cytoadhesion, export, drug resistance, …).
- **Secretion, export and host-facing**: the protein is exported past the parasitophorous vacuole membrane into the erythrocyte (its cytosol, Maurer clefts, the knob or the red-cell surface), or acts on a named host protein, receptor or pathway, shown by experiment. PEXEL motif mutagenesis that moves the protein counts; a PEXEL motif merely predicted does not.
- **Structure**: an experimental structure (crystal, cryo-EM, NMR).
- **Drug and resistance biology**, which is most of this literature. Admit it only as an experiment about THIS gene product: a resistance mutation whose causal effect is shown by editing the gene (allelic replacement, CRISPR or selection plus editing), a measured change in drug susceptibility, a binding or inhibition assay against the protein, or demonstrated target engagement. Record a resistance or target result as `activity` when it is a direct molecular measurement on the protein, and as `phenotype` when it is a measured parasite phenotype of the edited gene.

**Exclude:**
- expression or transcript-level correlation only;
- association or omics-list membership only;
- a prediction (domain, AlphaFold, homology, "putative", a PEXEL or signal peptide from sequence alone);
- a claim that the paper only raises, proposes or discusses;
- findings about a different gene that only shares a name;
- **field epidemiology and surveillance**: the frequency of a *k13*, *crt*, *mdr1*, *dhfr*, *dhps* or *hrp2/3* allele (or an *hrp2/3* deletion) in patient isolates, a diagnostic-performance study, a vaccine-efficacy or antibody-prevalence survey, or a population-genetics scan. These are the largest single kind of paper in this corpus and they are NOT experiments on the gene product. A clinical or field study is admitted only when it also establishes the gene's molecular behaviour experimentally.
- **immunogenicity as a vaccine candidate**: that antibodies to a recombinant antigen are raised, or that sera recognise it, says nothing about what the protein does. Admit it only when the experiment shows the protein's own function (for example, that an antibody blocks invasion by blocking a named interaction, or that the protein binds a named host receptor).
- findings in another organism, unless the abstract shows it for the *P. falciparum* protein. See **Other Plasmodium species** below.

**Status:** `established` (the experiment supports it) or `refuted` (the paper rules it out). Keep refutations.

**No findings:** if a paper has no admissible finding for a listed gene, write NOTHING for that gene. Never pad.

**The listed gene is the subject.** Every `finding` sentence has the listed gene as its subject. Write "PTEX150 is required to export PfEMP1 to the red-cell surface", not "PfEMP1 export depends on PTEX150". A result about a protein that is NOT on the paper's gene list goes in the doubts file, not under another gene.

**Named in the abstract.** The abstract itself must name the protein: by a name, an id, or an unambiguous description. Never credit a listed gene with a finding because its product name fits a complex, family or pathway the abstract describes in general terms. "We purified the proteasome" does NOT give findings to every proteasome subunit on the list.

**Multi-gene families.** `var`/PfEMP1, *rif*, *stevor*, *clag*/RhopH, the *Pfmc-2TM* and 6-cysteine families: a finding goes to a particular gene only when the abstract names that member (`VAR2CSA`, `PF3D7_1200600`, `CLAG3.1`, `P47`). A result about "var genes", "PfEMP1" or "the RhopH complex" in general is a family-level result: write it for no gene and record it as `unlisted_protein` in the doubts file. The exception is a paper whose subject IS the named member.

**Same gene, other ids.** `PF3D7_` ids are current. The older forms this literature still cites are the same genes: `PFB0405w` and `PF02_0086` are `PF3D7_0209000`, `MAL1P4.01` is `PF3D7_0100100`. Common names are used far more often than ids: `K13`/`Kelch13`/`PfK13` (PF3D7_1343700), `Pfs25` for P25, `Pfs230` for P230, `Pfs48/45` for P48/45, `PfEMP1` for a *var* product, `PfCRT`, `PfMDR1`, `PfHRP2`, `PfAMA1`, `PfRH5`, `PfATP4`. A `Pf` prefix on a listed name is the same gene. Use the product description to match a name the abstract uses for a listed gene; write a finding only when the match is clear.

**Other Plasmodium species.** Papers on *P. berghei*, *P. yoelii*, *P. vivax*, *P. knowlesi* and *P. chabaudi* are in the corpus because the abstract names a *P. falciparum* gene the matcher resolved. A finding may be written for the listed PF3D7 gene only if the experiment was done on the *falciparum* protein, or on the *falciparum* gene expressed in the rodent or monkey parasite (a transgenic or gene-replacement line carrying the *falciparum* sequence). An experiment on the rodent or *vivax* ORTHOLOGUE is NOT a finding for the PF3D7 gene, however close the orthology: record it as `other` in the doubts file with the species and the orthologue, so the parent run can decide whether to transfer it. This matters most for transmission and liver-stage work, which is largely done in *P. berghei*.

**Human and mosquito proteins.** A finding about a host erythrocyte receptor (basigin, glycophorin, complement receptor 1), a hepatocyte receptor, or an *Anopheles* protein belongs to the parasite gene that was shown to act on it: write it under the parasite gene as `host_facing`, naming the host protein in `partner_names`. Never write it under a listed gene because the host protein appears in the abstract.

**Ectopic expression.** Expressing a parasite protein in a heterologous system (*Xenopus* oocytes, yeast, a human cell line) establishes an activity if the assay measures that activity, but it does NOT establish localisation or host_facing. An exported protein must be shown exported by the parasite.

**Incremental batches (`inc_NNN.json`).** A paper with no `already_read` key is new to the run: read it as a `batch_` paper. A paper that HAS `already_read` was read before and is listed again only for the genes in `genes`: write findings ONLY for those, and give a partner among `already_read` by its id in `partner_gene_ids`.

**Doubts file.** Write one line per doubt to `findings/<batch>.doubts.jsonl`:
```
{"pmid": "...", "gene_id": "... or \"\"", "doubt": "wrong_gene_match|unlisted_protein|ambiguous_match|other", "note": "one sentence"}
```
Use it when a listed gene looks matched to the wrong protein (`wrong_gene_match`); the paper establishes something about a protein with no listed gene, including a family-level result (`unlisted_protein`, naming the protein); you cannot tell which listed gene a name refers to (`ambiguous_match`); or the experiment was on another species' orthologue (`other`).

## Output (one JSON object per line, in the batch output file)

```
{"pmid": "...", "gene_id": "PF3D7_...", "kind": "localisation|partner|complex|activity|phenotype|host_facing|structure",
 "finding": "one plain declarative sentence, as the paper establishes it",
 "method": "e.g. IFA of endogenous GFP tag; co-IP; glmS knockdown growth assay",
 "method_tier": 1|2|3,
 "status": "established|refuted",
 "compartment": "one of the compartments below, or \"\"",
 "partner_gene_ids": [], "partner_names": [],
 "stage": "ring|trophozoite|schizont|merozoite|gametocyte|gamete|ookinete|oocyst|sporozoite|liver|\"\"",
 "open_question": "what the abstract says is still unknown, or \"\""}
```

**Method tier:**
- 1 = genetic loss-of-function with a measured phenotype, an in-vitro activity with mutants, or a structure;
- 2 = imaging, co-IP, pulldown or proximity labelling;
- 3 = anything else admitted.

**Compartments.** The 24 niches of the *P. falciparum* schizont hyperLOPIT map (Chisholm et al. 2026), which is the label the ParaScape malaria page carries, plus the terms that map has no niche for because its niches are of the schizont:

nucleus 1, nucleus 2, nucleus - histones, nucleo-cytoplasm, cytosol, ribosomes, eIF3, 19S proteasome, 20S proteasome, mitochondrion, apicoplast, ER 1, ER 2, transport vesicles, rhoptries, micronemes 1, micronemes 2, plasma membrane 1, plasma membrane 2, inner membrane complex, mitotic apparatus, erythrocyte membrane, Maurer's cleft, PVM,

plus: PV lumen, food vacuole, dense granules, exonemes, apical (unspecified), Golgi, nucleolus, host erythrocyte cytosol, knob, erythrocyte surface, crystalloid, osmiophilic bodies, cytostome.

Use the closest; use "" if none fits. Three cautions:
- a hyperLOPIT niche number (`nucleus 1` versus `nucleus 2`, `ER 1` versus `ER 2`, `micronemes 1` versus `micronemes 2`) is a cluster of that map, not something an imaging paper can establish. When the abstract shows the nucleus, the ER or the micronemes without resolving a sub-niche, write `nucleus 1`, `ER 1` or `micronemes 1` and say in `method` what was seen;
- `erythrocyte membrane` is the red-cell plasma membrane, which in that map holds the exported proteins that reach it. For the parasite's own surface use `plasma membrane 1`;
- the **food vacuole** (digestive vacuole), where haemoglobin digestion and most antimalarial action happen, has no niche in a schizont map but is a real compartment in this literature: use it, and likewise `exonemes` and `osmiophilic bodies`.
