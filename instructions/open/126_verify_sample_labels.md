# 126 Verify sample labels from the data itself (strain, species), wherever possible
Einar 2026-12-05: "when downloading sequencing we should have a mechanism to test if the label is correct. so if the label says ME49 and the data type is RNA seq we should have an automatic mechanism that checks if the sample is indeed ME49 and if it detects it not to be this should be noted. this should be done wherever possible."
PLAN: a strain/species check run on the reads while they exist (raw reads are deleted after processing, item 125):
- Toxoplasma RNA-seq / chromatin / DNA: genotype at type I/II/III diagnostic SNPs (the classic typing loci and genome-wide strain-specific k-mers in expressed genes), plus mapping rate against ME49 / GT1 / VEG; call the strain type with a confidence and the number of informative positions; compare with the metadata label; store the call, evidence and a flag (match / mismatch / undetermined) per run; never drop a run (filter on use).
- Existing runs without reads: use what is kept (the 392 runs with ME49+GT1+VEG quantification: mapping-rate comparison); the ~1,000 type I/III runs re-downloaded for item 123 get the full check as they come in.
- Plasmodium: species check (mapping share across the 7 species references) and host check; Pf strain where markers exist.
- Proteomics: strain-specific peptides (multi-strain database, item 123) as a check where coverage allows.
- Every mismatch noted in the store, on the dataset page and reported in the watchdog line.
STATE: agent dispatched 2026-12-05.
