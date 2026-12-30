# 143. Cut shallow parasite proteins into fragments and search each piece for its own alignment

**Einar, 2026-12-30.** The alignments for the parasite proteins are very shallow. Test whether
cutting a protein up and building an alignment **per fragment** recruits more homologues than
searching the whole protein, giving more depth and therefore better folds.

## THE PREMISE IS WORSE THAN HE THINKS, AND THAT IS THE ARGUMENT FOR DOING THIS

Measured 2026-12-30 on the 157 distinct bait fragments (93 accessions) in
`toxoplasma_projects/af3_folding/reports/features_master.csv`:

| unit counted | n | median depth | below 30 | below 100 |
|---|---|---|---|---|
| per distinct bait fragment | 157 | **9** | 83 % | 93 % |
| per fold, as the screen meets them | 1,571 | **6** | 95 % | 98 % |
| per accession, its shallowest fragment | 93 | **6** | 88 % | 98 % |

**Both numbers are right and they answer different questions**: 9 is the typical fragment, 6 is the
typical fold, because a bait appearing in many pairs is counted many times. Name the unit whenever
either is quoted. The host side for comparison has a median of **2,592** sequences — three orders of
magnitude more. AlphaFold is running close to single-sequence mode on the parasite side of
essentially every fold in both screens, and anything that moves this is worth more than any scoring
column in instruction 141 or 142.

**The effect of depth on quality is UNKNOWN from existing data, and must not be quoted from it.** I
first wrote that depth buys chain quality (+0.35) but not interface quality (-0.05). Those figures do
not establish anything, for three reasons, each sufficient on its own:

1. **They pool two chains that differ by three orders of magnitude.** Split, bait depth against bait
   chain pLDDT is +0.172 and host depth against host chain pLDDT is +0.440; the pooled +0.35 sits
   between them and is dominated by the host. The host figure says nothing about deepening a *bait*
   alignment, which is what this instruction is about.
2. **The sign flips with fragment length**, so there is no single effect to quote. Bait depth against
   interface pLDDT by quartile of bait fragment length: -0.148, -0.274, -0.139, **+0.115**; against
   bait chain pLDDT: -0.046, -0.027, +0.217, **+0.500**.
3. **Decisively, depth is a per-bait constant.** `msa_A` varies across its pairs for only **30 of 93**
   baits — the same 30 that have more than one fragment. So the effective sample is about **93
   baits, not 1,571 rows**, the correlation is almost entirely *between* baits, and it is confounded
   by everything else that differs between them. This is the same shape of fault as naive tied ranks:
   a number that looks precise because the row count is large when the real sample is two orders of
   magnitude smaller.

So what 143 may claim is the premise — the alignments are catastrophically shallow — and nothing
about what depth does.

**And there is nothing to be gained by mining the existing corpus harder, because the variation is
not merely small, it is zero.** Verified both ways on 2026-12-30: the accessions whose `msa_A` varies
are *precisely* the 30 with more than one fragment, identical sets with no exception in either
direction, and the maximum number of distinct depths within a single fragment is **1**. Alignment
depth is deterministic per fragment — the same fragment always yields the same depth — so no amount
of further folding of existing fragments creates any within-fragment variation to learn from. The
only way this question can be answered is to generate the variation deliberately, which is what this
instruction does. The cheaper-looking alternative does not exist.

## THE MECHANISM IS NOT "SMALLER MEANS DEEPER", AND THE DATA SAY SO

Within these 157 fragments, depth correlates with fragment length at Spearman **+0.541**: the longer
the piece, the deeper its alignment. Taken naively that is the **opposite** of the proposal, and a
test designed as "cut smaller and expect more sequences" would fail.

The effect worth chasing is a different one. Across the 30 accessions represented by more than one
fragment, the depth of fragments **of the same protein** differs by a median factor of **4**, a third
quartile of **17**, and a maximum of **4,422**. Which piece of a protein is searched changes the
depth by orders of magnitude. The reason is that a *T. gondii* protein is typically a conserved
domain embedded in long lineage-specific, low-complexity sequence, and a full-length query is
dominated by the bulk that has no homologues, so the conserved part never gets the hits it would
collect on its own. The hypothesis to test is therefore:

**A fragment that isolates a conserved region recruits homologues the full-length query misses,
while a fragment that cuts through low-complexity sequence recruits nothing.**

That is testable, and it predicts the gain is uneven by design: large for some proteins, zero for
most.

## WHAT IS MISSING BEFORE IT CAN BE TESTED

**There is no full-length arm.** All 157 chains measured above were already searched as fragments,
so the comparison that answers the question has never been run. The test needs, for the same
protein: the full-length alignment, the fragment alignments, and a fold scored both ways.

## HOW TO TEST IT

1. **Pick the panel from the shallow end, not at random.** About 40 proteins from the 83 % below 30
   sequences, chosen to span the segment types the two screens already define: single-domain,
   multi-domain, one with long low-complexity flanks, and a membrane protein with inter-span regions.
   Include a handful of deep ones as the **negative control**: if fragmenting a protein that already
   has thousands of sequences also raises its depth, the gain is an artefact of the search, not
   biology.
2. **Search three ways per protein**: full length; the segments of the shared segment table
   (instruction 141 and 142); and a sliding window independent of that table, so the result is not an
   artefact of how the segments were drawn.
3. **Report depth as effective depth, not raw hit count.** A raw count rises with any relaxation of
   the search; Neff at a sequence identity cut-off (80 % is the usual choice) is what AlphaFold
   actually benefits from. Record both, and the coverage of the query each alignment achieves.
4. **Then fold, because depth is not the readout.** Refold a subset both ways and compare `plddt_A`,
   `if_plddt`, `pdockq2max` and the seed spread with `fold_features.py` (`msa_A`, `msa_B`, `msa_min`
   and `msa_log_ratio` are already in that schema, so no new columns are needed). **A deeper
   alignment that does not fold better is a negative result and is reported as one.** It is a real
   possibility: a fragment search can recruit distant and partial homologues that add noise rather
   than signal.
5. **The design is PAIRED AND WITHIN BAIT, and that is the whole point.** Pair on the **identical
   bait fragment against the identical partner**, change only how the alignment was built, and
   compare the paired differences. Do **not** correlate depth against quality across the corpus
   again: that is the between-bait comparison which reason 3 above shows is meaningless. Any
   uncertainty on the result comes from a **cluster bootstrap over baits**, never over rows, because
   the effective sample is the number of baits.
6. **Watch the memory.** Stock HMMER has no `--seq_limit` and a single jackhmmer run reached 118 GB
   here ([[af3-jackhmmer-oom-hazard]]). Fragment searches multiply the number of runs, so each goes
   under `ulimit -v` and MSAs are cached once per chain or segment.

## HOW TO KNOW IT WORKED

Per protein, the change in effective depth and the change in fold quality, with the deep-protein
controls alongside. The result is a **rule**, not a number: which proteins to fragment before
searching, decided by a property knowable in advance (low-complexity fraction, domain annotation,
length) rather than by having run both. If no such property predicts the gain, the honest answer is
that each protein has to be searched both ways, and the cost of that goes in the report.

## WHY IT MATTERS BEYOND THE TWO SCREENS

The segment table of instructions 141 and 142 already exists for a different reason — folding only
what reaches the host. If per-segment searching also deepens the alignments, the two decisions agree
and the screens get better folds for free. If it does not, the segment table stays as it is and the
shallowness stands as a stated limit on every call either screen makes.
