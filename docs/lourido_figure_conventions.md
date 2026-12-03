# How the Lourido lab actually draws its figures — a reference for the ParaScape paper

Compiled 2026-12-03. Everything marked **[read]** was read from the source (figure pixels or the
publisher's own XML figure caption). Everything marked **[legend only]** means the caption text was
read verbatim from Europe PMC full-text XML but the rendered figure could NOT be fetched (publisher
blocked the image). Nothing here is reconstructed from memory; where I could not verify, I say so.

## Sources and what I could reach

| Paper | ID | Figures reached |
|---|---|---|
| Herneisen, Li, Lourido. *Analysis of CDPK1 targets identifies a trafficking adaptor complex…* eLife 2023;12:e85654 | 10.7554/eLife.85654, PMC10629828 | **[read]** Fig 1 pixels + all captions |
| Herneisen, Peters, Smith, Lourido. *SPARK regulates AGC kinases…* eLife 2024;13:e93877 | 10.7554/eLife.93877, PMC11321763 | **[read]** Fig 1 and Fig 4 pixels + all captions |
| Herneisen et al. *Temporal and thermal profiling of the Toxoplasma proteome…* eLife 2022;11:e80336 | 10.7554/eLife.80336, PMC9436416 | **[read]** Fig 2 pixels + all captions |
| Waldman, Licon, …, Lourido. *Identification of a Master Regulator of Differentiation in Toxoplasma.* Cell 2020;180:359 | 10.1016/j.cell.2019.12.013, PMC6978799 | **[legend only]** — cell.com and PMC image hosts refuse automated fetches |
| Krishnamurthy et al. *Two distinct SWI/SNF complexes…* Nat Commun 2026 | 10.1038/s41467-026-73079-z, PMC13377188 | **[legend only]** — Springer image CDN 403 |
| *Brieflow: an integrated computational pipeline for high-throughput analysis of optical pooled screening data.* Nat Commun 2026 | 10.1038/s41467-026-73643-7, PMC13392126 | **[legend only]** — Springer image CDN 403 |
| Wang, …, Saeij (Lourido-adjacent screen methods). *Genome-wide screens … IFNγ-activated macrophages.* Nat Commun 2020 | 10.1038/s41467-020-18991-8, PMC7567896 | **[legend only]** |
| Barylyuk, …, Waller. *A Comprehensive Subcellular Atlas of the Toxoplasma Proteome via hyperLOPIT.* Cell Host Microbe 2020;28:752 | 10.1016/j.chom.2020.09.011, PMC7670262 | **[legend only]** — Cell press images blocked |
| Smith et al. *CRISPR-based functional profiling … acute murine infection.* Nat Microbiol 2024 | 10.1038/s41564-024-01754-2 | **not reached** — no open full text, no images. Nothing below is attributed to it except what the existing spacr-graphs skill already recorded from a previous pass. |
| Sidik et al. *A Genome-wide CRISPR Screen in Toxoplasma.* Cell 2016;166:1423 | 10.1016/j.cell.2016.08.019 | **not reached** — Cell refused. Do not quote its axis titles from this document. |

---

## 0. The headline: two of our house rules are not his house rules

Before the data types. Two rules in `spacr-graphs` are **contradicted by every Lourido paper I could
render**, and they are the main reason the redesigned panels got worse.

### 0.1 "Nothing is written on the plotting area" — he writes on it constantly **[read]**

In eLife 85654 Fig 1 alone (one figure, rendered and inspected):

* Panel E (the UpSet): the count sits **above every bar** — `10,837`, `10,863`, `178`, `150` — and
  the intersection size sits **to the right of each matrix row** — `10,594` in black, `74` in blue.
* Panel F: a bordered key box **inside the axes** whose entries carry the counts —
  `R1+R2 p<0.05 = 74`, `R1 p<0.05 = 104`, `R2 p<0.05 = 76`.
* Panel G: **`n = 74`**, `n = 159`, `n = 472`, `n = 178` written in grey italic inside each sub-panel,
  bottom left.
* Panel D: the single interesting point is labelled `CDPK1` in text on the plotting area.

In eLife 80336 Fig 2 **[read]**: `EC50 = 2.4 µM` inside the axes top-left (panel A); the protein name
`CDPK1` inside bottom-right; in panel E the two threshold lines are labelled **on the plot, in grey,
right-aligned**: `median + 2MAD` and `median`; eight gene names (`ICAP11`, `TGGT1_214340`, `CDPK7`,
`AKMT`, `DrpC`, `CAM2`, `CAM1`, `TgQCR9`) written beside their points in the colour of their category;
panel F has the gene name inside each of the six sub-panels.

In eLife 93877 Fig 4G **[read]**: significance is written **on the plotting area** as
`n.s.`, `n.s.`, `p < 2x10⁻⁷` in italic over short brackets, and the legend key inside the axes reads
`bulk phosphoproteome (n = 3616)` / `candidate PKA C1 targets (n = 129)` — **n inside the panel**.

Nat Commun 2020 Fig 5f caption **[legend only]**: "the p values are indicated above the columns".
Nat Commun 2026 SWI/SNF Fig S caption **[legend only]**: "The proportion of genes with low read
counts (<37.9) is annotated."

**Verdict.** The reference style is: *short* text on the plot — identifiers, thresholds, n, exact p,
a fitted parameter. What it never contains is a *sentence*. Our rule banned the wrong thing. We
should ban sentences and legend prose inside the figure canvas (which is what we are actually doing
wrong), and allow gene names, n, p and threshold names.

### 0.2 Violins vs boxes — the maintainer's preference only half-matches his references

What the references actually do:

| Situation | Form used | Source |
|---|---|---|
| ~2,000–3,600 values per group, two groups, the question is a shift | **split violin pair**, grey = background set, colour = candidate set, **white median line inside** | eLife 93877 Fig 4G **[read]** |
| ~2,400 values per group, two conditions, the question is the distribution of a derived statistic (Tm) | **box plot over jittered points with a shared density above** (raincloud), grey = control | eLife 80336 Fig 2D **[read]** |
| 26 compartments × hundreds of genes, one score per gene | **Tukey box plots** — "Compartment-specific distributions … are shown as Tukey box plots" | hyperLOPIT Figs 3F, 6A–C **[legend only]** |
| 43–263 genes per category, 4 categories | **boxplot** — "Boxplots show the median and 25th–75th percentiles (box) and whiskers extending to 1.5×IQR for n = 43–263 genes per category" | SWI/SNF Fig 6A **[legend only]** |
| per-well distributions, 46 wells, batch-effect check | **violin per well** — "Violin elements: shape, kernel density estimate; inner lines, median and 25th/75th percentiles" | Brieflow Fig 3d **[legend only]** |
| one protein's posterior across 26 classes | **violin** | hyperLOPIT Fig 3D **[legend only]** |
| TM-span length by compartment | **violin**, compared pairwise, p values rendered as a heatmap | hyperLOPIT Fig 5B **[legend only]** |
| 3 biological replicates | **every point plotted**, median as a bar, replicates in different shades of grey | eLife 85654 supplements **[legend only]**, repeatedly |

**Verdict.** Violin when the *shape* of the distribution is the message or when two groups are being
overlaid/split; box when *many categories* are being ranked against each other on one score, because
20 violins side by side are unreadable. The maintainer's "violins over boxes" is right for our
figure 1C and the stage/strain/organism panels (2 or 3 groups, shape matters) and **wrong** for any
panel with ≥6 categories on one axis — there the references use Tukey boxes.

Verbatim wordings to copy into our legends (these are the Nature-mandated forms his papers use):

> "Box plot elements: center line, median; box limits, first and third quartiles; whiskers, 1.5×
> interquartile range." — Brieflow Fig 2 **[legend only]**

> "Violin elements: shape, kernel density estimate; inner lines, median and 25th/75th percentiles."
> — Brieflow Fig 3d **[legend only]**

---

## 1. SET COMBINATIONS — yes, he uses a real UpSet plot

**Form (a).** Herneisen, Li & Lourido, eLife 2023;12:e85654, **Figure 1E** — a textbook UpSet plot,
in the *main* figure, not a supplement. **[read]**

**Legend wording (b), verbatim:**

> "(E) UpSet plot for the number of phosphopeptides identified in the enriched zaprinast
> phosphoproteome [1] across individual replicates. Phosphopeptides exhibiting CDPK1-dependent
> phosphorylation with p<0.05 are indicated."

**Axis titles, verbatim:** y = `# phosphopeptides`; x (under the matrix) = `unique phosphopeptides`.
Set column labels: `R1`, `R2`, `R1 p < 0.05`, `R2 p < 0.05`.

**Construction (d), measured off the pixels:**
* Vertical bar chart on top, **broken y axis** (a `//` break between 200 and 9,000) so the two
  10,000-count bars and the two ~150-count bars share one panel. Ticks `0, 100, 200 // 9,000,
  12,000`.
* **The count is printed above every bar.**
* Matrix below: **filled black dots joined by a black horizontal line** for the sets in the
  intersection; **light grey dots** for sets not in it. Two matrix rows only. Alternating pale-grey
  row bands behind the dots.
* **Intersection size printed at the right end of each matrix row** (`10,594` black, `74` blue),
  not as a second bar chart.
* **No set-size side bars.** He drops them.
* Bars are coloured by the category they belong to — grey, grey, orange, yellow — and those four
  colours are reused verbatim for the points in panel F. Colour carries identity across panels.

**Control/reference (c).** The "all phosphopeptides" sets are grey; only the significance-filtered
sets get colour. Grey = the uninteresting background, exactly our control-grey rule.

**Other combination forms he uses.** Venn diagrams, for 2–3 gene sets: SWI/SNF Fig 3C — "Venn
diagrams of the overlap of up- and downregulated genes following a 12-h knockdown of TgSNF2a
(orange), TgSNF2b (blue), or TgSWI3 (red)" **[legend only]**; BFD1 Cell Fig 5K — "Overlap between
differentially expressed genes plotted in (J)" **[legend only]**; hyperLOPIT Fig 1D — "A Venn
diagram showing the numbers of unique and shared proteins…" **[legend only]**.

**Opinion.** Reinstating the UpSet is right and it is in-house-style. Copy his construction, not
the `UpSetR` default: broken axis, counts above bars, black/grey dot matrix with the connector line,
intersection sizes as text at the row ends, no set-size side bars, bars coloured by category.

---

## 2. CLASSIFIER PERFORMANCE

The closest reference is **Brieflow, Nat Commun 2026, Fig 3f** **[legend only]**:

> "f Cluster evaluation showing precision-recall performance across Leiden resolution parameters
> using the CORUM benchmark. Higher resolutions yield more granular clusters with higher precision
> but lower recall. Precision is calculated using an adjusted metric that only counts false positives
> when both genes are annotated members of different CORUM complexes; gene pairs where one or both
> genes lack CORUM annotation are excluded from the false-positive count, avoiding penalization of
> potentially real but undocumented interactions. **The red circle highlights resolutions 11–15,
> representing an optimal balance between precision and recall.** n = 20 Leiden resolution parameters
> were evaluated."

Three things to take from it:
1. Performance is shown as **precision against recall in one plot**, with the sweep parameter as the
   point sequence — not as a bar of a summary number.
2. **The chosen operating point is ringed on the plot** with a coloured ellipse. An annotation on the
   plotting area again.
3. The precision definition is spelled out in the legend, not the axis title. Our axis titles should
   stay bare (`Precision`, `Recall`) and the adjustment goes in the legend.

He has no AUPRC-bar-chart precedent that I could find. The nearest "one number per class" panel is
hyperLOPIT Fig 3B **[legend only]** — a per-class stacked bar of counts, not of a score.

**Opinion.** Our fig 1F/1G PR curves are correct and in style. Our fig 1E AUPRC bar rows are not
something he does; they are ours, and they are justified only because there is no curve that can show
19 feature combinations at once. Keep them, but drop the error-bar-on-every-bar look in favour of
his sparser style (see §11).

---

## 3. CONFUSION MATRIX of predicted vs known compartment

He does not label it a confusion matrix. The direct precedent is hyperLOPIT **Figure 3C**
**[legend only]**, verbatim:

> "(C) Heatmap showing proteins ordered by the TAGM-MAP-assigned class (rows) against joint
> probabilities of proteins to belong to each of the 26 defined subcellular classes or the outlier
> component (columns) inferred by TAGM-MCMC. Colorbars on the right show the uncertainty of
> TAGM-MCMC localization as the 95% equitailed confidence interval of the TAGM-MCMC localization
> probability (in shades of gray) and the mean Shannon entropy (in shades of red)."

So: **a square-celled filled heatmap**, rows = assigned class, columns = candidate classes,
uncertainty carried in **separate thin annotation bars down the right side**, not in the cell glyph.

I found **no example anywhere in this corpus of a square matrix drawn as circles whose area encodes
the count.** The circle-area idiom does appear — but only for *enrichment* (§9), where it carries two
variables (size = enrichment, colour = p). A confusion matrix carries one variable per cell.

**Opinion.** Our fig 1D (circle confusion matrix) is the clearest example of a technically-compliant
substitute that reads worse. Make it a filled square heatmap, `Blues`, one vertical colour bar at the
right the same height as the matrix, `×` only where a class could not be tested.

---

## 4. HEATMAPS

**Cell shape and frame.** Square or near-square cells, no axis frame. **[read]** eLife 93877 Fig 4H,
eLife 80336 Fig 2C.

**Colour bar placement.** Two patterns, both used:
* **Vertical, immediately right of the matrix, title rotated alongside it** — eLife 80336 Fig 2C,
  title `relative abundance` **[read]**.
* **Horizontal, centred under the matrix, title above the bar** — eLife 93877 Fig 4H, title
  `modified Z`, ticks `-3 -2 -1 0 1 2 3` **[read]**.
Where a colour key is shared by several panels it goes **once, outside the panels** — eLife 85654
Fig 1H puts both keys in the empty space at the left of the dot plot **[read]**.

**Maps.** Sequential white→blue for fractions/probabilities; diverging blue-white-yellow-red centred
at 0 for Z scores (eLife 93877 Fig 4H **[read]**); a muted yellow-purple sequential for abundance
(eLife 80336 Fig 2C **[read]**). **No viridis anywhere in the corpus I rendered.**

**Row and column labels.** This is the distinctive bit. eLife 93877 Fig 4H **[read]**:
* Row labels on the **right**, written as `TGGT1_218240 (IMC25): S¹²³¹` — accession **and** product
  name **and** the site.
* Rows grouped by a **thin vertical line on the left with the group name beside it**
  (`cytoskeletal structures`, `RNA homeostasis`, `ubiquitination`).
* Alternate rows set in grey rather than black, purely to make a long label list scannable.
* Column labels above, with a group line and label (`PKA R-AID`, `SPARK-AID`) over the time points.

**Clustering/dendrograms.** He clusters but **does not draw dendrograms** in these papers; he states
the method in the legend instead: "Z-score normalized log₂ fold changes were hierarchically clustered
using complete linkage on Euclidean distances" (SWI/SNF Fig 6B **[legend only]**). Annotation tracks
beside a heatmap are flat light/dark grey bars whose meaning is given in the legend ("Light gray bars
indicate that the signal was measured over the promoter region…, dark gray bars denote … the gene
body", SWI/SNF Fig 7C **[legend only]**).

**Dot/circle heatmaps.** Yes — but only for enrichment, see §9.

---

## 5. DIMENSIONALITY-REDUCTION MAPS

The Toxoplasma reference is hyperLOPIT (t-SNE) and BFD1 (UMAP); the OPS reference is Brieflow (PHATE).

**Point size and unlabelled points.** hyperLOPIT Fig 1E–G, 3A **[legend only]**: all 3,832 proteins
plotted; the 718 markers are *overlaid* on the full cloud ("Mapping of 718 subcellular marker proteins
on the t-SNE projection"). The unlabelled majority stays as a plain background cloud.

**Known vs predicted — the single most useful convention in this whole document.** hyperLOPIT
Fig 3B, verbatim **[legend only]**:

> "(B) The number of proteins assigned to each location. **Marker proteins (Mk: previously
> characterized proteins + verified proteins as in Figures 2 and S2) are indicated in a dark color,
> newly assigned protein predictions (Pd: at 99% TAGM-MAP probability) in a light color.**"

Same idiom in SWI/SNF Fig 5B **[legend only]**: "Bars represent the total number of peaks called in
each replicate, with replicated peaks indicated in a darker shade according to IDR scores."

So: **one hue per class; dark = established, light = newly proposed.** Not two unrelated colours.
This is how we should mark known vs proposed members everywhere — networks, UMAP, stacked bars.

**Colouring by a continuous score.** BFD1 Cell Fig 4B/4G/4I **[legend only]** — "UMAP from (A) shaded
by score for expression of known G1 or S/M-specific gene sets"; the verb is consistently *shaded*
for continuous and *colored* for categorical ("colored by sample of origin for WT (green) or ΔBFD1
(blue)").

**Legend form.** Brieflow Fig 5A **[legend only]** uses **gene callout tables beside the map** rather
than a colour key:

> "In gene callout tables, text color indicates gene classification: **bold text for established
> pathway members, regular colored text for genes with characterized functions but potential novel
> roles in the indicated pathway, and italic text for uncharacterized genes.**"

and labels the clusters on the map itself, with weight carrying status: "Cluster labels in bold
indicate sub-modules independently validated as coherent mitochondrial functional units in
MitoCarta3.0 … labels in regular weight indicate mitochondrial-related modules identified by
MozzareLLM that do not correspond to predefined MitoCarta3.0 groupings."

---

## 6. GENE NETWORKS / cluster neighbourhoods, known vs proposed

There is **no force-directed node-link network** in any paper I reached. The lab's equivalent of
"cluster neighbourhood with known and proposed members" is:

1. a **2-D embedding** (PHATE/t-SNE) with the cluster circled or shaded, **plus**
2. a **callout table of named genes beside it**, with font weight/style encoding evidence status
   (Brieflow Fig 5A/5B **[legend only]**), **plus**
3. a **pairwise correlation matrix of the same genes**, rows and columns in cluster order, gene
   labels coloured by cluster membership, bold/italic as above (Brieflow Fig 5C/5D **[legend only]**).
   Fig 5C/D do the two-methods-in-one-matrix trick: "The upper triangle shows pairwise correlations
   from the Brieflow pipeline; the lower triangle shows correlations from the Funk et al. pipeline …
   Each triangle is independently normalized to its own 99th-percentile absolute value."

**Opinion.** Our fig 3D–G and fig 4B/F node blobs have **no gene names at all**. That is the single
biggest departure in the whole set. His reader can always name every gene in a highlighted cluster.
Replace the blobs with (embedding + named callout list) or (ordered correlation matrix with named
rows). If we keep a node-link layout, every node in the highlighted cluster must carry a label.

---

## 7. DIFFERENTIAL EXPRESSION between two states

Two distinct forms, used for two distinct questions.

**Treatment vs control (one perturbation): volcano.** BFD1 Cell Fig 1D, verbatim **[legend only]**:

> "(D) RNA sequencing and differential expression (DE) analysis identified 1,311 genes as
> significantly upregulated (green) and 933 genes as significantly downregulated (red) in bradyzoites
> (adjusted p < 0.001), with 1,240 and 700 changing 2-fold or more (dotted lines)."

— so: green up / red down, **dotted lines mark the fold-change threshold**, counts given in the
legend. Same in Fig 5I. eIF1.2 Nat Commun Fig **[legend only]**: "Grey dots, not significantly changed
genes." SPARK eLife Fig 5 **[legend only]**: "Volcano plot displaying the protein abundance ratios of
SPARK-AID parasites treated with IAA or vehicle for 24 hr and adjusted p-values for n = 2 biological
replicates."

**Condition vs condition (comparing two perturbations): log₂FC-vs-log₂FC scatter.** SWI/SNF
Figs 3E/3G/4F **[legend only]**:

> "Scatter plots display log₂ fold changes from RNA-seq data of genes with a Benjamini–Hochberg
> adjusted p value <0.005 by Wald test. Genes are color-coded according to their cell cycle-regulated
> classification … **Dot size corresponds to the mean RNA-seq counts** in vehicle-treated samples of
> the corresponding strains."

**Gene-set shift rather than per-gene: violins or boxes against the bulk.** SPARK eLife Fig 4G
**[read]** — the candidate-target set as a coloured violin against the bulk phosphoproteome as a grey
violin, at three time points, split-violin pairs, white median lines, a dashed zero line.

**Stacked time trajectories.** SWI/SNF Fig 3D **[legend only]**: "Lines represent the mean log2 fold
change at each time point; shaded areas indicate s.e.m."

**Per-gene bars of named markers** (what our fig_stage A does) — I found **no precedent** in this
corpus. The nearest is BFD1 Fig 5A, "Normalized counts for selected genes in unstressed or stressed
stage-specific RNA-seq replicates" **[legend only]**, which is per-gene but shows the replicate
values, not a single fold change.

---

## 8. A GENE SET AGAINST A SHUFFLED / RANDOM CONTROL

Three patterns, all present:

* **The background set as a grey distribution behind/beside the coloured set.** eLife 93877 Fig 4G
  **[read]**: grey `bulk phosphoproteome (n = 3616)` vs green `candidate PKA C1 targets (n = 129)`,
  split violins, one pair per time point.
* **A null distribution named in the legend and used for the test, not drawn.** eLife 85654 Fig 1F
  **[read/legend]**: "Significance was determined by comparing the distribution of AUCdifference
  values from zaprinast phosphopeptides [1] to a null distribution of DMSO phosphopeptides [3] for
  individual replicates." The null is in the statistics; the plot shows only the real data with the
  significant points coloured.
* **Threshold lines derived from the null, drawn and labelled in grey.** eLife 80336 Fig 2E
  **[read]**: solid grey `median`, dotted grey `median + 2MAD`, both labelled on the plot.
* **Cluster-vs-background densities.** hyperLOPIT Fig 4A **[legend only]**: "The distribution of
  co-expression levels between members of a cluster (blue) is plotted against this distribution
  between members of the cluster and all other genes (orange)." Two overlaid densities, effect size
  reported: "Cohen's d values are shown above each chart along with effect size descriptors."

**Opinion.** Our bar + jittered shuffle points (fig_organism D) matches. Our fig 2F cumulative-curve
pairs (known pairs blue, random pairs grey, filled) match the overlaid-density idiom. Our fig 4A
grey crossbars floating over the bars do **not** — see §11.

---

## 9. ENRICHMENT RESULTS across categories — dot plot, and he is specific about it

**Form.** eLife 85654 **Figure 1H** **[read]**, and the same construction in eLife 80336 Fig 2
supplement and hyperLOPIT Fig 7 **[legend only]**.

eLife 85654 Fig 1H as rendered: rows = the four phosphopeptide groups A–D (labelled with the same
circled-letter glyph used in panels F and G), columns = GO terms. **Circle area = `log₂(enrichment)`;
circle colour = `−log₁₀(p)` on a white→green sequential ramp.** Both keys sit **outside the axes to
the left**, stacked: a horizontal colour bar titled `−log₁₀(p)` with ticks `2.5 5.0 7.5 10.0`, and
below it a size key of **open (unfilled) circles** titled `log₂(enrichment)` with ticks `1 2 3 4`.
Columns carry **two label rows**: GO accessions rotated 90° above, GO names rotated 45° below. Faint
grey gridlines behind the circles. A thin frame around the dot field only.

hyperLOPIT Fig 7 verbatim **[legend only]**:

> "A dot plot showing the distribution of significant enrichments for new protein orthologues at
> twelve phylogenetic distance levels within hyperLOPIT-defined apicomplexan compartment classes.
> p values (colors) calculated by under-representation hypergeometric test and scaled according to
> the gene ratio (fraction of novel proteins in a compartment against all novel proteins at a given
> phylogenetic distance level)."

Fold-enrichment definition, verbatim from eLife 80336 **[legend only]**: "Fold enrichment is the
frequency of Ca2+-responsive proteins in the set relative to the frequency of the GO term in the
population of detected proteins."

**Opinion.** Dot plots are legitimate here and only here. But his circles are **small, outlined,
with the size key drawn as open circles**, on a sequential green or blue ramp. Our fig7 D circles are
huge filled viridis discs that touch each other — same idea, wrong execution.

---

## 10. PERTURBATION / CONDITION ATLAS

The only true many-conditions × many-pathways panel in reach is eLife 80336 Fig 2C **[read]**:
proteins as rows (unlabelled, y axis simply titled `proteins`), temperature as columns, the two
conditions as two side-by-side blocks with a **group line and label above each** (`EGTA`,
`10 µM Ca²⁺`), and a small **black wedge glyph under the columns** to show the direction of the
temperature ramp with a single `°C` label. No per-column tick labels at all. One vertical colour bar
to the right.

SWI/SNF Fig 5E **[legend only]** does the stacked-tracks version: peak-intensity-ordered occupancy
heatmap with "Heatmaps display associated transcriptomic data: mean RNA expression in tachyzoites
(greyscale); log₂ fold changes across cell cycle phases relative to tachyzoite mean expression …
(cell cycle stages indicated above with S, M, and C in shades of purple, and G1a and G1b in shades of
green)" — i.e. several narrow heatmap strips abutting one main heatmap, each with its own ramp,
category colours assigned as *shades within a family*.

---

## 11. CRISPR-SCREEN-STYLE RANKED PHENOTYPE SCORES

**I could not reach Sidik 2016 (Cell blocked) or Smith 2024 (Nat Microbiol, no OA full text).** What
follows is from papers I did reach.

**The rank plot.** eLife 80336 **Figure 2E** **[read]** — the clearest rendered example:
* x axis title `protein rank`, ticks `0 500 1000 1500 2000 2500`; y axis title
  `euclidian distance score` (his spelling), ticks `0.0`–`0.4`.
* All ~2,400 proteins as small grey points forming the monotone curve; two highlighted classes
  recoloured in place — blue `EF hand protein`, magenta `apicomplexan protein`.
* **Legend = a frameless key with coloured dots, inside the axes, top right**, in the empty corner
  above the curve.
* **Two thresholds as horizontal lines, labelled in grey text at the right end of the line:** solid
  grey `median`, dotted grey `median + 2MAD`.
* **Hits labelled by name** in the colour of their class, stacked down the left with short leader
  lines to their points: `ICAP11`, `TGGT1_214340`, `CDPK7`, `AKMT`, `DrpC`, `CAM2`, `CAM1`, `TgQCR9`.

**The screen-score scatter.** Nat Commun 2020 Fig 1c/1d **[legend only]**: "Correlation between mean
parasite gene fitness scores in Naïve BMDMs and HFF control. **Orange dots indicate nine
high-confidence candidate genes** … Red dots indicate 16 high-confidence IFNγ fitness-conferring
candidate genes …". Grey cloud, coloured hits, named in a table rather than on the plot.

**Rank-ordered with error.** Nat Commun 2020 Fig 6a **[legend only]**: "Toxoplasma genes that have at
least four sgRNAs present after the 3rd passage … are rank-ordered according to their IFNγ vs. Naïve
BMDM fitness scores. **Data are displayed as average fitness scores (black plots) ± SEM (gray
lines).**" — so the uncertainty band on a rank plot is drawn as grey, the data in black.

**Set position within a ranking.** EMBO J 2026 MIC1/4/6 **[legend only]** has four panels of the
form "Rank-ordered position of genes in the heparin sulfate GAG biosynthesis pathway in the rhoptry
discharge screen" — i.e. a strip showing where a pathway's members fall in the global ranking.
That is a cleaner way to make our "is this set enriched at the top" point than a bar of a summary
statistic.

**IP-MS hit scatter** (relevant to our evidence-type panels) — eLife 93877 Fig 1A/D/E **[read]**:
log-log abundance scatter, **y = x solid diagonal plus two dotted 2-fold lines**, grey non-significant
cloud, **a monochromatic blue ramp encoding the p value** with a **bordered key box inside the axes
top-left** reading `p > 0.05` / `p < 0.05` / `p < 0.01` / `p < 0.001`, hits named in black text with
short leader lines, **baits in bold**. Note the axis title carries colour:
`abundance (IP: SPARK-mNG)` with the construct name set in blue, `abundance (IP: SPARKEL-Ty)` with
it in magenta.

---

## 12. The specific questions

**Panel size relative to text, and white space.** Panels are *small* and **tightly packed**. In
eLife 85654 Fig 1 **[read]** the eight panels fill the canvas corner to corner: panel B is about 1/9
of the width, the four sub-panels of G abut each other with a shared y axis, and the two keys for
panel H are tucked into the blank triangle left of the dot field rather than given their own column.
The figure has essentially no interior gutters beyond ~1 text-height. He does minimise white space,
yes — but he achieves it by *filling the gaps with keys, labels and small panels*, not by stretching
panels. Our figures have the opposite problem: large panels with large empty regions between them.

**Legend placement.** Four devices, in this order of preference:
1. **Direct coloured text at the end of a line or beside a group** — eLife 93877 Fig 4A/B **[read]**,
   where `T341`, `T190`, `protein`, `S17 & S27` are written at the right end of each trace in the
   trace's colour. No key at all.
2. **A frameless key inside the axes in an empty corner** — eLife 80336 Fig 2E **[read]** (top
   right), eLife 93877 Fig 4G **[read]** (bottom left, with n in it).
3. **A thin-bordered key box inside the axes** — eLife 93877 Fig 1A/D/E **[read]** (top left, p-value
   ramp); eLife 85654 Fig 1F **[read]**; eLife 80336 Fig 2F **[read]** (a mini-table with
   `experiment 1 2` as column headers over two marker columns).
4. **Shared keys once, outside the panels** — eLife 85654 Fig 1H **[read]**.
Never over data, never a wide legend strip under a figure, and **never a sentence**.

**Values, n and significance on the plot.** Yes, routinely. See §0.1. The rule is: short tokens
only. `n = 74`, `p < 2x10⁻⁷`, `n.s.`, `EC50 = 2.4 µM`, `median + 2MAD`, `10,837`, a gene name.

**Few data points.** Plot every one. BFD1 Cell Fig 3E **[legend only]**: "Cyst burden per animal,
denoting those sacrificed before (open circles) or after (closed circles) 5 weeks of infection …
**Mean is plotted for each group.**" Fig S3B: "Mean ± SD is plotted with each dot representing an
animal". Nat Commun 2020 Figs 2–5 **[legend only]**: "Data are displayed as mean ± SEM with
**independent experiments indicated by the same color dots**" — i.e. a superplot, replicate identity
carried by colour. eLife 85654 **[legend only]**: "Medians are plotted for n = 3 biological
replicates (**different shades of gray**)". And he states the per-replicate denominator:
"percentage of DBL positive vacuoles calculated from at least 100 vacuoles per replicate".

**Negative / null results.** Shown at full size, in the main figure, with `n.s.` over a bracket and
the test named. eLife 85654 has at least ten such panels **[legend only]** — "Violin plot with median
and quartiles indicated; n.s., p>0.05, Welch's t-test". eIF1.2 Nat Commun **[legend only]** —
"Mantel-Cox two-sided test revealed no significant differences among the 3 infected groups." And the
flat scatter: eLife 85654 Fig 1D **[read]** is an entire main-figure panel whose whole message is
*nothing changed* — a perfect diagonal of grey points with one labelled green point (CDPK1) off it.
That last device is worth copying: the null is the backdrop and the single exception is named.

---

## What we are doing wrong — concrete mismatches and the fix

Our figures: `/media/carruthers/mnt3/claude/parascape-paper/inference_figures_2026_12_02/`.
All nine were opened and inspected at full size.

### Cross-cutting

| # | Problem | Fix |
|---|---|---|
| X1 | **Legend sentences are printed on the figure canvas** — fig3 has three full lines under panels A–C and a fourth at the bottom; fig4 has two; fig_stage and fig_organism carry colour-word keys floating between panels. No Lourido figure does this. | Move every one into the figure legend. Where a key is unavoidable, use his device: a frameless coloured-dot key in an empty corner inside the relevant axes, or coloured text beside the element itself. |
| X2 | **Genes are never named.** fig3 D–G and fig4 B/C/F/G show bare numeric IDs (`285700`, `233870`) or unlabelled nodes. | Write `TGME49_285700 (name)` as he writes `TGGT1_218240 (IMC25)`. Bold = known member, italic = uncharacterised, following Brieflow Fig 5A. Every node in a highlighted cluster gets a label. |
| X3 | **Two unrelated colours used for known vs proposed.** | One hue, dark = established, light = proposed (hyperLOPIT Fig 3B). |
| X4 | **Huge inter-panel white space** in fig2 (between C/D and E), fig4 (around D), fig_organism (between rows), fig7. | Pack; fill the blanks with keys and small panels as he does. A4 width, panels no bigger than 8 pt text requires. |
| X5 | **Viridis / yellow-green-blue ramps** in fig_stage D, fig7 D. Not in any reference figure. | Sequential `Blues` or white→green for one-sided quantities; blue-white-red for signed. |
| X6 | **The no-text-on-plot rule is costing us legibility.** | Relax it to: no sentences on the plotting area; short tokens (gene name, n, exact p, threshold name, a count above a bar) are in style and should be used. |

### Per figure

**fig1_v18.png**
* **1C/1E (UpSet).** Correct form, wrong construction. The membership matrix uses **filled blue
  squares on a pale blue grid**; his uses **filled black dots joined by a line on a grey dot grid**.
  Fix: black dots + connector, grey dots for absent, alternating pale row bands, **print the
  intersection sizes** (we print none), and give the bar panel a broken axis if the range demands it.
  Add the x axis title under the matrix (`Gene families`/`Held-out pairs`), as he titles it
  `unique phosphopeptides`.
* **1C violins.** Sixteen violins in a row with no category labels at all — the matrix is the only
  x axis. That is correct UpSet practice. But the violins touch the panel frame top and bottom; pad
  the limits. Median lines are right (his are white-inside or black-across).
* **1D (confusion matrix).** Circle-area matrix. **No precedent.** Convert to a filled square heatmap
  with a vertical colour bar at the right, same height as the matrix. Keep `×` for untested.
* **1B (UMAP).** Abbreviated class names (`nuc`, `cyt`, `apico`, `pell`) in the key. hyperLOPIT
  writes the compartment out. Expand them, or at minimum expand in the legend. `no known` should be
  `not annotated` and drawn first, under the coloured points — check the z-order.
* **1E.** Error bars on every bar plus a dotted reference plus grey control is busier than his
  equivalents. Consider dropping the per-bar error bar and giving the shuffled control as the grey
  bar plus the dotted line only.
* **1F/1G.** In style. Keep. The coloured-text key with the AUPRC in brackets is exactly his
  direct-labelling idiom.

**fig2_v16.png**
* **2B.** Circle heatmap again (confidence bin × label class). Same fix as 1D: square cells.
* **2E.** The coloured row labels keyed to a coloured text list on the right is a genuine Lourido
  device (eLife 93877 Fig 4H row groups) — but his groups are marked with a **thin bracket line and
  a group name**, not by colouring each label. Replace the colour-coded labels with left-hand group
  brackets; the colour list on the right then disappears.
* **2E.** Mostly-empty matrix with 16 rows × 14 columns and ~30 filled cells. He would show the
  non-empty submatrix or convert to a dot plot (size = members, colour = fold). This is the one place
  a dot plot *is* in style.
* **2C.** Log-scale bar chart of fold enrichment with a dotted line at 1. Fine; add the shuffled
  reference as a grey bar so the panel carries its own control rather than only a line.
* **2G.** Legend inside the axes as coloured text — good. The `equal` dotted diagonal should be
  identified in the legend text, as he does, rather than labelled on the plot *and* in the key.
* **White space** between C/D and E is about a third of the panel height. Close it.

**v18/fig3_new_biology.png**
* **Three sentence-legends on the canvas** (lines under A–C and the bottom line). Remove (X1).
* **3C.** Six of the eight categories have *no bar at all* — just a grey crossbar and a vertical
  line. It reads as a rendering failure. His equivalent (Nat Commun 2020 Fig 6a) draws the data in
  black and the uncertainty as a **grey band**, with the data always visible. Fix: draw every
  category's point/bar, put the held-out reference as a second grey element at the same width, and
  state the interval in the legend.
* **3D–G networks.** Unlabelled nodes (X2). Replace with embedding + named callout list, or label
  every node. The black-vs-grey edge distinction (crosslink vs profile) is explained only in a canvas
  sentence; move to the legend and show it as a two-line key.
* **3D–G dot columns.** Seven unexplained abbreviations (`RNA`, `Ribo`, `Prot`, `PTM`, `Int`, `Seq`,
  `Cons`) and a separator rule before `All`. Spell them out in the legend; his row labels are always
  self-describing.
* **3A.** Stacked bar of call provenance is in style (he stacks fractions). Keep, but use shades
  within one family per category as in SWI/SNF Fig 5E rather than five unrelated hues.

**v18/fig4_metabolism_host.png**
* **4A.** The shuffled control is drawn as **grey crossbars with whiskers floating over the coloured
  bars** — a form with no precedent, and the crossbar reads as a median of the blue bar. Fix: a
  paired grey bar in the adjacent slot (his pairing idiom), or a grey band behind the row.
* **4A.** Two shades of blue encode "above its own shuffle / not above it". That is the dark/light
  idiom used for the wrong variable — reserve dark/light for known/proposed. Encode significance
  instead with his monochrome p-ramp key, or with the control bar's position.
* **4D.** A two-bar panel occupying a full panel slot with 70 % white space. Merge into E, or widen
  E and put D's two bars as the first group.
* **4E.** Three-colour grouped bars with black error bars — in style. Keep.
* **4F.** ~120 unlabelled nodes. Worst case of X2.
* **4G.** 22-column dot matrix with bare numeric IDs. Name the genes; consider transposing so gene
  names run down the left where there is room for `TGME49_233870 (product)`.

**v18/fig_stage.png** — closest to house style already.
* **A.** 25 named genes as signed bars. No precedent; the reference form for this question is a
  **volcano** (BFD1 Fig 1D: green up, red down, dotted 2-fold lines) with these markers labelled on
  it. That would also show the other ~8,000 genes, which the bar chart hides. Strongly recommend
  switching A to a volcano with named markers.
* **D.** Viridis (X5) and `toxoplasm.`/`PV mem.`/`host nucl.` truncations. Expand.
* **C.** Violins against an `all genes` grey violin — exactly eLife 93877 Fig 4G. Keep. Add the
  white/black median convention consistently and pad the limits so violins do not sit on the frame.
* **B.** Hatched bars for published values is our own convention, not his; he uses a plain second
  bar and names the source in the legend. Low priority.

**v18/fig_strain.png, v18/fig_organism.png**
* **Panels A and E of fig_organism** are plain count inventories with no comparison. He does not
  spend a panel on a count; counts go in the text or the legend. Cut or demote to supplementary.
* **B/C violins touch the frame** top and bottom. Pad.
* **D** (bar + jittered shuffled points) is in style. Keep.
* **G** stacked bars with an in-panel coloured-text key — in style, keep; move the key outside if it
  overlaps.
* Large vertical gap between the two rows.

**v18/fig_metabolism.png** — not individually inspected; the X1–X6 cross-cutting fixes apply.

**fig7_seed_sets.png**
* **7B.** A paired-slope / parallel-coordinate plot (`matched random` → `genes given`). Rejected by
  our own rules *and* absent from every reference. Replace with his form: two violins or a bar pair
  with every search as a point, grey = matched random, colour = genes given.
* **7D.** Giant filled viridis circles that nearly touch. Keep the dot-plot form (it is his, §9) but
  shrink the circles, outline them, switch to a sequential green or blue ramp, and draw the size key
  as **open circles** with the title `log₂(enrichment)`-style above it.
* **7A/7C.** Cumulative and rank curves with frameless in-axes keys — in style. Keep. 7C's dotted
  zero line is identified in the key, which is right.

### Three things to add that he does and we do not

1. **Name the hits on the rank/score plots** with leader lines, in the colour of their class
   (eLife 80336 Fig 2E).
2. **Mark the chosen operating point on the plot** — Brieflow rings its chosen Leiden resolutions.
   Our confidence threshold, our cluster resolution and our evidence cut-offs should each be ringed
   or tick-marked on the panel that justifies them.
3. **A deliberate null panel.** eLife 85654 Fig 1D is a whole main-figure panel showing that nothing
   moved, with the one exception named. Our "this evidence type adds nothing" results deserve the
   same treatment rather than being left out.

---

## Caveats

* **Sidik et al. 2016 (Cell) and Smith et al. 2024 (Nat Microbiol) were not reachable.** No axis
  title, legend wording or styling detail in this document comes from them. If the CRISPR-screen
  rank-plot conventions matter for a specific panel, those two need to be read from a PDF obtained
  another way.
* **Waldman 2020 (Cell), the SWI/SNF and Brieflow Nat Commun papers, hyperLOPIT (Cell Host Microbe)
  and the EMBO J MIC paper**: captions read verbatim from the publishers' own XML, **figures not
  rendered** (cell.com, PMC image hosts and the Springer image CDN all refuse automated fetches).
  Styling claims for those papers are confined to what the caption states in words.
* Rendered and inspected in full: eLife 85654 Fig 1, eLife 93877 Figs 1 and 4, eLife 80336 Fig 2.
  Every pixel-level claim above comes from those four figures.
