# Python API

Install the application, analysis modules, and bundled data with `pip install parascape`.
The analysis modules can be used without creating a Qt application.

The [generated module reference](api/parascape.html) includes signatures,
docstrings, and source links for every public module. This page covers common entry points,
grouped by the question each one answers. ParaScape is pre-1.0, so pin the package version when
preserving a reproducible analysis.

Two versions of these pages are published side by side: the documentation of the released
package at <https://einarolafsson.github.io/parascape/>, and the development version, built
from the `nightly` branch, at <https://einarolafsson.github.io/parascape/nightly/>. A module
named here that your installed version lacks is newer than your release; the nightly pages
carry a banner saying so.

The examples run in order on one Python session: later ones reuse `nodes` from the first.
Each was run against the bundled data. A few need files that are not in the wheel or the data
download; those say so above the code.

## Read the bundled gene table

```python
import pandas as pd
from parascape import paths

nodes = pd.read_parquet(paths.cache_file("nodes.parquet"))
print(nodes[["gene_id", "product"]].head())
```

Use `pf_nodes.parquet` for *P. falciparum*. `paths.cache_file()` honours
`PARASCAPE_CACHE`. This example imports no GUI modules and does not download data.
Keep the table row order when aligning coordinates or cluster labels with genes.

## Browse existing functions and labels

```python
from parascape import claims, discovery_labels, organisms, strategies, track_record

ctx = strategies.Context.shipped(organisms.TOXOPLASMA)
labels, members = discovery_labels.catalogue(
    ctx, claims.shipped(ctx.organism), claims.recipes(ctx.organism),
    track_record.shipped(ctx.organism),
)
enzyme_classes = discovery_labels.class_summary(members, "ec_number")
```

`members` contains one row per label/class/gene, retaining overlapping InterPro,
Pfam and EC memberships. `labels` reports known annotation and legacy inference/test
coverage separately. Missing annotation is unknown membership; class precision and
recall remain null without independent evaluation. Catalogue construction does not
fit strategies, download sources or change shipped claims.

## Address an evidence or inference question

```python
from parascape import organisms
from parascape.query import BiologicalContext, Query

question = Query(
    organism=organisms.TOXOPLASMA,
    kind="class",
    target="compartment",
    values=("rhoptry",),
    context=BiologicalContext(stage="tachyzoite", host=organisms.HUMAN),
    output="scorecard",
)
assert Query.from_json(question.to_json()) == question
```

Schema version 1 covers genes, proteins, gene sets, labels, classes, continuous
traits and ordered pairs. A label names a target; a class additionally names one
or more exact values. Context, output and each endpoint's organism survive JSON
transport. Gene sets and class values are unordered; pair direction is preserved.
Unknown fields, schema versions and incompatible endpoint organisms are rejected.
This address describes the question; it does not execute a strategy or establish
that data or a benchmark is available. Host references do not admit a host gene pack.

`GeneResolver(organism, records)` accepts verified `AliasRecord` mappings with
explicit source artifact IDs. `resolve(alias)` returns `resolved`, `ambiguous`
or `unresolved`, retaining all candidate mappings and sources. Only `resolved`
has an `entity`; ambiguous choices require a selection. Exact alias normalization
uses the existing identity rules, without cross-species or substring fallback.
`GeneResolver.from_index(index, organism, source)` also exposes an existing
`identity.GeneIndex`'s collisions. The index did not retain those collisions'
original mapping kinds, so the adapter reports `ambiguous_alias` and index-level
provenance rather than inventing source rows. Supplied records can include verified
short symbols that conservative literature extraction would omit.

## Inventory installed evidence

```python
from parascape.inventory import build_inventory

inventory = build_inventory({(organisms.TOXOPLASMA, "gene"): nodes})
print(inventory[["source_id", "organism", "unit", "status", "stored_fraction"]])
```

Every registered source remains visible, including absent outputs. Supply host
tables as `(organism, "protein")`, since the current host references contain
protein rows, and graphs/bridges separately by organism. Context and evidence
facets reuse the slot catalogue. `table_rows` is the installed storage universe;
`stored_fraction` counts rows with any stored value in declared columns. Zero and
False are retained. This is storage coverage, not assay reach or measured accuracy.
`false_cells` counts stored boolean negatives without certifying assay semantics.
Optional typed `Observation` records retain known missingness and measured boolean
negatives; absent observations leave those counters unknown.

Pair records do not imply an assayed-pair denominator. Bridge rows lacking source
IDs remain unattributed, and question-specific refusals do not reject an entire
publication. Remote availability is not probed. The offline builder
`python scripts/build_information_inventory.py --out results/NEW_DIRECTORY`
records source declarations, installed tables, retained refusals, input hashes,
JSON/Parquet exports and an executed reconciliation notebook.

## Trace a measurement to its source

Run this from a repository checkout: the `results/` folder is not part of the wheel or the data
download, and `verify()` re-hashes the recorded source files, which must be present.

```python
from parascape.provenance import read_traces

traces = read_traces("results/measurement_provenance_recovered_2026_10_07/traces.json")
pilot = next(t for t in traces if t.source_id == "host_bmdm_baseline")
print(pilot.source_species, pilot.quantity_unit, pilot.mappings, pilot.gaps)
for source_file in pilot.source_files:
    source_file.verify()
```

See [ground-truth candidates](ground-truth.md) for versioned biological benchmark
eligibility, evidence grades, strategy references and explicit validation gaps.
See [benchmark hold-outs](splits.md) for nested partitions, training-only source
selection and explicit known-node/cold-node pair regimes.
See [shared baselines](baselines.md) for training-only estimates, matched ranking
universes, positive-only scoring limits and degree/detection-stratum controls.

See [measurement provenance](provenance.md) for the source-file, transform and
mapping contracts, the exact raw-to-installed host pilot and the unresolved legacy
audit fields. `registry_organism` is an exploration scope; actual assay species
and their evidence reference are recorded separately. Content identities include
units, mapping loss and explicit gaps. Schema versions and duplicate output
addresses are validated on read and write.

## Choose among comparable datasets

For competing dataset choices, use `parascape.dataset_selection.DatasetCandidate`,
`rank_candidates()` and `preferred()` with a frozen `SelectionPolicy`. The
[selection rule](dataset_selection.md) documents citation-rate normalization,
bounded recency/comprehensiveness bonuses and biological admission requirements.
Unknown bibliometrics or assay coverage cannot become an automatic winner.

## Build a feature matrix and embedding

```python
from parascape.embedding import EmbeddingSpec, build_matrix, embed

spec = EmbeddingSpec(
    name="fitness-and-expression",
    blocks=("fitness_screens", "expression_summary"),
    na_policy="median",
    scaling="robust",
    method="pca",
    n_components=3,
    random_state=42,
)
X, feature_names, kept_rows = build_matrix(nodes, spec)
coords, feature_names, kept_rows = embed(nodes, spec)
mapped_genes = nodes.loc[kept_rows, "gene_id"].to_numpy()
assert len(mapped_genes) == len(coords)
recipe = spec.to_dict()
```

`kept_rows` is a boolean mask into the input table, including when a missing-value
policy drops genes. `coords` has one row per retained gene. The number of PCA
components is limited by the available matrix dimensions. Use `method="umap"` or
`method="tsne"` for nonlinear projections. `embed(..., return_matrix=True)` appends
the exact feature matrix as a fourth return value.

Use `embed(..., strict=True)` to refuse a failed backend or algorithm. In ordinary
display mode a failed UMAP call can return PCA; the log and saved execution record
identify that fallback. `return_metadata=True` appends a dictionary containing the
requested and executed methods, backend, recipe, ordered gene IDs, matrix and
coordinate hashes, and library versions. Coordinates also carry this record into
`tuning.EmbeddingStore.save()`, which checks gene order and coordinate integrity.
A seed alone does not ensure identical coordinates across software or hardware.

`embedding.default_spec(nodes)` selects the balanced display recipe used by the
packaged map builder. The shipped archives record that execution and the exact
node-file hash. Rebuild just their layouts with `python scripts/rebuild_layouts.py`;
this preserves the existing edge arrays. The display is exploratory: it is not a
held-out prediction of any trait used to construct it.

## Cluster and examine held-out evidence

```python
from parascape.clustering import cluster, battery

labels = cluster(coords, algorithm="hdbscan", min_cluster_size=25)
subset = nodes.loc[kept_rows].reset_index(drop=True)
summary, detail = battery(subset, labels, used_features=feature_names)
```

Noise has label `-1`. `summary` reports feature-level associations; `detail`
contains category or cluster-level results. Supplying `used_features` lets the
battery distinguish input features from held-out evidence. Statistical association
with a cluster does not establish a mechanism.

For label recovery, use `search.excluded_detail()` to inspect excluded inputs and
`search.search()` to run a search with target exclusions. Use
`validate.masked_recovery()` or `validate.validate_all()` to evaluate categories
hidden from cluster selection. Pass `used_columns` and `target_column` so the
circularity checks can run. `holdout_cv.nested_structure_cv()` selects among
precomputed clusterings using inner validation labels and scores untouched outer
folds. A search winner still needs independent confirmation.

## Score labels on the pregenerated maps

```python
from parascape import umap_gallery as G, strategies as S

g = G.shipped()
g.maps("Tg")                              # recipes, sizes and cluster counts
m = g.load("Tg", "family_fitness")        # rows, xyz (float32), clusters
scores = g.scores("Tg")                   # the label x map table
print(G.describe(scores, "compartment"))

# The same scores for your own clustered map (the clustering of the previous section):
import numpy as np
rows = np.flatnonzero(np.asarray(kept_rows))     # positions in the gene table
clusters = np.asarray(labels)                    # one cluster per placed gene, -1 = noise
ctx = S.shipped("Tg")
table = G.score_map(ctx, rows, clusters, columns=feature_names)
G.per_category(ctx.truth("compartment").iloc[rows], clusters)
```

`rows` are positions in the organism's gene table, and `clusters` holds one
label per placed gene, with `-1` for noise. `label_scores` returns the
size-weighted category F1, precision and recall. It also returns the best
single category, scored on the F1 of the Wilson 95% lower bounds of its
precision and recall, and chosen by skill over its own shuffled-label chance.
Both headline scores come with their chance level and skill. Pass `columns` to
flag maps built from a column in the label's leakage closure.

## Import a screen table

```python
from parascape.importer import read_any, preprocess, merge_into

# A made-up two-column table, so that the example runs; use your own file here.
nodes[["gene_id"]].head(200).assign(score=range(200)).to_csv("screen.csv", index=False)
screen = read_any("screen.csv")
imported, provenance = preprocess(
    screen,
    gene_column="gene_id",
    columns=["score"],
    quantification="none",
    scaling="none",
    na_policy="median",
    duplicates="mean",
    prefix="spacr_",
)
nodes_with_screen = merge_into(nodes, imported)
```

The current importer recognizes Toxoplasma accessions (`TGME49_`, `TGGT1_`,
and `TGVEG_`). Plasmodium table import is not yet supported. The input must
contain the chosen identifier and measurement columns. Check the
returned provenance and matched genes before interpreting results. Choose a
missing-value policy deliberately; `median` estimates absent values. To include
an imported column in an embedding, add it to `EmbeddingSpec.extra_columns`.

## Run discovery without a window

```bash
parascape-discover --task guilt:compartment_best --budget 10 --name first-pass
parascape-discover --list
parascape-discover --read first-pass
```

Use `--nodes /path/to/pf_nodes.parquet` for a different node table and choose a
layer present in that table. `--out` sets the results directory. Searches can be
long-running; `--help` lists budget, seed, and feature-selection options.

## Evaluate a trait with held-out families

```python
from parascape.prediction import TaskSpec, run

result = run(nodes, TaskSpec("compartment", method="linear", group_column="orthogroup"))
print(result.metrics)
print(result.per_class)
result.save("results/localization")
```

Use `kind="regression"` for continuous measured outcomes, or `run_multilabel()`
for separate observed binary columns. `features` and `exclude` declare inputs;
registered target-derived measurements are still excluded. Calibration and
preprocessing are fitted within training groups. Read the [workflow guide](workflows.md)
for uncertainty, abstention and evaluation limits.

```python
from parascape.evidence import Observation, write_observations

records = [Observation(
    entity_id="example_gene", trait="example_measurement", value=0.0,
    source_id="study_accession", organism="example_organism",
    source_version="v1", source_location="Table 2, row 3",
    unit="relative abundance", context={"condition": "reference"},
    replicate="1", evidence_status="measured",
)]
write_observations(records, "results/observations.parquet")
```

Each record preserves its source and missingness before aggregation. Numerical
zero, measured False and unassayed None have distinct meanings.

## Run, test and trust a strategy

`parascape.strategies` is the Strategies tab without the window: 39 named ways of turning the
tables into a claim, each with a self-test and a scorecard. Nothing here imports Qt, and the main
modules are reachable from the package itself -- `import parascape`, then
`parascape.strategies`, `parascape.scorecard`, `parascape.techniques` -- loaded on first use.

```python
from parascape import strategies as S

table = S.overview("Tg")            # one row per strategy: name (with its method), task, grade, skill
print(table[["number", "name", "task", "grade", "skill_default"]].head(10))

s = S.get("feature_knn")            # one strategy: its question, explanation and settings
print(s.name, "|", s.method, "|", s.task)
print(s.parameters())               # every setting, its default and why it exists
print(s.techniques_table())         # what the method is built from, each technique explained
print(s.scorecard_table())          # the metrics its self-test reports, each explained
```

Run it, or test it. A run answers the strategy's question on the whole table. A test hides known
information, asks for it back, and judges the answer against the same procedure on shuffled data:

```python
result = S.run("feature_knn", "Tg", target="compartment")
print(result.summary)
calls = result.tables["calls"]      # every output is a DataFrame; result.save(folder) writes them

test = S.test("feature_knn", "Tg", target="compartment")
print(test.summary())               # the verdict and the number it rests on
print(test.card())                  # verdict block, then the task's metrics in their standard order
print(test.scorecard["macro_f1"], test.scorecard["mcc"], test.skill)
```

Every self-test returns the same verdict block (observed, chance, bar, p, skill, hidden) and then
its task's metrics, always in the same order: **label calls** (accuracy, coverage, precision of
calls, macro precision, macro recall, macro F1, weighted F1, Cohen's kappa, MCC, macro AUROC,
macro AUPRC), **ranking** (AUROC, AUPRC, AUPRC lift, prevalence, partial AUROC, R-precision,
precision and enrichment at the top 1%, recall at the top 10%, best F1, nDCG), **set retrieval**,
**cluster recovery** (weighted F1, ARI, NMI, homogeneity, completeness ...), **values**
(Spearman, Pearson, Kendall, R-squared, normalised RMSE, MAE, decile recall) and
**replication**. `S.metrics()` defines each one -- its range, its chance level and how to read
it -- and `S.techniques()` explains every technique. [The scorecards page](scorecards.md) has
the same glossaries and every strategy's measured card.

How far to trust a strategy before running it comes from its calibration: its self-test run over
a grid of settings, several held-out labels and five seeds.

```python
cal = S.calibration("feature_knn", "Tg")
print(cal["grade"], cal["default"]["skill"], cal["default"]["skill_low"], cal["default"]["skill_high"])
print(cal["default"].get("scorecard", {}).get("macro_f1"))  # {mean, low, high, runs}
best = S.tuned("feature_knn", "Tg")                          # the setting calibration chose
result = S.run("feature_knn", "Tg", target="compartment", **best)
```

To run several strategies on one table, or on your own table, keep a context. It caches maps and
matrices, so a second strategy walking the same grid pays nothing:

```python
ctx = S.Context.shipped("Tg").bound(log=print)   # log= shows progress; should_stop= can cancel
for key in ("feature_knn", "supervised_classifier", "stacking"):
    t = S.get(key).test(ctx, target="compartment")
    print(key, t.verdict, round(t.scorecard["macro_f1"], 3))

mine = S.Context(nodes.copy(), organism="Tg")    # any gene x column table with a gene_id column
```

The scorecard functions work on predictions from anywhere, so a method outside ParaScape can be
scored exactly as the strategies are:

```python
import numpy as np
from parascape import scorecard as SC

truth = np.array(["a", "a", "b", "b"], object)
SC.label_calls(np.array(["a", np.nan, "b", "a"], object), truth, np.arange(4))  # NaN = no call
SC.ranking(np.array([0.9, 0.2, 0.7, 0.1]), np.array([True, False, True, False]))  # higher = positive
SC.values(np.array([1.0, 2.0, 3.0, 4.0]), np.array([1.1, 1.9, 3.2, 3.8]))     # predicted, measured
```

## Gene-gene links and their provenance

`star_edges` turns measured layers and strategy results into one kind of thing, a link
between two genes, and keeps with every link which layer, strategy and run stated it.
It is what the star map draws, and it needs no window:

```python
from parascape import star_edges as E
from parascape import strategies as S

ctx = S.shipped("Tg")
idx = E.EdgeIndex(ctx.n)
idx.add(E.measured_edges(ctx.graph))                       # the graph's layers, kind "measured"
idx.add(E.shipped_edges("Tg", ctx.gene_ids))               # the shipped strategy runs
result = S.run("link_prediction", ctx=ctx, layer="xlms")
idx.add(E.edges_from_result(result, ctx, run="mine"))      # any run of your own
links = idx.touching(ctx.index["TGME49_208830"])           # one gene's links, with `other`
star_nodes, star_links = E.star(idx, ctx.index["TGME49_208830"], depth=2, per_group=6)
```

Each link has `kind`, `group`, `source`, `how` (layer, pair, module, seed, label or
partner), `setting`, `score`, `strength` (percentile within its run), `run`, `origin`
and `note`. The bounds are module constants (`MODULE_K`, `SEED_K`, `LABEL_K`,
`PARTNER_MAX`, `MAX_EDGES_PER_RUN`). `UserEdgeStore` keeps the application's runs on
disk. `scripts/build_star_edges.py` rebuilds `data/star_edges.parquet`.

## Where each column comes from, and what kind of knowledge it is

```python
from parascape import datasets, information_categories as IC

ds = datasets.provenance("compartment")          # the registry entry that produced a column
print(ds.key, ds.name, ds.level, ds.kind, ds.citation)
dna = datasets.registry(level="DNA")             # every entry, or filtered by level / kind
lopit = datasets.get("lopit_tgon")

print(IC.categories_of("compartment"))           # ('place',)
circular = IC.excluded_for("place", list(nodes.columns))
assert not IC.unannotated(list(nodes.columns))   # every shipped column has a category
review = IC.categories_table(list(nodes.columns)[:20])
```

[`datasets`](api/parascape/datasets.html) is the one record of what ParaScape is built from:
level, kind, citation, PubMed id, the columns each dataset provides and its download location.
`unresolved()` lists entries whose citation is not yet confirmed, so they cannot reach a manuscript
unchecked. The [dataset catalogue](datasets.md) is generated from it.

[`information_categories`](api/parascape/information_categories.html) gives every column the kind
of knowledge it carries (`place`, `transcript`, `fitness`, `interaction`, ...), derived from that
provenance rather than from column names. Inferring a label of category X leaves out every column
of category X by default, which is what stops circular inference; `excluded_for` is that rule.
`check_ingest` refuses a table with a column no category can be stated for. `categories_table`
is the reviewable form, with how each category was derived and how confident that is.

## Cluster genes on all the information

```python
from parascape import cluster_all as CA

everything = CA.cluster_all(nodes, views="all", extras={}, expression=())   # about 20 s
print(everything.settings)                   # method, resolution, kNN, genes clustered, components
per_gene = everything.genes(nodes["gene_id"])            # cluster and confidence per gene
everything.table.head()                      # one row per cluster: size, cohesion, top labels, drivers
everything.enrichment.head()                 # known labels read against the clusters
i = int(nodes.index[nodes["gene_id"] == "TGME49_308090"][0])     # a position in the gene table
CA.gene_evidence(everything, [i])        # which views pull the gene toward its cluster
```

[`cluster_all`](api/parascape/cluster_all.html) clusters genes on every numeric column of the gene
table, grouped into kinds of information (one block per kind, median-filled where covered,
z-scored, scaled by `weight / sqrt(columns)`), whitened to 99 % of the variance, then a cosine
k-nearest-neighbour graph with a 5-seed consensus. The default method and settings are the ones
the Infer benchmark chose on held-out genes; `views` takes `"all"`, `"relevant"`, a label name or
a list, `weights` overrides per view (0 leaves one out) and `method` picks `leiden_cpm`, `leiden`
or `louvain`. Names, study effort, function labels, literature counts and non-feature slots are
never inputs: labels are read against the clusters, not used to make them. `extras={}` skips the
protein-language and structure views and `expression=()` the RNA-seq run views; leave them at
their defaults (`None`) to load those when the data release holds them.

The app runs the same function in Infer, "Cluster all information"
([`cluster_all_panel`](api/parascape/cluster_all_panel.html)).

## Search clustering settings by known interactions

```python
from parascape import cluster_search as CS

known = CA.known_labels(nodes)                           # {label: values per gene}
enriched = CS.cluster_enrichment(everything.partition, known)  # every (cluster, label, class) at BH q < 0.05
names = CS.cluster_names(everything.partition, known, enr=enriched)   # a short name per cluster
```

[`cluster_search`](api/parascape/cluster_search.html) is the search behind "Search clustering
settings" in Infer and behind the paper's clustering figure and hyperparameter supplement: one
implementation for the app, the benchmark scripts and the figures. It tries feature steps
(whitened PCA, plain PCA, typical-variation normalisation, top 50 components), graph clusterings
(Leiden, Leiden-CPM, Louvain, Infomap, nested SBM) over a grid of k and resolutions, PHATE-graph
Leiden and HDBSCAN, and maps (PHATE, UMAP, densMAP, PaCMAP, TriMap, MDE). `Scorer` scores each
partition by how well known interacting pairs and known label sets end up together, chosen on
development genes and reported on held-out genes. `run_grid_search(out_dir, jobs=...)` runs the
whole grid and takes hours; a method whose optional library is missing is recorded in
`failures.log`, not silently skipped.

## Call labels from a clustering, with a calibrated confidence

```python
import numpy as np
from parascape import site_inference as SI, umap_gallery as G

m = G.shipped().load("Tg", "all_nn10")           # a pregenerated map: rows, xyz, clusters
cl = np.full(len(nodes), -1)
cl[m["rows"]] = m["clusters"]                    # one cluster per gene of the table, -1 = none

# "unassigned" is not a compartment: make it unknown so those genes can be called
values = nodes["compartment"].where(nodes["compartment"] != "unassigned").to_numpy(object)
res = SI.infer_label(cl, values)                 # min_known=3, min_calibration=20, enrich=3.0
print(res["calibration"])                        # hidden-gene calls, how many were right, status
called = np.flatnonzero(res["inf"] >= 0)
for i in called[np.argsort(-res["conf"][called])][:5]:
    print(nodes.gene_id[i], res["values"][res["inf"][i]], round(res["conf"][i], 2))
```

[`site_inference`](api/parascape/site_inference.html) answers: for a gene without a known value,
what does its cluster suggest, and how often is such a call right? A gene is given its cluster's
most frequent known value when at least `min_known` members are known. The confidence is not the
raw share: every known gene is hidden in turn and called from the rest of its cluster, and an
isotonic curve from share to "the call was right" is fitted over those hidden genes, so a
confidence of 0.7 means about 70 % of such calls were right. A label with fewer than
`min_calibration` hidden-gene calls gets no calls at all. A label with a single value
(positive-only, such as host-facing from papers) treats members without it as unlabelled, and
calls a gene only when its cluster's share is at least `enrich` times the base rate. `infer_all`
runs every label of a dict; `compact` gives the web page form.

## Find where a set of genes clusters

```python
from parascape import gene_set_search as GS

gallery = G.shipped()
maps, parts = {}, {}
for mid in ("all_nn10", "family_fitness", "family_transcription", "family_localization"):
    mm = gallery.load("Tg", mid)
    x = np.full(len(nodes), np.nan); y = x.copy()
    x[mm["rows"]], y[mm["rows"]] = mm["xyz"][:, 0], mm["xyz"][:, 1]
    maps[mid] = (x, y)
    parts[mid] = np.full(len(nodes), -1)
    parts[mid][mm["rows"]] = mm["clusters"]

genes = np.flatnonzero(nodes["product"].str.contains("rhoptry neck", case=False, na=False))
for mid, r in GS.rank_maps(maps, genes):          # tightest first: spread 0.2 = 5x closer than random
    print(mid, r)
for cid, r in GS.rank_clusterings(parts, genes):  # by fold: together / chance
    print(cid, r)
```

[`gene_set_search`](api/parascape/gene_set_search.html) answers "on which map, and in which
clustering, do these genes sit most tightly together?". A map's spread is the median distance
between the set's genes over the median distance between 5,000 fixed reference pairs (1 = no
closer than random). A clustering's fold is the share of the set's pairs that share a cluster over
the share expected from the cluster sizes; unclustered genes count as apart, so a clustering
cannot win by leaving the set out. The app (Labels on the map, "Find where my genes cluster") and
the web page run it over every map and clustering on offer.

## The Clusters view: round layout, enrichment and layers

```python
from parascape import cluster_view as CV

x, y = maps["all_nn10"]
lay = CV.round_grid_layout(cl, x, y)          # u, v per gene; disc ids, n, centres cx, cy, radii r
enr = CV.enrichment(cl, res["known"], len(res["values"]))   # clusters x values: a, fold, p, q, conf
v = res["values"].index("micronemes")
micronemes = CV.layer(cl, enr, v, min_fold=2.0, min_conf=0.95)   # genes of the enriched clusters
not_nuclear = CV.combine([micronemes], [CV.layer(cl, enr, res["values"].index("nucleus - chromatin"),
                                                 2.0, 0.95)])
summary = CV.enriched_categories(enr, 2.0, 0.95)  # per value: clusters passing, best fold
hist = CV.histograms(enr, v)                     # log2 fold and confidence counts, for the sliders
```

[`cluster_view`](api/parascape/cluster_view.html) is the computation behind the "Clusters" view.
Each cluster is a disc whose area is its number of genes, packed round the largest; inside a disc
the genes keep their arrangement on the map (a balanced k-d match onto lattice anchors, no
rotation). `enrichment` is a one-sided hypergeometric test of every cluster for every value of a
label, among its known members, with Benjamini-Hochberg q over the tested pairs and
`conf = 1 - q`. A layer is the genes of the clusters passing a fold and confidence threshold;
`combine` keeps genes in every plus layer and in no minus layer.

## Labels on the map

Needs the web page data: the folder built by `scripts/site/build_site_inference.py`
(`nodes.json`, `inference_v2/`, `subsets/`), named by `$PARASCAPE_LABEL_MAP_DATA`. It is not in
the wheel or the data download.

```python
from parascape import label_map as LM

data = LM.WebData().load()                       # genes, labels, the clusterings and maps on offer
clustering = data.clustering(data.default_clustering_id())
label = data.label("hyperLOPIT niche")
cache = LM.CallCache()
calls = cache.get(clustering, label, LM.DEFAULT_CALLING)   # site_inference, in the label's value order

state = LM.ViewState(label=label.name, min_conf=50)        # toggles and the confidence floor
drawn = LM.draw_state(state, clustering.cl, label.known, calls)   # per gene: cat, fill, ring, arc, hidden
legend = LM.legend_rows(state, clustering.cl, label, calls)

found, not_found = LM.parse_genes("TGME49_308090 ROP18 315490", data)
card = LM.card_rows(found[0], data, clustering, cache, LM.DEFAULT_CALLING)   # the gene card's Inference
table = LM.export_calls(data, clustering, cache, LM.DEFAULT_CALLING, "default clustering",
                        labels=[label.name])                # known and inferred, one row per gene
where = LM.rank_gene_set(found, data, maps=list(data.maps)[:20],
                         clusterings=list(data.clusterings)[:50])
```

[`label_map`](api/parascape/label_map.html) is the reading behind the app's "Labels on the map"
(Infer module) without a window: known values filled, inferred values drawn as a ring whose arc is
the calibrated confidence, a confidence floor, the legend, the gene card, evidence or
most-similar-profile partners, the export of the calls, and the gene-set search. It holds no Qt and
implements no inference of its own: calls are `site_inference.infer_label`, the search is
`gene_set_search`, and a clustering computed on this machine is `live_compute.cached_compute`
(`compute_cached`, keyed by the spec). [`label_map_panel`](api/parascape/label_map_panel.html) is
the Qt section: the web page View panel, plus "Your own clustering, computed here" (any kinds of
data and weights, studies left out, every clustering and map setting) and "How labels are called".
It runs computations as jobs (shown in Jobs, stoppable) and paints the map in software.

## Compute a clustering live: spec, cache and cancel

Needs the exported study blocks written by `scripts/site/export_live_inputs.py` (a folder with
`manifest.json`, `genes.parquet`, `columns.parquet` and `blocks.npz`, named by
`$PARASCAPE_LIVE_INPUTS`). They are not in the wheel or the data download.

```python
from parascape import live_compute as LC

inputs = LC.load_inputs(LM.live_inputs_dir())
spec = {"algorithm": "leiden_cpm", "k": 15, "resolution": 0.005, "map_method": "UMAP",
        "map_params": {"n_neighbors": 30, "min_dist": 0.1}, "exclude_studies": []}
full = LC.validate(spec, inputs)                 # defaults filled in, or SpecError naming the problem
key = LC.spec_key(full, inputs.version)          # sha256 of the canonical spec and the export version

cache = LC.LRUCache(64, backing=LC.DirCache("live_cache"))
blob, was_cached = LC.cached_compute(spec, inputs, cache, log=print)
result = LC.decode_result(blob)                  # partition, map, knn (nearest profiles), meta

stop = {"now": False}
try:
    LC.compute(spec, inputs, cancel=lambda: stop["now"])   # checked between the four steps
except LC.Cancelled:
    pass                                                 # a cancelled run stores nothing
```

[`live_compute`](api/parascape/live_compute.html) is the computation of the web page compute
service (the Hugging Face Space `einarolafsson/parascape-compute`) and of the app's local
clustering: remove kinds of data or single studies and recompute the clusters, the 2-D map and each
gene's nearest neighbours. It reuses `cluster_all` and `cluster_search` and implements nothing of
its own. The spec is strict: unknown keys, keys that do not apply to the chosen algorithm, unknown
views, studies or methods and out-of-range values raise `SpecError`. `PAPER_SPEC` holds the paper
settings; `available_algorithms()` and `available_map_methods()` say what this environment has
installed. Results are stored by `spec_key`, so the same request later is loaded rather than
recomputed, and a new export never hits old entries. `site_view_spec(ticked, inputs.views)` turns
the page's "Data used in the clustering" tick boxes into a spec.

## The label catalogue and the label builders

```python
import pandas as pd
from parascape import infer_benchmark as IB, label_catalogue
from parascape import gene_class_labels as GCL, strain_labels as SL, motifs

imap = pd.read_parquet(paths.cache_file("information_map/values.parquet"))
L = IB.information_labels(nodes, imap)           # {label: (values, kind, target columns)}
cat = label_catalogue.catalogue(L)               # evidence type, sources, how made, what is left out
label_catalogue.source_record("lopit_tgon")      # name, citation, PubMed id, URL

stage = GCL.stage_labels(nodes)                  # life-cycle stage, a restatement of expression
function = GCL.function_labels(nodes)            # first matching rule of FUNCTION_RULES
family = GCL.domain_summary(nodes)               # the most widespread InterPro entry per gene

SL.lineage_of("RH"), SL.strain_from_text("strain ME49 tachyzoites")   # ('I', 'ME49')

row = nodes.iloc[0]
motifs.scan_custom(row["sequence"].rstrip("*"), bool(row["has_signal_peptide"]), row["n_tm"])
```

[`label_catalogue`](api/parascape/label_catalogue.html) answers "where does this label come from
and how was it made?": for every label the Infer benchmark scores, its evidence type (observed in
Toxoplasma, copied by orthology, or read from papers), the source datasets (resolved through
`datasets`, so citations are never typed twice), the steps that made it and the feature columns
left out to avoid circularity. Every benchmark run writes it beside its results (`write`).

The label builders make the per-gene colour-by labels of the web page and the app, each written
with a JSON sidecar recording its method, thresholds and counts:
[`gene_class_labels`](api/parascape/gene_class_labels.html) (life-cycle stage, sequence domain
family, function class and structural domain from Foldseek clusters),
[`strain_labels`](api/parascape/strain_labels.html) (which lineage expresses a gene highest,
compared within studies; which lineages carry a divergent or a published virulence allele; whether
the gene exists in each lineage's genome), [`process_labels`](api/parascape/process_labels.html)
(biological process or pathway from Gene Ontology, in two separate labels: by experimental evidence,
and copied by orthology or predicted, never counting the same gene-process pair twice) and
[`motifs`](api/parascape/motifs.html) (every ELM
short linear motif class plus apicomplexan signals ELM lacks, each with the hits expected in a
shuffled copy of the protein). `motifs.run()` downloads the ELM class table on first use; the
`build`/`run` functions default to workstation paths and are build steps, not needed to read the
labels.

## Co-expression networks and study effects

```python
import numpy as np
import pandas as pd
from parascape import coexpression_network as CN, batch_methods as BM, toxocen_overlap as TO

# A made-up genes x runs matrix from three studies; use log expression of real runs here.
rng = np.random.default_rng(0)
genes = [f"g{i}" for i in range(60)]
runs = [f"r{j}" for j in range(24)]
M = pd.DataFrame(rng.normal(size=(60, 24)), index=genes, columns=runs)
M.iloc[:20] += rng.normal(size=24)                       # a co-expressed module
study = pd.Series(np.repeat(["S1", "S2", "S3"], 8), index=runs)

net, n_studies = CN.per_study_spearman(M, study)         # Spearman within each study, then the mean
ranked = CN.rank_network(net)
per_label = CN.neighbour_voting_auroc(ranked, {"module": genes[:20]}, genes)   # with the degree null
CN.summarise(per_label)

quantiles = BM.quantile_normalise(M)                     # not absorbed by per-column z-scoring
adjusted = BM.combat(M, study)                           # parametric ComBat, covariates kept via design=

hits = TO.load_hits_frame(pd.DataFrame({"gene_id_1": ["a", "a"], "gene_id_2": ["b", "d"],
                                        "coexp_score": [0.9, 0.95]}))
groups = pd.DataFrame({"group": ["G1"], "label": ["L"], "known_genes": ["b;c"],
                       "proposed_genes": ["a;e"], "scope": ["integration_only"]})
TO.compare_groups(groups, TO.partner_map(hits))          # is each proposal already co-expressed?
```

[`coexpression_network`](api/parascape/coexpression_network.html) builds the co-expression network
the CryptoCEN way (correlation inside each study, then averaged, so the between-study offset is
never admitted) and scores networks by neighbour-voting AUROC beside the AUROC node degree alone
would earn. [`batch_methods`](api/parascape/batch_methods.html) holds the study-identity
normalisations that are not absorbed by the clustering's own per-column scaling (quantile, quantile
within study, ComBat, limma-style removal) and reports study variance beside held-out label
recovery, choosing on the latter: removing study identity completely also removes the biology it is
confounded with. [`toxocen_overlap`](api/parascape/toxocen_overlap.html) asks how much of what
ParaScape proposes transcript co-expression (ToxoCEN) already links to the same module, in both
directions: proposals co-expression does not reach, and co-expressed genes ParaScape did not
propose.

## The browser ports

The web page computes in the browser with JavaScript ports of three modules, in `parascape/web/`
in the repository (not in the wheel):

| Browser file | Python module | Held equal by |
|---|---|---|
| [`site_inference.js`](https://github.com/EinarOlafsson/parascape/blob/main/parascape/web/site_inference.js) (`siInfer`) | [site_inference](api/parascape/site_inference.html) | `tests/test_site_inference_js.py`: the same calls and confidences, gene by gene, on the real data |
| [`gene_set_search.js`](https://github.com/EinarOlafsson/parascape/blob/main/parascape/web/gene_set_search.js) (`gsMapSpread`, `gsClusteringTogether`) | [gene_set_search](api/parascape/gene_set_search.html) | `tests/test_gene_set_search.py`, with the same 5,000 reference pairs |
| [`cluster_view.js`](https://github.com/EinarOlafsson/parascape/blob/main/parascape/web/cluster_view.js) (`cvLayout`, `cvEnrichment`, `cvLayer`, `cvCombine`, ...) | [cluster_view](api/parascape/cluster_view.html) | `tests/test_cluster_view.py`: layout bit for bit, p and q to 1e-9, layers, categories, histograms |

The tests run each port under Node.js on the same input as the Python and compare the answers;
they are skipped where `node` is not installed. Any change to one side goes into both files.
The web page loads these files; `scripts/site/build_site_inference.py` writes the clusterings,
maps and labels they read.

## Module map

| Task | Modules |
|---|---|
| Resolve data and user state | [paths](api/parascape/paths.html) |
| The dataset registry, and biological evidence groups | [datasets](api/parascape/datasets.html), [slots](api/parascape/slots.html) |
| Import gene-level measurements | [importer](api/parascape/importer.html) |
| Select features and embed | [embedding](api/parascape/embedding.html) |
| Cluster and score associations | [clustering](api/parascape/clustering.html) |
| Pregenerated maps and label x map scores | [umap_gallery](api/parascape/umap_gallery.html), [umap_gallery_panel](api/parascape/umap_gallery_panel.html) |
| Search and assess held-out recovery | [search](api/parascape/search.html), [validate](api/parascape/validate.html), [holdout_cv](api/parascape/holdout_cv.html) |
| Rank candidate findings | [discovery](api/parascape/discovery.html), [optimize](api/parascape/optimize.html) |
| Store analyses, question templates and settings recipes | [runs](api/parascape/runs.html), [searches](api/parascape/searches.html), [question_templates](api/parascape/question_templates.html), [recipes](api/parascape/recipes.html) |
| Embed the desktop interface | [app](api/parascape/app.html), [analysis_panel](api/parascape/analysis_panel.html) |
| Predict a column, and compare a screen of your own | [predict_module](api/parascape/predict_module.html), [screen_module](api/parascape/screen_module.html) |
| Group-aware classification, regression and multi-label evaluation | [prediction](api/parascape/prediction.html) |
| Weighted transductive networks | [network_prediction](api/parascape/network_prediction.html) |
| Typed observations and reviewed assertions | [evidence](api/parascape/evidence.html) |
| Explain results and compare measurements | [prioritization](api/parascape/prioritization.html) |
| Named inference strategies, their self-tests and calibration | [strategies](api/parascape/strategies.html), [calibration](api/parascape/calibration.html) |
| Standard metrics for every task, and their glossary | [scorecard](api/parascape/scorecard.html) |
| What each strategy's method is built from | [techniques](api/parascape/techniques.html) |
| One neighbour space over every layer; learned edge strengths | [graphspace](api/parascape/graphspace.html) |
| Gene-gene links with provenance (the star map) | [star_edges](api/parascape/star_edges.html), [star_map](api/parascape/star_map.html) |
| Deposited datasets, derived into columns | [deposits](api/parascape/deposits.html) |
| What kind of knowledge each column carries; the rule against circular inference | [information_categories](api/parascape/information_categories.html) |
| Cluster genes on all the information, and the app section that does it | [cluster_all](api/parascape/cluster_all.html), [cluster_all_panel](api/parascape/cluster_all_panel.html) |
| Search clustering and map settings by known interactions | [cluster_search](api/parascape/cluster_search.html) |
| Label calls from a clustering, with a calibrated confidence | [site_inference](api/parascape/site_inference.html) |
| Where a set of genes clusters most tightly | [gene_set_search](api/parascape/gene_set_search.html) |
| The Clusters view: round layout, enrichment with FDR, layers | [cluster_view](api/parascape/cluster_view.html) |
| Labels on the map (Infer), with and without a window | [label_map](api/parascape/label_map.html), [label_map_panel](api/parascape/label_map_panel.html) |
| Live clustering, map and neighbours: spec, compute, cache, cancel | [live_compute](api/parascape/live_compute.html) |
| Where each benchmark label comes from and how it was made | [label_catalogue](api/parascape/label_catalogue.html) |
| Per-gene colour-by labels: stage, domain, function, structure, strain, GO process, motifs | [gene_class_labels](api/parascape/gene_class_labels.html), [strain_labels](api/parascape/strain_labels.html), [process_labels](api/parascape/process_labels.html), [motifs](api/parascape/motifs.html) |
| Co-expression networks, study-effect normalisations, overlap with ToxoCEN | [coexpression_network](api/parascape/coexpression_network.html), [batch_methods](api/parascape/batch_methods.html), [toxocen_overlap](api/parascape/toxocen_overlap.html) |
| The Infer benchmark labels and views | [infer_benchmark](api/parascape/infer_benchmark.html) |

Every other public module, including the application panels, is listed in the
[module index](api/parascape.html).

`app.Window(species=...)` requires an existing `PySide6.QtWidgets.QApplication`.
Call it on the GUI thread. `app.main()` owns the application event loop and is
intended as the console entry point. Scripts that only need tables and analyses
should import the relevant modules directly.

Strategy question/output declarations and adapter plans: [capabilities](capabilities.md).

Immutable inference roles, manifests and invalidation: [artifacts](artifacts.md).

Shared row-level scorecard aggregation and denominator reconciliation: [record scorecards](record-scorecards.md).


## Downloaded application data and RNA expression

The wheel contains code and a versioned data descriptor. Open the app to
accept its download popup, or run `parascape-data --download` without a display.
`parascape.data_manager.status()` checks local availability, including which host it would use;
`download()` explicitly retrieves and verifies the pinned public archive from the
[Hugging Face dataset repository](https://huggingface.co/datasets/einarolafsson/parascape-data), falling back to the GitHub release asset for that version.
`$PARASCAPE_DATA_HOST` replaces the base address and `$PARASCAPE_DATA_URL` the whole address, so
moving the data again is a setting rather than a code change; the checksums are checked either way. No network request occurs
just from importing a module. `parascape.rna_profiles.profiles` reads per-gene
expression; `parascape.rna_design.samples` exposes submitted sample/run links,
replicate/control evidence and processing coverage.
