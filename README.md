# ParaScape

[![ParaScape: introduction and practical guide in 40 slides](https://raw.githubusercontent.com/EinarOlafsson/parascape/main/docs/deck/slides/slide_01.jpg)](https://einarolafsson.github.io/parascape/deck/)

[← Back](https://github.com/EinarOlafsson/parascape/blob/main/docs/deck/pages/40.md) · [Next →](https://github.com/EinarOlafsson/parascape/blob/main/docs/deck/pages/02.md) · [Open slide viewer](https://einarolafsson.github.io/parascape/deck/) ·
[PDF](https://github.com/EinarOlafsson/parascape/blob/main/docs/deck/parascape_deck.pdf) · [PowerPoint](https://raw.githubusercontent.com/EinarOlafsson/parascape/main/docs/deck/parascape_deck.pptx) · [Home page](https://einarolafsson.github.io/projects/parascape/)

[![ParaScape website](https://img.shields.io/badge/Website-ParaScape-0A7BBB)](https://einarolafsson.github.io/projects/parascape/) [![Linux, macOS and Windows](https://img.shields.io/badge/Linux%20OSX%20Win-lightgrey?logo=linux&logoColor=white)](#install) [![Python 3.12 or newer](https://img.shields.io/badge/Python-3.12%2B-3776AB?logo=python&logoColor=white)](#install) [![Qt interface](https://img.shields.io/badge/GUI-Qt-41CD52?logo=qt&logoColor=white)](https://einarolafsson.github.io/parascape/guide.html) [![Tests on main](https://img.shields.io/github/actions/workflow/status/EinarOlafsson/parascape/checks.yml?branch=main&event=push&label=Tests&logo=pytest&logoColor=white)](https://github.com/EinarOlafsson/parascape/actions/workflows/checks.yml?query=branch%3Amain)
[![GitHub issues](https://img.shields.io/github/issues/EinarOlafsson/parascape?label=Issues&logo=github)](https://github.com/EinarOlafsson/parascape/issues) [![PyPI version](https://img.shields.io/pypi/v/parascape?label=PyPI&logo=pypi&logoColor=white)](https://pypi.org/project/parascape/) [![PyPI downloads](https://img.shields.io/pepy/dt/parascape?label=downloads&logo=pypi&logoColor=white)](https://pepy.tech/projects/parascape) [![API documentation](https://img.shields.io/github/actions/workflow/status/EinarOlafsson/parascape/docs.yml?branch=main&event=push&label=API&logo=readthedocs&logoColor=white)](https://einarolafsson.github.io/parascape/API.html) [![User guide](https://img.shields.io/badge/Guide-4A9EFF?logo=bookstack&logoColor=white)](https://einarolafsson.github.io/parascape/guide.html)
[![Cite ParaScape](https://img.shields.io/badge/Cite-8A2BE2)](https://github.com/EinarOlafsson/parascape/blob/main/CITATION.cff) [![MIT license](https://img.shields.io/badge/License-MIT-3DA639?logo=opensourceinitiative&logoColor=white)](https://github.com/EinarOlafsson/parascape/blob/main/LICENSE) [![spaCR](https://img.shields.io/badge/spaCR-7B61A8)](https://github.com/EinarOlafsson/spacr)
[![ParaScape PyPI download ranking over the previous 30 complete days](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fsql-clickhouse.clickhouse.com%2F%3Fuser%3Ddemo%26param_package_name%3Dparascape%26param_days%3D30%26query%3DWITH%2B%2528%2BSELECT%2Bsum%2528count%2529%2BFROM%2Bpypi.pypi_downloads_per_day%2BWHERE%2Bproject%2B%253D%2B%257Bpackage_name%253AString%257D%2BAND%2Bdate%2B%253E%253D%2BtoDate%2528now%2528%2527UTC%2527%2529%2529%2B-%2B%257Bdays%253AUInt16%257D%2BAND%2Bdate%2B%253C%2BtoDate%2528now%2528%2527UTC%2527%2529%2529%2B%2529%2BAS%2Bdownloads%2BSELECT%2Bdownloads%2BAS%2Bpackage_downloads%252C%2BcountIf%2528n%2B%253E%253D%2Bdownloads%2529%2BAS%2Brank%252C%2Bcount%2528%2529%2BAS%2Btotal_packages%252C%2B100.0%2B%252A%2Brank%2B%252F%2BnullIf%2528total_packages%252C%2B0%2529%2BAS%2Bpercentile%252C%2Bif%2528%2Btotal_packages%2B%253D%2B0%2BOR%2Bdownloads%2B%253D%2B0%252C%2B%2527no%2Bdata%2527%252C%2Bconcat%2528%2B%2527top%2B%2527%252C%2BtoString%2528ceil%25281000.0%2B%252A%2Brank%2B%252F%2BnullIf%2528total_packages%252C%2B0%2529%2529%2B%252F%2B10%2529%252C%2B%2527%2525%2527%2B%2529%2B%2529%2BAS%2Bmessage%2BFROM%2B%2528%2BSELECT%2Bproject%252C%2Bsum%2528count%2529%2BAS%2Bn%2BFROM%2Bpypi.pypi_downloads_per_day%2BWHERE%2Bdate%2B%253E%253D%2BtoDate%2528now%2528%2527UTC%2527%2529%2529%2B-%2B%257Bdays%253AUInt16%257D%2BAND%2Bdate%2B%253C%2BtoDate%2528now%2528%2527UTC%2527%2529%2529%2BGROUP%2BBY%2Bproject%2B%2529%2BFORMAT%2BJSON&query=%24.data%5B0%5D.message&label=Rank&logo=pypi&logoColor=white&color=brightgreen&cacheSeconds=86400)](https://clickpy.clickhouse.com/dashboard/parascape)

ParaScape brings the published evidence about each gene of two parasites into one place, and uses it to predict what has not been measured. It holds 8,140 *Toxoplasma gondii* genes and 5,720 *Plasmodium falciparum* genes, with thirteen kinds of evidence for each, from RNA levels and fitness screens to predicted protein folds. It says what is known about a gene, groups genes that look alike across all of that evidence, and offers a label for a gene that has none, with an estimate of how often that kind of call has been right on genes whose label was hidden. A prediction that does not beat guessing is reported as such. ParaScape runs as a desktop application, or from the command line without a window.

[Python API](https://github.com/EinarOlafsson/parascape/blob/main/docs/API.md) ·
[Dataset catalogue](https://github.com/EinarOlafsson/parascape/blob/main/docs/datasets.md) ·
[Changes](https://github.com/EinarOlafsson/parascape/blob/main/CHANGELOG.md)

## What ParaScape holds

Each gene is a row, and the evidence about it is sorted into **views**, one for each kind of thing that can be known. The *T. gondii* table has 653 data columns spread over thirteen views:

| View | What it says about a gene | Columns |
|---|---|---|
| RNA levels (`transcript`) | how much RNA, across studies and conditions | 171 |
| Translation (`translation`) | how much of that RNA is being read by ribosomes | 46 |
| Chromatin (`chromatin`) | open or marked DNA at the start of the gene | 3 |
| Protein amounts (`protein_abundance`) | how much protein, by mass spectrometry | 25 |
| Fitness screens (`fitness`) | how much the parasite needs the gene to grow | 29 |
| Location (`place`) | where in the cell the protein sits | 2 |
| Partners (`interaction`) | which other proteins it is found with | 6 |
| Sequence features (`sequence`) | what can be read directly from the protein sequence | 11 |
| Predicted structure (`structure_computed`) | the AlphaFold fold and how sure the model is | 2 |
| Conservation (`conservation`) | how the gene is spread across species and strains | 6 |
| Protein language model (`esm`) | a summary of the sequence from the ESM-2 model | 320 |
| Secondary structure (`secondary_structure`) | helix, strand and loop content | 12 |
| Fold alphabet (`3di`) | the 3Di description of the fold, as used by Foldseek | 20 |

The *P. falciparum* table has the same views except location, with 503 columns for the 5,318 protein-coding genes used in the analyses. Missing evidence is kept as missing and never written as zero.

**Expression.** The release holds RNA-seq from public studies that were re-quantified from the raw reads in one pipeline. For *T. gondii* that is 2,779 quantified runs, of which 1,911 pass the read checks, from 139 studies and 800 conditions. For *P. falciparum* it is 147 runs from 20 studies. Reads from the host cell are kept separately and are never mixed into the parasite columns.

**Protein sequence and structure.** The ESM-2 summary covers 8,064 of the 8,140 *T. gondii* genes. Local AlphaFold 3 summary features cover 1,210 genes.

**Datasets.** The registry lists 197 datasets and computed layers, each with its measurements, coverage and publication: [the dataset catalogue](https://github.com/EinarOlafsson/parascape/blob/main/docs/datasets.md). Coverage differs by organism and assay, and the absence of a gene from the literature does not show that nobody has studied it.

## What ParaScape can tell you

**A label catalogue.** Each question a researcher might ask of a gene is a **label type**: compartment, fitness in vitro, cell-cycle phase, fold class, host-facing, and so on. The *T. gondii* catalogue has 43 label types and 83 type and label pairs; the *P. falciparum* catalogue has 31 types and 45 pairs. Every pair records its evidence (experimental, copied by orthology, or computed), its source datasets, the rule that assigns it and the genes it covers.

**Clusters of similar genes.** For a label type, genes are placed on a map from the views, joined into clusters with the Leiden method, and each cluster is tested for the label. Nearby genes have similar evidence, which is all that proximity shows. It does not by itself show shared function or physical interaction.

**Source-view removal.** A label must never be predicted from the evidence it was made from. Protein families are built from sequence similarity, so predicting a family from sequence would only recover its own definition. The table `source_removal.tsv` lists, for each label type, the views that are removed before that label is predicted, with the reason. The result for a label is the score of everything except its sources, which is the reason the held-out scores can be believed.

**Layered inference.** Predictions are made in three layers. Layer 1 uses the clusters alone, so it can reach genes that carry no annotation at all. Layer 2 trains a logistic regression and a gradient-boosted tree model on the allowed views, with and without the layer 1 scores as extra inputs. An ensemble weights these members by how well each did on genes it had not seen. Layer 3 is a check and not a predictor: it passes, withholds or rejects a call that contradicts an existing annotation, that conflicts with another confident call for a label that can take one value only, or that lacks a precondition of the claim. A withheld call is counted as an output.

**What counts as measured.** Each column records which runs it is made of, and which condition and repeat each of those runs is, so a per-run check reaches the column it affected. How much of a view a gene must be measured in before it is scored is a setting rather than a constant, a hole is filled with an independent draw rather than with the column median, and a held-out test is scored on measurements only, never on filled values.

**How the scores are measured.** Genes are split into 5 folds that keep every member of an OrthoMCL family together, so a gene is never predicted by a model that saw a relative of it. The split is repeated with 3 random seeds, giving 15 held-out scores for each label type and view. Scores are the area under the receiver operating curve and the area under the precision-recall curve, averaged over the classes. Shuffled labels are used only as a significance test, to give a p value, corrected over all tests by the Benjamini-Hochberg method. They are never used to divide a score.

**What it achieves.** The shipped track record holds 1,047,574 held-out calls from 15 strategies on 12 targets, with each labelled gene held out in turn. For the unified localisation labels of *T. gondii*, copying the label from an orthologue answered for 25.2% of genes, and was right on 76.5% of those answers, against 33.1% for always giving the commonest class. These are hypotheses to test and not annotations. Where a strategy does not beat the commonest class, the track record says so.

## Try ParaScape

```bash
conda create -n parascape python=3.12 -y
conda activate parascape
python -m pip install parascape
parascape
```

On first launch a prompt offers the versioned data download from [Hugging Face](https://huggingface.co/datasets/einarolafsson/parascape-data). After it verifies, browsing works offline; the datasets live outside the package. `parascape-data --download` does the same without a window. Protein structures are fetched when requested and cached.

## Where to start in the app

`parascape` opens on the **Navigator**: one search field over the app. Type into it and pick a result.

| You type | It opens |
|---|---|
| `toxoplasma network` | the *T. gondii* network page |
| `plasmodium network` | the *P. falciparum* network page |
| a gene ID or name | the network page of that gene, centred on the gene |

The **network page** is the same page as on the ParaScape website. It has a Network view (every gene on a map with its links) and a Clusters view (the clusters of a clustering, tested for a label). It also has the gene card, the View panel with Data quality settings, and help for the control under the pointer.

The network pages are **password protected**, as on the website, and each organism has its own password. The first time you open the network of an organism, the app asks for its password. A wrong password is refused and the app asks again. With the right one, the page data are unlocked into your user cache, so you are not asked again until the next data release. If the system keyring is available, you can also choose to remember the password there.

The **dataset dot** at the end of the Navigator field opens the datasets behind the networks, for either organism. It shows an overview, a QC summary of the per-sample read checks, and one tab per kind of data.

The **Add data module** works on datasets rather than genes: it asks the public repositories which studies of an organism ParaScape does not already hold, says which of them it can turn into per-gene columns, and puts the chosen ones in the download queue. A queued study is then resolved into its sequencing runs — only the runs of the right organism whose library strategy the preparation can take — and those are appended to the download plan under the service lock, after the plan is checked against the checksum pinned in its configuration; a plan that has drifted is refused rather than appended to. A study whose data are files rather than reads, such as mass spectrometry or an expression array, is marked and waits for a preparation that fetches files.

**What the app adds to the website** is under View, in *Compute on this computer*. There you choose which kinds of data go into the clustering, include or leave out each study (and whatever Data quality flags), and pick the clustering method, the map method and their settings. The result opens in the page like the precomputed clusterings. Under *Saved analyses* you can save it as a `.parascape.json.gz` file and reopen it later.

The earlier app, with its module tiles, gene and list cards and docks, is kept in git under the tag `pre-network-app-2026-12-08`. Its features will come back one at a time.

## Install

Python 3.12 or newer. The desktop app needs a display and OpenGL.

From a checkout:

```bash
git clone https://github.com/EinarOlafsson/parascape.git
cd parascape
pip install -e .
parascape
```

For an NVIDIA GPU on Linux x86_64 with a CUDA 12 driver, `pip install "parascape[gpu]"`; `parascape-install-gpu` inspects the driver and offers a command. macOS and Windows run analyses on the CPU. Optional extras install separately: `parascape[sequence]`, `parascape[structures]`, `parascape[ingest]`.

## Run without a window

These commands import no Qt and need no display. Each prints its options with `--help`.

| Command | What it does |
|---|---|
| `parascape-data` | downloads and verifies a data release |
| `parascape-predictiveness` | scores how well each view predicts each label type, with the permutation test |
| `parascape-layered-inference` | runs the three layers over every label type (`run`, `gate`, `tables`, `h2h`); a run can be resumed after an interruption |
| `parascape-function-from-labels` | proposes a function for a gene from the combination of labels it carries |
| `parascape-pathway-gaps` | proposes a protein for a pathway step that has no annotated gene |
| `parascape-discover` | runs the discovery searches as a batch job, resumable after an interruption |
| `parascape-expression` | reads offline expression profiles from the release snapshot |
| `parascape-encode-proteins`, `parascape-index-structures` | rebuild the protein language model and structure inputs |

The package is also usable from Python. The strategies below are available this way:

```python
import parascape
parascape.strategies.overview("Tg")        # every strategy, its task, grade and skill
parascape.strategies.test("stacking", target="compartment").card()
parascape.scorecard.glossary("ranking")    # what each metric means
```

## Strategies

There are 39 named strategies for turning the combined data into a claim, from holding a category out and searching for the map that finds it, to calling genes with a stated error rate (conformal prediction), to learning how far to trust each kind of evidence (stacking). Each one has a self-test that hides known information, asks for it back, and compares the answer against the same procedure on shuffled data. Every column carries the kind of knowledge it embodies, so predicting a label excludes all evidence of that same kind.

<!-- calibration:start -->

Latest publication 2026-11-08 (7,640 self-tests in this sweep). Tables retain earlier results for unswept strategies and species, with the sweep of each entry recorded in the calibration file. The self-test of each strategy runs over a grid of its settings, several held-out known labels and five seeds. **Skill** puts every metric on one scale -- 0 is the same procedure on shuffled data, 1 is perfect. *Tuned* is the best setting chosen on seeds 1-3 and reported on seeds 4-5, so it is not the luckiest of many settings. Intervals are 95%, by bootstrap over held-out targets and runs. [Every number, per target and per setting](docs/calibration.md).

**Plasmodium falciparum** -- 26 reliable, 9 weak, 2 untestable, 2 works when tuned

**Toxoplasma gondii** -- 30 reliable, 6 weak, 2 works when tuned, 1 untestable

<!-- calibration:end -->

<!-- scorecards:start -->

### Scorecards: the same metrics for every strategy doing the same task

Skill says how far above chance a strategy is; the scorecard says in what way. Each strategy performs one of six tasks, and every strategy performing a task reports the metrics of that task, in this order, on the same hidden genes as its verdict: mean [95% CI] over held-out labels and seeds, at the default settings, on *T. gondii*. [Every metric explained, the techniques behind each strategy, *P. falciparum* and the tuned settings](docs/scorecards.md).

<!-- scorecards:end -->

[All 39 strategies](https://github.com/EinarOlafsson/parascape/blob/main/docs/strategies.md) ·
[their measured verdicts](https://github.com/EinarOlafsson/parascape/blob/main/docs/calibration.md) ·
[every scorecard metric](https://github.com/EinarOlafsson/parascape/blob/main/docs/scorecards.md)

## Working with spaCR

[spaCR](https://github.com/EinarOlafsson/spacr) analyses microscopy screens. Its launcher installs and opens ParaScape in a separate Python environment. Export a gene-level table from spaCR and import it into ParaScape; launching the app does not transfer results.

## Data and reproducibility

**[Full table of included data and source links](https://github.com/EinarOlafsson/parascape/blob/main/docs/datasets.md)**

```bash
python -m parascape.paths       # show data locations and missing cache files
python -m parascape.build_graph # rebuild from available source datasets
```

| Variable | Purpose |
|---|---|
| `PARASCAPE_CACHE` | Override the directory containing built gene tables and graphs |
| `PARASCAPE_DATA` | Locate raw datasets used for rebuilding |
| `PARASCAPE_STATE` | Override the directory for saved runs, annotations, and downloads |

Methods are described in [MATERIALS_AND_METHODS.md](https://github.com/EinarOlafsson/parascape/blob/main/MATERIALS_AND_METHODS.md). [HANDOFF.md](https://github.com/EinarOlafsson/parascape/blob/main/HANDOFF.md) contains the development history and earlier design decisions. The [repository review](https://github.com/EinarOlafsson/parascape/blob/main/docs/repository-review.md) describes the current architecture and its limitations.

## Development

```bash
pip install -e ".[dev,docs]"
QT_QPA_PLATFORM=offscreen pytest tests/test_docstrings.py tests/test_readme.py -q
python scripts/build_docs.py
```

Open `docs/site/index.html` for the generated API reference. Some tests need source datasets, CUDA, or a working OpenGL context; see [development and releases](https://github.com/EinarOlafsson/parascape/blob/main/docs/releases.md) for the release checks.

Develop on `nightly` and merge checked changes into `main`. To release, update all package and runtime versions together with `python scripts/release.py bump <version>` and update the changelog before merging. A version increase on `main` triggers checks, builds, PyPI publishing, and a GitHub release. Ordinary merges do not publish.

The source code is distributed under the [MIT license](https://github.com/EinarOlafsson/parascape/blob/main/LICENSE). Source datasets and third-party artwork retain their own licenses and attribution.
