"""The Plasmodium berghei ANKA gene space (instruction 53, WP6): PlasmoDB PBANKA identifiers.

All four genome-scale PlasmoGEM barcode screens get their native home here instead of existing only as
transfers into P. falciparum (`pb_transferred_*`, `fertility_*`): blood-stage growth (Bushell 2017),
male and female gametocyte development (Russell 2023), male and female fertility (Sayers 2024) and the
blood-to-oocyst, oocyst-to-sporozoite and sporozoite-to-liver transitions (Stanway 2019). A transfer can
carry nothing for a berghei gene with no falciparum ortholog, would have to collapse two berghei genes
that named the same falciparum one, and no falciparum column carries gametocyte development or the
mosquito transitions at all.

Built locally by `scripts/build_berghei_space_notebook.py` from the gene build on disk and the phenotype
snapshot `parascape/data/deposit_plasmogem_phenotypes.tsv` (acquired by
`scripts/fetch_plasmogem_phenotypes.py`); the PlasmoDB annotation terms are verified before a pack is
distributed.

A phenotype call of 'No power', 'No data' or 'Insufficient data' is the screen saying it could not answer
for that gene. It is kept verbatim and is never a negative result.
"""
from __future__ import annotations

from .. import organisms as O

BERGHEI_SPACE = O.Space(O.BERGHEI, 'Plasmodium berghei', 'ANKA', O.PARASITE,
    # The organelle genes are named apart, as in falciparum and vivax: PBANKA_API00120,
    # PBANKA_MIT01900. A pattern of digits alone refuses 33 real genes, 30 apicoplast and 3
    # mitochondrial. None of them carries a PlasmoGEM phenotype -- a barcoded knockout vector does not
    # target an organelle genome -- which is exactly why the pattern has to keep them: the gene build is
    # the space's statement of what exists, not of what was screened.
    r'PBANKA_(?:\d{7}|API\d{5}|MIT\d{5})', ('PBANKA_',), 'PlasmoDB',
    'https://plasmodb.org/plasmo/app/record/gene/{id}',
    'pb_gene_nodes.parquet', graph='pb_gene_graph.npz', orthomcl='pber',
    contexts=frozenset({'asexual blood stage', 'gametocyte', 'oocyst', 'sporozoite', 'liver stage'}),
    # The blood stage arrives twice -- the published class and growth rate from Bushell Table S1, and the
    # database's own track with its replicate standard deviation -- and the build checks the two against each
    # other. Only the published class is held out for calibration, so one measurement is one target.
    targets=('plasmogem_phenotype', 'pgem_male_gametocyte_call', 'pgem_female_gametocyte_call',
             'pgem_male_fertility_call', 'pgem_female_fertility_call', 'pgem_oocyst_call',
             'pgem_sporozoite_call', 'pgem_liver_call'),
    numbers=('plasmogem_growth_rate', 'pgem_male_fertility_value', 'pgem_female_fertility_value',
             'pgem_liver_value'),
    distribution='pack')
