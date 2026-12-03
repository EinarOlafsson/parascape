"""The Plasmodium berghei ANKA gene space, PlasmoGEM in its native home (instruction 53, WP6), as a notebook.

Genes: every PBANKA gene of the PlasmoDB-68 annotated proteome on disk. Measurements: all four genome-scale
PlasmoGEM barcode screens, taken from the database's own public API and flattened by
`scripts/fetch_plasmogem_phenotypes.py` into `parascape/data/deposit_plasmogem_phenotypes.tsv` --

    blood                         asexual blood-stage relative growth (Bushell 2017, PMC5509546)
    male_gametocyte               male gametocyte development (Russell 2023, PMC7616090)
    female_gametocyte             female gametocyte development (Russell 2023)
    male_fertility                male fertility through the cross (Sayers 2024, PMID 39541984)
    female_fertility              female fertility through the cross (Sayers 2024)
    oocyst, sporozoite, liver     blood to oocyst, oocyst to sporozoite, sporozoite to liver (Stanway 2019, PMC6904910)

-- plus the blood-stage phenotype class, relative growth rate and interval from Bushell Table S1, which the
API does not serve, and the P. falciparum ortholog the authors name there.

Checks: (1) WP6 acceptance -- the P. falciparum `pb_transferred_phenotype` column equals the projection of this
space through the named orthologs; (2) a benchmark on P. berghei truth -- does the P. falciparum saturation
mutagenesis index of the named ortholog (piggyBac MIS, Zhang 2018) separate essential from dispensable P. berghei
knockouts (AUC)?; (3) the PlasmoDB annotation is verified against the database's own product names before the
pack is built, as the space declaration requires; (4) what the native arm recovers that a transfer onto
P. falciparum orthologs cannot represent -- the argument for building it.

    python scripts/fetch_plasmogem_phenotypes.py --cache <dir>      # acquisition, once
    python scripts/build_berghei_space_notebook.py
"""
from __future__ import annotations

import datetime as _dt
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from notebook_runner import ExecutedNotebook  # noqa: E402

DATE = "2026_12_03"
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, "results", f"berghei_space_{DATE}")
NB = os.path.join(REPO, "notebooks", f"berghei_space_{DATE}.ipynb")
SRC = "/media/carruthers/mnt3/claude/toxoplasma_projects/datasets"
VERSION = DATE.replace("_", ".")


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    sys.path.insert(0, REPO)
    nb = ExecutedNotebook("The Plasmodium berghei gene space",
                          namespace={"REPO": REPO, "OUT": OUT, "SRC": SRC, "VERSION": VERSION})
    nb.md("**What this builds (instruction 53, WP6).** One row per P. berghei ANKA gene, with all four "
          "genome-scale PlasmoGEM barcode screens in their native home. Until now PlasmoGEM existed in "
          "ParaScape only as transfers into P. falciparum (`pb_transferred_*`, `fertility_*`), which can hold "
          "nothing about a berghei gene with no falciparum ortholog and nothing at all about gametocyte "
          "development or the mosquito transitions.",
          f"Built {_dt.date.today().isoformat()}.")
    nb.code("import hashlib, json, os, re, shutil, numpy as np, pandas as pd",
            "from sklearn.metrics import roc_auc_score",
            "from parascape import paths, organisms as O",
            "from parascape.spaces import validate_nodes, validate_graph, build_pack",
            "from parascape.spaces.berghei import BERGHEI_SPACE",
            "def sha(p): return hashlib.sha256(open(p, 'rb').read()).hexdigest()",
            "FASTA = os.path.join(SRC, 'pan_apicomplexan/PbergheiANKA/PbergheiANKA_annotation/PlasmoDB-68_PbergheiANKA_AnnotatedProteins.fasta')",
            "GEM = os.path.join(SRC, 'recovered_processed_sources/pf_berghei_transfer/mmc1.xlsx')",
            "DEPOSIT = os.path.join(REPO, 'parascape/data/deposit_plasmogem_phenotypes.tsv')",
            "TRACKS = ('blood', 'male_gametocyte', 'female_gametocyte', 'male_fertility', 'female_fertility',",
            "          'oocyst', 'sporozoite', 'liver')",
            "hashes = {'proteome': sha(FASTA), 'plasmogem': sha(GEM), 'plasmogem_api_deposit': sha(DEPOSIT)}",
            "genes = {}",
            "for line in open(FASTA):",
            "    if line.startswith('>'):",
            "        f = dict(kv.split('=', 1) for kv in (p.strip() for p in line[1:].split('|')[1:]) if '=' in kv)",
            "        g = f.get('gene')",
            "        if g and g not in genes:",
            "            genes[g] = dict(product=f.get('gene_product'), protein_length=int(f.get('protein_length', 0) or 0))",
            "nodes = pd.DataFrame([dict(gene_id=g, **v) for g, v in genes.items()]).sort_values('gene_id').reset_index(drop=True)",
            "keep = nodes.gene_id.map(BERGHEI_SPACE.matches)",
            "odd = nodes[~keep]",
            "nodes = nodes[keep].reset_index(drop=True)",
            "organelle = int(nodes.gene_id.str.contains(r'_(?:API|MIT)').sum())",
            "print(len(nodes), 'PBANKA genes,', organelle, 'of them apicoplast or mitochondrial;',",
            "      len(odd), 'identifiers the space does not recognise, left out:', odd.gene_id.tolist()[:5])")
    nb.md("## 1 · PlasmoGEM in its own space",
          "Rows keyed by the current PBANKA identifier; 'Insufficient data' is kept as stated, not turned into a class.")
    nb.code("gem = pd.read_excel(GEM)",
            "gem = gem.rename(columns={'P. berghei current ID': 'gene_id', 'P. falciparum ID': 'pf_ortholog', 'Phenotype': 'plasmogem_phenotype',",
            "                          'Relative growth rate': 'plasmogem_growth_rate', 'RGR CI low': 'plasmogem_rgr_ci_low',",
            "                          'RGR CI high': 'plasmogem_rgr_ci_high', 'Confidence': 'plasmogem_confidence'})",
            "no_id = int(gem.gene_id.isna().sum())",
            "gem = gem.dropna(subset=['gene_id']).assign(gene_id=lambda d: d.gene_id.astype(str).str.strip())",
            "dup = int(gem.gene_id.duplicated().sum())",
            "gem = gem.drop_duplicates('gene_id').set_index('gene_id')",
            "missing = sorted(set(gem.index) - set(nodes.gene_id))",
            "for c in ('pf_ortholog', 'plasmogem_phenotype', 'plasmogem_growth_rate', 'plasmogem_rgr_ci_low', 'plasmogem_rgr_ci_high', 'plasmogem_confidence'):",
            "    nodes[c] = nodes.gene_id.map(gem[c])",
            "validate_nodes(BERGHEI_SPACE, nodes)",
            "print(int(nodes.plasmogem_phenotype.notna().sum()), 'genes with a PlasmoGEM phenotype;', no_id, 'rows without a PBANKA id;', dup, 'duplicate rows;',",
            "      len(missing), 'PlasmoGEM genes not in the PlasmoDB-68 annotation:', missing[:5])",
            "nodes.plasmogem_phenotype.value_counts(dropna=False).to_frame('genes')")
    nb.md("## 1b · All four screens, from the database's own API",
          "`deposit_plasmogem_phenotypes.tsv` is the flattened snapshot of the public PlasmoGEM API (one request "
          "per gene; there is no bulk download). Every track is a log2 fold change in relative barcode abundance "
          "against spiked-in control mutants, except blood stage, which is a relative daily growth rate. The "
          "database's own call is kept verbatim -- including 'No power' and 'No data', which say the screen could "
          "not answer for that gene and must not be read as 'not reduced'.")
    nb.code("api = pd.read_csv(DEPOSIT, sep='\\t', dtype={'gene_id': str})",
            "api = api.drop_duplicates('gene_id').set_index('gene_id')",
            "outside = sorted(set(api.index) - set(nodes.gene_id))",
            "api_cols = [c for c in api.columns if c.startswith('pgem_')] + ['plasmogem_name', 'plasmogem_product', 'knockout_vector']",
            "for c in api_cols:",
            "    nodes[c] = nodes.gene_id.map(api[c])",
            "for c in api_cols:",
            "    if c.endswith(('_call', '_name', '_product')) or c == 'knockout_vector':",
            "        nodes[c] = nodes[c].replace('', np.nan).astype('string')",
            "    elif c.endswith(('_value', '_sd')):",
            "        nodes[c] = pd.to_numeric(nodes[c], errors='raise').astype('float32')",
            "validate_nodes(BERGHEI_SPACE, nodes)",
            "API_TRACKS = TRACKS  # every track, blood included, comes from one snapshot in one shape",
            "measured = {t: int(nodes[f'pgem_{t}_value'].notna().sum()) for t in TRACKS}",
            "answered = {t: int((~nodes[f'pgem_{t}_call'].isna() & ~nodes[f'pgem_{t}_call'].isin(['No power', 'No data', 'Insufficient data'])).sum()) for t in TRACKS}",
            "any_track = int(nodes[[f'pgem_{t}_value' for t in TRACKS]].notna().any(axis=1).sum())",
            "print(any_track, 'genes carry at least one PlasmoGEM measurement;', len(outside), 'API genes are outside the PlasmoDB-68 annotation')",
            "pd.DataFrame({'measured': measured, 'the screen could answer': answered})")
    nb.md("### The two blood-stage deposits agree, and the database reaches further",
          "The blood stage arrives twice: the published supplement (Bushell Table S1, which is also what the "
          "P. falciparum transfer was built from, and the only source of the growth-rate interval, the "
          "confidence score and the named ortholog) and the database's live track (which carries a "
          "between-replicate standard deviation the supplement does not, and holds genes the supplement's "
          "identifiers no longer reach). Both are kept, and they are checked against each other gene by gene "
          "rather than assumed to match.")
    nb.code("both_blood = nodes[nodes.pgem_blood_call.notna() & nodes.plasmogem_phenotype.notna()]",
            "same_class = (both_blood.plasmogem_phenotype.astype(str) == both_blood.pgem_blood_call.astype(str))",
            "gap = (both_blood.plasmogem_growth_rate.astype(float) - both_blood.pgem_blood_value.astype(float)).abs()",
            "blood_agreement = dict(in_both=int(len(both_blood)), same_class=int(same_class.sum()),",
            "                       differing_class=int((~same_class).sum()),",
            "                       max_growth_rate_difference=round(float(gap.max()), 4),",
            "                       median_growth_rate_difference=round(float(gap.median()), 5),",
            "                       in_the_database_only=int((nodes.pgem_blood_call.notna() & nodes.plasmogem_phenotype.isna()).sum()),",
            "                       in_the_supplement_only=int((nodes.pgem_blood_call.isna() & nodes.plasmogem_phenotype.notna()).sum()))",
            "blood_agreement['differing'] = [(g, a_, b_) for g, a_, b_ in zip(both_blood.gene_id[~same_class.values],",
            "    both_blood.plasmogem_phenotype[~same_class.values], both_blood.pgem_blood_call[~same_class.values])]",
            "# The published class and the live call may differ where the database has since decided a mutant's",
            "# growth rate is too uncertain to classify; that is a curation difference, not a conflicting",
            "# measurement, and it is listed rather than smoothed. A wholesale disagreement would mean the two",
            "# sources are not the same screen, so more than one in a hundred stops the build.",
            "assert blood_agreement['differing_class'] <= 0.01 * blood_agreement['in_both'], blood_agreement",
            "assert blood_agreement['max_growth_rate_difference'] < 0.05, blood_agreement",
            "blood_agreement")
    nb.md("## 2 · WP6 acceptance: the P. falciparum transfer is the projection of this space",
          "`pf_nodes.pb_transferred_phenotype` was built from the same table through the named orthologs. For every "
          "P. falciparum gene carrying it, the P. berghei gene naming that ortholog must have the same phenotype.")
    nb.code("pf = pd.read_parquet(os.path.join(REPO, 'parascape/data/pf_nodes.parquet'), columns=['gene_id', 'pb_transferred_phenotype', 'piggybac_mis'])",
            "proj = nodes.dropna(subset=['pf_ortholog']).assign(pf=lambda d: d.pf_ortholog.astype(str).str.split(r'[;,\\s]+')).explode('pf')",
            "proj = proj[proj.pf.str.match(r'PF3D7_')]",
            "per_pf = proj.groupby('pf').plasmogem_phenotype.agg(lambda s: s.iloc[0] if s.nunique() == 1 else 'AMBIGUOUS')",
            "carried = pf.dropna(subset=['pb_transferred_phenotype']).set_index('gene_id').pb_transferred_phenotype.astype(str)",
            "both = carried.index.intersection(per_pf.index)",
            "agree = (carried[both] == per_pf[both].astype(str))",
            "acceptance = dict(pf_genes_carrying_transfer=len(carried), reached_from_pb_space=len(both),",
            "                  identical=int(agree.sum()), differing=int((~agree).sum()),",
            "                  differing_examples=[(g, carried[g], per_pf[g]) for g in both[~agree.values][:5]])",
            "acceptance")
    nb.md("## 3 · Benchmark on P. berghei truth: does the P. falciparum mutagenesis index predict essentiality?",
          "Essential (1) against dispensable (0) P. berghei knockouts, slow and insufficient data left out; the "
          "piggyBac mutagenesis index (low = the gene resists disruption) of the named P. falciparum ortholog as "
          "the score, negated so higher means more likely essential.")
    nb.code("ess = nodes[nodes.plasmogem_phenotype.isin(['Essential', 'Dispensable'])].dropna(subset=['pf_ortholog']).copy()",
            "ess['pf'] = ess.pf_ortholog.astype(str).str.split(r'[;,\\s]+').str[0]",
            "mis = pf.set_index('gene_id').piggybac_mis",
            "ess['mis'] = ess.pf.map(mis)",
            "ok = ess.dropna(subset=['mis'])",
            "y = (ok.plasmogem_phenotype == 'Essential').astype(int)",
            "bench = dict(genes=len(ok), essential=int(y.sum()), auc=round(float(roc_auc_score(y, -ok.mis)), 3))",
            "bench")
    nb.md("## 4 · The PlasmoDB annotation, verified before anything is distributed",
          "The space declaration promises that the PlasmoDB annotation terms are verified before a pack goes out. "
          "The genes and products here come from the PlasmoDB-68 annotated proteome, hashed above; PlasmoGEM "
          "carries its own copy of the same annotation, so the two product names are compared gene by gene. A "
          "disagreement is reported, not reconciled: the PlasmoDB term is what the space keeps, because the "
          "space is declared on PlasmoDB identifiers.")
    nb.code("def norm(s): return s.fillna('').astype(str).str.lower().str.replace(r'[^a-z0-9]+', ' ', regex=True).str.strip()",
            "both_named = nodes[nodes.plasmogem_product.notna() & nodes['product'].notna()]",
            "same = norm(both_named['product']) == norm(both_named.plasmogem_product)",
            "annotation = dict(genes=len(nodes), with_a_plasmodb_product=int(nodes['product'].notna().sum()),",
            "                  comparable=int(len(both_named)), identical=int(same.sum()), differing=int((~same).sum()),",
            "                  differing_examples=[(g, a, b) for g, a, b in zip(both_named.gene_id[~same.values],",
            "                      both_named['product'][~same.values], both_named.plasmogem_product[~same.values])][:8],",
            "                  identifier_regex=BERGHEI_SPACE.gene_regex, canonical=bool(nodes.gene_id.map(BERGHEI_SPACE.matches).all()),",
            "                  release='PlasmoDB-68 PbergheiANKA annotated proteins')",
            "# A disagreement between two placeholders is not a disagreement about what a gene is. Split them:",
            "# both sides generic (unknown function, conserved, putative, the variant families), one side generic",
            "# -- one database has a name where the other has none -- or two substantive names, which is the only",
            "# case that would mean the two releases think the gene is a different protein.",
            "GENERIC = ('unknown function', 'hypothetical', 'conserved', 'putative', 'fam ', 'pir protein',",
            "           'bir protein', 'unspecified product')",
            "def generic(values): return values.map(lambda x: any(g in x for g in GENERIC))",
            "left, right = norm(both_named['product'])[~same.values], norm(both_named.plasmogem_product)[~same.values]",
            "gl, gr = generic(left), generic(right)",
            "annotation['differing_both_generic'] = int((gl & gr).sum())",
            "annotation['differing_one_generic'] = int((gl ^ gr).sum())",
            "annotation['differing_two_substantive_names'] = int((~gl & ~gr).sum())",
            "annotation['substantive_examples'] = [(g, a_, b_) for g, a_, b_ in zip(both_named.gene_id[~same.values][(~gl & ~gr).values],",
            "    both_named['product'][~same.values][(~gl & ~gr).values], both_named.plasmogem_product[~same.values][(~gl & ~gr).values])][:8]",
            "{k: v for k, v in annotation.items() if k != 'differing_examples'}")
    nb.md("## 5 · What the native arm recovers that a transfer cannot represent",
          "A transfer onto P. falciparum orthologs can hold a berghei measurement only when the berghei gene names "
          "a falciparum ortholog, and only one value per falciparum gene. Three losses are counted: genes with no "
          "ortholog to carry them, measurements on those genes, and berghei genes that share a falciparum "
          "ortholog with another, where the transfer must collapse two measurements into one. A fourth loss is "
          "whole tracks: nothing in the falciparum space carries gametocyte development or the mosquito "
          "transitions at all.")
    nb.code("ortho = nodes.pf_ortholog.astype('string')",
            "has_pheno = nodes[[f'pgem_{t}_value' for t in API_TRACKS]].notna().any(axis=1) | nodes.plasmogem_phenotype.notna()",
            "first = ortho.str.split(r'[;,\\s]+').str[0]",
            "no_ortholog = has_pheno & (ortho.isna() | ~first.fillna('').str.match(r'PF3D7_'))",
            "values = nodes[[f'pgem_{t}_value' for t in API_TRACKS]].notna()",
            "supplement_only = nodes.pgem_blood_value.isna() & nodes.plasmogem_growth_rate.notna()  # blood rows only Table S1 reaches",
            "shared = first[has_pheno & first.notna()].value_counts()",
            "collapsed = shared[shared > 1]",
            "recovery = dict(genes_with_any_plasmogem_data=int(has_pheno.sum()),",
            "                genes_with_no_falciparum_ortholog=int(no_ortholog.sum()),",
            "                measurements_on_those_genes=int(values[no_ortholog.values].sum().sum()) + int(supplement_only[no_ortholog].sum()),",
            "                per_track_on_those_genes={t: int(values.loc[no_ortholog.values, f'pgem_{t}_value'].sum()) for t in API_TRACKS},",
            "                falciparum_genes_two_or_more_berghei_genes_map_to=int(len(collapsed)),",
            "                berghei_genes_in_those_groups=int(collapsed.sum()),",
            "                tracks_no_falciparum_column_carries=['male_gametocyte', 'female_gametocyte', 'oocyst', 'sporozoite'],",
            "                measurements_in_those_tracks=int(values[[f'pgem_{t}_value' for t in ('male_gametocyte', 'female_gametocyte', 'oocyst', 'sporozoite')]].sum().sum()),",
            "                blood_growth_rates_on_those_genes=int(nodes.plasmogem_growth_rate[no_ortholog].notna().sum()),",
            "                blood_rows_only_the_published_supplement_reaches=int(supplement_only.sum()),",
            "                supplement_rows_without_a_named_ortholog=int((nodes.plasmogem_phenotype.notna() & (ortho.isna() | ~first.fillna('').str.match(r'PF3D7_'))).sum()),",
            "                total_measurements=int(values.sum().sum()) + int(supplement_only.sum()))",
            "recovery")
    nb.md("## 6 · Layout, column provenance, notice and pack",
          "Three coordinates per gene (UMAP, cosine, seed 0) over the eight phenotype tracks, each standardised "
          "and its missing values marked by an indicator column so that 'not measured' cannot read as 'no "
          "phenotype'. Display only -- no inference uses these coordinates.",
          "Licences: the gene build is PlasmoDB, open with attribution; every measurement column is a public "
          "deposit redistributed with its accession and paper named (`G`), which is the only licence the pack "
          "accepts for data someone else published.")
    nb.code("import umap",
            "M = nodes[[f'pgem_{t}_value' for t in API_TRACKS]].to_numpy(float)",
            "present = np.isfinite(M).astype(float)",
            "centre = np.nanmean(np.where(present > 0, M, np.nan), axis=0)",
            "scale = np.nanstd(np.where(present > 0, M, np.nan), axis=0)",
            "X = np.hstack([np.where(present > 0, (M - centre) / np.where(scale > 0, scale, 1.0), 0.0), present])",
            "X = X + 1e-6 * np.random.default_rng(0).standard_normal(X.shape)",
            "xyz = umap.UMAP(n_components=3, n_neighbors=15, metric='cosine', random_state=0, low_memory=True).fit_transform(X).astype(np.float32)",
            "build = os.path.join(OUT, 'build'); shutil.rmtree(build, ignore_errors=True); os.makedirs(build)",
            "nodes.to_parquet(os.path.join(build, BERGHEI_SPACE.nodes), index=False)",
            "np.savez(os.path.join(build, BERGHEI_SPACE.graph), xyz=xyz, gene_ids=nodes.gene_id.to_numpy(dtype=str))",
            "validate_graph(nodes, os.path.join(build, BERGHEI_SPACE.graph))",
            "print(xyz.shape, 'coordinates')")
    nb.code("PLASMODB = dict(source='PlasmoDB-68 PbergheiANKA annotated proteins', licence='O',",
            "                licence_text='PlasmoDB / VEuPathDB, free to use with attribution')",
            "SCREENS = {'blood': ('PMC5509546', 'Bushell E et al., Functional profiling of a Plasmodium genome reveals an abundance of essential genes. Cell 2017;170:260-272. PMID 28708996'),",
            "           'male_gametocyte': ('PMC7616090', 'Russell AJC et al., Regulators of male and female sexual development are critical for the transmission of a malaria parasite. Cell Host Microbe 2023;31:305-319. PMID 36634679'),",
            "           'oocyst': ('PMC6904910', 'Stanway RR et al., Genome-scale identification of essential metabolic processes for targeting the Plasmodium liver stage. Cell 2019;179:1112-1128. PMID 31730853'),",
            "           'male_fertility': ('PMID39541984', 'Sayers CP et al., Systematic screens for fertility genes essential for malaria parasite transmission reveal conserved aspects of sex in a divergent eukaryote. Cell Systems 2024;15:1075-1091. PMID 39541984')}",
            "SCREENS['female_gametocyte'] = SCREENS['male_gametocyte']",
            "SCREENS['female_fertility'] = SCREENS['male_fertility']",
            "SCREENS['sporozoite'] = SCREENS['liver'] = SCREENS['oocyst']",
            "MEASURE = {'blood': 'relative daily growth rate, days 4-7', 'liver': 'log2 fold change, sporozoite to liver',",
            "           'oocyst': 'log2 fold change, blood to oocyst', 'sporozoite': 'log2 fold change, oocyst to salivary-gland sporozoite',",
            "           'male_gametocyte': 'log2 fold change, male gametocyte conversion', 'female_gametocyte': 'log2 fold change, female gametocyte conversion',",
            "           'male_fertility': 'log2 fold change, male fertility through the cross', 'female_fertility': 'log2 fold change, female fertility through the cross'}",
            "meta, lic, src = {}, {}, {}",
            "base = dict(organism='Plasmodium berghei ANKA', space='Pb')",
            "for c in ('gene_id', 'product', 'protein_length'):",
            "    meta[c] = dict(base, quantity_unit={'gene_id': 'PBANKA identifier', 'product': 'PlasmoDB product name', 'protein_length': 'residues'}[c],",
            "                   evidence_grade='curation', source=PLASMODB['source'], license=PLASMODB['licence_text'], targets='identity only')",
            "    lic[c] = PLASMODB['licence']",
            "for c in ('plasmogem_name', 'plasmogem_product', 'knockout_vector'):",
            "    meta[c] = dict(base, quantity_unit={'plasmogem_name': 'gene symbol', 'plasmogem_product': 'product name as PlasmoGEM holds it',",
            "                                        'knockout_vector': 'available / design_only / unavailable'}[c],",
            "                   evidence_grade='curation', source='PlasmoGEM public API', license='PlasmoGEM, open resource, cited', targets='identity only')",
            "    lic[c] = 'G'; src[c] = dict(accession='PMC4350748', citation='Gomes ARM et al., A genome-scale vector resource enables high-throughput reverse genetic screening in a malaria parasite. Cell Host Microbe 2015;17:404-413. PMID 25766975')",
            "for c, unit, grade, source, cite in [('pf_ortholog', 'PF3D7 identifier', 'computed (orthology, as the authors name it)', 'Bushell 2017 Table S1', SCREENS['blood']),",
            "        ('plasmogem_phenotype', 'Essential / Slow / Dispensable / Fast / Insufficient data', 'measured (classified)', 'Bushell 2017 Table S1', SCREENS['blood']),",
            "        ('plasmogem_growth_rate', 'relative growth rate', 'measured', 'Bushell 2017 Table S1', SCREENS['blood']),",
            "        ('plasmogem_rgr_ci_low', 'relative growth rate', 'measured', 'Bushell 2017 Table S1', SCREENS['blood']),",
            "        ('plasmogem_rgr_ci_high', 'relative growth rate', 'measured', 'Bushell 2017 Table S1', SCREENS['blood']),",
            "        ('plasmogem_confidence', 'confidence score', 'measured', 'Bushell 2017 Table S1', SCREENS['blood'])]:",
            "    meta[c] = dict(base, quantity_unit=unit, evidence_grade=grade, source=source, license='public deposit, cited', targets='target' if c == 'plasmogem_phenotype' else 'input or numeric label')",
            "    lic[c] = 'G'; src[c] = dict(accession=cite[0], citation=cite[1])",
            "for t in API_TRACKS:",
            "    for suffix, unit, grade in (('value', MEASURE[t], 'measured'), ('sd', MEASURE[t] + ' (between-replicate SD)', 'measured'),",
            "                                ('call', \"the database's own phenotype call\", 'measured (classified)')):",
            "        c = f'pgem_{t}_{suffix}'",
            "        meta[c] = dict(base, quantity_unit=unit, evidence_grade=grade, source='PlasmoGEM public API, ' + t + ' track',",
            "                       license='public deposit, cited', targets='target' if suffix == 'call' else 'input or numeric label')",
            "        lic[c] = 'G'; src[c] = dict(accession=SCREENS[t][0], citation=SCREENS[t][1])",
            "for c, m in meta.items():",
            "    m['source_sha256'] = hashes['proteome'] if lic[c] == 'O' else hashes['plasmogem_api_deposit' if c.startswith(('pgem_', 'plasmogem_name', 'plasmogem_product', 'knockout')) else 'plasmogem']",
            "assert set(meta) == set(nodes.columns) == set(lic), sorted(set(nodes.columns) ^ set(meta))",
            "json.dump(meta, open(os.path.join(OUT, 'column_metadata.json'), 'w'), indent=1)",
            "pd.Series({c: lic[c] for c in nodes.columns}).value_counts().to_frame('columns')")
    nb.code("notice = '\\n'.join([f'ParaScape Plasmodium berghei ANKA gene pack ({BERGHEI_SPACE.code}), version ' + VERSION, '',",
            "    'Gene build, identifiers and product names: PlasmoDB-68 PbergheiANKA annotated proteins (https://plasmodb.org), free to use with attribution.',",
            "    'Phenotypes: the PlasmoGEM barcode screens (https://plasmogem.serve.scilifelab.se/pgem/), retrieved through the public API.',",
            "    '  Blood stage: ' + SCREENS['blood'][1],",
            "    '  Male and female gametocyte development: ' + SCREENS['male_gametocyte'][1],",
            "    '  Male and female fertility: ' + SCREENS['male_fertility'][1],",
            "    '  Oocyst, sporozoite and liver transitions: ' + SCREENS['oocyst'][1],",
            "    '  Resource and barcode-sequencing method: ' + src['plasmogem_name']['citation'], '',",
            "    'Every measurement column is redistributed as a public deposit with its accession and paper named; cite the screen, not this pack.',",
            "    'A call of No power, No data or Insufficient data means the screen could not answer for that gene. It is not a negative result.', '',",
            "    'Licence per column: ' + ', '.join(f'{c}={v}' for c, v in lic.items())]) + '\\n'",
            "open(os.path.join(build, 'NOTICE.txt'), 'w').write(notice)",
            "archive = os.path.join(OUT, f'parascape_{BERGHEI_SPACE.code}_{VERSION}.zip')",
            "sha_pack = build_pack(BERGHEI_SPACE, build, VERSION, lic, archive, column_sources=src,",
            "                      extra={'NOTICE.txt': os.path.join(build, 'NOTICE.txt'),",
            "                             'column_metadata.json': os.path.join(OUT, 'column_metadata.json')})",
            "open(os.path.join(OUT, 'SHA256'), 'w').write(f'{sha_pack}  {os.path.basename(archive)}\\n')",
            "print(os.path.getsize(archive) // 1024, 'KiB;', sha_pack)")
    nb.md("## 7 · Opening the pack on its own",
          "Installed into a fresh state directory, the way someone who downloads it would: the node table and the "
          "graph must come back out and validate against the declaration.")
    nb.code("from parascape import packs, space_catalogue",
            "state = os.path.join(OUT, '_open_check'); shutil.rmtree(state, ignore_errors=True)",
            "os.environ[paths.ENV_STATE] = state",
            "added = BERGHEI_SPACE.code not in O.SPACES",
            "if added: O.SPACES[BERGHEI_SPACE.code] = BERGHEI_SPACE",
            "try:",
            "    where = packs.install(archive, sha_pack, BERGHEI_SPACE.code)",
            "    back = pd.read_parquet(O.nodes_path(BERGHEI_SPACE.code))",
            "    validate_nodes(BERGHEI_SPACE, back, nodes)",
            "    validate_graph(back, O.graph_path(BERGHEI_SPACE.code))",
            "    installed = dict(genes=len(back), columns=len(back.columns), version=VERSION,",
            "                     identical=bool(back.equals(nodes)), notice=(where / 'NOTICE.txt').exists(),",
            "                     state=[e.state for e in space_catalogue.catalogue() if e.code == BERGHEI_SPACE.code])",
            "finally:",
            "    os.environ.pop(paths.ENV_STATE)",
            "    if added: O.SPACES.pop(BERGHEI_SPACE.code, None)",
            "    shutil.rmtree(state, ignore_errors=True)",
            "json.dump(dict(genes=len(nodes), columns=sorted(nodes.columns), version=VERSION, pack_sha256=sha_pack,",
            "               acceptance={k: v for k, v in acceptance.items() if k != 'differing_examples'}, benchmark=bench,",
            "               annotation=annotation, recovery=recovery, measured=measured, answered=answered,",
            "               blood_agreement=blood_agreement,",
            "               installed=installed, sha256=hashes), open(os.path.join(OUT, 'summary.json'), 'w'), indent=1)",
            "installed")
    nb.write(NB)


if __name__ == "__main__":
    main()
