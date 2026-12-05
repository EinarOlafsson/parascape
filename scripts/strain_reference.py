"""Curated strain -> reference table for every Toxoplasma RNA-seq run (instruction 123, Einar 2026-12-05).

Decision: type I runs (RH, GT1 and derivatives such as TATi) are quantified against GT1, type III runs (VEG, CTG,
CEP) against VEG, type II runs (ME49, Pru, PTG, PLK, 76K ...) stay on ME49 (already correct). Atypical strains,
runs whose strain is unstated, uninfected host samples, and runs of hosts without an own-strain competitive build
(pig, cow, rat, hamster) stay on ME49 and are listed with the reason.

Evidence, per run, in this order (never a blind match on free text):
  1. a strain the run's OWN metadata names in a parasite field (scientific name "Toxoplasma gondii RH", a
     "strain" / "parasite strain" / "isolate" / "genotype" / "treatment" attribute, the sample title or alias),
     matched against a closed list of strain names; host fields (mouse strain, cell line ...) are ignored;
  2. otherwise the study's curated strain (STUDY), from the GEO / BioProject text or the paper, cited;
  3. otherwise unstated.
Every study was reviewed (2026-12-05); STUDY holds the decisions that needed the study text or the paper, and
SPECIAL the studies whose runs must not take the study strain (uninfected controls, amplicon libraries, ...).

    python scripts/strain_reference.py build      # writes catalogue/strain_reference.tsv (+ studies table, plan)

Outputs (the omics store, and a copy in results/strain_reference/):
  catalogue/strain_reference.tsv          one row per run: study, run_accession, strain, strain_type, reference,
                                          decision (own_strain | stay_ME49), reason, evidence_source, evidence,
                                          citation  -- also the label instruction 126 checks reads against
  catalogue/strain_reference_studies.tsv  one row per study: runs by type, decision, mixed or not
  own-strain plan (jsonl)                 plan rows of the own_strain runs, smallest studies first, for
                                          `omics_quant.py strainquant`
"""
from __future__ import annotations

import argparse
import collections
import json
import os
from pathlib import Path
import re
import time
import urllib.request
import xml.etree.ElementTree as ET

import pandas as pd

ROOT = Path(os.environ.get('PARASCAPE_OMICS', '/nas_mnt/carruthers/Einar/parascape_omics'))
PLAN = Path.home() / '.cache/parascape-downloads/automation/plan.jsonl'
DESIGN = ROOT / 'app_snapshots/current/sample_design.tsv'
ENA_CACHE = ROOT / 'app_snapshots/ena_cache'
STUDY_TEXT = Path('/media/carruthers/mnt2/parascape/strain_requant/evidence/study_text')
OWN_PLAN = Path('/media/carruthers/mnt2/parascape/strain_requant/strain_plan.jsonl')
REPO_COPY = Path(__file__).resolve().parents[1] / 'results' / 'strain_reference'

#: Strain name pattern -> (strain, clonal type). Atypical strains are named so a mention is never read as I/II/III.
LEXICON = [
    (r'\bTATi', 'TATi (RH-derived)', 'I'),
    (r'\bRH(?![A-Za-z])|\bRH(?=delta|Δ|∆|ku|hx|dK|dk|KU|Ku)', 'RH', 'I'),
    (r'\bGT[-_ ]?1\b', 'GT1', 'I'),
    (r'\b(?:ME|Me|me)[-_ ]?49|\bTgMe49\b', 'ME49', 'II'),
    (r'\bPru(?:gniaud|gneaud)?(?![a-z])|\bPru(?=delta|del|Δ|∆|ku)|\bPRU\b', 'Pru', 'II'),
    (r'\bPTG', 'PTG', 'II'),
    (r'\bPLK\b|\bPLk\b', 'PLK', 'II'),
    (r'\b76K\b', '76K', 'II'),
    (r'\bVEG\b', 'VEG', 'III'),
    (r'\bCTG\b', 'CTG', 'III'),
    (r'\bCEP\b', 'CEP', 'III'),
    (r'\bCASTELLS\b|\bCAST\b|\bFOU\b|\bMAS\b|\bp89\b|\bGUY[-_][A-Z]+|\bCOUG\b|\bVAND\b|\bB41\b|\bBOF\b|\bRUB\b|'
     r'\bTgCATBr\d+|\bARI\b|\bRAY\b|\bWH[36]\b|\bWh[36]\b|\bTgHB1\b|\bWTD\d|\bGPHT\b|\bROD\b|\bB73\b|\bEGS\b|'
     r'\bTgBRDKH\b|\bTgGUY|\bDEG\b|\bCZ[ _-]?(?:clone|strain)', 'atypical', 'atypical'),
]
#: Attribute keys that describe the host, never the parasite.
HOST_KEYS = re.compile(r'mouse|mice|host|rat strain|cell line(?!/strain)|ecotype|cultivar|cell_line|breed', re.I)
TYPE_REFERENCE = {'I': 'GT1', 'III': 'VEG'}
#: Competitive builds with an own-strain counterpart (human + mouse); other hosts keep ME49 + their own species.
OWN_STRAIN_HOST = 'ME49_host'

#: Study-level decisions that needed the study text or the paper (reviewed 2026-12-05). strain, type, source, quote.
STUDY = {
    'GSE156685': ('RH', 'I', 'GEO summary', 'RNA profiles were generated from HFF cells infected by RH wild-type or AN13762-resistant T. gondii strains', 'GSE156685; PMID 33336164'),
    'GSE204926': ('type I (wild type)', 'I', 'GEO summary', 'Compared with wild-type virulent type I T. gondii, IWS1-deficient parasites ...', 'GSE204926; PMID 36715543'),
    'GSE224934': ('RH (RHΔhxgprt Tir1)', 'I', 'GEO summary', 'TgAP2XII-1 on type I Toxoplasma gondii (RHΔhxgprt Tir1)', 'GSE224934; PMID 37750704'),
    'GSE263615': ('RH (RH-YFP)', 'I', 'GEO overall design', 'mock-infected or infected with T. gondii (RH-YFP strain)', 'GSE263615; PMID 38771057'),
    'GSE280122': ('RH', 'I', 'GEO summary', 'transcriptional effects of TgGRA1 on type I Toxoplasma gondii (RH)', 'GSE280122; PMID 40576341'),
    'GSE189677': ('RH / TATi (RH-derived)', 'I', 'GEO summary', 'mutants were constructed ... in RH or TATi parasite strain', 'GSE189677; PMID 36094254'),
    'GSE329845': ('RH (indirect)', 'I', 'paper (indirect)', 'type II ME49 parasites were made only for in-mouse work, "than the highly virulent type I RH strains used in our prior experiments"; sister series GSE327264 is RH', 'PMID 42580337; GSE327264'),
    'GSE240648': ('TATi1ΔKu80 (RH-derived)', 'I', 'paper methods', 'RH-2F, RHΔKu80, and TATi1ΔKu80; RNA-seq strain TATi-3HA-TgUba1', 'PMID 40348811'),
    'GSE198001': ('TATi (RH-derived)', 'I', 'sample attribute + lineage', 'source_name=TATI strain; TATi is derived from RH (Meissner et al. 2002)', 'GSE198001; PMID 36214684'),
    'PRJNA1111515': ('TATiΔKu80 (RH-derived)', 'I', 'sample attribute + lineage', 'strain=TATideltaKu80; TATi is derived from RH', 'PRJNA1111515'),
    'GSE99395': ('RH', 'I', 'paper methods', 'infected with a high inoculum of a type I (RH) Toxoplasma strain', 'PMID 29228904'),
    'GSE65980': ('RH (dKu80 background)', 'I', 'GEO sample characteristics', 'pathogen: Toxoplasma gondii strain Rh; genotype dKu80/dHXGPRT', 'GSE65980; PMID 25974303'),
    'PRJNA938270': ('RH-derived lines (indirect)', 'I', 'paper (indirect)', 'paper uses DiCre RH, TIR1 RH and RH PDI8-3FLAG iKD lines; ENA names no strain', 'PMID 39162526'),
    'PRJNA948388': ('TATiΔKu80 (RH-derived)', 'I', 'paper methods', 'RHΔHXΔKu80 and TATiΔKu80 backgrounds; RNA-seq on tet-myc TgBDP1', 'PMID 37350586'),
    'PRJEB72258': ('TATiΔKu80 (RH-derived)', 'I', 'paper methods', 'T. gondii RH based line TATiΔku80 was transfected ...', 'PMID 39827269'),
    'PRJNA593831': ('RH', 'I', 'paper methods', '80 tachyzoites of T. gondii RH strain (Genotype I)', 'PMID 32140111'),
    'PRJNA632742': ('RH', 'I', 'paper methods', '1 x 10^2 T. gondii tachyzoite RH strain (type I)', 'PMID 32731337'),
    'PRJNA782309': ('RH (TiR-RHhx)', 'I', 'sample attribute', 'isolate=TiR-RHhx; ecotype=I type', 'PRJNA782309'),
    'PRJNA1008424': ('RH (type 1)', 'I', 'sample attribute', 'strain=Type 1; sample aliases RHkoTrx1_Rep*', 'PRJNA1008424'),
    'PRJNA1457781': ('RH', 'I', 'sample attribute', 'strain=RH for the controls; strain=prmt5 disruption stain for the mutants of the same RH study', 'PRJNA1457781'),
    'PRJNA1309712': ('RH', 'I', 'sample attribute + BioProject title', 'strain=TGME49_xxx_knockout_of_RH_strain; "12 novel rhoptry proteins in the type I RH strain"', 'PRJNA1309712'),
    'PRJNA1446183': ('RH', 'I', 'sample attribute', 'strain=knockout_of_RH_strain', 'PRJNA1446183'),
    'PRJNA686822': ('RH', 'I', 'ENA sample', 'aliases "Neutrophil RH 1-4" for the infected samples', 'PRJNA686822'),
    'PRJNA642650': ('Pru (type II) / CEP (type III)', 'mixed', 'BioProject description', 'murine brain tissue infected with type II (Prugniaud) or type III (CEP) parasites', 'PRJNA642650'),
    # type II or unstated: they stay on ME49 either way; recorded so the label is right.
    'GSE139537': ('ME49 (ME49ΔKU80)', 'II', 'sample attribute (sister runs)', 'genotype=WT (ME49{delta}KU80); the ΔBFD1 lines are made in it', 'GSE139537; PMID 31955846'),
    'GSE132238': ('ME49 (ME49ΔKU80)', 'II', 'GEO title', 'wildtype (ME49∆KU80) or mutant (ME49∆KU80∆BFD1) parasites', 'GSE132238; PMID 31955846'),
    'GSE132248': ('ME49 (BAG1 reporter)', 'II', 'paper methods', 'we modified the ME49 strain of Toxoplasma to be compatible with Cas9-mediated gene disruption', 'PMID 31955846'),
    'GSE277550': ('ME49', 'II', 'GEO summary', 'TgAP2XII-5 on type II Toxoplasma gondii (ME49)', 'GSE277550; PMID 39716984'),
    'PRJNA594731': ('Pru (GFP)', 'II', 'paper methods', 'infected with GFP-expressing type II (Prugniaud strain) T. gondii', 'PMID 31996420'),
    'PRJNA237214': ('ME49', 'II', 'ENA sample', 'injected with 10,000 type II TGME49 parasites', 'PRJNA237214'),
    'PRJNA876783': ('Pru', 'II', 'paper (matched by topic and group)', 'infecting CBA/J mice with tissue cysts of the PRU strain', 'PMID 40087603'),
    'PRJDB10087': ('Pru', 'II', 'paper methods', 'deletion of GRA7, GRA14, and GRA15 in the type II Prugniaud (Pru) strain', 'PMID 32849602'),
    'PRJDB16831': ('PLK', 'II', 'BioProject description', 'exposed to tachyzoites of Toxoplasma gondii (PLK strain, type II)', 'PRJDB16831'),
    'PRJNA483261': ('Pru (oocysts)', 'II', 'BioProject description', 'mice infected by T. gondii oocysts (Pru strain)', 'PRJNA483261; PMID 33193165'),
    'PRJNA552423': ('Pru', 'II', 'BioProject description', 'Toxoplasma gondii (PRU strain) chronic infection of the epididymis', 'PRJNA552423'),
    'PRJNA910664': ('Tehran strain', 'II (indirect)', 'BioProject title + SAG2 genotyping report', 'Tehran strain; SAG2 RFLP reported as genotype II (Iran J Parasitol 2013)', 'PRJNA910664'),
    'PRJNA859430': ('Wh6 (indirect)', 'atypical', 'paper (matched by topic)', '10 cysts of T. gondii Wh6 strain by oral gavage', 'PMID 36782332'),
    'GSE108740': ('CZ clone H3', 'atypical', 'sample attribute', 'strain=CZ clone H3 (type not verified here; stays ME49)', 'GSE108740; PMID 30728393'),
    'GSE206344': ('CZ clone H3', 'atypical', 'sample attribute', 'source_name=CZ clone H3 (type not verified here; stays ME49)', 'GSE206344'),
    'PRJEB7935': ('CZ strain', 'atypical', 'sample attribute', 'isolate=CZ strain (type not verified here; stays ME49)', 'PRJEB7935'),
    'PRJNA913179': ('RH and ME49, per sample not recorded', 'unstated', 'paper methods', 'lung tissues of C57BL/6 mice infected with T. gondii RH and TGME49 strains; sample aliases do not say which', 'PMID 36755348'),
    'PRJNA1212584': ('RH or ME49, not resolved', 'unstated', 'paper (indirect)', 'two infection models (RH i.p., ME49 cysts); the sequenced samples are not identified', 'PMID 42288483'),
    'GSE303275': ('unstated (iTgALG11)', 'unstated', 'GEO summary', 'no strain named in GEO; no paper found', 'GSE303275'),
    'GSE314937': ('unstated (iTgALG11)', 'unstated', 'GEO summary', 'no strain named in GEO; no paper found', 'GSE314937'),
}
#: Runs that must not take their study strain, by study: a regular expression on the run's title / alias /
#: attributes marking them, and the reason they stay on ME49.
SPECIAL = {
    'GSE129869': (r'confluentHFF_rep', 'uninfected host cells (title has no -RH)'),
    'PRJNA954784': (r'CRISPR sgRNA', 'sgRNA amplicon library, not a transcriptome'),
    'GSE98227': (r'.', 'sgRNA amplicon library (CRISPR screen), not a transcriptome'),
    'PRJNA785130': (r'.', 'Besnoitia besnoiti infection, not Toxoplasma'),
    'PRJNA394179': (r'.', 'BHK-21 cells transfected with GRA15, no parasite'),
}
UNINFECTED = re.compile(r'(?i)mock|uninfect|non[- ]?infect|saline|no infection|"treatment": "NI"|_NI\b|\bNI_|'
                        r'"infection": "Uninfected"|control mice|control group|non-infected')


def mentions(text: str) -> list:
    out = []
    for pattern, name, kind in LEXICON:
        for m in re.finditer(pattern, text or ''):
            out.append((m.group(0) if name == 'atypical' else name, kind))
    return out


def sample_attributes(accession: str, cache: Path) -> dict:
    """Attributes of an ENA sample, from the snapshot cache or fetched once into `cache`."""
    path = next((p for p in (ENA_CACHE / f'{accession}.xml', cache / f'{accession}.xml') if p.exists()), None)
    if path is None:
        path = cache / f'{accession}.xml'
        with urllib.request.urlopen(f'https://www.ebi.ac.uk/ena/browser/api/xml/{accession}', timeout=60) as r:
            path.write_bytes(r.read())
        time.sleep(0.3)
    root = ET.parse(path).getroot()
    out = {a.findtext('TAG'): a.findtext('VALUE') for a in root.iter('SAMPLE_ATTRIBUTE') if a.findtext('TAG')}
    title = root.find('.//SAMPLE/TITLE')
    if title is not None:
        out['_sample_title'] = title.text
    return out


def run_mentions(row: dict, attrs: dict) -> list:
    """(field, value, strain, type) for every strain the run's own parasite metadata names."""
    hits = []
    name = str(row.get('scientific_name', ''))
    for n, t in mentions(name.replace('Toxoplasma gondii', '')):
        hits.append(('scientific_name', name, n, t))
    for k, v in attrs.items():
        if HOST_KEYS.search(k) and 'parasite' not in k.lower() and 'toxo' not in k.lower():
            continue
        for n, t in mentions(str(v)):
            hits.append((f'attribute {k}', str(v)[:120], n, t))
    for f in ('sample_title', 'sample_alias'):
        for n, t in mentions(str(row.get(f, ''))):
            hits.append((f, str(row.get(f, ''))[:120], n, t))
    return hits


def decide(row: dict, attrs: dict, study_text: str) -> dict:
    """The strain, type, reference and decision of one run, with its evidence."""
    study, refs = row['study'], row['references']
    blob = json.dumps({**attrs, 'title': row.get('sample_title'), 'alias': row.get('sample_alias')}, ensure_ascii=False)
    out = dict(study=study, run_accession=row['run_accession'], scientific_name=row.get('scientific_name', ''),
               host_build=next((r for r in refs if r.startswith('ME49_')), ''))
    if study in SPECIAL and re.search(SPECIAL[study][0], blob):
        return {**out, 'strain': 'not applicable', 'strain_type': 'not applicable', 'reference': 'ME49',
                'decision': 'stay_ME49', 'reason': SPECIAL[study][1], 'evidence_source': 'sample metadata',
                'evidence': blob[:200], 'citation': study}
    if UNINFECTED.search(blob):
        return {**out, 'strain': 'none (uninfected)', 'strain_type': 'not applicable', 'reference': 'ME49',
                'decision': 'stay_ME49', 'reason': 'uninfected host sample', 'evidence_source': 'sample metadata',
                'evidence': UNINFECTED.search(blob).group(0) + ' :: ' + blob[:160], 'citation': f"{study} / {row['run_accession']}"}
    hits = run_mentions(row, attrs)
    if study == 'PRJNA642650':                         # groups "type II" / "type III": Pru / CEP (BioProject text)
        kind = re.search(r'type (III|II)', blob)
        if kind:
            hits = [('sample alias', str(row.get('sample_alias')), {'II': 'Pru', 'III': 'CEP'}[kind.group(1)], kind.group(1))]
    named = {(n, t) for _f, _v, n, t in hits}
    types = {t for _n, t in named}
    if not named and study in STUDY:
        s, t, source, quote, cite = STUDY[study]
        strain, kind, ev_source, evidence, citation = s, t, source, quote, cite
        if t == 'mixed':
            strain, kind = 'unstated within a mixed study', 'unstated'
    elif named:
        clonal = {t for t in types if t in ('I', 'II', 'III')}
        if len(clonal) > 1 and 'Pru' in {n for n, _t in named} and 'GRA 15' in blob:
            clonal = {'II'}                            # PRJNA241125: Pru with a type I GRA15 domain swap
        if len(clonal) > 1:
            kind, strain = 'mixed', '; '.join(sorted({n for n, _t in named}))
        elif clonal:
            kind = clonal.pop()
            strain = '; '.join(sorted({n for n, t in named if t == kind}))
        else:
            kind, strain = 'atypical', '; '.join(sorted({n for n, _t in named}))
        f, v, _n, _t = hits[0]
        ev_source, evidence, citation = f'run metadata ({f})', v, f"{study} / {row['run_accession']}"
        if study in STUDY:
            citation += f'; study: {STUDY[study][4]}'
    else:
        strain, kind, ev_source = 'unstated', 'unstated', 'none found'
        evidence = 'no strain in the run metadata or the study text reviewed'
        if study_text:
            evidence += f'; study text mentions: {sorted({n for n, _t in mentions(study_text)}) or "none"}'
        citation = study
    base = kind.split(' ')[0]
    reference = TYPE_REFERENCE.get(base, 'ME49')
    if reference == 'ME49':
        reason = {'II': 'type II: ME49 is its own reference', 'atypical': 'atypical strain: no own reference',
                  'mixed': 'conflicting strain mentions in one run', 'unstated': 'strain unstated'}.get(base, 'strain unstated')
        decision = 'stay_ME49'
    elif OWN_STRAIN_HOST not in refs:
        reason, decision = (f"host build {out['host_build'] or '(none)'} has no own-strain counterpart "
                            f"(own-strain builds carry human + mouse)"), 'stay_ME49'
    elif 'SOLiD' in str(row.get('instrument_model', '')):
        reason, decision = 'colour-space SOLiD reads, not quantifiable', 'stay_ME49'
    else:
        reason, decision = f'type {base}: own strain reference {reference}', 'own_strain'
    return {**out, 'strain': strain, 'strain_type': kind, 'reference': reference if decision == 'own_strain' else 'ME49',
            'own_reference_if_possible': reference, 'decision': decision, 'reason': reason,
            'evidence_source': ev_source, 'evidence': evidence, 'citation': citation}


def build(root: Path = ROOT, plan: Path = PLAN, own_plan: Path = OWN_PLAN) -> pd.DataFrame:
    rows = [json.loads(line) for line in plan.read_text().splitlines() if line.strip()]
    rows = [r for r in rows if not any(x.startswith('Pf') for x in r['references'])]
    design = pd.read_csv(DESIGN, sep='\t', usecols=['run_accession', 'attributes_json'])
    attrs = dict(zip(design.run_accession, design.attributes_json))
    cache = own_plan.parent / 'evidence' / 'ena_samples'
    cache.mkdir(parents=True, exist_ok=True)
    texts = {}
    out = []
    for r in rows:
        a = attrs.get(r['run_accession'])
        a = json.loads(a) if isinstance(a, str) else sample_attributes(r['sample_accession'], cache)
        if r['study'] not in texts:
            p = STUDY_TEXT / f"{r['study']}.json"
            t = json.loads(p.read_text()) if p.exists() else {}
            texts[r['study']] = ' '.join(str(t.get(k) or '') for k in ('title', 'summary', 'overall_design', 'bp_title', 'bp_description'))
        out.append(decide(r, a, texts[r['study']]))
    table = pd.DataFrame(out)
    cols = ['study', 'run_accession', 'strain', 'strain_type', 'reference', 'decision', 'reason', 'evidence_source',
            'evidence', 'citation', 'scientific_name', 'host_build', 'own_reference_if_possible']
    table = table[cols].fillna('')
    (root / 'catalogue').mkdir(exist_ok=True)
    table.to_csv(root / 'catalogue' / 'strain_reference.tsv', sep='\t', index=False)
    studies = summarise(table)
    studies.to_csv(root / 'catalogue' / 'strain_reference_studies.tsv', sep='\t', index=False)
    REPO_COPY.mkdir(parents=True, exist_ok=True)
    table.to_csv(REPO_COPY / 'strain_reference.tsv', sep='\t', index=False)
    studies.to_csv(REPO_COPY / 'strain_reference_studies.tsv', sep='\t', index=False)
    write_plan(rows, table, own_plan)
    return table


def summarise(table: pd.DataFrame) -> pd.DataFrame:
    out = []
    for study, g in table.groupby('study'):
        kinds = collections.Counter(g.strain_type)
        clonal = {k for k in kinds if k.split(' ')[0] in ('I', 'II', 'III')}
        out.append(dict(study=study, runs=len(g), own_strain_runs=int((g.decision == 'own_strain').sum()),
                        references=','.join(sorted(set(g.reference))),
                        types=json.dumps(dict(kinds)), mixed=len(clonal) > 1,
                        strains='; '.join(sorted(set(g.strain)))[:300]))
    return pd.DataFrame(out)


def write_plan(rows: list, table: pd.DataFrame, path: Path) -> None:
    """Own-strain plan rows, smallest studies first (fewest runs, then fewest bytes)."""
    builds = {'GT1': ['GT1', 'GT1_host'], 'VEG': ['VEG', 'VEG_host']}
    own = {(d.study, d.run_accession): d for d in table[table.decision == 'own_strain'].itertuples()}
    picked = []
    for r in rows:
        d = own.get((r['study'], r['run_accession']))
        if d is not None:
            picked.append({**r, 'references': builds[d.reference], 'strain_reference': d.reference,
                           'strain': d.strain, 'strain_type': d.strain_type, 'me49_references': r['references']})
    size = collections.Counter()
    nbytes = collections.Counter()
    for r in picked:
        size[r['study']] += 1
        nbytes[r['study']] += sum(int(b) for b in str(r.get('fastq_bytes', '')).split(';') if b.isdigit())
    picked.sort(key=lambda r: (size[r['study']], nbytes[r['study']], r['study'], r['run_accession']))
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(''.join(json.dumps(r) + '\n' for r in picked))
    tmp.replace(path)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('cmd', choices=['build'])
    p.add_argument('--root', type=Path, default=ROOT)
    p.add_argument('--plan', type=Path, default=PLAN)
    p.add_argument('--own-plan', type=Path, default=OWN_PLAN)
    a = p.parse_args(argv)
    t = build(a.root, a.plan, a.own_plan)
    print(t.groupby(['strain_type', 'decision']).size().to_string())
    print(t.groupby('decision').study.nunique().to_string())
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
