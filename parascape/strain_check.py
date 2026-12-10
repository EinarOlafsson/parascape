"""Check from the reads that a sequencing sample is what its metadata says (instruction 126, Einar 2026-12-05).

"when downloading sequencing we should have a mechanism to test if the label is correct ... this should be done
wherever possible."  Raw reads are deleted after processing (instruction 125), so the check runs on the reads
while they exist: the download/quant workers call :func:`check_reads` after quantification and before deletion,
and it writes ``<run>/strain_check.json``. Nothing is ever dropped: a mismatch is a flag, filtered on use.

Every check is an exact k-mer (k = 31) lookup of a read subsample (2 M reads by default) against small panels
built once from public genomes (``build``), stored with their sources under
``references/strain_panel/`` on the omics store. Pure python + numpy; no aligner, no new environment.

Steps of one check (each a section of strain_check.json and a column group of the results table):

* ``strain``      Toxoplasma: the closest sequenced strain and haplogroup at diagnostic SNPs. A SNP site is a
                  31-mer whose 15 + 15 flanks occur exactly once in every genome of the panel (single copy) while
                  its middle base differs between genomes; sites are restricted to well-expressed single-copy ME49
                  genes so RNA-seq covers them. Each read k-mer that equals a site's k-mer with one of the panel
                  alleles is evidence for that allele. Per strain: the share of covered sites where the sample's
                  allele differs from the strain's (distance). Call = closest strain (and every strain within
                  1 point of it), its haplogroup, or ``mixed/recombinant`` when no strain fits, or ``undetermined``
                  below 30 informative sites. P. falciparum: the same, across the sequenced Pf lines.
* ``species``     Share of species-specific k-mer hits across Plasmodium species, T. gondii and close coccidia
                  (Neospora, Hammondia): catches a run of the wrong organism.
* ``mycoplasma``  Mycoplasma / Acholeplasma reads per million (k-mers shared with host, Toxoplasma or Plasmodium
                  removed), the top species, and clean / trace / contaminated.
* ``mapping``     Mapping rates against ME49 / GT1 / VEG (and other references) from the run's own salmon and
                  kallisto outputs, when present.

The label compared with is the curated ``catalogue/strain_reference.tsv`` of instruction 123 when it has the run,
else the plan row's sample text. ``status``: match / mismatch / undetermined / unlabelled.

Runs whose reads are gone get a weaker mapping-rate call (``existing``), labelled ``source = mapping_rate``.

CLI::

    python -I parascape/strain_check.py fetch                  # download the panel genomes (NCBI / Ensembl)
    python -I parascape/strain_check.py build [--panel toxo]   # build the k-mer panels
    python -I parascape/strain_check.py reads R1.fq.gz [R2] --organism toxoplasma [--out x.json]
    python -I parascape/strain_check.py validate               # stream known runs from ENA and score the calls
    python -I parascape/strain_check.py existing               # mapping-rate calls for runs without reads
    python -I parascape/strain_check.py table                  # collect every strain_check.json -> results table
    python -I parascape/strain_check.py progress               # one watchdog line
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import urllib.request

import numpy as np

STORE = Path(os.environ.get('PARASCAPE_OMICS', '/nas_mnt/carruthers/Einar/parascape_omics'))
TOXO_STORE = Path('/nas_mnt/carruthers/Einar/parascape_omics')
PF_STORE = Path('/nas_mnt/carruthers/Einar/parascape_omics_plasmodium')
REFS = TOXO_STORE / 'references'
PANEL_DIR = Path(os.environ.get('PARASCAPE_STRAIN_PANEL', str(REFS / 'strain_panel')))
GENOMES = PANEL_DIR / 'genomes'
RESULTS = TOXO_STORE / 'catalogue' / 'strain_check.tsv'
LABELS = TOXO_STORE / 'catalogue' / 'strain_reference.tsv'
K = 31
MAX_READS = int(os.environ.get('PARASCAPE_STRAIN_CHECK_READS', '2000000'))
VERSION = '1'
NCBI = 'https://ftp.ncbi.nlm.nih.gov/genomes/all'
ENSEMBL = 'https://ftp.ensemblgenomes.ebi.ac.uk/pub/protists/release-63/fasta'

# ------------------------------------------------------------------------------------------------ sources
#: Every T. gondii genome ToxoDB lists (organism record search "Genome Info and Stats", logged in, 2026-12-05),
#: as the GenBank/RefSeq assembly ToxoDB names. Haplogroups after Su et al. 2012 (PNAS 109:5844) and Lorenzi et al.
#: 2016 (Nat Commun 7:10147); '' where we do not have a citable assignment. `type` is the clonal type a label is
#: compared with: I / II / III for the three archetypes, 'atypical' otherwise.
TOXO_STRAINS = [
    # name, assembly, haplogroup, type, local genome (None = fetched from NCBI)
    ('ME49', 'GCA_000006565.2', 'HG2', 'II', 'ME49/Toxoplasma_gondii.GCA000006565v2.dna.toplevel.fa.gz'),
    ('GT1', 'GCA_000149715.2', 'HG1', 'I', 'GT1/Toxoplasma_gondii_gt1_gca_000149715.TGGT1.dna.toplevel.fa.gz'),
    ('VEG', 'GCA_000150015.2', 'HG3', 'III', 'VEG/Toxoplasma_gondii_veg_gca_000150015.TGVEG.dna.toplevel.fa.gz'),
    ('RH-88', 'GCA_013099955.1', 'HG1', 'I', None),
    ('RH-2016', 'GCA_001593265.1', 'HG1', 'I', None),
    ('MAS', 'GCA_000224865.2', 'HG4', 'atypical', None),
    ('RUB', 'GCA_000224805.2', 'HG5', 'atypical', None),
    ('FOU', 'GCA_000224905.2', 'HG6', 'atypical', None),
    ('GAB2-2007-GAL-DOM2', 'GCA_000325525.2', 'HG6', 'atypical', None),
    ('CAST', 'GCA_000256705.2', 'HG7', 'atypical', None),
    ('p89', 'GCA_000224885.2', 'HG9', 'atypical', None),
    ('VAND', 'GCA_000224845.2', 'HG10', 'atypical', None),
    ('COUG', 'GCA_000338675.2', 'HG11', 'atypical', None),
    ('ARI', 'GCA_000250965.2', 'HG12', 'atypical', None),
    ('TgCatPRC2', 'GCA_000256725.2', 'HG13', 'atypical', None),
    ('TgCATBr9', 'GCA_000224825.2', '', 'atypical', None),
    ('TgCATBr5', 'GCA_000259835.1', '', 'atypical', None),
    ('CtCo5', 'GCA_000278365.1', '', 'atypical', None),
    ('ME49xCTG-F1-S27', 'GCA_014898695.1', 'HG2xHG3 F1', 'II/III', None),
]
#: Not obtainable as a genome: CTG has no assembly of its own in ToxoDB (only the ME49 x CTG F1 progeny S27).

#: P. falciparum lines PlasmoDB lists (same search on plasmodb.org, 2026-12-05) + the Broad lines Ensembl
#: Genomes 63 carries. 3D7 is the local reference. Origin as published with each assembly (Otto et al. 2018
#: Wellcome Open Res 3:52 for the Pf3k lines).
PF_LINES = [
    ('3D7', 'GCA_000002765.3', 'Africa (NF54 clone)', 'Pf3D7/Plasmodium_falciparum.GCA000002765v3.dna.toplevel.fa.gz'),
    ('NF54', 'GCA_009761475.1', 'Africa', None), ('7G8', 'GCA_009761555.1', 'Brazil', None),
    ('Dd2', 'GCA_900632045.1', 'Indochina', None), ('HB3', 'GCA_900631985.1', 'Honduras', None),
    ('IT', 'GCA_900632055.1', 'Brazil (IT/FCR3)', None), ('GB4', 'GCA_900632035.1', 'Ghana', None),
    ('CD01', 'GCA_900617135.1', 'DR Congo', None), ('GA01', 'GCA_900632005.1', 'Gabon', None),
    ('GN01', 'GCA_900631995.1', 'Guinea', None), ('KE01', 'GCA_900631975.1', 'Kenya', None),
    ('KH01', 'GCA_900632025.1', 'Cambodia', None), ('KH02', 'GCA_900632015.1', 'Cambodia', None),
    ('ML01', 'GCA_900632085.1', 'Mali', None), ('NF135.C10', 'GCA_009761425.1', 'Cambodia', None),
    ('NF166', 'GCA_009761515.1', 'Guinea', None), ('SD01', 'GCA_900632095.1', 'Sudan', None),
    ('SN01', 'GCA_900632075.1', 'Senegal', None), ('TG01', 'GCA_900632065.1', 'Togo', None),
    ('Santa-Lucia', 'GCA_000150455', 'El Salvador', None), ('RAJ116', 'GCA_000186025', 'India', None),
    ('IGH-CR14', 'GCA_000186055', 'India', None), ('CAMP-Malaysia', 'GCA_000521115', 'Malaysia', None),
    ('FCH-4', 'GCA_000521155', '', None), ('MaliPS096-E11', 'GCA_000521035', 'Mali', None),
    ('Palo-Alto-Uganda', 'GCA_000521095', 'Uganda', None), ('Tanzania-2000708', 'GCA_000521055', 'Tanzania', None),
    ('UGT5.1', 'GCA_000401715', '', None), ('Vietnam-Oak-Knoll-FVO', 'GCA_000521015', 'Vietnam', None),
]
#: Lab-line synonyms: a label naming the left is matched by a call of any line on the right.
PF_EQUIVALENT = {'3D7': {'3D7', 'NF54'}, 'NF54': {'3D7', 'NF54'}, 'IT': {'IT'}, 'FCR3': {'IT'}, 'IT4': {'IT'},
                 'DD2': {'Dd2'}, 'W2': {'Dd2'}, 'HB3': {'HB3'}, '7G8': {'7G8'}, 'GB4': {'GB4'}}

#: One genome per species for the species panel (PlasmoDB / ToxoDB reference assemblies; local where built).
SPECIES = [
    ('Plasmodium falciparum', 'GCA_000002765.3', 'Plasmodium/Pf3D7'),
    ('Plasmodium vivax', 'GCA_900093555.2', 'Plasmodium/PvP01'),
    ('Plasmodium knowlesi', 'GCA_000006355.3', 'Plasmodium/PkH'),
    ('Plasmodium cynomolgi', 'GCA_000321355.1', 'Plasmodium/PcyB'),
    ('Plasmodium berghei', 'GCA_900002375.2', 'Plasmodium/PbANKA'),
    ('Plasmodium yoelii', 'GCA_900002385.2', 'Plasmodium/Py17X'),
    ('Plasmodium chabaudi', 'GCA_900002335.2', 'Plasmodium/PcAS'),
    ('Plasmodium malariae', 'GCA_900090045.1', None), ('Plasmodium ovale curtisi', 'GCA_900090035.2', None),
    ('Plasmodium ovale wallikeri', 'GCA_900090025.2', None), ('Plasmodium reichenowi', 'GCA_000723685.1', None),
    ('Plasmodium gaboni', 'GCA_001602025.1', None), ('Plasmodium praefalciparum', 'GCA_900095595.1', None),
    ('Plasmodium adleri', 'GCA_900097015.1', None), ('Plasmodium billcollinsi', 'GCA_900257145.2', None),
    ('Plasmodium blacklocki', 'GCA_900097035.1', None), ('Plasmodium coatneyi', 'GCA_001680005.1', None),
    ('Plasmodium fragile', 'GCA_000956335.1', None), ('Plasmodium inui', 'GCA_000524495.1', None),
    ('Plasmodium gallinaceum', 'GCA_900005855.1', None), ('Plasmodium relictum', 'GCA_900005765.1', None),
    ('Plasmodium vinckei', 'GCA_900681995.1', None), ('Plasmodium brasilianum', 'GCA_023973825.1', None),
    ('Toxoplasma gondii', 'GCA_000006565.2', 'ME49'),
    ('Neospora caninum', 'GCA_016097395.1', None), ('Hammondia hammondi', 'GCA_000258005.2', None),
]
#: The organism keys of the quant workers -> species name.
ORGANISM_SPECIES = {'toxoplasma': 'Toxoplasma gondii', 'pf': 'Plasmodium falciparum', 'pv': 'Plasmodium vivax',
                    'pb': 'Plasmodium berghei', 'py': 'Plasmodium yoelii', 'pc': 'Plasmodium chabaudi',
                    'pk': 'Plasmodium knowlesi', 'pcy': 'Plasmodium cynomolgi'}

#: The species behind nearly all cell-culture mycoplasma contamination (RefSeq reference assemblies).
MYCOPLASMA = [('Mesomycoplasma hyorhinis', 'Mesomycoplasma_hyorhinis'), ('Metamycoplasma orale', 'Metamycoplasma_orale'),
              ('Mycoplasmopsis arginini', 'Mycoplasmopsis_arginini'),
              ('Mycoplasmopsis fermentans', 'Mycoplasmopsis_fermentans'),
              ('Metamycoplasma hominis', 'Metamycoplasma_hominis'),
              ('Metamycoplasma salivarium', 'Metamycoplasma_salivarium'), ('Acholeplasma laidlawii', 'Acholeplasma_laidlawii')]
#: Viruses looked for in every run (step 3 of instruction 126): accession lists, fetched from ENA / NCBI.
#: Apocryptovirus odysseus: the narnavirus of T. gondii RUB and COUGAR (Gupta et al. 2024 Virus Evol 10:veae040,
#: doi:10.1093/ve/veae040, PMID 38817668; BioProject PRJEB71349). Matryoshka RNA virus 1: P. vivax (Charon et al.
#: 2019 PLoS Pathog 15:e1008216, doi:10.1371/journal.ppat.1008216). Cell-culture viruses: squirrel monkey
#: retrovirus (SMRV), Epstein-Barr virus (human herpesvirus 4), bovine viral diarrhea virus 1 (serum-borne).
VIRUSES = [('Apocryptovirus odysseus', ['OZ005311', 'OZ008440', 'OZ005310', 'OZ008439']),
           ('Matryoshka RNA virus 1', ['MN698829', 'MN698826', 'OZ409366', 'OZ409368']),
           ('Squirrel monkey retrovirus', ['NC_001514']), ('Epstein-Barr virus', ['NC_007605']),
           ('Bovine viral diarrhea virus 1', ['NC_001461'])]
#: Host transcriptomes for the host-species step (Ensembl 116 cDNA; local copies where the quantifier has them).
_E116 = 'https://ftp.ensembl.org/pub/release-116/fasta'
HOSTS = [('Homo sapiens', ['ME49_host/Homo_sapiens.GRCh38.cdna.all.fa.gz']),
         ('Mus musculus', ['ME49_host/Mus_musculus.GRCm39.cdna.all.fa.gz']),
         ('Rattus norvegicus', ['ME49_rat/Rattus_norvegicus.GRCr8.cdna.all.fa.gz']),
         ('Bos taurus', ['ME49_cow/Bos_taurus.ARS-UCD2.0.cdna.all.fa.gz']),
         ('Sus scrofa', ['ME49_pig/Sus_scrofa.Sscrofa11.1.cdna.all.fa.gz']),
         ('Felis catus', ['ME49_cat/Felis_catus.F.catus_Fca126_mat1.0.cdna.all.fa.gz']),
         ('Mesocricetus auratus', ['ME49_hamster/Mesocricetus_auratus.MesAur1.0.cdna.all.fa.gz']),
         ('Chlorocebus sabaeus', [f'{_E116}/chlorocebus_sabaeus/cdna/Chlorocebus_sabaeus.ChlSab1.1.cdna.all.fa.gz']),
         ('Macaca mulatta', [f'{_E116}/macaca_mulatta/cdna/Macaca_mulatta.Mmul_10.cdna.all.fa.gz']),
         ('Gallus gallus', [f'{_E116}/gallus_gallus/cdna/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.cdna.all.fa.gz'])]
#: Host sex markers: XIST / Xist and every transcript on chrY (human GRCh38, mouse GRCm39), k-mers absent from the
#: rest of that species' transcriptome (so X-linked homologues and PAR copies do not count).
SEX_MARKERS = {'human XIST': ('Homo sapiens', r'gene_symbol:XIST\b'), 'human chrY': ('Homo sapiens', r'chromosome:GRCh38:Y:'),
               'mouse Xist': ('Mus musculus', r'gene_symbol:Xist\b'), 'mouse chrY': ('Mus musculus', r'chromosome:GRCm39:Y:')}
SEX_FASTA = {'Homo sapiens': ['ME49_host/Homo_sapiens.GRCh38.cdna.all.fa.gz', 'ME49_host/Homo_sapiens.GRCh38.ncrna.fa.gz'],
             'Mus musculus': ['ME49_host/Mus_musculus.GRCm39.cdna.all.fa.gz', 'ME49_host/Mus_musculus.GRCm39.ncrna.fa.gz']}
MIN_HOST_READS = 200
#: Mycoplasma reads per million sampled reads: >= CONTAMINATED is contaminated, >= TRACE is trace, below is clean.
MYCO_CONTAMINATED, MYCO_TRACE, MYCO_MIN_READS = 100.0, 10.0, 100_000
#: Host transcriptomes whose k-mers are removed from every panel (Ensembl 116, already on the store).
HOST_FASTA = [REFS / 'ME49_host' / 'Homo_sapiens.GRCh38.cdna.all.fa.gz',
              REFS / 'ME49_host' / 'Homo_sapiens.GRCh38.ncrna.fa.gz',
              REFS / 'ME49_host' / 'Mus_musculus.GRCm39.cdna.all.fa.gz',
              REFS / 'ME49_host' / 'Mus_musculus.GRCm39.ncrna.fa.gz']


def log(msg: str) -> None:
    """Print a message with the current time."""
    print(time.strftime('%H:%M:%S'), msg, flush=True)


def _get(url: str, timeout: int = 120) -> bytes:
    req = urllib.request.Request(url, headers={'User-Agent': 'parascape-strain-check'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def _ncbi_dir(acc: str) -> str:
    """The NCBI FTP folder of an assembly; an accession without version takes the latest version present."""
    pre, num = acc.split('_')
    num = num.split('.')[0]
    base = f'{NCBI}/{pre}/{num[0:3]}/{num[3:6]}/{num[6:9]}/'
    names = re.findall(r'href="(GC[AF]_\d+\.\d+[^"/]*)/"', _get(base).decode())
    names = [n for n in names if n.startswith(acc if '.' in acc else acc + '.')]
    if not names:
        raise FileNotFoundError(f'{acc}: no folder under {base}')
    return base + sorted(names, key=lambda n: int(n.split('_')[1].split('.')[1]))[-1] + '/'


def _download(url: str, dest: Path) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        part = dest.with_suffix(dest.suffix + '.part')
        req = urllib.request.Request(url, headers={'User-Agent': 'parascape-strain-check'})
        with urllib.request.urlopen(req, timeout=600) as r, open(part, 'wb') as fh:
            while True:
                b = r.read(1 << 20)
                if not b:
                    break
                fh.write(b)
        part.rename(dest)
    return {'url': url, 'file': str(dest), 'sha256': _sha256(dest), 'bytes': dest.stat().st_size}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def genome_path(name: str, acc: str, local: str | None, folder: str) -> Path:
    """The genome FASTA for a strain: the local copy if present, otherwise the downloaded one."""
    if local:
        p = REFS / local
        if p.is_dir():
            hits = sorted(p.glob('*.dna.toplevel.fa.gz'))
            if hits:
                return hits[0]
        return p
    return GENOMES / folder / f'{re.sub(r"[^A-Za-z0-9._-]", "_", name)}.fna.gz'


def fetch(which: list[str] | None = None) -> dict:
    """Download every panel genome not on disk; returns and writes sources.json (url, sha256 per genome).
    A genome that cannot be obtained is recorded with the reason, never silently skipped."""
    sources = _load_sources()
    jobs = []
    for name, acc, _hg, _t, local in TOXO_STRAINS:
        jobs.append(('toxo', name, acc, local))
    for name, acc, _o, local in PF_LINES:
        jobs.append(('pf', name, acc, local))
    for name, acc, local in SPECIES:
        jobs.append(('species', name, acc, local))
    for name, folder in MYCOPLASMA:
        jobs.append(('mycoplasma', name, folder, None))
    for name, accs in VIRUSES:
        jobs.append(('virus', name, ','.join(accs), None))
    for name, files in HOSTS:
        for f in files:
            if f.startswith('http'):
                jobs.append(('host', name, f, None))
    for kind, name, acc, local in jobs:
        if which and kind not in which:
            continue
        key = f'{kind}:{name}'
        if key in sources and sources[key].get('sha256'):
            continue
        try:
            if kind == 'virus':
                dest = GENOMES / kind / f'{re.sub(r"[^A-Za-z0-9._-]", "_", name)}.fa'
                if not dest.exists():
                    parts = []
                    for a in acc.split(','):
                        url = (f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={a}'
                               f'&rettype=fasta&retmode=text' if a.startswith('NC_') else
                               f'https://www.ebi.ac.uk/ena/browser/api/fasta/{a}')
                        parts.append(_get(url).decode().strip())
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_text('\n'.join(parts) + '\n')
                sources[key] = {'accessions': acc.split(','), 'file': str(dest), 'sha256': _sha256(dest),
                                'bytes': dest.stat().st_size}
                log(f'{key}: {dest.stat().st_size / 1e3:.1f} kB')
                _save_json(PANEL_DIR / 'sources.json', sources)
                continue
            if kind == 'host':
                dest = GENOMES / 'host' / acc.rsplit('/', 1)[1]
                rec = _download(acc, dest)
                sources[key] = rec
                log(f'{key}: {rec["bytes"] / 1e6:.1f} MB')
                _save_json(PANEL_DIR / 'sources.json', sources)
                continue
            if kind == 'mycoplasma':
                url = _refseq_reference(acc)
            elif local:
                p = genome_path(name, acc, local, kind)
                sources[key] = {'file': str(p), 'assembly': acc, 'sha256': _sha256(p), 'source': 'local reference'}
                continue
            else:
                d = _ncbi_dir(acc)
                url = d + d.rstrip('/').rsplit('/', 1)[1] + '_genomic.fna.gz'
            dest = GENOMES / kind / f'{re.sub(r"[^A-Za-z0-9._-]", "_", name)}.fna.gz'
            rec = _download(url, dest)
            rec['assembly'] = url.rstrip('/').rsplit('/', 1)[1].split('_genomic')[0]
            sources[key] = rec
            log(f'{key}: {rec["bytes"] / 1e6:.1f} MB')
        except Exception as e:                       # recorded, the next genome continues
            sources[key] = {'assembly': acc, 'error': str(e)[:300]}
            log(f'{key}: NOT OBTAINED ({e})')
        _save_json(PANEL_DIR / 'sources.json', sources)
    return sources


def _refseq_reference(folder: str) -> str:
    base = f'https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/{folder}/'
    for sub in ('reference', 'representative', 'latest_assembly_versions'):
        try:
            names = re.findall(r'href="(GC[AF]_[^"/]+)/"', _get(base + sub + '/').decode())
        except Exception:
            continue
        if names:
            n = names[0]
            return f'{base}{sub}/{n}/{n}_genomic.fna.gz'
    raise FileNotFoundError(f'no RefSeq assembly under {base}')


def _load_sources() -> dict:
    p = PANEL_DIR / 'sources.json'
    return json.loads(p.read_text()) if p.exists() else {}


def _save_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=1, default=_json_default))
    tmp.replace(path)


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


#: Mycoplasma species with a strain panel (every RefSeq assembly of the species; instruction 126, 2026-12-05).
MYCO_STRAIN_SPECIES = {'Mesomycoplasma hyorhinis': 'Mesomycoplasma_hyorhinis', 'Metamycoplasma orale': 'Metamycoplasma_orale'}


def _panel_name(species: str) -> str:
    return 'myco_' + species.split()[-1]


def fetch_myco_strains() -> dict:
    """Every RefSeq assembly (latest version) of the species in MYCO_STRAIN_SPECIES, with its strain name."""
    sources = _load_sources()
    for sp, folder in MYCO_STRAIN_SPECIES.items():
        base = f'https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/{folder}/'
        summ = _get(base + 'assembly_summary.txt').decode().splitlines()
        for line in summ:
            if line.startswith('#'):
                continue
            f = line.split('\t')
            acc, strain, ftp = f[0], f[8].replace('strain=', ''), f[19]
            key = f'mycostrain:{sp}:{acc}'
            if key in sources and sources[key].get('sha256'):
                continue
            name = ftp.rstrip('/').rsplit('/', 1)[1]
            try:
                rec = _download(ftp.replace('ftp://', 'https://') + f'/{name}_genomic.fna.gz',
                                GENOMES / 'mycostrain' / folder / f'{acc}.fna.gz')
                rec.update(assembly=acc, strain=strain if strain != 'na' else acc, level=f[11])
                sources[key] = rec
            except Exception as e:
                sources[key] = {'assembly': acc, 'error': str(e)[:200]}
        _save_json(PANEL_DIR / 'sources.json', sources)
        log(f'{sp}: {sum(1 for k in sources if k.startswith(f"mycostrain:{sp}:"))} assemblies')
    return sources


def build_myco_strains() -> None:
    """Build the SNP panel of each Mycoplasma species from its reference and strain assemblies."""
    src = _load_sources()
    for sp, folder in MYCO_STRAIN_SPECIES.items():
        ref = _source_file(f'mycoplasma:{sp}')
        recs = [v for k, v in src.items() if k.startswith(f'mycostrain:{sp}:') and v.get('file')]
        strains = [(f'reference {sp}', ref)] + [(f"{v['strain']} ({v['assembly']})", Path(v['file'])) for v in recs]
        cdna = {n: seq for n, seq in fasta_records(ref)}
        build_snp_panel(_panel_name(sp), strains, cdna, {
            'organism': sp, 'genes_rule': 'every position of the RefSeq reference genome (single copy in every '
            'assembly)', 'sources': {n: str(p) for n, p in strains}})


# ------------------------------------------------------------------------------------------------ k-mers
_LUT = np.full(256, 4, np.uint8)
for _i, _c in enumerate(b'ACGT'):
    _LUT[_c] = _i
    _LUT[_c + 32] = _i
MID = np.uint64(2 * (K // 2))                          # bit offset of the middle base (canonical code)
MID_MASK = np.uint64(3) << MID
KEY_MASK = ~MID_MASK
_HASH = np.uint64(0x9E3779B97F4A7C15)


def encode(seq: bytes) -> np.ndarray:
    """A/C/G/T -> 0..3, anything else (N, separators) -> 4."""
    return _LUT[np.frombuffer(seq, np.uint8)]


def kmers(codes: np.ndarray, lowcomplex: bool = False):
    """Canonical 31-mer codes of every window, and masks: valid (no N), flank_ok (the canonical strand is fixed by
    the first 15 bases, so it does not depend on the middle base) and, with `lowcomplex`, complex (no base more
    than 24 of 31 times). Codes: first base in the highest bits, so the middle base sits at bits 30-31."""
    n = len(codes)
    m = n - K + 1
    if m <= 0:
        e = np.zeros(0, np.uint64)
        return e, np.zeros(0, bool), np.zeros(0, bool), np.zeros(0, bool)
    c = (codes & 3).astype(np.uint64)
    fwd = np.zeros(m, np.uint64)
    rev = np.zeros(m, np.uint64)
    two = np.uint64(2)
    for j in range(K):
        b = c[j:j + m]
        fwd <<= two
        fwd |= b
        rev |= (b ^ np.uint64(3)) << np.uint64(2 * j)
    bad = np.concatenate([[0], np.cumsum(codes == 4, dtype=np.int64)])
    valid = (bad[K:] - bad[:m]) == 0
    flank_ok = (fwd >> np.uint64(32)) != (rev >> np.uint64(32))
    canon = np.minimum(fwd, rev)
    del fwd, rev
    cx = np.ones(m, bool)
    if lowcomplex:
        for base in range(4):
            cs = np.concatenate([[0], np.cumsum(codes == base, dtype=np.int32)])
            cx &= (cs[K:] - cs[:m]) <= 24
    return canon, valid, flank_ok, cx


def fasta_records(path):
    """(name, sequence bytes) of every record of a (gzipped) FASTA."""
    op = gzip.open if str(path).endswith('.gz') else open
    name, parts = None, []
    with op(path, 'rb') as fh:
        for line in fh:
            if line.startswith(b'>'):
                if name is not None:
                    yield name, b''.join(parts)
                name, parts = line[1:].strip().decode(errors='replace'), []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, b''.join(parts)


def fasta_chunks(paths, size: int = 4_000_000, keep=None):
    """Concatenated records (N-separated) in chunks of about `size` bases, each a code array. `keep(header)`
    selects records."""
    buf, n = [], 0
    for path in ([paths] if isinstance(paths, (str, Path)) else paths):
        for _name, seq in fasta_records(path):
            if keep is not None and not keep(_name):
                continue
            for i in range(0, len(seq), size):
                piece = seq[max(0, i - K + 1) if i else 0:i + size]
                buf.append(piece)
                n += len(piece) + 1
                if n >= size:
                    yield encode(b'N'.join(buf))
                    buf, n = [], 0
    if buf:
        yield encode(b'N'.join(buf))


def in_sorted(values: np.ndarray, table: np.ndarray) -> np.ndarray:
    """Boolean mask of which values occur in the sorted table."""
    if not len(table) or not len(values):
        return np.zeros(len(values), bool)
    i = np.searchsorted(table, values)
    i[i == len(table)] = 0
    return table[i] == values


def sampled(canon: np.ndarray, shift: int) -> np.ndarray:
    """Keep 1 / 2**shift of k-mers, chosen by hash (the same k-mers in every genome)."""
    if shift <= 0:
        return np.ones(len(canon), bool)
    with np.errstate(over='ignore'):
        h = canon * _HASH
    return (h >> np.uint64(64 - shift)) == 0


def _present_in(table: np.ndarray, paths, keep=None) -> np.ndarray:
    """Which k-mers of a sorted `table` occur anywhere in `paths` (streamed; small memory)."""
    hit = np.zeros(len(table), bool)
    for codes in fasta_chunks(paths, keep=keep):
        canon, valid, _f, _c = kmers(codes)
        canon = canon[valid]
        sel = in_sorted(canon, table)
        if sel.any():
            hit[np.searchsorted(table, canon[sel])] = True
    return hit


# ------------------------------------------------------------------------------------------------ reads
def read_chunks(paths, max_reads: int = MAX_READS, chunk: int = 50_000):
    """(codes, starts, ids) for chunks of reads from FASTQ (gz or plain) files; mates of a pair share an id.
    At most `max_reads` reads in all (split evenly over the files)."""
    paths = [p for p in paths if p]
    per = max(1, max_reads // max(1, len(paths)))
    for path in paths:
        with _open_reads(path) as fh:
            seqs, rid, i = [], 0, 0
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    seqs.append(line.rstrip())
                    if len(seqs) >= chunk:
                        yield _pack(seqs, rid)
                        rid += len(seqs)
                        seqs = []
                    if rid + len(seqs) >= per:
                        break
            if seqs:
                yield _pack(seqs, rid)


class _open_reads:
    """A FASTQ file (gz or plain), or an http/ftp URL streamed with curl (only the reads needed are fetched)."""

    def __init__(self, path):
        self.path, self.proc = str(path), None

    def __enter__(self):
        import subprocess
        if re.match(r'^(https?|ftp)://', self.path):
            self.proc = subprocess.Popen(['curl', '-sL', '--retry', '3', '--speed-limit', '1000', '--speed-time', '120', self.path], stdout=subprocess.PIPE)
            self.fh = gzip.GzipFile(fileobj=self.proc.stdout) if self.path.endswith('.gz') else self.proc.stdout
        else:
            self.fh = gzip.open(self.path, 'rb') if self.path.endswith('.gz') else open(self.path, 'rb')
        return self._lines()

    def _lines(self):
        try:
            yield from self.fh
        except (EOFError, OSError):
            return

    def __exit__(self, *exc):
        if self.proc:
            self.proc.kill()
            self.proc.wait()
        else:
            self.fh.close()
        return False


def _pack(seqs: list, first_id: int):
    lengths = np.fromiter((len(s) + 1 for s in seqs), np.int64, len(seqs))
    starts = np.concatenate([[0], np.cumsum(lengths)[:-1]])
    return encode(b'N'.join(seqs) + b'N'), starts, np.arange(first_id, first_id + len(seqs))


class Panel:
    """A loaded k-mer panel (npz)."""

    def __init__(self, path: Path):
        z = np.load(path, allow_pickle=False)
        self.path = path
        self.data = {k: z[k] for k in z.files}
        self.kmer = self.data['kmer']
        self.meta = json.loads(str(self.data['meta'])) if 'meta' in self.data else {}


_PANELS: dict = {}


def panel(name: str) -> Panel | None:
    """The named strain panel, reloaded if it was rebuilt, or None if not built yet."""
    p = PANEL_DIR / f'{name}.npz'
    if not p.exists():
        return None                                   # not built yet: looked for again on the next check
    mtime = p.stat().st_mtime
    if name not in _PANELS or _PANELS[name][0] != mtime:
        _PANELS[name] = (mtime, Panel(p))             # a rebuilt panel is reloaded by long-running workers
    return _PANELS[name][1]


def scan_reads(paths, panels: dict, max_reads: int = MAX_READS) -> dict:
    """One pass over the reads; per panel the hits as (read id, panel row) arrays; plus read counts."""
    hits = {name: ([], []) for name in panels}
    n_reads, n_bases, lengths = 0, 0, []
    ids_seen = 0
    for codes, starts, ids in read_chunks(paths, max_reads):
        n_reads += len(ids)
        n_bases += len(codes) - len(ids)
        if len(lengths) < 2000:
            lengths.extend(np.diff(np.concatenate([starts, [len(codes)]]))[:2000].tolist())
        ids_seen = max(ids_seen, int(ids[-1]) + 1)
        canon, valid, _f, _c = kmers(codes)
        pos = np.nonzero(valid)[0]
        canon = canon[pos]
        for name, pnl in panels.items():
            sel = in_sorted(canon, pnl.kmer)
            if sel.any():
                row = np.searchsorted(pnl.kmer, canon[sel])
                read = ids[np.searchsorted(starts, pos[sel], side='right') - 1]
                hits[name][0].append(read)
                hits[name][1].append(row)
    out = {name: (np.concatenate(r) if r else np.zeros(0, np.int64),
                  np.concatenate(w) if w else np.zeros(0, np.int64)) for name, (r, w) in hits.items()}
    return {'hits': out, 'reads': n_reads, 'fragments': ids_seen, 'bases': n_bases,
            'read_length': float(np.median(lengths)) - 1 if lengths else None}


# ------------------------------------------------------------------------------------------------ panel builds
#: Classic Toxoplasma typing loci that fall in transcripts (ME49 gene ids); always among the candidate genes.
TYPING_LOCI = {'TGME49_233460': 'SAG1', 'TGME49_271050': 'SAG2', 'TGME49_308020': 'SAG3',
               'TGME49_266960': 'BTUB', 'TGME49_275440': 'GRA6'}


def _expressed_toxo_genes(n_runs: int = 60, min_tpm: float = 20.0) -> dict:
    """Median TPM per ME49 gene over salmon_ME49 quantifications of up to `n_runs` runs (one per study first)."""
    import random
    runs = sorted(TOXO_STORE.glob('rnaseq/*/*/salmon_ME49/quant.sf.gz'))
    by_study = {}
    for q in runs:
        by_study.setdefault(q.parts[-4], []).append(q)
    pick = [v[0] for v in by_study.values()]
    random.Random(126).shuffle(pick)
    pick = pick[:n_runs]
    tpm = {}
    for q in pick:
        with gzip.open(q, 'rt') as fh:
            next(fh)
            for line in fh:
                f = line.split('\t')
                tpm.setdefault(f[0].split('-t')[0], []).append(float(f[3]))
    med = {g: float(np.median(v)) for g, v in tpm.items()}
    return {g: v for g, v in med.items() if v >= min_tpm}, len(pick)


def _single_copy_me49() -> set:
    """ME49 genes with exactly one syntenic GT1 and one syntenic VEG ortholog (catalogue/strain_ortholog_map_*)."""
    keep = None
    for s in ('GT1', 'VEG'):
        counts, pairs = {}, {}
        with open(TOXO_STORE / 'catalogue' / f'strain_ortholog_map_{s}.tsv') as fh:
            for row in csv.DictReader(fh, delimiter='\t'):
                if row['me49_gene'] and row['rule'] == 'syntenic':
                    counts[row['me49_gene']] = counts.get(row['me49_gene'], 0) + 1
        one = {g for g, c in counts.items() if c == 1}
        keep = one if keep is None else keep & one
    return keep


def _longest_cdna(path, genes: set | None) -> dict:
    out = {}
    for name, seq in fasta_records(path):
        m = re.search(r'gene:(\S+)', name)
        g = m.group(1) if m else name.split()[0]
        if genes is not None and g not in genes:
            continue
        if len(seq) > len(out.get(g, b'')):
            out[g] = seq
    return out


def build_snp_panel(name: str, strains: list, cdna: dict, meta: dict) -> dict:
    """Diagnostic SNP k-mers: candidate keys from `cdna` (gene -> sequence), alleles read from every genome in
    `strains` [(name, genome path)]. See the module docstring for the site definition."""
    genes = sorted(cdna)
    keys, gidx = [], []
    for gi, g in enumerate(genes):
        canon, valid, flank_ok, cx = kmers(encode(cdna[g]), lowcomplex=True)
        ok = valid & flank_ok & cx
        keys.append(canon[ok] & KEY_MASK)
        gidx.append(np.full(int(ok.sum()), gi, np.int32))
    keys, gidx = np.concatenate(keys), np.concatenate(gidx)
    u, first, cnt = np.unique(keys, return_index=True, return_counts=True)
    cand, cand_gene = u[cnt == 1], gidx[first[cnt == 1]]
    log(f'{name}: {len(cand):,} candidate keys in {len(genes):,} genes')
    alleles = np.full((len(cand), len(strains)), 4, np.uint8)       # 4 missing, 5 more than one copy
    for si, (sname, path) in enumerate(strains):
        ks, ms = [], []
        for codes in fasta_chunks(path):
            canon, valid, flank_ok, _c = kmers(codes)
            ok = valid & flank_ok
            key = canon[ok] & KEY_MASK
            sel = in_sorted(key, cand)
            ks.append(key[sel])
            ms.append(((canon[ok][sel] >> MID) & np.uint64(3)).astype(np.uint8))
        k_, m_ = np.concatenate(ks), np.concatenate(ms)
        uk, ui, uc = np.unique(k_, return_index=True, return_counts=True)
        col = np.where(uc == 1, m_[ui], 5).astype(np.uint8)
        alleles[np.searchsorted(cand, uk), si] = col
        log(f'  {sname}: {int((col < 4).sum()):,} single-copy, {int((uc > 1).sum()):,} multi-copy')
    present = (alleles < 4).sum(1)
    multi = (alleles == 5).sum(1)
    distinct = np.zeros(len(cand), np.int8)
    for a in range(4):
        distinct += (alleles == a).any(1)
    need = max(3, int(np.ceil(0.6 * len(strains))))
    site = (alleles[:, 0] < 4) & (present >= need) & (multi <= 1) & (distinct >= 2)
    s_key, s_all, s_gene = cand[site], alleles[site], cand_gene[site]
    s_all[s_all == 5] = 4
    log(f'{name}: {len(s_key):,} variable single-copy sites')
    km, ks, ka = [], [], []
    for a in range(4):
        has = (s_all == a).any(1)
        idx = np.nonzero(has)[0]
        km.append(s_key[idx] | (np.uint64(a) << MID))
        ks.append(idx.astype(np.int32))
        ka.append(np.full(len(idx), a, np.uint8))
    km, ks, ka = np.concatenate(km), np.concatenate(ks), np.concatenate(ka)
    order = np.argsort(km)
    km, ks, ka = km[order], ks[order], ka[order]
    host = _present_in(km, [p for p in HOST_FASTA if p.exists()])
    log(f'{name}: {int(host.sum()):,} allele k-mers also in host transcripts removed')
    km, ks, ka = km[~host], ks[~host], ka[~host]
    meta = {**meta, 'kind': 'snp', 'k': K, 'strains': [s for s, _ in strains], 'n_sites': int(len(s_key)),
            'n_kmers': int(len(km)), 'n_genes': len(genes), 'built': time.strftime('%Y-%m-%dT%H:%M:%S'),
            'version': VERSION}
    np.savez_compressed(PANEL_DIR / f'{name}.npz', kmer=km, site=ks, allele=ka, site_key=s_key,
                        site_alleles=s_all, site_gene=s_gene, genes=np.array(genes), meta=json.dumps(meta))
    _save_json(PANEL_DIR / f'{name}.json', meta)
    return meta


def build_containment_panel(name: str, groups: list, exclude: list, shift: int, meta: dict) -> dict:
    """Group-specific k-mers: every (or 1 / 2**shift, by hash) k-mer of each group's sequences that occurs in no
    other group and not in `exclude` (host, parasites); low-complexity k-mers removed."""
    allk, allg, sizes = [], [], {}
    for gi, (gname, paths) in enumerate(groups):
        parts = []
        keep = None
        if isinstance(paths, tuple):                          # (paths, header filter)
            paths, keep = paths
        for codes in fasta_chunks(paths, keep=keep):
            canon, valid, _f, cx = kmers(codes, lowcomplex=True)
            keep = valid & cx & sampled(canon, shift)
            parts.append(np.unique(canon[keep]))
        u = np.unique(np.concatenate(parts)) if parts else np.zeros(0, np.uint64)
        allk.append(u)
        allg.append(np.full(len(u), gi, np.int16))
        sizes[gname] = int(len(u))
        log(f'  {gname}: {len(u):,} k-mers')
    k_, g_ = np.concatenate(allk), np.concatenate(allg)
    order = np.argsort(k_, kind='stable')
    k_, g_ = k_[order], g_[order]
    u, first, cnt = np.unique(k_, return_index=True, return_counts=True)
    km, kg = u[cnt == 1], g_[first[cnt == 1]]
    log(f'{name}: {len(km):,} group-specific k-mers ({int((cnt > 1).sum()):,} shared between groups removed)')
    if exclude:
        ex = np.zeros(len(km), bool)
        for item in exclude:
            paths, keep = item if isinstance(item, tuple) else ([item], None)
            ex |= _present_in(km, paths, keep)
        km, kg = km[~ex], kg[~ex]
        log(f'{name}: {int(ex.sum()):,} k-mers shared with host/parasite references removed')
    specific = {gname: int((kg == gi).sum()) for gi, (gname, _p) in enumerate(groups)}
    meta = {**meta, 'kind': 'containment', 'k': K, 'groups': [g for g, _ in groups], 'sampling': f'1/{2 ** shift}',
            'kmers_per_group': specific, 'kmers_before_filter': sizes, 'n_kmers': int(len(km)),
            'built': time.strftime('%Y-%m-%dT%H:%M:%S'), 'version': VERSION}
    np.savez_compressed(PANEL_DIR / f'{name}.npz', kmer=km, group=kg, meta=json.dumps(meta))
    _save_json(PANEL_DIR / f'{name}.json', meta)
    return meta


def _source_file(key: str) -> Path | None:
    rec = _load_sources().get(key, {})
    p = rec.get('file')
    return Path(p) if p and Path(p).exists() else None


def build(which: list[str]) -> None:
    """Build the requested strain panels."""
    PANEL_DIR.mkdir(parents=True, exist_ok=True)
    src = _load_sources()
    if 'toxo' in which:
        expressed, n_runs = _expressed_toxo_genes()
        single = _single_copy_me49()
        genes = (set(expressed) & single) | set(TYPING_LOCI)
        cdna = _longest_cdna(REFS / 'ME49' / 'Toxoplasma_gondii.GCA000006565v2.cdna.all.fa.gz', genes)
        strains = [(n, _source_file(f'toxo:{n}')) for n, *_ in TOXO_STRAINS]
        missing = [n for n, p in strains if p is None]
        strains = [(n, p) for n, p in strains if p is not None]
        build_snp_panel('toxo_strains', strains, cdna, {
            'organism': 'Toxoplasma gondii', 'genes_rule': f'ME49 genes with median TPM >= 20 over salmon_ME49 of '
            f'{n_runs} runs (one per study) AND one syntenic GT1 + one syntenic VEG ortholog; plus typing loci',
            'typing_loci': TYPING_LOCI, 'not_obtained': missing,
            'haplogroups': {n: hg for n, _a, hg, _t, _l in TOXO_STRAINS},
            'types': {n: t for n, _a, _h, t, _l in TOXO_STRAINS},
            'sources': {n: src.get(f'toxo:{n}') for n, *_ in TOXO_STRAINS}})
    if 'pf' in which:
        cdna = _longest_cdna(REFS / 'Pf3D7' / 'Plasmodium_falciparum.GCA000002765v3.cdna.all.fa.gz', None)
        strains = [(n, _source_file(f'pf:{n}')) for n, *_ in PF_LINES]
        missing = [n for n, p in strains if p is None]
        strains = [(n, p) for n, p in strains if p is not None]
        build_snp_panel('pf_lines', strains, cdna, {
            'organism': 'Plasmodium falciparum', 'genes_rule': 'every 3D7 transcript (longest per gene); sites '
            'single copy in every line', 'not_obtained': missing,
            'origins': {n: o for n, _a, o, _l in PF_LINES}, 'sources': {n: src.get(f'pf:{n}') for n, *_ in PF_LINES}})
    if 'species' in which:
        groups = [(n, [_source_file(f'species:{n}')]) for n, _a, _l in SPECIES if _source_file(f'species:{n}')]
        build_containment_panel('species', groups, [p for p in HOST_FASTA if p.exists()], 5, {
            'what': 'one genome per apicomplexan species; k-mers specific to one species, host transcripts removed',
            'not_obtained': [n for n, _a, _l in SPECIES if not _source_file(f'species:{n}')],
            'sources': {n: src.get(f'species:{n}') for n, _a, _l in SPECIES}})
    if 'host' in which:
        groups = []
        for name, files in HOSTS:
            paths = [REFS / f if not f.startswith('http') else GENOMES / 'host' / f.rsplit('/', 1)[1] for f in files]
            paths = [p for p in paths if p.exists()]
            if paths:
                groups.append((name, paths))
        build_containment_panel('host', groups, [], 6, {
            'what': 'host transcriptomes (Ensembl 116 cDNA), 1/64 of k-mers by hash, specific to one species',
            'not_obtained': [n for n, _f in HOSTS if n not in [g for g, _p in groups]],
            'sources': {n: [str(REFS / f) if not f.startswith('http') else f for f in fs] for n, fs in HOSTS}})
    if 'host_sex' in which:
        groups, exclude = [], []
        for name, (sp, pat) in SEX_MARKERS.items():
            rx = re.compile(pat)
            groups.append((name, ([REFS / f for f in SEX_FASTA[sp]], lambda h, rx=rx: bool(rx.search(h)))))
        for sp, files in SEX_FASTA.items():
            rxs = [re.compile(p) for n, (s2, p) in SEX_MARKERS.items() if s2 == sp]
            exclude.append(([REFS / f for f in files], lambda h, rxs=rxs: not any(r.search(h) for r in rxs)))
        build_containment_panel('host_sex', groups, exclude, 0, {
            'what': 'XIST/Xist and chrY transcripts of human and mouse; k-mers absent from the rest of the species '
                    'transcriptome (X homologues and PAR copies removed)', 'markers': SEX_MARKERS})
    if 'viruses' in which:
        groups = [(n, [_source_file(f'virus:{n}')]) for n, _a in VIRUSES if _source_file(f'virus:{n}')]
        exclude = [p for p in HOST_FASTA if p.exists()] + [
            p for p in (_source_file('toxo:ME49'), _source_file('pf:3D7')) if p]
        build_containment_panel('viruses', groups, exclude, 0, {
            'what': 'virus genomes (every k-mer specific to one virus, absent from human/mouse transcripts, T. gondii '
                    'ME49 and P. falciparum 3D7)', 'accessions': dict(VIRUSES),
            'not_obtained': [n for n, _a in VIRUSES if not _source_file(f'virus:{n}')],
            'sources': {n: src.get(f'virus:{n}') for n, _a in VIRUSES}})
    if 'mycoplasma' in which:
        groups = [(n, [_source_file(f'mycoplasma:{n}')]) for n, _f in MYCOPLASMA if _source_file(f'mycoplasma:{n}')]
        exclude = [p for p in HOST_FASTA if p.exists()] + [
            p for p in (_source_file('toxo:ME49'), _source_file('pf:3D7')) if p]
        build_containment_panel('mycoplasma', groups, exclude, 0, {
            'what': 'Mycoplasma/Acholeplasma RefSeq reference genomes; every k-mer specific to one species and absent '
                    'from human/mouse transcripts, T. gondii ME49 and P. falciparum 3D7 genomes',
            'not_obtained': [n for n, _f in MYCOPLASMA if not _source_file(f'mycoplasma:{n}')],
            'sources': {n: src.get(f'mycoplasma:{n}') for n, _f in MYCOPLASMA}})


# ------------------------------------------------------------------------------------------------ calls
MIN_SITES = 30          # informative sites below which the strain is undetermined
FIT = 0.03              # a strain fits when the sample differs from it at <= 3 % of compared sites
WITHIN = 0.01           # strains within 1 point of the closest are reported with it
MIN_SPECIES_READS = 200  # species-specific reads below which the species is undetermined


def call_snp(pnl: Panel, read: np.ndarray, row: np.ndarray) -> dict:
    """Closest strain from the allele hits of one read sample (see the module docstring)."""
    d = pnl.data
    strains = pnl.meta['strains']
    site, allele = d['site'][row], d['allele'][row]
    if len(read):
        key = np.unique(read.astype(np.int64) * (len(d['site_key']) * 4) + site.astype(np.int64) * 4 + allele)
        site, allele = (key % (len(d['site_key']) * 4)) // 4, key % 4
    counts = np.zeros((len(d['site_key']), 4), np.int32)
    np.add.at(counts, (site, allele), 1)
    total = counts.sum(1)
    covered = total > 0
    top = counts.argmax(1)
    share = np.where(covered, counts.max(1) / np.maximum(total, 1), 0)
    called = covered & (share >= 0.8)
    deep = total >= 4
    second = np.sort(counts, 1)[:, -2]
    het = deep & (second >= MIXED_SITE_MINOR * total)
    minor = (second[het] / np.maximum(total[het], 1)) if het.any() else np.zeros(0)
    out = {'panel': pnl.path.name, 'sites_in_panel': int(len(total)), 'sites_covered': int(covered.sum()),
           'informative_sites': int(called.sum()), 'allele_reads': int(total.sum()),
           'two_allele_sites': int(het.sum()), 'deep_sites': int(deep.sum()),
           'two_allele_fraction': round(float(het.sum() / max(1, deep.sum())), 4),
           'minor_share_median': round(float(np.median(minor)), 4) if len(minor) else None}
    sa = d['site_alleles']
    dist = {}
    for si, s in enumerate(strains):
        comp = called & (sa[:, si] < 4)
        n = int(comp.sum())
        if n:
            dist[s] = (round(float((top[comp] != sa[comp, si]).sum() / n), 4), n)
    out['distance'] = {s: {'differs': v[0], 'sites': v[1]} for s, v in sorted(dist.items(), key=lambda x: x[1][0])}
    if out['informative_sites'] < MIN_SITES or not dist:
        out.update(call='undetermined', closest=None, reason=f'{out["informative_sites"]} informative sites '
                   f'(< {MIN_SITES})')
        return out
    ranked = sorted(dist.items(), key=lambda x: x[1][0])
    best, (bd, bn) = ranked[0]
    within = [s for s, (dd, _n) in ranked if dd <= bd + WITHIN]
    out.update(closest=best, closest_differs=bd, within=within,
               runner_up=ranked[len(within)][0] if len(ranked) > len(within) else None,
               runner_up_differs=ranked[len(within)][1][0] if len(ranked) > len(within) else None)
    # best two-strain mosaic: share of called sites carrying either strain's allele
    cand = [s for s, _ in ranked[:8]]
    idx = {s: strains.index(s) for s in cand}
    best_pair, best_cov = None, 0.0
    cs = np.nonzero(called)[0]
    for i, a in enumerate(cand):
        for b in cand[i + 1:]:
            ia, ib = idx[a], idx[b]
            ok = (sa[cs, ia] < 4) & (sa[cs, ib] < 4)
            if ok.sum() < MIN_SITES:
                continue
            t = top[cs][ok]
            cov = float(((t == sa[cs, ia][ok]) | (t == sa[cs, ib][ok])).mean())
            if cov > best_cov:
                best_pair, best_cov = (a, b), cov
    out['best_pair'] = list(best_pair) if best_pair else None
    out['best_pair_explains'] = round(best_cov, 4)
    if bd <= FIT and out['two_allele_fraction'] < 0.2:
        out['call'] = 'strain'
        out['confidence'] = 'high' if (out['runner_up_differs'] or 1) - bd >= 0.05 and bn >= 100 else 'moderate'
    elif out['two_allele_fraction'] >= 0.2:
        out['call'] = 'mixed'
        out['reason'] = f'{out["two_allele_fraction"]:.0%} of deep sites carry two alleles (mixed infection)'
    else:
        out['call'] = 'mixed'
        out['reason'] = (f'no sequenced strain fits (closest {best} differs at {bd:.1%}); recombinant/atypical' +
                         (f', best pair {best_pair[0]}+{best_pair[1]} explains {best_cov:.1%}' if best_pair else ''))
    return out


VIRUS_MIN_READS = 10


def host_step(panels: dict, scan: dict, row: dict) -> dict:
    """Host species (share of host-specific reads) and host sex (XIST vs chrY reads)."""
    out = {}
    if 'host' not in panels:
        return {'status': 'not checked', 'evidence': 'host panel not built'}
    h = call_containment(panels['host'], *scan['hits']['host'], scan['fragments'])
    reads = h.get('reads', {})
    tot = sum(reads.values())
    out['species_reads'] = reads
    if tot < MIN_HOST_READS:
        out.update(species='undetermined', species_evidence=f'{tot} host-specific reads (< {MIN_HOST_READS}); '
                   'a Plasmodium blood-stage or purified-parasite sample has almost no host mRNA')
    else:
        top, n = next(iter(reads.items()))
        out['species'] = top if n / tot >= 0.8 else 'mixed'
        out['species_share'] = round(n / tot, 4)
        out['species_evidence'] = ', '.join(f'{k} {v / tot:.0%}' for k, v in list(reads.items())[:3])
    want = (row or {}).get('host_scientific_name') or (row or {}).get('host')
    out['label'] = want or ''
    out['status'] = ('undetermined' if out['species'] in ('undetermined',) else 'unlabelled' if not want else
                     'match' if want.lower() == out['species'].lower() else 'mismatch')
    if 'host_sex' in panels:
        sx = call_containment(panels['host_sex'], *scan['hits']['host_sex'], scan['fragments'])
        r = sx.get('reads', {})
        sp = 'human' if out.get('species') == 'Homo sapiens' else 'mouse' if out.get('species') == 'Mus musculus' else None
        out['sex_reads'] = r
        if sp is None:
            out['sex'] = 'not applicable' if out.get('species') not in ('undetermined', 'mixed') else 'undetermined'
        else:
            x, y = r.get(f'{sp} {"XIST" if sp == "human" else "Xist"}', 0), r.get(f'{sp} chrY', 0)
            out['sex'] = ('male' if y >= 10 else 'female' if x >= 10 and y < 3 else 'undetermined')
            out['sex_rule'] = 'male: >= 10 chrY reads; female: >= 10 XIST reads and < 3 chrY reads (cell lines can lose Y or XIST)'
    return out


def myco_placement(pnl: Panel, read: np.ndarray, row: np.ndarray) -> dict:
    """Per species: reads, distinct 1-kb genome bins hit and reads outside rRNA (needs an annotated panel)."""
    if 'bin' not in pnl.data or not len(read):
        return {}
    g, b, f = pnl.data['group'][row], pnl.data['bin'][row], pnl.data['feature'][row]
    out = {}
    for gi, sp in enumerate(pnl.meta['groups']):
        m = g == gi
        if not m.any():
            continue
        r = read[m]
        nonr = np.unique(r[f[m] != 1])
        out[sp] = {'bins': int(len(np.unique(b[m][b[m] >= 0]))), 'reads_with_kmers': int(len(np.unique(r))),
                   'non_rrna_reads': int(len(nonr)),
                   'rrna_share': round(1 - len(nonr) / max(1, len(np.unique(r))), 3)}
    return out


VIRUS_MIN_COVERAGE = 0.05


def virus_status(vi: dict) -> dict:
    """Detected: >= 10 reads AND >= 5 % of the genome's k-mers seen; fewer is trace (index hopping from another
    library of the run's lane gives a few reads on one spot: COUGAR 1,935 reads / 52 % of Ao, CAST and GT1 of the
    same study 16-22 reads / 0.15 %)."""
    seen = vi.get('genome_kmers_seen', {})
    vi['detected'] = [v for v, n in vi.get('reads', {}).items()
                      if n >= VIRUS_MIN_READS and seen.get(v, 0) >= VIRUS_MIN_COVERAGE]
    vi['status'] = 'detected' if vi['detected'] else 'trace' if vi.get('reads') else 'not detected'
    vi['rule'] = (f'detected: >= {VIRUS_MIN_READS} reads (>= 2 virus-specific k-mers, none of another group) and '
                  f'>= {VIRUS_MIN_COVERAGE:.0%} of the genome k-mers seen')
    return vi


def _kmers_seen(pnl: Panel, row: np.ndarray) -> dict:
    """Share of each group's panel k-mers seen at least once: a genome-coverage proxy."""
    g = pnl.data['group']
    tot = np.bincount(g, minlength=len(pnl.meta['groups']))
    seen = np.bincount(g[np.unique(row)], minlength=len(tot)) if len(row) else np.zeros(len(tot), int)
    return {pnl.meta['groups'][i]: round(float(seen[i] / tot[i]), 4) for i in range(len(tot)) if seen[i]}


def call_containment(pnl: Panel, read: np.ndarray, row: np.ndarray, fragments: int) -> dict:
    """Reads per group: a read counts for a group when >= 2 of its k-mers hit that group and none another."""
    groups = pnl.meta['groups']
    g = pnl.data['group'][row].astype(np.int64)
    out = {'panel': pnl.path.name, 'fragments': int(fragments)}
    if not len(read):
        out['reads'] = {}
        return out
    key = read.astype(np.int64) * len(groups) + g
    uk, cnt = np.unique(key, return_counts=True)
    r_, g_ = uk // len(groups), uk % len(groups)
    n_groups = np.bincount(np.searchsorted(np.unique(r_), r_))
    ur = np.unique(r_)
    single = n_groups == 1
    good = single[np.searchsorted(ur, r_)] & (cnt >= 2)
    per = np.bincount(g_[good], minlength=len(groups))
    out['reads'] = {groups[i]: int(per[i]) for i in np.argsort(-per) if per[i]}
    out['ambiguous_reads'] = int((~single).sum())
    return out


# ------------------------------------------------------------------------------------------------ labels
_TOXO_LABELS = [
    ('I', r'(?<![A-Za-z])RH(?![A-Z])|(?<![A-Za-z])GT-?1(?!\d)|\bGT1\b|\bType[- ]?I\b(?!I)|\btype[- ]?1\b|\bENT\b'),
    ('II', r'(?<![A-Za-z])ME-?49|\b[Pp]ru(?:gniaud)?\b|\bPRU|\bPru[A-Zd]|\bPLK\b|\bPTG\b|\b76K\b|\b[Tt]ype[- ]?II\b(?!I)'
           r'|\btype[- ]?2\b'),
    ('III', r'\bVEG\b|\bCTG\b|\bCEP\b|\b[Tt]ype[- ]?III\b|\btype[- ]?3\b'),
    ('atypical', r'\b(?:MAS|RUB|FOU|CAST|[Pp]89|VAND|COUG|ARI|TgCatPRC2|TgCATBr\d+|TgCatBr\d+|GUY-\w+|TgCkUg\d|'
                 r'Chinese ?1|haplogroup ?1[2-6])\b'),
]
_PF_LABELS = r'\b(3D7|NF54|Dd2|DD2|HB3|7G8|IT4?|FCR3|W2|GB4|K1|D10|NF135|CS2|FCB)\b'


def _curated_labels() -> dict:
    """catalogue/strain_reference.tsv of instruction 123 (one row per run) when present."""
    if not LABELS.exists():
        return {}
    with open(LABELS) as fh:
        return {r['run_accession']: r for r in csv.DictReader(fh, delimiter='\t')}


def label_of(row: dict | None, organism: str) -> dict:
    """The metadata label: the curated table first, else the sample text of the plan row."""
    row = row or {}
    run = row.get('run_accession', '')
    cur = _curated_labels().get(run) if run else None
    if cur and cur.get('strain_type'):
        t = re.sub(r'\s*\(indirect\)', '', cur['strain_type'].replace('type ', '').replace('Type ', '')).strip()
        if t not in ('I', 'II', 'III', 'atypical'):
            t = None                                  # 'unstated' / 'not applicable': no strain to compare with
        return {'source': 'catalogue/strain_reference.tsv', 'strain': cur.get('strain', ''), 'type': t,
                'curated_type': cur['strain_type'], 'decision': cur.get('decision', '')}
    if row.get('strain_type'):
        return {'source': 'plan row', 'strain': row.get('strain', ''), 'type': row['strain_type']}
    text = ' '.join(str(row.get(k, '')) for k in ('strain', 'sample_title', 'sample_alias', 'experiment_title',
                                                  'study_title', 'sample_description') if row.get(k))
    out = {'source': 'sample text', 'text': text[:300], 'species': ORGANISM_SPECIES.get(organism)}
    if organism == 'toxoplasma':
        found = [t for t, pat in _TOXO_LABELS if re.search(pat, text)]
        out['type'] = found[0] if len(found) == 1 else None
        if len(found) > 1:
            out['note'] = f'conflicting strain words: {found}'
    elif organism == 'pf':
        m = re.findall(_PF_LABELS, text)
        out['strain'] = m[0].upper() if len(set(x.upper() for x in m)) == 1 else None
    return out


def _toxo_type(strain: str) -> str:
    return next((t for n, _a, _h, t, _l in TOXO_STRAINS if n == strain), '')


def strain_status(call: dict, label: dict, organism: str) -> tuple[str, str]:
    """Compare the strain call with the labelled strain: (status, explanation)."""
    if not call or call.get('call') == 'undetermined':
        return 'undetermined', (call or {}).get('reason', 'no strain panel')
    if organism == 'toxoplasma':
        want = (label or {}).get('type')
        if not want:
            return 'unlabelled', 'no strain in the metadata'
        if call['call'] == 'mixed':
            return ('match', 'atypical label, mixed/recombinant call') if want == 'atypical' else (
                'mismatch', f'label type {want}, data {call.get("reason")}')
        types = {_toxo_type(s) for s in call['within']}
        if want in types:
            return 'match', f'label type {want}; closest {call["closest"]} ({_toxo_type(call["closest"])})'
        return 'mismatch', f'label type {want}; data closest {call["closest"]} (type {"/".join(sorted(types))})'
    if organism == 'pf':
        want = (label or {}).get('strain')
        if not want:
            return 'unlabelled', 'no line in the metadata'
        ok = PF_EQUIVALENT.get(want.upper(), {want})
        if call['call'] == 'strain' and set(call['within']) & ok:
            return 'match', f'label {want}; closest {call["closest"]}'
        if want.upper() not in PF_EQUIVALENT:
            return 'unlabelled', f'label {want} has no sequenced genome in the panel'
        return 'mismatch', f'label {want}; data {call.get("closest")} ({call["call"]})'
    return 'undetermined', 'no strain panel for this organism'


def species_status(sp: dict, organism: str) -> tuple[str, str, str | None]:
    """Parasite species from species-specific reads: called at >= MIN_SPECIES_READS reads and >= 100 per million
    sampled (below: trace -- index hopping or k-mer noise in a host-only library), top species >= 80 %."""
    reads = sp.get('reads', {})
    tot = sum(reads.values())
    rpm = 1e6 * tot / max(1, sp.get('fragments', 0))
    sp['parasite_rpm'] = round(rpm, 1)
    want = ORGANISM_SPECIES.get(organism)
    if tot < MIN_SPECIES_READS or rpm < 100:
        return 'undetermined', f'{tot} species-specific reads ({rpm:.0f} per million; needs >= {MIN_SPECIES_READS} ' \
            f'and >= 100 per million)', None
    top, n = next(iter(reads.items()))
    share = n / tot
    sp['top'], sp['top_share'] = top, round(share, 4)
    if share < 0.8:
        why = f'mixed species: {", ".join(f"{k} {v / tot:.0%}" for k, v in list(reads.items())[:3])}'
        if want is None:
            return 'unlabelled', why, 'mixed'
        return ('mismatch' if reads.get(want, 0) / tot < 0.5 else 'match'), why, 'mixed'
    if want is None:
        return 'unlabelled', f'{top} ({share:.0%} of {tot} species-specific reads)', top
    return ('match' if top == want else 'mismatch'), f'{top} ({share:.0%} of {tot} species-specific reads)', top


#: A species counts only with reads spread over its genome: >= 20 distinct 1-kb bins, or >= 20 reads outside rRNA.
#: (Measured 2026-12-05: real infections cover 300-570 of ~800 kb bins; a second species seen only through its rRNA
#: -- e.g. M. fermentans beside a heavy M. orale infection -- hits 3 bins, 98 % rRNA.)
MYCO_MIN_BINS = 20


def myco_status(m: dict, reads: int) -> tuple[str, float, str | None]:
    """Mycoplasma status from supported reads per million: (status, reads per million, top species)."""
    sp = m.get('species_placement') or {}
    real = {k: v for k, v in m.get('reads', {}).items()
            if not sp or sp.get(k, {}).get('bins', 0) >= MYCO_MIN_BINS or sp.get(k, {}).get('non_rrna_reads', 0) >= 20}
    m['species_supported'] = list(real)
    n = sum(real.values())
    rpm = 1e6 * n / reads if reads else 0.0
    top = next(iter(real), None)
    if reads < MYCO_MIN_READS:
        return 'undetermined', round(rpm, 2), top
    return ('contaminated' if rpm >= MYCO_CONTAMINATED else 'trace' if rpm >= MYCO_TRACE else 'clean'), round(rpm, 2), top


# ------------------------------------------------------------------------------------------------ mapping rates
def mapping_rates(run_dir) -> dict:
    """Mapping rates the run's own quantifications recorded: salmon percent_mapped, kallisto p_pseudoaligned."""
    out = {}
    if not run_dir:
        return out
    for base in (Path(run_dir), Path(run_dir) / 'own_strain'):
        for d in sorted(base.glob('salmon_*')):
            mi = d / 'aux_info' / 'meta_info.json'
            if mi.exists():
                j = json.loads(mi.read_text())
                out.setdefault(d.name[7:], {})['salmon_percent_mapped'] = round(j.get('percent_mapped', 0), 3)
                out[d.name[7:]]['salmon_num_mapped'] = j.get('num_mapped')
        for d in sorted(base.glob('kallisto_*')):
            ri = d / 'run_info.json'
            if ri.exists():
                j = json.loads(ri.read_text())
                out.setdefault(d.name[9:], {})['kallisto_p_pseudoaligned'] = j.get('p_pseudoaligned')
                out[d.name[9:]]['kallisto_n_pseudoaligned'] = j.get('n_pseudoaligned')
    return out


# ------------------------------------------------------------------------------------------------ the hook
#: Instruction 126 (Einar 2026-12-08): keep the read subsample of every run so later read checks need no
#: re-download. Not saved when the store has less than this free.
SUBSAMPLE_MIN_FREE_TB = 1.0
SUBSAMPLE_NAME = 'reads_subsample_2M'


def save_subsample(fastq_paths, dest_dir, max_reads: int = MAX_READS, row: dict | None = None) -> dict:
    """Write the reads the check reads -- the first max_reads / n_files records of each FASTQ (mates stay paired
    because both files are cut at the same record count) -- as <dest>/reads_subsample_2M[_1|_2].fastq.gz plus
    reads_subsample_2M.json. Returns the json record; 'saved': False with the reason when not written."""
    import shutil
    dest_dir = Path(dest_dir)
    paths = [str(p) for p in fastq_paths if p]
    rec = {'method': 'first N records of each FASTQ the worker hands to the check (RNA: after its fastp trimming; '
                     'chromatin: as downloaded); mates cut at '
                     'the same record count so pairs stay in step', 'sampling_seed': None,
           'records_per_file': max(1, max_reads // max(1, len(paths))), 'source_files': [Path(p).name for p in paths],
           'run_read_count': (row or {}).get('read_count'), 'written': time.strftime('%Y-%m-%dT%H:%M:%S'),
           'version': VERSION}
    free_tb = shutil.disk_usage(dest_dir).free / 1e12
    rec['store_free_tb'] = round(free_tb, 2)
    if free_tb < SUBSAMPLE_MIN_FREE_TB:
        rec.update(saved=False, reason=f'store free {free_tb:.2f} TB < {SUBSAMPLE_MIN_FREE_TB} TB')
        log(f'strain_check: NOT saving the read subsample in {dest_dir}: {rec["reason"]}')
        _save_json(dest_dir / f'{SUBSAMPLE_NAME}.json', rec)
        return rec
    suffixes = [''] if len(paths) == 1 else [f'_{i + 1}' for i in range(len(paths))]
    out_files, counts = [], []
    for path, suf in zip(paths, suffixes):
        dest = dest_dir / f'{SUBSAMPLE_NAME}{suf}.fastq.gz'
        part = dest.with_name(dest.name + '.part')
        n = 0
        with _open_reads(path) as lines, gzip.open(part, 'wb', compresslevel=4) as out:
            for i, line in enumerate(lines):
                out.write(line)
                if i % 4 == 3:
                    n += 1
                    if n >= rec['records_per_file']:
                        break
        part.replace(dest)
        out_files.append(dest.name)
        counts.append(n)
    rec.update(saved=True, files=out_files, reads_per_file=counts, total_reads=sum(counts),
               sha256={f: _sha256(dest_dir / f) for f in out_files})
    _save_json(dest_dir / f'{SUBSAMPLE_NAME}.json', rec)
    return rec


def check_reads(fastq_paths, organism: str = 'toxoplasma', run_dir=None, row: dict | None = None,
                out: str | None = None, max_reads: int = MAX_READS) -> dict:
    """Every read check on a run's FASTQ while it exists; writes <run_dir>/strain_check.json (or `out`).
    Called by the quant/chromatin workers after quantification and before the reads are deleted. Never raises:
    an error is written into strain_check.json (status 'error') so the worker continues and deletes the reads."""
    try:
        dest = Path(run_dir) if run_dir else (Path(out).parent if out and Path(out).name == 'strain_check.json'
                                              else None)
        sub = None
        if dest is not None and os.environ.get('PARASCAPE_KEEP_SUBSAMPLE', '1') != '0':
            try:
                sub = save_subsample(fastq_paths, dest, max_reads, row)
                if sub.get('saved'):
                    fastq_paths = [dest / f for f in sub['files']]     # the check reads exactly what is kept
            except Exception as e:                                      # never blocks the check or the run
                sub = {'saved': False, 'reason': repr(e)[:300]}
                log(f'strain_check: read subsample not saved ({e})')
        res = _check_reads(fastq_paths, organism, run_dir, row, out, max_reads)
        if sub is not None:
            res['read_subsample'] = {k: sub.get(k) for k in ('saved', 'reason', 'files', 'total_reads',
                                                              'store_free_tb')}
            d2 = Path(out) if out else Path(run_dir) / 'strain_check.json'
            _save_json(d2, res)
        return res
    except Exception as e:                                  # recorded, never fails the run
        import traceback
        res = {'run': (row or {}).get('run_accession') or (Path(run_dir).name if run_dir else None),
               'study': (row or {}).get('study'), 'organism': organism, 'version': VERSION, 'source': 'reads',
               'checked': time.strftime('%Y-%m-%dT%H:%M:%S'), 'status': 'error', 'error': repr(e)[:500],
               'traceback': traceback.format_exc()[-2000:]}
        dest = Path(out) if out else (Path(run_dir) / 'strain_check.json' if run_dir else None)
        try:
            if dest:
                _save_json(dest, res)
        except Exception:
            pass
        return res


def _check_reads(fastq_paths, organism, run_dir, row, out, max_reads) -> dict:
    t0 = time.time()
    organism = (organism or 'toxoplasma').lower()
    names = ['species', 'mycoplasma', 'viruses', 'host', 'host_sex', 'constructs', 'mouse_strains',
             'mouse_markers', 'human_snps'] + [
        _panel_name(x) for x in MYCO_STRAIN_SPECIES] + (['pf_drug'] if organism == 'pf' else []) + (['toxo_strains'] if organism == 'toxoplasma' else
                                         ['pf_lines'] if organism == 'pf' else [])
    panels = {n: panel(n) for n in names}
    panels = {n: p for n, p in panels.items() if p is not None}
    scan = scan_reads([str(p) for p in fastq_paths], panels, max_reads)
    row = row or {}
    res = {'run': row.get('run_accession') or (Path(run_dir).name if run_dir else None),
           'study': row.get('study'), 'organism': organism, 'version': VERSION,
           'checked': time.strftime('%Y-%m-%dT%H:%M:%S'), 'source': 'reads',
           'reads_sampled': scan['reads'], 'fragments_sampled': scan['fragments'], 'bases_sampled': scan['bases'],
           'read_length_median': scan['read_length'],
           'library': {k: row.get(k) for k in ('library_strategy', 'library_selection', 'library_source',
                                               'library_layout') if row.get(k)},
           'label_row': {k: row.get(k) for k in ('library_strategy', 'library_selection', 'library_source',
                                                 'library_layout', 'instrument_model', 'read_count') if row.get(k)},
           'panels': {n: {'file': str(p.path), 'built': p.meta.get('built')} for n, p in panels.items()}}
    label = label_of(row, organism)
    res['label'] = label
    if 'species' in panels:
        sp = call_containment(panels['species'], *scan['hits']['species'], scan['fragments'])
        st, why, top = species_status(sp, organism)
        res['species'] = {**sp, 'status': st, 'evidence': why, 'called': top}
    else:
        res['species'] = {'status': 'not checked', 'evidence': 'species panel not built'}
    if 'mycoplasma' in panels:
        my = call_containment(panels['mycoplasma'], *scan['hits']['mycoplasma'], scan['fragments'])
        my['species_placement'] = myco_placement(panels['mycoplasma'], *scan['hits']['mycoplasma'])
        st, rpm, top = myco_status(my, scan['fragments'])
        if top and _panel_name(top) in panels:          # which strain of the contaminating species
            c = call_snp(panels[_panel_name(top)], *scan['hits'][_panel_name(top)])
            my['strain'] = {k: c.get(k) for k in ('call', 'closest', 'closest_differs', 'within', 'informative_sites',
                                                   'two_allele_fraction', 'runner_up_differs', 'reason')}
        res['mycoplasma'] = {**my, 'status': st, 'reads_per_million': rpm, 'top_species': top,
                             'thresholds': {'contaminated_rpm': MYCO_CONTAMINATED, 'trace_rpm': MYCO_TRACE,
                                            'min_reads': MYCO_MIN_READS},
                             'sensitivity_note': 'poly(A) selection lowers sensitivity (few mycoplasma RNAs are '
                                                 'polyadenylated); total RNA / DNA libraries are most sensitive'}
    else:
        res['mycoplasma'] = {'status': 'not checked', 'evidence': 'mycoplasma panel not built'}
    res['host'] = host_step(panels, scan, row)
    # The mouse and human panels are species-specific by construction, so their own evidence is the gate: a
    # parasite-enriched library can leave too few host reads for the species step while still carrying enough
    # reads over these exonic sites. A confident call for another host species is what makes them inapplicable.
    host_species = res['host'].get('species')
    other_host = host_species not in (None, '', 'undetermined', 'mixed')
    if 'mouse_strains' in panels and (host_species == 'Mus musculus' or not other_host):
        mc = call_snp(panels['mouse_strains'], *scan['hits']['mouse_strains'])
        res['host']['strain'] = mouse_strain_call(mc)
        if 'mouse_markers' in panels:
            mk = call_containment(panels['mouse_markers'], *scan['hits']['mouse_markers'], scan['fragments'])
            res['host']['strain']['structural_markers'] = marker_status(mk, scan['fragments'])
        if res['host']['strain'].get('call') == 'undetermined' and other_host \
                and host_species != 'Mus musculus':
            res['host']['strain'] = {'status': 'not applicable', 'evidence': f'host {host_species}; mouse panel only'}
    elif 'mouse_strains' not in panels:
        res['host']['strain'] = {'status': 'not checked', 'evidence': 'mouse strain panel not built'}
    else:
        res['host']['strain'] = {'status': 'not applicable',
                                 'evidence': f'host {host_species}; mouse panel only'}
    if 'human_snps' in panels and (host_species == 'Homo sapiens' or not other_host):
        gt = genotype_call(panels['human_snps'], *scan['hits']['human_snps'])
        gt['status'] = 'measured' if gt['sites_genotyped'] >= HUMAN_MIN_SITES else 'undetermined'
        gt['evidence'] = (f'{gt["sites_genotyped"]} of {gt["sites_in_panel"]} sites genotyped; this fingerprint '
                          f'tells whether two samples share a line or donor -- naming the line needs reference '
                          f'genotypes that are not openly available')
        res['host']['fingerprint'] = gt
        if gt['status'] == 'undetermined' and other_host and host_species != 'Homo sapiens':
            res['host']['fingerprint'] = {'status': 'not applicable',
                                          'evidence': f'host {host_species}; human panel only'}
    elif 'human_snps' not in panels:
        res['host']['fingerprint'] = {'status': 'not checked', 'evidence': 'human SNP panel not built'}
    else:
        res['host']['fingerprint'] = {'status': 'not applicable',
                                      'evidence': f'host {host_species}; human panel only'}
    if 'viruses' in panels:
        vi = call_containment(panels['viruses'], *scan['hits']['viruses'], scan['fragments'])
        vi['reads_per_million'] = {v: round(1e6 * n / max(1, scan['fragments']), 2) for v, n in vi['reads'].items()}
        vi['genome_kmers_seen'] = _kmers_seen(panels['viruses'], scan['hits']['viruses'][1])
        res['viruses'] = virus_status(vi)
    else:
        res['viruses'] = {'status': 'not checked', 'evidence': 'virus panel not built'}
    sname = 'toxo_strains' if organism == 'toxoplasma' else 'pf_lines' if organism == 'pf' else None
    if sname and sname in panels:
        c = call_snp(panels[sname], *scan['hits'][sname])
        if organism == 'toxoplasma' and c.get('closest'):
            c['haplogroup'] = panels[sname].meta.get('haplogroups', {}).get(c['closest'])
            c['type'] = _toxo_type(c['closest'])
            c['type_distance'] = {t: c['distance'].get(s, {}).get('differs') for t, s in
                                  (('I', 'GT1'), ('II', 'ME49'), ('III', 'VEG'))}
        st, why = strain_status(c, label, organism)
        res['strain'] = {**c, 'status': st, 'evidence': why}
    else:
        res['strain'] = {'status': 'not applicable', 'evidence': f'no strain panel for {organism}'}
    if 'constructs' in panels:
        cs = call_containment(panels['constructs'], *scan['hits']['constructs'], scan['fragments'])
        res['constructs'] = construct_status(cs, scan['fragments'])
    else:
        res['constructs'] = {'status': 'not checked', 'evidence': 'construct panel not built'}
    if 'pf_drug' in panels:
        dv = call_variants(panels['pf_drug'], *scan['hits']['pf_drug'])
        res['drug_alleles'] = {'calls': dv, 'mutant': [k for k, v in dv.items() if v['call'] == 'mutant'],
                               'mixed': [k for k, v in dv.items() if v['call'] == 'mixed'],
                               'covered': sum(v['call'] != 'no coverage' for v in dv.values()),
                               'rule': 'mutant >= 80 % of >= 3 reads, mixed 20-80 %, wild type < 20 %'}
    elif organism == 'pf':
        res['drug_alleles'] = {'status': 'not checked', 'evidence': 'pf_drug panel not built'}
    else:
        res['drug_alleles'] = {'status': 'not applicable'}
    res['mixed_infection'] = (mixed_infection(res['strain'], sname) if sname and sname in panels
                              else {'call': 'not applicable', 'evidence': f'no strain panel for {organism}'})
    res['library_facts'] = library_facts(run_dir, row, scan)
    res['mapping'] = mapping_rates(run_dir)
    sts = [res['species'].get('status'), res['strain'].get('status')]
    res['status'] = 'mismatch' if 'mismatch' in sts else 'match' if 'match' in sts else 'undetermined'
    res['seconds'] = round(time.time() - t0, 1)
    add_confidence(res)
    dest = Path(out) if out else (Path(run_dir) / 'strain_check.json' if run_dir else None)
    if dest:
        _save_json(dest, res)
    return res


#: Transgenes, selectable markers and tags of apicomplexan lines (instruction 126 step 2). Each is a GenBank
#: nucleotide query; up to CONSTRUCT_PER_GROUP sequences are kept per construct, because laboratories use
#: different codon-optimised variants and a 31-mer only matches the variant it came from -- the panel records
#: every accession it holds, and a construct present as another variant simply is not detected (reported as such).
CONSTRUCTS = [
    ('GFP', '"green fluorescent protein" AND synthetic construct[ORGN] AND 600:1000[SLEN]'),
    ('mCherry', 'mCherry AND 600:900[SLEN]'),
    ('mNeonGreen', 'mNeonGreen AND 600:800[SLEN]'),
    ('tdTomato', 'tdTomato AND 1300:1500[SLEN]'),
    ('NanoLuc', 'NanoLuc luciferase AND 400:700[SLEN]'),
    ('firefly luciferase', 'luciferase AND Photinus pyralis AND 1500:1800[SLEN]'),
    ('Cas9', 'Cas9 Streptococcus pyogenes AND 4000:4500[SLEN]'),
    ('TIR1', 'TIR1 Oryza sativa OR TIR1 Arabidopsis thaliana AND 1500:2000[SLEN]'),
    ('AID (IAA17)', 'IAA17 Arabidopsis thaliana AND 500:900[SLEN]'),
    ('FKBP (DD)', 'FKBP1A AND synthetic construct[ORGN] AND 300:600[SLEN]'),
    ('CAT (chloramphenicol)', 'chloramphenicol acetyltransferase Tn9 AND 600:800[SLEN]'),
    ('BSD (blasticidin)', 'blasticidin-S deaminase AND 300:500[SLEN]'),
    ('DHFR-TS (pyrimethamine)', 'dihydrofolate reductase-thymidylate synthase Toxoplasma gondii'),
    ('HXGPRT', 'hypoxanthine-xanthine-guanine phosphoribosyltransferase Toxoplasma gondii'),
    ('hDHFR', 'dihydrofolate reductase AND synthetic construct[ORGN] AND 500:700[SLEN]'),
]
CONSTRUCT_PER_GROUP = 8
#: A construct is a small sequence; a GenBank hit longer than this is a whole-genome contig that happens to carry
#: the gene (a Streptococcus contig for Cas9, a Toxoplasma assembly contig for DHFR-TS) and is left out: its
#: chromosomal k-mers are not evidence of a transgene, and they made the build run out of memory.
CONSTRUCT_MAX_LENGTH = 20_000
CONSTRUCT_MIN_READS = 5


def fetch_constructs() -> dict:
    """GenBank sequences for every construct query (nucleotide search, up to CONSTRUCT_PER_GROUP each)."""
    sources = _load_sources()
    for name, query in CONSTRUCTS:
        key = f'construct:{name}'
        if key in sources and sources[key].get('sha256'):
            continue
        try:
            time.sleep(4)                                  # NCBI E-utilities: at most a few requests a second
            ids = re.findall(r'<Id>(\d+)</Id>', _get(
                'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&retmax='
                f'{CONSTRUCT_PER_GROUP}&term=' + urllib.parse.quote(query)).decode())
            if not ids:
                sources[key] = {'query': query, 'error': 'no GenBank hit'}
                log(f'{key}: no GenBank hit')
                continue
            time.sleep(4)
            fa = _get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta'
                      '&retmode=text&id=' + ','.join(ids)).decode()
            dest = GENOMES / 'construct' / f'{re.sub(r"[^A-Za-z0-9._-]", "_", name)}.fa'
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(fa)
            accs = re.findall(r'^>(\S+)', fa, re.M)
            sources[key] = {'query': query, 'file': str(dest), 'sha256': _sha256(dest), 'accessions': accs,
                            'bytes': dest.stat().st_size}
            log(f'{key}: {len(accs)} sequences ({", ".join(accs[:4])}...)')
        except Exception as e:
            sources[key] = {'query': query, 'error': str(e)[:200]}
            log(f'{key}: NOT OBTAINED ({e})')
            time.sleep(20)
        _save_json(PANEL_DIR / 'sources.json', sources)
    return sources


def build_constructs() -> dict:
    """Construct-specific k-mers: of each construct's GenBank sequences, the k-mers absent from every other
    construct, from human/mouse transcripts and from the T. gondii and P. falciparum genomes (so the native copy
    of a marker gene -- HXGPRT, DHFR-TS -- never counts, only sequence the construct brings in)."""
    src = _load_sources()
    groups, kept_acc, skipped = [], {}, {}
    for n, _q in CONSTRUCTS:
        f = src.get(f'construct:{n}', {}).get('file')
        if not f:
            continue
        small = Path(str(f) + '.small.fa')
        keep, drop = [], []
        for name, seq in fasta_records(f):
            (keep if len(seq) <= CONSTRUCT_MAX_LENGTH else drop).append((name, seq))
        if not keep:
            skipped[n] = [name.split()[0] for name, _s in drop]
            log(f'constructs: {n} has no sequence under {CONSTRUCT_MAX_LENGTH} nt; left out')
            continue
        small.write_text(''.join(f'>{name}\n{seq.decode()}\n' for name, seq in keep))
        groups.append((n, [small]))
        kept_acc[n] = [name.split()[0] for name, _s in keep]
        if drop:
            skipped[n] = [name.split()[0] for name, _s in drop]
    log(f'constructs: {len(groups)} groups; long records left out: '
        + ', '.join(f'{k} {len(v)}' for k, v in skipped.items()))
    exclude = [p for p in HOST_FASTA if p.exists()] + [
        p for p in (_source_file('toxo:ME49'), _source_file('toxo:GT1'), _source_file('toxo:VEG'),
                    _source_file('pf:3D7')) if p]
    return build_containment_panel('constructs', groups, exclude, 0, {
        'what': 'transgenes, selectable markers and tags; k-mers specific to one construct and absent from host '
                'transcripts and the T. gondii / P. falciparum genomes',
        'variant_caveat': 'a 31-mer matches only the codon variant it came from; the panel lists the accessions it '
                          'holds, and a line carrying another variant of the same construct is not detected',
        'accessions': kept_acc, 'skipped_long_records': skipped,
        'max_record_length': CONSTRUCT_MAX_LENGTH,
        'not_obtained': [n for n, _q in CONSTRUCTS if n not in kept_acc],
        'sources': {n: src.get(f'construct:{n}') for n, _q in CONSTRUCTS}})


def construct_status(c: dict, fragments: int) -> dict:
    """Which constructs the reads carry: >= CONSTRUCT_MIN_READS reads of a construct's own k-mers."""
    reads = c.get('reads', {})
    found = {k: v for k, v in reads.items() if v >= CONSTRUCT_MIN_READS}
    c['detected'] = list(found)
    c['reads_per_million'] = {k: round(1e6 * v / max(1, fragments), 1) for k, v in reads.items()}
    c['status'] = 'detected' if found else 'none detected'
    c['rule'] = (f'detected: >= {CONSTRUCT_MIN_READS} reads carrying >= 2 construct-specific k-mers; absence is '
                 'weak evidence (another codon variant, or a construct not expressed in this condition)')
    return c


#: Human cell-line fingerprint (instruction 126). Common SNPs in well-expressed human genes, taken from the
#: 1000 Genomes high-coverage phased panel (2504 samples, GRCh38; ftp.1000genomes.ebi.ac.uk, read remotely with
#: tabix). The panel gives POSITIONS and ALLELES, not line genotypes: with it two samples can be told to be the
#: same or a different line, and a run can be matched to any other run in the corpus. Naming a line (HeLa, HFF,
#: HEK293 ...) needs reference genotypes per line, which are not openly available -- CCLE / DepMap require a
#: login and Cellosaurus publishes STR profiles, not SNPs -- so the check reports identity, not a name.
HUMAN_VCF = ('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/'
             '20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr{chrom}.filtered.'
             'SNV_INDEL_SV_phased_panel.vcf.gz')
HUMAN_GENES = ['ACTB', 'GAPDH', 'B2M', 'RPL13A', 'RPS18', 'PGK1', 'PPIA', 'EEF1A1', 'LDHA', 'VIM', 'TUBB',
               'HSPA8', 'ENO1', 'CANX', 'CALR', 'HNRNPA1', 'NCL', 'NPM1', 'PABPC1', 'RACK1', 'RAN', 'TPT1',
               'YWHAZ', 'ANXA2', 'CFL1', 'EZR', 'GNB2', 'SERBP1', 'SSB', 'UBC', 'PSMB2', 'SDHA', 'ATP5F1B',
               'MYL6', 'SLC25A3', 'COL1A1', 'FN1', 'EPCAM', 'KRT18', 'CD74']
#: Only SNPs this common are worth genotyping for identity (a rare variant is uninformative between two lines).
HUMAN_MIN_AF = 0.2
HUMAN_MIN_SITES = 40
#: Two samples are the same line when they agree at this share of the sites both cover, and different below it;
#: in between is undetermined. Thresholds measured on this corpus (2026-12-08, see the ledger of instruction 126).
SAME_LINE_AGREE = 0.9
DIFFERENT_LINE_AGREE = 0.7


def _human_gene_spans() -> dict:
    out = {}
    for name, _seq in fasta_records(REFS / 'ME49_host' / 'Homo_sapiens.GRCh38.cdna.all.fa.gz'):
        m = re.search(r'gene_symbol:(\S+)', name)
        c = re.search(r'chromosome:GRCh38:([^:]+):(\d+):(\d+)', name)
        if not m or not c or m.group(1).upper() not in HUMAN_GENES:
            continue
        g, chrom, a, b = m.group(1).upper(), c.group(1), int(c.group(2)), int(c.group(3))
        a, b = min(a, b), max(a, b)
        if g in out and out[g][0] == chrom:
            out[g] = (chrom, min(a, out[g][1]), max(b, out[g][2]))
        elif g not in out:
            out[g] = (chrom, a, b)
    return out


def fetch_human_snps() -> dict:
    """Common SNPs of the panel genes (remote tabix on the 1000 Genomes panel) and each gene span's sequence."""
    spans = _human_gene_spans()
    d = GENOMES / 'human'
    d.mkdir(parents=True, exist_ok=True)
    rec = {'vcf': HUMAN_VCF, 'release': '1000 Genomes high-coverage phased panel (2504 samples, GRCh38)',
           'min_allele_frequency': HUMAN_MIN_AF, 'genes': {}}
    for g, (chrom, a, b) in sorted(spans.items()):
        vcf, fa = d / f'{g}.vcf', d / f'{g}.fa'
        if not vcf.exists():
            url = HUMAN_VCF.format(chrom=chrom)
            out = subprocess.run([TABIX, '-h', url, f'chr{chrom}:{a}-{b}'], capture_output=True, timeout=1200)
            if out.returncode or not out.stdout:
                out = subprocess.run([TABIX, '-h', url, f'{chrom}:{a}-{b}'], capture_output=True, timeout=1200)
            if out.returncode:
                log(f'human {g}: tabix failed ({out.stderr.decode()[:120]})')
                continue
            vcf.write_bytes(out.stdout)
        if not fa.exists():
            seq = _get(f'https://rest.ensembl.org/sequence/region/human/{chrom}:{a}..{b}'
                       '?content-type=text/plain', timeout=180).decode().strip()
            fa.write_text(f'>{g} {chrom}:{a}-{b}\n{seq}\n')
            time.sleep(1)
        rec['genes'][g] = {'chromosome': chrom, 'start': a, 'end': b, 'vcf': str(vcf), 'fasta': str(fa),
                           'vcf_lines': sum(1 for ln in open(vcf) if not ln.startswith('#'))}
        log(f'human {g}: {rec["genes"][g]["vcf_lines"]} variants in {b - a + 1:,} bp')
    _save_json(PANEL_DIR / 'human_sources.json', rec)
    return rec


def build_human_panel() -> dict:
    """Reference and alternate k-mers at each common exonic SNP of the panel genes."""
    rec = json.loads((PANEL_DIR / 'human_sources.json').read_text())
    cdna = REFS / 'ME49_host' / 'Homo_sapiens.GRCh38.cdna.all.fa.gz'
    rows = []
    for g, info in rec['genes'].items():
        seq = ''.join(l.strip() for l in open(info['fasta']) if not l.startswith('>')).upper()
        for line in open(info['vcf']):
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            ref, alt = f[3], f[4].split(',')[0]
            if len(ref) != 1 or len(alt) != 1:
                continue
            af = re.search(r'(?:^|;)AF=([0-9.eE-]+)', f[7])
            if not af or not (HUMAN_MIN_AF <= float(af.group(1)) <= 1 - HUMAN_MIN_AF):
                continue
            i = int(f[1]) - info['start']
            if i < K or i + K > len(seq) or seq[i] != ref:
                continue
            rows.append({'gene': g, 'chromosome': info['chromosome'], 'pos': int(f[1]), 'ref': ref, 'alt': alt,
                         'af': float(af.group(1)), 'window': seq[i - K + 1:i + K], 'id': f[2]})
    log(f'human: {len(rows):,} common biallelic exonic-window SNPs in {len(rec["genes"])} genes')
    km, site, al = [], [], []
    for si, r in enumerate(rows):
        for allele, base in ((0, r['ref']), (1, r['alt'])):
            w = r['window'][:K - 1] + base + r['window'][K:]
            canon, valid, _f, cx = kmers(encode(w.encode()), lowcomplex=True)
            keep = valid & cx
            km.append(canon[keep]); site.append(np.full(int(keep.sum()), si, np.int32))
            al.append(np.full(int(keep.sum()), allele, np.uint8))
    km, site, al = np.concatenate(km), np.concatenate(site), np.concatenate(al)
    o = np.argsort(km)
    km, site, al = km[o], site[o], al[o]
    u, first, cnt = np.unique(km, return_index=True, return_counts=True)
    keep = np.isin(np.arange(len(km)), first[cnt == 1])
    km, site, al = km[keep], site[keep], al[keep]
    good = {int(x) for x in site[(al == 0) & _present_in(km, [cdna])]}      # exonic, single copy in the cDNA
    sel = np.array([int(x) in good for x in site])
    km, site, al = km[sel], site[sel], al[sel]
    used = sorted(good)
    remap = {s: i for i, s in enumerate(used)}
    site = np.array([remap[int(x)] for x in site], np.int32)
    meta = {'kind': 'genotype', 'k': K, 'n_sites': len(used), 'n_kmers': int(len(km)),
            'organism': 'Homo sapiens', 'release': rec['release'], 'vcf': rec['vcf'],
            'genes': sorted({rows[s]['gene'] for s in used}), 'min_allele_frequency': HUMAN_MIN_AF,
            'sites': [{k: rows[s][k] for k in ('gene', 'chromosome', 'pos', 'ref', 'alt', 'af', 'id')}
                      for s in used],
            'what': 'common exonic SNPs for a cell-line fingerprint: identity between samples, not a line name',
            'built': time.strftime('%F %T'), 'version': VERSION}
    np.savez_compressed(PANEL_DIR / 'human_snps.npz', kmer=km, site=site, allele=al, meta=json.dumps(meta))
    _save_json(PANEL_DIR / 'human_snps.json', meta)
    log(f'human_snps: {len(used):,} sites, {len(km):,} k-mers')
    return meta


def genotype_call(pnl: Panel, read: np.ndarray, row: np.ndarray) -> dict:
    """Genotype at each panel site from the reads: 0 reference, 1 heterozygous, 2 homozygous alternate."""
    n = len(pnl.meta['sites'])
    site, allele = pnl.data['site'][row], pnl.data['allele'][row]
    if len(read):
        key = np.unique(read.astype(np.int64) * (n * 2) + site.astype(np.int64) * 2 + allele)
        site, allele = (key % (n * 2)) // 2, key % 2
    counts = np.zeros((n, 2), np.int32)
    np.add.at(counts, (site, allele), 1)
    total = counts.sum(1)
    deep = total >= 4
    frac = np.where(total > 0, counts[:, 1] / np.maximum(total, 1), -1.0)
    gt = np.where(~deep, -1, np.where(frac >= 0.85, 2, np.where(frac <= 0.15, 0, 1)))
    return {'panel': pnl.path.name, 'sites_in_panel': n, 'sites_covered': int((total > 0).sum()),
            'sites_genotyped': int(deep.sum()), 'reads_on_sites': int(total.sum()),
            'heterozygous_share': round(float((gt == 1).sum() / max(1, deep.sum())), 4),
            'genotypes': ''.join('.' if g < 0 else str(int(g)) for g in gt),
            'rule': 'a site is genotyped from >= 4 reads; alternate share >= 85 % homozygous alternate, '
                    '<= 15 % homozygous reference, in between heterozygous'}


def compare_genotypes(a: str, b: str) -> dict:
    """Two genotype strings: the share of sites both genotyped where the calls agree."""
    pairs = [(x, y) for x, y in zip(a, b) if x != '.' and y != '.']
    if len(pairs) < HUMAN_MIN_SITES:
        return {'shared_sites': len(pairs), 'call': 'undetermined',
                'evidence': f'{len(pairs)} sites genotyped in both (< {HUMAN_MIN_SITES})'}
    agree = sum(1 for x, y in pairs if x == y) / len(pairs)
    call = ('same line or donor' if agree >= SAME_LINE_AGREE else
            'different line or donor' if agree <= DIFFERENT_LINE_AGREE else 'undetermined')
    return {'shared_sites': len(pairs), 'agreement': round(agree, 4), 'call': call,
            'evidence': f'{agree:.1%} of {len(pairs)} shared sites agree '
                        f'(same >= {SAME_LINE_AGREE:.0%}, different <= {DIFFERENT_LINE_AGREE:.0%})'}


#: Mouse inbred strains: genotypes from the Mouse Genomes Project (Sanger / EBI, release 2021 v8, GRCm39,
#: ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-2112-v8-SNPs_Indels) read remotely with tabix. The panel is kept
#: compact: SNPs inside well-expressed single-copy genes whose 31-mer window lies in one exon -- enforced by
#: keeping only k-mers whose reference form is present in the Ensembl mouse cDNA, so no exon table is needed.
#: C57BL/6J is the reference of that VCF and carries the reference allele everywhere by construction.
MOUSE_VCF = ('https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-2112-v8-SNPs_Indels/mgp_REL2021_snps.vcf.gz')
MOUSE_GENES = ['Actb', 'Gapdh', 'Rpl13a', 'Rps18', 'B2m', 'Hprt', 'Pgk1', 'Ppia', 'Eef1a1', 'Ldha', 'Vim', 'Cd74',
               'Lyz2', 'Sdha', 'Rplp0', 'Tuba1b', 'Hspa8', 'Eno1', 'Psmb2', 'Canx', 'Calr', 'Hnrnpa1', 'Myl6',
               'Ncl', 'Npm1', 'Pabpc1', 'Rack1', 'Ran', 'Slc25a3', 'Tpt1', 'Ywhaz', 'Anxa2', 'Cfl1', 'Ezr', 'Gnb2',
               'Atp5f1b', 'Serbp1', 'Ssb', 'Tbp', 'Ubc']
#: Known structural markers, checked as coverage rather than as a SNP: C57BL/6J lacks Nnt exons 7-11 (so a
#: B6J sample has no reads there while every other strain does), and C57BL/6N carries the Crb1 rd8 deletion.
MOUSE_MARKERS = {'Nnt exons 7-11 (absent in C57BL/6J)': ('Nnt', 'deletion'),
                 'Crb1 rd8 (C57BL/6N)': ('Crb1', 'deletion')}
TABIX = os.path.expanduser('~/anaconda3/envs/parascape-chromatin/bin/tabix')
MOUSE_MIN_SITES = 30


def _mouse_gene_spans() -> dict:
    """Gene -> (chromosome, start, end) from the Ensembl mouse cDNA headers (widest transcript span)."""
    out = {}
    for name, _seq in fasta_records(REFS / 'ME49_host' / 'Mus_musculus.GRCm39.cdna.all.fa.gz'):
        m = re.search(r'gene_symbol:(\S+)', name)
        c = re.search(r'chromosome:GRCm39:([^:]+):(\d+):(\d+)', name)
        if not m or not c or m.group(1) not in MOUSE_GENES + [g for g, _k in MOUSE_MARKERS.values()]:
            continue
        g, chrom, a, b = m.group(1), c.group(1), int(c.group(2)), int(c.group(3))
        a, b = min(a, b), max(a, b)
        if g in out:
            o = out[g]
            out[g] = (chrom, min(a, o[1]), max(b, o[2])) if o[0] == chrom else o
        else:
            out[g] = (chrom, a, b)
    return out


#: Mouse strain calls from RNA-seq sit on a noise floor: at ~850 sites called from few reads each, a true
#: C57BL/6 sample differs from C57BL/6J at about 9.5 % of sites while unrelated strains differ at 13-49 %
#: (measured 2026-12-08 on Melo et al. BMDM, SRR446922). So the read-out is the strain FAMILY -- every strain
#: within one point of the closest -- not one strain: C57BL/6J and C57BL/6NJ differ at 0.04 % of these sites and
#: cannot be told apart here. Inbred against outbred is a separate, robust signal: an inbred mouse is homozygous
#: everywhere, an outbred stock (Swiss, CD-1) or an F1 carries two alleles at many sites.
MOUSE_OUTBRED_HET = 0.15
MOUSE_FAMILY_MARGIN = 0.2          # the closest must be this much below the median strain, relatively


def mouse_strain_call(mc: dict) -> dict:
    """Strain family, and inbred vs outbred, from the mouse SNP panel."""
    dist = mc.get('distance') or {}
    n = mc.get('informative_sites') or 0
    out = {**mc, 'family': mc.get('within') or ([mc['closest']] if mc.get('closest') else []),
           'rule': f'family = every strain within 1 point of the closest; outbred when more than '
                   f'{MOUSE_OUTBRED_HET:.0%} of deep sites carry two alleles; the family is named only when the '
                   f'closest is >= {MOUSE_FAMILY_MARGIN:.0%} below the median strain'}
    if n < MOUSE_MIN_SITES or not dist:
        return {**out, 'call': 'undetermined', 'status': 'undetermined',
                'evidence': f'{n} informative sites (< {MOUSE_MIN_SITES})'}
    ds = sorted(v['differs'] for v in dist.values())
    closest, median = ds[0], ds[len(ds) // 2]
    margin = (median - closest) / median if median else 0.0
    het = mc.get('two_allele_fraction') or 0
    out.update(closest_differs=closest, median_strain_differs=round(median, 4), relative_margin=round(margin, 3),
               two_allele_fraction=het)
    if het >= MOUSE_OUTBRED_HET:
        return {**out, 'call': 'outbred or mixed', 'status': 'match',
                'evidence': f'{het:.0%} of deep sites carry two alleles: an outbred stock (Swiss, CD-1), an F1 or '
                            f'two mice mixed; closest inbred strain {mc.get("closest")} ({closest:.1%})'}
    if margin < MOUSE_FAMILY_MARGIN:
        return {**out, 'call': 'undetermined', 'status': 'undetermined',
                'evidence': f'no strain family stands out (closest {closest:.1%}, median strain {median:.1%})'}
    fam = out['family']
    return {**out, 'call': 'strain family', 'status': 'match',
            'evidence': f'homozygous ({het:.1%} two-allele sites) and closest to '
                        f'{", ".join(fam[:4])}{" ..." if len(fam) > 4 else ""} '
                        f'({closest:.1%} of {n} sites differ; median strain {median:.1%})'}


#: Structural strain markers checked as coverage, not as a SNP: C57BL/6J carries a deletion of Nnt exons 7-11,
#: so a B6J sample has essentially no reads over the deleted exons while the rest of Nnt is expressed, and every
#: other strain covers the whole gene (Freeman et al. 2006 Cell Metab; Toye et al. 2005 Diabetologia). The Crb1
#: rd8 allele of C57BL/6N is a single-base deletion, which this k-mer panel reads as a missing reference k-mer
#: rather than as coverage, so it is reported only as 'present / absent / undetermined' evidence.
NNT_DELETED_EXONS = 'Nnt exons 7-11'
MARKER_MIN_READS = 20


#: The exons C57BL/6J deletes, and the gene's own other exons as the control, taken by exon rank from Ensembl
#: (the transcript is the longest one of the gene, read with /lookup/symbol/...?expand=1).
MARKER_EXONS = {'Nnt': (NNT_DELETED_EXONS, range(7, 12))}


def build_marker_panel() -> dict:
    """k-mer groups for the exons C57BL/6J deletes (Nnt exons 7-11) and for the same gene's other exons. The exon
    coordinates come from Ensembl, and the sequence from the gene span already fetched for the strain panel, so
    the two groups are exon sequence -- not halves of a genomic span, which cannot test the deletion."""
    rec = json.loads((PANEL_DIR / 'mouse_sources.json').read_text())
    groups, used = [], {}
    for gene, (label, ranks) in MARKER_EXONS.items():
        info = rec['genes'].get(gene)
        if not info:
            continue
        span = ''.join(l.strip() for l in open(info['fasta']) if not l.startswith('>'))
        d = json.loads(_get(f'https://rest.ensembl.org/lookup/symbol/mus_musculus/{gene}'
                            '?expand=1;content-type=application/json', timeout=120).decode())
        tx = max(d['Transcript'], key=lambda x: x['end'] - x['start'])
        exons = tx['Exon']
        parts = {label: [], 'other exons': []}
        for i, e in enumerate(exons, 1):
            piece = span[e['start'] - info['start']:e['end'] - info['start'] + 1]
            if len(piece) >= K:
                parts[label if i in ranks else 'other exons'].append((f'{gene} exon {i}', piece))
        for part, items in parts.items():
            if not items:
                continue
            f = GENOMES / 'mouse' / f'{gene}_{part.split()[0].replace("/", "")}_exons.fa'
            f.write_text(''.join(f'>{n}\n{sq}\n' for n, sq in items))
            groups.append((f'{gene}: {part}', [f]))
            used[f'{gene}: {part}'] = {'exons': [n for n, _q in items], 'transcript': tx['id'],
                                       'bases': sum(len(q) for _n, q in items)}
    exclude = [p for p in HOST_FASTA if p.exists() and 'Mus' not in p.name]
    return build_containment_panel('mouse_markers', groups, exclude, 0, {
        'what': 'the exons C57BL/6J deletes (Nnt exons 7-11) against the same gene\'s other exons, as exon '
                'sequence from Ensembl; k-mers specific to one group and absent from the human transcriptome',
        'groups_detail': used,
        'markers': {'Nnt': 'C57BL/6J deletes exons 7-11 (Freeman 2006 Cell Metab; Toye 2005 Diabetologia)'},
        'not_implemented': {'Crb1 rd8': 'a single-base deletion: it needs the two allele k-mers of that position, '
                                        'not a coverage ratio, and is not in this panel'}})


def marker_status(c: dict, fragments: int) -> dict:
    """Nnt: reads over the exons C57BL/6J deletes against reads over the same gene's other exons."""
    reads = c.get('reads', {})
    out = {'reads': reads,
           'rule': f'needs >= {MARKER_MIN_READS} reads over the other exons; below 5 % of the gene\'s reads in '
                   f'exons 7-11 is evidence for the C57BL/6J deletion, above 15 % for an intact Nnt'}
    del_, rest = reads.get(f'Nnt: {NNT_DELETED_EXONS}', 0), reads.get('Nnt: other exons', 0)
    nnt = {'deleted_exon_reads': del_, 'other_exon_reads': rest}
    if rest < MARKER_MIN_READS:
        nnt.update(call='undetermined', evidence=f'{rest} reads over the other Nnt exons (< {MARKER_MIN_READS})')
    else:
        share = del_ / max(1, del_ + rest)
        nnt.update(deleted_exon_share=round(share, 3),
                   call=('deleted (C57BL/6J-like)' if share < 0.05 else
                         'present (not C57BL/6J)' if share > 0.15 else 'undetermined'),
                   evidence=f'{del_} reads over exons 7-11 against {rest} over the other exons '
                            f'({share:.1%} of Nnt reads; exons 7-11 are '
                            f'{len(list(MARKER_EXONS["Nnt"][1]))} of the transcript\'s exons)')
    out['nnt'] = nnt
    return out


def fetch_mouse_strains() -> dict:
    """Strain genotypes at the panel genes (remote tabix on the Mouse Genomes Project VCF) and the reference
    sequence of each gene span (Ensembl REST), both cached under the panel folder."""
    spans = _mouse_gene_spans()
    d = GENOMES / 'mouse'
    d.mkdir(parents=True, exist_ok=True)
    rec = {'vcf': MOUSE_VCF, 'release': 'Mouse Genomes Project REL-2112-v8 (GRCm39)', 'genes': {}}
    for g, (chrom, a, b) in sorted(spans.items()):
        vcf, fa = d / f'{g}.vcf', d / f'{g}.fa'
        if not vcf.exists():
            out = subprocess.run([TABIX, '-h', MOUSE_VCF, f'{chrom}:{a}-{b}'], capture_output=True, timeout=1200)
            if out.returncode:
                log(f'mouse {g}: tabix failed ({out.stderr.decode()[:120]})')
                continue
            vcf.write_bytes(out.stdout)
        if not fa.exists():
            seq = _get(f'https://rest.ensembl.org/sequence/region/mus_musculus/{chrom}:{a}..{b}'
                       '?content-type=text/plain', timeout=180).decode().strip()
            fa.write_text(f'>{g} {chrom}:{a}-{b}\n{seq}\n')
            time.sleep(1)
        rec['genes'][g] = {'chromosome': chrom, 'start': a, 'end': b, 'vcf': str(vcf), 'fasta': str(fa),
                           'vcf_lines': sum(1 for _ in open(vcf) if not _.startswith('#'))}
        log(f'mouse {g}: {rec["genes"][g]["vcf_lines"]} SNPs in {b - a + 1:,} bp')
    _save_json(PANEL_DIR / 'mouse_sources.json', rec)
    return rec


def build_mouse_panel() -> dict:
    """SNP k-mer panel over the mouse strains: for every biallelic SNP in the panel genes, the 31-mers spanning it
    with the reference and the alternate base; a k-mer is kept only when its reference form occurs exactly once in
    the mouse cDNA (so the window is exonic, unspliced and single copy) and never in the Toxoplasma or human
    sequence. Each strain's allele comes from its genotype column (homozygous calls only -- inbred strains)."""
    rec = json.loads((PANEL_DIR / 'mouse_sources.json').read_text())
    cdna = REFS / 'ME49_host' / 'Mus_musculus.GRCm39.cdna.all.fa.gz'
    strains, rows = None, []
    for g, info in rec['genes'].items():
        seq = ''.join(l.strip() for l in open(info['fasta']) if not l.startswith('>')).upper()
        off = info['start']
        for line in open(info['vcf']):
            if line.startswith('##'):
                continue
            f = line.rstrip('\n').split('\t')
            if line.startswith('#CHROM'):
                strains = f[9:]
                continue
            pos, ref, alt = int(f[1]), f[3], f[4].split(',')[0]
            if len(ref) != 1 or len(alt) != 1 or 'PASS' not in f[6]:
                continue
            i = pos - off
            if i < K or i + K > len(seq) or seq[i] != ref:
                continue
            gts = []
            for cell in f[9:]:
                gt = cell.split(':')[0].replace('|', '/')
                gts.append(0 if gt == '0/0' else 1 if gt == '1/1' else 4)   # 4 = not a homozygous call
            rows.append({'gene': g, 'chromosome': info['chromosome'], 'pos': pos, 'ref': ref, 'alt': alt,
                         'window': seq[i - K + 1:i + K], 'gts': gts})
    log(f'mouse: {len(rows):,} biallelic PASS SNPs in {len(rec["genes"])} genes, {len(strains or [])} strains')
    km, site, al = [], [], []
    for si, r in enumerate(rows):
        for allele, base in ((0, r['ref']), (1, r['alt'])):
            w = r['window'][:K - 1] + base + r['window'][K:]
            canon, valid, _f, cx = kmers(encode(w.encode()), lowcomplex=True)
            keep = valid & cx
            km.append(canon[keep]); site.append(np.full(int(keep.sum()), si, np.int32))
            al.append(np.full(int(keep.sum()), allele, np.uint8))
    km, site, al = np.concatenate(km), np.concatenate(site), np.concatenate(al)
    o = np.argsort(km)
    km, site, al = km[o], site[o], al[o]
    u, first, cnt = np.unique(km, return_index=True, return_counts=True)
    keep = np.isin(np.arange(len(km)), first[cnt == 1])
    km, site, al = km[keep], site[keep], al[keep]
    in_cdna = _present_in(km, [cdna])
    ref_ok = in_cdna | (al == 1)                                 # the alternate form is absent from the reference
    km, site, al = km[ref_ok], site[ref_ok], al[ref_ok]
    # a site is usable only when its reference k-mer was found in the cDNA (exonic, annotated)
    good = {int(x) for x in site[(al == 0) & _present_in(km, [cdna])]}
    keep2 = np.array([int(x) in good for x in site])
    km, site, al = km[keep2], site[keep2], al[keep2]
    used = sorted(good)
    remap = {s: i for i, s in enumerate(used)}
    site = np.array([remap[int(x)] for x in site], np.int32)
    # C57BL/6J is the VCF's reference and has no genotype column: it carries the reference allele at every site,
    # so it is added as a column of its own -- without it a B6J sample matches no listed strain and is called mixed.
    strains = ['C57BL_6J (reference)'] + list(strains)
    alleles = np.full((len(used), len(strains)), 4, np.uint8)
    for i, s in enumerate(used):
        alleles[i] = [0] + rows[s]['gts']
    meta = {'kind': 'snp', 'k': K, 'strains': strains, 'n_sites': len(used), 'n_kmers': int(len(km)),
            'organism': 'Mus musculus', 'release': rec['release'], 'vcf': rec['vcf'],
            'genes': sorted({rows[s]['gene'] for s in used}),
            'genes_rule': 'well-expressed single-copy mouse genes; only SNPs whose reference 31-mer occurs in the '
                          'Ensembl mouse cDNA (exonic, unspliced, single copy)',
            'reference_strain': 'C57BL/6J (the VCF reference: reference allele at every site by construction)',
            'markers': MOUSE_MARKERS, 'built': time.strftime('%F %T'), 'version': VERSION}
    np.savez_compressed(PANEL_DIR / 'mouse_strains.npz', kmer=km, site=site, allele=al,
                        site_key=np.array([rows[s]['pos'] for s in used], np.int64), site_alleles=alleles,
                        site_gene=np.array([MOUSE_GENES.index(rows[s]['gene']) if rows[s]['gene'] in MOUSE_GENES
                                            else -1 for s in used], np.int32),
                        genes=np.array(sorted({rows[s]['gene'] for s in used})), meta=json.dumps(meta))
    _save_json(PANEL_DIR / 'mouse_strains.json', meta)
    log(f'mouse_strains: {len(used):,} sites, {len(km):,} k-mers, {len(strains)} strains')
    return meta


# ------------------------------------------------------------------------------------------------ variant probes
#: P. falciparum drug-resistance codons (WHO / MalariaGEN Pf7 marker set): gene, codon, wild-type aa, mutant aa(s).
#: kelch13 = artemisinin partial resistance (WHO-validated markers), crt 72-76 = chloroquine, mdr1 = lumefantrine /
#: amodiaquine modulation, dhfr = pyrimethamine, dhps = sulfadoxine.
PF_DRUG_MARKERS = [
    ('kelch13', 'PF3D7_1343700', [(446, 'F', 'I'), (458, 'N', 'Y'), (476, 'M', 'I'), (493, 'Y', 'H'), (539, 'R', 'T'),
                                  (543, 'I', 'T'), (553, 'P', 'L'), (561, 'R', 'H'), (574, 'P', 'L'), (580, 'C', 'Y'),
                                  (675, 'A', 'V'), (469, 'C', 'Y'), (441, 'P', 'L'), (622, 'R', 'I')]),
    ('crt', 'PF3D7_0709000', [(72, 'C', 'S'), (74, 'M', 'I'), (75, 'N', 'E'), (76, 'K', 'T'), (220, 'A', 'S'),
                              (326, 'N', 'S'), (356, 'I', 'T'), (371, 'R', 'I')]),
    ('mdr1', 'PF3D7_0523000', [(86, 'N', 'Y'), (184, 'Y', 'F'), (1034, 'S', 'C'), (1042, 'N', 'D'), (1246, 'D', 'Y')]),
    ('dhfr', 'PF3D7_0417200', [(16, 'A', 'V'), (51, 'N', 'I'), (59, 'C', 'R'), (108, 'S', 'NT'), (164, 'I', 'L')]),
    ('dhps', 'PF3D7_0810800', [(436, 'S', 'AF'), (437, 'A', 'G'), (540, 'K', 'E'), (581, 'A', 'G'), (613, 'A', 'ST')]),
]
_CODON = {}
for _a, _b in zip([a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'],
                  'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'):
    _CODON[_a] = _b


def _translate(seq: str) -> str:
    return ''.join(_CODON.get(seq[i:i + 3], 'X') for i in range(0, len(seq) - 2, 3))


def build_variant_panel() -> dict:
    """k-mer probes for each drug-resistance codon: every 31-mer of the 3D7 transcript overlapping the codon, with the
    3D7 codon (ref) and with each codon of the mutant amino acid within two changes of it (alt). The codon frame is
    found by matching the transcript translation to the 3D7 protein; the 3D7 amino acid is checked against the
    expected wild type and recorded."""
    cdna = {g: seq.decode() for g, seq in _longest_cdna(REFS / 'Pf3D7' / 'Plasmodium_falciparum.GCA000002765v3.cdna.all.fa.gz',
                                                         {g for _n, g, _v in PF_DRUG_MARKERS}).items()}
    pep = {}
    for name, seq in fasta_records(REFS / 'Pf3D7' / 'Plasmodium_falciparum.GCA000002765v3.pep.all.fa.gz'):
        m = re.search(r'gene:(\S+)', name)
        if m and m.group(1) in cdna and len(seq) > len(pep.get(m.group(1), b'')):
            pep[m.group(1)] = seq
    km, var, al, variants = [], [], [], []
    for gname, gid, codons in PF_DRUG_MARKERS:
        t, prot = cdna[gid], pep[gid].decode().rstrip('*')
        tr0 = {f: _translate(t[f:]) for f in range(3)}
        f = next(f for f in range(3) if prot[:30] in tr0[f])
        start = f + 3 * tr0[f].index(prot[:30])
        for pos, wt, muts in codons:
            c = start + 3 * (pos - 1)
            ref_codon = t[c:c + 3]
            ref_aa = _CODON.get(ref_codon, 'X')
            vi = len(variants)
            variants.append({'gene': gname, 'id': gid, 'codon': pos, 'wild_type': wt, 'ref_3d7': ref_aa,
                             'mutant': muts, 'label': f'{gname} {wt}{pos}{muts}', 'ref_codon': ref_codon})
            near = [a + b + cc for a in 'ACGT' for b in 'ACGT' for cc in 'ACGT'
                    if sum(x != y for x, y in zip(a + b + cc, ref_codon)) <= 2]
            # allele 0 = wild-type amino acid, allele 1 = mutant; 3D7 itself carries a mutant at dhps 437 (G)
            wts = [x for x in near if _CODON[x] == wt]
            alts = [x for x in near if _CODON[x] in muts]
            for allele, codon_set in ((0, wts), (1, alts)):
                for cod in codon_set:
                    seq = t[:c] + cod + t[c + 3:]
                    lo, hi = max(0, c + 3 - K), min(len(seq) - K, c)
                    win = encode(seq[lo:hi + K].encode())
                    canon, valid, _f, _c = kmers(win)
                    km.append(canon[valid]); var.append(np.full(int(valid.sum()), vi, np.int32))
                    al.append(np.full(int(valid.sum()), allele, np.uint8))
    km, var, al = np.concatenate(km), np.concatenate(var), np.concatenate(al)
    # a k-mer in both alleles of a variant, or in two variants, says nothing: drop it
    key = np.unique(np.c_[km.view(np.int64), var, al], axis=0)
    u, inv, cnt = np.unique(key[:, 0], return_inverse=True, return_counts=True)
    keep = cnt[inv] == 1
    km, var, al = key[keep, 0].view(np.uint64), key[keep, 1].astype(np.int32), key[keep, 2].astype(np.uint8)
    o = np.argsort(km)
    meta = {'kind': 'variants', 'k': K, 'variants': variants, 'n_kmers': int(len(km)),
            'source': 'P. falciparum 3D7 cDNA + protein, Ensembl Genomes 63', 'built': time.strftime('%F %T'),
            'version': VERSION}
    np.savez_compressed(PANEL_DIR / 'pf_drug.npz', kmer=km[o], variant=var[o], allele=al[o], meta=json.dumps(meta))
    _save_json(PANEL_DIR / 'pf_drug.json', meta)
    bad = [v['label'] for v in variants if v['ref_3d7'] != v['wild_type']]
    log(f'pf_drug: {len(variants)} codons, {len(km):,} k-mers; 3D7 differs from the listed wild type at: {bad}')
    return meta


def call_variants(pnl: Panel, read: np.ndarray, row: np.ndarray) -> dict:
    """Reads carrying the reference or the mutant codon at each variant; call wild-type / mutant / mixed."""
    variants = pnl.meta['variants']
    v, a = pnl.data['variant'][row], pnl.data['allele'][row]
    out = {}
    if len(read):
        key = np.unique(np.c_[read.astype(np.int64), v, a], axis=0)
        v, a = key[:, 1], key[:, 2]
    for i, var in enumerate(variants):
        ref = int(((v == i) & (a == 0)).sum()) if len(read) else 0
        alt = int(((v == i) & (a == 1)).sum()) if len(read) else 0
        n = ref + alt
        if n < 3:
            call = 'no coverage'
        else:
            fr = alt / n
            call = 'mutant' if fr >= 0.8 else 'mixed' if fr >= 0.2 else 'wild type'
        aa = var['wild_type'] if call == 'wild type' else var['mutant'] if call == 'mutant' else ''
        out[var['label']] = {'wild_type_reads': ref, 'mutant_reads': alt, 'call': call,
                             'amino_acid': aa if call != 'mixed' else f'{var["wild_type"]}/{var["mutant"]}'}
    return out


# ------------------------------------------------------------------------------------------------ mixed infection
#: Two-allele sites are the signal of more than one parasite in a sample. A site counts only with enough reads to
#: see a minority allele, and the whole call needs enough such sites (sequencing error alone gives a small, flat
#: background; a real second strain gives many sites at a similar minority share).
MIXED_MIN_DEEP_SITES = 50
MIXED_SITE_MINOR = 0.2
MIXED_FRACTION = 0.2


def mixed_infection(call: dict, panel_name: str = '') -> dict:
    """How many parasites the sample holds, from the two-allele sites of the strain panel. Returns the share of
    deep sites with two alleles, the median minority share (how even the mixture is: ~0.5 = two equal parasites,
    0.1 = one dominant), the best-fitting pair of sequenced strains, and for P. falciparum a complexity-of-infection
    estimate (1 = single, 2+ = multiple; the minority share says how uneven)."""
    deep, two = call.get('deep_sites', 0) or 0, call.get('two_allele_sites', 0) or 0
    frac = call.get('two_allele_fraction', 0) or 0
    out = {'deep_sites': deep, 'two_allele_sites': two, 'two_allele_fraction': frac,
           'minor_allele_share_median': call.get('minor_share_median'),
           'best_pair': call.get('best_pair'), 'best_pair_explains': call.get('best_pair_explains'),
           'panel': panel_name,
           'rule': f'mixed: >= {MIXED_FRACTION:.0%} of >= {MIXED_MIN_DEEP_SITES} sites with >= '
                   f'{MIXED_SITE_MINOR:.0%} minority reads'}
    if deep < MIXED_MIN_DEEP_SITES:
        out.update(call='undetermined', n_parasites=None,
                   evidence=f'{deep} sites with enough reads (< {MIXED_MIN_DEEP_SITES})')
        return out
    if frac >= MIXED_FRACTION:
        out.update(call='mixed', n_parasites='2 or more',
                   evidence=f'{frac:.0%} of {deep} deep sites carry two alleles'
                            + (f'; {call["best_pair"][0]} + {call["best_pair"][1]} explain '
                               f'{call.get("best_pair_explains", 0):.0%} of the called sites'
                               if call.get('best_pair') else ''))
    else:
        out.update(call='single', n_parasites=1,
                   evidence=f'only {frac:.1%} of {deep} deep sites carry two alleles (sequencing-error level)')
    return out


# ------------------------------------------------------------------------------------------------ library facts
#: salmon's library-type codes: I/O/M = inward / outward / matching mates, S/U = stranded / unstranded, F/R = the
#: first read comes from the forward / reverse strand.
LIB_MIN_FRAGMENTS = 1000


def library_facts(run_dir, row: dict | None = None, scan: dict | None = None) -> dict:
    """What the data say about the library, against what the metadata say: layout (paired/single), strandedness
    (salmon's inferred library type and the strand bias behind it), read length, duplication and adapter content
    (fastp), and the parasite/host read share. Mismatch when the data contradict the submitted field."""
    row = row or {}
    out = {'metadata': {k: row.get(k) for k in ('library_layout', 'library_strategy', 'library_selection',
                                                'library_source') if row.get(k)}}
    flags = []
    if scan:
        out['read_length_median'] = scan.get('read_length')
        out['reads_sampled'] = scan.get('reads')
        out['fragments_sampled'] = scan.get('fragments')
        paired = scan.get('reads', 0) > scan.get('fragments', 0)
        out['layout_from_data'] = 'PAIRED' if paired else 'SINGLE'
        want = (row.get('library_layout') or '').upper()
        if want and want != out['layout_from_data']:
            flags.append(f'submitted as {want}, but the archive served {"one file" if not paired else "two files"} '
                         f'and the run was quantified {out["layout_from_data"].lower()}-end')
    d = Path(run_dir) if run_dir else None
    if d:
        for sub in sorted(list(d.glob('salmon_*')) + list((d / 'own_strain').glob('salmon_*'))):
            lf = sub / 'lib_format_counts.json'
            if not lf.exists():
                continue
            j = json.loads(lf.read_text())
            n = j.get('num_assigned_fragments') or 0
            if n < LIB_MIN_FRAGMENTS:
                continue
            counts = {k: v for k, v in j.items() if re.fullmatch(r'[IOM]?[SU][FR]|[IOM]U|U', k) and isinstance(v, int)}
            stranded = sum(v for k, v in counts.items() if 'S' in k)
            out['strandedness'] = {'salmon_expected_format': j.get('expected_format'),
                                   'strand_mapping_bias': round(j.get('strand_mapping_bias', 0), 4),
                                   'stranded_fragment_share': round(stranded / max(1, sum(counts.values())), 4),
                                   'compatible_fragment_ratio': j.get('compatible_fragment_ratio'),
                                   'reference': sub.name[len('salmon_'):], 'assigned_fragments': n}
            fmt = j.get('expected_format') or ''
            out['strandedness']['call'] = ('unstranded' if fmt.endswith('U') else
                                           'stranded (forward)' if fmt.endswith('SF') else
                                           'stranded (reverse)' if fmt.endswith('SR') else 'undetermined')
            break
        fp = d / 'fastp.json'
        if not fp.exists():
            fp = next(iter(sorted(d.glob('**/fastp.json'))), None)
        if fp and fp.exists():
            try:
                j = json.loads(fp.read_text())
                b, a = j['summary']['before_filtering'], j['summary']['after_filtering']
                out['trimming'] = {'reads_before': b['total_reads'], 'reads_after': a['total_reads'],
                                   'q30_rate_before': round(b.get('q30_rate', 0), 4),
                                   'read_length_before': b.get('read1_mean_length'),
                                   'duplication': (j.get('duplication') or {}).get('rate'),
                                   'adapter_trimmed_reads': (j.get('adapter_cutting') or {}).get('adapter_trimmed_reads')}
                if out['trimming']['duplication'] is not None and out['trimming']['duplication'] > 0.7:
                    flags.append(f"duplication {out['trimming']['duplication']:.0%} of reads")
            except Exception:
                pass
    strat = (row.get('library_strategy') or '').upper()
    if strat == 'RNA-SEQ' and out.get('strandedness', {}).get('call', '').startswith('stranded') is False and \
            out.get('strandedness'):
        out.setdefault('notes', []).append('unstranded RNA-seq library')
    run = (row or {}).get('run_accession') or (Path(run_dir).name if run_dir else None)
    pas = PANEL_DIR / 'paired_as_single.tsv'
    if flags and run and pas.exists():
        try:
            with open(pas) as fh:
                hit = next((r for r in csv.DictReader(fh, delimiter='\t') if r['run'] == run), None)
            if hit:
                out['paired_as_single'] = {'file_contents': hit['verdict'], 'first_names': hit['first_names'],
                                           'read_lengths': hit['read_lengths'], 'source': hit['source']}
                if hit['verdict'].startswith('interleaved'):
                    flags.append(f'the single file holds {hit["verdict"]}: quantified single-end, needs '
                                 're-quantification as paired')
        except Exception:
            pass
    out['flags'] = flags
    out['status'] = 'mismatch' if flags else ('match' if out.get('layout_from_data') or out.get('strandedness')
                                              else 'undetermined')
    out['evidence'] = '; '.join(flags) if flags else (
        f"layout {out.get('layout_from_data', '?')}, {out.get('strandedness', {}).get('call', 'strandedness unknown')}"
        f", median read {out.get('read_length_median')} nt")
    return out


# ------------------------------------------------------------------------------------------------ confidence
#: Validation calls needed before a call type gets an empirical ceiling; below it the score is evidence-only.
MIN_CALIBRATION_CALLS = 10


def _calibration() -> dict:
    p = PANEL_DIR / 'calibration.json'
    try:
        return json.loads(p.read_text()) if p.exists() else {}
    except Exception:
        return {}


def calibrate() -> dict:
    """Empirical accuracy of each call type on the validation runs (known labels): Laplace (correct + 1) /
    (calls + 2), used as the ceiling of every score of that type. Written to strain_panel/calibration.json."""
    vt = PANEL_DIR / 'validation' / 'validation.tsv'
    with open(vt) as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    def tally(col, good, bad):
        v = [r[col] for r in rows if r.get(col) in good + bad]
        k = sum(x in good for x in v)
        return {'correct': k, 'calls': len(v), 'ceiling': round((k + 1) / (len(v) + 2), 4) if v else None}
    drug = {'correct': None, 'calls': 0, 'ceiling': None}
    dv = PANEL_DIR / 'pf_drug_validation.tsv'
    if dv.exists():
        rows_d = [l.split('\t') for l in dv.read_text().splitlines()[1:] if not l.startswith('#')]
        scored = [r for r in rows_d if len(r) >= 4 and r[3] != 'no coverage']
        k = sum(r[2] == r[3] for r in scored)
        drug = {'correct': k, 'calls': len(scored),
                'ceiling': round((k + 1) / (len(scored) + 2), 4) if scored else None,
                'source': 'genotypes of sequenced lab lines read off their assemblies (pf_drug_validation.tsv)'}
    cal = {'drug_allele': drug,
           'strain_type': tally('type_verdict', ['correct'], ['wrong']),
           'strain_exact': tally('strain_verdict', ['exact'], ['other']),
           'species': tally('species_verdict', ['correct'], ['wrong']),
           'mycoplasma': tally('mycoplasma_verdict', ['correct'], ['wrong']),
           'virus': tally('virus_verdict', ['correct'], ['wrong']),
           'host': {'correct': None, 'calls': 0, 'ceiling': None},
           'sex': {'correct': None, 'calls': 0, 'ceiling': None},
           'source': str(vt), 'rule': 'ceiling = (correct + 1) / (calls + 2) when calls >= '
                                      f'{MIN_CALIBRATION_CALLS}; otherwise the evidence score alone (uncalibrated)',
           'when': time.strftime('%F %T')}
    _save_json(PANEL_DIR / 'calibration.json', cal)
    return cal


def _phi(z: float) -> float:
    import math
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def _share_at_least(k: int, n: int, q: float) -> float:
    """P(true share >= q | k of n), normal approximation to the Beta(k+1, n-k+1) posterior."""
    import math
    if n <= 0:
        return 0.0
    a, b = k + 1, n - k + 1
    m = a / (a + b)
    sd = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1)))
    return _phi((m - q) / max(sd, 1e-9))


def _cap(score: float, kind: str, cal: dict) -> tuple[float, str]:
    c = cal.get(kind, {})
    if c.get('ceiling') is not None and c.get('calls', 0) >= MIN_CALIBRATION_CALLS:
        return round(min(score, c['ceiling']), 3), (f'evidence {score:.3f}, capped at the validation accuracy '
                                                     f'{c["correct"]}/{c["calls"]} -> {c["ceiling"]}')
    return round(score, 3), 'evidence only (fewer than %d validation calls: uncalibrated)' % MIN_CALIBRATION_CALLS


def add_confidence(res: dict) -> dict:
    """A 0-1 confidence on every call of a fingerprint (strain, species, host, sex, mycoplasma, virus): an evidence
    score from the counts behind the call, capped by the call type's accuracy on the validation runs."""
    import math
    cal = _calibration()
    st = res.get('strain') or {}
    if st.get('call') == 'strain':
        n, d1 = st.get('informative_sites') or 0, max(float(st.get('closest_differs') or 0), 0.001)
        d2 = float(st.get('runner_up_differs') or 0.5)
        k = d1 * n
        llr = k * math.log(d1 / d2) + (n - k) * math.log((1 - d1) / (1 - d2)) if d2 > d1 else 0.0
        ev = 1 / (1 + math.exp(-min(llr, 50)))
        st['confidence'], st['confidence_basis'] = _cap(ev, 'strain_type', cal)
        st['confidence_exact_strain'], _b = _cap(ev, 'strain_exact', cal)
    elif st.get('call') == 'mixed':
        n, d1 = st.get('informative_sites') or 0, float(st.get('closest_differs') or 0)
        z = (d1 - FIT) / math.sqrt(FIT * (1 - FIT) / max(n, 1))
        ev = max(_phi(z), _share_at_least(st.get('two_allele_sites', 0), max(1, st.get('deep_sites', 0)), 0.2))
        st['confidence'], st['confidence_basis'] = _cap(ev, 'strain_type', cal)
    sp = res.get('species') or {}
    reads = sp.get('reads') or {}
    if sp.get('called'):
        tot = sum(reads.values())
        top = reads.get(sp['called'], max(reads.values()) if reads else 0)
        ev = _share_at_least(top, tot, 0.8) * (1 - math.exp(-tot / MIN_SPECIES_READS))
        sp['confidence'], sp['confidence_basis'] = _cap(ev, 'species', cal)
    h = res.get('host') or {}
    hr = h.get('species_reads') or {}
    if h.get('species') not in (None, '', 'undetermined', 'mixed') and hr:
        tot = sum(hr.values())
        ev = _share_at_least(hr.get(h['species'], 0), tot, 0.8) * (1 - math.exp(-tot / MIN_HOST_READS))
        h['confidence'], h['confidence_basis'] = _cap(ev, 'host', cal)
    if h.get('sex') in ('male', 'female'):
        sr = h.get('sex_reads') or {}
        sp_ = 'human' if h.get('species') == 'Homo sapiens' else 'mouse'
        y = sr.get(f'{sp_} chrY', 0)
        x = sr.get(f'{sp_} {"XIST" if sp_ == "human" else "Xist"}', 0)
        ev = (1 - math.exp(-y / 10)) if h['sex'] == 'male' else (1 - math.exp(-x / 10)) * math.exp(-y / 2)
        h['sex_confidence'], h['sex_confidence_basis'] = _cap(ev, 'sex', cal)
    my = res.get('mycoplasma') or {}
    if my.get('status') in ('contaminated', 'trace', 'clean'):
        n = sum((my.get('reads') or {}).values())
        frag = max(1, my.get('fragments') or res.get('fragments_sampled') or 1)
        if my['status'] == 'clean':
            # P(no contamination >= the threshold) given the reads seen: Poisson upper tail of the threshold count
            lam = MYCO_CONTAMINATED * frag / 1e6
            ev = 1 - math.exp(-max(0.0, lam - n) / max(1.0, math.sqrt(lam)))
        else:
            thr = (MYCO_CONTAMINATED if my['status'] == 'contaminated' else MYCO_TRACE) * frag / 1e6
            ev = _phi((n - thr) / max(1.0, math.sqrt(thr)))
            spread = (my.get('placement') or {}).get('genome_share_hit')
            if spread is None and my.get('species_placement') and my.get('top_species'):
                kb = {'Mesomycoplasma hyorhinis': 839, 'Metamycoplasma orale': 806}.get(my['top_species'], 800)
                spread = my['species_placement'].get(my['top_species'], {}).get('bins', 0) / kb
            if spread is not None:                         # reads over the genome, not a few loci
                ev *= min(1.0, spread / 0.05)
        my['confidence'], my['confidence_basis'] = _cap(ev, 'mycoplasma', cal)
    ms = my.get('strain') or {}
    if ms.get('call') == 'strain':
        n, d1 = ms.get('informative_sites') or 0, max(float(ms.get('closest_differs') or 0), 0.001)
        d2 = float(ms.get('runner_up_differs') or 0.5)
        llr = d1 * n * math.log(d1 / d2) + (n - d1 * n) * math.log((1 - d1) / (1 - d2)) if d2 > d1 else 0.0
        ms['confidence'] = round(1 / (1 + math.exp(-min(llr, 50))), 3)
        ms['confidence_basis'] = 'evidence only (no labelled mycoplasma strains): likelihood ratio closest vs runner-up'
    ms_ = (h.get('strain') or {})
    if ms_.get('call') in ('strain family', 'outbred or mixed'):
        ev = min(1.0, (ms_.get('relative_margin') or 0) / MOUSE_FAMILY_MARGIN) if ms_['call'] == 'strain family' \
            else _share_at_least(int((ms_.get('two_allele_fraction') or 0) * (ms_.get('deep_sites') or 0)),
                                 ms_.get('deep_sites') or 1, MOUSE_OUTBRED_HET)
        ms_['confidence'], ms_['confidence_basis'] = _cap(ev, 'mouse_strain', cal)
    if ms_.get('call') == 'strain':
        n, d1 = ms_.get('informative_sites') or 0, max(float(ms_.get('closest_differs') or 0), 0.001)
        d2 = float(ms_.get('runner_up_differs') or 0.5)
        llr = d1 * n * math.log(d1 / d2) + (n - d1 * n) * math.log((1 - d1) / (1 - d2)) if d2 > d1 else 0.0
        ev = 1 / (1 + math.exp(-min(llr, 50)))
        ms_['confidence'], ms_['confidence_basis'] = _cap(ev, 'mouse_strain', cal)
    mi = res.get('mixed_infection') or {}
    if mi.get('call') in ('mixed', 'single'):
        deep, two = mi.get('deep_sites') or 0, mi.get('two_allele_sites') or 0
        ev = (_share_at_least(two, deep, MIXED_FRACTION) if mi['call'] == 'mixed'
              else 1 - _share_at_least(two, deep, MIXED_FRACTION))
        mi['confidence'], mi['confidence_basis'] = _cap(ev, 'mixed_infection', cal)
    da = res.get('drug_alleles') or {}
    for label, c in (da.get('calls') or {}).items():
        n = c['wild_type_reads'] + c['mutant_reads']
        if c['call'] == 'no coverage':
            continue
        q = 0.8 if c['call'] == 'mutant' else 0.2
        k = c['mutant_reads']
        ev = _share_at_least(k, n, q) if c['call'] == 'mutant' else (
            1 - _share_at_least(k, n, q) if c['call'] == 'wild type' else
            _share_at_least(k, n, 0.2) * (1 - _share_at_least(k, n, 0.8)))
        c['confidence'], c['confidence_basis'] = _cap(ev, 'drug_allele', cal)
    vi = res.get('viruses') or {}
    if vi.get('status') in ('detected', 'trace'):
        seen = vi.get('genome_kmers_seen') or {}
        best = max(seen.values()) if seen else 0
        ev = (1 - math.exp(-best / VIRUS_MIN_COVERAGE)) if vi['status'] == 'detected' else min(0.5, best / VIRUS_MIN_COVERAGE)
        vi['confidence'], vi['confidence_basis'] = _cap(ev, 'virus', cal)
    return res


# ------------------------------------------------------------------------------------------------ mycoplasma detail
def _gff_features(species: str) -> list:
    """(contig, start, end, type, product) of rRNA / tRNA / CDS features of the species reference (RefSeq GFF)."""
    rec = _load_sources().get(f'mycoplasma:{species}', {})
    url = rec['url'].replace('_genomic.fna.gz', '_genomic.gff.gz')
    dest = GENOMES / 'mycoplasma' / (Path(rec['file']).stem.replace('.fna', '') + '.gff.gz')
    _download(url, dest)
    out = []
    with gzip.open(dest, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] not in ('CDS', 'rRNA', 'tRNA'):
                continue
            m = re.search(r'product=([^;]+)', f[8])
            out.append((f[0], int(f[3]), int(f[4]), f[2], urllib.request.unquote(m.group(1)) if m else ''))
    return out


def annotate_myco_panel() -> dict:
    """Add to every mycoplasma panel k-mer its 1-kb bin in its species reference and whether it lies in an rRNA or
    tRNA gene (RefSeq GFF), so every check can tell reads spread over a genome from an rRNA-only cross-hit."""
    pnl = Panel(PANEL_DIR / 'mycoplasma.npz')
    d = dict(pnl.data)
    groups = pnl.meta['groups']
    bin_ = np.full(len(pnl.kmer), -1, np.int32)
    feat = np.zeros(len(pnl.kmer), np.uint8)              # 0 CDS/other, 1 rRNA, 2 tRNA
    summary_ = {}
    for gi, sp in enumerate(groups):
        ref = _source_file(f'mycoplasma:{sp}')
        names, cl, pl, bl = [], [], [], []
        offset = 0
        for ci, (name, seq) in enumerate(fasta_records(ref)):
            canon, valid, _f, _c = kmers(encode(seq))
            idx = np.nonzero(valid)[0]
            cl.append(canon[idx]); pl.append(idx); bl.append((offset + idx) // 1000)
            names.append((name.split()[0], offset))
            offset += len(seq)
        codes, pos, bins = np.concatenate(cl), np.concatenate(pl), np.concatenate(bl)
        o = np.argsort(codes)
        codes, pos, bins = codes[o], pos[o], bins[o]
        sel = np.nonzero(d['group'] == gi)[0]
        ok = in_sorted(pnl.kmer[sel], codes)
        j = np.searchsorted(codes, pnl.kmer[sel][ok])
        bin_[sel[ok]] = bins[j]
        # feature flags from the GFF, on genome offsets
        offs = dict(names)
        gl = np.concatenate([pl[k] + names[k][1] for k in range(len(pl))])[o][j]
        for c, a, b, kind, _p in _gff_features(sp):
            if kind == 'CDS' or c not in offs:
                continue
            inside = (gl >= offs[c] + a - 1) & (gl <= offs[c] + b)
            feat[sel[ok][inside]] = 1 if kind == 'rRNA' else 2
        summary_[sp] = {'kmers': int(len(sel)), 'placed': int(ok.sum()), 'rRNA': int((feat[sel] == 1).sum()),
                        'genome_kb': round(offset / 1000, 1)}
        log(f'{sp}: {summary_[sp]}')
    meta = {**pnl.meta, 'annotated': summary_, 'annotation': 'bin = 1-kb bin of the k-mer in its species reference; '
            'feature 1 = rRNA, 2 = tRNA (RefSeq GFF)'}
    d.update(bin=bin_, feature=feat, meta=json.dumps(meta))
    tmp = PANEL_DIR / 'mycoplasma.tmp.npz'
    np.savez_compressed(tmp, **d)
    tmp.replace(PANEL_DIR / 'mycoplasma.npz')
    _save_json(PANEL_DIR / 'mycoplasma.json', meta)
    return summary_


def myco_detail(fastq_paths, max_reads: int = MAX_READS) -> dict:
    """Where the mycoplasma reads of a run fall: per species the reads, the 1-kb genome bins hit, the share in
    rRNA / tRNA / CDS and the CDS hit, so a real infection (reads over the whole genome, many genes) can be told from
    an artefact (a few loci, e.g. one conserved rRNA k-mer or a contaminating plasmid)."""
    pnl = panel('mycoplasma')
    strain_panels = {sp: panel(_panel_name(sp)) for sp in MYCO_STRAIN_SPECIES}
    strain_panels = {sp: p for sp, p in strain_panels.items() if p is not None}
    scan = scan_reads([str(p) for p in fastq_paths], {'m': pnl, **strain_panels}, max_reads)
    read, row = scan['hits']['m']
    res = call_containment(pnl, read, row, scan['fragments'])
    out = {'reads_sampled': scan['fragments'], 'reads': res['reads'],
           'reads_per_million': {k: round(1e6 * v / max(1, scan['fragments']), 1) for k, v in res['reads'].items()},
           'species': {}}
    groups = pnl.meta['groups']
    gid = pnl.data['group'][row]
    km = pnl.kmer[row]
    for sp, n in list(res['reads'].items())[:2]:
        if n < 20:
            continue
        gi = groups.index(sp)
        sel = gid == gi
        # positions of this species' hit k-mers in its reference genome
        ref = _source_file(f'mycoplasma:{sp}')
        names, codes_l, pos_l, contig_l = [], [], [], []
        for ci, (name, seq) in enumerate(fasta_records(ref)):
            canon, valid, _f, _c = kmers(encode(seq))
            idx = np.nonzero(valid)[0]
            codes_l.append(canon[idx]); pos_l.append(idx); contig_l.append(np.full(len(idx), ci))
            names.append(name.split()[0])
        codes, pos, contig = np.concatenate(codes_l), np.concatenate(pos_l), np.concatenate(contig_l)
        o = np.argsort(codes)
        codes, pos, contig = codes[o], pos[o], contig[o]
        hk = km[sel]
        ok = in_sorted(hk, codes)
        j = np.searchsorted(codes, hk[ok])
        hp, hc = pos[j], contig[j]
        rd = read[sel][ok]
        _u, first = np.unique(rd, return_index=True)            # one position per read
        hp, hc = hp[first], hc[first]
        glen = sum(len(c) for c in pos_l)
        bins = set(zip(hc.tolist(), (hp // 1000).tolist()))
        feats = _gff_features(sp)
        kinds, prods = {'rRNA': 0, 'tRNA': 0, 'CDS': 0, 'intergenic': 0}, {}
        byc = {}
        for f in sorted(feats, key=lambda f: f[1]):
            byc.setdefault(f[0], []).append(f)
        hc_names = np.array(names)[hc] if len(hc) else np.array([])
        for cname, fl in byc.items():
            st = np.array([f[1] - 1 for f in fl])
            en = np.array([f[2] for f in fl])
            m = hc_names == cname
            pp = hp[m]
            i = np.searchsorted(st, pp, side='right') - 1
            inside = (i >= 0) & (pp <= en[np.maximum(i, 0)])
            kinds['intergenic'] += int((~inside).sum())
            for k in i[inside].tolist():
                kinds[fl[k][3]] += 1
                if fl[k][3] == 'CDS':
                    prods[fl[k][4]] = prods.get(fl[k][4], 0) + 1
        placed_in_gff = sum(kinds.values())
        kinds['intergenic'] += len(hp) - placed_in_gff         # contigs without features
        n_reads = len(hp)
        out['species'][sp] = {
            'reads_placed': n_reads, 'genome_kb': round(glen / 1000, 1), 'kb_bins_hit': len(bins),
            'genome_share_hit': round(len(bins) / max(1, glen / 1000), 3),
            'feature_share': {k: round(v / max(1, n_reads), 3) for k, v in kinds.items()},
            'cds_genes_hit': len(prods), 'top_cds': sorted(prods.items(), key=lambda x: -x[1])[:8],
            'kmers_in_reference': int(ok.sum()), 'kmers_not_in_reference': int((~ok).sum())}
        if sp in strain_panels:
            c = call_snp(strain_panels[sp], *scan['hits'][sp])
            out['species'][sp]['strain'] = {k: c.get(k) for k in (
                'call', 'closest', 'closest_differs', 'within', 'informative_sites', 'two_allele_fraction',
                'runner_up', 'runner_up_differs', 'best_pair', 'best_pair_explains', 'reason')}
            out['species'][sp]['strain']['distance_top5'] = dict(list(c.get('distance', {}).items())[:5])
    return out


# ------------------------------------------------------------------------------------------------ results
def summary(res: dict) -> dict:
    """One flat row of a check (the results table)."""
    st, sp, my = res.get('strain', {}), res.get('species', {}), res.get('mycoplasma', {})
    lab = res.get('label', {}) or {}
    return {
        'run': res.get('run'), 'study': res.get('study'), 'organism': res.get('organism'), 'source': res.get('source'),
        'label': lab.get('strain') or lab.get('type') or '', 'label_type': lab.get('type') or '',
        'label_source': lab.get('source', ''),
        'called': st.get('closest') or '', 'called_within': ','.join(st.get('within') or []),
        'haplogroup': st.get('haplogroup') or '', 'called_type': st.get('type') or '', 'call': st.get('call', ''),
        'differs': st.get('closest_differs', ''), 'informative_sites': st.get('informative_sites', ''),
        'two_allele_fraction': st.get('two_allele_fraction', ''), 'confidence': st.get('confidence', ''),
        'strain_status': st.get('status', ''), 'strain_evidence': st.get('evidence', ''),
        'species_called': sp.get('called') or '', 'species_share': sp.get('top_share', ''),
        'species_status': sp.get('status', ''),
        'mycoplasma_rpm': my.get('reads_per_million', ''), 'mycoplasma_top': my.get('top_species') or '',
        'mycoplasma_status': my.get('status', ''),
        'library': '/'.join(str(v) for v in (res.get('library') or {}).values()),
        'mixed_infection': (res.get('mixed_infection') or {}).get('call', ''),
        'mixed_infection_evidence': (res.get('mixed_infection') or {}).get('evidence', ''),
        'minor_allele_share': (res.get('mixed_infection') or {}).get('minor_allele_share_median', ''),
        'library_layout_from_data': (res.get('library_facts') or {}).get('layout_from_data', ''),
        'strandedness': (res.get('library_facts') or {}).get('strandedness', {}).get('call', ''),
        'library_status': (res.get('library_facts') or {}).get('status', ''),
        'library_flags': '; '.join((res.get('library_facts') or {}).get('flags') or []),
        'constructs_detected': ','.join((res.get('constructs') or {}).get('detected') or []),
        'pf_drug_mutant': ','.join((res.get('drug_alleles') or {}).get('mutant') or []),
        'pf_drug_mixed': ','.join((res.get('drug_alleles') or {}).get('mixed') or []),
        'pf_drug_codons_covered': (res.get('drug_alleles') or {}).get('covered', ''),
        'mycoplasma_strain': ((my.get('strain') or {}).get('closest') or '') if (my.get('strain') or {}).get('call') == 'strain'
        else (my.get('strain') or {}).get('call', ''),
        'mycoplasma_strain_confidence': (my.get('strain') or {}).get('confidence', ''),
        'viruses_detected': ','.join(res.get('viruses', {}).get('detected') or []),
        'virus_rpm': ';'.join(f'{k}={v}' for k, v in (res.get('viruses', {}).get('reads_per_million') or {}).items()),
        'host_species': res.get('host', {}).get('species', ''), 'host_status': res.get('host', {}).get('status', ''),
        'host_sex': res.get('host', {}).get('sex', ''),
        'mouse_strain': (','.join((res.get('host', {}).get('strain') or {}).get('family') or [])
                         if (res.get('host', {}).get('strain') or {}).get('call') == 'strain family'
                         else (res.get('host', {}).get('strain') or {}).get('call', '')),
        'mouse_strain_sites': (res.get('host', {}).get('strain') or {}).get('informative_sites', ''),
        'host_fingerprint_sites': (res.get('host', {}).get('fingerprint') or {}).get('sites_genotyped', ''),
        'host_fingerprint': (res.get('host', {}).get('fingerprint') or {}).get('genotypes', ''),
        'mouse_nnt': (((res.get('host', {}).get('strain') or {}).get('structural_markers') or {}).get('nnt')
                      or {}).get('call', ''),
        'reads_sampled': res.get('reads_sampled', ''),
        'strain_confidence': st.get('confidence', ''), 'species_confidence': sp.get('confidence', ''),
        'host_confidence': res.get('host', {}).get('confidence', ''),
        'sex_confidence': res.get('host', {}).get('sex_confidence', ''),
        'mycoplasma_confidence': my.get('confidence', ''),
        'virus_confidence': res.get('viruses', {}).get('confidence', ''),
        'status': res.get('status', ''), 'checked': res.get('checked', ''), 'version': res.get('version', '')}


def _ena_fastq(run: str) -> list:
    url = (f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run'
           f'&fields=run_accession,fastq_ftp,sample_title,library_layout,library_strategy,library_selection')
    for attempt in range(6):                          # the ENA portal answers 500 when busy
        try:
            text = _get(url).decode()
            break
        except Exception:
            if attempt == 5:
                raise
            time.sleep(30 * (attempt + 1))
    rows = list(csv.DictReader(io.StringIO(text), delimiter='\t'))
    if not rows or not rows[0].get('fastq_ftp'):
        return [], {}
    r = rows[0]
    files = [f for f in r['fastq_ftp'].split(';') if f]
    if len(files) == 3:                                  # unpaired leftovers + the two mates
        files = files[1:]
    return ['https://' + f for f in files], r


def validate(set_path: Path, out_dir: Path, max_reads: int = MAX_READS) -> dict:
    """Stream the first reads of known runs from ENA, check them and score the calls against the truth."""
    spec = json.loads(set_path.read_text())
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for e in spec['runs']:
        dest = out_dir / f'{e["run"]}_{e.get("organism", "toxoplasma")}.json'
        if dest.exists():
            res = json.loads(dest.read_text())
        else:
            try:
                urls, meta = _ena_fastq(e['run'])
                if not urls:
                    log(f'{e["run"]}: no FASTQ at ENA')
                    continue
                row = {'run_accession': e['run'], 'study': e.get('study'), 'sample_title': e.get('label', ''),
                       **{k: meta.get(k) for k in ('library_layout', 'library_strategy', 'library_selection')}}
                for attempt in range(4):              # ENA refuses some streams when busy: retry, never cache
                    res = check_reads(urls, e.get('organism', 'toxoplasma'), row=row, out=str(dest),
                                      max_reads=max_reads)
                    if res.get('reads_sampled', 0) >= 1000:
                        break
                    dest.unlink(missing_ok=True)
                    log(f'{e["run"]}: {res.get("reads_sampled")} reads streamed; retry in 2 min')
                    time.sleep(120)
                else:
                    continue
            except Exception as ex:
                log(f'{e["run"]}: FAILED {ex}')
                continue
        if res.get('species', {}).get('reads') is not None:     # re-scored with the current rule
            sst, why, top = species_status(res['species'], e.get('organism', 'toxoplasma'))
            res['species'].update(status=sst, evidence=why, called=top)
        if res.get('viruses', {}).get('reads') is not None:
            virus_status(res['viruses'])
        st = res.get('strain', {})
        called_types = {_toxo_type(x) for x in st.get('within') or []} if e.get('organism', 'toxoplasma') == 'toxoplasma' \
            else set(st.get('within') or [])
        verdict = ''
        if e.get('expect_type'):
            want = e['expect_type']
            if want == 'undetermined':
                verdict = 'correct' if st.get('call') in ('undetermined', None) else 'wrong'
            elif want == 'atypical':
                verdict = 'correct' if st.get('call') == 'mixed' or (called_types and called_types <= {'atypical'}) \
                    else 'undetermined' if st.get('call') == 'undetermined' else 'wrong'
            else:
                verdict = 'correct' if st.get('call') == 'strain' and want in called_types else \
                    'undetermined' if st.get('call') == 'undetermined' else 'wrong'
        if e.get('expect_line'):
            ok = PF_EQUIVALENT.get(e['expect_line'].upper(), {e['expect_line']})
            verdict = 'correct' if st.get('call') == 'strain' and set(st.get('within') or []) & ok else \
                'undetermined' if st.get('call') == 'undetermined' else 'wrong'
        sv = ''
        if e.get('expect_strain'):
            sv = 'exact' if e['expect_strain'] in (st.get('within') or []) else 'other'
        spv = ''
        if e.get('expect_species'):
            spv = 'correct' if res.get('species', {}).get('called') == e['expect_species'] else \
                'undetermined' if res.get('species', {}).get('status') == 'undetermined' else 'wrong'
        myv = ''
        if e.get('expect_mycoplasma'):
            got = res.get('mycoplasma', {}).get('status')
            myv = 'correct' if (got == 'contaminated') == (e['expect_mycoplasma'] == 'contaminated') else 'wrong'
        vv = ''
        if 'expect_virus' in e:
            got = set(res.get('viruses', {}).get('detected') or [])
            vv = 'correct' if got == set(e['expect_virus']) else 'wrong'
        rows.append({**summary(res), 'expect_virus': ','.join(e.get('expect_virus', [])), 'virus_verdict': vv,
                     'truth': e.get('label', ''), 'expect_type': e.get('expect_type') or e.get(
            'expect_line', ''), 'type_verdict': verdict, 'expect_strain': e.get('expect_strain', ''),
            'strain_verdict': sv, 'expect_species': e.get('expect_species', ''), 'species_verdict': spv,
            'expect_mycoplasma': e.get('expect_mycoplasma', ''), 'mycoplasma_verdict': myv})
        log(f'{e["run"]} {e.get("label", "")}: {st.get("call")} {st.get("closest")} ({st.get("closest_differs")}, '
            f'{st.get("informative_sites")} sites) -> {verdict} {sv}; species {res.get("species", {}).get("called")}; '
            f'myco {res.get("mycoplasma", {}).get("reads_per_million")} rpm')
    _write_tsv(out_dir / 'validation.tsv', rows)
    score = {}
    for col in ('type_verdict', 'strain_verdict', 'species_verdict', 'mycoplasma_verdict', 'virus_verdict'):
        vals = [r[col] for r in rows if r[col]]
        score[col] = {v: vals.count(v) for v in sorted(set(vals))}
    _save_json(out_dir / 'validation_summary.json', {'runs': len(rows), 'score': score,
                                                     'max_reads': max_reads, 'when': time.strftime('%F %T')})
    log(json.dumps(score))
    return score


def _gene_reads(run_dir: Path, ref: str, tx2gene: dict, to_me49: dict | None) -> dict:
    q = run_dir / f'salmon_{ref}' / 'quant.sf.gz'
    out = {}
    with gzip.open(q, 'rt') as fh:
        next(fh)
        for line in fh:
            f = line.rstrip('\n').split('\t')
            g = tx2gene.get(f[0]) or f[0].split('-t')[0]
            if to_me49 is not None:
                g = to_me49.get(g)
                if not g:
                    continue
            out[g] = out.get(g, 0.0) + float(f[4])
    return out


def _tx2gene(ref: str) -> dict:
    with open(REFS / ref / 'tx2gene.tsv') as fh:
        return dict(line.rstrip('\n').split('\t')[:2] for line in fh if '\t' in line)


def _to_me49(strain: str) -> dict:
    with open(TOXO_STORE / 'catalogue' / f'strain_ortholog_map_{strain}.tsv') as fh:
        return {r['strain_gene']: r['me49_gene'] for r in csv.DictReader(fh, delimiter='\t')
                if r['me49_gene'] and r['rule'] in ('syntenic', 'syntenic_tiebreak')}


def mapping_scores(run_dir: Path, divergence: dict, maps: dict) -> dict | None:
    """Self-normalised strain evidence from a run's kept salmon tables (no reads needed): per ME49 gene the log
    ratio of reads assigned against GT1 (VEG) and against ME49; score = median ratio over genes where GT1 (VEG)
    differs from ME49 at >= 2 panel sites minus the median over genes with no difference. A type I sample loses
    reads against ME49 in divergent genes (score > 0 for GT1); a type II sample the reverse."""
    try:
        me = _gene_reads(run_dir, 'ME49', maps['ME49'], None)
        res = {}
        for s in ('GT1', 'VEG'):
            other = _gene_reads(run_dir, s, maps[s], maps[f'{s}_to_me49'])
            div, same = [], []
            for g, d in divergence[s].items():
                a, b = me.get(g, 0.0), other.get(g, 0.0)
                if a + b < 50:
                    continue
                lr = float(np.log((b + 1) / (a + 1)))
                (div if d >= 2 else same if d == 0 else []).append(lr)
            if len(div) < 20 or len(same) < 20:
                return None
            res[s] = {'score': round(float(np.median(div) - np.median(same)), 4), 'divergent_genes': len(div),
                      'control_genes': len(same)}
        return res
    except (FileNotFoundError, KeyError, StopIteration):
        return None


def existing() -> list:
    """The weaker check for runs whose reads are gone: mapping_scores() of every run with salmon_ME49 + GT1 + VEG,
    classified by nearest centroid of the curated labelled runs (leave-one-study-out accuracy recorded)."""
    pnl = panel('toxo_strains')
    if pnl is None:
        raise SystemExit('toxo_strains panel not built')
    strains = pnl.meta['strains']
    sa, genes, sg = pnl.data['site_alleles'], pnl.data['genes'], pnl.data['site_gene']
    divergence = {}
    for s in ('GT1', 'VEG'):
        i, j = strains.index('ME49'), strains.index(s)
        both = (sa[:, i] < 4) & (sa[:, j] < 4)
        d = np.bincount(sg[both], weights=(sa[both, i] != sa[both, j]), minlength=len(genes))
        n = np.bincount(sg[both], minlength=len(genes))
        divergence[s] = {str(genes[k]): int(d[k]) for k in range(len(genes)) if n[k]}
    maps = {'ME49': _tx2gene('ME49'), 'GT1': _tx2gene('GT1'), 'VEG': _tx2gene('VEG'),
            'GT1_to_me49': _to_me49('GT1'), 'VEG_to_me49': _to_me49('VEG')}
    plan = {}
    with open(TOXO_STORE / 'catalogue' / 'plan.jsonl') as fh:
        for line in fh:
            r = json.loads(line)
            plan[r['run_accession']] = r
    rows = []
    for d in sorted(TOXO_STORE.glob('rnaseq/*/*/salmon_VEG')):
        run_dir = d.parent
        sc_ = mapping_scores(run_dir, divergence, maps)
        if sc_ is None:
            continue
        row = plan.get(run_dir.name, {'run_accession': run_dir.name, 'study': run_dir.parent.name})
        lab = label_of(row, 'toxoplasma')
        rows.append({'run': run_dir.name, 'study': run_dir.parent.name, 'x': (sc_['GT1']['score'], sc_['VEG']['score']),
                     'genes': sc_['GT1']['divergent_genes'], 'label': lab})
    X = np.array([r['x'] for r in rows])
    L = np.array([r['label'].get('type') or '' for r in rows], dtype=object)
    S = np.array([r['study'] for r in rows])
    types = ('I', 'II', 'III')

    def fit(mask):
        c = {t: np.median(X[mask & (L == t)], 0) for t in types if (mask & (L == t)).sum() >= 3}
        sd = X[mask & np.isin(L, types)].std(0) + 1e-9
        return c, sd

    def predict(x, c, sd):
        dd = sorted((float(np.sqrt((((x - v) / sd) ** 2).sum())), t) for t, v in c.items())
        return dd[0][1], (dd[1][0] - dd[0][0]) if len(dd) > 1 else 0.0

    ok = tot = 0
    loso = {}
    for st in sorted(set(S)):
        te = (S == st) & np.isin(L, types)
        if not te.any():
            continue
        c, sd = fit((S != st))
        for k in np.nonzero(te)[0]:
            p, _m = predict(X[k], c, sd)
            loso[k] = p
            ok += p == L[k]
            tot += 1
    c, sd = fit(np.ones(len(S), bool))
    acc = ok / max(1, tot)
    out = []
    for k, r in enumerate(rows):
        p, margin = predict(X[k], c, sd)
        # Only a check that recovers the labels of held-out studies may call anything (>= 80 %); measured
        # 2026-12-05: 17 % -- salmon's selective alignment absorbs the strain SNPs, so no call is made.
        call = p if margin >= 1.0 and acc >= 0.8 else 'undetermined'
        want = r['label'].get('type')
        status = ('undetermined' if call == 'undetermined' else 'unlabelled' if not want else
                  'match' if want == call or (want == 'atypical') else 'mismatch')
        if want == 'atypical':
            status = 'undetermined'                      # three references cannot place an atypical strain
        out.append({'run': r['run'], 'study': r['study'], 'organism': 'toxoplasma', 'source': 'mapping_rate',
                    'label': r['label'].get('strain') or r['label'].get('type') or '', 'label_type': want or '',
                    'label_source': r['label'].get('source', ''), 'called_type': call, 'call': 'type (weak)',
                    'score_GT1': r['x'][0], 'score_VEG': r['x'][1], 'divergent_genes': r['genes'],
                    'margin': round(margin, 2), 'strain_status': status, 'status': status,
                    'strain_evidence': (f'mapping-rate check (weak): GT1 score {r["x"][0]}, VEG score {r["x"][1]}; '
                                        f'leave-one-study-out accuracy {acc:.0%} on {tot} labelled runs'
                                        + ('' if acc >= 0.8 else ' -- below 80 %, so no call: reads are needed')),
                    'checked': time.strftime('%Y-%m-%dT%H:%M:%S'), 'version': VERSION})
    _write_tsv(TOXO_STORE / 'catalogue' / 'strain_check_mapping_rate.tsv', out)
    _save_json(PANEL_DIR / 'mapping_rate_model.json', {
        'centroids': {t: v.tolist() for t, v in c.items()}, 'sd': sd.tolist(), 'loso_accuracy': acc,
        'loso_runs': tot, 'runs': len(out), 'margin_rule': 'call when the 2nd centroid is >= 1 sd-unit further',
        'confusion': {f'{L[k]}->{p}': sum(1 for kk, pp in loso.items() if L[kk] == L[k] and pp == p)
                      for k, p in loso.items()}})
    log(f'mapping-rate check: {len(out)} runs, leave-one-study-out accuracy {acc:.1%} ({ok}/{tot})')
    return out


def _write_tsv(path: Path, rows: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = list(rows[0]) if rows else ['run']
    for r in rows:
        cols += [c for c in r if c not in cols]
    tmp = path.with_suffix('.tmp')
    with open(tmp, 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def table() -> list:
    """Collect every strain_check.json (Toxoplasma + Plasmodium stores, RNA and chromatin) and the mapping-rate
    calls of runs without reads into catalogue/strain_check.tsv. Nothing is dropped; mismatches are flagged."""
    rows, seen = [], set()
    for store in (TOXO_STORE, PF_STORE):
        for pat in ('rnaseq/*/*/strain_check.json', 'chromatin/*/*/strain_check.json',
                    'chromatin/*/runs/*/strain_check.json'):
            for f in sorted(store.glob(pat)):
                try:
                    res = json.loads(f.read_text())
                except Exception:
                    continue
                det = PANEL_DIR / 'mycoplasma_detail' / f'{f.parent.name}.json'
                dd = json.loads(det.read_text()) if det.exists() else {}
                if dd.get('species') and dd.get('reads_sampled', 0) >= 1000 and \
                        res.get('mycoplasma', {}).get('reads') is not None:   # placement on re-streamed reads
                    res['mycoplasma']['species_placement'] = {
                        k: {'bins': v['kb_bins_hit'], 'reads_with_kmers': v['reads_placed'],
                            'non_rrna_reads': int(round(v['reads_placed'] * (1 - v['feature_share']['rRNA']))),
                            'rrna_share': v['feature_share']['rRNA'], 'cds_genes_hit': v['cds_genes_hit'],
                            'genome_share_hit': v['genome_share_hit']} for k, v in dd['species'].items()}
                    top = next(iter(dd['species'].values()), None)
                    res['mycoplasma']['placement'] = {'genome_share_hit': top['genome_share_hit']} if top else \
                        {'genome_share_hit': 0.0}
                    st_, rpm_, top_ = myco_status(res['mycoplasma'], res['mycoplasma'].get('fragments') or 1)
                    res['mycoplasma'].update(status=st_, reads_per_million=rpm_, top_species=top_)
                    if top_ and (dd['species'].get(top_) or {}).get('strain'):
                        res['mycoplasma']['strain'] = dd['species'][top_]['strain']
                if not res.get('mixed_infection'):
                    st_ = res.get('strain') or {}
                    res['mixed_infection'] = (
                        mixed_infection(st_, st_.get('panel', '')) if st_.get('deep_sites') is not None else
                        {'call': 'not applicable', 'evidence': st_.get('evidence', 'no strain panel')})
                if not res.get('library_facts') and res.get('status') != 'error':
                    # computed from what is kept (salmon lib_format_counts, fastp), so older checks get it too
                    res['library_facts'] = library_facts(f.parent, res.get('label_row') or res.get('library') or {},
                                                         {'reads': res.get('reads_sampled'),
                                                          'fragments': res.get('fragments_sampled'),
                                                          'read_length': res.get('read_length_median')})
                if res.get('status') != 'error':
                    add_confidence(res)                     # current calibration, also for older checks
                r = summary(res)
                r['run'] = r['run'] or f.parent.name
                r['study'] = r['study'] or f.parent.parent.name
                r['modality'] = 'chromatin' if 'chromatin' in f.parts else 'rna'
                r['file'] = str(f)
                rows.append(r)
                seen.add(r['run'])
    mr = TOXO_STORE / 'catalogue' / 'strain_check_mapping_rate.tsv'
    if mr.exists():
        with open(mr) as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if r['run'] not in seen:
                    rows.append({**r, 'modality': 'rna'})
    _write_tsv(RESULTS, rows)
    mism = [r for r in rows if r.get('status') == 'mismatch' or r.get('mycoplasma_status') == 'contaminated']
    _write_tsv(RESULTS.with_name('strain_check_flags.tsv'), mism)
    log(progress_line(rows))
    return rows


def progress_line(rows: list | None = None) -> str:
    """One line counting the runs checked, mismatches and mycoplasma so far."""
    if rows is None:
        if not RESULTS.exists():
            return 'Strain check: 0 checked, 0 mismatches, 0 mycoplasma'
        with open(RESULTS) as fh:
            rows = list(csv.DictReader(fh, delimiter='\t'))
    reads = [r for r in rows if r.get('source') == 'reads']
    weak = [r for r in rows if r.get('source') == 'mapping_rate']
    mism = sum(r.get('status') == 'mismatch' for r in rows)
    myco = sum(r.get('mycoplasma_status') == 'contaminated' for r in rows)
    return (f'Strain check: {len(rows)} checked ({len(reads)} from reads, {len(weak)} mapping-rate only), '
            f'{mism} mismatches, {myco} mycoplasma')


# ------------------------------------------------------------------------------------------------ CLI
def main(argv=None) -> int:
    """Command line: fetch, build and run the strain checks."""
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = p.add_subparsers(dest='cmd', required=True)
    f = sub.add_parser('fetch')
    f.add_argument('--kind', nargs='*', choices=['toxo', 'pf', 'species', 'mycoplasma', 'virus', 'host'])
    b = sub.add_parser('build')
    b.add_argument('--panel', nargs='*', default=['mycoplasma', 'viruses', 'species', 'toxo', 'pf', 'host', 'host_sex'],
                   choices=['mycoplasma', 'viruses', 'species', 'toxo', 'pf', 'host', 'host_sex'])
    r = sub.add_parser('reads')
    r.add_argument('fastq', nargs='+')
    r.add_argument('--organism', default='toxoplasma')
    r.add_argument('--run-dir')
    r.add_argument('--row', help='plan row as JSON (label text)')
    r.add_argument('--out')
    r.add_argument('--max-reads', type=int, default=MAX_READS)
    v = sub.add_parser('validate')
    v.add_argument('--set', default=str(Path(__file__).with_name('strain_check_validation.json')))
    v.add_argument('--max-reads', type=int, default=MAX_READS)
    v.add_argument('--out', default=str(PANEL_DIR / 'validation'))
    sub.add_parser('existing')
    sub.add_parser('calibrate')
    sub.add_parser('fetch-myco-strains')
    md = sub.add_parser('myco-detail')
    md.add_argument('runs', nargs='+')
    md.add_argument('--out', default=str(PANEL_DIR / 'mycoplasma_detail'))
    md.add_argument('--max-reads', type=int, default=MAX_READS)
    sub.add_parser('build-myco-strains')
    sub.add_parser('annotate-myco-panel')
    sub.add_parser('build-variants')
    sub.add_parser('fetch-mouse')
    sub.add_parser('build-mouse')
    sub.add_parser('build-mouse-markers')
    sub.add_parser('fetch-human')
    sub.add_parser('build-human')
    sub.add_parser('fetch-constructs')
    sub.add_parser('build-constructs')
    sub.add_parser('table')
    sub.add_parser('progress')
    a = p.parse_args(argv)
    if a.cmd == 'fetch':
        fetch(a.kind)
    elif a.cmd == 'fetch-myco-strains':
        fetch_myco_strains()
    elif a.cmd == 'fetch-mouse':
        fetch_mouse_strains()
    elif a.cmd == 'build-mouse':
        build_mouse_panel()
    elif a.cmd == 'build-mouse-markers':
        build_marker_panel()
    elif a.cmd == 'fetch-human':
        fetch_human_snps()
    elif a.cmd == 'build-human':
        build_human_panel()
    elif a.cmd == 'fetch-constructs':
        fetch_constructs()
    elif a.cmd == 'build-constructs':
        build_constructs()
    elif a.cmd == 'build-variants':
        build_variant_panel()
    elif a.cmd == 'annotate-myco-panel':
        annotate_myco_panel()
    elif a.cmd == 'build-myco-strains':
        build_myco_strains()
    elif a.cmd == 'myco-detail':
        Path(a.out).mkdir(parents=True, exist_ok=True)
        for run in a.runs:
            dest = Path(a.out) / f'{run}.json'
            if dest.exists():
                continue
            for attempt in range(4):
                urls, _m = _ena_fastq(run)
                d = myco_detail(urls, a.max_reads)
                if d['reads_sampled'] >= 1000:
                    break
                time.sleep(120)
            else:
                log(f'{run}: no reads could be streamed from ENA; not saved')
                continue
            _save_json(dest, {'run': run, **d})
            log(f"{run}: {d['reads_per_million']} " + '; '.join(
                f"{k}: {v['kb_bins_hit']}/{v['genome_kb']} kb, rRNA {v['feature_share']['rRNA']}, "
                f"{v['cds_genes_hit']} CDS, strain {(v.get('strain') or {}).get('call')} "
                f"{(v.get('strain') or {}).get('closest')} {(v.get('strain') or {}).get('closest_differs')} "
                f"({(v.get('strain') or {}).get('informative_sites')} sites)" for k, v in d['species'].items()))
    elif a.cmd == 'build':
        build(a.panel)
    elif a.cmd == 'reads':
        row = json.loads(a.row) if a.row else None
        res = check_reads(a.fastq, a.organism, run_dir=a.run_dir, row=row, out=a.out, max_reads=a.max_reads)
        print(json.dumps(summary(res)))
    elif a.cmd == 'validate':
        validate(Path(a.set), Path(a.out), a.max_reads)
    elif a.cmd == 'calibrate':
        print(json.dumps(calibrate(), indent=1))
    elif a.cmd == 'existing':
        existing()
    elif a.cmd == 'table':
        table()
    elif a.cmd == 'progress':                     # the watchdog line; refreshes the results table first
        import contextlib
        with contextlib.redirect_stdout(io.StringIO()):
            rows = table()
        print(progress_line(rows))
    return 0


if __name__ == '__main__':
    sys.exit(main())
