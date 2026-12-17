#!/usr/bin/env python3
"""Plasmodium tier-1 pipeline around the Toxoplasma one (instruction 109, Einar 2026-12-04).

The Toxoplasma code does the work; this module only gives it Plasmodium inputs and a separate store:

    pf_store.py references [NAME ...]   # Ensembl Protists r63 (P. cynomolgi strain B: M has no public annotation) -> salmon, kallisto,
                                        # bowtie2 + promoters, MS FASTA, under references/Plasmodium/<NAME>
    pf_store.py plan                    # queue_order.tsv tier 1 -> RNA plan.jsonl, MS selection + acquisition plan,
                                        # chromatin study list, table/array fetch list, tier1_manifest.tsv
    pf_store.py fetch                   # loop: tables, supplements, arrays, STRING, AlphaFold, OrthoMCL (checksums)
    pf_store.py chromatin               # loop: scripts/chromatin/run_study.py per study, Plasmodium reference
    pf_store.py progress [--json]       # one line: tier-1 datasets done / total, by modality

RNA-seq runs through omics_quant.py (parascape-pf-quant) and the queue supervisor (parascape-pf-queue), mass
spectrometry through ms_uniform_queue.py / ms_uniform_search.py (parascape-pf-ms); both are pointed at the
Plasmodium store with environment variables. Outputs never go to the Toxoplasma store; done.json markers and
audit files have the same form, so the same tooling reads both.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import html.parser
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.parse
import urllib.request

HERE = Path(__file__).resolve().parent
STORE = Path(os.environ.get('PF_STORE', '/nas_mnt/carruthers/Einar/parascape_omics_plasmodium'))
TOXO = Path('/nas_mnt/carruthers/Einar/parascape_omics')
REFROOT = Path(os.environ.get('PF_REFROOT', str(TOXO / 'references' / 'Plasmodium')))
DISCOVERY = Path(os.environ.get('PF_DISCOVERY', '/media/carruthers/mnt2/parascape/plasmodium/discovery'))
WORK = Path(os.environ.get('PF_WORK', '/media/carruthers/mnt2/parascape/plasmodium/pipeline'))
CACHE = WORK / 'download_cache'                 # RNA archive cache; automation/ holds plan + supervisor state
THREADS = int(os.environ.get('PF_THREADS', '4'))
QUANT_BIN = Path.home() / 'anaconda3/envs/parascape-quant/bin'
CHROM_BIN = Path.home() / 'anaconda3/envs/parascape-chromatin/bin'
CHROM_PY = CHROM_BIN / 'python'
#: Deployed beside omics_quant.py as chromatin/; in the repository it is scripts/chromatin.
CHROMATIN_SCRIPTS = Path(os.environ.get('PF_CHROMATIN_SCRIPTS', str(HERE.parent / 'chromatin' if HERE.name == 'plasmodium' else HERE / 'chromatin')))
TIER = os.environ.get('PF_TIER', '1')

E63 = 'https://ftp.ensemblgenomes.ebi.ac.uk/pub/protists/release-63'
NCBI_PCYM = 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/900/180/395/GCA_900180395.1_PcyM/GCA_900180395.1_PcyM'
#: Reference name -> Ensembl Protists release-63 folder and file stem, and the host of its competitive reference.
#: Hosts as for Toxoplasma (human / mouse only): human for the primate parasites, mouse for the rodent ones.
SPECIES = {
    'Pf3D7': dict(label='P. falciparum', folder='plasmodium_falciparum', stem='Plasmodium_falciparum.GCA000002765v3', host='human'),
    'PvP01': dict(label='P. vivax', folder='plasmodium_vivax_gca900093555', stem='Plasmodium_vivax_gca900093555.GCA900093555v2', host='human'),
    'PbANKA': dict(label='P. berghei', folder='plasmodium_berghei', stem='Plasmodium_berghei.GCA900002375v2', host='mouse'),
    'Py17X': dict(label='P. yoelii', folder='plasmodium_yoelii', stem='Plasmodium_yoelii.GCA900002385v2', host='mouse'),
    'PcAS': dict(label='P. chabaudi', folder='plasmodium_chabaudi', stem='Plasmodium_chabaudi.PCHAS01', host='mouse'),
    'PkH': dict(label='P. knowlesi', folder='plasmodium_knowlesi', stem='Plasmodium_knowlesi.GCA000006355v3', host='human'),
    # P. cynomolgi M (GCA_900180395.1) has no public annotation at NCBI (feature count 0) and PlasmoDB files need a login
    # that no longer serves them, so strain B (Ensembl Protists r63 collection) is the P. cynomolgi reference.
    'PcyB': dict(label='P. cynomolgi', folder='protists_alveolata1_collection/plasmodium_cynomolgi_strain_b_gca_000321355',
                 stem='Plasmodium_cynomolgi_strain_b_gca_000321355.PcynB_1.0', host='human'),
}
LABEL_TO_REF = {v['label']: k for k, v in SPECIES.items()}
#: Host cDNA + ncRNA (Ensembl 116) already held for the Toxoplasma single-host references.
HOST_FILES = {'human': ('ME49_host', ('Homo_sapiens.GRCh38.cdna.all.fa.gz', 'Homo_sapiens.GRCh38.ncrna.fa.gz')),
              'mouse': ('ME49_host', ('Mus_musculus.GRCm39.cdna.all.fa.gz', 'Mus_musculus.GRCm39.ncrna.fa.gz'))}
TOXO_MS_FASTA = TOXO / 'references/ms_fasta/parascape_ms_ME49_human_mouse_contaminants.fasta'


def log(msg: str) -> None:
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}", flush=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 22), b''):
            h.update(block)
    return h.hexdigest()


def save_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, indent=1) + '\n')
    tmp.replace(path)


def run(cmd, **kw):
    log('+ ' + ' '.join(map(str, cmd)))
    return subprocess.run([str(c) for c in cmd], check=True, **kw)


# ------------------------------------------------------------------------------------------------ downloads
EBI_HOSTS = ('ftp.sra.ebi.ac.uk', 'ftp.ebi.ac.uk', 'ftp.pride.ebi.ac.uk', 'ftp.ensemblgenomes.ebi.ac.uk')


def url_variants(url: str) -> list[str]:
    """The same EBI file over ftp, http and https (as in discover_datasets.py): on 2026-12-04 the https front ends
    of ENA and PRIDE refused connections while ftp:// and http:// served the bytes. FTP first."""
    host = urllib.parse.urlsplit(url).netloc
    if host not in EBI_HOSTS:
        return [url]
    rest = url.split('://', 1)[1]
    return list(dict.fromkeys([f'ftp://{rest}', f'http://{rest}', url, f'https://{rest}']))


def _curl(url: str, part: Path, timeout: int) -> None:
    cmd = ['curl', '-fsSL', '--retry', '2', '--connect-timeout', '60', '--speed-limit', '1024', '--speed-time', '300',
           '-C', '-', '-o', str(part), '-A', 'parascape-pipeline/1.0']
    if timeout:
        cmd += ['-m', str(timeout)]
    if url.startswith('ftp://massive-ftp.ucsd.edu/'):
        cmd += ['--ssl-reqd', '-k']          # MassIVE FTP needs TLS; its chain does not verify here (as ms_uniform_search)
    subprocess.run(cmd + [url], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)


def download(url: str, dest: Path, size: int | None = None, timeout: int = 0) -> dict:
    """Fetch url (with EBI ftp/http fallbacks) to dest atomically; returns a receipt with bytes and sha256."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + '.part')
    errors = []
    for attempt in range(3):
        for source in url_variants(url):
            try:
                _curl(source, part, timeout)
                got = part.stat().st_size
                if size and got != size:
                    part.unlink(missing_ok=True)
                    raise IOError(f'{got} bytes, expected {size}')
                with open(part, 'rb') as fh:
                    head = fh.read(512).lstrip().lower()
                if head.startswith((b'<!doctype html', b'<html')) and not url.endswith(('.html', '.htm')):
                    part.unlink(missing_ok=True)
                    raise IOError('HTML page instead of data')
                part.replace(dest)
                return {'name': dest.name, 'url': url, 'source': source, 'bytes': dest.stat().st_size,
                        'sha256': sha256(dest), 'fetched': time.strftime('%Y-%m-%dT%H:%M:%S%z')}
            except (subprocess.CalledProcessError, OSError) as error:
                detail = getattr(error, 'stderr', b'') or b''
                errors.append(f'{source}: {error} {detail.decode(errors="replace").strip()[:200]}')
        time.sleep(20 * (attempt + 1))
    raise RuntimeError(f'could not download {url}: ' + ' | '.join(errors[-4:]))


class _Links(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == 'a':
            href = dict(attrs).get('href') or ''
            if href and not href.startswith(('?', '/', '#', 'http', 'mailto')):
                self.links.append(href)


def list_http(url: str) -> list[str]:
    """File and folder names in an Apache-style index page (NCBI GEO)."""
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'parascape-pipeline/1.0'}),
                                timeout=120) as r:
        p = _Links()
        p.feed(r.read().decode('utf-8', 'replace'))
    return [h for h in dict.fromkeys(p.links) if h not in ('../', './')]


_FTP_CACHE = None


def list_ftp(url: str) -> list[tuple[str, bool, int]]:
    """[(name, is_dir, size)] of an FTP folder; the discovery cache first, else a live LIST."""
    global _FTP_CACHE
    key = urllib.parse.unquote(url.split('://', 1)[1].rstrip('/'))
    if _FTP_CACHE is None:
        path = DISCOVERY / 'cache/ftp_listings.json'
        _FTP_CACHE = json.loads(path.read_text()) if path.exists() else {}
    if key in _FTP_CACHE:
        return [tuple(x) for x in _FTP_CACHE[key]]
    cmd = ['curl', '-fsS', '-m', '300', '--connect-timeout', '60']
    if 'massive-ftp.ucsd.edu' in url:
        cmd += ['--ssl-reqd', '-k']
    out = subprocess.run(cmd + ['ftp://' + urllib.parse.quote(key, safe='/:') + '/'], check=True, capture_output=True,
                         text=True).stdout
    rows = []
    for line in out.splitlines():
        f = line.split(None, 8)
        if len(f) == 9:
            rows.append((f[8], f[0].startswith('d'), int(f[4]) if f[4].isdigit() else 0))
    _FTP_CACHE[key] = rows
    return rows


def walk_ftp(url: str, depth: int = 4) -> list[tuple[str, int]]:
    """Every file below an FTP folder as (url, size)."""
    out = []
    for name, is_dir, size in list_ftp(url):
        child = url.rstrip('/') + '/' + urllib.parse.quote(name)
        if is_dir:
            if depth > 0:
                out += walk_ftp(child, depth - 1)
        else:
            out.append((child, size))
    return out


# ------------------------------------------------------------------------------------------------ references
def _quant():
    sys.path[:0] = [str(HERE), str(HERE.parent)]
    import omics_quant as Q   # the deployed Toxoplasma quantifier: same tools, versions and conventions
    return Q


def _ensembl_urls(name: str) -> dict:
    s = SPECIES[name]
    f, stem = s['folder'], s['stem']
    gff = f'{E63}/gff3/{f}/{stem}.63.gff3.gz'
    return {'cdna': f'{E63}/fasta/{f}/cdna/{stem}.cdna.all.fa.gz', 'dna': f'{E63}/fasta/{f}/dna/{stem}.dna.toplevel.fa.gz',
            'pep': f'{E63}/fasta/{f}/pep/{stem}.pep.all.fa.gz', 'gff3': gff}


def _gb_location(text: str):
    """GenBank feature location -> (strand, [(start0, end)]) for join/complement of simple spans."""
    strand = -1 if 'complement(' in text else 1
    spans = [(int(a) - 1, int(b)) for a, b in re.findall(r'<?(\d+)\.\.>?(\d+)', text)]
    if not spans:
        spans = [(int(x) - 1, int(x)) for x in re.findall(r'(\d+)', text)[:1]]
    return strand, sorted(spans)


_COMP = str.maketrans('ACGTNacgtnRYKMSWrykmsw', 'TGCANtgcanYRMKSWyrmksw')


def pcym_from_genbank(d: Path, meta: dict) -> dict:
    """P. cynomolgi M is not in Ensembl and PlasmoDB downloads need a login that no longer serves files
    (memory veupathdb-downloads-gone; the cookie route answered 404 on 2026-12-04). NCBI GCA_900180395.1 has the
    genome and its GenBank annotation only, so CDS sequences (transcript models), proteins (/translation) and a gene
    GFF3 are derived from the GenBank file. Transcript ids = <locus_tag>-t1, gene ids = locus_tag."""
    stem = SPECIES['PcyM']['stem']
    gbff, fna = d / 'GCA_900180395.1_PcyM_genomic.gbff.gz', d / 'GCA_900180395.1_PcyM_genomic.fna.gz'
    for path, url in ((gbff, NCBI_PCYM + '_genomic.gbff.gz'), (fna, NCBI_PCYM + '_genomic.fna.gz')):
        if not path.exists():
            meta.setdefault('ncbi', {})[path.name] = download(url, path)
    out = {k: d / f'{stem}.{k}' for k in ('cdna.all.fa.gz', 'pep.all.fa.gz', 'dna.toplevel.fa.gz', '63.gff3.gz')}
    if all(p.exists() for p in out.values()):
        return out
    shutil.copyfile(fna, out['dna.toplevel.fa.gz'])
    cdna, pep, gff = [], [], ['##gff-version 3']
    record = None

    def flush(rec):
        if not rec:
            return
        seq = ''.join(rec['seq']).upper()
        for feat in rec['features']:
            q = feat['q']
            tag = q.get('locus_tag')
            if not tag:
                continue
            strand, spans = _gb_location(feat['loc'])
            if feat['type'] == 'gene':
                gff.append('\t'.join([rec['acc'], 'GenBank', 'gene', str(spans[0][0] + 1), str(spans[-1][1]), '.',
                                      '+' if strand > 0 else '-', '.', f'ID=gene:{tag};gene_id={tag};biotype=protein_coding']))
            elif feat['type'] == 'CDS' and 'pseudo' not in q:
                nt = ''.join(seq[a:b] for a, b in spans)
                if strand < 0:
                    nt = nt.translate(_COMP)[::-1]
                desc = q.get('product', '')
                cdna.append(f'>{tag}-t1 cds chromosome:{rec["acc"]} gene:{tag} transcript:{tag}-t1 description:{desc}\n{nt}\n')
                if q.get('translation'):
                    pep.append(f'>{tag}-t1-p1 pep gene:{tag} transcript:{tag}-t1 description:{desc}\n{q["translation"]}\n')

    with gzip.open(gbff, 'rt') as fh:
        section, feat, key = None, None, None
        for line in fh:
            if line.startswith('LOCUS'):
                flush(record)
                record = {'acc': line.split()[1], 'features': [], 'seq': []}
                section = None
            elif line.startswith('VERSION') and record:
                record['acc'] = line.split()[1]
            elif line.startswith('FEATURES'):
                section = 'features'
            elif line.startswith('ORIGIN'):
                section = 'origin'
            elif line.startswith('//'):
                section = None
            elif section == 'features':
                if len(line) > 21 and line[5] != ' ':
                    feat = {'type': line[5:21].strip(), 'loc': line[21:].strip(), 'q': {}}
                    record['features'].append(feat)
                    key = None
                elif feat is not None:
                    text = line[21:].rstrip('\n')
                    if text.startswith('/'):
                        k, _, v = text[1:].partition('=')
                        key = k
                        feat['q'][k] = v.strip('"')
                    elif key is None:
                        feat['loc'] += text.strip()          # location continued over lines
                    else:
                        feat['q'][key] += text.strip().strip('"') if key == 'translation' else ' ' + text.strip().strip('"')
            elif section == 'origin':
                record['seq'].append(''.join(line.split()[1:]))
        flush(record)
    for name, lines in (('cdna.all.fa.gz', cdna), ('pep.all.fa.gz', pep), ('63.gff3.gz', [g + '\n' for g in gff])):
        with gzip.open(out[name], 'wt') as fh:
            fh.writelines(lines)
    meta['derived_from_genbank'] = {'cds': len(cdna), 'proteins': len(pep), 'genes': len(gff) - 1,
                                    'note': pcym_from_genbank.__doc__.split('\n\n')[0].replace('\n', ' ')}
    return out


def _t2g(parts: list[Path], out: Path, host_prefix: str) -> None:
    with open(out, 'w') as o:
        for i, part in enumerate(parts):
            with gzip.open(part, 'rt') as fh:
                for line in fh:
                    if line.startswith('>'):
                        tx = line[1:].split()[0]
                        gene = next((f.split(':', 1)[1] for f in line.split() if f.startswith('gene:')), tx)
                        o.write(f'{tx}\t{gene if i == 0 else host_prefix + gene}\n')


def _cat(parts, out: Path) -> None:
    with open(out, 'wb') as o:
        for p in parts:
            with open(p, 'rb') as f:
                shutil.copyfileobj(f, o)


def build_reference(name: str) -> None:
    """Parasite-only and competitive (parasite + host) salmon/kallisto references, the way omics_quant.py built
    ME49/ME49_host and build_pf_refs.py built Pf3D7/Pf3D7_host; plus bowtie2 + promoter windows and the MS FASTA."""
    Q = _quant()
    scratch = WORK / 'ref_scratch'
    scratch.mkdir(parents=True, exist_ok=True)
    REFROOT.mkdir(parents=True, exist_ok=True)
    d = REFROOT / name
    if name == 'Pf3D7' and not d.exists():
        d.symlink_to('../Pf3D7')            # built 2026-11-30 for pf-batch1 with the same recipe; reused, not rebuilt
    if name == 'Pf3D7' and not (REFROOT / 'Pf3D7_host').exists():
        (REFROOT / 'Pf3D7_host').symlink_to('../Pf3D7_host')
    d.mkdir(parents=True, exist_ok=True)
    meta_path = d / 'reference.json'
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else {'name': name}
    meta.setdefault('species', SPECIES[name]['label'])
    if name == 'PcyM':
        files = pcym_from_genbank(d, meta)
        paths = {'cdna': files['cdna.all.fa.gz'], 'dna': files['dna.toplevel.fa.gz'], 'pep': files['pep.all.fa.gz'],
                 'gff3': files['63.gff3.gz']}
        meta.update(source='NCBI GenBank GCA_900180395.1 (PcyM), transcripts/proteins derived from the annotation')
    else:
        urls = _ensembl_urls(name)
        paths = {k: d / os.path.basename(u) for k, u in urls.items()}
        for k, u in urls.items():
            if not paths[k].exists():
                receipt = download(u, paths[k])
                meta[f'{k}_url'], meta[f'{k}_sha256'] = u, receipt['sha256']
        meta.setdefault('source', 'Ensembl Genomes Protists release 63')
    for k, p in paths.items():
        meta.setdefault(f'{k}_sha256', sha256(p))
        meta.setdefault('files', {})[k] = p.name
    # parasite-only salmon (genome decoys) + kallisto
    if not (Q._salmon_index_present(str(d)) and (d / 'kallisto.idx').exists()):
        with gzip.open(paths['dna'], 'rt') as fh, open(d / 'decoys.txt', 'w') as o:
            for line in fh:
                if line.startswith('>'):
                    o.write(line[1:].split()[0] + '\n')
        g = scratch / f'{name}_gentrome.fa.gz'
        _cat([paths['cdna'], paths['dna']], g)
        run([QUANT_BIN / 'salmon', 'index', '-t', g, '-d', d / 'decoys.txt', '-p', THREADS, '-i', d / 'salmon_index', '-k', '31'])
        g.unlink()
        run([QUANT_BIN / 'kallisto', 'index', '-i', d / 'kallisto.idx', '-t', THREADS, paths['cdna']])
        _t2g([paths['cdna']], d / 'tx2gene.tsv', Q.HOST_PREFIX)
        meta.update(salmon=Q.version('salmon'), kallisto=Q.version('kallisto'), built=time.strftime('%Y-%m-%dT%H:%M:%S'))
    save_json(meta_path, meta)
    log(f'{name}: parasite-only salmon + kallisto ready')
    build_bowtie2(name, paths, meta)
    save_json(meta_path, meta)
    build_ms_fasta(name, paths['pep'])
    build_host_reference(name, paths)


SCHED = '/media/carruthers/mnt1/sched/sched'


def host_kallisto(name: str) -> None:
    """kallisto index of <name>_host through sched (32 GB declared, 4 threads, P2 like the chromatin jobs);
    blocks until sched has run it. The targets file is kept from build_host_reference."""
    h = REFROOT / f'{name}_host'
    if (h / 'kallisto.idx').exists():
        return
    tg = WORK / 'ref_scratch' / f'{name}_host_targets.fa.gz'
    if not tg.exists():
        raise RuntimeError(f'{tg} missing; rerun build_host_reference')
    tmp = h / 'kallisto.idx.building'
    run([SCHED, 'run', '--threads', '4', '--ram', '32', '--prio', 'P2', '--label', f'parascape-pf-kallisto-{name}_host',
         '--owner', 'parascape', '--', QUANT_BIN / 'kallisto', 'index', '-i', tmp, '-t', '4', tg])
    tmp.replace(h / 'kallisto.idx')
    meta = json.loads((h / 'reference.json').read_text())
    meta.update(kallisto=_quant().version('kallisto'), kallisto_built=time.strftime('%Y-%m-%dT%H:%M:%S'),
                kallisto_built_via='sched (32 GB; too large for the Plasmodium slice)')
    save_json(h / 'reference.json', meta)
    tg.unlink()
    log(f'{name}_host: kallisto index built through sched')


def reference_complete(name: str) -> bool:
    Q = _quant()
    return all(Q._salmon_index_present(str(REFROOT / n)) and (REFROOT / n / 'kallisto.idx').exists()
               for n in (name, f'{name}_host'))


def build_host_reference(name: str, paths: dict) -> None:
    Q = _quant()
    host = SPECIES[name]['host']
    h = REFROOT / f'{name}_host'
    if Q._salmon_index_present(str(h)) and (h / 'kallisto.idx').exists():
        log(f'{name}_host: indexes present')
        return
    h.mkdir(parents=True, exist_ok=True)
    src_dir, names = HOST_FILES[host]
    host_parts = []
    for n in names:
        if not (h / n).exists():
            shutil.copyfile(TOXO / 'references' / src_dir / n, h / n)
        host_parts.append(h / n)
    parts = [paths['cdna']] + host_parts
    _t2g(parts, h / 'tx2gene.tsv', Q.HOST_PREFIX)
    scratch = WORK / 'ref_scratch'
    tg, g = scratch / f'{name}_host_targets.fa.gz', scratch / f'{name}_host_gentrome.fa.gz'
    _cat(parts, tg)
    _cat([tg, paths['dna']], g)
    if not Q._salmon_index_present(str(h)):
        run([QUANT_BIN / 'salmon', 'index', '-t', g, '-d', REFROOT / name / 'decoys.txt', '-p', THREADS,
             '-i', h / 'salmon_index', '-k', '31'])
    g.unlink()
    # kallisto's index of parasite + a whole host transcriptome needs more than the 15 GB Plasmodium slice (it was
    # OOM-killed there on 2026-12-04; Pf3D7_host was built through sched): built by host_kallisto() through sched.
    kept = WORK / 'ref_scratch' / f'{name}_host_targets.fa.gz'
    if tg != kept:
        tg.replace(kept)
    save_json(h / 'reference.json', {
        'name': f'{name}_host', 'parasite': str(paths['cdna']), 'decoys': str(paths['dna']), 'host': names,
        'host_species': host, 'host_source': f'Ensembl release 116 (copied from references/{src_dir})',
        'sha256': {p.name: sha256(p) for p in parts},
        'salmon': Q.version('salmon'), 'kallisto': Q.version('kallisto'), 'built': time.strftime('%Y-%m-%dT%H:%M:%S')})
    log(f'{name}_host: indexed')


def build_bowtie2(name: str, paths: dict, meta: dict) -> None:
    """As scripts/chromatin/build_reference.sh for ME49: plain-header genome, contig sizes, non-N genome size,
    bowtie2 index and the strand-aware promoter windows (TSS-1000..TSS+200) from the GFF3."""
    out = REFROOT / name / 'bowtie2'
    if (out / 'reference.json').exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    fa = out / f'{name}.fa'
    with gzip.open(paths['dna'], 'rt') as fh, open(fa, 'w') as o:
        for line in fh:
            o.write('>' + line[1:].split()[0] + '\n' if line.startswith('>') else line)
    run([CHROM_BIN / 'samtools', 'faidx', fa])
    with open(f'{fa}.fai') as fh, open(out / f'{name}.chrom.sizes', 'w') as o:
        for line in fh:
            o.write('\t'.join(line.split('\t')[:2]) + '\n')
    n = 0
    with open(fa) as fh:
        for line in fh:
            if line[0] != '>':
                s = line.strip().upper()
                n += len(s) - s.count('N')
    (out / 'genome_size.txt').write_text(f'{n}\n')
    with open(out / 'bowtie2-build.log', 'w') as logf:
        run([CHROM_BIN / 'bowtie2-build', '--threads', THREADS, fa, out / name], stdout=logf, stderr=subprocess.STDOUT,
            env={**os.environ, 'PATH': f'{CHROM_BIN}:{os.environ["PATH"]}'})
    run([CHROM_PY, '-I', CHROMATIN_SCRIPTS / 'make_promoters.py', '--gff', paths['gff3'], '--sizes',
         out / f'{name}.chrom.sizes', '--out', out])
    v = subprocess.run([CHROM_BIN / 'bowtie2-build', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    save_json(out / 'reference.json', {
        'built': time.strftime('%Y-%m-%dT%H:%M:%S'), 'name': name, 'index_prefix': name,
        'genome_fasta': str(paths['dna']), 'genome_fasta_sha256': meta.get('dna_sha256') or sha256(paths['dna']),
        'gff3': str(paths['gff3']), 'gff3_sha256': sha256(paths['gff3']), 'gff3_source': meta.get('source'),
        'bowtie2_build': v, 'genome_size_nonN': n,
        'files': {p.name: sha256(p) for p in sorted(out.iterdir()) if p.suffix in ('.bt2', '.bed', '.sizes', '.tsv')}})
    log(f'{name}: bowtie2 + promoters ready')


def build_ms_fasta(name: str, pep: Path) -> Path:
    """Same recipe as the Toxoplasma MS database (references/ms_fasta/README.txt), one host instead of two: every
    parasite protein unprefixed, the host's longest-isoform proteins (HOST_, taken verbatim from the Toxoplasma
    FASTA, ENSP = human, ENSMUSP = mouse) and the cRAP + FBS contaminants (CONT_). One host keeps Sage inside the
    Plasmodium memory share (Toxoplasma's two-host index needs 24-32 GB)."""
    host = SPECIES[name]['host']
    out_dir = REFROOT / name / 'ms_fasta'
    out = out_dir / f'parascape_ms_{name}_{host}_contaminants.fasta'
    if out.exists():
        return out
    out_dir.mkdir(parents=True, exist_ok=True)
    want = 'HOST_ENSMUSP' if host == 'mouse' else 'HOST_ENSP'
    counts = {'parasite': 0, 'host': 0, 'contaminant': 0}
    tmp = out.with_suffix('.tmp')
    with open(tmp, 'w') as o:
        with gzip.open(pep, 'rt') as fh:
            for line in fh:
                counts['parasite'] += line.startswith('>')
                o.write(line)
        keep = False
        with open(TOXO_MS_FASTA) as fh:
            for line in fh:
                if line.startswith('>'):
                    tag = line[1:]
                    keep = tag.startswith('CONT_') or (tag.startswith(want) and not (want == 'HOST_ENSP' and tag.startswith('HOST_ENSMUSP')))
                    if keep:
                        counts['contaminant' if tag.startswith('CONT_') else 'host'] += 1
                if keep:
                    o.write(line)
    tmp.replace(out)
    (out_dir / 'README.txt').write_text(build_ms_fasta.__doc__.replace('\n    ', '\n') + f'\nCounts: {counts}\nParasite: {pep}\n'
                                        f'Host + contaminants from: {TOXO_MS_FASTA} (sha256 {sha256(TOXO_MS_FASTA)})\n')
    (out_dir / 'SHA256SUMS').write_text(f'{sha256(out)}  {out.name}\n')
    log(f'{name}: MS FASTA {counts}')
    return out


def references(names: list[str]) -> None:
    names = names or list(SPECIES)
    for name in names:
        build_reference(name)
    # Parasite references, bowtie2 and MS FASTA exist for every species: MS, chromatin and the RNA runs whose two
    # references are complete can start (the plan holds back runs of species whose host kallisto is not built yet).
    (REFROOT / '.ready').write_text(time.strftime('%Y-%m-%dT%H:%M:%S') + ' parasite references; host kallisto via sched\n')
    _replan_and_restart()
    for name in names:
        host_kallisto(name)
        _replan_and_restart()
    (REFROOT / 'README.txt').write_text(
        'Plasmodium references (instruction 109). Built by scripts/plasmodium/pf_store.py references.\n'
        'Per species: Ensembl Protists r63 cDNA/genome/proteins/GFF3 (P. cynomolgi M: NCBI GCA_900180395.1, derived\n'
        'from GenBank), salmon (genome decoys) + kallisto indexes, <name>_host = parasite + host cDNA/ncRNA (human for\n'
        'Pf/Pv/Pk/Pcy, mouse for Pb/Py/Pc), bowtie2/ (chromatin) and ms_fasta/ (Sage). Pf3D7 and Pf3D7_host link to the\n'
        'builds of 2026-11-30 (../Pf3D7, ../Pf3D7_host).\n')
    (REFROOT / '.complete').write_text(time.strftime('%Y-%m-%dT%H:%M:%S') + '\n')
    log('all references ready')


def _replan_and_restart() -> None:
    """Rebuild the plan; when the RNA plan changed, restart the Plasmodium RNA services so they hold the new rows."""
    before = (CACHE / 'automation/config.json').read_text() if (CACHE / 'automation/config.json').exists() else ''
    plan()
    if (CACHE / 'automation/config.json').read_text() != before:
        subprocess.run(['systemctl', '--user', 'restart', 'parascape-pf-downloads.service', 'parascape-pf-quant.service'])
        log('RNA plan changed: parascape-pf-downloads and parascape-pf-quant restarted')


# ------------------------------------------------------------------------------------------------ plan
def ref_of(label: str) -> str | None:
    """Reference name for a dataset species label or an ENA scientific name."""
    text = label or ''
    for lab, ref in LABEL_TO_REF.items():
        if lab in text or ('Plasmodium ' + lab[3:]) in text:
            return ref
    return None


RNA_STRATEGIES = ('RNA-Seq', 'OTHER', 'Ribo-Seq', '')     # omics_quant.plan(): what the short-read quantifier takes
LONG_OR_COLOUR = ('OXFORD_NANOPORE', 'PACBIO_SMRT', 'ABI_SOLID')   # removed from the Toxoplasma plan for this reason
ENA_FIELDS = ('run_accession', 'study_accession', 'secondary_study_accession', 'library_layout', 'library_strategy',
              'scientific_name', 'fastq_ftp', 'fastq_md5', 'fastq_bytes', 'read_count', 'instrument_model')


def _toxo_planned_runs() -> set:
    p = Path.home() / '.cache/parascape-downloads/automation/plan.jsonl'
    return {json.loads(l)['run_accession'] for l in p.read_text().splitlines() if l.strip()} if p.exists() else set()


def classify(r: dict) -> tuple[str, str]:
    """(kind, reason) of a tier-1 dataset: rnaseq | chromatin | ms | table | array | deferred."""
    mod, src, assay = r['modality'], r['source'], r['assay']
    if src == 'ENA':
        if mod in ('bulk RNA-seq', 'RIP/CLIP-seq', 'other sequencing'):
            return 'rnaseq', ''
        if mod == 'chromatin' and assay in ('ChIP-seq', 'ATAC-seq'):
            return 'chromatin', ''
        return 'deferred', f'{mod} / {assay}: no Toxoplasma pipeline processes this kind of raw data yet'
    if mod.startswith('proteomics') and src in ('PRIDE', 'MassIVE', 'jPOST'):
        return 'ms', ''
    if mod == 'microarray' or (mod == 'chromatin' and 'array' in assay.lower()) or 'chip-chip' in assay.lower():
        return 'array', ''
    return 'table', ''


def plan() -> None:
    order = [r for r in csv.DictReader(open(DISCOVERY / 'queue_order.tsv'), delimiter='\t') if r['tier'] == TIER]
    details = {r['accession']: r for r in csv.DictReader(open(DISCOVERY / 'datasets.tsv'), delimiter='\t')}
    order.sort(key=lambda r: int(r['download_order']))
    ena = {}
    with open(DISCOVERY / 'cache/ena_5820_omic.tsv') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            for key in {row['study_accession'], row['secondary_study_accession']} - {''}:
                ena.setdefault(key, []).append(row)
    toxo_runs = _toxo_planned_runs()
    complete, waiting = {}, {}
    manifest, rna_rows, chromatin, ms, fetch = [], [], [], [], []
    for q in order:
        r = {**details.get(q['accession'], {}), **q}
        kind, reason = classify(r)
        ref = ref_of(r['species'])
        entry = {'download_order': int(q['download_order']), 'accession': r['accession'], 'modality': r['modality'],
                 'assay': r['assay'], 'source': r['source'], 'species': r['species'], 'kind': kind, 'reference': ref or '',
                 'total_bytes': int(r.get('total_bytes') or 0), 'n_items': 0, 'waiting': 0, 'note': reason}
        if kind == 'rnaseq':
            runs = ena.get(r['accession'], [])
            kept, toxo = [], []
            # RIP/MeRIP/CLIP runs go through the same quantifier, as the Toxoplasma RIP/MeRIP runs did (2026-11-29)
            strategies = RNA_STRATEGIES + (('RIP-Seq',) if r['modality'] == 'RIP/CLIP-seq' else ())
            skipped = {}
            for row in runs:
                if row['library_strategy'] not in strategies or row['instrument_platform'] in LONG_OR_COLOUR:
                    k = f"{row['library_strategy']}/{row['library_source']}/{row['instrument_platform']}"
                    skipped[k] = skipped.get(k, 0) + 1
                    continue
                if r['modality'] == 'other sequencing' and row.get('library_source') != 'TRANSCRIPTOMIC':
                    continue
                if not (row['fastq_ftp'] or row.get('sra_ftp')):
                    continue
                run_ref = ref_of(row['scientific_name']) or ref
                if not run_ref:
                    continue
                if not complete.setdefault(run_ref, reference_complete(run_ref)):
                    waiting[r['accession']] = waiting.get(r['accession'], 0) + 1
                    continue
                if row['run_accession'] in toxo_runs:
                    toxo.append(row['run_accession'])
                    continue
                out = {k: row.get(k, '') for k in ENA_FIELDS}
                out.update(study=r['accession'], project=r['accession'], species=SPECIES[run_ref]['label'],
                           references=[run_ref, f'{run_ref}_host'])
                kept.append(out)
            entry['n_items'] = len(kept)
            entry['waiting'] = waiting.get(r['accession'], 0)
            if entry['waiting']:
                entry['note'] = f"{waiting[r['accession']]} runs wait for their host reference (kallisto via sched)" 
            if toxo:
                entry['note'] = f'{len(toxo)} runs already quantified in the Toxoplasma store (pf-batch1, rnaseq/{r["accession"]})'
            if not kept and not entry['waiting']:
                entry['kind'] = 'in_toxo_store' if toxo else 'deferred'
                if not toxo:
                    entry['note'] = ('not quantified: no short-read RNA runs with a Plasmodium reference'
                                     + (' (runs: ' + ', '.join(f'{v} {k}' for k, v in skipped.items()) + ')' if skipped
                                        else f" (species {r['species']} has no reference)" if not ref else ''))
            rna_rows += kept
        elif kind == 'chromatin':
            if not ref:
                entry.update(kind='deferred', note='species without a reference')
            else:
                chromatin.append({'study': r['accession'], 'reference': ref})
        elif kind == 'ms':
            ms.append({'project': r['accession'], 'source': r['source'], 'species': r['species'], 'reference': ref or '',
                       'modality': r['modality'], 'test_url': r.get('first_file_url_tested', '')})
        elif kind in ('table', 'array'):
            fetch.append({'accession': r['accession'], 'kind': kind, 'source': r['source'], 'modality': r['modality'],
                          'species': r['species'], 'n_samples': r.get('n_samples', ''), 'total_bytes': entry['total_bytes'],
                          'test_url': r.get('first_file_url_tested', ''), 'title': r.get('title', '')})
        manifest.append(entry)
    cat = STORE / 'catalogue'
    cat.mkdir(parents=True, exist_ok=True)
    with open(cat / 'tier1_manifest.tsv', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0]), delimiter='\t')
        w.writeheader()
        w.writerows(manifest)
    # RNA plan: one row per run, queue order; frozen with its checksum like the Toxoplasma plan
    auto = CACHE / 'automation'
    auto.mkdir(parents=True, exist_ok=True)
    raw = ''.join(json.dumps(x) + '\n' for x in rna_rows).encode()
    digest = hashlib.sha256(raw).hexdigest()
    old = json.loads((auto / 'config.json').read_text()) if (auto / 'config.json').exists() else {}
    if old.get('plan_sha256') != digest:
        (auto / 'plan.jsonl').write_bytes(raw)
        save_json(auto / 'config.json', {'plan_sha256': digest, 'planned_runs': len(rna_rows), 'installed': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                                         'scope': f'Plasmodium tier {TIER} (instruction 109), queue_order.tsv order; built by pf_store.py plan',
                                         'previous': old.get('plan_sha256')})
    (cat / 'plan.jsonl').write_bytes(raw)
    (cat / 'chromatin_studies.tsv').write_text('study\treference\n' + ''.join(f"{c['study']}\t{c['reference']}\n" for c in chromatin))
    with open(cat / 'fetch_list.jsonl', 'w') as fh:
        for x in fetch:
            fh.write(json.dumps(x) + '\n')
    ms_plan(ms)
    counts = {}
    for e in manifest:
        counts[e['kind']] = counts.get(e['kind'], 0) + 1
    log(f'plan: {len(manifest)} tier-{TIER} datasets {counts}; {len(rna_rows)} RNA runs; {len(chromatin)} chromatin; '
        f'{len(ms)} MS; {len(fetch)} tables/arrays')


# ------------------------------------------------------------------------------------------------ MS plan
RAW_KINDS = ('.raw', '.mzml', '.mzml.gz', '.d.zip', '.raw.zip', '.wiff', '.wiff.scan', '.wiff2')


def _raw_like(name: str) -> bool:
    n = name.lower()
    return n.endswith(RAW_KINDS) or (n.endswith(('.zip', '.tar.gz', '.tgz', '.tar', '.rar', '.7z')) and 'raw' in n)


def _pride_files(project: str) -> list[dict]:
    files, page = [], 0
    while True:
        url = f'https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{project}/files?pageSize=100&page={page}'
        with urllib.request.urlopen(url, timeout=120) as r:
            batch = json.loads(r.read())
        if not batch:
            return files
        for f in batch:
            loc = next((l['value'] for l in f.get('publicFileLocations', []) if 'FTP' in l.get('name', '')),
                       next((l['value'] for l in f.get('publicFileLocations', [])), ''))
            files.append({'filename': f['fileName'], 'url': loc, 'declared_bytes': f.get('fileSizeBytes', 0),
                          'categories': [f.get('fileCategory', {}).get('value', '')], 'studies': project})
        page += 1
        if len(batch) < 100:
            return files


def _repo_files(project: str, root: str) -> list[dict]:
    out = []
    for url, size in walk_ftp(root):
        name = urllib.parse.unquote(url.rsplit('/', 1)[1])
        out.append({'filename': name, 'url': url, 'declared_bytes': size,
                    'categories': ['RAW' if _raw_like(name) else 'OTHER'], 'studies': project})
    return out


def ms_plan(ms: list[dict]) -> None:
    """Acquisition plan (published_pride/acquisition_plan.json, the shape ms_uniform_search.py reads) and the MS
    selection (processing_audit/pride_ms_uniform_selection.json), queue order. Projects whose deposit holds no
    instrument file the uniform search can read get unsupported.json now, as the Toxoplasma search would write."""
    plan_path = STORE / 'published_pride/acquisition_plan.json'
    known = json.loads(plan_path.read_text()) if plan_path.exists() else {'all_source_files': []}
    have = {f['studies'] for f in known['all_source_files']}
    files = list(known['all_source_files'])
    keep, unsupported = [], []
    for p in ms:
        proj = p['project']
        if proj not in have:
            try:
                if p['source'] == 'PRIDE':
                    got = _pride_files(proj)
                elif p['source'] == 'MassIVE':
                    # instrument files sit under raw/; walking every search/peak folder took minutes per project
                    root = re.sub(r'(/' + proj + r')/.*$', r'\1', p['test_url'])
                    try:
                        got = _repo_files(proj, root + '/raw')
                    except subprocess.CalledProcessError:
                        got = []
                    got = got or _repo_files(proj, root)
                else:   # jPOST: one FTP folder per project
                    got = _repo_files(proj, f'ftp://ftp.jpostdb.org/{proj}')
            except Exception as error:   # API or listing unavailable now: retried on the next `plan`
                log(f'{proj}: file list unavailable ({error}); left out of this plan')
                continue
            files += got
            have.add(proj)
        mine = [f for f in files if f['studies'] == proj]
        raw = [f for f in mine if 'RAW' in str(f['categories'])]
        readable = [f for f in raw if not f['filename'].lower().endswith(('.wiff', '.wiff.scan', '.wiff2'))]
        ref = p['reference']
        if not raw or not readable or not ref:
            reason = ('no RAW files in the deposit' if not raw else
                      'SCIEX wiff only (no Linux converter)' if not readable else 'species without a reference proteome')
            out = STORE / 'prepared_ms_uniform' / proj
            if not (out / 'done.json').exists() and not (out / 'unsupported.json').exists():
                save_json(out / 'unsupported.json', {'project': proj, 'unsupported': [{'reason': reason}],
                                                     'note': 'Recorded at plan time by pf_store.py; kept as a recorded gap.',
                                                     'files_in_deposit': len(mine)})
            unsupported.append(proj)
            continue
        host = SPECIES[ref]['host']
        keep.append({'project': proj, 'raw_bytes': sum(int(f.get('declared_bytes') or 0) for f in raw),
                     'species': p['species'], 'reference': ref, 'modality': p['modality'], 'source': p['source'],
                     'fasta': str(REFROOT / ref / 'ms_fasta' / f'parascape_ms_{ref}_{host}_contaminants.fasta')})
    save_json(plan_path, {'all_source_files': files, 'built': time.strftime('%Y-%m-%dT%H:%M:%S'),
                          'note': 'Plasmodium tier-1 MS projects (PRIDE API v3, MassIVE and jPOST FTP listings)'})
    save_json(STORE / 'processing_audit/pride_ms_uniform_selection.json',
              {'keep': keep, 'unsupported_at_plan': unsupported,
               'rule': 'Plasmodium tier-1 proteomics (queue_order.tsv order) with instrument files the uniform search reads; '
                       'per-project FASTA = species proteome + its host + contaminants'})
    log(f'MS plan: {len(keep)} projects to search, {len(unsupported)} recorded unsupported')


# ------------------------------------------------------------------------------------------------ fetch
def _geo_dir(acc: str) -> str:
    stub = acc[:-3] + 'nnn' if len(acc) > 6 else 'GSEnnn'
    return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{acc}'


def resolve(item: dict) -> list[tuple[str, str, int | None]]:
    """[(url, relative path, size or None)] for one table/array dataset."""
    acc, src, url = item['accession'], item['source'], item['test_url']
    if src == 'GEO' or (url and '/geo/series/' in url and acc.startswith('GSE')):
        out = []
        for sub in ('matrix', 'suppl'):
            try:
                names = list_http(f'{_geo_dir(acc)}/{sub}/')
            except Exception:
                continue
            out += [(f'{_geo_dir(acc)}/{sub}/{n}', f'{sub}/{n}', None) for n in names if not n.endswith('/')]
        if not out and url:
            out = [(url, url.rsplit('/', 1)[1], None)]
        return out
    if src == 'ArrayExpress':
        folder = url.rsplit('/', 1)[0] if url else ''
        if folder:
            root = 'ftp://' + folder.split('://', 1)[1]
            return [(u, urllib.parse.unquote(u[len(root) + 1:]), s) for u, s in walk_ftp(root, 2)]
    if src == 'MetaboLights':
        root = f'ftp://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/{acc}'
        # metadata and result tables (i_/s_/a_/m_ files, mhd.json); raw instrument folders are not fetched (no
        # Toxoplasma metabolomics processing to feed)
        return [(f'{root}/{n}', n, s) for n, is_dir, s in list_ftp(root) if not is_dir]
    if src == 'Metabolomics Workbench':
        base = f'https://www.metabolomicsworkbench.org/rest/study/study_id/{acc}'
        return [(f'{base}/{k}', f'{acc}_{k}.json', None) for k in ('summary', 'factors', 'data', 'metabolites')]
    if src == 'MassIVE':
        root = re.sub(r'(/' + acc + r')/.*$', r'\1', url)
        return [(u, urllib.parse.unquote(u[len(root) + 1:]), s) for u, s in walk_ftp(root)]
    if src == 'STRING':
        taxon = acc.split(':', 1)[1]
        base = 'https://stringdb-downloads.org/download'
        return [(f'{base}/{k}.v12.0/{taxon}.{k}.v12.0.txt.gz', f'{taxon}.{k}.v12.0.txt.gz', None)
                for k in ('protein.links.detailed', 'protein.info', 'protein.aliases')]
    if src == 'AlphaFold DB':
        if url.endswith('.tar'):
            return [(url, url.rsplit('/', 1)[1], None)]
        return [('alphafold-proteome:' + acc, f'{acc}_alphafold_v6_cif.tar', None)]
    if 'query-api.iedb.org' in url:
        return [('iedb:' + url, f'{acc}.jsonl.gz', None)]
    if 'plasmogem' in url:
        return [('plasmogem:' + url, f'{acc}.jsonl.gz', None)]
    if 'europepmc' in url and url.endswith('/supplementaryFiles'):
        return [(url, f'{acc}_supplementary_files.zip', None)]
    return [(url, (urllib.parse.unquote(url.rsplit('/', 1)[1]) or acc).split('?')[0][:150] or acc, None)] if url else []


def _paged_json(kind: str, url: str, dest: Path) -> dict:
    """IEDB (PostgREST, offset paging) or PlasmoGEM (one record per gene) into gzipped JSON lines."""
    n = 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + '.part')
    with gzip.open(part, 'wt') as out:
        if kind == 'iedb':
            offset, step = 0, 5000
            while True:
                sep = '&' if '?' in url else '?'
                with urllib.request.urlopen(f'{url}{sep}limit={step}&offset={offset}', timeout=300) as r:
                    rows = json.loads(r.read())
                for row in rows:
                    out.write(json.dumps(row) + '\n')
                n += len(rows)
                if len(rows) < step:
                    break
                offset += step
                time.sleep(1)
        else:   # PlasmoGEM: the gene list, then each gene's record (and phenotypes when the URL asks for them)
            base = url.split('/genes/')[0] + '/genes'
            with urllib.request.urlopen(base, timeout=300) as r:
                genes = json.loads(r.read())
            ids = [g.get('id') or g.get('gene_id') or g.get('pbanka_id') or g for g in (genes if isinstance(genes, list) else genes.get('genes', []))]
            suffix = '/phenotypes' if url.endswith('/phenotypes') else ''
            for gid in ids:
                for attempt in range(3):
                    try:
                        with urllib.request.urlopen(f'{base}/{gid}{suffix}', timeout=120) as r:
                            out.write(json.dumps({'gene': gid, 'record': json.loads(r.read())}) + '\n')
                        n += 1
                        break
                    except Exception:
                        time.sleep(5)
                time.sleep(0.2)
    part.replace(dest)
    return {'name': dest.name, 'url': url, 'records': n, 'bytes': dest.stat().st_size, 'sha256': sha256(dest),
            'fetched': time.strftime('%Y-%m-%dT%H:%M:%S%z')}


def _alphafold_proteome(proteome: str, dest: Path) -> dict:
    """AlphaFold DB has a proteome archive only for P. falciparum 3D7; other species are fetched model by model
    (UniProt proteome member list, then AF-<acc>-F1-model_v6.cif) into one tar."""
    with urllib.request.urlopen(f'https://rest.uniprot.org/uniprotkb/stream?query=proteome:{proteome}&format=list',
                                timeout=600) as r:
        accs = r.read().decode().split()
    tmp = WORK / 'alphafold_tmp' / proteome
    tmp.mkdir(parents=True, exist_ok=True)
    def one(acc):
        f = tmp / f'AF-{acc}-F1-model_v6.cif'
        if f.exists():
            return None
        for attempt in range(3):
            try:
                subprocess.run(['curl', '-fsS', '-m', '120', '-o', str(f) + '.part',
                                f'https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.cif'], check=True, capture_output=True)
                os.replace(str(f) + '.part', f)
                return None
            except subprocess.CalledProcessError as error:
                Path(str(f) + '.part').unlink(missing_ok=True)
                if b'404' in (error.stderr or b''):
                    break                     # no model for this entry
                time.sleep(5)
        return acc

    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=6) as pool:   # ~5,000 small files per proteome
        missing = [a for a in pool.map(one, accs) if a]
    part = dest.with_name(dest.name + '.part')
    with tarfile.open(part, 'w') as t:
        for f in sorted(tmp.glob('*.cif')):
            t.add(f, arcname=f.name)
    part.replace(dest)
    shutil.rmtree(tmp, ignore_errors=True)
    return {'name': dest.name, 'url': f'https://alphafold.ebi.ac.uk/files/ (UniProt proteome {proteome})',
            'records': len(accs) - len(missing), 'not_in_alphafold': missing, 'bytes': dest.stat().st_size,
            'sha256': sha256(dest), 'fetched': time.strftime('%Y-%m-%dT%H:%M:%S%z')}


def fetch_one(item: dict) -> dict:
    sub = 'arrays' if item['kind'] == 'array' else 'tables'
    out = STORE / sub / re.sub(r'[^A-Za-z0-9_.:-]', '_', item['accession']).replace(':', '_')
    done = out / 'done.json'
    if done.exists():
        return json.loads(done.read_text())
    files = resolve(item)
    if not files:
        raise RuntimeError('no downloadable files resolved')
    receipts = []
    for url, rel, size in files:
        rel = rel.lstrip('/').replace('..', '_')
        dest = out / 'files' / rel
        if dest.exists() and (out / 'files.partial.json').exists():
            prev = {x['name']: x for x in json.loads((out / 'files.partial.json').read_text())}
            if rel in prev:
                receipts.append(prev[rel])
                continue
        if url.startswith(('iedb:', 'plasmogem:')):
            kind, real = url.split(':', 1)
            rec = _paged_json(kind, real, dest)
        elif url.startswith('alphafold-proteome:'):
            dest.parent.mkdir(parents=True, exist_ok=True)
            rec = _alphafold_proteome(url.split(':', 1)[1], dest)
        else:
            rec = download(url, dest, size)
        rec['name'] = rel
        receipts.append(rec)
        save_json(out / 'files.partial.json', receipts)
    record = {**{k: item[k] for k in ('accession', 'kind', 'source', 'modality', 'species', 'title')},
              'files': receipts, 'n_files': len(receipts), 'bytes': sum(x['bytes'] for x in receipts),
              'finished': time.strftime('%Y-%m-%dT%H:%M:%S%z'), 'processing': 'downloaded with checksums only (instruction 109)',
              'source_sha256': sha256(Path(__file__))}
    save_json(done, record)
    (out / 'files.partial.json').unlink(missing_ok=True)
    return record


def fetch_loop() -> None:
    state = Path.home() / '.local/state/parascape-pf-tables'
    state.mkdir(parents=True, exist_ok=True)
    while True:
        items = [json.loads(l) for l in (STORE / 'catalogue/fetch_list.jsonl').read_text().splitlines() if l.strip()]
        fails = json.loads((state / 'failures.json').read_text()) if (state / 'failures.json').exists() else {}
        pending = 0
        for i, item in enumerate(items):
            sub = 'arrays' if item['kind'] == 'array' else 'tables'
            if (STORE / sub / re.sub(r'[^A-Za-z0-9_.:-]', '_', item['accession']).replace(':', '_') / 'done.json').exists():
                continue
            f = fails.get(item['accession'], {})
            if f.get('count', 0) >= 5 or f.get('retry_at', 0) > time.time():
                pending += f.get('count', 0) < 5
                continue
            save_json(state / 'status.json', {'phase': 'fetching', 'accession': item['accession'], 'index': i,
                                              'total': len(items), 'updated': time.strftime('%Y-%m-%dT%H:%M:%S')})
            try:
                rec = fetch_one(item)
                log(f"{item['accession']}: {rec['n_files']} files, {rec['bytes'] / 1e6:.1f} MB")
                fails.pop(item['accession'], None)
            except Exception as error:
                n = f.get('count', 0) + 1
                fails[item['accession']] = {'count': n, 'error': str(error)[:500], 'retry_at': time.time() + 3600 * n,
                                            'when': time.strftime('%Y-%m-%dT%H:%M:%S')}
                log(f"{item['accession']}: FAILED ({n}/5) {str(error)[:300]}")
                pending += n < 5
            save_json(state / 'failures.json', fails)
        gave_up = sorted(k for k, v in fails.items() if v.get('count', 0) >= 5)
        if not pending:
            save_json(state / 'status.json', {'phase': 'complete', 'total': len(items), 'gave_up': gave_up,
                                              'updated': time.strftime('%Y-%m-%dT%H:%M:%S')})
            log(f'fetch list done ({len(gave_up)} gave up after 5 attempts)')
            return
        save_json(state / 'status.json', {'phase': 'waiting_for_retries', 'pending_retries': pending, 'gave_up': gave_up,
                                          'total': len(items), 'updated': time.strftime('%Y-%m-%dT%H:%M:%S')})
        time.sleep(900)


# ------------------------------------------------------------------------------------------------ chromatin
def chromatin_loop() -> None:
    """Studies in queue order, one at a time, inside the Plasmodium slice (no sched: the slice is the cap).
    run_study.py is the Toxoplasma driver; the reference, output root and scratch come from the environment."""
    state = Path.home() / '.local/state/parascape-pf-chromatin'
    state.mkdir(parents=True, exist_ok=True)
    scratch = WORK / 'chromatin_scratch'
    scratch.mkdir(parents=True, exist_ok=True)
    (STORE / 'chromatin').mkdir(parents=True, exist_ok=True)     # run_study.py checks NAS space on it first
    # ENA's portal answered HTTP 500 for whole minutes on 2026-12-04: eight attempts, hours apart, before giving up.
    while True:
        rows = list(csv.DictReader(open(STORE / 'catalogue/chromatin_studies.tsv'), delimiter='\t'))
        fails = json.loads((state / 'failures.json').read_text()) if (state / 'failures.json').exists() else {}
        left = 0
        for i, row in enumerate(rows):
            st = row['study']
            if (STORE / 'chromatin' / st / 'done.json').exists():
                continue
            f = fails.get(st, {})
            if f.get('count', 0) >= 8 or f.get('retry_at', 0) > time.time():
                left += f.get('count', 0) < 8
                continue
            ref = REFROOT / row['reference'] / 'bowtie2'
            env = {**os.environ, 'PARASCAPE_CHROMATIN_REF': str(ref), 'PARASCAPE_CHROMATIN_INDEX': str(ref / row['reference']),
                   'PARASCAPE_CHROMATIN_OUTROOT': str(STORE / 'chromatin'), 'PARASCAPE_CHROMATIN_SCRATCH': str(scratch),
                   'PARASCAPE_CHROMATIN_THREADS': str(THREADS)}
            save_json(state / 'status.json', {'phase': 'processing', 'study': st, 'index': i, 'total': len(rows),
                                              'updated': time.strftime('%Y-%m-%dT%H:%M:%S')})
            with open(scratch / f'full_{st}.log', 'a') as logf:
                r = subprocess.run([CHROM_PY, '-u', CHROMATIN_SCRIPTS / 'run_study.py', st, 'manifest', 'download', 'align',
                                    'peaks', 'genes', 'publish'], env=env, stdout=logf, stderr=subprocess.STDOUT)
            if r.returncode == 0 and (STORE / 'chromatin' / st / 'done.json').exists():
                log(f'{st}: chromatin done')
                fails.pop(st, None)
            else:
                n = f.get('count', 0) + 1
                fails[st] = {'count': n, 'code': r.returncode, 'retry_at': time.time() + 3600 * n,
                             'when': time.strftime('%Y-%m-%dT%H:%M:%S'), 'log': str(scratch / f'full_{st}.log')}
                log(f'{st}: chromatin FAILED rc={r.returncode} ({n}/8), log {scratch}/full_{st}.log')
                left += n < 8
            save_json(state / 'failures.json', fails)
        if not left:
            save_json(state / 'status.json', {'phase': 'complete', 'total': len(rows),
                                              'gave_up': sorted(k for k, v in fails.items() if v.get('count', 0) >= 8),
                                              'updated': time.strftime('%Y-%m-%dT%H:%M:%S')})
            return
        time.sleep(1800)


# ------------------------------------------------------------------------------------------------ progress
def progress() -> dict:
    """Tier-1 datasets done / total by modality, from the done.json / unsupported.json markers in the store."""
    man = list(csv.DictReader(open(STORE / 'catalogue/tier1_manifest.tsv'), delimiter='\t'))
    plan_rows = [json.loads(l) for l in (STORE / 'catalogue/plan.jsonl').read_text().splitlines() if l.strip()]
    runs = {}
    for r in plan_rows:
        runs.setdefault(r['study'], []).append(r['run_accession'])
    by_mod, by_kind, runs_done = {}, {}, 0
    for r in plan_rows:
        runs_done += (STORE / 'rnaseq' / r['study'] / r['run_accession'] / 'done.json').exists()
    for e in man:
        k, acc = e['kind'], e['accession']
        if k == 'rnaseq':
            ok = (not int(e.get('waiting') or 0) and bool(runs.get(acc))
                  and all((STORE / 'rnaseq' / acc / run / 'done.json').exists() for run in runs[acc]))
        elif k == 'ms':
            d = STORE / 'prepared_ms_uniform' / acc
            ok = (d / 'done.json').exists() or (d / 'unsupported.json').exists()
        elif k == 'chromatin':
            ok = (STORE / 'chromatin' / acc / 'done.json').exists()
        elif k in ('table', 'array'):
            sub = 'arrays' if k == 'array' else 'tables'
            ok = (STORE / sub / re.sub(r'[^A-Za-z0-9_.:-]', '_', acc).replace(':', '_') / 'done.json').exists()
        else:
            ok = None    # deferred / in_toxo_store: not counted as work for this queue
        m = by_mod.setdefault(e['modality'], [0, 0, 0])
        kk = by_kind.setdefault(k, [0, 0])
        if ok is None:
            m[2] += 1
        else:
            m[0] += bool(ok)
            m[1] += 1
            kk[0] += bool(ok)
        kk[1] += 1
    total = sum(v[1] for v in by_mod.values())
    done = sum(v[0] for v in by_mod.values())
    out = {'tier': TIER, 'datasets': len(man), 'queued': total, 'done': done, 'rna_runs_done': runs_done,
           'rna_runs_planned': len(plan_rows), 'by_kind': by_kind, 'by_modality': by_mod,
           'updated': time.strftime('%Y-%m-%dT%H:%M:%S')}
    save_json(STORE / 'progress.json', out)
    return out


def progress_line(p: dict) -> str:
    kinds = ', '.join(f'{k} {v[0]}/{v[1]}' for k, v in sorted(p['by_kind'].items()) if k not in ('deferred', 'in_toxo_store'))
    other = ', '.join(f'{k} {v[1]}' for k, v in sorted(p['by_kind'].items()) if k in ('deferred', 'in_toxo_store'))
    return (f"Pf tier{p['tier']} {p['done']}/{p['queued']} datasets ({kinds}; RNA runs {p['rna_runs_done']}/{p['rna_runs_planned']})"
            + (f'; not queued: {other}' if other else ''))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('references')
    r.add_argument('names', nargs='*', default=[], help=', '.join(SPECIES))
    sub.add_parser('plan')
    sub.add_parser('fetch')
    sub.add_parser('chromatin')
    p = sub.add_parser('progress')
    p.add_argument('--json', action='store_true')
    p.add_argument('--by-modality', action='store_true')
    a = ap.parse_args(argv)
    if a.cmd == 'references':
        unknown = set(a.names) - set(SPECIES)
        if unknown:
            ap.error(f'unknown reference names {sorted(unknown)}; known: {", ".join(SPECIES)}')
        references(a.names)
    elif a.cmd == 'plan':
        plan()
    elif a.cmd == 'fetch':
        fetch_loop()
    elif a.cmd == 'chromatin':
        chromatin_loop()
    else:
        pr = progress()
        if a.json:
            print(json.dumps(pr, indent=1))
        else:
            print(progress_line(pr))
            if a.by_modality:
                for m, (d, t, n) in sorted(pr['by_modality'].items()):
                    print(f'  {m}: {d}/{t}' + (f' (+{n} not queued)' if n else ''))
    return 0


if __name__ == '__main__':
    sys.exit(main())
