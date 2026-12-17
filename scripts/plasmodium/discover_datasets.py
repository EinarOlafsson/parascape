#!/usr/bin/env python3
"""Find every public, downloadable Plasmodium dataset (NCBI taxon 5820 and below) for every modality.

Built on the Toxoplasma discovery watchdog (scripts/discovery/discover.py): its HTTP helper, ENA field set,
assay classifier (`ena_type`), MS classifier (`ms_type`), FTP lister and "what ParaScape already holds"
loader are imported, not copied. This script adds the taxon parameter (default 5820, the whole genus) and the
sources the watchdog does not cover (GEO arrays, ArrayExpress, MetaboLights, Metabolomics Workbench,
AlphaFold DB, STRING, OrthoMCL, Ensembl Protists, key-paper supplements).

A dataset is "ok" only when real bytes of one of its data files came back (a 64 kB range request).
Nothing is downloaded in bulk and no plan, queue or selection is touched. Every API answer is cached under
--out/cache, so a rerun re-uses it (--refresh re-queries).

  python3 scripts/plasmodium/discover_datasets.py [--taxon 5820] [--out DIR] [--refresh] [--no-test]
"""
import argparse, collections, csv, gzip, hashlib, html, importlib.util, json, os, re, subprocess, sys, tempfile, threading, time, urllib.parse
from concurrent.futures import ThreadPoolExecutor
from datetime import date

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
_spec = importlib.util.spec_from_file_location('parascape_discovery', os.path.join(REPO, 'scripts', 'discovery', 'discover.py'))
disc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(disc)

UA = disc.UA
csv.field_size_limit(1 << 30)
OUT_DEFAULT = '/media/carruthers/mnt2/parascape/plasmodium/discovery'
EXCLUDED_STRATEGIES = ('WGS', 'AMPLICON', 'Targeted-Capture', 'WGA', 'WXS')
TEST_BYTES = 65536

# ----------------------------------------------------------------------------------------------- classification
RODENT = {'berghei', 'yoelii', 'chabaudi', 'vinckei'}


def species_name(sci):
    """'Plasmodium falciparum 3D7' -> 'P. falciparum'; 'Plasmodium sp.' stays as the genus."""
    w = (sci or '').replace('[', '').replace(']', '').split()
    if len(w) >= 2 and w[0] == 'Plasmodium' and w[1] not in ('sp.', 'sp', 'spp.', 'cf.'):
        return 'P. ' + w[1].lower()
    if w and w[0] == 'Plasmodium':
        return 'Plasmodium sp.'
    return sci or 'unknown'


def species_group(sp):
    s = sp.replace('P. ', '')
    if s == 'falciparum':
        return 'P. falciparum'
    if s == 'vivax':
        return 'P. vivax'
    if s in RODENT:
        return 'rodent'
    return 'other'


# ENA assay label (from disc.ena_type) -> (modality, assay)
ENA_MODALITY = {'RNA-seq': ('bulk RNA-seq', 'RNA-seq'), 'small-RNA-seq': ('bulk RNA-seq', 'small/ncRNA-seq'),
                'single-cell': ('single-cell RNA-seq', 'scRNA-seq'), 'Ribo-seq': ('ribosome profiling', 'Ribo-seq'),
                'RIP/CLIP/MeRIP': ('RIP/CLIP-seq', 'RIP/CLIP/MeRIP'), 'ChIP-seq': ('chromatin', 'ChIP-seq'),
                'ATAC-seq': ('chromatin', 'ATAC-seq'), 'MNase-seq': ('chromatin', 'MNase-seq'), 'Hi-C': ('chromatin', 'Hi-C'),
                'chromatin-accessibility': ('chromatin', 'DNase/FAIRE'), 'CUT&Tag/CUT&RUN': ('chromatin', 'CUT&RUN/CUT&Tag'),
                'DNA-methylation': ('DNA methylation', 'bisulfite/MeDIP')}

SCREEN_RX = re.compile(r'PlasmoGEM|bar-?seq|piggy ?bac|saturation mutagenesis|transposon|insertional mutagen|essential genome|'
                       r'knock-?out (screen|librar|pool)|pooled (screen|knock|mutant|gene)|CRISPR[- ](screen|librar)|genetic screen|'
                       r'barcoded (mutant|knock|vector|parasite|line)|mutant (pool|librar)|gene deletion (screen|pool)|'
                       r'reverse genetic screen|Tn-?seq|TraDIS|mutagenesis screen|(phenotypic|functional) screen of', re.I)


def ena_modality(r):
    """Modality and assay of one ENA run row (a dict with library_strategy/library_source/study_title)."""
    st, title = r.get('library_strategy', ''), r.get('study_title', '')
    if st == 'Tn-Seq' or (SCREEN_RX.search(title) and st in ('OTHER', 'AMPLICON', 'WGS', 'Targeted-Capture') + EXCLUDED_STRATEGIES):
        return 'genetic screen', st
    if st in EXCLUDED_STRATEGIES:
        return 'population genomics (DNA)', st
    t = disc.ena_type(r)
    if t in ENA_MODALITY:
        return ENA_MODALITY[t]
    if 'TRANSCRIPTOMIC' in r.get('library_source', ''):
        return 'bulk RNA-seq', st
    return 'other sequencing', st


def ms_modality(text):
    """Proteomics sub-modality of a mass-spectrometry project from its title/description; metabolomics if not protein."""
    t = disc.ms_type(text)
    if t is None:
        return 'metabolomics/lipidomics'
    if t == 'XL-MS':
        return 'proteomics: crosslinking MS'
    if re.search(r'LOPIT|spatial proteom|subcellular (proteom|fractionation|locali[sz]ation)|organelle proteom', text, re.I):
        return 'proteomics: spatial/LOPIT'
    if t in ('BioID/proximity', 'IP-MS/pull-down'):
        return 'proteomics: IP/pull-down/proximity'
    if t == 'PTM-proteomics':
        return 'proteomics: PTM'
    if re.search(r'secretom|exported protein|extracellular vesicle|exosome|secreted protein', text, re.I):
        return 'proteomics: secretome/EV'
    return 'proteomics: whole proteome'


GEO_ARRAY = [('Expression profiling by array', 'microarray', 'expression array'),
             ('Non-coding RNA profiling by array', 'microarray', 'ncRNA array'),
             ('Genome binding/occupancy profiling by array', 'chromatin', 'ChIP-chip'),
             ('Methylation profiling by array', 'DNA methylation', 'methylation array'),
             ('Genome variation profiling by array', 'population genomics (DNA)', 'CGH/variation array'),
             ('SNP genotyping by SNP array', 'population genomics (DNA)', 'SNP array'),
             ('Protein profiling by protein array', 'microarray', 'protein array')]
GEO_SEQ = [('Expression profiling by high throughput sequencing', 'bulk RNA-seq', 'RNA-seq'),
           ('Non-coding RNA profiling by high throughput sequencing', 'bulk RNA-seq', 'small/ncRNA-seq'),
           ('Genome binding/occupancy profiling by high throughput sequencing', 'chromatin', 'ChIP-seq'),
           ('Methylation profiling by high throughput sequencing', 'DNA methylation', 'bisulfite/MeDIP'),
           ('Genome variation profiling by high throughput sequencing', 'population genomics (DNA)', 'WGS'),
           ('Other', 'other sequencing', 'other')]


def geo_modalities(gdstype):
    """[(modality, assay, is_array)] for a GEO series type string ('A; B')."""
    out = []
    for part in [p.strip() for p in (gdstype or '').split(';') if p.strip()]:
        hit = next(((m, a, True) for k, m, a in GEO_ARRAY if part == k), None) or next(((m, a, False) for k, m, a in GEO_SEQ if part == k), None)
        out.append(hit or ('other sequencing' if 'sequencing' in part else 'microarray', part, 'array' in part))
    return out


def probe_verdict(code, got, head, url, rc=0):
    """Status of one range request: ('ok'|'needs login'|'not downloadable', reason)."""
    name = url.split('?')[0].lower()
    if code in ('401', '403'):
        return 'needs login', f'http {code}'
    if got <= 0:
        return 'not downloadable', f'http {code} curl rc={rc}, 0 bytes'
    if url.startswith('http') and code not in ('200', '206'):
        return 'not downloadable', f'http {code}'
    if re.search(rb'<html|<!doctype html', head[:400].lower()) and not name.endswith(('.html', '.htm')):
        if re.search(rb'log ?in|sign ?in', head.lower()):
            return 'needs login', 'login page'
        return 'not downloadable', 'html page instead of data'
    if re.search(rb'errorBean|<error>|not open access|"error"\s*:', head[:600]):
        return 'not downloadable', 'error response instead of data'
    if name.endswith('.gz') and head[:2] != b'\x1f\x8b':
        return 'not downloadable', f'bad gzip magic {head[:4].hex()}'
    return 'ok', f'{got} bytes'


# ----------------------------------------------------------------------------------------------- polite HTTP with cache
class Net:
    def __init__(self, cache, refresh=False, min_interval=0.34):
        self.cache, self.refresh, self.gap = cache, refresh, min_interval
        self.last = collections.defaultdict(float); self.lock = threading.Lock(); self.hlocks = collections.defaultdict(threading.Lock)
        os.makedirs(cache + '/http', exist_ok=True); os.makedirs(cache + '/probe', exist_ok=True)

    def wait(self, url):
        host = urllib.parse.urlsplit(url).netloc
        with self.lock:
            hl = self.hlocks[host]
        with hl:
            d = self.last[host] + self.gap - time.time()
            if d > 0:
                time.sleep(d)
            self.last[host] = time.time()

    def _key(self, url, params):
        u = url + ('?' + urllib.parse.urlencode(params) if params else '')
        return u, hashlib.sha1(u.encode()).hexdigest()

    def get(self, url, params=None, json_=True, timeout=300):
        u, k = self._key(url, params)
        p = f'{self.cache}/http/{k}'
        if not self.refresh and os.path.exists(p):
            b = open(p, 'rb').read()
        else:
            self.wait(u)
            b = disc.http(u, timeout=timeout, retries=3, pause=0)
            with open(p + '.tmp', 'wb') as f:
                f.write(b)
            os.replace(p + '.tmp', p)
        return json.loads(b) if json_ else b

    def probe(self, url, n=TEST_BYTES):
        """64 kB range request; cached verdict dict (status, reason, total_bytes)."""
        _, k = self._key(url, None)
        p = f'{self.cache}/probe/{k}.json'
        if not self.refresh and os.path.exists(p):
            return json.load(open(p))
        self.wait(url)
        fd, tmp = tempfile.mkstemp(prefix='probe_', dir=self.cache); os.close(fd)
        hdr = tmp + '.h'
        try:
            cmd = ['curl', '-sS', '-L', '-A', UA, '-r', f'0-{n - 1}', '--connect-timeout', '25', '--max-time', '120',
                   '-D', hdr, '-o', tmp, '-w', '%{http_code}', url]
            if 'massive' in url:
                cmd[1:1] = ['--ssl-reqd', '-k']
            pr = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
            got = os.path.getsize(tmp); head = open(tmp, 'rb').read(512)
            h = open(hdr, errors='replace').read() if os.path.exists(hdr) else ''
            status, reason = probe_verdict(pr.stdout.strip(), got, head, url, pr.returncode)
            m = re.findall(r'(?im)^content-range:\s*bytes \d+-\d+/(\d+)', h) or re.findall(r'(?im)^content-length:\s*(\d+)', h)
            tot = int(m[-1]) if m else None
            if url.startswith('ftp') and status != 'ok' and pr.returncode:
                reason += ' ' + pr.stderr.strip()[:120]
            v = dict(status=status, reason=reason, total_bytes=tot, date=date.today().isoformat())
        except Exception as e:
            v = dict(status='not downloadable', reason=repr(e)[:200], total_bytes=None, date=date.today().isoformat())
        finally:
            for f in (tmp, hdr):
                try:
                    os.remove(f)
                except OSError:
                    pass
        if 'timed out' not in v['reason']:
            json.dump(v, open(p, 'w'))
        return v


def rec(**k):
    base = dict(modality='', assay='', species='', species_all='', species_group='', source='', accession='', other_ids='',
                title='', n_samples='', total_bytes='', first_file_url_tested='', status='not tested', status_detail='',
                pmid='', already_in_parascape='no', first_public='', excluded='', _test_urls=[])
    base.update(k)
    return base


# ----------------------------------------------------------------------------------------------- ENA
ENA_FULL = disc.ENA_FIELDS + ',library_selection,submitted_ftp,submitted_bytes,sra_ftp,sra_bytes'
ENA_MIN = 'run_accession,study_accession,secondary_study_accession,tax_id,scientific_name,library_strategy,library_source,fastq_bytes,first_public,study_title'


def ena_table(net, key, query, fields):
    p = f'{net.cache}/ena_{key}.tsv'
    if net.refresh or not os.path.exists(p):
        net.wait('https://www.ebi.ac.uk/')
        C = {'ena': {'base': 'https://www.ebi.ac.uk/ena/portal/api'}, 'retries': 4, 'pause_s': 0.4}
        disc.ena_query(C, query, fields, p)
    return p


def rows(p):
    with open(p, encoding='utf-8', errors='replace', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def run_files(r):
    """[(https url, bytes)] for one ENA run: fastq, else submitted, else SRA files."""
    for col, bcol in (('fastq_ftp', 'fastq_bytes'), ('submitted_ftp', 'submitted_bytes'), ('sra_ftp', 'sra_bytes')):
        u = [x for x in (r.get(col) or '').split(';') if x]
        if u:
            b = (r.get(bcol) or '').split(';')
            return [('https://' + x if not x.startswith('http') else x, int(b[i]) if i < len(b) and b[i].isdigit() else 0) for i, x in enumerate(u)]
    return []


def ena_study_records(groups, title_of):
    """groups: {(study, modality): [run rows with '_assay']} -> dataset records (one per study x modality)."""
    out = []
    for (study, mod), rs in groups.items():
        assay = ';'.join(a for a, _ in collections.Counter(r.get('_assay', '') for r in rs).most_common())
        sp = collections.Counter(species_name(r['scientific_name']) for r in rs)
        files = [f for r in rs for f in run_files(r)]
        cands = sorted((f for f in files if f[1] >= TEST_BYTES), key=lambda f: f[1]) or sorted(files, key=lambda f: -f[1])
        out.append(rec(modality=mod, assay=assay, species=sp.most_common(1)[0][0], species_all=';'.join(s for s, _ in sp.most_common()),
                       source='ENA', accession=study, other_ids=rs[0].get('secondary_study_accession', ''), title=title_of.get(study, ''),
                       n_samples=len(rs), total_bytes=sum(f[1] for f in files) or sum(int(b) for r in rs for b in (r.get('fastq_bytes') or '').split(';') if b.isdigit()), first_public=min(r['first_public'] for r in rs),
                       _test_urls=[c[0] for c in cands[:2]], _runs={r['run_accession'] for r in rs}))
    return out


def collect_ena(net, taxon):
    q_omic = f'tax_tree({taxon}) AND ' + ' AND '.join(f'library_strategy!="{s}"' for s in EXCLUDED_STRATEGIES)
    q_gen = f'tax_tree({taxon}) AND (' + ' OR '.join(f'library_strategy="{s}"' for s in EXCLUDED_STRATEGIES) + ')'
    p1 = ena_table(net, f'{taxon}_omic', q_omic, ENA_FULL)
    disc.log('ENA omics table', p1)
    p2 = ena_table(net, f'{taxon}_genomic', q_gen, ENA_MIN)
    disc.log('ENA genomic table', p2)
    groups = collections.defaultdict(list); titles = {}; syn = collections.defaultdict(list)
    for r in rows(p1):
        m, r['_assay'] = ena_modality(r)
        r['study_accession'] = r['study_accession'] or r.get('secondary_study_accession') or 'run:' + r['run_accession']
        # Simulated reads measure nothing: PRJNA1372697 is 40 runs of SYNTHETIC RNA-seq, 28 of them
        # not P. falciparum, and every one mapped 0 reads against Pf3D7 (2026-12-17).
        dest = syn if 'SYNTHETIC' in r.get('library_source', '') else groups
        dest[(r['study_accession'], m)].append(r)
        titles[r['study_accession']] = r['study_title']
    gen = collections.defaultdict(list); screen_studies = set()
    for r in rows(p2):
        m, r['_assay'] = ena_modality(r)
        r['study_accession'] = r['study_accession'] or r.get('secondary_study_accession') or 'run:' + r['run_accession']
        titles[r['study_accession']] = r['study_title']
        if m == 'genetic screen':
            screen_studies.add(r['study_accession'])
        else:
            gen[(r['study_accession'], m)].append(r)
    if screen_studies:   # full fields (file URLs) only for the few screen studies hidden among genomic runs
        ss = sorted(screen_studies)
        for i in range(0, len(ss), 40):
            p = ena_table(net, f'{taxon}_screens_{i}', f'tax_tree({taxon}) AND (' + ' OR '.join(f'study_accession={s}' for s in ss[i:i + 40]) + ')', ENA_FULL)
            for r in rows(p):
                if r['library_strategy'] in EXCLUDED_STRATEGIES:
                    r['_assay'] = r['library_strategy']
                    groups[(r['study_accession'], 'genetic screen')].append(r)
    included = ena_study_records(groups, titles)
    excluded = ena_study_records(gen, titles)
    for e in excluded:
        e['excluded'] = 'population genomics (DNA resequencing)'; e['_test_urls'] = []
    simulated = ena_study_records(syn, titles)
    for e in simulated:
        e['excluded'] = 'simulated reads (synthetic library)'; e['_test_urls'] = []
    excluded += simulated
    disc.log(f'ENA: {len(included)} included study x modality, {len(excluded)} studies excluded '
             f'({len(simulated)} of them simulated reads)')
    return included, excluded


def collect_ena_host_only(net, taxon):
    kw = ['plasmodium', 'malaria', 'falciparum', 'berghei', 'yoelii', 'vivax', 'knowlesi', 'chabaudi', 'gametocyte', 'sporozoite']
    tq = ' OR '.join(f'study_title="*{w}*"' for w in kw)
    q = f'({tq}) AND NOT tax_tree({taxon}) AND (library_source="TRANSCRIPTOMIC" OR library_source="TRANSCRIPTOMIC SINGLE CELL" OR ' \
        + ' OR '.join(f'library_strategy="{s}"' for s in ('ChIP-Seq', 'ATAC-seq', 'Bisulfite-Seq', 'Hi-C', 'RIP-Seq', 'Ribo-Seq')) + ')'
    p = ena_table(net, f'{taxon}_hostonly', q, ENA_MIN)
    g = collections.defaultdict(list); titles = {}
    for r in rows(p):
        m, r['_assay'] = ena_modality(r)
        g[(r['study_accession'], m)].append(r); titles[r['study_accession']] = r['study_title']
    out = ena_study_records(g, titles)
    for e in out:
        e['excluded'] = 'host/vector only (no Plasmodium reads)'; e['species_group'] = 'host'; e['_test_urls'] = []
        e['species'] = e['species_all'].split(';')[0]
    return out


# ----------------------------------------------------------------------------------------------- GEO
EU = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'


def collect_geo(net, taxon):
    s = net.get(EU + 'esearch.fcgi', {'db': 'gds', 'term': f'txid{taxon}[Organism:exp] AND gse[ETYP]', 'retmax': 10000, 'retmode': 'json', 'tool': 'parascape_discovery'})
    ids = s['esearchresult']['idlist']; out = {}
    for i in range(0, len(ids), 150):
        d = net.get(EU + 'esummary.fcgi', {'db': 'gds', 'id': ','.join(ids[i:i + 150]), 'retmode': 'json', 'tool': 'parascape_discovery'})['result']
        for u in d.get('uids', []):
            out[d[u]['accession']] = d[u]
    disc.log(f'GEO: {len(out)} series with taxon {taxon} samples')
    return out


def geo_records(geo, ena_by_project, lister_factory):
    """Array series (and sequencing series absent from ENA) as records; annotate ENA records with GSE + PMIDs."""
    out = []
    for gse, g in geo.items():
        pm = ';'.join(str(x) for x in g.get('pubmedids') or [])
        bp = g.get('bioproject') or ''
        for e in ena_by_project.get(bp, []):
            e['other_ids'] = ';'.join(x for x in [e['other_ids'], gse] if x)
            if pm and not e['pmid']:
                e['pmid'] = pm
        superseries = 'SuperSeries' in (g.get('summary') or '')
        taxa = [species_name(t.strip()) for t in (g.get('taxon') or '').split(';') if 'Plasmodium' in t]
        sp = taxa[0] if taxa else 'Plasmodium sp.'
        for mod, assay, is_array in geo_modalities(g.get('gdstype')):
            if not is_array and bp in ena_by_project:
                continue
            if superseries:
                continue
            r = rec(modality=mod, assay=assay, species=sp, species_all=';'.join(dict.fromkeys(taxa)), source='GEO', accession=gse,
                    other_ids=bp, title=g.get('title', ''), n_samples=int(g.get('n_samples') or 0), pmid=pm,
                    first_public=(g.get('pdat') or '').replace('/', '-'), _ftp=g.get('ftplink', ''))
            if mod == 'population genomics (DNA)':
                r['excluded'] = 'population genomics (DNA variation arrays)'
            out.append(r)
    # sizes + test file via FTP listing of matrix/ and suppl/
    L = lister_factory('ftp.ncbi.nlm.nih.gov')
    for r in out:
        if r['excluded']:
            continue
        path = urllib.parse.urlsplit(r.pop('_ftp')).path
        files = []
        for sub in ('matrix', 'suppl'):
            try:
                files += [(f'{path.rstrip("/")}/{sub}/{n}', sz) for n, isd, sz in L(path.rstrip('/') + '/' + sub) if not isd]
            except Exception:
                pass
        r['total_bytes'] = sum(sz for _, sz in files)
        mat = [f for f in files if '/matrix/' in f[0] and f[0].endswith('.gz')]
        sup = sorted((f for f in files if '/suppl/' in f[0] and 'filelist' not in f[0]), key=lambda f: f[1])
        r['_test_urls'] = ['https://ftp.ncbi.nlm.nih.gov' + f[0] for f in (mat[:1] + sup[:1])]
        if not files:
            r['status_detail'] = 'no matrix/suppl files listed'
    return out


def cached_ftp_lister(net):
    cache_p = f'{net.cache}/ftp_listings.json'
    store = json.load(open(cache_p)) if os.path.exists(cache_p) and not net.refresh else {}
    Ls = {}
    def factory(host):
        def ls(path):
            k = host + path
            if k not in store:
                L = Ls.setdefault(host, disc.Lister(host))
                try:
                    store[k] = L.ls(path)
                except Exception as e:
                    if 'No such' in str(e) or '550' in str(e):
                        store[k] = []
                    else:
                        raise
                if len(store) % 50 == 0:
                    json.dump(store, open(cache_p, 'w'))
            return store[k]
        return ls
    factory.save = lambda: json.dump(store, open(cache_p, 'w'))
    return factory


# ----------------------------------------------------------------------------------------------- ArrayExpress / BioStudies
def collect_arrayexpress(net, ena_ids, ftp):
    hits = []; page = 1
    while True:
        d = net.get('https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search', {'query': 'plasmodium', 'pageSize': 100, 'page': page})
        hits += d.get('hits') or []
        if page * 100 >= d.get('totalHits', 0) or not d.get('hits'):
            break
        page += 1
    out, host_only, linked = [], [], 0
    for h in hits:
        a = h['accession']
        if a.startswith('E-GEOD') or not a.startswith('E-'):
            continue
        try:
            s = net.get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{a}')
        except Exception as e:
            disc.fail('ArrayExpress', a, e); continue
        sec = s.get('section') or {}
        at = {x['name']: x.get('value', '') for x in sec.get('attributes', [])}
        orgs = [x.get('value', '') for x in sec.get('attributes', []) if x['name'] == 'Organism']
        links = [l.get('url', '') for grp in (sec.get('links') or []) for l in (grp if isinstance(grp, list) else [grp])]
        stype = at.get('Study type', '')
        if any(l in ena_ids for l in links):
            linked += 1; continue
        par = [species_name(o) for o in orgs if 'Plasmodium' in o]
        is_array = 'array' in stype.lower()
        mod = ('chromatin' if 'binding' in stype.lower() or 'ChIP' in stype else 'DNA methylation' if 'methyl' in stype.lower()
               else 'population genomics (DNA)' if re.search(r'genotyp|variation|DNA-seq|comparative genomic', stype, re.I)
               else 'microarray' if is_array else 'bulk RNA-seq' if 'RNA' in stype else 'other sequencing')
        r = rec(modality=mod, assay=stype, species=par[0] if par else (orgs[0] if orgs else 'unknown'), species_all=';'.join(orgs),
                source='ArrayExpress', accession=a, other_ids=';'.join(links), title=at.get('Title', h.get('title', '')),
                first_public=h.get('release_date', ''))
        if not par:
            r['excluded'] = 'host/vector only (no Plasmodium samples)'; r['species_group'] = 'host'; host_only.append(r); continue
        if mod == 'population genomics (DNA)':
            r['excluded'] = 'population genomics (DNA)'
        try:
            info = net.get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{a}/info')
            path = urllib.parse.urlsplit(info['ftpLink']).path + '/Files'
            files = [(n, sz) for n, isd, sz in ftp('ftp.ebi.ac.uk')(path) if not isd]
            r['total_bytes'] = sum(sz for _, sz in files)
            r['n_samples'] = sum(1 for n, _ in files if not re.search(r'\.(idf|sdrf|adf)\.txt$', n))
            data = sorted((f for f in files if not re.search(r'\.(idf|sdrf|adf)\.txt$', f[0])), key=lambda f: f[1]) or files
            r['_test_urls'] = [info['httpLink'] + '/Files/' + urllib.parse.quote(f[0]) for f in data[:2]]
        except Exception as e:
            r['status_detail'] = f'listing failed: {e!r}'[:150]
        out.append(r)
    disc.log(f'ArrayExpress: {len(hits)} hits, {len(out)} records, {linked} already in ENA, {len(host_only)} host-only')
    return out, host_only


# ----------------------------------------------------------------------------------------------- mass spectrometry
PLAS_RX = re.compile(r'plasmodium|falciparum|berghei|yoelii|vivax|knowlesi|chabaudi|cynomolgi|malaria parasite', re.I)
MAL_RX = re.compile(r'plasmodium|falciparum|berghei|yoelii|vivax|knowlesi|chabaudi|malaria', re.I)
OTHER_PARASITE_RX = re.compile(r'toxoplasm|gondii|cryptosporid|babesia|trypanosom|leishmania|eimeria|theileria', re.I)
PRIDE_KW = ['plasmodium', 'falciparum', 'malaria', 'berghei', 'yoelii', 'vivax', 'knowlesi', 'chabaudi', 'cynomolgi', 'gametocyte', 'sporozoite', 'merozoite', 'schizont']


def collect_pride(net):
    res = {}
    for kw in PRIDE_KW:
        p = f'{net.cache}/pride_{kw}.json'
        if net.refresh or not os.path.exists(p):
            net.wait('https://www.ebi.ac.uk/')
            json.dump(disc.fetch_pride({'pride': {'base': 'https://www.ebi.ac.uk/pride/ws/archive/v3'}, 'pause_s': 0.4}, kw), open(p, 'w'))
        res.update(json.load(open(p)))
    out = []
    for a, x in res.items():
        orgs = x.get('organisms') or []
        orgs = [o.get('name', '') if isinstance(o, dict) else str(o) for o in (orgs if isinstance(orgs, list) else [orgs])]
        text = ' '.join(str(v) for v in [x.get('title'), x.get('projectDescription'), x.get('keywords'), x.get('projectTags'), x.get('experimentTypes')] if v)
        par = [species_name(o.split('(')[0].strip()) for o in orgs if 'plasmodium' in o.lower()]
        if not par and (not MAL_RX.search(text + ' '.join(orgs)) or OTHER_PARASITE_RX.search(text + ' '.join(orgs))):
            continue
        r = rec(modality=ms_modality(text), assay='MS', species=par[0] if par else (orgs[0] if orgs else 'unknown'), species_all=';'.join(orgs),
                source='PRIDE', accession=a, title=x.get('title') or '', first_public=(x.get('publicationDate') or '')[:10])
        if not par:
            if PLAS_RX.search(text):
                r['species'] = species_name('Plasmodium ' + (re.search(r'(falciparum|berghei|yoelii|vivax|knowlesi|chabaudi|cynomolgi)', text, re.I) or ['', 'sp.'])[1].lower())
                r['status_detail'] = 'organism not annotated; species from text'
            else:
                r['excluded'] = 'host/vector only (no Plasmodium samples)'; r['species_group'] = 'host'
        out.append(r)
    for r in out:
        if r['excluded']:
            continue
        a = r['accession']
        try:
            d = net.get(f'https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{a}')
            r['pmid'] = ';'.join(str(x.get('pubmedID')) for x in d.get('references') or [] if x.get('pubmedID') and str(x.get('pubmedID')) != '0')
            files = net.get(f'https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{a}/files/all', timeout=600)
            r['total_bytes'] = sum(f.get('fileSizeBytes') or 0 for f in files)
            raw = [f for f in files if (f.get('fileCategory') or {}).get('value') == 'RAW'] or files
            r['n_samples'] = len(raw)
            raw = sorted(raw, key=lambda f: f.get('fileSizeBytes') or 0)
            pick = [f for f in raw if (f.get('fileSizeBytes') or 0) >= TEST_BYTES][:1] or raw[-1:]
            for f in pick:
                u = next((l['value'] for l in f.get('publicFileLocations', []) if l.get('name') == 'FTP Protocol'), '')
                if u:
                    r['_test_urls'] = [u.replace('ftp://', 'https://', 1), u]
            if not files:
                r['status'] = 'not downloadable'; r['status_detail'] = 'no public files (private/embargoed?)'
        except Exception as e:
            r['status_detail'] = f'PRIDE API: {e!r}'[:150]
    disc.log(f'PRIDE: {len(out)} Plasmodium/malaria projects')
    return out


def collect_massive_jpost(net, ftp):
    out = []
    src = '/media/carruthers/mnt2/parascape/discovery_cache'
    msf = {}
    if os.path.exists(src + '/ms_files.json'):
        msf = json.load(open(src + '/ms_files.json'))
    for name, kind in (('massive_hits.json', 'MassIVE'), ('jpost_hits.json', 'jPOST')):
        mine = f'{net.cache}/{name}'
        if not os.path.exists(mine) and os.path.exists(f'{src}/{name}'):
            json.dump(json.load(open(f'{src}/{name}')), open(mine, 'w'))   # snapshot the watchdog cache for reproducible reruns
        d = json.load(open(mine)) if os.path.exists(mine) else {}
        for a, x in d.items():
            if a == '_total':
                continue
            if kind == 'MassIVE':
                text = ' '.join(str(x.get(k) or '') for k in ('title', 'description', 'keywords')); species = x.get('species') or ''
                title = x.get('title') or ''
            else:
                text = ' '.join([x.get('title') or '', x.get('description') or '', ' '.join(str(k.get('value', '')) for k in x.get('keywords', []))])
                species = ' ; '.join(t.get('value', '') for s in x.get('species', []) for t in s.get('terms', []) if t.get('name', '').startswith('taxonomy: scientific'))
                title = x.get('title') or ''
            if not MAL_RX.search(text + ' ' + species):
                continue
            par = [species_name(s.strip()) for s in re.split(r'[;,]|\(', species) if 'plasmodium' in s.lower()]
            if not par and OTHER_PARASITE_RX.search(text + ' ' + species):
                continue
            if not par and PLAS_RX.search(text):
                m = re.search(r'(falciparum|berghei|yoelii|vivax|knowlesi|chabaudi|cynomolgi)', text, re.I)
                par = [species_name('Plasmodium ' + (m.group(1).lower() if m else 'sp.'))]
            r = rec(modality=ms_modality(text), assay='MS', species=par[0] if par else species or 'unknown', species_all=species, source=kind,
                    accession=a, other_ids=(x.get('px') or '') if kind == 'MassIVE' else '', title=title)
            if not par:
                r['excluded'] = 'host/vector only (no Plasmodium samples)'; r['species_group'] = 'host'
            else:
                files = (msf.get(f'{kind}|{a}') or {}).get('files')
                if files is None:
                    try:
                        L = disc.Lister('massive-ftp.ucsd.edu' if kind == 'MassIVE' else 'ftp.jpostdb.org', tls=kind == 'MassIVE')
                        files = disc.list_ms_dataset({'massive': {'ftp_host': 'massive-ftp.ucsd.edu'}, 'jpost': {'ftp_host': 'ftp.jpostdb.org'}, 'pride': {'ftp_host': ''}},
                                                     L, {'source': kind, 'accession': a, 'date': ''})
                    except Exception as e:
                        files = []; r['status_detail'] = f'listing failed: {e!r}'[:150]
                r['n_samples'] = len(files); r['total_bytes'] = sum(f['bytes'] for f in files)
                if kind == 'MassIVE' and x.get('fileSizeKB'):
                    r['total_bytes'] = max(r['total_bytes'], int(x['fileSizeKB']) * 1024)
                t = disc.pick_test_file(files, TEST_BYTES)
                if t:
                    r['_test_urls'] = [t['url']]
            out.append(r)
    disc.log(f'MassIVE/jPOST: {len(out)} malaria hits')
    return out


# ----------------------------------------------------------------------------------------------- metabolomics
def collect_metabolomics(net, ftp):
    out = []
    d = net.get('https://www.ebi.ac.uk/ebisearch/ws/rest/metabolights', {'query': 'plasmodium OR malaria OR falciparum OR berghei OR yoelii', 'size': 100, 'format': 'json', 'fields': 'name,organism,submission_date'})
    for e in d.get('entries', []):
        a = e['id']; f = e.get('fields', {})
        orgs = f.get('organism') or []
        par = [species_name(o) for o in orgs if 'plasmodium' in o.lower()]
        r = rec(modality='metabolomics/lipidomics', assay='MetaboLights', species=par[0] if par else (orgs[0] if orgs else 'unknown'),
                species_all=';'.join(orgs), source='MetaboLights', accession=a, title=(f.get('name') or [''])[0])
        if not par:
            r['excluded'] = 'host/vector only (no Plasmodium samples)'; r['species_group'] = 'host'
        else:
            try:
                files = [(n, sz) for n, isd, sz in ftp('ftp.ebi.ac.uk')(f'/pub/databases/metabolights/studies/public/{a}') if not isd]
                data = sorted((x for x in files if not re.match(r'^[isam]_.*\.t(sv|xt)$', x[0])), key=lambda x: x[1]) or files
                r['n_samples'] = len(data); r['total_bytes'] = sum(sz for _, sz in files)
                r['_test_urls'] = [f'https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/{a}/{urllib.parse.quote(x[0])}'
                                   for x in ([y for y in data if y[1] >= TEST_BYTES][:1] or data[-1:])]
            except Exception as ex:
                r['status_detail'] = f'listing failed: {ex!r}'[:150]
        out.append(r)
    seen = set()
    for kw in ('plasmodium', 'malaria', 'falciparum', 'berghei', 'yoelii'):
        try:
            d = net.get(f'https://www.metabolomicsworkbench.org/rest/study/study_title/{kw}/summary')
        except Exception as e:
            disc.fail('MW', kw, e); continue
        vals = d.values() if isinstance(d, dict) and 'study_id' not in d else [d]
        for s in vals:
            if not isinstance(s, dict) or s.get('study_id') in seen:
                continue
            seen.add(s['study_id'])
            spn = s.get('species') or ''
            par = 'plasmodium' in spn.lower()
            pm = re.search(r'Plasmodium\s+[a-z]+', spn)
            r = rec(modality='metabolomics/lipidomics', assay=s.get('analysis_type', ''), species=species_name(pm.group(0)) if pm else spn,
                    species_all=spn, source='Metabolomics Workbench', accession=s['study_id'], title=s.get('study_title', ''),
                    n_samples=s.get('number_of_samples', ''), first_public=s.get('release_date', ''))
            if not par:
                r['excluded'] = 'host/vector only (no Plasmodium samples)'; r['species_group'] = 'host'
            else:
                r['_test_urls'] = [f'https://www.metabolomicsworkbench.org/rest/study/study_id/{s["study_id"]}/data']
            out.append(r)
    disc.log(f'Metabolomics: {len(out)} studies')
    return out


# ----------------------------------------------------------------------------------------------- reference resources
def collect_reference(net, taxon):
    out = []
    # UniProt proteomes -> one representative per species -> AlphaFold DB
    t = net.get('https://rest.uniprot.org/proteomes/search', {'query': f'(taxonomy_id:{taxon})', 'fields': 'upid,organism,organism_id,protein_count', 'format': 'tsv', 'size': 500}, json_=False).decode()
    cands = collections.defaultdict(list)
    for ln in t.splitlines()[1:]:
        up, org, tid, n = (ln.split('\t') + ['', '', '', ''])[:4]
        sp = species_name(re.sub(r'\(.*?\)', '', org).strip())
        cands[sp].append(((up == 'UP000001450', int(n or 0)), up, org, tid, n))   # the Pf 3D7 reference proteome, else the largest
    afl = net.get('https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/', json_=False).decode(errors='replace')
    for sp in sorted(cands):
        r = None
        for _, up, org, tid, n in sorted(cands[sp], reverse=True)[:4]:   # first proteome of the species that AFDB carries
            r = rec(modality='structures (AlphaFold DB)', assay='predicted models', species=sp, species_all=org, source='AlphaFold DB', accession=up,
                    title=f'AlphaFold DB models for the {org} proteome', n_samples=int(n or 0))
            m = re.search(rf'href="({up}_{tid}_[A-Z0-9]+_v\d+\.tar)"', afl)
            if m:
                r['_test_urls'] = ['https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/' + m.group(1)]
                break
            try:
                acc = net.get('https://rest.uniprot.org/uniprotkb/search', {'query': f'proteome:{up}', 'fields': 'accession', 'format': 'tsv', 'size': 1}, json_=False).decode().split()[1]
                p = net.get(f'https://alphafold.ebi.ac.uk/api/prediction/{acc}')
                r['_test_urls'] = [p[0]['cifUrl']]
                r['status_detail'] = 'per-entry API only (no proteome archive)'
                break
            except Exception as e:
                r['status'] = 'not downloadable'; r['status_detail'] = f'no AFDB entry for {len(cands[sp])} proteome(s) tried: {e!r}'[:120]
        out.append(r)
    # STRING v12
    st = net.get('https://stringdb-downloads.org/download/species.v12.0.txt', json_=False).decode()
    for ln in st.splitlines():
        f = ln.split('\t')
        if len(f) > 3 and f[2].startswith('Plasmodium '):
            out.append(rec(modality='interaction (STRING)', assay='protein links v12.0', species=species_name(f[2]), species_all=f[3], source='STRING',
                           accession=f'STRING:{f[0]}', title=f'STRING v12 protein network, {f[3]}',
                           _test_urls=[f'https://stringdb-downloads.org/download/protein.links.detailed.v12.0/{f[0]}.protein.links.detailed.v12.0.txt.gz']))
    # OrthoMCL release 7 (VEuPathDB orthology; downloads are public)
    out.append(rec(modality='orthology', assay='OrthoMCL groups', species='all Plasmodium', source='OrthoMCL', accession='OrthoMCL-7',
                   title='OrthoMCL release 7 ortholog groups (all VEuPathDB genomes)',
                   _test_urls=['https://orthomcl.org/common/downloads/release-7/release-CURRENT/groups_OrthoMCL-7.txt.gz']))
    # Ensembl Protists genomes (gene models; the VEuPathDB builds behind a login)
    base = 'https://ftp.ensemblgenomes.ebi.ac.uk/pub/protists/current/gff3/'
    lst = net.get(base, json_=False).decode(errors='replace')
    for d in sorted(set(re.findall(r'href="(plasmodium_[a-z0-9_]+)/"', lst))):
        sub = net.get(base + d + '/', json_=False).decode(errors='replace')
        g = [x for x in re.findall(r'href="([^"]+\.gff3\.gz)"', sub) if 'primary_assembly' not in x and 'chromosome' not in x]
        sp = species_name('Plasmodium ' + d.split('_')[1]) if not d.split('_')[1] == 'sp' else 'Plasmodium sp.'
        out.append(rec(modality='reference genome', assay='Ensembl Protists GFF3', species=sp, source='Ensembl Protists', accession=d,
                       title=f'Ensembl Protists gene models, {d}', _test_urls=[base + d + '/' + g[0]] if g else []))
    # PlasmoDB / VEuPathDB: needs a login since release 71 (record, do not work around)
    out.append(rec(modality='reference genome', assay='PlasmoDB downloads', species='all Plasmodium', source='PlasmoDB', accession='PlasmoDB',
                   title='PlasmoDB genome, annotation and omics downloads', _test_urls=['https://plasmodb.org/common/downloads/Current_Release/']))
    return out


# key papers whose supplementary tables carry gene-level calls; PMIDs are looked up (Europe PMC), never typed in
KEY_PAPERS = [
    ('genetic screen', 'P. falciparum', 'Uncovering the essential genes of the human malaria parasite Plasmodium falciparum by saturation mutagenesis'),
    ('genetic screen', 'P. berghei', 'Functional Profiling of a Plasmodium Genome Reveals an Abundance of Essential Genes'),
    ('genetic screen', 'P. berghei', 'Genome-Scale Identification of Essential Metabolic Processes for Targeting the Plasmodium Liver Stage'),
    ('genetic screen', 'P. berghei', 'Regulators of male and female sexual development are critical for the transmission of a malaria parasite'),
    ('genetic screen', 'P. knowlesi', 'The essential genome of Plasmodium knowlesi reveals determinants of antimalarial susceptibility'),
    ('single-cell RNA-seq', 'Plasmodium sp.', 'The Malaria Cell Atlas: Single parasite transcriptomes across the complete Plasmodium life cycle'),
    ('proteomics: spatial/LOPIT', 'P. falciparum', 'The spatial proteome of the Plasmodium falciparum'),
]


def collect_curated(net, known):
    out = []
    for mod, sp, title in KEY_PAPERS:
        try:
            words = ' AND '.join(f'TITLE:{w}' for w in re.findall(r'[A-Za-z]{5,}', title)[:8])
            d = net.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search', {'query': words, 'format': 'json', 'resultType': 'lite', 'pageSize': 5})
        except Exception as e:
            disc.fail('EuropePMC', title[:40], e); continue
        want = set(re.findall(r'[a-z]{4,}', title.lower()))
        score = lambda h: (len(want & set(re.findall(r'[a-z]{4,}', h.get('title', '').lower()))), bool(h.get('pmid')))
        hits = sorted(d.get('resultList', {}).get('result', []), key=score, reverse=True)
        hits = [h for h in hits if score(h)[0] >= 0.8 * len(want)]
        if not hits:
            out.append(rec(modality=mod, species=sp, source='paper supplement', accession='', title=title, status='not downloadable', status_detail='paper not found in Europe PMC'))
            continue
        h = hits[0]
        r = rec(modality=mod, assay='supplementary tables', species=sp, source='paper supplement', accession=h.get('pmcid') or h.get('doi', ''),
                other_ids=h.get('doi', ''), title=re.sub(r'<[^>]+>', '', html.unescape(h.get('title', ''))), pmid=h.get('pmid', ''), first_public=h.get('firstPublicationDate', ''))
        if h.get('pmcid'):
            r['_test_urls'] = [f'https://www.ebi.ac.uk/europepmc/webservices/rest/{h["pmcid"]}/supplementaryFiles']
        else:
            r['status_detail'] = 'no open-access PMC copy (journal supplement only)'
        out.append(r)
    for name, url, sp in (('PlasmoGEM resource (P. berghei barcoded knockout vectors and phenotypes)', 'https://plasmogem.serve.scilifelab.se/pgem/reference', 'P. berghei'),
                          ('PhenoPlasm phenotype database (all Plasmodium species)', 'https://phenoplasm.org/', 'all Plasmodium'),
                          ('Malaria Cell Atlas (processed single-cell data)', 'https://www.malariacellatlas.org/', 'Plasmodium sp.')):
        out.append(rec(modality='genetic screen' if 'Cell Atlas' not in name else 'single-cell RNA-seq', assay='resource website', species=sp,
                       source='website', accession=url, title=name, status_detail='landing page; data files linked from it', _test_urls=[url], _landing=True))
    # Plasmodium entries already in the ParaScape registry
    try:
        sys.path.insert(0, REPO)
        from parascape import datasets as D
        codes = {'Pf': 'P. falciparum', 'Pv': 'P. vivax', 'Pb': 'P. berghei'}
        for x in D.REGISTRY:
            sp = codes.get(x.organism) or next((f'P. {w.lower()}' for w in re.findall(r'(falciparum|vivax|berghei|yoelii|knowlesi)', x.name, re.I)), None)
            if not sp or not x.url:      # computed/derived layers have no public file to test
                continue
            r = rec(modality='curated (ParaScape registry)', assay=x.kind, species=sp,
                    source='ParaScape registry', accession=x.key, other_ids=x.accession or '', title=x.name, pmid=x.pmid or '',
                    already_in_parascape='yes', _test_urls=[x.url.replace('{id}', 'PBANKA_0615200')] if x.url else [])   # per-gene API: test one gene
            if x.url and ('supplementary-material' in x.url or x.url.endswith('/')):
                r['_landing'] = True
            out.append(r)
    except Exception as e:
        disc.fail('registry', 'import', e)
    return out


# ----------------------------------------------------------------------------------------------- PMIDs for ENA studies
def ena_pmids(net, recs):
    todo = sorted({r['accession'] for r in recs if r['source'] == 'ENA' and not r['pmid'] and r['accession'].startswith('PRJ')})
    found = {}
    for i in range(0, len(todo), 100):
        ch = todo[i:i + 100]
        try:
            s = net.get(EU + 'esearch.fcgi', {'db': 'bioproject', 'term': ' OR '.join(f'{a}[Project Accession]' for a in ch), 'retmax': 500, 'retmode': 'json', 'tool': 'parascape_discovery'})
            ids = s['esearchresult']['idlist']
            if not ids:
                continue
            sm = net.get(EU + 'esummary.fcgi', {'db': 'bioproject', 'id': ','.join(ids), 'retmode': 'json', 'tool': 'parascape_discovery'})['result']
            uid2acc = {u: sm[u].get('project_acc') for u in sm.get('uids', [])}
            q = [('dbfrom', 'bioproject'), ('db', 'pubmed'), ('retmode', 'json'), ('tool', 'parascape_discovery')] + [('id', u) for u in ids]
            lk = net.get(EU + 'elink.fcgi?' + urllib.parse.urlencode(q))
            for ls in lk.get('linksets', []):
                u = str(ls['ids'][0])
                pm = [l for db in ls.get('linksetdbs', []) if db.get('linkname') == 'bioproject_pubmed' for l in db.get('links', [])]
                if pm and uid2acc.get(u):
                    found[uid2acc[u]] = ';'.join(str(x) for x in pm[:3])
        except Exception as e:
            disc.fail('NCBI', f'pmid chunk {i}', e)
    for a in todo:   # the ENA project record itself can carry a PUBMED cross-reference
        if a in found:
            continue
        try:
            x = net.get(f'https://www.ebi.ac.uk/ena/browser/api/xml/{a}', json_=False).decode(errors='replace')
            pm = re.findall(r'<DB>\s*PUBMED\s*</DB>\s*<ID>\s*(\d+)', x, re.I)
            if pm:
                found[a] = ';'.join(dict.fromkeys(pm))
        except Exception as e:
            disc.fail('ENA', f'xml {a}', e)
    for r in recs:
        if r['source'] == 'ENA' and not r['pmid'] and r['accession'] in found:
            r['pmid'] = found[r['accession']]
    disc.log(f'PMIDs: {len(found)} of {len(todo)} ENA projects linked to PubMed')


# ----------------------------------------------------------------------------------------------- known / testing / output
def mark_known(recs, ids, runs):
    for r in recs:
        if r['already_in_parascape'] == 'yes':
            continue
        keys = {r['accession']} | {x for x in r['other_ids'].split(';') if x}
        if keys & set(ids) or (r.get('_runs') and r['_runs'] & runs):
            r['already_in_parascape'] = 'yes'


EBI_FTP = ('ftp.sra.ebi.ac.uk', 'ftp.ebi.ac.uk', 'ftp.pride.ebi.ac.uk')


def url_variants(u):
    """The same EBI file over https, ftp and plain http: the https front end of ftp.sra/ftp.pride refuses
    connections or answers 403 at times (2026-12-04) while ftp:// and http:// serve the bytes."""
    sp = urllib.parse.urlsplit(u)
    if sp.netloc not in EBI_FTP:
        return [u]
    rest = u.split('://', 1)[1]
    return list(dict.fromkeys([u] + [f'{p}://{rest}' for p in ('ftp', 'http', 'https')]))


def test_all(net, recs, workers=3):
    todo = [r for r in recs if not r['excluded'] and r['_test_urls'] and r['status'] == 'not tested']
    def one(r):
        last = None
        for u in [v for x in r['_test_urls'][:2] for v in url_variants(x)]:
            v = net.probe(u)
            last = (u, v)
            if v['status'] == 'ok':
                break
        u, v = last
        r['first_file_url_tested'] = u; r['status'] = v['status']
        r['status_detail'] = (r['status_detail'] + '; ' if r['status_detail'] else '') + v['reason']
        if r.get('_landing') and (v['status'] == 'ok' or v['reason'] == 'html page instead of data'):
            r['status'] = 'landing page only'
        if r['source'] == 'PlasmoDB' and v['status'] != 'ok':
            r['status'] = 'needs login'; r['status_detail'] = 'VEuPathDB downloads require a login since release 71; ' + v['reason']
        if v.get('total_bytes') and not r['total_bytes'] and r['source'] in ('STRING', 'OrthoMCL', 'AlphaFold DB', 'Ensembl Protists', 'paper supplement', 'ParaScape registry'):
            r['total_bytes'] = v['total_bytes']
    with ThreadPoolExecutor(workers) as ex:
        for i, _ in enumerate(ex.map(one, todo)):
            if i % 200 == 0:
                disc.log(f'tested {i}/{len(todo)}')
    for r in recs:
        if not r['excluded'] and r['status'] == 'not tested' and not r['_test_urls']:
            r['status'] = 'not downloadable'
            r['status_detail'] = r['status_detail'] or 'no data file listed'
        if r['source'] == 'PRIDE' and r['status'] == 'not downloadable' and r['first_public'] and r['first_public'] > date.today().isoformat():
            r['status'] = 'embargoed'


SMALL_BYTES = 10e9           # tier 1 ceiling for one dataset
LARGE_MODALITIES = ('single-cell RNA-seq',)


def tier_of(r):
    """Download tier (Einar 2026-12-04): 1 = small functional datasets, 2 = large functional ones,
    3 = DNA resequencing / population genomics; '' = not queued (not downloadable, or host-only)."""
    if r.get('excluded', '').startswith('population genomics'):
        return 3
    if r.get('excluded') or r.get('status') != 'ok':
        return ''
    if r['modality'] in LARGE_MODALITIES or int(r.get('total_bytes') or 0) > SMALL_BYTES:
        return 2
    return 1


def assign_order(inc, exc):
    """Set tier/download_order on every record; return the queue (tier, then size ascending) with cumulative bytes."""
    for r in inc + exc:
        r['tier'] = tier_of(r); r['download_order'] = ''
    q = sorted((r for r in inc + exc if r['tier']), key=lambda r: (r['tier'], int(r.get('total_bytes') or 0), r['accession']))
    cum = 0
    for i, r in enumerate(q, 1):
        r['download_order'] = i
        cum += int(r.get('total_bytes') or 0); r['cumulative_bytes'] = cum
    return q


QUEUE_COLS = ['download_order', 'accession', 'modality', 'species', 'tier', 'total_bytes', 'cumulative_bytes', 'source', 'status']
COLS = ['download_order', 'tier', 'modality', 'assay', 'species', 'species_group', 'source', 'accession', 'other_ids', 'title', 'n_samples', 'total_bytes',
        'first_file_url_tested', 'status', 'status_detail', 'pmid', 'already_in_parascape', 'first_public', 'species_all', 'excluded']


def summarize(recs):
    """[(modality, species, species_group, datasets, downloadable, samples, gb)] over included records."""
    agg = collections.OrderedDict()
    for r in sorted(recs, key=lambda r: (r['modality'], r['species'])):
        k = (r['modality'], r['species'], r['species_group'])
        a = agg.setdefault(k, [0, 0, 0, 0])
        a[0] += 1
        if r['status'] == 'ok':
            a[1] += 1; a[2] += int(r['n_samples'] or 0); a[3] += int(r['total_bytes'] or 0)
    return [(m, s, g, a[0], a[1], a[2], round(a[3] / 1e9, 1)) for (m, s, g), a in agg.items()]


def group_table(recs):
    """{modality: {species_group: [downloadable datasets, samples, GB]}} over included records."""
    t = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0, 0.0]))
    for r in recs:
        if r['status'] == 'ok':
            a = t[r['modality']][r['species_group']]
            a[0] += 1; a[1] += int(r['n_samples'] or 0); a[2] += int(r['total_bytes'] or 0) / 1e9
    return t


def write_readme(path, inc, exc, taxon):
    G = ['P. falciparum', 'P. vivax', 'rodent', 'other']
    t = group_table(inc)
    st = collections.Counter(r['status'] for r in inc)
    L = [f'# Plasmodium dataset discovery (taxon {taxon}), {date.today().isoformat()}', '',
         'Generated by `scripts/plasmodium/discover_datasets.py` (ParaScape repo); rerun it to refresh (API answers are cached in `cache/`, `--refresh` re-queries).', '',
         '## Method', '',
         '* **Sequencing** (bulk/single-cell RNA-seq, small RNA, Ribo-seq, RIP/CLIP, ChIP/ATAC/CUT&RUN/Hi-C/MNase, bisulfite, screens): ENA portal API, '
         f'`read_run` with `tax_tree({taxon})`, one dataset per study x modality; assay from library strategy/source plus the study title '
         '(the Toxoplasma watchdog classifier `ena_type`). Genomic strategies (WGS, AMPLICON, Targeted-Capture, WGA, WXS) are excluded by default as '
         'population genomics, except studies whose title names a mutagenesis/barcode/transposon screen.',
         '* **GEO**: E-utilities `txid' + str(taxon) + '[Organism:exp] AND gse[ETYP]`; array series become microarray/ChIP-chip/methylation records, '
         'sequencing series are merged into their ENA study (GSE and PubMed IDs added), SuperSeries skipped (their SubSeries are listed).',
         '* **ArrayExpress** (BioStudies API, query "plasmodium", E-GEOD mirrors and studies already in ENA skipped).',
         '* **Proteomics**: PRIDE v3 keyword search (plasmodium, falciparum, malaria, berghei, yoelii, vivax, knowlesi, chabaudi, cynomolgi, life stages), '
         'MassIVE and jPOST hits from the watchdog cache; sub-modality from title/description (`ms_type` + LOPIT/secretome rules).',
         '* **Metabolomics**: MetaboLights (EBI search) and Metabolomics Workbench (REST title search).',
         '* **Reference**: AlphaFold DB (one UniProt proteome per species; only P. falciparum 3D7 has a proteome archive, the rest per-entry API), '
         'STRING v12, OrthoMCL release 7, Ensembl Protists gene models, PlasmoDB; key-paper supplements via Europe PMC; ParaScape registry entries.',
         f'* **Test**: a dataset is `ok` only when a 64 kB range request of one real data file returned bytes (gzip magic checked, HTML pages rejected). '
         'One file per dataset (ENA: one run per study, smallest file >= 64 kB). `already_in_parascape` = accession, GSE or any run in the ParaScape plans, '
         'catalogue, omics folders, MS selections or dataset registry.',
         '* PubMed IDs only from catalogue links: GEO series, NCBI BioProject->PubMed links, ENA project PUBMED cross-references, PRIDE references.', '',
         f'## Counts', '', f'Included datasets: {len(inc)}; status: ' + ', '.join(f'{k} {v}' for k, v in st.most_common()), '',
         '### Downloadable datasets / samples / GB per modality and species group', '',
         '| modality | ' + ' | '.join(G) + ' | total |', '|---|' + '---|' * (len(G) + 1)]
    for m in sorted(t):
        cells = []
        tot = [0, 0, 0.0]
        for g in G:
            a = t[m].get(g)
            cells.append(f'{a[0]} / {a[1]} / {a[2]:.1f}' if a else '-')
            if a:
                tot = [tot[0] + a[0], tot[1] + a[1], tot[2] + a[2]]
        L.append(f'| {m} | ' + ' | '.join(cells) + f' | {tot[0]} / {tot[1]} / {tot[2]:.1f} |')
    L += ['', '## Download order (`queue_order.tsv`)', '',
          'Tier 1 = downloadable functional datasets up to 10 GB (single-cell excluded), smallest first; tier 2 = larger ones and all '
          'single-cell; tier 3 = DNA resequencing / population genomics (excluded by default, untested), smallest first. Host-only and '
          'non-downloadable datasets are not queued.', '', '| tier | datasets | GB | cumulative GB |', '|---|---|---|---|']
    cum = 0.0
    for tr in (1, 2, 3):
        q = [r for r in inc + exc if r.get('tier') == tr]
        gb = sum(int(r['total_bytes'] or 0) for r in q) / 1e9; cum += gb
        L.append(f'| {tr} | {len(q)} | {gb:,.0f} | {cum:,.0f} |')
    L += ['', '## Excluded by default (`datasets_excluded.tsv`, not download-tested)', '', '| reason | species group | datasets | samples (runs/arrays) | GB |', '|---|---|---|---|---|']
    ex = collections.defaultdict(lambda: [0, 0, 0.0])
    for r in exc:
        a = ex[(r['excluded'], r['species_group'])]
        a[0] += 1; a[1] += int(r['n_samples'] or 0); a[2] += int(r['total_bytes'] or 0) / 1e9
    for (why, g), a in sorted(ex.items()):
        L.append(f'| {why} | {g} | {a[0]} | {a[1]} | {a[2]:.0f} |')
    L += ['', 'Files: `datasets.tsv` (included), `datasets_excluded.tsv`, `summary.tsv` (modality x species), `failures.tsv` (API errors), `run.json`.', '']
    open(path, 'w').write('\n'.join(L))


def write_list(path, inc):
    """The printed list: grouped by modality, one line per dataset (accession, species, short title, samples, size, status)."""
    L = []
    by = collections.defaultdict(list)
    for r in inc:
        by[r['modality']].append(r)
    for m in sorted(by):
        rs = sorted(by[m], key=lambda r: (r['species_group'], r['species'], r['accession']))
        L.append(f'== {m} ({len(rs)} datasets, {sum(r["status"] == "ok" for r in rs)} downloadable)')
        for r in rs:
            gb = int(r['total_bytes'] or 0) / 1e9
            L.append(f'  {r["accession"]} | {r["species"]} | {re.sub(r"\s+", " ", r["title"])[:70]} | {r["n_samples"] or "-"} | {gb:.2f} GB | {r["status"]}')
    open(path, 'w').write('\n'.join(L) + '\n')


def write_tsv(path, recs, cols=COLS):
    with open(path + '.tmp', 'w', newline='') as f:
        w = csv.DictWriter(f, cols, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for r in recs:
            w.writerow({k: (str(v).replace('\t', ' ').replace('\n', ' ') if v is not None else '') for k, v in r.items()})
    os.replace(path + '.tmp', path)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--taxon', type=int, default=5820)
    ap.add_argument('--out', default=OUT_DEFAULT)
    ap.add_argument('--refresh', action='store_true')
    ap.add_argument('--no-test', action='store_true')
    ap.add_argument('--sources', default='ena,geo,arrayexpress,pride,massive,metabolomics,reference,curated')
    a = ap.parse_args(argv)   # unknown arguments are an error (argparse exits)
    src = set(a.sources.split(','))
    cache = a.out + '/cache'; os.makedirs(cache, exist_ok=True)
    net = Net(cache, a.refresh)
    ftp = cached_ftp_lister(net)
    C = json.load(open(os.path.join(REPO, 'scripts', 'discovery', 'config.json')))
    ids, runs, _ = disc.load_known(C)
    ids = set(ids)
    inc, exc = [], []
    ena_inc = []
    if 'ena' in src:
        ena_inc, ena_exc = collect_ena(net, a.taxon)
        inc += ena_inc; exc += ena_exc
        exc += collect_ena_host_only(net, a.taxon)
    if 'geo' in src:
        by_bp = collections.defaultdict(list)
        for r in ena_inc:
            by_bp[r['accession']].append(r)
        g = geo_records(collect_geo(net, a.taxon), by_bp, ftp)
        inc += [r for r in g if not r['excluded']]; exc += [r for r in g if r['excluded']]
    ena_ids = {x for r in ena_inc for x in [r['accession']] + r['other_ids'].split(';') if x}
    if 'arrayexpress' in src:
        ae, ae_host = collect_arrayexpress(net, ena_ids, ftp)
        inc += [r for r in ae if not r['excluded']]; exc += [r for r in ae if r['excluded']] + ae_host
    for name, fn in (('pride', lambda: collect_pride(net)), ('massive', lambda: collect_massive_jpost(net, ftp)),
                     ('metabolomics', lambda: collect_metabolomics(net, ftp)), ('reference', lambda: collect_reference(net, a.taxon)),
                     ('curated', lambda: collect_curated(net, ids))):
        if name in src:
            rs = fn()
            inc += [r for r in rs if not r['excluded']]; exc += [r for r in rs if r['excluded']]
    ftp.save()
    if 'ena' in src:
        ena_pmids(net, inc)
    for r in inc + exc:
        if not r['species_group']:
            r['species_group'] = species_group(r['species']) if r['species'].startswith('P. ') else 'other'
    mark_known(inc + exc, ids, runs)
    if not a.no_test:
        test_all(net, inc)
    for r in exc:
        r['status'] = 'not tested (excluded by default)'
    queue = assign_order(inc, exc)
    order = lambda r: (r['download_order'] == '', r['download_order'] or 0, r['modality'], r['species'], r['accession'])
    inc.sort(key=order); exc.sort(key=order)
    write_tsv(a.out + '/queue_order.tsv', queue, QUEUE_COLS)
    write_tsv(a.out + '/datasets.tsv', inc)
    write_tsv(a.out + '/datasets_excluded.tsv', exc)
    with open(a.out + '/summary.tsv', 'w') as f:
        f.write('modality\tspecies\tspecies_group\tdatasets\tdownloadable_datasets\tdownloadable_samples\tdownloadable_GB\n')
        for row in summarize(inc):
            f.write('\t'.join(str(x) for x in row) + '\n')
    write_readme(a.out + '/README.md', inc, exc, a.taxon)
    write_list(a.out + '/list.txt', inc)
    with open(a.out + '/failures.tsv', 'w') as f:
        for s, w_, why in disc.FAILURES:
            f.write(f'{s}\t{w_}\t{why}\n')
    json.dump({'taxon': a.taxon, 'date': date.today().isoformat(), 'included': len(inc), 'excluded': len(exc),
               'ok': sum(r['status'] == 'ok' for r in inc), 'failures': len(disc.FAILURES)}, open(a.out + '/run.json', 'w'), indent=1)
    disc.log(f'done: {len(inc)} included ({sum(r["status"] == "ok" for r in inc)} ok), {len(exc)} excluded')
    return 0


if __name__ == '__main__':
    sys.exit(main())
