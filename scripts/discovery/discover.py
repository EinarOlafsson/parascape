#!/usr/bin/env python3
"""ParaScape dataset discovery watchdog (token-free, read-only towards queues/plans/selections).

One run: query ENA / PRIDE / MassIVE / jPOST incrementally (cached, 7-day refresh), classify by data type,
mark known/new against what ParaScape already holds, prepare download info (file URLs, sizes, checksums, protocol),
download-test each NEW dataset (first 1 MiB of one file, range request), write per-organism catalogues.
It NEVER downloads whole datasets and NEVER edits any plan/queue/selection. Public APIs only, no personal data.

  python3 discover.py [--config config.json] [--sources ena,pride,massive,jpost] [--no-test] [--force]
"""
import argparse, collections, csv, ftplib, fcntl, glob, hashlib, io, json, os, re, ssl, subprocess, sys, tempfile, threading, time, urllib.error, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timedelta, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
UA = 'parascape-discovery/1.0 (public-data watchdog)'
NOW = datetime.now(timezone.utc)
FAILURES = []          # (source, what, reason)
LOGF = None


def log(*a):
    s = datetime.now().strftime('%H:%M:%S ') + ' '.join(str(x) for x in a)
    print(s, flush=True)


def fail(src, what, reason):
    FAILURES.append((src, what, str(reason)[:300]))
    log('FAIL', src, what, str(reason)[:200])


# ----------------------------------------------------------------------------------------------- http
def http(url, params=None, dest=None, timeout=300, retries=4, pause=0.4):
    """GET with retries/backoff. Returns bytes (or writes to dest and returns path)."""
    if params:
        url = url + ('&' if '?' in url else '?') + urllib.parse.urlencode(params)
    last = None
    for k in range(retries):
        try:
            time.sleep(pause)
            req = urllib.request.Request(url, headers={'User-Agent': UA})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                if dest:
                    with open(dest + '.part', 'wb') as f:
                        while True:
                            b = r.read(1 << 20)
                            if not b:
                                break
                            f.write(b)
                    os.replace(dest + '.part', dest)
                    return dest
                return r.read()
        except urllib.error.HTTPError as e:
            last = e
            if e.code in (400, 404):
                break
        except Exception as e:
            last = e
        time.sleep(3 * (k + 1) ** 2)
    raise RuntimeError(f'{url[:120]}: {last!r}')


def age_days(path):
    try:
        return (time.time() - os.path.getmtime(path)) / 86400
    except OSError:
        return 1e9


# ----------------------------------------------------------------------------------------------- known
def load_known(C):
    P = C['paths']; N = P['nas']; A = os.path.expanduser(P['plan_dir'])
    ids = collections.defaultdict(set); runs = set(); staged = {}
    def add(src, *xs):
        for x in xs:
            if x and str(x).strip():
                ids[str(x).strip()].add(src)
    def plan(p, src):
        try:
            for ln in open(p):
                if ln.strip():
                    r = json.loads(ln); runs.add(r['run_accession'])
                    add(src, r.get('study'), r.get('project'), r.get('study_accession'), r.get('secondary_study_accession'))
        except Exception as e:
            fail('known', p, e)
    for p in ['plan.jsonl', 'priority-plan.jsonl']:
        plan(A + '/' + p, 'current_plan')
    for p in glob.glob(A + '/*plan.jsonl.before-*') + glob.glob(A + '/before-*/plan.jsonl'):
        plan(p, 'plan_backup')
    plan(N + '/catalogue/plan.jsonl', 'catalogue_plan')
    def tsv(p, col=None, src='tsv'):
        try:
            for r in csv.DictReader(open(p, encoding='utf-8', errors='replace'), delimiter='\t'):
                if col:
                    add(src, r.get(col))
                else:
                    for v in r.values():
                        if v and re.match(r'(GSE|PRJ|SRP|ERP|DRP|PXD|MSV|JPST)\d', v):
                            add(src, v)
        except Exception as e:
            fail('known', p, e)
    tsv(N + '/processing_audit/catalogue_coverage.tsv', 'accession', 'coverage')
    tsv(P['omics_catalogue'], 'accession', 'catalogue')
    for f in glob.glob(N + '/processing_audit/unplanned_rna_study_review/studies*.tsv'):
        tsv(f, None, 'unplanned_review')
    try:
        for ln in open(N + '/processing_audit/single_cell_exclusions.jsonl'):
            add('single_cell_exclusion', *json.loads(ln).get('studies', {}).keys())
    except Exception as e:
        fail('known', 'single_cell_exclusions', e)
    for d in ['rnaseq', 'rnaseq_excluded_single_cell', 'chromatin', 'rip_merip']:
        try:
            add('folder:' + d, *[x for x in os.listdir(N + '/' + d) if re.match(r'(GSE|PRJ|SRP|ERP|DRP|PXD|MSV|JPST)\d', x)])
        except Exception as e:
            fail('known', d, e)
    rx = re.compile(r'PXD\d{6}|MSV\d{9}|JPST\d{6}')
    for f in [N + '/processing_audit/pride_ms_uniform_selection.json', N + '/processing_audit/pride_ms_uniform_extra_files.json',
              N + '/processing_audit/literature_rescan_2026-11-23/known_pxd.txt']:
        try:
            add('ms_selection', *rx.findall(open(f, encoding='utf-8', errors='replace').read()))
        except Exception as e:
            fail('known', f, e)
    # staged-but-not-adopted candidates of the last rescan: reported as a note, NOT counted as known
    rs = P.get('rescan_dir', '')
    for f in glob.glob(rs + '/*_candidates.tsv') + glob.glob(rs + '/single_cell_found.tsv'):
        try:
            for r in csv.DictReader(open(f, encoding='utf-8', errors='replace'), delimiter='\t'):
                for v in r.values():
                    if v and re.match(r'(GSE|PRJ|PXD|MSV|JPST)\d', v):
                        staged[v] = os.path.basename(f)
        except Exception:
            pass
    return ids, runs, staged


# ----------------------------------------------------------------------------------------------- classify
PAR_FALLBACK = {}
def build_rx(C):
    global PAR_FALLBACK
    O = C['organisms']
    for k, o in O.items():
        o['_rx'] = re.compile(o['rx'], re.I)
    PAR_FALLBACK = {k: re.compile(v, re.I) for k, v in C['fallback_groups'].items()}
    kws = list(C['parasite_keywords']) + [O[k]['rx'] for k in O if O[k]['kind'] == 'parasite']
    return re.compile('|'.join(kws), re.I)


SC_RX = re.compile(r'single[- ]?cell|scRNA|snRNA|10x genomics|perturb-seq|sci-RNA|drop-seq|smart-seq|single[- ]nucle', re.I)
RIBO_RX = re.compile(r'ribo[- ]?seq|ribosome profiling|ribosome footprint', re.I)
RIP_RX = re.compile(r'meRIP|m6A|RIP[- ]?seq|\bCLIP\b|CLIP-seq|iCLIP|eCLIP|PAR-CLIP|RNA immunoprecip|RNA[- ]binding protein', re.I)
CUT_RX = re.compile(r'CUT&Tag|CUT&RUN|CUT ?and ?(Tag|RUN)|CUTnTag', re.I)
STRAT_TYPE = {'RNA-Seq': 'RNA-seq', 'ssRNA-seq': 'RNA-seq', 'miRNA-Seq': 'small-RNA-seq', 'ncRNA-Seq': 'small-RNA-seq',
              'Ribo-Seq': 'Ribo-seq', 'RIP-Seq': 'RIP/CLIP/MeRIP', 'ChIP-Seq': 'ChIP-seq', 'ATAC-seq': 'ATAC-seq',
              'MNase-Seq': 'MNase-seq', 'Hi-C': 'Hi-C', 'Bisulfite-Seq': 'DNA-methylation', 'MeDIP-Seq': 'DNA-methylation',
              'DNase-Hypersensitivity': 'chromatin-accessibility', 'FAIRE-seq': 'chromatin-accessibility'}


def ena_type(r):
    st, src, title = r['library_strategy'], r['library_source'], r.get('study_title', '')
    if 'SINGLE CELL' in src or (SC_RX.search(title) and st in ('RNA-Seq', 'OTHER', 'ssRNA-seq')):
        return 'single-cell'
    if st in ('RNA-Seq', 'ssRNA-seq', 'OTHER', 'ChIP-Seq', 'ATAC-seq'):
        if RIBO_RX.search(title):
            return 'Ribo-seq'
        if CUT_RX.search(title):
            return 'CUT&Tag/CUT&RUN'
        if st in ('RNA-Seq', 'ssRNA-seq', 'OTHER') and RIP_RX.search(title):
            return 'RIP/CLIP/MeRIP'
    if st in STRAT_TYPE:
        return STRAT_TYPE[st]
    return 'RNA-seq' if 'TRANSCRIPTOMIC' in src else 'other'


MS_META = re.compile(r'metabolom|lipidom|natural product|GNPS|small molecule|DatasetType:Metabolomics', re.I)
MS_PROT = re.compile(r'proteom|peptide|protein|phospho|interactom|immunoprecip|BioID', re.I)
def ms_type(text):
    if MS_META.search(text) and not re.search(r'proteom', text, re.I):
        return None
    if re.search(r'cross-?link|XL-?MS|\bDSSO\b|\bDSS\b|BS3|CLMS', text, re.I):
        return 'XL-MS'
    if re.search(r'BioID|TurboID|APEX|proximity[- ](labell?ing|biotin)|miniTurbo', text, re.I):
        return 'BioID/proximity'
    if re.search(r'immuno-?precipitat|pull-?down|co-?IP\b|\bIP-MS|AP-MS|affinity[- ]purif|interactom|interactor|binding partner|\bTAP\b|co-?purif', text, re.I):
        return 'IP-MS/pull-down'
    if re.search(r'phospho|ubiquitin|acetyl|glyco|palmitoyl|SUMO|succinyl|crotonyl|methylat|\bPTM|post-?translational|\bTMT-?phos|enrichment of modified', text, re.I):
        return 'PTM-proteomics'
    return 'proteomics'


# ----------------------------------------------------------------------------------------------- ENA
ENA_FIELDS = ('run_accession,study_accession,secondary_study_accession,scientific_name,tax_id,library_strategy,library_source,'
              'library_layout,instrument_platform,instrument_model,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,first_public,study_title')


def omic_filter(C):
    e = C['ena']
    parts = [f'library_strategy="{s}"' for s in e['strategies']] + [f'library_source="{s}"' for s in e['sources']]
    return '(' + ' OR '.join(parts) + ')'


def ena_query(C, query, fields, dest, result='read_run'):
    p = {'result': result, 'query': query, 'fields': fields, 'limit': 0, 'format': 'tsv'}
    return http(C['ena']['base'] + '/search', p, dest=dest, timeout=1200, retries=C['retries'], pause=C['pause_s'])


def read_tsv_dict(path, key):
    out = {}
    try:
        with open(path, encoding='utf-8', errors='replace', newline='') as f:
            for r in csv.DictReader(f, delimiter='\t'):
                out[r[key]] = r
    except FileNotFoundError:
        pass
    return out


def write_tsv_dict(path, rows, fields):
    tmp = path + '.tmp'
    with open(tmp, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields.split(','), delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for r in rows.values():
            w.writerow(r)
    os.replace(tmp, path)


def ena_incremental(C, key, base_query, fields, keyfield, result='read_run', force=False):
    """Cache TSV per key; refresh if older than refresh_days: incremental by first_public, full every full_refresh_days."""
    cdir = C['paths']['cache']; path = f'{cdir}/ena_{key}.tsv'; meta_p = f'{cdir}/ena_{key}.meta.json'
    meta = {}
    if os.path.exists(meta_p):
        meta = json.load(open(meta_p))
    if not force and os.path.exists(path) and age_days(meta_p) < C['refresh_days']:
        return read_tsv_dict(path, keyfield), 'cached'
    old = read_tsv_dict(path, keyfield)
    full = (not old) or (NOW - datetime.fromisoformat(meta.get('last_full', '2000-01-01T00:00:00+00:00'))).days >= C['ena']['full_refresh_days']
    q = base_query
    if not full:
        mx = max((r['first_public'] for r in old.values() if r.get('first_public')), default='2000-01-01')
        since = (date.fromisoformat(mx) - timedelta(days=C['ena']['overlap_days'])).isoformat()
        q = f'({base_query}) AND first_public>={since}'
    tmp = f'{cdir}/ena_{key}.new.tsv'
    try:
        ena_query(C, q, fields, tmp, result)
    except Exception as e:
        fail('ENA', key, e)
        return old, 'stale'
    new = read_tsv_dict(tmp, keyfield); os.remove(tmp)
    if full:
        old = {}
    n0 = len(old); old.update(new)
    write_tsv_dict(path, old, fields)
    meta.update(fetched=NOW.isoformat())
    if full:
        meta['last_full'] = NOW.isoformat()
    json.dump(meta, open(meta_p, 'w'))
    log(f'ENA {key}: {"full" if full else "incremental"} fetch {len(new)} rows, total {len(old)} (was {n0})')
    return old, ('full' if full else 'incremental')


def collect_ena(C, only, force):
    """Return {(org, study): record}."""
    O = C['organisms']; filt = omic_filter(C)
    runs_by_org = {}
    for k, o in O.items():
        if o['kind'] != 'parasite' or (only and k not in only):
            continue
        rows, how = ena_incremental(C, k, f'tax_tree({o["taxon"]}) AND {filt}', ENA_FIELDS, 'run_accession', force=force)
        runs_by_org[k] = rows
    # studies from parasite runs -> check for host runs in the same studies (mixed-taxon) + text-matched studies
    par_studies = collections.defaultdict(set)
    for k, rows in runs_by_org.items():
        for r in rows.values():
            par_studies[r['study_accession']].add(k)
    hosts = {k: o for k, o in O.items() if o['kind'] == 'host' and (not only or k in only)}
    host_runs = {}
    if hosts:
        kw = C['parasite_keywords']
        tq = ' OR '.join(f'study_title="*{w}*" OR study_description="*{w}*"' for w in kw)
        text_studies, how = ena_incremental(C, 'hosttext_studies', f'({tq})', 'study_accession,study_title,first_public,geo_accession', 'study_accession', result='study', force=force)
        cand = {x for x in (set(par_studies) | set(text_studies)) if re.fullmatch(r'PRJ[EDN][A-Z]\d+', x or '')}
        cdir = C['paths']['cache']; chk_p = f'{cdir}/ena_host_checked.json'
        checked = json.load(open(chk_p)) if os.path.exists(chk_p) else {}
        host_p = f'{cdir}/ena_host_runs.tsv'
        hrows = read_tsv_dict(host_p, 'run_accession')
        todo = sorted(s for s in cand if s not in checked or (NOW - datetime.fromisoformat(checked[s])).days >= 30)
        log(f'ENA hosts: {len(cand)} candidate studies, {len(todo)} to (re)check')
        hq = '(' + ' OR '.join(f'tax_tree({o["taxon"]})' for o in hosts.values()) + ')'
        n = C['ena']['host_chunk']
        for i in range(0, len(todo), n):
            ch = todo[i:i + n]
            q = f'{hq} AND ({" OR ".join("study_accession=" + s for s in ch)}) AND {filt}'
            tmp = f'{cdir}/ena_hostchunk.tsv'
            try:
                ena_query(C, q, ENA_FIELDS, tmp)
            except Exception as e:
                fail('ENA', f'host chunk {i}', e)
                continue
            hrows.update(read_tsv_dict(tmp, 'run_accession')); os.remove(tmp)
            for s in ch:
                checked[s] = NOW.isoformat()
            if (i // n) % 10 == 9:
                write_tsv_dict(host_p, hrows, ENA_FIELDS); json.dump(checked, open(chk_p, 'w'))
        write_tsv_dict(host_p, hrows, ENA_FIELDS); json.dump(checked, open(chk_p, 'w'))
        # assign host runs to host organisms by scientific name
        for r in hrows.values():
            for k, o in hosts.items():
                if o['name'].lower().split()[0:2] == r['scientific_name'].lower().split()[0:2] or r['scientific_name'].lower().startswith(o['name'].lower()):
                    host_runs.setdefault(k, {})[r['run_accession']] = r; break
        runs_by_org.update(host_runs)
    # aggregate
    recs = {}
    for org, rows in runs_by_org.items():
        by = collections.defaultdict(list)
        for r in rows.values():
            if ena_type(r) != 'other' and r['library_strategy'] not in ('AMPLICON', 'FL-cDNA', 'CLONE', 'EST', 'WGS', 'WXS', 'Tn-Seq'):
                by[r['study_accession']].append(r)
        for s, rs in by.items():
            recs[(org, s)] = ena_record(C, org, s, rs, par_studies)
    return recs


def ena_record(C, org, s, rs, par_studies):
    O = C['organisms']; files = []; types = collections.Counter(); plat = collections.Counter()
    for r in rs:
        types[ena_type(r)] += 1; plat[r['instrument_platform']] += 1
        u = [x for x in r['fastq_ftp'].split(';') if x]; b = r['fastq_bytes'].split(';'); m = r['fastq_md5'].split(';')
        for j, x in enumerate(u):
            files.append({'url': 'ftp://' + x, 'https': 'https://' + x, 'bytes': int(b[j]) if j < len(b) and b[j].isdigit() else 0,
                          'md5': m[j] if j < len(m) else '', 'run': r['run_accession']})
    title = rs[0]['study_title']
    tl = [t for t, _ in types.most_common()]
    notes = []
    if O[org]['kind'] == 'host':
        notes.append('mixed-taxon' if s in par_studies else 'text-match')
        pm = [k for k, o in O.items() if o['kind'] == 'parasite' and o['_rx'].search(title)]
        if pm:
            notes.append('parasite:' + ','.join(pm))
    for p in plat:
        if p in ('ABI_SOLID', 'OXFORD_NANOPORE', 'PACBIO_SMRT'):
            notes.append(f'{p}:{plat[p]}')
    return dict(source='ENA', accession=s, secondary=rs[0]['secondary_study_accession'], org=org, role=O[org]['kind'],
                data_type='+'.join(tl[:2]), primary_type=tl[0], title=title, date=min(r['first_public'] for r in rs),
                n_files=len(files), gb=round(sum(f['bytes'] for f in files) / 1e9, 3), n_runs=len(rs), protocol='ena_ftp',
                files=files, runs={r['run_accession'] for r in rs}, platform='/'.join(sorted(plat)), notes=notes, ids=[s, rs[0]['secondary_study_accession']])


# ----------------------------------------------------------------------------------------------- GEO (E-utilities)
def geo_lookup(C, recs, known_ids):
    p = C['paths']['cache'] + '/geo_map.json'
    gm = json.load(open(p)) if os.path.exists(p) else {}
    EU = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
    budget = C['geo_per_run']
    for r in sorted((r for r in recs if r['source'] == 'ENA' and not r['known'] and r['accession'].startswith('PRJNA')),
                    key=lambda r: (r['role'] != 'parasite', r['org'] != 'Toxoplasma_gondii')):
        a = r['accession']
        if a not in gm:
            if budget <= 0:
                continue
            budget -= 1
            try:
                d = json.loads(http(EU + 'esearch.fcgi', {'db': 'gds', 'term': f'{a}[BioProject] AND gse[Entry Type]', 'retmode': 'json', 'tool': 'parascape_discovery'}, pause=0.4))
                ids = d['esearchresult']['idlist']; acc = ''
                if ids:
                    s = json.loads(http(EU + 'esummary.fcgi', {'db': 'gds', 'id': ids[0], 'retmode': 'json', 'tool': 'parascape_discovery'}, pause=0.4))
                    acc = s['result'][ids[0]].get('accession', '')
                gm[a] = acc
            except Exception as e:
                fail('GEO', a, e); continue
        if gm.get(a):
            r['geo'] = gm[a]
            if gm[a] in known_ids:
                r['known'] = True; r['notes'].append('known-via-' + gm[a])
    json.dump(gm, open(p, 'w'))


# ----------------------------------------------------------------------------------------------- MS repositories
def cached_json(path, maxage, fetch, force=False):
    if not force and os.path.exists(path) and age_days(path) < maxage:
        return json.load(open(path)), 'cached'
    try:
        d = fetch()
        json.dump(d, open(path + '.tmp', 'w')); os.replace(path + '.tmp', path)
        return d, 'fresh'
    except Exception as e:
        fail(os.path.basename(path), 'fetch', e)
        if os.path.exists(path):
            return json.load(open(path)), 'stale'
        return None, 'missing'


def fetch_pride(C, kw):
    out = {}; page = 0
    while True:
        d = json.loads(http(C['pride']['base'] + '/search/projects', {'keyword': kw, 'pageSize': 100, 'page': page}, pause=C['pause_s'], retries=2, timeout=60))
        if not d:
            break
        for r in d:
            out[r['accession']] = {k: r.get(k) for k in ('accession', 'title', 'projectDescription', 'keywords', 'organisms', 'sampleAttributes',
                                                         'publicationDate', 'submissionDate', 'instruments', 'experimentTypes', 'projectTags', 'diseases')}
            out[r['accession']]['projectDescription'] = (out[r['accession']]['projectDescription'] or '')[:2000]
        page += 1
        if len(d) < 100 or page > 60:
            break
    return out


def collect_pride(C, force):
    recs = {}; res = {}
    bad = 0
    for kw in C['pride']['keywords']:
        if bad >= 2:
            log(f'PRIDE {kw}: skipped (API unavailable)'); d = None
            p = f'{C["paths"]["cache"]}/pride_{kw}.json'
            if os.path.exists(p):
                res.update(json.load(open(p)))
            continue
        d, how = cached_json(f'{C["paths"]["cache"]}/pride_{kw}.json', C['refresh_days'], lambda kw=kw: fetch_pride(C, kw), force)
        bad = bad + 1 if how in ('stale', 'missing') else 0
        if d:
            res.update(d)
        log(f'PRIDE {kw}: {how} {len(d or {})}')
    for a, r in res.items():
        sp = r.get('organisms') or []
        if isinstance(sp, str):
            sp = [sp]
        recs[a] = dict(accession=a, px=a, title=r.get('title') or '', text=' '.join(str(x) for x in [r.get('title'), r.get('projectDescription'), r.get('keywords'), r.get('projectTags'), r.get('experimentTypes')] if x),
                       species=' ; '.join(sp), date=(r.get('publicationDate') or '')[:10], source='PRIDE', protocol='pride_ftp', extra={})
    return recs


def fetch_massive(C):
    p = C['paths']['cache'] + '/massive_datasets_raw.json'
    http(C['massive']['list_url'], dest=p, timeout=900, retries=C['retries'])
    d = json.loads(open(p, encoding='utf-8', errors='replace').read(), strict=False)['datasets']
    return d


def collect_massive(C, par_rx, force):
    p = C['paths']['cache'] + '/massive_hits.json'
    def fetch():
        d = fetch_massive(C); out = {}
        for x in d:
            blob = ' '.join(str(x.get(k, '')) for k in ('title', 'description', 'keywords', 'species'))
            if par_rx.search(blob):
                out[x['dataset']] = {k: x.get(k) for k in ('dataset', 'title', 'description', 'keywords', 'species', 'createdMillis', 'fileCount', 'fileSizeKB', 'px', 'instrument', 'status')}
        out['_total'] = len(d)
        return out
    d, how = cached_json(p, C['refresh_days'], fetch, force)
    recs = {}
    for a, x in (d or {}).items():
        if a == '_total':
            continue
        ms = int(x.get('createdMillis') or 0)
        recs[a] = dict(accession=a, px=x.get('px') or '', title=x.get('title') or '', text=' '.join(str(x.get(k) or '') for k in ('title', 'description', 'keywords')),
                       species=(x.get('species') or '').replace('not applicable', ''), date=datetime.fromtimestamp(ms / 1000, timezone.utc).strftime('%Y-%m-%d') if ms else '',
                       source='MassIVE', protocol='massive_ftps', extra={'n_files': x.get('fileCount'), 'kb': x.get('fileSizeKB')})
    log(f'MassIVE: {how}, {len(recs)} text/species hits of {(d or {}).get("_total")}')
    return recs


def collect_jpost(C, par_rx, force):
    p = C['paths']['cache'] + '/jpost_hits.json'
    def fetch():
        out = {}; pg = 1; tot = 0
        while True:
            d = json.loads(http(C['jpost']['proxi'], {'resultType': 'compact', 'pageSize': 100, 'pageNumber': pg}, timeout=180, pause=0.3, retries=C['retries']))
            if not d:
                break
            tot += len(d)
            for x in d:
                blob = json.dumps({k: x.get(k) for k in ('title', 'description', 'keywords', 'species')})
                if par_rx.search(blob):
                    out[x['accession'][0]['value']] = x
            pg += 1
            if len(d) < 100 or pg > 400:
                break
        out['_total'] = tot
        return out
    d, how = cached_json(p, C['refresh_days'], fetch, force)
    recs = {}
    for a, x in (d or {}).items():
        if a == '_total':
            continue
        acc = [t['value'] for t in x['accession']]
        px = next((v for v in acc if v.startswith('PXD')), '')
        sp = [t.get('value', '') for s in x.get('species', []) for t in s.get('terms', []) if t.get('name', '').startswith('taxonomy: scientific')]
        kw = ' '.join(str(k.get('value', '')) for k in x.get('keywords', []))
        files = [f['value'] for f in x.get('datasetFiles', []) if f.get('value')]
        recs[a] = dict(accession=a, px=px, title=x.get('title') or '', text=' '.join([x.get('title') or '', x.get('description') or '', kw]), species=' ; '.join(sp),
                       date='', source='jPOST', protocol='jpost_ftp', extra={'urls': files, 'n_files': len(files)})
    log(f'jPOST: {how}, {len(recs)} hits of {(d or {}).get("_total")}')
    return recs


def assign_ms(C, r):
    """Return list of (org, role, notes) for one MS record, or [] when out of scope; None if metabolomics."""
    O = C['organisms']; sp = r['species']; text = r['text']
    mt = ms_type(text + ' ' + sp)
    if mt is None:
        return None
    r['data_type'] = mt; r['primary_type'] = mt
    P = [k for k, o in O.items() if o['kind'] == 'parasite' and o['_rx'].search(sp)]
    H = [k for k, o in O.items() if o['kind'] == 'host' and o['_rx'].search(sp)]
    T = [k for k, o in O.items() if o['kind'] == 'parasite' and o['_rx'].search(text)]
    F = [k for k, rx in PAR_FALLBACK.items() if rx.search(text + ' ' + sp)]
    spempty = not re.sub(r'not applicable|n/a|none', '', sp, flags=re.I).strip()
    out = []
    if P:
        out += [(k, 'parasite', []) for k in P]
        out += [(k, 'host', ['mixed-taxon']) for k in H]
    elif T or F:
        if spempty:
            out += [(k, 'parasite', ['species-from-text']) for k in (T or F)]
        else:
            out += [(k, 'host', ['text-match', 'parasite:' + ','.join(T or F)]) for k in H]
    return out


# ----------------------------------------------------------------------------------------------- ftp listing
VENDOR = re.compile(r'\.(raw|wiff|wiff2|wiff\.scan|d\.zip|baf|tdf)$', re.I)
ARCH = re.compile(r'\.(zip|tar|tar\.gz|tgz|7z|rar)$', re.I)
SKIPDIRS = {'peak', 'ccms_peak', 'ccms_parameters', 'ccms_metadata', 'ccms_statistics', 'ccms_input', 'search', 'result', 'results', 'metadata'}


class Lister:
    def __init__(self, host, tls=False):
        self.host, self.tls, self.f = host, tls, None
    def conn(self):
        if self.tls:
            ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
            f = ftplib.FTP_TLS(context=ctx, timeout=60); f.connect(self.host, 21); f.login(); f.prot_p()
        else:
            f = ftplib.FTP(self.host, timeout=60); f.connect(self.host, 21); f.login()
        self.f = f
    def ls(self, path, tries=3):
        for k in range(tries):
            try:
                if not self.f:
                    self.conn()
                lines = []; time.sleep(0.4)
                self.f.retrlines('LIST ' + path, lines.append)
                out = []
                for l in lines:
                    p = l.split(None, 8)
                    if len(p) >= 9:
                        out.append((p[8], l[0] == 'd', int(p[4])))
                return out
            except (ftplib.error_perm, ftplib.error_temp):
                raise
            except Exception:
                self.f = None; time.sleep(2 * (k + 1))
        raise RuntimeError('ftp listing failed ' + path)
    def walk(self, path, depth=0):
        files = []
        for name, isd, sz in self.ls(path):
            full = path.rstrip('/') + '/' + name
            if isd:
                if depth < 5 and name.lower() not in SKIPDIRS:
                    files += self.walk(full, depth + 1)
            else:
                files.append((full, name, sz))
        return files


def pick_raw(files):
    v = [x for x in files if VENDOR.search(x[1]) or ARCH.search(x[1])]
    if v:
        return v
    m = [x for x in files if re.search(r'\.(mzML|mzXML|mgf)(\.gz)?$', x[1], re.I)]
    return m or [x for x in files if not re.search(r'(readme|checksum|\.txt$|\.mzid|\.pdf$|\.xml$|\.tsv$|\.csv$)', x[1], re.I)]


def list_ms_dataset(C, L, r):
    src = r['source']; host = C[{'PRIDE': 'pride', 'MassIVE': 'massive', 'jPOST': 'jpost'}[src]]['ftp_host']
    if src == 'PRIDE':
        y, m = r['date'][:4], r['date'][5:7]
        base = f'/pride/data/archive/{y}/{m}/{r["accession"]}'
        files = L.walk(base)
        proto = 'ftp'
    elif src == 'jPOST':
        base = '/' + r['accession']; files = L.walk(base)
    else:
        loc = L.__dict__.setdefault('locs', {}).get(r['accession'])
        if not loc:
            for v in sorted((n for n, d, s in L.ls('/') if re.fullmatch(r'v\d\d', n)), reverse=True):
                try:
                    if not L.f:
                        L.conn()
                    L.f.cwd(f'/{v}/{r["accession"]}'); loc = v; L.f.cwd('/'); break
                except (ftplib.error_perm, ftplib.error_temp):
                    continue
                except Exception:
                    L.f = None; continue
            if not loc:
                raise RuntimeError('dataset directory not found on massive-ftp')
            L.locs[r['accession']] = loc
        base = f'/{loc}/{r["accession"]}'; files = L.walk(base)
    sel = pick_raw(files)
    chk = {}
    return [{'url': f'ftp://{host}{p}'.replace(' ', '%20'), 'bytes': sz, 'md5': '', 'name': n} for p, n, sz in sel]


# ----------------------------------------------------------------------------------------------- download test
def pick_test_file(files, lim):
    if not files:
        return None
    big = [f for f in files if f['bytes'] >= lim]
    if big:
        return min(big, key=lambda f: f['bytes'])
    return max(files, key=lambda f: f['bytes'])


def curl_range(url, n, timeout, insecure=False):
    fd, tmp = tempfile.mkstemp(prefix='disc_', dir='/media/carruthers/mnt2/parascape/discovery_cache')
    os.close(fd)
    try:
        cmd = ['curl', '-sS', '-r', f'0-{n - 1}', '--connect-timeout', '25', '--max-time', str(timeout), '-o', tmp, '-w', '%{http_code}', url]
        if insecure:
            cmd[1:1] = ['--ssl-reqd', '-k']
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 30)
        got = os.path.getsize(tmp)
        with open(tmp, 'rb') as f:
            head = f.read(512)
        return p.returncode, p.stdout.strip(), p.stderr.strip()[:160], got, head
    finally:
        try:
            os.remove(tmp)
        except OSError:
            pass


def one_test(C, rec):
    n = C['test_bytes']; tf = pick_test_file(rec['files'], n)
    if not tf:
        return dict(status='fail', reason='no files listed', date=NOW.date().isoformat(), file='', proto='')
    urls = [(tf['url'], rec['protocol'])]
    if rec['source'] == 'ENA':
        urls = [(tf['https'], 'https'), (tf['url'], 'ftp'), (tf['https'], 'https')]
    elif rec['source'] == 'PRIDE':
        urls = [(tf['url'], 'ftp'), (tf['url'].replace('ftp://', 'https://', 1), 'https')]
    fails = []
    for ui, (url, pr) in enumerate(urls):
        if ui == 2:
            time.sleep(6)
        insecure = rec['source'] == 'MassIVE'
        try:
            rc, code, err, got, head = curl_range(url, n, C['test_timeout_s'], insecure)
        except Exception as e:
            fails.append(f'{pr}: {e!r}'[:200]); continue
        want = min(tf['bytes'], n) if tf['bytes'] else 1
        name = url.split('?')[0].lower()
        if rc != 0 and got == 0:
            fails.append(f'{pr}: curl rc={rc} {err}'); continue
        if got <= 0:
            fails.append(f'{pr}: 0 bytes received'); continue
        if pr == 'https' and code not in ('200', '206'):
            fails.append(f'{pr}: http {code}'); continue
        if name.endswith('.gz') and head[:2] != b'\x1f\x8b':
            fails.append(f'{pr}: bad gzip magic {head[:4].hex()}'); continue
        if re.search(rb'<html|<!doctype html', head[:300].lower()):
            fails.append(f'{pr}: html error page'); continue
        if got < want and rc == 0:
            fails.append(f'{pr}: truncated {got}<{want}'); continue
        return dict(status='ok', reason=f'{got} bytes via {pr}' + (' (after retry)' if fails else ''), date=NOW.date().isoformat(), file=url.rsplit('/', 1)[-1], proto=pr)
    return dict(status='fail', reason=' | '.join(fails), date=NOW.date().isoformat(), file=tf['url'].rsplit('/', 1)[-1], proto=urls[0][1])


# ----------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', default=HERE + '/config.json')
    ap.add_argument('--sources', default='ena,pride,massive,jpost')
    ap.add_argument('--organisms', default='')
    ap.add_argument('--no-test', action='store_true')
    ap.add_argument('--force', action='store_true')
    a = ap.parse_args()
    C = json.load(open(a.config)); P = C['paths']
    only = set(a.organisms.split(',')) if a.organisms else set()
    srcs = set(a.sources.split(','))
    for d in ('out', 'cache'):
        os.makedirs(P[d], exist_ok=True)
    os.makedirs(P['out'] + '/download_info', exist_ok=True)
    lock = open(P['cache'] + '/discover.lock', 'w')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        print('another discovery run is active'); return 0
    t0 = time.time(); par_rx = build_rx(C)
    kn_ids, kn_runs, staged = load_known(C)
    log(f'known: {len(kn_ids)} ids, {len(kn_runs)} runs')
    recs = []
    if 'ena' in srcs:
        for (org, s), r in collect_ena(C, only, a.force).items():
            r['known'] = bool(set(r['ids']) & set(kn_ids)) or (bool(r['runs']) and r['runs'] <= kn_runs)
            nk = len(r['runs'] & kn_runs)
            if nk and not r['known']:
                r['notes'].append(f'partial:{nk}/{len(r["runs"])} runs known')
            r['geo'] = ''
            recs.append(r)
        geo_lookup(C, recs, kn_ids)
    ms = {}
    if 'pride' in srcs:
        ms.update({('PRIDE', k): v for k, v in collect_pride(C, a.force).items()})
    if 'massive' in srcs:
        ms.update({('MassIVE', k): v for k, v in collect_massive(C, par_rx, a.force).items()})
    if 'jpost' in srcs:
        ms.update({('JPST', k): v for k, v in collect_jpost(C, par_rx, a.force).items()})
    excluded_meta = 0; ms_recs = []
    for key, r in ms.items():
        asg = assign_ms(C, r)
        if asg is None:
            excluded_meta += 1; continue
        for org, role, notes in asg:
            if only and org not in only:
                continue
            x = dict(r); x.update(org=org, role=role, notes=list(notes), runs=set(), files=[], geo='', ids=[r['accession'], r['px']],
                                 n_files=int(r['extra'].get('n_files') or 0), gb=round(float(r['extra'].get('kb') or 0) / 1e6, 3), n_runs=0, platform='', secondary=r['px'])
            x['known'] = bool(set(i for i in x['ids'] if i) & set(kn_ids))
            ms_recs.append(x)
    # PRIDE host-organism mention in organisms but not in OMICS scope is handled by assign_ms
    recs += ms_recs
    for r in recs:
        st = staged.get(r['accession']) or staged.get(r.get('secondary') or '~')
        if st and not r['known']:
            r['notes'].append('staged-in-rescan:' + st)
    log(f'{len(recs)} dataset-organism rows; {sum(not r["known"] for r in recs)} new; {excluded_meta} metabolomics excluded')

    # --- file listing for NEW MS datasets (cap per run)
    state_p = P['cache'] + '/ms_files.json'
    msf = json.load(open(state_p)) if os.path.exists(state_p) else {}
    listers = {'PRIDE': Lister(C['pride']['ftp_host']), 'MassIVE': Lister(C['massive']['ftp_host'], tls=True), 'jPOST': Lister(C['jpost']['ftp_host'])}
    budget = C['ms_listing_per_run']; seen = set()
    for r in sorted((r for r in recs if r['source'] in listers and not r['known']), key=lambda r: r['org'] != 'Toxoplasma_gondii'):
        k = r['source'] + '|' + r['accession']
        if k not in msf or (msf[k].get('err') and (NOW.date() - date.fromisoformat(msf[k].get('date', '2000-01-01'))).days >= 7):
            if k in seen or budget <= 0:
                continue
            seen.add(k); budget -= 1
            try:
                msf[k] = {'files': list_ms_dataset(C, listers[r['source']], r), 'date': NOW.date().isoformat()}
                if not msf[k]['files']:
                    msf[k]['err'] = 'no raw files found in listing'
            except Exception as e:
                msf[k] = {'files': [], 'err': repr(e)[:200], 'date': NOW.date().isoformat()}
                fail(r['source'], 'listing ' + r['accession'], e)
            json.dump(msf, open(state_p, 'w')); log('listed', k, len(msf[k]['files']), msf[k].get('err', ''))
        if k in msf and msf[k]['files']:
            r['files'] = msf[k]['files']; r['n_files'] = len(r['files'])
            r['gb'] = round(sum(f['bytes'] for f in r['files']) / 1e9, 3)
        elif k in msf:
            r['notes'].append('listing:' + msf[k].get('err', ''))
    json.dump(msf, open(state_p, 'w'))

    # --- download tests (NEW only; failures re-tested every run)
    tp = P['cache'] + '/tests.json'
    tests = json.load(open(tp)) if os.path.exists(tp) else {}
    todo = []; seen = set()
    for r in recs:
        k = r['source'] + '|' + r['accession']
        if r['known'] or k in seen:
            continue
        seen.add(k)
        if r['files'] and (k not in tests or tests[k]['status'] != 'ok'):
            todo.append((k, r))
    if a.no_test:
        todo = []
    todo = todo[:C['max_tests_per_run']]
    log(f'download tests: {len(todo)} to run')
    lk = threading.Lock(); done = [0]
    def work(item):
        k, r = item
        t = one_test(C, r)
        with lk:
            tests[k] = t; done[0] += 1
            if done[0] % 50 == 0:
                json.dump(tests, open(tp, 'w')); log(f'  tested {done[0]}/{len(todo)}')
        time.sleep(0.3)
    with ThreadPoolExecutor(C['test_workers']) as ex:
        list(ex.map(work, todo))
    json.dump(tests, open(tp, 'w'))

    # --- outputs
    out = P['out']; O = C['organisms']
    for r in recs:
        k = r['source'] + '|' + r['accession']; t = tests.get(k)
        if r['known']:
            r['test'] = 'not_tested(known)'; r['test_date'] = ''
        elif t:
            r['test'] = 'ok' if t['status'] == 'ok' else 'fail: ' + t['reason']; r['test_date'] = t['date']
        else:
            r['test'] = 'pending'; r['test_date'] = ''
    cols = ['accession', 'source', 'data_type', 'title', 'date', 'n_files', 'GB', 'protocol', 'test_status', 'test_date', 'known_new',
            'organism', 'role', 'n_runs', 'secondary', 'geo', 'platform', 'notes']
    def row(r):
        return [r['accession'], r['source'], r['data_type'], r['title'].replace('\t', ' ').replace('\n', ' '), r['date'], r['n_files'], r['gb'], r['protocol'],
                r['test'], r['test_date'], 'known' if r['known'] else 'new', r['org'], r['role'], r['n_runs'], r.get('secondary', ''), r.get('geo', ''),
                r['platform'], ';'.join(r['notes'])]
    def wtsv(p, rs):
        with open(p + '.tmp', 'w', newline='', encoding='utf-8') as f:
            w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(cols)
            for r in sorted(rs, key=lambda r: (r['known'], r['date'] or '', r['accession']), reverse=False):
                w.writerow(row(r))
        os.replace(p + '.tmp', p)
    orgs = list(O) + list(C['fallback_groups'])
    summary = {'generated': NOW.isoformat(), 'per_organism': {}, 'new_by_type': {}, 'failures': [], 'sources': sorted(srcs), 'excluded_metabolomics': excluded_meta}
    byorg = collections.defaultdict(list)
    for r in recs:
        byorg[r['org']].append(r)
    for org in orgs:
        rs = byorg.get(org, [])
        wtsv(f'{out}/{org}.tsv', rs)
        s = {'total': len(rs), 'known': sum(r['known'] for r in rs), 'new': sum(not r['known'] for r in rs),
             'test_ok': sum((not r['known']) and r['test'] == 'ok' for r in rs), 'test_fail': sum((not r['known']) and r['test'].startswith('fail') for r in rs),
             'test_pending': sum((not r['known']) and r['test'] == 'pending' for r in rs), 'new_GB': round(sum(r['gb'] for r in rs if not r['known']), 1),
             'kind': O.get(org, {}).get('kind', 'parasite')}
        summary['per_organism'][org] = s
    newr = [r for r in recs if not r['known']]
    wtsv(out + '/all_new.tsv', newr)
    for r in newr:
        t = summary['new_by_type'].setdefault(r['primary_type'], {'datasets': 0, 'GB': 0.0}); t['datasets'] += 1; t['GB'] = round(t['GB'] + r['gb'], 1)
    summary['failures'] = [list(f) for f in FAILURES]
    summary['test_failures'] = [{'accession': r['accession'], 'source': r['source'], 'organism': r['org'], 'reason': r['test']} for r in newr if r['test'].startswith('fail')]
    summary['runtime_s'] = round(time.time() - t0)
    json.dump(summary, open(out + '/summary.json', 'w'), indent=1)
    # download info (prepared, never executed)
    di = collections.defaultdict(dict)
    for r in newr:
        e = di[r['source']].setdefault(r['accession'], {'accession': r['accession'], 'source': r['source'], 'organisms': [], 'title': r['title'], 'type': r['data_type'],
                                                       'protocol': r['protocol'], 'test': r['test'], 'files': [{k: v for k, v in f.items() if k in ('url', 'https', 'bytes', 'md5', 'run', 'name')} for f in r['files']]})
        di[r['source']][r['accession']]['organisms'].append(r['org'])
    for src, d in di.items():
        with open(f'{out}/download_info/{src}_new.jsonl.tmp', 'w') as f:
            for v in d.values():
                f.write(json.dumps(v) + '\n')
        os.replace(f'{out}/download_info/{src}_new.jsonl.tmp', f'{out}/download_info/{src}_new.jsonl')
    # changes log
    sp = P['cache'] + '/state.json'
    prev = json.load(open(sp)) if os.path.exists(sp) else None
    cur = {f'{r["source"]}|{r["accession"]}|{r["org"]}': ['known' if r['known'] else 'new', 'ok' if r['test'] == 'ok' else ('fail' if r['test'].startswith('fail') else r['test'])] for r in recs}
    lines = []
    if prev is None:
        lines.append(f'baseline run: {len(cur)} dataset-organism rows ({sum(v[0] == "new" for v in cur.values())} new) recorded')
    else:
        for k, v in sorted(cur.items()):
            if k not in prev:
                lines.append(f'APPEARED {v[0]} {k}')
            elif prev[k] != v:
                lines.append(f'CHANGED {k}: {prev[k]} -> {v}')
        for k in prev:
            if k not in cur:
                lines.append(f'DISAPPEARED {k}')
    with open(f'{out}/changes_{NOW.date().isoformat()}.log', 'a') as f:
        f.write(f'## run {NOW.isoformat()}  ({len(lines)} changes)\n' + '\n'.join(lines) + '\n')
    if not FAILURES or True:
        json.dump(cur, open(sp, 'w'))
    log(f'done in {summary["runtime_s"]} s; failures: {len(FAILURES)}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
