"""Fetch the ENA run list of one study and write its sample sheet.

Output <out>/runs.tsv: one row per run, with the sample it belongs to
(GSM accession from experiment_title, else sample_accession), the assay
(atac / chip), the role (signal / control) and, for ChIP signal samples,
the control sample it is paired with.

Pairing rule for ChIP: a sample is a control when its title says input,
IgG, mock, "no antibody", or parental/untagged (mock ChIP on the untagged
parent of an epitope-tagged line). A signal sample takes the control whose title
is the same after the role word and replicate tokens are removed; if no
title matches and the study has exactly one control group, every signal
sample uses it; otherwise the sample is run without a control (MACS3 local
lambda) and flagged pair=none. Check runs.tsv before calling peaks.

Usage: python ena_manifest.py STUDY OUTDIR
"""
import argparse
import csv
import io
import re
import sys
import urllib.request

FIELDS = ('run_accession,sample_accession,experiment_accession,library_layout,library_strategy,'
          'instrument_model,read_count,base_count,sample_title,experiment_title,fastq_ftp,fastq_md5,'
          'fastq_bytes,scientific_name')
CONTROL = re.compile(r'\b(input|igg|mock|no[ _-]?antibody|no[ _-]?ab|parental|untagged)\b', re.I)
REP = re.compile(r'([ _-]?(rep(licate)?[ _-]?\d+|r\d+|\d+))$', re.I)

ap = argparse.ArgumentParser()
ap.add_argument('study')
ap.add_argument('out')
a = ap.parse_args()

url = (f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={a.study}'
       f'&result=read_run&fields={FIELDS}&format=tsv')
txt = urllib.request.urlopen(url, timeout=120).read().decode()
runs = list(csv.DictReader(io.StringIO(txt), delimiter='\t'))
if not runs:
    sys.exit(f'no runs for {a.study}')


def base(title):
    t = CONTROL.sub('', title)
    t = re.sub(r'\b(ip|chip|antibody)\b', '', t, flags=re.I)
    t = re.sub(r'[ _-]+', ' ', t).strip()
    return REP.sub('', t).strip().lower()


for r in runs:
    m = re.search(r'(GSM\d+)', r['experiment_title'])
    r['sample'] = m.group(1) if m else r['sample_accession']
    strat = r['library_strategy'].lower()
    r['assay'] = 'atac' if 'atac' in strat else 'chip'
    r['role'] = 'control' if (r['assay'] == 'chip' and CONTROL.search(r['sample_title'])) else 'signal'
    r['label'] = re.sub(r'[^A-Za-z0-9]+', '_', r['sample_title']).strip('_')

controls = {}
for r in runs:
    if r['role'] == 'control':
        controls.setdefault(base(r['sample_title']), set()).add(r['sample'])
for r in runs:
    r['control'], r['pair'] = '', ''
    if r['assay'] != 'chip' or r['role'] == 'control':
        continue
    b = base(r['sample_title'])
    if b in controls and len(controls[b]) == 1:
        r['control'], r['pair'] = next(iter(controls[b])), 'title_match'
    elif len(controls) == 1 and len(next(iter(controls.values()))) >= 1:
        # one control group (possibly replicate inputs): match replicate number if possible
        cs = sorted(next(iter(controls.values())))
        rep = REP.search(r['sample_title'])
        lab = {s: next(x['sample_title'] for x in runs if x['sample'] == s) for s in cs}
        hit = [s for s in cs if rep and REP.search(lab[s]) and REP.search(lab[s]).group(1).strip(' _-') == rep.group(1).strip(' _-')]
        r['control'] = hit[0] if len(hit) == 1 else cs[0]
        r['pair'] = 'replicate_match' if len(hit) == 1 else 'single_control_group'
    else:
        r['pair'] = 'none'

cols = ['run_accession', 'sample', 'label', 'assay', 'role', 'control', 'pair', 'library_layout',
        'library_strategy', 'instrument_model', 'read_count', 'base_count', 'sample_title',
        'fastq_ftp', 'fastq_md5', 'fastq_bytes', 'scientific_name']
import pathlib
pathlib.Path(a.out).mkdir(parents=True, exist_ok=True)
with open(pathlib.Path(a.out) / 'runs.tsv', 'w', newline='') as f:
    w = csv.DictWriter(f, cols, delimiter='\t', extrasaction='ignore')
    w.writeheader()
    for r in sorted(runs, key=lambda r: (r['sample'], r['run_accession'])):
        w.writerow(r)
for r in sorted(runs, key=lambda r: r['sample']):
    print(r['run_accession'], r['sample'], r['assay'], r['role'], r['control'] or '-', r['pair'] or '-', r['sample_title'], sep='\t')
