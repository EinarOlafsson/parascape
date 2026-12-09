"""Instruction 126: does the human fingerprint tell samples of one donor from samples of another?

Four prostate lines of GSE25183 (Olarerin-George & Hogenesch's Table 1 series, human RNA-seq with no parasite):
LNCaP and its derivative LNCaP-CDS1 come from one donor, PC3 and DU145 from two others. Reads are streamed from
ENA, each run is genotyped at the panel's common exonic SNPs, and every pair is compared.
"""
import itertools
import json
import subprocess
import sys
import time

sys.path.insert(0, '/media/carruthers/mnt2/parascape/wt-hostfacing')
from parascape import strain_check as sc

NAMES = {'SRR073742': 'LNCaP', 'SRR073747': 'LNCaP-CDS1 (LNCaP derivative, same donor)', 'SRR073753': 'PC3',
         'SRR073735': 'DU145'}
EXPECT = {('SRR073742', 'SRR073747'): 'same line or donor'}
OUT = sc.PANEL_DIR / 'validation_fingerprint'
OUT.mkdir(parents=True, exist_ok=True)

for run in NAMES:
    dest = OUT / f'{run}.json'
    for attempt in range(3):
        if dest.exists():
            break
        urls, _meta = sc._ena_fastq(run)
        if not urls:
            print(f'{run}: no FASTQ at ENA', flush=True)
            break
        res = sc.check_reads(urls, 'toxoplasma', row={'run_accession': run}, out=str(OUT / f'{run}.tmp.json'))
        g = (res.get('host') or {}).get('fingerprint') or {}
        n = g.get('sites_genotyped') or 0
        print(f'{run} attempt {attempt + 1}: {n} sites genotyped', flush=True)
        if n >= sc.HUMAN_MIN_SITES:
            (OUT / f'{run}.tmp.json').replace(dest)
            break
        (OUT / f'{run}.tmp.json').unlink(missing_ok=True)
        time.sleep(30)

fp = {}
for run in NAMES:
    f = OUT / f'{run}.json'
    if not f.exists():
        continue
    g = (json.loads(f.read_text()).get('host') or {}).get('fingerprint') or {}
    if g.get('genotypes'):
        fp[run] = g
        print(f'{run}\t{NAMES[run]}\t{g["sites_genotyped"]} sites\thet {g["heterozygous_share"]}', flush=True)

rows = []
for a, b in itertools.combinations(sorted(fp), 2):
    r = sc.compare_genotypes(fp[a]['genotypes'], fp[b]['genotypes'])
    want = EXPECT.get((a, b)) or EXPECT.get((b, a)) or 'different line or donor'
    verdict = 'correct' if r['call'] == want else ('undetermined' if r['call'] == 'undetermined' else 'wrong')
    rows.append({'a': a, 'b': b, 'a_name': NAMES[a], 'b_name': NAMES[b], 'expected': want,
                 'call': r['call'], 'agreement': r.get('agreement'), 'shared_sites': r['shared_sites'],
                 'verdict': verdict})
    print(f'{NAMES[a]} vs {NAMES[b]}: {r["call"]} ({r.get("agreement")} over {r["shared_sites"]} sites) '
          f'-> {verdict}', flush=True)
sc._save_json(OUT / 'summary.json', {'pairs': rows, 'panel': str(sc.PANEL_DIR / 'human_snps.npz'),
                                     'when': time.strftime('%F %T')})
print('# ' + ', '.join(f'{v} {sum(1 for r in rows if r["verdict"] == v)}'
                       for v in ('correct', 'wrong', 'undetermined')), flush=True)
