"""Instruction 126: the host fingerprint read off the kept read subsamples -- no download at all.

This is what the subsamples of part 1 are for: every check that needs reads can be repeated, or added later, on
the copy in the store. Here each run with a kept subsample is genotyped at the human SNP panel and every pair is
compared, which shows whether two runs share a donor or line. Runs of one study may or may not share a donor, so
the agreement values are reported as measurements, not scored against a truth.
"""
import itertools
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, '/media/carruthers/mnt2/parascape/wt-hostfacing')
from parascape import strain_check as sc

OUT = sc.PANEL_DIR / 'fingerprint_from_subsamples'
OUT.mkdir(parents=True, exist_ok=True)
runs = []
for store in (sc.TOXO_STORE, sc.PF_STORE):
    for meta in sorted((store / 'rnaseq').glob('*/*/reads_subsample_2M.json')):
        rec = json.loads(meta.read_text())
        if rec.get('saved'):
            runs.append((meta.parent, rec))
print(f'{len(runs)} runs with a kept subsample', flush=True)

fp = {}
for d, rec in runs:
    dest = OUT / f'{d.name}.json'
    if not dest.exists():
        paths = [d / f for f in rec['files']]
        res = sc.check_reads(paths, 'pf' if 'plasmodium' in str(d) else 'toxoplasma',
                             row={'run_accession': d.name, 'study': d.parent.name}, out=str(dest))
    res = json.loads(dest.read_text())
    g = (res.get('host') or {}).get('fingerprint') or {}
    host = (res.get('host') or {}).get('species')
    print(f'{d.parent.name}\t{d.name}\thost {host}\t{g.get("sites_genotyped")} sites\t'
          f'het {g.get("heterozygous_share")}', flush=True)
    if g.get('genotypes'):
        fp[d.name] = {'study': d.parent.name, **g}

rows = []
for a, b in itertools.combinations(sorted(fp), 2):
    r = sc.compare_genotypes(fp[a]['genotypes'], fp[b]['genotypes'])
    rows.append({'a': a, 'b': b, 'same_study': fp[a]['study'] == fp[b]['study'], **r})
    print(f'{a} ({fp[a]["study"]}) vs {b} ({fp[b]["study"]}): {r["call"]} '
          f'({r.get("agreement")} over {r["shared_sites"]} sites)', flush=True)
sc._save_json(OUT / 'summary.json', {'pairs': rows, 'runs_with_fingerprint': len(fp),
                                     'runs_with_subsample': len(runs), 'when': time.strftime('%F %T')})
print('# done', flush=True)
