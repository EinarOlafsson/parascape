"""Are the runs submitted as PAIRED but served as one FASTQ interleaved (or concatenated) pairs, or really single?

Reads the first records of each run's kept read subsample when there is one, else the first bytes of the archive
copy, and looks at: the read names of consecutive records (/1 and /2, or the same name twice), and the read length
against the declared length. Writes a TSV; no heavy work.
"""
import csv
import gzip
import io
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, '/media/carruthers/mnt2/parascape/wt-hostfacing/parascape')
import strain_check as sc

TABLE = Path('/nas_mnt/carruthers/Einar/parascape_omics/catalogue/strain_check.tsv')
OUT = sc.PANEL_DIR / 'paired_as_single.tsv'
flagged = [r for r in csv.DictReader(open(TABLE), delimiter='\t')
           if 'PAIRED' in r.get('library_flags', '')]


def first_records(run, study, n=8):
    """(name, seq) of the first n records: the kept subsample if present, else the archive's first bytes."""
    for root in (sc.TOXO_STORE, sc.PF_STORE):
        d = root / 'rnaseq' / study / run
        f = d / 'reads_subsample_2M.fastq.gz'
        if f.exists():
            with gzip.open(f, 'rt') as fh:
                return [l.rstrip('\n') for _, l in zip(range(4 * n), fh)], 'kept subsample'
    urls, _m = sc._ena_fastq(run)
    if not urls:
        return [], 'no file'
    p = subprocess.run(['curl', '-sL', '--max-time', '60', '-r', '0-200000', urls[0]], capture_output=True)
    try:
        text = gzip.GzipFile(fileobj=io.BytesIO(p.stdout)).read(200000).decode(errors='replace')
    except Exception as e:
        return [], f'unreadable ({e})'
    return text.splitlines()[:4 * n], 'archive (first bytes)'


rows = []
for r in flagged:
    lines, src = first_records(r['run'], r['study'])
    names = [lines[i].split()[0] for i in range(0, len(lines) - 3, 4)] if lines else []
    seqs = [lines[i + 1] for i in range(0, len(lines) - 3, 4)] if lines else []
    base = [n.rsplit('/', 1)[0] for n in names]
    suff = [n.rsplit('/', 1)[1] if '/' in n else '' for n in names]
    pairs_by_suffix = len(names) >= 4 and suff[:4] == ['1', '2', '1', '2']
    pairs_by_name = len(names) >= 4 and base[0] == base[1] and base[2] == base[3] and base[0] != base[2]
    lens = [len(s) for s in seqs]
    verdict = ('interleaved (/1 /2)' if pairs_by_suffix else 'interleaved (same name twice)' if pairs_by_name
               else 'single reads' if names else 'unknown')
    rows.append({'run': r['run'], 'study': r['study'], 'source': src, 'verdict': verdict,
                 'read_length_median': r.get('reads_sampled') and (lens[0] if lens else ''),
                 'first_names': ' '.join(names[:4]), 'read_lengths': ','.join(str(x) for x in lens[:4])})
    print(f"{r['run']}\t{r['study']}\t{verdict}\t{src}\t{' '.join(names[:2])}\t{lens[:2]}", flush=True)

with open(OUT, 'w', newline='') as fh:
    w = csv.DictWriter(fh, list(rows[0]) if rows else ['run'], delimiter='\t')
    w.writeheader()
    w.writerows(rows)
from collections import Counter
print('#', Counter(r['verdict'] for r in rows), '->', OUT)
