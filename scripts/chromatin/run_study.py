"""Chromatin pipeline driver for one study (ATAC-seq or ChIP-seq).

Steps (each resumable; finished work is skipped):
  manifest  ENA run list -> runs.tsv with sample / assay / role / control pairing
  download  ENA fastq over https, md5 checked                  (light; not through sched)
  align     per run: fastp, bowtie2 --very-sensitive, sort, dedup, MAPQ>=30   (heavy; sched)
  peaks     per sample: merge runs, macs3 callpeak, bamCoverage CPM bigWig      (heavy; sched)
  genes     per-gene promoter table: log2(CPM+1), peak overlap (+ log2 IP/control)
  publish   copy outputs + done.json to the NAS, then clean scratch

Usage:
  python run_study.py STUDY manifest download
  sched run --threads 8 --ram 16 --prio P2 --label parascape-chromatin --owner parascape -- \
      python run_study.py STUDY align peaks genes publish
"""
import argparse
import csv
import datetime
import hashlib
import json
import os
import pathlib
import shutil
import subprocess
import sys
import time
import urllib.request

ENV = pathlib.Path('/home/carruthers/anaconda3/envs/parascape-chromatin/bin')
FASTP = '/home/carruthers/anaconda3/envs/parascape-quant/bin/fastp'
ARIA2C = '/home/carruthers/anaconda3/envs/parascape-ms/bin/aria2c'  # binary only; env untouched
# Reference, output root, scratch and threads are parameters so another species' queue runs this same driver
# (instruction 109: scripts/plasmodium/pf_store.py chromatin sets them per study); the defaults are ME49.
REF = pathlib.Path(os.environ.get('PARASCAPE_CHROMATIN_REF', '/nas_mnt/carruthers/Einar/parascape_omics/references/ME49/bowtie2'))
SCRATCH = pathlib.Path(os.environ.get('PARASCAPE_CHROMATIN_SCRATCH', '/media/carruthers/mnt2/parascape/chromatin_scratch'))
OUTROOT = pathlib.Path(os.environ.get('PARASCAPE_CHROMATIN_OUTROOT', '/nas_mnt/carruthers/Einar/parascape_omics/chromatin'))
HERE = pathlib.Path(__file__).resolve().parent
THREADS = int(os.environ.get('PARASCAPE_CHROMATIN_THREADS', '8'))
#: ENA https refused connections on 2026-12-04; ftp:// serves the same FASTQ (tried after https).
FASTQ_SCHEMES = [s for s in os.environ.get('PARASCAPE_CHROMATIN_SCHEMES', 'https,ftp').split(',') if s]
PROMOTER = {'upstream': 1000, 'downstream': 200, 'anchor': "5' end of the Ensembl r63 gene model"}
os.environ['PATH'] = f"{ENV}:{os.environ['PATH']}"


def sh(cmd, **kw):
    print('+', cmd if isinstance(cmd, str) else ' '.join(map(str, cmd)), flush=True)
    return subprocess.run(cmd, shell=isinstance(cmd, str), check=True, **kw)


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def read_runs(sd):
    return list(csv.DictReader(open(sd / 'runs.tsv'), delimiter='\t'))


def samples(runs):
    out = {}
    for r in runs:
        s = out.setdefault(r['sample'], {k: r[k] for k in ('sample', 'label', 'assay', 'role', 'control', 'pair', 'library_layout')})
        s.setdefault('runs', []).append(r['run_accession'])
    return out


def nas_free_gb():
    st = os.statvfs(OUTROOT)
    return st.f_bavail * st.f_frsize / 1e9


# ---------------------------------------------------------------- steps
def step_manifest(study, sd):
    sh([sys.executable, '-I', HERE / 'ena_manifest.py', study, sd])


def step_download(study, sd):
    runs = read_runs(sd)
    need = sum(int(b) for r in runs for b in r['fastq_bytes'].split(';') if b) / 1e9
    free = shutil.disk_usage(SCRATCH).free / 1e9
    print(f'download {need:.1f} GB; scratch free {free:.0f} GB; NAS free {nas_free_gb():.0f} GB')
    if need * 3 > free:
        sys.exit('not enough scratch space')
    for r in runs:
        rd = sd / 'runs' / r['run_accession']
        fq = rd / 'fastq'
        if (rd / 'final.bam.bai').exists():
            continue
        fq.mkdir(parents=True, exist_ok=True)
        for url, m, nb in zip(r['fastq_ftp'].split(';'), r['fastq_md5'].split(';'), r['fastq_bytes'].split(';')):
            dst = fq / url.rsplit('/', 1)[1]
            ok = dst.with_suffix('.md5ok')
            if dst.exists() and ok.exists():
                continue
            for attempt in range(300):
                # EBI single connections stall (~1.4 MB/s, then < 20 kB/s); aria2c fetches 8 byte
                # ranges in parallel, restarts slow ones and resumes; md5 is checked again below.
                subprocess.run([ARIA2C, '-q', '-x', '8', '-s', '8', '-k', '16M', '--lowest-speed-limit=50K',
                                '--max-tries=0', '--retry-wait=10', '--timeout=60', '-c',
                                '--auto-file-renaming=false', '--allow-overwrite=true',
                                '-d', str(fq), '-o', dst.name,
                                f'{FASTQ_SCHEMES[attempt % len(FASTQ_SCHEMES)]}://' + url])
                size = dst.stat().st_size if dst.exists() else 0
                if size == int(nb) and not dst.with_name(dst.name + '.aria2').exists() and md5(dst) == m:
                    ok.write_text(m + '\n')
                    break
                print(f'incomplete or md5 mismatch {dst.name} {size}/{nb}, retry', flush=True)
                if size >= int(nb) and not dst.with_name(dst.name + '.aria2').exists():
                    dst.unlink()
                time.sleep(10)
            else:
                sys.exit(f'download failed {dst}')
        print('ok', r['run_accession'], flush=True)


def step_align(study, sd):
    for r in read_runs(sd):
        rd = sd / 'runs' / r['run_accession']
        sh(['bash', HERE / 'process_run.sh', rd, r['library_layout'], str(THREADS)],
           env={**os.environ, 'PARASCAPE_CHROMATIN_INDEX': os.environ.get('PARASCAPE_CHROMATIN_INDEX', str(REF / 'ME49'))})


def sample_bam(sd, s):
    """Merge the runs of one sample (or link the single run)."""
    out = sd / 'samples' / s['sample']
    out.mkdir(parents=True, exist_ok=True)
    bam = out / 'sample.bam'
    if not (out / 'sample.bam.bai').exists():
        ins = [sd / 'runs' / r / 'final.bam' for r in s['runs']]
        if len(ins) == 1:
            shutil.copy(ins[0], bam)
        else:
            sh(['samtools', 'merge', '-f', '-@', str(THREADS), bam, *ins])
        sh(['samtools', 'index', bam])
    return bam


def step_peaks(study, sd):
    gsize = int((REF / 'genome_size.txt').read_text())
    ss = samples(read_runs(sd))
    bams = {k: sample_bam(sd, s) for k, s in ss.items()}
    for k, s in ss.items():
        out = sd / 'samples' / k
        pe = s['library_layout'] == 'PAIRED'
        if not (out / 'sample.cpm.bw').exists():
            # PE: whole-fragment coverage; SE: reads extended to 200 bp
            sh(['bamCoverage', '-b', bams[k], '-o', out / 'sample.cpm.bw', '--normalizeUsing', 'CPM',
                '--binSize', '10', '-p', str(THREADS), '--extendReads', *([] if pe else ['200'])])
        if s['role'] == 'control' or (out / 'peaks_peaks.narrowPeak').exists():
            continue
        cmd = ['macs3', 'callpeak', '-t', bams[k], '-n', 'peaks', '--outdir', out, '-g', str(gsize),
               '--keep-dup', 'all', '-q', '0.01']
        if s['assay'] == 'atac':
            # ATAC: each read end is a Tn5 cut; 200 bp pile-up centred on the cut
            cmd += ['-f', 'BAM', '--nomodel', '--shift', '-100', '--extsize', '200']
        else:
            cmd += ['-f', 'BAMPE' if pe else 'BAM']
            if s['control']:
                cmd += ['-c', bams[s['control']]]
        log = open(out / 'macs3.log', 'w')
        r = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if r.returncode and s['assay'] == 'chip' and not pe:
            # SE ChIP whose fragment model fails: fall back to a fixed 200 bp fragment
            sh(cmd + ['--nomodel', '--extsize', '200'], stdout=log, stderr=subprocess.STDOUT)
        elif r.returncode:
            sys.exit(f'macs3 failed for {k}')


def step_genes(study, sd):
    import numpy as np
    import pandas as pd
    import pysam
    ss = samples(read_runs(sd))
    prom = pd.read_csv(REF / 'promoters.bed', sep='\t', header=None,
                       names=['contig', 'start', 'end', 'gene_id', 'score', 'strand'])
    sizes = dict((l.split()[0], int(l.split()[1])) for l in open(next(REF.glob('*.chrom.sizes'))))
    # shuffled-window control: same contig, same width, random position (seed 0)
    rng = np.random.default_rng(0)
    w = (prom.end - prom.start).to_numpy()
    shs = np.array([rng.integers(0, max(1, sizes[c] - wi)) for c, wi in zip(prom.contig, w)])
    shuf = pd.DataFrame({'contig': prom.contig, 'start': shs, 'end': shs + w})

    def count(f, pe, win):
        counts = np.zeros(len(win))
        for i, (c, a, b) in enumerate(zip(win.contig, win.start, win.end)):
            n = 0
            for rd in f.fetch(c, a, b):
                if pe:
                    if not rd.is_read1 or rd.template_length == 0:
                        continue
                    mid = min(rd.reference_start, rd.next_reference_start) + abs(rd.template_length) // 2
                else:
                    mid = rd.reference_end - 1 if rd.is_reverse else rd.reference_start
                if a <= mid < b:
                    n += 1
            counts[i] = n
        return counts

    cpm, cpm_shuf, peak, peakq = {}, {}, {}, {}
    for k, s in ss.items():
        out = sd / 'samples' / k
        bam = out / 'sample.bam'
        pe = s['library_layout'] == 'PAIRED'
        col = f"{k}_{s['label']}"
        with pysam.AlignmentFile(bam) as f:
            # one count per fragment: PE read1 at the fragment midpoint; SE read at its 5' end
            tot = sum(1 for rd in f.fetch() if not pe or rd.is_read1)
            cpm[col] = count(f, pe, prom) / tot * 1e6
            cpm_shuf[col] = count(f, pe, shuf) / tot * 1e6
        np_ = out / 'peaks_peaks.narrowPeak'
        if np_.exists():
            pk = pd.read_csv(np_, sep='\t', header=None)
            best = np.zeros(len(prom))
            byc = {c: g for c, g in pk.groupby(0)}
            for i, (c, a, b) in enumerate(zip(prom.contig, prom.start, prom.end)):
                g = byc.get(c)
                if g is None:
                    continue
                hit = g[(g[1] < b) & (g[2] > a)]
                if len(hit):
                    best[i] = hit[8].max()
            peak[col] = (best > 0).astype(np.int8)
            peakq[col] = best
    idx = pd.Index(prom.gene_id, name='gene_id')
    t = pd.DataFrame(cpm, index=idx)
    lg = np.log2(t + 1)
    lg.to_csv(sd / 'promoter_log2cpm.tsv', sep='\t', float_format='%.4f')
    np.log2(pd.DataFrame(cpm_shuf, index=idx) + 1).to_csv(sd / 'shuffled_window_log2cpm.tsv', sep='\t', float_format='%.4f')
    if peak:
        pd.DataFrame(peak, index=idx).to_csv(sd / 'promoter_peak.tsv', sep='\t')
        pd.DataFrame(peakq, index=idx).to_csv(sd / 'promoter_peak_log10q.tsv', sep='\t', float_format='%.2f')
    enr = {}
    for k, s in ss.items():
        if s['role'] == 'signal' and s['control']:
            c = ss[s['control']]
            enr[f"{k}_{s['label']}"] = lg[f"{k}_{s['label']}"] - lg[f"{c['sample']}_{c['label']}"]
    if enr:
        pd.DataFrame(enr).to_csv(sd / 'promoter_log2_ip_over_control.tsv', sep='\t', float_format='%.4f')
    print(lg.describe().T)


def versions():
    v = {}
    for name, cmd in [('bowtie2', ['bowtie2', '--version']), ('samtools', ['samtools', '--version']),
                      ('macs3', ['macs3', '--version']), ('bedtools', ['bedtools', '--version']),
                      ('deeptools', ['bamCoverage', '--version']), ('fastp', [FASTP, '--version'])]:
        r = subprocess.run(cmd, capture_output=True, text=True)
        v[name] = ((r.stdout or r.stderr).strip().splitlines() or [''])[0]
    import pandas, pysam
    v['pandas'], v['pysam'], v['python'] = pandas.__version__, pysam.__version__, sys.version.split()[0]
    return v


def step_publish(study, sd):
    out = OUTROOT / study
    need = sum(p.stat().st_size for p in sd.rglob('*.bw')) / 1e9
    if nas_free_gb() < need + 50:
        sys.exit(f'NAS free {nas_free_gb():.0f} GB too low')
    out.mkdir(parents=True, exist_ok=True)
    ss = samples(read_runs(sd))
    files = {}

    def put(src, rel):
        dst = out / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(src, dst)
        files[str(rel)] = sha256(dst)

    put(sd / 'runs.tsv', 'runs.tsv')
    run_stats = []
    for r in read_runs(sd):
        rd = sd / 'runs' / r['run_accession']
        st = json.load(open(rd / 'stats.json'))
        st['sample'] = r['sample']
        run_stats.append(st)
        for lf in ['bowtie2.log', 'markdup.txt', 'final.flagstat', 'final.idxstats', 'fastp.json']:
            put(rd / 'logs' / lf, pathlib.Path('runs') / r['run_accession'] / lf)
        # instruction 126: the read check and the kept read subsample travel with the run
        for extra in sorted(rd.glob('strain_check.json')) + sorted(rd.glob('reads_subsample_2M*')):
            put(extra, pathlib.Path('runs') / r['run_accession'] / extra.name)
    sample_stats = []
    for k, s in ss.items():
        sdir = sd / 'samples' / k
        put(sdir / 'sample.cpm.bw', pathlib.Path('samples') / k / f"{k}_{s['label']}.cpm.bw")
        n_peaks = None
        for suf in ['peaks_peaks.narrowPeak', 'peaks_summits.bed', 'peaks_peaks.xls', 'macs3.log']:
            if (sdir / suf).exists():
                put(sdir / suf, pathlib.Path('samples') / k / suf)
        if (sdir / 'peaks_peaks.narrowPeak').exists():
            n_peaks = sum(1 for _ in open(sdir / 'peaks_peaks.narrowPeak'))
        sample_stats.append({**{x: s[x] for x in ('sample', 'label', 'assay', 'role', 'control', 'pair')},
                             'runs': s['runs'], 'n_peaks': n_peaks})
    for t in ['promoter_log2cpm.tsv', 'promoter_peak.tsv', 'promoter_peak_log10q.tsv',
              'promoter_log2_ip_over_control.tsv', 'shuffled_window_log2cpm.tsv',
              'positive_control.json', 'positive_control.tsv']:
        if (sd / t).exists():
            put(sd / t, t)
    with open(out / 'run_stats.tsv', 'w') as f:
        keys = list(run_stats[0])
        f.write('\t'.join(keys) + '\n')
        for st in run_stats:
            f.write('\t'.join(str(st[k]) for k in keys) + '\n')
    files['run_stats.tsv'] = sha256(out / 'run_stats.tsv')
    done = {
        'study': study, 'finished': datetime.datetime.now().isoformat(timespec='seconds'),
        'reference': json.load(open(REF / 'reference.json')),
        'versions': versions(),
        'parameters': {
            'trim': 'fastp default quality/length filters, adapter auto-detect (--detect_adapter_for_pe for PE)',
            'align': 'bowtie2 --very-sensitive; PE: -X 2000 --no-mixed --no-discordant',
            'dedup': 'samtools fixmate -m | sort | markdup -r -s (per run)',
            'filter': 'MAPQ >= 30, drop unmapped/secondary/supplementary (-F 0x904); PE: proper pairs (-f 2)',
            'merge': 'runs of one GSM sample merged after per-run filtering',
            'macs3_atac': '-f BAM --nomodel --shift -100 --extsize 200 --keep-dup all -q 0.01 -g <genome size>',
            'macs3_chip': '-f BAMPE (PE) or BAM (SE, model-built fragment size) --keep-dup all -q 0.01 -g <genome size>, -c <control> when paired',
            'genome_size': int((REF / 'genome_size.txt').read_text()),
            'bigwig': 'bamCoverage --normalizeUsing CPM --binSize 10, --extendReads (PE fragments; SE ChIP 200 bp)',
            'promoter_window': PROMOTER | {'note': 'strand-aware TSS-1000..TSS+200, clipped to contig'},
            'promoter_signal': "fragments (PE: read1 with fragment midpoint in window; SE: read 5' end) per million filtered fragments; log2(CPM+1)",
            'peak_overlap': 'promoter_peak = 1 when any narrowPeak overlaps the window; promoter_peak_log10q = best -log10 q',
        },
        'samples': sample_stats, 'runs': run_stats, 'files': files,
    }
    json.dump(done, open(out / 'done.json', 'w'), indent=1)
    print('published', out)
    # clean scratch: keep runs.tsv and the small tables, drop BAMs and bigWigs
    for p in list(sd.rglob('*.bam')) + list(sd.rglob('*.bai')) + list(sd.rglob('*.bw')):
        p.unlink()


STEPS = {'manifest': step_manifest, 'download': step_download, 'align': step_align,
         'peaks': step_peaks, 'genes': step_genes, 'publish': step_publish}

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('study')
    ap.add_argument('steps', nargs='+', choices=list(STEPS))
    a = ap.parse_args()
    sd = SCRATCH / a.study
    sd.mkdir(parents=True, exist_ok=True)
    for st in a.steps:
        print(f'== {a.study} {st} {datetime.datetime.now():%H:%M:%S}', flush=True)
        STEPS[st](a.study, sd)
