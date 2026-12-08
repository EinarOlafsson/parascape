"""Check the Pf drug-allele probes against the published genotypes of sequenced lab lines (genome sequence, not
reads): the assembly of each line is scanned with the probe panel and the call compared with the literature."""
import sys
import numpy as np
sys.path.insert(0, '/media/carruthers/mnt2/parascape/wt-hostfacing/parascape')
import strain_check as sc

# Published genotypes: Fidock et al. 2000 (crt), Reed et al. 2000 / Sidhu et al. 2005 (mdr1), dhfr from the
# pyrosequencing reference panel (3D7 C50/N51/C59/S108/I164 = wild type; HB3 = S108N only), kelch13 wild type in
# every pre-artemisinin lab line (MalariaGEN Pf7).
TRUTH = {
    '3D7': {'crt K76T': 'wild type', 'crt N75E': 'wild type', 'crt M74I': 'wild type', 'dhfr N51I': 'wild type',
            'dhfr C59R': 'wild type', 'dhfr S108NT': 'wild type', 'mdr1 N86Y': 'wild type',
            'kelch13 C580Y': 'wild type'},
    'Dd2': {'crt K76T': 'mutant', 'crt N75E': 'mutant', 'crt M74I': 'mutant', 'dhfr N51I': 'mutant',
            'dhfr C59R': 'mutant', 'dhfr S108NT': 'mutant', 'mdr1 N86Y': 'mutant', 'kelch13 C580Y': 'wild type'},
    'HB3': {'crt K76T': 'wild type', 'dhfr N51I': 'wild type', 'dhfr S108NT': 'mutant',
            'kelch13 C580Y': 'wild type'},
    '7G8': {'crt K76T': 'mutant', 'crt C72S': 'mutant', 'dhfr N51I': 'mutant', 'dhfr S108NT': 'mutant',
            'mdr1 S1034C': 'mutant', 'mdr1 N1042D': 'mutant', 'mdr1 D1246Y': 'mutant', 'kelch13 C580Y': 'wild type'},
    'IT': {'crt K76T': 'mutant', 'kelch13 C580Y': 'wild type'},
}

pnl = sc.Panel(sc.PANEL_DIR / 'pf_drug.npz')
ok = wrong = nocov = 0
out = open('/nas_mnt/carruthers/Einar/parascape_omics/references/strain_panel/pf_drug_validation.tsv', 'w')
def emit(line):
    print(line)
    out.write(line + '\n')
emit('line\tmarker\texpected\tcalled\twt_kmers\tmut_kmers')
for line, exp in TRUTH.items():
    path = sc._source_file(f'pf:{line}')
    if path is None:
        emit(f'# {line}: no genome')
        continue
    vs, als = [], []
    for codes in sc.fasta_chunks(path):
        canon, valid, _f, _c = sc.kmers(codes)
        c = canon[valid]
        sel = sc.in_sorted(c, pnl.kmer)
        r = np.searchsorted(pnl.kmer, c[sel])
        vs.append(pnl.data['variant'][r])
        als.append(pnl.data['allele'][r])
    v, a = np.concatenate(vs), np.concatenate(als)
    for i, var in enumerate(pnl.meta['variants']):
        nw = int(((v == i) & (a == 0)).sum())
        nm = int(((v == i) & (a == 1)).sum())
        want = exp.get(var['label'])
        if want is None:
            continue
        call = 'no coverage' if nw + nm < 3 else ('mutant' if nm / (nw + nm) >= 0.8 else
                                                  'wild type' if nm / (nw + nm) < 0.2 else 'mixed')
        ok += call == want
        wrong += call != want and call != 'no coverage'
        nocov += call == 'no coverage'
        emit(f'{line}\t{var["label"]}\t{want}\t{call}\t{nw}\t{nm}')
emit(f'# correct {ok}, wrong {wrong}, no coverage {nocov} (crt/mdr1 gaps in the Pf3k Dd2 and IT assemblies)')
out.close()
