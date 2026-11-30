"""Per-gene promoter windows for ME49 from the Ensembl Genomes GFF3.

Window: strand-aware, TSS-1000 .. TSS+200, where TSS is the 5' end of the
`gene` feature (Ensembl r63 gene models include the annotated 5' UTR).
Windows are clipped to the contig. All 8140 `gene` features (protein coding,
the same set as nodes.parquet) are kept; ncRNA genes are left out.

Writes promoters.bed (BED6, name = TGME49 gene id) and genes.tsv.
"""
import argparse
import gzip
import pathlib
import urllib.parse

UP, DOWN = 1000, 200

ap = argparse.ArgumentParser()
ap.add_argument('--gff', required=True)
ap.add_argument('--sizes', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--up', type=int, default=UP)
ap.add_argument('--down', type=int, default=DOWN)
a = ap.parse_args()

sizes = dict(l.split()[:2] for l in open(a.sizes))
sizes = {k: int(v) for k, v in sizes.items()}
rows = []
with gzip.open(a.gff, 'rt') as f:
    for line in f:
        if line.startswith('#'):
            continue
        p = line.rstrip('\n').split('\t')
        if len(p) != 9 or p[2] != 'gene':
            continue
        attr = dict(kv.split('=', 1) for kv in p[8].split(';') if '=' in kv)
        gid = attr['gene_id']
        start, end, strand = int(p[3]), int(p[4]), p[6]  # 1-based inclusive
        if strand == '+':
            tss0 = start - 1  # 0-based
            s, e = tss0 - a.up, tss0 + a.down
        else:
            tss0 = end - 1
            s, e = tss0 - a.down + 1, tss0 + a.up + 1
        s, e = max(0, s), min(sizes[p[0]], e)
        desc = urllib.parse.unquote(attr.get('description', ''))
        rows.append((p[0], s, e, gid, strand, start, end, desc))
rows.sort(key=lambda r: (r[0], r[1]))
out = pathlib.Path(a.out)
with open(out / 'promoters.bed', 'w') as f:
    for c, s, e, g, st, *_ in rows:
        f.write(f'{c}\t{s}\t{e}\t{g}\t0\t{st}\n')
with open(out / 'genes.tsv', 'w') as f:
    f.write('gene_id\tcontig\tgene_start\tgene_end\tstrand\tprom_start0\tprom_end\tdescription\n')
    for c, s, e, g, st, gs, ge, d in rows:
        f.write(f'{g}\t{c}\t{gs}\t{ge}\t{st}\t{s}\t{e}\t{d}\n')
print(len(rows), 'genes')
