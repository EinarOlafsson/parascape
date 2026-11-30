#!/usr/bin/env bash
# Build the ME49 chromatin reference once: bowtie2 index, contig sizes,
# genome size, and the per-gene promoter windows (from the Ensembl Genomes r63 GFF3).
# Run through sched:
#   /media/carruthers/mnt1/sched/sched run --threads 8 --ram 16 --prio P2 \
#       --label parascape-chromatin --owner parascape -- bash build_reference.sh
set -euo pipefail
ENV=/home/carruthers/anaconda3/envs/parascape-chromatin/bin
export PATH=$ENV:$PATH
REF=/nas_mnt/carruthers/Einar/parascape_omics/references/ME49
OUT=$REF/bowtie2
HERE=$(cd "$(dirname "$0")" && pwd)
FA_GZ=$REF/Toxoplasma_gondii.GCA000006565v2.dna.toplevel.fa.gz
GFF=$REF/Toxoplasma_gondii.GCA000006565v2.63.gff3.gz
GFF_URL=https://ftp.ensemblgenomes.ebi.ac.uk/pub/protists/release-63/gff3/toxoplasma_gondii/Toxoplasma_gondii.GCA000006565v2.63.gff3.gz
DNA_SHA=44f61514625de4bed8c0f03522775af601f6253185a90d28b69ee06b4fddccc4  # reference.json

echo "$DNA_SHA  $FA_GZ" | sha256sum -c -
if [ ! -s "$GFF" ]; then curl -sSf -o "$GFF" "$GFF_URL"; fi
mkdir -p "$OUT"
TMP=$(mktemp -d /media/carruthers/mnt2/parascape/chromatin_scratch/ref.XXXX)
trap 'rm -rf "$TMP"' EXIT
zcat "$FA_GZ" | sed 's/^>\([^ ]*\).*/>\1/' > "$TMP/ME49.fa"
samtools faidx "$TMP/ME49.fa"
cut -f1,2 "$TMP/ME49.fa.fai" > "$OUT/ME49.chrom.sizes"
# genome size for macs3 -g: non-N bases
python - "$TMP/ME49.fa" > "$OUT/genome_size.txt" <<'PY'
import sys
n = 0
for line in open(sys.argv[1]):
    if line[0] != '>':
        s = line.strip().upper(); n += len(s) - s.count('N')
print(n)
PY
if [ ! -s "$OUT/ME49.1.bt2" ]; then
    bowtie2-build --threads 8 "$TMP/ME49.fa" "$OUT/ME49" > "$OUT/bowtie2-build.log" 2>&1
fi
cp "$TMP/ME49.fa" "$OUT/ME49.fa"; cp "$TMP/ME49.fa.fai" "$OUT/ME49.fa.fai"
python "$HERE/make_promoters.py" --gff "$GFF" --sizes "$OUT/ME49.chrom.sizes" --out "$OUT"
python - "$OUT" "$GFF" "$FA_GZ" <<'PY'
import hashlib, json, subprocess, sys, datetime, pathlib
out = pathlib.Path(sys.argv[1])
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
v = subprocess.run(['bowtie2-build', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
json.dump({
    'built': datetime.datetime.now().isoformat(timespec='seconds'),
    'genome_fasta': sys.argv[3], 'genome_fasta_sha256': sha(sys.argv[3]),
    'gff3': sys.argv[2], 'gff3_sha256': sha(sys.argv[2]),
    'gff3_source': 'Ensembl Genomes protists release 63',
    'bowtie2_build': v,
    'genome_size_nonN': int((out / 'genome_size.txt').read_text()),
    'files': {p.name: sha(p) for p in sorted(out.iterdir()) if p.suffix in ('.bt2', '.bed', '.sizes', '.tsv')},
}, open(out / 'reference.json', 'w'), indent=1)
PY
echo done
