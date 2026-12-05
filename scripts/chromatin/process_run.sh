#!/usr/bin/env bash
# One sequencing run: trim -> bowtie2 --very-sensitive -> sort -> remove duplicates -> MAPQ >= 30.
# Usage: process_run.sh RUN_DIR LAYOUT(PAIRED|SINGLE) THREADS
# RUN_DIR holds fastq/<run>_1.fastq.gz (+ _2) from download; leaves final.bam(.bai) + stats,
# and deletes the fastq and intermediate BAMs once final.bam is indexed.
set -euo pipefail
ENV=/home/carruthers/anaconda3/envs/parascape-chromatin/bin
FASTP=/home/carruthers/anaconda3/envs/parascape-quant/bin/fastp
export PATH=$ENV:$PATH
# Index prefix: ME49 unless the caller names another (instruction 109, Plasmodium).
IDX=${PARASCAPE_CHROMATIN_INDEX:-/nas_mnt/carruthers/Einar/parascape_omics/references/ME49/bowtie2/ME49}
D=$1; LAYOUT=$2; T=${3:-8}
RUN=$(basename "$D")
cd "$D"
[ -s final.bam.bai ] && [ -s stats.json ] && { echo "$RUN already done"; exit 0; }
mkdir -p logs tmp
if [ "$LAYOUT" = PAIRED ]; then
    R1=$(ls fastq/*_1.fastq.gz); R2=$(ls fastq/*_2.fastq.gz)
    "$FASTP" -i "$R1" -I "$R2" -o tmp/t1.fq.gz -O tmp/t2.fq.gz --detect_adapter_for_pe \
        -w "$T" -j logs/fastp.json -h logs/fastp.html 2> logs/fastp.log
    BT_IN=(-1 tmp/t1.fq.gz -2 tmp/t2.fq.gz -X 2000 --no-mixed --no-discordant)
    FILT=(-f 2 -F 0x904)
else
    R1=$(ls fastq/*.fastq.gz | head -1)
    "$FASTP" -i "$R1" -o tmp/t1.fq.gz -w "$T" -j logs/fastp.json -h logs/fastp.html 2> logs/fastp.log
    BT_IN=(-U tmp/t1.fq.gz)
    FILT=(-F 0x904)
fi
bowtie2 --very-sensitive -p "$T" -x "$IDX" "${BT_IN[@]}" 2> logs/bowtie2.log \
    | samtools fixmate -m -@ 2 - - \
    | samtools sort -@ 4 -m 1G -T tmp/sort -o tmp/sorted.bam -
samtools markdup -@ 4 -r -s -f logs/markdup.txt tmp/sorted.bam tmp/dedup.bam 2> logs/markdup.log
samtools view -@ 4 -b -q 30 "${FILT[@]}" -o final.bam tmp/dedup.bam
samtools index final.bam
samtools flagstat -@ 4 final.bam > logs/final.flagstat
samtools idxstats final.bam > logs/final.idxstats
python - "$RUN" "$LAYOUT" <<'PY'
import json, re, sys
run, layout = sys.argv[1], sys.argv[2]
bt = open('logs/bowtie2.log').read()
md = open('logs/markdup.txt').read()
fp = json.load(open('logs/fastp.json'))
def num(pat, txt):
    m = re.search(pat, txt); return int(m.group(1)) if m else None
read = num(r'(?m)^\s*READ: (\d+)', md)
dup = num(r'DUPLICATE TOTAL: (\d+)', md)
excl = num(r'EXCLUDED: (\d+)', md)
exam = num(r'EXAMINED: (\d+)', md)
final = int(open('logs/final.flagstat').readline().split()[0])
s = {
    'run': run, 'layout': layout,
    'reads_raw': fp['summary']['before_filtering']['total_reads'],
    'reads_after_trim': fp['summary']['after_filtering']['total_reads'],
    'bowtie2_overall_alignment_rate': float(re.search(r'([\d.]+)% overall alignment rate', bt).group(1)),
    'markdup_reads_in': read, 'markdup_excluded': excl, 'markdup_examined': exam, 'duplicate_reads': dup,
    'duplicate_fraction': round(dup / exam, 4) if exam else None,
    'final_reads_mapq30_dedup': final,
}
json.dump(s, open('stats.json', 'w'), indent=1)
print(json.dumps(s))
PY
# Instruction 126: strain / species / mycoplasma check on the raw reads before they are deleted. Writes
# strain_check.json beside final.bam; a failing or missing check never fails the run.
ORG=toxoplasma
case "$IDX" in *Pf3D7*) ORG=pf;; *PvP01*) ORG=pv;; *PbANKA*) ORG=pb;; *Py17X*) ORG=py;; *PcAS*) ORG=pc;;
    *PkH*) ORG=pk;; *PcyB*) ORG=pcy;; esac
HERE=$(cd "$(dirname "$0")" && pwd)
for SC in "$HERE/../strain_check.py" "$HERE/../../parascape/strain_check.py"; do
    if [ -s "$SC" ] && [ ! -s strain_check.json ]; then
        OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        /home/carruthers/anaconda3/envs/starplast/bin/python -I "$SC" reads fastq/*.fastq.gz --organism "$ORG" \
            --row "{\"run_accession\": \"$RUN\", \"library_layout\": \"$LAYOUT\"}" --out strain_check.json \
            > logs/strain_check.log 2>&1 || echo "$RUN: strain check failed (run kept)"
        break
    fi
done
rm -rf tmp fastq
