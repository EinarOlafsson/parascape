#!/usr/bin/env bash
# Re-run safe: rebuild the per-gene chromatin columns from every study that has a done.json.
# Called by the chromatin chain after each study finishes (and by hand). Studies still downloading are
# skipped and join at the next call; remaining at 2026-12-01: PRJNA1133890 (retrying), PRJNA416926 (running).
# Long jobs go through sched; this one is light (about 1 GB, one thread), so it runs directly.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/../.." && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PARASCAPE_CACHE=${PARASCAPE_CACHE:-/media/carruthers/mnt1/parascape_data/stage-0.0.15.0}
cd "$HERE"
/home/carruthers/anaconda3/envs/starplast/bin/python scripts/chromatin/build_chromatin_columns.py
/home/carruthers/anaconda3/envs/starplast/bin/python scripts/chromatin/fig_chromatin_columns.py results/chromatin_columns_2026_12_01 >/dev/null
cp -r parascape/data/chromatin_genes "$PARASCAPE_CACHE"/   # the test stage mirrors package data
echo "chromatin columns rebuilt $(date -Is); commit parascape/data/chromatin_genes and results/chromatin_columns_2026_12_01 explicitly"
