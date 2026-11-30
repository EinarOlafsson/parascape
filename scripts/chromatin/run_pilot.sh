#!/usr/bin/env bash
# Heavy part of one study through sched (after `run_study.py STUDY manifest download`):
#   align -> peaks -> genes -> positive control -> publish to the NAS -> clean scratch.
# Usage: bash run_pilot.sh STUDY
set -euo pipefail
STUDY=$1
HERE=$(cd "$(dirname "$0")" && pwd)
PY=/home/carruthers/anaconda3/envs/parascape-chromatin/bin/python
SCR=/media/carruthers/mnt2/parascape/chromatin_scratch
exec /media/carruthers/mnt1/sched/sched run --threads 8 --ram 16 --prio P2 \
    --label parascape-chromatin --owner parascape -- \
    bash -c "set -e; $PY -I $HERE/run_study.py $STUDY align peaks genes; \
             $PY -I $HERE/positive_control.py $SCR/$STUDY; \
             $PY -I $HERE/run_study.py $STUDY publish"
