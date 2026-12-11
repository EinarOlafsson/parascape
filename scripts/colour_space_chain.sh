#!/usr/bin/env bash
# Run the planned AB SOLiD colour-space runs through sched (scripts/colour_space_quant.py), then the positive
# controls, then mark completion. Resumable: a run with done.json is skipped; re-running the chain continues.
#
#   setsid nohup bash colour_space_chain.sh LANES RAM_GB RUN... > log 2>&1 &
#
# LANES parallel sched jobs (each 8 threads, RAM_GB declared, P2: spaCR keeps priority). Completion marker:
# /media/carruthers/mnt2/parascape/watchdog/chains/solid_colour_space.DONE (with the control summary);
# a chain that ends with runs missing writes solid_colour_space.INCOMPLETE instead.
set -uo pipefail
LANES=$1; RAM=$2; shift 2
RUNS=("$@")
HERE=$(cd "$(dirname "$0")" && pwd)
PY=/home/carruthers/anaconda3/envs/starplast/bin/python
SCHED=/media/carruthers/mnt1/sched/sched
PLAN=${PARASCAPE_PLAN:-$HOME/.cache/parascape-downloads/automation/plan.jsonl}
NAS=${PARASCAPE_OMICS:-/nas_mnt/carruthers/Einar/parascape_omics}
CHAINS=/media/carruthers/mnt2/parascape/watchdog/chains
AUTOHEAL=/media/carruthers/mnt2/parascape/watchdog/autoheal.log
CONTROL=${SOLID_CONTROL_OUT:-/media/carruthers/mnt2/parascape/solid_control}
REPO=${SOLID_REPO:-/media/carruthers/mnt2/parascape/wt-hostfacing}
note() { echo "$(date -Is) solid-chain: $*" | tee -a "$AUTOHEAL"; }

study_of() { grep -m1 "\"run_accession\": \"$1\"" "$PLAN" | sed -E 's/.*"study": "([^"]+)".*/\1/'; }
done_run() { [ -f "$NAS/rnaseq/$(study_of "$1")/$1/done.json" ]; }

lane() {   # one lane: its runs one after another, each retried twice
    local run tries
    for run in "$@"; do
        for tries in 1 2 3; do
            done_run "$run" && break
            note "$run: sched P2 (8 threads, ${RAM} GB), attempt $tries"
            "$SCHED" run --threads 8 --ram "$RAM" --prio P2 --label "solid-$run" --owner parascape -- \
                env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PARASCAPE_THREADS=8 \
                "$PY" -I "$HERE/colour_space_quant.py" run --plan "$PLAN" "$run" \
                && note "$run: done" || note "$run: attempt $tries failed (rc $?)"
        done
    done
}

note "start: ${#RUNS[@]} runs, $LANES lanes, ${RAM} GB each"
pids=()
for ((k = 0; k < LANES; k++)); do
    mine=()
    for ((i = k; i < ${#RUNS[@]}; i += LANES)); do mine+=("${RUNS[$i]}"); done
    lane "${mine[@]}" &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done

missing=()
for run in "${RUNS[@]}"; do done_run "$run" || missing+=("$run"); done
"$SCHED" run --threads 2 --ram 6 --prio P2 --label solid-control --owner parascape -- \
    env OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 \
    "$PY" -I "$REPO/scripts/colour_space_control.py" --out "$CONTROL" > "$CONTROL.log" 2>&1 \
    && note "positive controls written to $CONTROL" || note "positive controls FAILED (see $CONTROL.log)"
if [ ${#missing[@]} -eq 0 ]; then
    # Hand future SOLiD runs to the RNA worker: deploy its colour-space routing now that this batch no longer
    # competes with it. Guarded: only over the worker file this change was made from (WORKER_FROM_SHA256);
    # the running worker keeps its loaded code until its next start.
    W=$HOME/.local/share/parascape-download-worker
    if [ -n "${WORKER_FROM_SHA256:-}" ] && [ "$(sha256sum < "$W/omics_quant.py" | cut -d' ' -f1)" = "$WORKER_FROM_SHA256" ]; then
        cp "$W/omics_quant.py" "$W/omics_quant.py.before-colour-space-20261210"
        cp "$HERE/colour_space_quant.py" "$W/colour_space_quant.py"
        cp "$HERE/omics_quant.py" "$W/omics_quant.py"
        note "deployed omics_quant.py colour-space routing + colour_space_quant.py to $W (backup .before-colour-space-20261210)"
    else
        note "worker NOT deployed: $W/omics_quant.py is not the file this change was made from; deploy by hand"
    fi
    { echo "finished $(date -Is): ${#RUNS[@]} colour-space runs quantified"; cat "$CONTROL/colour_space_control.json" 2>/dev/null; } \
        > "$CHAINS/solid_colour_space.DONE"
    rm -f "$CHAINS/solid_colour_space.INCOMPLETE"
    note "DONE: all ${#RUNS[@]} runs; marker $CHAINS/solid_colour_space.DONE"
else
    echo "$(date -Is) missing: ${missing[*]}" > "$CHAINS/solid_colour_space.INCOMPLETE"
    note "INCOMPLETE: ${#missing[@]} runs missing (${missing[*]}); re-run the chain to resume"
fi
