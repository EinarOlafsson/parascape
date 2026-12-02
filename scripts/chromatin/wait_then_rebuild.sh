#!/usr/bin/env bash
# Wait for the chromatin chain to finish (full_run.DONE, or both last studies published), then rebuild the columns.
# Detached: setsid nohup scripts/chromatin/wait_then_rebuild.sh >> chromatin_scratch/wait_rebuild.log 2>&1 &
# Writes chromatin_scratch/columns_rebuilt.txt; a watchdog/session that sees it commits the new files (explicit paths).
S=/media/carruthers/mnt2/parascape/chromatin_scratch
N=/nas_mnt/carruthers/Einar/parascape_omics/chromatin
while [ ! -f $S/full_run.DONE ] && ! { [ -f $N/PRJNA1133890/done.json ] && [ -f $N/PRJNA416926/done.json ]; }; do sleep 600; done
"$(dirname "$0")/rebuild_chromatin_columns.sh" && date -Is > $S/columns_rebuilt.txt
