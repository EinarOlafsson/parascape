"""Work through every selected PRIDE project with ms_uniform_search.py, smallest first, until all are done.

Selection: processing_audit/pride_ms_uniform_selection.json (Toxoplasma-related projects; see its rule).
A project starts only while the NAS keeps NAS_RESERVE_GB free after its RAW files (+30%) land; a failed
project is recorded and retried on a later pass, never blocking the others.
"""
from __future__ import annotations

import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import os

HERE = Path(__file__).resolve().parent
# Store and state are parameters so a second species queue (Plasmodium, instruction 109: PARASCAPE_MS_ROOT=
# /nas_mnt/carruthers/Einar/parascape_omics_plasmodium, PARASCAPE_MS_STATE=~/.local/state/parascape-pf-ms) runs
# the same code; the defaults are the Toxoplasma queue. ms_uniform_search.py reads the same variables.
NAS = Path(os.environ.get('PARASCAPE_MS_ROOT', '/nas_mnt/carruthers/Einar/parascape_omics'))
SELECTION = NAS / 'processing_audit/pride_ms_uniform_selection.json'
OUT = NAS / 'prepared_ms_uniform'
STATE = Path(os.environ.get('PARASCAPE_MS_STATE', str(Path.home() / '.local/state/parascape-ms-uniform')))
PYTHON = str(Path.home() / 'anaconda3/envs/parascape-ms/bin/python')
NAS_RESERVE_GB = int(os.environ.get('PARASCAPE_MS_NAS_RESERVE_GB', '200'))


def status(**fields):
    STATE.mkdir(parents=True, exist_ok=True)
    (STATE / 'status.json').write_text(json.dumps(dict(updated=time.strftime('%Y-%m-%dT%H:%M:%S'), **fields), indent=2) + '\n')


def main():
    threads = sys.argv[1] if len(sys.argv) > 1 else '4'
    while True:
        projects = json.loads(SELECTION.read_text())['keep']
        handled = lambda q: (OUT / q['project'] / 'done.json').exists() or (OUT / q['project'] / 'unsupported.json').exists()
        # Einar 2026-12-05 "small projects first": the rescan appended new projects after the size-sorted list,
        # so small ones waited behind 100-200 GB projects; sort every pass by size.
        pending = sorted((p for p in projects if not handled(p)), key=lambda q: q.get('raw_bytes', 0))
        held_now = json.loads((STATE / 'held.json').read_text()) if (STATE / 'held.json').exists() else {}
        if pending and all(p['project'] in held_now for p in pending):
            status(phase='complete_except_held', held=sorted(held_now), projects=len(projects)); return
        if not pending:
            status(phase='complete', projects=len(projects)); return
        failures = {}
        for p in pending:
            # Held projects (a decision, with its reason, in STATE/held.json) are skipped; re-read before every
            # project so a hold takes effect without a restart. Einar 2026-11-26: PXD000297 (out of memory at the
            # cap) and PXD078724 (0.3 MB/s download) held so the queue moves; retry PXD000297 later at 48 GB.
            held = json.loads((STATE / 'held.json').read_text()) if (STATE / 'held.json').exists() else {}
            if p['project'] in held:
                continue
            need = p['raw_bytes'] * 1.3 / 1e9 + NAS_RESERVE_GB
            while shutil.disk_usage(NAS).free / 1e9 < need:
                status(phase='waiting_for_nas_space', project=p['project'], need_gb=round(need),
                       free_gb=round(shutil.disk_usage(NAS).free / 1e9))
                time.sleep(600)
            # Counted now, not at the start of the pass: the count taken then went stale (it read done=73
            # for a day while prepared projects went 79 -> 83) because this line ran before each project.
            status(phase='processing', project=p['project'], raw_gb=round(p['raw_bytes'] / 1e9, 1),
                   done=sum(1 for q in projects if handled(q)), total=len(projects))
            # A per-project protein database (Plasmodium: species proteome + its host) when the selection names one.
            extra = ['--fasta', p['fasta']] if p.get('fasta') else []
            result = subprocess.run([PYTHON, '-u', str(HERE / 'ms_uniform_search.py'), p['project'], '--threads', threads, *extra])
            if result.returncode:
                failures[p['project']] = result.returncode
                with (STATE / 'failures.jsonl').open('a') as log:
                    log.write(json.dumps(dict(project=p['project'], code=result.returncode, epoch=time.time())) + '\n')
            pending_now = [q for q in projects if not handled(q)]
            status(phase='processing', last=p['project'], done=len(projects) - len(pending_now), total=len(projects),
                   failed_this_pass=len(failures))
        time.sleep(3600)                                   # retry failures on the next pass


if __name__ == '__main__':
    main()
