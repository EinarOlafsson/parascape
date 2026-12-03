# Figure export staging — scratch, not a source of truth

Einar ruled on 2026-12-03: **the paper repository is the single source.** This directory is where
the figure builders stage their output through `scripts/paper_panels.py`. Everything in it except
this file is gitignored, and where it disagrees with
`/media/carruthers/mnt3/claude/parascape-paper`, **the paper repository wins.**

Nothing that produces a tracked artefact reads this directory any more.
`parascape-paper/tools/build_repo.py --documents-only` — which builds the manuscript, the
per-figure READMEs and the slides — reads the figures in the paper repository and nothing else.
Only `build_repo.py main()`, which lays a fresh repository out from a fresh export, still reads it,
and that path refuses to run when the repository holds panels newer than the export.

## Why the direction was reversed

The export used to be upstream: the builders wrote here and `build_repo.py main()` laid the paper
repository out from it, deleting every figure folder first. But the corrections of 2026-12-03 were
made by `scripts/refresh_figure_*.py`, which write panels **straight into the paper repository**
and never touch this directory. Six figures were therefore corrected in what was nominally the
copy, while the source stood at 2026-11-20, and the generated documents went on asserting what
those figures said before — for a fortnight, invisibly, because every provenance file on both
sides looked right.

The builders cannot reproduce the corrected panels: a correction re-points one panel at a
different table from a script of its own, and the builder it corrects is unchanged. Re-running
them would redraw 20 November. So the repository is upstream and this is scratch.

## What was lost from here, and when

**Nine panel folders deleted, 2026-12-03.** An early run of the since-retired
`scripts/paper_export_sync.py` deleted panel folders that the figures' layouts do not place. They
were leftovers from the figure that held each number before — the Results-order renumbering is a
permutation, and `paper_panels.panel()` writes into a folder named after the figure, so an old
panel can survive under a new figure's name. `build_repo.py` already ignored them through its
`keep` set, and none was listed in any manifest, layout or figure folder, so nothing downstream
was affected.

The folders were `panel_b` to `panel_f` of `supplementary_figure_3a`, `panel_f` of
`supplementary_figure_4a`, and `panel_d` to `panel_f` of `supplementary_figure_8a`. That is nine,
and it is the whole count, but the run's log was truncated before it was read, so the attribution
to those three figures is what could be confirmed afterwards rather than what was recorded at the
time. **Their absence is an accident, not a decision.** If a later reader needs one of them, it is
not here and was never anywhere else.

**Figure 8's panels diverged on 2026-11-25.** Panels A, B, C, E and F of `figure_8` were written
straight into the paper repository on 25 November and this directory was never told. That is a
second instance of the same bypass as the December corrections, four days earlier and by something
else, and it is why `figure_8` was the one figure whose every panel differed from its export copy.
What wrote them has not been identified.

## If you re-export

Run the figure builders, then check `parascape-paper` for panels newer than the export before
laying anything out — `build_repo.py` does this for you and refuses rather than overwrite. Do not
set `PARASCAPE_PAPER_FORCE_REBUILD` to get past it without reading what it names.
