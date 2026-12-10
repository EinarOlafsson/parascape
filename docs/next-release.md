# Release 0.0.16.0 (cut planned 11 December 2026)

Einar, 10 December 2026: release 0.0.16.0 is the new app (instruction 130: the ParaScape network page as
software) and the data as it stands now. What changed is in the [changelog](../CHANGELOG.md).

## Ready on nightly

- [x] Version 0.0.16.0 (`python scripts/release.py bump 0.0.16.0`; `release.py check` passes).
- [x] Local compute for both organisms: the *P. falciparum* export (`scripts/plasmodium/export_pf_live_inputs.py`)
  rebuilds the page profile exactly (checks `rows` and `embedding` in its manifest).
- [x] The page files and both exports ship in the data release under `network_page/`
  (`scripts/stage_network_page.py`, then `scripts/build_data_release.py`), so an installed app does not need
  the website source. The first launch offers the data download again (it was removed with the old window).
- [x] Save as… uses Qt's own file dialog, completes the file suffix and asks before replacing a file.
- [x] Changelog written.

## The data release, built as a dry run

Built from the 0.0.15.0 stage with the repository data files that changed since 0.0.15.0 laid over it, the
current RNA-seq snapshots (*T. gondii* `app_snapshots/20261210T142035Z-2779`, *P. falciparum*
`app_snapshots_pf/20261205T054641Z-147`), `rnaseq/gene_expression_n.*` rebuilt on that snapshot, and the
staged `network_page/`:

    /media/carruthers/mnt1/parascape_data/stage-0.0.16.0      the source folder
    /media/carruthers/mnt1/parascape_data/build-0.0.16.0      the archive and its descriptor

The descriptor was written beside the archive, not to `parascape/data_manifest.json`.

## Left for the cut

1. Decide whether the network page data and the live-compute exports may be public. The website keeps the
   network pages behind a password, and the *T. gondii* export has been private data on Hugging Face (the
   compute Space). Shipping `network_page/` in the public data release makes both public. Without it, an
   installed app has no page to show.
2. Copy `build-0.0.16.0/data_manifest.json` to `parascape/data_manifest.json` and commit it.
3. Upload the archive to Hugging Face (`releases/0.0.16.0/`) and to the GitHub release `v0.0.16.0`.
4. Fast-forward `main` to nightly and push (this publishes to PyPI).
5. Bring the README "Where to start in the app" section up to date: it still describes the old home screen.

## Next release

- The remaining *T. gondii* RNA-seq runs (22 of 2,801 planned) and the held proteomics projects.
- Features from the old app re-added one at a time on top of the network page.
- The animated Navigator background, once it no longer crashes beside the web page.
