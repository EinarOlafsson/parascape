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
- [x] Page data and both exports sealed per organism with the website passwords; the app asks for the
  password (`parascape.sealed_pages`).
- [x] Changelog and README ("Where to start in the app") written for the new app.

## The data release, built as a dry run

Built from the 0.0.15.0 stage with the repository data files that changed since 0.0.15.0 laid over it, the
current RNA-seq snapshots (*T. gondii* `app_snapshots/20261210T142035Z-2779`, *P. falciparum*
`app_snapshots_pf/20261205T054641Z-147`), `rnaseq/gene_expression_n.*` rebuilt on that snapshot, and the
staged `network_page/`:

    /media/carruthers/mnt1/parascape_data/stage-0.0.16.0      the source folder
    /media/carruthers/mnt1/parascape_data/build-0.0.16.0      the archive and its descriptor

The descriptor was written beside the archive, not to `parascape/data_manifest.json`.

## Sealed with the real passwords (10 December 2026)

The page passwords exist only as GitHub Actions secrets of site-src, and Einar could not type them here. So
the workstation sent only (path, sha256, size) per file and a throwaway X25519 public key to the workflow
`seal-app-index.yml` in site-src. The workflow derived the file keys and `index.bin` (`tools/seal_app_index.py`,
byte-identical to `parascape.sealed_pages`), self-checked its index with the secrets, and returned the keys
encrypted to that key. The files were sealed here into an empty `network_page/`, and every sealed file
was checked to decrypt to its digest. The run, its artifact and the digest branch were deleted, and the
private key was shredded. The workflow stays in site-src for the next release.

## Left for the cut

1. Upload `build-0.0.16.0/parascape-data-0.0.16.0.tar.gz` to Hugging Face (`releases/0.0.16.0/`) and to the
   GitHub release `v0.0.16.0`.
2. Fast-forward `main` to nightly and push (this publishes to PyPI).
3. With Einar's permission, delete the readable and dummy-sealed copies on mnt1 (`*-readable-UNSHIPPABLE`,
   `*-dummy-sealed`). They must never be uploaded.

## Next release

- The remaining *T. gondii* RNA-seq runs (22 of 2,801 planned) and the held proteomics projects.
- Features from the old app re-added one at a time on top of the network page.
- The animated Navigator background, once it no longer crashes beside the web page.
