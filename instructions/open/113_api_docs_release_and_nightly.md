# 113 Redo the ParaScape API docs; publish release and nightly side by side
Einar 2026-12-04: "the parascape API needs redoing, a lot has changed"; chose release + nightly side by side.
STATE: docs/API.md rewritten (11 sections), build_docs.py checks every module has a page and no broken link, docs.yml builds both (27d32ca6, 53a42257). OPEN: Einar adds `nightly` to the github-pages deployment branches and re-runs run 47418632137; then point the network page help links at /parascape/nightly/api/.
