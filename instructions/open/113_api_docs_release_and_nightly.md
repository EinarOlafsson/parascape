# 113 Redo the ParaScape API docs; publish release and nightly side by side
Einar 2026-12-04: "the parascape API needs redoing, a lot has changed"; chose release + nightly side by side.
STATE: docs/API.md rewritten (11 sections), build_docs.py checks every module has a page and no broken link, docs.yml builds both (27d32ca6, 53a42257). OPEN: Einar adds `nightly` to the github-pages deployment branches and re-runs run 47418632137; then point the network page help links at /parascape/nightly/api/.

Einar 2026-12-05: "the parascape API needs a lot of work. add that to the progress list item to do later" -- LATER (not started): full API overhaul beyond the docs rewrite: review every public module/function for naming, signatures, defaults (filter-on-use parameters of 124/125), docstrings with examples, one entry point per operation, stable data-format docs, and a worked tutorial; ask Einar what bothers him most before starting.
