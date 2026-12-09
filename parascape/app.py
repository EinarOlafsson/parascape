"""Kept for the names other code still imports from here (instruction 130).

The old desktop window that lived in this file was removed on 2026-12-08: the app is now the Navigator and
the website network page (`parascape.network_app`), and the window comes back feature by feature from the git
tag ``pre-network-app-2026-12-08``. The release workflow and some scripts still import the species loader
from ``parascape.app``, so the loader and its constants (moved to `parascape.species_data`) are re-exported
here, and `main` starts the new app.
"""
from .species_data import *  # noqa: F401,F403  (load, SPECIES, DEFAULT_SPECIES, EDGE_TYPES, ...)
from .species_data import _load_host_genes, _host_gene_spaces  # noqa: F401


def main():
    """Entry point kept for ``parascape.app:main``: the Navigator and the network pages."""
    from .network_app import main as run
    run()
