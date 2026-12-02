"""Build the per-gene chromatin columns from every finished study (instruction 104). Safe to re-run.

Reads <omics>/chromatin/PRJ*/done.json (a study counts once the pipeline wrote it), builds the columns and
positive controls with `parascape.chromatin_genes.build`, and writes parascape/data/chromatin_genes/ (table,
column controls, sample design). Studies that finish later are picked up by the next run.

    PARASCAPE_CACHE=<cache with nodes.parquet> python scripts/chromatin/build_chromatin_columns.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from parascape import chromatin_genes as C  # noqa: E402

if __name__ == "__main__":
    ctl = C.build()
    print(ctl[["column", "spearman_rho", "shuffled_window_rho", "expected_sign", "status", "no_input"]].to_string(index=False))
