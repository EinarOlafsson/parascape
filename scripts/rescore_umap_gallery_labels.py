"""Score labels the shipped map gallery has not scored yet, on its existing maps, and append the rows.

A label added to the node table (data release 0.0.14.0: STRING/CORUM interaction modules) must be scored on
every shipped map (tests/test_umap_gallery.py), but adding a LABEL changes no map: maps are built from
measurements, with label columns removed first. So the maps, their coordinates and every existing score row
stay exactly as built, and only the missing (label, map) rows are computed with `umap_gallery.score_gallery`.

    python scripts/rescore_umap_gallery_labels.py [--organism Tg]
"""
from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parascape import umap_gallery as G, strategies as S, paths as data_paths  # noqa: E402
import build_umap_gallery as B  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", action="append")
    args = ap.parse_args(argv)
    gallery = G.Gallery(data_paths.data_dir())
    path = os.path.join(data_paths.data_dir(), "umap_gallery_scores.tsv")
    scores = pd.read_csv(path, sep="\t")
    added = []
    for code in args.organism or gallery.organisms():
        ctx = B.context(code)
        wanted = set(S.shipped(code).categorical_columns())
        have = set(scores.loc[scores["organism"] == code, "label"]) if "organism" in scores else set(scores.label)
        missing = sorted(wanted - have)
        if not missing:
            continue
        ids = ctx.nodes.gene_id.astype(str).to_numpy() if hasattr(ctx, "nodes") else gallery.gene_ids(code)
        maps = {}
        for r in gallery.maps(code):
            m = gallery.aligned(code, r["id"], ids)
            maps[r["id"]] = {"rows": m["rows"], "clusters": m["clusters"], "info": gallery.info(code, r["id"])}
        new = G.score_gallery(ctx, maps, labels=missing, log=lambda *a: None)
        if "organism" in scores.columns and "organism" not in new.columns:
            new.insert(list(scores.columns).index("organism"), "organism", code)
        added.append(new[scores.columns] if set(scores.columns) <= set(new.columns) else new)
        print(f"{code}: scored {len(missing)} new labels on {len(maps)} maps: {missing}")
    if added:
        # Append as text in the file's own format: the existing rows stay byte-identical.
        text = pd.concat(added, ignore_index=True)[scores.columns].to_csv(
            sep="\t", index=False, header=False, float_format="%.4f")
        with open(path, "a") as fh:
            fh.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
