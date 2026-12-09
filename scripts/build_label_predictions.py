"""Precompute the predicted labels of every gene (Infer, "Predict labels") and write their trust tables.

Fills the per-user cache the app reads (`label_predictions.cache_folder`), so the Infer module shows the
predictions at once, and writes, for figures, the prediction table and the per-band check on the same
data -- all from the package functions the app uses (`parascape.label_predictions`).

    python scripts/build_label_predictions.py --out DIR [--species "Toxoplasma gondii"]
    python scripts/build_label_predictions.py --out DIR --ship    # also write it into the data folder
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True, help="folder for the prediction and trust tables")
    ap.add_argument("--species", default="Toxoplasma gondii")
    ap.add_argument("--ship", action="store_true", help="also copy the table into the data folder "
                                                         "(label_predictions.parquet), as a release ships it")
    a = ap.parse_args(argv)                          # unknown arguments are refused
    from parascape import species_data as A
    from parascape import label_predictions as LP
    t0 = time.time()

    def log(*parts):
        print(f"[{time.time() - t0:7.0f}s]", *parts, flush=True)

    nodes, _xyz, _edges, _models = A.load(a.species)
    log(f"{len(nodes)} genes; labels: {', '.join(LP.prediction_labels(nodes))}")
    table = LP.load_or_compute(nodes, log=log)
    os.makedirs(a.out, exist_ok=True)
    table.to_parquet(os.path.join(a.out, "label_predictions.parquet"), index=False)
    LP.held_out_precision(table).to_csv(os.path.join(a.out, "precision_by_band.csv"), index=False)
    LP.held_out_precision(table, by_label=True).to_csv(os.path.join(a.out, "precision_by_band_and_label.csv"),
                                                       index=False)
    LP.benchmark_precision().to_csv(os.path.join(a.out, "precision_by_band_benchmark.csv"), index=False)
    if a.ship:
        from parascape.paths import data_dir
        shutil.copyfile(os.path.join(a.out, "label_predictions.parquet"), os.path.join(data_dir(), LP.SHIPPED_NAME))
    log(f"done: {len(table)} predictions -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
