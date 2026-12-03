"""Write the per-gene shuffled-seed control for searches whose run predates it.

`seed_sets.shuffled_seeds` now keeps every hidden gene of the control, not only the mean per draw,
because the cumulative curve of figure 7 panel A is a distribution over genes. Searches that were
run before that change have every other file they need; this adds the one that is missing, with the
same seeds, the same draws and the same code paths, so it is the control those runs would have
written.

    python -I seed_sets_control.py --out DIR [--control-draws 200]
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from parascape import seed_sets as SS  # noqa: E402
from seed_sets_run import CLUSTER, OPTIONS  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True)
    p.add_argument("--control-draws", type=int, default=SS.CONTROL_DRAWS)
    p.add_argument("--cluster-result", default=CLUSTER)
    args = p.parse_args()
    Q = SS.queries()
    inputs = SS.load_inputs(args.cluster_result, log=print)
    for name, opt in OPTIONS.items():
        stem = name.replace("-", "_")
        path = os.path.join(args.out, f"{stem}_shuffled_seeds.csv")
        if os.path.exists(path):
            print(f"{name}: already there")
            continue
        rows = Q[(Q["set"] == name) & (Q["role"] == "seed")]
        seed_rows = inputs.rows(list(rows["gene_id"]))
        pool, _note, _counts = SS.label_pool(inputs, opt["require_labels"])
        pool[seed_rows] = True
        covariates = {"recorded partners": inputs.degree(), "alike everything": inputs.hubness()}
        t0 = time.time()
        control = SS.shuffled_seeds(
            inputs, seed_rows, SS.CHANNELS,
            SS.host_accessions(opt["host_targets"]) if opt["host_targets"] else (),
            opt["motifs"], pool, None, covariates, draws=args.control_draws, seed=1)
        pd.DataFrame({"beats_pool": control["gene_values"]}).to_csv(path, index=False)
        print(f"{name}: {len(control['gene_values']):,} control genes over {control['draws']} "
              f"draws, mean {control['mean']:.3f}, {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
