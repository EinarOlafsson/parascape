"""Re-score an existing per-gene combination run, adding AUPRC (Einar, 2026-12-03).

Thin caller of `parascape.evidence_combinations`: no model is trained and no number is computed
here. It exists because the stored task predictions already hold the calibrated confidence and the
correctness of every held-out call, so the area under the precision-recall curve of a combination
can be read off them without re-running anything.

`--types` is the data-type list the run was trained with, so an older eight-type run is scored as
the eight-type benchmark it is rather than being mixed with the nine-type one.

    python -I rescore_per_gene_auprc.py --run RUN --out DATA [--types "a,b,..."]
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import evidence_combinations as EC  # noqa: E402
from parascape import label_benchmark as LB  # noqa: E402


def tasks_for(D, types) -> list:
    """The (configuration, label, arm, seed) tasks of a run trained on exactly `types`."""
    cfgs = list(EC.per_gene_configs(D, types=types)) + [LB.PARA_CFG]
    t = [(c, lab, "real", 0) for c in cfgs for lab in D["labels"]]
    t += [(EC.ALL_PER_GENE, lab, "shuffled labels", s) for lab in D["labels"] for s in LB.SHUFFLE_SEEDS]
    return t


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--types", default=",".join(EC.PER_GENE))
    a = ap.parse_args(argv)
    types = tuple(t.strip() for t in a.types.split(",") if t.strip())
    os.makedirs(a.out, exist_ok=True)
    D = pickle.load(open(os.path.join(a.run, "inputs.pkl"), "rb"))
    tasks = tasks_for(D, types)
    F = EC.score_per_gene(a.run, tasks)
    F.to_csv(os.path.join(a.out, "per_gene_f1.csv"), index=False)
    m = F[F["arm"] == "real"].groupby("configuration")[["f1", "auprc"]].mean().sort_values("auprc", ascending=False)
    m.round(4).to_csv(os.path.join(a.out, "per_gene_summary.csv"))
    json.dump({"shown": EC.top_combinations(F), "types": list(types)},
              open(os.path.join(a.out, "per_gene_shown.json"), "w"), indent=1)
    print(f"{len(F)} rows, {F['configuration'].nunique()} configurations")
    print(m.head(12).round(3).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
