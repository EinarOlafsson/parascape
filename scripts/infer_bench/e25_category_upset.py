"""E25: every combination of the seven data categories, for the supplementary UpSet of figure 1.

Einar 2026-12-14: "figure 1D should be an UpSet plot of the major categories and all combinations to show
contribution of each category", later "put this panel in the supplement". Seven categories with the protein
language model (ESM) its own (`evidence_combinations.CATEGORIES`), so 2^7 - 1 = 127 combinations, each scored
exactly as the single data types are: learners fitted on development gene families, macro F1 and AUPRC on
held-out families, one value per label.

Reuses the inputs of an earlier run (--inputs-from) rather than rebuilding them, and takes the RNA-seq
representation as an argument so the run can follow whichever arm E24 chose.

    python scripts/infer_bench/e25_category_upset.py --out DIR [--inputs-from DIR] [--rna c] [--jobs N]
"""
import argparse
import os
import pickle
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs-from", help="a run whose inputs.pkl to reuse")
    ap.add_argument("--rna", default=None, help="RNA-seq representation key (default evidence_combinations.RNA_KEY)")
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    def log(m):
        print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)

    from parascape import evidence_combinations as EC
    from parascape import infer_benchmark as IB
    from parascape import label_benchmark as LB
    if a.rna:
        if a.rna not in LB.RNA:
            raise SystemExit(f"unknown RNA arm {a.rna}; known: {sorted(LB.RNA)}")
        EC.RNA_KEY = a.rna
    inp = os.path.join(a.out, "inputs.pkl")
    if not os.path.exists(inp):
        src = a.inputs_from and os.path.join(a.inputs_from, "inputs.pkl")
        if src and os.path.exists(src):
            log(f"reusing {src}")
            shutil.copyfile(src, inp + ".tmp")
        else:
            with open(inp + ".tmp", "wb") as fh:
                pickle.dump(LB.build_inputs(IB.BenchmarkContext(log, tvn=True), log), fh, protocol=4)
        os.replace(inp + ".tmp", inp)
    D = pickle.load(open(inp, "rb"))
    missing = [n for n in LB.RNA[EC.RNA_KEY] if n not in D["blocks"]]
    if missing:
        raise SystemExit(f"RNA arm {EC.RNA_KEY} is not in these inputs: {missing}")
    cats = EC.category_blocks(D)
    tasks = EC.category_tasks(D)
    log(f"RNA arm {EC.RNA_KEY} ({LB.RNA_NAMES[EC.RNA_KEY]}); {len(cats)} categories "
        f"{ {k: len(v) for k, v in cats.items()} }; {len(tasks)} tasks")
    LB.run_tasks(a.out, a.jobs, log, tasks)
    F = EC.score_categories(a.out, D)
    F.round(4).to_csv(os.path.join(a.out, "per_label.csv"), index=False)
    names = list(cats)
    S = (F.groupby("configuration")
          .agg(f1=("f1", "mean"), auprc=("auprc", "mean"), labels=("label", "nunique"),
               n_categories=("n_categories", "first"), **{c: (c, "first") for c in names})
          .sort_values("f1", ascending=False).reset_index())
    S.round(4).to_csv(os.path.join(a.out, "upset.csv"), index=False)
    log(f"best: {S.iloc[0]['configuration']} F1 {S.iloc[0]['f1']:.4f}; "
        f"worst: {S.iloc[-1]['configuration']} F1 {S.iloc[-1]['f1']:.4f}")
    print(S.head(15).to_string(index=False), flush=True)
    open(os.path.join(a.out, "ALL.DONE"), "w").close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
