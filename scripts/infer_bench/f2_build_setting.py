"""Build the benchmark inputs for ONE setting of the figure-2 battery (instruction 141, level 1).

A setting changes what enters the corpus, so it is applied before the run QC and everything downstream
of the runs answers it: which runs pass, which conditions exist, which studies keep enough passing runs,
which genes each view covers. A prepared view decides its own coverage from its columns, so subsetting a
finished block instead would report the wrong genes as measured and quietly change the gene universe.

    python scripts/infer_bench/f2_build_setting.py --out DIR [--exclude-runs FILE]
        [--min-parasite-reads N] [--min-replicate-r R] [--min-study-runs N] [--min-condition-runs N]
        [--drop-study STUDY]

Writes inputs.pkl, inputs.DONE and setting.json (what was asked and what it did to the corpus) into --out.
"""
import argparse
import json
import os
import pickle
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--exclude-runs", help="file of run accessions, one per line")
    ap.add_argument("--min-parasite-reads", type=float, default=None)
    ap.add_argument("--min-replicate-r", type=float, default=None)
    ap.add_argument("--min-study-runs", type=int, default=None)
    ap.add_argument("--min-condition-runs", type=int, default=None,
                    help="a condition needs this many passing runs; its runs are excluded when it has fewer")
    ap.add_argument("--drop-study", action="append", default=[],
                    help="leave every run of this study out (level 1.3)")
    # The extra RNA representations are what level 3.1 compares; the baseline carries them so one set of
    # inputs serves both levels and every level is measured against the same corpus.
    ap.add_argument("--no-extra-rna", action="store_true", help="leave out the E23 lineage arms")
    ap.add_argument("--no-tvn", action="store_true", help="leave out the TVN and median-replicate arms")
    ap.add_argument("--fill", choices=("median", "draw"), default=None,
                    help="how a hole is filled once a gene is kept: the column median (every "
                         "missing gene gets the same number) or an independent draw from that "
                         "column measured values (Einar 2026-12-21)")
    ap.add_argument("--fill-seed", type=int, default=0,
                    help="which draw this build is; several builds with different seeds say how "
                         "much a result depends on what was invented")
    ap.add_argument("--min-measured", type=float, default=None,
                    help="how much of a view a gene must be measured in to be kept in it at all; "
                         "0 keeps every gene with one measurement and median fills the rest, 0.5 is "
                         "what the code did before this was a choice (Einar 2026-12-21)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    def log(m):
        print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)

    from parascape import infer_benchmark as IB
    from parascape import label_benchmark as LB
    from parascape import expression_views as EV
    from parascape import cluster_all as CA

    asked = {k: v for k, v in vars(a).items() if k != "out" and v not in (None, [], ())}
    for name, value in (("MIN_PARASITE_READS", a.min_parasite_reads), ("MIN_REPLICATE_R", a.min_replicate_r),
                        ("MIN_STUDY_RUNS", a.min_study_runs)):
        if value is not None:
            log(f"{name}: {getattr(EV, name)} -> {value}")
            setattr(EV, name, type(getattr(EV, name))(value))

    if a.fill is not None:
        log(f"FILL: {CA.FILL} -> {a.fill} (seed {a.fill_seed})")
        CA.FILL = a.fill
        CA.FILL_SEED = int(a.fill_seed)
    if a.min_measured is not None:
        log(f"MIN_MEASURED: {CA.MIN_MEASURED} -> {a.min_measured}")
        CA.MIN_MEASURED = float(a.min_measured)

    exclude = set()
    if a.exclude_runs:
        exclude |= {l.strip() for l in open(a.exclude_runs) if l.strip()}
    rel = IB.release_dir()
    rna = os.path.join(rel, "rnaseq")
    if a.drop_study or a.min_condition_runs:
        # Both need the run table, and the condition minimum needs the grouping the QC produces, so the
        # runs are read once here and the setting is expressed as the runs it removes. A condition under
        # the minimum loses its runs, which can in turn take its study under MIN_STUDY_RUNS: that knock-on
        # is the honest consequence of the setting and is recorded below, not suppressed.
        M, R = EV.load_runs(rna, log=log)
        R = EV.qc(M, R)
        if a.drop_study:
            gone = R["study"].astype(str).isin(set(a.drop_study))
            exclude |= set(R.loc[gone, "run"].astype(str))
            log(f"studies dropped: {sorted(a.drop_study)} -> {int(gone.sum())} runs")
        if a.min_condition_runs:
            passing = R[R["pass"]]
            small = passing.groupby(["study", "condition"]).size()
            small = small[small < a.min_condition_runs].index
            keys = set(map(tuple, small))
            thin = passing.apply(lambda r: (r["study"], r["condition"]) in keys, axis=1)
            exclude |= set(passing.loc[thin, "run"].astype(str))
            log(f"conditions under {a.min_condition_runs} passing runs: {len(keys)} "
                f"-> {int(thin.sum())} runs excluded")

    log(f"{len(exclude)} runs excluded in all")
    ctx = IB.BenchmarkContext(log, extra_rna=not a.no_extra_rna, exclude_runs=sorted(exclude),
                              tvn=not a.no_tvn)
    D = LB.build_inputs(ctx, log)
    tmp = os.path.join(a.out, "inputs.pkl.tmp")
    pickle.dump(D, open(tmp, "wb"), protocol=4)
    os.replace(tmp, os.path.join(a.out, "inputs.pkl"))
    studies = sorted({c.split("|")[0] for c in D["rna_columns"]["b"]})
    record = dict(asked=asked, excluded_runs=len(exclude), blocks=len(D["blocks"]), labels=len(D["labels"]),
                  centred_columns=len(D["rna_columns"]["b"]), contrast_columns=len(D["rna_columns"]["c"]),
                  studies=len(studies), study_list=studies,
                  thresholds=dict(min_parasite_reads=EV.MIN_PARASITE_READS, min_replicate_r=EV.MIN_REPLICATE_R,
                                  min_study_runs=EV.MIN_STUDY_RUNS),
                  built_epoch=time.time(), seconds=round(time.time() - t0, 1))
    json.dump(record, open(os.path.join(a.out, "setting.json"), "w"), indent=2)
    open(os.path.join(a.out, "inputs.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log(f"inputs written: {len(D['blocks'])} blocks, {len(D['labels'])} labels, "
        f"{len(D['rna_columns']['b'])} centred columns from {len(studies)} studies")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
