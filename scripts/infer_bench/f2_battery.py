"""Figure 2 battery: every ParaScape choice decided by a test, in level order (instruction 141).

Each setting is a corpus built from scratch under that setting (`f2_build_setting.py`), then the held-out
label benchmark as 5-fold cross-validation grouped by gene family: eleven label types, five folds, macro F1.
Shuffled labels are the significance test of the panel and never a drawn condition (Einar 2026-11-25).

    python scripts/infer_bench/f2_battery.py --out DIR --levels 1.1 1.2 [--jobs 4] [--shuffles 20]

Resumable: a setting with inputs.DONE is not rebuilt, a task with a pickle is not re-run, and a level with
LEVEL.DONE is skipped. Writes per_fold.csv, per_setting.csv and significance.csv per level, and
battery.csv over every level that has run.
"""
import argparse
import json
import os
import pickle
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

#: Level 1.2 varies one QC threshold at a time around the setting in force today (the middle value).
THRESHOLD_LEVELS = {
    "min_parasite_reads": (0, 1_000_000, 5_000_000),
    "min_replicate_r": (0.0, 0.8, 0.9),
    "min_study_runs": (1, 3),
}
#: The read-check exclusions of instruction 129, each tested on its own (qc_exclusion defines them once).
READ_CHECK_FLAGS = ("myco", "strain", "species", "lib", "lowconf", "nc")


def bh(p):
    """Benjamini-Hochberg q values for a vector of p values."""
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = np.empty_like(p)
    m = len(p)
    run = 1.0
    for rank, i in enumerate(order[::-1]):
        run = min(run, p[i] * m / (m - rank))
        q[i] = run
    return q


_CORPUS_RUNS: list = []


def corpus_runs(log=print):
    """Every RNA-seq run of the release, read once. The `nc` flag means a run the read checks never saw,
    so it can only be counted against the corpus, not against the rows of the check table."""
    if not _CORPUS_RUNS:
        from parascape import expression_views as EV
        from parascape import infer_benchmark as IB
        _, R = EV.load_runs(os.path.join(IB.release_dir(), "rnaseq"), log=log)
        _CORPUS_RUNS.extend(R["run"].astype(str).tolist())
    return _CORPUS_RUNS


def read_check_runs(flag, log=print):
    """Run accessions carrying one read-check flag (instruction 129, `catalogue/strain_check.tsv`)."""
    from parascape import qc_exclusion as QC
    table = QC.read_table(organism="tg")
    flags = QC.flags_for(corpus_runs(log), table)
    return sorted(r for r, f in flags.items() if flag in f)


def settings_of(level, out, log):
    """[(name, build arguments, configuration)] of one level, in the order the figure draws them.

    Build arguments None means the setting changes nothing about which data is included, so it reuses the
    baseline corpus and differs only in the configuration it scores (levels 3 and 4).
    """
    if level == "3.1":
        # Preprocessing of the RNA-seq values: the representations the context builds, each scored on the
        # same corpus. Per-sample scaling arms (housekeeping, upper quartile, median of ratios, TMM) are
        # deliberately absent: cluster_all.block z-scores every column across genes, which absorbs them
        # exactly (parascape/label_benchmark.py, tests/test_batch_methods.py), so a sweep could only
        # measure noise.
        import pickle as _pickle
        import importlib
        LB = importlib.import_module("parascape.label_benchmark")
        base = os.path.join(out, "settings", "baseline", "inputs.pkl")
        if not os.path.exists(base):
            raise SystemExit("level 3.1 needs the baseline setting built first")
        D = _pickle.load(open(base, "rb"))
        names = [c for c in LB.configs(D) if c.startswith("all combined | RNA ")]
        return [(c.replace("all combined | RNA ", "RNA "), None, c) for c in names]
    if level == "1.1":
        # Replicate minimum: how many passing runs a condition must have to become a column.
        return [(f"min_condition_runs={n}", [] if n == 1 else ["--min-condition-runs", str(n)], None)
                for n in (1, 2, 3)]
    if level == "1.2":
        rows = []
        for name, values in THRESHOLD_LEVELS.items():
            for v in values:
                rows.append((f"{name}={v:g}" if isinstance(v, float) else f"{name}={v}",
                             ["--" + name.replace("_", "-"), str(v)], None))
        for flag in READ_CHECK_FLAGS:
            runs = read_check_runs(flag, log)
            path = os.path.join(out, f"exclude_{flag}.txt")
            with open(path, "w") as stream:
                stream.write("\n".join(runs) + "\n")
            log(f"read check {flag}: {len(runs)} runs")
            rows.append((f"exclude:{flag}", ["--exclude-runs", path], None))
        return rows
    if level in ("1.2r", "3.1r"):
        # Einar 2026-12-19: a filter on sequencing depth can only be judged on the columns it touches.
        # The same corpora and the same arms, scored on the RNA-seq columns alone.
        from parascape import label_benchmark as LB
        rna_cur = f"RNA-seq only | {LB.RNA_NAMES['d']}"
        if level == "3.1r":
            rows = [(f"{n} | RNA only", a, c.replace("all combined | RNA ", "RNA-seq only | "))
                    for n, a, c in settings_of("3.1", out, log)]
        else:
            rows = [(f"{n} | RNA only", a, rna_cur)
                    for lv in ("1.1", "1.2", "1.5") for n, a, _c in settings_of(lv, out, log)]
        return [("baseline | RNA only", None, rna_cur)] + rows
    if level == "3.2":
        # The arm that does nothing, built fresh so the raw view exists, and compared with the
        # corpus the baseline uses (Einar 2026-12-19: "none should be bad").
        return [("RNA no correction", [], "all combined | RNA no correction")]
    if level == "2.2":
        # Which columns may enter the space at all (Einar 2026-12-19): no rule, a coverage rule at
        # four strengths, and a rule that drops only what another column already carries.
        # Coverage is a property of the block, not of the column: within a block every column
        # measures the same genes, so a threshold under about 3,000 genes admits everything and
        # tests nothing. The strengths below are the ones that actually drop blocks.
        return [(f"cols:{r}", None, f"cols:{r}")
                for r in ("all", "cover3000", "cover5000", "cover7000", "cover8000", "dedup95")]
    if level == "2.3":
        # How many axes the integrated space keeps, and whether they are whitened (Einar
        # 2026-12-19: a line over the counts, a bar for whitening after it).
        rows = [(f"pcs:{n}", None, f"pcs:{n}")
                for n in (10, 25, 50, 75, 100, 125, 150, 175, 200)]
        rows += [("pcs:all", None, "pcs:all"), ("pcs:40nw", None, "pcs:40nw")]
        return rows
    if level == "3.3":
        # What anchors the correction: the thing Brieflow gets from its non-targeting guides and we have
        # to find another way to. Every arm removes four factors and differs only in where the estimate
        # of unwanted variation comes from; `random` is the negative control for the control-gene arms
        # and `none` is the kept setting (Einar 2026-12-19, after a literature check).
        # `dup` (RUVs on technical replicates) is deliberately absent: a column here is already the mean
        # of its condition runs, so duplicate runs were averaged together before the block existed and
        # there is no replicate pair left to estimate from. That absence is why PRPS exists.
        return [(f"anchor:{k}", None, f"anchor:{k}")
                for k in ("prps", "untreated", "hk-stable", "hk-cv", "random", "pcrm")]
    if level == "2.3b":
        # The component sweep past the kept setting (313 components = 99 % of the variance). The matrix
        # has 1,308 columns, so 1,308 is the ceiling and the curve can be followed all the way to it.
        return [(f"pcs:{n}", None, f"pcs:{n}")
                for n in (250, 300, 350, 400, 500, 600, 800, 1000, 1200)]
    if level == "2.6":
        # What builds the integrated space, with the component count held at the kept 313 (Einar
        # 2026-12-19: "have we tried other alternatives to PCA components"). Every arm but `mofa`
        # keeps 313 factors; group factor analysis is built for tens, so it runs at 50.
        return [(f"space:{m}", None, f"space:{m}")
                for m in ("nmf", "ica", "sparsepca", "kpca", "mofa", "snf", "rankavg")]
    if level == "2.5":
        # Whether a sample or a study is the unit of weight (Einar 2026-12-19). "sample" is the kept
        # setting: inside a block every column counts the same, so large studies already dominate.
        return [(f"cw:{k}", None, f"cw:{k}") for k in ("sample", "study", "sqrt", "cap10")]
    if level == "2.4":
        # What the blocks are worth against each other: every block the same, or the weights the
        # context carries.
        return [(f"weights:{w}", None, f"weights:{w}") for w in ("equal", "curated")]
    if level == "2.1":
        # How the genes are laid out once the blocks are weighted (Einar 2026-12-19): the linear space
        # in force against the non-linear maps, everything else held.
        return [(f"map:{m}", None, f"map:{m}")
                for m in ("pca", "umap", "phate", "tsne", "spectral", "isomap")]
    if level == "1.5":
        # The depth threshold as a curve, not three points (Einar 2026-12-19): the values between the
        # ones level 1.2 already scored, so the panel can be drawn as a sweep.
        return [(f"min_parasite_reads={v}", ["--min-parasite-reads", str(v)], None)
                for v in (500_000, 2_000_000, 3_000_000, 4_000_000)]
    if level == "1.4":
        # Which parasite strains the corpus is allowed to contain (Einar 2026-12-19): RH alone, or the
        # two lineages that carry nearly every experiment. Everything else is excluded by run.
        table = pd.read_csv("/nas_mnt/carruthers/Einar/parascape_omics/catalogue/strain_check.tsv",
                            sep="\t", low_memory=False)
        runs = set(corpus_runs(log))
        label = {str(r): str(l).upper() for r, l in zip(table["run"], table["label"])}
        ctype = {str(r): str(c) for r, c in zip(table["run"], table["called_type"])}
        TYPE_I = ("RH", "GT1", "TATI")
        TYPE_II = ("ME49", "PRU", "PLK")
        def keep(run, which):
            lab, cal = label.get(run, ""), ctype.get(run, "")
            if which == "rh":
                return lab.startswith("RH") or lab.startswith("TATI")
            if which == "type1":
                return cal == "I" or lab.startswith(TYPE_I)
            if which == "type2":
                return cal == "II" or lab.startswith(TYPE_II)
            return cal in ("I", "II") or lab.startswith(TYPE_I) or lab.startswith(TYPE_II)
        rows = []
        for which, name in (("rh", "keep:RH"), ("type1", "keep:type I"), ("type2", "keep:type II"),
                            ("type12", "keep:type I and II")):
            drop = sorted(r for r in runs if not keep(r, which))
            path = os.path.join(out, f"keep_{which}.txt")
            with open(path, "w") as stream:
                stream.write("\n".join(drop) + "\n")
            log(f"{name}: {len(runs) - len(drop)} runs kept, {len(drop)} excluded")
            rows.append((name, ["--exclude-runs", path], None))
        return rows
    if level == "1.3":
        base = os.path.join(out, "settings", "baseline", "setting.json")
        if not os.path.exists(base):
            raise SystemExit("level 1.3 needs the baseline setting built first")
        studies = json.load(open(base))["study_list"]
        return [(f"drop:{s}", ["--drop-study", s], None) for s in studies]
    raise SystemExit(f"level {level} is not implemented yet")


def slug(name):
    """A setting name as a directory name."""
    return "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in name)


def build(out, name, args, log):
    """Build one setting if it is not built, and return its directory. `args` None reuses the baseline."""
    if args is None:
        return os.path.join(out, "settings", "baseline")
    # A name of the form "<setting> | <how it is scored>" shares the corpus of the setting before the
    # bar, so the same corpus can be scored on more than one configuration without being rebuilt.
    d = os.path.join(out, "settings", slug(name.split(" | ")[0]))
    if os.path.exists(os.path.join(d, "inputs.DONE")):
        return d
    os.makedirs(d, exist_ok=True)
    cmd = [sys.executable, os.path.join(HERE, "f2_build_setting.py"), "--out", d] + list(args)
    log(f"building {name}: {' '.join(args) or 'baseline'}")
    with open(os.path.join(d, "build.log"), "w") as stream:
        r = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT,
                           env={**os.environ, "OMP_NUM_THREADS": "2"})
    if r.returncode or not os.path.exists(os.path.join(d, "inputs.DONE")):
        raise RuntimeError(f"setting {name} failed to build; see {d}/build.log")
    return d


def score_pairs(d, name, log, cfg=None):
    """Known-pair recovery of one setting: the test Einar asked for, the network calling pairs it was never
    told (crosslinks, STRING measured, STRING by orthology, CORUM by orthology), against degree-matched
    decoys and a profile-identity null. Cheap: a cosine on the embedding, no learner is fitted."""
    import importlib
    LB = importlib.import_module("parascape.label_benchmark")
    import f2_pairs as FP
    import f2_pairs as _FP
    path = os.path.join(d, f"pairs_{slug(name)}_{_FP.GT}.csv")
    if os.path.exists(path):
        return pd.read_csv(path)
    D = pickle.load(open(os.path.join(d, "inputs.pkl"), "rb"))
    # the anchor arms read column_facts.tsv from the battery directory, which holds settings/<slug>
    FP.BATTERY_DIR = os.path.dirname(os.path.dirname(os.path.abspath(d)))
    frame = FP.score_setting(D, cfg or LB.CURRENT, log=log).assign(setting=name)
    frame.round(4).to_csv(path, index=False)
    return frame


#: Label types that do not decide a setting, because their evidence is weaker than the rest.
DROP_LABELS = ("host-facing (papers)",)


def score_setting(d, name, shuffles, jobs, log, cfg=None):
    """Run and score the cross-validation tasks of one setting; one row per label, fold and learner."""
    import importlib
    LB = importlib.import_module("parascape.label_benchmark")
    cfg = cfg or LB.CURRENT
    scored = os.path.join(d, f"scored_{slug(name)}.csv")
    if os.path.exists(scored):
        return pd.read_csv(scored)
    D = pickle.load(open(os.path.join(d, "inputs.pkl"), "rb"))
    # host-facing is read from papers and is weaker evidence than the other label types, so it
    # does not decide a setting (Einar, 2026-12-20). Dropped here as well as in the figure, so a
    # later run does not spend folds on it.
    labels = [l for l in D["labels"] if l not in DROP_LABELS]
    tasks = [(cfg, lab, "cv", f) for lab in labels for f in range(LB.CV_FOLDS)]
    tasks += [(cfg, lab, "cv shuffled labels", s * LB.CV_FOLDS + f)
              for lab in labels for s in range(shuffles) for f in range(LB.CV_FOLDS)]
    log(f"{name}: {len(tasks)} tasks ({len(labels)} labels, {LB.CV_FOLDS} folds, {shuffles} shuffles)")
    LB.run_tasks(d, jobs, log, tasks)
    rows = []
    for t in tasks:
        path = LB.task_file(d, t)
        if not os.path.exists(path):
            log(f"{name}: missing {t}")
            continue
        task = pickle.load(open(path, "rb"))
        _, lab, arm, seed = t
        fold, shuffle_index = LB.cv_parts(seed)
        y = np.asarray(D["labels"][lab][0], object)
        for learner, s in LB.score_split(task, y).items():
            rows.append({"setting": name, "label": lab, "kind": task["kind"], "arm": arm, "fold": fold,
                         "shuffle": shuffle_index, "learner": learner, "f1": s["f1"],
                         "precision": s["precision"], "recall": s["recall"],
                         "test_genes": len(task["test_idx"])})
    frame = pd.DataFrame(rows)
    frame.round(4).to_csv(scored, index=False)
    return frame


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--levels", nargs="+", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--shuffles", type=int, default=0,
                    help="label shuffles per fold; the panel null is run on the baseline only")
    ap.add_argument("--baseline-shuffles", type=int, default=20)
    ap.add_argument("--pairs-only", action="store_true",
                    help="score only known-pair recovery, which needs no learner and no task pickles")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    def log(m):
        print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)

    # The baseline carries the panel null: the same procedure on shuffled labels, which is the
    # significance test for every setting of every level and is never drawn as a condition.
    base_dir = build(a.out, "baseline", [], log)
    if a.pairs_only:
        base = pd.DataFrame(columns=["setting", "label", "kind", "arm", "fold", "shuffle", "learner", "f1"])
    else:
        base = score_setting(base_dir, "baseline", a.baseline_shuffles, a.jobs, log)
        log(f"baseline scored: {len(base)} rows")

    for level in a.levels:
        marker = os.path.join(a.out, f"LEVEL_{level}.DONE")
        if os.path.exists(marker):
            log(f"level {level}: done already")
            continue
        frames = [base.assign(level=level)]
        pairs = [score_pairs(base_dir, "baseline", log).assign(level=level)]
        for name, args, cfg in settings_of(level, a.out, log):
            d = build(a.out, name, args, log)
            pairs.append(score_pairs(d, name, log, cfg).assign(level=level))
            if not a.pairs_only:
                frames.append(score_setting(d, name, a.shuffles, a.jobs, log, cfg).assign(level=level))
        frame = pd.concat(frames, ignore_index=True)
        frame.round(4).to_csv(os.path.join(a.out, f"level_{level}_per_fold.csv"), index=False)
        P = pd.concat(pairs, ignore_index=True)
        P.round(4).to_csv(os.path.join(a.out, f"level_{level}_pairs.csv"), index=False)
        whole = P[(P["fold"] < 0) & (P["arm"] == "real")]
        log(f"level {level} known-pair AUROC by setting and pair set:\n"
            f"{whole.pivot_table(index='setting', columns='pair_set', values='auroc').round(4).to_string()}")

        if a.pairs_only:
            open(marker + ".pairs", "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
            continue
        real = frame[frame["arm"] == "cv"]
        stack = real[real["learner"] == "stack_all"]
        summary = (stack.groupby(["setting", "label"])["f1"].agg(["mean", "std", "count"])
                   .reset_index().rename(columns={"mean": "f1", "std": "f1_sd", "count": "folds"}))
        null = frame[(frame["arm"] == "cv shuffled labels") & (frame["learner"] == "stack_all")]
        sig = []
        for (setting, label), g in summary.groupby(["setting", "label"]):
            value = float(g["f1"].iloc[0])
            # The null is the baseline shuffles of this label: one value per shuffle, averaged over folds.
            sh = null[null["label"] == label].groupby("shuffle")["f1"].mean().to_numpy()
            p = (1 + int((sh >= value).sum())) / (1 + len(sh)) if len(sh) else np.nan
            sig.append({"level": level, "setting": setting, "label": label, "f1": value,
                        "f1_sd": float(g["f1_sd"].iloc[0]), "shuffles": len(sh),
                        "shuffled_mean": float(sh.mean()) if len(sh) else np.nan, "p": p})
        S = pd.DataFrame(sig)
        if len(S) and S["p"].notna().all():
            S["q"] = bh(S["p"].to_numpy())
        S.round(4).to_csv(os.path.join(a.out, f"level_{level}_significance.csv"), index=False)
        summary.round(4).to_csv(os.path.join(a.out, f"level_{level}_per_setting.csv"), index=False)
        best = summary.groupby("setting")["f1"].mean().sort_values(ascending=False)
        log(f"level {level} settings by mean macro F1 over labels:\n{best.round(4).to_string()}")
        open(marker, "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))

    parts = [pd.read_csv(os.path.join(a.out, f)) for f in sorted(os.listdir(a.out))
             if f.startswith("level_") and f.endswith("_significance.csv")]
    if parts:
        pd.concat(parts, ignore_index=True).to_csv(os.path.join(a.out, "battery.csv"), index=False)
    log("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
