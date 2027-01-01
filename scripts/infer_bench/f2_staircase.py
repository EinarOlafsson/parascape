"""The figure as a staircase: each level is decided on the winner of the level before it.

Einar 2026-12-19: "the previous panel dictates the input and we move from data intake to
clustering through the figure". So a level is not run against the setting in force; it is run
against everything the earlier levels have already decided, composed with `&&`.

State lives in staircase.json, one entry per level, so the run is resumable and needs no agent.
Each level writes pr_seeds_stair_<level>.csv, which is what the figure panel is drawn from.
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STATE = os.environ.get("F2_STAIRCASE_STATE", "staircase.json")
TAG = os.environ.get("F2_STAIRCASE_TAG", "stair")
#: "pairs" decides a level on split-half replication, "labels" on held-out label prediction.
#: Einar 2026-12-20 wants one figure of each, so the same driver runs both and the two can be
#: compared level by level.
SCORE = os.environ.get("F2_STAIRCASE_SCORE", "pairs")
#: The second criterion, measured on exactly the arms the deciding criterion was given but never
#: allowed to change a winner. Einar 2026-12-20 chose normalised AUPRC to decide and replication
#: rate to be reported beside it, so both figures show ONE chain of decisions, scored two ways.
#: Replication saturates above 350 components and picks a different map, which is why it cannot
#: decide and why it still has to be shown.
SHADOW = os.environ.get("F2_STAIRCASE_SHADOW", "")
SHADOW_TAG = os.environ.get("F2_STAIRCASE_SHADOW_TAG", "shadow")
ROOT = os.path.dirname(os.path.dirname(HERE))
PY = sys.executable

#: (level name, the slot it decides, its candidates). A candidate of "" means "leave this level
#: alone", which is the reference bar of that panel.
LEVELS = [
    # The entry level comes first, because it is the first thing the pipeline does. It is a
    # decision about which runs are ADMITTED, so each arm is its own built corpus rather than
    # another embedding of one corpus: the slot is "inputs" and the driver passes it to
    # f2_pr_seeds as --inputs. (Einar 2026-12-20: run the staircase in true pipeline order.)
    ("entry", "inputs", [
        "", "exclude_nc", "exclude_strain", "exclude_myco", "exclude_species", "exclude_lib",
        "exclude_lowconf"]),
    # Which columns may enter at all, decided before anything is done to them: a coverage rule at
    # four strengths, and a rule that drops only what another column already carries.
    ("columns", "cols", [
        "", "cols:cover3000", "cols:cover5000", "cols:cover7000", "cols:cover8000",
        "cols:dedup95"]),
    # Einar 2026-12-20: "all of the techniques tested in B need to make sense for the data type,
    # and TVN does not". Typical-variation normalisation estimates one shared measurement process
    # from a population of replicates that ought to be identical; 157 studies on different
    # platforms have no such population, so the TVN arms are gone. What is left either standardises
    # a study against itself or contrasts it with its own control.
    ("preprocessing", "base", [
        "", "all combined | RNA centred",
        "all combined | RNA median of replicates, centred + vs control",
        "all combined | RNA median/MAD"]),
    # How a study is made comparable with another study measured a different way. A z-score assumes
    # the two platforms share a transfer function between concentration and number; ranks and
    # normal scores do not, which is why they belong in this corpus.
    ("comparable", "rank", ["", "rank:study", "rank:normal", "rank:quantile"]),
    # Whether a sample or a study is the unit of weight: "" is one column, one vote, so a deep
    # study already counts for more than a shallow one.
    ("column_weight", "cw", ["", "cw:study", "cw:sqrt", "cw:cap10"]),
    # What the data blocks are worth against each other.
    ("block_weight", "weights", ["", "weights:equal", "weights:curated"]),
    # Einar 2026-12-20: "the component search should go from 10 to somewhere close to the number
    # of features". The matrix has 1,308 columns, so the sweep runs 10 -> 1,200; "" is the kept
    # 313 components (99 % of the variance).
    ("components", "space", [
        "", "pcs:10", "pcs:25", "pcs:50", "pcs:75", "pcs:100", "pcs:150", "pcs:200", "pcs:250",
        "pcs:350", "pcs:400", "pcs:500", "pcs:600", "pcs:800", "pcs:1000", "pcs:1200",
        # Einar 2026-12-20: "add no reduction". The sweep stopped at 1,200 of the 1,308 columns,
        # so "is any reduction better than none" was never asked outright. "all" keeps every
        # column and takes no components at all.
        "pcs:all"]),
    ("whitening", "space", ["", "NW"]),
    ("map_method", "map", [
        "", "map20:umap", "map20:phate", "map20:spectral", "map20:isomap", "map3:tsne",
        "map20:rand20"]),
    ("map_width", "map", ["", "W2", "W5", "W10", "W50", "W100"]),
    ("space", "factor", [
        "", "space:ica", "space:kpca", "space:nmf", "space:sparsepca",
        # three generations of the same problem: concatenated features (the empty arm), evidence
        # calibrated per data set and combined with decaying weights (YeastNet 2004 / STRING),
        # similarities aggregated without a shared scale, diffusion profiles (Mashup 2016) and
        # learned network integration (BIONIC-style, 2022). Einar 2026-12-20.
        "space:rankavg", "space:studyrank", "space:lls", "space:mashup", "space:bionic"]),
]


def compose(acc, slot=None, token=None):
    """The setting string for the accumulated decisions, with one slot replaced."""
    d = {k: v for k, v in acc.items() if k != "inputs"}
    if slot is not None:
        if token:
            d[slot] = token
        else:
            d.pop(slot, None)
    # pipeline order, so the composed string reads the way the pipeline runs
    order = ["cols", "base", "rank", "cw", "weights", "factor", "space", "map"]
    return " && ".join(d[k] for k in order if d.get(k))


def _one_at_a_time(cmd_of, out, tag, settings, read):
    """Every arm on its own, keeping the ones that run.

    A level sends all of its arms to one process, so a single arm that cannot run loses the whole
    level: the evidence level lost nine working arms to one (2026-12-20). On a failure the arms
    are retried one by one and the level is decided on those that survive, with the rest named."""
    import pandas as pd
    frames, lost = [], []
    for i, one in enumerate(settings):
        sub = f"{tag}__arm{i}"
        try:
            subprocess.run(cmd_of(sub, [one]), cwd=ROOT, check=True)
            frames.append(read(sub))
        except Exception as error:
            lost.append(one)
            print(f"~~ arm dropped: {one} :: {str(error)[:160]}", flush=True)
    if not frames:
        raise RuntimeError(f"every arm of {tag} failed")
    if lost:
        print(f"~~ {tag} decided on {len(frames)} of {len(settings)} arms; "
              f"dropped: {'; '.join(lost)}", flush=True)
    return pd.concat(frames, ignore_index=True)


def run(out, tag, settings, seeds, inputs="baseline", score=None):
    import pandas as pd
    score = SCORE if score is None else score
    if score == "labels":
        def cmd_of(t, ss):
            # --per-gene costs nothing: the per-gene rows come out of the same fits the AUPRC
            # does, and five label types cannot resolve a difference under about four points
            # (instruction 144, 2026-12-31). Every level the staircase finishes is therefore
            # scoreable on the gene unit afterwards, without re-running the arm.
            return [PY, "-u", os.path.join(HERE, "f2_labels.py"), "--out", out, "--inputs", inputs,
                    "--folds", str(seeds), "--tag", t, "--per-gene", "--settings"] + ss
        print("::", inputs, "|", " ".join(settings), flush=True)
        try:
            subprocess.run(cmd_of(tag, settings), cwd=ROOT, check=True)
            f = pd.read_csv(os.path.join(out, f"labels_{tag}.csv"))
        except Exception as error:
            print(f"~~ {tag} failed as one batch ({str(error)[:120]}); retrying arm by arm",
                  flush=True)
            f = _one_at_a_time(cmd_of, out, tag, settings,
                               lambda t: pd.read_csv(os.path.join(out, f"labels_{t}.csv")))
            f.to_csv(os.path.join(out, f"labels_{tag}.csv"), index=False)
        # one number per (setting, fold): the gain over chance, normalised so that labels with
        # very different class balances can be averaged. 0 is chance, 1 is perfect.
        f["gain"] = (f["auprc"] - f["chance"]) / (1.0 - f["chance"]).clip(lower=1e-9)
        g = f.groupby(["setting", "fold"])["gain"].mean().reset_index()
        return g.rename(columns={"fold": "seed", "gain": "precision"})
    def cmd_of(t, ss):
        return [PY, "-u", os.path.join(HERE, "f2_pr_seeds.py"), "--out", out, "--inputs", inputs,
                "--seeds", str(seeds), "--tag", t, "--settings"] + ss
    print("::", inputs, "|", " ".join(settings), flush=True)
    try:
        subprocess.run(cmd_of(tag, settings), cwd=ROOT, check=True)
        return pd.read_csv(os.path.join(out, f"pr_seeds_{tag}.csv"))
    except Exception as error:
        print(f"~~ {tag} failed as one batch ({str(error)[:120]}); retrying arm by arm", flush=True)
        d = _one_at_a_time(cmd_of, out, tag, settings,
                           lambda t: pd.read_csv(os.path.join(out, f"pr_seeds_{t}.csv")))
        d.to_csv(os.path.join(out, f"pr_seeds_{tag}.csv"), index=False)
        return d


def shadow_run(out, name, settings, seeds, inputs="baseline", corpora=None):
    """The second criterion on the same arms. It writes its own level file for the second figure
    and returns nothing: a shadow score never decides a winner, so a failure here is reported and
    the staircase carries on."""
    if not SHADOW or SHADOW == SCORE:
        return
    import pandas as pd
    try:
        if corpora is not None:
            frames = []
            for corpus in corpora:
                arm = corpus or "baseline"
                try:
                    frames.append(run(out, f"{SHADOW_TAG}_{name}_{arm}", settings, seeds,
                                      inputs=arm, score=SHADOW))
                except Exception as error:
                    print(f"~~ shadow corpus {arm} failed: {error}", flush=True)
            if not frames:
                return
            df = pd.concat(frames)
        else:
            df = run(out, f"{SHADOW_TAG}_{name}", settings, seeds, inputs=inputs, score=SHADOW)
        df.to_csv(os.path.join(out, f"pr_seeds_{SHADOW_TAG}_{name}.csv"), index=False)
        print(f"~~ {name}: {SHADOW} measured on the same arms", flush=True)
    except Exception as error:
        print(f"~~ shadow {name} failed: {error}", flush=True)


def run_corpora(out, tag, cfg, corpora, seeds):
    """One level whose arms are different CORPORA, not different embeddings: each is its own
    inputs.pkl, so each needs its own call, and the results are concatenated into one level file."""
    import pandas as pd
    frames = []
    for name in corpora:
        arm = name or "baseline"
        try:
            frames.append(run(out, f"{tag}_{arm}", [cfg], seeds, inputs=arm))
        except Exception as error:
            print(f"!! corpus {arm} failed: {error}", flush=True)
    if not frames:
        raise SystemExit(f"{tag}: no corpus arm ran")
    df = pd.concat(frames)
    df.to_csv(os.path.join(out, f"pr_seeds_{tag}.csv"), index=False)
    return df


def main() -> int:
    out = sys.argv[1]
    seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    sp = os.path.join(out, STATE)
    st = json.load(open(sp)) if os.path.exists(sp) else {"acc": {}, "levels": {}}
    for name, slot, cands in LEVELS:
        if name in st["levels"] and st["levels"][name].get("failed"):
            # a level that crashed was still being counted as decided, so a resume never retried
            # it and the inherited setting was reported as the winner of a comparison that never
            # ran (2026-12-20: the evidence level, killed by a missing torch)
            print(f"-- {name} failed before, running it again: "
                  f"{st['levels'][name]['failed'][:120]}", flush=True)
            del st["levels"][name]
        if name in st["levels"]:
            print(f"-- {name} already decided: {st['levels'][name]['winner']!r}", flush=True)
            continue
        acc = st["acc"]
        cand = list(cands)
        if name == "whitening":
            # whitening is not a slot of its own: it is a suffix on the component count the
            # previous level chose, so the arm is built from that count
            k = acc.get("space", "pcs:313")[4:]
            cand = ["", f"pcs:{k}nw"]
        if name == "map_width":
            won = acc.get("map", "")
            if not won or won.startswith("map20:rand20"):
                st["levels"][name] = {"winner": "", "note": "no map won, so there is no width to pick"}
                json.dump(st, open(sp, "w"), indent=1)
                continue
            method = won.split(":", 1)[1]
            cand = [""] + [f"map{w}:{method}" for w in (2, 5, 10, 50, 100)]
        if slot == "inputs":
            cfg = compose(acc) or ""
            try:
                df = run_corpora(out, f"{TAG}_{name}", cfg, cand, seeds)
            except Exception as error:
                st["levels"][name] = {"winner": "", "failed": str(error)[:300]}
                json.dump(st, open(sp, "w"), indent=1)
                print(f"!! {name} failed: {error}", flush=True)
                continue
            mean = df.groupby("setting")["precision"].mean().sort_values(ascending=False)
            best = mean.index[0]
            winner = "" if not best.split(":")[0].startswith("exclude") else best.split(":")[0]
            st["levels"][name] = {"winner": winner, "best_setting": best,
                                  "scores": {k: float(v) for k, v in mean.items()}}
            if winner:
                st["acc"] = dict(acc)
                st["acc"]["inputs"] = winner
            json.dump(st, open(sp, "w"), indent=1)
            print(f"== {name}: winner {winner or 'all runs'!r} ({mean.iloc[0] * 100:.1f} %)",
                  flush=True)
            shadow_run(out, name, [cfg], seeds, corpora=cand)
            continue
        settings = []
        for c in cand:
            s = compose(acc, slot, c if c else None)
            settings.append(s)
        seen, uniq = set(), []
        for s in settings:
            if s not in seen:
                seen.add(s)
                uniq.append(s)
        try:
            df = run(out, f"{TAG}_{name}", uniq, seeds, inputs=acc.get("inputs", "baseline"))
        except Exception as error:
            # one level that will not run must not stop the rest: record it and carry on, so the
            # figure gets every panel that can be measured (Einar: never stall)
            st["levels"][name] = {"winner": "", "failed": str(error)[:300]}
            json.dump(st, open(sp, "w"), indent=1)
            print(f"!! {name} failed: {error}", flush=True)
            continue
        mean = df.groupby("setting")["precision"].mean().sort_values(ascending=False)
        best = mean.index[0]
        # f2_pr_seeds prefixes the row name with the corpus when it is not the baseline, so the
        # name has to be stripped back before it can be matched against a candidate. Without this
        # the match silently failed and every level after the entry one was run on the UNACCUMULATED
        # setting -- the staircase stopped being a staircase (found 2026-12-20).
        prefix = f"{acc['inputs']}: " if acc.get("inputs", "baseline") != "baseline" else ""
        bare = best[len(prefix):] if prefix and best.startswith(prefix) else best
        winner = ""
        for c in cand:
            s = compose(acc, slot, c if c else None) or "current"
            if s == bare:
                winner = c
                break
        if bare != (compose(acc) or "current") and not winner:
            raise SystemExit(f"{name}: winner {best!r} matches no candidate; composition is broken")
        st["levels"][name] = {"winner": winner, "best_setting": best,
                              "scores": {k: float(v) for k, v in mean.items()}}
        if winner:
            st["acc"] = dict(acc)
            st["acc"][slot] = winner if winner != "NW" else acc.get("space", "pcs:313") + "nw"
        json.dump(st, open(sp, "w"), indent=1)
        print(f"== {name}: winner {winner!r} ({mean.iloc[0] * 100:.1f} %), "
              f"accumulated {compose(st['acc'])!r}", flush=True)
        shadow_run(out, name, uniq, seeds, inputs=acc.get("inputs", "baseline"))
    print("STAIRCASE DONE", compose(st["acc"]), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
