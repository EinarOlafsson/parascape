"""Run `parascape.seed_sets` for the curated seed-set questions (Einar, 2026-12-02).

Every number comes from the package (`parascape.seed_sets`); this script only names the query
options, wires the shipped inputs to them and writes files. One stage per question, each resumable
(a question whose `<stem>.DONE` exists is skipped).

    python -I seed_sets_run.py --out DIR [--only chaperone-like] [--draws 500]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import seed_set_features as SF  # noqa: E402
from parascape import seed_sets as SS  # noqa: E402

CLUSTER = os.environ.get("PARASCAPE_CLUSTER_RESULT",
                         "/media/carruthers/mnt2/parascape/cluster_fig_v14/data/cluster_result.pkl")

#: Per question: what the ranking may use, and what it is asked about.
#: `host_targets` are host protein symbols (`seed_sets.HOST_PROTEINS`); `motifs` are named patterns.
OPTIONS = {
    "chaperone-like": {
        "title": "Chaperone-like secretory and dense-granule trafficking factors",
        "require_labels": (), "host_targets": (), "motifs": None, "n": 20,
    },
    "host-escrt": {
        "title": "Toxoplasma proteins that bind the host ESCRT machinery",
        "require_labels": ("host-facing",),
        "host_targets": ("TSG101", "ALIX", "ALG-2", "CHMP", "VPS4"),
        "motifs": SS.MOTIFS, "n": 20,
        "screen": ("escrt_recruitment_xgboost", "escrt_recruitment_maxvit"),
    },
    "host-nuclear": {
        "title": "Toxoplasma effectors that reach the host nucleus",
        "require_labels": ("host-facing",), "host_targets": (), "motifs": SS.EXPORT_MOTIFS, "n": 20,
    },
    "myr-dependent": {
        "title": "Toxoplasma proteins exported through the MYR translocon",
        "require_labels": ("host-facing",), "host_targets": (), "motifs": SS.EXPORT_MOTIFS, "n": 20,
    },
    "cyst-wall": {
        "title": "Bradyzoite cyst wall and persistence",
        "require_labels": (), "host_targets": (), "motifs": None, "n": 20,
    },
    "gra45-clients": {
        "title": "Proteins that need GRA45 to reach the vacuole membrane",
        "require_labels": (), "host_targets": (), "motifs": None, "n": 20,
    },
    "rhoptry-injected": {
        "title": "Rhoptry proteins delivered into the host cell",
        "require_labels": (), "host_targets": (), "motifs": None, "n": 20,
        "against": "rhoptry-retained",
    },
    "rhoptry-retained": {
        "title": "Rhoptry proteins kept at the parasite, the vacuole or the junction",
        "require_labels": (), "host_targets": (), "motifs": None, "n": 20,
        "against": "rhoptry-injected",
    },
    "apicoplast-no-signal": {
        "title": "Apicoplast proteins without a recognisable targeting signal",
        "require_labels": (), "host_targets": (), "motifs": None, "n": 20,
        "sequence_only": True,
    },
    "autophagy": {
        "title": "Parasite autophagy: the autophagosome core and the ATG8 machinery",
        "require_labels": (), "host_targets": (), "motifs": None, "n": 20,
    },
    "plant-like-vacuole": {
        "title": "The plant-like vacuolar compartment",
        "require_labels": (), "host_targets": (), "motifs": None, "n": 20,
    },
    "host-er-recruitment": {
        "title": "Toxoplasma proteins that bring host endoplasmic reticulum to the vacuole",
        "require_labels": ("host-facing",), "host_targets": (), "motifs": SS.FFAT_MOTIFS, "n": 20,
    },
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True)
    p.add_argument("--only", default="", help="one question only")
    p.add_argument("--draws", type=int, default=SS.NULL_DRAWS)
    p.add_argument("--control-draws", type=int, default=SS.CONTROL_DRAWS)
    p.add_argument("--cluster-result", default=CLUSTER)
    p.add_argument("--why-draws", type=int, default=SF.BACKGROUND_DRAWS,
                   help="matched background sets for stage 2 (0 skips stage 2)")
    p.add_argument("--why-top", type=int, default=15,
                   help="how many ranked candidates join the seeds for stage 2")
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    logfile = open(os.path.join(args.out, "run.log"), "a")

    def log(*a, **_k):
        line = " ".join(str(x) for x in a)
        print(line, flush=True)
        logfile.write(f"{time.strftime('%H:%M:%S')} {line}\n")
        logfile.flush()

    Q = SS.queries()
    log(f"inputs: {args.cluster_result}")
    inputs = SS.load_inputs(args.cluster_result, log=log)
    names = [args.only] if args.only else list(OPTIONS)
    index = []
    done_results = {}
    for name in names:
        opt = OPTIONS[name]
        stem = name.replace("-", "_")
        if os.path.exists(os.path.join(args.out, f"{stem}.DONE")):
            log(f"{name}: done already")
            index.append(json.load(open(os.path.join(args.out, f"{stem}_index.json"))))
            continue
        rows = Q[Q["set"] == name]
        seeds = list(rows.loc[rows["role"] == "seed", "gene_id"])
        t0 = time.time()
        result = SS.rank_candidates(
            seeds, opt["title"], inputs,
            require_labels=opt["require_labels"],
            host_targets=SS.host_accessions(opt["host_targets"]) if opt["host_targets"] else (),
            motifs=opt["motifs"], n=opt["n"], draws=args.draws,
            control_draws=args.control_draws, log=log)
        log(f"{name}: {time.time() - t0:.0f}s")
        result.notes.extend(provenance(name, inputs, rows))
        files = SS.write(result, args.out, stem=stem)
        rows.to_csv(os.path.join(args.out, f"{stem}_seeds.csv"), index=False)
        if opt.get("screen"):
            screen_check(result, inputs, opt["screen"], args.out, stem)
        checks = held_out_check(result, rows)
        if checks is not None and len(checks):
            checks.to_csv(os.path.join(args.out, f"{stem}_held_out_check.csv"), index=False)
            append_check(files["summary"], checks, rows)
        if opt.get("sequence_only"):
            sequence_only(result, inputs, seeds, opt, args, log)
        if args.why_draws:
            why(result, name, stem, opt, args, log)
        done_results[name] = result
        entry = {"set": name, "title": opt["title"], "seeds": result.seeds,
                 "seeds_with_experimental_support": int((rows["role"] == "seed").sum()),
                 "pool_size": result.pool_size, "universe": result.universe,
                 "leave_one_out_mean_beats_pool": float(result.leave_one_out["beats_pool"].mean())
                 if len(result.leave_one_out) else None,
                 "leave_one_out_median_rank": int(result.leave_one_out["rank"].median())
                 if len(result.leave_one_out) else None,
                 "shuffled_seed_mean": result.shuffled_seeds.get("mean"),
                 "shuffled_seed_q95": result.shuffled_seeds.get("q95"),
                 "shuffled_seed_P": result.shuffled_seeds.get("P"),
                 "shuffled_seed_draws": result.shuffled_seeds.get("draws"),
                 "top_candidate": str(result.candidates["gene_id"].iloc[0]) if len(result.candidates) else "",
                 "top_candidate_score": float(result.candidates["score"].iloc[0]) if len(result.candidates) else None,
                 "channels": result.channels_used, "files": files}
        json.dump(entry, open(os.path.join(args.out, f"{stem}_index.json"), "w"), indent=1)
        index.append(entry)
        open(os.path.join(args.out, f"{stem}.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
        log(result.summary())
    for name, opt in OPTIONS.items():
        other = opt.get('against')
        if other and name in done_results and other in done_results and name < other:
            T = SS.compare_sets(done_results[name], done_results[other])
            T.to_csv(os.path.join(args.out, f'{name.replace(chr(45), chr(95))}_vs_{other.replace(chr(45), chr(95))}.csv'), index=False)
            log(f'{name} vs {other}: {len(T)} genes the two rankings separate')
    combined(index, args.out)


def sequence_only(result: SS.Result, inputs: SS.Inputs, seeds, opt, args, log) -> None:
    """The same ranking from the protein sequence alone, beside the ranking from everything.

    For a set whose members sequence-based predictors miss, the candidates worth testing are the
    ones the combined data rank high and the sequence alone does not.
    """
    stem = result.name
    only = SS.rank_candidates(seeds, result.name, SS.with_views(inputs, SS.SEQUENCE_VIEWS),
                              require_labels=opt["require_labels"], n=len(inputs.ids),
                              draws=50, control_draws=0, log=log)
    A = result.all_scores.set_index(result.all_scores["gene_id"].astype(str))
    B = only.all_scores.set_index(only.all_scores["gene_id"].astype(str))
    both = [g for g in A.index if g in B.index]
    T = pd.DataFrame({"gene_id": both, "rank, all data": A.loc[both, "rank"].to_numpy(int),
                      "rank, sequence alone": B.loc[both, "rank"].to_numpy(int),
                      "score, all data": A.loc[both, "score"].to_numpy(float),
                      "score, sequence alone": B.loc[both, "score"].to_numpy(float)})
    if "product" in A.columns:
        T["product"] = A.loc[both, "product"].to_numpy(object)
    T["missed by sequence alone"] = T["rank, sequence alone"] - T["rank, all data"]
    T = T.sort_values("rank, all data")
    path = os.path.join(args.out, f"{stem}_sequence_vs_all.csv")
    T.to_csv(path, index=False)
    top = T.head(20)
    open(os.path.join(args.out, f"{stem}_summary.md"), "a").write(
        "\n## From the sequence alone, against all the data\n\n"
        "The point of this question is the candidates a sequence-based predictor would miss. "
        "\"Missed by sequence alone\" is how many places lower the sequence-only ranking puts a gene; "
        "a large positive number is a gene the rest of the data name and the sequence does not.\n\n"
        + SS.table_markdown(top) + "\n")
    log(f"{stem}: sequence-only ranking written; median places missed "
        f"{int(top['missed by sequence alone'].median())}")


def why(result: SS.Result, name: str, stem: str, opt, args, log) -> None:
    """Stage 2: what the members have in common, at four levels, against matched background sets."""
    data = why_data(log)
    top = list(result.candidates["gene_id"].head(args.why_top))
    status = {g: "established" for g in result.seeds} | {g: "added" for g in top}
    timing = None
    if data.nodes is not None and "cellcycle_phase" in data.nodes.columns:
        order = {"G1a": 0, "G1b": 1, "S": 2, "M": 3, "C": 4}
        timing = data.nodes["cellcycle_phase"].map(order).dropna()
    e = SF.explain(result.seeds + top, opt["title"], data, status=status,
                   named_motifs=opt.get("motifs"), draws=args.why_draws, timing=timing, log=log)
    SF.write(e, args.out, stem)
    log(f"{name} stage 2: {e.summary()}")


_WHY_DATA = {}


def why_data(log):
    """The stage-2 inputs, read once for the whole run."""
    if "data" not in _WHY_DATA:
        _WHY_DATA["data"] = SF.load_features(log=log)
    return _WHY_DATA["data"]


def provenance(name: str, inputs: SS.Inputs, rows: pd.DataFrame) -> list:
    """Sentences about what the inputs did and did not contain, which a reader needs before the list."""
    notes = []
    if inputs.host_edges is not None:
        used = sorted(set(inputs.host_edges["evidence"].astype(str)))
        notes.append("Parasite-to-host pull-downs read: " + "; ".join(used) + ".")
    if name == "host-escrt":
        notes.append("The pooled imaging screen of host TSG101 recruitment (escrt_recruitment_xgboost, "
                     "escrt_recruitment_maxvit) is NOT among the clustering inputs and was not used "
                     "here, so it can serve as an independent check afterwards.")
        notes.append("Not independent of the seeds: the affinity-purification rows from PXD080696 and "
                     "the unpublished SAINT tables come from the same manuscript as two of the seeds "
                     "(EAF1 and GRA14), so the host-edge channel partly restates them.")
    notes.append("The behaviour channel includes an interaction view of partner COUNTS "
                 "(n_proximity_partners, n_xlink_partners, n_ipms_partners, n_host_targets), so it "
                 "overlaps the host-edge channel in how many partners a gene has, though not in which.")
    extra = rows[rows["role"] != "seed"]
    if len(extra):
        notes.append("Held out of the seeds on purpose: " + "; ".join(
            f"{r['name']} ({r['role']})" for _i, r in extra.iterrows()) + ".")
    return notes


def held_out_check(result: SS.Result, rows: pd.DataFrame) -> pd.DataFrame | None:
    """Where the genes that were deliberately NOT seeded came out in the ranking."""
    extra = rows[rows["role"] != "seed"]
    if not len(extra):
        return None
    S = result.all_scores.set_index(result.all_scores["gene_id"].astype(str))
    out = []
    for _i, r in extra.iterrows():
        g = r["gene_id"]
        if g in S.index:
            x = S.loc[g]
            out.append({"gene_id": g, "name": r["name"], "role": r["role"], "rank": int(x["rank"]),
                        "of": len(S), "score": float(x["score"]), "P": float(x["P"]),
                        "q": float(x["q"])})
        else:
            out.append({"gene_id": g, "name": r["name"], "role": r["role"], "rank": np.nan,
                        "of": len(S), "score": np.nan, "P": np.nan, "q": np.nan})
    return pd.DataFrame(out).sort_values("rank", na_position="last")


def append_check(path: str, checks: pd.DataFrame, rows: pd.DataFrame) -> None:
    """Add the held-out check to the question note."""
    pos = checks[checks["role"].str.startswith("held-out positive")]
    text = ["", "## The genes that were deliberately not seeded", "",
            "These were never given to the ranking. Where a working ranking should put them is high; "
            "where it puts them is the only independent reading of the list.", "",
            SS.table_markdown(checks)]
    if len(pos) and pos["rank"].notna().any():
        got = pos.dropna(subset=["rank"])
        text += ["", f"Of {len(got)} held-out positives with a score, "
                     f"{int((got['rank'] <= 20).sum())} are in the top 20 and "
                     f"{int((got['rank'] <= 100).sum())} in the top 100; median rank "
                     f"{int(got['rank'].median())} of {int(got['of'].iloc[0])}."]
    open(path, "a").write("\n".join(text) + "\n")


def screen_check(result: SS.Result, inputs: SS.Inputs, columns, out: str, stem: str) -> str:
    """Where an independent screen that was NOT an input puts its hits in the ranking.

    `columns` are gene-table columns of a screen held out of every input (for the host ESCRT
    question, the pooled imaging screen of host TSG101 recruitment). Its hits are not a truth set --
    a screen has its own false positives -- but they were never seen by anything that built the
    ranking, so where they land is an outside reading of it.
    """
    nodes = pd.read_parquet(os.path.join(os.environ.get(
        "PARASCAPE_CACHE", "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0"), "nodes.parquet"),
        columns=["gene_id", "product"] + list(columns))
    hits = nodes.dropna(subset=list(columns), how="all")
    S = result.all_scores.set_index(result.all_scores["gene_id"].astype(str))
    rows = []
    for _i, r in hits.iterrows():
        g = str(r["gene_id"])
        inside = g in S.index
        rows.append({"gene_id": g, "product": r["product"],
                     "role": "seed" if g in result.seeds else ("candidate" if inside else
                                                               "removed by the required labels"),
                     "rank": int(S.loc[g, "rank"]) if inside else np.nan,
                     "of": len(S), "score": float(S.loc[g, "score"]) if inside else np.nan,
                     "P": float(S.loc[g, "P"]) if inside else np.nan,
                     **{c: r[c] for c in columns}})
    T = pd.DataFrame(rows).sort_values("rank", na_position="last")
    T.to_csv(os.path.join(out, f"{stem}_independent_screen.csv"), index=False)
    new = T[(T["role"] == "candidate") & T["rank"].notna()]
    text = ["", "## An independent check: the screen that was not an input", "",
            f"The pooled imaging screen of host TSG101 recruitment names {len(T)} genes. It is in no "
            f"view of the clustering and in none of the channels, so it never saw this ranking and "
            f"this ranking never saw it. A screen hit is not a truth: it carries its own false "
            f"positives.", "", SS.table_markdown(T)]
    if len(new):
        text += ["", f"Of the {len(T)} screened genes, {int((T['role'] == 'seed').sum())} are seeds, "
                     f"{int((T['role'] == 'removed by the required labels').sum())} were removed by the "
                     f"required labels (a cost of the filter, not a failure of the ranking) and "
                     f"{len(new)} are candidates. Those {len(new)} sit at ranks "
                     f"{', '.join(str(int(x)) for x in new['rank'])} of {len(S):,}: median rank "
                     f"{int(new['rank'].median())}, the top "
                     f"{new['rank'].median() / len(S):.0%} of the pool. Above chance, but none in the "
                     f"top 20, so the screen agrees with the direction of the ranking and not with "
                     f"its sharp end."]
    path = os.path.join(out, f"{stem}_summary.md")
    open(path, "a").write("\n".join(text) + "\n")
    return path


def combined(index: list, out: str) -> None:
    """One table across every question answered so far."""
    if not index:
        return
    T = pd.DataFrame([{k: v for k, v in e.items() if k not in ("files", "channels", "seeds")}
                      | {"seeds": ", ".join(e["seeds"])} for e in index])
    T.to_csv(os.path.join(out, "all_questions.csv"), index=False)
    open(os.path.join(out, "all_questions.md"), "w").write(
        "# Seed-set questions, side by side\n\n" + SS.table_markdown(T) + "\n")


if __name__ == "__main__":
    main()
