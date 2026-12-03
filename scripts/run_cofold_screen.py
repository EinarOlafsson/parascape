#!/usr/bin/env python3
"""Run the AlphaFold 3 co-folding screen for the pathway atlas complex calls.

Three subcommands, each resumable and each leaving DONE markers, because the screen outlives any
one session:

  build   read the atlas placement table, the pathway member table and the sequence store, write
          the pair queue and a cost estimate from the per-step times measured so far.
  run     bring the queue to completion: per-chain MSA first (once per chain, reused by every pair
          it appears in), then the pair folds. A pair whose model is on disk is skipped, so a
          restart costs nothing. Every step goes through the machine scheduler: the MSA on the CPU
          with an explicit RAM cap, the fold on the GPU at ParaScape's priority, behind spaCR.
  score   score every finished pair, and write the summary, the decoy-based false discovery rate
          and the positive-control recovery.

The RAM cap on the MSA step is not optional. The AlphaFold install here uses stock HMMER, which
has no --seq_limit, and jackhmmer has reached 118 GB on this 125 GB machine and been OOM-killed,
taking unrelated work with it. Every MSA runs under `ulimit -v` inside its scheduler scope.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from parascape import cofold_screen as CS  # noqa: E402

AF3 = "/media/carruthers/mnt1/af3"
PY = "/home/carruthers/anaconda3/envs/af3/bin/python"
RUN_AF3 = f"{AF3}/alphafold3/run_alphafold.py"
SCHED = "/media/carruthers/mnt1/sched/sched"
DUMMY_UNIPROT = "/home/carruthers/foldseek/dummy_uniprot.fa"

OUT_DIR = "/media/carruthers/mnt2/parascape/af3_cofold_2026_12_03"
PLACEMENTS = "/media/carruthers/mnt2/parascape/paper_figs_v18/fig_metabolism_v1_panelF.csv"
MEMBERS = "/media/carruthers/mnt2/parascape/paper_figs_v16/fig6_table_S1_pathway_members.csv"
SEQUENCES = "/media/carruthers/mnt2/parascape/structure_seqs/secondary_structure.parquet"
#: DeepTMHMM output over this screen's own fold sequences (see cofold_screen.TOPOLOGY_METHOD)
TOPOLOGY = "/media/carruthers/mnt2/parascape/af3_cofold_2026_12_03/topology/out/TMRs.gff3"
#: TargetP 2.0 non-plant summary over the same sequences, for the N-terminal presequence. When it
#: is absent the screen still builds, with every entity saying no presequence prediction was used.
TARGETING = "/media/carruthers/mnt2/parascape/af3_cofold_2026_12_03/targeting/chains_summary.targetp2"

#: Declared RAM for the MSA scope, and the thread count the data pipeline is given. The same
#: number is the address-space ceiling (see `ensure_msa`), so the step cannot grow past what it
#: reserved in the scheduler: that growth is the runaway the reservation exists to prevent, and
#: past it the kernel decides what dies, picking the largest process on the box, which has been
#: someone else's work. 24 GiB is far more than a healthy MSA needs, which is a few GB.
MSA_RAM_GB, MSA_THREADS = 24, 8


def log(msg: str, directory: str = OUT_DIR) -> None:
    os.makedirs(directory, exist_ok=True)
    line = f"{time.strftime('%F %T')} {msg}"
    with open(os.path.join(directory, "screen.log"), "a") as fh:
        fh.write(line + "\n")
    print(line, flush=True)


def record(directory: str, row: dict) -> None:
    """Append one measured step to the cost ledger."""
    with open(os.path.join(directory, "steps.jsonl"), "a") as fh:
        fh.write(json.dumps(row) + "\n")


def sched_run(label: str, threads: int, ram: int, vram: int, prio: str, owner: str, argv: list,
              logfile: str) -> int:
    """One step inside its own scheduler scope. No priority above spaCR, and never a pre-emption."""
    cmd = [SCHED, "run", "--threads", str(threads), "--ram", str(ram), "--vram", str(vram),
           "--prio", prio, "--owner", owner, "--label", label, "--", *argv]
    env = dict(os.environ, SCHED_OWNER=owner, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", XLA_PYTHON_CLIENT_PREALLOCATE="false")
    with open(logfile, "a") as fh:
        fh.write(f"\n=== {time.strftime('%F %T')} {' '.join(cmd)}\n")
        fh.flush()
        return subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env).returncode


# ------------------------------------------------------------------------------------------ build
def load_inputs(placements: str, members: str, sequences: str, topology: str = TOPOLOGY,
                targeting: str = TARGETING):
    """The placement calls, the pathway members, and the ENTITIES that are actually folded.

    The entities are the trimmed parts, not the precursors: an uncleaved targeting presequence or a
    bare transmembrane helix is hydrophobic and sticks to anything, which would inflate the scores
    of predicted and decoy pairs alike and destroy the specificity the decoys exist to measure.
    """
    P = pd.read_csv(placements)
    P = P[P["pathway"] == "ETC / OXPHOS"][["gene_id", "part", "confidence", "margin", "verdict"]]
    M = pd.read_csv(members)
    S = CS.sequence_table(pd.read_parquet(sequences))
    if not os.path.exists(topology):
        raise SystemExit(f"no topology calls at {topology}: run DeepTMHMM over "
                         "topology/chains.fasta first. Folding precursors is refused.")
    tp = CS.parse_targetp(targeting) if os.path.exists(targeting) else None
    # apicoplast pathways get the bipartite-targeting caveat: their transit peptide half is not
    # called by any predictor here, so a signal-peptide removal leaves part of the presequence
    apicoplast = set(M.loc[M["pathway"].isin(["apicoplast FASII", "apicoplast MEP"]), "gene_id"])
    E = CS.entity_table(S, CS.parse_deeptmhmm(topology), targeting=tp, apicoplast_genes=apicoplast)
    return P, M, E


def pilot_selection(queue: pd.DataFrame, placements: pd.DataFrame, n_new: int = 10) -> pd.DataFrame:
    """The pilot: every conflicting placement, the most confident new ones, and all the controls.

    The eight genes whose placement conflicts with their ToxoDB annotation are the sharpest test
    in the screen -- mitochondrial import and carrier proteins put into a respiratory complex --
    so all of them are in the pilot. The confident new placements say whether the screen can find
    anything at all beyond the conflicts, and the controls and decoys come along whole, because a
    pilot without its null answers nothing.
    """
    verd = placements.set_index("gene_id")["verdict"].to_dict()
    conf = placements.set_index("gene_id")["confidence"].to_dict()
    pred = queue[queue["role"] == "predicted"].copy()
    pred["added"] = [a if verd.get(a) else b for a, b in zip(pred["gene_a"], pred["gene_b"])]
    keep = {g for g in pred["added"] if verd.get(g) == "likely wrong"}
    rest = sorted({g for g in pred["added"] if verd.get(g) in ("new", "supported", "validated")},
                  key=lambda g: -float(conf.get(g, 0) or 0))[:n_new]
    keep |= set(rest)
    pilot_pred = pred[pred["added"].isin(keep)]
    others = queue[queue["role"] != "predicted"].copy()
    # a decoy belongs in the pilot only when the added member it controls for is in the pilot;
    # matching on any gene would drag in the decoys of every other added member through the anchors
    added_in = set(pilot_pred["added"])
    others = others[(others["role"] == "positive")
                    | others["gene_a"].isin(added_in) | others["gene_b"].isin(added_in)]
    out = pd.concat([pilot_pred.drop(columns=["added"]), others], ignore_index=True)
    return out.drop_duplicates("job").reset_index(drop=True)


def cmd_build(a) -> None:
    os.makedirs(a.out, exist_ok=True)
    P, M, S = load_inputs(a.placements, a.members, a.sequences, a.topology, a.targeting)
    # the trimming table goes out before the queue, so every folded input is auditable first
    CS.write_table(CS.trimming_table(S), os.path.join(a.out, "trimming.csv"))
    flagged = CS.trimming_table(S).query("flags != ''")
    log(f"trimming: {len(S)} entities from {S['gene_id'].nunique()} genes; "
        f"{int((S['parts_folded'] > 1).sum())} are parts of a split chain; "
        f"{len(flagged)} carry a flag needing a decision. Targeting peptides: "
        f"{CS.TARGETING_PEPTIDE_STATUS}", a.out)
    full = CS.build_queue(P, M, S, decoys_per_pair=a.decoys, wrong_per_pair=a.wrong, seed=a.seed)
    CS.write_queue(full, os.path.join(a.out, "queue_full.csv"))
    pilot = pilot_selection(full, P, n_new=a.pilot_new)
    CS.write_queue(pilot, os.path.join(a.out, "queue_pilot.csv"))
    log(f"built queues: full {len(full)} pairs over {len(CS.chains_needed(full))} chains, "
        f"pilot {len(pilot)} pairs over {len(CS.chains_needed(pilot))} chains", a.out)
    for name, Q in (("full", full), ("pilot", pilot)):
        by = Q.groupby("role", observed=True).size().to_dict()
        log(f"  {name}: {by}", a.out)
    msa_min, fold_min = measured_rates(a.out, a.msa_minutes, a.fold_minutes)
    for name, Q in (("pilot", pilot), ("full", full)):
        C = CS.cost_estimate(Q, msa_min, fold_min,
                             chains_done=sum(CS.chain_record(g) is not None for g in CS.chains_needed(Q)),
                             pairs_done=int(len(Q) - len(CS.pending(Q))))
        CS.write_table(C, os.path.join(a.out, f"cost_{name}.csv"))
        log(f"  {name} cost at {msa_min:.0f} min/MSA and {fold_min:.1f} min per 1,000 tokens: "
            f"{C.set_index('stage').at['total', 'hours']:.1f} serial hours", a.out)
    CS.done_marker(a.out, "build", {"full": len(full), "pilot": len(pilot),
                                    "entities": len(S), "genes": int(S["gene_id"].nunique()),
                                    "digest": CS.sequence_digest(S, CS.chains_needed(full)),
                                    "topology_method": CS.TOPOLOGY_METHOD,
                                    "targeting_peptide": CS.TARGETING_PEPTIDE_STATUS,
                                    "placements": a.placements, "members": a.members})


def measured_rates(directory: str, msa_default: float, fold_default: float):
    """Per-step rates from this screen's own ledger, falling back to the defaults until it has data."""
    p = os.path.join(directory, "steps.jsonl")
    if not os.path.exists(p):
        return msa_default, fold_default
    msa, fold = [], []
    for ln in open(p):
        try:
            r = json.loads(ln)
        except ValueError:
            continue
        if r.get("rc") != 0:
            continue
        if r.get("stage") == "msa":
            msa.append(r["seconds"] / 60.0)
        elif r.get("stage") == "fold" and r.get("tokens"):
            fold.append(r["seconds"] / 60.0 / (r["tokens"] / 1000.0))
    return (float(pd.Series(msa).median()) if msa else msa_default,
            float(pd.Series(fold).median()) if fold else fold_default)


# -------------------------------------------------------------------------------------------- run
def ensure_msa(gene: str, ents: pd.DataFrame, directory: str, ram_gb: int = MSA_RAM_GB) -> bool:
    """Compute one ENTITY's MSA record if it is not already on disk. Paid once per folded chain.

    `ram_gb` is both the scheduler reservation and the address-space ceiling, so the step cannot
    grow past what it reserved. Lowering it lets the step start sooner on a full machine at the
    cost of failing outright on a chain that genuinely needs more; the failure is recorded and
    retried without the UniProt pairing search, which is the memory-hungry part.
    """
    if CS.chain_record(gene) is not None:
        return True
    name = CS.chain_name(gene)
    inp = os.path.join(directory, "inputs", f"{name}.json")
    os.makedirs(os.path.dirname(inp), exist_ok=True)
    with open(inp, "w") as fh:
        json.dump(CS.chain_input(gene, ents.at[gene, "sequence"]), fh)
    cap_kb = ram_gb * 1024 * 1024
    base = (f"{PY} {RUN_AF3} --json_path={inp} --db_dir={AF3}/public_databases"
            f" --model_dir={AF3}/models --output_dir={AF3}/af_output --force_output_dir=true"
            f" --norun_inference --jackhmmer_n_cpu={MSA_THREADS} --nhmmer_n_cpu={MSA_THREADS}")
    for attempt, extra in enumerate(("", f" --uniprot_cluster_annot_database_path={DUMMY_UNIPROT}")):
        t0 = time.time()
        rc = sched_run(f"parascape:cofold:msa:{name}", MSA_THREADS, ram_gb, 0, "P3", "parascape",
                       ["bash", "-c", f"ulimit -v {cap_kb}; exec {base}{extra}"],
                       os.path.join(directory, "logs", f"{name}.msa.log"))
        dt = time.time() - t0
        ok = CS.chain_record(gene) is not None
        record(directory, {"stage": "msa", "chain": name, "gene": gene,
                           "length": int(ents.at[gene, "length"]), "seconds": round(dt, 1),
                           "rc": rc if ok else (rc or 1), "paired_msa": "dummy" if extra else "uniprot"})
        if ok:
            log(f"[MSA] {name} {dt / 60:.1f} min ({'dummy' if extra else 'uniprot'} pairing)", directory)
            return True
        log(f"[MSA-FAIL] {name} rc={rc} after {dt / 60:.1f} min"
            + (" (retrying without the uniprot pairing search)" if attempt == 0 else ""), directory)
    return False


def fold_pair(row: dict, ents: pd.DataFrame, directory: str, seeds: int,
              msa_ram_gb: int = MSA_RAM_GB) -> str:
    """Fold one pair from the two entities' finished MSA records. Already on disk means done."""
    job = row["job"]
    if CS.model_path(job):
        return "done"
    recs = {}
    for g in (row["entity_a"], row["entity_b"]):
        if not ensure_msa(g, ents, directory, msa_ram_gb):
            return "msa_failed"
        recs[g] = CS.chain_record(g)
    pj = os.path.join(directory, "inputs", f"{job}.json")
    os.makedirs(os.path.dirname(pj), exist_ok=True)
    with open(pj, "w") as fh:
        json.dump(CS.pair_input(job, recs[row["entity_a"]], recs[row["entity_b"]], seeds=seeds), fh)
    tok = int(row["tokens"])
    ram = 10 if tok <= 500 else (16 if tok <= 1500 else 24)
    vram = 6 if tok <= 500 else (12 if tok <= 1500 else 20)
    t0 = time.time()
    rc = sched_run(f"parascape:cofold:fold:{job}", 2, ram, vram, "P2", "parascape",
                   [PY, RUN_AF3, f"--json_path={pj}", f"--model_dir={AF3}/models",
                    f"--db_dir={AF3}/public_databases", f"--output_dir={AF3}/af_output",
                    "--force_output_dir=true", "--norun_data_pipeline", "--buckets=256",
                    "--flash_attention_implementation=xla"],
                   os.path.join(directory, "logs", f"{job}.fold.log"))
    dt = time.time() - t0
    ok = CS.model_path(job) is not None
    record(directory, {"stage": "fold", "job": job, "tokens": tok, "role": row["role"],
                       "seconds": round(dt, 1), "rc": rc if ok else (rc or 1),
                       "ram_gb": ram, "vram_gb": vram})
    log(f"[{'FOLD' if ok else 'FOLD-FAIL'}] {job} {tok} tokens {dt / 60:.1f} min rc={rc}", directory)
    return "done" if ok else "fold_failed"


def cmd_run(a) -> None:
    os.makedirs(os.path.join(a.out, "logs"), exist_ok=True)
    Q = pd.read_csv(os.path.join(a.out, f"queue_{a.queue}.csv"))
    _, _, S = load_inputs(a.placements, a.members, a.sequences, a.topology, a.targeting)
    todo = CS.pending(Q)
    log(f"=== run {a.queue}: {len(Q)} pairs, {len(Q) - len(todo)} already on disk, {len(todo)} to do "
        f"(max {a.max_jobs or 'all'} this pass)", a.out)
    if a.msa_only:
        chains = [g for g in CS.chains_needed(todo) if CS.chain_record(g) is None]
        log(f"MSA only: {len(chains)} chains without a record", a.out)
        for i, g in enumerate(chains, 1):
            ensure_msa(g, S, a.out, a.msa_ram)
            if a.max_jobs and i >= a.max_jobs:
                break
        CS.done_marker(a.out, f"msa_pass_{time.strftime('%Y%m%d_%H%M%S')}", {"chains": len(chains)})
        return
    n = 0
    for row in todo.to_dict("records"):
        if CS.model_path(row["job"]):
            continue
        fold_pair(row, S, a.out, a.seeds, a.msa_ram)
        n += 1
        left = CS.pending(Q)
        CS.write_table(pd.DataFrame([{"pairs": len(Q), "done": len(Q) - len(left), "pending": len(left)}]),
                       os.path.join(a.out, f"progress_{a.queue}.csv"))
        if a.max_jobs and n >= a.max_jobs:
            log(f"reached the pass limit of {a.max_jobs}", a.out)
            break
    left = CS.pending(Q)
    log(f"=== stop {a.queue}: {len(Q) - len(left)}/{len(Q)} complete", a.out)
    CS.done_marker(a.out, f"run_{a.queue}_{time.strftime('%Y%m%d_%H%M%S')}",
                   {"pairs": len(Q), "done": int(len(Q) - len(left))})


# ------------------------------------------------------------------------------------------ score
def cmd_score(a) -> None:
    Q = pd.read_csv(os.path.join(a.out, f"queue_{a.queue}.csv"))
    sc = CS.score_queue(Q)
    if not len(sc):
        log(f"no finished pairs to score in queue_{a.queue}.csv", a.out)
        return
    V = CS.verdict(sc)
    CS.write_table(V.sort_values(["role", CS.PRIMARY_SCORE], ascending=[True, False]),
                   os.path.join(a.out, f"scores_{a.queue}.csv"))
    CS.write_table(CS.summary(sc), os.path.join(a.out, f"summary_{a.queue}.csv"))
    CS.write_table(CS.empirical_fdr(sc), os.path.join(a.out, f"fdr_{a.queue}.csv"))
    # the same rate in the format of the paper's single FDR table, one row per decoy arm
    CS.write_table(CS.audit_row(sc), os.path.join(a.out, f"fdr_audit_rows_{a.queue}.csv"))
    # the sensitivity check comes first in the report, so it is logged first: a screen that finds
    # nothing cannot be read until the solved contacts say the screen can find anything
    pos = CS.verdict(sc)[CS.verdict(sc)["role"] == "positive"]
    if len(pos):
        CS.write_table(pos[["job", "note", "complex", CS.PRIMARY_SCORE, "pdockq", "iptm", "ptm",
                            "interface_pae", "n_contacts", "interface_plddt", "lis",
                            "verdict_cofold"]].sort_values(CS.PRIMARY_SCORE, ascending=False),
                       os.path.join(a.out, f"positive_controls_{a.queue}.csv"))
    # the predicted pairs against each decoy arm separately: the wrong-complex arm asks whether
    # the atlas put the protein in the RIGHT complex, not merely somewhere in the chain
    arms = CS.summary(sc)
    CS.write_table(arms, os.path.join(a.out, f"by_arm_{a.queue}.csv"))
    # the genes whose placement contradicts their ToxoDB annotation, one row each: docking argues
    # they are members despite the annotation, not docking argues they are neighbours of the chain
    conf = CS.verdict(sc)
    conf = conf[(conf["role"] == "predicted") & (conf.get("verdict") == "likely wrong")]
    if len(conf):
        CS.write_table(conf[["job", "gene_a", "gene_b", "complex", "placement_confidence",
                             "placement_margin", CS.PRIMARY_SCORE, "pdockq", "iptm",
                             "interface_pae", "n_contacts", "interface_plddt", "verdict_cofold"]]
                       .sort_values(CS.PRIMARY_SCORE, ascending=False),
                       os.path.join(a.out, f"conflicting_genes_{a.queue}.csv"))
    sens = CS.sensitivity(sc)
    thr = pd.DataFrame([{"name": k, "cutoff": v[0], "source": v[1]} for k, v in CS.THRESHOLDS.items()])
    CS.write_table(thr, os.path.join(a.out, "thresholds.csv"))
    msa_min, fold_min = measured_rates(a.out, a.msa_minutes, a.fold_minutes)
    full = pd.read_csv(os.path.join(a.out, "queue_full.csv"))
    CS.write_table(CS.cost_estimate(full, msa_min, fold_min,
                                    chains_done=sum(CS.chain_record(g) is not None
                                                    for g in CS.chains_needed(full)),
                                    pairs_done=int(len(full) - len(CS.pending(full)))),
                   os.path.join(a.out, "cost_full.csv"))
    log(f"scored {len(sc)}/{len(Q)} pairs. POSITIVE CONTROLS FIRST: recovered "
        f"{sens['recovered']}/{sens['positives']} of the solved contacts. Measured "
        f"{msa_min:.1f} min/MSA, {fold_min:.2f} min per 1,000 tokens", a.out)
    log("  per arm:\n  " + arms.to_string(index=False).replace("\n", "\n  "), a.out)
    if len(conf):
        log("  conflicting genes:\n  "
            + conf[["gene_a", "complex", CS.PRIMARY_SCORE, "iptm", "interface_pae",
                    "verdict_cofold"]].to_string(index=False).replace("\n", "\n  "), a.out)
    log("  FDR for the paper table:\n  "
        + CS.audit_row(sc)[["result", "errors", "cases", "fdr", "fdr_hi", "status"]]
        .to_string(index=False).replace("\n", "\n  "), a.out)
    CS.done_marker(a.out, f"score_{a.queue}", {"scored": int(len(sc)), **sens,
                                               "msa_minutes": msa_min, "fold_minutes_per_1k": fold_min})


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", default=OUT_DIR)
    p.add_argument("--placements", default=PLACEMENTS)
    p.add_argument("--members", default=MEMBERS)
    p.add_argument("--sequences", default=SEQUENCES)
    p.add_argument("--topology", default=TOPOLOGY)
    p.add_argument("--targeting", default=TARGETING,
                   help="TargetP 2.0 non-plant summary; without it no presequence is removed and "
                        "every entity records that, rather than a guessed cleavage site")
    # defaults measured on this machine by the earlier AlphaFold work: 2,928 MSA searches,
    # median 381 s per chain, and 15,960 folds, median 4.66 min per 1,000 residues (p90 6.13).
    # Those MSAs ran without the UniProt pairing search, so the MSA figure is a floor.
    p.add_argument("--msa-minutes", type=float, default=6.4,
                   help="minutes per chain MSA, until this screen has measured its own")
    p.add_argument("--fold-minutes", type=float, default=4.7,
                   help="minutes per 1,000 tokens of folding, until this screen has measured its own")
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--decoys", type=int, default=1)
    b.add_argument("--wrong", type=int, default=1)
    b.add_argument("--pilot-new", type=int, default=10)
    b.add_argument("--seed", type=int, default=0)
    b.set_defaults(func=cmd_build)
    r = sub.add_parser("run")
    r.add_argument("--queue", default="pilot", choices=["pilot", "full"])
    r.add_argument("--max-jobs", type=int, default=0)
    r.add_argument("--seeds", type=int, default=1)
    r.add_argument("--msa-only", action="store_true")
    r.add_argument("--msa-ram", type=int, default=MSA_RAM_GB,
                   help="GiB for the MSA step: the scheduler reservation and the ulimit ceiling at once")
    r.set_defaults(func=cmd_run)
    s = sub.add_parser("score")
    s.add_argument("--queue", default="pilot", choices=["pilot", "full"])
    s.set_defaults(func=cmd_score)
    a = p.parse_args(argv)
    if not shutil.which(SCHED) and not os.path.exists(SCHED):
        raise SystemExit(f"the machine scheduler is missing at {SCHED}; refusing to run unscheduled")
    a.func(a)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
