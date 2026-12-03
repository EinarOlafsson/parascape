"""The seed-set figure, version 6: the neighbourhood around known genes, and what it shares with them.

Einar rejected version 5 ("your heatmaps are way too big ... I have no idea what this figure is
trying to show"). What the figure is for, in his words: *we are finding specific genes, then asking
what are they surrounded by, and of that network what could be functionally similar to those genes*.

So each panel is one question: the network region around its seeds, and beside it the traits the
neighbours share with the seeds -- the traits that matter for THAT question. The validation panels
(seed recovery, shuffled seeds, cumulative curves) move to the supplement; this figure is about the
biology, not about the method.

Stages (each writes its files and is skipped when they exist):

    compute   per question: the network (nodes, edges), the annotation verdict of every candidate
              against ToxoDB, and the shared-trait matrix, including the local structural regions
              from `seed_sets_local.py`.
    render    the figure and the supplement.

Every number comes from a ParaScape module: `seed_sets`, `seed_set_features`, `inference_findings`.

    python seed_sets_figure_v6.py --stage compute --out DIR --sets DIR --local DIR
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import inference_findings as IF  # noqa: E402
from parascape import seed_set_features as SF  # noqa: E402
from parascape import seed_sets as SS  # noqa: E402
from parascape.paths import data_dir  # noqa: E402

from seed_sets_run import CLUSTER, OPTIONS  # noqa: E402

#: short names for the questions, for a tick label (<= 6 characters where it can be)
SHORT = {"chaperone-like": "Chap.", "host-escrt": "ESCRT", "host-nuclear": "H.nucl",
         "myr-dependent": "MYR", "cyst-wall": "Cyst", "gra45-clients": "GRA45",
         "rhoptry-injected": "ROPinj", "rhoptry-retained": "ROPret",
         "apicoplast-no-signal": "Apico.", "host-er-recruitment": "H.ER",
         "autophagy": "Autoph.", "plant-like-vacuole": "PLVAC"}
#: what each question is about, as a label kind and value `inference_findings` already understands,
#: so the five call classes of the clustering figure (new, conflicting, supported, incorrect,
#: validated) are read the same way here.
VERDICT_LABEL = {"chaperone-like": ("compartment", "dense granule"),
                 "host-escrt": ("host-facing", "host-facing"),
                 "host-nuclear": ("host-facing", "host-facing"),
                 "myr-dependent": ("host-facing", "host-facing"),
                 "cyst-wall": ("compartment", "dense granule"),
                 "gra45-clients": ("compartment", "dense granule"),
                 "rhoptry-injected": ("compartment", "rhoptr"),
                 "rhoptry-retained": ("compartment", "rhoptr"),
                 "apicoplast-no-signal": ("compartment", "apicoplast"),
                 "host-er-recruitment": ("host-facing", "host-facing"),
                 # neither of these is a compartment `annotation_verdict` knows, so both are read
                 # as a pathway: the words of the value plus the words specific to the seeds
                 "autophagy": ("pathway", "autophagy"),
                 "plant-like-vacuole": ("pathway", "plant-like vacuole lysosome")}
#: the ParaScape label call that would agree with the question: (label class, predicted value).
#: The values are those the shipped label transfer actually predicts (`label_predictions`).
CALL_LABEL = {"chaperone-like": ("compartment (papers)", "dense granules"),
              "host-escrt": ("host-facing (papers)", "host-facing"),
              "host-nuclear": ("host-facing (papers)", "host-facing"),
              "myr-dependent": ("host-facing (papers)", "host-facing"),
              "cyst-wall": ("compartment (papers)", "cyst wall"),
              "gra45-clients": ("compartment (papers)", "dense granules"),
              "rhoptry-injected": ("compartment (papers)", "rhoptries"),
              "rhoptry-retained": ("compartment (papers)", "rhoptries"),
              "apicoplast-no-signal": ("compartment (papers)", "apicoplast"),
              "host-er-recruitment": ("host-facing (papers)", "host-facing"),
              "autophagy": ("KEGG pathway (copied by orthology)", "Lysosome biogenesis"),
              "plant-like-vacuole": ("compartment (papers)", "endomembrane vesicles")}
#: the questions the main figure shows, in order; the rest are in the supplement
MAIN = ["host-escrt", "chaperone-like", "rhoptry-retained", "cyst-wall"]
#: candidates drawn in the network, and shown in the trait matrix
N_NETWORK, N_TRAITS = 15, 8
#: physical-link edge kinds in the shipped graph
MEASURED = ("xlms", "ip_ms", "pulldown_reprocessed")


def log_to(folder):
    f = open(os.path.join(folder, "figure_v6.log"), "a")

    def log(*a):
        line = " ".join(str(x) for x in a)
        print(line, flush=True)
        f.write(f"{time.strftime('%H:%M:%S')} {line}\n")
        f.flush()
    return log


# ===================================================================================== the annotation
def annotation_tables():
    """The ToxoDB annotation the verdict is read against (the same files as the clustering figure)."""
    d = os.path.join(ROOT, "parascape", "data", "toxodb_annotation")

    def rd(f):
        return pd.read_csv(os.path.join(d, f), sep="\t", dtype=str, quoting=3)
    A = rd("gene_annotation.tsv.gz").drop_duplicates("Gene ID").set_index("Gene ID")
    PR = rd("products.tsv.gz")
    UC = rd("user_comments.tsv.gz")
    GO = rd("go_terms.tsv.gz")
    GO = GO[GO["Is Not"].fillna("") == ""]
    return (A, {g: list(zip(x["Product"], x["Evidence Code"], x["Assigned By"])) for g, x in PR.groupby("Gene ID")},
            {g: list(zip(x["Ontology"], x["GO Term Name"], x["Evidence Code"])) for g, x in GO.groupby("Gene ID")},
            {g: list(zip(x["Headline"], x["PubMed ID(s)"])) for g, x in UC.groupby("Gene ID")})


def verdicts(name, genes, seed_products, tables):
    """`inference_findings.annotation_verdict` for every candidate of one question.

    The words that count as agreement are the ones specific to the seeds' own ToxoDB products
    (`specific_words`), beside the curated compartment and host-facing terms.
    """
    A, pr_by, go_by, uc_by = tables
    kind, value = VERDICT_LABEL[name]
    bg = [p for p in A["Product Description"] if isinstance(p, str)]
    words = list(IF.specific_words(seed_products, bg))
    rows = []
    for g in genes:
        v, basis, source = IF.annotation_verdict(
            kind, value, pr_by.get(g, []), A["Gene Name or Symbol"].get(g), go_by.get(g, []),
            uc_by.get(g, []), None, words)
        rows.append({"gene_id": g, "verdict": v, "verdict_basis": basis, "verdict_source": source,
                     "toxodb_product": A["Product Description"].get(g),
                     "toxodb_name": A["Gene Name or Symbol"].get(g)})
    return pd.DataFrame(rows)


# ========================================================================================= the network
def measured_pairs(ids):
    """Measured physical links (crosslinking MS, IP-MS, reprocessed pull-downs) as gene-id pairs."""
    g = np.load(os.path.join(data_dir(), "graph.npz"), allow_pickle=True)
    gid = np.asarray(g["gene_ids"], object)
    out = []
    for kind in MEASURED:
        if f"{kind}__a" not in g.files:
            continue
        a, b = g[f"{kind}__a"].astype(int), g[f"{kind}__b"].astype(int)
        out.append(pd.DataFrame({"a": gid[a], "b": gid[b], "kind": kind}))
    E = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["a", "b", "kind"])
    keep = set(map(str, ids))
    return E[E["a"].astype(str).isin(keep) & E["b"].astype(str).isin(keep)].reset_index(drop=True)


def network(inputs, genes, measured):
    """Edges for the drawing: each gene to its closest group members in the integrated profile
    (`inference_findings.group_edges`), plus the measured physical links inside the group."""
    E = np.asarray(inputs.views["all information together"], float)
    rows = np.flatnonzero(~np.isnan(E).any(axis=1))
    have = [g for g in genes if g in inputs.where and inputs.where[g] in set(rows.tolist())]
    idx = [inputs.where[g] for g in have]
    pairs = {}
    M = measured[measured["a"].astype(str).isin(have) & measured["b"].astype(str).isin(have)]
    if len(M):
        pairs["measured"] = np.array([[inputs.where[str(a)], inputs.where[str(b)]]
                                      for a, b in zip(M["a"], M["b"])], int)
    out = IF.group_edges(idx, E[rows], rows, k=4, pairs=pairs)
    if not len(out):
        return out
    ids = inputs.ids
    return out.assign(a=ids[out["a"].to_numpy(int)], b=ids[out["b"].to_numpy(int)])


# ==================================================================================== shared traits
def motif_set(sequence, patterns):
    """The named motifs a sequence carries."""
    if not sequence or not patterns:
        return set()
    return {n for n, p in patterns.items() if re.search(p, sequence)}


def traits(name, opt, data, inputs, seeds, cands, local, measured, seed_local=None):
    """One row per trait and gene: how strong the evidence is that the gene shares the trait with
    the seeds, and how many of the seeds it shares it with.

    The seeds themselves are read the same way, each against the OTHER seeds (Einar, 2026-12-03),
    so the matrix carries a column of a gene that is known to belong and the reader can see what a
    true member looks like on every row.

    A trait that cannot be read for a gene (no structural model, no motif list for the question) is
    NaN, which the figure draws as "not tested" and never as a zero.
    """
    nodes = data.nodes
    dom = data.domains
    dom_of = {g: set(dom.loc[dom["gene_id"] == g, "domain"]) for g in list(seeds) + list(cands)} \
        if dom is not None else {}
    patterns = opt.get("motifs")
    mot_of = {g: motif_set(data.sequences.get(g, ""), patterns) for g in list(seeds) + list(cands)}
    neigh = set()
    if data.structure_pairs is not None:
        P = data.structure_pairs[data.structure_pairs["tm"] >= SF.TM_FLOOR]
        neigh = set(zip(P["gene_a"].astype(str), P["gene_b"].astype(str)))
        neigh |= {(b, a) for a, b in neigh}
    link = set(zip(measured["a"].astype(str), measured["b"].astype(str)))
    link |= {(b, a) for a, b in link}
    calls = inputs.label_calls
    if calls is not None and len(calls) and "gene_id" not in calls.columns:
        calls = calls.rename(columns={"gene": "gene_id"})
    label, want = CALL_LABEL[name]
    if calls is not None and len(calls) and "label" in calls.columns:
        calls = calls[calls["label"] == label]
    rows = []
    genes = [(g, "candidate", list(seeds)) for g in cands] + \
            [(g, "seed", [x for x in seeds if x != g]) for g in seeds]

    def sp(g):
        if nodes is None or g not in nodes.index or "has_signal_peptide" not in nodes.columns:
            return np.nan
        v = nodes.loc[g, "has_signal_peptide"]
        return np.nan if pd.isna(v) else float(bool(v))

    for g, role, seeds in genes:
        sp_seeds = int(np.nansum([sp(s) for s in seeds]))
        # --- the plain, measured traits
        rows.append({"gene_id": g, "role": role, "trait": "Signal peptide", "value": sp(g),
                     "seeds": sp_seeds if np.isfinite(sp(g) if sp(g) is not None else np.nan) else 0})
        shared = [s for s in seeds if dom_of.get(g) and (dom_of.get(g) & dom_of.get(s, set()))]
        rows.append({"gene_id": g, "role": role, "trait": "Domain shared with a seed",
                     "value": np.nan if not dom_of.get(g) else float(bool(shared)), "seeds": len(shared)})
        if patterns:
            ms = [s for s in seeds if mot_of.get(g) & mot_of.get(s, set())]
            rows.append({"gene_id": g, "role": role, "trait": "Motif shared with a seed",
                         "value": float(bool(ms)), "seeds": len(ms)})
        else:
            rows.append({"gene_id": g, "role": role, "trait": "Motif shared with a seed", "value": np.nan,
                         "seeds": 0})
        has_model = bool((data.three_di or {}).get(g))
        fs = [s for s in seeds if (g, s) in neigh]
        rows.append({"gene_id": g, "role": role, "trait": "Whole-chain fold match to a seed",
                     "value": float(bool(fs)) if has_model else np.nan, "seeds": len(fs)})
        ls = [s for s in seeds if (g, s) in link]
        rows.append({"gene_id": g, "role": role, "trait": "Measured physical link to a seed",
                     "value": float(bool(ls)), "seeds": len(ls)})
        # --- the local structural regions, from seed_sets_local
        for reading, label in (("3Di local alignment", "Local 3D region shared with a seed"),
                               ("secondary structure local alignment",
                                "Local 2D region shared with a seed")):
            source = (seed_local if role == "seed" else local)
            part = source[(source["candidate"] == g) & (source["reading"] == reading)] \
                if source is not None else pd.DataFrame()
            tested = part[part["q"].notna()] if len(part) else part
            if not len(tested):
                rows.append({"gene_id": g, "role": role, "trait": label, "value": np.nan, "seeds": 0})
            else:
                rows.append({"gene_id": g, "role": role, "trait": label,
                             "value": float(1.0 - tested["q"].min()),
                             "seeds": int((tested["q"] < 0.05).sum())})
        # --- the question's own label call
        v, n = np.nan, 0
        if calls is not None and len(calls):
            c = calls[(calls["gene_id"].astype(str) == g)]
            c = c[c["predicted"].astype(str).str.lower().str.startswith(want.lower())]
            if len(c):
                v, n = float(c[SS.confidence_column(c)].max()), 1
            elif len(calls[calls["gene_id"].astype(str) == g]):
                v, n = 0.0, 0
        rows.append({"gene_id": g, "role": role, "trait": f"ParaScape call: {want}", "value": v,
                     "seeds": n})
    T = pd.DataFrame(rows)
    T["set"] = name
    return T


def label_proposals(inputs, genes, min_confidence: float = 0.5) -> pd.DataFrame:
    """What ParaScape would call each gene, across every label class it carries a call in.

    This is the answer to "what labels might we add": not a candidate list, but the value each
    neighbour would be given and how confident the transfer is about it.
    """
    calls = inputs.label_calls
    if calls is None or not len(calls):
        return pd.DataFrame(columns=["gene_id", "label", "predicted", "confidence", "known"])
    C = calls.rename(columns={"gene": "gene_id"}) if "gene_id" not in calls.columns else calls
    C = C[C["gene_id"].astype(str).isin([str(g) for g in genes])].copy()
    column = SS.confidence_column(C)
    C = C[pd.to_numeric(C[column], errors="coerce") >= min_confidence]
    out = C[["gene_id", "label", "predicted", column] + (["known"] if "known" in C.columns else [])]
    out = out.rename(columns={column: "confidence"})
    return out.sort_values(["gene_id", "confidence"], ascending=[True, False])


# ============================================================================================ compute
def correction(folder, log):
    """The false discovery rate audit's verdicts, read not recomputed (`fdr_audit`, 2026-12-03).

    Correcting across all the families of tests in the paper is what decides whether a candidate
    stands, and six of the ten questions keep none. That is part of the finding, so the figure
    marks it (Einar, 2026-12-03) rather than quietly showing candidates the correction removed.

    :returns: ({(stem, gene): passes}, {stem: candidates kept}, {question: the question stands})
    """
    gene_path = os.path.join(folder, "cross_family_correction.csv.gz")
    q_path = os.path.join(folder, "seed_question_correction.csv")
    paper, kept, question_pass = {}, {}, {}
    if os.path.exists(gene_path):
        G = pd.read_csv(gene_path)
        G = G[G["family"].astype(str).str.startswith("seed-set genes:")]
        G["stem"] = G["family"].str.replace("seed-set genes: ", "", regex=False)
        for stem, part in G.groupby("stem"):
            good = part[part["passes_paper"].astype(bool)]
            kept[stem] = int(len(good))
            for g in good["test"].astype(str):
                paper[(stem, g)] = True
        log("candidates kept after correcting across the paper: "
            + ", ".join(f"{k} {v}" for k, v in sorted(kept.items())))
    if os.path.exists(q_path):
        Q = pd.read_csv(q_path)
        question_pass = dict(zip(Q["test"].astype(str), Q["passes_paper"].astype(bool)))
    return paper, kept, question_pass


def compute(args, log):
    os.makedirs(args.out, exist_ok=True)
    Q = SS.queries()
    inputs = SS.load_inputs(args.cluster_result, log=log)
    data = SF.load_features(log=log)
    tables = annotation_tables()
    measured = measured_pairs(inputs.ids)
    log(f"measured physical links in the universe: {len(measured):,}")
    paper, kept, question_pass = correction(args.fdr, log)
    index = {}
    for name, opt in OPTIONS.items():
        stem = name.replace("-", "_")
        rows = Q[Q["set"] == name]
        seeds = [str(g) for g in rows.loc[rows["role"] == "seed", "gene_id"]]
        cpath = os.path.join(args.sets, f"{stem}_candidates.csv")
        if not os.path.exists(cpath):
            log(f"{name}: no candidates at {cpath}")
            continue
        C = pd.read_csv(cpath)
        cands = [str(g) for g in C["gene_id"]][:N_NETWORK]
        lpath = os.path.join(args.local, f"{stem}_local_pairs.csv")
        local = pd.read_csv(lpath) if os.path.exists(lpath) else None
        if local is None:
            log(f"{name}: no local readings yet at {lpath}")
        spath = os.path.join(args.local, f"{stem}_local_seed_control.csv")
        seed_local = pd.read_csv(spath) if os.path.exists(spath) else None
        # closeness to the seeds, in the ranking's own terms: the mean cosine between the gene
        # and the seeds over the views that measure it (`seed_sets.behaviour`), before it is
        # turned into a percentile. The raw number is the one a reader can name.
        A = pd.read_csv(os.path.join(args.sets, f"{stem}_all_scores.csv"),
                        usecols=["gene_id", "behaviour", "behaviour (raw)", "is_seed"])
        close = {str(g): float(b) for g, b in zip(A["gene_id"], A["behaviour (raw)"])}
        V = verdicts(name, cands, list(data.nodes.reindex(seeds)["product"].dropna()), tables)
        V = V.merge(C[["gene_id", "rank", "score", "q", "product"]].astype({"gene_id": str}),
                    on="gene_id", how="left")
        V["role"] = "candidate"
        V["closeness"] = [close.get(g, np.nan) for g in V["gene_id"].astype(str)]
        V["passes_paper"] = [bool(paper.get((stem, g), False)) for g in V["gene_id"].astype(str)]
        S = pd.DataFrame({"gene_id": seeds, "verdict": "seed", "role": "seed"})
        S = S.merge(rows[["gene_id", "name", "evidence", "source"]].astype({"gene_id": str}),
                    on="gene_id", how="left")
        S["closeness"] = [close.get(g, np.nan) for g in S["gene_id"].astype(str)]
        S["passes_paper"] = True
        N = pd.concat([S, V], ignore_index=True)
        N["set"] = name
        N.to_csv(os.path.join(args.out, f"{stem}_nodes.csv"), index=False)
        E = network(inputs, seeds + cands, measured)
        E.assign(set=name).to_csv(os.path.join(args.out, f"{stem}_edges.csv"), index=False)
        T = traits(name, opt, data, inputs, seeds, cands[:N_TRAITS], local, measured,
                   seed_local=seed_local)
        T["closeness"] = [close.get(g, np.nan) for g in T["gene_id"].astype(str)]
        P = label_proposals(inputs, seeds + cands)
        P.insert(0, "set", name)
        P["role"] = ["seed" if str(g) in set(seeds) else "candidate" for g in P["gene_id"].astype(str)]
        P.to_csv(os.path.join(args.out, f"{stem}_label_proposals.csv"), index=False)
        T.to_csv(os.path.join(args.out, f"{stem}_traits.csv"), index=False)
        index[name] = {"title": opt["title"], "seeds": seeds, "candidates": cands,
                       "edges": int(len(E)), "verdicts": V["verdict"].value_counts().to_dict(),
                       "candidates kept after correcting across the paper": kept.get(stem, 0),
                       "genes scored": int(len(A)),
                       "question passes after correcting across the paper":
                           bool(question_pass.get(name, False))}
        log(f"{name}: {len(seeds)} seeds, {len(cands)} candidates, {len(E)} edges, "
            f"verdicts {index[name]['verdicts']}")
    json.dump(index, open(os.path.join(args.out, "figure_v6_index.json"), "w"), indent=1)
    open(os.path.join(args.out, "compute.DONE"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S\n"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", default="compute", choices=("compute",))
    p.add_argument("--out", required=True)
    p.add_argument("--sets", required=True)
    p.add_argument("--local", required=True)
    p.add_argument("--cluster-result", default=CLUSTER)
    p.add_argument("--fdr", default="/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03",
                   help="the false discovery rate audit, read and never recomputed")
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    log = log_to(args.out)
    compute(args, log)


if __name__ == "__main__":
    main()
