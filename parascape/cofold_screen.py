"""Co-folding screen: does a predicted complex member actually dock into its complex?

Einar, 2026-12-03: "if proteins are predicted to form a complex, we should do an AlphaFold screen
to fold them together". The pathway atlas (`pathway_atlas.place_in_cascade`) puts added electron
transport chain members into a specific complex from how they sit in the integrated embedding.
That is a statement about neighbourhood, not about contact. Folding the added protein together
with a core subunit of the complex it was placed into asks the physical question directly.

Three things decide whether the answer means anything, and all three are built in here.

1. A null. AlphaFold returns confident-looking interfaces for pairs that do not interact, so a
   screen of predicted pairs alone cannot be read. Every predicted pair gets matched decoy pairs
   that hold the added protein fixed and swap the partner:
     * `decoy-compartment`: a known member of a cytosolic or apicoplast pathway (glycolysis,
       FASII, MEP), matched to the real partner on length and on mean AlphaFold pLDDT, which is
       the disorder proxy available for every gene here. The added protein, its length and its
       disorder are identical by construction, so a difference is attributable to the partner.
     * `decoy-wrong-complex`: a core subunit of a *different* respiratory complex. Same
       compartment, same kind of protein, wrong partner — the hardest null, and the one that
       says whether a score reflects the specific complex or only "mitochondrial membrane".

2. Positive controls. Pairs of known members whose contact is solved in the bovine, yeast or
   plant structures of the same complex (F1 alpha-gamma, F1 alpha-OSCP, cytochrome b-Rieske,
   QCR1-QCR2, COX2-COX3, cytochrome c-cytochrome c1). They must score high; the fraction that
   does is the screen's sensitivity, and without it a screen that finds nothing cannot be
   distinguished from a screen that cannot find anything.

3. Published thresholds, not invented ones. `THRESHOLDS` carries each cutoff with its source.

Scores are the reference-free interface estimators, because no experimental structure of these
Toxoplasma complexes exists to compute DockQ against:
  ipTM, pTM, ranking score   AlphaFold 3 output. ipTM >= 0.8 confident, < 0.6 likely wrong
                             (Evans et al. 2021, AlphaFold-Multimer; carried into AF3).
  pDockQ                     Bryant, Pozzati & Elofsson, Nat Commun 2022.
  pDockQ2                    Zhu, Shenoy, Kundrotas & Elofsson, Bioinformatics 2023.
  LIS / LIA                  Kim et al. 2024, local interaction score and area.
  interface PAE              minimum inter-chain PAE; < 15 A is the screen cutoff used by the
                             large AlphaFold interaction screens (Humphreys et al. 2021).
Formulas are restated in `score_model` with their constants, so a reader need not trust a
single fitted curve; the raw quantities (contacts, interface pLDDT, inter-chain PAE) are kept.

The false discovery rate is empirical, from the decoy distribution: at a cutoff, the decoys say
what fraction of non-partners pass, and that rate applied to the predicted pairs is the expected
number of false positives (`empirical_fdr`). It is conservative: pi0 is held at 1, so every
predicted pair is assumed to be a non-partner until the data say otherwise.

The screen is a queue of pairs on disk. A pair is finished when its model exists, so the state
is the output folder and a run resumes by looking at it (`pending`). Per-chain MSAs are computed
once and reused by every pair that chain appears in, which is what makes the screen affordable:
the MSA search costs the same for a 100-residue subunit as for a 600-residue one, and a screen of
N pairs over C chains pays C searches, not 2N.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os

import numpy as np
import pandas as pd

#: AlphaFold 3 output root on this machine; a pair is named by `job_name` and lands in a folder of that name
AF3_OUTPUT = "/media/carruthers/mnt1/af3/af_output"

#: score cutoffs, each with the publication it comes from. Nothing here is fitted on this screen.
THRESHOLDS = {
    "iptm_confident": (0.80, "Evans et al. 2021 (AlphaFold-Multimer): ipTM >= 0.8 is a confident interface"),
    "iptm_unreliable": (0.60, "Evans et al. 2021: ipTM < 0.6 is likely an incorrect interface"),
    "pdockq_acceptable": (0.23, "Bryant et al. 2022: above 0.23 a model is more likely acceptable than not"),
    "pdockq_correct": (0.50, "Bryant et al. 2022: above 0.5 the interface is usually correct"),
    "pdockq2_acceptable": (0.23, "Zhu et al. 2023: pDockQ2 is scaled to DockQ, so the DockQ acceptable line holds"),
    "interface_pae_max": (15.0, "Humphreys et al. 2021: minimum inter-chain PAE below 15 A in their proteome screen"),
    "lis_interacting": (0.073, "Kim et al. 2024: LIS >= 0.073 separated interacting from non-interacting pairs"),
}
#: the primary call, used for the table verdict and the FDR unless another is asked for
PRIMARY_SCORE = "pdockq2"

#: core subunits that stand for each complex, and the added members are folded against them.
#: Chosen as the catalytic or structural core of the complex, the part whose contacts are solved
#: in the bovine/yeast/plant structures, so a docking failure is informative.
COMPLEX_ANCHORS = {
    "ATP synthase": ["TGME49_204400"],   # F1 alpha, 577 aa
    "complex III": ["TGME49_330000"],    # cytochrome b, 368 aa
    "complex IV": ["TGME49_226590"],     # cytochrome c oxidase subunit 2A, 299 aa
    "cytochrome c": ["TGME49_219750"],   # cytochrome c, 115 aa, mean pLDDT 95
}
#: known-member pairs whose contact is solved in a homologous structure of the same complex
POSITIVE_CONTROLS = [
    ("TGME49_204400", "TGME49_231910", "ATP synthase", "F1 alpha-gamma: the central stalk sits in the alpha3beta3 ring"),
    ("TGME49_204400", "TGME49_284540", "ATP synthase", "F1 alpha-OSCP: OSCP caps the N-terminal crown of alpha"),
    ("TGME49_330000", "TGME49_320220", "complex III", "cytochrome b-Rieske: the two halves of the Qo site"),
    ("TGME49_236210", "TGME49_202680", "complex III", "QCR1-QCR2: the core subunit pair of the bc1 matrix domain"),
    ("TGME49_226590", "TGME49_323400", "complex IV", "COX2-COX3: adjacent mitochondrially encoded core subunits"),
    ("TGME49_219750", "TGME49_246540", "cytochrome c", "cytochrome c-cytochrome c1: the solved electron transfer pair"),
]
#: pathways whose members sit outside the mitochondrion, used as the compartment-matched decoy pool
NON_MITOCHONDRIAL_PATHWAYS = ("glycolysis", "apicoplast FASII", "apicoplast MEP")

ROLES = ("predicted", "positive", "decoy-compartment", "decoy-wrong-complex")


# ============================================================================================ pairs
def mean_plddt(value) -> float:
    """Mean pLDDT of a stored per-residue list, or NaN. The disorder proxy for every gene here."""
    if value is None or isinstance(value, float):
        return float("nan")
    a = np.asarray(value, dtype=float)
    return float(a.mean()) if a.size else float("nan")


def sequence_table(frame: pd.DataFrame) -> pd.DataFrame:
    """gene_id -> sequence, length and mean pLDDT, one row per gene, genes without a sequence dropped."""
    S = frame.drop_duplicates("gene_id").set_index("gene_id")
    out = pd.DataFrame({"sequence": S["sequence"], "length": S["length"].astype("float64")})
    out["plddt"] = [mean_plddt(v) for v in S["plddt"]] if "plddt" in S else float("nan")
    return out[out["sequence"].notna() & (out["sequence"].str.len() > 0)]


def chain_name(gene_id: str) -> str:
    """The AF3 job name of one chain's MSA record."""
    return f"cf_{gene_id}"


def job_name(a: str, b: str) -> str:
    """The AF3 job name of a pair, order-independent so a pair is never folded twice."""
    x, y = sorted((a, b))
    return f"cf_{x}__{y}"


def _row(a, b, role, complex_name, note, seqs):
    return {"job": job_name(a, b), "gene_a": a, "gene_b": b, "role": role, "complex": complex_name,
            "note": note, "len_a": int(seqs.at[a, "length"]), "len_b": int(seqs.at[b, "length"]),
            "tokens": int(seqs.at[a, "length"] + seqs.at[b, "length"]),
            "plddt_a": round(float(seqs.at[a, "plddt"]), 1), "plddt_b": round(float(seqs.at[b, "plddt"]), 1)}


def predicted_pairs(placements: pd.DataFrame, seqs: pd.DataFrame,
                    anchors: dict | None = None) -> pd.DataFrame:
    """One pair per placed added member against each anchor of the complex it was placed into.

    `placements` is `place_in_cascade` output joined to its verdict: gene_id, part, confidence,
    margin, verdict. A row with no part was not placed and is skipped, because there is nothing
    to fold it against.
    """
    anchors = anchors or COMPLEX_ANCHORS
    rows = []
    for r in placements.to_dict("records"):
        g, part = r["gene_id"], (r.get("part") or "")
        if not part or part not in anchors or g not in seqs.index:
            continue
        for anchor in anchors[part]:
            if anchor not in seqs.index or anchor == g:
                continue
            rows.append(_row(g, anchor, "predicted", part,
                             f"{r.get('verdict', '')} placement, confidence {r.get('confidence', float('nan'))}",
                             seqs) | {"verdict": r.get("verdict", ""),
                                      "placement_confidence": r.get("confidence", float("nan")),
                                      "placement_margin": r.get("margin", float("nan"))})
    return pd.DataFrame(rows)


def positive_pairs(seqs: pd.DataFrame, controls=POSITIVE_CONTROLS) -> pd.DataFrame:
    """The solved known-member contacts, for the pairs whose sequences are available."""
    rows = [_row(a, b, "positive", part, note, seqs) for a, b, part, note in controls
            if a in seqs.index and b in seqs.index]
    return pd.DataFrame(rows)


def decoy_pool(members: pd.DataFrame, seqs: pd.DataFrame,
               pathways=NON_MITOCHONDRIAL_PATHWAYS) -> pd.DataFrame:
    """Known members of the non-mitochondrial pathways, with length and pLDDT, as decoy partners."""
    pool = members[members["pathway"].isin(pathways) & (members["status"] == "known")]
    ids = [g for g in pd.unique(pool["gene_id"]) if g in seqs.index]
    return seqs.loc[ids]


def compartment_decoys(predicted: pd.DataFrame, pool: pd.DataFrame, seqs: pd.DataFrame,
                       per_pair: int = 1, length_tol: float = 0.35, plddt_tol: float = 20.0,
                       seed: int = 0) -> pd.DataFrame:
    """For each predicted pair, the same added member against a length- and disorder-matched
    protein from another compartment.

    Matching is on the partner: within `length_tol` of the anchor's length and `plddt_tol` of its
    mean pLDDT. When no pool protein matches, the nearest in length is taken and the row says so,
    rather than dropping the decoy and leaving a predicted pair with no null.
    """
    rng = np.random.default_rng(seed)
    rows, used = [], set()
    for r in predicted.to_dict("records"):
        added, anchor = r["gene_a"], r["gene_b"]
        if added in COMPLEX_ANCHORS.get(r["complex"], ()):  # keep the added member as chain A
            added, anchor = anchor, added
        L, P = seqs.at[anchor, "length"], seqs.at[anchor, "plddt"]
        d = pool.assign(dl=(pool["length"] - L).abs() / max(L, 1.0),
                        dp=(pool["plddt"] - P).abs())
        fit = d[(d["dl"] <= length_tol) & (d["dp"] <= plddt_tol)]
        exact = len(fit) > 0
        if not exact:
            fit = d.nsmallest(max(per_pair * 3, 3), "dl")
        choice = [g for g in fit.index if g != added]
        if not choice:
            continue
        order = rng.permutation(len(choice))
        taken = 0
        for i in order:
            partner = choice[int(i)]
            name = job_name(added, partner)
            if name in used:
                continue
            used.add(name)
            rows.append(_row(added, partner, "decoy-compartment", r["complex"],
                             ("length- and pLDDT-matched" if exact else "nearest-length only, no exact match")
                             + f" non-mitochondrial stand-in for {anchor}", seqs)
                        | {"matched_to": anchor, "matched_exactly": exact})
            taken += 1
            if taken >= per_pair:
                break
    return pd.DataFrame(rows)


def wrong_complex_decoys(predicted: pd.DataFrame, seqs: pd.DataFrame,
                         anchors: dict | None = None, per_pair: int = 1, seed: int = 0) -> pd.DataFrame:
    """Each added member against an anchor of a complex it was NOT placed into: same compartment,
    same kind of subunit, wrong partner."""
    anchors = anchors or COMPLEX_ANCHORS
    rng = np.random.default_rng(seed)
    rows, used = [], set()
    for r in predicted.to_dict("records"):
        added = r["gene_a"] if r["gene_a"] not in anchors.get(r["complex"], ()) else r["gene_b"]
        other = [a for part, aa in anchors.items() if part != r["complex"] for a in aa
                 if a in seqs.index and a != added]
        if not other:
            continue
        for i in rng.permutation(len(other))[:max(per_pair * 2, 1)]:
            partner = other[int(i)]
            name = job_name(added, partner)
            if name in used:
                continue
            used.add(name)
            rows.append(_row(added, partner, "decoy-wrong-complex", r["complex"],
                             f"anchor of another respiratory complex, not the one {added} was placed into", seqs))
            if sum(1 for x in rows if x["gene_a"] == added or x["gene_b"] == added) >= per_pair:
                break
    return pd.DataFrame(rows)


def build_queue(placements: pd.DataFrame, members: pd.DataFrame, seqs: pd.DataFrame,
                decoys_per_pair: int = 1, wrong_per_pair: int = 1, seed: int = 0) -> pd.DataFrame:
    """The whole screen as one table: predicted pairs, positive controls and both decoy classes.

    Duplicate jobs are dropped keeping the first role in `ROLES` order, so a pair that is both a
    predicted pair and a decoy counts as predicted and is never folded twice.
    """
    pred = predicted_pairs(placements, seqs)
    pos = positive_pairs(seqs)
    pool = decoy_pool(members, seqs)
    dec = compartment_decoys(pred, pool, seqs, per_pair=decoys_per_pair, seed=seed) if len(pred) else pd.DataFrame()
    wrong = wrong_complex_decoys(pred, seqs, per_pair=wrong_per_pair, seed=seed) if len(pred) else pd.DataFrame()
    Q = pd.concat([f for f in (pred, pos, dec, wrong) if len(f)], ignore_index=True)
    Q["role"] = pd.Categorical(Q["role"], categories=ROLES, ordered=True)
    Q = Q.sort_values(["role", "tokens"]).drop_duplicates("job", keep="first").reset_index(drop=True)
    Q["role"] = Q["role"].astype(str)
    return Q


# ============================================================================================ jobs on disk
def chain_input(gene_id: str, sequence: str) -> dict:
    """An AF3 input for one chain, whose only purpose is to produce that chain's MSA record."""
    return {"dialect": "alphafold3", "version": 2, "name": chain_name(gene_id), "modelSeeds": [1],
            "sequences": [{"protein": {"id": "A", "sequence": sequence}}]}


def pair_input(job: str, a_record: dict, b_record: dict, seeds: int = 1) -> dict:
    """An AF3 input for a pair, carrying the two chains' finished MSA records so the fold needs no search."""
    a, b = dict(a_record), dict(b_record)
    a["id"], b["id"] = "A", "B"
    for rec in (a, b):
        if "unpairedMsa" not in rec:
            raise ValueError(f"{job}: chain record has no MSA; run the data pipeline for it first")
    return {"dialect": "alphafold3", "version": 2, "name": job,
            "modelSeeds": list(range(1, seeds + 1)), "sequences": [{"protein": a}, {"protein": b}]}


def chain_record(gene_id: str, output_root: str = AF3_OUTPUT) -> dict | None:
    """The finished MSA record of a chain, or None when its data pipeline has not run."""
    n = chain_name(gene_id)
    p = os.path.join(output_root, n, f"{n}_data.json")
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)["sequences"][0]["protein"]


def model_path(job: str, output_root: str = AF3_OUTPUT) -> str | None:
    """The finished model of a pair, or None. Its presence is what 'done' means."""
    p = os.path.join(output_root, job, f"{job}_model.cif")
    return p if os.path.exists(p) else None


def chains_needed(queue: pd.DataFrame) -> list:
    """Every gene the queue folds, once, longest first: the MSA cost is per chain, not per pair."""
    seen, order = {}, []
    for r in queue.to_dict("records"):
        for g, L in ((r["gene_a"], r["len_a"]), (r["gene_b"], r["len_b"])):
            if g not in seen:
                seen[g] = L
                order.append(g)
    return sorted(order, key=lambda g: -seen[g])


def pending(queue: pd.DataFrame, output_root: str = AF3_OUTPUT) -> pd.DataFrame:
    """The queue rows whose model is not on disk yet. This is the whole resume mechanism."""
    done = [model_path(j, output_root) is not None for j in queue["job"]]
    return queue[~np.asarray(done)]


def write_queue(queue: pd.DataFrame, path: str) -> str:
    """Write the queue atomically; the runner re-reads it on every restart."""
    tmp = path + ".tmp"
    queue.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def done_marker(directory: str, name: str, payload: dict) -> str:
    """Write a DONE marker so a later run can see a step finished without redoing it."""
    os.makedirs(directory, exist_ok=True)
    p = os.path.join(directory, f"{name}.done.json")
    tmp = p + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(payload, fh, indent=1, default=str)
    os.replace(tmp, p)
    return p


def sequence_digest(seqs: pd.DataFrame, genes) -> str:
    """A short digest of the sequences a run used, so a rebuilt queue can be told from an old one."""
    h = hashlib.sha256()
    for g in sorted(genes):
        h.update(g.encode())
        h.update(str(seqs.at[g, "sequence"]).encode())
    return h.hexdigest()[:12]


# ============================================================================================ scoring
def _cif_atoms(path: str):
    """Heavy-atom coordinates, per-atom pLDDT (the B factor column) and chain label of a model."""
    cols, started = [], False
    ch, xyz, plddt, res = [], [], [], []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("_atom_site."):
                cols.append(ln.strip().split(".")[1])
                started = True
                continue
            if started and ln.startswith(("ATOM", "HETATM")):
                f = ln.split()
                if len(f) < len(cols):
                    continue
                d = dict(zip(cols, f))
                if d.get("type_symbol") == "H":
                    continue
                ch.append(d.get("label_asym_id") or d.get("auth_asym_id"))
                xyz.append((float(d["Cartn_x"]), float(d["Cartn_y"]), float(d["Cartn_z"])))
                plddt.append(float(d.get("B_iso_or_equiv", 0)))
                res.append(int(d["label_seq_id"]))
    return np.array(ch), np.array(xyz, dtype=float), np.array(plddt, dtype=float), np.array(res, dtype=int)


def pdockq(if_plddt: float, contacts: int) -> float:
    """Bryant, Pozzati & Elofsson, Nat Commun 2022, with their published constants."""
    if contacts <= 0:
        return 0.0
    x = if_plddt * math.log(contacts)
    return 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018


def pdockq2(if_plddt: float, contact_pae) -> float:
    """Zhu, Shenoy, Kundrotas & Elofsson, Bioinformatics 2023, over the contacting pairs only."""
    v = np.asarray(contact_pae, dtype=float)
    if v.size == 0:
        return 0.0
    x = if_plddt * float(np.mean(1.0 / (1.0 + (v / 10.0) ** 2)))
    return 1.31 / (1 + math.exp(-0.075 * (x - 84.733))) + 0.005


def score_model(job: str, output_root: str = AF3_OUTPUT, contact_angstrom: float = 8.0) -> dict | None:
    """Every interface measure for one finished pair, or None when its output is incomplete.

    Residue centroids stand in for CB atoms, contacts are within `contact_angstrom` (the
    definition pDockQ was fitted on), and a pair with no contact at all is returned with zeros
    rather than omitted, so a failure to dock is visible instead of missing.
    """
    d = os.path.join(output_root, job)
    cif, conf = os.path.join(d, f"{job}_model.cif"), os.path.join(d, f"{job}_confidences.json")
    summ = os.path.join(d, f"{job}_summary_confidences.json")
    if not all(os.path.exists(p) for p in (cif, conf, summ)):
        return None
    with open(summ) as fh:
        s = json.load(fh)
    with open(conf) as fh:
        c = json.load(fh)
    pae = np.asarray(c["pae"], dtype=np.float32)
    tok_ch, tok_res = np.asarray(c["token_chain_ids"]), np.asarray(c["token_res_ids"])
    chains = sorted(set(tok_ch.tolist()))
    if len(chains) != 2:
        return None
    A, B = chains
    ia, ib = np.flatnonzero(tok_ch == A), np.flatnonzero(tok_ch == B)
    block = 0.5 * (pae[np.ix_(ia, ib)] + pae[np.ix_(ib, ia)].T)
    close = block < 12.0
    lia = int(close.sum())
    lis = float(np.mean(1.0 - block[close] / 12.0)) if lia else 0.0
    inter_pae = float(min(s["chain_pair_pae_min"][0][1], s["chain_pair_pae_min"][1][0]))
    base = {"job": job, "iptm": float(s.get("iptm") or 0.0), "ptm": float(s.get("ptm") or 0.0),
            "ranking": float(s.get("ranking_score") or 0.0), "interface_pae": inter_pae,
            "lis": round(lis, 4), "lia": lia, "lia_fraction": round(float(close.mean()), 4),
            "clash": bool(s.get("has_clash"))}

    ach, axyz, aplddt, ares = _cif_atoms(cif)

    def centroids(mask):
        out = {}
        r_, x_, p_ = ares[mask], axyz[mask], aplddt[mask]
        for r in np.unique(r_):
            sel = r_ == r
            out[int(r)] = (x_[sel].mean(0), float(p_[sel].mean()))
        return out

    RA, RB = centroids(ach == A), centroids(ach == B)
    ka, kb = sorted(RA), sorted(RB)
    if not ka or not kb:
        return None
    D = np.linalg.norm(np.array([RA[k][0] for k in ka])[:, None, :]
                       - np.array([RB[k][0] for k in kb])[None, :, :], axis=-1)
    hit = D < contact_angstrom
    contacts = int(hit.sum())
    if contacts == 0:
        return base | {"n_contacts": 0, "interface_plddt": 0.0, "pdockq": 0.0, "pdockq2": 0.0}
    ai, bi = np.nonzero(hit)
    if_plddt = float(np.mean([RA[ka[i]][1] for i in sorted(set(ai.tolist()))]
                             + [RB[kb[j]][1] for j in sorted(set(bi.tolist()))]))
    tokA = {int(tok_res[i]): i for i in ia}
    tokB = {int(tok_res[i]): i for i in ib}
    vals = []
    for i, j in zip(ai.tolist(), bi.tolist()):
        ti, tj = tokA.get(ka[i]), tokB.get(kb[j])
        if ti is not None and tj is not None:
            vals += [pae[ti, tj], pae[tj, ti]]
    return base | {"n_contacts": contacts, "interface_plddt": round(if_plddt, 1),
                   "pdockq": round(pdockq(if_plddt, contacts), 4),
                   "pdockq2": round(pdockq2(if_plddt, vals), 4)}


def score_queue(queue: pd.DataFrame, output_root: str = AF3_OUTPUT) -> pd.DataFrame:
    """Join the queue to the interface scores of the pairs that have finished."""
    rows = [s for s in (score_model(j, output_root) for j in queue["job"]) if s]
    if not rows:
        return queue.iloc[0:0].copy()
    return queue.merge(pd.DataFrame(rows), on="job", how="inner")


# ============================================================================================ calls and FDR
def passes(scored: pd.DataFrame, score: str = PRIMARY_SCORE, cutoff: float | None = None,
           require_pae: bool = True) -> np.ndarray:
    """Which rows pass the published cutoff for `score`, with the interface PAE filter as well.

    The PAE filter is the one the large screens used; a confident-looking score over an interface
    whose inter-chain PAE is tens of angstroms is not a prediction of contact.
    """
    if cutoff is None:
        key = {"pdockq2": "pdockq2_acceptable", "pdockq": "pdockq_acceptable",
               "iptm": "iptm_confident", "lis": "lis_interacting"}[score]
        cutoff = THRESHOLDS[key][0]
    ok = scored[score].to_numpy(dtype=float) >= cutoff
    if require_pae:
        ok &= scored["interface_pae"].to_numpy(dtype=float) <= THRESHOLDS["interface_pae_max"][0]
    return ok


def empirical_fdr(scored: pd.DataFrame, score: str = PRIMARY_SCORE, cutoffs=None,
                  require_pae: bool = True, decoy_roles=("decoy-compartment", "decoy-wrong-complex")) -> pd.DataFrame:
    """False discovery rate of the predicted calls at a range of cutoffs, from the decoy rate.

    At a cutoff t the decoys give the pass rate of a non-partner, p(t). With n predicted pairs,
    the expected number of false positives is n * p(t), so FDR(t) = n * p(t) / (calls at t). pi0,
    the share of predicted pairs that are really non-partners, is held at 1, which makes the
    estimate conservative: a true FDR can only be lower. The q value is the running minimum of
    the FDR at this cutoff and every stricter one, so it never rises as the cutoff tightens.
    """
    pred = scored[scored["role"] == "predicted"]
    dec = scored[scored["role"].isin(decoy_roles)]
    if cutoffs is None:
        v = np.sort(pd.unique(np.r_[pred[score].to_numpy(float), dec[score].to_numpy(float)]))
        cutoffs = v if v.size else np.array([0.0])
    rows = []
    for t in np.asarray(cutoffs, dtype=float):
        n_pred = int(passes(pred, score, t, require_pae).sum()) if len(pred) else 0
        n_dec = int(passes(dec, score, t, require_pae).sum()) if len(dec) else 0
        rate = (n_dec / len(dec)) if len(dec) else float("nan")
        expected = rate * len(pred)
        rows.append({"cutoff": float(t), "calls": n_pred, "decoys_passing": n_dec,
                     "decoy_rate": rate, "expected_false": expected,
                     "fdr": (expected / n_pred) if n_pred else float("nan")})
    T = pd.DataFrame(rows).sort_values("cutoff", ascending=False).reset_index(drop=True)
    T["q"] = T["fdr"].cummin()
    return T.sort_values("cutoff").reset_index(drop=True)


def sensitivity(scored: pd.DataFrame, score: str = PRIMARY_SCORE, cutoff: float | None = None,
                require_pae: bool = True) -> dict:
    """What fraction of the positive controls the screen recovers at a cutoff. Without this a
    screen that finds nothing cannot be told from a screen that cannot find anything."""
    pos = scored[scored["role"] == "positive"]
    if not len(pos):
        return {"positives": 0, "recovered": 0, "recovery": float("nan")}
    ok = passes(pos, score, cutoff, require_pae)
    return {"positives": int(len(pos)), "recovered": int(ok.sum()), "recovery": float(ok.mean())}


def verdict(scored: pd.DataFrame, score: str = PRIMARY_SCORE, require_pae: bool = True) -> pd.DataFrame:
    """Per pair: docks / ambiguous / does not dock, against the published cutoffs.

    "docks" clears the acceptable line and the interface PAE filter; "does not dock" is below the
    acceptable line; in between, and for a pair that clears the score but not the PAE filter, the
    answer is ambiguous and is reported as such rather than rounded to a positive.
    """
    T = scored.copy()
    acc = THRESHOLDS["pdockq2_acceptable" if score == "pdockq2" else
                     ("pdockq_acceptable" if score == "pdockq" else "iptm_confident")][0]
    unreliable = THRESHOLDS["iptm_unreliable"][0]
    v, s = [], T[score].to_numpy(float)
    pae_ok = T["interface_pae"].to_numpy(float) <= THRESHOLDS["interface_pae_max"][0]
    iptm = T["iptm"].to_numpy(float)
    for i in range(len(T)):
        if s[i] >= acc and pae_ok[i] and iptm[i] >= unreliable:
            v.append("docks")
        elif s[i] >= acc or (iptm[i] >= unreliable and pae_ok[i]):
            v.append("ambiguous")
        else:
            v.append("does not dock")
    T["verdict_cofold"] = v
    return T


def summary(scored: pd.DataFrame, score: str = PRIMARY_SCORE) -> pd.DataFrame:
    """Per role: how many pairs, how many pass, and the score distribution. The predicted rows are
    only interpretable next to the decoy rows in the same table."""
    T = verdict(scored, score)
    rows = []
    for role, g in T.groupby("role", observed=True):
        ok = passes(g, score)
        rows.append({"role": role, "pairs": len(g), "passing": int(ok.sum()),
                     "pass_rate": float(ok.mean()),
                     f"{score}_median": float(g[score].median()),
                     f"{score}_max": float(g[score].max()),
                     "iptm_median": float(g["iptm"].median()),
                     "interface_pae_median": float(g["interface_pae"].median()),
                     "docks": int((g["verdict_cofold"] == "docks").sum())})
    return pd.DataFrame(rows).sort_values("role").reset_index(drop=True)


# ============================================================================================ cost
def cost_estimate(queue: pd.DataFrame, msa_minutes: float, fold_minutes_per_1000_tokens: float,
                  chains_done: int = 0, pairs_done: int = 0) -> pd.DataFrame:
    """What a queue costs, in serial wall-clock hours, from measured per-step times.

    The two stages are counted separately because they cost different things: an MSA search is
    CPU and RAM and is paid once per chain, a fold is GPU and is paid once per pair and grows with
    the token count.
    """
    chains = max(len(chains_needed(queue)) - chains_done, 0)
    pairs = max(len(queue) - pairs_done, 0)
    tok = queue["tokens"].to_numpy(float)
    fold_h = float((tok / 1000.0 * fold_minutes_per_1000_tokens).sum()) / 60.0
    if pairs_done:
        fold_h *= pairs / max(len(queue), 1)
    return pd.DataFrame([
        {"stage": "MSA (CPU)", "units": chains, "unit": "chains", "hours": chains * msa_minutes / 60.0},
        {"stage": "fold (GPU)", "units": pairs, "unit": "pairs", "hours": fold_h},
        {"stage": "total", "units": chains + pairs, "unit": "steps",
         "hours": chains * msa_minutes / 60.0 + fold_h},
    ])


def write_table(frame: pd.DataFrame, path: str) -> str:
    """Write a result table atomically next to the screen's other outputs."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"
    frame.to_csv(tmp, index=False, quoting=csv.QUOTE_MINIMAL)
    os.replace(tmp, path)
    return path
