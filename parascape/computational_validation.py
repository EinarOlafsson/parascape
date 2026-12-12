"""Computational validation of the paper calls (ledger 137): no wet-lab test exists, so every check is a
comparison with data the calls were not built from.

Einar, 2026-12-11: "There will be no wetlab validation!" Four checks replace it, each a figure panel:

1. **Forward in time.** Calls frozen in release p1208c500 (snapshot 20261208T141827Z-2778) scored against
   labels that reached ParaScape after the freeze: literature findings read after it (`post_freeze_findings`
   compares the frozen literature tables with the current ones, so a finding counts as new only when the
   frozen release did not hold it) and the *P. falciparum* literature, which entered on 2026-12-10, through
   orthologues. Precision per certainty bin against the same truth shuffled between the tested genes.
2. **Existing resources, gene by gene** (`compare_calls`, `pair_concordance`, `neighbour_vote`): where both
   make a call, how often they agree; which genes only ParaScape calls; and which side later data support
   where they disagree.
3. **Saturation** (`study_units`, `subsample_blocks`, `heldout_auprc`): the same held-out benchmark with a
   share of the studies removed, to ask whether more public data still buys accuracy.
4. **Across species** (`orthology_pairs`, `transfer_places`): calls of one organism carried to the other
   through orthologues and scored against that organism's labels.

One vocabulary of places is used for every source (`places`): hyperLOPIT niches, the literature compartments
of both arms, the StarPath localisations and the coarse *P. falciparum* compartments each map to a set of
organelle groups, and two places agree when their sets meet. A secreted destination counts as its organelle
of origin as well (PV lumen and the vacuole membrane from dense granules, the host cell from rhoptries or
dense granules), the rule of `scripts/literature_affinage/compare_hyperlopit.py` written for both species.
"""
from __future__ import annotations

import re
from functools import lru_cache

import numpy as np
import pandas as pd

#: Certainty bins the precision is reported in (the paper's proposal threshold is 0.7).
BINS = (0.4, 0.6, 0.7, 0.8, 0.9, 1.0001)
#: Shuffles of the truth behind every floor, and the seed that fixes them.
SHUFFLES, SEED = 1000, 0

#: label text (lower case, trailing cluster number dropped) -> organelle groups. Every source's names.
_PLACE = {
    # nucleus
    "nucleus": {"nucleus"}, "nucleus - chromatin": {"nucleus"}, "nucleus - non-chromatin": {"nucleus"},
    "nucleolus": {"nucleus"}, "nucleus - histones": {"nucleus"},
    "nucleo-cytoplasm": {"nucleus", "cytosol"},
    # cytosol and its machines
    "cytosol": {"cytosol"}, "40s ribosome": {"cytosol"}, "60s ribosome": {"cytosol"}, "ribosome": {"cytosol"},
    "ribosomes": {"cytosol"}, "ribosome / eif3": {"cytosol"}, "eif3": {"cytosol"}, "proteasome": {"cytosol"},
    "19s proteasome": {"cytosol"}, "20s proteasome": {"cytosol"},
    # organelles
    "mitochondrion": {"mitochondrion"}, "mitochondrion - membranes": {"mitochondrion"},
    "mitochondrion - soluble": {"mitochondrion"}, "apicoplast": {"apicoplast"},
    "er": {"ER"}, "endoplasmic reticulum": {"ER"}, "golgi": {"Golgi"},
    "endomembrane vesicles": {"vesicles"}, "transport vesicles": {"vesicles"}, "vesicles": {"vesicles"},
    "exonemes": {"vesicles"}, "osmiophilic bodies": {"vesicles"},
    # periphery
    "pm - integral": {"plasma membrane"}, "pm - peripheral": {"plasma membrane"},
    "plasma membrane": {"plasma membrane"}, "imc": {"IMC"}, "inner membrane complex": {"IMC"},
    "apical annuli": {"IMC", "apical"}, "basal complex": {"IMC"}, "pm / imc": {"plasma membrane", "IMC"},
    "tubulin cytoskeleton": {"cytoskeleton"}, "mitotic apparatus": {"cytoskeleton"},
    # apical secretory organelles
    "micronemes": {"micronemes"}, "rhoptries": {"rhoptries"}, "apical": {"apical"}, "conoid": {"apical"},
    "apical complex": {"apical"}, "apical (unspecified)": {"apical", "micronemes", "rhoptries"},
    "apical organelles": {"apical", "micronemes", "rhoptries"},
    # dense granules and every destination beyond the parasite
    "dense granules": {"dense granules", "secreted"},
    "pv lumen": {"secreted", "dense granules"}, "cyst wall": {"secreted", "dense granules"},
    "pvm": {"secreted", "dense granules", "rhoptries"}, "host cytosol": {"secreted", "dense granules", "rhoptries"},
    "host nucleus": {"secreted", "dense granules", "rhoptries"}, "host cell": {"secreted"},
    "erythrocyte membrane": {"secreted"}, "erythrocyte surface": {"secreted"}, "maurer's cleft": {"secreted"},
    "knob": {"secreted"}, "host erythrocyte cytosol": {"secreted"},
    # the coarse classes of the node-table column `lopit_unified`
    "apical_secretory": {"micronemes", "rhoptries", "dense granules", "apical", "secreted"},
    "pellicle_pm_imc": {"plasma membrane", "IMC"}, "golgi_secretory_vesicular": {"Golgi", "vesicles"},
    "ribosome_rnp": {"cytosol"}, "cytoskeleton": {"cytoskeleton"},
    # vacuoles
    "food vacuole": {"vacuole"}, "cytostome": {"vacuole"}, "residual body": {"residual body"},
    # the rodent-malaria arm (item 138): the mosquito and liver stages have places the blood-stage
    # maps have no niche for. The sporozoite surface is that stage's own plasma membrane; the
    # hepatocyte and its vacuole membrane are the liver-stage counterpart of the host cell and the
    # PVM; the ookinete crystalloid and micropyle are organelles of that stage alone, so they map to
    # themselves and agree only with the same name.
    "sporozoite surface": {"plasma membrane"}, "subpellicular microtubules": {"cytoskeleton"},
    "hepatocyte pvm": {"secreted", "dense granules", "rhoptries"},
    "hepatocyte pvm (liver-stage pvm)": {"secreted", "dense granules", "rhoptries"},
    "hepatocyte cytosol": {"secreted", "dense granules", "rhoptries"},
    "apical complex of the sporozoite or ookinete": {"apical", "micronemes", "rhoptries"},
    "crystalloid": {"crystalloid"},
    "micropyle or crystalloid of the ookinete": {"crystalloid", "apical"},
}


def _key(one: str) -> str:
    """'rhoptries 1' -> 'rhoptries', 'PM - peripheral 2' -> 'pm - peripheral'; case folded."""
    return re.sub(r"\s+\d+$", "", str(one).strip()).strip().lower()


def places(label) -> frozenset:
    """The organelle groups a label names (cached; see `_places`)."""
    if label is None or (isinstance(label, float) and np.isnan(label)):
        return frozenset()
    return _places(str(label))


@lru_cache(maxsize=None)
def _places(label: str) -> frozenset:
    """The organelle groups a label names; a tie written "a | b" offers each. Unknown names map to themselves,
    so an unmapped place can agree only with the same name."""
    out = set()
    for one in str(label).split("|"):
        k = _key(one)
        if k and k not in ("nan", "none", "unassigned", "unknown"):
            out |= _PLACE.get(k, {k})
    return frozenset(out)


def same_place(a, b) -> bool:
    """Whether two labels name a shared organelle group."""
    return bool(places(a) & places(b))


# ----------------------------------------------------------------------------------------- the paper calls
def paper_calls(all_calls: pd.DataFrame, certainty: pd.DataFrame) -> pd.DataFrame:
    """One row per (gene, label) the paper states: `established` (the known label, no certainty) or
    `proposed` (the predicted value of `call_certainty`, with its certainty)."""
    est = all_calls[all_calls["known"].notna()][["gene_id", "label", "known"]].rename(columns={"known": "value"})
    est = est.assign(status="established", certainty=np.nan)
    pro = certainty[["gene_id", "label", "predicted", "certainty"]].rename(columns={"predicted": "value"})
    pro = pro.assign(status="proposed")
    out = pd.concat([est, pro], ignore_index=True)
    out["gene_id"] = out["gene_id"].astype(str)
    return out[["gene_id", "label", "value", "status", "certainty"]]


# ---------------------------------------------------------------------------------- truth after the freeze
_FINDING_KEY = ("pmid", "gene_id", "kind", "compartment")


def post_freeze_findings(frozen: pd.DataFrame, current: pd.DataFrame, direct_only: bool = False) -> pd.DataFrame:
    """Findings of the current literature tables that the frozen release did not hold (same pmid, gene, kind
    and compartment), each marked `new_paper` when its pmid was absent from the frozen table altogether.

    Since item 134 (313c179f) `direct` means the reference strain only; another strain or an unstated one is
    `orthology` or `unspecified` with its weight (0.9-0.95), so by default every row is kept and the caller
    weighs it by `orthology_weight`."""
    def keys(t):
        return pd.Series(list(zip(*[t[c].fillna("").astype(str) for c in _FINDING_KEY])), index=t.index)
    old = set(keys(frozen))
    cur = current.copy()
    cur = cur[~keys(cur).isin(old)]
    if direct_only and "evidence_type" in cur:
        cur = cur[cur["evidence_type"].astype(str).eq("direct")]
    cur["new_paper"] = ~cur["pmid"].astype(str).isin(set(frozen["pmid"].astype(str)))
    return cur.reset_index(drop=True)


def truth_from_findings(findings: pd.DataFrame, weight_col: str | None = None) -> pd.DataFrame:
    """Per gene: `place` (every compartment its localisation findings name, joined by " | "), `host_facing`
    (True when a host-facing finding exists) and `weight` (the largest weight among its findings, 1 without)."""
    f = findings.copy()
    f["gene_id"] = f["gene_id"].astype(str)
    f["w"] = f[weight_col].astype(float) if weight_col and weight_col in f else 1.0
    loc = f[f["kind"].eq("localisation") & f["compartment"].astype(str).str.strip().ne("")]
    place = loc.groupby("gene_id")["compartment"].agg(lambda s: " | ".join(sorted(set(map(str, s)))))
    hf = f[f["kind"].eq("host_facing")].groupby("gene_id").size() > 0
    w = f.groupby("gene_id")["w"].max()
    out = pd.DataFrame({"place": place, "host_facing": hf}).reindex(w.index)
    out["host_facing"] = out["host_facing"].fillna(False).astype(bool)
    out["weight"] = w
    return out.rename_axis("gene_id").reset_index()


# ------------------------------------------------------------------------------------------------ scoring
LOCATION_LABELS = ("hyperLOPIT niche", "compartment (papers)")
HOST_LABEL = "host-facing (papers)"


def score_against(calls: pd.DataFrame, truth: pd.DataFrame, host: bool = True) -> pd.DataFrame:
    """Each location or host-facing call that the truth tests, with `right` (bool) and `weight`. Every label
    other than the host-facing one is read as a place, so the caller passes only place and host-facing calls.

    A location call is right when it shares an organelle group with the truth's places; a host-facing call
    is right when its value ("host-facing" / "not host-facing") matches whether the truth holds a host-facing
    finding, tested only on genes the truth says something about. `host=False` skips host-facing calls: a
    label carried from another genus says nothing about whether the gene faces this host."""
    t = truth.set_index("gene_id")
    rows = []
    loc = calls[~calls["label"].eq(HOST_LABEL)]
    loc = loc[loc["gene_id"].isin(t.index[t["place"].notna()])]
    for r in loc.itertuples(index=False):
        tr = t.at[r.gene_id, "place"]
        rows.append({**r._asdict(), "truth": tr, "right": same_place(r.value, tr),
                     "weight": float(t.at[r.gene_id, "weight"])})
    hf = calls[calls["label"].eq(HOST_LABEL) & calls["gene_id"].isin(t.index)] if host else calls.iloc[:0]
    for r in hf.itertuples(index=False):
        truth = "host-facing" if t.at[r.gene_id, "host_facing"] else "not host-facing"
        rows.append({**r._asdict(), "truth": truth, "right": str(r.value) == truth,
                     "weight": float(t.at[r.gene_id, "weight"])})
    cols = list(calls.columns) + ["truth", "right", "weight"]
    return pd.DataFrame(rows, columns=cols)


def wilson(k: float, n: float, z: float = 1.96) -> tuple:
    """Wilson 95 % interval of k successes in n."""
    if n <= 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def _agree(values, truths, labels) -> np.ndarray:
    out = np.empty(len(values), bool)
    for i, (v, t, lab) in enumerate(zip(values, truths, labels)):
        out[i] = (str(v) == str(t)) if lab == HOST_LABEL else same_place(v, t)
    return out


def binned_precision(scored: pd.DataFrame, bins=BINS, shuffles: int = SHUFFLES, seed: int = SEED,
                     group: str | None = None) -> pd.DataFrame:
    """Precision of the scored calls per certainty bin (established calls as their own row) with the floor
    the same calls reach when the truth is shuffled among the tested genes of each label.

    Columns: group, bin, calls, genes, right, precision, lo, hi (Wilson 95 %), weighted_precision,
    shuffled (mean floor), shuffled_lo, shuffled_hi (2.5 and 97.5 percentiles), p_shuffled (share of
    shuffles reaching the observed precision, +1 smoothed)."""
    if scored.empty:
        return pd.DataFrame()
    s = scored.copy().reset_index(drop=True)
    edges = list(bins)
    names = [f"{a:.1f}-{min(b, 1):.1f}" for a, b in zip(edges[:-1], edges[1:])]
    s["bin"] = np.where(s["status"].eq("established"), "established",
                        pd.cut(s["certainty"], edges, labels=names, right=False).astype(object))
    s = s[s["bin"].notna() & s["bin"].astype(str).ne("nan")]
    if s.empty:
        return pd.DataFrame()
    rng = np.random.default_rng(seed)
    floors = np.zeros((shuffles, len(s)), bool)
    # shuffle the truth between the tested genes of one label, keeping each gene's calls together
    for lab, idx in s.groupby("label").groups.items():
        idx = np.asarray(list(idx))
        truths = s.loc[idx, "truth"].to_numpy(object)
        vals = s.loc[idx, "value"].to_numpy(object)
        labs = s.loc[idx, "label"].to_numpy(object)
        pos = s.index.get_indexer(idx)
        for k in range(shuffles):
            floors[k, pos] = _agree(vals, rng.permutation(truths), labs)
    rows = []
    groups = [(None, s)] if group is None else list(s.groupby(group))
    order = ["established"] + names + ["all proposed"]
    for g, part in groups:
        for b in order:
            m = part["status"].eq("proposed") if b == "all proposed" else part["bin"].eq(b)
            sub = part[m]
            if sub.empty:
                continue
            k, n = int(sub["right"].sum()), len(sub)
            lo, hi = wilson(k, n)
            fl = floors[:, s.index.get_indexer(sub.index)].mean(axis=1)
            obs = k / n
            rows.append({"group": g if g is not None else "all", "bin": b, "calls": n,
                         "genes": int(sub["gene_id"].nunique()), "right": k, "precision": obs, "lo": lo, "hi": hi,
                         "weighted_precision": float(np.average(sub["right"], weights=sub["weight"]))
                         if sub["weight"].sum() > 0 else np.nan,
                         "shuffled": float(fl.mean()), "shuffled_lo": float(np.quantile(fl, 0.025)),
                         "shuffled_hi": float(np.quantile(fl, 0.975)),
                         "p_shuffled": float(((fl >= obs).sum() + 1) / (len(fl) + 1))})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------- comparison with resources
def compare_calls(ours: pd.DataFrame, theirs: pd.DataFrame, adjudicator: pd.DataFrame | None = None) -> tuple:
    """Gene-by-gene comparison of one ParaScape place label with a resource's place calls.

    `ours`: gene_id, value, status (established / proposed), certainty. `theirs`: gene_id, value.
    `adjudicator`: gene_id, place (later data), optional. Returns (per-gene table, summary rows).
    Categories: agree, disagree (both call), ParaScape only, resource only. For a disagreement the
    adjudicator says which side it supports: ParaScape, resource, both, neither, or untested."""
    o = ours.drop_duplicates("gene_id").set_index("gene_id")
    t = theirs.dropna(subset=["value"]).drop_duplicates("gene_id").set_index("gene_id")
    adj = (adjudicator.dropna(subset=["place"]).drop_duplicates("gene_id").set_index("gene_id")["place"]
           if adjudicator is not None and len(adjudicator) else pd.Series(dtype=object))
    genes = sorted(set(o.index) | set(t.index))
    rows = []
    for g in genes:
        ov = o["value"].get(g)
        tv = t["value"].get(g)
        if ov is not None and tv is not None:
            cat = "agree" if same_place(ov, tv) else "disagree"
        else:
            cat = "ParaScape only" if ov is not None else "resource only"
        side = ""
        if cat == "disagree":
            a = adj.get(g)
            if a is None:
                side = "untested"
            else:
                so, st = same_place(ov, a), same_place(tv, a)
                side = {(True, True): "both", (True, False): "ParaScape", (False, True): "resource",
                        (False, False): "neither"}[(so, st)]
        rows.append({"gene_id": g, "parascape": ov, "status": o["status"].get(g), "certainty": o["certainty"].get(g)
                     if "certainty" in o else np.nan, "resource": tv, "category": cat, "later_data_support": side})
    T = pd.DataFrame(rows)
    summ = []
    for st in ("established", "proposed"):
        part = T[T["status"].eq(st)]
        both = part[part["category"].isin(["agree", "disagree"])]
        summ.append({"status": st, "both_call": len(both), "agree": int(both["category"].eq("agree").sum()),
                     "agree_share": float(both["category"].eq("agree").mean()) if len(both) else np.nan,
                     "parascape_only": int(part["category"].eq("ParaScape only").sum()),
                     **{f"disagree_supports_{k}": int(part["later_data_support"].eq(k).sum())
                        for k in ("ParaScape", "resource", "both", "neither", "untested")}})
    summ.append({"status": "resource only", "both_call": 0, "agree": 0, "agree_share": np.nan,
                 "parascape_only": 0, "resource_only": int(T["category"].eq("resource only").sum())})
    return T, pd.DataFrame(summ)


def shuffled_agreement(ours: pd.Series, theirs: pd.Series, shuffles: int = SHUFFLES, seed: int = SEED) -> dict:
    """Agreement of two aligned place Series (same genes) and its floor with one side shuffled."""
    a, b = ours.to_numpy(object), theirs.to_numpy(object)
    obs = float(np.mean([same_place(x, y) for x, y in zip(a, b)])) if len(a) else np.nan
    rng = np.random.default_rng(seed)
    fl = np.array([np.mean([same_place(x, y) for x, y in zip(a, rng.permutation(b))]) for _ in range(shuffles)]) \
        if len(a) else np.array([np.nan])
    return {"n": len(a), "agree": obs, "shuffled": float(np.nanmean(fl)), "shuffled_lo": float(np.nanquantile(fl, 0.025)),
            "shuffled_hi": float(np.nanquantile(fl, 0.975)), "p_shuffled": float(((fl >= obs).sum() + 1) / (len(fl) + 1))}


def pair_concordance(pairs: pd.DataFrame, assign: pd.DataFrame, same=None, shuffles: int = 200,
                     seed: int = SEED) -> pd.DataFrame:
    """How often both genes of a resource's pairs carry the same ParaScape assignment.

    `pairs`: a, b. `assign`: gene_id, value, status. `same(x, y)`: the agreement rule (default: equal
    values). Reported per pair kind (both established, one proposed, both proposed) with the floor from
    shuffling the assignments between the assigned genes."""
    same = same or (lambda x, y: x == y)
    A = assign.drop_duplicates("gene_id").set_index("gene_id")
    p = pairs[pairs["a"].isin(A.index) & pairs["b"].isin(A.index) & pairs["a"].ne(pairs["b"])].copy()
    if p.empty:
        return pd.DataFrame()
    sa, sb = A["status"].reindex(p["a"]).to_numpy(), A["status"].reindex(p["b"]).to_numpy()
    npro = (sa == "proposed").astype(int) + (sb == "proposed").astype(int)
    p["kind"] = np.array(["both established", "one proposed", "both proposed"])[npro]
    va, vb = A["value"].reindex(p["a"]).to_numpy(object), A["value"].reindex(p["b"]).to_numpy(object)
    p["same"] = [same(x, y) for x, y in zip(va, vb)]
    rng = np.random.default_rng(seed)
    genes = A.index.to_numpy()
    vals = A["value"].to_numpy(object)
    pos = {g: i for i, g in enumerate(genes)}
    ia, ib = np.array([pos[g] for g in p["a"]]), np.array([pos[g] for g in p["b"]])
    fl = {k: [] for k in p["kind"].unique()}
    for _ in range(shuffles):
        v = rng.permutation(vals)
        s = np.array([same(x, y) for x, y in zip(v[ia], v[ib])])
        for k in fl:
            fl[k].append(s[p["kind"].to_numpy() == k].mean())
    rows = []
    for k, part in p.groupby("kind"):
        f = np.array(fl[k])
        lo, hi = wilson(int(part["same"].sum()), len(part))
        rows.append({"kind": k, "pairs": len(part), "same": int(part["same"].sum()), "share": float(part["same"].mean()),
                     "lo": lo, "hi": hi, "shuffled": float(f.mean()), "shuffled_lo": float(np.quantile(f, 0.025)),
                     "shuffled_hi": float(np.quantile(f, 0.975)),
                     "p_shuffled": float(((f >= part["same"].mean()).sum() + 1) / (len(f) + 1))})
    return pd.DataFrame(rows)


def neighbour_vote(pairs: pd.DataFrame, known: pd.Series, min_share: float = 0.5) -> pd.DataFrame:
    """A network resource's own place call for each gene: the organelle group most of its partners with a
    known place share (guilt by association, the reading such a network invites). `known`: gene -> place.
    Returns gene_id, value (the winning group), partners_known, share; genes whose winner holds less than
    `min_share` of the votes get no call."""
    e = pd.concat([pairs[["a", "b"]], pairs[["b", "a"]].rename(columns={"b": "a", "a": "b"})], ignore_index=True)
    e = e[e["a"].ne(e["b"])]
    e["place"] = e["b"].map(known)
    e = e[e["place"].notna()]
    rows = []
    for g, part in e.groupby("a"):
        votes = {}
        for pl in part["place"]:
            for grp in places(pl):
                votes[grp] = votes.get(grp, 0) + 1 / max(len(places(pl)), 1)
        if not votes:
            continue
        best = max(votes, key=votes.get)
        share = votes[best] / len(part)
        if share >= min_share:
            rows.append({"gene_id": g, "value": best, "partners_known": len(part), "share": share})
    return pd.DataFrame(rows, columns=["gene_id", "value", "partners_known", "share"])


# ------------------------------------------------------------------------------------------------ orthology
#: Item 134 weight of a label carried between genera (`fitness_inference.DISTANCE_WEIGHT`, "outside
#: Plasmodium"): recorded on every transferred row and used for the weighted precision.
CROSS_GENUS_WEIGHT = 0.2


def orthology_pairs(tg: pd.DataFrame, pf: pd.DataFrame) -> pd.DataFrame:
    """Toxoplasma - P. falciparum genes sharing an orthogroup: tg, pf, one_to_one, weight (the cross-genus
    weight divided by the number of genes on the other side, so a family counts once)."""
    a = tg[["gene_id", "orthogroup"]].dropna().astype(str)
    b = pf[["gene_id", "orthogroup"]].dropna().astype(str)
    j = a.merge(b, on="orthogroup", suffixes=("_tg", "_pf"))
    ntg = j.groupby("orthogroup")["gene_id_tg"].transform("nunique")
    npf = j.groupby("orthogroup")["gene_id_pf"].transform("nunique")
    return pd.DataFrame({"tg": j["gene_id_tg"].to_numpy(), "pf": j["gene_id_pf"].to_numpy(),
                         "one_to_one": ((ntg == 1) & (npf == 1)).to_numpy(),
                         "weight": (CROSS_GENUS_WEIGHT / np.maximum(ntg, npf)).to_numpy()})


def transfer_places(truth: pd.DataFrame, pairs: pd.DataFrame, source: str, target: str,
                    one_to_one: bool = False) -> pd.DataFrame:
    """Carry a per-gene place truth (gene_id, place, weight) across orthologues: target gene_id, place
    (every source place, joined), weight (source weight x orthology weight, the largest per gene)."""
    p = pairs[pairs["one_to_one"]] if one_to_one else pairs
    m = p.merge(truth.rename(columns={"gene_id": source}), on=source)
    m = m[m["place"].notna()]
    if m.empty:
        return pd.DataFrame(columns=["gene_id", "place", "host_facing", "weight"])
    m["w"] = m["weight_x"] * m["weight_y"] if "weight_y" in m else m["weight"]
    g = m.groupby(target)
    out = pd.DataFrame({"place": g["place"].agg(lambda s: " | ".join(sorted(set(map(str, s))))), "weight": g["w"].max()})
    out["host_facing"] = False
    return out.rename_axis("gene_id").reset_index()


# ------------------------------------------------------------------------------------------------ saturation
#: Data types whose columns come from the genome or its annotation rather than from studies: always kept.
FIXED_BLOCKS = ("sequence / structure:sequence", "sequence / structure:structure_computed",
                "sequence / structure:domain", "sequence / structure:esm",
                "sequence / structure:secondary_structure", "sequence / structure:3di",
                "conservation:conservation")


def study_units(block_columns: dict, column_dataset: dict, rna_block: str = "rna_contrasts") -> pd.DataFrame:
    """One row per (block, column) of the study-borne blocks with its study: the RNA-seq study is the
    accession before '|' in the column name, every other column's study is the dataset it was loaded from.
    Fixed blocks are left out. Columns: block, column, position, study."""
    rows = []
    for blk, cols in block_columns.items():
        if blk in FIXED_BLOCKS:
            continue
        for i, c in enumerate(cols):
            if blk == rna_block:
                study = "RNA-seq:" + str(c).split("|", 1)[0]
            else:
                study = str(column_dataset.get(c) or f"column:{c}")
            rows.append({"block": blk, "column": c, "position": i, "study": study})
    return pd.DataFrame(rows, columns=["block", "column", "position", "study"])


def draw_studies(units: pd.DataFrame, fraction: float, seed: int) -> set:
    """The studies kept at one fraction in one draw (at least one unless the fraction is 0)."""
    studies = np.array(sorted(units["study"].unique()))
    k = int(round(fraction * len(studies)))
    if fraction > 0:
        k = max(k, 1)
    rng = np.random.default_rng(10_000 + seed * 101 + int(round(fraction * 1000)))
    return set(rng.choice(studies, size=k, replace=False)) if k else set()


def subsample_blocks(blocks: dict, units: pd.DataFrame, keep: set, rebuild=None) -> dict:
    """The blocks with only the kept studies' columns. A fixed block passes unchanged; a block left with no
    column is dropped. `rebuild(block, positions)` re-prepares a table block from its raw columns (coverage,
    median fill, z-score as the benchmark does); without it the stored columns are sliced."""
    out = {}
    for name, X in blocks.items():
        u = units[units["block"].eq(name)]
        if u.empty:
            out[name] = X
            continue
        pos = u.loc[u["study"].isin(keep), "position"].to_numpy(int)
        if not len(pos):
            continue
        out[name] = rebuild(name, pos) if rebuild is not None else X[:, np.sort(pos)]
    return out


def heldout_auprc(P: np.ndarray, y_test, classes, kind: str, min_pos: int = 3) -> dict:
    """Average precision on the held-out genes: binary labels score the positive (last) class, categorical
    labels the mean over classes with at least `min_pos` held-out members (one against the rest). `chance`
    is the matching prevalence."""
    from sklearn.metrics import average_precision_score
    y = np.asarray(y_test, object)
    cl = [classes[-1]] if kind == "binary" else list(classes)
    aps, prev = [], []
    for c in cl:
        t = y == c
        if t.sum() < min_pos or t.all():
            continue
        aps.append(average_precision_score(t, P[:, list(classes).index(c)]))
        prev.append(t.mean())
    return {"auprc": float(np.mean(aps)) if aps else np.nan, "chance": float(np.mean(prev)) if prev else np.nan,
            "classes_scored": len(aps), "test_genes": int(len(y))}
