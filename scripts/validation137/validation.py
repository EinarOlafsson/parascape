"""Ledger 137, analyses 1, 2 and 4: forward in time, existing resources gene by gene, across species.

Thin caller of `parascape.computational_validation`; every number comes from the module. Inputs are the
frozen paper release p1208c500 (calls, certainty, node tables) and the tables that reached ParaScape after
it (literature run two, both arms) plus the downloaded resources (folder `--dl`: TAGM posteriors read from
pRolocdata Barylyuk2020ToxoLopit, ToxoNet S7, Hillier 2019 S5, StarPath export).

    python validation.py --out OUT --dl DL [--stages forward,resources,cross]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import computational_validation as CV  # noqa: E402

C = "/media/carruthers/mnt2/parascape/candidate_c500_2026_12_08"
FROZEN_LIT = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/literature_affinage/literature_findings.parquet"
LIT_TG = os.path.join(ROOT, "parascape/data/literature_affinage/literature_findings.parquet")
LIT_PF = os.path.join(ROOT, "parascape/data/literature_affinage_pf/literature_findings.parquet")
STARPATH = "/media/carruthers/mnt3/claude/toxoplasma_projects"
PF_CALLS = "/media/carruthers/mnt2/parascape/pf_paper_2026_12_09/out/transfer/compartment_calls.csv"
OBO = "/media/carruthers/mnt2/parascape/go_process/go-basic.obo"
GO_TERMS = os.path.join(ROOT, "parascape/data/toxodb_annotation/go_terms.tsv.gz")
FREEZE = {"release": "p1208c500", "snapshot": "20261208T141827Z-2778", "built": "2026-12-08",
          "toxo literature": "run one, read 2026-11-24 (stage-0.0.15.0 tables)",
          "falciparum literature": "absent at the freeze (run two, read 2026-12-10)"}
PLACE_LABEL = "hyperLOPIT niche"
STRING_LABEL = "interaction module (STRING, measured in Toxoplasma)"
EC_LABEL = "enzymatic function (EC class)"


def load():
    d = os.path.join(C, "paper_figs_v16/data")
    allc = pd.read_csv(os.path.join(d, "all_calls.csv.gz"))
    cert = pd.read_csv(os.path.join(d, "call_certainty.csv"))
    calls = CV.paper_calls(allc, cert)
    tg = pd.read_parquet(os.path.join(C, "release/nodes.parquet"), columns=["gene_id", "orthogroup", "lopit_unified"])
    pf = pd.read_parquet(os.path.join(C, "release/pf_nodes.parquet"), columns=["gene_id", "orthogroup", "lopit_pf_location"])
    return allc, calls, tg, pf, CV.orthology_pairs(tg, pf)


def lit_truths(pairs):
    """(Toxo findings read after the freeze -> truth, Pf literature -> truth on Pf genes and on Tg genes)."""
    new = CV.post_freeze_findings(pd.read_parquet(FROZEN_LIT), pd.read_parquet(LIT_TG))
    new = new[new["species"].astype(str).str.contains("gondii", case=False, na=True)]
    tg_new = CV.truth_from_findings(new, "orthology_weight")
    pf = pd.read_parquet(LIT_PF)
    pf_truth = CV.truth_from_findings(pf, "orthology_weight")
    pf_on_tg = CV.transfer_places(pf_truth, pairs, "pf", "tg")
    return new, tg_new, pf_truth, pf_on_tg


def place_and_host(calls):
    return calls[calls["label"].isin([PLACE_LABEL, "compartment (papers)", CV.HOST_LABEL])]


# -------------------------------------------------------------------------------------------- 1. forward
def forward(out, allc, calls, tg, pf, pairs):
    new, tg_new, pf_truth, pf_on_tg = lit_truths(pairs)
    pc = place_and_host(calls)
    scored = []
    for src, truth in (("T. gondii papers read after the freeze", tg_new),
                       ("P. falciparum papers (orthologue)", pf_on_tg)):
        s = CV.score_against(pc, truth, host=src.startswith("T. gondii"))
        s["source"] = src
        scored.append(s)
    S = pd.concat(scored, ignore_index=True)
    S.to_csv(os.path.join(out, "scored_calls.csv"), index=False)
    P = pd.concat([CV.binned_precision(S, group="source"),
                   CV.binned_precision(S.assign(source="pooled"), group="source")], ignore_index=True)
    P.to_csv(os.path.join(out, "precision_by_certainty.csv"), index=False)
    # every model prediction, no threshold: larger n, the confidence of the label transfer as the bin
    pr = allc[allc["known"].isna()][["gene_id", "label", "predicted", "confidence"]].rename(
        columns={"predicted": "value", "confidence": "certainty"}).assign(status="proposed")
    pr = place_and_host(pr)
    sc2 = pd.concat([CV.score_against(pr, t, host=s.startswith("T. gondii")).assign(source=s) for s, t in
                     (("T. gondii papers read after the freeze", tg_new), ("P. falciparum papers (orthologue)", pf_on_tg))])
    CV.binned_precision(sc2, bins=(0.0, 0.2, 0.4, 0.6, 0.8, 1.0001), group="source").to_csv(
        os.path.join(out, "precision_all_predictions.csv"), index=False)
    src = pd.DataFrame([
        {"source": "T. gondii papers read after the freeze", "findings": len(new), "papers": new["pmid"].nunique(),
         "new_papers": int(new.drop_duplicates("pmid")["new_paper"].sum()), "genes": tg_new["gene_id"].nunique(),
         "genes_with_place": int(tg_new["place"].notna().sum()), "freeze_rule": FREEZE["toxo literature"]},
        {"source": "P. falciparum papers (orthologue)", "findings": len(pd.read_parquet(LIT_PF)),
         "papers": pd.read_parquet(LIT_PF)["pmid"].nunique(), "new_papers": np.nan,
         "genes": pf_on_tg["gene_id"].nunique(), "genes_with_place": int(pf_on_tg["place"].notna().sum()),
         "freeze_rule": FREEZE["falciparum literature"]},
        {"source": "Butterworth et al. 2026 crosslinking MS (StarPath)", "findings": 2860, "papers": 1,
         "new_papers": 0, "genes": 1647, "genes_with_place": np.nan,
         "freeze_rule": "in the frozen release (n_xlink_partners feature, crosslink evidence line): not after the freeze"}])
    src.to_csv(os.path.join(out, "sources.csv"), index=False)
    json.dump(FREEZE, open(os.path.join(out, "freeze.json"), "w"), indent=1)
    return P


# ------------------------------------------------------------------------------------------ 2. resources
def _tagm(dl):
    t = pd.read_csv(os.path.join(dl, "inputs", "barylyuk_tagm_map_mcmc.csv"))
    t = t[t["markers"].astype(str).eq("unknown")]           # markers are ParaScape labels: never compared
    out = {}
    for m in ("map", "mcmc"):
        v = t[["protein", f"tagm.{m}.allocation.pred"]].rename(columns={"protein": "gene_id", f"tagm.{m}.allocation.pred": "value"})
        out[m] = v[v["value"].astype(str).ne("unknown")], t["protein"].astype(str)
    return out


def _pairs_toxonet(dl):
    e = pd.read_excel(os.path.join(dl, "dl/toxonet/s015.bin"), header=1)
    gid = lambda s: "_".join(str(s).split("_")[:2])  # noqa: E731
    return pd.DataFrame({"a": e["Source"].map(gid), "b": e["Target"].map(gid)}).query("a != b")


def _pairs_starpath():
    e = pd.read_csv(os.path.join(STARPATH, "starpath_interactions.csv"))
    return pd.DataFrame({"a": e["protA_alias"].astype(str), "b": e["protB_alias"].astype(str)}).query("a != b")


def _pairs_hillier(dl, pairs):
    e = pd.read_excel(os.path.join(dl, "dl/hillier/x/mmc6.xlsx"), sheet_name="PPInetwork_EDGES")
    e = e[e["source"].astype(str).str.startswith("PF3D7") & e["target"].astype(str).str.startswith("PF3D7")]
    o = pairs[pairs["one_to_one"]].set_index("pf")["tg"]
    a, b = e["source"].map(o), e["target"].map(o)
    m = a.notna() & b.notna()
    return pd.DataFrame({"a": a[m].to_numpy(), "b": b[m].to_numpy()}).query("a != b"), int(len(e))


def _go(namespace_roots: dict, aspect: str):
    """IEA GO terms of one aspect -> per gene the groups whose root term they descend from (" | " joined)."""
    from parascape import process_labels as PL
    ns = {"C": "cellular_component", "F": "molecular_function"}[aspect]
    g = PL.read_obo(OBO, namespace=ns)
    go = pd.read_csv(GO_TERMS, sep="\t", dtype=str)
    on = {"C": "Cellular Component", "F": "Molecular Function"}[aspect]
    go = go[go["Ontology"].eq(on) & go["Evidence Code"].eq("IEA") & go["Is Not"].fillna("").eq("")]
    rows = {}
    for gene, term in zip(go["Gene ID"], go["GO ID"]):
        anc = g.ancestors(term)
        for grp, root in namespace_roots.items():
            if root in anc:
                rows.setdefault(gene, set()).add(grp)
    return pd.DataFrame({"gene_id": list(rows), "value": [" | ".join(sorted(v)) for v in rows.values()]})


GO_PLACE = {"nucleus": "GO:0005634", "mitochondrion": "GO:0005739", "endoplasmic reticulum": "GO:0005783",
            "Golgi": "GO:0005794", "cytosol": "GO:0005829", "ribosome": "GO:0005840", "proteasome": "GO:0000502",
            "apicoplast": "GO:0020011", "plasma membrane": "GO:0005886", "micronemes": "GO:0020009",
            "rhoptries": "GO:0020008", "dense granules": "GO:0020026", "inner membrane complex": "GO:0070258",
            "conoid": "GO:0020032"}
GO_EC = {"EC 1": "GO:0016491", "EC 2": "GO:0016740", "EC 3": "GO:0016787", "EC 4": "GO:0016829",
         "EC 5": "GO:0016853", "EC 6": "GO:0016874", "EC 7": "GO:0140657"}


def resources(out, allc, calls, tg, pf, pairs, dl):
    _, tg_new, pf_truth, pf_on_tg = lit_truths(pairs)
    later = pd.concat([tg_new.assign(o=0), pf_on_tg.assign(o=1)]).sort_values("o").drop_duplicates("gene_id")
    lit_all = CV.truth_from_findings(pd.read_parquet(LIT_TG), "orthology_weight")
    place = calls[calls["label"].eq(PLACE_LABEL)]
    pro = place[place["status"].eq("proposed")]
    summ, bins = [], []

    def add(resource, comparison, ours, theirs, note=""):
        T, s = CV.compare_calls(ours, theirs, later[["gene_id", "place"]])
        T2, _ = CV.compare_calls(ours, theirs, lit_all[["gene_id", "place"]])
        T["literature_any_date_support"] = T2.set_index("gene_id")["later_data_support"].reindex(T["gene_id"]).to_numpy()
        T.to_csv(os.path.join(out, f"genes_{resource}_{comparison}.csv".replace(" ", "_").replace("/", "-")), index=False)
        both = T[T["category"].isin(["agree", "disagree"]) & T["status"].eq("proposed")]
        sh = CV.shuffled_agreement(both["parascape"], both["resource"]) if len(both) else {}
        dis = T[T["category"].eq("disagree") & T["status"].eq("proposed")]
        summ.append({"resource": resource, "comparison": comparison, "both_call": len(both),
                     "agree": int(both["category"].eq("agree").sum()), "agree_share": sh.get("agree"),
                     "shuffled": sh.get("shuffled"), "shuffled_lo": sh.get("shuffled_lo"),
                     "shuffled_hi": sh.get("shuffled_hi"), "p_shuffled": sh.get("p_shuffled"),
                     "parascape_only": int(((T["category"] == "ParaScape only") & T["status"].eq("proposed")).sum()),
                     "resource_only": int(T["category"].eq("resource only").sum()),
                     **{f"later_supports_{k}": int(dis["later_data_support"].eq(k).sum())
                        for k in ("ParaScape", "resource", "both", "neither", "untested")},
                     **{f"literature_supports_{k}": int(dis["literature_any_date_support"].eq(k).sum())
                        for k in ("ParaScape", "resource", "both", "neither", "untested")}, "note": note})
        return T

    # (a) hyperLOPIT TAGM-MAP and TAGM-MCMC, non-marker proteins, published allocations (thresholded)
    for m, (alloc, measured) in _tagm(dl).items():
        add(f"hyperLOPIT TAGM-{m.upper()}", "place", pro, alloc,
            note=f"{len(measured)} non-marker proteins in the map; {len(alloc)} allocated above the authors threshold")
        tr = alloc.rename(columns={"value": "place"}).assign(host_facing=False, weight=1.0)
        b = CV.binned_precision(CV.score_against(pro, tr))
        bins.append(b.assign(resource=f"hyperLOPIT TAGM-{m.upper()}"))
        # proposed calls on proteins the map measured but did not allocate, and on proteins it never saw
        unalloc = set(measured) - set(alloc["gene_id"])
        summ[-1]["proposed_on_unallocated"] = int(pro["gene_id"].isin(unalloc).sum())
        summ[-1]["proposed_not_in_map"] = int((~pro["gene_id"].isin(set(measured)) & ~pro["gene_id"].isin(
            set(tg.loc[tg["lopit_unified"].notna(), "gene_id"]))).sum())
    # (b, c) networks: ToxoNet high-confidence network, StarPath crosslinks (Butterworth et al. 2026), and
    # (d) the P. falciparum interactome of Hillier et al. 2019 through 1:1 orthologues (PlasmoMAP is offline)
    string = calls[calls["label"].eq(STRING_LABEL)]
    est_place = place[place["status"].eq("established")].set_index("gene_id")["value"]
    hp, hn = _pairs_hillier(dl, pairs)
    conc = []
    for name, pr in (("ToxoNet", _pairs_toxonet(dl)), ("StarPath crosslinks", _pairs_starpath()),
                     ("Hillier 2019 P. falciparum interactome", hp)):
        pr.to_csv(os.path.join(out, f"pairs_{name.split()[0]}.csv"), index=False)
        for what, assign, same in (("same compartment", place, CV.same_place), ("same interaction module", string, None)):
            c = CV.pair_concordance(pr, assign, same=same)
            conc.append(c.assign(resource=name, test=what, resource_pairs=len(pr)))
        vote = CV.neighbour_vote(pr, est_place)
        add(name, "neighbour vote", pro, vote[["gene_id", "value"]], note=f"{len(pr)} pairs")
    sp = pd.read_csv(os.path.join(STARPATH, "starpath_proteins.csv"))
    add("StarPath", "author localisation", pro, sp.rename(columns={"alias_TGME49": "gene_id", "localization": "value"})[
        ["gene_id", "value"]].dropna(), note="StarPath protein localisation column (authors)")
    pd.concat(conc, ignore_index=True).to_csv(os.path.join(out, "pair_concordance.csv"), index=False)
    # (e) GO transfer by sequence (ToxoDB IEA): component -> place, function -> EC class
    add("GO IEA", "component", pro, _go(GO_PLACE, "C"))
    ec = calls[calls["label"].eq(EC_LABEL) & calls["status"].eq("proposed")].copy()
    ec["value"] = "EC " + ec["value"].astype(str).str.replace("EC", "").str.strip().str[:1]   # calls store "2"
    goec = _go(GO_EC, "F")
    T = ec.merge(goec, on="gene_id", how="left", suffixes=("", "_go"))
    T["category"] = np.where(T["value_go"].isna(), "ParaScape only",
                             np.where([str(a) in str(b).split(" | ") for a, b in zip(T["value"], T["value_go"])],
                                      "agree", "disagree"))
    T.to_csv(os.path.join(out, "genes_GO_IEA_EC_class.csv"), index=False)
    both = T[T["category"].ne("ParaScape only")]
    rng = np.random.default_rng(CV.SEED)
    fl = [np.mean([str(a) in str(b).split(" | ") for a, b in zip(both["value"], rng.permutation(both["value_go"].to_numpy()))])
          for _ in range(CV.SHUFFLES)]
    summ.append({"resource": "GO IEA", "comparison": "EC class", "both_call": len(both),
                 "agree": int(both["category"].eq("agree").sum()), "agree_share": both["category"].eq("agree").mean(),
                 "shuffled": float(np.mean(fl)), "shuffled_lo": float(np.quantile(fl, 0.025)),
                 "shuffled_hi": float(np.quantile(fl, 0.975)),
                 "p_shuffled": float((np.sum(np.array(fl) >= both["category"].eq("agree").mean()) + 1) / (len(fl) + 1)),
                 "parascape_only": int(T["category"].eq("ParaScape only").sum()),
                 "resource_only": int((~goec["gene_id"].isin(ec["gene_id"])).sum()),
                 "note": "catalytic branch of IEA molecular-function terms; resource-only = IEA genes without a ParaScape EC call"})
    summ = pd.DataFrame(summ)
    ci = [CV.wilson(k, n) for k, n in zip(summ["agree"], summ["both_call"])]
    summ["agree_lo"], summ["agree_hi"] = [c[0] for c in ci], [c[1] for c in ci]
    summ.to_csv(os.path.join(out, "summary.csv"), index=False)
    pd.concat(bins, ignore_index=True).to_csv(os.path.join(out, "tagm_agreement_by_certainty.csv"), index=False)
    json.dump({"hillier_pf_pairs": hn, "plasmomap": "Date & Stoeckert 2006 server offline; Hillier et al. 2019 "
               "(Cell Rep 28:1635) used as the Plasmodium network"}, open(os.path.join(out, "notes.json"), "w"), indent=1)


# --------------------------------------------------------------------------------------- 4. across species
def cross(out, allc, calls, tg, pf, pairs, dl):
    _, _, pf_truth, pf_on_tg = lit_truths(pairs)
    place = calls[calls["label"].eq(PLACE_LABEL)]
    pfl = pf[["gene_id", "lopit_pf_location"]].dropna().rename(columns={"lopit_pf_location": "place"})
    pfl = pfl.assign(host_facing=False, weight=1.0)
    rows = []
    for src, truth in (("P. falciparum hyperLOPIT", CV.transfer_places(pfl, pairs, "pf", "tg")),
                       ("P. falciparum papers", pf_on_tg)):
        s = CV.score_against(place, truth).assign(direction="T. gondii calls -> P. falciparum labels", source=src)
        rows.append(s)
    # reverse: ParaScape P. falciparum compartment calls scored against T. gondii labels of the orthologue
    pc = pd.read_csv(PF_CALLS)
    pcalls = pd.concat([pc[pc["known"].notna()][["gene_id", "known"]].rename(columns={"known": "value"}).assign(
                            status="established", certainty=np.nan),
                        pc[pc["known"].isna() & (pc["confidence"] >= 0.4)][["gene_id", "predicted", "confidence"]].rename(
                            columns={"predicted": "value", "confidence": "certainty"}).assign(status="proposed")])
    pcalls["label"] = "P. falciparum compartment"
    t_mark = tg[["gene_id", "lopit_unified"]].dropna().rename(columns={"lopit_unified": "place"})
    tagm = _tagm(dl)["mcmc"][0].rename(columns={"value": "place"})
    lit_all = CV.truth_from_findings(pd.read_parquet(LIT_TG), "orthology_weight")
    tg_truth = pd.concat([t_mark.assign(o=0), tagm.assign(o=1), lit_all[["gene_id", "place"]].dropna().assign(o=2)]
                         ).sort_values("o").drop_duplicates("gene_id")[["gene_id", "place"]]
    tg_truth = tg_truth.assign(host_facing=False, weight=1.0)
    s = CV.score_against(pcalls, CV.transfer_places(tg_truth, pairs, "tg", "pf")).assign(
        direction="P. falciparum calls -> T. gondii labels", source="T. gondii hyperLOPIT + papers")
    rows.append(s)
    S = pd.concat(rows, ignore_index=True)
    S.to_csv(os.path.join(out, "scored_calls.csv"), index=False)
    S["group"] = S["direction"] + " | " + S["source"]
    CV.binned_precision(S, group="group").to_csv(os.path.join(out, "precision_by_certainty.csv"), index=False)
    for oo in (True,):
        s1 = CV.score_against(place, CV.transfer_places(pfl, pairs, "pf", "tg", one_to_one=oo))
        CV.binned_precision(s1).to_csv(os.path.join(out, "precision_one_to_one_pf_hyperlopit.csv"), index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--dl", required=True)
    ap.add_argument("--stages", default="forward,resources,cross")
    a = ap.parse_args(argv)
    stages = a.stages.split(",")
    if set(stages) - {"forward", "resources", "cross"}:
        raise SystemExit("unknown stage")
    ctx = load()
    for st in stages:
        o = os.path.join(a.out, st)
        os.makedirs(o, exist_ok=True)
        {"forward": lambda: forward(o, *ctx), "resources": lambda: resources(o, *ctx, a.dl),
         "cross": lambda: cross(o, *ctx, a.dl)}[st]()
        open(os.path.join(o, "DONE"), "w").write("done\n")
        print(st, "done", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
