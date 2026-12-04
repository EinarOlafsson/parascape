"""How much of what ParaScape proposes is already reachable from transcript co-expression alone.

ToxoCEN (Arnold, Wang, Carruthers and O'Meara) is a *Toxoplasma* co-expression network built from
public transcriptomic data, with the same stated motivation as this work -- the roughly 47 % of genes
without a functional annotation -- and Carruthers is an author on it. The Introduction distinguishes
the two on argument; this module makes the distinction a number instead, because a reviewer is
entitled to ask and "we integrate more data types" is a claim, not evidence.

**The question.** ParaScape's central claim is that integrating data types reaches calls that no
single type reaches. Transcript is the largest single type, so the sharpest test of that claim is:
of the genes ParaScape proposes for a module on integration-only evidence, how many does transcript
co-expression ALREADY link to that module's established members?

**The test.** For a proposal group with established members K and proposed gene g, g is "reached by
co-expression" when ToxoCEN gives g a hit to any member of K at `coexp_score` above the threshold
ToxoCEN itself calls significant (0.85, from its own documentation -- not a threshold chosen here).
ToxoCEN publishes the top 50 partners per gene, so absence of a hit means "not among that gene's 50
strongest partners", which is the honest reading and is recorded as such.

**Both directions are computed,** because only one of them flatters us:
  * `only_parascape` -- proposed by ParaScape, not linked by co-expression. The claim.
  * `also_toxocen`   -- proposed by ParaScape and already linked by co-expression. Not new.
  * `only_toxocen`   -- linked to the module by co-expression but NOT proposed by ParaScape. These
    are candidates ParaScape missed, and they are reported with the same prominence.

A high `also_toxocen` share would not make ParaScape wrong; it would mean the integration is
rediscovering what transcript already says, and the paper should then rest on the labels where that
is not true rather than on the count of calls.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

#: ToxoCEN's own significance threshold, from its dataset documentation: "coexp_score ranges between
#: [0-1] ... greater than 0.85 can be considered significant". Taken from them rather than tuned here,
#: so the comparison cannot be made to come out a particular way by moving it.
TOXOCEN_SIGNIFICANT = 0.85

#: ToxoCEN publishes only the 50 strongest partners per gene, so "no hit" means "not in the top 50",
#: never "measured and found unrelated". Recorded in the output so the limit travels with the number.
TOXOCEN_TOP_N = 50


def load_hits_frame(d: pd.DataFrame, threshold: float = TOXOCEN_SIGNIFICANT) -> pd.DataFrame:
    """The filtering step alone, on an in-memory table, so it can be tested without the 100 MB file."""
    d = d.copy()
    d["coexp_score"] = pd.to_numeric(d["coexp_score"], errors="coerce")
    d = d[np.isfinite(d["coexp_score"]) & (d["coexp_score"] >= threshold)]
    return d[["gene_id_1", "gene_id_2", "coexp_score"]].reset_index(drop=True)


def load_hits(path: str, threshold: float = TOXOCEN_SIGNIFICANT) -> pd.DataFrame:
    """ToxoCEN's top-hits table as (gene_id_1, gene_id_2, coexp_score) above `threshold`.

    Gene identifiers are taken from the `gene_id_*` columns, not the transcript-level `TGME49_id_*`
    columns, because our calls are per gene and a transcript suffix would silently fail to match.
    """
    use = ["gene_id_1", "gene_id_2", "coexp_score"]
    d = pd.read_csv(path, sep="\t", usecols=use, dtype={"gene_id_1": str, "gene_id_2": str})
    return load_hits_frame(d, threshold)


def partner_map(hits: pd.DataFrame) -> dict:
    """{gene: set of partners above threshold}, symmetric.

    ToxoCEN lists a pair once per direction of its own top-50 construction, so a pair may appear
    under one gene and not the other. Making the map symmetric is deliberate: the question is whether
    co-expression links the two at all, not whose top-50 list it reached.
    """
    out: dict = {}
    a = hits["gene_id_1"].to_numpy()
    b = hits["gene_id_2"].to_numpy()
    for x, y in zip(a, b):
        out.setdefault(x, set()).add(y)
        out.setdefault(y, set()).add(x)
    return out


def _split(cell) -> list:
    if cell is None or (isinstance(cell, float) and not np.isfinite(cell)):
        return []
    return [g for g in str(cell).split(";") if g and g.lower() != "nan"]


def compare_groups(groups: pd.DataFrame, partners: dict, scope: str = "integration_only"
                   ) -> pd.DataFrame:
    """One row per proposed gene: whether co-expression already links it to the group's known members.

    `groups` is the proposal-group table (`known_genes`, `proposed_genes`, `scope`). Rows whose scope
    does not contain `scope` are left out; pass scope="" to use every group.
    """
    rows = []
    sel = groups if not scope else groups[groups["scope"].astype(str).str.contains(scope, na=False)]
    for _, g in sel.iterrows():
        known = set(_split(g.get("known_genes")))
        for gene in _split(g.get("proposed_genes")):
            linked = partners.get(gene, set()) & known
            rows.append({"group": g.get("group"), "label": g.get("label"), "gene_id": gene,
                         "known_members": len(known), "coexpressed_with_known": len(linked),
                         "reached_by_coexpression": bool(linked),
                         "partners": ";".join(sorted(linked))})
    return pd.DataFrame(rows)


def missed_candidates(groups: pd.DataFrame, partners: dict, min_links: int = 3,
                      scope: str = "integration_only") -> pd.DataFrame:
    """Genes co-expressed with many established members that ParaScape did NOT propose.

    The direction that does not flatter us. `min_links` is how many established members a gene must
    be co-expressed with before it counts as a candidate the module should arguably have included.
    """
    rows = []
    sel = groups if not scope else groups[groups["scope"].astype(str).str.contains(scope, na=False)]
    for _, g in sel.iterrows():
        known = set(_split(g.get("known_genes")))
        proposed = set(_split(g.get("proposed_genes")))
        tally: dict = {}
        for k in known:
            for p in partners.get(k, set()):
                if p not in known and p not in proposed:
                    tally[p] = tally.get(p, 0) + 1
        for gene, n in tally.items():
            if n >= min_links:
                rows.append({"group": g.get("group"), "label": g.get("label"), "gene_id": gene,
                             "coexpressed_with_known": n, "known_members": len(known)})
    return pd.DataFrame(rows).sort_values("coexpressed_with_known", ascending=False) \
        if rows else pd.DataFrame(columns=["group", "label", "gene_id", "coexpressed_with_known",
                                           "known_members"])


def summarise(per_gene: pd.DataFrame, missed: pd.DataFrame, threshold: float = TOXOCEN_SIGNIFICANT,
              runs_toxocen: int | None = None, runs_here: int | None = None) -> dict:
    """The numbers the manuscript quotes, with the limits that qualify them attached."""
    n = int(len(per_gene))
    hit = int(per_gene["reached_by_coexpression"].sum()) if n else 0
    return {
        "proposed_genes_tested": n,
        "also_reached_by_coexpression": hit,
        "only_parascape": n - hit,
        "share_only_parascape": (n - hit) / n if n else float("nan"),
        "missed_candidates": int(len(missed)),
        "threshold": threshold,
        "toxocen_top_n": TOXOCEN_TOP_N,
        "runs_toxocen": runs_toxocen,
        "runs_here": runs_here,
        "caveat": ("ToxoCEN publishes only each gene's 50 strongest partners, so 'not reached' means "
                   "'not among that gene's top 50 at score >= %.2f', not 'tested and unrelated'. The "
                   "comparison is therefore a LOWER bound on what co-expression could reach."
                   % threshold),
    }
