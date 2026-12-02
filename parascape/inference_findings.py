"""New label calls that ParaScape is most certain of, each checked against evidence the call never used.

A label call (`methods.label_transfer`) is read from the integrated profile. A call is worth reporting as new
biology when (1) the gene carried no label of that kind and its own product name does not already name the
label, (2) the calibrated confidence is high, and (3) a line of evidence that is NOT an input of the profile
supports it. The profile holds counts of interaction partners, never their identities, and holds no
annotation of orthologues, so these lines are independent of the call:

  partners      crosslinks, IP-MS / pull-downs and Foldseek structural neighbours: how many of the gene's
                measured partners are known members of the called label, against the number expected for a
                random gene with as many partners (hypergeometric P)
  attribute     a categorical attribute read elsewhere (e.g. the Plasmodium orthologue's spatial-proteome
                location): how often the label's known members share the candidate's value, against all genes
  words         the orthologue's product name: words specific to the label's known members (found in at
                least two members' names and much rarer genome-wide) that the candidate's name also carries

Every function takes plain arrays and dictionaries, so the app, the export and the paper figures read the
same numbers (Einar 2026-12-01: figure data are the output of a ParaScape module).

  specific_words        words that mark a label's members' product names
  names_label           whether a product name carries any of those words
  partner_evidence      known members among a gene's measured partners, expected count and P
  attribute_evidence    share of members with the candidate's attribute value, background share and P
  word_evidence         label words carried by an orthologue's product name, with P
  combine_p             Fisher's combination of independent P values
  views_measured        per gene, how many data types measure it
  protein_evidence      per gene, which signs of an expressed, folded protein it has
  low_data_clusters     clusters whose genes carry far less evidence than the rest (not modules)
  bh_q                  Benjamini-Hochberg q values (NaN ignored)
  empirical_q           false-discovery estimate of real support against the shuffled-label null
  orthologue_index      Toxoplasma gene -> Plasmodium genes of the same orthogroup
  rank_findings         filter and rank calls by confidence and independent support
  showcase              the strongest findings to show, one per label kind, uncharacterised genes first
  shuffled_values       the same calls with their predicted values permuted (the null for the support)
  pr_curve              precision-recall curve of a score against known positives
  rate_with_ci          a share with its Wilson 95 % interval
  kegg_category         the KEGG top category of a pathway name ("... (tgo00620)" -> "metabolism")
  group_rates           share of genes with a flag per group, with Wilson 95 % intervals
  texel_motif           the RRL export (TEXEL) motif after the signal peptide
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd
from scipy.stats import chi2, hypergeom

#: words that say nothing about what a protein is (counted once per name; shared with cluster names)
STOP = {"protein", "proteins", "domain", "domains", "containing", "family", "superfamily", "type", "motif",
        "putative", "conserved", "and", "of", "the", "with", "like", "subunit", "repeat", "hypothetical",
        "uncharacterized", "uncharacterised", "unspecified", "product", "fold", "unknown", "function", "related",
        "factor", "complex", "small", "large", "chain", "partial", "precursor", "specific", "associated",
        "pseudogene", "putative", "probable", "non", "for", "in", "to", "on", "by", "kda"}


def _words(text) -> set:
    if not isinstance(text, str):
        return set()
    return {w.lower() for w in re.split(r"[^A-Za-z0-9]+", text) if len(w) > 2 and w.lower() not in STOP
            and not w.isdigit()}


def specific_words(member_texts, background_texts, min_members: int = 2, min_fold: float = 5.0) -> dict:
    """Words found in at least `min_members` of the members' names and at least `min_fold` times more often
    among members than among all names. Returns {word: fold}."""
    mem = [_words(t) for t in member_texts]
    mem = [w for w in mem if w]
    bg = [_words(t) for t in background_texts]
    if not mem or not bg:
        return {}
    mc = pd.Series([w for s in mem for w in s]).value_counts()
    bc = pd.Series([w for s in bg for w in s]).value_counts()
    out = {}
    for w, n in mc.items():
        if n < min_members:
            continue
        fold = (n / len(mem)) / max(bc.get(w, 0) / len(bg), 1 / len(bg))
        if fold >= min_fold:
            out[w] = float(fold)
    return out


def names_label(text, words: dict) -> list:
    """The label words a product name carries (empty: the name does not name the label)."""
    return sorted(_words(text) & set(words))


def partner_evidence(gene: int, members, pairs, n_genes: int) -> dict:
    """Known members among a gene's measured partners.

    :param pairs: index pairs (either order) of one evidence type.
    :param members: indices of the label's known members (the gene itself is ignored).
    :returns: partners (the gene's degree), observed (partners that are members), expected (for a random
        gene with as many partners), P (hypergeometric, at least `observed`), and the member indices hit.
    """
    P = np.asarray(pairs, int).reshape(-1, 2)
    nb = set(P[P[:, 0] == gene, 1].tolist()) | set(P[P[:, 1] == gene, 0].tolist())
    nb.discard(int(gene))
    mem = set(int(i) for i in members) - {int(gene)}
    hit = sorted(nb & mem)
    k, d, M, N = len(hit), len(nb), len(mem), max(int(n_genes) - 1, 1)
    p = float(hypergeom.sf(k - 1, N, M, d)) if d and k else 1.0
    return {"partners": d, "observed": k, "expected": d * M / N, "P": p if d else np.nan, "hit": hit}


def attribute_evidence(value, member_values, background_values) -> dict:
    """How often the label's members share the candidate's attribute value (e.g. the orthologue's measured
    location), against all genes with a value. P is hypergeometric. NaN P when the candidate has no value or
    no member has a value."""
    mv = [v for v in member_values if isinstance(v, str) and v]
    bv = [v for v in background_values if isinstance(v, str) and v]
    if not isinstance(value, str) or not value or not mv or not bv:
        return {"members_with_value": len(mv), "share": np.nan, "background": np.nan, "P": np.nan}
    k = sum(v == value for v in mv)
    K = sum(v == value for v in bv)
    p = float(hypergeom.sf(k - 1, len(bv), K, len(mv))) if k else 1.0
    return {"members_with_value": len(mv), "share": k / len(mv), "background": K / len(bv), "P": p}


def word_evidence(text, words: dict, background_texts) -> dict:
    """Label words in an orthologue's product name. P is the chance that a random name carries at least one
    of the label words (the genome-wide share of names that do); NaN when there is no name."""
    if not isinstance(text, str) or not _words(text) or not words:
        return {"words": [], "P": np.nan}
    hit = names_label(text, words)
    if not hit:
        return {"words": [], "P": 1.0}
    bg = [_words(t) for t in background_texts]
    bg = [s for s in bg if s]
    share = np.mean([bool(s & set(hit)) for s in bg]) if bg else 1.0
    return {"words": hit, "P": float(max(share, 1 / max(len(bg), 1)))}


def combine_p(ps) -> float:
    """Fisher's combination of the P values that exist (NaN ignored); NaN when none does."""
    p = np.asarray([x for x in ps if x == x], float)
    if not len(p):
        return np.nan
    p = np.clip(p, 1e-300, 1.0)
    return float(chi2.sf(-2 * np.log(p).sum(), 2 * len(p)))


def views_measured(blocks: dict) -> np.ndarray:
    """Per gene, how many data types (blocks) hold at least one measured value."""
    cnt = None
    for B in blocks.values():
        B = np.asarray(B, float)
        m = (~np.isnan(B)).any(axis=1) & (np.nan_to_num(B) != 0).any(axis=1)
        cnt = m.astype(int) if cnt is None else cnt + m
    return cnt


#: signs that a gene model encodes an expressed, folded protein (column, test) on the node table
PROTEIN_SIGNS = {"protein detected (MS)": ("protein_detected", None), "domain": ("has_domain", None),
                 "confident structure": ("mean_plddt", 50.0), "expressed": ("expr_max", "q25")}


def protein_evidence(nodes: pd.DataFrame, ms_columns=()) -> pd.DataFrame:
    """Per gene (rows of `nodes`), True/False for each of `PROTEIN_SIGNS`: detected by mass spectrometry in
    any of `ms_columns` (a measured value), an annotated domain, AlphaFold mean pLDDT at least 50, and RNA
    expression (`expr_max`) at or above the genome-wide lower quartile. Plus `signs`, the count."""
    out = pd.DataFrame(index=nodes.index)
    ms = [c for c in ms_columns if c in nodes]
    out["protein detected (MS)"] = nodes[ms].notna().any(axis=1) if ms else False
    out["domain"] = pd.to_numeric(nodes.get("has_domain"), errors="coerce").fillna(0) > 0
    out["confident structure"] = pd.to_numeric(nodes.get("mean_plddt"), errors="coerce") >= 50.0
    e = pd.to_numeric(nodes.get("expr_max"), errors="coerce")
    out["expressed"] = e >= e.quantile(0.25)
    out["signs"] = out[list(PROTEIN_SIGNS)].sum(axis=1)
    return out


def low_data_clusters(partition, measured, max_ratio: float = 0.4, min_genes: int = 20) -> pd.DataFrame:
    """Per cluster: genes, mean of a per-gene evidence count (`measured`, e.g. `protein_evidence`
    signs or `views_measured`), and that mean over the mean of all other clustered genes; `low_data` when
    the ratio is at most `max_ratio`: the cluster is held together by what its genes lack rather than by
    what they share, and is not a module."""
    part = np.asarray(partition)
    meas = np.asarray(measured, float)
    rows = []
    for k in np.unique(part[part >= 0]):
        m = part == k
        rest = float(np.mean(meas[(part >= 0) & ~m]))
        med = float(np.mean(meas[m]))
        rows.append({"cluster": int(k), "genes": int(m.sum()), "mean_evidence": med,
                     "mean_evidence_others": rest, "ratio": med / rest if rest else np.nan})
    T = pd.DataFrame(rows).set_index("cluster")
    T["low_data"] = (T["ratio"] <= max_ratio) & (T["genes"] >= min_genes)
    return T


def orthologue_index(tg_orthogroups, other_orthogroups) -> dict:
    """{index into the first list: indices into the second with the same orthogroup}. Missing or
    'N/A ...' orthogroups never match."""
    def ok(o):
        return isinstance(o, str) and o.startswith("OG")
    by: dict = {}
    for j, o in enumerate(other_orthogroups):
        if ok(o):
            by.setdefault(o, []).append(j)
    return {i: by[o] for i, o in enumerate(tg_orthogroups) if ok(o) and o in by}


def rank_findings(calls: pd.DataFrame, min_confidence: float = 0.8, alpha: float = 0.05) -> pd.DataFrame:
    """Calls that are new, confident and independently supported, best first.

    `calls` has one row per (gene, label class) with: confidence, known (NaN for new), named_by_product
    (bool: the gene's own name already names the label), low_data (bool), and one `P <line>` column per
    evidence line. Adds combined_P (Fisher), lines_tested, lines_supporting (P < alpha) and keeps calls with
    at least one supporting line, ranked by lines_supporting, then combined_P, then confidence."""
    C = calls.copy()
    pcols = [c for c in C.columns if c.startswith("P ")]
    C["lines_tested"] = C[pcols].notna().sum(axis=1)
    C["lines_supporting"] = (C[pcols] < alpha).sum(axis=1)
    C["combined_P"] = [combine_p(r) for r in C[pcols].to_numpy()]
    keep = C["known"].isna() & ~C["named_by_product"].astype(bool) & ~C["low_data"].astype(bool) & \
        (C["confidence"] >= min_confidence)
    C["new_confident"] = keep
    S = C[keep & (C["lines_supporting"] > 0)]
    return S.sort_values(["lines_supporting", "combined_P", "confidence"], ascending=[False, True, False])


def bh_q(p) -> np.ndarray:
    """Benjamini-Hochberg q values of the P values that exist (NaN stays NaN)."""
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = ~np.isnan(p)
    m = int(ok.sum())
    if not m:
        return q
    v = p[ok]
    o = np.argsort(v, kind="stable")
    r = v[o] * m / np.arange(1, m + 1)
    r = np.minimum(np.minimum.accumulate(r[::-1])[::-1], 1.0)
    out = np.empty(m)
    out[o] = r
    q[ok] = out
    return q


def empirical_q(real_p, null_p) -> np.ndarray:
    """For each real combined P, the expected share of false calls among real calls at least as strong:
    (share of null calls with P <= t) x (real calls) / (real calls with P <= t), made monotone (a q value
    against the shuffled-label null). NaN P stays NaN."""
    r = np.asarray(real_p, float)
    nl = np.sort(np.asarray(null_p, float)[~np.isnan(np.asarray(null_p, float))])
    ok = ~np.isnan(r)
    q = np.full(len(r), np.nan)
    if not ok.any() or not len(nl):
        return q
    rv = r[ok]
    o = np.argsort(rv, kind="stable")
    t = rv[o]
    n_real = np.searchsorted(t, t, side="right")
    n_null = np.searchsorted(nl, t, side="right")
    fdr = (n_null / len(nl)) * len(t) / n_real
    fdr = np.minimum(np.minimum.accumulate(fdr[::-1])[::-1], 1.0)
    out = np.empty(len(t))
    out[o] = fdr
    q[ok] = out
    return q


def showcase(findings: pd.DataFrame, kinds: dict, n: int = 4, lines=None, weak=("structure",),
             alpha: float = 0.05) -> pd.DataFrame:
    """The findings to show as evidence panels.

    Only findings supported by at least one line not in `weak` count (weak lines share information with the
    profile, e.g. structural neighbours when fold-alphabet composition is an input). The first panel is the
    best-supported finding overall (most strong lines, then smallest combined P); the others are uncharacterised
    genes, one per label kind (`kinds` {label class: kind}) not yet shown, smallest combined P first; any
    panel left is filled with the next best findings. Each gene is shown once. Returns at most n rows."""
    F = findings.copy()
    pcols = [f"P {k}" for k in (lines or [c[2:] for c in F.columns if c.startswith("P ")])]
    strong = [c for c in pcols if c[2:] not in weak]
    F["strong_lines"] = (F[strong] < alpha).sum(axis=1)
    F = F[F["strong_lines"] > 0].copy()
    F["kind"] = F["label"].map(kinds)
    F = F.sort_values(["strong_lines", "combined_P", "confidence"], ascending=[False, True, False])
    if F.empty:
        return F
    picked = [F.index[0]]
    genes, used = {F.iloc[0]["gene_id"]}, {F.iloc[0]["kind"]}
    U = F[F["uncharacterised"].astype(bool)].sort_values(["combined_P", "confidence"], ascending=[True, False])
    for i, r in U.iterrows():
        if len(picked) >= n:
            break
        if r["kind"] not in used and r["gene_id"] not in genes:
            picked.append(i)
            genes.add(r["gene_id"])
            used.add(r["kind"])
    for i, r in F.iterrows():
        if len(picked) >= n:
            break
        if i not in picked and r["gene_id"] not in genes:
            picked.append(i)
            genes.add(r["gene_id"])
    return F.loc[picked]


def shuffled_values(predicted, groups, seed: int = 0) -> np.ndarray:
    """The predicted values permuted within each group (label class): the same calls, each pointed at a
    random label of the same kind with the same frequencies. The null for the independent support."""
    pred = np.asarray(predicted, object).copy()
    g = np.asarray(groups, object)
    rng = np.random.default_rng(seed)
    for v in pd.unique(g):
        m = np.flatnonzero(g == v)
        pred[m] = pred[rng.permutation(m)]
    return pred


def pr_curve(score, positive) -> pd.DataFrame:
    """Precision and recall at every score threshold (highest score first), with the threshold."""
    s = np.asarray(score, float)
    y = np.asarray(positive, bool)
    ok = ~np.isnan(s)
    s, y = s[ok], y[ok]
    o = np.argsort(-s, kind="stable")
    s, y = s[o], y[o]
    tp = np.cumsum(y)
    k = np.arange(1, len(y) + 1)
    last = np.r_[s[1:] != s[:-1], True]                     # one point per distinct threshold
    return pd.DataFrame({"threshold": s[last], "recall": tp[last] / max(y.sum(), 1), "precision": tp[last] / k[last]})


def rate_with_ci(k: int, n: int) -> tuple:
    """A share k/n with its Wilson 95 % interval (NaN for n = 0)."""
    if n <= 0:
        return (np.nan, np.nan, np.nan)
    z = 1.959964
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (p, max(c - h, 0.0), min(c + h, 1.0))


#: the ASP5 cleavage / export (TEXEL) motif RRLxx (Coffey et al. 2015; Curt-Varesano et al. 2016)
TEXEL = re.compile(r"RRL..")


def texel_motif(sequence, start: int = 20, end: int = 150) -> bool:
    """Whether the TEXEL motif RRLxx lies between residues `start` and `end` (after a typical signal
    peptide, where exported dense-granule proteins carry it)."""
    if not isinstance(sequence, str):
        return False
    return bool(TEXEL.search(sequence[start:end]))


def kegg_category(pathway) -> str:
    """KEGG top category from the map number in a pathway name: 00xxx-01xxx metabolism, 02xxx and 04010-04080
    environmental information processing, 03xxx and 04120-04141 genetic information processing, other 04xxx
    cellular processes / organismal systems, 05xxx human diseases; "" when there is no map number."""
    m = re.search(r"(\d{5})\)?\s*$", str(pathway))
    if not m:
        return ""
    k = int(m.group(1))
    if k < 2000:
        return "metabolism"
    if k < 3000 or 4010 <= k <= 4080:
        return "environmental information processing"
    if k < 4000 or 4120 <= k <= 4141:
        return "genetic information processing"
    if k < 5000:
        return "cellular processes"
    return "human diseases"


def group_rates(flags: pd.DataFrame, groups: dict) -> pd.DataFrame:
    """For each flag column (True/False, NaN = not measured) and group {name: boolean mask}: genes measured,
    genes with the flag, the share and its Wilson 95 % interval."""
    rows = []
    for col in flags.columns:
        v = flags[col]
        for g, m in groups.items():
            x = v[np.asarray(m, bool)].dropna().astype(bool)
            p, lo, hi = rate_with_ci(int(x.sum()), int(len(x)))
            rows.append({"flag": col, "group": g, "measured": int(len(x)), "with_flag": int(x.sum()),
                         "share": p, "lo": lo, "hi": hi})
    return pd.DataFrame(rows)
