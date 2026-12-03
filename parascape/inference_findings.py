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
  average_precision_ci  average precision with a bootstrap interval, and the chance rate
  rate_with_ci          a share with its Wilson 95 % interval
  kegg_category         the KEGG top category of a pathway name ("... (tgo00620)" -> "metabolism")
  group_rates           share of genes with a flag per group, with Wilson 95 % intervals
  type_blocks           the prepared blocks grouped by data type (for single-type models)
  type_measurements     per gene and data type, how many values were actually measured
  value_confidence      calibrated chance that a gene carries a given value, from any label model
  integration_only      confident integrated calls that no single data type supports
  types_reaching        per call, how many single data types reach the called value on their own
  proposal_groups       clusters of known biology holding proposed new members (clustering and labels agree)
  group_edges           network edges of a gene group: profile neighbours and known pairs
  pick_groups           the groups to show, one per label class
  label_terms           annotation words or symbols that already imply a label value
  poorly_annotated      no symbol and a hypothetical, domain-only or putative product
  annotation_verdict    validated / likely wrong / supported / questioned / new against the ToxoDB annotation
  compartment_groups    compartments a piece of annotation text names
  novelty_class         experimentally known / computationally predicted / new, from ToxoDB annotation
  novelty_layer         the layered novelty class of a call: annotated in ToxoDB / inferable by orthology /
                        implied by domains / in another database / in the literature only / not found anywhere
  orthology_support     whether an annotated orthologue or paralogue already carries the call
  domain_support        whether the protein's own InterPro/Pfam domains imply it
  database_support      whether KEGG, an EC number or a UniProt/InterPro GO term already carries it
  literature_support    whether a paper says it although the annotation does not
  texel_motif           the RRL export (TEXEL) motif after the signal peptide
  permuted_labels       known labels permuted among labelled genes (the size-preserving null)
  size_matched_p        permutation P of a call's score against the same value's null scores
  label_specificity     members, share of the scored genes, bits, chance rate of each value
  chance_corrected      probability of being right beyond a random value of the same size
  calibrated_correct    probability a call is right (per-value isotonic shrunk to the class, bootstrap CI)
  crossfit_correct      the same for known genes, out of fold (reliability curves)
  reliability_curve     observed share right per bin of predicted probability, Wilson intervals
  calibration_error     Brier score, expected calibration error, AUC
  ks_uniform            Kolmogorov-Smirnov test of P values against uniform
  headline_counts       the figures' headline tallies recounted under each certainty cutoff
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


def average_precision_ci(score, positive, n_boot: int = 500, seed: int = 0) -> dict:
    """Average precision (the area under the precision-recall curve) of `score` against the known
    positives, with a percentile bootstrap interval over the scored genes, and the chance rate a random
    ranking would reach (the share of positives). A single average precision hides how few positives it
    rests on; the interval is what a reader needs to judge it.
    """
    from sklearn.metrics import average_precision_score
    y = np.asarray(positive, bool)
    x = np.asarray(score, float)
    ok = np.isfinite(x)
    x, y = x[ok], y[ok]
    ap = float(average_precision_score(y, x)) if y.any() and not y.all() else float("nan")
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(int(n_boot)):
        i = rng.integers(0, len(x), len(x))
        if y[i].any() and not y[i].all():
            draws.append(average_precision_score(y[i], x[i]))
    lo, hi = (float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))) if draws else (np.nan, np.nan)
    return {"average_precision": ap, "lo": lo, "hi": hi, "chance": float(y.mean()),
            "genes": int(len(x)), "positives": int(y.sum()), "boot": len(draws)}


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


# ---------------------------------------------------------------------------------------- integration
#: the data types a single-type model is trained on: {type: blocks of `cluster_all.Result.blocks`}
DATA_TYPES = {"RNA-seq": ("rna_centred", "rna_contrasts", "transcript"),
              "ribosome profiling": ("translation",),
              "protein abundance": ("protein_abundance",),
              "modifications": ("modification",),
              "interaction partners": ("interaction",),
              "sequence and structure": ("sequence", "structure_computed", "structure_measured", "domain", "esm",
                                         "secondary_structure", "3di"),
              "conservation": ("conservation",),
              # Added 2026-12-03 (Einar): two features of their own, so a model can be asked what
              # each one is worth on its own and the benchmark cannot quietly miss them.
              "between-strain variation": ("strain_variation",),
              "lineage breadth": ("lineage",)}


def type_blocks(blocks: dict, types: dict | None = None) -> dict:
    """{data type: {block: array}} for the types that have at least one block in `blocks`."""
    types = DATA_TYPES if types is None else types
    out = {}
    for t, names in types.items():
        sub = {b: blocks[b] for b in names if b in blocks}
        if sub:
            out[t] = sub
    return out


def type_measurements(nodes: pd.DataFrame, views: dict, blocks: dict | None = None,
                      types: dict | None = None) -> pd.DataFrame:
    """Per gene (rows of `nodes`) and data type, how many values were actually measured.

    This is the evidence behind a single-type model's confidence: a type that measured nothing for a gene
    tells that gene's model nothing, however certain the model sounds. `views` is `cluster_all.Result.views`
    ({view: columns of the gene table}); a view that is not columns of the table (an extra view, empty
    column list) is counted from its prepared block in `blocks`: its full width where the gene is covered
    and zero where it is not, since such a view is all-or-nothing per gene. Columns are the data types of
    `types` (default `DATA_TYPES`) that have at least one view, plus "all", the sum over them.
    """
    types = DATA_TYPES if types is None else types
    out = {}
    for t, names in types.items():
        cnt = None
        for v in names:
            if v not in views:
                continue
            cols = [c for c in views[v] if c in nodes.columns]
            if cols:
                n = nodes[cols].notna().sum(axis=1).to_numpy(float)
            elif blocks is not None and v in blocks:
                B = np.asarray(blocks[v], float)
                n = (~np.isnan(B)).any(axis=1).astype(float) * B.shape[1]
            else:
                continue
            cnt = n if cnt is None else cnt + n
        if cnt is not None:
            out[t] = cnt
    M = pd.DataFrame(out, index=nodes.index)
    M["all"] = M.sum(axis=1)
    return M


def value_confidence(proba, classes, labels, oof_mask, values) -> np.ndarray:
    """Calibrated chance that each gene carries `values[g]` (one value per gene), from a label model's class
    probabilities. One isotonic map is fitted on every (known gene, class) pair, out of fold: the
    probability the model gave the class against whether the gene carries it. Unlike the confidence of the
    top call, this is defined for any value, so models trained on different data can be compared on the
    same call. NaN where the value is not a class of the model or the value is missing."""
    from sklearn.isotonic import IsotonicRegression
    P = np.asarray(proba, float)
    cls = [str(c) for c in classes]
    y = np.array([str(v) if pd.notna(v) else None for v in pd.Series(labels, dtype=object)], object)
    k = np.asarray(oof_mask, bool) & np.array([v is not None for v in y])
    x = P[k].ravel()
    t = np.array([[yy == c for c in cls] for yy in y[k]], bool).ravel()
    iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(x, t)
    out = np.full(len(P), np.nan)
    pos = {c: j for j, c in enumerate(cls)}
    vals = [str(v) if pd.notna(v) else None for v in pd.Series(values, dtype=object)]
    rows = [i for i, v in enumerate(vals) if v in pos]
    if rows:
        out[rows] = iso.predict(P[rows, [pos[vals[i]] for i in rows]])
    return out


def integration_only(all_conf, single_conf: pd.DataFrame, min_all: float = 0.8, max_single: float = 0.5) -> np.ndarray:
    """Calls the integrated model makes with confidence >= `min_all` while every single-type model gives the
    same value < `max_single` (columns of `single_conf`, NaN counts as below): visible only by merging data."""
    a = np.asarray(all_conf, float)
    best = np.nanmax(np.where(np.isnan(single_conf.to_numpy(float)), -1.0, single_conf.to_numpy(float)), axis=1)
    return (a >= min_all) & (best < max_single)


def types_reaching(single_conf: pd.DataFrame, min_conf: float = 0.5) -> np.ndarray:
    """Per call, how many single data types reach the called value on their own (confidence at least
    `min_conf`; NaN counts as not reaching it).

    This is the redundancy of a call across the data: 0 means no single type sees it and only the
    integrated profile does (`integration_only`), 1 means one type would have been enough, and a high
    count means many types agree and nothing had to be merged to find it.
    """
    X = single_conf.to_numpy(float)
    return (np.where(np.isnan(X), -1.0, X) >= min_conf).sum(axis=1)


def proposal_groups(partition, labels, proposals: pd.DataFrame, min_known: int = 3) -> pd.DataFrame:
    """Clusters of known biology that contain proposed new members.

    `proposals` has one row per proposed call (gene index `gene`, `value`). A group is (cluster, value) where
    the value is the cluster's most enriched known value (`cluster_evidence.cluster_majority`), so the
    clustering and the label model agree. Returns cluster, value, known (members of the value in the
    cluster), proposed, enrichment (the value's fold in the cluster over all labelled genes) and the gene
    indices, largest proposed count first."""
    from .cluster_evidence import cluster_majority
    part = np.asarray(partition)
    y = np.asarray(pd.Series(labels, dtype=object).where(pd.notna(pd.Series(labels, dtype=object)), None), object)
    M = cluster_majority(part, y, min_labelled=min_known)
    rows = []
    for k, r in M.iterrows():
        if r["carriers"] < min_known:
            continue
        p = proposals[(part[proposals["gene"].to_numpy()] == k) & (proposals["value"].astype(str) == str(r["value"]))]
        if not len(p):
            continue
        known = np.flatnonzero((part == k) & np.array([str(v) == str(r["value"]) for v in y]))
        rows.append({"cluster": int(k), "value": r["value"], "known": int(len(known)), "proposed": int(len(p)),
                     "enrichment": float(r["fold"]), "known_genes": known.tolist(),
                     "proposed_genes": p["gene"].astype(int).tolist()})
    G = pd.DataFrame(rows)
    return G.sort_values(["proposed", "enrichment"], ascending=False).reset_index(drop=True) if len(G) else G


def group_edges(genes, embedding, rows, k: int = 5, pairs: dict | None = None) -> pd.DataFrame:
    """Edges of a gene group for a network drawing: each gene to its `k` most similar group members in the
    integrated profile (cosine; `embedding` rows are the genes `rows`), plus known pairs inside the group
    ({kind: index pairs}). Returns a, b, kind, weight (cosine similarity for profile edges, 1 otherwise)."""
    genes = [int(g) for g in genes]
    rp = {int(r): i for i, r in enumerate(rows)}
    have = [g for g in genes if g in rp]
    out = []
    if len(have) > 1:
        U = _unit_rows(np.asarray(embedding, float)[[rp[g] for g in have]])
        S = U @ U.T
        np.fill_diagonal(S, -np.inf)
        seen = set()
        for i, g in enumerate(have):
            for j in np.argsort(-S[i])[:min(k, len(have) - 1)]:
                e = tuple(sorted((g, have[j])))
                if e not in seen:
                    seen.add(e)
                    out.append({"a": e[0], "b": e[1], "kind": "profile", "weight": float(S[i, j])})
    gs = set(genes)
    for kind, P in (pairs or {}).items():
        for a, b in np.asarray(P, int).reshape(-1, 2):
            if a in gs and b in gs and a != b:
                out.append({"a": int(min(a, b)), "b": int(max(a, b)), "kind": kind, "weight": 1.0})
    E = pd.DataFrame(out, columns=["a", "b", "kind", "weight"])
    return E.drop_duplicates(["a", "b", "kind"]).reset_index(drop=True)


def _unit_rows(E):
    n = np.linalg.norm(E, axis=1, keepdims=True)
    return E / np.where(n > 0, n, 1)


def pick_groups(groups: pd.DataFrame, n: int = 3, min_proposed: int = 1, min_enrichment: float = 1.0,
                by: str = "proposed") -> pd.DataFrame:
    """The groups to show: at most one per label class, among groups whose value is at least
    `min_enrichment` times enriched in its cluster; the largest `by` count first (e.g. "proposed" or
    "proposed_poorly_annotated"), then the highest enrichment."""
    G = groups[(groups["proposed"] >= min_proposed) & (groups["enrichment"] >= min_enrichment)]
    G = G.sort_values([by, "enrichment"], ascending=False)
    return G.groupby("label", sort=False).head(1).head(n)


# ---------------------------------------------------------------------------------------- novelty
#: GO evidence codes that rest on experiments or curator judgement, and those that rest on computation only
GO_EXPERIMENTAL = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP", "TAS", "IC"}
GO_COMPUTATIONAL = {"IEA", "ISS", "ISO", "ISA", "ISM", "IBA", "RCA", "IGC", "IKR", "IRD"}
NOVELTY_CLASSES = ("experimentally known", "computationally predicted", "new")
#: words in a product name that mark it as a prediction rather than a characterised protein
PREDICTED_WORDS = re.compile(r"\b(putative|probable|predicted|possible|-like|like|domain[- ]containing|family)\b", re.I)
#: compartment keywords (lower case; a leading "\b" pattern is a regular expression on symbols)
COMPARTMENT_TERMS = {
    "dense granule": ["dense granule", r"\bgra\d", r"\bmag1\b", "ntpase", "nucleoside triphosphate hydrolase",
                      "cyst wall", "matrix antigen"], "rhoptr": ["rhoptr", r"\brop\d", r"\bron\d"],
    "microneme": ["microneme", r"\bmic\d"], "apicoplast": ["apicoplast"], "mitochondri": ["mitochondri", "cytochrome c", "cytochrome b", "atp synthase", "ubiquinol", "nadh dehydrogenase",
                    "succinate dehydrogenase", "mc family", "mitochondrial carrier", r"\btim\d", r"\btom\d"],
    "nucle": [r"\bnucle(us|ar|ol)"], "er": ["endoplasmic reticulum", r"\ber\b"], "golgi": ["golgi"],
    "imc": ["inner membrane complex", r"\bimc\d", "alveolin", "suture", "basal complex", r"\bimc\b"], "apical": ["apical", "conoid"], "pm": ["plasma membrane"],
    "cytosol": ["cytosol", "cytoplasm"], "proteasome": ["proteasome"], "ribosom": ["ribosom"],
    "pvm": ["parasitophorous vacuol", r"\bgra\d"], "tubulin": ["tubulin", "microtubule"]}
HOST_TERMS = ["dense granule", "rhoptr", "microneme", "parasitophorous vacuol", "host cell", r"\bgra\d", r"\brop\d",
              r"\bron\d", r"\bmic\d", r"\bsag\d", r"\bsrs\d", "tgist", "myr1"]
#: enzyme words per EC class (first digit)
EC_WORDS = {"1": ["oxidoreductase", "dehydrogenase", "reductase", "oxidase", "peroxidase", "oxygenase"],
            "2": ["transferase", "kinase", "synthase", "polymerase"],
            "3": ["hydrolase", "protease", "peptidase", "phosphatase", "esterase", "lipase", "nuclease",
                  "ase domain"],
            "4": ["lyase", "decarboxylase", "aldolase", "dehydratase", "hydratase"],
            "5": ["isomerase", "mutase", "epimerase", "racemase"],
            "6": ["ligase", "synthetase", "carboxylase"]}


def _has(text, term) -> bool:
    if not isinstance(text, str):
        return False
    t = text.lower()
    return bool(re.search(term, t)) if term.startswith("\\b") else term in t


def label_terms(kind: str, value, member_words=()) -> list:
    """Words or symbol patterns whose presence in a gene's annotation already implies `value` of label
    kind `kind` ("compartment", "complex", "pathway", "interaction module", "enzyme class", "host-facing").
    Compartments and host-facing use the curated lists above; complexes, pathways and modules use the words
    of the value name (before any parenthesis) plus `member_words` (`specific_words` of the members' names);
    an enzyme class uses its enzyme words."""
    v = str(value).lower()
    if kind == "compartment":
        out = []
        base = v.split(" - ")[0].strip()
        for key, terms in COMPARTMENT_TERMS.items():
            if base.startswith(key) or (key == "er" and base in ("er", "er 2")) or (key == "pm" and base.startswith("pm")):
                out += terms
        return out
    if kind == "host-facing":
        return list(HOST_TERMS)
    if kind == "enzyme class":
        d = re.sub(r"\D", "", v)[:1]
        return list(EC_WORDS.get(d, []))
    head = re.sub(r"\(.*", "", v)
    head = re.sub(r"module \d+", "", head)
    words = [w for w in re.split(r"[^a-z0-9]+", head) if len(w) > 3 and w not in STOP]
    return sorted(set(words) | {str(w).lower() for w in member_words})


def novelty_class(kind: str, value, product=None, gene_name=None, go=None, ec_numbers=None, papers: int = 0,
                  member_words=()) -> tuple:
    """Whether a call is already known from the gene's ToxoDB annotation, and on what evidence.

    :param go: GO annotations of the gene, rows of (ontology, term name, evidence code).
    :param ec_numbers: the gene's EC numbers as text ("2.7.11.1; 3.1.3.16") or None.
    :param papers: papers that localise or phenotype the gene (ParaScape literature counts).
    :returns: (class, reason). Classes: "experimentally known" (a GO term with an experimental code implies
        the value, or the gene has a paper and a characterised name implying it, or a non-predicted named
        product implies it); "computationally predicted" (only computational GO codes, a "putative"/"-like"/
        "domain-containing" product, or an EC number implies it); "new" (nothing implies it).
    """
    terms = label_terms(kind, value, member_words)
    go = [] if go is None else list(go)
    cc_only = kind in ("compartment", "host-facing")
    hits = [(o, n, e) for o, n, e in go if (not cc_only or str(o).lower().startswith("cellular"))
            and any(_has(n, t) for t in terms)]
    if any(str(e).upper() in GO_EXPERIMENTAL for _, _, e in hits):
        return "experimentally known", "GO, experimental evidence"
    name_hit = any(_has(gene_name, t) for t in terms if t.startswith("\\b")) or any(_has(product, t) for t in terms)
    ec_hit = False
    if kind == "enzyme class" and isinstance(ec_numbers, str):
        d = re.sub(r"\D", "", str(value))[:1]
        ec_hit = any(x.strip().startswith(f"{d}.") for x in re.split(r"[;,|]", ec_numbers))
    if name_hit:
        predicted = bool(PREDICTED_WORDS.search(str(product))) if isinstance(product, str) else True
        named = isinstance(gene_name, str) and gene_name not in ("", "N/A", "nan")
        if (not predicted and named) or (papers > 0 and not predicted):
            return "experimentally known", "characterised product name"
        return "computationally predicted", "predicted product name"
    if hits:
        return "computationally predicted", "GO, computational evidence"
    if ec_hit:
        return "computationally predicted", "EC number"
    return "new", ""


def poorly_annotated(product, gene_name=None) -> bool:
    """True for a gene whose annotation says little: no gene symbol and a product that is hypothetical,
    unknown, or only a domain, family or putative name."""
    named = isinstance(gene_name, str) and gene_name not in ("", "N/A", "nan") and not gene_name.startswith("TGME49_")
    if named:
        return False
    if not isinstance(product, str) or not product.strip():
        return True
    return bool(re.search(r"hypothetical|unknown|unspecified|domain[- ]containing|family|putative|conserved", product, re.I))


# ---------------------------------------------------------------------------------------- annotation verdict
#: verdict classes of a call against the existing annotation (Einar 2026-12-02)
VERDICTS = ("validated", "likely wrong", "supported", "questioned", "new")
#: compartment groups that do not contradict each other (a call in one, an annotation in another)
_COMPATIBLE = [{"dense granule", "pvm"}, {"apical", "imc", "tubulin"}, {"er", "golgi"}, {"proteasome", "cytosol"},
               {"ribosom", "cytosol"}]
#: compartments a host-facing protein cannot sit in only (an experimental annotation there contradicts the call)
_INTRACELLULAR_ONLY = {"mitochondri", "apicoplast", "ribosom", "proteasome", "nucle"}


def compartment_groups(text) -> set:
    """The parasite compartment groups (`COMPARTMENT_TERMS` keys except the generic cytosol) that a text names.
    Host-cell terms ("host cell nucleus") and the generic "apical part of cell" name none."""
    if not isinstance(text, str) or re.search(r"\bhost\b|apical part of cell", text, re.I):
        return set()
    return {k for k, terms in COMPARTMENT_TERMS.items() if k != "cytosol" and any(_has(text, t) for t in terms)}


def _group_of(value) -> set:
    base = str(value).lower().split(" - ")[0].strip()
    out = set()
    for key in COMPARTMENT_TERMS:
        if base.startswith(key) or (key == "er" and base in ("er", "er 1", "er 2")) or (key == "pm" and base.startswith("pm")):
            out.add(key)
    return out


def _compatible(a: set, b: set) -> bool:
    if a & b:
        return True
    return any((a & s) and (b & s) for s in _COMPATIBLE)


def annotation_verdict(kind: str, value, products=(), gene_name=None, go=(), comments=(), ec_numbers=None,
                       member_words=()) -> tuple:
    """How a label call stands against the gene's existing ToxoDB annotation, weighted by its basis.

    :param products: (product, evidence code, assigned by) rows (ToxoDB table AllProducts).
    :param go: (ontology, term name, evidence code) rows (GOTerms).
    :param comments: (headline, PubMed IDs) rows (UserComments); a comment with a PubMed ID is experimental.
    :returns: (verdict, basis, reason). Verdicts: "validated" (an experimental annotation agrees), "likely wrong"
        (an experimental annotation names another value of the same kind), "supported" (a computational
        annotation agrees), "questioned" (a computational annotation disagrees), "new" (nothing says either).
        Experimental evidence outranks computational; within a basis, agreement outranks disagreement.
        Disagreement is read for compartments (another compartment group), host-facing calls (a non-secretory
        compartment) and enzyme classes (an EC number of another class only).
    """
    terms = label_terms(kind, value, member_words)
    cc_only = kind in ("compartment", "host-facing")
    called = _group_of(value) if kind == "compartment" else set()
    ev = []                                     # (basis, agrees, disagrees, source)
    for p, code, _by in products:
        if not isinstance(p, str) or re.search(r"hypothetical|unspecified product", p, re.I):
            continue
        basis = "experimental" if str(code).upper() in GO_EXPERIMENTAL else "computational"
        ev.append((basis, p, "product"))
    if isinstance(gene_name, str) and gene_name not in ("", "N/A", "nan"):
        ev.append(("computational", gene_name, "gene name"))
    for o, n, code in go:
        if cc_only and not str(o).lower().startswith("cellular"):
            continue
        ev.append(("experimental" if str(code).upper() in GO_EXPERIMENTAL else "computational", n, "GO"))
    for h, pm in comments:
        has_pm = isinstance(pm, str) and pm.strip() not in ("", "N/A", "nan")
        ev.append(("experimental" if has_pm else "computational", h, "user comment"))
    found = {}
    for basis, text, src in ev:
        agree = any(_has(text, t) for t in terms)
        disagree = False
        if not agree and kind == "compartment" and called:
            g = compartment_groups(text)
            agree = bool(g) and _compatible(g, called)          # a compatible compartment supports the call
            disagree = bool(g) and not agree
        elif not agree and kind == "host-facing":
            g = compartment_groups(text)
            disagree = bool(g) and g <= _INTRACELLULAR_ONLY
        if agree:
            found.setdefault((basis, "agree"), src)
        elif disagree:
            found.setdefault((basis, "disagree"), src)
    if kind == "enzyme class" and isinstance(ec_numbers, str):
        d = re.sub(r"\D", "", str(value))[:1]
        ecs = [x.strip() for x in re.split(r"[;,|]", ec_numbers) if re.match(r"\d\.", x.strip())]
        if any(x.startswith(f"{d}.") for x in ecs):
            found.setdefault(("computational", "agree"), "EC number")
        elif ecs:
            found.setdefault(("computational", "disagree"), "EC number")
    for key, verdict in ((("experimental", "agree"), "validated"), (("experimental", "disagree"), "likely wrong"),
                         (("computational", "agree"), "supported"), (("computational", "disagree"), "questioned")):
        if key in found:
            return verdict, key[0], found[key]
    return "new", "", ""
# ---------------------------------------------------------------------------------------- novelty layers
# Einar, 2026-12-03: "and all these new nodes are new annotations not found anywhere else?" `annotation_verdict`
# answers a narrower question: "new" there means the ToxoDB annotation of THIS gene says neither yes nor no.
# A call can still be recoverable by anyone with an orthologue table, a domain scan, another database or the
# literature, and such a call is not new biology. These functions take the four checks one at a time, so each
# one's cost can be reported, and `novelty_layer` puts a call in the first class that explains it.
#: the layered novelty classes, most recoverable first (the last one is a call nothing outside our data reaches)
NOVELTY_LAYERS = ("annotated in ToxoDB", "inferable by orthology", "implied by domains",
                  "in another database", "in the literature only", "not found anywhere")


def _head(value) -> str:
    """A label value without its parenthesised suffix, lower case ("RNA polymerase (tgo03020)" -> the name)."""
    return re.sub(r"\(.*", "", str(value)).strip().lower()


def value_agrees(kind: str, value, other) -> bool:
    """Whether `other`, a value of the SAME label kind read somewhere else (an orthologue's niche, a
    complex copied by orthology, a KEGG pathway), says the same thing as the called `value`.
    Compartments agree when their compartment groups are compatible (`_compatible`); every other kind
    when the names match once a parenthesised identifier is dropped."""
    if other is None or (isinstance(other, float) and other != other) or str(other).strip() in ("", "nan", "N/A"):
        return False
    if kind in ("compartment", "host-facing"):
        a, b = _group_of(value) or compartment_groups(value), compartment_groups(other)
        if a and b:
            return _compatible(a, b)
    return _head(value) == _head(other)


def text_implies(kind: str, value, text, member_words=()) -> bool:
    """Whether a piece of free text (a domain description, an orthologue's product name, a sentence from a
    paper) already names the called value, by the same word rules `novelty_class` uses."""
    terms = label_terms(kind, value, member_words)
    if any(_has(text, t) for t in terms):
        return True
    if kind == "compartment":
        g, called = compartment_groups(text), _group_of(value)
        return bool(g and called and _compatible(g, called))
    return False


def orthology_support(kind: str, value, ortho_values=(), ortho_texts=(), member_words=()) -> str:
    """Whether the call follows from an annotated orthologue or paralogue, and how (""  when it does not).

    :param ortho_values: values of the same label kind carried elsewhere in the gene's family: the known
        label of another gene of its OrthoMCL orthogroup, a niche transferred from orthologues
        (`ortholopit_label`), a complex or module copied by orthology, an EC number from OrthoMCL.
        Pass (source, value) pairs to have the source named in the reason.
    :param ortho_texts: free text of the orthologues themselves, e.g. the Plasmodium orthologue's product
        name or its spatial-proteome location, as (source, text) pairs or plain strings.
    """
    for src, v in _pairs_of(ortho_values):
        if value_agrees(kind, value, v):
            return f"{src}: {v}"
    for src, t in _pairs_of(ortho_texts):
        if text_implies(kind, value, t, member_words):
            return f"{src}: {t}"
    return ""


def _pairs_of(items):
    """(source, value) pairs from either pairs or plain values (an unnamed source is called "elsewhere")."""
    out = []
    for it in items or ():
        if isinstance(it, (tuple, list)) and len(it) == 2:
            out.append((str(it[0]), it[1]))
        else:
            out.append(("elsewhere", it))
    return out


def domain_support(kind: str, value, domain_texts=(), shared_members: int = 0, min_shared: int = 2,
                   member_words=()) -> str:
    """Whether the call follows from the protein's own domain content: an InterPro or Pfam description that
    names the called value, or a domain shared with at least `min_shared` known members of that value
    (`shared_members` counts those members). Returns the reason, or "" when the domains say nothing."""
    for src, t in _pairs_of(domain_texts):
        if text_implies(kind, value, t, member_words):
            return f"{src}: {t}"
    if shared_members >= min_shared:
        return f"a domain shared with {shared_members} known members"
    return ""


def database_support(kind: str, value, db_values=(), db_texts=(), member_words=()) -> str:
    """Whether another database already carries the call: a KEGG orthology pathway assignment, an EC number,
    or a GO term imported from UniProt or InterPro. Same arguments as `orthology_support`."""
    for src, v in _pairs_of(db_values):
        if value_agrees(kind, value, v):
            return f"{src}: {v}"
    for src, t in _pairs_of(db_texts):
        if text_implies(kind, value, t, member_words):
            return f"{src}: {t}"
    return ""


def literature_support(kind: str, value, lit_values=(), lit_texts=(), member_words=()) -> str:
    """Whether a paper already says it, even though the annotation does not: a compartment or host-facing
    verdict curated from papers, or a sentence extracted from one that names the called value."""
    for src, v in _pairs_of(lit_values):
        if value_agrees(kind, value, v):
            return f"{src}: {v}"
    for src, t in _pairs_of(lit_texts):
        if text_implies(kind, value, t, member_words):
            return f"{src}: {t}"
    return ""


def novelty_layer(verdict: str, orthology: str = "", domains: str = "", database: str = "",
                  literature: str = "") -> tuple:
    """The layered novelty class of one call: the first of `NOVELTY_LAYERS` that explains it, with its reason.

    `verdict` is `annotation_verdict`'s verdict; anything but "new" means the gene's own ToxoDB annotation
    already speaks to the call. The other four arguments are the reasons returned by the four checks above
    (empty when that check found nothing). "not found anywhere" means all four found nothing, which is as
    far as these sources can go: it is not a claim that no paper anywhere says it.
    """
    if str(verdict) != "new":
        return "annotated in ToxoDB", f"annotation_verdict: {verdict}"
    for layer, reason in (("inferable by orthology", orthology), ("implied by domains", domains),
                          ("in another database", database), ("in the literature only", literature)):
        if reason:
            return layer, reason
    return "not found anywhere", ""



# ---------------------------------------------------------------------------------------- certainty of a call
# Einar 2026-12-02: keep every call and give each one a certainty that is comparable across label classes.
# `confidence` (methods.label_transfer) is calibrated on all known genes of one class at once, so a class with
# a few giant values (an interaction module holding most of its known genes, the toxoplasmosis disease map,
# the first EC digit) is "confident" by being big. These functions give, per call: a probability of being
# right calibrated on held-out known genes per class AND per called value, a P value against a null that keeps
# every value's size (labels permuted among the known genes, the transfer rerun), how specific the value is,
# and the probability of being right beyond what a random value of the same size would reach.

def permuted_labels(labels, seed: int = 0) -> np.ndarray:
    """The known labels permuted among the genes that carry one (unknown genes stay unknown): every value keeps
    its size and the set of labelled genes is unchanged; only which gene carries which value is random."""
    y = np.array(pd.Series(labels, dtype=object).where(pd.notna(pd.Series(labels, dtype=object)), None), object)
    k = np.flatnonzero(np.array([v is not None for v in y]))
    out = y.copy()
    out[k] = y[np.random.default_rng(seed).permutation(k)]
    return out


def size_matched_p(observed, values, null_scores: dict) -> np.ndarray:
    """Upper-tail permutation P of each observed score against the null scores of the SAME value,
    (1 + #null >= observed) / (1 + #null). `null_scores` {value: 1-D array of the scores genes reached for that
    value when the labels were permuted (`permuted_labels`)}; a large value reaches high scores by chance too,
    so it gets no credit for its size. NaN where a value has no null or the score is missing."""
    s = np.asarray(observed, float)
    vals = [str(v) for v in values]
    out = np.full(len(s), np.nan)
    srt = {str(k): np.sort(np.asarray(v, float)[~np.isnan(np.asarray(v, float))]) for k, v in null_scores.items()}
    for i, (x, v) in enumerate(zip(s, vals)):
        nl = srt.get(v)
        if nl is None or not len(nl) or np.isnan(x):
            continue
        ge = len(nl) - np.searchsorted(nl, x, side="left")
        out[i] = (1 + ge) / (1 + len(nl))
    return out


def label_specificity(labels, values, n_scored: int | None = None) -> pd.DataFrame:
    """How specific each called value is. Per value: known members, their share of the scored genes
    (`n_scored`, default every gene in `labels`), the information content -log2(share) in bits, and the share
    among the genes of this class that carry any label (the precision of naming genes at random with this
    value's frequency: the chance rate for `chance_corrected`)."""
    y = pd.Series(labels, dtype=object)
    known = y[y.notna()].astype(str)
    n = len(y) if n_scored is None else int(n_scored)
    cnt = known.value_counts()
    rows = []
    for v in pd.unique(pd.Series([str(x) for x in values])):
        m = int(cnt.get(v, 0))
        share = m / n if n else np.nan
        rows.append({"value": v, "members": m, "label_share_genome": share,
                     "label_information_bits": -np.log2(share) if share > 0 else np.nan,
                     "label_share_labelled": m / len(known) if len(known) else np.nan})
    return pd.DataFrame(rows).set_index("value")


def chance_corrected(p_correct, chance) -> np.ndarray:
    """(p - chance) / (1 - chance), floored at 0: the probability of being right beyond what a random value of
    the same size would reach (0 = no better than naming genes by the value's frequency, 1 = certainly right).
    The same correction as Cohen's kappa, applied to one call."""
    p = np.asarray(p_correct, float)
    c = np.asarray(chance, float)
    return np.clip((p - c) / np.clip(1 - c, 1e-9, None), 0, 1)


def _iso_steps(raw, right):
    """Isotonic map of score -> right, returned as predict(r) -> (rate of the step r falls in, genes in it)."""
    from sklearn.isotonic import IsotonicRegression
    iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(raw, right)
    lev, size = np.unique(np.round(iso.predict(raw), 12), return_counts=True)
    nb = dict(zip(lev, size))

    def predict(r):
        f = iso.predict(np.asarray(r, float))
        return f, np.array([nb.get(x, 1) for x in np.round(f, 12)], float)
    return predict


def _calibrator(raw, right, value, prior_genes):
    """Fit one class. The class curve: an isotonic map of score -> right, each step's rate pulled half a gene
    towards 1/2 (no step is exactly 0 or 1). Each predicted value: its own isotonic map on the known genes
    predicted with it, the step's k right of n genes shrunk to (k + m p_class) / (n + m), m = `prior_genes`
    (a Beta prior centred on the class curve). Returns predict(raw, value) -> (p_correct, p_class)."""
    raw = np.asarray(raw, float)
    right = np.asarray(right, float)
    value = np.array([str(v) for v in value], object)
    cls = _iso_steps(raw, right)
    per = {v: _iso_steps(raw[value == v], right[value == v]) for v in pd.unique(value)}

    def predict(r, v):
        r = np.asarray(r, float)
        v = np.array([str(x) for x in v], object)
        f, n = cls(r)
        pc = (f * n + 0.5) / (n + 1)
        p = pc.copy()
        for u in pd.unique(v):
            if u in per:
                m = v == u
                fv, nv = per[u](r[m])
                p[m] = (fv * nv + prior_genes * pc[m]) / (nv + prior_genes)
        return p, pc
    return predict


def calibrated_correct(raw_known, right_known, value_known, raw_calls, value_calls, prior_genes: float = 10.0,
                       boot: int = 200, seed: int = 0) -> pd.DataFrame:
    """Probability that each call is right, calibrated on held-out known genes of ONE label class.

    :param raw_known, right_known, value_known: per known gene, out of fold: the model's top-class probability,
        whether the predicted value was the true one, and the predicted value.
    :param raw_calls, value_calls: the same score and predicted value for the calls.
    The class curve is an isotonic map of score to held-out precision. Each predicted value gets its own
    isotonic map on the known genes predicted with that value; the rate of the step a call falls in (k right of
    n) is shrunk toward the class curve as (k + m p_class) / (n + m), m = `prior_genes`, so a value with few
    known genes stays near its class and a value with many follows its own precision. The 95 % interval is the 2.5-97.5 percentile over `boot` bootstrap resamples of the known
    genes (the whole fit repeated).
    :returns: p_correct, p_correct_lo, p_correct_hi, p_class (the class curve alone), one row per call.
    """
    rk, yk = np.asarray(raw_known, float), np.asarray(right_known, bool)
    vk = np.array([str(v) for v in value_known], object)
    rc = np.asarray(raw_calls, float)
    vc = np.array([str(v) for v in value_calls], object)
    p, pc = _calibrator(rk, yk, vk, prior_genes)(rc, vc)
    rng = np.random.default_rng(seed)
    B = np.full((boot, len(rc)), np.nan)
    for b in range(boot):
        i = rng.integers(0, len(rk), len(rk))
        if yk[i].all() or not yk[i].any():
            B[b] = yk[i].mean()
            continue
        B[b] = _calibrator(rk[i], yk[i], vk[i], prior_genes)(rc, vc)[0]
    lo, hi = (np.nanpercentile(B, [2.5, 97.5], axis=0) if boot and len(rc) else (np.full(len(rc), np.nan),) * 2)
    return pd.DataFrame({"p_correct": p, "p_correct_lo": lo, "p_correct_hi": hi, "p_class": pc})


def crossfit_correct(raw, right, value, folds: int = 5, prior_genes: float = 10.0, seed: int = 0) -> np.ndarray:
    """`calibrated_correct` for the known genes themselves, each fold calibrated on the other folds: the honest
    probability to draw a reliability curve with and to test the calibration on (no bootstrap)."""
    raw = np.asarray(raw, float)
    right = np.asarray(right, bool)
    value = np.array([str(v) for v in value], object)
    f = np.random.default_rng(seed).permutation(len(raw)) % folds
    out = np.full(len(raw), np.nan)
    for k in range(folds):
        tr, te = f != k, f == k
        if not te.any() or right[tr].all() or not right[tr].any():
            out[te] = right[tr].mean() if tr.any() else np.nan
            continue
        out[te] = _calibrator(raw[tr], right[tr], value[tr], prior_genes)(raw[te], value[te])[0]
    return out


def reliability_curve(p, right, bins=(0, 0.2, 0.4, 0.6, 0.8, 0.9, 1.0)) -> pd.DataFrame:
    """Observed share right against mean predicted probability per bin, with the Wilson 95 % interval;
    bins with no genes are left out."""
    p = np.asarray(p, float)
    y = np.asarray(right, bool)
    ok = ~np.isnan(p)
    p, y = p[ok], y[ok]
    b = np.clip(np.searchsorted(bins, p, side="right") - 1, 0, len(bins) - 2)
    rows = []
    for i in range(len(bins) - 1):
        m = b == i
        if not m.any():
            continue
        r, lo, hi = rate_with_ci(int(y[m].sum()), int(m.sum()))
        rows.append({"bin": f"{bins[i]:g}-{bins[i + 1]:g}", "genes": int(m.sum()), "predicted": float(p[m].mean()),
                     "observed": r, "lo": lo, "hi": hi})
    return pd.DataFrame(rows)


def calibration_error(p, right) -> dict:
    """Brier score, expected calibration error (10 equal-width bins, weighted by genes) and the area under the
    ROC curve of p for telling right from wrong calls."""
    from sklearn.metrics import roc_auc_score
    p = np.asarray(p, float)
    y = np.asarray(right, bool)
    ok = ~np.isnan(p)
    p, y = p[ok], y[ok]
    if not len(p):
        return {"brier": np.nan, "ece": np.nan, "auc": np.nan}
    b = np.clip((p * 10).astype(int), 0, 9)
    ece = sum(abs(p[b == i].mean() - y[b == i].mean()) * (b == i).sum() for i in range(10) if (b == i).any()) / len(p)
    auc = roc_auc_score(y, p) if 0 < y.sum() < len(y) else np.nan
    return {"brier": float(np.mean((p - y) ** 2)), "ece": float(ece), "auc": float(auc)}


def ks_uniform(p) -> dict:
    """Kolmogorov-Smirnov test of P values against the uniform distribution (the negative control)."""
    from scipy.stats import kstest
    p = np.asarray(p, float)
    p = p[~np.isnan(p)]
    if not len(p):
        return {"n": 0, "ks": np.nan, "P": np.nan}
    r = kstest(p, "uniform")
    return {"n": int(len(p)), "ks": float(r.statistic), "P": float(r.pvalue)}


#: the headline tallies of the inference figures, as {name: a column and the value that counts}; "calls" is
#: every row
HEADLINES = {"calls": None, "verdict": ("verdict", None), "novelty": ("novelty", None),
             "integration_only": ("integration_only", True), "independent_support": ("finding", True)}


def headline_counts(calls: pd.DataFrame, cutoffs: dict, by_label: bool = True) -> pd.DataFrame:
    """The headline counts of the inference figures, recounted under each certainty cutoff.

    Einar 2026-12-02: every claim in the main figures rests on calls that survive the chance test, while all
    calls keep their scores in the supplementary table.

    :param calls: the table S8 rows (one per gene and label class) with the certainty columns.
    :param cutoffs: {name: a boolean mask over `calls`}; "all calls" (everything) is always counted first.
    :returns: cutoff, label (or "all"), tally, value, calls. Tallies: calls; verdict and novelty per class;
        integration_only; independent_support (integration-only calls with independent evidence as well).
    """
    rows = []
    for cname, mask in [("all calls", np.ones(len(calls), bool))] + list(cutoffs.items()):
        C = calls[np.asarray(mask, bool)]
        for lab, G in ([("all", C)] + (list(C.groupby("label")) if by_label else [])):
            for tally, spec in HEADLINES.items():
                if spec is None:
                    rows.append({"cutoff": cname, "label": lab, "tally": tally, "value": "", "calls": len(G)})
                    continue
                col, want = spec
                if col not in G.columns:
                    continue
                if want is None:
                    for v, k in G[col].astype(str).value_counts().items():
                        rows.append({"cutoff": cname, "label": lab, "tally": tally, "value": v, "calls": int(k)})
                else:
                    sub = G[G[col].astype(bool)] if tally != "independent_support" else \
                        G[G["integration_only"].astype(bool) & G["finding"].astype(bool)]
                    rows.append({"cutoff": cname, "label": lab, "tally": tally, "value": "", "calls": len(sub)})
                    if tally == "integration_only" and "verdict" in sub.columns:
                        for v, k in sub["verdict"].astype(str).value_counts().items():
                            rows.append({"cutoff": cname, "label": lab, "tally": "integration_only_verdict",
                                         "value": v, "calls": int(k)})
    return pd.DataFrame(rows)
