"""Pathways tracked across conditions (paper figure 6; Einar, 2026-12-02).

"Annotate most genes, then track which conditions impact our new labels ... then see if drugs that are known to
affect e.g. glycolysis affect the new glycolysis labels."

1. Known members
    `pathway_seed_members.tsv`: ten Toxoplasma pathways (glycolysis, TCA cycle, electron transport chain /
    oxidative phosphorylation, autophagy, apicoplast fatty acid synthesis (FASII), apicoplast isoprenoid
    synthesis (MEP), haem synthesis, purine salvage, folate / shikimate, MAPK-like kinases), curated gene by gene
    from the ToxoDB product description and the KEGG tgo map. Toxoplasma lacks the Calvin cycle, TOR and
    caspase apoptosis, so none of these is a set.

2. Expansion genome-wide (`training_labels`, `expand`)
    One `methods.label_transfer` problem: the ten pathways plus an "other function" class (genes in other KEGG
    pathways or with a characterised gene symbol, outside every pathway and not named like a pathway enzyme). A
    gene that is not a known member and whose call is a pathway with calibrated confidence >= MIN_CONFIDENCE is
    an added member. Known "other function" genes get out-of-fold calls, so a characterised gene pulled into a
    pathway counts against precision. Each added member also carries the clustering's view (`cluster_support`):
    whether its Leiden-CPM cluster (the package default) is enriched for that pathway's known members.

3. Condition atlas (`set_scores`)
    For every RNA-seq contrast (log2 fold change of a condition against its curated study control, or a main
    effect of a factorial drug design, `factorial_effects`), the pathway activity of a gene set is the mean log2
    fold change of its members, read against random gene sets of the same size drawn from the same expression
    bins (`matched_null`): z = (observed - null mean) / null SD. Known and added members are scored separately.

4. Validation without circularity (`study_folds`, `tracking`)
    The labels are rebuilt with the RNA-seq columns of a fold of studies left out (and without the integrated
    embedding, which saw them); added members from that rebuild are then scored only on contrasts of the
    left-out studies. Tracking: Spearman correlation between the known-member and the added-member pathway
    score across those contrasts, against random expression-matched gene sets in place of the added members.

No window here; every rule is testable.
"""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SEED_FILE = os.path.join(HERE, "data", "pathway_seed_members.tsv")
#: pathway order and short names (figure ticks; full names in the legend)
PATHWAYS = {"glycolysis": "glycolysis", "TCA cycle": "TCA", "ETC / OXPHOS": "ETC", "autophagy": "autophagy",
            "apicoplast FASII": "FASII", "apicoplast MEP": "MEP", "haem synthesis": "haem",
            "purine salvage": "purine", "folate / shikimate": "folate", "MAPK-like kinases": "MAPK"}
OTHER = "other function"
MIN_CONFIDENCE = 0.5
NULL_BINS = 20
#: product words that make a gene too close to a pathway to serve as an "other function" example
PATHWAY_WORDS = re.compile(
    r"hexokinase|isomerase|phosphofructokinase|aldolase|glyceraldehyde|phosphoglycer|enolase|pyruvate|lactate|"
    r"citrate|aconit|isocitrate|oxoglutarate|succin|fumar|malate|cytochrome|atp synthase|nadh|ubiquin|"
    r"dehydrogenase|autophag|\batg\d|acyl carrier|acyl-carrier|enoyl|fatty acid|carboxylase|lipo|xylulose|"
    r"erythritol|methylbut|ferredoxin|porphyrin|aminolevulin|ferrochelatase|hypoxanthine|adenosine|adenylo|"
    r"nucleoside|purine|imp |gmp |folate|folyl|pterin|pteroate|thymidylate|shikimate|chorismate|"
    r"hydroxymethyltransferase|mitogen-activated|mapk|map kinase", re.I)
#: the factorial drug design (ENA PRJEB95133): letter code per run, "n" = absent
FACTORIAL = {"study": "PRJEB95133", "letters": "TPAOM",
             "names": {"T": "triclosan", "P": "pyrimethamine", "A": "atovaquone", "O": "oligomycin",
                       "M": "monensin"}}


# ============================================================================================ labels
def seed_members(path: str = SEED_FILE) -> pd.DataFrame:
    """The curated known members: gene_id, pathway, gene_name, product, source."""
    S = pd.read_csv(path, sep="\t", dtype=str)
    unknown = set(S["pathway"]) - set(PATHWAYS)
    if unknown:
        raise ValueError(f"unknown pathways in {path}: {sorted(unknown)}")
    return S


def other_function(ids, gene_names, products, kegg_genes, seeds) -> np.ndarray:
    """True for genes that are characterised outside the ten pathways: a KEGG member (any other map) or a gene
    symbol, not a known member, and no pathway enzyme word in the product."""
    ids = np.asarray(ids, object)
    seeded = np.isin(ids, np.asarray(list(seeds), object))
    named = np.array([isinstance(n, str) and n.strip() not in ("", "N/A", "nan") and not n.startswith("TGME49")
                      for n in gene_names])
    kegg = np.isin(ids, np.asarray(list(kegg_genes), object))
    close = np.array([bool(PATHWAY_WORDS.search(p)) if isinstance(p, str) else False for p in products])
    return (named | kegg) & ~seeded & ~close


def training_labels(ids, seeds: pd.DataFrame, other_mask) -> np.ndarray:
    """One label per gene: its pathway (the smallest when it is in several), OTHER, or None."""
    size = seeds["pathway"].value_counts()
    first = (seeds.assign(n=seeds["pathway"].map(size)).sort_values("n").drop_duplicates("gene_id")
             .set_index("gene_id")["pathway"])
    y = pd.Series(np.asarray(ids, object)).map(first).to_numpy(object)
    y[np.asarray(other_mask, bool) & pd.isna(y)] = OTHER
    return np.array([v if isinstance(v, str) else None for v in y], object)


def cluster_support(partition, member_idx, n_genes: int | None = None) -> pd.DataFrame:
    """Per cluster: known members inside, size, fold enrichment and hypergeometric P (BH q over clusters)."""
    from scipy.stats import hypergeom
    part = np.asarray(partition)
    on = part >= 0
    N = int(on.sum())
    mem = np.zeros(len(part), bool)
    mem[np.asarray(member_idx, int)] = True
    K = int((mem & on).sum())
    rows = []
    for c in np.unique(part[on]):
        m = part == c
        k, n = int((mem & m).sum()), int(m.sum())
        p = float(hypergeom.sf(k - 1, N, K, n)) if k else 1.0
        rows.append({"cluster": int(c), "members": k, "size": n,
                     "enrichment": (k / n) / (K / N) if K and n else np.nan, "P": p})
    T = pd.DataFrame(rows)
    T["q"] = bh(T["P"].to_numpy())
    return T.set_index("cluster")


def pathway_confidence(proba, classes, y, oof_mask, halves_seed: int | None = None) -> np.ndarray:
    """genes x pathways: the chance a gene is a member of each pathway given its label-transfer score for that
    pathway, by Platt scaling (logistic regression on the logit of the score; one pathway against everything
    else) on the genes with a known label, whose scores are out of fold. Platt rather than isotonic: with a
    handful of known members an isotonic fit makes flat steps (two genes at the top of the scores give 0.5). The label transfer's own confidence is one calibration over all classes,
    where the large "other function" class dominates; this one is per pathway.

    `halves_seed`: cross-fitted -- the known genes are split in two at random, each half is calibrated on the
    other (used to report held-out precision honestly); genes without a label are always calibrated on all
    known genes."""
    from sklearn.linear_model import LogisticRegression
    proba = np.asarray(proba, float)
    y = np.asarray(y, object)
    oof = np.asarray(oof_mask, bool)
    cls = [str(c) for c in classes]
    out = np.full((len(y), len(PATHWAYS)), np.nan)
    half = np.zeros(len(y), int)
    if halves_seed is not None:
        half[oof] = np.random.default_rng(halves_seed).integers(0, 2, int(oof.sum()))
    for j, p in enumerate(PATHWAYS):
        if p not in cls:
            continue
        s = np.clip(proba[:, cls.index(p)], 1e-4, 1 - 1e-4)
        x = np.log(s / (1 - s))
        t = (y == p).astype(int)

        def put(target, train):
            if target.any() and train.any() and 0 < t[train].sum() < train.sum():
                lr = LogisticRegression(C=1e4).fit(x[train, None], t[train])
                out[target, j] = lr.predict_proba(x[target, None])[:, 1]
        put(~oof, oof)
        if halves_seed is None:
            put(oof, oof)
        else:
            for h in (0, 1):
                put(oof & (half == h), oof & (half != h))
    return out


def expand(transfer: dict, ids, y, partition, min_confidence: float = MIN_CONFIDENCE) -> pd.DataFrame:
    """Known and added members of every pathway from one `methods.label_transfer` result.

    A gene that is no pathway's known member is added to the pathway with its highest `pathway_confidence`
    when that is >= min_confidence (an "other function" gene too: its score is out of fold).
    Rows: gene_id, pathway, status ("known" | "added"), confidence (per-pathway calibrated; for known members
    their own out-of-fold value), training (pathway | OTHER | "unlabelled"), cluster, cluster_q (that pathway's
    enrichment in the gene's cluster), cluster_supported (q < 0.05)."""
    ids = np.asarray(ids, object)
    y = np.asarray(y, object)
    conf = pathway_confidence(transfer["proba"], transfer["classes"], y, transfer["oof_mask"])
    part = np.asarray(partition)
    names = list(PATHWAYS)
    seeded = np.isin(y, names)
    filled = np.where(np.isnan(conf), -1.0, conf)
    best = filled.argmax(axis=1)
    best_conf = filled.max(axis=1)
    rows = []
    for j, p in enumerate(names):
        known = np.flatnonzero(y == p)
        cs = cluster_support(part, known)
        add = np.flatnonzero(~seeded & (best == j) & (best_conf >= min_confidence))
        for status, idx in (("known", known), ("added", add)):
            for g in idx:
                c = int(part[g])
                q = float(cs.loc[c, "q"]) if c >= 0 and c in cs.index else np.nan
                rows.append({"gene_id": ids[g], "pathway": p, "status": status, "confidence": conf[g, j],
                             "training": y[g] if isinstance(y[g], str) else "unlabelled", "cluster": c,
                             "cluster_q": q, "cluster_supported": bool(q < 0.05) if np.isfinite(q) else False})
    return pd.DataFrame(rows)


def held_out_precision(transfer: dict, y, thresholds=(0.5, 0.8), seed: int = 0) -> pd.DataFrame:
    """Per pathway and threshold, among genes with a known label (out-of-fold scores, cross-fitted calibration):
    calls (best pathway at >= threshold), precision (call == known label; an "other function" gene called is
    wrong) and recall of the pathway's known members."""
    y = np.asarray(y, object)
    conf = pathway_confidence(transfer["proba"], transfer["classes"], y, transfer["oof_mask"], halves_seed=seed)
    oof = np.asarray(transfer["oof_mask"], bool)
    filled = np.where(np.isnan(conf), -1.0, conf)
    best, top = filled.argmax(axis=1), filled.max(axis=1)
    rows = []
    for j, p in enumerate(PATHWAYS):
        for t in thresholds:
            call = oof & (best == j) & (top >= t)
            tp = int((call & (y == p)).sum())
            n_known = int((oof & (y == p)).sum())
            rows.append({"pathway": p, "threshold": t, "calls": int(call.sum()), "correct": tp,
                         "precision": tp / call.sum() if call.sum() else np.nan,
                         "recall": tp / n_known if n_known else np.nan, "known": n_known})
    return pd.DataFrame(rows)


# ============================================================================================ contrasts
def parse_letter_design(conditions, letters: str = FACTORIAL["letters"], absent: str = "n",
                        controls=("cntrl", "control")) -> pd.DataFrame:
    """Factor table (0/1 per letter) from condition labels such as "tgon.TnAnM.24.1"; a control label is all 0.
    Labels without a code of len(letters) are left out."""
    rows = {}
    pat = re.compile(rf"(?:^|[._-])([{letters}{absent}]{{{len(letters)}}})(?:[._-]|$)")
    for c in conditions:
        s = str(c)
        if any(k in s.lower() for k in controls):
            rows[c] = [0] * len(letters)
            continue
        m = pat.search(s)
        if m is None or any(ch not in (letters[i], absent) for i, ch in enumerate(m.group(1))):
            continue
        rows[c] = [int(ch == letters[i]) for i, ch in enumerate(m.group(1))]
    return pd.DataFrame.from_dict(rows, orient="index", columns=list(letters)).astype(int)


def factorial_effects(X: pd.DataFrame, design: pd.DataFrame) -> tuple:
    """Main effect of each factor per gene by least squares, X (genes x columns, log2 expression) ~ 1 + factors.

    :returns: (coefficients genes x factors, standard errors genes x factors). A gene with a missing value in a
        column is fitted on its measured columns."""
    cols = [c for c in design.index if c in X.columns]
    D = design.loc[cols]
    A = np.column_stack([np.ones(len(cols)), D.to_numpy(float)])
    Y = X[cols].to_numpy(float)
    coef = np.full((len(X), D.shape[1]), np.nan)
    se = np.full_like(coef, np.nan)
    ok = ~np.isnan(Y).any(axis=1)

    def fit(rows, keep):
        Am, Ym = A[keep], Y[np.ix_(rows, np.flatnonzero(keep))]
        dof = Am.shape[0] - Am.shape[1]
        if dof <= 0 or np.linalg.matrix_rank(Am) < Am.shape[1]:
            return
        B = np.linalg.lstsq(Am, Ym.T, rcond=None)[0]
        s2 = ((Ym.T - Am @ B) ** 2).sum(axis=0) / dof
        coef[rows] = B[1:].T
        se[rows] = np.sqrt(np.outer(s2, np.diag(np.linalg.inv(Am.T @ Am))[1:]))
    if ok.any():
        fit(np.flatnonzero(ok), np.ones(len(cols), bool))
    for i in np.flatnonzero(~ok):
        fit(np.array([i]), ~np.isnan(Y[i]))
    return (pd.DataFrame(coef, index=X.index, columns=D.columns),
            pd.DataFrame(se, index=X.index, columns=D.columns))


# ============================================================================================ scores
def matched_null(expression, members, draws: int = 1000, bins: int = NULL_BINS, seed: int = 0,
                 exclude=()) -> np.ndarray:
    """draws x len(members) random gene indices, each drawn from the expression bin (quantiles of `expression`)
    of the member it replaces, never a member or an excluded gene."""
    e = np.asarray(expression, float)
    members = np.asarray(members, int)
    ok = np.isfinite(e)
    edges = np.unique(np.quantile(e[ok], np.linspace(0, 1, bins + 1)))
    b = np.clip(np.searchsorted(edges, e, side="right") - 1, 0, len(edges) - 2)
    b[~ok] = -1
    banned = np.zeros(len(e), bool)
    banned[members] = True
    banned[np.asarray(list(exclude), int)] = True
    pools = {k: np.flatnonzero((b == k) & ~banned) for k in np.unique(b[members])}
    rng = np.random.default_rng(seed)
    out = np.empty((draws, len(members)), int)
    for j, m in enumerate(members):
        pool = pools[b[m]] if len(pools[b[m]]) else np.flatnonzero(~banned & ok)
        out[:, j] = rng.choice(pool, size=draws)
    return out


def set_scores(L: np.ndarray, members, null: np.ndarray) -> pd.DataFrame:
    """Per contrast (column of L, genes x contrasts): mean log2 fold change of the members, of the null sets,
    z = (observed - null mean) / null SD, and the two-sided empirical P."""
    L = np.asarray(L, float)
    members = np.asarray(members, int)
    obs = np.nanmean(L[members], axis=0) if len(members) else np.full(L.shape[1], np.nan)
    nul = np.stack([np.nanmean(L[d], axis=0) for d in null])           # draws x contrasts
    mu, sd = np.nanmean(nul, axis=0), np.nanstd(nul, axis=0, ddof=1)
    z = (obs - mu) / np.where(sd > 0, sd, np.nan)
    dev = np.abs(nul - mu)
    p = ((dev >= np.abs(obs - mu)[None, :]).sum(axis=0) + 1) / (len(nul) + 1)
    return pd.DataFrame({"mean_lfc": obs, "null_mean": mu, "null_sd": sd, "z": z, "P": p})


def tracking(known_score, added_score, null_scores) -> dict:
    """Spearman correlation across contrasts between the known-member and the added-member score, and the same
    correlation for each random set (rows of `null_scores`, draws x contrasts): rho, null mean, null 95th
    percentile, one-sided empirical P, contrasts."""
    from scipy.stats import spearmanr
    k = np.asarray(known_score, float)
    a = np.asarray(added_score, float)
    ok = np.isfinite(k) & np.isfinite(a)
    if ok.sum() < 5:
        return {"rho": np.nan, "null_mean": np.nan, "null_q95": np.nan, "P": np.nan, "contrasts": int(ok.sum()),
                "null": np.array([])}
    rho = float(spearmanr(k[ok], a[ok])[0])
    N = np.asarray(null_scores, float)
    nr = np.array([spearmanr(k[ok], r[ok])[0] for r in N])
    return {"rho": rho, "null_mean": float(np.nanmean(nr)), "null_q95": float(np.nanquantile(nr, 0.95)),
            "P": float(((nr >= rho).sum() + 1) / (len(nr) + 1)), "contrasts": int(ok.sum()), "null": nr}


def same_direction(known_z, added_z, alpha_z: float = 1.96) -> str:
    """"agree" when both scores pass |z| >= alpha_z in one direction, "oppose" when in opposite directions,
    "known only" / "added only" / "neither" otherwise."""
    ks, as_ = abs(known_z) >= alpha_z, abs(added_z) >= alpha_z
    if ks and as_:
        return "agree" if np.sign(known_z) == np.sign(added_z) else "oppose"
    return "known only" if ks else ("added only" if as_ else "neither")


# ============================================================================================ leave-study-out
def study_folds(studies, k: int = 5, seed: int = 0, spread=()) -> dict:
    """{study: fold}: studies dealt to k folds at random; the `spread` studies (the perturbation tests) are dealt
    first, round robin, so each fold holds at most ceil(len(spread)/k) of them."""
    studies = sorted(set(map(str, studies)))
    rng = np.random.default_rng(seed)
    first = [s for s in spread if s in studies]
    rest = [s for s in studies if s not in first]
    order = list(rng.permutation(first)) + list(rng.permutation(rest))
    return {s: i % k for i, s in enumerate(order)}


def drop_studies(frame: pd.DataFrame, scale, studies) -> tuple:
    """A representation (genes x "study|condition" columns, per-column scale) without the given studies."""
    keep = np.array([c.split("|", 1)[0] not in set(studies) for c in frame.columns])
    return frame.loc[:, keep], (None if scale is None else np.asarray(scale)[keep])


# ============================================================================================ contrast groups
#: words of a drug treatment and of a genetic perturbation in a condition label
DRUG_WORDS = re.compile(r"dmso|drug|inhibit|compound|atovaq|pyrimeth|triclosan|clindamycin|arsenite|hdac|mc1742|"
                        r"actinomycin|\bactd?\b|\bdfo\b|deferox|bedaquil|\bbdq\b|tartrolon|piceatannol|\bpic\b|"
                        r"docetaxel|dinitolmide|\bdnt\b|treated|treatment|\d+\s?ng\b", re.I)
GENE_WORDS = re.compile(r"(?<![a-z])(ko|kd|ikd|iko|ikox|cko|ckd)(?![a-z])|iaa|auxin|rapa|\batc|shield|knock|delta|mutant|depl|"
                        r"\u0394|\u2206|aid\b|crispr|_iko|\bdd-", re.I)
#: an inducible construct name such as "iKD", "iALG11", "iCaM" (case matters: not "infection")
INDUCIBLE = re.compile(r"\bi[A-Z][A-Za-z0-9]")
STAGE_WORDS = re.compile(r"brady|alkaline|ph ?8|(?<![a-z])stress|cyst|differentiat|merozo|sporozo|oocyst|"
                         r"(?<![a-z])bz(?![a-z])", re.I)


def contrast_group(study: str, condition: str, life_stage: str | None = None, flags: dict | None = None) -> str:
    """stage | gene | drug | other for a contrast, from its condition label, the run annotation's life stage
    and the study's catalogue flags ("drug or compound", "gene perturbation"). Stage conversion is read first
    (a knockout under alkaline stress is a stage contrast), then a genetic perturbation, then a drug."""
    t = str(condition)
    flags = flags or {}
    if study == FACTORIAL["study"]:
        return "drug"
    if (isinstance(life_stage, str) and life_stage not in ("tachyzoite", "unknown")) or STAGE_WORDS.search(t):
        return "stage"
    if GENE_WORDS.search(t) or INDUCIBLE.search(t) or (flags.get("gene perturbation") and not DRUG_WORDS.search(t)):
        return "gene"
    if DRUG_WORDS.search(t) or flags.get("drug or compound"):
        return "drug"
    return "other"


PERTURBATION_FILE = os.path.join(HERE, "data", "pathway_perturbations.tsv")


def expected_perturbations(contrasts: pd.DataFrame, path: str = PERTURBATION_FILE) -> pd.DataFrame:
    """The contrasts that carry a perturbation known to hit a pathway (curated table: study, condition pattern,
    pathway, reason, source), one row per (contrast, pathway). `contrasts`: index contrast column, columns study
    and condition."""
    P = pd.read_csv(path, sep="\t", dtype=str)
    rows = []
    for _, r in P.iterrows():
        sub = contrasts[contrasts["study"].astype(str) == r["study"]]
        hit = sub[sub["condition"].astype(str).str.contains(r["condition"], regex=True)]
        for c in hit.index:
            rows.append({"contrast": c, **{k: r[k] for k in ("study", "perturbation", "short", "kind", "pathway",
                                                               "reason", "source")}})
    return pd.DataFrame(rows, columns=["contrast", "study", "perturbation", "short", "kind", "pathway", "reason",
                                       "source"])


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg q values (NaN kept)."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        v = p[ok]
        o = np.argsort(v)
        r = v[o] * len(v) / np.arange(1, len(v) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty_like(v)
        out[o] = np.minimum(r, 1.0)
        q[ok] = out
    return q


def knn_edges(member_idx, embedding, rows, k: int = 5) -> pd.DataFrame:
    """Edges among a gene set: each member joined to its k nearest other members (cosine, integrated embedding);
    members outside the embedding have none. Columns a, b (gene indices), similarity."""
    rows = np.asarray(rows)
    where = {int(r): i for i, r in enumerate(rows)}
    m = [g for g in member_idx if int(g) in where]
    if len(m) < 2:
        return pd.DataFrame(columns=["a", "b", "similarity"])
    E = np.asarray(embedding, float)[[where[int(g)] for g in m]]
    E = E / np.maximum(np.linalg.norm(E, axis=1, keepdims=True), 1e-12)
    S = E @ E.T
    np.fill_diagonal(S, -np.inf)
    out = set()
    for i in range(len(m)):
        for j in np.argsort(-S[i])[:min(k, len(m) - 1)]:
            a, b = sorted((int(m[i]), int(m[j])))
            out.add((a, b, float(S[i, j])))
    return pd.DataFrame(sorted(out), columns=["a", "b", "similarity"])


# ============================================================================================ cascade placement
#: Where a known member sits ALONG each cascade: the parts in reaction order, each matched on the member's
#: ToxoDB product description. Curated from the products of the known members (the same source as
#: `pathway_seed_members.tsv`) and from the KEGG tgo maps; the first part whose pattern matches wins, so the
#: patterns are written to be mutually exclusive on those products. A product that names no part leaves the
#: gene without one: it anchors nothing. Only the pathways whose members divide into parts a reader would
#: recognise are here; "where in the cascade" has no meaning for the rest.
CASCADE_SEGMENTS = {
    "ETC / OXPHOS": (
        ("entry dehydrogenases", r"nadh dehydrogenase|ndh2|succinate dehydrogenase|"
                                 r"glycerol-3-phosphate dehydrogenase|dihydroorotate dehydrogenase|"
                                 r"electron transfer flavoprotein"),
        ("coenzyme Q", r"coenzyme q|coq\d"),
        ("complex III", r"cytochrome b|rieske|cytochrome c1|ubiquinol-cytochrome"),
        ("cytochrome c", r"cytochrome c,|cytochrome c-type heme lyase|cytochrome c$"),
        ("complex IV", r"cytochrome c oxidase|cox\d|apicox"),
        ("ATP synthase", r"atp ?synthase|atpase synthase"),
    ),
    "glycolysis": (
        ("hexose", r"hexokinase|glucose-6-phosphate isomerase|phosphofructokinase"),
        ("triose", r"aldolase|triose-?phosphate isomerase|glyceraldehyde-3-phosphate dehydrogenase|"
                   r"phosphoglycerate kinase"),
        ("3-PG to PEP", r"phosphoglycerate mutase|enolase"),
        ("pyruvate and lactate", r"pyruvate kinase|lactate dehydrogenase"),
    ),
    "TCA cycle": (
        ("citrate to 2-OG", r"citrate synthase|aconitate|aconit|isocitrate dehydrogenase"),
        ("2-OG to succinate", r"oxoglutarate|succinyl-coa|succinate-coenzyme a|succinate coenzyme a"),
        ("succinate to oxaloacetate", r"succinate dehydrogenase|fumarate|malate"),
    ),
    "apicoplast FASII": (
        ("pyruvate dehydrogenase", r"pyruvate dehydrogenase|lipoyl|dihydrolipoamide"),
        ("priming", r"acetyl-coa carboxylase|acyl carrier protein acp|^acyl carrier"),
        ("elongation", r"ketoacyl|oxoacyl|hydroxyacyl|dehydratase|enoyl"),
    ),
}


#: known members needed behind a margin before the leave-one-out test is allowed to state a confidence
MIN_RECOVERY = 5


def segment_of(pathway: str, products, segments: dict | None = None) -> np.ndarray:
    """The part of the cascade each product names, "" when none (and for a pathway with no parts)."""
    parts = (segments or CASCADE_SEGMENTS).get(pathway, ())
    out = []
    for p in products:
        s = str(p) if isinstance(p, str) else ""
        out.append(next((name for name, pat in parts if re.search(pat, s, re.I)), ""))
    return np.array(out, object)


def member_similarity(a_idx, b_idx, embedding, rows) -> np.ndarray:
    """Cosine similarity in the integrated map between two sets of genes, len(a) x len(b).

    `rows` are the gene indices the embedding holds (as in `knn_edges`); a gene outside it gives a row or
    column of NaN, because it was never placed on the map and no similarity to it exists."""
    where = {int(r): i for i, r in enumerate(np.asarray(rows))}
    E = np.asarray(embedding, float)
    E = E / np.maximum(np.linalg.norm(E, axis=1, keepdims=True), 1e-12)

    def take(idx):
        have = np.array([int(g) in where for g in idx])
        M = np.full((len(idx), E.shape[1]), np.nan)
        M[have] = E[[where[int(g)] for g, h in zip(idx, have) if h]]
        return M
    A, B = take(np.asarray(a_idx, int)), take(np.asarray(b_idx, int))
    return A @ B.T


def segment_profile(S: np.ndarray, segments, order=None) -> pd.DataFrame:
    """For each gene of `S`'s rows, its similarity to the CLOSEST known member of each part of the cascade.

    `S`: genes x known members (`member_similarity`); `segments`: the part of each known member (""
    for a member that anchors none, which is left out). A part with no known member at all is NaN for every
    gene -- nothing was measured there, as opposed to a measured-but-weak similarity."""
    seg = np.asarray(segments, object)
    names = list(order) if order is not None else [s for s in pd.unique(seg) if s]
    out = np.full((S.shape[0], len(names)), np.nan)
    for j, name in enumerate(names):
        cols = np.flatnonzero(seg == name)
        if not len(cols):
            continue
        block = np.asarray(S, float)[:, cols]
        have = np.isfinite(block).any(axis=1)
        if have.any():
            out[have, j] = np.nanmax(block[have], axis=1)
    return pd.DataFrame(out, columns=names)


def place_in_cascade(S: np.ndarray, segments, genes=None, order=None) -> pd.DataFrame:
    """Which part of a cascade each gene sits closest to, and by how much.

    Rows: gene, the part whose closest known member is the most similar ("part"), that similarity
    ("similarity"), the runner-up part and its similarity, and the "margin" between them. The margin is what
    separates a real placement from a gene that sits between two parts; `segment_recovery` turns it into a
    confidence. A gene the map does not hold gives NaN everywhere and no part."""
    P = segment_profile(S, segments, order)
    V = P.to_numpy(float)
    best = np.full(len(V), -1)
    rows = []
    for i in range(len(V)):
        ok = np.flatnonzero(np.isfinite(V[i]))
        if not len(ok):
            rows.append({"part": "", "similarity": np.nan, "runner_up": "", "runner_up_similarity": np.nan,
                         "margin": np.nan})
            continue
        o = ok[np.argsort(-V[i, ok])]
        best[i] = o[0]
        second = o[1] if len(o) > 1 else None
        rows.append({"part": P.columns[o[0]], "similarity": float(V[i, o[0]]),
                     "runner_up": P.columns[second] if second is not None else "",
                     "runner_up_similarity": float(V[i, second]) if second is not None else np.nan,
                     "margin": float(V[i, o[0]] - V[i, second]) if second is not None else np.nan})
    T = pd.DataFrame(rows)
    T.insert(0, "gene_id", list(genes) if genes is not None else range(len(T)))
    return pd.concat([T, P.add_prefix("similarity: ")], axis=1)


def segment_recovery(S: np.ndarray, segments, order=None) -> pd.DataFrame:
    """Leave-one-out test of the placement rule on the KNOWN members: each member is placed by the same rule
    with itself removed, and its curated part is the answer.

    Rows: gene index, true part, called part, correct, margin. The share correct at or above a margin is the
    confidence of a placement with that margin (`placement_confidence`), and the share of the largest part is
    what guessing gives."""
    seg = np.asarray(segments, object)
    keep = np.flatnonzero(seg != "")
    rows = []
    for i in keep:
        Si = S[[i]].copy()
        Si[0, i] = np.nan
        P = place_in_cascade(Si, seg, genes=[int(i)], order=order).iloc[0]
        rows.append({"gene": int(i), "true_part": seg[i], "called_part": P["part"],
                     "correct": bool(P["part"] == seg[i]), "margin": float(P["margin"])})
    return pd.DataFrame(rows)


def placement_confidence(recovery: pd.DataFrame, margins) -> np.ndarray:
    """The share of known members placed correctly with a margin at least as large as each given margin.

    This is the confidence of a placement, read off the leave-one-out test rather than asserted. A margin
    with fewer than `MIN_RECOVERY` known members behind it gives NaN: the test cannot say."""
    m = recovery["margin"].to_numpy(float)
    c = recovery["correct"].to_numpy(bool)
    out = []
    for x in np.asarray(margins, float):
        sel = np.isfinite(m) & (m >= x) if np.isfinite(x) else np.zeros(len(m), bool)
        out.append(c[sel].mean() if sel.sum() >= MIN_RECOVERY else np.nan)
    return np.array(out, float)


# ============================================================================================ annotation check
#: words that already place a gene in a pathway (with the words specific to the known members' products)
PATHWAY_TERMS = {
    "glycolysis": ["glycoly", "hexokinase", "phosphofructokinase", "aldolase", "triosephosphate", "triose-phosphate",
                   "glyceraldehyde-3-phosphate", "phosphoglycerate", "enolase", "pyruvate kinase", "lactate dehydrogenase"],
    "TCA cycle": ["tricarboxylic", "citrate synthase", "aconit", "isocitrate", "oxoglutarate", "succinyl-coa",
                  "succinate dehydrogenase", "fumarate", "malate"],
    "ETC / OXPHOS": ["electron transport", "respiratory chain", "oxidative phosphorylation", "cytochrome",
                     "atp synthase", "ubiquinol", "ubiquinone", "nadh dehydrogenase", "atp synthesis coupled"],
    "autophagy": ["autophag", "atg8", "atg3", "atg4", "atg5", "atg7", "atg12", "atg18", "atg9"],
    "apicoplast FASII": ["fatty acid biosynthe", "acyl carrier", "acyl-carrier", "enoyl-acyl", "ketoacyl",
                         "hydroxyacyl", "acetyl-coa carboxylase", "pyruvate dehydrogenase", "lipoyl", "lipoate"],
    "apicoplast MEP": ["isopentenyl", "isoprenoid", "methylerythritol", "deoxy-d-xylulose", "methylbut", "terpenoid"],
    "haem synthesis": ["heme biosynth", "haem", "porphyrin", "aminolevulin", "porphobilinogen", "ferrochelatase"],
    "purine salvage": ["purine", "hypoxanthine", "adenosine kinase", "imp dehydrogenase", "gmp synthase",
                       "adenylosuccinate", "nucleoside transport"],
    "folate / shikimate": ["folate", "folic acid", "tetrahydrofolate", "dihydrofolate", "pteroate", "pterin",
                           "shikimate", "chorismate", "thymidylate"],
    "MAPK-like kinases": ["mitogen-activated", "map kinase", "mapk"],
}


def pathway_verdict(pathway: str, products=(), gene_name=None, go=(), comments=(), member_words=()) -> tuple:
    """How an added member stands against the gene's ToxoDB annotation: `inference_findings.annotation_verdict`
    with the pathway's words (PATHWAY_TERMS plus `member_words`), so "validated" (an experimental annotation
    places it in the pathway), "supported" (only a computational one does: a predicted enzyme now supported by
    data), "new" (nothing does). One addition for pathways, which annotation_verdict does not read as
    disagreement: a gene whose function is experimentally established as something else (a non-hypothetical
    product name or a GO process / function term with an experimental evidence code, neither naming the
    pathway) is "likely wrong" -- a conflict counted as an error.

    :returns: (verdict, basis, source)"""
    from . import inference_findings as IF
    words = list(PATHWAY_TERMS.get(pathway, [])) + list(member_words)
    v = IF.annotation_verdict("pathway", pathway, products, gene_name, go, comments, None, words)
    if v[0] != "new":
        return v
    for p, code, _by in products:
        if isinstance(p, str) and str(code).upper() in IF.GO_EXPERIMENTAL and not re.search(
                r"hypothetical|unspecified product|unknown", p, re.I):
            return "likely wrong", "experimental", "product"
    for o, n, code in go:
        if str(code).upper() in IF.GO_EXPERIMENTAL and not str(o).lower().startswith("cellular"):
            return "likely wrong", "experimental", "GO"
    return v


# ============================================================================================ figure panels
def precision_recall(transfer: dict, y, pathways=None, seed: int = 0) -> pd.DataFrame:
    """Precision against recall for the pathway calls on genes with a known label, out of fold.

    Genes are ranked by their per-pathway confidence (`pathway_confidence`, cross-fitted so the calibration
    never sees the gene it scores). A gene whose known label is the pathway is a hit; a gene of another
    pathway or of the "other function" class is a miss. `pathways`: which to curve, plus "pooled" (every
    pathway's genes ranked together by confidence). The reference is the same ranking over gene sets of the
    same size drawn at random, which is a flat line at the share of members among the ranked genes.

    :returns: rows of set ("pooled" or the pathway), recall, precision, calls, and the random reference.
    """
    y = np.asarray(y, object)
    conf = pathway_confidence(transfer["proba"], transfer["classes"], y, transfer["oof_mask"], halves_seed=seed)
    oof = np.asarray(transfer["oof_mask"], bool)
    names = list(PATHWAYS)
    out = []

    def curve(score, hit, label):
        order = np.argsort(-score)
        h = hit[order]
        tp = np.cumsum(h)
        k = np.arange(1, len(h) + 1)
        base = hit.mean()
        out.append(pd.DataFrame({"set": label, "recall": tp / max(hit.sum(), 1), "precision": tp / k,
                                 "calls": k, "random": base}))
    for p in (pathways if pathways is not None else names):
        j = names.index(p)
        m = oof & np.isfinite(conf[:, j])
        if m.sum() and (y[m] == p).any():
            curve(conf[m, j], (y[m] == p).astype(float), p)
    best = np.where(np.isnan(conf), -1.0, conf)
    j = best.argmax(axis=1)
    m = oof & (best.max(axis=1) >= 0)
    hit = np.array([str(y[i]) == names[j[i]] for i in np.flatnonzero(m)], float)
    curve(best.max(axis=1)[m], hit, "pooled")
    return pd.concat(out, ignore_index=True)


def gene_responses(L: pd.DataFrame, columns, members: dict) -> pd.DataFrame:
    """Per-gene mean log2 fold change over `columns`, labelled by gene class.

    `members`: {class name: gene ids}; every gene of `L` outside all the classes is "other genes" (the
    reference). Rows: gene_id, set, log2_fold_change."""
    v = L[list(columns)].mean(axis=1)
    taken = set()
    rows = []
    for name, genes in members.items():
        g = [x for x in pd.Index(genes).astype(str) if x in v.index]
        taken |= set(g)
        rows.append(pd.DataFrame({"gene_id": g, "set": name, "log2_fold_change": v.reindex(g).to_numpy()}))
    rest = v.index.difference(pd.Index(sorted(taken)))
    rows.append(pd.DataFrame({"gene_id": rest, "set": "other genes",
                              "log2_fold_change": v.reindex(rest).to_numpy()}))
    return pd.concat(rows, ignore_index=True).dropna(subset=["log2_fold_change"])


def expectation_order(rows, columns: pd.DataFrame, expected: pd.DataFrame):
    """Column order that puts each expected hit on the diagonal (PROGENy, Schubert et al. 2018, Fig. 2a).

    Columns whose expected pathway is in `rows` come first, sorted by that pathway's position in `rows`;
    the rest keep their order. `columns` is indexed by contrast; `expected` has contrast and pathway."""
    rank = {p: i for i, p in enumerate(rows)}
    exp = expected.drop_duplicates("contrast").set_index("contrast")["pathway"]
    order = sorted(range(len(columns)), key=lambda i: (rank.get(exp.get(columns.index[i], None), len(rank)), i))
    return [columns.index[i] for i in order]
