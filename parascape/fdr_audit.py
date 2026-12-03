"""False discovery rates of ParaScape's results, and multiple-testing correction across families of tests.

Einar, 2026-12-03: "this is a false discovery rate that we need to present. We should present false discovery
rate wherever we can calculate it and we should correct for it wherever possible."

A false discovery rate (FDR) is the share of the calls a result reports that are wrong. ParaScape measures that
share in three different ways, and they are NOT interchangeable, so each one is named and kept apart:

  held-out FDR      1 - the precision on known genes the model never saw. The known genes are better measured
                    and better annotated than the genes a call is made on, so this is the OPTIMISTIC estimate.
  annotation FDR    the share of calls on genes carrying an EXPERIMENTAL annotation of the same kind whose
                    value disagrees with that annotation. This is the only check against evidence outside the
                    model, and it is the one a reader should believe; but it exists only where enough calls
                    land on experimentally annotated genes.
  model FDR         1 - the mean calibrated probability of being right over the reported calls. This is a
                    prediction of the FDR, not a measurement of it; `inflation` compares it with the
                    annotation FDR wherever both exist and says by how much it is optimistic.

A rate with no power behind it is not a finding. `fdr_from_errors` therefore returns a `status` of

  "estimated"            at least `MIN_CASES` checkable calls, at least `MIN_ERRORS` errors, and either a
                         Wilson 95 % interval no wider than `WIDTH_MAX` or an interval whose upper limit is
                         below the rate a `reference` (chance) would give: report the rate and the interval.
                         A wide interval is still a finding when it excludes the null.
  "upper bound only"     enough checkable calls but too few errors to pin a rate: report "at most `hi`",
                         which is a real statement (0 of 121 calls contradicted means at most 3.1 %).
  "cannot be estimated"  too few checkable calls, or an interval so wide it excludes nothing: report the
                         counts and say the rate cannot be estimated. An interval running from 3 % to 66 %
                         is not a finding.

Correction. Each family of tests here was already corrected WITHIN itself by Benjamini-Hochberg. A paper that
makes ten seed-set claims, eight label-class claims and a dozen enrichment claims has to say whether those are
corrected TOGETHER as well, so this module carries three corrections side by side and reports all three:

  q_family   Benjamini-Hochberg within one family (what the modules already do)
  q_pooled   Benjamini-Hochberg over every test of every family at once. Valid, but NOT reliably stricter:
             a weak family pooled with strong ones borrows their rank and can gain discoveries it would not
             have had on its own, while a family that holds the strongest tests loses some. Pooling also
             lets a family of thousands of gene-level tests set the penalty for a family of ten set-level
             ones. It is reported for completeness, not as the headline.
  q_paper    Benjamini-Hochberg over one representative P per family -- the family's Simes P -- so that the
             number of families, not the number of tests inside them, sets the penalty (`two_stage_bh`,
             Benjamini and Bogomolov 2014). This is the correction to report: it asks the reader's question,
             "of the claims this paper makes, what share could be noise?", without letting a family of 4,677
             gene-level tests drown ten set-level ones.

  wilson                 a share with its Wilson 95 % interval
  fdr_from_errors        FDR from errors out of checkable calls, with its status
  fdr_from_precision     FDR = 1 - precision, from correct out of calls
  zero_null_bound        FDR bound when a shuffled-label null calls nothing at all (rule of three)
  model_fdr              1 - mean calibrated probability of being right, with calibration and sampling bounds
  fdr_by_cutoff          model FDR and annotation FDR of a call set at each certainty cutoff
  inflation              how much the model FDR understates the annotation FDR, where both exist
  corrected_fdr          a model FDR multiplied by a measured inflation factor, with its interval
  fdr_vs_margin          FDR of a cascade placement as a function of the margin behind it
  bh                     Benjamini-Hochberg q values
  simes_p                one P for a whole family
  two_stage_bh           family-level BH, then within-family BH at the selective level
  family_correction      q_family, q_pooled and q_paper side by side for every test
  audit_table            the machine-readable FDR table the figure scripts read
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .inference_findings import bh_q as bh
from .inference_findings import rate_with_ci as wilson

#: checkable calls needed before a rate or a bound is stated at all
MIN_CASES = 20
#: errors needed before a RATE (rather than an upper bound) is stated
MIN_ERRORS = 5
#: widest Wilson 95 % interval that still counts as an estimate when nothing else argues for it
WIDTH_MAX = 0.25

#: the columns of the machine-readable FDR table
AUDIT_COLUMNS = ("result", "module", "discovery", "null", "family", "kind", "errors", "cases",
                 "fdr", "fdr_lo", "fdr_hi", "status", "corrected_within", "corrected_across", "note")


def fdr_from_errors(errors, cases, min_cases: int = MIN_CASES, min_errors: int = MIN_ERRORS,
                    width_max: float = WIDTH_MAX, reference=None) -> dict:
    """FDR as `errors` out of `cases` checkable calls, with its Wilson 95 % interval and a status.

    :param reference: the FDR a chance call would carry (1 - the chance rate). A wide interval is still a
        finding when its upper limit falls below the reference, so an interval wider than `width_max` is
        accepted when it excludes chance.
    :returns: errors, cases, fdr, lo, hi, width, status ("estimated", "upper bound only" or
        "cannot be estimated") and reason. See the module docstring for what each status means.
    """
    k, n = int(errors), int(cases)
    p, lo, hi = wilson(k, n)
    width = (hi - lo) if n else np.nan
    beats = reference is not None and np.isfinite(float(reference)) and np.isfinite(hi) and hi < float(reference)
    if n < min_cases:
        status, why = "cannot be estimated", f"only {n} checkable calls (fewer than {min_cases})"
    elif k >= min_errors and (width <= width_max or beats):
        status, why = "estimated", ("wide, but the interval excludes the chance rate" if width > width_max
                                    else "")
    elif k < min_errors:
        status, why = "upper bound only", f"{k} errors (fewer than {min_errors}): at most {hi:.1%}"
    else:
        status, why = "cannot be estimated", f"95 % interval {lo:.1%}-{hi:.1%} is wider than {width_max:.0%}"
    return {"errors": k, "cases": n, "fdr": p, "lo": lo, "hi": hi, "width": width,
            "status": status, "reason": why}


def corrected_fdr(model: float, ratio: float, ratio_lo: float, ratio_hi: float) -> dict:
    """A model FDR multiplied by a measured `inflation` ratio: the FDR to report when the model's own
    certainty has been shown to be optimistic. The interval is the ratio's interval carried through, so it
    says only how well the inflation is pinned down, not how well the model FDR is."""
    m = float(model)
    return {"model_fdr": m, "ratio": float(ratio), "fdr": m * float(ratio), "lo": m * float(ratio_lo),
            "hi": min(m * float(ratio_hi), 1.0)}


def fdr_from_precision(correct, calls, **kw) -> dict:
    """FDR = 1 - precision, from `correct` of `calls`. Precision = 1 - FDR, so a held-out precision is an
    FDR already; this states it as one, with the same status rule as `fdr_from_errors`."""
    return fdr_from_errors(int(calls) - int(correct), calls, **kw)


def zero_null_bound(real_calls: int, draws: int, null_calls: int = 0) -> dict:
    """FDR bound when a null that keeps every size calls (almost) nothing.

    A shuffled-label null run `draws` times that produced `null_calls` calls in total bounds the expected
    number of false calls per run: with none seen in `draws` runs the 95 % upper limit on that expectation is
    3 / `draws` (the rule of three); with some seen it is the upper Poisson limit on the mean count. Divided by
    the `real_calls` actually reported, that is an upper bound on the FDR -- which is what "the null calls 0
    genes" should be written as, instead of "0".

    :returns: real_calls, draws, null_calls, expected_false (per run), fdr (the point estimate, 0 when the
        null called nothing), fdr_hi (the 95 % upper bound), status.
    """
    from scipy.stats import chi2
    d, c, n = int(draws), int(null_calls), int(real_calls)
    if d <= 0 or n <= 0:
        return {"real_calls": n, "draws": d, "null_calls": c, "expected_false": np.nan, "fdr": np.nan,
                "fdr_hi": np.nan, "status": "cannot be estimated", "reason": "no null draws or no real calls"}
    hi = float(chi2.ppf(0.95, 2 * (c + 1)) / 2) / d          # upper 95 % limit on a Poisson mean
    return {"real_calls": n, "draws": d, "null_calls": c, "expected_false": c / d, "fdr": (c / d) / n,
            "fdr_hi": hi / n, "status": "upper bound only",
            "reason": f"{c} false calls in {d} shuffled-label runs: at most {hi:.2f} per run, "
                      f"{hi / n:.2%} of the {n} reported calls"}


def model_fdr(p_correct, p_lo=None, p_hi=None, boot: int = 2000, seed: int = 0) -> dict:
    """1 - the mean calibrated probability of being right over a set of calls: the FDR the model predicts.

    The interval is the wider of two: the percentile bootstrap over the calls (which calls were made) and the
    mean of the per-call calibration bounds `p_lo`/`p_hi` (how well the calibration itself is pinned down,
    usually the larger of the two). This is a PREDICTION of the FDR; `inflation` checks it.
    """
    p = np.asarray(p_correct, float)
    p = p[np.isfinite(p)]
    if not len(p):
        return {"calls": 0, "fdr": np.nan, "lo": np.nan, "hi": np.nan, "status": "cannot be estimated",
                "reason": "no calibrated calls"}
    f = float(1 - p.mean())
    rng = np.random.default_rng(seed)
    draws = 1 - p[rng.integers(0, len(p), (int(boot), len(p)))].mean(axis=1) if boot else np.array([f])
    lo, hi = float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))
    for bound, side in ((p_hi, "lo"), (p_lo, "hi")):
        if bound is None:
            continue
        b = np.asarray(bound, float)
        b = b[np.isfinite(b)]
        if not len(b):
            continue
        v = float(1 - b.mean())
        lo, hi = (min(lo, v), hi) if side == "lo" else (lo, max(hi, v))
    return {"calls": int(len(p)), "fdr": f, "lo": max(lo, 0.0), "hi": min(hi, 1.0), "status": "estimated",
            "reason": ""}


def fdr_by_cutoff(certainty, p_correct, wrong=None, checkable=None, cutoffs=(0.0, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95),
                  p_lo=None, p_hi=None, boot: int = 500, seed: int = 0) -> pd.DataFrame:
    """The FDR of a call set at each certainty cutoff, both ways.

    :param certainty: per call, the calibrated certainty (`inference_findings.chance_corrected` of
        `calibrated_correct`) the figures rank calls by.
    :param p_correct: per call, the calibrated probability of being right (with optional `p_lo`/`p_hi`).
    :param wrong: per call, True when an EXPERIMENTAL annotation of the same kind names another value.
    :param checkable: per call, True when such an annotation exists at all (the denominator of the
        annotation FDR). Calls with no experimental annotation cannot be checked and are not counted as right.
    :returns: one row per cutoff: calls kept, the model FDR with its interval, and -- where there are enough
        checkable calls -- the annotation FDR with its Wilson interval and status.
    """
    c = np.asarray(certainty, float)
    rows = []
    for x in np.asarray(cutoffs, float):
        m = np.isfinite(c) & (c >= x)
        M = model_fdr(np.asarray(p_correct, float)[m],
                      None if p_lo is None else np.asarray(p_lo, float)[m],
                      None if p_hi is None else np.asarray(p_hi, float)[m], boot=boot, seed=seed)
        row = {"cutoff": float(x), "calls": int(m.sum()), "model_fdr": M["fdr"], "model_lo": M["lo"],
               "model_hi": M["hi"]}
        if wrong is not None and checkable is not None:
            ck = np.asarray(checkable, bool) & m
            A = fdr_from_errors(int((np.asarray(wrong, bool) & ck).sum()), int(ck.sum()))
            row.update({"checkable": A["cases"], "contradicted": A["errors"], "annotation_fdr": A["fdr"],
                        "annotation_lo": A["lo"], "annotation_hi": A["hi"], "annotation_status": A["status"]})
        rows.append(row)
    return pd.DataFrame(rows)


def inflation(model: float, errors, cases) -> dict:
    """How much a model FDR understates the measured annotation FDR: the ratio of the two.

    The annotation FDR is a binomial share, so its Wilson interval divided by the predicted FDR gives the
    interval of the ratio. A ratio above 1 with a lower limit above 1 means the model's own certainty is
    optimistic by that factor and the predicted FDR should be multiplied by it before being reported.
    """
    A = fdr_from_errors(errors, cases)
    m = float(model)
    if not np.isfinite(m) or m <= 0 or A["status"] == "cannot be estimated":
        return {"model_fdr": m, "annotation_fdr": A["fdr"], "ratio": np.nan, "lo": np.nan, "hi": np.nan,
                "status": "cannot be estimated", "reason": A["reason"] or "no model FDR",
                "errors": A["errors"], "cases": A["cases"]}
    return {"model_fdr": m, "annotation_fdr": A["fdr"], "ratio": A["fdr"] / m, "lo": A["lo"] / m,
            "hi": A["hi"] / m, "status": A["status"], "reason": A["reason"], "errors": A["errors"],
            "cases": A["cases"]}


def fdr_vs_margin(recovery: pd.DataFrame, margins=(0.0, 0.02, 0.05, 0.1, 0.2), min_cases: int = MIN_CASES,
                  min_errors: int = MIN_ERRORS, chance=None) -> pd.DataFrame:
    """The FDR of a cascade placement at each margin (`pathway_atlas.segment_recovery` rows).

    A placement is a discovery; the leave-one-out test on the known members says how often it is wrong. The
    margin between the best part and the runner-up is what a reader can see for a new gene, so the FDR is
    reported as a function of it. `chance` is the share of the largest part, which is what guessing gives, and
    `fdr_chance` = 1 - chance is the FDR a guess would carry: the placement is only a finding where the FDR is
    below it.

    The first row (`margin` = -inf) is every placement, including the genes for which only one part could be
    measured and so have no margin at all: those carry no margin a reader could check, and leaving them out
    of the headline would flatter the result.

    :param chance: the chance rate to use instead of the largest part's share (needed when `recovery` pools
        several cascades, where "the largest part" spans two different cascades and understates chance).
    :returns: margin, placements, wrong, fdr, lo, hi, status, chance, fdr_chance.
    """
    m = recovery["margin"].to_numpy(float)
    ok = recovery["correct"].to_numpy(bool)
    big = recovery["true_part"].astype(str).value_counts()
    if chance is None:
        chance = float(big.iloc[0] / big.sum()) if len(big) else np.nan
    chance = float(chance)
    ref = 1 - chance if np.isfinite(chance) else None
    rows = []
    for x in np.r_[-np.inf, np.asarray(margins, float)]:
        sel = (m >= x) if not np.isfinite(x) else (np.isfinite(m) & (m >= x))
        if not np.isfinite(x):
            sel = np.ones(len(m), bool)
        A = fdr_from_errors(int((~ok[sel]).sum()), int(sel.sum()), min_cases=min_cases,
                            min_errors=min_errors, reference=ref)
        rows.append({"margin": float(x), "placements": A["cases"], "wrong": A["errors"], "fdr": A["fdr"],
                     "lo": A["lo"], "hi": A["hi"], "status": A["status"], "reason": A["reason"],
                     "chance": chance, "fdr_chance": ref if ref is not None else np.nan})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------ correction across families
def simes_p(p) -> float:
    """One P value for a whole family: min over i of (m / i) x the i-th smallest P (Simes 1986).

    This is the family's own claim -- "something in this family is real" -- and it is what the family-level
    correction of `two_stage_bh` is applied to, so a family of thousands of tests and a family of ten weigh
    the same in the paper's correction.
    """
    v = np.asarray(p, float)
    v = np.sort(v[np.isfinite(v)])
    if not len(v):
        return np.nan
    return float(min(1.0, np.min(v * len(v) / np.arange(1, len(v) + 1))))


def two_stage_bh(tests: pd.DataFrame, p: str = "p", family: str = "family", alpha: float = 0.05) -> pd.DataFrame:
    """Family-level Benjamini-Hochberg, then within-family BH at the selective level.

    Stage 1: each family is reduced to its `simes_p` and the families are corrected by BH at `alpha`; `R`
    families are selected. Stage 2: inside a selected family, BH is applied at `alpha x R / m` (m = families),
    which controls the FDR of the selected families' discoveries jointly (Benjamini and Bogomolov 2014). This
    is the correction ACROSS families that within-family BH alone does not give.

    :returns: one row per family: tests, simes_p, q_family_level, selected, alpha_within, discoveries
        (tests passing within-family BH at `alpha_within`), discoveries_uncorrected (at `alpha`).
    """
    G = [(k, g[p].to_numpy(float)) for k, g in tests.groupby(family, sort=False)]
    sp = np.array([simes_p(v) for _k, v in G], float)
    q = bh(sp)
    sel = np.isfinite(q) & (q <= alpha)
    a2 = alpha * max(int(sel.sum()), 0) / max(len(G), 1)
    rows = []
    for (k, v), s, qq in zip(G, sel, q):
        within = bh(v)
        rows.append({family: k, "tests": int(np.isfinite(v).sum()), "simes_p": simes_p(v),
                     "q_family_level": float(qq), "selected": bool(s),
                     "alpha_within": a2 if s else 0.0,
                     "discoveries": int((within <= a2).sum()) if s else 0,
                     "discoveries_uncorrected": int((within <= alpha).sum())})
    return pd.DataFrame(rows)


def family_correction(tests: pd.DataFrame, p: str = "p", family: str = "family",
                      alpha: float = 0.05) -> pd.DataFrame:
    """`tests` with the three corrections side by side, so a reader can see what correcting together costs.

    Adds q_family (BH inside the family, what the modules already do), q_pooled (BH over every test of every
    family at once) and q_paper (the family's `two_stage_bh` selective level carried onto its tests, as
    q_family x alpha / alpha_within, capped at 1 -- the q that would have to be met for the claim to survive
    correction across families). Plus `passes_family`, `passes_pooled` and `passes_paper` at `alpha`.
    """
    T = tests.copy()
    T["q_pooled"] = bh(T[p].to_numpy(float))
    T["q_family"] = np.nan
    for k, g in T.groupby(family, sort=False):
        T.loc[g.index, "q_family"] = bh(g[p].to_numpy(float))
    S = two_stage_bh(tests, p=p, family=family, alpha=alpha).set_index(family)
    aw = T[family].map(S["alpha_within"]).to_numpy(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        T["q_paper"] = np.where(aw > 0, np.minimum(T["q_family"].to_numpy(float) * alpha / aw, 1.0), 1.0)
    for name in ("family", "pooled", "paper"):
        T[f"passes_{name}"] = T[f"q_{name}"].to_numpy(float) <= alpha
    return T


def audit_table(rows) -> pd.DataFrame:
    """The machine-readable FDR table: `AUDIT_COLUMNS` in order, missing fields left empty.

    One row per place ParaScape reports a result. `kind` is which FDR the row carries ("held-out",
    "annotation", "model", "null bound" or "none"); `status` is the honesty verdict of `fdr_from_errors`;
    `corrected_within` and `corrected_across` say whether multiple testing is corrected inside the family and
    across families. A row whose `kind` is "none" is a result with no usable null -- say so rather than
    putting a number there.
    """
    T = pd.DataFrame(list(rows))
    for c in AUDIT_COLUMNS:
        if c not in T.columns:
            T[c] = "" if T.dtypes.get(c) is None else np.nan
    return T[list(AUDIT_COLUMNS)]
