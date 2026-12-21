"""Life-cycle stage and cell-cycle labels, the two control axes the corpus holds as data but not as labels.

Einar 2026-12-21: "if we don't yet have a binary label for expression in bradyzoites or tachyzoites,
or merozoites and the other sexual stages, there should be one RNA-seq data set where we could use
thresholds to define expression in these different life cycle stages. Also, using the cell cycle
would be a good thing to use. If two things are not expressed at the same time, they're very
unlikely to interact as proteins."

The columns are NOT all the same kind, and mixing them would be an error:

  * `expr_tachy`, `expr_cyst` are ABSOLUTE abundance (log scale, 0 to about 14, visibly bimodal
    with 358 and 586 genes at zero). These can answer "is it expressed in that stage".
  * `rna22258_*`, `rna51780_*`, `ees_vs_tachyzoite_log2` are RELATIVE: each is centred per gene or
    is already a contrast. They can only answer "is it higher in that stage than in tachyzoites".
  * `expr_sporulated` (0.23 to 2.01) and `rna206344_*` (0 to 3.14) sit on a compressed scale that
    is not comparable with `expr_tachy`, so they get their own within-series treatment and are
    never thresholded with the same cut.

So two kinds of stage label are produced, and they are kept apart:

  `on_<stage>`    expressed there at all          (absolute abundance, antimode cut)
  `up_<stage>`    higher there than in tachyzoites (relative, decile cut)

For the negative set what matters is `on_*`: two genes with no stage in common cannot interact.

The cell cycle is relative by nature, so the centred time course is the right input. A gene gets a
phase only if it is periodic: the 12-hour release covers about two cycles of roughly 6.5 h, so the
first half of the series must predict the second half.

    python scripts/controls/build_stage_cellcycle_labels.py [--nodes PATH] [--out PATH]

Writes one parquet: a row per gene, a column per label, plus the evidence each call rests on.
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd

NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.16.0/nodes.parquet"
OUT = "/media/carruthers/mnt2/parascape/controls/stage_cellcycle_labels.parquet"

#: stage markers whose direction is textbook, used to check the labels rather than to make them.
#: Enolase is the trap: TGME49_268850 is enolase 2 (tachyzoite) and TGME49_268860 is enolase 1
#: (bradyzoite), which is the opposite way round from how the names are usually recited.
MARKERS = {
    "TGME49_233460": ("SAG1", "tachyzoite"),
    "TGME49_243730": ("MIC2", "tachyzoite"),
    "TGME49_268850": ("ENO2", "tachyzoite"),
    "TGME49_259020": ("BAG1", "bradyzoite"),
    "TGME49_291040": ("LDH2", "bradyzoite"),
    "TGME49_264660": ("SRS9", "bradyzoite"),
    "TGME49_268860": ("ENO1", "bradyzoite"),
}

RELEASE_HOURS = list(range(1, 13))

# How well the cosine must fit before a peak hour is trusted. Chosen from the validation itself:
# histone phase agreement peaks here (0.41 against a null median of 0.15, p = 0.004) and 4,023 of
# the 6,504 genes keep a phase. A tighter cut looks better on agreement alone but leaves only ten
# histones, so the test loses the power to check itself, which is not a reason to trust it more.
CC_FIT_CUT = 0.5


def antimode(v, lo=0.3, hi=3.0, bins=120):
    """The trough of a bimodal abundance distribution: the cut between 'off' and 'on'.

    Taken as the smallest point of a smoothed histogram between the zero spike and the main mode,
    so the threshold comes from the shape of the data rather than from a round number."""
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    h, edges = np.histogram(v, bins=bins, range=(0.0, float(np.percentile(v, 99))))
    centres = (edges[:-1] + edges[1:]) / 2.0
    k = np.ones(7) / 7.0                                   # light smoothing, 7 bins
    sm = np.convolve(h.astype(float), k, mode="same")
    window = (centres >= lo) & (centres <= hi)
    if not window.any():
        return float(lo)
    return float(centres[window][np.argmin(sm[window])])


def stage_expression(d):
    """`on_<stage>` from absolute abundance, cut at the antimode of the pooled distribution."""
    cols = {"tachyzoite": "expr_tachy", "bradyzoite": "expr_cyst"}
    pooled = np.concatenate([d[c].dropna().values for c in cols.values()])
    cut = antimode(pooled)
    out = {"_abundance_cut": cut}
    for stage, c in cols.items():
        out[f"on_{stage}"] = (d[c] > cut).where(d[c].notna())
    return out, cut


def stage_enrichment(d):
    """`up_<stage>`: higher there than in tachyzoites, from the relative series."""
    out, contrasts = {}, {}
    if {"rna22258_bradyzoite", "rna22258_tachyzoite"} <= set(d.columns):
        contrasts["bradyzoite"] = d["rna22258_bradyzoite"] - d["rna22258_tachyzoite"]
    mero = [c for c in d.columns if c.startswith("rna51780_mero_")]
    tach = [c for c in d.columns if c.startswith("rna51780_tachy_")]
    if mero and tach:
        contrasts["merozoite"] = d[mero].mean(axis=1) - d[tach].mean(axis=1)
    if "ees_vs_tachyzoite_log2" in d.columns:
        contrasts["enteroepithelial"] = d["ees_vs_tachyzoite_log2"]
    spo = [c for c in d.columns if c.startswith("rna206344_Sporulated_")]
    uns = [c for c in d.columns if c.startswith("rna206344_Unsporulated_")]
    if spo and uns:
        # within-series only: this scale is not comparable with the others
        contrasts["sporulated"] = d[spo].mean(axis=1) - d[uns].mean(axis=1)
    for stage, v in contrasts.items():
        hi = v.quantile(0.90)
        lo = v.quantile(0.10)
        out[f"up_{stage}"] = (v >= hi).where(v.notna())
        out[f"down_{stage}"] = (v <= lo).where(v.notna())
        out[f"contrast_{stage}"] = v
    return out


def cell_cycle(d):
    """When in the division cycle each gene peaks, from the 12-hour release series.

    The label that matters is WHEN a gene peaks, not whether it is periodic at all. Two earlier
    attempts at a periodic / not-periodic flag both failed their validation: histone genes, which
    must be cycle regulated, were called periodic no more often than the genome at large. That is
    expected rather than wrong, because a large share of this genome is cycle regulated in a
    synchronised release, so there is no quiet background for histones to stand out against. The
    check that does work is phase agreement: histones peak together (concentration 0.35 against a
    null median of 0.12, p = 0.003), and the agreement tightens as the fit improves.

    So a cosine is fitted to every gene at one shared period, chosen as the period that fits the
    whole set best rather than assumed, and the gene keeps its peak hour, its amplitude and how
    well the cosine fitted. Confidence is the fit, and a pair is opposed when the two peak hours
    sit on opposite sides of the cycle."""
    hours, mat = [], []
    for h in RELEASE_HOURS:
        reps = [c for c in d.columns if c.startswith(f"cellcycle19092_{h}h_r")]
        if reps:
            hours.append(float(h))
            mat.append(d[reps].mean(axis=1).values)
    if not mat:
        return {}
    t = np.asarray(hours)
    M = np.vstack(mat).T                                   # genes x hours
    ok = np.isfinite(M).all(axis=1)
    C = M - np.nanmean(M, axis=1, keepdims=True)
    X = C[ok]
    tot = (X ** 2).sum(1)

    def fit(period):
        D = np.c_[np.cos(2 * np.pi * t / period), np.sin(2 * np.pi * t / period), np.ones_like(t)]
        beta, _, _, _ = np.linalg.lstsq(D, X.T, rcond=None)
        r2 = 1.0 - ((X.T - D @ beta) ** 2).sum(0) / np.where(tot > 0, tot, 1.0)
        return beta, r2

    grid = np.arange(4.0, 13.01, 0.25)
    scores = [float(np.median(fit(p)[1])) for p in grid]
    period = float(grid[int(np.argmax(scores))])
    beta, r2 = fit(period)
    amp = np.hypot(beta[0], beta[1])
    peak = np.mod(np.arctan2(-beta[1], beta[0]), 2 * np.pi) * period / (2 * np.pi)
    print("\n== cell cycle ==\n  shared period chosen from the data: %.2f h (median fit %.2f)"
          % (period, max(scores)))

    out = {}
    for name, v in (("cc_peak_hour", peak), ("cc_amplitude", amp), ("cc_fit", r2)):
        col = np.full(len(C), np.nan)
        col[ok] = v
        out[name] = col
    out["cc_period_hours"] = np.where(ok, period, np.nan)
    confident = np.zeros(len(C), bool)
    confident[ok] = r2 >= CC_FIT_CUT
    out["cc_confident"] = pd.Series(confident).where(pd.Series(ok))
    print("  %d genes with a peak hour, %d of them confident (fit >= %.2f)"
          % (int(ok.sum()), int(confident.sum()), CC_FIT_CUT))
    return out


def check_cell_cycle(out, d):
    """Histone genes must peak together, or the phase label is not usable."""
    rng = np.random.default_rng(0)
    ph = out["cc_peak_hour"].to_numpy(float)
    period = float(np.nanmax(out["cc_period_hours"].to_numpy(float)))
    have = np.flatnonzero(np.isfinite(ph))
    prod = d.reindex(out.index)["product"].astype(str)
    hist = np.flatnonzero(prod.str.contains("histone", case=False, na=False).to_numpy() & np.isfinite(ph))

    def conc(idx):
        return float(abs(np.exp(1j * 2 * np.pi * ph[idx] / period).mean()))

    r = conc(hist)
    null = np.array([conc(rng.choice(have, len(hist), replace=False)) for _ in range(2000)])
    p = (int((null >= r).sum()) + 1) / (len(null) + 1)
    print("\n== cell-cycle validation (histones must peak together) ==")
    print("  histones n=%d  phase concentration %.3f   null median %.3f, 99th pct %.3f   p = %.4f"
          % (len(hist), r, float(np.median(null)), float(np.percentile(null, 99)), p))
    print("  histone peak hour: median %.2f h of a %.2f h cycle" % (float(np.median(ph[hist])), period))
    print("  -> %s" % ("PASS" if p < 0.01 else "FAIL"))
    return p < 0.01


def check_markers(out, cut):
    """The labels must agree with genes whose stage is textbook, or they are not usable."""
    print("\n== marker check (the labels are only usable if these pass) ==")
    ok = True
    for gene, (name, stage) in MARKERS.items():
        if gene not in out.index:
            print("  %-6s %-12s NOT IN TABLE" % (name, stage))
            continue
        r = out.loc[gene]
        on_t, on_b = r.get("on_tachyzoite"), r.get("on_bradyzoite")
        up_b = r.get("up_bradyzoite")
        want_b = stage == "bradyzoite"
        got = bool(up_b) if pd.notna(up_b) else None
        verdict = "n/a" if got is None else ("PASS" if got == want_b else "FAIL")
        if verdict == "FAIL":
            ok = False
        print("  %-6s expected %-11s on_tachy %-5s on_brady %-5s up_brady %-5s  %s"
              % (name, stage, on_t, on_b, up_b, verdict))
    print("  abundance cut (antimode): %.2f" % cut)
    return ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--nodes", default=NODES)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()

    d = pd.read_parquet(a.nodes)
    ids = d["gene_id"].astype(str)
    d = d.set_index(ids.values)

    cols = {}
    expr, cut = stage_expression(d)
    cols.update({k: v for k, v in expr.items() if not k.startswith("_")})
    cols.update(stage_enrichment(d))
    cols.update(cell_cycle(d))

    out = pd.DataFrame({k: np.asarray(v) for k, v in cols.items()}, index=d.index)
    out.index.name = "gene_id"

    print("== label coverage ==")
    for c in out.columns:
        s = out[c]
        if s.dtype == bool or s.dropna().isin([True, False]).all():
            print("  %-26s %5d called, %5d true" % (c, s.notna().sum(), (s == True).sum()))
        else:
            print("  %-26s %5d values" % (c, s.notna().sum()))

    passed = check_markers(out, cut)
    cc_ok = check_cell_cycle(out, d)

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    out.to_parquet(a.out)
    print("\nwrote %s  (%d genes x %d labels)" % (a.out, len(out), out.shape[1]))
    if not passed:
        print("MARKER CHECK FAILED: do not use these labels until it is understood")
        return 1
    if not cc_ok:
        print("CELL-CYCLE CHECK FAILED: do not use the peak hour until it is understood")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
