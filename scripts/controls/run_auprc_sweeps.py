"""Figure 2 panels C to I: every design decision scored by the same AUPRC over the same controls.

The readout is `pair_auprc`: positives are the pairs measured to be related in Toxoplasma,
negatives are the pairs that disagree on at least three label axes, a fixed ten negatives are drawn
per positive so the no-information level is the same number in every panel, and five folds are
grouped by gene family. The readout was checked on synthetic planted modules and on the real corpus
spiked in a gradient before any of these arms were run (scripts/controls/test_pair_auprc.py).

    C  the curve itself at the kept setting: precision against recall
    D  weighting: what counts as one unit of evidence
    E  normalisation: what is done to a column before anything sees it
    F  how much of the variance is kept
    G  the embedding method
    H  the clustering: neighbours considered, then the Leiden resolution
    I  a learner on top of the clustering

Every arm appends its five folds to the output CSV as it finishes, so the run is resumable and
chainable and needs no agent watching it.

    python scripts/controls/run_auprc_sweeps.py [--panels C D E F G H I] [--out CSV]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_auprc as A          # noqa: E402

BATTERY = "/media/carruthers/mnt2/parascape/infer_bench/F2_battery_2026_12_19"
# The staircase, as Einar settled it on 2026-12-22: every level is held at what the level before
# it WON, not at what the pipeline happens to do today. "In each step we pick the best option."
#   D preprocessing  -> scored against its control, then z-scored   (66.5, over 57.1 for centring)
#   E representation -> 99 % of the variance, not whitened          (free, and it saves the compute)
#   H imputation     -> a value drawn from the column itself        (13 -> 31 inside protein)
# `pcs:nw` is 99 % of the variance without whitening, recomputed under whatever preprocessing is in
# force, so the component count follows the decision above it instead of being frozen at 313.
PREP = "cols:dedup95 && all combined | RNA vs control && prep:unit"
REPR = PREP + " && pcs:nw"
FINAL = REPR + " && impute:random"
BASE = FINAL
OLD_BASE = "cols:dedup95 && all combined | RNA centred && pcs:all"
OUT = os.path.join(A.CONTROLS, "auprc_sweeps.csv")
CURVE = os.path.join(A.CONTROLS, "auprc_curve_C.csv")

#: What counts as one KIND of data in the category panel. Einar 2026-12-22: "there is one item
#: missing from I, and that is the 3Di" and "there is much more information in sequence than in
#: protein, which does not make sense". Both come from the same cause: `sequence / structure` was
#: one bar carrying a 320-column protein language model, the Foldseek 3Di alphabet, secondary
#: structure, domains and the sequence features together, so the bar was really the language model.
#: Each is now its own category, named for what it is.
CATEGORIES = {
    "RNA-seq": ("rna_",),
    "language model": ("sequence / structure:esm",),
    "3Di": ("sequence / structure:3di",),
    "secondary structure": ("sequence / structure:secondary_structure",),
    "domains and sequence": ("sequence / structure:domain", "sequence / structure:sequence",
                             "sequence / structure:structure_computed",
                             "sequence / structure:structure_measured"),
    "ribosome profiling": ("ribosome profiling",),
    "MS abundance": ("MS abundance",),
    "CRISPR fitness screens": ("CRISPR fitness screens",),
    "conservation": ("conservation",),
    "chromatin": ("chromatin",),
    "PTM": ("PTM",),
}


def category_blocks(P, D, want, view="all combined | RNA centred"):
    """The block names one category covers, under the view the chain is running in.

    The view matters: the RNA block is called `rna_centred` in one and `rna_contrasts` in another,
    so a category looked up under the wrong view intersects with nothing (2026-12-22)."""
    from parascape import label_benchmark as LB
    keys = CATEGORIES[want]
    out = []
    for n in LB.config_blocks(D, view):
        if n in P.INTERACTION_BLOCKS:
            continue
        if any(n.startswith(k) if k.endswith("_") else (n == k or n.split(":")[0] == k)
               for k in keys):
            out.append(n)
    return out


#: panel -> (arm name, configuration). The first arm of every panel is the kept setting, so a panel
#: reads as "this is what we do, and this is what the alternatives would have given".
ARMS = {
    # Each panel varies ONE thing. The first version did not, and three of the four panels could
    # not be read because of it (found when Einar refused the result, 2026-12-22):
    #   E  `prep:centred` scored exactly what `prep:straight` scored, because the readout centres
    #      the embedding before taking the cosine, so centring the columns first can change
    #      nothing. That arm was a null by construction, not a finding.
    #   F  `pcs:all` is no reduction AND no whitening, while `pcs:313` is a PCA that also whitens,
    #      so the panel moved the component count and the whitening together.
    #   G  the PCA arm kept all 1,133 axes while every other method was asked for 20, so the panel
    #      moved the method and the width together.
    # Here the component count is swept with whitening off everywhere, whitening is an arm of the
    # normalisation panel where it belongs, and every method is asked for the same 20 axes.
    # Einar 2026-12-22: a flat panel is only believable if the panel COULD have moved. The last two
    # arms plant a relation in the mass-spectrometry block and then read it at two block weights, so
    # the panel carries its own proof that the weighting machinery reaches the score.
    "D": [("per sample (kept)", BASE + " && cw:sample"),
          ("per study", BASE + " && cw:study"),
          ("halfway", BASE + " && cw:sqrt"),
          ("capped at ten", BASE + " && cw:cap10"),
          ("blocks equal", BASE + " && weights:equal"),
          ("MS planted, MS large", BASE, "ms_plant_large"),
          ("MS planted, MS small", BASE, "ms_plant_small"),
          ("MS planted, MS large, MS pairs", BASE, "ms_plant_large|ms"),
          ("MS planted, MS small, MS pairs", BASE, "ms_plant_small|ms"),
          ("MS pairs, nothing planted", BASE, "|ms")],
    # D, rebuilt 2026-12-22: Einar refused a weighting panel that could not move. The question
    # underneath it is what each KIND of data carries, so the panel is now one arm per category,
    # scored on the same pairs, and drawn as an UpSet: the bar is the area, the dots say which
    # categories the arm was built from.
    "D": [("all data (kept)", BASE)] + [
        (("only:%s" % c), BASE, "only:%s" % c) for c in CATEGORIES] + [
        (("without:%s" % c), BASE, "without:%s" % c) for c in CATEGORIES] + [
        ("MS planted, MS large, MS pairs", BASE, "ms_plant_large|ms"),
        ("MS planted, MS small, MS pairs", BASE, "ms_plant_small|ms")],
    # J: what stands in for a measurement that was never made, five folds each. Einar 2026-12-22.
    # "left missing" is what the pipeline does today; "random values" draws from the same column,
    # so it keeps the shape of the column and destroys only which gene carries which value.
    "J": [("left missing (kept)", BASE),
          ("zeros", BASE + " && impute:zeros"),
          ("column median", BASE + " && impute:median"),
          ("random values", BASE + " && impute:random")],
    # L: what imputation costs where data is actually missing. Einar 2026-12-22 did not believe
    # that filling in a never-made measurement changes nothing; over the whole matrix it barely
    # does, because the matrix is dominated by RNA-seq, which measures 94 % of genes. Within one
    # category it is a different question: MS abundance measures 3,005 of 8,140 genes.
    # L sits BELOW the imputation decision in the staircase, so it is built on the representation
    # winner, not on FINAL: FINAL already carries impute:random and every arm would collapse onto
    # it (seen in the first rebased run, 2026-12-22).
    "L": [(("%s, %s" % (c, how)), REPR + ("" if how == "left missing" else " && impute:%s" % tok),
           None if c == "all data" else "only:%s" % c)
          for c in ("all data", "MS abundance", "3Di", "CRISPR fitness screens")
          for how, tok in (("left missing", None), ("zeros", "zeros"),
                           ("column median", "median"), ("random values", "random"))],
    # K: the categories again, each scored ONLY on the pairs whose both genes that category
    # measured. Einar 2026-12-22 found the all-pairs ranking implausible; a category that measures
    # 3,005 of 8,140 genes cannot place most pairs at all, so over every pair it is judged on its
    # coverage as much as on what it carries. This panel judges it on what it carries.
    "K": [("all data (kept)", BASE)] + [
        (("only:%s" % c), BASE, "only:%s|covered" % c) for c in CATEGORIES] + [
        (("without:%s" % c), BASE, "without:%s|covered" % c) for c in CATEGORIES],
    "E": [("median centred (kept)", BASE + " && prep:straight"),
          ("median centred, z-scored", BASE + " && prep:unit"),
          ("against control", "cols:dedup95 && all combined | RNA vs control && pcs:all "
                              "&& prep:straight"),
          ("against control, z-scored", "cols:dedup95 && all combined | RNA vs control "
                                        "&& pcs:all && prep:unit"),
          ("centred and against control", "cols:dedup95 && all combined | RNA centred + vs "
                                          "control (current) && pcs:all && prep:straight"),
          ("raw columns", "cols:dedup95 && all combined | RNA no correction && pcs:all "
                          "&& prep:straight"),
          ("raw, z-scored", "cols:dedup95 && all combined | RNA no correction && pcs:all "
                            "&& prep:unit"),
          ("median / MAD", "cols:dedup95 && all combined | RNA median/MAD && pcs:all"),
          ("quantile, all conditions", "cols:dedup95 && all combined | RNA quantile normalised "
                                       "across all conditions && pcs:all"),
          ("quantile, within study", "cols:dedup95 && all combined | RNA quantile normalised "
                                     "within each study && pcs:all"),
          ("ComBat, no covariates", "cols:dedup95 && all combined | RNA ComBat, no covariates "
                                    "(control arm) && pcs:all"),
          ("ComBat, lineage kept", "cols:dedup95 && all combined | RNA ComBat protecting "
                                   "parasite lineage && pcs:all"),
          ("batch effect removed", "cols:dedup95 && all combined | RNA removeBatchEffect, "
                                   "lineage design kept && pcs:all"),
          ("typical variation", "cols:dedup95 && all combined | RNA TVN, centred && pcs:all"),
          ("median of replicates", "cols:dedup95 && all combined | RNA median of replicates, "
                                   "centred + vs control && pcs:all"),
          ("ranked in study", BASE + " && rank:rank"),
          ("whitened columns", BASE + " && prep:whitened")],
    # Einar 2026-12-21: the level is two yes-or-no choices, reduce and whiten, so it is drawn as
    # an UpSet of their four combinations and the fixed component counts are dropped.
    # whitening here is PCA whitening; the old "no reduction, whitened" arm set prep:whitened,
    # which collides with the prep:unit the preprocessing level won, so it is gone (2026-12-22).
    "F": [("no reduction", PREP + " && pcs:all"),
          ("99 % (kept)", PREP + " && pcs:nw"),
          ("99 %, whitened", PREP + " && pcs:")],

    "E_OLD": [("none (kept)", BASE + " && prep:straight"),
          ("z-score", BASE + " && prep:unit"),
          ("whitened", BASE + " && prep:whitened"),
          ("ranked in study", BASE + " && rank:rank"),
          ("median / MAD", "cols:dedup95 && all combined | RNA median/MAD && pcs:all"),
          ("quantile", "cols:dedup95 && all combined | RNA quantile normalised across all "
                       "conditions && pcs:all"),
          ("quantile in study", "cols:dedup95 && all combined | RNA quantile normalised within "
                                "each study && pcs:all")],
    "F_OLD": [("all 1,133 (kept)", BASE),
          ("313 (99 % of variance)", "cols:dedup95 && all combined | RNA centred && pcs:313nw"),
          ("100", "cols:dedup95 && all combined | RNA centred && pcs:100nw"),
          ("20", "cols:dedup95 && all combined | RNA centred && pcs:20nw")],
    "G": [("PCA, 99 % (kept)", FINAL),
          ("PCA, 20 axes", FINAL.replace("pcs:nw", "pcs:20nw")),
          ("UMAP", FINAL + " && map20:umap"),
          ("t-SNE", FINAL + " && map20:tsne"),
          ("PHATE", FINAL + " && map20:phate"),
          ("Isomap", FINAL + " && map20:isomap"),
          ("spectral", FINAL + " && map20:spectral"),
          ("kernel PCA", FINAL + " && space:kpca"),
          ("Mashup", FINAL + " && space:mashup"),
          ("BIONIC", FINAL + " && space:bionic"),
          ("rank average", FINAL + " && space:rankavg"),
          ("random axes", FINAL + " && map20:rand20")],
}

#: the two controls every bar panel carries: the bottom of the scale and the top of it. Permuting
#: the rows of the finished embedding keeps every column and every correlation between columns and
#: destroys only which gene each row belongs to, so nothing about a pair can be read and the
#: expected normalised area is zero. Adding the measured relation back as extra axes is the answer
#: handed over rather than inferred, so it is what the readout reaches when it cannot do better.
CONTROLS_ARMS = [("permuted genes", BASE + " && shuffle:genes", None),
                 ("relation added", BASE, "spike")]
SPIKE = 0.35
MS_BLOCK = "MS abundance:protein_abundance"
MS_LARGE, MS_SMALL = 100.0, 0.01
MS_PLANT = 1.5          # the planted relation, in standard deviations of the MS columns

#: panel H: neighbours considered, then the Leiden resolution, scored by co-clustering frequency
# Einar 2026-12-22, twice: five times the RANGE on both axes, and then five times as many VALUES
# on each. Twenty by twenty, spaced geometrically, so the panel shows the whole surface rather
# than four corners of it.
KNN = (5, 6, 8, 9, 11, 14, 17, 21, 26, 32, 39, 48, 59, 73, 89, 110, 135, 166, 203, 250)
RES = (0.002, 0.00291, 0.00424, 0.00617, 0.00897, 0.0131, 0.019, 0.0277, 0.0403, 0.0586,
       0.0853, 0.124, 0.181, 0.263, 0.383, 0.557, 0.811, 1.18, 1.72, 2.5)
CONSENSUS = 5


def load_sweeps(path):
    """Every row written so far, from the JSONL beside `path`."""
    j = os.path.splitext(path)[0] + ".jsonl"
    if not os.path.exists(j):
        return pd.DataFrame()
    return pd.DataFrame([json.loads(l) for l in open(j) if l.strip()])


def done_arms(path):
    """Arms already in the output, so a restart does not repeat work."""
    t = load_sweeps(path)
    if not len(t):
        return set()
    return set(zip(t["panel"].astype(str), t["arm"].astype(str)))


def append(path, rows):
    """One JSON object per line, because the panels do not all carry the same columns.

    The first version appended to a CSV, whose header was written by whichever panel ran first; a
    later panel with more columns then wrote rows the header could not describe and the file no
    longer parsed (2026-12-22). A line of JSON carries its own field names, so a panel may add a
    column without breaking what is already written."""
    df = pd.DataFrame(rows)
    with open(os.path.splitext(path)[0] + ".jsonl", "a") as fh:
        for r in rows:
            fh.write(json.dumps({k: (None if isinstance(v, float) and not np.isfinite(v) else v)
                                 for k, v in r.items()}) + "\n")
    return df


def plant_in_ms(D, pos, strength=MS_PLANT):
    """A copy of the corpus with the measured relation written INTO the mass-spectrometry block.

    The relation is put in one block and one block only, so a panel that claims to change how much
    a block counts can be checked: read the same planted corpus with that block counted heavily and
    with it counted for almost nothing, and the two numbers say whether the weighting reaches the
    score at all. Genes the block never measured stay unmeasured."""
    B = np.asarray(D["blocks"][MS_BLOCK], np.float64).copy()
    Z = A.spike_axes(pos, len(B), 1.0, k=min(B.shape[1], 26))
    k = min(B.shape[1], Z.shape[1])
    sd = np.nanstd(B[:, :k], axis=0)
    sd = np.where(np.isfinite(sd) & (sd > 0), sd, 1.0)
    B[:, :k] = B[:, :k] + strength * sd * Z[:, :k]
    out = dict(D)
    out["blocks"] = dict(D["blocks"])
    out["blocks"][MS_BLOCK] = B.astype(np.float32)
    return out


def with_block_weight(D, block, factor):
    """A copy of the corpus in which one block is given `factor` as its weight, outright.

    Not a multiple of the weight it had: `reduced` reads a weight of zero as "unset" and falls back
    to one, so the mass-spectrometry block, whose curated weight IS zero, came back at one however
    it was multiplied, and the two arms meant to bracket the panel were the same arm (2026-12-22).
    """
    out = dict(D)
    out["curated_weights"] = dict(D["curated_weights"])
    out["curated_weights"][block.split(":")[-1]] = float(factor)
    return out


def ms_covered(D, scored):
    """The labelled set cut down to the pairs whose BOTH genes the MS block actually measured.

    A block weight can only move what that block measures. The MS block covers 37 per cent of the
    genes and 53 per cent of the control pairs, so a relation planted in it and then weighted up is
    diluted almost away when every pair is scored, and the arm that is supposed to prove the
    weighting reaches the score proves nothing. Scored on the pairs the block measures, it does."""
    ms = np.isfinite(np.asarray(D["blocks"][MS_BLOCK], float)).any(1)
    out = []
    for k, p, y in scored:
        a, b = A.unpack(p)
        m = ms[a] & ms[b]
        if y[m].sum() >= A.MIN_POS // 2:
            out.append((k, p[m], y[m]))
    return out



def covered_pairs(P, D, want, scored, view="all combined | RNA centred"):
    """The labelled set cut to the pairs whose both genes this category measured."""
    seen = None
    for n in category_blocks(P, D, want, view):
        B = np.asarray(D["blocks"][n], float)
        if B.ndim == 1:
            B = B[:, None]
        got = np.isfinite(B).any(1)
        seen = got if seen is None else (seen | got)
    if seen is None:
        return []
    out = []
    for k, p, y in scored:
        a, b = A.unpack(p)
        m = seen[a] & seen[b]
        if y[m].sum() >= A.MIN_POS // 2:
            out.append((k, p[m], y[m]))
    return out


def embed(P, D, cfg, extra=None, pos=None):
    """The embedding of one arm, after whatever that arm does to the corpus or to the result."""
    extra = (extra or "").split("|")[0] or None
    if extra and (extra.startswith("only:") or extra.startswith("without:")):
        from parascape import label_benchmark as LB
        drop = extra.startswith("without:")
        want = extra.split(":", 1)[1]
        # This branch builds its own embedding, so it has to honour the decisions the levels
        # above it made, or the category bars are measured on a different pipeline from the rest
        # of the figure (Einar 2026-12-22: "everything else decided previously").
        view, prep, space, fill = "all combined | RNA centred", None, "all", None
        for tok in cfg.split("&&"):
            tok = tok.strip()
            if tok.startswith("prep:"):
                prep = tok[5:]
            elif tok.startswith("pcs:"):
                space = tok[4:]
            elif tok.startswith("impute:"):
                fill = tok[7:]
            elif tok.startswith("cols:") or not tok:
                continue
            elif "|" in tok:
                view = tok
        mine = set(category_blocks(P, D, want, view))
        if not mine:
            raise SystemExit("no blocks for category %r under %r" % (want, view))
        names = [n for n in LB.config_blocks(D, view)
                 if n not in P.INTERACTION_BLOCKS and ((n in mine) != drop)]
        if not names:
            raise SystemExit("category %r leaves nothing" % want)
        # Einar 2026-12-22 doubted this panel, and he was right to: the category arms skipped the
        # column filter every other arm goes through, so "without PTM" ran on 1,199 columns while
        # "all data" ran on 1,133 and the bars differed by the filter as well as by the category.
        Dc = P.select_columns(D, names, "dedup95")
        if prep is not None:
            Dc = P.prepare(Dc, names, prep)
        if fill is not None:
            Dc = P.impute(Dc, names, fill)
        E = P.reduced(Dc, names, space)
        return np.nan_to_num(np.asarray(E, np.float64))
    if extra in ("ms_plant_large", "ms_plant_small"):
        D = plant_in_ms(D, pos)
        D = with_block_weight(D, MS_BLOCK,
                              MS_LARGE if extra == "ms_plant_large" else MS_SMALL)
    E, _n = P.embedding(D, cfg)
    E = np.nan_to_num(np.asarray(E, np.float64))
    if extra == "spike":
        E = np.hstack([E, A.spike_axes(pos, len(E), SPIKE)])
    return E


def panel_curve(E, scored, path):
    """Panel C: precision on a fixed recall grid, one row per fold, plus the area."""
    grid = np.linspace(0.0, 1.0, 101)
    rows = []
    for k, p, y in scored:
        s = A.cosine_scores(E, p)
        pr = A.pr_curve(y, s, grid)
        got = A.auprc(y, s)
        rows.extend(dict(fold=k, recall=float(r), precision=float(v),
                         auprc=got["auprc"], no_information=got["no_information"])
                    for r, v in zip(grid, pr))
    pd.DataFrame(rows).to_csv(path, index=False)
    print("  panel C curve -> %s" % path, flush=True)


def cluster_scores(E, scored, knn, res, seed=0):
    """Co-clustering frequency over the consensus seeds, ties broken by the cosine."""
    from parascape import cluster_all as CA
    parts = []
    for s in range(CONSENSUS):
        part, *_ = CA.consensus_partition(E, knn=knn, resolution=res, consensus=1,
                                          seed=seed + s, method="leiden_cpm")
        parts.append(np.asarray(part))
    sizes = np.bincount(parts[0])
    rows = []
    for k, p, y in scored:
        s = A.cocluster_scores(parts, p, tie=A.cosine_scores(E, p))
        got = A.auprc(y, s)
        if got is not None:
            rows.append(dict(fold=k, clusters=int(len(sizes)),
                             largest_share=100.0 * sizes.max() / sizes.sum(), **got))
    return rows


def learner_scores(E, scored, knn, res, seed=0):
    """Panel I: a learner over pair features, trained on four folds and tested on the fifth.

    The features are what the map already knows about a pair -- how close the two genes are, how
    often they land in one community, how much of their neighbourhood they share, and how high each
    one ranks in the list of the other. Nothing about the pair label enters a feature, and the genes
    of the test fold are in no training pair, so the number is honest in the same way the other
    panels are."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.neighbors import NearestNeighbors
    from parascape import cluster_all as CA

    parts = [np.asarray(CA.consensus_partition(E, knn=knn, resolution=res, consensus=1,
                                               seed=seed + s, method="leiden_cpm")[0])
             for s in range(CONSENSUS)]
    X = E - E.mean(0)
    nrm = np.linalg.norm(X, axis=1, keepdims=True)
    X = X / np.where(nrm > 0, nrm, 1.0)
    nn = NearestNeighbors(n_neighbors=51, metric="cosine").fit(X)
    _d, ind = nn.kneighbors(X)
    nbr = [set(r[1:]) for r in ind]
    rank = [{g: i for i, g in enumerate(r[1:])} for r in ind]

    def feats(p):
        a, b = A.unpack(p)
        cos = np.einsum("ij,ij->i", X[a], X[b])
        co = A.cocluster_scores(parts, p)
        shared = np.array([len(nbr[i] & nbr[j]) for i, j in zip(a, b)], float)
        ra = np.array([rank[i].get(j, 99) for i, j in zip(a, b)], float)
        rb = np.array([rank[j].get(i, 99) for i, j in zip(a, b)], float)
        return np.column_stack([cos, co, shared, np.minimum(ra, rb), np.maximum(ra, rb)])

    rows = []
    for k, p, y in scored:
        tr = [(pp, yy) for kk, pp, yy in scored if kk != k]
        Xtr = np.vstack([feats(pp) for pp, _ in tr])
        ytr = np.concatenate([yy for _, yy in tr])
        m = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.08,
                                           random_state=seed).fit(Xtr, ytr)
        got = A.auprc(y, m.predict_proba(feats(p))[:, 1])
        if got is not None:
            rows.append(dict(fold=k, **got))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--battery", default=BATTERY)
    ap.add_argument("--panels", nargs="*", default=["C", "D", "E", "F", "G", "H", "I", "J", "K", "L"])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    D, gfold, pos, neg, P = A.load_corpus(a.battery)
    scored = A.labelled_set(pos, neg, gfold)
    n_pos = sum(int(y.sum()) for _k, _p, y in scored)
    n_neg = sum(int((~y).sum()) for _k, _p, y in scored)
    print("%d positives, %d negatives, no-information level %.4f"
          % (n_pos, n_neg, n_pos / (n_pos + n_neg)), flush=True)
    json.dump(dict(positives=n_pos, negatives=n_neg,
                   no_information=n_pos / (n_pos + n_neg), ratio=A.RATIO,
                   negative_level=A.NEG_LEVEL, folds=A.FOLDS),
              open(os.path.join(A.CONTROLS, "auprc_set.json"), "w"), indent=1)

    have = done_arms(a.out)
    Ebase = None

    if "C" in a.panels:
        Ebase = embed(P, D, BASE)
        panel_curve(Ebase, scored, CURVE)

    for panel in ("D", "E", "F", "G", "J", "K", "L"):
        if panel not in a.panels:
            continue
        for arm in list(ARMS[panel]) + CONTROLS_ARMS:
            name, cfg, extra = (arm + (None,))[:3] if len(arm) < 3 else arm
            if (panel, name) in have:
                print("%s %-22s already done" % (panel, name), flush=True)
                continue
            t0 = time.time()
            try:
                E = embed(P, D, cfg, extra, pos)
            except Exception as exc:                      # an arm that cannot run is recorded
                print("%s %-22s FAILED: %s" % (panel, name, exc), flush=True)
                append(a.out, [dict(panel=panel, arm=name, cfg=cfg, fold=-1,
                                    failed=str(exc)[:200])])
                continue
            if str(extra).endswith("|ms"):
                on = ms_covered(D, scored)
            elif str(extra).endswith("|covered"):
                on = covered_pairs(P, D, extra.split(":", 1)[1].split("|")[0], scored,
                                   next((t.strip() for t in cfg.split("&&")
                                         if "|" in t), "all combined | RNA centred"))
            else:
                on = scored
            if not on:
                print("%s %-22s SKIPPED: too few covered pairs" % (panel, name), flush=True)
                continue
            rows = A.score_arm(on, lambda p, E=E: A.cosine_scores(E, p))
            df = append(a.out, [dict(panel=panel, arm=name, cfg=cfg,
                                     pair_set=("MS-covered" if str(extra).endswith("|ms") else
                                       "covered" if on is not scored else "all"),
                                     components=int(E.shape[1]), **r) for r in rows])
            print("%s %-22s normalised AUPRC %6.2f (SD %.2f)  %d axes  %.0f s"
                  % (panel, name, df["normalised_auprc"].mean(),
                     df["normalised_auprc"].std(), E.shape[1], time.time() - t0), flush=True)

    if "H" in a.panels:
        Ebase = embed(P, D, BASE) if Ebase is None else Ebase
        for knn in KNN:
            for res in RES:
                name = "k %d, res %g" % (knn, res)
                if ("H", name) in have:
                    continue
                t0 = time.time()
                rows = cluster_scores(Ebase, scored, knn, res, a.seed)
                df = append(a.out, [dict(panel="H", arm=name, cfg="knn=%d res=%g" % (knn, res),
                                         knn=knn, resolution=res, **r) for r in rows])
                print("H %-22s normalised AUPRC %6.2f (SD %.2f)  %d clusters  %.0f s"
                      % (name, df["normalised_auprc"].mean(), df["normalised_auprc"].std(),
                         df["clusters"].iloc[0], time.time() - t0), flush=True)

    if "I" in a.panels:
        Ebase = embed(P, D, BASE) if Ebase is None else Ebase
        prev = load_sweeps(a.out)
        best = (15, 0.2)
        if len(prev) and (prev["panel"] == "H").any():
            h = prev[prev["panel"] == "H"].groupby(["knn", "resolution"])["normalised_auprc"].mean()
            best = tuple(h.idxmax())
        knn, res = int(best[0]), float(best[1])
        print("I: the learner sits on k %d, resolution %g" % (knn, res), flush=True)
        if ("I", "closeness alone") not in have:
            rows = A.score_arm(scored, lambda p: A.cosine_scores(Ebase, p))
            append(a.out, [dict(panel="I", arm="closeness alone", cfg=BASE, **r) for r in rows])
        if ("I", "co-clustering alone") not in have:
            rows = cluster_scores(Ebase, scored, knn, res, a.seed)
            append(a.out, [dict(panel="I", arm="co-clustering alone",
                                cfg="knn=%d res=%g" % (knn, res), **r) for r in rows])
        for nm, cfg, extra in CONTROLS_ARMS:
            if ("I", nm) in have:
                continue
            rows = A.score_arm(scored, lambda p, E=embed(P, D, cfg, extra, pos):
                               A.cosine_scores(E, p))
            append(a.out, [dict(panel="I", arm=nm, cfg=cfg, **r) for r in rows])
        if ("I", "learner on both") not in have:
            t0 = time.time()
            rows = learner_scores(Ebase, scored, knn, res, a.seed)
            df = append(a.out, [dict(panel="I", arm="learner on both",
                                     cfg="knn=%d res=%g" % (knn, res), **r) for r in rows])
            print("I learner             normalised AUPRC %6.2f (SD %.2f)  %.0f s"
                  % (df["normalised_auprc"].mean(), df["normalised_auprc"].std(),
                     time.time() - t0), flush=True)

    print("done -> %s" % a.out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
