"""Figure 2 panel B: predict HELD-OUT MEASUREMENTS, not held-out labels.

Einar 2026-12-21: "we want to capture all the information that exists within this data set", and
the premise of the paper is that some data predict other data. A curated label can only be asked
about the ~1,000 genes somebody has already annotated, along four axes; a measurement column can be
asked about every gene that was measured in it. This readout therefore hides whole STUDIES (and,
for the modalities whose columns carry no study id, whole BLOCKS, so that RNA is not the only thing
tested) and reads them back from everything that is left.

Two crossed five-fold splits, so neither the study nor the gene can leak:

  * the held-out units (97 RNA studies + the measurement blocks) are split into five folds; the
    columns of the held-out fold are blanked BEFORE the embedding is built, so the representation
    never saw them;
  * the genes are split into five folds by gene family; fold k of the units is scored on gene
    fold k, so each of the five values is a different study fold AND a different gene fold.

One multi-output ridge per fold predicts every held-out column at once from the embedding of the
held-out genes. Each column is scored by Spearman on the genes that were actually measured in it.

    python scripts/infer_bench/f2_heldout_studies.py --out DIR [--settings ...] [--tag NAME]

Writes <tag>.csv: one row per setting, fold and metric.
"""
import argparse
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

#: Blocks that are measurements of genes and can therefore be hidden and predicted. Sequence,
#: structure, ESM and conservation are properties computed from the genome rather than an
#: experiment, so they stay available as predictors and are never a target.
TARGET_BLOCKS = ("ribosome profiling:translation", "MS abundance:protein_abundance",
                 "PTM:modification", "IP-MS / proximity", "crosslinks",
                 "chromatin:chromatin", "CRISPR fitness screens:fitness")
MIN_GENES = 30          # a column needs this many measured held-out genes to be scored
FOLDS = 5


def held_out_units(D, rna_key="b"):
    """Every unit that can be hidden as a whole, as (kind, name) -> the columns it owns.

    An RNA study owns the columns of the RNA block whose names begin with its accession; a
    measurement block with no column identities owns all of its own columns."""
    units = {}
    cols = [str(c) for c in D["rna_columns"][rna_key]]
    for j, c in enumerate(cols):
        units.setdefault(("rna", c.split("|")[0]), []).append(j)
    for name in TARGET_BLOCKS:
        if name in D["blocks"]:
            units[("block", name)] = list(range(D["blocks"][name].shape[1]))
    return units


def fold_of_units(units, folds=FOLDS, seed=0):
    """Assign each unit to a fold, keeping the big and the small ones spread evenly."""
    rng = np.random.default_rng(seed)
    order = sorted(units, key=lambda u: (-len(units[u]), str(u)))
    out, load = {}, np.zeros(folds)
    for u in order:
        k = int(np.argmin(load + rng.random(folds) * 1e-6))
        out[u] = k
        load[k] += len(units[u])
    return out


def blanked(D, units, hide, rna_block):
    """A copy of the corpus with every column of the hidden units set to NaN.

    Blanking rather than deleting keeps the column count and so the shape of every downstream
    setting identical between folds; a column that is NaN everywhere carries no information into
    the embedding."""
    E = dict(D)
    E["blocks"] = dict(D["blocks"])
    for kind, name in hide:
        if kind == "rna":
            B = np.asarray(E["blocks"][rna_block], np.float32).copy()
            B[:, units[(kind, name)]] = np.nan
            E["blocks"][rna_block] = B
        else:
            E["blocks"][name] = np.full_like(np.asarray(E["blocks"][name], np.float32), np.nan)
    return E


def measured_of(D, name):
    """The recorded measured/filled mask of one block, or all-True when the corpus predates it."""
    packed = (D.get("block_measured") or {}).get(name)
    shape = (D.get("block_measured_shape") or {}).get(name)
    if packed is None or shape is None:
        return None
    return np.unpackbits(packed)[:int(np.prod(shape))].reshape(shape).astype(bool)


def targets(D, units, hide, rna_block):
    """The true values of the hidden columns, and whether each was MEASURED or filled.

    A block shows a filled value and a measured one identically, so scoring a model against the
    block as it stands scores it partly against numbers the pipeline invented -- and median fill
    puts ONE value in every hole of a column, which is trivially predictable, so the score rises
    as more of the column is invented. Returning the mask lets the score ignore those entries
    (Einar 2026-12-21: "are we sure that the held out test ... is a good readout?")."""
    out, ok = [], []
    for kind, name in hide:
        if kind == "rna":
            idx = units[(kind, name)]
            out.append(np.asarray(D["blocks"][rna_block], np.float64)[:, idx])
            m = measured_of(D, rna_block)
            ok.append(m[:, idx] if m is not None else np.ones_like(out[-1], bool))
        else:
            out.append(np.asarray(D["blocks"][name], np.float64))
            m = measured_of(D, name)
            ok.append(m if m is not None else np.ones_like(out[-1], bool))
    if not out:
        z = np.zeros((len(D["fam"]), 0))
        return z, z.astype(bool)
    return np.hstack(out), np.hstack(ok)


def gene_folds(fam, folds=FOLDS, seed=0):
    """Fold index per gene, whole gene families kept together."""
    from sklearn.model_selection import GroupKFold
    f = np.empty(len(fam), int)
    for k, (_t, v) in enumerate(GroupKFold(n_splits=folds).split(np.zeros(len(fam)), groups=fam)):
        f[v] = k
    return f


def score_fold(X_tr, Y_tr, X_te, Y_te, alpha=10.0, M_tr=None, M_te=None):
    """Fit one multi-output ridge and score every held-out column four ways.

    The four metrics are the candidates panel B is choosing between, measured on exactly the same
    predictions so that the only thing that differs between them is the metric."""
    from sklearn.linear_model import Ridge
    import scipy.stats as st
    # a filled value is not a measurement: it trains nothing and it scores nothing
    if M_tr is not None:
        Y_tr = np.where(M_tr, Y_tr, np.nan)
    if M_te is not None:
        Y_te = np.where(M_te, Y_te, np.nan)
    mu = np.nanmean(Y_tr, axis=0)
    mu = np.where(np.isfinite(mu), mu, 0.0)
    Yf = np.where(np.isfinite(Y_tr), Y_tr, mu)
    m = Ridge(alpha=alpha).fit(X_tr, Yf)
    P = m.predict(X_te)
    sp, pe, r2, top, w = [], [], [], [], []
    for j in range(Y_te.shape[1]):
        ok = np.isfinite(Y_te[:, j])
        if ok.sum() < MIN_GENES:
            continue
        y, p = Y_te[ok, j], P[ok, j]
        if np.std(y) == 0 or np.std(p) == 0:
            continue
        sp.append(st.spearmanr(y, p).statistic)
        pe.append(float(np.corrcoef(y, p)[0, 1]))
        r2.append(1.0 - np.sum((y - p) ** 2) / np.sum((y - np.mean(y)) ** 2))
        k = max(1, int(round(0.1 * len(y))))
        hit = np.argsort(-p)[:k]
        top.append(float(np.mean(y[hit] >= np.sort(y)[-k])))
        w.append(ok.sum())
    if not sp:
        return None
    w = np.asarray(w, float)
    return dict(spearman=float(np.average(sp, weights=w)), pearson=float(np.average(pe, weights=w)),
                r2=float(np.average(r2, weights=w)), top_decile=float(np.average(top, weights=w)),
                columns=len(sp), genes=int(w.sum()))


def spiked(Y, frac, seed=0):
    """The held-out answer itself, standardised and mixed with noise, as extra embedding axes.

    This is the POSITIVE CONTROL of the panel. The arms are read against two anchors: the shuffled
    arm, where nothing about the gene survives and the score is the bottom of the metric, and this
    one, where the answer is handed to the learner and the score is the ceiling it can reach on
    this data. `frac` is the share of the variance that is the answer, so 1.0 is pure leakage and
    smaller values are a stated signal-to-noise level."""
    rng = np.random.default_rng(seed)
    Z = np.where(np.isfinite(Y), Y, np.nan)
    mu = np.nanmean(Z, axis=0)
    sd = np.nanstd(Z, axis=0)
    mu = np.where(np.isfinite(mu), mu, 0.0)
    sd = np.where(np.isfinite(sd) & (sd > 0), sd, 1.0)
    Z = np.where(np.isfinite(Z), (Z - mu) / sd, 0.0)
    f = float(np.clip(frac, 0.0, 1.0))
    return np.sqrt(f) * Z + np.sqrt(1.0 - f) * rng.standard_normal(Z.shape)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", default="baseline")
    ap.add_argument("--settings", nargs="*", default=[""])
    ap.add_argument("--tag", default="heldout")
    ap.add_argument("--rna-block", default="rna_centred")
    ap.add_argument("--rna-key", default="b")
    ap.add_argument("--alpha", type=float, default=10.0)
    ap.add_argument("--spike", type=float, default=None,
                    help="POSITIVE CONTROL: put the held-out answer back into the embedding, mixed "
                         "with noise. 1.0 is the pure answer and marks the ceiling of the metric; "
                         "a value between 0 and 1 is a known signal-to-noise level, so the same "
                         "arm run at several values calibrates how the metric responds "
                         "(Einar 2026-12-21).")
    a = ap.parse_args()

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import f2_pairs as P
    from parascape import label_benchmark as LB

    D = pickle.load(open(os.path.join(a.out, "settings", a.inputs, "inputs.pkl"), "rb"))
    units = held_out_units(D, a.rna_key)
    ufold = fold_of_units(units)
    gfold = gene_folds(np.asarray(D["fam"]))
    print("%d held-out units, %d genes" % (len(units), len(gfold)), flush=True)

    rows = []
    for cfg in a.settings:
        name = cfg or LB.CURRENT
        for k in range(FOLDS):
            hide = [u for u in units if ufold[u] == k]
            Dk = blanked(D, units, hide, a.rna_block)
            E, _n = P.embedding(Dk, cfg or LB.CURRENT)
            E = np.nan_to_num(np.asarray(E, np.float64))
            Y, Mok = targets(D, units, hide, a.rna_block)
            if a.spike is not None:
                E = np.hstack([E, spiked(Y, a.spike, seed=k)])
            te = gfold == k
            got = score_fold(E[~te], Y[~te], E[te], Y[te], alpha=a.alpha,
                             M_tr=Mok[~te], M_te=Mok[te])
            if got is None:
                print("fold %d: nothing scorable" % k, flush=True)
                continue
            rows.append(dict(setting=name, fold=k, units=len(hide), **got))
            print("fold %d  spearman %.3f  top10 %.3f  (%d columns)"
                  % (k, got["spearman"], got["top_decile"], got["columns"]), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(a.out, "%s.csv" % a.tag), index=False)
    print(df.groupby("setting")[["spearman", "pearson", "r2", "top_decile"]].mean().round(3))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
