"""Other ways to tell an exported protein from a merely secreted one, and what each one is worth.

Einar, 2026-12-03: "are there no other ways we could try to detect host facing from this data?"

The state this module starts from. `host_facing_label` rebuilt the host-facing label with a real negative
set, and the answer on the variant that holds secretion constant -- `secretory`, 81 positives against the 43
hard negatives, "among proteins of the secretory route, which ones reach the host?" -- was that nothing in
the package separates them: AUC 0.677 against a chance rate of 0.653, and no single data type above 0.68.
The easy variants scored well (AUC 0.87-0.91) only because their negatives are ribosomes and nuclei, which
Cramer V against the hyperLOPIT niche showed directly (0.87-0.89): the model was reading location, not
export. So a new signal has to clear two bars, not one -- beat 0.677 on `secretory`, AND not be another
restatement of where the protein sits.

What this module adds. Seven candidate signals, each a view of the gene table that the Figure 2 strategy
did NOT give the model, built here so each can be scored on `secretory` with the same machinery
(`methods.label_transfer`, gene families held out) and reported beside the existing data types:

  fitness_contrast     the DIFFERENCE between in vivo and in vitro fitness, not either level. An effector
                       that manipulates the host is classically dispensable in culture and required in the
                       animal, so the contrast is the shape of the expectation, while the level is not. From
                       the murine CRISPR screens (peritoneum, lung, liver, spleen, heart, brain) against the
                       in-culture screens, and from IFN-gamma-activated against naive macrophages.
  fitness_levels       the same screens as raw levels: the reference arm that says whether the CONTRAST adds
                       anything over how essential the gene is. The Figure 2 strategy carries a `fitness`
                       view but prepared no block for it, so neither arm has ever been scored on this label.
  polymorphism         strain variation per kilobase and the ratio of non-synonymous to synonymous SNPs. The
                       host-interacting effectors are the polymorphic loci of this parasite (ROP5, ROP18,
                       ROP16, GRA15), so between-strain variation is a hallmark of host interaction. The raw
                       SNP counts are already inside the `conservation` view; what is new here is dividing
                       them by gene length, which the raw counts confound.
  disorder_after_sp    per-residue AlphaFold confidence and secondary structure over the mature protein,
                       downstream of the signal peptide. Exported effectors are often intrinsically
                       disordered, and disorder in the mature chain is a different statement from the mean
                       confidence of the whole model, which `structure_computed` already carries.
  export_machinery     how a gene behaves across conditions beside MYR1, MYR2, MYR3, MYR4, ASP5, GRA44,
                       GRA45 and ROP17 -- the translocon and the proteases that commit a protein to export.
                       Correlation to NAMED GENES, so the feature is label-free: it never sees which genes
                       are positive.
  lineage_restriction  presence of an ortholog in Plasmodium and in Cryptosporidium, lineage specificity,
                       paralog number and orthogroup size. Effectors are typically coccidia-restricted while
                       the secretory machinery is ancient.
  secretome_partition  how the protein leaves: the soluble-over-vesicle ratio of the measured secretome,
                       signal peptide and membrane topology. Thin -- the secretome ratio is measured for 41
                       of the 124 labelled genes -- and reported as thin.

What is deliberately NOT built. A parasite protein with a measured link to a host protein would be near-direct
evidence, and `n_host_targets`, `n_proximity_partners` and `pvm_proximity_positive` are in the table. They
cannot be tested: `host_facing_label.all_labels` declares them label-defining and drops them from every view,
because the positives of this label were in part READ FROM THEM. `host_evidence_overlap` measures that overlap
instead of pretending it is a prediction. Likewise the host-transcription effector screen (`hosttx_*`), which
is on the same exclusion list.

Reading the output. `univariate` is the first pass and the honest one: one label-free feature, one AUC, a
bootstrap interval, and a permutation P from shuffling the label, with no model in between. `niche_agreement`
runs the circularity check of `host_facing_label.label_circularity` on each new feature, so a signal that is
location again is caught before it is believed. With 124 labelled genes an AUC interval is about +-0.10 wide,
so the module reports the interval everywhere and a point estimate nowhere on its own.
"""
from __future__ import annotations

import warnings
from contextlib import contextmanager

import numpy as np
import pandas as pd

from . import host_facing_label as HF

#: Murine in vivo CRISPR screens (Giuliano 2024 and the in vivo composite): fitness in the animal.
INVIVO = ("fit_invivo_PE", "fit_invivo_lung", "fit_invivo_liver", "fit_invivo_spleen", "fit_invivo_heart",
          "fit_invivo_brain")
#: In-culture screens (Sidik 2016 and the 2025 complete-medium screen): fitness in a dish.
INVITRO = ("fit_invitro_hff", "fit_complete_medium_2025")
#: The translocon and the proteases that commit a protein to export, by gene id (ToxoDB ME49).
EXPORT_GENES = {"MYR1": "TGME49_254470", "MYR2": "TGME49_270700", "MYR3": "TGME49_237230",
                "MYR4": "TGME49_211460", "ASP5": "TGME49_242720", "GRA44": "TGME49_228170",
                "GRA45": "TGME49_316250", "ROP17": "TGME49_258580"}
#: Residues of a signal-peptide-bearing protein skipped before the mature chain is measured. DeepTMHMM
#: gives the class but not the cleavage site in this package, so the canonical upper length of a signal
#: peptide stands in for it. The approximation is stated with every number it produces.
SP_OFFSET = 30
#: Classes of `dtm_class` that carry a signal peptide.
SP_CLASSES = ("SP", "SP+TM")
#: Columns the host-facing label is partly read from, so they can never be a prediction of it.
LABEL_DEFINING = ("pvm_proximity", "pvm_proximity_positive", "hosttx_effectors", "hosttx_T2", "hosttx_padj",
                  "organelle_surface_turboid", "n_host_targets", "n_proximity_partners")

#: What each candidate signal claims, in one line, for the results table and the figure legend.
SIGNALS = {
    "fitness_contrast": "required in the animal and dispensable in culture: the difference of the two screens",
    "fitness_levels": "how essential the gene is in each screen, as levels (the reference arm)",
    "polymorphism": "between-strain variation per kilobase and the non-synonymous to synonymous ratio",
    "disorder_after_sp": "disorder and secondary structure of the mature chain, past the signal peptide",
    "export_machinery": "co-behaviour with MYR1-4, ASP5, GRA44, GRA45 and ROP17 across conditions",
    "lineage_restriction": "orthologs outside the coccidia, lineage specificity, paralogs and orthogroup size",
    "secretome_partition": "how the protein leaves: soluble over vesicle, signal peptide, topology",
}


@contextmanager
def _quiet():
    """Silence the all-NaN warnings of `nanmean` and friends: a gene with nothing measured is expected."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", r".*(empty slice|Degrees of freedom|All-NaN).*", RuntimeWarning)
        yield


def _col(nodes: pd.DataFrame, name: str) -> np.ndarray:
    """One numeric column of the gene table, NaN where it is missing or not there at all."""
    if name not in nodes.columns:
        return np.full(len(nodes), np.nan)
    return pd.to_numeric(nodes[name], errors="coerce").to_numpy(float)


def _frame(nodes: pd.DataFrame, data: dict) -> pd.DataFrame:
    """A feature frame on the gene table's index, columns in the order they were built."""
    return pd.DataFrame(data, index=nodes.index)


def fitness_contrast(nodes: pd.DataFrame) -> pd.DataFrame:
    """In vivo fitness minus in vitro fitness, per tissue and pooled, plus the IFN-gamma contrast.

    A fitness score is negative when the gene is required, so a NEGATIVE contrast means required in the
    animal beyond what culture asks -- the classical shape of an effector. `invivo_spread` is the scatter
    across tissues: a gene that matters in one organ only.
    """
    with _quiet():
        return _fitness_contrast(nodes)


def _fitness_contrast(nodes: pd.DataFrame) -> pd.DataFrame:
    vit = np.nanmean(np.column_stack([_col(nodes, c) for c in INVITRO]), axis=1)
    viv = np.nanmean(np.column_stack([_col(nodes, c) for c in INVIVO]), axis=1)
    hff = _col(nodes, "fit_invitro_hff")
    data = {"invivo_minus_invitro": viv - vit, "invivo_minus_hff": viv - hff,
            "invivo_spread": np.nanstd(np.column_stack([_col(nodes, c) for c in INVIVO]), axis=1)}
    for c in INVIVO:
        data[f"{c}_minus_hff"] = _col(nodes, c) - hff
    data["ifng_minus_naive"] = _col(nodes, "fit_ifng") - _col(nodes, "fit_naive_bmdm")
    data["young2019_minus_hff"] = _col(nodes, "fit_invivo_young2019") - hff
    data["invivo_platform_lfc"] = _col(nodes, "crispr_invivo_platform_lfc")
    for c in ("fit_serum_differential_p8", "fit_density_dependence", "fit_glucose_dependence"):
        data[c] = _col(nodes, c)
    return _frame(nodes, data)


def fitness_levels(nodes: pd.DataFrame, columns=None) -> pd.DataFrame:
    """The fitness screens as raw levels: the arm that says whether the contrast adds anything."""
    cols = [c for c in (columns or [c for c in nodes.columns if str(c).startswith(("fit_", "crispr_"))])
            if c in nodes.columns]
    return _frame(nodes, {c: _col(nodes, c) for c in cols})


def polymorphism(nodes: pd.DataFrame) -> pd.DataFrame:
    """Strain variation normalised by gene length, and the non-synonymous to synonymous ratio.

    The raw counts are already in the `conservation` view, where they confound with how long the gene is;
    a long conserved gene and a short polymorphic one can carry the same count. `pn_ps` is the ratio with
    half a count added to each side so a gene with no synonymous SNPs still has a value.
    """
    kb = np.maximum(_col(nodes, "length") * 3.0 / 1000.0, 0.1)      # coding length in kilobases
    tot, ns, syn = (_col(nodes, c) for c in ("snp_total_all_strains", "snp_nonsynonymous", "snp_synonymous"))
    nc, stop = _col(nodes, "snp_noncoding"), _col(nodes, "snp_stop_codon")
    data = {"snp_per_kb": tot / kb, "nonsynonymous_per_kb": ns / kb, "synonymous_per_kb": syn / kb,
            "noncoding_per_kb": nc / kb, "stop_per_kb": stop / kb,
            "pn_ps": (ns + 0.5) / (syn + 0.5),
            "nonsynonymous_share": ns / np.maximum(ns + syn, 1.0)}
    return _frame(nodes, data)


def _runs_below(v: np.ndarray, cut: float) -> int:
    """The longest stretch of residues whose confidence stays below `cut`."""
    best = run = 0
    for x in v:
        run = run + 1 if x < cut else 0
        best = max(best, run)
    return best


def disorder_after_sp(nodes: pd.DataFrame, ss: pd.DataFrame, offset: int = SP_OFFSET) -> pd.DataFrame:
    """Disorder and secondary structure of the mature chain, downstream of the signal peptide.

    :param ss: `secondary_structure.parquet` (gene_id, ss, plddt): the per-residue secondary structure
        string and AlphaFold confidence of the model.
    :param offset: residues skipped for a signal-peptide-bearing protein (`SP_OFFSET`); a protein without
        one is measured whole. DeepTMHMM's class is in the package but its cleavage site is not, so this is
        the canonical signal-peptide length standing in for the real cut.

    Low AlphaFold confidence over a long stretch is the usual read-out for intrinsic disorder.
    `low_plddt_run` is that stretch as a share of the mature chain.
    """
    s = ss.drop_duplicates("gene_id").set_index("gene_id")
    has_sp = nodes.get("dtm_class", pd.Series(index=nodes.index, dtype=object)).astype(str).isin(SP_CLASSES)
    rows = {}
    for gid, sp in zip(nodes.index.astype(str), has_sp.to_numpy(bool)):
        if gid not in s.index:
            rows[gid] = [np.nan] * 8
            continue
        r = s.loc[gid]
        p = np.asarray(r["plddt"], float)
        t = str(r["ss"])
        k = offset if sp else 0
        p, t = p[k:], t[k:]
        if len(p) < 20:
            rows[gid] = [np.nan] * 8
            continue
        n = float(len(p))
        rows[gid] = [float(np.nanmean(p)), float(np.nanmedian(p)),
                     float(np.mean(p < 50)), float(np.mean(p < 70)), _runs_below(p, 70) / n,
                     t.count("C") / n, t.count("H") / n, t.count("E") / n]
    cols = ["mature_plddt_mean", "mature_plddt_median", "mature_frac_plddt_below50",
            "mature_frac_plddt_below70", "low_plddt_run", "mature_coil", "mature_helix", "mature_strand"]
    return pd.DataFrame(rows, index=cols).T.reindex(nodes.index.astype(str)).set_axis(nodes.index)


def export_machinery(nodes: pd.DataFrame, panels: dict, genes: dict | None = None) -> pd.DataFrame:
    """How each gene behaves across conditions beside the translocon genes, as a correlation per gene.

    :param panels: {name: the columns of one measurement panel}, e.g. the transcript columns and the
        protein-abundance columns. Each gene's profile is correlated with each named gene's profile in that
        panel, over the conditions both were measured in.
    :param genes: {display name: gene id} (`EXPORT_GENES`).

    The features name GENES, never labels, so nothing here can leak which proteins are known to be exported.
    """
    genes = dict(EXPORT_GENES if genes is None else genes)
    out = {}
    for pname, cols in panels.items():
        cols = [c for c in cols if c in nodes.columns]
        if len(cols) < 4:
            continue
        X = nodes[cols].apply(pd.to_numeric, errors="coerce").to_numpy(float)
        with _quiet():
            X = X - np.nanmean(X, axis=1, keepdims=True)
            sd = np.nanstd(X, axis=1, keepdims=True)
        Z = X / np.where(sd > 0, sd, np.nan)
        idx = {g: i for i, g in enumerate(nodes.index.astype(str))}
        for name, gid in genes.items():
            j = idx.get(gid)
            if j is None or not np.isfinite(Z[j]).any():
                continue
            a, b = Z, Z[j]
            ok = np.isfinite(a) & np.isfinite(b)
            num = np.nansum(np.where(ok, a * b, 0.0), axis=1)
            cnt = ok.sum(axis=1)
            # each profile is already divided by its own population standard deviation, so the mean of the
            # products over the shared conditions is the correlation, and a gene with itself gives 1
            out[f"{pname}_r_{name}"] = np.where(cnt >= 4, num / np.maximum(cnt, 1), np.nan)
    return _frame(nodes, out)


def lineage_restriction(nodes: pd.DataFrame) -> pd.DataFrame:
    """Orthologs outside the coccidia, lineage specificity, paralogs, and the size of the orthogroup."""
    og = nodes.get("orthogroup", pd.Series(index=nodes.index, dtype=object)).astype(str)
    size = og.map(og[og.ne("") & og.ne("nan")].value_counts()).to_numpy(float)
    data = {c: _col(nodes, c) for c in ("has_pf_ortholog", "has_cp_ortholog", "lineage_specific",
                                        "paralog_number")}
    data["orthogroup_size"] = size
    data["has_orthogroup"] = og.ne("").ne(False).to_numpy(float) * og.ne("nan").to_numpy(float)
    return _frame(nodes, data)


def secretome_partition(nodes: pd.DataFrame) -> pd.DataFrame:
    """How the protein leaves: the measured soluble-over-vesicle ratio, signal peptide and topology."""
    data = {c: _col(nodes, c) for c in ("secretome_soluble_over_vesicle_log2", "has_signal_peptide", "n_tm",
                                        "is_tm", "tm_kd_mean", "length", "myristoylation_confidence")}
    cls = nodes.get("dtm_class", pd.Series(index=nodes.index, dtype=object)).astype(str)
    for c in ("SP", "SP+TM", "TM", "GLOB"):
        data[f"dtm_{c}"] = cls.eq(c).to_numpy(float)
    return _frame(nodes, data)


def build(nodes: pd.DataFrame, ss: pd.DataFrame | None = None, panels: dict | None = None) -> dict:
    """{signal: feature frame} for every signal whose inputs are present.

    :param nodes: the gene table, indexed by gene id, in the order the clustering uses.
    :param ss: `secondary_structure.parquet`, or None to leave `disorder_after_sp` out.
    :param panels: the measurement panels for `export_machinery`, or None to leave it out.
    """
    out = {"fitness_contrast": fitness_contrast(nodes), "fitness_levels": fitness_levels(nodes),
           "polymorphism": polymorphism(nodes), "lineage_restriction": lineage_restriction(nodes),
           "secretome_partition": secretome_partition(nodes)}
    if ss is not None and len(ss):
        out["disorder_after_sp"] = disorder_after_sp(nodes, ss)
    if panels:
        f = export_machinery(nodes, panels)
        if f.shape[1]:
            out["export_machinery"] = f
    return {k: out[k] for k in SIGNALS if k in out}


#: A feature measured for fewer genes than this is not made into a view (`cluster_all.MIN_GENES`).
MIN_GENES = 50


def prepare(features: dict, min_genes: int = MIN_GENES) -> tuple:
    """Each signal turned into a prepared view, exactly as the shipped views are prepared.

    `cluster_all.block` is what the Figure 2 strategy did to every view it carries: a gene is covered when
    at least half the columns are measured, the holes of a covered gene take the column median, and the
    columns are z-scored. Using it here is not a convenience -- it is what makes a new view comparable with
    the old ones, and it is also what keeps `methods.label_transfer` from being handed a matrix in which no
    gene has a complete row.

    Two kinds of column are dropped first, for the same reasons `cluster_all.feature_views` drops them: a
    column measured for fewer than `min_genes` genes, which cannot support a view, and a column with fewer
    than two distinct values, which cannot produce a split and since scikit-learn 1.9 cannot even be binned.

    :returns: ({signal: prepared block}, a table of what was dropped and why).
    """
    from .cluster_all import block
    out, dropped = {}, []
    for name, F in features.items():
        keep = []
        for c in F.columns:
            v = pd.to_numeric(F[c], errors="coerce").to_numpy(float)
            n = int(np.isfinite(v).sum())
            if n < min_genes:
                dropped.append({"signal": name, "feature": c, "genes": n,
                                "reason": f"measured for fewer than {min_genes} genes"})
            elif np.unique(v[np.isfinite(v)]).size < 2:
                dropped.append({"signal": name, "feature": c, "genes": n,
                                "reason": "one distinct value: it cannot produce a split"})
            else:
                keep.append(c)
        if keep:
            out[name] = block(F[keep].apply(pd.to_numeric, errors="coerce").to_numpy(float))
        else:
            dropped.append({"signal": name, "feature": "", "genes": 0,
                            "reason": "no feature of this signal survived, so it has no view"})
    return out, pd.DataFrame(dropped, columns=["signal", "feature", "genes", "reason"])


def coverage(features: dict, labelled) -> pd.DataFrame:
    """Per signal and feature: how many genes carry a value, and how many of the labelled genes do.

    A feature measured on a quarter of the labelled genes cannot be tested on them, whatever its AUC says.
    """
    k = np.asarray(pd.Series(labelled, dtype=object).notna())
    rows = []
    for name, F in features.items():
        for c in F.columns:
            v = pd.to_numeric(F[c], errors="coerce").to_numpy(float)
            rows.append({"signal": name, "feature": c, "genes": int(np.isfinite(v).sum()),
                         "labelled_genes": int(np.isfinite(v[k]).sum()), "labelled_total": int(k.sum())})
    return pd.DataFrame(rows)


def _auc(score, positive) -> float:
    """AUC of a score for the positive class over the genes where the score exists."""
    from sklearn.metrics import roc_auc_score
    s, y = np.asarray(score, float), np.asarray(positive, bool)
    ok = np.isfinite(s)
    if ok.sum() < 8 or len(set(y[ok].tolist())) < 2:
        return float("nan")
    return float(roc_auc_score(y[ok], s[ok]))


def auc_interval(score, positive, boot: int = 2000, seed: int = 0) -> dict:
    """AUC with a bootstrap 95 % interval over genes, and the AUC of the better direction.

    A feature is not signed in advance -- "more polymorphic" and "less polymorphic" are both hypotheses -- so
    `auc_oriented` is max(AUC, 1 - AUC) and `direction` says which way it went. The permutation P of
    `univariate` is computed on the oriented value, so taking the better direction is paid for.
    """
    s, y = np.asarray(score, float), np.asarray(positive, bool)
    ok = np.isfinite(s)
    s, y = s[ok], y[ok]
    a = _auc(s, y)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(boot):
        i = rng.integers(0, len(s), len(s))
        if len(set(y[i].tolist())) > 1:
            vals.append(_auc(s[i], y[i]))
    with _quiet():
        lo, hi = ((float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))) if vals
                  else (np.nan, np.nan))
    return {"n": int(len(s)), "positives": int(y.sum()), "auc": a, "auc_lo": lo, "auc_hi": hi,
            "auc_oriented": max(a, 1 - a) if a == a else np.nan,
            "direction": ("higher in exported" if a >= 0.5 else "lower in exported") if a == a else ""}


def average_precision(score, positive) -> float:
    """Average precision of a score for the positive class, as the host-facing figures report it."""
    from sklearn.metrics import average_precision_score
    s, y = np.asarray(score, float), np.asarray(positive, bool)
    ok = np.isfinite(s)
    if ok.sum() < 8 or len(set(y[ok].tolist())) < 2:
        return float("nan")
    return float(average_precision_score(y[ok], s[ok]))


def univariate(features: dict, labelled, perms: int = 2000, boot: int = 2000, seed: int = 0) -> pd.DataFrame:
    """One feature, one AUC, an interval and a permutation P: the first pass, with no model in between.

    The P value permutes the label among the labelled genes and recomputes the oriented AUC, so it is exact
    for the single feature and pays for the choice of direction. Within a signal the P values are corrected
    by Benjamini-Hochberg (`q_signal`), and across every feature of every signal (`q_all`), because adding
    tests changes the family count.
    """
    y = pd.Series(labelled, dtype=object)
    k = y.notna().to_numpy()
    pos = (y[k].astype(str) == HF.POSITIVE).to_numpy(bool)
    rng = np.random.default_rng(seed)
    perm = [rng.permutation(pos) for _ in range(perms)]
    rows = []
    for name, F in features.items():
        for c in F.columns:
            v = pd.to_numeric(F[c], errors="coerce").to_numpy(float)[k]
            st = auc_interval(v, pos, boot=boot, seed=seed)
            ok = np.isfinite(v)
            if st["auc"] == st["auc"]:
                null = np.array([max(a, 1 - a) for a in (_auc(v[ok], p[ok]) for p in perm)])
                p = float((np.nansum(null >= st["auc_oriented"]) + 1) / (np.isfinite(null).sum() + 1))
            else:
                p = np.nan
            rows.append({"signal": name, "feature": c, "definition": SIGNALS.get(name, ""), **st,
                         "average_precision": average_precision(v, pos),
                         "chance_rate": float(pos[ok].mean()) if ok.any() else np.nan,
                         "permutations": perms, "p_value": p})
    T = pd.DataFrame(rows)
    if len(T):
        from .inference_findings import bh_q as bh
        T["q_signal"] = np.nan
        for name, idx in T.groupby("signal").groups.items():
            T.loc[idx, "q_signal"] = bh(T.loc[idx, "p_value"])
        T["q_all"] = bh(T["p_value"])
    return T.sort_values("p_value", ignore_index=True) if len(T) else T


#: The directional hypotheses, written down before the numbers were looked at: (signal, feature, which way
#: an EXPORTED protein is expected to go, and the biology that says so). Each is one one-sided test, and
#: there are nine of them, so the correction is over nine -- not over the hundred-odd features of
#: `univariate`, which is an exploration and is corrected as one.
PRESPECIFIED = (
    ("fitness_contrast", "invivo_minus_hff", "lower",
     "an effector that manipulates the host is required in the animal beyond what culture asks, and a "
     "fitness score is negative when the gene is required"),
    ("fitness_levels", "fit_invitro_hff", "higher",
     "and it is dispensable in culture, so its in-culture score sits near zero or above"),
    ("fitness_contrast", "ifng_minus_naive", "lower",
     "the effectors that blunt interferon gamma are needed in an activated macrophage and not in a naive one"),
    ("polymorphism", "nonsynonymous_per_kb", "higher",
     "the host-interacting loci are the polymorphic ones: ROP5, ROP18, ROP16, GRA15"),
    ("polymorphism", "pn_ps", "higher",
     "and their variation is in the protein, not silent: selection on the interaction with the host"),
    ("disorder_after_sp", "mature_frac_plddt_below70", "higher",
     "exported effectors are often intrinsically disordered in the mature chain"),
    ("lineage_restriction", "has_pf_ortholog", "lower",
     "effectors are coccidia-restricted, while the secretory machinery is ancient and kept in Plasmodium"),
    ("lineage_restriction", "lineage_specific", "higher",
     "the same statement from the other side: the gene has no ortholog outside its own lineage"),
    ("export_machinery", "transcript_r_MYR1", "higher",
     "a protein exported through the translocon is made when the translocon is made"),
)


def prespecified(features: dict, labelled, tests=PRESPECIFIED, perms: int = 20000,
                 boot: int = 2000, seed: int = 0) -> pd.DataFrame:
    """The nine directional hypotheses, each as ONE one-sided test, corrected over the nine.

    This is the test with power. `univariate` scores every feature of every signal and pays for it in the
    correction; these nine were named in advance with the direction the biology predicts, so each P is
    one-sided and the family is nine tests wide. A hypothesis that comes out the WRONG way is reported with
    its one-sided P near 1, which is the honest record of a prediction that failed.
    """
    y = pd.Series(labelled, dtype=object)
    k = y.notna().to_numpy()
    pos = (y[k].astype(str) == HF.POSITIVE).to_numpy(bool)
    rng = np.random.default_rng(seed)
    perm = [rng.permutation(pos) for _ in range(perms)]
    rows = []
    for signal, feature, way, why in tests:
        F = features.get(signal)
        if F is None or feature not in F.columns:
            rows.append({"signal": signal, "feature": feature, "expected": way, "reason": why,
                         "n": 0, "auc_as_predicted": np.nan, "p_one_sided": np.nan,
                         "note": "the feature is not in this build"})
            continue
        v = pd.to_numeric(F[feature], errors="coerce").to_numpy(float)[k]
        s = v if way == "higher" else -v
        st = auc_interval(s, pos, boot=boot, seed=seed)
        ok = np.isfinite(s)
        null = np.array([_auc(s[ok], p[ok]) for p in perm], float)
        p = float((np.nansum(null >= st["auc"]) + 1) / (np.isfinite(null).sum() + 1))
        rows.append({"signal": signal, "feature": feature, "expected": way, "reason": why,
                     "n": st["n"], "positives": st["positives"],
                     "auc_as_predicted": st["auc"], "auc_lo": st["auc_lo"], "auc_hi": st["auc_hi"],
                     "average_precision": average_precision(s, pos),
                     "chance_rate": float(pos[ok].mean()) if ok.any() else np.nan,
                     "permutations": perms, "p_one_sided": p,
                     "note": "as predicted" if st["auc"] > 0.5 else "the other way than predicted"})
    T = pd.DataFrame(rows)
    if len(T):
        from .inference_findings import bh_q as bh
        T["q_nine"] = bh(T["p_one_sided"])
    return T


def direction_agreement(features: dict, labelled, tests=PRESPECIFIED, perms: int = 20000,
                        seed: int = 0) -> dict:
    """How many of the named predictions came out the way they were predicted, against a joint null.

    Each of the nine on its own is weak on 124 genes. But nine predictions were made in advance with their
    directions, so HOW MANY of them point the predicted way is itself a statistic, and a far more powerful
    one than any single AUC. The null permutes the label once and recounts all nine together, so the
    correlation between the features -- `pn_ps` and `nonsynonymous_per_kb` are nearly the same measurement,
    and the in vivo contrasts all share their in-culture term -- is carried by the null instead of being
    assumed away. The mean oriented AUC is tested the same way, which uses the sizes of the effects and not
    only their signs.

    :returns: as_predicted, of, the one-sided P of the count and of the mean AUC, and the null's own means.
    """
    y = pd.Series(labelled, dtype=object)
    k = y.notna().to_numpy()
    pos = (y[k].astype(str) == HF.POSITIVE).to_numpy(bool)
    cols = []
    for signal, feature, way, _why in tests:
        F = features.get(signal)
        if F is None or feature not in F.columns:
            continue
        v = pd.to_numeric(F[feature], errors="coerce").to_numpy(float)[k]
        cols.append(v if way == "higher" else -v)
    if not cols:
        return {"as_predicted": 0, "of": 0, "p_count": np.nan, "p_mean_auc": np.nan}

    def count(p):
        a = np.array([_auc(c, p) for c in cols], float)
        return int(np.nansum(a > 0.5)), float(np.nanmean(a))
    obs_n, obs_a = count(pos)
    rng = np.random.default_rng(seed)
    null = np.array([count(rng.permutation(pos)) for _ in range(perms)], float)
    return {"as_predicted": obs_n, "of": len(cols), "mean_auc_as_predicted": obs_a,
            "p_count": float((np.sum(null[:, 0] >= obs_n) + 1) / (perms + 1)),
            "p_mean_auc": float((np.sum(null[:, 1] >= obs_a) + 1) / (perms + 1)),
            "null_median_count": float(np.median(null[:, 0])),
            "null_median_mean_auc": float(np.median(null[:, 1])),
            "permutations": int(perms),
            "note": ("the null permutes the label once and recounts all the predictions together, so the "
                     "correlation between the features is carried by the null")}


def _tertiles(v) -> pd.Series:
    """A numeric feature cut into thirds, as a categorical for Cramer's V (NaN stays NaN)."""
    s = pd.to_numeric(pd.Series(v), errors="coerce")
    try:
        return pd.qcut(s, 3, labels=["low", "mid", "high"], duplicates="drop").astype(object)
    except ValueError:
        return pd.Series(np.where(s.notna(), s.astype(str), None), dtype=object)


def niche_agreement(features: dict, niche, labelled=None) -> pd.DataFrame:
    """Per feature, how far it is a restatement of the hyperLOPIT niche: Cramer's V over its thirds.

    This is the trap that caught the first host-facing label (Cramer V 0.99 against the niche) and the easy
    variants of the rebuilt one (0.87-0.89): a signal can beat the label and still be telling the model
    only where the protein sits. Measured twice -- over every gene that carries a niche, which has the power,
    and over the labelled genes alone, which is the set the AUC was measured on.
    """
    nn = pd.Series(niche, dtype=object).reset_index(drop=True)
    k = None if labelled is None else pd.Series(labelled, dtype=object).notna().to_numpy()
    rows = []
    for name, F in features.items():
        for c in F.columns:
            t = _tertiles(F[c].to_numpy()).reset_index(drop=True)
            row = {"signal": name, "feature": c, "cramer_v_vs_hyperlopit_niche": HF.cramer_v(t, nn),
                   "genes_with_both": int((t.notna() & nn.notna()).sum())}
            if k is not None:
                row["cramer_v_labelled_only"] = HF.cramer_v(t[k], nn[k])
                row["labelled_with_both"] = int((t[k].notna() & nn[k].notna()).sum())
            rows.append(row)
    return pd.DataFrame(rows)


def host_evidence_overlap(prov: pd.DataFrame) -> pd.DataFrame:
    """Why direct host-side evidence cannot be a test of this label: the positives are partly read from it.

    One row per kind of evidence behind a positive call, with how many genes it decides. A kind that decides
    positives is not a feature that predicts them, and `host_facing_label.all_labels` already declares the
    columns carrying it (`LABEL_DEFINING`) dropped from every view.
    """
    p = prov[prov["call"] == HF.POSITIVE]
    g = (p.groupby("kind").agg(genes=("gene_id", "nunique")).reset_index()
         .sort_values("genes", ascending=False, ignore_index=True))
    direct = ("PVM proximity labelling", "published host-protein interaction", "host rhoptry-injection screen",
              "experimental GO host-cell component")
    g["is_host_side_evidence"] = g["kind"].isin(direct)
    g["share_of_positives"] = g["genes"] / max(int(p["gene_id"].nunique()), 1)
    g["note"] = np.where(g["is_host_side_evidence"],
                         "decides the label: cannot also predict it", "other evidence for the positive call")
    return g
