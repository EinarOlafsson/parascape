"""Build the three strain labels the site colours genes by, with their JSON sidecars.

Every number comes from `parascape.strain_labels`; this script only locates the inputs, calls the
module and writes the files. The allele label needs the per-strain divergence parquets from
`build_strain_label_divergence.py`; when they are not there yet the other labels are still written
and the gap is printed, so a queued divergence job does not hold up the rest.
"""

from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from parascape import strain_labels as sl  # noqa: E402
import build_strain_label_divergence as divbuild  # noqa: E402

MARGIN_METHOD = (
    "Per-run log2 TPM from ParaScape's own salmon quantification against the ToxoDB ME49 "
    "transcriptome. Runs that pass the corpus QC and whose sample metadata names exactly one "
    "Toxoplasma strain are grouped into the four lineages. Study identity explains most of the "
    "variance, so lineages are compared WITHIN a study: the top lineage mean must beat the "
    "runner-up by the margin, with at least min_runs of its own runs at or above the runner-up "
    "mean plus the margin. A gene keeps its lineage only when every study that calls it agrees. "
    "Genes no multi-lineage study resolves are 'no bias'. The pooled per-lineage medians with the "
    "study effect removed are reported alongside as a cross-check, not as the label."
)

PRESENCE_METHOD = (
    "ToxoDB syntenic ortholog calls of each ME49 gene against the sequenced Toxoplasma strain "
    "genomes (release 71, authenticated WDK service). A lineage holds the gene when at least one "
    "of its sequenced genomes has a syntenic counterpart; type II presence is the ME49 gene "
    "itself and is declared, not measured. Absence here is absence of a syntenic call in an "
    "assembly, which a fragmented assembly can also produce."
)

ALLELE_METHOD = (
    "Amino-acid differences per 1000 aligned residues between each strain's syntenic protein and "
    "the ME49 protein (banded global alignment, the same code as the three-strain divergence "
    "table). A lineage takes its gene's most divergent genome, and 'divergent' is the top "
    "top_fraction of that lineage's own genes, so the atypical genomes are not called divergent "
    "everywhere merely for being further from ME49. Published virulence alleles are a hand list, "
    "each entry carrying the PMID that reports the allele difference."
)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    audit = "/nas_mnt/carruthers/Einar/parascape_omics/processing_audit"
    bench = "/media/carruthers/mnt2/parascape/infer_bench"
    work = "/media/carruthers/mnt2/parascape/strain_labels_2026_12_04"
    ap.add_argument("--expr", default=f"{bench}/rna_runs_log2tpm.parquet")
    ap.add_argument("--qc", default=f"{bench}/rna_runs_qc.parquet")
    ap.add_argument("--plan", default=os.path.expanduser(
        "~/.cache/parascape-downloads/automation/plan.jsonl"))
    ap.add_argument("--registry", default=f"{audit}/sample_registry/20261102T063207")
    ap.add_argument("--biosample",
                    default=f"{audit}/biosample_attributes/20261102T075610/attributes.parquet")
    ap.add_argument("--identity", default=None, help="toxodb_identity.tsv (the gene universe)")
    ap.add_argument("--orthologs", default="/media/carruthers/mnt2/parascape/"
                                          "strain_lineage_features_2026_12_03/raw/me49_orthologs.tsv")
    ap.add_argument("--divergence", default=f"{work}/divergence")
    ap.add_argument("--out", default="/media/carruthers/mnt2/parascape/site_labels")
    ap.add_argument("--margin", type=float, default=1.0)
    ap.add_argument("--min-runs", type=int, default=2)
    ap.add_argument("--top-fraction", type=float, default=0.05)
    args = ap.parse_args(argv)

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    identity = args.identity or os.path.join(repo, "parascape", "data", "toxodb_identity.tsv")
    universe = pd.read_csv(identity, sep="\t")["gene_id"].astype(str).tolist()
    os.makedirs(args.out, exist_ok=True)

    # ---------------------------------------------------------------- (a) expression
    runs = sl.load_run_lineages(args.qc, args.plan, args.registry, args.biosample)
    usable = runs[runs["pass"] & runs["lineage"].notna()].copy()
    runs.drop(columns=["metadata"]).to_parquet(os.path.join(args.out, "strain_runs.parquet"),
                                               index=False)
    expr = pd.read_parquet(args.expr)
    if "gene" in expr.columns:  # written with the gene ids as a column rather than the index
        expr = expr.set_index("gene")
    bias = sl.expression_bias(expr, usable, margin=args.margin, min_runs=args.min_runs)
    pooled = sl.expression_bias_pooled(expr, usable, margin=args.margin, min_runs=args.min_runs)
    detail = bias.attrs["per_study"]
    counts = bias["value"].value_counts().to_dict()
    per_study_calls = (detail.dropna(subset=["lineage"]).groupby("study").size().to_dict()
                       if len(detail) else {})
    meta = sl.sidecar("Strain-biased expression", "expression", MARGIN_METHOD,
                      {"margin_log2": args.margin, "min_runs": args.min_runs,
                       "min_lineages_per_study": 2},
                      {**counts,
                       "runs_passing_qc": int(runs["pass"].sum()),
                       "runs_with_a_lineage": len(usable),
                       "runs_by_lineage": usable["lineage"].value_counts().to_dict(),
                       "studies_compared": int(detail["study"].nunique()) if len(detail) else 0,
                       "calls_per_study": per_study_calls,
                       "genes": len(bias),
                       "pooled_agreement": int((pooled["value"] == bias["value"].values).sum())})
    sl.write_label(args.out, "strain_expression", bias[["gene_id", "value"]], meta)
    if len(detail):
        detail.to_parquet(os.path.join(args.out, "strain_expression_per_study.parquet"),
                          index=False)
    pooled.to_parquet(os.path.join(args.out, "strain_expression_pooled.parquet"), index=False)
    print("expression:", counts, flush=True)

    # ---------------------------------------------------------------- (c) presence
    synteny_path = divbuild.strain_ortholog_rows(
        args.orthologs, os.path.join(args.out, "tg_strain_orthologs.tsv"))
    syn = pd.read_csv(synteny_path, sep="\t", usecols=["Gene ID", "Organism", "Syntenic?"],
                      dtype=str)
    # a gene with no row at all was never placed in an ortholog group, which is not the same as
    # the other genomes lacking it, so it is carried through as "not assessed"
    assessed = set(syn["Gene ID"].astype(str))
    syn = syn[syn["Syntenic?"].str.strip() == "yes"]
    syn = syn.assign(strain=syn["Organism"].str.replace("Toxoplasma gondii ", "", regex=False)
                     .str.strip()).rename(columns={"Gene ID": "gene_id"})
    syn = syn[syn["strain"].isin(sl.SEQUENCED_STRAINS)][["gene_id", "strain"]].drop_duplicates()
    presence = sl.presence_labels(syn, universe, assessed=assessed)
    summary = sl.presence_summary(presence)
    pres_counts = summary["value"].value_counts().to_dict()
    by_lineage = (presence.groupby("lineage")["present"].sum().astype(int).to_dict())
    meta = sl.sidecar("Gene present in each lineage", "presence", PRESENCE_METHOD,
                      {"syntenic_call": "ToxoDB Syntenic? = yes",
                       "strains_per_lineage": {
                           lin: [s for s in sl.SEQUENCED_STRAINS
                                 if sl.STRAIN_LINEAGE.get(s) == lin] for lin in sl.LINEAGES}},
                      {**pres_counts, "genes": len(universe),
                       "genes_present_by_lineage": by_lineage,
                       "genes_in_an_ortholog_group": len(assessed & set(universe)),
                       "strain_genomes": len(sl.SEQUENCED_STRAINS)})
    sl.write_label(args.out, "strain_presence", presence, meta)
    sl.write_label(args.out, "strain_presence_summary", summary, meta)
    print("presence:", pres_counts, flush=True)

    # ---------------------------------------------------------------- (b) allele
    files = (sorted(f for f in os.listdir(args.divergence) if f.startswith("divergence_"))
             if os.path.isdir(args.divergence) else [])
    if not files:
        print(f"no per-strain divergence parquet in {args.divergence}; "
              "strain_allele not written", flush=True)
        return 0
    div = pd.concat([pd.read_parquet(os.path.join(args.divergence, f)) for f in files],
                    ignore_index=True)
    labels = sl.divergence_labels(div, top_fraction=args.top_fraction)
    allele = sl.allele_summary(labels, universe)
    long_counts = labels.groupby(["lineage", "evidence"]).size()
    meta = sl.sidecar("Divergent or published virulent allele", "allele", ALLELE_METHOD,
                      {"top_fraction": args.top_fraction,
                       "aa_diff_per_kaa_cut": labels.attrs["thresholds"]},
                      {**allele["value"].value_counts().to_dict(),
                       "genes": len(universe),
                       "strains_compared": sorted(div["strain"].unique().tolist()),
                       "genes_compared_per_strain":
                           div.dropna(subset=["aa_diff_per_kaa"]).groupby("strain").size().to_dict(),
                       "long_rows": {f"{lin}/{ev}": int(n)
                                     for (lin, ev), n in long_counts.items()},
                       "published_alleles": [a.gene_name for a in sl.VIRULENCE_ALLELES]})
    cols = [c for c in ("gene_id", "lineage", "value", "aa_diff_per_kaa", "evidence", "pmid",
                        "gene_name") if c in labels.columns]
    sl.write_label(args.out, "strain_allele", labels[cols], meta)
    sl.write_label(args.out, "strain_allele_summary", allele, meta)
    print("allele:", allele["value"].value_counts().to_dict(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
