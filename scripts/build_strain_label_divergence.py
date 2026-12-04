"""Amino-acid divergence of every sequenced Toxoplasma strain genome against ME49, per gene.

The three-strain table (`scripts/build_strain_lineage_features.py`) averages over strain pairs, so
it cannot say WHICH lineage a divergent allele sits in. The strain labels on the site need exactly
that: for each ME49 gene, how far the type I, type III and atypical genomes have drifted from the
type II reference. This script asks the same question of each strain separately and writes one row
per gene and strain, reusing the alignment, identity and synteny code of the three-strain build
rather than restating it.

Sequences come from the ToxoDB WDK service with a logged-in session (release 71; the public
download paths answer 404 since release 71), fetched by
`strain_labels_2026_12_04/code/fetch_strains.sh` and `fetch_strain_lineage_sources.sh`.

One parquet per strain, so a restart skips the strains already done.
"""

from __future__ import annotations

import argparse
import os
import sys
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_strain_lineage_features as base  # noqa: E402  (alignment/identity/synteny helpers)

#: every Toxoplasma strain genome in ToxoDB besides ME49 itself, with the lineage it belongs to.
#: Kept here as the fetch list; `parascape.strain_labels.STRAIN_LINEAGE` is the label-side copy.
STRAINS = ("GT1", "RH-88", "VEG", "ARI", "CAST", "COUG", "FOU", "GAB2-2007-GAL-DOM2",
           "MAS", "p89", "RUB", "TgCATBr9", "TgCatPRC2", "VAND")


def strain_ortholog_rows(orthologs_path: str, out_path: str) -> str:
    """Cut the 260 MB all-organism ortholog report down to its Toxoplasma strain rows, once."""
    if os.path.exists(out_path):
        return out_path
    with open(orthologs_path) as fh, open(out_path, "w") as out:
        head = next(fh)
        out.write(head)
        cols = head.rstrip("\n").split("\t")
        i_org = cols.index("Organism")
        for line in fh:
            p = line.split("\t")
            if len(p) > i_org and p[i_org].startswith("Toxoplasma gondii "):
                out.write(line)
    return out_path


def protein_path(strain: str, dirs) -> str | None:
    for d in dirs:
        p = os.path.join(d, f"{strain}_protein_sequence.tsv")
        if os.path.exists(p) and os.path.getsize(p) > 0:
            return p
    return None


def strain_divergence(strain: str, me49: dict, orthologs: str, dirs) -> pd.DataFrame:
    """One row per ME49 gene with a syntenic counterpart in `strain`."""
    path = protein_path(strain, dirs)
    if path is None:
        raise FileNotFoundError(f"no protein sequences for {strain}")
    other = base.read_sequences(path)
    smap = base.syntenic_map(orthologs, {"ME49": me49, strain: other}, strains=(strain,))
    rows = []
    for rec in smap.itertuples(index=False):
        a, b = me49.get(rec.gene_id, ""), other.get(rec.ortholog, "")
        cmpd = base.protein_identity(a, b) if a and b else None
        rows.append({
            "gene_id": rec.gene_id,
            "strain": strain,
            "ortholog": rec.ortholog,
            "n_syntenic": rec.n_syntenic,
            "me49_length": len(a) or None,
            "strain_length": len(b) or None,
            "aa_identity": cmpd[0] if cmpd else None,
            "aa_differences": cmpd[1] if cmpd else None,
            "aa_columns": cmpd[2] if cmpd else None,
            "aa_diff_per_kaa": (1000.0 * cmpd[1] / cmpd[2]) if cmpd else None,
        })
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sources", action="append", required=True,
                    help="directory of <STRAIN>_protein_sequence.tsv (repeatable)")
    ap.add_argument("--orthologs", required=True, help="me49_orthologs.tsv from ToxoDB")
    ap.add_argument("--out", required=True, help="directory for the per-strain parquet files")
    ap.add_argument("--strains", default=",".join(STRAINS))
    args = ap.parse_args(argv)

    os.makedirs(args.out, exist_ok=True)
    me49_path = protein_path("ME49", args.sources)
    if me49_path is None:
        print("no ME49 protein sequences in any --sources directory", file=sys.stderr)
        return 2
    me49 = base.read_sequences(me49_path)
    orthologs = strain_ortholog_rows(args.orthologs, os.path.join(args.out, "tg_strain_orthologs.tsv"))
    print(f"ME49 proteins: {len(me49)}", flush=True)

    for strain in args.strains.split(","):
        dest = os.path.join(args.out, f"divergence_{strain}.parquet")
        if os.path.exists(dest):
            print(f"{strain}: already done", flush=True)
            continue
        t0 = time.time()
        try:
            d = strain_divergence(strain, me49, orthologs, args.sources)
        except FileNotFoundError as exc:
            print(f"{strain}: {exc}", flush=True)
            continue
        d.to_parquet(dest, index=False)
        ok = int(d["aa_diff_per_kaa"].notna().sum())
        print(f"{strain}: {len(d)} syntenic genes, {ok} compared, "
              f"{time.time() - t0:.0f}s", flush=True)

    open(os.path.join(args.out, "DONE_divergence"), "a").close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
