"""ESM-2 (8M) protein features for P. falciparum 3D7, the same features as the T. gondii `esm_features.parquet`.

`parascape.sequence_features.encode` (frozen facebook/esm2_t6_8M_UR50D, pinned revision, 1000-residue windows with
128 overlap, residue-complete pooling) on the primary protein of every protein-coding gene of
`parascape/data/pf_nodes.parquet`, read from the Ensembl Protists release-63 Pf3D7 peptide FASTA of the omics store
(the reference the RNA-seq and MS pipelines use). Resumable: one cached vector per sequence.

Writes <out>/pf_esm_features.parquet (gene_id + esm_000..esm_319) and pf_esm_manifest.parquet.
Needs torch + transformers (run with an env that has them; ParaScape code is imported from this checkout).

    python -I scripts/plasmodium/build_pf_esm.py --out /media/carruthers/mnt2/parascape/fig1_pf
"""
from __future__ import annotations

import argparse
import gzip
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import sequence_features as SF  # noqa: E402

PEP = ("/nas_mnt/carruthers/Einar/parascape_omics/references/Plasmodium/Pf3D7/"
       "Plasmodium_falciparum.GCA000002765v3.pep.all.fa.gz")


def primary_proteins(path: str, genes) -> dict:
    """{gene: protein} with the .1 transcript of each gene (else its longest), stop codons stripped."""
    seqs, cur = {}, None
    with gzip.open(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                f = ln[1:].split()
                g = next((x[5:] for x in f if x.startswith("gene:")), None)
                cur = (g, f[0]); seqs[cur] = []
            elif cur:
                seqs[cur].append(ln.strip())
    out = {}
    for (g, tx), parts in seqs.items():
        if g not in genes:
            continue
        s = "".join(parts).rstrip("*").replace("*", "X")
        first = tx.startswith(g + ".1")
        if g not in out or (first and not out[g][1]) or (first == out[g][1] and len(s) > len(out[g][0])):
            out[g] = (s, first)
    return {g: s for g, (s, _) in out.items()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pep", default=PEP)
    ap.add_argument("--cache", default=os.path.expanduser("~/.cache/parascape/esm"))
    a = ap.parse_args(argv)
    n = pd.read_parquet(os.path.join(ROOT, "parascape", "data", "pf_nodes.parquet"), columns=["gene_id", "gene_type"])
    genes = set(n.loc[n.gene_type.eq("protein coding gene"), "gene_id"].astype(str))
    seqs = primary_proteins(a.pep, genes)
    print(f"{len(seqs)} of {len(genes)} protein-coding genes have a protein", flush=True)
    F, M = SF.encode(seqs, a.cache)
    os.makedirs(a.out, exist_ok=True)
    F.to_parquet(os.path.join(a.out, "pf_esm_features.parquet"), index=False)
    M.to_parquet(os.path.join(a.out, "pf_esm_manifest.parquet"), index=False)
    print(f"wrote {len(F)} genes", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
