"""Secondary-structure and 3Di sequences for P. falciparum 3D7, the same features as the T. gondii structure_seqs.

The AlphaFold DB proteome archive of the omics store (UP000001450, v6) is unpacked for the accessions of the
protein-coding genes of `parascape/data/pf_nodes.parquet` (`alphafold_accession`); every model then goes through
exactly the T. gondii steps: `scripts/build_structure_sequences.one` (DSSP-style H/E/C string from backbone
hydrogen bonds) and `foldseek createdb` + `convert2fasta` (3Di string). The gene id comes from the node table
(uniprot -> gene), not from the CIF gene name.

Writes <out>/{secondary_structure.parquet, 3di.fasta} -- the layout `cluster_all.extra_views(structure_dir=...)`
reads.

    python -I scripts/plasmodium/build_pf_structure_sequences.py --out /media/carruthers/mnt2/parascape/fig1_pf/structure_seqs
"""
from __future__ import annotations

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tarfile
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
TAR = ("/nas_mnt/carruthers/Einar/parascape_omics_plasmodium/tables/UP000001450/files/"
       "UP000001450_36329_PLAF7_v6.tar")
FOLDSEEK = "/home/carruthers/foldseek/foldseek/bin/foldseek"


def _one(args):
    import build_structure_sequences as BSS
    struct, fname = args
    BSS.STRUCT = struct
    return BSS.one(fname)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tar", default=TAR)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    n = pd.read_parquet(os.path.join(ROOT, "parascape", "data", "pf_nodes.parquet"),
                        columns=["gene_id", "gene_type", "alphafold_accession"])
    n = n[n.gene_type.eq("protein coding gene") & n.alphafold_accession.notna()]
    acc2gene = dict(zip(n.alphafold_accession.astype(str), n.gene_id.astype(str)))
    struct = os.path.join(a.out, "structures"); os.makedirs(struct, exist_ok=True)
    with tarfile.open(a.tar) as t:
        for m in t:
            if not m.name.endswith("-F1-model_v6.cif.gz"):
                continue
            acc = m.name.split("-")[1]
            dest = os.path.join(struct, m.name[:-3])
            if acc in acc2gene and not os.path.exists(dest):
                with t.extractfile(m) as src, gzip.open(src) as gz, open(dest + ".part", "wb") as out:
                    shutil.copyfileobj(gz, out)
                os.replace(dest + ".part", dest)
    files = sorted(f for f in os.listdir(struct) if f.endswith(".cif"))
    print(f"{len(files)} models for {len(acc2gene)} accessions", flush=True)
    ssp = os.path.join(a.out, "secondary_structure.parquet")
    if not os.path.exists(ssp):
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            rows = [r for r in ex.map(_one, [(struct, f) for f in files], chunksize=20) if r]
        df = pd.DataFrame(rows)
        df["gene_id"] = df["uniprot"].astype(str).map(acc2gene)
        df = df[df.gene_id.notna()]
        df.to_parquet(ssp, index=False)
        print(f"{len(df)} models, {df.gene_id.nunique()} genes -> secondary_structure.parquet", flush=True)
    fa = os.path.join(a.out, "3di.fasta")
    if not os.path.exists(fa):
        db = os.path.join(a.out, "fs", "pf"); os.makedirs(os.path.dirname(db), exist_ok=True)
        subprocess.run([FOLDSEEK, "createdb", struct, db, "--threads", str(a.workers)], check=True)
        subprocess.run([FOLDSEEK, "lndb", db + "_h", db + "_ss_h"], check=True)
        subprocess.run([FOLDSEEK, "convert2fasta", db + "_ss", fa + ".part"], check=True)
        os.replace(fa + ".part", fa)
        print("3di.fasta written", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
