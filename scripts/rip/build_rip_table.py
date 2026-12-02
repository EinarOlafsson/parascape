"""Ship the RIP/MeRIP per-gene enrichment as a package table (instruction 104).

Reads parascape_omics/rip_merip/enrichment_genes.parquet and enrichment_pairs.parquet (scripts/rip/rip_merip_enrichment.py)
and writes parascape/data/rip_merip/rip_merip_enrichment.parquet (gene_id + one float32 column per study x target x
condition) and rip_merip_columns.tsv (column, study, target, condition, replicate pairs, replicate Spearman).

    python scripts/rip/build_rip_table.py
"""
import itertools, os, sys
import pandas as pd
from scipy.stats import spearmanr
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, ROOT)
from parascape import rip_merip as R

SRC = "/nas_mnt/carruthers/Einar/parascape_omics/rip_merip"


def main():
    W = pd.read_parquet(os.path.join(SRC, "enrichment_genes.parquet"))
    L = pd.read_parquet(os.path.join(SRC, "enrichment_pairs.parquet"))
    meta, ren = [], {}
    for c in W.columns:
        study, target, cond = c.split("|")
        g = L[(L.study == study) & (L.target.str.split(" ").str[0] == target) & (L.condition.astype(str) == cond)]
        P = g.pivot_table(index="gene_id", columns="replicate", values="log2_ip_over_input").dropna()
        rho = (sum(spearmanr(P[a], P[b])[0] for a, b in itertools.combinations(P.columns, 2)) /
               max(1, len(list(itertools.combinations(P.columns, 2))))) if P.shape[1] > 1 else float("nan")
        name = R.column_name(study, target, cond); ren[c] = name
        meta.append({"column": name, "study": study, "target": target, "condition": cond,
                     "replicate_pairs": int(g.replicate.nunique()), "replicate_spearman": round(rho, 3)})
    T = W.rename(columns=ren).astype("float32"); T.index.name = "gene_id"
    out = os.path.join(ROOT, "parascape", "data", R.TABLE_DIR); os.makedirs(out, exist_ok=True)
    T.reset_index().to_parquet(os.path.join(out, R.TABLE), index=False)
    pd.DataFrame(meta).to_csv(os.path.join(out, R.COLUMNS_TSV), sep="\t", index=False)
    print(pd.DataFrame(meta).to_string(index=False))


if __name__ == "__main__":
    main()
