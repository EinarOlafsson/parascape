"""Per-gene IP-over-input enrichment for the RIP-seq / MeRIP / m5C-IP / eCLIP studies (Einar 2026-11-29).

Pairs: processing_audit/rip_merip_2026_11_29/pairs.tsv. For each pair, gene TPM = sum of salmon_ME49 transcript TPM
per TGME49 gene; enrichment = log2((IP + 1) / (input + 1)). Per study x target x condition: median over replicate
pairs. Runs only when every paired run has a done.json (else exits 3, so a timer retries later). Writes
parascape_omics/rip_merip/enrichment_pairs.parquet, enrichment_genes.parquet (gene x study|target|condition) and
done.json.

    python scripts/rip/rip_merip_enrichment.py
"""
import glob, gzip, json, os, re, sys, time
import pandas as pd

NAS = "/nas_mnt/carruthers/Einar/parascape_omics"
OUT = os.path.join(NAS, "rip_merip")
PAIRS = os.path.join(NAS, "processing_audit/rip_merip_2026_11_29/pairs.tsv")


def run_dir(run):
    hits = glob.glob(os.path.join(NAS, "rnaseq", "*", run))
    return hits[0] if hits else None


def gene_tpm(run):
    d = run_dir(run)
    q = pd.read_csv(os.path.join(d, "salmon_ME49", "quant.sf.gz"), sep="\t")
    q["gene"] = q["Name"].str.extract(r"(TGME49_\d+)", expand=False)
    return q.dropna(subset=["gene"]).groupby("gene")["TPM"].sum()


def main():
    if os.path.exists(os.path.join(OUT, "done.json")):
        print("already done"); return 0
    P = pd.read_csv(PAIRS, sep="\t")
    runs = set(P.ip_run) | set(P.input_run)
    missing = [r for r in runs if not (run_dir(r) and os.path.exists(os.path.join(run_dir(r), "done.json")))]
    if missing:
        print(f"waiting: {len(missing)} of {len(runs)} runs not quantified yet"); return 3
    os.makedirs(OUT, exist_ok=True)
    rows, cols = [], {}
    for r in P.itertuples():
        ip, inp = gene_tpm(r.ip_run), gene_tpm(r.input_run)
        g = ip.index.union(inp.index)
        e = (ip.reindex(g, fill_value=0) + 1).div(inp.reindex(g, fill_value=0) + 1).pipe(lambda x: x.apply(lambda v: __import__('math').log2(v)))
        rows.append(pd.DataFrame({"study": r.study, "target": r.target, "condition": r.condition,
                                  "replicate": r.replicate, "ip_run": r.ip_run, "input_run": r.input_run,
                                  "gene_id": g, "log2_ip_over_input": e.values}))
    L = pd.concat(rows, ignore_index=True)
    L.to_parquet(os.path.join(OUT, "enrichment_pairs.parquet"), index=False)
    G = L.groupby(["gene_id", "study", "target", "condition"])["log2_ip_over_input"].median().reset_index()
    G["column"] = G.study + "|" + G.target.str.split(" ").str[0] + "|" + G.condition.astype(str)
    W = G.pivot(index="gene_id", columns="column", values="log2_ip_over_input")
    W.to_parquet(os.path.join(OUT, "enrichment_genes.parquet"))
    json.dump({"built": time.strftime("%Y-%m-%dT%H:%M:%S"), "pairs": len(P), "columns": W.shape[1], "genes": W.shape[0],
               "rule": "log2((IP TPM+1)/(input TPM+1)), salmon_ME49, median over replicate pairs"},
              open(os.path.join(OUT, "done.json"), "w"), indent=1)
    print(f"done: {len(P)} pairs -> {W.shape[1]} columns x {W.shape[0]} genes"); return 0


if __name__ == "__main__":
    sys.exit(main())
