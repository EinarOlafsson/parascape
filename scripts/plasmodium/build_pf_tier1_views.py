"""P. falciparum gene x measurement views from the processed tier-1 store (instruction 109, Einar 2026-12-08).

Einar 2026-12-08 approved refreshing the P. falciparum network page from the processed tier-1 datasets instead
of the 2026-11-18 table. There is no P. falciparum data release built from the tier-1 store yet; this is the
smallest honest version of one, read-only on the store, using the Toxoplasma code wherever it exists:

* RNA-seq (`rna`): every finished P. falciparum run (rnaseq/<study>/<run>/done.json, references Pf3D7 +
  Pf3D7_host): salmon against the competitive Pf3D7 + human build, transcripts summed to genes by the build's
  tx2gene, human genes dropped, TPM re-closed to 1e6 over parasite genes, log2(TPM + 1). Conditions are the ENA
  sample titles (experiment title, then the run, when a sample has none) with the replicate number removed
  (`expression_views.condition_key`). Then exactly the Toxoplasma steps of `parascape.expression_views`: run QC
  (`qc`: >= 1 M parasite reads, replicate Spearman >= 0.8, >= 3 passing runs per study), condition means, the
  gene filter, and the representations: "c" (each condition against the study's matched control, the
  cluster_all default) and "b" (condition means centred and scaled within each study, for studies with no
  recognisable control word).
* Mass spectrometry (`ms`): every finished uniform Sage re-search (prepared_ms_uniform/<project>/sage_*/lfq.tsv)
  through `parascape.ms_genes.gene_table` with P. falciparum gene ids (peptides unique to one PF3D7 gene,
  q <= 0.01, Top3, log2, file median-centred); one column per project and instrument = the mean over files
  (`ms_genes.project_abundance`); admitted with >= 100 genes (`ms_genes.MIN_GENES`; the Toxoplasma Spearman
  rule against an existing proteome has no P. falciparum counterpart here and is not applied).
* Microarrays (`arrays`): the per-study gene x sample matrices written by scripts/plasmodium/pf_arrays.py
  (series-matrix values as deposited, probes to PF3D7 genes by ID_REF or the GEO platform table, log2), each
  sample centred on the study's gene mean (a two-colour log ratio and a one-colour log intensity then both say
  "above / below this gene's own level in this study").
* Tables (`tables`): published processed gene tables of P. falciparum datasets (GEO supplementary files of
  bulk RNA-seq, other sequencing and chromatin series): a file is read when one column holds PF3D7 gene ids;
  its numeric columns are taken (log2(x + 1) when they look like counts), centred on the gene mean within the
  file. Metabolomics, structures, references and registry entries have no gene columns and are not read.

Every view keeps genes x columns with a per-column scale of 1/sqrt(columns of its study), so every study
weighs the same inside a view (`expression_views._study_scale`). Outputs, under --out:
  rna_runs.parquet, rna_runs.tsv (run table + QC), rna_c.parquet / rna_b.parquet (+ _scale.tsv),
  ms_projects.tsv, ms.parquet, arrays.parquet (+ _scale.tsv), tables.parquet (+ _scale.tsv), tables.tsv,
  manifest.json (counts, store progress, date).

    python -I scripts/plasmodium/build_pf_tier1_views.py --out /media/carruthers/mnt2/parascape/plasmodium/site_build/views
"""
from __future__ import annotations

import argparse
import glob
import gzip
import io
import json
import os
import re
import sys
import tarfile
import time
import urllib.request
import zipfile

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from parascape import expression_views as EV  # noqa: E402
from parascape import ms_genes as MG  # noqa: E402

STORE = "/nas_mnt/carruthers/Einar/parascape_omics_plasmodium"
TX2GENE = "/nas_mnt/carruthers/Einar/parascape_omics/references/Plasmodium/Pf3D7_host/tx2gene.tsv"
WORK = "/media/carruthers/mnt2/parascape/plasmodium/site_build"
PF = re.compile(r"^PF3D7_\d{7}$")


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


# ------------------------------------------------------------------------------------------- RNA-seq
def ena_titles(studies, cache):
    """run -> (sample_title, experiment_title) from the ENA portal, cached in `cache`."""
    have = pd.read_csv(cache, sep="\t", dtype=str) if os.path.exists(cache) else pd.DataFrame(
        columns=["run_accession", "study_accession", "sample_title", "experiment_title"])
    rows = [have]
    for s in sorted(set(studies) - set(have["study_accession"])):
        url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&format=tsv&accession=" + s
               + "&fields=run_accession,study_accession,sample_title,experiment_title")
        for attempt in range(4):
            try:
                with urllib.request.urlopen(url, timeout=60) as r:
                    t = pd.read_csv(io.StringIO(r.read().decode()), sep="\t", dtype=str)
                t["study_accession"] = s
                rows.append(t)
                break
            except Exception as error:  # ENA answers 500 now and then
                log(f"ENA {s}: {error}")
                time.sleep(5 * (attempt + 1))
    out = pd.concat(rows, ignore_index=True).drop_duplicates("run_accession")
    out.to_csv(cache, sep="\t", index=False)
    return out.set_index("run_accession")


def _centred_b(C, cond):
    """Representation "b" of `expression_views.representations` (condition means centred and scaled within each
    study with >= 2 conditions), for when no study has a recognisable control and "c" cannot be formed."""
    B = []
    for _s, g in cond.groupby("study"):
        if len(g) < 2:
            continue
        X = C[list(g.index)]
        sd = X.std(axis=1).replace(0, np.nan)
        B.append(X.sub(X.mean(axis=1), axis=0).div(sd, axis=0))
    Bm = pd.concat(B, axis=1)
    return Bm, EV._study_scale(Bm.columns, cond)


def rna(out, reuse=False):
    if reuse and os.path.exists(os.path.join(out, "rna_runs.parquet")):
        M = pd.read_parquet(os.path.join(out, "rna_runs.parquet"))
        R = pd.read_csv(os.path.join(out, "rna_runs.tsv"), sep="\t", index_col=0)
        R = EV.qc(M, R[["run", "study", "condition", "title", "read_count", "parasite_reads", "parasite_rate",
                        "host_share"]])
        return _rna_views(out, M, R)
    t2g = pd.read_csv(TX2GENE, sep="\t", header=None, names=["tx", "gene"]).set_index("tx")["gene"]
    runs = []
    for f in sorted(glob.glob(f"{STORE}/rnaseq/*/*/done.json")):
        d = json.load(open(f))
        if d.get("species") == "P. falciparum" and "Pf3D7_host" in d.get("references", []):
            q = os.path.join(os.path.dirname(f), "salmon_Pf3D7_host", "quant.sf.gz")
            if os.path.exists(q):
                runs.append((d, q))
    meta = ena_titles({d["study"] for d, _q in runs}, os.path.join(WORK, "ena_pf_runs.tsv"))
    mats, rows = {}, []
    for d, q in runs:
        f = pd.read_csv(q, sep="\t", usecols=["Name", "TPM", "NumReads"])
        f["gene"] = f["Name"].map(t2g)
        if f["gene"].isna().any():
            raise SystemExit(f"unmapped transcripts in {q}")
        g = f.groupby("gene")[["TPM", "NumReads"]].sum()
        par = g[g.index.str.match(PF.pattern)]
        tpm = par["TPM"] / par["TPM"].sum() * 1e6 if par["TPM"].sum() > 0 else par["TPM"] * np.nan
        col = f"{d['study']}|{d['run_accession']}"
        mats[col] = np.log2(tpm + 1.0).astype(np.float32)
        m = meta.loc[d["run_accession"]] if d["run_accession"] in meta.index else None
        title = None
        for k in ("sample_title", "experiment_title"):
            v = None if m is None else m.get(k)
            if isinstance(v, str) and v.strip():
                title = v.strip()
                break
        reads = float(d.get("read_count") or np.nan)
        rows.append({"column": col, "run": d["run_accession"], "study": d["study"],
                     "condition": EV.condition_key(title or d["run_accession"]), "title": title,
                     "read_count": reads, "parasite_reads": float(par["NumReads"].sum()),
                     "parasite_rate": float(par["NumReads"].sum()) / reads if reads > 0 else np.nan,
                     "host_share": float(g["NumReads"].sum() - par["NumReads"].sum()) / max(float(g["NumReads"].sum()), 1.0)})
    M = pd.DataFrame(mats)
    R = pd.DataFrame(rows).set_index("column")
    R = EV.qc(M, R)
    M.to_parquet(os.path.join(out, "rna_runs.parquet"))
    R.to_csv(os.path.join(out, "rna_runs.tsv"), sep="\t")
    return _rna_views(out, M, R)


def _rna_views(out, M, R):
    log(f"RNA-seq: {len(R)} runs in {R.study.nunique()} studies; {int(R['pass'].sum())} pass QC "
        f"in {R[R['pass']].study.nunique()} studies")
    C, cond = EV.condition_means(M, R)
    gf = EV.gene_filter(C, cond, "default", None, None, None, M, R)
    keep = gf.index[gf["keep"]]
    controls = EV.control_columns(cond)
    reps = EV.representations(M, R, C, cond, keep, controls) if controls else {
        "b": _centred_b(C.loc[keep], cond), "c": (pd.DataFrame(index=keep), np.zeros(0))}
    info = {"runs": int(len(R)), "studies": int(R.study.nunique()), "runs_pass": int(R["pass"].sum()),
            "studies_pass": int(R[R["pass"]].study.nunique()), "conditions": int(len(cond)),
            "genes_kept": int(len(keep)), "studies_with_control": sorted(controls)}
    for k in ("b", "c"):
        X, scale = reps[k]
        X.to_parquet(os.path.join(out, f"rna_{k}.parquet"))
        pd.Series(scale, index=X.columns, name="scale").to_csv(os.path.join(out, f"rna_{k}_scale.tsv"), sep="\t")
        info[f"columns_{k}"] = int(X.shape[1])
        info[f"studies_{k}"] = int(len({c.split('|', 1)[0] for c in X.columns}))
    C.to_parquet(os.path.join(out, "rna_conditions.parquet"))
    cond.to_csv(os.path.join(out, "rna_conditions.tsv"), sep="\t")
    return info


# ------------------------------------------------------------------------------------------- MS
def ms(out):
    MG.GENE = re.compile(r"^(PF3D7_\d{7})")
    cols, rows = {}, []
    for done in sorted(glob.glob(f"{STORE}/prepared_ms_uniform/*/done.json")):
        proj_dir = os.path.dirname(done)
        project = os.path.basename(proj_dir)
        folders = sorted(glob.glob(os.path.join(proj_dir, "sage_*", "lfq.tsv")))
        for lfq_path in folders:
            inst = os.path.basename(os.path.dirname(lfq_path))
            try:
                lfq = pd.read_csv(lfq_path, sep="\t")
                G, _pep = MG.gene_table(lfq)
            except Exception as error:
                rows.append({"project": project, "instrument": inst, "genes": 0, "files": 0, "admitted": False,
                             "why_not": f"not read ({error})"})
                continue
            name = MG.column_name(project, inst, len(folders))
            v = MG.project_abundance(G)
            n = int(v.notna().sum())
            ok = n >= MG.MIN_GENES
            rows.append({"project": project, "instrument": inst, "column": name, "genes": n, "files": int(G.shape[1]),
                         "admitted": ok, "why_not": "" if ok else f"{n} genes (< {MG.MIN_GENES})"})
            if ok:
                cols[name] = v
            del lfq
    P = pd.DataFrame(rows)
    P.to_csv(os.path.join(out, "ms_projects.tsv"), sep="\t", index=False)
    X = pd.DataFrame(cols).astype(np.float32)
    X.index.name = "gene_id"
    X.to_parquet(os.path.join(out, "ms.parquet"))
    log(f"MS: {len(P)} project folders, {len(cols)} admitted, {int(X.notna().any(axis=1).sum())} genes")
    return {"folders": int(len(P)), "projects_searched": int(P.project.nunique()), "admitted": len(cols),
            "genes": int(X.notna().any(axis=1).sum())}


# ------------------------------------------------------------------------------------------- arrays
def centred(frames: dict, out, name):
    """{study: genes x columns} -> one genes x columns view, each study centred on its gene means, + scale."""
    parts, scale = [], []
    for s, X in frames.items():
        X = X.sub(X.mean(axis=1), axis=0)
        X = X.loc[:, X.notna().sum() > 0]
        X.columns = [f"{s}|{c}" for c in X.columns]
        parts.append(X)
        scale += [1.0 / np.sqrt(X.shape[1])] * X.shape[1]
    V = pd.concat(parts, axis=1).astype(np.float32)
    V.index.name = "gene_id"
    V.to_parquet(os.path.join(out, f"{name}.parquet"))
    pd.Series(scale, index=V.columns, name="scale").to_csv(os.path.join(out, f"{name}_scale.tsv"), sep="\t")
    return V


def arrays(out, src):
    summ = pd.read_csv(os.path.join(src, "summary.tsv"), sep="\t")
    ok = summ[summ.status == "ok"]
    frames = {}
    for acc in ok.accession:
        X = pd.read_parquet(os.path.join(src, f"{acc}.parquet"))
        if X.shape[1] >= 2:
            frames[acc] = X.astype(float)
    V = centred(frames, out, "arrays")
    log(f"arrays: {len(frames)} studies, {V.shape[1]} samples, {int(V.notna().any(axis=1).sum())} genes")
    return {"studies": len(frames), "samples": int(V.shape[1]), "genes": int(V.notna().any(axis=1).sum()),
            "accessions_pf": int(len(summ)), "skipped": int((summ.status != "ok").sum())}


# ------------------------------------------------------------------------------------------- tables
TABLE_MODALITIES = ("bulk RNA-seq", "other sequencing", "chromatin")
STAT_COL = re.compile(r"(?i)(p\.?val|padj|fdr|q\.?val|disp|logfc|log2fc|fold|logconc|logcpm|basemean|stat|"
                      r"^lr$|^t$|^f$|length|^start|^end|^chr|lfcse)")
READABLE = re.compile(r"\.(txt|tsv|csv|tab|xlsx|xls)(\.gz)?$", re.I)


def _frames_of(name: str, raw: bytes):
    """Every table one file holds (all sheets of a workbook), or []."""
    if name.lower().endswith(".gz"):
        raw = gzip.decompress(raw)
        name = name[:-3]
    low = name.lower()
    try:
        if low.endswith((".xlsx", ".xls")):
            return list(pd.read_excel(io.BytesIO(raw), sheet_name=None).values())
        sep = "," if low.endswith(".csv") else "\t"
        return [pd.read_csv(io.BytesIO(raw), sep=sep, low_memory=False)]
    except Exception:
        return []


def _gene_table(df: pd.DataFrame):
    """(genes x numeric columns) when one column holds PF3D7 ids for most rows, else None."""
    best, hits = None, 0
    for c in list(df.columns)[:6]:
        s = df[c].astype(str).str.extract(r"(PF3D7_\d{7})", expand=False)
        n = int(s.notna().sum())
        if n > hits:
            best, hits = s, n
    if best is None or hits < 1000:
        return None
    # statistics of a value (p, FDR, dispersion, logFC, average level) and unnamed columns (a header that sits
    # below the first row, so what the column holds is not stated) are not samples
    keep = [c for c in df.columns if not STAT_COL.search(str(c)) and not str(c).startswith("Unnamed")]
    num = df[keep].apply(pd.to_numeric, errors="coerce")
    num = num.loc[:, num.notna().mean() > 0.8]
    num = num.loc[:, num.nunique() > 10]
    if num.shape[1] < 2:
        return None
    num["gene"] = best.to_numpy()
    X = num.dropna(subset=["gene"]).groupby("gene").mean()
    v = X.to_numpy(float)
    if np.nanmin(v) >= 0 and np.nanpercentile(v, 95) > 50:
        X = np.log2(X + 1.0)
    return X


def tables(out):
    frames, rows = {}, []
    for done in sorted(glob.glob(f"{STORE}/tables/*/done.json")):
        d = json.load(open(done))
        if d.get("species") != "P. falciparum" or d.get("modality") not in TABLE_MODALITIES:
            continue
        acc = d.get("accession") or os.path.basename(os.path.dirname(done))
        base = os.path.dirname(done)
        got, why = None, "no file with a PF3D7 gene column and >= 2 numeric columns"
        for f in d.get("files", []):
            p = next(iter(glob.glob(os.path.join(base, "**", f["name"]), recursive=True)), None)
            if p is None:
                continue
            members = []
            if p.lower().endswith(".tar"):
                try:
                    with tarfile.open(p) as tf:
                        for m in tf.getmembers():
                            if m.isfile() and READABLE.search(m.name) and m.size < 300e6:
                                members.append((m.name, tf.extractfile(m).read()))
                except Exception:
                    pass
            elif p.lower().endswith(".zip"):
                try:
                    with zipfile.ZipFile(p) as zf:
                        for m in zf.infolist():
                            if READABLE.search(m.filename) and m.file_size < 300e6:
                                members.append((m.filename, zf.read(m)))
                except Exception:
                    pass
            elif READABLE.search(p) and os.path.getsize(p) < 300e6:
                members.append((os.path.basename(p), open(p, "rb").read()))
            for name, raw in members:
                for df in _frames_of(name, raw):
                    X = _gene_table(df)
                    if X is not None and (got is None or X.shape[1] > got[1].shape[1]):
                        got = (name, X)
        if got is not None and got[1].shape[1] > 200:
            got = None
            why = "more than 200 numeric columns (single-cell or per-position table)"
        if got is None:
            rows.append({"accession": acc, "modality": d.get("modality"), "status": "not read", "reason": why})
            continue
        name, X = got
        frames[acc] = X
        rows.append({"accession": acc, "modality": d.get("modality"), "status": "ok", "file": name,
                     "genes": int(X.notna().any(axis=1).sum()), "columns": int(X.shape[1])})
    pd.DataFrame(rows).to_csv(os.path.join(out, "tables.tsv"), sep="\t", index=False)
    if not frames:
        return {"read": 0, "considered": len(rows)}
    V = centred(frames, out, "tables")
    log(f"tables: {len(frames)} of {len(rows)} read, {V.shape[1]} columns, {int(V.notna().any(axis=1).sum())} genes")
    return {"read": len(frames), "considered": len(rows), "columns": int(V.shape[1]),
            "genes": int(V.notna().any(axis=1).sum())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(WORK, "views"))
    ap.add_argument("--arrays", default=os.path.join(WORK, "arrays"), help="pf_arrays.py output folder")
    ap.add_argument("--reuse-runs", action="store_true", help="read rna_runs.parquet instead of the quant files")
    ap.add_argument("--only", nargs="*", choices=("rna", "ms", "arrays", "tables"), default=None)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    mpath = os.path.join(a.out, "manifest.json")
    man = json.load(open(mpath)) if os.path.exists(mpath) else {}
    steps = a.only or ["rna", "ms", "arrays", "tables"]
    for s in steps:
        man[s] = {"rna": lambda: rna(a.out, a.reuse_runs), "ms": lambda: ms(a.out), "arrays": lambda: arrays(a.out, a.arrays),
                  "tables": lambda: tables(a.out)}[s]()
        man[s]["built"] = time.strftime("%Y-%m-%d %H:%M")
        json.dump(man, open(mpath, "w"), indent=1)
    prog = json.load(open(os.path.join(STORE, "progress.json")))
    man["store_progress"] = {k: prog.get(k) for k in ("tier", "datasets", "queued", "done", "rna_runs_done",
                                                      "by_kind")}
    man["store_read"] = time.strftime("%Y-%m-%d")
    json.dump(man, open(mpath, "w"), indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
