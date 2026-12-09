#!/usr/bin/env python3
"""Turn the processed P. falciparum microarray downloads into per-study gene x sample matrices.

Reads (read-only) <nas>/arrays/<ACC>/done.json and the GEO series matrices (or ArrayExpress raw .gpr files),
maps probes to current PF3D7 gene ids and writes, per accession kept, into <out>:

    <ACC>.parquet          index gene_id, columns = GSM ids (or file names for .gpr), float32, log2, not centred
    <ACC>_samples.tsv      column, sample_title, characteristics
    summary.tsv            one row per P. falciparum array accession (status ok|skipped + reason)

Probe -> gene: (1) the ID_REF itself when it is a PF3D7 / old id; (2) else the GEO platform (GPL) table, downloaded
once into <gpl-dir> (URL + sha256 in gpl_sources.tsv); the column whose values map to the most genes is used.
Old ids (PFA0005w, MAL13P1.xx, PF14_0xxx ...) go to PF3D7 through plasmodb_identity.tsv previous_ids; an old id that
maps to more than one gene, and any probe with several different genes, is dropped. Genes outside the pf_nodes
universe are dropped. Values are used as deposited; if the 95th percentile is above 50 they are log2-transformed
(x <= 0 -> NaN). Probes are collapsed to genes by median. A study is kept with >= 1000 genes and >= 2 samples.
ArrayExpress: only raw GenePix .gpr files are read (log2 ratio, or log2 single channel); CEL and other formats are skipped.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path("/media/carruthers/mnt1/parascape_data/data-2026-11-18-slots")
NAS = Path("/nas_mnt/carruthers/Einar/parascape_omics_plasmodium")
OUT = Path("/media/carruthers/mnt2/parascape/plasmodium/site_build")
SPECIES = "P. falciparum"
MIN_GENES, MIN_SAMPLES = 1000, 2
GPL_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=data"
SPLIT = re.compile(r"[;,|/\s]+")
OLD_ID = re.compile(r"PF3D7_[A-Za-z0-9]+|PF[A-Z]\d{4}[wc]|MAL\d+P\d+\.\d+|PF\d{2}_\d{4}", re.I)


def build_idmap():
    ident = pd.read_csv(DATA / "plasmodb_identity.tsv", sep="\t", dtype=str).fillna("")
    universe = set(pd.read_parquet(DATA / "pf_nodes.parquet")["gene_id"])
    cur = {g.lower(): g for g in ident["gene_id"]}
    old = {}
    for g, prev in zip(ident["gene_id"], ident["previous_ids"]):
        for p in re.sub(r"^Previous IDs:\s*", "", prev).split(";"):
            p = p.strip().lower()
            if p and p not in cur:
                old.setdefault(p, set()).add(g)
    idmap = dict(cur)
    for p, gs in old.items():
        if len(gs) == 1:
            idmap[p] = next(iter(gs))
    return idmap, universe


class Mapper:
    def __init__(self, idmap, universe):
        self.idmap, self.universe, self.cache = idmap, universe, {}

    def gene(self, value):
        """Unique PF3D7 gene (inside the universe) for a cell value, or None."""
        if not isinstance(value, str):
            return None
        if value in self.cache:
            return self.cache[value]
        found = set()
        for t in [value] + SPLIT.split(value):
            t = t.strip().strip('"').lower()
            if not t:
                continue
            g = self.idmap.get(t) or self.idmap.get(re.sub(r"\.\d+$", "", t)) or self.idmap.get(re.sub(r"-t\d+_\d+$", "", t))
            if g:
                found.add(g)
        r = next(iter(found)) if len(found) == 1 else None
        if r is not None and r not in self.universe:
            r = None
        self.cache[value] = r
        return r

    def series(self, values):
        return pd.Series([self.gene(v) for v in values], dtype=object)


def fetch_gpl(gpl, gpl_dir):
    gpl_dir.mkdir(parents=True, exist_ok=True)
    f = gpl_dir / f"{gpl}.txt"
    url = GPL_URL.format(g=gpl)
    if not f.exists():
        last = None
        for _ in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "parascape-pf-arrays/1.0"})
                data = urllib.request.urlopen(req, timeout=300).read()
                break
            except Exception as e:  # noqa: BLE001
                last = e
                time.sleep(5)
        else:
            raise RuntimeError(f"GPL download failed: {last}")
        f.write_bytes(data)
        time.sleep(1)
        log = gpl_dir / "gpl_sources.tsv"
        new = not log.exists()
        with open(log, "a") as fh:
            if new:
                fh.write("platform\turl\tsha256\tbytes\n")
            fh.write(f"{gpl}\t{url}\t{hashlib.sha256(data).hexdigest()}\t{len(data)}\n")
    lines = f.read_text(errors="replace").splitlines()
    try:
        b = next(i for i, l in enumerate(lines) if l.startswith("!platform_table_begin"))
        e = next(i for i, l in enumerate(lines) if l.startswith("!platform_table_end"))
    except StopIteration:
        raise RuntimeError("GPL has no table")
    if e - b < 3:
        raise RuntimeError("GPL table empty")
    return pd.read_csv(io.StringIO("\n".join(lines[b + 1:e])), sep="\t", dtype=str, quoting=csv.QUOTE_NONE, low_memory=False)


def parse_series_matrix(path):
    meta = {}
    begin = end = None
    with gzip.open(path, "rt", errors="replace") as fh:
        for i, l in enumerate(fh):
            if l.startswith("!series_matrix_table_begin"):
                begin = i
            elif l.startswith("!series_matrix_table_end"):
                end = i
                break
            elif l.startswith("!Sample_") and begin is None:
                k, *v = l.rstrip("\n").split("\t")
                meta.setdefault(k, []).append([x.strip('"') for x in v])
    if begin is None or end is None or end - begin <= 2:
        return meta, None
    df = pd.read_csv(path, sep="\t", skiprows=begin + 1, nrows=end - begin - 2, dtype={0: str},
                     na_values=["null", "NULL", "NA", ""], low_memory=False)
    df = df.set_index(df.columns[0])
    df.columns = [str(c).strip('"') for c in df.columns]
    df.index = df.index.astype(str).str.strip('"')
    return meta, df


def to_genes(df, probe_gene):
    """probe x sample -> gene x sample (median); log2 if unlogged. Returns (frame, logged_by_us, n_probes)."""
    g = probe_gene.reindex(df.index)
    keep = g.notna().values
    df = df[keep].apply(pd.to_numeric, errors="coerce").astype("float32")
    g = g[keep]
    nn = df.notna().any(axis=1).values
    df, g = df[nn], g[nn]
    vals = df.values
    fin = vals[np.isfinite(vals)]
    logged = bool(fin.size and np.percentile(fin, 95) > 50)
    if logged:
        with np.errstate(divide="ignore", invalid="ignore"):
            vals = np.where(vals > 0, np.log2(np.where(vals > 0, vals, 1)), np.nan).astype("float32")
        df = pd.DataFrame(vals, index=df.index, columns=df.columns)
    out = df.groupby(g.values).median()
    out.index.name = "gene_id"
    return out.astype("float32"), logged, len(df)


def sample_table(meta, cols):
    acc = meta.get("!Sample_geo_accession", [[]])[0]
    title = dict(zip(acc, meta.get("!Sample_title", [[]])[0]))
    chars = {}
    for k in ("!Sample_characteristics_ch1", "!Sample_characteristics_ch2"):
        for row in meta.get(k, []):
            for a, v in zip(acc, row):
                if v:
                    chars.setdefault(a, []).append(v)
    return [(c, title.get(c, ""), "; ".join(chars.get(c, []))) for c in cols]


class Ctx:
    def __init__(self, a):
        self.idmap, self.universe = build_idmap()
        self.mapper = Mapper(self.idmap, self.universe)
        self.gpl_dir = Path(a.gpl_dir)
        self.gpl = {}

    def gpl_table(self, g):
        if g not in self.gpl:
            try:
                self.gpl[g] = fetch_gpl(g, self.gpl_dir)
            except Exception as e:  # noqa: BLE001
                self.gpl[g] = e
        if isinstance(self.gpl[g], Exception):
            raise self.gpl[g]
        return self.gpl[g]

    def map_block(self, ids, gpl):
        """Return (probe_gene Series indexed by probe, route)."""
        direct = self.mapper.series(ids)
        direct.index = ids
        if direct.notna().mean() >= 0.5 and direct.nunique() >= MIN_GENES:
            return direct[~direct.index.duplicated()], "id_ref"
        tab = self.gpl_table(gpl)
        idcol = tab.iloc[:, 0].astype(str)
        sel = tab[idcol.isin(set(ids)).values]
        if sel.empty:
            sel = tab
        best = (0, None)
        for c in tab.columns:
            n = self.mapper.series(sel[c].values).notna().sum()
            if n > best[0]:
                best = (n, c)
        if best[1] is None:
            raise RuntimeError(f"no {gpl} column maps to PF3D7/old ids")
        pg = self.mapper.series(tab[best[1]].values)
        pg.index = idcol.values
        return pg[~pg.index.duplicated()], f"gpl:{best[1]}"


def do_geo(acc, ctx, out):
    ms = sorted((NAS / "arrays" / acc / "files" / "matrix").glob("*series_matrix*.txt.gz"))
    if not ms:
        return dict(status="skipped", reason="no series matrix file")
    frames, samples, plats, routes, logs, nprob, reasons = [], [], [], [], [], 0, []
    for m in ms:
        meta, df = parse_series_matrix(m)
        plat = (meta.get("!Sample_platform_id", [[""]])[0] or [""])[0]
        if df is None or df.shape[0] == 0:
            reasons.append(f"{plat or m.name}: no data rows in series matrix")
            continue
        try:
            pg, route = ctx.map_block(list(df.index), plat)
        except Exception as e:  # noqa: BLE001
            reasons.append(f"{plat}: {e}")
            plats.append(plat)
            continue
        g, lg, npb = to_genes(df, pg)
        if g.shape[0] == 0:
            reasons.append(f"{plat}: no probes mapped to genes")
            plats.append(plat)
            continue
        frames.append(g)
        samples += sample_table(meta, list(df.columns))
        plats.append(plat)
        routes.append(route)
        logs.append(lg)
        nprob += npb
    if not frames:
        return dict(status="skipped", reason="; ".join(reasons) or "no data", platform=";".join(plats))
    return finish(frames, samples, plats, routes, logs, nprob, out, acc, reasons)


def finish(frames, samples, plats, routes, logs, nprob, out, acc, reasons):
    mat = pd.concat(frames, axis=1)
    mat = mat.loc[:, ~mat.columns.duplicated()].dropna(how="all")
    info = dict(platform=";".join(plats), n_probes=nprob, n_genes=mat.shape[0], n_samples=mat.shape[1],
                logged_by_us="yes" if any(logs) else "no", mapping_route=";".join(routes))
    if mat.shape[0] < MIN_GENES:
        return dict(status="skipped", reason=f"only {mat.shape[0]} genes (< {MIN_GENES})", **info)
    if mat.shape[1] < MIN_SAMPLES:
        return dict(status="skipped", reason=f"only {mat.shape[1]} samples (< {MIN_SAMPLES})", **info)
    mat.astype("float32").to_parquet(out / f"{acc}.parquet")
    seen, rows = set(), []
    for r in samples:
        if r[0] in mat.columns and r[0] not in seen:
            seen.add(r[0])
            rows.append(r)
    pd.DataFrame(rows, columns=["column", "sample_title", "characteristics"]).to_csv(
        out / f"{acc}_samples.tsv", sep="\t", index=False)
    return dict(status="ok", reason="; ".join(reasons), **info)


def read_gpr(path):
    lines = open(path, errors="replace").read().splitlines()
    h = next(i for i, l in enumerate(lines) if l.replace('"', "").startswith("Block\t"))
    return pd.read_csv(io.StringIO("\n".join(lines[h:])), sep="\t", quotechar='"', low_memory=False)


def do_gpr(acc, ctx, out):
    fdir = NAS / "arrays" / acc / "files"
    files = sorted(fdir.glob("*.gpr*"))
    if not files:
        kinds = sorted({p.suffix or p.name for p in fdir.iterdir()})
        return dict(status="skipped", reason=f"no raw .gpr files (files: {','.join(kinds)}; CEL/processed not parsed)")
    cols, probe_gene = {}, None
    for f in files:
        try:
            df = read_gpr(f)
        except Exception as e:  # noqa: BLE001
            return dict(status="skipped", reason=f"unreadable gpr {f.name}: {e}")
        if probe_gene is None:
            names = df["Name"].astype(str)
            ids = df["ID"].astype(str) if "ID" in df else names

            def one(s):
                found = {ctx.mapper.gene(t) for t in OLD_ID.findall(s)} - {None}
                return next(iter(found)) if len(found) == 1 else None
            probe_gene = pd.Series([one(n) or one(i) for n, i in zip(names, ids)], dtype=object)
        if len(df) != len(probe_gene):
            return dict(status="skipped", reason="gpr files differ in layout")
        c = set(df.columns)
        num = lambda k: pd.to_numeric(df[k], errors="coerce")  # noqa: E731
        if {"F635 Median", "B635 Median", "F532 Median", "B532 Median"} <= c:
            r, g = num("F635 Median") - num("B635 Median"), num("F532 Median") - num("B532 Median")
            v = np.log2(r.where(r > 0) / g.where(g > 0))
        elif "F532 Median - B532" in c:
            x = num("F532 Median - B532")
            v = np.log2(x.where(x > 0))
        else:
            return dict(status="skipped", reason="gpr lacks recognised intensity columns")
        cols[re.sub(r"\.gpr(\.txt)?$", "", f.name)] = v.values.astype("float32")
    mat = pd.DataFrame(cols)
    ok = probe_gene.notna().values
    m = mat[ok].groupby(probe_gene[ok].values).median()
    m.index.name = "gene_id"
    samples = [(c, c, "") for c in m.columns]
    return finish([m], samples, ["gpr"], ["gpr"], [False], int(ok.sum()), out, acc, [])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(OUT / "arrays"), help="output directory")
    ap.add_argument("--gpl-dir", default=str(OUT / "gpl"), help="platform table cache directory")
    ap.add_argument("--only", nargs="*", default=None, help="restrict to these accessions (summary.tsv then not written)")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ctx = Ctx(a)
    rows = []
    for f in sorted((NAS / "arrays").glob("*/done.json")):
        d = json.load(open(f))
        acc = d["accession"]
        if d.get("species") != SPECIES or (a.only and acc not in a.only):
            continue
        try:
            r = do_geo(acc, ctx, out) if d["source"] == "GEO" else do_gpr(acc, ctx, out)
        except Exception as e:  # noqa: BLE001
            r = dict(status="skipped", reason=f"error: {type(e).__name__}: {e}")
        row = dict(accession=acc, source=d["source"], platform="", status="", reason="", n_probes=0, n_genes=0,
                   n_samples=0, logged_by_us="", mapping_route="")
        row.update(r)
        rows.append(row)
        print(acc, row["status"], row["n_genes"], row["n_samples"], row["mapping_route"], row["reason"][:100], flush=True)
    if not a.only:
        pd.DataFrame(rows).to_csv(out / "summary.tsv", sep="\t", index=False)
    else:
        print("partial run: summary.tsv not written", file=sys.stderr)


if __name__ == "__main__":
    main()
