"""Host-gene matrices of the human / mouse RNA-seq studies, from the frozen snapshot's own inputs (item 125).

The RNA snapshot (`scripts/build_rna_snapshot.py`) drops the `HOST:` genes of studies quantified against the
default competitive build (ME49 + human + mouse) and keeps host rows only for own-species builds (rat, pig,
...). Einar 2026-12-05: retain everything, filter on use. This script writes the dropped host rows, from the
SAME verified quantification files the snapshot read (sha256-checked against the snapshot manifest), beside the
snapshot and without changing it: no re-quantification, no re-download, and the snapshot (and its builder,
which the download worker hashes) stays as it is.

Output: <out>/host_matrices/<study>/<quantifier>_ME49_host.parquet and _samples.tsv, the layout of the
snapshot's own host_matrices/, so `expression_contrast.load_host(study, quantifier, root=<out>)` reads them.
Counts, TPM (closed to 1e6 over the host genes, human and mouse together, as quantified) and effective lengths,
float32; the samples sheet is the snapshot's with the host share split by species. A manifest
(host_human_mouse.json) holds every input and output hash. Resumable: a study whose two files exist is skipped.

    python scripts/build_rna_host_human_mouse.py --snapshot SNAPSHOT/rna [--studies GSE1,GSE2] [--check]
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from parascape import expression_contrast as X  # noqa: E402

ROOT = Path("/nas_mnt/carruthers/Einar/parascape_omics")
DEFAULT_BUILD = "ME49_host"
OUT = ROOT / "rnaseq_host_human_mouse"


def sha256(path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def gene_table(table: Path, quantifier: str, mapping: pd.Series) -> tuple:
    """(count, tpm, length) per gene of one run, the snapshot builder's arithmetic before the host drop."""
    f = X.read_run(str(table.parent), quantifier)
    f["gene"] = f.tx.map(mapping)
    if f.gene.isna().any():
        raise ValueError(f"Unmapped transcripts: {table}")
    g = f.groupby("gene")
    c, t = g["count"].sum(), g["tpm"].sum()
    length = (f.assign(w=f.tpm * f.length).groupby("gene").w.sum() / t.replace(0, np.nan)).fillna(g["length"].mean())
    return c, t, length


def build_study(study: str, snapshot: Path, root: Path, out: Path, inputs: dict, mapping: pd.Series,
                check: bool = False, log=print) -> dict:
    """Write one study's host matrices; returns {output path: sha256} and the input hashes used."""
    dest = out / X.HOST_MATRIX_DIR / study
    written, used = {}, {}
    for q in X.QUANTIFIERS:
        base = dest / f"{q}_{DEFAULT_BUILD}"
        if Path(str(base) + ".parquet").exists() and Path(str(base) + "_samples.tsv").exists():
            log(f"{study} {q}: present, skipped")
            continue
        # study/run/quantifier keys only: study/run/<reference>/quantifier are the alternative builds
        runs = sorted({k.split("/")[1] for k in inputs
                       if k.split("/")[0] == study and len(k.split("/")) == 3 and k.split("/")[2] == q})
        if not runs:
            continue
        counts, tpms, lengths, shares = {}, {}, {}, {}
        parasite = {}
        for run in runs:
            key = f"{study}/{run}/{q}"
            table = root / "rnaseq" / study / run / f"{q}_{DEFAULT_BUILD}" / (
                "quant.sf.gz" if q == "salmon" else "abundance.tsv.gz")
            digest = sha256(table)
            if digest != inputs[key]["quantification_sha256"]:
                raise ValueError(f"Changed quantification since the snapshot: {table}")
            used[key] = digest
            c, t, length = gene_table(table, q, mapping)
            host = c.index.str.startswith(X.HOST_PREFIX)
            hc, ht, hl = c[host], t[host], length[host]
            ht = ht / ht.sum() * 1e6 if ht.sum() > 0 else ht * np.nan
            species = pd.Series([X.host_species(g, DEFAULT_BUILD) for g in hc.index], index=hc.index)
            total = float(c.sum())
            shares[run] = {f"{s}_share": (float(hc[species == s].sum()) / total if total else np.nan)
                           for s in X.HOST_REFERENCES[DEFAULT_BUILD]}
            counts[run], tpms[run], lengths[run] = hc, ht, hl
            if check:
                parasite[run] = c[~host]
        if check:                          # the same reads give the snapshot's parasite counts back exactly
            snap = pd.read_parquet(snapshot / "matrices" / study / f"{q}_{DEFAULT_BUILD}.parquet")["count"]
            mine = pd.DataFrame(parasite).astype("float32").reindex(index=snap.index, columns=snap.columns)
            if not np.array_equal(mine.to_numpy(), snap.to_numpy(), equal_nan=True):
                raise ValueError(f"{study} {q}: parasite counts differ from the snapshot; not the same inputs")
            log(f"{study} {q}: parasite counts identical to the snapshot ({snap.shape[1]} runs)")
        dest.mkdir(parents=True, exist_ok=True)
        fields = {"count": pd.DataFrame(counts), "tpm": pd.DataFrame(tpms), "length": pd.DataFrame(lengths)}
        pd.concat(fields, axis=1).astype("float32").to_parquet(
            str(base) + ".parquet", compression="zstd", compression_level=19, use_dictionary=["gene"],
            use_byte_stream_split=True)
        samples = pd.read_csv(snapshot / "matrices" / study / f"{q}_{DEFAULT_BUILD}_samples.tsv", sep="\t")
        extra = pd.DataFrame.from_dict(shares, orient="index")
        samples = samples.join(extra, on="run_accession")
        samples.to_csv(str(base) + "_samples.tsv", sep="\t", index=False)
        for suffix in (".parquet", "_samples.tsv"):
            p = Path(str(base) + suffix)
            written[str(p.relative_to(out))] = sha256(p)
        log(f"{study} {q}: {len(runs)} runs, {int(next(iter(counts.values())).shape[0]):,} host genes")
    return {"outputs": written, "inputs": used}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--snapshot", type=Path, default=ROOT / "app_snapshots" / "current",
                    help="the snapshot's rna folder (default: the current one)")
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--out", type=Path, default=None, help="default <root>/rnaseq_host_human_mouse/<snapshot id>")
    ap.add_argument("--studies", default="", help="comma-separated subset (a pilot)")
    ap.add_argument("--check", action="store_true", help="also re-derive the parasite counts and compare")
    a = ap.parse_args(argv)
    snapshot = a.snapshot.resolve()
    manifest = json.loads((snapshot / "snapshot.json").read_text())
    out = a.out or OUT / snapshot.parent.name
    studies = sorted(s for s, ref in manifest["study_host_reference"].items() if ref == DEFAULT_BUILD)
    if a.studies:
        wanted = set(a.studies.split(","))
        unknown = wanted - set(studies)
        if unknown:
            raise SystemExit(f"not human/mouse studies of this snapshot: {sorted(unknown)}")
        studies = [s for s in studies if s in wanted]
    mapping = X.tx2gene(DEFAULT_BUILD, str(a.root))
    out.mkdir(parents=True, exist_ok=True)
    record_path = out / "host_human_mouse.json"
    record = json.loads(record_path.read_text()) if record_path.exists() else {
        "snapshot": str(snapshot), "snapshot_manifest_sha256": sha256(snapshot / "snapshot.json"),
        "build": DEFAULT_BUILD, "item": "125 retain everything, filter on use",
        "normalization": "transcript counts and TPM summed by the snapshot tx2gene; HOST: rows only (human and "
                         "mouse together, as quantified); TPM closed to 1e6 over host genes; float32",
        "inputs": {}, "outputs": {}}
    for study in studies:
        r = build_study(study, snapshot, a.root, out, manifest["inputs"], mapping, check=a.check)
        record["inputs"].update(r["inputs"])
        record["outputs"].update(r["outputs"])
        record["updated_utc"] = datetime.now(timezone.utc).isoformat()
        record_path.write_text(json.dumps(record, indent=1) + "\n")
    print(f"{len(studies)} studies; {len(record['outputs'])} files in {out}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
