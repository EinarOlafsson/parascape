#!/usr/bin/env python3
"""Acquire every PlasmoGEM phenotype record for P. berghei ANKA and flatten it to one deposit table.

Why the API and not a supplement. PlasmoGEM publishes four genome-scale barcode screens -- asexual blood
stage (Bushell 2017), liver stage with the blood-to-oocyst and oocyst-to-sporozoite transitions
(Stanway 2019), male and female gametocyte development (Russell 2023) and male and female fertility
(Sayers 2024). The site has no bulk download: the only machine-readable route is the public, read-only
JSON API (https://plasmogem.serve.scilifelab.se/pgem/api/v1), which answers per gene and needs no key or
login. Taking all four screens from one place means every track arrives on the same identifiers, in the
same units (log2 fold change of relative barcode abundance against spiked-in control mutants, with the
between-replicate standard deviation) and with the database's own phenotype call, instead of four
supplements whose keys and thresholds would have to be reconciled by hand.

The gene list comes from the PlasmoDB-68 annotated proteome on disk, so the table cannot carry a gene the
annotation does not have. Responses are cached verbatim, one JSON file per gene, which makes the fetch
resumable and the flattening a pure read of that snapshot.

    python scripts/fetch_plasmogem_phenotypes.py --cache <dir>            # fetch, then flatten
    python scripts/fetch_plasmogem_phenotypes.py --cache <dir> --flatten-only
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import queue
import threading
import time
import urllib.error
import urllib.request

API = "https://plasmogem.serve.scilifelab.se/pgem/api/v1"
FASTA = ("/media/carruthers/mnt3/claude/toxoplasma_projects/datasets/pan_apicomplexan/PbergheiANKA/"
         "PbergheiANKA_annotation/PlasmoDB-68_PbergheiANKA_AnnotatedProteins.fasta")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEPOSIT = os.path.join(REPO, "parascape", "data", "deposit_plasmogem_phenotypes.tsv")
UA = "parascape-space-builder/1.0 (research use; public read-only API)"
#: The eight phenotype tracks the database serves, in life-cycle order, with the screen behind each.
TRACKS = ("blood", "male_gametocyte", "female_gametocyte", "male_fertility", "female_fertility",
          "oocyst", "sporozoite", "liver")


def gene_ids(fasta: str = FASTA) -> list:
    """Every gene named in the PlasmoDB annotated proteome, in identifier order, without duplicates."""
    ids, seen = [], set()
    with open(fasta) as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            fields = dict(kv.split("=", 1) for kv in (p.strip() for p in line[1:].split("|")[1:]) if "=" in kv)
            gene = fields.get("gene")
            if gene and gene not in seen:
                seen.add(gene)
                ids.append(gene)
    return sorted(ids)


def get(url: str, attempts: int = 4):
    """One GET as parsed JSON; a 404 and a persistent failure are recorded rather than raised."""
    for attempt in range(attempts):
        request = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        try:
            with urllib.request.urlopen(request, timeout=45) as response:
                return json.loads(response.read().decode("utf-8"))
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return {"_http": 404}
            if attempt == attempts - 1:
                return {"_http": error.code}
        except Exception:
            if attempt == attempts - 1:
                return {"_error": "unreachable"}
        time.sleep(2 ** attempt)
    return {"_error": "unreachable"}


def fetch(cache: str, ids: list, workers: int = 4, pause: float = 0.15) -> None:
    """Fill `cache` with one JSON file per gene, skipping genes already there."""
    os.makedirs(cache, exist_ok=True)
    work: queue.Queue = queue.Queue()
    for gene in ids:
        work.put(gene)
    counter, lock = {"n": 0}, threading.Lock()

    def worker():
        while True:
            try:
                gene = work.get_nowait()
            except queue.Empty:
                return
            path = os.path.join(cache, f"{gene}.json")
            if not os.path.exists(path):
                record = {"gene_id": gene, "gene": get(f"{API}/genes/{gene}"),
                          "phenotypes": get(f"{API}/genes/{gene}/phenotypes")}
                temporary = path + ".part"
                with open(temporary, "w") as handle:
                    json.dump(record, handle)
                os.replace(temporary, path)
                time.sleep(pause)
            with lock:
                counter["n"] += 1
                if counter["n"] % 500 == 0:
                    print(f"{counter['n']}/{len(ids)}", flush=True)

    threads = [threading.Thread(target=worker, daemon=True) for _ in range(workers)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()


def flatten(cache: str, ids: list, destination: str = DEPOSIT) -> dict:
    """Write the deposit table and return what it holds, per track and in total.

    One row per gene the API knows, with the database's own identifier and product name (kept so the
    annotation can be verified against PlasmoDB before anything is distributed), the knockout-vector
    state, and value / standard deviation / call per track. A measure that differs from the one the
    rest of the track uses is refused rather than averaged into it.
    """
    measures: dict = {}
    rows, counts = [], {t: 0 for t in TRACKS}
    unknown_tracks: dict = {}
    for gene in ids:
        path = os.path.join(cache, f"{gene}.json")
        if not os.path.exists(path):
            raise SystemExit(f"cache is incomplete: {path} is missing")
        record = json.load(open(path))
        data = (record.get("gene") or {}).get("data") or {}
        stages = ((record.get("phenotypes") or {}).get("data") or {}).get("stages") or {}
        if not data and not stages:
            continue
        row = {"gene_id": gene, "plasmogem_id": data.get("id") or "", "plasmogem_name": data.get("name") or "",
               "plasmogem_product": data.get("product") or "",
               "knockout_vector": (data.get("resource_availability") or {}).get("knockout_vector") or ""}
        for track, value in stages.items():
            if track not in TRACKS:
                unknown_tracks[track] = unknown_tracks.get(track, 0) + 1
                continue
            measure = value.get("measure") or ""
            if measures.setdefault(track, measure) != measure:
                raise SystemExit(f"{track}: two measures in one track ({measures[track]!r}, {measure!r})")
            row[f"pgem_{track}_value"] = value.get("value")
            row[f"pgem_{track}_sd"] = value.get("standard_deviation")
            row[f"pgem_{track}_call"] = value.get("phenotype_call") or ""
            counts[track] += 1
        rows.append(row)
    columns = ["gene_id", "plasmogem_id", "plasmogem_name", "plasmogem_product", "knockout_vector"]
    for track in TRACKS:
        columns += [f"pgem_{track}_value", f"pgem_{track}_sd", f"pgem_{track}_call"]
    with open(destination, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", restval="", extrasaction="raise")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    summary = {"genes_in_annotation": len(ids), "rows": len(rows), "per_track": counts,
               "measures": measures, "tracks_the_api_served_that_this_build_does_not_carry": unknown_tracks,
               "retrieved": time.strftime("%Y-%m-%d"), "api": API, "destination": destination}
    print(json.dumps(summary, indent=1), flush=True)
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", required=True, help="directory for the per-gene JSON snapshot")
    parser.add_argument("--fasta", default=FASTA)
    parser.add_argument("--destination", default=DEPOSIT)
    parser.add_argument("--flatten-only", action="store_true", help="use the cache as it is")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)
    ids = gene_ids(args.fasta)
    if not args.flatten_only:
        fetch(args.cache, ids, workers=args.workers)
    flatten(args.cache, ids, args.destination)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
