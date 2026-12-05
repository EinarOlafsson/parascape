"""Per-gene co-clustering asset for the ParaScape network page gene card (instruction 111).

Reads the per-label files written by parascape/cocluster.py and writes one gzipped JSON, keyed by gene id:

  {"v":1, "n":905, "labels":[short names], "cats":[[category display names] per label],
   "g": {gene_id: [coverage, [[label, category, observed_bp, null_bp, fold_c, mlog10q_c], ...]]}}

observed_bp / null_bp are the share x 10000 (observed = mean share of the category's other members in the
gene's cluster over all clusterings; null = the same for a random set), fold_c = fold x 100, mlog10q_c =
-log10(BH q) x 100. Only enriched categories with q <= 0.05 are listed (the `top` table of each file; the
full values for every category stay in the cocluster files). Rows are sorted so the ones the card shows
normally (fold >= 1.5) come first, best fold first, then the greyed ones.

    python scripts/site/build_cocluster_site.py --src DIR --out cocluster.json.gz
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
from pathlib import Path

PASS_FOLD_C = 150  # 1.5x chance


def build(src: Path) -> dict:
    idx = json.load(open(src / "index.json"))
    genes, cov = idx["genes"], idx["coverage"]
    labels, cats, rows = [], [], {}
    for li, lab in enumerate(idx["labels"]):
        d = json.load(gzip.open(src / lab["file"]))
        labels.append(d["short"])
        cats.append([c["display"] for c in d["categories"]])
        for gi, lst in d["top"].items():
            for v, obs, nul, fc, q, _p, _b in lst:
                if fc < 100:
                    continue  # depleted: not shown
                ml = min(round(-math.log10(max(q, 1e-12)) * 100), 1200)
                rows.setdefault(int(gi), []).append([li, v, obs, nul, fc, ml])
    g = {}
    for gi, r in rows.items():
        r.sort(key=lambda x: (x[4] < PASS_FOLD_C, -x[4]))
        g[genes[gi]] = [cov[gi], r]
    return {"v": 1, "n": idx["clusterings"], "labels": labels, "cats": cats, "g": g}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=Path, default=Path("/media/carruthers/mnt2/parascape/network_browser/cocluster"))
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    out = build(a.src)
    with gzip.GzipFile(a.out, "wb", compresslevel=9, mtime=0) as fh:
        fh.write(json.dumps(out, separators=(",", ":")).encode())
    print(f"{len(out['g'])} genes, {a.out.stat().st_size / 1e6:.2f} MB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
