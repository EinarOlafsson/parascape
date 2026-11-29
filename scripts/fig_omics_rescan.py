"""Figure: the 2026-11-29 repository rescan -- what ParaScape holds against what the rescan found, per data type.

DEVELOPMENT FIGURE made by a script from processing_audit/literature_rescan_2026-11-29 (read-only search of ENA,
PRIDE, MassIVE and jPOST). Held: RNA-seq studies in the queue plan, MS projects in the uniform-search selection.
Found = studies or projects not held, split into those to add (plain bulk RNA-seq; Toxoplasma MS projects) and
those recorded but not queued (RNA-based binding/modification assays, chromatin, single-cell; SOLiD, Nanopore and
duplicates). Counts are studies (RNA, chromatin, single-cell) or projects (MS). Log scale.

    python scripts/fig_omics_rescan.py RESCAN_DIR PLAN OUT_DIR
"""
from __future__ import annotations

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402

MM = 1 / 25.4
#: Judged by title on 2026-11-29 (parascape 2): plain bulk mRNA-seq that the expression pipeline quantifies.
ADD_RNA = {"PRJNA390197", "PRJEB83011", "PRJEB7873", "PRJNA546244", "PRJNA16727", "PRJNA28893"}
#: Cannot be quantified or already held: SOLiD tRNA (PRJNA342414), duplicate of PRJEB43225 (PRJEB43209), and
#: GEO series still private (PRJNA1513055, PRJNA1450078; queued once public).
SKIP_RNA = {"PRJNA342414", "PRJEB43209", "PRJNA1513055", "PRJNA1450078"}


def main(argv=None) -> int:
    src, plan, out = (argv if argv is not None else sys.argv[1:])
    os.makedirs(out, exist_ok=True)
    F.use()
    held_rna = len({json.loads(l)["study"] for l in open(plan) if l.strip()})
    rna = pd.read_csv(os.path.join(src, "rna_candidates.tsv"), sep="\t").fillna("")
    add_rna = int(rna["study"].isin(ADD_RNA).sum())
    skip_rna = int(rna["study"].isin(SKIP_RNA).sum())
    rec_rna = len(rna) - add_rna - skip_rna
    chrom = len(pd.read_csv(os.path.join(src, "chromatin_candidates.tsv"), sep="\t"))
    ms = pd.read_csv(os.path.join(src, "ms_candidates.tsv"), sep="\t").fillna("")
    # Toxoplasma proteomics only: MassIVE entries whose organism is Toxoplasma (metabolomics excluded) and the jPOST
    # projects, each of which names a PXD that PRIDE does not hold.
    rel = ms["relevance"].astype(str)
    add_ms = int((((ms.repository == "MassIVE") & (rel == "organism")) | (ms.repository == "jPOST")).sum())
    held_ms = len([l for l in open(os.path.join(src, "known_pxd.txt"))]) if os.path.exists(
        os.path.join(src, "known_pxd.txt")) else 215
    T = pd.DataFrame([
        ("RNA-seq", "held", held_rna), ("RNA-seq", "to add", add_rna),
        ("RNA-seq", "recorded, not queued", rec_rna + skip_rna),
        ("MS", "held", held_ms), ("MS", "to add", add_ms),
        ("chromatin", "held", 0), ("chromatin", "recorded, not queued", chrom)],
        columns=["data", "fate", "count"])
    T.to_csv(os.path.join(out, "omics_rescan.csv"), index=False)
    print(T.to_string(index=False))
    fates = [("held", F.CONTROL), ("to add", F.ACCENT), ("recorded, not queued", F.SECOND_GREY)]
    groups = ["RNA-seq", "MS", "chromatin"]
    slot = F.SLOT_IN * 25.4
    pw = slot * (len(groups) * len(fates) + len(groups) - 1)
    W, Hh = pw + 30, 62
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    ax = fig.add_axes([18 / W, 16 / Hh, pw / W, 40 / Hh])
    for i, g in enumerate(groups):
        for j, (fate, colr) in enumerate(fates):
            v = T[(T.data == g) & (T.fate == fate)]["count"].sum()
            if v > 0:
                ax.bar(i * (len(fates) + 1) + j, v, width=F.BAR_FRACTION, color=colr, alpha=F.ALPHA, lw=0)
    ax.set_yscale("log")
    ax.set_ylim(0.7, T["count"].max() * 2)
    ax.set_xticks([i * (len(fates) + 1) + 1 for i in range(len(groups))])
    ax.set_xticklabels(groups)
    ax.set_xlim(-0.6, (len(groups) - 1) * (len(fates) + 1) + len(fates) - 0.4)
    ax.set_ylabel("Studies or projects", labelpad=2)
    from matplotlib.patches import Patch
    fig.legend([Patch(color=c, alpha=F.ALPHA) for _f, c in fates], [f for f, _c in fates], loc="upper center",
               ncol=1, frameon=False, bbox_to_anchor=(0.5, 0.0), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_omics_rescan.{ext}"), dpi=300, bbox_inches="tight")
    return 0


if __name__ == "__main__":
    sys.exit(main())
