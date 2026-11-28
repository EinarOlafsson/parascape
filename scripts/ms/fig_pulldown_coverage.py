"""Figure: how many genes gain a measured binding partner from the re-processed pull-downs?

DEVELOPMENT FIGURE made by a script. Genes with at least one partner in: curated IP-MS (toxonet `ip_ms`, ref.),
StarPath XL-MS crosslinks (toxonet `xlms`), the re-processed PRIDE pull-downs (`pulldown_reprocessed`), and the
union of the three. A all genes; B genes named in no open-access full text (n_fulltext = 0), where the literature says nothing.

    python scripts/ms/fig_pulldown_coverage.py TOXONET_EDGES NODES OUT_DIR
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402
from parascape import interactions as I  # noqa: E402

MM = 1 / 25.4


def main(argv=None) -> int:
    edges_path, nodes_path, out = (argv if argv is not None else sys.argv[1:])
    os.makedirs(out, exist_ok=True)
    F.use()
    nodes = pd.read_parquet(nodes_path, columns=["gene_id", "n_fulltext"])
    genes = set(nodes.gene_id)
    e = pd.read_parquet(edges_path)
    def members(t):
        return (set(t.iloc[:, 0]) | set(t.iloc[:, 1])) & genes
    p = pd.read_parquet(I.PULLDOWNS)
    sets = {"IP-MS, curated (ref.)": members(e.loc[e.edge_type == "ip_ms", ["src", "dst"]]),
            "XL-MS crosslinks": members(e.loc[e.edge_type == "xlms", ["src", "dst"]]),
            "pull-downs, re-processed": members(p[["bait", "prey"]])}
    sets["union of the three"] = set().union(*sets.values())
    colours = [F.CONTROL, F.TEAL, F.ACCENT, F.NAVY]
    low = set(nodes.loc[nodes.n_fulltext.fillna(0) == 0, "gene_id"])
    rows = [{"layer": k, "genes": len(v), "genes_no_fulltext": len(v & low)} for k, v in sets.items()]
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "pulldown_coverage.csv"), index=False)
    print(T.to_string(index=False), f"\nall genes {len(genes)}, no full text {len(low)}")
    slot = F.SLOT_IN * 25.4
    pw = slot * len(sets)
    W, Hh = 2 * pw + 50, 60
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    for i, (col, ylab) in enumerate((("genes", "Genes with a partner"), ("genes_no_fulltext", "Genes, no paper"))):
        ax = fig.add_axes([(16 + i * (pw + 28)) / W, 14 / Hh, pw / W, 40 / Hh])
        ax.bar(range(len(T)), T[col], width=F.BAR_FRACTION, color=colours, alpha=F.ALPHA, lw=0)
        ax.set_xticks([])
        ax.set_xlim(-0.6, len(T) - 0.4)
        ax.set_ylim(0, T[col].max() * 1.1)
        ax.set_ylabel(ylab, labelpad=2)
        fig.text((3 + i * (pw + 28)) / W, 1 - 2 / Hh, "AB"[i], fontsize=F.LETTER_PT, weight="bold", va="top")
    from matplotlib.patches import Patch
    fig.legend([Patch(color=c, alpha=F.ALPHA) for c in colours], list(sets), loc="upper center", ncol=1,
               frameon=False, bbox_to_anchor=(0.5, 0.0), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_pulldown_coverage.{ext}"), dpi=300, bbox_inches="tight")
    return 0


if __name__ == "__main__":
    sys.exit(main())
