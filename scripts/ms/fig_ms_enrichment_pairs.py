"""Figure: are bait-prey pairs from re-processed PRIDE pull-downs real partners? Before and after removing controls.

DEVELOPMENT FIGURE made by a script. Pairs: build_ms_enrichment_pairs.py output, v1 (control conditions treated as
baits, saved as pairs_v1_with_controls.parquet) and v2 (controls never baits; bait conditions compared with their
project's controls). Per reference (STRING pairs measured in Toxoplasma; StarPath XL-MS crosslinks): the share of
pairs found in the reference, with a 95 % bootstrap interval over conditions (1,000 resamples), and the null: the
same baits with prey drawn at random from the detected genes (mean of 200 draws, interval = 2.5-97.5 % of draws).

    python scripts/ms/fig_ms_enrichment_pairs.py OUT_DIR
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from parascape import figstyle as F  # noqa: E402

MS = "/media/carruthers/mnt2/parascape/ms_enrichment"
LABELS = "/media/carruthers/mnt2/parascape/labels/interaction_2026_11_25"
MM = 1 / 25.4


def key(a, b):
    return (a, b) if a < b else (b, a)


def main(argv=None) -> int:
    out = (argv if argv is not None else sys.argv[1:])[0]
    os.makedirs(out, exist_ok=True)
    F.use()
    s = pd.read_parquet(os.path.join(LABELS, "pairs_string_measured_in_toxoplasma.parquet"))
    x = pd.read_parquet(os.path.join(ROOT, "parascape", "data", "crosslink_models.parquet"))
    refs = {"STRING, measured": {key(a, b) for a, b in zip(s.gene_a, s.gene_b)},
            "XL-MS crosslinks": {key(a, b) for a, b in zip(x.gene_a, x.gene_b)}}
    genes = np.array(sorted(set(pd.read_parquet(os.path.join(MS, "enrichment.parquet"), columns=["gene"]).gene)))
    sets = {"with controls (v1)": pd.read_parquet(os.path.join(MS, "pairs_v1_with_controls.parquet")),
            "controls removed (v2)": pd.read_parquet(os.path.join(MS, "pairs.parquet"))}
    rng = np.random.default_rng(0)
    rows = []
    for rname, R in refs.items():
        for sname, P in sets.items():
            P = P.assign(hit=[key(a, b) in R for a, b in zip(P.bait, P.prey)])
            per = P.groupby(["project", "condition"])["hit"].agg(["sum", "size"]).to_numpy()
            boots = []
            for _ in range(1000):
                b = per[rng.integers(len(per), size=len(per))]
                boots.append(b[:, 0].sum() / b[:, 1].sum())
            nulls = [np.mean([key(a, b) in R for a, b in zip(P.bait, rng.choice(genes, len(P)))]) for _ in range(200)]
            rows.append({"reference": rname, "pairs": sname, "n_pairs": len(P), "share": P.hit.mean(),
                         "lo": np.quantile(boots, 0.025), "hi": np.quantile(boots, 0.975),
                         "null": np.mean(nulls), "null_lo": np.quantile(nulls, 0.025),
                         "null_hi": np.quantile(nulls, 0.975)})
            rows[-1]["fold"] = rows[-1]["share"] / rows[-1]["null"]
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, "ms_pairs_grading.csv"), index=False)
    print(T.round(5).to_string(index=False))
    slot = F.SLOT_IN * 25.4
    n = 4                                     # null v1, v1, null v2, v2? -> null (v2 baits), v1, v2 = 3 slots
    cols = [("null", "same baits, random prey (ref.)", F.CONTROL), ("with controls (v1)", "with controls (v1)",
            F.ACCENT_LIGHT), ("controls removed (v2)", "controls removed (v2)", F.ACCENT)]
    pw = slot * len(cols)
    W, Hh = 2 * pw + 45, 62
    fig = plt.figure(figsize=(W * MM, Hh * MM))
    for i, rname in enumerate(refs):
        ax = fig.add_axes([(16 + i * (pw + 20)) / W, 14 / Hh, pw / W, 40 / Hh])
        t = T[T.reference == rname].set_index("pairs")
        v2 = t.loc["controls removed (v2)"]
        vals = [(v2["null"], v2["null_lo"], v2["null_hi"]),
                *[(t.loc[k, "share"], t.loc[k, "lo"], t.loc[k, "hi"]) for k in ("with controls (v1)",
                                                                               "controls removed (v2)")]]
        for j, ((v, lo, hi), (_k, _lab, colr)) in enumerate(zip(vals, cols)):
            ax.bar(j, 100 * v, width=F.BAR_FRACTION, color=colr, alpha=F.ALPHA, lw=0)
            ax.errorbar(j, 100 * v, yerr=[[100 * (v - lo)], [100 * (hi - v)]], color=F.INK, lw=0.8, capsize=2)
        ax.set_xticks([])
        ax.set_xlim(-0.6, len(cols) - 0.4)
        ax.set_ylim(0, 100 * max(t["hi"].max(), t["null_hi"].max()) * 1.15)
        ax.set_ylabel(f"Pairs in {rname} (%)", labelpad=2)
        fig.text((3 + i * (pw + 20)) / W, 1 - 2 / Hh, "AB"[i], fontsize=F.LETTER_PT, weight="bold", va="top")
    from matplotlib.patches import Patch
    fig.legend([Patch(color=c, alpha=F.ALPHA) for _k, _l, c in cols], [l for _k, l, _c in cols], loc="upper center",
               ncol=1, frameon=False, bbox_to_anchor=(0.5, 0.0), fontsize=F.FONT_PT)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"fig_ms_pairs.{ext}"), dpi=300, bbox_inches="tight")
    return 0


if __name__ == "__main__":
    sys.exit(main())
