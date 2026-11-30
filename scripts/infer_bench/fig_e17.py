"""Figure of E17: leave-one-view-out importance per label (drop in held-out F1 when the view is removed).

DEVELOPMENT FIGURE made by a script from e17 view_importance.csv. Cell = mean drop in class recovery F1 over 3 folds x
2 seeds when that view's weight is set to 0 in the E15 shared strategy (blue = the label needs the view, magenta = it
does better without). Dot = the drop is positive in >= 5 of 6 fold-seed runs and exceeds the shuffled-label drop.

    python scripts/infer_bench/fig_e17.py E17_DIR OUT_DIR
"""
import os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, ROOT); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parascape import figstyle as F
import fig_e9 as FE9
MM = 1 / 25.4


def main(src, out):
    os.makedirs(out, exist_ok=True); F.use()
    T = pd.read_csv(os.path.join(src, "view_importance.csv"))
    short = {**FE9.FE8_SHORT, "KEGG pathway (copied by orthology)": "KEGG pathway, orthology", "hyperLOPIT niche (copied by orthology)": "hyperLOPIT niche, orthology"}
    M = T.pivot(index="label", columns="view", values="mean_drop"); C = T.pivot(index="label", columns="view", values="counts").reindex_like(M)
    M = M.loc[M.max(axis=1).sort_values(ascending=False).index, M.max(axis=0).sort_values(ascending=False).index]; C = C.loc[M.index, M.columns]
    cell = 4.2; W, H = cell * M.shape[1] + 70, cell * M.shape[0] + 40
    fig = plt.figure(figsize=(W * MM, H * MM)); ax = fig.add_axes([60 / W, 30 / H, cell * M.shape[1] / W, cell * M.shape[0] / H])
    cmap = LinearSegmentedColormap.from_list("d", [F.MAGENTA, "#FFFFFF", F.ACCENT]); v = np.nanmax(np.abs(M.to_numpy()))
    im = ax.imshow(M.to_numpy(), cmap=cmap, norm=TwoSlopeNorm(0, -v, v), aspect="equal", alpha=F.ALPHA)
    yy, xx = np.where(C.to_numpy().astype(bool)); ax.scatter(xx, yy, s=4, color=F.INK)
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=90)
    ax.set_yticks(range(M.shape[0])); ax.set_yticklabels([short.get(i, i) for i in M.index])
    for s in ax.spines.values(): s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("F1 drop without view", labelpad=2)
    for ext in ("png", "svg"): fig.savefig(os.path.join(out, f"fig_e17.{ext}"), dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main(*sys.argv[1:3])
