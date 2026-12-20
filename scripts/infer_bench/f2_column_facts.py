"""Per-column facts for the anchor arms of the figure-2 battery (level 3.3).

The anchors need to know, for every RNA column, which study it came from, what life stage it is, whether
it is an untreated arm, and which other columns re-measure the same sample. The run table carries the
run -> condition grouping the columns were built from, and the catalogue carries the per-run facts, so the
join is exact rather than guessed from the condition text.

    python scripts/infer_bench/f2_column_facts.py --out FILE
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

FACTS = "/nas_mnt/carruthers/Einar/parascape_omics/catalogue/sample_facts.tsv"
# An untreated arm: the condition says nothing was done to the parasite. Matched on the condition text
# because that is what distinguishes arms inside one study; the knockout call from the catalogue is used
# as well, so a column is untreated only when neither source contradicts it.
UNTREATED = ("wildtype", "wild type", "wild-type", "^wt$", "_wt_", "^wt[_ -]", "[_ -]wt$", "parental",
             "tati", "rh$", "^rh[_ -]", "mock", "vehicle", "untreated", "dmso", "control", "unstress",
             "uninduced", "no_atc", "minus_atc", "normal", "unstimulated")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    from parascape import infer_benchmark as IB
    from parascape import expression_views as EV

    M, R = EV.load_runs(os.path.join(IB.release_dir(), "rnaseq"), log=print)
    R = EV.qc(M, R)
    runs = R[R["pass"]].copy()
    runs["column"] = runs["study"].astype(str) + "|" + runs["condition"].astype(str)
    f = pd.read_csv(FACTS, sep="\t", low_memory=False)
    f = f.drop_duplicates(subset="run", keep="last").set_index("run")
    for c in ("stage", "knockout", "duplicate_of", "host_cell_type"):
        runs[c] = runs["run"].astype(str).map(f[c]) if c in f.columns else None

    def one(s):
        s = s.dropna().astype(str)
        return s.iloc[0] if len(s) and s.nunique() == 1 else ""

    g = runs.reset_index(drop=True).groupby("column")
    out = pd.DataFrame(dict(
        study=g["study"].agg(lambda s: str(s.iloc[0])),
        runs=g.size(),
        stage=g["stage"].agg(one),
        knockout=g["knockout"].agg(one),
        host=g["host_cell_type"].agg(one),
        duplicate_of=g["duplicate_of"].agg(lambda s: ";".join(sorted(set(s.dropna().astype(str))))),
    ))
    cond = out.index.str.split("|").str[-1].str.lower()
    import re
    out["untreated"] = [bool(re.search("|".join(UNTREATED), c)) for c in cond]
    out.loc[out["knockout"].isin(["absent as claimed", "still expressed"]), "untreated"] = False
    out.to_csv(a.out, sep="\t")
    print(f"{len(out)} columns -> {a.out}")
    print("stage:", out["stage"].value_counts().to_dict())
    print("untreated columns:", int(out["untreated"].sum()))
    print("columns with a duplicate run:", int((out["duplicate_of"] != "").sum()))
    print("study x stage groups with >= 2 columns:",
          int((out.groupby(["study", "stage"]).size() >= 2).sum()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
