"""Which protein ParaScape adds to a pathway that was missing a step (paper Fig 2, rows 2-3, item 137).

The question of the panel is narrow: a metabolic pathway of the apicoplast has a fixed chain of reactions, the
Toxoplasma annotation names an enzyme for some of them and for others it names none, and ParaScape's compartment
calls put extra proteins in that organelle. Does any of those extra proteins look like the enzyme of a step that
has no gene?

Three separate things have to agree before a candidate is written down, because the compartment call on its own
says only "this protein is in the apicoplast", which is true of hundreds of proteins:

1. **the call** -- a compartment call for the pathway's organelle at the precision floor of the figure (0.8),
   from `parascape.predictiveness` (`calls_v2_tg_genes.csv`);
2. **structure** -- the predicted fold is a Foldseek neighbour of a protein that really does run that step, in
   Toxoplasma, Plasmodium or Cryptosporidium (the all-versus-all of `gene_graph_dataset.FOLDSEEK_ALLVALL`,
   TM >= `MIN_TM`), and, where the step's family has a Toxoplasma member with a model, its 3Di and
   secondary-structure composition sit close to that family's mean;
3. **domain** -- an InterPro or Pfam domain of the step's family, on the candidate itself or shared with one of
   the family's reference proteins.

A candidate that passes all three is then asked whether the catalytic residues of the family are there at all
(`active_site_motif` of the step table, a PROSITE-style pattern over the translated coding sequence). Many enzyme
families have no short diagnostic motif; those steps say so rather than inventing one, and the column is
`not defined`, never a silent pass.

Nothing here folds a structure or calls a GPU: every model, 3Di string and secondary-structure string was built
once for Fig 1 and is read from disk.

**The step tables** come from `data/pathway_steps/apicoplast_steps.tsv`: one row per reaction of FASII, the MEP
isoprenoid pathway, haem, lipoate and SUF Fe-S assembly, with the EC number, the family's product and domain
wording, and the catalytic motif. A step counts as assigned when a Toxoplasma gene carries its EC number in the
ToxoDB export, or when the gene's product names the family; the two are recorded apart (`assigned_by`), because
an EC number is the stronger statement and several steps are held only by a product name.

**Novelty.** A candidate whose ToxoDB annotation already says what the call says is dropped
(`annotation_evidence`, the same check as `call_checks`); the dropped ones are kept in the table with
`novel = False` so the panel can say how many were already known.

**How far the structural step can be trusted** is measured, not asserted: `validate_structural_transfer` hides
the EC number of each known enzyme in turn (5 folds grouped by OrthoMCL family) and asks whether "closest
Foldseek neighbour that runs this step" recovers it, against the same quantity on shuffled step labels
(Benjamini-Hochberg over the pathways).

CLI: ``parascape-pathway-gaps --out DIR [--calls FILE] [--umap FILE]``.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re

import numpy as np
import pandas as pd

from .infer_benchmark import release_dir

STEPS_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "pathway_steps",
                         "apicoplast_steps.tsv")
#: the Foldseek all-versus-all of the three apicomplexan proteomes (query, target, alntmscore, fident, ...)
FOLDSEEK_TABLES = ("/home/carruthers/foldseek/naive_allvall.tsv", "/home/carruthers/foldseek/cleaned_allvall.tsv")
#: 3Di strings and secondary structure, written once for Fig 1
STRUCTURE_SEQS = os.environ.get("PARASCAPE_STRUCTURE_SEQS", "/media/carruthers/mnt2/parascape/structure_seqs")
#: a Foldseek TM-score at or above this is usually the same fold (van Kempen 2024)
MIN_TM = 0.5
#: the precision floor of the figure's calls
MIN_PRECISION = 0.8
#: the pathways, in figure order, and the compartment whose calls feed them
PATHWAYS = ("FASII", "MEP", "haem", "lipoate", "FeS")
#: the compartments with no step table of their own, tested the same way (`compartment_candidates`)
EXTRA_COMPARTMENTS = ("dense granules", "Golgi", "nucleolus", "mitochondrion - soluble",
                      "mitochondrion - membranes", "micronemes", "rhoptries 1", "apicoplast")
#: the standard genetic code, for translating the ToxoDB coding sequences
CODONS = {}
for _i, _b1 in enumerate("TCAG"):
    for _b2 in "TCAG":
        for _b3 in "TCAG":
            CODONS[_b1 + _b2 + _b3] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[
                len(CODONS)]


# ------------------------------------------------------------------------------------- the step tables
def steps(path: str = STEPS_TSV) -> pd.DataFrame:
    """One row per reaction of the five apicoplast pathways (see module doc)."""
    d = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    d["step_order"] = d["step_order"].astype(int)
    return d.sort_values(["pathway", "step_order"]).reset_index(drop=True)


def _matches(series: pd.Series, pattern: str) -> pd.Series:
    """Case-insensitive regex over a text column; an empty pattern matches nothing."""
    if not pattern:
        return pd.Series(False, index=series.index)
    return series.astype(str).str.contains(pattern, case=False, regex=True, na=False)


def _ec_hits(ec_column: pd.Series, ec: str) -> pd.Series:
    """Genes whose EC list contains this exact EC number (an empty or '-' EC matches nothing)."""
    if not ec or ec == "-":
        return pd.Series(False, index=ec_column.index)
    return ec_column.astype(str).str.contains(re.escape(ec) + r"(?![0-9.])", regex=True, na=False)


def step_table(nodes: pd.DataFrame, table: pd.DataFrame | None = None) -> pd.DataFrame:
    """The step table with the Toxoplasma gene of each step filled in, and `assigned` where there is one.

    `nodes` is the node table (gene_id index or column, product / ec_number / interpro_desc)."""
    T = steps() if table is None else table.copy()
    N = nodes.reset_index() if nodes.index.name == "gene_id" else nodes.copy()
    N["gene_id"] = N["gene_id"].astype(str)
    out = []
    for _, r in T.iterrows():
        by_ec = _ec_hits(N.get("ec_number", pd.Series("", index=N.index)), r["ec"])
        by_prod = _matches(N["product"], r["product_pattern"])
        genes = N.loc[by_ec | by_prod, "gene_id"].tolist()
        how = "EC" if by_ec.any() else ("product" if by_prod.any() else "")
        out.append(dict(r, known_genes=";".join(genes), n_known=len(genes),
                        known_products=";".join(N.loc[by_ec | by_prod, "product"].astype(str).str[:60]),
                        assigned=bool(genes), assigned_by=how))
    return pd.DataFrame(out)


def placement(table: pd.DataFrame, calls: pd.DataFrame, nodes: pd.DataFrame,
              min_precision: float = MIN_PRECISION) -> pd.DataFrame:
    """Where the gene of each step actually sits, and whether a ParaScape call is what puts it there.

    A step whose enzyme is named but whose enzyme has no location is only half an assignment: the pathway runs
    in one organelle, and a protein of unknown location is not yet a step of it. Four states, in the figure's
    order: `in compartment` (the annotation or LOPIT already puts it there), `placed by ParaScape` (it did not,
    and a compartment call at the precision floor does), `elsewhere` (its measured location is another
    compartment), `unplaced` (no evidence either way), `missing` (no gene at all)."""
    C = _calls_for(calls, "compartment", min_precision=min_precision)
    placed = {}
    for _, r in C.iterrows():
        placed.setdefault(str(r["gene_id"]), set()).add(coarse_compartment(r["label_class"]))
    N = nodes.reset_index() if nodes.index.name == "gene_id" else nodes
    loc = dict(zip(N["gene_id"].astype(str), N["compartment_best"].astype(str)))
    rows = []
    for _, r in table.iterrows():
        comp = str(r["compartment"]).lower()
        genes = [g for g in str(r["known_genes"]).split(";") if g]
        state, who = "missing", ""
        if genes:
            here = [g for g in genes if loc.get(g, "unassigned").lower() == comp]
            byps = [g for g in genes if comp in placed.get(g, set())]
            unpl = [g for g in genes if loc.get(g, "unassigned").lower() in ("unassigned", "nan", "")]
            if here:
                state, who = "in compartment", here[0]
            elif byps:
                state, who = "placed by ParaScape", byps[0]
            elif unpl:
                state, who = "unplaced", unpl[0]
            else:
                state, who = "elsewhere", genes[0]
        rows.append(dict(r, placement=state, placement_gene=who))
    return pd.DataFrame(rows)


def family_references(step_row, nodes: pd.DataFrame, pf_nodes: pd.DataFrame | None = None) -> list:
    """Every protein, in any of the three proteomes, that is annotated as running this step.

    These are the structural references of the step: the candidate has to be a Foldseek neighbour of one."""
    refs = []
    N = nodes.reset_index() if nodes.index.name == "gene_id" else nodes
    has_ec = N.get("ec_number", pd.Series("", index=N.index)).astype(str).str.contains(r"\d\.", regex=True,
                                                                                       na=False)
    hit = _ec_hits(N.get("ec_number", pd.Series("", index=N.index)), step_row["ec"]) | \
        _matches(N["product"], step_row["product_pattern"]) | \
        (_matches(N.get("interpro_desc", pd.Series("", index=N.index)), step_row["domain_pattern"]) & has_ec)
    refs += N.loc[hit, "gene_id"].astype(str).tolist()
    if pf_nodes is not None:
        P = pf_nodes.reset_index() if pf_nodes.index.name == "gene_id" else pf_nodes
        ec = P.get("ec_number", pd.Series("", index=P.index)).astype(str) + ";" + \
            P.get("ec_number_orthology", pd.Series("", index=P.index)).astype(str)
        phit = _ec_hits(ec, step_row["ec"]) | _matches(P["product"], step_row["product_pattern"])
        refs += P.loc[phit, "gene_id"].astype(str).tolist()
    return sorted(set(refs))


# ------------------------------------------------------------------------------------- structure evidence
def foldseek_pairs(tables=FOLDSEEK_TABLES, min_tm: float = 0.0) -> pd.DataFrame:
    """The all-versus-all as (query, target, tm, fident), gene ids without the `__segment` suffix."""
    frames = []
    for p in tables:
        if not os.path.exists(p):
            continue
        t = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2, 3],
                        names=["query", "target", "tm", "fident"])
        frames.append(t)
    if not frames:
        return pd.DataFrame(columns=["query", "target", "tm", "fident"])
    t = pd.concat(frames, ignore_index=True)
    t["query"] = t["query"].astype(str).str.split("__").str[0]
    t["target"] = t["target"].astype(str).str.split("__").str[0]
    t = t[t["query"] != t["target"]]
    t = t[t["tm"] >= min_tm]
    both = pd.concat([t, t.rename(columns={"query": "target", "target": "query"})], ignore_index=True)
    return both.sort_values("tm", ascending=False).drop_duplicates(["query", "target"])


def pair_index(pairs: pd.DataFrame) -> dict:
    """{query: [(target, tm, fident), ...]}, so a lookup does not scan the whole table."""
    out = {}
    for q, t, tm, f in zip(pairs["query"], pairs["target"], pairs["tm"], pairs["fident"]):
        out.setdefault(q, []).append((t, float(tm), float(f)))
    return out


def best_neighbour(pairs, gene: str, refs) -> tuple:
    """(best TM, its identity, which reference) between one gene and a set of reference proteins.

    `pairs` is either the table or its `pair_index`."""
    refs = set(map(str, refs))
    if not refs:
        return (np.nan, np.nan, "")
    rows = pairs.get(str(gene), []) if isinstance(pairs, dict) else \
        [(t, tm, f) for t, tm, f in zip(*(pairs.loc[pairs["query"] == str(gene), c]
                                          for c in ("target", "tm", "fident")))]
    hits = [(tm, f, t) for t, tm, f in rows if t in refs]
    if not hits:
        return (np.nan, np.nan, "")
    tm, f, t = max(hits)
    return (float(tm), float(f), str(t))


def structure_compositions(path: str = STRUCTURE_SEQS):
    """(3Di composition, secondary-structure composition, amino-acid sequence) frames, keyed by gene id."""
    ssp = os.path.join(path, "secondary_structure.parquet")
    if not os.path.exists(ssp):
        return None, None, {}
    S = pd.read_parquet(ssp).drop_duplicates("gene_id").set_index("gene_id")
    di = ["HH", "HE", "HC", "EH", "EE", "EC", "CH", "CE", "CC"]

    def comp(seq):
        seq = str(seq)
        n = max(len(seq), 1)
        pairs = [seq[i:i + 2] for i in range(len(seq) - 1)]
        m = max(len(pairs), 1)
        return [seq.count(c) / n for c in "HEC"] + [pairs.count(d) / m for d in di]
    SS = pd.DataFrame([comp(x) for x in S["ss"]], index=S.index)
    seqs = {g: str(v) for g, v in S["sequence"].items()} if "sequence" in S.columns else {}
    fa = os.path.join(path, "3di.fasta")
    TD = None
    if os.path.exists(fa):
        acc2gene = dict(zip(S["uniprot"].astype(str), S.index.astype(str)))
        rows, name, buf = {}, None, []

        def flush():
            if name and buf:
                v = "".join(buf)
                acc = name.split("-")[1] if name.startswith("AF-") else name
                g = acc2gene.get(acc)
                if g:
                    n = max(len(v), 1)
                    rows[g] = [v.count(c) / n for c in "ACDEFGHIKLMNPQRSTVWY"]
        with open(fa) as fh:
            for ln in fh:
                ln = ln.strip()
                if ln.startswith(">"):
                    flush()
                    name, buf = ln[1:].split()[0], []
                elif name:
                    buf.append(ln)
        flush()
        if rows:
            TD = pd.DataFrame.from_dict(rows, orient="index")
    return TD, SS, seqs


def _cosine_to_mean(frame, gene, refs) -> float:
    """Cosine between one gene's composition vector and the mean of the references that have one."""
    if frame is None or str(gene) not in frame.index:
        return np.nan
    r = [g for g in map(str, refs) if g in frame.index and g != str(gene)]
    if not r:
        return np.nan
    a = frame.loc[str(gene)].to_numpy(float)
    b = frame.loc[r].to_numpy(float).mean(axis=0)
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na == 0 or nb == 0:
        return np.nan
    return float(a @ b / (na * nb))


def translate(cds: str) -> str:
    """The protein of a coding sequence, stopping at the first stop codon."""
    s = str(cds).upper().replace("U", "T")
    out = []
    for i in range(0, len(s) - 2, 3):
        aa = CODONS.get(s[i:i + 3], "X")
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def protein_sequences(release: str | None = None, seqs: dict | None = None) -> dict:
    """{gene_id: protein}, from the structure models where they exist and the ToxoDB coding sequences otherwise."""
    out = dict(seqs or {})
    rel = release or release_dir()
    p = os.path.join(rel, "toxodb_cds.tsv.gz")
    if os.path.exists(p):
        with gzip.open(p, "rt") as fh:
            next(fh, None)
            for ln in fh:
                parts = ln.rstrip("\n").split("\t")
                if len(parts) >= 2 and parts[0] not in out:
                    out[parts[0]] = translate(parts[1])
    return out


def active_site(motif: str, note: str, protein: str | None) -> str:
    """`present`, `absent`, `not defined` (the family has no short diagnostic motif) or `no sequence`."""
    if not motif:
        return "not defined"
    if not protein:
        return "no sequence"
    pat = motif.replace("[X]", "X").replace("U", "[LIVM]")
    pat = re.sub(r"X\{(\d+)\}", lambda m: "." * int(m.group(1)), pat).replace("X", ".")
    try:
        return "present" if re.search(pat, protein) else "absent"
    except re.error:
        return "not defined"


# ------------------------------------------------------------------------------------- the candidates
def coarse_compartment(label_class: str) -> str:
    """The organelle a LOPIT class belongs to: `mitochondrion - soluble` and `mitochondrion - membranes` are
    both the mitochondrion, `nucleus - chromatin` is the nucleus. The step tables name organelles, the calls
    name LOPIT classes, and without this they never meet."""
    return str(label_class).split(" - ")[0].strip().lower()


def _calls_for(calls: pd.DataFrame, label_type: str, classes=None, min_precision: float = MIN_PRECISION,
               coarse: bool = False):
    c = calls[(calls["label_type"] == label_type) &
              (calls["min_precision_passed"].astype(float) >= min_precision)]
    if classes is not None:
        want = {x.lower() for x in classes}
        key = c["label_class"].astype(str).map(coarse_compartment) if coarse else \
            c["label_class"].astype(str).str.lower()
        c = c[key.isin(want)]
    return c.sort_values("score", ascending=False)


def candidates_for_gaps(calls: pd.DataFrame, nodes: pd.DataFrame, pf_nodes=None, pairs=None,
                        compositions=None, proteins=None, min_tm: float = MIN_TM,
                        pathways=PATHWAYS, table=None) -> pd.DataFrame:
    """Every (not-yet-staffed step, candidate protein) that passes call + structure + domain (see module doc)."""
    T = step_table(nodes, table) if table is None or "placement" not in table.columns else table
    T = T[T["pathway"].isin(pathways)]
    if "placement" not in T.columns:
        T = placement(T, calls, nodes)
    T = T[~T["placement"].isin(("in compartment", "placed by ParaScape"))]
    pairs = pair_index(foldseek_pairs(min_tm=0.0)) if pairs is None else pairs
    TD, SS, seqs = compositions if compositions is not None else structure_compositions()
    proteins = protein_sequences(seqs=seqs) if proteins is None else proteins
    N = nodes.reset_index() if nodes.index.name == "gene_id" else nodes
    N = N.set_index(N["gene_id"].astype(str))
    doms = domain_map(N, pf_nodes)
    rows = []
    for _, r in T.iterrows():
        comp = r["compartment"] or "apicoplast"
        cand = _calls_for(calls, "compartment", [comp], coarse=True)
        refs = family_references(r, nodes, pf_nodes)
        for _, c in cand.iterrows():
            g = str(c["gene_id"])
            if g not in N.index:
                continue
            tm, fid, ref = best_neighbour(pairs, g, refs)
            if not (tm == tm and tm >= min_tm):
                continue
            desc = str(N.at[g, "interpro_desc"]) + ";" + str(N.at[g, "pfam_id"]) if "pfam_id" in N else \
                str(N.at[g, "interpro_desc"])
            own = bool(r["domain_pattern"]) and bool(re.search(r["domain_pattern"], desc, re.I))
            shared = _shared_domain(doms, g, refs)
            if not (own or shared):
                continue
            rows.append(dict(pathway=r["pathway"], step_order=r["step_order"], step=r["step"],
                             gene_name=r["gene_name"], ec=r["ec"], compartment=comp, gene_id=g,
                             product_pattern=r["product_pattern"],
                             product=str(N.at[g, "product"]), call_score=float(c["score"]),
                             call_precision=float(c["estimated_precision"]),
                             foldseek_tm=tm, foldseek_identity=fid, foldseek_reference=ref,
                             n_references=len(refs),
                             domain_on_candidate=own, domain_shared_with_reference=shared,
                             domain_text=desc[:120],
                             cos_3di=_cosine_to_mean(TD, g, refs), cos_secondary=_cosine_to_mean(SS, g, refs),
                             active_site=active_site(r["active_site_motif"], r["active_site_note"],
                                                     proteins.get(g)),
                             active_site_note=r["active_site_note"]))
    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(["pathway", "step_order", "foldseek_tm"], ascending=[True, True, False])
    return out.reset_index(drop=True)


def domain_map(nodes: pd.DataFrame, pf_nodes=None) -> dict:
    """{gene_id: set of InterPro ids} over every proteome a reference can come from."""
    out = {}
    for frame, col in ((nodes, "interpro_id"), (pf_nodes, "interpro_ids")):
        if frame is None or col not in frame.columns:
            continue
        F = frame if "gene_id" in frame.columns else frame.reset_index()
        for g, v in zip(F["gene_id"].astype(str), F[col]):
            out[g] = {x.strip() for x in str(v).split(";") if x.strip() and x.strip() != "nan"}
    return out


def _shared_domain(doms: dict, gene: str, refs) -> bool:
    """Does the candidate share an InterPro id with a reference protein of this step?"""
    mine = doms.get(str(gene), set())
    if not mine:
        return False
    return any(mine & doms.get(str(r), set()) for r in refs if str(r) != str(gene))


def compartment_candidates(calls: pd.DataFrame, nodes: pd.DataFrame, compartment: str, pairs=None,
                           compositions=None, min_tm: float = MIN_TM, top: int = 400) -> pd.DataFrame:
    """New residents of one compartment, tested the way the pathway steps are tested.

    Used for the compartments that have no step table of their own: the references are the proteins the measured
    location already puts there, and a candidate has to be a Foldseek neighbour of one of them and share a
    domain with it. The reference's own InterPro wording is what the candidate joins, so the panel can say which
    kind of resident each new protein is."""
    N = nodes if "gene_id" in nodes.columns else nodes.reset_index()
    N = N.set_index(N["gene_id"].astype(str))
    col = "compartment" if "compartment" in N.columns else "compartment_best"
    resident = set(N.index[N[col].astype(str).str.lower() == compartment.lower()])
    pairs = pair_index(foldseek_pairs(min_tm=0.0)) if pairs is None else pairs
    TD, SS, _seqs = compositions if compositions is not None else structure_compositions()
    doms = domain_map(N)
    rows = []
    for _, c in _calls_for(calls, "compartment", [compartment]).head(top).iterrows():
        g = str(c["gene_id"])
        if g not in N.index or g in resident:
            continue
        tm, fid, ref = best_neighbour(pairs, g, resident)
        if not (tm == tm and tm >= min_tm) or not _shared_domain(doms, g, [ref]):
            continue
        rows.append(dict(compartment=compartment, gene_id=g, product=str(N.at[g, "product"]),
                         call_score=float(c["score"]), call_precision=float(c["estimated_precision"]),
                         foldseek_tm=tm, foldseek_identity=fid, foldseek_reference=ref,
                         foldseek_reference_product=str(N.at[ref, "product"]) if ref in N.index else "",
                         joins=str(N.at[ref, "interpro_desc"]).split(";")[0] if ref in N.index else "",
                         cos_3di=_cosine_to_mean(TD, g, [ref]), cos_secondary=_cosine_to_mean(SS, g, [ref]),
                         domain_text=str(N.at[g, "interpro_desc"])[:120]))
    out = pd.DataFrame(rows)
    return out.sort_values("foldseek_tm", ascending=False).reset_index(drop=True) if not out.empty else out


# ------------------------------------------------------------------------------------- host-facing
def host_facing_candidates(calls: pd.DataFrame, nodes: pd.DataFrame, pairs=None, compositions=None,
                           umap=None, top: int = 60, min_tm: float = MIN_TM) -> pd.DataFrame:
    """The strongest new host-facing calls, tested the same way as the enzymes.

    The reference families here are the secreted effector classes Toxoplasma already has -- dense granule (GRA),
    rhoptry (ROP / RON) and microneme (MIC) proteins named as such in the ToxoDB products. `umap` is
    (coordinates, gene ids) of the figure's gene map; it gives the share of a candidate's twenty nearest
    neighbours that are known effectors."""
    N = nodes.reset_index() if nodes.index.name == "gene_id" else nodes
    N = N.set_index(N["gene_id"].astype(str))
    known = N.index[_matches(N["product"], r"\b(GRA\d|ROP\d|RON\d|MIC\d|dense granule|rhoptry|microneme)")]
    known = set(map(str, known))
    pairs = pair_index(foldseek_pairs(min_tm=0.0)) if pairs is None else pairs
    TD, SS, _seqs = compositions if compositions is not None else structure_compositions()
    cand = _calls_for(calls, "host-facing").head(top)
    want = set(cand["gene_id"].astype(str))
    nn = _umap_neighbours(umap, known, want=want) if umap is not None else {}
    rows = []
    for _, c in cand.iterrows():
        g = str(c["gene_id"])
        if g not in N.index or g in known:
            continue
        tm, fid, ref = best_neighbour(pairs, g, known - {g})
        rows.append(dict(gene_id=g, product=str(N.at[g, "product"]), label_class=str(c["label_class"]),
                         call_score=float(c["score"]), call_precision=float(c["estimated_precision"]),
                         has_signal_peptide=bool(N.at[g, "has_signal_peptide"]) if "has_signal_peptide" in
                         N.columns else None,
                         n_tm=float(N.at[g, "n_tm"]) if "n_tm" in N.columns else np.nan,
                         foldseek_tm=tm, foldseek_identity=fid, foldseek_reference=ref,
                         foldseek_reference_product=str(N.at[ref, "product"]) if ref in N.index else "",
                         cos_3di=_cosine_to_mean(TD, g, known), cos_secondary=_cosine_to_mean(SS, g, known),
                         effector_neighbour_share=nn.get(g, np.nan),
                         domain_text=str(N.at[g, "interpro_desc"])[:120]))
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["structure_supported"] = out["foldseek_tm"].fillna(0) >= min_tm
    out["secreted"] = out["has_signal_peptide"].fillna(False) | (out["n_tm"].fillna(0) > 0)
    return out.sort_values(["structure_supported", "call_score"], ascending=[False, False]).reset_index(drop=True)


def _umap_neighbours(umap, known: set, k: int = 20, want=None) -> dict:
    """{gene: share of its k nearest gene-map neighbours that are known effectors}."""
    U, ids = umap
    U = np.asarray(U, float)
    ids = np.asarray(list(map(str, ids)))
    flag = np.isin(ids, list(known))
    out = {}
    take = range(len(ids)) if want is None else np.where(np.isin(ids, list(want)))[0]
    for i in take:
        d = ((U - U[i]) ** 2).sum(axis=1)
        nb = np.argsort(d)[1:k + 1]
        out[ids[i]] = float(flag[nb].mean())
    return out


# ------------------------------------------------------------------------------------- the panel network
def reverse_index(nn: np.ndarray) -> dict:
    """{gene row: the rows that list it as a neighbour} -- the other half of the symmetric graph."""
    back = {}
    for i in range(nn.shape[0]):
        for j in nn[i]:
            back.setdefault(int(j), set()).add(i)
    return back


def symmetric_neighbours(nn: np.ndarray, i: int, back=None) -> set:
    """The neighbours of a gene in the graph ParaScape actually clusters on.

    `leiden_partitions` runs on the UNWEIGHTED SYMMETRIC kNN graph, so a gene is linked to b when b is in its
    own fifteen nearest neighbours or when it is in b's. Counting only one direction halves the graph and was
    why the first version of the panels looked unconnected."""
    back = reverse_index(nn) if back is None else back
    return ({int(x) for x in nn[i]} | set(back.get(int(i), ()))) - {int(i)}


def neighbour_support(nn: np.ndarray, index: dict, members, candidate, n_universe: int, back=None) -> dict:
    """How unusual it is that a candidate sits among the known members of a set.

    On the symmetric kNN graph: how many of the candidate's neighbours are members of the set, how many would
    be expected if its neighbours were drawn at random from the proteome, and the hypergeometric probability of
    seeing at least that many. ALL known members count, not the ones a panel happens to draw. The picture alone
    says nothing; this is the number that does."""
    m = {index[g] for g in members if g in index}
    i = index.get(str(candidate))
    if i is None:
        return dict(k=0, n_member_neighbours=0, n_members=len(m), expected=np.nan, p=np.nan)
    nb = symmetric_neighbours(nn, i, back) - {i}
    hit = len(nb & m)
    k = len(nb)
    exp = k * len(m) / max(n_universe - 1, 1)
    p = np.nan
    try:
        from scipy.stats import hypergeom
        p = float(hypergeom.sf(hit - 1, n_universe - 1, len(m), k))
    except Exception:
        pass
    return dict(k=k, n_member_neighbours=hit, n_members=len(m), expected=float(exp), p=p)


def linked_candidates(nn: np.ndarray, index: dict, members, n_universe: int, back=None,
                      min_links: int = 3, max_q: float = 0.05, exclude=()) -> pd.DataFrame:
    """The genes that are NOT in a set but sit in it on the gene graph.

    This is the question the panel asks: what is in the pathway, what is linked to it, and what is linked but
    not yet counted as part of it. A gene qualifies when it shares at least `min_links` symmetric kNN edges
    with known members and the hypergeometric probability of that many, given its own degree and the size of
    the set, survives Benjamini-Hochberg at `max_q`. Chosen by LINKAGE, never by the fold match -- the fold
    match is support, reported beside it, and a candidate picked by structure alone has no reason to be a
    graph neighbour of anything."""
    back = reverse_index(nn) if back is None else back
    m = {index[g] for g in members if g in index}
    skip = m | {index[g] for g in exclude if g in index}
    count = {}
    for i in m:
        for j in symmetric_neighbours(nn, i, back):
            if j not in skip:
                count[j] = count.get(j, 0) + 1
    rows = []
    rev = {i: g for g, i in index.items()}
    for j, c in count.items():
        if c < min_links:
            continue
        deg = len(symmetric_neighbours(nn, j, back))
        exp = deg * len(m) / max(n_universe - 1, 1)
        p = np.nan
        try:
            from scipy.stats import hypergeom
            p = float(hypergeom.sf(c - 1, n_universe - 1, len(m), deg))
        except Exception:
            pass
        rows.append(dict(gene_id=rev[j], n_links=c, degree=deg, n_members=len(m), expected=float(exp), p=p))
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["q"] = benjamini_hochberg(out["p"].to_numpy(float))
    out = out[out["q"] <= max_q]
    return out.sort_values(["n_links", "p"], ascending=[False, True]).reset_index(drop=True)


#: a label class is only worth a panel if this many genes carry it and it is not a "no / none" answer
MIN_CLASS, NEGATIVE_RE = 15, r"^(no|none|not |typical|mixed|beyond|unassigned|unknown|absent|negative)"


def label_classes(space: str = "tg", categories=None, min_members: int = MIN_CLASS) -> pd.DataFrame:
    """Every label class (a type and one of its values) that could be a panel, with its category.

    "No" answers -- not synthetic-lethal, no stage bias, none predicted -- are never a set: a panel asks what
    is IN a group, and the absence of a property is not a group."""
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "label_types")
    cat = pd.read_csv(os.path.join(here, "label_categories.tsv"), sep="\t")
    d = pd.read_parquet(os.path.join(here, f"{space}_label_types.parquet"), columns=["gene_id", "type", "value"])
    d = d.merge(cat, on="type", how="left")
    if categories is not None:
        d = d[d["category"].isin(set(categories))]
    d = d[~d["value"].astype(str).str.lower().str.match(NEGATIVE_RE)]
    d = d[~d["value"].astype(str).str.match(r"^-?[0-9.]+$")]          # a numeric bin is not a named group
    g = d.groupby(["category", "type", "value"])["gene_id"].apply(lambda v: sorted(set(v.astype(str))))
    out = g.reset_index().rename(columns={"gene_id": "members"})
    out["n_members"] = out["members"].str.len()
    return out[out["n_members"] >= min_members].sort_values("n_members", ascending=False).reset_index(drop=True)


def best_class_per_category(nn: np.ndarray, index: dict, n_universe: int, space: str = "tg",
                            categories=None, back=None, min_links: int = 3, max_q: float = 0.05,
                            min_members: int = MIN_CLASS, max_members: int = 400) -> pd.DataFrame:
    """For each label category, the class whose members are most strongly joined by the gene graph.

    A panel is only honest if the set it draws really is a set on the map, so the rule is the same test the
    candidates face: run `linked_candidates` on every class of the category and keep the one whose passing
    candidates have the highest MEDIAN enrichment over chance (links to members divided by the number expected
    from the gene's own degree), among classes where at least ten genes pass. Enrichment rather than the raw
    count, because the count mostly measures how big the class is. A category where no class yields a single candidate is reported with zeros and is NOT
    quietly replaced by another category's class."""
    back = reverse_index(nn) if back is None else back
    C = label_classes(space, categories, min_members)
    rows = []
    for _, r in C.iterrows():
        mem = [g for g in r["members"] if g in index]
        if not (min_members <= len(mem) <= max_members):
            continue
        d = linked_candidates(nn, index, mem, n_universe, back, min_links=min_links, max_q=max_q)
        rows.append(dict(category=r["category"], type=r["type"], value=r["value"], n_members=len(mem),
                         n_candidates=len(d),
                         best_links=int(d["n_links"].max()) if len(d) else 0,
                         enrichment=float((d["n_links"] / d["expected"]).max()) if len(d) else 0.0,
                         median_enrichment=float((d["n_links"] / d["expected"]).median()) if len(d)
                         else 0.0))
    S = pd.DataFrame(rows)
    if S.empty:
        return S
    S = S.sort_values(["category", "median_enrichment", "n_candidates"], ascending=[True, False, False])
    return S.reset_index(drop=True)


def panel_network(nn: np.ndarray, index: dict, members, candidates, back=None, largest_component: int = 0):
    """(member ids, candidate ids, edges) of the graph a panel draws.

    EVERY known member of the set is drawn, plus the candidates, and every symmetric kNN edge that falls
    between two drawn genes is kept; dropping members or edges is what made the first panels look sparse when
    the members really are linked. `largest_component`, if set, is the number of members above which the panel
    falls back to the largest connected component of the member subgraph -- a stated rule, never an arbitrary
    cut -- and the caller says so in the legend."""
    back = reverse_index(nn) if back is None else back
    members = [g for g in dict.fromkeys(members) if g in index]
    candidates = [g for g in dict.fromkeys(candidates) if g in index and g not in set(members)]
    drawn = {index[g]: g for g in members + candidates}
    edges = set()
    for g in members + candidates:
        for x in symmetric_neighbours(nn, index[g], back):
            if x in drawn and drawn[x] != g:
                edges.add(tuple(sorted((g, drawn[x]))))
    if largest_component and len(members) > largest_component:
        adj = {}
        for a, b in edges:
            if a in set(members) and b in set(members):
                adj.setdefault(a, set()).add(b)
                adj.setdefault(b, set()).add(a)
        seen, best = set(), []
        for g in members:
            if g in seen:
                continue
            stack, comp = [g], []
            seen.add(g)
            while stack:
                v = stack.pop()
                comp.append(v)
                for w in adj.get(v, ()):
                    if w not in seen:
                        seen.add(w)
                        stack.append(w)
            if len(comp) > len(best):
                best = comp
        members = sorted(best)
        keepset = set(members) | set(candidates)
        edges = {e for e in edges if e[0] in keepset and e[1] in keepset}
    return members, candidates, sorted(edges)


def spring_layout(n: int, edges, seed: int = 0, iterations: int = 400, min_gap: float = 0.0):
    """Force-directed positions for a small graph: linked genes pull together, every gene pushes the rest away.

    Fruchterman-Reingold, run to a fixed number of steps from a fixed seed so the picture is reproducible, then
    relaxed until no two nodes are closer than `min_gap`. Position carries no meaning -- only which genes are
    linked does -- but a graph laid out by its own edges shows its structure, which a ring cannot.

    `edges` are (i, j) index pairs. Returns an (n, 2) array scaled into the unit square."""
    rng = np.random.default_rng(seed)
    if n == 0:
        return np.zeros((0, 2))
    pos = rng.normal(0, 0.3, (n, 2))
    E = np.array([(a, b) for a, b in edges if a != b], int).reshape(-1, 2)
    k = np.sqrt(1.0 / max(n, 1))
    for it in range(iterations):
        delta = pos[:, None, :] - pos[None, :, :]
        d = np.linalg.norm(delta, axis=-1)
        np.fill_diagonal(d, np.inf)
        rep = (k ** 2 / d ** 2)[:, :, None] * delta
        disp = rep.sum(axis=1)
        if len(E):
            ed = pos[E[:, 0]] - pos[E[:, 1]]
            dist = np.maximum(np.linalg.norm(ed, axis=1, keepdims=True), 1e-6)
            att = ed * (dist / k)
            np.add.at(disp, E[:, 0], -att)
            np.add.at(disp, E[:, 1], att)
        step = 0.1 * (1 - it / iterations) + 0.005
        norm = np.maximum(np.linalg.norm(disp, axis=1, keepdims=True), 1e-9)
        pos += disp / norm * np.minimum(norm, step)
    pos -= pos.mean(axis=0)
    span = np.abs(pos).max() or 1.0
    pos = pos / span
    for _ in range(300):                               # push apart until nothing collides
        delta = pos[:, None, :] - pos[None, :, :]
        d = np.linalg.norm(delta, axis=-1)
        np.fill_diagonal(d, np.inf)
        np.fill_diagonal(d, min_gap * 10 + 1.0)
        bad = d < min_gap
        if not bad.any():
            break
        push = np.where(bad[:, :, None], delta / np.maximum(d, 1e-9)[:, :, None] * (min_gap - d)[:, :, None] / 2,
                        0.0).sum(axis=1)
        pos += push
    span = np.abs(pos).max() or 1.0
    return pos / span


# ------------------------------------------------------------------------------------- what a link rests on
def view_matrices(inputs_dir: str):
    """{view: (genes x standardised columns, has-data mask)} from a predictiveness inputs directory.

    Each column is centred and scaled on the genes that have it, so views of different sizes and units are
    comparable; a gene with no value in a view is marked in the mask and never contributes a similarity."""
    with open(os.path.join(inputs_dir, "views.json")) as fh:
        views = json.load(fh)
    G = pd.read_parquet(os.path.join(inputs_dir, "genes.parquet"))
    cov = pd.read_parquet(os.path.join(inputs_dir, "coverage.parquet"))
    out = {}
    for v in views:
        cols = [c for c in v["columns"] if c in G.columns]
        if not cols:
            continue
        X = G[cols].to_numpy(float)
        mu = np.nanmean(X, axis=0)
        sd = np.nanstd(X, axis=0)
        sd[~np.isfinite(sd) | (sd == 0)] = 1.0
        X = (X - mu) / sd
        X = np.nan_to_num(X, nan=0.0)
        has = cov[v["name"]].to_numpy(bool) if v["name"] in cov.columns else np.ones(len(G), bool)
        out[v["name"]] = (X, has)
    return out


def _pair_similarity(X: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Cosine similarity of two sets of genes, row by row."""
    u, w = X[a], X[b]
    nu = np.linalg.norm(u, axis=1)
    nw = np.linalg.norm(w, axis=1)
    ok = (nu > 0) & (nw > 0)
    out = np.full(len(a), np.nan)
    out[ok] = (u[ok] * w[ok]).sum(axis=1) / (nu[ok] * nw[ok])
    return out


def link_view_support(views: dict, index: dict, pairs, n_null: int = 4000, seed: int = 0) -> pd.DataFrame:
    """How much each kind of measurement the linked genes share stands behind their links.

    A kNN edge cannot be split into per-view parts -- the graph is built on one joint representation, and the
    views are correlated -- so this does NOT decompose the edge. It asks a simpler, honest question: taken on
    its own, how alike are the two genes of a link in each view, compared with two genes picked at random?
    The value is the mean cosine similarity of the linked pairs in that view, standardised by the mean and
    spread of `n_null` random pairs with data in the same view. A pair where either gene has no data in a view
    is left out of that view, and a view with fewer than ten usable pairs returns no value."""
    rng = np.random.default_rng(seed)
    rows = []
    P = [(index[a], index[b]) for a, b in pairs if a in index and b in index]
    if not P:
        return pd.DataFrame(columns=["view", "z", "observed", "n_pairs"])
    A = np.array([a for a, _ in P]); B = np.array([b for _, b in P])
    for name, (X, has) in views.items():
        ok = has[A] & has[B]
        if ok.sum() < 10:
            rows.append(dict(view=name, z=np.nan, observed=np.nan, n_pairs=int(ok.sum())))
            continue
        obs = np.nanmean(_pair_similarity(X, A[ok], B[ok]))
        pool = np.where(has)[0]
        ra = rng.choice(pool, n_null); rb = rng.choice(pool, n_null)
        null = _pair_similarity(X, ra, rb)
        mu, sd = np.nanmean(null), np.nanstd(null)
        rows.append(dict(view=name, z=float((obs - mu) / (sd if sd > 0 else 1.0)), observed=float(obs),
                         n_pairs=int(ok.sum())))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------- label intersection
#: the kind of statement a label type makes, in the order the panels draw the marks
KINDS = ("location", "family", "complex", "host-facing", "modification", "fitness")
LABEL_KIND = {"compartment": "location", "sub-organelle position": "location",
              "InterPro domain family": "family", "fold class": "family", "multigene family": "family",
              "pathway": "family", "EC number": "family", "GO process": "family",
              "physical partner": "complex", "complex": "complex", "interaction module": "complex",
              "host-facing": "host-facing", "antigen / epitope": "host-facing",
              "PTM": "modification", "kinase / phosphatase substrate": "modification",
              "RNA-binding / m6A": "modification",
              "fitness in vitro": "fitness", "fitness in vivo": "fitness",
              "life-cycle requirement (PlasmoGEM)": "fitness", "synthetic-lethal partner": "fitness"}
SOURCE_REMOVAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "label_types",
                              "source_removal.tsv")


def removed_views(path: str = SOURCE_REMOVAL, organism: str = "") -> dict:
    """{label type: the views that produced it}. Two calls that share a view are not independent evidence."""
    d = pd.read_csv(path, sep="\t").fillna("")
    if "organism" in d.columns:
        d = d[d["organism"].astype(str).isin(("", "nan", organism))]
    return {str(t): set(str(v).split()) for t, v in zip(d["type"], d["removed_views"])}


def label_intersection(calls: pd.DataFrame, min_precision: float = MIN_PRECISION, removal=None) -> pd.DataFrame:
    """Per gene, the new labels that are independent of one another, and how many kinds of statement they make.

    Converging calls are the strongest claim a map can make, but only when they do not come from the same
    measurements: a compartment call and a fold-class call both read the structure views, and counting them twice
    would be counting one experiment twice. Calls are taken in descending score and one is kept only when the
    views that produced it (`data/label_types/source_removal.tsv`) are disjoint from every call already kept."""
    removal = removed_views() if removal is None else removal
    C = calls[calls["min_precision_passed"].astype(float) >= min_precision].sort_values("score",
                                                                                        ascending=False)
    rows = []
    for g, d in C.groupby(C["gene_id"].astype(str)):
        used, kept = set(), []
        for _, r in d.iterrows():
            v = removal.get(str(r["label_type"]), set())
            if v and (v & used):
                continue
            used |= v
            kept.append(r)
        kinds, types = [], []
        for r in kept:
            k = LABEL_KIND.get(str(r["label_type"]))
            if k and k not in kinds:
                kinds.append(k)
                types.append(f"{r['label_type']}={r['label_class']}")
        rows.append(dict(gene_id=g, n_labels=len(d), n_independent=len(kept), n_kinds=len(kinds),
                         kinds=";".join(kinds), labels=" | ".join(types)))
    out = pd.DataFrame(rows)
    return out.sort_values(["n_kinds", "n_independent"], ascending=False).reset_index(drop=True) \
        if not out.empty else out


# ------------------------------------------------------------------------------------- novelty, lab test
#: regex metacharacters and the wording that is too general to count as an annotation saying the same thing
_STOPWORDS = {"protein", "domain", "containing", "putative", "family", "like", "superfamily", "synthase",
              "reductase", "transferase", "oxidase", "dehydrogenase", "subunit", "binding"}


def claim_words(row, columns=("gene_name", "product_pattern", "label_class")) -> list:
    """The words a candidate's claim is made of: the family's name and the wording of its product.

    Taken from the step table's own patterns, so the novelty check asks exactly what the panel asserts."""
    text = " ".join(str(row.get(c, "")) for c in columns)
    words = [w.lower() for w in re.split(r"[^A-Za-z0-9]+", text) if len(w) > 3]
    return sorted({w for w in words if w not in _STOPWORDS})


#: a product name that already says the protein is a secreted effector
EFFECTOR_RE = r"\b(GRA|ROP|RON|MIC|SUB|SRS|SAG|AMA|CST|MAF|TgIST|TEEGR|WNG)\s?\d|dense granule|rhoptry|" \
              r"microneme|surface antigen|secreted"


def prior_statement(gene: str, claim: str, evidence) -> str:
    """What was already stated about this gene and this claim, beyond the wording of its product.

    `add_novelty` reads the gene's product, domain and orthologue-copied location; this reads the two curated
    columns that say it outright -- the compartment and the host-facing status taken from papers -- and, for a
    host-facing claim, a product name that already names a secreted family. A gene that any of these covers is
    not a new call, however the product happens to be worded."""
    out = []
    c = str(claim).lower()
    lit = getattr(evidence, "lit_compartment", {}).get(str(gene))
    if lit and (c in str(lit).lower() or str(lit).lower() in c):
        out.append(f"compartment from papers: {lit}")
    if "host" in c or "effector" in c:
        if getattr(evidence, "lit_host_facing", {}).get(str(gene)):
            out.append("host-facing in the literature corpus")
        prod = str(evidence.nodes["product"].get(str(gene), ""))
        if re.search(EFFECTOR_RE, prod, re.I):
            out.append(f"product already names a secreted family: {prod[:40]}")
    return "; ".join(out)


def add_novelty(cand: pd.DataFrame, evidence=None, columns=("gene_name", "product_pattern", "label_class")) \
        -> pd.DataFrame:
    """`novel` False where the gene's own ToxoDB annotation already says what the candidate claims.

    The same reading of the annotation as `call_checks` (`annotation_evidence.Evidence`): the gene's product,
    its InterPro wording, its EC numbers and the orthologue-copied location."""
    if cand.empty:
        return cand.assign(novel=pd.Series(dtype=bool), annotation_says="")
    if evidence is None:
        from .annotation_evidence import Evidence
        evidence = Evidence()
    says, novel = [], []
    for _, r in cand.iterrows():
        g = str(r["gene_id"])
        text = " ".join([str(evidence.nodes["product"].get(g, "")),
                         str(evidence.interpro_desc.get(g, "")),
                         str(evidence.ortholopit.get(g, ""))])
        hit = [w for w in claim_words(r, columns) if re.search(re.escape(w), text, re.I)]
        if str(r.get("ec", "")) not in ("", "-") and str(r.get("ec", "")) in text:
            hit.append("EC " + str(r["ec"]))
        claim = " ".join(str(r.get(c, "")) for c in ("compartment", "label_class", "gene_name")
                         if str(r.get(c, "")) not in ("", "nan", "None"))
        prior = prior_statement(g, claim, evidence)
        if prior:
            hit.append(prior)
        says.append("; ".join(hit))
        novel.append(not hit)
    return cand.assign(novel=novel, annotation_says=says)


#: the one fast experiment per kind of candidate
LAB_TESTS = {
    "FASII": "tag at the endogenous locus for apicoplast import, then conditional knockdown and rescue with "
             "exogenous myristate / palmitate",
    "MEP": "conditional knockdown and rescue with IPP in the medium, the standard apicoplast-pathway test",
    "haem": "conditional knockdown and growth with and without exogenous haem or ALA",
    "lipoate": "knockdown, then anti-lipoic acid western blot on the apicoplast E2 subunits",
    "FeS": "knockdown and loss of a [4Fe-4S] client activity (LipA lipoylation or IspG/IspH, read as IPP rescue)",
    "host-facing": "endogenous HA tag for secretion past the parasite, then knockout and an HFF growth assay",
    "compartment": "endogenous tag and co-stain with a marker of that compartment, then conditional knockdown "
                   "and growth",
}


def lab_test(row) -> str:
    """One experiment that would settle this candidate (kept as a column, never drawn in the figure)."""
    key = str(row.get("pathway", "")) or ("compartment" if row.get("compartment") else "host-facing")
    base = LAB_TESTS.get(key, LAB_TESTS["compartment" if row.get("compartment") else "host-facing"])
    if str(row.get("active_site", "")) == "absent":
        return base + "; the catalytic motif is absent, so test for a partner or carrier role first"
    return base


# ------------------------------------------------------------------------------------- validation
def validate_structural_transfer(nodes, pf_nodes=None, pairs=None, pathways=PATHWAYS, folds: int = 5,
                                 n_shuffle: int = 200, seed: int = 0, table=None) -> pd.DataFrame:
    """How often "the closest Foldseek neighbour that runs this step" recovers a known enzyme.

    5-fold cross-validation grouped by OrthoMCL family over the assigned steps of each pathway: the held-out
    enzyme's own EC number is hidden, the remaining references of every step of that pathway are the candidates'
    targets, and the step whose reference is the held-out gene's best structural neighbour is the prediction.
    The null shuffles which step each enzyme belongs to; p is the share of shuffles at or above the observed
    accuracy, Benjamini-Hochberg over the pathways."""
    T = step_table(nodes, table)
    pairs = pair_index(foldseek_pairs(min_tm=0.0)) if pairs is None else pairs
    N = nodes.reset_index() if nodes.index.name == "gene_id" else nodes
    fam = dict(zip(N["gene_id"].astype(str), N["orthogroup"].astype(str))) if "orthogroup" in N else {}
    rng = np.random.default_rng(seed)
    out = []
    for pw in pathways:
        P = T[(T["pathway"] == pw) & T["assigned"]]
        members = {}                               # step -> the genes that run it
        for _, r in P.iterrows():
            members[r["step"]] = [g for g in str(r["known_genes"]).split(";") if g]
        genes = [(g, s) for s, gs in members.items() for g in gs]
        if len(genes) < folds:
            out.append(dict(pathway=pw, n=len(genes), accuracy=np.nan, null_mean=np.nan, p=np.nan))
            continue
        groups = np.array([fam.get(g, "self:" + g) for g, _ in genes])
        uniq = pd.unique(groups)
        assign = {u: i % folds for i, u in enumerate(rng.permutation(uniq))}
        fold = np.array([assign[x] for x in groups])

        def accuracy(labels):
            right = 0
            for k in range(folds):
                te = np.where(fold == k)[0]
                for i in te:
                    g = genes[i][0]
                    best, pick = -1.0, None
                    for s in members:
                        refs = {x for j, (x, _) in enumerate(genes) if labels[j] == s and fold[j] != k and x != g}
                        tm, _f, _r = best_neighbour(pairs, g, refs)
                        if tm == tm and tm > best:
                            best, pick = tm, s
                    right += int(pick == labels[i])
            return right / max(len(genes), 1)
        lab = [s for _g, s in genes]
        obs = accuracy(lab)
        null = []
        for _ in range(n_shuffle):
            null.append(accuracy(list(rng.permutation(lab))))
        null = np.array(null)
        out.append(dict(pathway=pw, n=len(genes), accuracy=obs, null_mean=float(null.mean()),
                        p=float((null >= obs).mean() + 1 / (n_shuffle + 1))))
    D = pd.DataFrame(out)
    D["q"] = benjamini_hochberg(D["p"].to_numpy(float))
    return D


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """BH-adjusted p values; NaN stays NaN."""
    p = np.asarray(p, float)
    ok = ~np.isnan(p)
    q = np.full(p.shape, np.nan)
    v = p[ok]
    if v.size == 0:
        return q
    o = np.argsort(v)
    r = np.arange(1, v.size + 1)
    adj = np.minimum.accumulate((v[o] * v.size / r)[::-1])[::-1]
    back = np.empty(v.size)
    back[o] = np.minimum(adj, 1.0)
    q[ok] = back
    return q


# ------------------------------------------------------------------------------------- the tables
def load_nodes(release: str | None = None):
    """(node table, Plasmodium node table) with only the columns this module reads."""
    rel = release or release_dir()
    cols = ["gene_id", "product", "ec_number", "interpro_id", "interpro_desc", "pfam_id", "orthogroup",
            "compartment", "compartment_best", "lopit_unified", "has_signal_peptide", "n_tm"]
    N = pd.read_parquet(os.path.join(rel, "nodes.parquet"), columns=cols)
    P = pd.read_parquet(os.path.join(rel, "pf_nodes.parquet"),
                        columns=["gene_id", "product", "ec_number", "ec_number_orthology", "interpro_ids"])
    return N, P


def load_umap(npz_path: str | None, genes_parquet: str | None):
    """(coordinates, gene ids) of the figure's gene map, or None.

    The cache keeps row indices into the inputs' gene table, so the ids come from that table."""
    if not npz_path or not os.path.exists(npz_path) or not genes_parquet or not os.path.exists(genes_parquet):
        return None
    z = np.load(npz_path, allow_pickle=True)
    ids = pd.read_parquet(genes_parquet, columns=["gene_id"])["gene_id"].astype(str).to_numpy()
    return (z["U"], ids[z["genes"]])


def write_tables(outdir: str, calls_path: str, umap_path: str | None = None,
                 umap_genes: str | None = None, release: str | None = None):
    """Every number the Fig 2 panels draw, as CSV."""
    os.makedirs(outdir, exist_ok=True)
    N, P = load_nodes(release)
    calls = pd.read_csv(calls_path)
    pairs = pair_index(foldseek_pairs(min_tm=0.0))
    comps = structure_compositions()
    proteins = protein_sequences(release=release, seqs=comps[2])
    T = placement(step_table(N), calls, N)
    T.to_csv(os.path.join(outdir, "pathway_steps_tg.csv"), index=False)
    C = candidates_for_gaps(calls, N, P, pairs=pairs, compositions=comps, proteins=proteins, table=T)
    C = add_novelty(C)
    if not C.empty:
        C["lab_test"] = [lab_test(r) for _, r in C.iterrows()]
    C.to_csv(os.path.join(outdir, "pathway_gap_candidates_tg.csv"), index=False)
    umap = load_umap(umap_path, umap_genes)
    H = host_facing_candidates(calls, N, pairs=pairs, compositions=comps, umap=umap)
    H = add_novelty(H)
    if not H.empty:
        H["pathway"] = "host-facing"
        H["lab_test"] = [lab_test(r) for _, r in H.iterrows()]
    H.to_csv(os.path.join(outdir, "host_facing_candidates_tg.csv"), index=False)
    X = []
    for comp in EXTRA_COMPARTMENTS:
        x = compartment_candidates(calls, N, comp, pairs=pairs, compositions=comps)
        if not x.empty:
            x = add_novelty(x.assign(gene_name="", product_pattern="", label_class=comp))
            X.append(x.assign(lab_test=[lab_test(r) for _, r in x.iterrows()]))
    XC = pd.concat(X, ignore_index=True) if X else pd.DataFrame()
    XC.to_csv(os.path.join(outdir, "compartment_candidates_tg.csv"), index=False)
    LI = label_intersection(calls)
    LI.to_csv(os.path.join(outdir, "label_intersection_tg.csv"), index=False)
    V = validate_structural_transfer(N, P, pairs=pairs, table=T)
    V.to_csv(os.path.join(outdir, "pathway_structural_validation.csv"), index=False)
    return T, C, H, V


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--umap")
    ap.add_argument("--umap-genes")
    ap.add_argument("--release")
    a = ap.parse_args(argv)
    T, C, H, V = write_tables(a.out, a.calls, a.umap, a.umap_genes, a.release)
    print(f"steps {len(T)}, unassigned {int((~T['assigned']).sum())}, candidates {len(C)}, "
          f"host-facing {len(H)}")
    print(V.to_string(index=False))


if __name__ == "__main__":
    main()
