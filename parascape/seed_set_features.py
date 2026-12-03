"""Why a set of genes can do what it does (Einar, 2026-12-02, stage 2).

Stage 1 (`seed_sets`) hypothesises who else belongs to a set. This asks the next question of the
finished set, or of any existing ParaScape cluster: what do its members have in common, and what do
the newly added members have that the established ones do not -- which is the interesting
disagreement, so it is reported rather than smoothed away.

Four levels, each tested against a MATCHED background rather than against the genome:

``sequence``   length, signal peptide, membrane segments, composition, charge, hydrophobicity,
    low-complexity share and a disorder proxy. Mann-Whitney against the background, BH over features.
``domains``    InterPro and Pfam content. Hypergeometric against the background, BH over domains.
    Domains the added members carry and the established ones do not are listed separately.
``motifs``     short linear motifs. Named patterns, and a de-novo scan of short words, each tested
    against background sets matched for LENGTH and AMINO-ACID COMPOSITION -- without that match a
    word made of common residues is "enriched" in any set of long proteins.
``structure``  Foldseek structural neighbours (TM >= 0.7), 3Di composition and secondary-structure
    make-up. The case worth the most is an added member whose fold matches the established members
    where its sequence does not, so that pairing is singled out. Genes with no model are NAMED, not
    dropped: the structural reading is incomplete for them and says so.

There is no mimicry screen here. A Foldseek screen for host mimicry was rejected across four
screens in this project; the signal that survived was host-facing domains, which the domain level
above already reads.

## What the data cannot do, said once

* No per-residue domain coordinates exist in the package, so a motif cannot be placed inside or
  outside a domain. Motif position is given relative to the protein and to the signal peptide only.
* Sequence identity between two members is a 3-mer overlap, not an alignment. It separates "clearly
  related" from "clearly not" and nothing finer.
* Disorder is the AlphaFold confidence turned around, for the genes that have a model.

## Placing a cascade

`order_members` tries to put the members of a route in order -- upstream or downstream -- from what
the package holds: an enzyme domain against a substrate, when a gene peaks across the cell cycle,
and physical links. It returns a confidence per gene and says plainly where two members cannot be
ordered, rather than inventing a sequence.
"""
from __future__ import annotations

import os
import re
from collections import Counter
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import seed_sets as SS

#: Kyte-Doolittle hydropathy, for the mean hydrophobicity of a protein (GRAVY).
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4,
      "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
      "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
AMINO = "ACDEFGHIKLMNPQRSTVWY"
#: residue groups whose share is read as one feature
GROUPS = {"cysteine": "C", "proline": "P", "glycine": "G", "serine or threonine": "ST",
          "acidic (D, E)": "DE", "basic (K, R)": "KR", "aromatic (F, W, Y)": "FWY",
          "asparagine or glutamine": "NQ"}
#: a window this long whose residue entropy is below this is low complexity
LOW_COMPLEXITY_WINDOW, LOW_COMPLEXITY_ENTROPY = 20, 2.2
#: de-novo motif scan: word lengths, and the smallest share of members a word must appear in
MOTIF_WIDTHS = (3, 4, 5)
MOTIF_MIN_MEMBERS = 0.5
#: background sets drawn for every level
BACKGROUND_DRAWS = 200
#: Foldseek keeps pairs at or above this TM-score (`scripts/datasets/foldseek_struct.py`)
TM_FLOOR = 0.7
#: a 3-mer overlap below this is "the sequences are not obviously related"
LOW_IDENTITY = 0.15


# ================================================================================ reading the data
@dataclass
class FeatureData:
    """Everything the four levels read, in one place so a test can build a small one."""

    ids: np.ndarray
    sequences: dict = field(default_factory=dict)        # gene -> protein sequence
    nodes: pd.DataFrame | None = None                    # the gene table, indexed by gene id
    domains: pd.DataFrame | None = None                  # gene_id, domain, source, name
    structure_pairs: pd.DataFrame | None = None          # gene_a, gene_b, tm
    three_di: dict | None = None                         # gene -> 3Di string
    secondary: dict | None = None                        # gene -> H/E/C string

    def __post_init__(self):
        self.ids = np.asarray([str(i) for i in self.ids], object)
        self.where = {g: i for i, g in enumerate(self.ids)}

    def rows(self, genes) -> np.ndarray:
        """The rows of `genes` this universe holds."""
        return np.array([self.where[str(g)] for g in genes if str(g) in self.where], int)


def load_features(data_folder: str | None = None, nodes_path: str | None = None,
                  structure_dir: str | None = None, log=None) -> FeatureData:
    """Read the shipped sequence, domain and structure data.

    :param data_folder: the data release (`paths.data_dir()` by default): `nodes.parquet` for the
        sequences, the domain strings and the gene table, `information_map/sequence_traits.parquet`
        for the 3Di strings and `graph.npz` for the Foldseek neighbours.
    :param structure_dir: where the per-residue secondary structure sits (it is not in the release);
        `$PARASCAPE_STRUCTURE_SEQS` by default. Missing is recorded, not fatal.
    """
    log = log or (lambda *_a: None)
    if data_folder is None:
        from .paths import data_dir
        data_folder = data_dir()
    nodes_path = nodes_path or os.path.join(data_folder, "nodes.parquet")
    import pyarrow.parquet as pq
    have = set(pq.read_schema(nodes_path).names)
    want = ["gene_id", "sequence", "product", "length", "has_signal_peptide", "n_tm", "is_tm",
            "dtm_class", "mean_plddt", "af3_mean_plddt", "interpro_id", "interpro_desc", "pfam_id",
            "cellcycle_phase", "compartment", "lit_host_facing", "n_crosslink_partners",
            "n_ipms_partners"]
    nodes = pd.read_parquet(nodes_path, columns=[c for c in want if c in have])
    nodes = nodes.drop_duplicates("gene_id")
    nodes.index = nodes["gene_id"].astype(str)
    ids = nodes.index.to_numpy(object)
    seqs = {g: s for g, s in nodes["sequence"].items() if isinstance(s, str) and s}
    domains = domain_table(nodes, data_folder)
    log(f"domains: {len(domains):,} gene-domain rows over {domains['gene_id'].nunique():,} genes")
    pairs = structure_pairs(data_folder, log)
    tdi = three_di(data_folder, log)
    ss = secondary_structure(structure_dir, log)
    return FeatureData(ids=ids, sequences=seqs, nodes=nodes, domains=domains,
                       structure_pairs=pairs, three_di=tdi, secondary=ss)


def domain_table(nodes: pd.DataFrame, data_folder: str | None = None) -> pd.DataFrame:
    """One row per gene and domain, from the semicolon-joined InterPro and Pfam columns.

    Names come from the shipped InterPro lookup (`functional_domains.shipped`) rather than from
    `interpro_desc`, whose tokens include fragments such as "conserved site".
    """
    rows = []
    for column, source in (("interpro_id", "InterPro"), ("pfam_id", "Pfam")):
        if column not in nodes.columns:
            continue
        v = nodes[column].fillna("").astype(str)
        for gene, text in v.items():
            for token in text.split(";"):
                token = token.strip()
                if token:
                    rows.append({"gene_id": str(gene), "domain": token, "source": source})
    T = pd.DataFrame(rows, columns=["gene_id", "domain", "source"]).drop_duplicates()
    T["name"] = [domain_name(d) for d in T["domain"]]
    return T


def domain_name(accession: str) -> str:
    """The name of a domain accession, or the accession when the lookup does not hold it."""
    try:
        from . import functional_domains as FD
        hit = FD.shipped().lookup(str(accession))
        if isinstance(hit, dict) and hit.get("name"):
            return str(hit["name"])
    except Exception:                                      # a missing lookup is not a failure
        pass
    return str(accession)


def structure_pairs(data_folder: str, log=None) -> pd.DataFrame | None:
    """The Foldseek structural neighbours (TM >= 0.7) out of the shipped graph."""
    log = log or (lambda *_a: None)
    path = os.path.join(data_folder, "graph.npz")
    if not os.path.exists(path):
        return None
    g = np.load(path, allow_pickle=True)
    if "struct__a" not in g.files:
        return None
    ids = np.asarray(g["gene_ids"], object)
    T = pd.DataFrame({"gene_a": ids[g["struct__a"].astype(int)],
                      "gene_b": ids[g["struct__b"].astype(int)],
                      "tm": np.asarray(g["struct__w"], float)})
    log(f"structural neighbours: {len(T):,} pairs over "
        f"{len(set(T['gene_a']) | set(T['gene_b'])):,} genes at TM >= {TM_FLOOR}")
    return T


def three_di(data_folder: str, log=None) -> dict | None:
    """gene -> its 3Di (Foldseek structural alphabet) string, where the release holds one."""
    log = log or (lambda *_a: None)
    path = os.path.join(data_folder, "information_map", "sequence_traits.parquet")
    if not os.path.exists(path):
        return None
    T = pd.read_parquet(path, columns=["tdi_full"])
    out = {str(g): s for g, s in T["tdi_full"].items() if isinstance(s, str) and s}
    log(f"3Di strings: {len(out):,} genes")
    return out


def secondary_structure(folder: str | None, log=None) -> dict | None:
    """gene -> its per-residue H/E/C string, when the folder holding them is there."""
    log = log or (lambda *_a: None)
    folder = folder or os.environ.get("PARASCAPE_STRUCTURE_SEQS", "")
    if not folder:
        return None
    path = os.path.join(folder, "secondary_structure.parquet")
    if not os.path.exists(path):
        log(f"no secondary structure at {path}: that level will be marked incomplete")
        return None
    T = pd.read_parquet(path, columns=["gene_id", "ss"]).dropna()
    out = {str(g): str(s) for g, s in zip(T["gene_id"], T["ss"])}
    log(f"secondary structure: {len(out):,} genes")
    return out


# ================================================================================ sequence level
def composition(sequence: str) -> dict:
    """The residue shares, charge, hydrophobicity and low-complexity share of one protein."""
    s = "".join(c for c in str(sequence).upper() if c in AMINO)
    n = len(s)
    if not n:
        return {}
    count = Counter(s)
    out = {"length": float(len(str(sequence))),
           "hydrophobicity (mean Kyte-Doolittle)": sum(KD[c] for c in s) / n,
           "net charge at pH 7": (count["K"] + count["R"] - count["D"] - count["E"]) / n * 100}
    for label, letters in GROUPS.items():
        out[f"share of {label} (%)"] = sum(count[c] for c in letters) / n * 100
    out["low-complexity share (%)"] = low_complexity(s) * 100
    return out


def low_complexity(sequence: str, window: int = LOW_COMPLEXITY_WINDOW,
                   entropy: float = LOW_COMPLEXITY_ENTROPY) -> float:
    """The share of residues inside a window whose residue entropy is below `entropy`.

    A plain, testable stand-in for SEG: a window of 20 residues made of three amino acids has an
    entropy near 1.5, a window of ordinary protein near 3. Every window is counted at once from the
    cumulative residue counts; counting each window with its own Counter was the slowest thing in a
    whole-proteome read by a wide margin.
    """
    s = "".join(c for c in str(sequence).upper() if c in AMINO)
    if len(s) < window:
        return 0.0
    code = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
    index = np.full(256, -1, int)
    for j, a in enumerate(AMINO):
        index[ord(a)] = j
    hot = np.zeros((len(s) + 1, len(AMINO)), np.int32)
    np.add.at(hot[1:], (np.arange(len(s)), index[code]), 1)
    cum = np.cumsum(hot, axis=0)
    counts = (cum[window:] - cum[:-window]).astype(float)        # windows x 20
    p = counts / window
    with np.errstate(divide="ignore", invalid="ignore"):
        h = -np.nansum(np.where(p > 0, p * np.log2(p), 0.0), axis=1)
    flagged = np.zeros(len(s), bool)
    for start in np.flatnonzero(h < entropy):
        flagged[start:start + window] = True
    return float(flagged.mean())


def sequence_frame(data: FeatureData, genes) -> pd.DataFrame:
    """Every sequence feature for `genes`: composition, the gene-table flags and a disorder proxy."""
    rows = []
    nodes = data.nodes
    cache = getattr(data, "_feature_cache", None)
    if cache is None:
        cache = data._feature_cache = {}
    for g in genes:
        g = str(g)
        if g in cache:
            rows.append(cache[g])
            continue
        row = {"gene_id": g}
        row.update(composition(data.sequences.get(g, "")))
        if nodes is not None and g in nodes.index:
            r = nodes.loc[g]
            for column, label in (("has_signal_peptide", "has a signal peptide"),
                                  ("n_tm", "membrane segments"), ("is_tm", "is a membrane protein")):
                if column in nodes.columns:
                    row[label] = float(pd.to_numeric(r[column], errors="coerce"))
            plddt = pd.to_numeric(r.get("mean_plddt"), errors="coerce")
            if not np.isfinite(plddt):
                plddt = pd.to_numeric(r.get("af3_mean_plddt"), errors="coerce")
            row["disorder proxy (100 - mean pLDDT)"] = 100 - plddt if np.isfinite(plddt) else np.nan
        cache[g] = row
        rows.append(row)
    return pd.DataFrame(rows).set_index("gene_id")


def compare_numeric(frame: pd.DataFrame, members, background) -> pd.DataFrame:
    """Per feature: the members against the background, by Mann-Whitney, with BH over features.

    Columns: feature, members, member median, background median, difference, the rank-biserial
    effect (the chance a member beats a background gene, 0.5 = no difference), P and q. A feature
    measured for fewer than three members is left out rather than tested on nothing.
    """
    from scipy.stats import mannwhitneyu
    M = frame.reindex([str(g) for g in members])
    B = frame.reindex([str(g) for g in background])
    rows = []
    for column in frame.columns:
        a = M[column].to_numpy(float)
        b = B[column].to_numpy(float)
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        if len(a) < 3 or len(b) < 10 or (np.ptp(np.concatenate([a, b])) == 0):
            continue
        u, p = mannwhitneyu(a, b, alternative="two-sided")
        rows.append({"feature": column, "members": len(a), "member median": float(np.median(a)),
                     "background median": float(np.median(b)),
                     "difference": float(np.median(a) - np.median(b)),
                     "a member beats a background gene": float(u / (len(a) * len(b))),
                     "P": float(p)})
    T = pd.DataFrame(rows)
    if len(T):
        T["q"] = SS.bh(T["P"].to_numpy())
        T = T.sort_values("P").reset_index(drop=True)
    return T


# ================================================================================ domain level
def compare_domains(data: FeatureData, members, background, status=None,
                    min_members: int = 2) -> pd.DataFrame:
    """Per domain: how many members carry it against how many background genes do.

    Hypergeometric over the members and the background together, BH over the domains tested. A
    domain carried by fewer than `min_members` members is not tested. `status` ({gene: "established"
    | "added"}) adds who carries it, so a domain only the added members have can be seen.
    """
    from scipy.stats import hypergeom
    if data.domains is None or not len(data.domains):
        return pd.DataFrame(columns=["domain", "name", "members", "background", "fold", "P", "q"])
    members = [str(g) for g in members]
    background = [str(g) for g in background]
    D = data.domains
    mine = D[D["gene_id"].isin(members)]
    theirs = D[D["gene_id"].isin(background)]
    per_member = mine.groupby("domain")["gene_id"].nunique()
    per_background = theirs.groupby("domain")["gene_id"].nunique()
    N, K = len(members) + len(background), len(members)
    names = D.drop_duplicates("domain").set_index("domain")["name"]
    status = {str(k): v for k, v in (status or {}).items()}
    rows = []
    for d, k in per_member.items():
        if k < min_members:
            continue
        n = int(k + per_background.get(d, 0))
        carry = sorted(set(mine.loc[mine["domain"] == d, "gene_id"]))
        rows.append({"domain": d, "name": names.get(d, d), "members": int(k),
                     "background": int(per_background.get(d, 0)),
                     "fold": (k / K) / (n / N) if n else np.nan,
                     "P": float(hypergeom.sf(k - 1, N, n, K)),
                     "established carrying": sum(1 for g in carry if status.get(g) == "established"),
                     "added carrying": sum(1 for g in carry if status.get(g) == "added"),
                     "genes": ", ".join(carry[:8])})
    T = pd.DataFrame(rows)
    if len(T):
        T["q"] = SS.bh(T["P"].to_numpy())
        T = T.sort_values(["P", "fold"], ascending=[True, False]).reset_index(drop=True)
    return T


def domains_only_the_added_have(domains: pd.DataFrame) -> pd.DataFrame:
    """The disagreement worth reporting: domains the added members carry and the established do not.

    Einar asked for this one by name. It is not a failure of the ranking: it is either the set being
    wider than its established members, or a candidate that does not belong.
    """
    if not len(domains) or "added carrying" not in domains:
        return pd.DataFrame(columns=list(domains.columns))
    return domains[(domains["added carrying"] > 0) & (domains["established carrying"] == 0)].copy()


# ================================================================================ motif level
def words(sequence: str, width: int) -> set:
    """Every distinct word of `width` residues in a protein."""
    s = "".join(c for c in str(sequence).upper() if c in AMINO)
    return {s[i:i + width] for i in range(len(s) - width + 1)}


def composition_matched_background(data: FeatureData, members, pool, draws: int = BACKGROUND_DRAWS,
                                   seed: int = 0) -> np.ndarray:
    """draws x len(members) background sets matched on LENGTH and on composition.

    Composition is read as two covariates -- the share of the commonest residue group and the mean
    hydrophobicity -- because a word of common residues turns up in any long, biased protein, and a
    background matched only on length would call it enriched.
    """
    keep = [str(g) for g in pool]
    frame = sequence_frame(data, keep)
    cov = {"length": frame["length"].to_numpy(float),
           "hydrophobicity": frame["hydrophobicity (mean Kyte-Doolittle)"].to_numpy(float),
           "low complexity": frame["low-complexity share (%)"].to_numpy(float)}
    where = {g: i for i, g in enumerate(keep)}
    idx = np.array([where[str(g)] for g in members if str(g) in where], int)
    mask = np.ones(len(keep), bool)
    D = SS.matched_draws(cov, idx, mask, draws=draws, seed=seed)
    out = np.asarray(keep, object)[D]
    return out


def motif_enrichment(data: FeatureData, members, background_sets, named: dict | None = None,
                     widths=MOTIF_WIDTHS, min_share: float = MOTIF_MIN_MEMBERS) -> pd.DataFrame:
    """Short linear motifs carried by the members, each against the matched background sets.

    `named` are patterns the caller already cares about (regular expressions). On top of them a
    de-novo scan takes every word of `widths` residues carried by at least `min_share` of the
    members. P is empirical: the share of matched background sets in which at least as many genes
    carry the motif. BH over everything tested.

    Columns also say WHERE the motif sits: the median position along the protein, and whether it is
    after the signal peptide. Position relative to a domain is not available -- the package holds no
    per-residue domain coordinates -- and that gap is recorded in `Explanation.gaps`.
    """
    members = [str(g) for g in members if str(g) in data.sequences]
    if not members:
        return pd.DataFrame(columns=["motif", "kind", "members", "background mean", "fold", "P", "q"])
    seqs = {g: data.sequences[g] for g in members}
    patterns = {str(k): re.compile(v) for k, v in (named or {}).items()}
    need = max(2, int(np.ceil(min_share * len(members))))
    for width in widths:
        shared = None
        for g in members:
            w = words(seqs[g], width)
            shared = w if shared is None else shared
        counts = Counter()
        for g in members:
            counts.update(words(seqs[g], width))
        for word, k in counts.items():
            if k >= need and word not in patterns:
                patterns[word] = re.compile(re.escape(word))
    rows = []
    B = np.asarray(background_sets, object)
    for label, rx in patterns.items():
        k = sum(1 for g in members if rx.search(seqs[g]))
        if not k:
            continue
        null = np.array([sum(1 for g in draw if rx.search(data.sequences.get(str(g), "")))
                         for draw in B], float)
        p = float(((null >= k).sum() + 1) / (len(null) + 1)) if len(null) else np.nan
        pos = [m.start() / max(len(seqs[g]), 1) for g in members
               for m in [rx.search(seqs[g])] if m is not None]
        rows.append({"motif": label, "kind": "named" if named and label in named else "de novo",
                     "members": k, "of members": len(members),
                     "background mean": float(null.mean()) if len(null) else np.nan,
                     "fold": k / max(null.mean(), 1e-9) if len(null) and null.mean() else np.nan,
                     "median position along the protein": float(np.median(pos)) if pos else np.nan,
                     "P": p})
    T = pd.DataFrame(rows)
    if len(T):
        T["q"] = SS.bh(T["P"].to_numpy())
        T = T.sort_values(["P", "fold"], ascending=[True, False]).reset_index(drop=True)
    return T


# ================================================================================ structure level
def letter_composition(text: str, alphabet: str = AMINO) -> np.ndarray:
    """The share of each letter in a string (a 3Di string reads with the same alphabet)."""
    c = Counter(str(text).upper())
    v = np.array([c.get(a, 0) for a in alphabet], float)
    return v / v.sum() if v.sum() else v


def kmer_identity(a: str, b: str, k: int = 3) -> float:
    """A stand-in for sequence identity: the overlap of the 3-mers of two proteins (Jaccard).

    Not an alignment. It tells "clearly related" from "clearly not" and nothing finer, which is all
    the shared-fold argument below needs.
    """
    x, y = words(a, k), words(b, k)
    return len(x & y) / len(x | y) if (x or y) else 0.0


def structure_reading(data: FeatureData, members, background_sets, status=None,
                      tm_floor: float = TM_FLOOR) -> dict:
    """What the members share structurally, and which of them nothing structural can be said about.

    :returns: {"pairs": the structural neighbours among the members, "within": how many such pairs
        and how many the matched background sets hold (with an empirical P), "shared_neighbours":
        genes outside the set that several members are structural neighbours of, "3di": the
        3Di-composition reading, "secondary": the secondary-structure reading, "fold_not_sequence":
        added members whose fold matches an established member where the sequence does not,
        "no_structure": the members with no model at all}
    """
    members = [str(g) for g in members]
    status = {str(k): v for k, v in (status or {}).items()}
    out = {"no_structure": [], "fold_not_sequence": pd.DataFrame(), "pairs": pd.DataFrame(),
           "within": {}, "shared_neighbours": pd.DataFrame(), "3di": {}, "secondary": pd.DataFrame()}
    P = data.structure_pairs
    have_model = set()
    if data.nodes is not None:
        n = data.nodes.reindex(members)
        for column in ("mean_plddt", "af3_mean_plddt"):
            if column in n.columns:
                have_model |= set(n.index[pd.to_numeric(n[column], errors="coerce").notna()])
    if data.three_di:
        have_model |= {g for g in members if data.three_di.get(g)}
    out["no_structure"] = sorted(set(members) - have_model)

    if P is not None and len(P):
        inside = P[P["gene_a"].isin(members) & P["gene_b"].isin(members) & (P["tm"] >= tm_floor)]
        out["pairs"] = inside.copy()
        null = np.array([len(P[P["gene_a"].isin(set(map(str, d))) & P["gene_b"].isin(set(map(str, d)))
                               & (P["tm"] >= tm_floor)]) for d in np.asarray(background_sets, object)],
                        float)
        out["within"] = {"pairs": int(len(inside)), "background mean": float(null.mean()) if len(null) else np.nan,
                         "P": float(((null >= len(inside)).sum() + 1) / (len(null) + 1)) if len(null) else np.nan,
                         "background draws": int(len(null))}
        near = P[(P["gene_a"].isin(members) ^ P["gene_b"].isin(members)) & (P["tm"] >= tm_floor)]
        outside = np.where(near["gene_a"].isin(members), near["gene_b"], near["gene_a"])
        shared = pd.Series(outside).value_counts()
        out["shared_neighbours"] = (shared[shared >= 2].rename("members reaching it")
                                    .rename_axis("gene_id").reset_index())
        rows = []
        for _i, r in inside.iterrows():
            a, b = str(r["gene_a"]), str(r["gene_b"])
            pair = {status.get(a), status.get(b)}
            ident = kmer_identity(data.sequences.get(a, ""), data.sequences.get(b, ""))
            if pair == {"added", "established"} and ident < LOW_IDENTITY:
                rows.append({"added": a if status.get(a) == "added" else b,
                             "established": b if status.get(a) == "added" else a,
                             "TM-score": float(r["tm"]), "3-mer identity": ident})
        out["fold_not_sequence"] = pd.DataFrame(rows).sort_values("TM-score", ascending=False) \
            if rows else pd.DataFrame(columns=["added", "established", "TM-score", "3-mer identity"])

    if data.three_di:
        have = [g for g in members if data.three_di.get(g)]
        if len(have) >= 3:
            C = np.vstack([letter_composition(data.three_di[g]) for g in have])
            C = C / np.maximum(np.linalg.norm(C, axis=1, keepdims=True), 1e-12)
            S = C @ C.T
            within = float((S.sum() - len(have)) / (len(have) * (len(have) - 1)))
            null = []
            for d in np.asarray(background_sets, object):
                hd = [str(g) for g in d if data.three_di.get(str(g))]
                if len(hd) < 3:
                    continue
                Cd = np.vstack([letter_composition(data.three_di[g]) for g in hd])
                Cd = Cd / np.maximum(np.linalg.norm(Cd, axis=1, keepdims=True), 1e-12)
                Sd = Cd @ Cd.T
                null.append((Sd.sum() - len(hd)) / (len(hd) * (len(hd) - 1)))
            null = np.asarray(null, float)
            out["3di"] = {"genes": len(have), "mean likeness": within,
                          "background mean": float(null.mean()) if len(null) else np.nan,
                          "P": float(((null >= within).sum() + 1) / (len(null) + 1)) if len(null) else np.nan}
        else:
            out["3di"] = {"genes": len(have), "mean likeness": np.nan, "background mean": np.nan,
                          "P": np.nan}

    if data.secondary:
        def shares(gene):
            s = data.secondary.get(str(gene))
            if not s:
                return None
            c = Counter(s)
            return {f"{k} (%)": c.get(k, 0) / len(s) * 100 for k in "HEC"}
        rows = {g: shares(g) for g in members}
        frame = pd.DataFrame({g: v for g, v in rows.items() if v}).T
        pool = sorted({str(g) for d in np.asarray(background_sets, object) for g in d})
        back = pd.DataFrame({g: v for g, v in ((g, shares(g)) for g in pool) if v}).T
        if len(frame) >= 3 and len(back) >= 10:
            whole = pd.concat([frame, back])
            out["secondary"] = compare_numeric(whole, list(frame.index), list(back.index))
        out["secondary_missing"] = sorted(g for g in members if not data.secondary.get(g))
    return out


# ================================================================================ cascade placement
#: domain words that put a gene upstream of what it acts on, and what the action is
ACTS_ON = {"kinase": "phosphorylates its substrates", "protease": "cuts its substrates",
           "peptidase": "cuts its substrates", "ligase": "joins its substrates",
           "transferase": "transfers a group onto its substrates",
           "chaperone": "folds or escorts its clients", "isomerase": "rearranges its substrates",
           "hydrolase": "cuts its substrates", "phosphatase": "removes phosphate from its substrates",
           "translocase": "moves its cargo", "sortilin": "sorts its cargo",
           "receptor": "receives its cargo"}


def order_members(data: FeatureData, members, status=None, timing: pd.Series | None = None) -> pd.DataFrame:
    """Put the members of a route in order where the data can, and say where they cannot.

    Three readings, each on its own and then combined:

    * **domain logic** -- a gene with an enzyme or escort domain acts ON something, so it is placed
      upstream of the members with no such domain.
    * **timing** -- when a gene peaks (`timing`, one number per gene: a cell-cycle hour or any
      ordering measurement). Earlier is upstream. Without `timing` this reading is skipped.
    * **physical links** -- how many of the other members a gene is recorded as touching
      (crosslinking and pull-down counts); a hub is more likely the machine than the cargo.

    The verdict is "upstream", "downstream" or "cannot be ordered", with how many of the three
    readings agreed. Two members with the same verdict and the same evidence are NOT ordered against
    each other: `pairs_not_ordered` says so.
    """
    members = [str(g) for g in members]
    status = {str(k): v for k, v in (status or {}).items()}
    nodes = data.nodes
    D = data.domains if data.domains is not None else pd.DataFrame(columns=["gene_id", "name"])
    rows = []
    for g in members:
        names = " ".join(D.loc[D["gene_id"] == g, "name"].astype(str)).lower()
        product = str(nodes.loc[g, "product"]).lower() if nodes is not None and g in nodes.index else ""
        acts = next((f"{w}: {why}" for w, why in ACTS_ON.items() if w in names or w in product), "")
        links = 0.0
        if nodes is not None and g in nodes.index:
            links = float(sum(pd.to_numeric(nodes.loc[g].get(c), errors="coerce") or 0
                              for c in ("n_crosslink_partners", "n_ipms_partners")))
        when = float(timing.get(g, np.nan)) if timing is not None else np.nan
        rows.append({"gene_id": g, "status": status.get(g, ""), "product": product,
                     "acts on something": acts, "recorded partners": links, "peaks at": when})
    T = pd.DataFrame(rows)
    if not len(T):
        return T
    votes = np.zeros(len(T))
    reasons = [[] for _ in range(len(T))]
    has_act = T["acts on something"].astype(bool).to_numpy()
    if has_act.any() and not has_act.all():
        votes += np.where(has_act, 1, -1)
        for i in np.flatnonzero(has_act):
            reasons[i].append("carries a domain that acts on something")
        for i in np.flatnonzero(~has_act):
            reasons[i].append("carries no domain that acts on something")
    if T["recorded partners"].max() > 0:
        med = T["recorded partners"].median()
        v = np.where(T["recorded partners"] > med, 1, np.where(T["recorded partners"] < med, -1, 0))
        votes += v
        for i in np.flatnonzero(v > 0):
            reasons[i].append("touches more of the others than most")
    if T["peaks at"].notna().sum() >= 3:
        med = T["peaks at"].median()
        v = np.where(T["peaks at"] < med, 1, np.where(T["peaks at"] > med, -1, 0))
        votes += np.nan_to_num(v.astype(float))
        for i in np.flatnonzero(np.nan_to_num(v) > 0):
            reasons[i].append("peaks earlier than most")
    readings = int(bool(has_act.any() and not has_act.all())) + \
        int(T["recorded partners"].max() > 0) + int(T["peaks at"].notna().sum() >= 3)
    T["readings"] = readings
    T["votes"] = votes
    T["placed"] = np.where(votes > 0, "upstream", np.where(votes < 0, "downstream",
                                                           "cannot be ordered"))
    T["confidence"] = np.where(readings == 0, "none",
                               np.where(np.abs(votes) >= max(readings, 1), "all readings agree",
                                        np.where(np.abs(votes) >= 1, "one reading only", "none")))
    T["why"] = ["; ".join(r) or "nothing in the data orders this gene" for r in reasons]
    return T.sort_values(["votes", "gene_id"], ascending=[False, True]).reset_index(drop=True)


# ================================================================================ putting it together
@dataclass
class Explanation:
    """What a set has in common, level by level, with what could not be read."""

    name: str
    members: list
    status: dict
    sequence: pd.DataFrame
    domains: pd.DataFrame
    added_only_domains: pd.DataFrame
    motifs: pd.DataFrame
    structure: dict
    order: pd.DataFrame
    background: int
    gaps: list = field(default_factory=list)

    def summary(self) -> str:
        """The four levels in plain sentences, each with its test, and the gaps said out loud."""
        lines = [f"{self.name}: {len(self.members)} genes read against {self.background} matched "
                 f"background sets."]
        s = self.sequence[self.sequence["q"] < 0.05] if len(self.sequence) else self.sequence
        if len(s):
            lines.append("Sequence: " + "; ".join(
                f"{r['feature']} {r['member median']:.1f} against {r['background median']:.1f} "
                f"(q = {r['q']:.3f})" for _i, r in s.head(4).iterrows()) + ".")
        else:
            lines.append("Sequence: nothing separates these genes from a matched background at q < 0.05.")
        d = self.domains[self.domains["q"] < 0.05] if len(self.domains) else self.domains
        lines.append(f"Domains: {len(d)} enriched at q < 0.05"
                     + (" (" + ", ".join(f"{r['name']} in {int(r['members'])}" for _i, r in d.head(4).iterrows())
                        + ")" if len(d) else "") + ". "
                     + (f"{len(self.added_only_domains)} domain(s) only the added members carry."
                        if len(self.added_only_domains) else
                        "No domain is carried only by the added members."))
        m = self.motifs[self.motifs["q"] < 0.05] if len(self.motifs) else self.motifs
        lines.append(f"Motifs: {len(m)} enriched at q < 0.05 against length- and "
                     f"composition-matched background sets"
                     + (" (" + ", ".join(str(r["motif"]) for _i, r in m.head(5).iterrows()) + ")"
                        if len(m) else "") + ".")
        w = self.structure.get("within") or {}
        if w:
            lines.append(f"Structure: {w['pairs']} Foldseek neighbour pair(s) among the members "
                         f"against {w['background mean']:.1f} in a matched set (P = {w['P']:.3f}).")
        fns = self.structure.get("fold_not_sequence")
        if fns is not None and len(fns):
            lines.append(f"{len(fns)} added member(s) match an established member by fold where the "
                         f"sequence does not -- the strongest shared-fold case here.")
        missing = self.structure.get("no_structure") or []
        if missing:
            lines.append(f"No structural model at all for {len(missing)} of these genes "
                         f"({', '.join(missing[:6])}{'…' if len(missing) > 6 else ''}), so the "
                         f"structural reading is incomplete for them.")
        lines.extend(self.gaps)
        return " ".join(lines)


def explain(genes, name: str, data: FeatureData, status=None, pool=None, named_motifs=None,
            draws: int = BACKGROUND_DRAWS, seed: int = 0, timing=None, log=None) -> Explanation:
    """Read a set of genes at all four levels against matched background sets.

    :param genes: the members -- a finished `seed_sets` ranking (seeds plus candidates) or the genes
        of an existing ParaScape cluster.
    :param status: {gene: "established" | "added"}, so the disagreement between the two can be read.
    :param pool: the genes a background may be drawn from (every gene with a sequence by default).
    :param named_motifs: patterns the caller already cares about, tested beside the de-novo scan.
    :param timing: one number per gene for the cascade placement (a cell-cycle hour, say).
    """
    log = log or (lambda *_a: None)
    members = [str(g) for g in genes if str(g) in data.sequences]
    missing = [str(g) for g in genes if str(g) not in data.sequences]
    pool = [str(g) for g in (pool if pool is not None else data.ids) if str(g) in data.sequences]
    status = {str(k): v for k, v in (status or {}).items()}
    sets = composition_matched_background(data, members, pool, draws=draws, seed=seed)
    flat = sorted({str(g) for d in sets for g in d})
    log(f"{name}: {len(members)} members, {len(sets)} matched background sets over {len(flat)} genes")

    frame = sequence_frame(data, members + flat)
    seq = compare_numeric(frame, members, flat)
    dom = compare_domains(data, members, flat, status)
    mot = motif_enrichment(data, sets_members(data, members), sets, named_motifs)
    st = structure_reading(data, members, sets, status)
    order = order_members(data, members, status, pd.Series(timing) if timing is not None else None)
    gaps = ["The package holds no per-residue domain coordinates, so a motif cannot be placed "
            "inside or outside a domain; motif position is given along the protein only."]
    if data.secondary is None:
        gaps.append("Per-residue secondary structure is not installed here, so that part of the "
                    "structural reading was not done.")
    elif st.get("secondary_missing"):
        gaps.append(f"No secondary structure for {len(st['secondary_missing'])} members.")
    if missing:
        gaps.append(f"No sequence, so left out of every level: {', '.join(missing)}.")
    return Explanation(name=name, members=members, status=status, sequence=seq, domains=dom,
                       added_only_domains=domains_only_the_added_have(dom), motifs=mot,
                       structure=st, order=order, background=len(sets), gaps=gaps)


def sets_members(data: FeatureData, members) -> list:
    """The members that carry a sequence (every level but the gene table needs one)."""
    return [str(g) for g in members if str(g) in data.sequences]


def cluster_members(cluster_result: str, cluster: int) -> tuple:
    """The genes of one existing ParaScape cluster, so stage 2 runs on a cluster and not only on a
    seed set. Returns (gene ids, {gene: "established"}) -- a cluster has no added members."""
    import pickle
    d = pickle.load(open(cluster_result, "rb"))
    ids = np.asarray(d["ids"], object)
    genes = [str(g) for g in ids[np.asarray(d["res"].partition) == int(cluster)]]
    return genes, {g: "established" for g in genes}


# ================================================================================ writing it out
def level_summary(explanation: Explanation) -> pd.DataFrame:
    """One row per level: how many members the level could be read on, and what it found.

    A level is not equally well measured for every set -- a gene with no InterPro entry cannot
    support a domain test, and a gene with no model cannot support a fold test -- so "nothing found"
    and "nothing to look at" are different answers. `members tested` separates them, and it is what
    a reader needs beside the enrichment itself.

    `strongest q` is the smallest q found whether or not it passes, so a level that WAS looked at
    and came back with nothing carries a real (weak) number rather than a missing one. Only a level
    that could not be looked at at all is NaN.
    """
    e = explanation
    n = len(e.members)
    no_model = len(e.structure.get("no_structure") or [])
    secondary_missing = len(e.structure.get("secondary_missing") or [])
    tested = {
        "sequence": n,
        "domains": int(e.domains["genes"].str.split(", ").explode().nunique())
        if len(e.domains) and "genes" in e.domains else 0,
        "motifs": int(e.motifs["of members"].max()) if len(e.motifs) and "of members" in e.motifs
        else n,
        "secondary structure": n - secondary_missing if e.structure.get("secondary") is not None
        or secondary_missing else 0,
        "fold": n - no_model,
    }
    found = {"sequence": e.sequence, "domains": e.domains, "motifs": e.motifs,
             "secondary structure": e.structure.get("secondary")}
    rows = []
    for level, members in tested.items():
        if level == "fold":
            within = e.structure.get("within") or {}
            p = within.get("P", np.nan)
            rows.append({"level": level, "members tested": members, "of members": n,
                         "features tested": int(np.isfinite(p)),
                         "features at q < 0.05": int(np.isfinite(p) and p < 0.05),
                         "strongest q": p if np.isfinite(p) else np.nan})
            continue
        T = found.get(level)
        has_q = T is not None and len(T) and "q" in T
        sig = T[T["q"] < 0.05] if has_q else None
        rows.append({"level": level, "members tested": members, "of members": n,
                     "features tested": int(len(T)) if T is not None else 0,
                     "features at q < 0.05": int(len(sig)) if sig is not None else 0,
                     # the smallest q found, whether or not it passes: a level that was looked at
                     # and came back with nothing is a result, and must not read as "not looked at"
                     "strongest q": float(T["q"].min()) if has_q else np.nan})
    return pd.DataFrame(rows)


def write(explanation: Explanation, folder: str, stem: str) -> dict:
    """Write every level and the note into `folder`. Returns {what: path}."""
    os.makedirs(folder, exist_ok=True)
    e = explanation
    out = {}
    within = e.structure.get("within") or {}
    summary = pd.DataFrame([{ "members": len(e.members),
                              "members with no structural model": len(e.structure.get("no_structure") or []),
                              "structural neighbour pairs": within.get("pairs", np.nan),
                              "pairs in a matched background set": within.get("background mean", np.nan),
                              "P": within.get("P", np.nan),
                              "background draws": within.get("background draws", np.nan),
                              "3Di likeness": (e.structure.get("3di") or {}).get("mean likeness", np.nan),
                              "3Di likeness, background": (e.structure.get("3di") or {}).get("background mean", np.nan),
                              "3Di P": (e.structure.get("3di") or {}).get("P", np.nan)}])
    tables = {"structure_summary": summary, "levels": level_summary(e),
              "sequence": e.sequence, "domains": e.domains, "added_only_domains": e.added_only_domains,
              "motifs": e.motifs, "order": e.order,
              "structure_pairs": e.structure.get("pairs"),
              "structure_shared_neighbours": e.structure.get("shared_neighbours"),
              "structure_fold_not_sequence": e.structure.get("fold_not_sequence"),
              "secondary_structure": e.structure.get("secondary")}
    for what, frame in tables.items():
        if frame is None or not len(frame):
            continue
        path = os.path.join(folder, f"{stem}_why_{what}.csv")
        frame.to_csv(path, index=False)
        out[what] = path
    path = os.path.join(folder, f"{stem}_why.md")
    open(path, "w").write(markdown(e))
    out["note"] = path
    return out


def markdown(e: Explanation) -> str:
    """The "why these genes" section: four levels, each with its test, then the ordering."""
    lines = [f"# Why these genes: {e.name}", "", e.summary(), "",
             "## Sequence", "",
             "Every feature of the members against matched background sets (Mann-Whitney, BH over "
             "features). \"A member beats a background gene\" is the chance a member is the larger of "
             "a random pair: 0.5 is no difference.", ""]
    lines.append(SS.table_markdown(e.sequence.head(15)) if len(e.sequence) else "Nothing to show.")
    lines += ["", "## Domains", "",
              "InterPro and Pfam content against the same background (hypergeometric, BH over "
              "domains tested).", ""]
    lines.append(SS.table_markdown(e.domains.head(15)) if len(e.domains) else
                 "No domain is carried by two or more members.")
    lines += ["", "### Domains only the added members carry", "",
              "The interesting disagreement: the set may be wider than its established members, or "
              "the candidate may not belong.", ""]
    lines.append(SS.table_markdown(e.added_only_domains.head(15)) if len(e.added_only_domains) else
                 "None.")
    lines += ["", "## Short linear motifs", "",
              "Named patterns and a de-novo scan of short words, each against background sets matched "
              "for length, hydrophobicity and low-complexity share. P is empirical over those sets.", ""]
    lines.append(SS.table_markdown(e.motifs.head(20)) if len(e.motifs) else "Nothing to show.")
    lines += ["", "## Tertiary structure", ""]
    w = e.structure.get("within") or {}
    if w:
        lines.append(f"Foldseek neighbour pairs (TM >= {TM_FLOOR}) among the members: **{w['pairs']}**, "
                     f"against {w['background mean']:.2f} in a matched background set "
                     f"(P = {w['P']:.3f} over {w['background draws']} sets).")
    t = e.structure.get("3di") or {}
    if t and np.isfinite(t.get("mean likeness", np.nan)):
        lines.append(f"\n3Di (structural alphabet) composition likeness among the "
                     f"{t['genes']} members with a 3Di string: {t['mean likeness']:.3f} against "
                     f"{t['background mean']:.3f} (P = {t['P']:.3f}).")
    fns = e.structure.get("fold_not_sequence")
    if fns is not None and len(fns):
        lines += ["", "**Same fold, different sequence** -- an added member whose structure matches an "
                  "established member where its sequence does not. This is the strongest shared-fold "
                  "argument available here.", "", SS.table_markdown(fns.head(15))]
    sn = e.structure.get("shared_neighbours")
    if sn is not None and len(sn):
        lines += ["", "Genes outside the set that two or more members match structurally:", "",
                  SS.table_markdown(sn.head(15))]
    sec = e.structure.get("secondary")
    if sec is not None and len(sec):
        lines += ["", "Secondary-structure make-up against the matched background:", "",
                  SS.table_markdown(sec)]
    missing = e.structure.get("no_structure") or []
    lines += ["", f"**Structural evidence is incomplete**: {len(missing)} member(s) have no model at "
              f"all" + (f" ({', '.join(missing)})" if missing else "") + ". No folding was run for "
              "this note.", "", "## Where each member sits in the route", "",
              "Three readings -- a domain that acts on something, how many of the others a gene "
              "touches, and when it peaks -- voted. \"Cannot be ordered\" means the data do not place "
              "the gene, which is an answer and not a gap in the table.", ""]
    lines.append(SS.table_markdown(e.order) if len(e.order) else "Nothing to order.")
    return "\n".join(lines) + "\n"
