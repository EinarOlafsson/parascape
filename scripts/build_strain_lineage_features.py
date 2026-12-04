#!/usr/bin/env python3
"""Build the two gene-level tables behind `parascape.strain_divergence` and `parascape.lineage_breadth`.

Einar, 2026-12-03: between-strain sequence variance and lineage specificity should be FEATURES in the
dataset, available to every label and every module, not one-off analyses.

    1. between-strain sequence variance -- how polymorphic a gene is between the three reference
       lineages, at the protein and the codon level, from the sequences themselves;
    2. lineage breadth -- in which lineages an orthologue exists, as an ordered depth and as the raw
       presence profile.

Both are written as tab-separated tables into `parascape/data/`, the way `parascape/data/
toxodb_strain_snps.tsv` already carries the ToxoDB SNP counts, so the shipped application needs no
network and no alignment library. Provenance (the ToxoDB release and the download date) is written
beside them in `toxodb_strain_lineage_provenance.json` and is what the modules report on screen.

## 1. Between-strain sequence variance

The three reference strains are ME49 (type II), GT1 (type I) and VEG (type III). An ME49 gene is
matched to its GT1 and VEG counterpart through ToxoDB's *syntenic* ortholog call -- the same genomic
position, not merely the same orthogroup -- because at this distance synteny is the thing that makes
"the same gene" mean something, and a paralogue of a polymorphic family would otherwise be compared
against the wrong copy. Where several syntenic calls exist, the one with the highest protein identity
is used, and that is recorded.

Per pair of strains the protein sequences are compared position by position when they are the same
length, which they are for most genes, and by a banded global alignment when they are not. The band
is `|length difference| + 32` wide, which is exact for sequences that differ by indels inside that
margin and is the reason this needs no alignment library: between strains of one species the band is
narrow. A pair whose lengths differ by more than a quarter is not compared and is counted.

At the codon level, where the coding sequences have the same number of codons, nonsynonymous and
synonymous differences and sites are counted by Nei-Gojobori (1986), averaging over the substitution
pathways of codons that differ at more than one position. Divergence between these strains is under
one per cent, so no Jukes-Cantor correction is applied; at that level it changes the third decimal.

Everything is normalised for length: differences per 1000 residues, per 1000 coding bases, and the
per-site rates pN and pS, which are themselves length-normalised by construction.

**Which strains had a sequence is recorded** (`strain_n_strains`, `strain_strains`). A gene missing
from GT1 is not a gene identical across three strains, and a reader who cannot tell the two apart
will read absence as conservation.

### Why this is not the SNP table ParaScape already has

`parascape/variation.py` carries ToxoDB's SNP counts over every strain it has high-throughput
sequencing for -- dozens of isolates, called against the ME49 reference, as raw counts. This is a
different measurement: three named lineages, from their own assembled and annotated sequences,
normalised for length, with a per-site nonsynonymous rate and a record of which lineages were
present. They are kept as separate columns, and the SNP columns are left in the `conservation` view
they have always been in, so no figure already drawn changes its inputs.

## 2. Lineage breadth

One orthology layer, the one ParaScape already uses: OrthoMCL OG6. Inside Coccidia the presence of an
orthologue is read from ToxoDB's ortholog table, which is that same OG6 assignment projected onto the
organisms ToxoDB carries. Beyond Coccidia it is read from the OrthoMCL per-organism tables already in
the dataset tree (`orthomcl_plasmodium_falciparum_3D7.csv`, `orthomcl_cryptosporidium_parvum_IowaII.csv`,
`orthomcl_trypanosoma_brucei_TREU927.csv`), joined on the `orthogroup` column of the node table. No
second orthology is computed anywhere.

The lineages, in order, and the depth each one gives:

    0  Toxoplasma gondii only           no orthologue in any other species
    1  Sarcocystidae                    Hammondia, Neospora, Besnoitia, Sarcocystis, Cystoisospora
    2  Coccidia                         Eimeriidae: Eimeria, Cyclospora
    3  Apicomplexa beyond Coccidia      Plasmodium falciparum, Cryptosporidium parvum
    4  Eukaryota beyond Apicomplexa     Trypanosoma brucei

`lineage_depth` is the deepest of these a gene reaches, which is "how far back the gene can be
traced". The presence flags are kept as well, because they answer a different question: a gene with a
Plasmodium orthologue and no coccidian one is not the same animal as one found all the way down, and
a depth alone hides it. There is no alveolate outside Apicomplexa in the layer ParaScape holds, so
the step between Apicomplexa and eukaryotes broadly is not resolved; that is stated rather than
filled with a guess.

Usage:
    build_strain_lineage_features.py --sources DIR [--nodes nodes.parquet] [--out DIR] [--report DIR]
"""
from __future__ import annotations

import argparse
import datetime
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

STRAINS = ("ME49", "GT1", "VEG")
#: the type each reference strain stands for, for the provenance note
STRAIN_TYPES = {"ME49": "II", "GT1": "I", "VEG": "III"}
#: a pair of proteins whose lengths differ by more than this share of the longer is not compared
MAX_LENGTH_GAP = 0.25
#: half-width added to |length difference| for the banded alignment
BAND_MARGIN = 32

DIVERGENCE_TABLE = "toxodb_strain_divergence.tsv"
LINEAGE_TABLE = "toxodb_lineage_breadth.tsv"
PROVENANCE = "toxodb_strain_lineage_provenance.json"

# ------------------------------------------------------------------------------------- lineages
#: genus (the first word of ToxoDB's organism name) -> lineage, for the organisms ToxoDB carries.
#: Toxoplasma itself is excluded: another strain of the same species is not another lineage.
COCCIDIA_GENUS = {
    "Hammondia": "sarcocystidae", "Neospora": "sarcocystidae", "Besnoitia": "sarcocystidae",
    "Sarcocystis": "sarcocystidae", "Cystoisospora": "sarcocystidae",
    "Eimeria": "eimeriidae", "Cyclospora": "eimeriidae",
}
#: the OrthoMCL per-organism tables in the dataset tree that reach beyond Coccidia, and the lineage
#: each one stands for.
OUTSIDE = {
    "orthomcl_plasmodium_falciparum_3D7.csv": ("apicomplexa_other", "Plasmodium falciparum 3D7"),
    "orthomcl_cryptosporidium_parvum_IowaII.csv": ("apicomplexa_other", "Cryptosporidium parvum Iowa II"),
    "orthomcl_trypanosoma_brucei_TREU927.csv": ("eukaryote_outgroup", "Trypanosoma brucei TREU927"),
}
#: the ordered ladder: (presence column, depth, plain name)
LADDER = (("lineage_in_sarcocystidae", 1, "Sarcocystidae"),
          ("lineage_in_eimeriidae", 2, "Coccidia"),
          ("lineage_in_apicomplexa_other", 3, "Apicomplexa beyond Coccidia"),
          ("lineage_in_eukaryote_outgroup", 4, "Eukaryota beyond Apicomplexa"))
DEPTH_NAMES = {0: "Toxoplasma gondii only", 1: "Sarcocystidae", 2: "Coccidia",
               3: "Apicomplexa beyond Coccidia", 4: "Eukaryota beyond Apicomplexa"}


# =========================================================================== sequence comparison
def read_sequences(path: str, column: int = 2) -> dict:
    """{gene id: sequence} from a ToxoDB `attributesTabular` report, longest sequence per gene."""
    out: dict = {}
    with open(path) as fh:
        next(fh, None)
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= column:
                continue
            gene, seq = parts[0].strip(), parts[column].strip().upper()
            if not gene or not seq:
                continue
            if len(seq) > len(out.get(gene, "")):
                out[gene] = seq
    return out


#: a banded alignment wider than this many cells is not attempted, so one enormous protein cannot
#: take the machine's memory with it. Such a pair is reported as not compared.
MAX_BAND_CELLS = 60_000_000
NEG = -(10 ** 9)


def _banded_align(a: str, b: str, margin: int = BAND_MARGIN):
    """(positions in `a`, positions in `b`, alignment columns) of a banded global alignment, or None.

    The two index arrays are the columns where neither sequence has a gap, in order, so they are the
    correspondence the codon counting needs as well as the one the identity needs. `columns` counts
    the gapped columns too, which is what an identity should be divided by.

    Match +1, mismatch -1, gap -2, and only the diagonals within `|len(a) - len(b)| + margin` of the
    main diagonal are scored, which is exact whenever the alignment stays inside that band. Between
    strains of one species it does: the differences are substitutions and short indels.

    Each row is filled with array operations rather than a loop over the band. The diagonal and the
    gap-in-b step read the row above, so they vectorise directly. The gap-in-a step reads the row
    being filled, which looks sequential, but with one gap cost per column it is a running maximum:
    adding ``2k`` to every cell turns ``cur[k] = max(cur[k], cur[k-1] - 2)`` into a prefix maximum,
    which `np.maximum.accumulate` does exactly. Nothing is approximated.
    """
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return None
    w = abs(n - m) + margin
    width = 2 * w + 1
    if (n + 1) * width > MAX_BAND_CELLS:
        return None
    A = np.frombuffer(a.encode(), dtype=np.uint8)
    B = np.frombuffer(b.encode(), dtype=np.uint8)
    offs = np.arange(-w, w + 1)
    twok = 2 * np.arange(width, dtype=np.int64)
    tb = np.zeros((n + 1, width), dtype=np.uint8)          # 0 diag, 1 up (gap in b), 2 left (gap in a)
    prev = np.full(width, NEG, dtype=np.int64)
    row0 = (offs >= 0) & (offs <= m)
    prev[row0] = -2 * offs[row0]
    tb[0, row0 & (offs > 0)] = 2
    for i in range(1, n + 1):
        j = i + offs
        inside = (j >= 0) & (j <= m)
        # diagonal: (i-1, j-1) sits at the same offset in the row above
        jm = np.clip(j - 1, 0, m - 1)
        diag = np.where((j >= 1) & inside & (prev > NEG),
                        prev + np.where(A[i - 1] == B[jm], 1, -1), NEG)
        # gap in b: (i-1, j) sits one offset further along the row above
        up = np.full(width, NEG, dtype=np.int64)
        up[:-1] = np.where(inside[:-1] & (prev[1:] > NEG), prev[1:] - 2, NEG)
        cur = np.where(diag >= up, diag, up)
        move = np.where(diag >= up, 0, 1).astype(np.uint8)
        # gap in a: the running maximum along the row being filled
        f = np.where(cur > NEG, cur + twok, NEG)
        acc = np.maximum.accumulate(f)
        left = acc > f
        cur = np.where(acc > NEG, acc - twok, NEG)
        cur[~inside] = NEG
        move[left & inside] = 2
        tb[i] = move
        prev = cur
    # walk back from (n, m)
    k = int(m - n + w)
    i, j, cols = n, m, 0
    ia, ib = [], []
    while i > 0 or j > 0:
        mv = tb[i, k] if 0 <= k < width else (1 if i > 0 else 2)
        if i > 0 and j > 0 and mv == 0:
            ia.append(i - 1)
            ib.append(j - 1)
            cols += 1
            i, j = i - 1, j - 1
        elif mv == 1 and i > 0:
            cols += 1
            i -= 1
            k += 1
        elif j > 0:
            cols += 1
            j -= 1
            k -= 1
        else:
            break
    return (np.asarray(ia[::-1], dtype=np.int64), np.asarray(ib[::-1], dtype=np.int64), cols)


def align_proteins(a: str, b: str):
    """(positions in `a`, positions in `b`, alignment columns) for two proteins, or None.

    None means the pair was not compared at all: an empty sequence, lengths too different to be the
    same gene (`MAX_LENGTH_GAP`), or an alignment too large to hold in memory. Every caller counts
    those rather than reading them as zero divergence.
    """
    if not a or not b:
        return None
    if abs(len(a) - len(b)) / max(len(a), len(b)) > MAX_LENGTH_GAP:
        return None
    if len(a) == len(b):
        idx = np.arange(len(a), dtype=np.int64)
        return idx, idx, len(a)
    return _banded_align(a, b)


def protein_identity(a: str, b: str, aligned=None):
    """(identity, differing columns, alignment columns) of two proteins, or None."""
    got = aligned if aligned is not None else align_proteins(a, b)
    if got is None or not got[2]:
        return None
    ia, ib, cols = got
    A = np.frombuffer(a.encode(), dtype=np.uint8)
    B = np.frombuffer(b.encode(), dtype=np.uint8)
    same = int((A[ia] == B[ib]).sum())
    return same / cols, cols - same, cols


# ------------------------------------------------------------------ Nei-Gojobori codon counting
BASES = "TCAG"
CODON_TABLE = {}
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
for _i, _c in enumerate(itertools.product(BASES, repeat=3)):
    CODON_TABLE["".join(_c)] = _AA[_i]


def _count_sites(codon: str):
    """(synonymous sites, nonsynonymous sites) of one codon: the NG86 per-position fractions."""
    aa = CODON_TABLE.get(codon)
    if aa is None:
        return None
    s = 0.0
    for p in range(3):
        for b in BASES:
            if b == codon[p]:
                continue
            other = CODON_TABLE.get(codon[:p] + b + codon[p + 1:])
            if other is not None and other == aa:
                s += 1.0 / 3.0
    return s, 3.0 - s


#: the 64 codons' site counts, worked out once. There are 64 of them; recomputing per codon of per
#: gene of per pair was most of the running time.
SITES = {c: _count_sites(c) for c in CODON_TABLE}
#: the pathway-averaged differences of every ordered codon pair, filled on demand (4096 entries).
_DIFFS: dict = {}


def _codon_sites(codon: str):
    return SITES.get(codon)


def _pathway_diffs_uncached(c1: str, c2: str):
    """(synonymous, nonsynonymous) differences between two codons, averaged over NG86 pathways."""
    pos = [p for p in range(3) if c1[p] != c2[p]]
    if not pos:
        return 0.0, 0.0
    paths, syn, non = 0, 0.0, 0.0
    for order in itertools.permutations(pos):
        cur, ok, s, n = c1, True, 0.0, 0.0
        for p in order:
            nxt = cur[:p] + c2[p] + cur[p + 1:]
            a, b = CODON_TABLE.get(cur), CODON_TABLE.get(nxt)
            if a is None or b is None or a == "*" or b == "*":
                ok = False
                break
            if a == b:
                s += 1
            else:
                n += 1
            cur = nxt
        if ok:
            paths += 1
            syn += s
            non += n
    if not paths:
        return None
    return syn / paths, non / paths


def _pathway_diffs(c1: str, c2: str):
    key = c1 + c2
    if key not in _DIFFS:
        _DIFFS[key] = _pathway_diffs_uncached(c1, c2)
    return _DIFFS[key]


def _codon_of(cds: str, protein: str, i: int):
    """Codon `i` of `cds`, or None when the coding sequence does not match the protein.

    ToxoDB serves the coding sequence with its stop codon, so the length is three times the protein
    plus three; a few genes disagree, and for those no codon is read rather than a frame guessed.
    """
    extra = len(cds) - 3 * len(protein)
    if extra not in (0, 3):
        return None
    c = cds[3 * i:3 * i + 3]
    return c if len(c) == 3 else None


def codon_pair(a: str, b: str, ia=None, ib=None, pa: str = "", pb: str = ""):
    """(syn differences, nonsyn differences, syn sites, nonsyn sites, codons compared) or None.

    With `ia` / `ib` the codons are taken at the positions the protein alignment paired, so genes
    whose coding sequences differ in length are counted too; a column the alignment left gapped is
    not counted, because guessing a codon across an indel invents substitutions. Counting follows
    Nei-Gojobori (1986), averaging over the pathways of codons that differ at more than one position.
    """
    if not a or not b:
        return None
    if ia is None:
        if len(a) != len(b) or len(a) % 3:
            return None
        ia = ib = np.arange(len(a) // 3, dtype=np.int64)
        pa = pb = "x" * (len(a) // 3)
    sd = nd = ss = ns = 0.0
    used = 0
    for p, q in zip(ia.tolist(), ib.tolist()):
        c1, c2 = _codon_of(a, pa, p), _codon_of(b, pb, q)
        if c1 is None or c2 is None:
            continue
        s1, s2 = _codon_sites(c1), _codon_sites(c2)
        if s1 is None or s2 is None or CODON_TABLE[c1] == "*" or CODON_TABLE[c2] == "*":
            continue
        d = _pathway_diffs(c1, c2)
        if d is None:
            continue
        ss += (s1[0] + s2[0]) / 2
        ns += (s1[1] + s2[1]) / 2
        sd += d[0]
        nd += d[1]
        used += 1
    if not used:
        return None
    return sd, nd, ss, ns, used


# ======================================================================= the divergence table
def syntenic_map(orthologs_path: str, protein: dict,
                 strains: tuple = ("GT1", "VEG")) -> pd.DataFrame:
    """ME49 gene -> its syntenic counterpart in each `strains` entry, most identical where several.

    `strains` defaults to the two other reference strains, which is what the three-strain
    divergence table needs. The strain-lineage labels ask the same question of every sequenced
    strain genome, so the organisms to keep are a parameter rather than a literal.
    """
    wanted = {f"Toxoplasma gondii {s}": s for s in strains}
    rows = []
    with open(orthologs_path) as fh:
        head = next(fh).rstrip("\n").split("\t")
        i_gene, i_orth = 0, head.index("Ortholog")
        i_org, i_syn = head.index("Organism"), head.index("Syntenic?")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_orth, i_org, i_syn) or p[i_syn].strip() != "yes":
                continue
            org = p[i_org].strip()
            if org in wanted:
                rows.append((p[i_gene].strip(), wanted[org], p[i_orth].strip()))
    d = pd.DataFrame(rows, columns=["gene_id", "strain", "ortholog"])
    # Several syntenic calls for one gene: keep the one whose protein is most like the ME49 protein.
    def pick(group):
        if len(group) == 1:
            return group.iloc[0]["ortholog"]
        me = protein["ME49"].get(group.iloc[0]["gene_id"], "")
        best, score = None, -1.0
        for o in group["ortholog"]:
            r = protein[group.iloc[0]["strain"]].get(o, "")
            cmpd = protein_identity(me, r) if me and r else None
            s = cmpd[0] if cmpd else -1.0
            if s > score:
                best, score = o, s
        return best
    chosen = {}
    for (gene, strain), group in d.groupby(["gene_id", "strain"], sort=False):
        chosen[(gene, strain)] = pick(group)
    out = pd.DataFrame([{"gene_id": g, "strain": s, "ortholog": o} for (g, s), o in chosen.items()])
    counts = d.groupby(["gene_id", "strain"]).size().rename("n_syntenic").reset_index()
    out = out.merge(counts, on=["gene_id", "strain"], how="left")
    return out


def divergence_table(sources: str, genes) -> pd.DataFrame:
    """The between-strain sequence variance of every gene in `genes`, one row per gene."""
    protein = {s: read_sequences(os.path.join(sources, f"{s}_protein_sequence.tsv")) for s in STRAINS}
    cds = {s: read_sequences(os.path.join(sources, f"{s}_cds.tsv")) for s in STRAINS}
    smap = syntenic_map(os.path.join(sources, "me49_orthologs.tsv"), protein)
    by_gene: dict = {}
    for r in smap.itertuples(index=False):
        by_gene.setdefault(r.gene_id, {})[r.strain] = (r.ortholog, r.n_syntenic)

    rows = []
    for gene in genes:
        ids = {"ME49": (gene, 1)}
        ids.update(by_gene.get(gene, {}))
        seqs = {s: protein[s].get(i[0], "") for s, i in ids.items()}
        cseq = {s: cds[s].get(i[0], "") for s, i in ids.items()}
        present = [s for s in STRAINS if seqs.get(s)]
        row = {"gene_id": gene,
               "strain_n_strains": len(present),
               "strain_strains": ",".join(present),
               "strain_ambiguous_synteny": int(any(v[1] > 1 for v in ids.values())),
               "strain_me49_length": len(seqs.get("ME49", "")) or np.nan}
        pairs = [(a, b) for a, b in itertools.combinations(STRAINS, 2) if seqs.get(a) and seqs.get(b)]
        me = seqs.get("ME49", "")
        differ = np.zeros(len(me), dtype=bool)         # ME49 positions that differ in some lineage
        ident, diffs, cols, skipped = [], [], [], 0
        sd = nd = ss = ns = 0.0
        used_pairs, codons = 0, 0
        for a, b in pairs:
            aligned = align_proteins(seqs[a], seqs[b])
            if aligned is None:
                skipped += 1
                continue
            got = protein_identity(seqs[a], seqs[b], aligned)
            ident.append(got[0])
            diffs.append(got[1])
            cols.append(got[2])
            ia, ib, _ = aligned
            if a == "ME49" and len(me):
                A = np.frombuffer(me.encode(), dtype=np.uint8)
                B = np.frombuffer(seqs[b].encode(), dtype=np.uint8)
                gapped = np.ones(len(me), dtype=bool)
                gapped[ia] = False
                differ |= gapped
                differ[ia[A[ia] != B[ib]]] = True
            cod = codon_pair(cseq.get(a, ""), cseq.get(b, ""), ia, ib, seqs[a], seqs[b])
            if cod is None:
                continue
            sd += cod[0]
            nd += cod[1]
            ss += cod[2]
            ns += cod[3]
            codons += cod[4]
            used_pairs += 1
        row["strain_pairs_compared"] = len(ident)
        row["strain_pairs_length_mismatch"] = skipped
        if ident:
            row["strain_aa_identity_mean"] = float(np.mean(ident))
            row["strain_aa_identity_min"] = float(np.min(ident))
            row["strain_aa_diff_per_kaa"] = float(np.mean([d / c for d, c in zip(diffs, cols)]) * 1000)
        # Polymorphic positions: ME49 residues that differ from, or are missing in, another lineage.
        if len(me) and any(a == "ME49" for a, _b in pairs):
            poly = int(differ.sum())
            row["strain_aa_polymorphic_sites"] = poly
            row["strain_aa_polymorphic_per_kaa"] = poly / len(me) * 1000
            row["strain_aa_lineages_vs_me49"] = sum(1 for a, _b in pairs if a == "ME49")
        row["strain_codon_pairs"] = used_pairs
        if used_pairs and ss > 0 and ns > 0:
            row["strain_pn"] = nd / ns
            row["strain_ps"] = sd / ss
            row["strain_nonsyn_diffs"] = nd / used_pairs
            row["strain_syn_diffs"] = sd / used_pairs
            row["strain_nt_diff_per_kb"] = (nd + sd) / (codons * 3) * 1000 if codons else np.nan
            row["strain_pn_ps"] = (nd / ns) / (sd / ss) if sd > 0 else np.nan
        rows.append(row)
    out = pd.DataFrame(rows).set_index("gene_id")
    return out


# ========================================================================== the lineage table
def lineage_table(sources: str, datasets: str, nodes: pd.DataFrame) -> pd.DataFrame:
    """The phyletic profile and the ordered depth of every gene of `nodes`."""
    genes = nodes["gene_id"].astype(str)
    out = pd.DataFrame(index=pd.Index(genes, name="gene_id"))
    # Coccidia, from ToxoDB's ortholog table (the OG6 assignment projected onto organisms).
    seen: dict = {}
    counts: dict = {}
    with open(os.path.join(sources, "me49_orthologs.tsv")) as fh:
        head = next(fh).rstrip("\n").split("\t")
        i_org = head.index("Organism")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= i_org:
                continue
            genus = p[i_org].strip().split(" ", 1)[0]
            lin = COCCIDIA_GENUS.get(genus)
            if lin is None:
                continue
            gene = p[0].strip()
            seen.setdefault(gene, {}).setdefault(lin, set()).add(p[i_org].strip())
            counts.setdefault(gene, set()).add(p[i_org].strip())
    for lin in ("sarcocystidae", "eimeriidae"):
        out[f"lineage_in_{lin}"] = [int(bool(seen.get(g, {}).get(lin))) for g in genes]
        out[f"lineage_n_{lin}_genomes"] = [len(seen.get(g, {}).get(lin, ())) for g in genes]
    out["lineage_n_coccidia_genomes"] = [len(counts.get(g, ())) for g in genes]

    # Beyond Coccidia, through the orthogroup ParaScape already stores.
    og = nodes.set_index(nodes["gene_id"].astype(str))["orthogroup"].astype(str) \
        if "orthogroup" in nodes.columns else pd.Series("", index=genes)
    groups: dict = {}
    for fname, (lin, _org) in OUTSIDE.items():
        path = os.path.join(datasets, fname)
        if not os.path.exists(path):
            raise SystemExit(f"missing OrthoMCL table {path}: the lineage feature needs it")
        d = pd.read_csv(path, low_memory=False, usecols=lambda c: c == "gene_orthomcl_name")
        groups.setdefault(lin, set()).update(d["gene_orthomcl_name"].dropna().astype(str))
    for lin in ("apicomplexa_other", "eukaryote_outgroup"):
        have = groups.get(lin, set())
        out[f"lineage_in_{lin}"] = [int(og.get(g, "") in have) for g in genes]

    depth = np.zeros(len(out), dtype=int)
    for col, d, _name in LADDER:
        depth = np.where(out[col].to_numpy() > 0, np.maximum(depth, d), depth)
    out["lineage_depth"] = depth
    out["lineage_depth_name"] = [DEPTH_NAMES[int(d)] for d in depth]
    out["lineage_n_lineages"] = out[[c for c, _d, _n in LADDER]].sum(axis=1)
    return out


# ============================================================================================ main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sources", required=True, help="where fetch_strain_lineage_sources.sh wrote")
    ap.add_argument("--datasets", default=None, help="the raw dataset tree (OrthoMCL tables)")
    ap.add_argument("--nodes", default=None, help="node table of the release (nodes.parquet)")
    ap.add_argument("--out", default=os.path.join(REPO, "parascape", "data"),
                    help="where the two tables are written")
    ap.add_argument("--report", default=None, help="where the coverage report is written")
    args = ap.parse_args(argv)

    sys.path.insert(0, REPO)
    from parascape import paths
    datasets = args.datasets or paths.dataset_root()
    nodes_path = args.nodes or os.path.join(os.environ.get("PARASCAPE_BENCH_RELEASE", ""), "nodes.parquet")
    nodes = pd.read_parquet(nodes_path, columns=["gene_id", "orthogroup"])
    genes = nodes["gene_id"].astype(str).tolist()
    print(f"{len(genes)} genes from {nodes_path}", flush=True)

    div = divergence_table(args.sources, genes)
    lin = lineage_table(args.sources, datasets, nodes)
    os.makedirs(args.out, exist_ok=True)
    div.to_csv(os.path.join(args.out, DIVERGENCE_TABLE), sep="\t")
    lin.to_csv(os.path.join(args.out, LINEAGE_TABLE), sep="\t")

    service = {}
    sp = os.path.join(args.sources, "toxodb_service.json")
    if os.path.exists(sp):
        try:
            service = json.load(open(sp))
        except Exception:
            service = {}
    prov = {
        "source": "ToxoDB (toxodb.org) WDK service, logged-in session",
        "release": service.get("buildNumber"),
        "release_date": service.get("releaseDate"),
        "retrieved": datetime.date.today().isoformat(),
        "strains": {s: f"type {STRAIN_TYPES[s]}" for s in STRAINS},
        "orthologue_rule": "ToxoDB syntenic ortholog; most identical protein where several",
        "beyond_coccidia": "OrthoMCL OG6 per-organism tables in the dataset tree, joined on `orthogroup`",
        "divergence_genes": int(div["strain_pairs_compared"].gt(0).sum()),
        "three_strain_genes": int(div["strain_n_strains"].eq(3).sum()),
        "codon_genes": int(div["strain_codon_pairs"].gt(0).sum()),
        "unresolved": "no alveolate outside Apicomplexa is in the layer, so the step between "
                      "Apicomplexa and eukaryotes broadly is not resolved",
    }
    json.dump(prov, open(os.path.join(args.out, PROVENANCE), "w"), indent=1, sort_keys=True)
    print(json.dumps(prov, indent=1, sort_keys=True))

    if args.report:
        os.makedirs(args.report, exist_ok=True)
        div.join(lin).to_csv(os.path.join(args.report, "strain_lineage_features.tsv"), sep="\t")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
