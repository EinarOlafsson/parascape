"""Label types for T. gondii and P. falciparum, each with its evidence category and context (ledger item 139).

Einar, 2026-12-12 (Fig 1B review): "we should have more labels and this panel should be divided into one for
toxo and one for plasmodium. Direct should be called experimental. And there should be more categories like
computational". Later the same day: literature is merged into experimental for display (one "experimental"
category whatever the source, large reprocessed datasets and single-gene papers alike), and all 51 proposed
label types are built where ParaScape holds the data.

Every label here is built from data ALREADY in ParaScape -- the node tables (`nodes.parquet`,
`pf_nodes.parquet`), the RIP/MeRIP enrichment table (item 104), the literature gene labels, the host bridges,
the structure-similarity edges of the graphs, the PlasmoGEM labels (item 138) and the OrthoMCL 6.21 groups
file the release build already uses -- so nothing new is measured and no predictor is installed.

## Evidence categories (what a user sees)

- **experimental** -- measured on this organism: a screen, an omics dataset, or a single-gene paper. The
  internal `provenance` keeps where it came from (`dataset`, `papers`, `derived`), so the circularity table
  and the item-134 contexts still know which labels came from papers;
- **orthology** -- measured on another organism (or, for papers, another strain or species) and carried
  over to the orthologue: a claim about the orthologue;
- **computational** -- predicted from sequence or structure (signal peptide, InterPro family, AlphaFold
  fold, OrthoMCL lineage). A computational label is NEVER ground truth for the feature it was computed
  from: :data:`CIRCULARITY` lists, per computational label, the feature columns a benchmark must leave out;
- **several** (figures only) -- a gene labelled for that type by more than one category.

## Thresholds

Where a label cuts a continuous measurement, the cut is stated in `rule` with its source. Two conventions
recur and are named here once: a **2-fold** cut (|log2| >= 1) for enrichment and fold changes, and the
authors' own significance call (FDR / q < 0.05) where the dataset ships one. Cuts made here rather than in
the paper are marked `provenance = "derived"`.

## Context (item 134)

Every label records species, strain and stage of the measurement. "not recorded" means the dataset does not
say, never a guess.
"""
from __future__ import annotations

import gzip
import os
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_DIR = os.path.join(DATA, "label_types")
ORTHOMCL_DIR = "/media/carruthers/mnt2/parascape/labels/raw"

EXPERIMENTAL, ORTHOLOGY, COMPUTATIONAL, SEVERAL, UNLABELLED = (
    "experimental", "orthology", "computational", "several", "unlabelled")
CATEGORIES = (EXPERIMENTAL, ORTHOLOGY, COMPUTATIONAL)
#: Old names of the categories, kept so older tables and scripts still resolve.
CATEGORY_ALIASES = {"direct": EXPERIMENTAL, "observed": EXPERIMENTAL, "literature": EXPERIMENTAL,
                    "read from papers": EXPERIMENTAL, "copied by orthology": ORTHOLOGY,
                    "read from papers, another species": ORTHOLOGY}
TG, PF = "Tg", "Pf"
SPECIES = {TG: "T. gondii", PF: "P. falciparum"}


def category(evidence: str) -> str:
    """The user-facing category of any evidence name, old or new."""
    return CATEGORY_ALIASES.get(evidence, evidence)


@dataclass
class Built:
    """One label: its type, name, category, provenance, context, rule and the values per gene."""
    type: str
    name: str
    evidence: str                  # experimental / orthology / computational
    provenance: str                # dataset / papers / derived / prediction / annotation
    sources: tuple
    rule: str
    values: pd.Series              # index gene_id; NaN = unlabelled
    species: str
    strain: str = "not recorded"
    stage: str = "not recorded"
    kind: str = "categorical"
    computed_from: tuple = field(default_factory=tuple)   # feature columns a benchmark must leave out

    def known(self) -> pd.Series:
        return self.values.notna()


# ----------------------------------------------------------------------------------------------- loading
def nodes(space: str) -> pd.DataFrame:
    """The node table of one organism, indexed by gene id. Pf keeps protein-coding genes only (5,318):
    ncRNA genes and pseudogenes cannot carry most of these labels, and the universe must not change with the
    label (see the memory rule on gene universes)."""
    if space == TG:
        n = pd.read_parquet(os.path.join(DATA, "nodes.parquet"))
    else:
        n = pd.read_parquet(os.path.join(DATA, "pf_nodes.parquet"))
        n = n[n["gene_type"].eq("protein coding gene")]
    return n.set_index("gene_id")


def _num(n: pd.DataFrame, col: str) -> pd.Series:
    return pd.to_numeric(n[col], errors="coerce") if col in n else pd.Series(np.nan, index=n.index)


def _cls(index, pairs) -> pd.Series:
    """A class per gene from ordered (mask, class) pairs; the first matching pair wins, the rest stay NaN."""
    out = pd.Series(np.nan, index=index, dtype=object)
    for mask, name in pairs:
        m = pd.Series(mask, index=index).fillna(False).astype(bool) & out.isna()
        out[m] = name
    return out


def _combine(index, flags: dict, several: str = "more than one") -> pd.Series:
    """Genes flagged by one key get that key; by several keys, `several`."""
    f = pd.DataFrame({k: pd.Series(v, index=index).fillna(False).astype(bool) for k, v in flags.items()})
    n = f.sum(axis=1)
    out = pd.Series(np.nan, index=index, dtype=object)
    one = n == 1
    out[one] = f[one].idxmax(axis=1)
    out[n > 1] = several
    return out


def _fold_vs_median(v: pd.Series, hi: str, lo: str, mid: str) -> pd.Series:
    """2-fold rule around the genome median of a log2 column."""
    d = v - v.median()
    return _cls(v.index, [(d >= 1, hi), (d <= -1, lo), (v.notna(), mid)])


# ------------------------------------------------------------------------------------- sequence helpers
_CODON = {}
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _a in enumerate(_B):
    for _j, _b in enumerate(_B):
        for _k, _c in enumerate(_B):
            _CODON[_a + _b + _c] = _AA[16 * _i + 4 * _j + _k]


def translate(cds: str) -> str:
    cds = str(cds).upper()
    return "".join(_CODON.get(cds[i:i + 3], "X") for i in range(0, len(cds) - 2, 3)).rstrip("*")


def pf_sequences() -> pd.Series:
    """Protein sequences of P. falciparum 3D7, translated from the shipped CDS table."""
    t = pd.read_csv(os.path.join(DATA, "plasmodb_cds.tsv.gz"), sep="\t")
    return pd.Series([translate(c) for c in t["cds"]], index=t["gene_id"])


def gpi_heuristic(seq: str, has_sp: bool, n_tm) -> bool:
    """The GPI-anchor C-terminal heuristic of `parascape.motifs` (one implementation, reused)."""
    from . import motifs
    return bool(motifs._gpi_hit(str(seq).rstrip("*").upper(), bool(has_sp), n_tm))


def motif_after_sp(seq: str, has_sp: bool, regex: str, window=(10, 120)) -> bool:
    """A motif starting inside `window` (1-based) of a signal-peptide protein (PEXEL / TEXEL rule of motifs.py)."""
    if not has_sp or not isinstance(seq, str):
        return False
    for m in re.finditer("(?=(" + regex + "))", seq.upper()):
        if window[0] <= m.start() + 1 <= window[1]:
            return True
    return False


# -------------------------------------------------------------------------------------- shared builders
def secretory_topology(n: pd.DataFrame, seq: pd.Series, sp_col: str, tm_col: str, space: str,
                       src: tuple) -> Built:
    """Signal peptide / transmembrane / GPI anchor from sequence predictions, for every protein."""
    sp = n[sp_col].fillna(0).astype(bool)
    ntm = _num(n, tm_col).fillna(0)
    gpi = pd.Series([gpi_heuristic(seq.get(g, ""), sp[g], ntm[g]) if isinstance(seq.get(g, ""), str) else False
                     for g in n.index], index=n.index)
    v = _cls(n.index, [(gpi, "GPI anchor"), (sp & (ntm > 0), "signal peptide + TM"), (sp, "signal peptide"),
                       (ntm > 0, "transmembrane"), (n[sp_col].notna(), "none predicted")])
    return Built("signal peptide / TM / GPI", f"secretory topology (predicted, {SPECIES[space]})", COMPUTATIONAL,
                 "prediction", src,
                 "SignalP/TMHMM calls of the database (has_signal_peptide, n_tm); GPI anchor = the C-terminal "
                 "heuristic of parascape.motifs (signal peptide, <= 1 TM, last 22 residues >= 60 % hydrophobic, "
                 "no K/R/D/E in the last 15; Eisenhaber et al. 1998 architecture). Every protein gets a call.",
                 v, SPECIES[space], "reference genome", "not applicable",
                 computed_from=(sp_col, tm_col, "is_tm", "dtm_class", "tm_kd_mean", "tm_kd_max", "tm_len_mean"))


def interpro_family(ids: pd.Series, space: str, src: tuple, min_genes: int = 10) -> Built:
    """Each gene's most specific Pfam family that holds >= `min_genes` genes of the organism."""
    lists = ids.fillna("").astype(str).map(lambda s: [x for x in re.split(r"[;,| ]+", s) if x])
    size = pd.Series([x for l in lists for x in set(l)]).value_counts()
    keep = size[size >= min_genes]
    v = lists.map(lambda l: min((x for x in set(l) if x in keep.index), key=lambda x: (keep[x], x), default=np.nan))
    return Built("InterPro domain family", f"Pfam family (InterPro, {SPECIES[space]})", COMPUTATIONAL, "prediction",
                 src, f"Pfam ids of InterProScan; each gene takes its most specific family (fewest genes) among "
                 f"families with >= {min_genes} genes in the organism; genes with only rarer families unlabelled.",
                 v, SPECIES[space], "reference genome", "not applicable",
                 computed_from=("interpro_id", "interpro_desc", "pfam_id", "interpro_ids", "pfam_ids", "n_interpro",
                                "has_domain", "edge:domain"))


def fold_class(gene_ids, a, b, space: str, src: tuple, min_genes: int = 5) -> Built:
    """Louvain communities (resolution 1, seed 0) of the AlphaFold/Foldseek TM >= 0.7 graph."""
    import networkx as nx
    g = nx.Graph()
    ids = np.asarray(gene_ids).astype(str)
    g.add_edges_from(zip(ids[np.asarray(a, int)], ids[np.asarray(b, int)]))
    comms = nx.community.louvain_communities(g, resolution=1, seed=0) if g.number_of_edges() else []
    v = {}
    for c in comms:
        if len(c) < min_genes:
            continue
        hub = max(sorted(c), key=g.degree)
        for x in c:
            v[x] = f"fold cluster of {hub}"
    return Built("fold class", f"fold class (AlphaFold + TM-align, {SPECIES[space]})", COMPUTATIONAL, "prediction", src,
                 f"AlphaFold models compared all against all (TM-align, TM >= 0.7, the struct layer); Louvain "
                 f"communities (resolution 1, seed 0); communities under {min_genes} genes dropped; named by the "
                 f"best-connected gene.", pd.Series(v, dtype=object), SPECIES[space], "reference genome",
                 "not applicable", computed_from=("n_struct_similar", "edge:struct"))


def _orthomcl_codes():
    """OrthoMCL 6.21 abbreviations grouped by lineage, from its genome summary (resource + name)."""
    s = pd.read_csv(os.path.join(ORTHOMCL_DIR, "genomeSummary_OrthoMCL-6.21.txt.gz"), sep="\t")
    s = s[~s["THREE_LETTER_ABBREV"].str.endswith("-old")]
    name, res, code = s["NAME"].astype(str), s["RESOURCE_NAME"].astype(str), s["THREE_LETTER_ABBREV"]
    chromerid = name.str.contains("Chromera|Vitrella")
    api = res.isin(["ToxoDB", "PlasmoDB", "CryptoDB", "PiroplasmaDB"]) & ~chromerid
    return {"apicomplexa": set(code[api]), "coccidia": set(code[res.eq("ToxoDB")]),
            "toxoplasma": set(code[name.str.startswith("Toxoplasma")]),
            "plasmodium": set(code[name.str.startswith("Plasmodium")]),
            "falciparum": set(code[name.str.startswith("Plasmodium falciparum") | name.str.contains("Laverania")])}


def _group_species(groups_path: str, wanted: set) -> dict:
    out = {}
    with gzip.open(groups_path, "rt") as f:
        for line in f:
            og, _, rest = line.partition(":")
            if og in wanted:
                out[og] = {m.split("|", 1)[0] for m in rest.split()}
    return out


def lineage(n: pd.DataFrame, space: str) -> Built | None:
    """Lineage breadth of the gene's OrthoMCL 6.21 group."""
    path = os.path.join(ORTHOMCL_DIR, "groups_OrthoMCL-6.21.txt.gz")
    if not (os.path.exists(path) and os.path.exists(os.path.join(ORTHOMCL_DIR, "genomeSummary_OrthoMCL-6.21.txt.gz"))):
        return None               # the release build holds the files; a bare checkout skips this one label
    og = n["orthogroup"].astype(str)
    codes = _orthomcl_codes()
    sp = _group_species(path, set(og[og.str.startswith("OG6_")]))
    own = "toxoplasma" if space == TG else "plasmodium"
    mid_name, mid = ("coccidia-only", codes["coccidia"]) if space == TG else ("Plasmodium-only", codes["plasmodium"])
    first = "Toxoplasma-only" if space == TG else "P. falciparum-only"

    def call(o):
        s = sp.get(o)
        if not s:
            return first          # no OG6 group: the gene clusters with nothing (singleton)
        if s <= codes[own if space == TG else "falciparum"]:
            return first
        if s <= mid:
            return mid_name
        if s <= codes["apicomplexa"]:
            return "apicomplexan-only"
        return "beyond Apicomplexa"
    v = og.map(call)
    return Built("lineage-specific", f"lineage breadth (OrthoMCL 6.21, {SPECIES[space]})", COMPUTATIONAL, "prediction",
                 ("orthomcl",) if space == TG else ("plasmodb_pf3d7_orthology",),
                 "Species of the gene's OrthoMCL 6.21 group (genome summary: ToxoDB = Coccidia; ToxoDB, PlasmoDB, "
                 "CryptoDB, PiroplasmaDB minus Chromera/Vitrella = Apicomplexa); a gene without a group is "
                 "species-only. Every gene gets a call.", v, SPECIES[space], "reference genome", "not applicable",
                 computed_from=("orthogroup", "lineage_specific", "has_pf_ortholog", "has_cp_ortholog",
                                "ortholog_number", "paralog_number", "has_paralog", "edge:orthogroup"))


def disorder(n: pd.DataFrame, space: str, src: tuple) -> Built:
    p = _num(n, "mean_plddt")
    v = _cls(n.index, [(p < 50, "disordered (mean pLDDT < 50)"), (p < 70, "partly ordered (50-70)"),
                       (p >= 70, "ordered (>= 70)")])
    return Built("intrinsically disordered", f"order of the AlphaFold model ({SPECIES[space]})", COMPUTATIONAL,
                 "prediction", src, "Mean AlphaFold pLDDT: < 50 behaves as disorder, 50-70 low confidence, >= 70 "
                 "confident (Jumper et al. 2021; Tunyasuvunakool et al. 2021).", v, SPECIES[space],
                 "reference genome", "not applicable",
                 computed_from=("mean_plddt", "has_structure", "plddt_fraction_very_low", "plddt_fraction_low",
                                "plddt_fraction_confident", "plddt_fraction_very_high"))


def abundance(v: pd.Series, space: str, src: tuple, strain: str, stage: str, col: str) -> Built:
    q1, q2 = v.quantile([1 / 3, 2 / 3])
    c = _cls(v.index, [(v >= q2, "high (top third)"), (v >= q1, "middle third"), (v.notna(), "low (bottom third)")])
    return Built("abundance class", f"protein abundance class ({SPECIES[space]})", EXPERIMENTAL, "derived", src,
                 "Thirds of log2 protein abundance among detected proteins (cut made here).", c, SPECIES[space],
                 strain, stage, computed_from=(col,))


def transporter_family(desc: pd.Series, space: str, src: tuple) -> Built:
    d = desc.fillna("").astype(str)
    pats = [("ABC transporter", r"ABC transporter|ABC-2|ABC type"), ("major facilitator (MFS)", r"[Mm]ajor facilitator|MFS"),
            ("P-type ATPase", r"P-type ATPase|cation-transporting ATPase"), ("ion channel", r"[Ii]on channel|channel"),
            ("amino-acid / nucleoside transporter", r"[Aa]mino acid transporter|[Nn]ucleoside transporter|permease"),
            ("other transporter", r"[Tt]ransporter|[Ss]ymporter|[Aa]ntiporter|[Cc]arrier")]
    v = _cls(desc.index, [(d.str.contains(p, regex=True), k) for k, p in pats])
    return Built("transporter / channel family", f"transporter family (InterPro names, {SPECIES[space]})",
                 COMPUTATIONAL, "prediction", src,
                 "InterPro entry names matched to transporter families (TCDB is not in ParaScape, so its classes are "
                 "approximated by InterPro names); first match wins in the order ABC, MFS, P-type ATPase, channel, "
                 "amino-acid/nucleoside, other.", v, SPECIES[space], "reference genome", "not applicable",
                 computed_from=("interpro_id", "interpro_desc", "interpro_ids", "pfam_id", "pfam_ids"))


def transcription_factor(ids: pd.Series, space: str, src: tuple) -> Built:
    s = ids.fillna("").astype(str)
    v = _cls(ids.index, [(s.str.contains("IPR001471"), "AP2 domain"),
                         (s.str.contains("IPR001005|IPR017930"), "Myb domain")])
    return Built("transcription factor", f"transcription factor domain ({SPECIES[space]})", COMPUTATIONAL,
                 "prediction", src, "InterPro AP2/ERF (IPR001471) or Myb (IPR001005, IPR017930) domain. Targets are "
                 "not labelled: ParaScape holds no genome-wide TF-target table.", v, SPECIES[space],
                 "reference genome", "not applicable", computed_from=("interpro_id", "interpro_ids", "pfam_id", "pfam_ids"))


def plasmogem(space: str) -> list:
    from . import plasmogem_labels as PG
    w = PG.labels(space, log=lambda *_: None)
    out = []
    for s in PG.STEPS:
        c = PG.column(s.key)
        if c in w:
            out.append(Built("life-cycle requirement (PlasmoGEM)", PG.label_name(s.key), ORTHOLOGY, "dataset",
                             (s.dataset,), "PlasmoGEM knockout call carried over one-to-one orthologues (item 138).",
                             w[c], SPECIES[space], "P. berghei ANKA (donor)", s.display))
    return out


def literature(space: str) -> pd.DataFrame:
    sub = "literature_affinage" if space == TG else "literature_affinage_pf"
    return pd.read_parquet(os.path.join(DATA, sub, "literature_gene_labels.parquet")).set_index("gene_id")


HOST_DEST = {TG: {"host nucleus": "host nucleus", "host cytosol": "host cytosol", "PVM": "PVM",
                  "PV lumen": "PV lumen", "cyst wall": "cyst wall"},
             PF: {"erythrocyte surface": "erythrocyte surface", "erythrocyte membrane": "erythrocyte membrane",
                  "host erythrocyte cytosol": "host erythrocyte cytosol", "Maurer's cleft": "Maurer's cleft",
                  "knob": "erythrocyte membrane", "PVM": "PVM", "PV lumen": "PV lumen"}}


def literature_labels(space: str, index) -> list:
    """Compartment, host-cell destination and host-facing from the literature run, split by provenance:
    findings on this species and strain are experimental (papers); on another strain or species, orthology."""
    lit = literature(space).reindex(index)
    ortho = lit["lit_evidence_type"].eq("orthology")
    src = ("literature_affinage",) if space == TG else ("literature_affinage_pf",)
    comp = lit["lit_compartment"].where(lit["lit_compartment"].fillna("").ne("")).where(
        ~lit["lit_compartment"].fillna("").str.contains(r"\|"))
    def dest(s):
        if not isinstance(s, str) or not s:
            return np.nan
        hits = {HOST_DEST[space][p.strip()] for p in s.split("|") if p.strip() in HOST_DEST[space]}
        return next(iter(hits)) if len(hits) == 1 else ("more than one" if hits else np.nan)
    d = lit["lit_compartment"].map(dest)
    hf = lit["lit_host_facing"].map(lambda x: "host-facing" if x is True or x == 1 or str(x) == "True" else np.nan)
    out = []
    for flag, ev, tag in ((~ortho, EXPERIMENTAL, "papers"), (ortho, ORTHOLOGY, "papers, another strain or species")):
        ctx = dict(species=SPECIES[space], strain="per paper (lit_strains)", stage="per paper (lit_stages)")
        if space == PF:   # Tg compartment/host-facing papers are already in the gene graph labels
            out.append(Built("compartment", f"compartment ({tag})", ev, "papers", src,
                             "Single compartment found experimentally in single-gene papers.", comp.where(flag), **ctx))
            out.append(Built("host-facing", f"host-facing ({tag})", ev, "papers", src,
                             "Host-facing finding in a paper (positives only).", hf.where(flag), **ctx))
        out.append(Built("host-cell destination", f"host-cell destination ({tag})", ev, "papers", src,
                         "Paper compartments beyond the parasite plasma membrane (vacuole, its membrane, host "
                         "cytosol, nucleus or erythrocyte structures).", d.where(flag), **ctx))
    return out


# ------------------------------------------------------------------------------------------- Toxoplasma
def build_tg() -> list:
    n = nodes(TG)
    ix = n.index
    S = SPECIES[TG]
    B = []
    seq = n["sequence"]
    B.append(secretory_topology(n, seq, "has_signal_peptide", "n_tm", TG, ("toxodb_identity",)))
    B.append(interpro_family(n["pfam_id"], TG, ("interpro",)))
    B.append(transporter_family(n["interpro_desc"], TG, ("interpro",)))
    B.append(transcription_factor(n["interpro_id"], TG, ("interpro",)))
    z = np.load(os.path.join(DATA, "graph.npz"), allow_pickle=True)
    B.append(fold_class(z["gene_ids"], z["struct__a"], z["struct__b"], TG, ("foldseek_struct", "alphafold")))
    B += [b for b in [lineage(n, TG)] if b is not None]
    B.append(disorder(n, TG, ("alphafold",)))
    # strain-polymorphic
    ns, ss = _num(n, "snp_nonsynonymous"), _num(n, "snp_synonymous")
    r = (ns + 1) / (ss + 1)
    B.append(Built("strain-polymorphic / selection", "nonsynonymous excess between strains (T. gondii)",
                   COMPUTATIONAL, "derived", ("toxodb_strain_snps",),
                   "(nonsynonymous + 1) / (synonymous + 1) SNPs over the ToxoDB HTS strains. Without site counts "
                   "the raw ratio is not pN/pS (nonsynonymous sites outnumber synonymous ones), so the cut is "
                   "relative: >= 2-fold the genome median ratio with >= 5 nonsynonymous SNPs = nonsynonymous excess; "
                   "otherwise no excess (cut made here).",
                   _cls(ix, [((r >= 2 * r.median()) & (ns >= 5), "nonsynonymous excess"), (ns.notna(), "no excess")]), S,
                   "ToxoDB HTS strains vs ME49", "not applicable",
                   computed_from=("snp_total_all_strains", "snp_nonsynonymous", "snp_synonymous", "snp_noncoding",
                                  "snp_stop_codon", "strain_aa_identity_mean")))
    prod = n["product"].fillna("")
    B.append(Built("multigene family", "multigene family (product annotation, T. gondii)", COMPUTATIONAL, "annotation",
                   ("toxodb_identity",), "ToxoDB product names: SRS (SAG-related sequence), ROP (rhoptry protein ROP / "
                   "rhoptry kinase family), GRA (dense granule protein GRA), MIC (microneme protein MIC).",
                   _cls(ix, [(prod.str.contains(r"SAG-related|SRS\d|\bSAG\d", regex=True), "SRS"),
                             (prod.str.contains(r"rhoptry kinase family|\bROP\d|rhoptry protein ROP", regex=True), "ROP"),
                             (prod.str.contains(r"dense granule protein|\bGRA\d", regex=True), "GRA"),
                             (prod.str.contains(r"microneme protein|\bMIC\d", regex=True), "MIC")]),
                   S, "ME49", "not applicable", computed_from=("product",)))
    # secreted / exported
    texel = pd.Series([motif_after_sp(seq[g], bool(n.at[g, "has_signal_peptide"]), r"RRL..") for g in ix], index=ix)
    B.append(Built("secreted / exported", "TEXEL motif after a signal peptide (T. gondii)", COMPUTATIONAL,
                   "prediction", ("toxodb_identity",), "R-R-L-x-x within residues 10-120 of a signal-peptide protein "
                   "(ASP5 site; Coffey et al. 2015, Hammoudi et al. 2015), the TEXEL rule of parascape.motifs.",
                   _cls(ix, [(texel, "TEXEL motif")]), S, "ME49", "not applicable",
                   computed_from=("has_signal_peptide", "sequence")))
    B.append(Built("secreted / exported", "secreted beyond the parasite (T. gondii, measured)", EXPERIMENTAL, "dataset",
                   ("pvm_proximity", "secretome_partition"),
                   "PVM proximity-labelling positive, or found in the secreted fraction (soluble or vesicular).",
                   _combine(ix, {"PVM proximity": _num(n, "pvm_proximity_positive") > 0,
                                 "secreted fraction": _num(n, "secretome_soluble_over_vesicle_log2").notna()}),
                   S, "not recorded", "tachyzoite"))
    lab = literature_labels(TG, ix)
    B += lab
    surf = {"apicoplast surface": _num(n, "surface_apicoplast_stringent") > 0,
            "mitochondrion surface": _num(n, "surface_mitochondrion_stringent") > 0,
            "ER surface": _num(n, "surface_er_stringent") > 0}
    B.append(Built("sub-organelle position", "organelle outer surface (TurboID, T. gondii)", EXPERIMENTAL, "dataset",
                   ("organelle_surface_turboid",), "Stringent hit of the organelle-surface proximity proteome.",
                   _combine(ix, surf), S, "not recorded", "tachyzoite"))
    B.append(Built("kinase / phosphatase substrate", "CDPK1 substrate (T. gondii)", EXPERIMENTAL, "dataset",
                   ("cdpk1_substrates",), "Thiophosphate-labelled peptide of analogue-sensitive CDPK1.",
                   _cls(ix, [(_num(n, "cdpk1_thiophospho_peptides") > 0, "CDPK1 substrate")]), S, "not recorded",
                   "tachyzoite"))
    ca = _num(n, "cetsa_calcium_ed_score")
    B.append(Built("calcium-responsive", "calcium thermal shift (mineCETSA, T. gondii)", EXPERIMENTAL, "derived",
                   ("thermal_shift_cetsa",), "Herneisen et al. 2022 calcium Euclidean-distance score: top 5 % = "
                   "calcium-responsive (CAM1/CAM2 sit at the 98th percentile), the rest measured = not responsive "
                   "(cut made here).", _cls(ix, [(ca >= ca.quantile(0.95), "calcium-responsive"),
                                                 (ca.notna(), "not responsive")]), S, "RH", "extracellular tachyzoite",
                   computed_from=("cetsa_calcium_ed_score",)))
    ch = pd.read_parquet(os.path.join(DATA, "chromatin_genes", "chromatin_promoter.parquet")).set_index("gene_id").reindex(ix)
    zk4 = (ch["histone_h3k4me3_prjna386277"] - ch["histone_h3k4me3_prjna386277"].mean()) / ch["histone_h3k4me3_prjna386277"].std()
    zk9 = (ch["histone_h3k9me3_prjna386277"] - ch["histone_h3k9me3_prjna386277"].mean()) / ch["histone_h3k9me3_prjna386277"].std()
    B.append(Built("chromatin state at the gene", "promoter histone state (ChIP-seq, T. gondii)", EXPERIMENTAL, "derived",
                   ("chromatin_histone_promoter",), "Promoter H3K4me3 and H3K9me3 (PRJNA386277), each z-scored over "
                   "genes; active if H3K4me3 leads H3K9me3 by >= 1 z, silent if H3K9me3 leads by >= 1 z, else mixed "
                   "(cut made here).", _cls(ix, [(zk4 - zk9 >= 1, "active (H3K4me3)"), (zk9 - zk4 >= 1, "silent (H3K9me3)"),
                                                (zk4.notna() & zk9.notna(), "mixed")]), S, "not recorded", "tachyzoite",
                   computed_from=("histone_h3k4me3_prjna386277", "histone_h3k9me3_prjna386277")))
    # physical partner
    xl = (_num(n, "n_xlink_partners") > 0) | (_num(n, "n_crosslink_partners") > 0)
    ip = (_num(n, "n_ipms_partners") > 0) | (_num(n, "n_pulldown_partners") > 0)
    px = _num(n, "n_proximity_partners") > 0
    B.append(Built("physical partner", "physical partner by method (T. gondii)", EXPERIMENTAL, "dataset",
                   ("starpath_xlms", "crosslink_interactome", "ipms_baits", "pulldown_reprocessed", "pride_proximity"),
                   "A partner in crosslinking MS, IP-MS / re-processed pull-downs, or proximity labelling.",
                   _combine(ix, {"crosslinking MS": xl, "IP-MS": ip, "proximity labelling": px}, "several methods"),
                   S, "per study", "tachyzoite"))
    hb = pd.read_parquet(os.path.join(DATA, "host_bridges.parquet"))
    ok = (hb["host_ip_enrichment_log2"].fillna(-9) >= 1) | (hb["saint_avgp"].fillna(0) >= 0.9) | \
        hb["evidence"].astype(str).str.contains("crosslink", case=False)
    B.append(Built("host-protein interactor", "binds a host protein (T. gondii)", EXPERIMENTAL, "dataset",
                   ("myr1_host_ip",), "Host protein enriched >= 2-fold in the parasite bait IP, SAINT >= 0.9, or "
                   "crosslinked to it.", _cls(ix, [(ix.isin(hb.loc[ok, "gene_id"]), "host-protein interactor")]),
                   S, "per study", "tachyzoite"))
    B.append(Built("fitness in vitro", "phenotype score, fibroblasts (T. gondii)", EXPERIMENTAL, "dataset",
                   ("crispr_invitro",), "Sidik et al. 2016 genome-wide CRISPR phenotype score (continuous).",
                   _num(n, "fit_invitro_hff"), S, "RH", "tachyzoite", kind="continuous"))
    iv = n[[c for c in n.columns if c.startswith("fit_invivo_")]].apply(pd.to_numeric, errors="coerce")
    B.append(Built("fitness in vivo", "in vivo fitness, any organ (T. gondii)", EXPERIMENTAL, "dataset",
                   ("crispr_invivo_composite", "crispr_young2019"), "In vivo CRISPR fitness scores (continuous; "
                   "a gene is labelled when any organ was scored).", iv.mean(axis=1), S, "per screen", "tachyzoite (in mice)",
                   kind="continuous"))
    gl = (_num(n, "fit_glucose_dependence_fdr") < 0.05)
    de = (_num(n, "fit_density_dependence_log10padj") > -np.log10(0.05))
    B.append(Built("condition-specific fitness", "condition-dependent fitness (T. gondii)", EXPERIMENTAL, "dataset",
                   ("crispr_glucose_limitation", "crispr_parasite_density"),
                   "The authors' own tests: glucose dependence FDR < 0.05; parasite-density dependence padj < 0.05.",
                   _combine(ix, {"glucose-dependent": gl, "density-dependent": de}, "several conditions"),
                   S, "per screen", "tachyzoite"))
    dr = _num(n, "diff_reporter_log2_mNG_over_bulk")
    B.append(Built("differentiation regulator", "differentiation reporter screen (T. gondii)", EXPERIMENTAL, "derived",
                   ("differentiation_screen",), "Waldman et al. 2020 guides in mNG+ (bradyzoite reporter) over bulk: "
                   "<= -2-fold = needed for differentiation, >= 2-fold = restrains it, else no effect (cut made here).",
                   _cls(ix, [(dr <= -1, "needed for differentiation"), (dr >= 1, "restrains differentiation"),
                             (dr.notna(), "no effect")]), S, "ME49 reporter", "tachyzoite to bradyzoite",
                   computed_from=("diff_reporter_log2_mNG_over_bulk",)))
    B += plasmogem(TG)
    B.append(Built("drug resistance / sensitivity", "drug sensitivity or resistance allele (T. gondii, curated)",
                   EXPERIMENTAL, "papers", ("curated_drug_sensitivity", "curated_resistance_alleles"),
                   "Curated papers: a validated resistance allele, or a knockout that shifts drug sensitivity.",
                   _combine(ix, {"resistance allele": _num(n, "resistance_allele_count") > 0,
                                 "sensitivity shift": _num(n, "drug_sensitivity_shifts") > 0}), S, "per paper",
                   "tachyzoite"))
    B.append(Built("synthetic-lethal partner", "GRA17 synthetic-lethal candidate (T. gondii)", EXPERIMENTAL, "dataset",
                   ("gra17_synthlethal",), "The authors' candidate call in the GRA17-knockout background screen.",
                   _cls(ix, [(_num(n, "crispr_gra17_candidate") >= 1, "synthetic-lethal with GRA17"),
                             (_num(n, "crispr_gra17_candidate") == 0, "not synthetic-lethal")]), S, "RH", "tachyzoite"))
    B.append(Built("host-transcription effector", "host-transcription effector screen (T. gondii)", EXPERIMENTAL,
                   "dataset", ("hosttx_effectors",), "Knockout changes the host transcriptional signature, padj < 0.05.",
                   _cls(ix, [(_num(n, "hosttx_padj") < 0.05, "changes host transcription"),
                             (_num(n, "hosttx_padj").notna(), "no change")]), S, "not recorded", "tachyzoite"))
    B.append(Built("antigen / epitope", "antigen with a mapped epitope (IEDB, T. gondii)", EXPERIMENTAL, "dataset",
                   ("toxodb_epitopes", "iedb_bcell"), "IEDB epitope mapped to the gene (assay-validated).",
                   _cls(ix, [((_num(n, "iedb_epitope_count") > 0) | (_num(n, "n_bcell_epitopes") > 0), "epitope")]),
                   S, "per study", "per study"))
    # stage-specific
    br = _num(n, "expr_cyst") - _num(n, "expr_tachy")
    ees = _num(n, "ees_vs_tachyzoite_log2")
    both = br.notna() & ees.notna()
    B.append(Built("stage-specific", "stage-specific expression (T. gondii)", EXPERIMENTAL, "derived",
                   ("gse108740", "toxodb_enteroepithelial"),
                   "log2 tissue cyst over tachyzoite (GSE108740) and enteroepithelial stages over tachyzoite (Hehl "
                   "et al. 2015 via ToxoDB); 2-fold rule: >= 2-fold up in cysts = bradyzoite, in EES = sexual / "
                   "enteric, in both = bradyzoite and sexual, >= 2-fold down in both = tachyzoite, else no stage "
                   "bias (cut made here).",
                   _cls(ix, [((br >= 1) & (ees >= 1), "bradyzoite and sexual"), (br >= 1, "bradyzoite"),
                             (ees >= 1, "sexual / enteric"), ((br <= -1) & (ees <= -1), "tachyzoite"),
                             (both, "no stage bias")]), S, "ME49 / per study", "tachyzoite vs cyst vs EES",
                   computed_from=("expr_tachy", "expr_cyst", "expr_max", "ees_vs_tachyzoite_log2",
                                  "stage_enriched_derived", "stage_margin_derived")))
    B.append(Built("mRNA stability", "mRNA stability after actinomycin D (T. gondii)", EXPERIMENTAL, "derived",
                   ("mrna_decay_gse329845",), "log2 mRNA remaining after 4 h actinomycin D, relative to the median "
                   "(Giuliano et al. 2026); 2-fold rule: >= 1 more stable, <= -1 less stable, else typical (cut made here).",
                   _cls(ix, [(_num(n, "mrna_log2_remaining_4h_actinomycin") >= 1, "more stable"),
                             (_num(n, "mrna_log2_remaining_4h_actinomycin") <= -1, "less stable"),
                             (_num(n, "mrna_log2_remaining_4h_actinomycin").notna(), "typical")]),
                   S, "not recorded", "tachyzoite", computed_from=("mrna_log2_remaining_4h_actinomycin",)))
    te = n[["te302107_tachy_r1", "te302107_tachy_r2"]].apply(pd.to_numeric, errors="coerce").mean(axis=1)
    B.append(Built("translation efficiency", "translation efficiency class (Ribo-seq, T. gondii)", EXPERIMENTAL,
                   "derived", ("gse302107_riboseq",), "log2 footprints over RNA (Peters et al. 2025), mean of two "
                   "replicates, 2-fold from the genome median = high / low, else typical (cut made here).",
                   _fold_vs_median(te, "high", "low", "typical"), S, "ME49", "tachyzoite",
                   computed_from=("te302107_tachy_r1", "te302107_tachy_r2")))
    rip = pd.read_parquet(os.path.join(DATA, "rip_merip", "rip_merip_enrichment.parquet")).set_index("gene_id").reindex(ix)
    m6a = (_num(n, "n_m6a_peaks") > 0) | (rip.filter(like="_m6A_").max(axis=1) >= 1)
    m5c = rip.filter(like="_m5C_").max(axis=1) >= 1
    rbp = rip[[c for c in rip.columns if not re.search("_m6A_|_m5C_", c)]].max(axis=1) >= 1
    B.append(Built("RNA-binding / m6A", "mRNA modified or bound by an RNA-binding protein (T. gondii)", EXPERIMENTAL,
                   "derived", ("m6a_peaks", "rip_merip_enrichment"),
                   "m6A: a MeRIP peak (Holmes et al. 2021) or >= 2-fold MeRIP enrichment over input; m5C: >= 2-fold "
                   "m5C-IP; RBP-bound: >= 2-fold RIP enrichment for eIF4E1/2, TgPRO, ROCY1 or BFD2 (item 104; cut made here).",
                   _combine(ix, {"m6A-modified": m6a, "m5C-modified": m5c, "RBP-bound": rbp}), S, "per study",
                   "per study", computed_from=tuple(rip.columns) + ("n_m6a_peaks", "bfd2_rip_log2_ip_over_input")))
    B.append(Built("antisense / alternative transcription", "novel transcript models (Nanopore, T. gondii)",
                   EXPERIMENTAL, "dataset", ("toxodb_nanopore_isoforms",), "At least one novel transcript model.",
                   _cls(ix, [(_num(n, "novel_transcript_models") > 0, "novel transcript models")]), S, "not recorded",
                   "not recorded"))
    other = {k: _num(n, c) > 0 for k, c in (("acetyl", "n_acetylation_sites"), ("ubiquitin", "n_ubiquitination_sites"),
                                            ("lactyl", "n_lactylation_sites"), ("nitrosyl", "n_nitrosylation_sites"),
                                            ("O-fucosyl", "n_o_fucosyl_peptides"),
                                            ("methylarginine", "n_arginine_methylation_sites"),
                                            ("myristoyl", "myristoylation_confidence"))}
    oth = pd.DataFrame(other).any(axis=1)
    ph = _num(n, "has_phospho") > 0
    B.append(Built("PTM", "post-translational modification (T. gondii)", EXPERIMENTAL, "dataset",
                   ("phosphosites", "pride_acetylation", "pride_ubiquitination", "pride_lactylation",
                    "pride_nitrosylation", "pride_glycosylation", "toxodb_arginine_methylation", "myristoylome"),
                   "A site detected in a modification proteome: phospho, other PTM (acetyl, ubiquitin, lactyl, "
                   "nitrosyl, O-fucosyl, methylarginine, myristoyl), or both.",
                   _cls(ix, [(ph & oth, "phospho and other"), (ph, "phospho"), (oth, "other PTM")]), S, "per study",
                   "per study"))
    pa = _num(n, "palmitome_odya_vs_hydroxylamine_log2")
    B.append(Built("palmitoylated", "S-palmitoylated (Foe et al. 2015, T. gondii)", EXPERIMENTAL, "derived",
                   ("toxodb_palmitome",), "17-ODYA over hydroxylamine >= 2-fold = palmitoylated, else not (cut made here).",
                   _cls(ix, [(pa >= 1, "palmitoylated"), (pa.notna(), "not enriched")]), S, "RH", "tachyzoite",
                   computed_from=("palmitome_odya_vs_hydroxylamine_log2", "palmitome_odya_vs_palmitate_log2")))
    B.append(abundance(_num(n, "protein_ibaq_log2"), TG, ("proteome_pru",), "Pru", "tachyzoite", "protein_ibaq_log2"))
    return B


# ------------------------------------------------------------------------------------------- Plasmodium
def build_pf() -> list:
    n = nodes(PF)
    ix = n.index
    S = SPECIES[PF]
    B = []
    seq = pf_sequences().reindex(ix)
    B.append(secretory_topology(n, seq, "has_signal_peptide", "n_tm", PF, ("plasmodb_pf3d7_attributes",)))
    B.append(interpro_family(n["pfam_ids"], PF, ("plasmodb_pf3d7_domains",)))
    tg = nodes(TG)[["interpro_id", "interpro_desc"]].dropna()
    names = {}
    for i, d in zip(tg["interpro_id"], tg["interpro_desc"]):
        for a, b in zip(str(i).split(";"), str(d).split(";")):
            names.setdefault(a, b)
    desc = n["interpro_ids"].fillna("").map(lambda s: ";".join(names.get(x, "") for x in s.split(";") if x))
    B.append(transporter_family(desc, PF, ("plasmodb_pf3d7_domains",)))
    B.append(transcription_factor(n["interpro_ids"], PF, ("plasmodb_pf3d7_domains",)))
    z = np.load(os.path.join(DATA, "pf_graph.npz"), allow_pickle=True)
    B.append(fold_class(z["gene_ids"], z["struct__a"], z["struct__b"], PF, ("pf_foldseek_struct",)))
    B += [b for b in [lineage(n, PF)] if b is not None]
    B.append(disorder(n, PF, ("pf_alphafold_confidence",)))
    dn = _num(n, "pf6_field_dnds")
    B.append(Built("strain-polymorphic / selection", "field dN/dS > 1 (Pf6, P. falciparum)", COMPUTATIONAL, "derived",
                   ("pf_field_variation", "pf_resistome"), "dN/dS over Pf6 field isolates: > 1 = nonsynonymous "
                   "excess, else no excess.", _cls(ix, [(dn > 1, "nonsynonymous excess"), (dn.notna(), "no excess")]),
                   S, "Pf6 field isolates", "blood stage", computed_from=("pf6_field_dnds", "pf6_field_nonsyn_snvs",
                                                                         "field_pnps_adj", "dnds_laverania",
                                                                         "dnds_plasmodium", "field_variant_fraction")))
    prod = n["product"].fillna("")
    B.append(Built("multigene family", "multigene family (product annotation, P. falciparum)", COMPUTATIONAL,
                   "annotation", ("plasmodb_identity",), "PlasmoDB product names: var (PfEMP1), rif (rifin), stevor, "
                   "Pfmc-2TM, PHIST, FIKK kinase.",
                   _cls(ix, [(prod.str.contains("PfEMP1"), "var"), (prod.str.contains(r"\brifin", case=False), "rif"),
                             (prod.str.contains("stevor", case=False), "stevor"),
                             (prod.str.contains("Pfmc-2TM|PfMC-2TM", regex=True), "Pfmc-2TM"),
                             (prod.str.contains("PHIST|Plasmodium helical interspersed", regex=True), "PHIST"),
                             (prod.str.contains("FIKK"), "FIKK")]), S, "3D7", "not applicable",
                   computed_from=("product",)))
    sp = n["has_signal_peptide"].fillna(False).astype(bool)
    pexel = pd.Series([motif_after_sp(seq.get(g), sp[g], r"R.L.[EQD]") for g in ix], index=ix)
    B.append(Built("secreted / exported", "predicted export (PEXEL / ExportPred, P. falciparum)", COMPUTATIONAL,
                   "prediction", ("plasmodb_pf3d7_exportpred",), "ExportPred default call (Sargeant et al. 2006), or a "
                   "PEXEL R-x-L-x-E/Q/D within residues 10-120 of a signal-peptide protein (Marti 2004, Hiller 2004). "
                   "PNEPs (exported without PEXEL) cannot be predicted from sequence and are not labelled.",
                   _combine(ix, {"ExportPred": n["is_exported"].fillna(False).astype(bool), "PEXEL motif": pexel},
                            "ExportPred and PEXEL"), S, "3D7", "not applicable",
                   computed_from=("export_pred_tier", "is_exported", "has_signal_peptide")))
    B.append(Built("secreted / exported", "extracellular vesicle protein (P. falciparum, measured)", EXPERIMENTAL,
                   "dataset", ("pf_secretome",), "Found in at least one extracellular-vesicle proteome.",
                   _cls(ix, [(_num(n, "ev_studies") > 0, "extracellular vesicles")]), S, "per study", "blood stage"))
    loc = n["lopit_pf_location"].where(n["lopit_pf_location"].fillna("").ne(""))
    B.append(Built("compartment", "hyperLOPIT location (P. falciparum schizont)", EXPERIMENTAL, "dataset",
                   ("pf_spatial_proteome",), "The authors' hyperLOPIT assignment.", loc, S, "3D7", "schizont"))
    B += literature_labels(PF, ix)
    ec = n["ec_number"].fillna("").astype(str).str.extract(r"^(\d)")[0]
    eco = n["ec_number_orthology"].fillna("").astype(str).str.extract(r"^(\d)")[0]
    B.append(Built("EC", "enzymatic function (EC class, P. falciparum)", EXPERIMENTAL, "dataset",
                   ("pf_enzyme_classification",), "First digit of the PlasmoDB EC number.", ec, S, "3D7", "not recorded"))
    B.append(Built("EC", "enzymatic function (EC class, P. falciparum, copied by orthology)", ORTHOLOGY, "dataset",
                   ("pf_enzyme_classification",), "First digit of the EC number transferred from orthologues.",
                   eco.where(ec.isna()), S, "orthologues", "not recorded"))
    B.append(Built("complex", "crosslinking-MS complex (P. falciparum)", EXPERIMENTAL, "dataset", ("pf_complexes",),
                   "Complex of the crosslinking-MS study.", _num(n, "complex_id").map(
                       lambda x: f"complex {int(x)}" if pd.notna(x) else np.nan), S, "per study", "blood stage"))
    za = z["xlms__a"]; zb = z["xlms__b"]
    xl_genes = set(np.asarray(z["gene_ids"]).astype(str)[np.r_[za, zb].astype(int)]) if len(za) else set()
    B.append(Built("physical partner", "physical partner by method (P. falciparum)", EXPERIMENTAL, "dataset",
                   ("pf_ip_ms", "pf_crosslink_ms", "pf_complexes"), "A partner in co-IP-MS (EPIC) or crosslinking MS.",
                   _combine(ix, {"IP-MS": _num(n, "n_ip_ms_partners") > 0,
                                 "crosslinking MS": ix.isin(xl_genes) | _num(n, "complex_id").notna()},
                            "several methods"), S, "per study", "blood stage"))
    hb = pd.read_parquet(os.path.join(DATA, "pf_host_bridges.parquet"))
    B.append(Built("host-protein interactor", "crosslinked to a host protein (P. falciparum)", EXPERIMENTAL, "dataset",
                   ("pf_host_bridge_xlms",), "Crosslinked to a human erythrocyte protein.",
                   _cls(ix, [(ix.isin(hb["gene_id"]), "host-protein interactor")]), S, "per study", "blood stage"))
    B.append(Built("fitness in vitro", "piggyBac mutagenesis index (P. falciparum)", EXPERIMENTAL, "dataset",
                   ("plasmodb_pf3d7_piggybac",), "Zhang et al. 2018 mutagenesis index score (continuous).",
                   _num(n, "piggybac_mis"), S, "NF54", "asexual blood stage", kind="continuous"))
    B.append(Built("fitness in vitro", "knockout fitness (P. berghei, copied by orthology)", ORTHOLOGY, "dataset",
                   ("pf_berghei_transfer",), "PlasmoGEM blood-stage call carried over orthologues.",
                   n["pb_transferred_phenotype"].where(n["pb_transferred_phenotype"].fillna("").ne("")), S,
                   "P. berghei ANKA (donor)", "asexual blood stage"))
    B += plasmogem(PF)
    B.append(Built("kinase / phosphatase substrate", "CDPK1-dependent phosphosite (P. falciparum)", EXPERIMENTAL,
                   "dataset", ("pf_cdpk1_dependent_sites",), "Phosphosite lost on CDPK1 inhibition or depletion.",
                   _cls(ix, [(_num(n, "cdpk1_dependent_sites") > 0, "CDPK1 substrate")]), S, "per study", "schizont"))
    eng = _num(n, "engaged_n_compounds_hit")
    B.append(Built("drug-target engagement", "antimalarial thermal-profiling engagement (P. falciparum)", EXPERIMENTAL,
                   "dataset", ("pf_target_engagement",), "Pazicky et al. 2026 hit call: engaged by >= 1 of 25 "
                   "antimalarials, or tested and never engaged.", _cls(ix, [(eng > 0, "engaged"),
                                                                            (_num(n, "engaged_n_compounds_tested") > 0,
                                                                             "tested, not engaged")]),
                   S, "3D7", "blood stage"))
    B.append(Built("drug resistance / sensitivity", "resistance target (in vitro evolution, P. falciparum)",
                   EXPERIMENTAL, "dataset", ("pf_resistome",), "Luth et al. 2024 own classification: a gene the "
                   "hypergeometric test calls a resistance target of >= 1 compound.",
                   _cls(ix, [(_num(n, "resistance_target_compounds") > 0, "resistance target")]), S, "Dd2", "blood stage"))
    B.append(Built("antigen / epitope", "antigen with a mapped epitope (IEDB, P. falciparum)", EXPERIMENTAL, "dataset",
                   ("pf_iedb_bcell", "pf_iedb_tcell"), "IEDB B- or T-cell epitope mapped to the gene.",
                   _combine(ix, {"B-cell epitope": _num(n, "n_bcell_epitopes") > 0,
                                 "T-cell epitope": _num(n, "n_tcell_epitopes") > 0}, "B- and T-cell epitopes"),
                   S, "per study", "per study"))
    hr = _num(n, "idc_peak_hour")
    B.append(Built("cell-cycle phase", "peak hour in the 48-h blood cycle (P. falciparum)", EXPERIMENTAL, "derived",
                   ("pf_idc_timing",), "Peak hour of expression in 8-h windows (cut made here).",
                   hr.map(lambda h: f"{int(min(h, 47.99) // 8) * 8}-{int(min(h, 47.99) // 8) * 8 + 8} h"
                          if pd.notna(h) else np.nan), S, "3D7", "intraerythrocytic cycle",
                   computed_from=("idc_peak_hour", "idc_cycling_amplitude")))
    # stage-specific: ring, trophozoite, schizont, gametocyte, mosquito
    lg = lambda c: np.log2(_num(n, c).clip(lower=0) + 1)
    st = pd.DataFrame({"ring": lg("expr_ring"),
                       "trophozoite": np.maximum(lg("expr_early_trophozoite"), lg("expr_late_trophozoite")),
                       "schizont": lg("expr_schizont"),
                       "gametocyte": np.maximum(lg("expr_gametocyte_ii"), lg("expr_gametocyte_v")),
                       "mosquito": pd.concat([lg("expr_ookinete"), lg("expr_oocyst"), lg("expr_sporozoite")], axis=1).max(axis=1)})
    top = st.idxmax(axis=1)
    srt = np.sort(st.to_numpy(), axis=1)
    lead = pd.Series(srt[:, -1] - srt[:, -2], index=ix)
    expressed = st.max(axis=1) >= 1
    B.append(Built("stage-specific", "stage-specific expression (P. falciparum)", EXPERIMENTAL, "derived",
                   ("plasmodb_pf3d7_expression",), "PlasmoDB RNA-seq per stage, log2(x + 1); a stage group (ring; "
                   "trophozoite = early or late; schizont; gametocyte = stage II or V; mosquito = ookinete, oocyst or "
                   "sporozoite) is called when it leads every other group >= 2-fold; otherwise no stage bias. Liver "
                   "stage is a different study at one time point and is not compared (cut made here).",
                   _cls(ix, [((lead >= 1) & expressed, top), (expressed, "no stage bias")]), S, "3D7 / NF54",
                   "life cycle", computed_from=tuple(c for c in n.columns if c.startswith("expr_")) +
                   ("stage_enriched_derived", "stage_margin_derived")))
    rf = np.log2(_num(n, "riboseq_rpf_late_trophozoite") + 1) - np.log2(_num(n, "riboseq_mrna_late_trophozoite") + 1)
    rf = rf.where(_num(n, "riboseq_mrna_late_trophozoite") > 0)
    B.append(Built("translation efficiency", "translation efficiency class (Ribo-seq, P. falciparum)", EXPERIMENTAL,
                   "derived", ("pf_riboseq",), "log2 footprints over mRNA at the late trophozoite, 2-fold from the "
                   "genome median = high / low, else typical (cut made here).", _fold_vs_median(rf, "high", "low", "typical"),
                   S, "3D7", "late trophozoite", computed_from=tuple(c for c in n.columns if c.startswith("riboseq_"))))
    B.append(Built("RNA-binding / m6A", "m6A-modified mRNA or RNA-dependent protein (P. falciparum)", EXPERIMENTAL,
                   "dataset", ("pf_m6a_nanopore", "pf_rna_dependence"),
                   "m6A: >= 1 canonical m6A site called by Nanopore; RNA-dependent: the R-DeeP shift call, q < 0.05 "
                   "(Hollin et al. 2024).", _combine(ix, {"m6A-modified mRNA": _num(n, "m6a_n_canonical_sites") > 0,
                                                         "RNA-dependent protein": _num(n, "rna_dependent") > 0}),
                   S, "3D7", "blood stage"))
    B.append(Built("antisense / alternative transcription", "novel transcript models (long reads, P. falciparum)",
                   EXPERIMENTAL, "dataset", ("pf_isoforms",), "At least one novel transcript model.",
                   _cls(ix, [(_num(n, "novel_transcript_models") > 0, "novel transcript models")]), S, "3D7", "blood stage"))
    other = pd.DataFrame({"acetyl": n["has_acetyl"].fillna(False).astype(bool),
                          "lactyl": n["has_lactyl"].fillna(False).astype(bool),
                          "myristoyl": n["is_myristoylated"].map(lambda x: x is True or x == 1)}).any(axis=1)
    ph = n["has_phospho"].fillna(False).astype(bool)
    B.append(Built("PTM", "post-translational modification (P. falciparum)", EXPERIMENTAL, "dataset",
                   ("pf_phosphoproteome_meta", "pf_acetylome", "pf_lactylome", "pf_myristoylome"),
                   "A site detected in a modification proteome: phospho, other PTM, or both.",
                   _cls(ix, [(ph & other, "phospho and other"), (ph, "phospho"), (other, "other PTM")]), S, "3D7",
                   "blood stage"))
    B.append(Built("palmitoylated", "palmitoylated (P. falciparum)", EXPERIMENTAL, "dataset", ("pf_palmitome",),
                   "Observed in the palmitome (positives only).",
                   _cls(ix, [(n["is_palmitoylated"].fillna(False).astype(bool), "palmitoylated")]), S, "3D7", "schizont"))
    B.append(abundance(_num(n, "proteome_blood_log2"), PF, ("pf_hsp90_chemoproteome",), "3D7", "blood stage",
                       "proteome_blood_log2"))
    return B


#: Label types of the 51 Einar chose that cannot be built from data in ParaScape, and why.
NOT_BUILT = {
    "predicted apicoplast / mitochondrion targeting": "no targeting predictor column in either node table "
                                                      "(motifs.py says the same); not installed",
    "stage-dependent relocation": "no per-gene location measured in two stages",
    "protease substrate (ASP5)": "no ASP5 substrate proteome in ParaScape (only the TEXEL motif, used for export)",
    "co-fractionation complex (ToxoNet)": "the ToxoNet edge table is not in the repo or the release",
    "rhoptry discharge / entry requirement": "the K562 rhoptry screen is a HOST gene screen; nothing per parasite gene",
    "immune evasion / virulence": "no per-gene virulence call; the IFN-gamma macrophage screen is continuous and is "
                                  "already a fitness label",
    "host-cell-type-dependent expression": "no paired parasite expression across host cell types",
    "host-like / horizontally transferred": "no HGT call in ParaScape",
}
#: Types that exist only for one organism, and why the other is empty.
ONE_ORGANISM = {
    PF: {"pathway": "no KEGG pfa table", "interaction module": "no STRING Pf modules", "GO process": "no Pf GO labels",
         "imaging phenotype": "no Pf imaging screen", "sub-organelle position": "no Pf surface proteome",
         "calcium-responsive": "no Pf calcium CETSA", "chromatin state at the gene": "no Pf promoter ChIP table",
         "fitness in vivo": "no Pf in vivo screen", "condition-specific fitness": "no Pf condition screens",
         "differentiation regulator": "no Pf reporter screen", "synthetic-lethal partner": "no Pf screen",
         "host-transcription effector": "no Pf screen", "mRNA stability": "Pf decay is a flux, not a stability",
         "host-cell destination": "built from papers"},
    TG: {"drug-target engagement": "the only Tg thermal-shift proteome is calcium, labelled as calcium-responsive",
         "complex": "only CORUM by orthology (gene graph)"},
}


def build(space: str) -> list:
    return build_tg() if space == TG else build_pf()


ORTHOLOGY_RESOURCE = {TG: "orthomcl", PF: "plasmodb_pf3d7_orthology"}
GRAPH_ORGANISM = {TG: "Tg", PF: "Pf"}


def source_datasets(b: Built, space: str) -> tuple:
    """Registry keys of EVERY dataset a label rests on: its sources, the datasets that produced the columns it
    was computed from, and for orthology labels the orthology release that carried it over (Einar, 2026-12-12:
    "so we never infer in a circle")."""
    from . import datasets as DS
    keys = set(b.sources)
    for c in b.computed_from:
        d = DS.provenance(c, GRAPH_ORGANISM[space])
        if d is not None:
            keys.add(d.key)
    if b.evidence == ORTHOLOGY or b.type == "lineage-specific":
        keys.add(ORTHOLOGY_RESOURCE[space])
    return tuple(sorted(keys))


def excluded_columns(b: Built, space: str, columns) -> list:
    """Feature columns a benchmark must leave out when this label is predicted or scored: every column of a
    source dataset, plus the declared `computed_from` columns."""
    from . import datasets as DS
    src = set(source_datasets(b, space))
    out = set(c for c in b.computed_from if c in set(columns))
    for c in columns:
        d = DS.provenance(c, GRAPH_ORGANISM[space])
        if d is not None and d.key in src:
            out.add(c)
    return sorted(out)


def long_table(labels: list) -> pd.DataFrame:
    """One row per labelled gene and label; the universe is kept by `counts`."""
    rows = []
    for b in labels:
        v = b.values.dropna()
        rows.append(pd.DataFrame({"gene_id": v.index.astype(str), "type": b.type, "label": b.name,
                                  "evidence": b.evidence, "provenance": b.provenance, "value": v.astype(str).to_numpy(),
                                  "species": b.species, "strain": b.strain, "stage": b.stage}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def catalogue(labels: list, universe: int, space: str, columns=()) -> pd.DataFrame:
    """One row per label: type, evidence category, provenance, context, rule, source datasets, genes labelled
    and unlabelled, classes, and how many feature columns its sources exclude."""
    rows = []
    for b in labels:
        v = b.values.dropna()
        cls = ("continuous" if b.kind == "continuous" else
               "; ".join(f"{k} ({c})" for k, c in v.astype(str).value_counts().head(12).items()))
        rows.append({"type": b.type, "label": b.name, "evidence_category": b.evidence, "provenance": b.provenance,
                     "species": b.species, "strain": b.strain, "stage": b.stage, "rule": b.rule,
                     "source_datasets": ", ".join(source_datasets(b, space)), "genes_labelled": len(v),
                     "genes_unlabelled": universe - len(v), "universe": universe, "classes": cls,
                     "excluded_feature_columns": len(excluded_columns(b, space, columns))})
    return pd.DataFrame(rows)


def circularity(labels: list, space: str, columns=()) -> pd.DataFrame:
    """Per label, the source datasets and the feature columns a model must not see when the label is its
    ground truth. Computational labels are flagged: never ground truth for the feature they were computed from."""
    return pd.DataFrame([{"label": b.name, "type": b.type, "evidence_category": b.evidence,
                          "provenance": b.provenance, "species": b.species,
                          "source_datasets": ", ".join(source_datasets(b, space)),
                          "leave_out_features": ", ".join(excluded_columns(b, space, columns))}
                         for b in labels])


def membership(labels: list, universe) -> pd.DataFrame:
    """Genes x (type, category) booleans over the whole universe."""
    cols = {}
    idx = pd.Index(universe).astype(str)
    for b in labels:
        k = b.known()
        k.index = k.index.astype(str)
        key = (b.type, b.evidence)
        cols[key] = cols.get(key, pd.Series(False, index=idx)) | k.reindex(idx, fill_value=False)
    return pd.DataFrame(cols, index=idx)


def type_counts(M: pd.DataFrame) -> pd.DataFrame:
    """Per type: genes known by exactly one category (experimental / orthology / computational), by several,
    and unlabelled; columns sum to the universe."""
    out = []
    for t in sorted({c[0] for c in M.columns}):
        sub = {e: M[(t, e)] if (t, e) in M.columns else pd.Series(False, index=M.index) for e in CATEGORIES}
        f = pd.DataFrame(sub)
        k = f.sum(axis=1)
        row = {"type": t}
        for e in CATEGORIES:
            row[e] = int((f[e] & (k == 1)).sum())
        row[SEVERAL] = int((k > 1).sum())
        row[UNLABELLED] = int((k == 0).sum())
        row["labelled"] = int((k > 0).sum())
        out.append(row)
    return pd.DataFrame(out).sort_values("labelled", ascending=False).reset_index(drop=True)


# Gene-graph labels (Tg, item 136) are folded in under these type names, so the figure shows one list.
GRAPH_TYPE = {"location": "compartment", "enzyme class": "EC", "pathway": "pathway", "complex": "complex",
              "interaction module": "interaction module", "GO process": "GO process",
              "cell cycle": "cell-cycle phase", "phenotype": "imaging phenotype", "host-facing": "host-facing"}


def from_gene_graph(gg) -> list:
    """The Tg labels of the gene graph as `Built` records (category mapped; papers kept as provenance)."""
    from . import paper_catalogue_insights as pc
    from . import label_catalogue as LC
    ids = pd.Index(np.asarray(gg.ids).astype(str))
    out = []
    for name, lab in gg.labels.items():
        t = pc.display_type(name)
        if t is None:
            continue
        k = np.asarray(pc.known_values(lab), bool)
        if name == "KEGG pathway (copied by orthology)":   # host/human maps are not parasite pathways (item 137)
            k &= ~np.array([y is not None and LC.kegg_is_host_map(y) for y in lab.y])
        v = pd.Series(np.where(k, "known", None), index=ids, dtype=object)
        prov = "papers" if "papers" in lab.evidence else "dataset"
        e = LC.ENTRIES.get(name) or (LC.ENTRIES["Process, copied by orthology or predicted (GO)"]
                                     if name.startswith("GO: ") else None)
        srcs = tuple(e["sources"]) if e else ()   # registry keys, or LC.EXTRA_SOURCES for non-registry files
        out.append(Built(GRAPH_TYPE.get(t, t), name, category(lab.evidence), prov, srcs,
                         "see parascape.label_catalogue.ENTRIES", v, SPECIES[TG], "per label", "per label"))
    return out


def _registered(key: str) -> bool:
    from . import datasets as DS
    try:
        DS.get(key)
        return True
    except KeyError:
        return False
